"""Public catalog fetcher for Hipparcos-2, Hipparcos-1, Gaia DR3, SIMBAD, and VSX.

Strict blinding separation:
- mode='calibration': fetches ONLY disjoint calibration standards (3.0 <= plx < 9.5 mas),
  bright-star saturation diagnostics (G < 6.0, plx < 9.5 mas), and LPV positive controls
  (plx < 9.5 mas). NEVER touches plx >= 10.0 mas solar-analog targets.
- mode='target': fetches 100 pc (plx >= 10.0 mas) stars ONLY after pre-unblinding gates pass.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import requests
from scipy.spatial import cKDTree

VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
SIMBAD_TAP_URL = "https://simbad.harvard.edu/simbad/sim-tap/sync"

EPOCH_HIP = 1991.25
EPOCH_GAIA = 2016.0
DELTA_EPOCH_YR = EPOCH_GAIA - EPOCH_HIP  # 24.75 yr


def _safe_float(val: str) -> float:
    val = (val or "").strip()
    if not val or val in {"null", "NaN", "nan", "---"}:
        return float("nan")
    try:
        return float(val)
    except ValueError:
        return float("nan")


def _safe_int(val: str, default: int = -1) -> int:
    val = (val or "").strip()
    if not val or val in {"null", "---"}:
        return default
    try:
        return int(float(val))
    except ValueError:
        return default


def parse_vizier_tsv(text: str) -> List[Dict[str, str]]:
    """Parse VizieR asu-tsv output (skipping # comments, unit, and dash lines)."""
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return []
    header = [h.strip() for h in lines[0].split("\t")]
    # Line 1 is units, line 2 is dashes (-----)
    rows: List[Dict[str, str]] = []
    for ln in lines[3:]:
        parts = ln.split("\t")
        if len(parts) < len(header):
            parts.extend([""] * (len(header) - len(parts)))
        rows.append({header[i]: parts[i].strip() for i in range(len(header))})
    return rows


def _request_with_retry(
    method: str,
    url: str,
    *,
    params: Optional[Dict[str, str]] = None,
    data: Optional[Dict[str, str]] = None,
    timeout: int = 120,
    max_retries: int = 3,
    backoff_sec: float = 2.0,
) -> requests.Response:
    """Execute an HTTP request with exponential backoff on transient network/5xx errors."""
    last_exc: Optional[Exception] = None
    for attempt in range(max_retries):
        try:
            resp = requests.request(method, url, params=params, data=data, timeout=timeout)
            if resp.status_code >= 500 or resp.status_code == 429:
                raise requests.HTTPError(f"HTTP {resp.status_code} from {url}", response=resp)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            last_exc = exc
            if attempt + 1 < max_retries:
                time.sleep(backoff_sec * (2**attempt))
    raise RuntimeError(f"Request to {url} failed after {max_retries} attempts: {last_exc}") from last_exc


def fetch_vizier_table(
    source: str,
    columns: List[str],
    constraints: Dict[str, str],
    timeout: int = 120,
    max_retries: int = 3,
    allow_empty: bool = False,
) -> List[Dict[str, str]]:
    """Fetch a catalog slice from Harvard VizieR asu-tsv with retry and non-empty guard."""
    params = {
        "-source": source,
        "-out": ",".join(columns),
        "-out.max": "unlimited",
    }
    params.update(constraints)
    last_err: Optional[str] = None
    for attempt in range(max_retries):
        resp = _request_with_retry("GET", VIZIER_URL, params=params, timeout=timeout, max_retries=max_retries)
        rows = parse_vizier_tsv(resp.text)
        if rows or allow_empty:
            return rows
        last_err = f"VizieR returned 0 rows for {source} with constraints {constraints}"
        if attempt + 1 < max_retries:
            time.sleep(2.0 * (2**attempt))
    raise RuntimeError(last_err or f"VizieR empty response for {source}")


def parse_tap_csv(text: str) -> List[Dict[str, str]]:
    """Parse TAP CSV response, rejecting XML/HTML error documents without tripping on '*_error' columns."""
    stripped = text.strip()
    if not stripped:
        return []
    first_line = stripped.splitlines()[0]
    if stripped.startswith("<") or ("," not in first_line and "ERROR" in first_line.upper()):
        raise RuntimeError(f"TAP error response: {stripped[:400]}")
    reader = csv.DictReader(io.StringIO(stripped))
    return list(reader)


def fetch_irsa_tap(adql: str, timeout: int = 180, max_retries: int = 3) -> List[Dict[str, str]]:
    """Run a synchronous ADQL query against NASA/IPAC IRSA TAP with retry."""
    resp = _request_with_retry(
        "POST",
        IRSA_TAP_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=timeout,
        max_retries=max_retries,
    )
    return parse_tap_csv(resp.text)


def fetch_simbad_tap(adql: str, timeout: int = 60, max_retries: int = 3) -> List[Dict[str, str]]:
    """Run a synchronous ADQL query against Harvard SIMBAD TAP with retry."""
    resp = _request_with_retry(
        "POST",
        SIMBAD_TAP_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=timeout,
        max_retries=max_retries,
    )
    return parse_tap_csv(resp.text)


def propagate_hip_to_gaia_epoch(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    pmra_mas_yr: np.ndarray,
    pmdec_mas_yr: np.ndarray,
    dt_yr: float = DELTA_EPOCH_YR,
) -> Tuple[np.ndarray, np.ndarray]:
    """Propagate Hipparcos ICRS positions (deg) from 1991.25 to 2016.0.

    Note: Hipparcos pmRA is already pm_ra * cos(dec) in mas/yr.
    """
    dec_rad = np.deg2rad(dec_deg)
    cos_dec = np.clip(np.cos(dec_rad), 1e-6, 1.0)
    dra_deg = (pmra_mas_yr * dt_yr) / (3_600_000.0 * cos_dec)
    ddec_deg = (pmdec_mas_yr * dt_yr) / 3_600_000.0
    ra_new = np.mod(ra_deg + dra_deg, 360.0)
    dec_new = np.clip(dec_deg + ddec_deg, -90.0, 90.0)
    return ra_new, dec_new


def _radec_to_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    cos_dec = np.cos(dec)
    return np.column_stack([cos_dec * np.cos(ra), cos_dec * np.sin(ra), np.sin(dec)])


def crossmatch_hip_gaia(
    hip2_rows: List[Dict[str, str]],
    hip1_map: Dict[int, Dict[str, str]],
    gaia_rows: List[Dict[str, str]],
    max_sep_arcsec: float = 3.0,
    max_mag_diff: float = 4.0,
) -> List[Dict[str, object]]:
    """Epoch-propagated 1991.25 -> 2016.0 cross-match between Hipparcos-2 and Gaia DR3."""
    if not hip2_rows or not gaia_rows:
        return []

    g_ra = np.array([_safe_float(r["ra"]) for r in gaia_rows], dtype=float)
    g_dec = np.array([_safe_float(r["dec"]) for r in gaia_rows], dtype=float)
    g_plx = np.array([_safe_float(r["parallax"]) for r in gaia_rows], dtype=float)
    g_eplx = np.array([_safe_float(r["parallax_error"]) for r in gaia_rows], dtype=float)
    g_mag = np.array([_safe_float(r["phot_g_mean_mag"]) for r in gaia_rows], dtype=float)

    valid_g = np.isfinite(g_ra) & np.isfinite(g_dec) & np.isfinite(g_mag)
    gaia_valid_idx = np.where(valid_g)[0]
    tree = cKDTree(_radec_to_xyz(g_ra[valid_g], g_dec[valid_g]))

    # Chord distance corresponding to max_sep_arcsec
    max_chord = 2.0 * math.sin(math.radians(max_sep_arcsec / 3600.0) / 2.0)

    # Note: VizieR I/311/hip2 converts RArad/DErad columns to DEGREES (unit='deg') despite their legacy names!
    h_ra_deg = np.array([_safe_float(r["RArad"]) for r in hip2_rows], dtype=float)
    h_dec_deg = np.array([_safe_float(r["DErad"]) for r in hip2_rows], dtype=float)
    finite_dec = h_dec_deg[np.isfinite(h_dec_deg)]
    if len(finite_dec) > 0 and float(np.max(np.abs(finite_dec))) > 90.001:
        raise ValueError("Hipparcos DErad out of [-90, 90] deg range; check unit conversion!")
    h_pmra = np.array([_safe_float(r["pmRA"]) for r in hip2_rows], dtype=float)
    h_pmdec = np.array([_safe_float(r["pmDE"]) for r in hip2_rows], dtype=float)
    h_pmra = np.where(np.isfinite(h_pmra), h_pmra, 0.0)
    h_pmdec = np.where(np.isfinite(h_pmdec), h_pmdec, 0.0)

    h_ra_2016, h_dec_2016 = propagate_hip_to_gaia_epoch(h_ra_deg, h_dec_deg, h_pmra, h_pmdec)
    h_xyz = _radec_to_xyz(h_ra_2016, h_dec_2016)

    # Query up to 3 nearest Gaia neighbours within max_chord to pick best parallax/mag match
    dists, idxs = tree.query(h_xyz, k=min(3, len(gaia_valid_idx)), distance_upper_bound=max_chord)
    if dists.ndim == 1:
        dists = dists[:, None]
        idxs = idxs[:, None]

    matched: List[Dict[str, object]] = []
    seen_gaia: set = set()

    for i, hrow in enumerate(hip2_rows):
        hip_id = _safe_int(hrow.get("HIP", ""))
        if hip_id <= 0:
            continue
        hp_mag = _safe_float(hrow.get("Hpmag", ""))
        h_plx = _safe_float(hrow.get("Plx", ""))
        h_eplx = _safe_float(hrow.get("e_Plx", ""))
        if not np.isfinite(hp_mag):
            continue

        best_choice = None
        best_score = float("inf")
        n_valid_g = len(gaia_valid_idx)
        for k in range(dists.shape[1]):
            d_chord = float(dists[i, k])
            idx_k = int(idxs[i, k])
            if not np.isfinite(d_chord) or idx_k >= n_valid_g:
                continue
            g_idx = int(gaia_valid_idx[idx_k])
            sep_arcsec = 2.0 * math.degrees(math.asin(min(1.0, d_chord / 2.0))) * 3600.0
            dm = abs(g_mag[g_idx] - hp_mag)
            if dm > max_mag_diff:
                continue
            # Parallax consistency check (if both finite)
            if np.isfinite(h_plx) and np.isfinite(g_plx[g_idx]):
                e_comb = math.hypot(
                    h_eplx if np.isfinite(h_eplx) else 1.0,
                    g_eplx[g_idx] if np.isfinite(g_eplx[g_idx]) else 0.5,
                )
                if abs(g_plx[g_idx] - h_plx) > 5.0 * e_comb + 2.5:
                    continue
            # Prefer closest match with consistent magnitude
            score = sep_arcsec + 0.5 * dm
            if score < best_score:
                best_score = score
                best_choice = (g_idx, sep_arcsec)

        if best_choice is None:
            continue
        g_idx, sep_arcsec = best_choice
        grow = gaia_rows[g_idx]
        sid = str(grow["source_id"]).strip()
        if sid in seen_gaia:
            continue
        seen_gaia.add(sid)

        h1 = hip1_map.get(hip_id, {})
        rec: Dict[str, object] = {
            "hip": hip_id,
            "source_id": sid,
            "sep_arcsec": round(sep_arcsec, 4),
            # Hipparcos-2
            "hip_ra_deg": round(float(h_ra_deg[i]), 7),
            "hip_dec_deg": round(float(h_dec_deg[i]), 7),
            "hip_plx": h_plx,
            "hip_e_plx": h_eplx,
            "hip_pmra": float(h_pmra[i]),
            "hip_pmdec": float(h_pmdec[i]),
            "hpmag": hp_mag,
            "e_hpmag": _safe_float(hrow.get("e_Hpmag", "")),
            "shp": _safe_float(hrow.get("sHp", "")),
            "hip_bv": _safe_float(hrow.get("B-V", "")),
            "hip_e_bv": _safe_float(hrow.get("e_B-V", "")),
            "hip_vi": _safe_float(hrow.get("V-I", "")),
            "hip_nc": _safe_int(hrow.get("Nc", ""), 1),
            "hip_sn": _safe_int(hrow.get("Sn", ""), 0),
            "hip_f2": _safe_float(hrow.get("F2", "")),
            "hip_va": _safe_int(hrow.get("VA", ""), 0),
            # Hipparcos-1 metadata
            "hip1_hpmag": _safe_float(h1.get("Hpmag", "")),
            "hip1_hpscat": _safe_float(h1.get("Hpscat", "")),
            "hip1_o_hpmag": _safe_int(h1.get("o_Hpmag", ""), -1),
            "hip1_hvar_type": h1.get("HvarType", "").strip(),
            "hip1_mult_flag": h1.get("MultFlag", "").strip(),
            "hip1_comb_mag": h1.get("CombMag", "").strip(),
            "hip1_qual": h1.get("Qual", "").strip(),
            "hip1_ccdm": h1.get("CCDM", "").strip(),
            "hip1_sptype": h1.get("SpType", "").strip(),
            # Gaia DR3
            "ra": _safe_float(grow.get("ra", "")),
            "dec": _safe_float(grow.get("dec", "")),
            "parallax": _safe_float(grow.get("parallax", "")),
            "parallax_error": _safe_float(grow.get("parallax_error", "")),
            "parallax_over_error": _safe_float(grow.get("parallax_over_error", "")),
            "pmra": _safe_float(grow.get("pmra", "")),
            "pmdec": _safe_float(grow.get("pmdec", "")),
            "phot_g_mean_mag": _safe_float(grow.get("phot_g_mean_mag", "")),
            "phot_bp_mean_mag": _safe_float(grow.get("phot_bp_mean_mag", "")),
            "phot_rp_mean_mag": _safe_float(grow.get("phot_rp_mean_mag", "")),
            "bp_rp": _safe_float(grow.get("bp_rp", "")),
            "phot_g_mean_flux_over_error": _safe_float(grow.get("phot_g_mean_flux_over_error", "")),
            "phot_bp_mean_flux_over_error": _safe_float(grow.get("phot_bp_mean_flux_over_error", "")),
            "phot_rp_mean_flux_over_error": _safe_float(grow.get("phot_rp_mean_flux_over_error", "")),
            "phot_bp_rp_excess_factor": _safe_float(grow.get("phot_bp_rp_excess_factor", "")),
            "ruwe": _safe_float(grow.get("ruwe", "")),
            "non_single_star": _safe_int(grow.get("non_single_star", ""), 0),
            "phot_variable_flag": grow.get("phot_variable_flag", "").strip(),
            "ipd_frac_multi_peak": _safe_float(grow.get("ipd_frac_multi_peak", "")),
            "ipd_gof_harmonic_amplitude": _safe_float(grow.get("ipd_gof_harmonic_amplitude", "")),
            "teff_gspphot": _safe_float(grow.get("teff_gspphot", "")),
            "logg_gspphot": _safe_float(grow.get("logg_gspphot", "")),
            "mh_gspphot": _safe_float(grow.get("mh_gspphot", "")),
        }
        matched.append(rec)
    return matched


GAIA_SELECT_COLS = """
    source_id, ra, dec, parallax, parallax_error, parallax_over_error,
    pmra, pmdec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
    phot_g_mean_flux_over_error, phot_bp_mean_flux_over_error, phot_rp_mean_flux_over_error,
    phot_bp_rp_excess_factor, ruwe, non_single_star, phot_variable_flag,
    ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
    teff_gspphot, logg_gspphot, mh_gspphot
""".strip()

HIP2_COLS = [
    "HIP", "RArad", "DErad", "Plx", "e_Plx", "pmRA", "pmDE",
    "Hpmag", "e_Hpmag", "sHp", "B-V", "e_B-V", "V-I", "Nc", "Sn", "F2", "VA",
]

HIP1_COLS = [
    "HIP", "Vmag", "Hpmag", "e_Hpmag", "Hpscat", "o_Hpmag",
    "HvarType", "MultFlag", "CombMag", "Qual", "CCDM", "SpType",
]


def _write_csv(path: Path, rows: List[Dict[str, object]]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return hashlib.sha256(b"").hexdigest()
    fieldnames = list(rows[0].keys())
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)
    data = buf.getvalue().encode("utf-8")
    path.write_bytes(data)
    return hashlib.sha256(data).hexdigest()


def fetch_calibration_and_controls(out_dir: Path) -> Dict[str, object]:
    """Fetch disjoint calibration standards (3.0 <= plx < 9.5), bright stars, and LPV positives."""
    print("[calibration] Fetching Hipparcos-2 (3.0 <= Plx < 9.5, Hpmag <= 10.8)...")
    hip2_cal = fetch_vizier_table(
        "I/311/hip2", HIP2_COLS, {"Plx": "3.0..9.49", "Hpmag": "<=10.8"}
    )
    print(f"[calibration] Hipparcos-2 rows: {len(hip2_cal)}")

    print("[calibration] Fetching Hipparcos-1 metadata (3.0 <= Plx < 9.5)...")
    hip1_cal = fetch_vizier_table("I/239/hip_main", HIP1_COLS, {"Plx": "3.0..9.49"})
    hip1_map = {_safe_int(r["HIP"]): r for r in hip1_cal if _safe_int(r["HIP"]) > 0}
    print(f"[calibration] Hipparcos-1 rows: {len(hip1_map)}")

    print("[calibration] Fetching Gaia DR3 calibration shell from IRSA TAP (in 4 RA chunks)...")
    gaia_cal: List[Dict[str, str]] = []
    for ra0, ra1 in [(0, 90), (90, 180), (180, 270), (270, 360.001)]:
        adql = (
            f"SELECT {GAIA_SELECT_COLS} FROM gaia_dr3_source "
            f"WHERE parallax >= 2.8 AND parallax < 9.6 "
            f"AND phot_g_mean_mag <= 11.2 "
            f"AND ra >= {ra0} AND ra < {ra1}"
        )
        chunk = fetch_irsa_tap(adql)
        gaia_cal.extend(chunk)
        print(f"  RA [{ra0}, {ra1}): {len(chunk)} rows")
        time.sleep(0.5)

    cal_matched = crossmatch_hip_gaia(hip2_cal, hip1_map, gaia_cal, max_sep_arcsec=3.0, max_mag_diff=4.0)
    # Enforce strict disjointness from 100 pc target sample!
    cal_matched = [
        r for r in cal_matched
        if np.isfinite(r["parallax"]) and 3.0 <= float(r["parallax"]) < 9.5
    ]
    print(f"[calibration] Cross-matched disjoint calibration/diagnostic stars: {len(cal_matched)}")

    # Now fetch LPV / high-amplitude variable positive controls (strictly Plx < 9.5)
    print("[lpv] Fetching Hipparcos-2 high-amplitude variables (VA>=1, sHp>=0.10, Plx<9.5)...")
    hip2_lpv = fetch_vizier_table(
        "I/311/hip2", HIP2_COLS, {"VA": ">=1", "sHp": ">=0.10", "Plx": "<9.5"}
    )
    print(f"[lpv] Hipparcos-2 variable rows: {len(hip2_lpv)}")

    hip1_lpv = fetch_vizier_table(
        "I/239/hip_main", HIP1_COLS, {"Hpscat": ">=0.10", "Plx": "<9.5"}
    )
    hip1_lpv_map = {_safe_int(r["HIP"]): r for r in hip1_lpv if _safe_int(r["HIP"]) > 0}
    hip1_lpv_map.update(hip1_map)

    print("[lpv] Fetching Gaia DR3 VARIABLE bright sources (G <= 12.5, plx < 9.5)...")
    gaia_lpv: List[Dict[str, str]] = []
    for ra0, ra1 in [(0, 120), (120, 240), (240, 360.001)]:
        adql = (
            f"SELECT {GAIA_SELECT_COLS} FROM gaia_dr3_source "
            f"WHERE phot_variable_flag = 'VARIABLE' "
            f"AND phot_g_mean_mag <= 12.5 "
            f"AND (parallax < 9.5 OR parallax IS NULL) "
            f"AND ra >= {ra0} AND ra < {ra1}"
        )
        chunk = fetch_irsa_tap(adql)
        gaia_lpv.extend(chunk)
        print(f"  LPV RA [{ra0}, {ra1}): {len(chunk)} rows")
        time.sleep(0.5)

    lpv_matched = crossmatch_hip_gaia(hip2_lpv, hip1_lpv_map, gaia_lpv, max_sep_arcsec=3.0, max_mag_diff=5.0)
    # Strictly exclude anything with parallax >= 9.5 mas
    lpv_matched = [
        r for r in lpv_matched
        if (not np.isfinite(r["parallax"])) or float(r["parallax"]) < 9.5
    ]
    print(f"[lpv] Cross-matched LPV/variable positive controls: {len(lpv_matched)}")

    sha_cal = _write_csv(out_dir / "calibration_shell.csv", cal_matched)
    sha_lpv = _write_csv(out_dir / "lpv_positives.csv", lpv_matched)

    meta = {
        "mode": "calibration",
        "calibration_shell_count": len(cal_matched),
        "calibration_shell_sha256": sha_cal,
        "lpv_positives_count": len(lpv_matched),
        "lpv_positives_sha256": sha_lpv,
    }
    (out_dir / "calibration_manifest.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def fetch_target_100pc(out_dir: Path) -> Dict[str, object]:
    """Fetch 100 pc (plx >= 10.0 mas) Hipparcos-2 + Gaia DR3 target sample (post-gate ONLY)."""
    print("[target] Fetching Hipparcos-2 (Plx >= 8.5 mas to allow parallax error margin)...")
    hip2_tgt = fetch_vizier_table("I/311/hip2", HIP2_COLS, {"Plx": ">=8.5"})
    print(f"[target] Hipparcos-2 rows: {len(hip2_tgt)}")

    print("[target] Fetching Hipparcos-1 metadata (Plx >= 8.5 mas)...")
    hip1_tgt = fetch_vizier_table("I/239/hip_main", HIP1_COLS, {"Plx": ">=8.5"})
    hip1_map = {_safe_int(r["HIP"]): r for r in hip1_tgt if _safe_int(r["HIP"]) > 0}
    print(f"[target] Hipparcos-1 rows: {len(hip1_map)}")

    print("[target] Fetching Gaia DR3 (parallax >= 10.0 mas, G <= 13.5) from IRSA TAP...")
    gaia_tgt: List[Dict[str, str]] = []
    for ra0, ra1 in [(0, 120), (120, 240), (240, 360.001)]:
        adql = (
            f"SELECT {GAIA_SELECT_COLS} FROM gaia_dr3_source "
            f"WHERE parallax >= 10.0 AND parallax_over_error >= 10.0 "
            f"AND phot_g_mean_mag <= 13.5 "
            f"AND ra >= {ra0} AND ra < {ra1}"
        )
        chunk = fetch_irsa_tap(adql)
        gaia_tgt.extend(chunk)
        print(f"  Target RA [{ra0}, {ra1}): {len(chunk)} rows")
        time.sleep(0.5)

    tgt_matched = crossmatch_hip_gaia(hip2_tgt, hip1_map, gaia_tgt, max_sep_arcsec=3.0, max_mag_diff=4.0)
    print(f"[target] Cross-matched 100 pc Hipparcos-Gaia stars: {len(tgt_matched)}")

    sha_tgt = _write_csv(out_dir / "target_100pc.csv", tgt_matched)
    meta = {
        "mode": "target",
        "target_100pc_count": len(tgt_matched),
        "target_100pc_sha256": sha_tgt,
    }
    (out_dir / "target_manifest.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def query_simbad_for_hips(hip_ids: List[int]) -> Dict[int, Dict[str, str]]:
    """Query Harvard SIMBAD TAP for object types & main IDs of a list of HIP numbers."""
    if not hip_ids:
        return {}
    out: Dict[int, Dict[str, str]] = {}
    for i in range(0, len(hip_ids), 25):
        batch = hip_ids[i : i + 25]
        id_list = ", ".join(f"'HIP {h}'" for h in batch)
        adql_basic = (
            "SELECT i.id AS hip_str, b.oid, b.main_id, b.otype, b.sp_type "
            "FROM ident AS i JOIN basic AS b ON i.oidref = b.oid "
            f"WHERE i.id IN ({id_list})"
        )
        rows = fetch_simbad_tap(adql_basic, timeout=45)
        oid_to_hip: Dict[str, int] = {}
        for r in rows:
            hstr = r.get("hip_str", "").replace("HIP", "").strip()
            hid = _safe_int(hstr)
            oid = str(r.get("oid", "")).strip()
            if hid > 0:
                out[hid] = {
                    "main_id": r.get("main_id", "").strip(),
                    "otype": r.get("otype", "").strip(),
                    "sp_type": r.get("sp_type", "").strip(),
                    "all_otypes": r.get("otype", "").strip(),
                }
                if oid:
                    oid_to_hip[oid] = hid
        if oid_to_hip:
            oid_list = ", ".join(oid_to_hip.keys())
            adql_ot = f"SELECT oidref, otype FROM otypes WHERE oidref IN ({oid_list})"
            ot_rows = fetch_simbad_tap(adql_ot, timeout=45)
            ot_map: Dict[int, List[str]] = {}
            for r in ot_rows:
                hid = oid_to_hip.get(str(r.get("oidref", "")).strip(), -1)
                ot = r.get("otype", "").strip()
                if hid > 0 and ot:
                    ot_map.setdefault(hid, []).append(ot)
            for hid, ots in ot_map.items():
                out[hid]["all_otypes"] = "|".join(sorted(set(ots)))
        time.sleep(0.2)
    return out


def query_vsx_near_coords(
    candidates: List[Tuple[int, float, float]], radius_arcsec: float = 5.0
) -> Dict[int, Dict[str, str]]:
    """Query Harvard VizieR AAVSO VSX (B/vsx/vsx) within radius_arcsec of each candidate."""
    out: Dict[int, Dict[str, str]] = {}
    for hip, ra, dec in candidates:
        rows = fetch_vizier_table(
            "B/vsx/vsx",
            ["Name", "Type", "max", "min", "Period", "_r"],
            {"-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": f"{radius_arcsec:.1f}"},
            timeout=30,
            allow_empty=True,
        )
        if rows:
            out[hip] = rows[0]
        time.sleep(0.2)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["calibration", "target"], required=True)
    parser.add_argument("--out-dir", type=Path, default=Path("data"))
    args = parser.parse_args()

    if args.mode == "calibration":
        meta = fetch_calibration_and_controls(args.out_dir)
    else:
        meta = fetch_target_100pc(args.out_dir)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
