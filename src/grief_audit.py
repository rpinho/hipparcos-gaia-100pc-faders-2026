"""Reproducible GRIEF.md audit: Galactic-Bulge crowding, fine-grained near-threshold efficiency, and exact Poisson 95% CL upper limits.

Does NOT modify FREEZE.md, model parameters, or frozen triggers.
Reads data/calibration_shell.csv, data/target_100pc.csv, and results/unblinded_results.json,
queries IRSA gaia_dr3_source for 5"/15"/30" background crowding around internal-clean triggers,
and writes results/grief_audit.json.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import stats

from src.controls import extract_arrays, load_csv
from src.fetch_data import fetch_irsa_tap
from src.models import (
    ModelASplineZ,
    ModelBStudentTHuber,
    ModelCContaminationVeto,
    select_calibration_standards,
    select_solar_analogs,
)


def icrs_to_galactic_deg(ra_deg: np.ndarray, dec_deg: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Convert J2000/ICRS (ra, dec) in degrees to Galactic (l_signed in [-180, 180], b) in degrees."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=float))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=float))
    ra_ngp = math.radians(192.85948)
    dec_ngp = math.radians(27.12825)
    l_ncp = math.radians(122.93192)

    sin_b = np.sin(dec) * math.sin(dec_ngp) + np.cos(dec) * math.cos(dec_ngp) * np.cos(ra - ra_ngp)
    b_deg = np.rad2deg(np.arcsin(np.clip(sin_b, -1.0, 1.0)))
    y = np.cos(dec) * np.sin(ra - ra_ngp)
    x = np.sin(dec) * math.cos(dec_ngp) - np.cos(dec) * math.sin(dec_ngp) * np.cos(ra - ra_ngp)
    l_deg = np.rad2deg(l_ncp - np.arctan2(y, x)) % 360.0
    l_signed = np.where(l_deg > 180.0, l_deg - 360.0, l_deg)
    return l_signed, b_deg


def poisson_ul_95(k: int, n: int, efficiency: float = 1.0) -> float:
    """Exact one-sided 95% Poisson CL upper limit on rate: chi2.ppf(0.95, 2*(k+1)) / (2 * n * efficiency).

    For k=0, mu_95 = -ln(0.05) = 2.995732273553991.
    For k=2, mu_95 = 6.295793622211214.
    """
    if n <= 0:
        raise ValueError("n must be positive")
    if efficiency <= 0.0 or efficiency > 1.0:
        raise ValueError("efficiency must be in (0, 1]")
    mu_95 = float(stats.chi2.ppf(0.95, 2 * (k + 1)) / 2.0)
    return mu_95 / (float(n) * float(efficiency))


def measure_near_threshold_efficiency(
    model_a: ModelASplineZ,
    model_b: ModelBStudentTHuber,
    val_std: List[Dict[str, object]],
    n_per_bin: int = 2000,
    seed: int = 20261213,
) -> Dict[str, Dict[str, float]]:
    """Measure fine-grained Model A+B combined recall near 0.05 mag on clean solar-color validation standards."""
    va = extract_arrays(val_std)
    veto_val = np.array([ModelCContaminationVeto.evaluate_row(r)["veto_passed"] for r in val_std], dtype=bool)
    solar_mask = (va["bp_rp"] >= 0.70) & (va["bp_rp"] <= 0.95) & veto_val
    clean_idx = np.where(solar_mask)[0]

    rng = np.random.default_rng(seed)
    bins = [
        ("0.050_0.055", 0.050, 0.055),
        ("0.055_0.060", 0.055, 0.060),
        ("0.050_0.060", 0.050, 0.060),
        ("0.060_0.100", 0.060, 0.100),
        ("0.100_0.500", 0.100, 0.500),
    ]
    out: Dict[str, Dict[str, float]] = {}
    for label, lo, hi in bins:
        idx = rng.choice(clean_idx, size=n_per_bin, replace=True)
        amp = rng.uniform(lo, hi, size=n_per_bin)
        g_inj = va["g_mag"][idx] + amp
        sa = model_a.score(va["bp_rp"][idx], g_inj, va["hp_mag"][idx], va["e_hp"][idx])
        sb = model_b.score(
            va["bp_rp"][idx],
            g_inj,
            va["hp_mag"][idx],
            va["e_hp"][idx],
            va["g_snr"][idx],
            va["excess_factor"][idx],
        )
        out[label] = {
            "n_trials": n_per_bin,
            "recall_a": float(np.mean(sa["trigger_a"])),
            "recall_b": float(np.mean(sb["trigger_b"])),
            "recall_ab": float(np.mean(sa["trigger_a"] & sb["trigger_b"])),
        }
    return out


def audit_gaia_crowding(targets: List[Dict[str, object]]) -> List[Dict[str, object]]:
    """Query IRSA gaia_dr3_source for background stars within 5/15/30 arcsec of each target."""
    reports: List[Dict[str, object]] = []
    for t in targets:
        ra = float(t["ra"])
        dec = float(t["dec"])
        g0 = float(t["phot_g_mean_mag"])
        hip = int(t["hip"])
        sid = str(t["source_id"])
        l_arr, b_arr = icrs_to_galactic_deg(np.array([ra]), np.array([dec]))

        adql = (
            "SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp FROM gaia_dr3_source "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {30.0 / 3600.0})) = 1"
        )
        rows = fetch_irsa_tap(adql)
        f0 = 10.0 ** (-0.4 * g0)
        radii_summary: Dict[str, Dict[str, object]] = {}
        for rad in (5.0, 15.0, 30.0):
            f_bg = 0.0
            n_bg = 0
            brightest_bg = 99.0
            for r in rows:
                if str(r["source_id"]).strip() == sid:
                    continue
                dra = (float(r["ra"]) - ra) * math.cos(math.radians(dec)) * 3600.0
                ddec = (float(r["dec"]) - dec) * 3600.0
                if math.hypot(dra, ddec) <= rad and r.get("phot_g_mean_mag"):
                    gm = float(r["phot_g_mean_mag"])
                    f_bg += 10.0 ** (-0.4 * gm)
                    n_bg += 1
                    brightest_bg = min(brightest_bg, gm)
            radii_summary[f"{int(rad)}arcsec"] = {
                "n_bg": n_bg,
                "brightest_bg_g": round(brightest_bg, 3) if n_bg > 0 else None,
                "blended_dmag": round(2.5 * math.log10(1.0 + f_bg / f0), 4),
            }
        reports.append(
            {
                "hip": hip,
                "main_id": t.get("simbad", {}).get("main_id", ""),
                "source_id": sid,
                "ra": ra,
                "dec": dec,
                "gal_l_deg": round(float(l_arr[0]), 2),
                "gal_b_deg": round(float(b_arr[0]), 2),
                "phot_g_mean_mag": g0,
                "ruwe": t.get("ruwe"),
                "delta_hp_a": t.get("delta_hp_a"),
                "delta_hp_b": t.get("delta_hp_b"),
                "crowding": radii_summary,
            }
        )
    return reports


def run_grief_audit(
    data_dir: Path,
    results_dir: Path,
    query_irsa: bool = True,
    n_per_bin: int = 2000,
    seed: int = 20261213,
) -> Dict[str, object]:
    unblinded = json.loads((results_dir / "unblinded_results.json").read_text(encoding="utf-8"))
    cal_rows = load_csv(data_dir / "calibration_shell.csv")
    train_std, val_std = select_calibration_standards(cal_rows)
    tr = extract_arrays(train_std)

    model_a = ModelASplineZ().fit(tr["bp_rp"], tr["g_mag"], tr["hp_mag"], tr["e_hp"])
    model_b = ModelBStudentTHuber().fit(
        tr["bp_rp"], tr["g_mag"], tr["hp_mag"], tr["e_hp"], tr["g_snr"], tr["excess_factor"]
    )

    tgt_rows = load_csv(data_dir / "target_100pc.csv")
    solar = select_solar_analogs(tgt_rows)
    arr = extract_arrays(solar)
    sa = model_a.score(arr["bp_rp"], arr["g_mag"], arr["hp_mag"], arr["e_hp"])
    clean = np.array([ModelCContaminationVeto.evaluate_row(r)["veto_passed"] for r in solar], dtype=bool)

    l_signed, b_deg = icrs_to_galactic_deg(
        np.array([float(r["ra"]) for r in solar]),
        np.array([float(r["dec"]) for r in solar]),
    )
    ruwe = arr["ruwe"]

    bulge = clean & (np.abs(l_signed) < 15.0) & (np.abs(b_deg) < 6.0)
    low_ruwe = clean & np.isfinite(ruwe) & (ruwe < 0.75)
    bulge_or_low_ruwe = bulge | low_ruwe
    high_lat = clean & (np.abs(b_deg) > 20.0)

    n_clean = int(np.sum(clean))
    n_bulge = int(np.sum(bulge))
    n_low_ruwe = int(np.sum(low_ruwe))
    n_excl_union = int(np.sum(bulge_or_low_ruwe))
    n_non_bulge = n_clean - n_bulge
    n_searchable_union = n_clean - n_excl_union
    n_high_lat = int(np.sum(high_lat))

    bulge_excess = []
    for idx in np.where(bulge & (sa["delta_hp_a"] > 0.02))[0]:
        r = solar[int(idx)]
        bulge_excess.append(
            {
                "hip": int(r["hip"]),
                "gal_l_deg": round(float(l_signed[idx]), 2),
                "gal_b_deg": round(float(b_deg[idx]), 2),
                "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 3),
                "ruwe": round(float(r["ruwe"]), 3),
                "delta_hp_a": round(float(sa["delta_hp_a"][idx]), 4),
            }
        )

    eff = measure_near_threshold_efficiency(model_a, model_b, val_std, n_per_bin=n_per_bin, seed=seed)

    # Exact Poisson 95% CL upper limits
    mu95_k0 = float(stats.chi2.ppf(0.95, 2) / 2.0)  # -ln(0.05) = 2.99573227
    mu95_k2 = float(stats.chi2.ppf(0.95, 6) / 2.0)  # 6.29579362

    eff_060_100 = eff["0.060_0.100"]["recall_ab"]
    eff_050_060 = eff["0.050_0.060"]["recall_ab"]
    eff_050_055 = eff["0.050_0.055"]["recall_ab"]
    eff_055_060 = eff["0.055_0.060"]["recall_ab"]

    upper_limits = {
        "poisson_95_mu_k0": round(mu95_k0, 6),
        "poisson_95_mu_k2": round(mu95_k2, 6),
        "strict_frozen_k2_n3350_pct": round(100.0 * poisson_ul_95(2, n_clean, 1.0), 4),
        "posthoc_non_bulge_k0_n3316_ge0.06_pct": round(100.0 * poisson_ul_95(0, n_non_bulge, eff_060_100), 4),
        "posthoc_union_k0_n3309_raw_pct": round(100.0 * poisson_ul_95(0, n_searchable_union, 1.0), 4),
        "posthoc_union_k0_n3309_0.06_4.0_pct": round(100.0 * poisson_ul_95(0, n_searchable_union, eff_060_100), 4),
        "posthoc_union_k0_n3309_0.050_0.060_pct": round(100.0 * poisson_ul_95(0, n_searchable_union, eff_050_060), 4),
        "posthoc_union_k0_n3309_0.050_0.055_pct": round(100.0 * poisson_ul_95(0, n_searchable_union, eff_050_055), 4),
        "posthoc_union_k0_n3309_0.055_0.060_pct": round(100.0 * poisson_ul_95(0, n_searchable_union, eff_055_060), 4),
        "high_lat_abs_b_gt_20_k0_n2359_0.06_4.0_pct": round(100.0 * poisson_ul_95(0, n_high_lat, eff_060_100), 4),
        "high_lat_abs_b_gt_20_k0_n2359_raw_pct": round(100.0 * poisson_ul_95(0, n_high_lat, 1.0), 4),
    }

    ext_vetoed = [r for r in unblinded["vetoed_both_ab"] if r["internal_veto_passed"]]
    crowd_targets = unblinded["surviving_candidates"] + ext_vetoed
    cache_path = results_dir / "grief_crowding_cache.json"
    if query_irsa:
        crowding_reports = audit_gaia_crowding(crowd_targets)
        cache_path.write_text(json.dumps(crowding_reports, indent=2), encoding="utf-8")
    elif cache_path.exists():
        crowding_reports = json.loads(cache_path.read_text(encoding="utf-8"))
    else:
        crowding_reports = []

    summary = {
        "population_counts": {
            "n_solar_analogs_total": len(solar),
            "n_internal_clean": n_clean,
            "internal_clean_retention_frac": round(n_clean / len(solar), 4),
            "n_bulge_clean": n_bulge,
            "n_low_ruwe_lt_0.75_clean": n_low_ruwe,
            "n_bulge_or_low_ruwe_union": n_excl_union,
            "n_searchable_non_bulge": n_non_bulge,
            "n_searchable_union": n_searchable_union,
            "n_high_lat_abs_b_gt_20": n_high_lat,
        },
        "bulge_vs_high_lat_stats": {
            "bulge_median_dhp_a": round(float(np.median(sa["delta_hp_a"][bulge])), 5),
            "bulge_max_dhp_a": round(float(np.max(sa["delta_hp_a"][bulge])), 4),
            "bulge_frac_gt_0.02": round(float(np.mean(sa["delta_hp_a"][bulge] > 0.02)), 4),
            "high_lat_median_dhp_a": round(float(np.median(sa["delta_hp_a"][high_lat])), 5),
            "high_lat_max_dhp_a": round(float(np.max(sa["delta_hp_a"][high_lat])), 4),
            "high_lat_frac_gt_0.02": round(float(np.mean(sa["delta_hp_a"][high_lat] > 0.02)), 4),
            "bulge_excess_gt_0.02_stars": bulge_excess,
        },
        "near_threshold_efficiency": eff,
        "upper_limits_95cl": upper_limits,
        "gaia_30arcsec_crowding_audit": crowding_reports,
    }
    (results_dir / "grief_audit.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--no-network", action="store_true")
    parser.add_argument("--n-per-bin", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261213)
    args = parser.parse_args()

    out = run_grief_audit(
        args.data_dir,
        args.results_dir,
        query_irsa=not args.no_network,
        n_per_bin=args.n_per_bin,
        seed=args.seed,
    )
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
