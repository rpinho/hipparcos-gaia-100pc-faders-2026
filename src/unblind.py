"""Post-gate unblinding script for 100 pc solar analogs.

Refuses to run unless results/controls_summary.json has ALL_GATES_PASSED == true.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from src.controls import extract_arrays, load_csv
from src.fetch_data import query_simbad_for_hips, query_vsx_near_coords
from src.models import (
    MAD_TO_SIGMA,
    ModelASplineZ,
    ModelBStudentTHuber,
    ModelCContaminationVeto,
    select_calibration_standards,
    select_solar_analogs,
)


def run_unblind(
    data_dir: Path,
    results_dir: Path,
    query_external: bool = True,
) -> Dict[str, object]:
    controls_path = results_dir / "controls_summary.json"
    if not controls_path.exists():
        raise RuntimeError(f"Missing {controls_path}; run src/controls.py first.")
    controls = json.loads(controls_path.read_text(encoding="utf-8"))
    if not controls.get("ALL_GATES_PASSED", False):
        raise RuntimeError("Pre-unblinding gates did NOT pass; refusing to unblind target data.")

    # Fit Models A & B strictly on disjoint Training Standards
    cal_rows = load_csv(data_dir / "calibration_shell.csv")
    train_std, _ = select_calibration_standards(cal_rows)
    tr = extract_arrays(train_std)
    model_a = ModelASplineZ().fit(tr["bp_rp"], tr["g_mag"], tr["hp_mag"], tr["e_hp"])
    model_b = ModelBStudentTHuber().fit(
        tr["bp_rp"], tr["g_mag"], tr["hp_mag"], tr["e_hp"], tr["g_snr"], tr["excess_factor"]
    )

    # Load and filter 100 pc target sample
    target_all = load_csv(data_dir / "target_100pc.csv")
    solar = select_solar_analogs(target_all)
    arr = extract_arrays(solar)

    sc_a = model_a.score(arr["bp_rp"], arr["g_mag"], arr["hp_mag"], arr["e_hp"])
    sc_b = model_b.score(
        arr["bp_rp"], arr["g_mag"], arr["hp_mag"], arr["e_hp"], arr["g_snr"], arr["excess_factor"]
    )

    # Identify all stars triggering Model A or Model B
    trig_any_idx = np.where(sc_a["trigger_a"] | sc_b["trigger_b"])[0].tolist()
    trig_both_idx = np.where(sc_a["trigger_a"] & sc_b["trigger_b"])[0].tolist()

    # Evaluate internal Model C first so external SIMBAD/VSX queries run only on internal-clean triggers
    internal_c_all = [ModelCContaminationVeto.evaluate_row(r) for r in solar]
    internal_clean_trig_idx = [i for i in trig_any_idx if internal_c_all[i]["veto_passed"]]

    # Query SIMBAD & VSX for internal-clean triggered stars (and cache for deterministic reruns)
    cache_path = results_dir / "external_veto_cache.json"
    simbad_map: Dict[int, Dict[str, str]] = {}
    vsx_map: Dict[int, Dict[str, str]] = {}
    if query_external and internal_clean_trig_idx:
        hips = [int(solar[i]["hip"]) for i in internal_clean_trig_idx]
        coords = [(int(solar[i]["hip"]), float(solar[i]["ra"]), float(solar[i]["dec"])) for i in internal_clean_trig_idx]
        print(f"[unblind] Querying SIMBAD TAP for {len(hips)} internal-clean triggered stars (out of {len(trig_any_idx)} total triggers)...")
        simbad_map = query_simbad_for_hips(hips)
        print(f"[unblind] Querying AAVSO VSX for {len(coords)} internal-clean triggered stars...")
        vsx_map = query_vsx_near_coords(coords, radius_arcsec=5.0)
        cache_path.write_text(
            json.dumps(
                {
                    "simbad": {str(k): v for k, v in simbad_map.items()},
                    "vsx": {str(k): v for k, v in vsx_map.items()},
                },
                indent=2,
            ),
            encoding="utf-8",
        )
    elif cache_path.exists():
        cached = json.loads(cache_path.read_text(encoding="utf-8"))
        simbad_map = {int(k): v for k, v in cached.get("simbad", {}).items()}
        vsx_map = {int(k): v for k, v in cached.get("vsx", {}).items()}

    internal_pass_count = sum(1 for c in internal_c_all if c["veto_passed"])

    triggered_records: List[Dict[str, object]] = []
    surviving_candidates: List[Dict[str, object]] = []
    vetoed_both: List[Dict[str, object]] = []
    single_model_only: List[Dict[str, object]] = []

    for i in trig_any_idx:
        r = solar[i]
        hip = int(r["hip"])
        c_int = ModelCContaminationVeto.evaluate_row(r)
        c_full = ModelCContaminationVeto.evaluate_row(r, simbad_map.get(hip), vsx_map.get(hip))
        rec = {
            "hip": hip,
            "source_id": str(r["source_id"]),
            "ra": round(float(r["ra"]), 6),
            "dec": round(float(r["dec"]), 6),
            "dist_pc": round(1000.0 / float(r["parallax"]), 2),
            "parallax": round(float(r["parallax"]), 3),
            "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 4),
            "abs_mg": round(float(r["abs_mg"]), 3),
            "bp_rp": round(float(r["bp_rp"]), 4),
            "hpmag": round(float(r["hpmag"]), 4),
            "e_hpmag": round(float(r["e_hpmag"]), 4),
            "hip1_hpmag": round(float(r["hip1_hpmag"]), 4) if np.isfinite(float(r["hip1_hpmag"])) else None,
            "shp": round(float(r["shp"]), 4) if np.isfinite(float(r["shp"])) else None,
            "sep_arcsec": round(float(r["sep_arcsec"]), 4),
            "ruwe": round(float(r["ruwe"]), 3) if np.isfinite(float(r["ruwe"])) else None,
            "non_single_star": int(r["non_single_star"]),
            "phot_variable_flag": str(r["phot_variable_flag"]),
            "hip_nc": int(r["hip_nc"]),
            "hip1_mult_flag": str(r["hip1_mult_flag"]),
            "hip1_comb_mag": str(r["hip1_comb_mag"]),
            "hip1_hvar_type": str(r["hip1_hvar_type"]),
            "hip1_sptype": str(r["hip1_sptype"]),
            "delta_hp_a": round(float(sc_a["delta_hp_a"][i]), 4),
            "z_a": round(float(sc_a["z_a"][i]), 2),
            "trigger_a": bool(sc_a["trigger_a"][i]),
            "delta_hp_b": round(float(sc_b["delta_hp_b"][i]), 4),
            "z_b": round(float(sc_b["z_b"][i]), 2),
            "llr_b": round(float(sc_b["llr_b"][i]), 2),
            "trigger_b": bool(sc_b["trigger_b"][i]),
            "internal_veto_passed": bool(c_int["veto_passed"]),
            "full_veto_passed": bool(c_full["veto_passed"]),
            "veto_reasons": c_full["veto_reasons"],
            "saturation_risk": bool(c_full["saturation_risk"]),
            "simbad": simbad_map.get(hip, {}),
            "vsx": vsx_map.get(hip, {}),
        }
        triggered_records.append(rec)
        if rec["trigger_a"] and rec["trigger_b"]:
            if rec["full_veto_passed"]:
                surviving_candidates.append(rec)
            else:
                vetoed_both.append(rec)
        else:
            single_model_only.append(rec)

    # Sort by delta_hp_a descending
    surviving_candidates.sort(key=lambda x: float(x["delta_hp_a"]), reverse=True)
    vetoed_both.sort(key=lambda x: float(x["delta_hp_a"]), reverse=True)
    single_model_only.sort(key=lambda x: float(x["delta_hp_a"]), reverse=True)

    # Symmetry check: clean brightening outliers (Delta_Hp < -0.05 & z <= -5)
    clean_mask = np.array([ModelCContaminationVeto.evaluate_row(r)["veto_passed"] for r in solar], dtype=bool)
    bright_clean_a = int(np.sum((sc_a["delta_hp_a"] < -0.05) & (sc_a["z_a"] <= -5.0) & clean_mask))
    fading_clean_a = int(np.sum(sc_a["trigger_a"] & clean_mask))
    fading_clean_ab = int(np.sum(sc_a["trigger_a"] & sc_b["trigger_b"] & clean_mask))

    summary = {
        "n_target_100pc_crossmatched": len(target_all),
        "n_solar_analogs_100pc": len(solar),
        "n_solar_analogs_passing_internal_veto_c": internal_pass_count,
        "solar_analog_bulk_stats": {
            "median_delta_hp_a_all": float(np.median(sc_a["delta_hp_a"])),
            "mad_sigma_delta_hp_a_all": float(MAD_TO_SIGMA * np.median(np.abs(sc_a["delta_hp_a"] - np.median(sc_a["delta_hp_a"])))),
            "median_delta_hp_a_clean": float(np.median(sc_a["delta_hp_a"][clean_mask])),
            "mad_sigma_delta_hp_a_clean": float(MAD_TO_SIGMA * np.median(np.abs(sc_a["delta_hp_a"][clean_mask] - np.median(sc_a["delta_hp_a"][clean_mask])))),
            "median_delta_hp_b_clean": float(np.median(sc_b["delta_hp_b"][clean_mask])),
            "mad_sigma_delta_hp_b_clean": float(MAD_TO_SIGMA * np.median(np.abs(sc_b["delta_hp_b"][clean_mask] - np.median(sc_b["delta_hp_b"][clean_mask])))),
        },
        "trigger_counts": {
            "trigger_a_total": int(np.sum(sc_a["trigger_a"])),
            "trigger_b_total": int(np.sum(sc_b["trigger_b"])),
            "trigger_both_ab_total": len(trig_both_idx),
            "trigger_both_ab_internal_veto_passed": fading_clean_ab,
            "surviving_candidates_after_full_veto": len(surviving_candidates),
            "vetoed_both_ab": len(vetoed_both),
            "single_model_only": len(single_model_only),
            "symmetry_check_clean_fading_a": fading_clean_a,
            "symmetry_check_clean_brightening_a": bright_clean_a,
        },
        "surviving_candidates": surviving_candidates,
        "vetoed_both_ab": vetoed_both,
        "single_model_only": single_model_only,
    }

    (results_dir / "unblinded_results.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--no-external", action="store_true", help="Use cached SIMBAD/VSX results if available")
    args = parser.parse_args()

    res = run_unblind(args.data_dir, args.results_dir, query_external=not args.no_external)
    print(json.dumps({k: v for k, v in res.items() if k not in {"vetoed_both_ab", "single_model_only"}}, indent=2))
    print(f"\nSurviving candidates: {len(res['surviving_candidates'])}")
    print(f"Vetoed A+B candidates: {len(res['vetoed_both_ab'])}")


if __name__ == "__main__":
    main()
