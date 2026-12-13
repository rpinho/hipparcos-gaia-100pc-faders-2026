"""Pre-unblinding calibration, synthetic injection swarm, null swarm, LPV recovery, and assumption diagnostics.

Strictly uses ONLY disjoint calibration_shell.csv (3.0 <= plx < 9.5 mas) and lpv_positives.csv (plx < 9.5 mas).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from src.models import (
    MAD_TO_SIGMA,
    ModelASplineZ,
    ModelBStudentTHuber,
    ModelCContaminationVeto,
    select_calibration_standards,
)


def load_csv(path: Path) -> List[Dict[str, object]]:
    """Load a CSV with numeric parsing for known float/int columns."""
    int_cols = {"hip", "hip_nc", "hip_sn", "hip_va", "hip1_o_hpmag", "non_single_star"}
    str_cols = {
        "source_id",
        "hip1_hvar_type",
        "hip1_mult_flag",
        "hip1_comb_mag",
        "hip1_qual",
        "hip1_ccdm",
        "hip1_sptype",
        "phot_variable_flag",
    }
    rows: List[Dict[str, object]] = []
    with path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for r in reader:
            out: Dict[str, object] = {}
            for k, v in r.items():
                if k in str_cols:
                    out[k] = (v or "").strip()
                elif k in int_cols:
                    try:
                        out[k] = int(float(v)) if v not in {None, "", "nan", "NaN"} else 0
                    except ValueError:
                        out[k] = 0
                else:
                    try:
                        out[k] = float(v) if v not in {None, "", "nan", "NaN"} else float("nan")
                    except ValueError:
                        out[k] = float("nan")
            rows.append(out)
    return rows


def extract_arrays(rows: List[Dict[str, object]]) -> Dict[str, np.ndarray]:
    return {
        "bp_rp": np.array([float(r["bp_rp"]) for r in rows], dtype=float),
        "g_mag": np.array([float(r["phot_g_mean_mag"]) for r in rows], dtype=float),
        "hp_mag": np.array([float(r["hpmag"]) for r in rows], dtype=float),
        "e_hp": np.array([float(r["e_hpmag"]) for r in rows], dtype=float),
        "g_snr": np.array([float(r["phot_g_mean_flux_over_error"]) for r in rows], dtype=float),
        "excess_factor": np.array([float(r["phot_bp_rp_excess_factor"]) for r in rows], dtype=float),
        "shp": np.array([float(r["shp"]) for r in rows], dtype=float),
        "mh": np.array([float(r["mh_gspphot"]) for r in rows], dtype=float),
        "bv": np.array([float(r["hip_bv"]) for r in rows], dtype=float),
        "ruwe": np.array([float(r["ruwe"]) for r in rows], dtype=float),
    }


def run_controls(
    data_dir: Path,
    results_dir: Path,
    n_injections: int = 3000,
    n_nulls: int = 3000,
    seed: int = 20261213,
) -> Dict[str, object]:
    results_dir.mkdir(parents=True, exist_ok=True)
    cal_rows = load_csv(data_dir / "calibration_shell.csv")
    lpv_rows = load_csv(data_dir / "lpv_positives.csv")

    # Sanity check: NO 100 pc stars in calibration or LPV files!
    for r in cal_rows:
        assert float(r["parallax"]) < 9.5, f"Blinding violation in calibration_shell: HIP {r['hip']}"
    for r in lpv_rows:
        plx = float(r["parallax"])
        assert (not np.isfinite(plx)) or plx < 9.5, f"Blinding violation in lpv_positives: HIP {r['hip']}"

    train_std, val_std = select_calibration_standards(cal_rows)
    assert len(train_std) >= 500, f"Too few training standards: {len(train_std)}"
    assert len(val_std) >= 500, f"Too few validation standards: {len(val_std)}"

    tr = extract_arrays(train_std)
    va = extract_arrays(val_std)

    # Fit Models A and B strictly on Training Standards
    model_a = ModelASplineZ().fit(tr["bp_rp"], tr["g_mag"], tr["hp_mag"], tr["e_hp"])
    model_b = ModelBStudentTHuber().fit(
        tr["bp_rp"], tr["g_mag"], tr["hp_mag"], tr["e_hp"], tr["g_snr"], tr["excess_factor"]
    )

    # Evaluate on Held-Out Validation Standards
    sc_a_val = model_a.score(va["bp_rp"], va["g_mag"], va["hp_mag"], va["e_hp"])
    sc_b_val = model_b.score(
        va["bp_rp"], va["g_mag"], va["hp_mag"], va["e_hp"], va["g_snr"], va["excess_factor"]
    )
    veto_val = np.array([ModelCContaminationVeto.evaluate_row(r)["veto_passed"] for r in val_std], dtype=bool)

    solar_mask_val = (va["bp_rp"] >= 0.70) & (va["bp_rp"] <= 0.95)
    cal_metrics = {
        "n_train_std": len(train_std),
        "n_val_std": len(val_std),
        "n_val_std_solar_color": int(np.sum(solar_mask_val)),
        "model_a_val_median_all": float(np.median(sc_a_val["delta_hp_a"])),
        "model_a_val_mad_sigma_all": float(MAD_TO_SIGMA * np.median(np.abs(sc_a_val["delta_hp_a"] - np.median(sc_a_val["delta_hp_a"])))),
        "model_a_val_median_solar": float(np.median(sc_a_val["delta_hp_a"][solar_mask_val])),
        "model_a_val_mad_sigma_solar": float(MAD_TO_SIGMA * np.median(np.abs(sc_a_val["delta_hp_a"][solar_mask_val] - np.median(sc_a_val["delta_hp_a"][solar_mask_val])))),
        "model_a_spline_vs_poly_max_abs_diff_solar": float(np.max(np.abs(sc_a_val["hp_poly_diff_a"][solar_mask_val]))),
        "model_b_nu": float(model_b.nu),
        "model_b_sigma_0": float(model_b.sigma_0),
        "model_b_val_median_all": float(np.median(sc_b_val["delta_hp_b"])),
        "model_b_val_mad_sigma_all": float(MAD_TO_SIGMA * np.median(np.abs(sc_b_val["delta_hp_b"] - np.median(sc_b_val["delta_hp_b"])))),
        "model_b_val_median_solar": float(np.median(sc_b_val["delta_hp_b"][solar_mask_val])),
        "model_b_val_mad_sigma_solar": float(MAD_TO_SIGMA * np.median(np.abs(sc_b_val["delta_hp_b"][solar_mask_val] - np.median(sc_b_val["delta_hp_b"][solar_mask_val])))),
        "val_clean_veto_pass_frac": float(np.mean(veto_val)),
    }

    # Real Held-Out Standard Null FPR
    fp_a_val = sc_a_val["trigger_a"] & veto_val
    fp_b_val = sc_b_val["trigger_b"] & veto_val
    fp_ab_val = fp_a_val & fp_b_val
    bright_a_val = (sc_a_val["delta_hp_a"] < -0.05) & (sc_a_val["z_a"] <= -5.0) & veto_val
    n_clean_val = int(np.sum(veto_val))

    # -----------------------------------------------------------------------
    # Swarm 1: >=2,000 (default 3,000) Synthetic Slow-Fading Injections (0.03-0.50 mag)
    # Drawn from real clean solar-color held-out validation standards!
    # -----------------------------------------------------------------------
    rng = np.random.default_rng(seed)
    clean_solar_idx = np.where(solar_mask_val & veto_val)[0]
    if len(clean_solar_idx) < 200:
        clean_solar_idx = np.where(veto_val)[0]

    inj_idx = rng.choice(clean_solar_idx, size=n_injections, replace=True)
    # Stratified injection amplitudes across [0.03, 0.50]:
    # 20% in [0.03, 0.04], 15% in [0.04, 0.06], 30% in [0.06, 0.10], 35% in [0.10, 0.50]
    n1 = int(0.20 * n_injections)
    n2 = int(0.15 * n_injections)
    n3 = int(0.30 * n_injections)
    n4 = n_injections - n1 - n2 - n3
    inj_amp = np.concatenate([
        rng.uniform(0.03, 0.04, size=n1),
        rng.uniform(0.04, 0.06, size=n2),
        rng.uniform(0.06, 0.10, size=n3),
        rng.uniform(0.10, 0.50, size=n4),
    ])
    rng.shuffle(inj_amp)

    # Inject fading: star faded by inj_amp between 1991 (Hip) and 2016 (Gaia),
    # so Gaia G (and BP, RP equally for achromatic fading) got FAINTER by +inj_amp!
    inj_g = va["g_mag"][inj_idx] + inj_amp
    inj_a = model_a.score(va["bp_rp"][inj_idx], inj_g, va["hp_mag"][inj_idx], va["e_hp"][inj_idx])
    inj_b = model_b.score(
        va["bp_rp"][inj_idx],
        inj_g,
        va["hp_mag"][inj_idx],
        va["e_hp"][inj_idx],
        va["g_snr"][inj_idx],
        va["excess_factor"][inj_idx],
    )

    def _recall_bin(lo: float, hi: float) -> Dict[str, float]:
        m = (inj_amp >= lo) & (inj_amp < hi)
        return {
            "n": int(np.sum(m)),
            "recall_a": float(np.mean(inj_a["trigger_a"][m])),
            "recall_b": float(np.mean(inj_b["trigger_b"][m])),
            "recall_ab": float(np.mean(inj_a["trigger_a"][m] & inj_b["trigger_b"][m])),
            "median_dhp_recovery_err_a": float(np.median(inj_a["delta_hp_a"][m] - inj_amp[m])),
            "median_dhp_recovery_err_b": float(np.median(inj_b["delta_hp_b"][m] - inj_amp[m])),
        }

    injection_metrics = {
        "n_injections": n_injections,
        "sub_threshold_0.03_0.04": _recall_bin(0.03, 0.04),
        "boundary_0.04_0.06": _recall_bin(0.04, 0.06),
        "moderate_0.06_0.10": _recall_bin(0.06, 0.10),
        "strong_0.10_0.50": _recall_bin(0.10, 0.50),
    }

    # -----------------------------------------------------------------------
    # Swarm 2: >=2,000 (default 3,000) Scrambled / Bootstrap Null Controls
    # -----------------------------------------------------------------------
    # Bootstrap residuals from clean held-out validation standards + random sign flips
    # to test null FPR with zero true fading signal.
    clean_val_idx = np.where(veto_val)[0]
    null_base_idx = rng.choice(clean_val_idx, size=n_nulls, replace=True)
    # Scrambled residual null: take a random star's empirical residual from another clean star
    resid_pool_a = sc_a_val["delta_hp_a"][clean_val_idx]
    null_resid = rng.choice(resid_pool_a, size=n_nulls, replace=True) * rng.choice([-1.0, 1.0], size=n_nulls)
    # Construct synthetic null Hp = Hp_synth_A - null_resid (so true Delta_Hp = null_resid)
    null_hp = sc_a_val["hp_synth_a"][null_base_idx] - null_resid
    null_a = model_a.score(va["bp_rp"][null_base_idx], va["g_mag"][null_base_idx], null_hp, va["e_hp"][null_base_idx])
    null_b = model_b.score(
        va["bp_rp"][null_base_idx],
        va["g_mag"][null_base_idx],
        null_hp,
        va["e_hp"][null_base_idx],
        va["g_snr"][null_base_idx],
        va["excess_factor"][null_base_idx],
    )

    null_metrics = {
        "n_real_clean_val_standards": n_clean_val,
        "real_val_fp_a": int(np.sum(fp_a_val)),
        "real_val_fp_b": int(np.sum(fp_b_val)),
        "real_val_fp_ab": int(np.sum(fp_ab_val)),
        "real_val_fpr_ab": float(np.sum(fp_ab_val) / max(1, n_clean_val)),
        "real_val_brightening_sym_a": int(np.sum(bright_a_val)),
        "n_scrambled_nulls": n_nulls,
        "scrambled_fp_a": int(np.sum(null_a["trigger_a"])),
        "scrambled_fp_b": int(np.sum(null_b["trigger_b"])),
        "scrambled_fp_ab": int(np.sum(null_a["trigger_a"] & null_b["trigger_b"])),
        "scrambled_fpr_ab": float(np.mean(null_a["trigger_a"] & null_b["trigger_b"])),
    }

    # -----------------------------------------------------------------------
    # Swarm 3: Known LPV / High-Amplitude Variable Positive Controls
    # -----------------------------------------------------------------------
    # Keep LPVs with finite photometry inside a reasonable color bracket
    lpv_valid = [
        r for r in lpv_rows
        if np.isfinite(float(r["bp_rp"]))
        and np.isfinite(float(r["phot_g_mean_mag"]))
        and np.isfinite(float(r["hpmag"]))
        and float(r["shp"]) >= 0.15
    ]
    lpv_arr = extract_arrays(lpv_valid)
    lpv_a = model_a.score(lpv_arr["bp_rp"], lpv_arr["g_mag"], lpv_arr["hp_mag"], lpv_arr["e_hp"])
    lpv_b = model_b.score(
        lpv_arr["bp_rp"], lpv_arr["g_mag"], lpv_arr["hp_mag"], lpv_arr["e_hp"],
        lpv_arr["g_snr"], lpv_arr["excess_factor"],
    )
    lpv_veto_passed = np.array([ModelCContaminationVeto.evaluate_row(r)["veto_passed"] for r in lpv_valid], dtype=bool)

    # For LPVs, random phase sampling between 1991 and 2016 yields both positive (faded) and negative (brightened) excursions.
    # Evaluate both against the non-variable calibration floor (global_sigma / sigma_0) and against pulsation-inflated e_Hpmag.
    lpv_excursion_a = (np.abs(lpv_a["delta_hp_a"]) > 0.05) & (np.abs(lpv_a["delta_hp_a"]) / model_a.global_sigma >= 5.0)
    lpv_excursion_b = (np.abs(lpv_b["delta_hp_b"]) > 0.05) & (np.abs(lpv_b["delta_hp_b"]) / max(model_b.sigma_0, 0.004) >= 5.0)
    lpv_strict_ehp_a = (np.abs(lpv_a["delta_hp_a"]) > 0.05) & (np.abs(lpv_a["z_a"]) >= 5.0)
    lpv_strict_ehp_b = (np.abs(lpv_b["delta_hp_b"]) > 0.05) & (np.abs(lpv_b["t_stat_b"]) >= 5.0)
    lpv_faded_a = lpv_a["trigger_a"]
    lpv_faded_b = lpv_b["trigger_b"]

    lpv_metrics = {
        "n_lpv_high_amp_shp_ge_0.15": len(lpv_valid),
        "lpv_abs_excursion_recovery_a": float(np.mean(lpv_excursion_a)) if lpv_valid else 0.0,
        "lpv_abs_excursion_recovery_b": float(np.mean(lpv_excursion_b)) if lpv_valid else 0.0,
        "lpv_strict_ehp_z_recovery_a": float(np.mean(lpv_strict_ehp_a)) if lpv_valid else 0.0,
        "lpv_strict_ehp_z_recovery_b": float(np.mean(lpv_strict_ehp_b)) if lpv_valid else 0.0,
        "lpv_faded_positive_a_count": int(np.sum(lpv_faded_a)),
        "lpv_faded_positive_b_count": int(np.sum(lpv_faded_b)),
        "lpv_median_abs_dhp_a": float(np.median(np.abs(lpv_a["delta_hp_a"]))) if lpv_valid else 0.0,
        "lpv_model_c_veto_rate": float(1.0 - np.mean(lpv_veto_passed)) if lpv_valid else 0.0,
    }

    # -----------------------------------------------------------------------
    # Assumption Diagnostics (strictly on disjoint calibration_shell.csv!)
    # -----------------------------------------------------------------------
    cal_all = extract_arrays(cal_rows)
    sc_a_all = model_a.score(cal_all["bp_rp"], cal_all["g_mag"], cal_all["hp_mag"], cal_all["e_hp"])
    sc_b_all = model_b.score(
        cal_all["bp_rp"], cal_all["g_mag"], cal_all["hp_mag"], cal_all["e_hp"],
        cal_all["g_snr"], cal_all["excess_factor"],
    )

    # 1. Gaia bright-star G < 6.0 saturation bias (clean non-variable bright stars vs unsaturated)
    in_color = (cal_all["bp_rp"] >= 0.30) & (cal_all["bp_rp"] <= 1.60)
    single_nonvar = np.array([
        (int(r["hip_nc"]) == 1)
        and (int(r["hip_va"]) == 0)
        and (str(r["hip1_mult_flag"]) == "")
        and (str(r["hip1_comb_mag"]) != "*")
        and (str(r["phot_variable_flag"]) != "VARIABLE")
        and (float(r["ruwe"]) <= 1.25 if np.isfinite(float(r["ruwe"])) else False)
        for r in cal_rows
    ], dtype=bool)

    sat_bins = {}
    for label, glo, ghi in [("G<5.0", 0.0, 5.0), ("5.0<=G<6.0", 5.0, 6.0), ("6.0<=G<8.0", 6.0, 8.0), ("8.0<=G<=10.5", 8.0, 10.5)]:
        m = in_color & single_nonvar & (cal_all["g_mag"] >= glo) & (cal_all["g_mag"] < ghi)
        dhp_a = sc_a_all["delta_hp_a"][m]
        dhp_b = sc_b_all["delta_hp_b"][m]
        sat_bins[label] = {
            "n": int(np.sum(m)),
            "median_dhp_a": float(np.median(dhp_a)) if np.sum(m) > 0 else float("nan"),
            "mad_sigma_a": float(MAD_TO_SIGMA * np.median(np.abs(dhp_a - np.median(dhp_a)))) if np.sum(m) > 0 else float("nan"),
            "frac_gt_0.05_a": float(np.mean(dhp_a > 0.05)) if np.sum(m) > 0 else float("nan"),
            "median_dhp_b": float(np.median(dhp_b)) if np.sum(m) > 0 else float("nan"),
            "frac_trigger_b": float(np.mean(sc_b_all["trigger_b"][m])) if np.sum(m) > 0 else float("nan"),
        }

    # 2. Hipparcos blended-binary epoch-photometry bias
    is_hip_binary = np.array([
        (int(r["hip_nc"]) > 1)
        or (str(r["hip1_mult_flag"]) in {"C", "G", "O", "V", "X"})
        or (str(r["hip1_comb_mag"]) == "*")
        for r in cal_rows
    ], dtype=bool)
    unsat = (cal_all["g_mag"] >= 6.0) & (cal_all["g_mag"] <= 10.5) & in_color
    m_bin = unsat & is_hip_binary
    m_sin = unsat & single_nonvar
    binary_diag = {
        "n_hip_binaries": int(np.sum(m_bin)),
        "hip_binaries_frac_dhp_gt_0.05_a": float(np.mean(sc_a_all["delta_hp_a"][m_bin] > 0.05)),
        "hip_binaries_frac_dhp_gt_0.15_a": float(np.mean(sc_a_all["delta_hp_a"][m_bin] > 0.15)),
        "hip_binaries_frac_dhp_lt_neg0.05_a": float(np.mean(sc_a_all["delta_hp_a"][m_bin] < -0.05)),
        "hip_binaries_median_dhp_a": float(np.median(sc_a_all["delta_hp_a"][m_bin])),
        "hip_binaries_p95_dhp_a": float(np.percentile(sc_a_all["delta_hp_a"][m_bin], 95)),
        "clean_singles_frac_dhp_gt_0.05_a": float(np.mean(sc_a_all["delta_hp_a"][m_sin] > 0.05)),
        "clean_singles_p95_dhp_a": float(np.percentile(sc_a_all["delta_hp_a"][m_sin], 95)),
    }

    # 3. Metallicity [Fe/H] and B-V color-transformation systematic drift (in solar-analog color range)
    m_mh = solar_mask_val & veto_val & np.isfinite(va["mh"])
    mh_vals = va["mh"][m_mh]
    dhp_mh = sc_a_val["delta_hp_a"][m_mh]
    if len(mh_vals) >= 20:
        mh_slope, mh_intercept = np.polyfit(mh_vals, dhp_mh, 1)
        mh_corr = float(np.corrcoef(mh_vals, dhp_mh)[0, 1])
    else:
        mh_slope, mh_intercept, mh_corr = float("nan"), float("nan"), float("nan")

    m_bv = solar_mask_val & veto_val & np.isfinite(va["bv"])
    bv_vals = va["bv"][m_bv]
    dhp_bv = sc_a_val["delta_hp_a"][m_bv]
    if len(bv_vals) >= 20:
        bv_slope, _ = np.polyfit(bv_vals, dhp_bv, 1)
        bv_corr = float(np.corrcoef(bv_vals, dhp_bv)[0, 1])
    else:
        bv_slope, bv_corr = float("nan"), float("nan")

    drift_diag = {
        "n_solar_val_with_mh": int(np.sum(m_mh)),
        "mh_slope_mag_per_dex": float(mh_slope),
        "mh_pearson_r": float(mh_corr),
        "mh_shift_across_1dex_mag": float(abs(mh_slope) * 1.0),
        "n_solar_val_with_bv": int(np.sum(m_bv)),
        "bv_slope_mag_per_mag": float(bv_slope),
        "bv_pearson_r": float(bv_corr),
    }

    # -----------------------------------------------------------------------
    # Enforce ALL Pre-Unblinding Pass Gates (FREEZE.md Section 6)
    # -----------------------------------------------------------------------
    gates = {
        "gate1_cal_bias_a_solar_lt_0.003": abs(cal_metrics["model_a_val_median_solar"]) < 0.003,
        "gate1_cal_bias_b_solar_lt_0.003": abs(cal_metrics["model_b_val_median_solar"]) < 0.003,
        "gate1_cal_scatter_a_solar_lt_0.015": cal_metrics["model_a_val_mad_sigma_solar"] < 0.015,
        "gate1_cal_scatter_b_solar_lt_0.015": cal_metrics["model_b_val_mad_sigma_solar"] < 0.015,
        "gate2_inj_mod_recall_a_ge_0.85": injection_metrics["moderate_0.06_0.10"]["recall_a"] >= 0.85,
        "gate2_inj_mod_recall_b_ge_0.85": injection_metrics["moderate_0.06_0.10"]["recall_b"] >= 0.85,
        "gate2_inj_strong_recall_a_ge_0.98": injection_metrics["strong_0.10_0.50"]["recall_a"] >= 0.98,
        "gate2_inj_strong_recall_b_ge_0.98": injection_metrics["strong_0.10_0.50"]["recall_b"] >= 0.98,
        "gate2_inj_subthresh_fpr_a_lt_0.05": injection_metrics["sub_threshold_0.03_0.04"]["recall_a"] < 0.05,
        "gate2_inj_subthresh_fpr_b_lt_0.05": injection_metrics["sub_threshold_0.03_0.04"]["recall_b"] < 0.05,
        "gate3_real_val_fpr_ab_lt_0.002": null_metrics["real_val_fpr_ab"] < 0.002,
        "gate3_scrambled_null_fpr_ab_lt_0.002": null_metrics["scrambled_fpr_ab"] < 0.002,
        "gate4_lpv_recovery_a_ge_0.70": lpv_metrics["lpv_abs_excursion_recovery_a"] >= 0.70,
        "gate4_lpv_recovery_b_ge_0.70": lpv_metrics["lpv_abs_excursion_recovery_b"] >= 0.70,
        "gate4_lpv_veto_c_ge_0.90": lpv_metrics["lpv_model_c_veto_rate"] >= 0.90,
    }
    all_passed = all(gates.values())

    summary = {
        "ALL_GATES_PASSED": all_passed,
        "gates": gates,
        "calibration_metrics": cal_metrics,
        "injection_metrics": injection_metrics,
        "null_metrics": null_metrics,
        "lpv_metrics": lpv_metrics,
        "assumption_diagnostics": {
            "saturation_bins": sat_bins,
            "hipparcos_blended_binaries": binary_diag,
            "metallicity_and_bv_drift": drift_diag,
        },
        "model_a_params": {
            "knots": list(model_a.knots),
            "color_bins": model_a.color_bins.tolist(),
            "bin_sigmas": model_a.bin_sigmas.tolist() if model_a.bin_sigmas is not None else [],
            "global_sigma": float(model_a.global_sigma),
            "poly_coeffs": model_a.poly_coeffs.tolist() if model_a.poly_coeffs is not None else [],
        },
        "model_b_params": {
            "beta": model_b.beta.tolist() if model_b.beta is not None else [],
            "nu": float(model_b.nu),
            "sigma_0": float(model_b.sigma_0),
        },
    }

    (results_dir / "controls_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--n-injections", type=int, default=3000)
    parser.add_argument("--n-nulls", type=int, default=3000)
    parser.add_argument("--seed", type=int, default=20261213)
    args = parser.parse_args()

    summary = run_controls(args.data_dir, args.results_dir, args.n_injections, args.n_nulls, args.seed)
    print(json.dumps(summary, indent=2))
    if not summary["ALL_GATES_PASSED"]:
        failed = [k for k, v in summary["gates"].items() if not v]
        raise SystemExit(f"PRE-UNBLINDING GATES FAILED: {failed}")


if __name__ == "__main__":
    main()
