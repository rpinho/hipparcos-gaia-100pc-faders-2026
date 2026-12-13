"""Three independent models for Hipparcos-to-Gaia DR3 fading outlier detection.

Sign convention (frozen in FREEZE.md):
    Delta_Hp = Hp_Gaia_synth - Hp_Hip
    Delta_Hp > 0 => star FADED between 1991.25 (Hipparcos) and 2016.0 (Gaia DR3).
    Delta_Hp < 0 => star BRIGHTENED between 1991.25 and 2016.0.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import interpolate, optimize, stats

MAD_TO_SIGMA = 1.482602218505602

# SIMBAD object types indicating known binary, multiple, variable, or YSO contamination
SIMBAD_VETO_OTYPES = {
    "SB*", "EB*", "EB*Algol", "EB*betLyr", "EB*WUMa", "**", "Mul",
    "V*", "BY*", "RS*", "LP*", "Mi*", "Mira", "SR*", "RotV*", "RotV*alf2CVn",
    "Or*", "Y*O", "El*", "Pu*", "Er*", "Fl*", "RC*", "Cep", "RR*", "DS*",
    "dS*", "gD*", "SX*", "bC*", "be*", "Be*", "CV*", "No*", "SN*", "Sy*",
    "Al*", "bL*", "WU*", "Ell", "a2*", "Pe*", "IR*", "C*", "S*", "OH*",
    "TT*", "Ae*", "FU*", "EX*",
}


def riello_c_star(bp_rp: np.ndarray, excess_factor: np.ndarray) -> np.ndarray:
    """Riello et al. (2021, A&A 649, A3) corrected BP/RP flux excess factor C*."""
    c = np.asarray(bp_rp, dtype=float)
    ef = np.asarray(excess_factor, dtype=float)
    poly = np.empty_like(c)
    m1 = c < 0.5
    m2 = (c >= 0.5) & (c < 4.0)
    m3 = c >= 4.0
    poly[m1] = 1.154360 + 0.033772 * c[m1] + 0.032277 * (c[m1] ** 2)
    poly[m2] = (
        1.162004
        + 0.011464 * c[m2]
        + 0.049255 * (c[m2] ** 2)
        - 0.005879 * (c[m2] ** 3)
    )
    poly[m3] = 1.057572 + 0.140537 * c[m3]
    return ef - poly


def riello_sigma_c_star(g_mag: np.ndarray) -> np.ndarray:
    """Riello et al. (2021) 1-sigma scatter of C* as a function of G magnitude."""
    g = np.clip(np.asarray(g_mag, dtype=float), 3.0, 21.0)
    return 0.0059898 + 8.817481e-12 * (g ** 7.618399)


def compute_abs_mg(g_mag: np.ndarray, parallax_mas: np.ndarray) -> np.ndarray:
    """Absolute Gaia G magnitude M_G = G + 5 * log10(parallax_mas / 100)."""
    plx = np.asarray(parallax_mas, dtype=float)
    g = np.asarray(g_mag, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(plx > 0, g + 5.0 * np.log10(plx / 100.0), np.nan)


def select_solar_analogs(rows: List[Dict[str, float]]) -> List[Dict[str, float]]:
    """Exact FREEZE.md Section 3 solar-analog target selection cuts."""
    selected = []
    for r in rows:
        plx = float(r.get("parallax", np.nan))
        plx_snr = float(r.get("parallax_over_error", np.nan))
        g = float(r.get("phot_g_mean_mag", np.nan))
        bp_rp = float(r.get("bp_rp", np.nan))
        hp = float(r.get("hpmag", np.nan))
        g_snr = float(r.get("phot_g_mean_flux_over_error", np.nan))
        bp_snr = float(r.get("phot_bp_mean_flux_over_error", np.nan))
        rp_snr = float(r.get("phot_rp_mean_flux_over_error", np.nan))

        if not (
            np.isfinite(plx)
            and np.isfinite(plx_snr)
            and np.isfinite(g)
            and np.isfinite(bp_rp)
            and np.isfinite(hp)
        ):
            continue
        if plx < 10.0 or plx_snr < 10.0:
            continue
        if not (0.70 <= bp_rp <= 0.95):
            continue
        mg = g + 5.0 * math.log10(plx / 100.0)
        if not (3.80 <= mg <= 5.60):
            continue
        if not (g_snr >= 50.0 and bp_snr >= 20.0 and rp_snr >= 20.0):
            continue
        r_copy = dict(r)
        r_copy["abs_mg"] = mg
        selected.append(r_copy)
    return selected


def select_calibration_standards(
    rows: List[Dict[str, object]]
) -> Tuple[List[Dict[str, object]], List[Dict[str, object]]]:
    """Select strictly disjoint non-variable calibration standards and split 50/50 by HIP parity."""
    train, val = [], []
    for r in rows:
        plx = float(r.get("parallax", np.nan))
        g = float(r.get("phot_g_mean_mag", np.nan))
        bp_rp = float(r.get("bp_rp", np.nan))
        hp = float(r.get("hpmag", np.nan))
        e_hp = float(r.get("e_hpmag", np.nan))
        shp = float(r.get("shp", np.nan))
        ruwe = float(r.get("ruwe", np.nan))
        ef = float(r.get("phot_bp_rp_excess_factor", np.nan))
        nc = int(r.get("hip_nc", 1))
        va = int(r.get("hip_va", 0))
        nss = int(r.get("non_single_star", 0))
        vflag = str(r.get("phot_variable_flag", "")).strip()
        hvar = str(r.get("hip1_hvar_type", "")).strip()
        mflag = str(r.get("hip1_mult_flag", "")).strip()
        comb = str(r.get("hip1_comb_mag", "")).strip()
        hip = int(r.get("hip", 0))

        if not (
            np.isfinite(plx)
            and np.isfinite(g)
            and np.isfinite(bp_rp)
            and np.isfinite(hp)
            and np.isfinite(e_hp)
            and np.isfinite(ruwe)
            and np.isfinite(ef)
        ):
            continue
        if not (3.0 <= plx < 9.5):
            continue
        if not (0.30 <= bp_rp <= 1.60):
            continue
        if not (6.0 <= g <= 10.5):
            continue
        if nc != 1 or va != 0 or nss != 0:
            continue
        if np.isfinite(shp) and shp > 0.02:
            continue
        if ruwe > 1.25:
            continue
        if vflag == "VARIABLE":
            continue
        if hvar not in {"", "C"}:
            continue
        if mflag != "" or comb == "*":
            continue

        if (hip % 2) == 0:
            train.append(r)
        else:
            val.append(r)
    return train, val


# ---------------------------------------------------------------------------
# MODEL A: Robust Spline / Polynomial Color-Transformed Delta Hp Z-Score
# ---------------------------------------------------------------------------
@dataclass
class ModelASplineZ:
    """Iteratively reweighted Huber cubic B-spline + binned empirical MAD scatter."""

    knots: Tuple[float, ...] = (0.50, 0.70, 0.82, 0.95, 1.15, 1.35)
    c_min: float = 0.30
    c_max: float = 1.60
    huber_delta: float = 0.015
    n_iter: int = 8
    spline: Optional[interpolate.LSQUnivariateSpline] = None
    poly_coeffs: Optional[np.ndarray] = None
    color_bins: np.ndarray = field(default_factory=lambda: np.array([0.30, 0.60, 0.75, 0.90, 1.10, 1.35, 1.60]))
    bin_sigmas: Optional[np.ndarray] = None
    global_sigma: float = 0.010

    def fit(self, bp_rp: np.ndarray, g_mag: np.ndarray, hp_mag: np.ndarray, e_hp: np.ndarray) -> "ModelASplineZ":
        c = np.asarray(bp_rp, dtype=float)
        y = np.asarray(hp_mag, dtype=float) - np.asarray(g_mag, dtype=float)
        eh = np.where(np.isfinite(e_hp) & (e_hp > 0), e_hp, 0.002)

        mask = np.isfinite(c) & np.isfinite(y) & (c >= self.c_min) & (c <= self.c_max)
        c, y, eh = c[mask], y[mask], eh[mask]
        order = np.argsort(c)
        c, y, eh = c[order], y[order], eh[order]

        # Keep only interior knots strictly inside data range
        t_knots = [k for k in self.knots if c[0] + 0.02 < k < c[-1] - 0.02]

        # Iteratively reweighted Huber least squares
        w = 1.0 / np.hypot(eh, 0.005)
        spline = None
        for _ in range(self.n_iter):
            spline = interpolate.LSQUnivariateSpline(c, y, t=t_knots, w=w, k=3)
            resid = y - spline(c)
            scale = max(MAD_TO_SIGMA * float(np.median(np.abs(resid - np.median(resid)))), 0.005)
            u = np.abs(resid) / max(self.huber_delta, 1.5 * scale)
            huber_w = np.where(u <= 1.0, 1.0, 1.0 / u)
            w = huber_w / np.hypot(eh, 0.005)

        self.spline = spline
        # Cross-check with 5th-order polynomial using same robust weights
        self.poly_coeffs = np.polyfit(c, y, deg=5, w=w)

        # Compute empirical MAD scatter in color bins
        pred_hp = g_mag[mask][order] + self.spline(c)
        dhp = pred_hp - hp_mag[mask][order]
        self.global_sigma = max(MAD_TO_SIGMA * float(np.median(np.abs(dhp - np.median(dhp)))), 0.004)

        sigmas = []
        for i in range(len(self.color_bins) - 1):
            bm = (c >= self.color_bins[i]) & (c < self.color_bins[i + 1])
            if np.sum(bm) >= 30:
                s = MAD_TO_SIGMA * float(np.median(np.abs(dhp[bm] - np.median(dhp[bm]))))
                sigmas.append(max(s, 0.004))
            else:
                sigmas.append(self.global_sigma)
        self.bin_sigmas = np.array(sigmas, dtype=float)
        return self

    def predict_hp_synth(self, bp_rp: np.ndarray, g_mag: np.ndarray) -> np.ndarray:
        assert self.spline is not None, "ModelA must be fit first"
        c = np.clip(np.asarray(bp_rp, dtype=float), self.c_min, self.c_max)
        return np.asarray(g_mag, dtype=float) + self.spline(c)

    def predict_hp_poly(self, bp_rp: np.ndarray, g_mag: np.ndarray) -> np.ndarray:
        assert self.poly_coeffs is not None, "ModelA must be fit first"
        c = np.clip(np.asarray(bp_rp, dtype=float), self.c_min, self.c_max)
        return np.asarray(g_mag, dtype=float) + np.polyval(self.poly_coeffs, c)

    def score(
        self, bp_rp: np.ndarray, g_mag: np.ndarray, hp_mag: np.ndarray, e_hp: np.ndarray
    ) -> Dict[str, np.ndarray]:
        assert self.spline is not None and self.bin_sigmas is not None
        c = np.asarray(bp_rp, dtype=float)
        g = np.asarray(g_mag, dtype=float)
        hp = np.asarray(hp_mag, dtype=float)
        eh = np.where(np.isfinite(e_hp) & (e_hp > 0), e_hp, 0.002)

        hp_synth = self.predict_hp_synth(c, g)
        hp_poly = self.predict_hp_poly(c, g)
        delta_hp = hp_synth - hp  # > 0 means FADED

        bin_idx = np.clip(np.digitize(c, self.color_bins) - 1, 0, len(self.bin_sigmas) - 1)
        sigma_emp = self.bin_sigmas[bin_idx]
        sigma_tot = np.hypot(sigma_emp, eh)
        z_score = delta_hp / sigma_tot
        triggered = (delta_hp > 0.05) & (z_score >= 5.0)
        return {
            "hp_synth_a": hp_synth,
            "hp_poly_diff_a": hp_synth - hp_poly,
            "delta_hp_a": delta_hp,
            "sigma_a": sigma_tot,
            "z_a": z_score,
            "trigger_a": triggered,
        }


# ---------------------------------------------------------------------------
# MODEL B: Hierarchical Student-t / Huber Multi-Factor Outlier Model
# ---------------------------------------------------------------------------
@dataclass
class ModelBStudentTHuber:
    """Huber multi-factor color/saturation/excess regression + Student-t MLE outlier model."""

    beta: Optional[np.ndarray] = None
    nu: float = 5.0
    sigma_0: float = 0.008
    sigma_col_floor: float = 0.003
    c_min: float = 0.30
    c_max: float = 1.60

    def _design_matrix(self, bp_rp: np.ndarray, g_mag: np.ndarray, c_star: np.ndarray) -> np.ndarray:
        c = np.clip(np.asarray(bp_rp, dtype=float), self.c_min, self.c_max)
        g = np.asarray(g_mag, dtype=float)
        cs = np.where(np.isfinite(c_star), np.clip(c_star, -0.5, 0.5), 0.0)
        g_sat = np.maximum(0.0, 6.5 - g)
        return np.column_stack([np.ones_like(c), c, c**2, c**3, c**4, g_sat, cs])

    def fit(
        self,
        bp_rp: np.ndarray,
        g_mag: np.ndarray,
        hp_mag: np.ndarray,
        e_hp: np.ndarray,
        g_snr: np.ndarray,
        excess_factor: np.ndarray,
    ) -> "ModelBStudentTHuber":
        c = np.asarray(bp_rp, dtype=float)
        g = np.asarray(g_mag, dtype=float)
        hp = np.asarray(hp_mag, dtype=float)
        eh = np.where(np.isfinite(e_hp) & (e_hp > 0), e_hp, 0.002)
        gsnr = np.where(np.isfinite(g_snr) & (g_snr > 1.0), g_snr, 500.0)
        sigma_g = 1.0857362047581294 / gsnr
        cs = riello_c_star(c, excess_factor)

        y = hp - g
        mask = np.isfinite(c) & np.isfinite(g) & np.isfinite(y) & (c >= self.c_min) & (c <= self.c_max)
        X = self._design_matrix(c[mask], g[mask], cs[mask])
        ym = y[mask]
        ehm = eh[mask]
        sgm = sigma_g[mask]

        # Step 1: Huber regression with light L2 regularization on saturation/C* terms
        reg = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.01, 0.01])

        def resid_fn(beta: np.ndarray) -> np.ndarray:
            r = np.einsum("ij,j->i", X, beta) - ym
            return np.concatenate([r, np.sqrt(reg) * beta])

        beta0, *_ = np.linalg.lstsq(X, ym, rcond=None)
        res = optimize.least_squares(resid_fn, beta0, loss="huber", f_scale=0.015)
        self.beta = res.x

        # Step 2: Fit Student-t (nu, sigma_0) by exact MLE on training residuals
        # Delta_Hp = (G + X @ beta) - Hp = -(Hp - G - X @ beta) = X @ beta - y
        dhp = np.einsum("ij,j->i", X, self.beta) - ym
        var_known = ehm**2 + sgm**2

        def neg_log_lik(params: np.ndarray) -> float:
            log_nu, log_s0 = params
            nu = math.exp(log_nu) + 2.05
            s0 = math.exp(log_s0)
            scale = np.sqrt(s0**2 + var_known)
            ll = stats.t.logpdf(dhp, df=nu, loc=0.0, scale=scale)
            return float(-np.sum(ll))

        opt = optimize.minimize(
            neg_log_lik,
            x0=np.array([math.log(5.0), math.log(0.008)]),
            bounds=[(math.log(0.5), math.log(80.0)), (math.log(0.001), math.log(0.05))],
            method="L-BFGS-B",
        )
        self.nu = math.exp(float(opt.x[0])) + 2.05
        self.sigma_0 = math.exp(float(opt.x[1]))
        return self

    def score(
        self,
        bp_rp: np.ndarray,
        g_mag: np.ndarray,
        hp_mag: np.ndarray,
        e_hp: np.ndarray,
        g_snr: np.ndarray,
        excess_factor: np.ndarray,
    ) -> Dict[str, np.ndarray]:
        assert self.beta is not None, "ModelB must be fit first"
        c = np.asarray(bp_rp, dtype=float)
        g = np.asarray(g_mag, dtype=float)
        hp = np.asarray(hp_mag, dtype=float)
        eh = np.where(np.isfinite(e_hp) & (e_hp > 0), e_hp, 0.002)
        gsnr = np.where(np.isfinite(g_snr) & (g_snr > 1.0), g_snr, 500.0)
        sigma_g = 1.0857362047581294 / gsnr
        cs = riello_c_star(c, excess_factor)

        X = self._design_matrix(c, g, cs)
        hp_synth = g + np.einsum("ij,j->i", X, self.beta)
        delta_hp = hp_synth - hp  # > 0 means FADED

        sigma_sat = 0.025 * np.maximum(0.0, 6.0 - g)
        # Mild extra color-term uncertainty outside core calibration range
        sigma_col = self.sigma_col_floor + 0.005 * np.maximum(0.0, np.abs(c - 0.85) - 0.50)
        sigma_tot = np.sqrt(self.sigma_0**2 + eh**2 + sigma_sat**2 + sigma_col**2 + sigma_g**2)

        t_stat = delta_hp / sigma_tot
        # Upper-tail p-value P(T > t_stat) under Student-t(nu)
        p_val = stats.t.sf(t_stat, df=self.nu)
        # Equivalent Gaussian z-score (use logsf for extreme tails!)
        log_p = stats.t.logsf(t_stat, df=self.nu)
        z_equiv = np.where(
            p_val > 1e-15,
            stats.norm.isf(np.clip(p_val, 1e-300, 1.0 - 1e-15)),
            np.sqrt(np.maximum(0.0, -2.0 * log_p - np.log(2.0 * math.pi * np.maximum(1.0, -2.0 * log_p)))),
        )
        # Log-likelihood ratio: fading shift mu=0.05 vs null mu=0.0
        ll_alt = stats.t.logpdf(delta_hp, df=self.nu, loc=0.05, scale=sigma_tot)
        ll_null = stats.t.logpdf(delta_hp, df=self.nu, loc=0.0, scale=sigma_tot)
        llr = ll_alt - ll_null

        triggered = (delta_hp > 0.05) & (z_equiv >= 3.0) & (llr > 0.0)
        return {
            "hp_synth_b": hp_synth,
            "delta_hp_b": delta_hp,
            "sigma_b": sigma_tot,
            "t_stat_b": t_stat,
            "p_val_b": p_val,
            "z_b": z_equiv,
            "llr_b": llr,
            "trigger_b": triggered,
        }


# ---------------------------------------------------------------------------
# MODEL C: Astrometric, Photometric & Catalog Contamination Veto
# ---------------------------------------------------------------------------
class ModelCContaminationVeto:
    """Strictly independent physical/catalog contamination veto (uses NO Delta_Hp)."""

    @staticmethod
    def evaluate_row(
        row: Dict[str, object],
        simbad_info: Optional[Dict[str, str]] = None,
        vsx_info: Optional[Dict[str, str]] = None,
    ) -> Dict[str, object]:
        reasons: List[str] = []

        g = float(row.get("phot_g_mean_mag", np.nan))
        bp_rp = float(row.get("bp_rp", np.nan))
        ef = float(row.get("phot_bp_rp_excess_factor", np.nan))
        ruwe = float(row.get("ruwe", np.nan))
        nss = int(row.get("non_single_star", 0))
        vflag = str(row.get("phot_variable_flag", "")).strip()
        ipd_mp = float(row.get("ipd_frac_multi_peak", np.nan))
        ipd_ha = float(row.get("ipd_gof_harmonic_amplitude", np.nan))

        hip_nc = int(row.get("hip_nc", 1))
        hip_va = int(row.get("hip_va", 0))
        hip_shp = float(row.get("shp", np.nan))
        hip_f2 = float(row.get("hip_f2", np.nan))
        hvar = str(row.get("hip1_hvar_type", "")).strip()
        mflag = str(row.get("hip1_mult_flag", "")).strip()
        comb = str(row.get("hip1_comb_mag", "")).strip()

        # 1. Gaia astrometric multiplicity / binary indicators
        if np.isfinite(ruwe) and ruwe > 1.4:
            reasons.append(f"GAIA_RUWE>{1.4}({ruwe:.2f})")
        if nss != 0:
            reasons.append(f"GAIA_NSS({nss})")
        if np.isfinite(ipd_mp) and ipd_mp > 2.0:
            reasons.append(f"GAIA_IPD_MULTI_PEAK({ipd_mp:.0f})")
        if np.isfinite(ipd_ha) and ipd_ha > 0.1:
            reasons.append(f"GAIA_IPD_HARM_AMP({ipd_ha:.3f})")

        # 2. Gaia photometric blend / variability / saturation
        if np.isfinite(bp_rp) and np.isfinite(ef) and np.isfinite(g):
            c_star = float(riello_c_star(np.array([bp_rp]), np.array([ef]))[0])
            sig_c = float(riello_sigma_c_star(np.array([g]))[0])
            if abs(c_star) > 3.0 * sig_c:
                reasons.append(f"GAIA_CSTAR_EXCESS({c_star:+.4f}>{3*sig_c:.4f})")
        if vflag == "VARIABLE":
            reasons.append("GAIA_VARIABLE")
        saturation_risk = bool(np.isfinite(g) and g < 6.0)
        if saturation_risk:
            reasons.append(f"GAIA_SATURATION_G<6({g:.2f})")

        # 3. Hipparcos multiplicity & variability
        if hip_nc != 1:
            reasons.append(f"HIP2_NC({hip_nc})")
        if mflag in {"C", "G", "O", "V", "X"}:
            reasons.append(f"HIP1_MULT({mflag})")
        if comb == "*":
            reasons.append("HIP1_COMBMAG")
        if hvar in {"P", "D", "M", "U"}:
            reasons.append(f"HIP1_HVAR({hvar})")
        if hip_va != 0:
            reasons.append(f"HIP2_VA({hip_va})")
        if np.isfinite(hip_shp) and hip_shp > 0.05:
            reasons.append(f"HIP2_SHP({hip_shp:.3f})")
        if np.isfinite(hip_f2) and hip_f2 > 5.0:
            reasons.append(f"HIP2_F2({hip_f2:.2f})")

        # 4. External catalogs (SIMBAD & VSX)
        if simbad_info:
            otypes = set()
            if simbad_info.get("otype"):
                otypes.add(simbad_info["otype"].strip())
            if simbad_info.get("all_otypes"):
                for ot in simbad_info["all_otypes"].split("|"):
                    if ot.strip():
                        otypes.add(ot.strip())
            hit = sorted(otypes.intersection(SIMBAD_VETO_OTYPES))
            if hit:
                reasons.append(f"SIMBAD_OTYPE({'/'.join(hit)})")
        if vsx_info:
            vtype = vsx_info.get("Type", "VAR")
            vname = vsx_info.get("Name", "")
            reasons.append(f"VSX_MATCH({vname}:{vtype})")

        return {
            "veto_passed": len(reasons) == 0,
            "veto_reasons": reasons,
            "saturation_risk": saturation_risk,
        }
