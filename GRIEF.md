# GRIEF.md — Adversarial Referee Audit & R1 Revision Disclosures
**Lane:** `alien_hipparcos_gaia_faders`
**Date:** 2026-12-13 UTC
**Reproducible Audit Script:** `src/grief_audit.py` $\to$ `results/grief_audit.json`
**Referee Stance:** Hostile, zero-charity audit of the unblinded 100 pc solar-analog search.

---

## 1. Fatal Refutation of the Two Frozen-Pipeline Survivors (HIP 88739 & HIP 88650)

The frozen `FREEZE.md` pipeline (Model A + Model B + Model C, including SIMBAD & AAVSO VSX) returned **2 surviving candidates** out of 5,837 solar analogs within 100 pc (3,350 passing internal Model C, `57.39%` retention):
- **HIP 88739 (HD 165409, G3V, $d = 98.6\text{ pc}$, $G = 9.500$):** $\Delta H_{p,A} = +0.0577\text{ mag}$ ($z_A = 10.34$), $\Delta H_{p,B} = +0.0532\text{ mag}$ ($z_B = 3.05$).
- **HIP 88650 (HD 165155, G8V, $d = 63.4\text{ pc}$, $G = 9.221$):** $\Delta H_{p,A} = +0.0519\text{ mag}$ ($z_A = 10.87$), $\Delta H_{p,B} = +0.0541\text{ mag}$ ($z_B = 3.12$).

**Adversarial Referee Verdict: BOTH ARE GALACTIC-BULGE CROWDING ARTIFACTS, NOT INTRINSIC FADERS.**

Four independent lines of quantitative evidence (reproduced programmatically by `src/grief_audit.py`) refute both candidates:
1. **Impossible Sky Clustering (Galactic Bulge / Baade's Window):** Out of 3,350 clean solar analogs distributed across the entire $4\pi$ sky, the ONLY two survivors sit $3.6^\circ$ apart in the densest optical star-cloud on the sky:
   - HIP 88739: $(l, b) = (+4.66^\circ, -2.75^\circ)$.
   - HIP 88650: $(l, b) = (+1.38^\circ, -4.32^\circ)$.
   - The probability that two independent real faders drawn uniformly over the sky both land inside the $|l| < 15^\circ, |b| < 6^\circ$ Bulge box ($34 / 3350 = 1.01\%$ of the sample) is $(0.0101)^2 = 1.0 \times 10^{-4}$.
2. **Direct Gaia DR3 Background-Star Flux Accounting Inside Hipparcos's $\sim 30''$ IFOV:**
   Querying IRSA `gaia_dr3_source` for all background stars around each star yields:
   - **HIP 88739:** **3** stars within $5''$ ($\Delta m = +0.0127$), **51** within $15''$ ($\Delta m_{\text{blend}} = +0.0894\text{ mag}$), and **229** within $30''$ ($\Delta m_{\text{blend}} = +0.1806\text{ mag}$, brightest $G = 12.914$).
   - **HIP 88650:** **1** star within $5''$ ($\Delta m = +0.0001$), **59** within $15''$ ($\Delta m_{\text{blend}} = +0.0360\text{ mag}$), and **259** within $30''$ ($\Delta m_{\text{blend}} = +0.1425\text{ mag}$, brightest $G = 13.807$).
   - Contrast with the high-latitude externally-vetoed star **HIP 113786** ($l = 116.59^\circ, b = +14.99^\circ$): **0** stars within $5''$, **2** within $15''$ ($+0.0010\text{ mag}$), and **5** within $30''$ ($+0.0012\text{ mag}$).
   - Because Hipparcos's instantaneous field of view ($\text{FWHM} \approx 37''$) integrates incoherent background flux into DC photometry (`Hpmag`) whereas Gaia DR3's $\sim 0.4''$ PSF isolates the foreground $G \approx 9.3$ star, background bulge crowding effortlessly produces a $+0.052$–$+0.058\text{ mag}$ fake positive $\Delta H_p$.
3. **Anomalously Low Gaia `RUWE` Crowding Signature:** Both survivors have `RUWE = 0.609` and `0.616` — far below unity (`RUWE < 0.75` occurs in only $20 / 3350 = 0.60\%$ of clean solar analogs), a known Gaia DR3 crowded-field / bulge astrometric calibration artifact.
4. **Population-Wide Bulge Systematic Shift:** Across all 34 clean 100 pc solar analogs in the Bulge ($|l| < 15^\circ, |b| < 6^\circ$), median $\Delta H_{p,A} = +0.00362\text{ mag}$ and **14.71%** (5/34: HIP 88589, 88650, 88739, 89032, 89673 — ALL with `RUWE` $\in [0.609, 0.662]$) have $\Delta H_{p,A} > +0.02\text{ mag}$, compared to median $-0.00062\text{ mag}$ and **0.72%** at $|b| > 20^\circ$ ($N = 2,359$, maximum $\Delta H_{p,A} = +0.0479\text{ mag}$, **ZERO** $> 0.05\text{ mag}$).

**Lesson for Future Pipelines:** Model C checked Gaia's internal BP/RP excess factor $C^*$ (sensitive to crowding within $\sim 2''$–$3''$), NOT Hipparcos's $15''$–$30''$ IFOV crowding. Any future Hipparcos–Gaia fading search MUST include a pre-registered Gaia $15''$/$30''$ background-flux blend veto ($\Delta m_{\text{bg,15''}} < 0.01\text{ mag}$) and a lower `RUWE >= 0.75` crowded-field flag.

---

## 2. Audit of the Third Internal-Clean Trigger (HIP 113786 / HD 218028)
- $\Delta H_{p,A} = +0.1664\text{ mag}$ ($z_A = 30.4$), $\Delta H_{p,B} = +0.1636\text{ mag}$ ($z_B = 3.87$), $d = 63.3\text{ pc}$, G5.
- Correctly vetoed by Model C external catalogs: SIMBAD lists it as `**` (known double star), `V*`, `Ro*`, `X` (X-ray active), and AAVSO VSX lists `ASAS J230236+7630.3` (`Type=ROT`, $P = 2.598\text{ d}$, amplitude $0.090\text{ mag}$). It is a known active rotational variable + visual binary, NOT a quiet solar analog.

---

## 3. Audit of Potential False Negatives & Completeness Caveats
1. **Strict Veto Over-Rejection:** Internal Model C retained `3,350 / 5,837` (`57.39%`) of 100 pc solar analogs (rejecting binaries/multiples/variables and the 91 bright $G < 6.0$ stars). This trade-off is unavoidable because Hipparcos-blended binaries produce a `53.22%` fake-fading rate (`ASSUMPTIONS.md` §2).
2. **Hipparcos Magnitude Incompleteness at 100 pc:** The Hipparcos catalog is complete only to $V \approx 7.3\text{–}9.0\text{ mag}$ and becomes increasingly incomplete at $G \sim 9.5\text{–}10.5\text{ mag}$ (corresponding to $M_G \approx 4.5\text{–}5.5$ at $d = 100\text{ pc}$). Thus our 5,837 solar analogs represent the Hipparcos-observed subset of 100 pc solar analogs, not a volume-complete census.
3. **Catastrophic Fading ($\Delta H_p > 4.0\text{ mag}$):** Our cross-match imposed `max_mag_diff = 4.0 mag`. A solar analog that vanished or dimmed by $> 4\text{ mag}$ would be missed.
4. **Rapid / Reddened Fading Moving Out of the 2016 Gaia Color/Luminosity Box:** Target cuts used Gaia DR3 (2016) $G_{\text{BP}} - G_{\text{RP}} \in [0.70, 0.95]$ and $M_G \in [3.80, 5.60]$. A dust-obscured fader reddened by $\Delta(G_{\text{BP}} - G_{\text{RP}}) > +0.25\text{ mag}$ or dimmed below $M_G = 5.60$ by 2016 would exit the 2016 selection box.

---

## 4. Disclosed Implementation & Calibration Deltas vs `FREEZE.md`
Per R1 clean-room referee audit, we explicitly disclose four minor implementation deltas against `FREEZE.md` (none of which affect the pre-unblinding blinding boundary or any candidate verdict; `FREEZE.md` and frozen thresholds remain unaltered):
1. **Model B `sigma_col` variance-scale mismatch (`src/models.py` `fit()` vs `score()`):** `ModelBStudentTHuber.fit()` fits $(\nu = 2.721, \sigma_0 = 0.00185\text{ mag})$ using `var_known = e_hp^2 + sigma_g^2` *without* `sigma_col`, whereas `score()` adds `sigma_col >= 0.003 mag` in quadrature on top of $\sigma_0$, conservatively inflating $\sigma_{\text{tot}}$ by $\sim 58\%$ relative to the MLE fit. Thus $z_B$ is conservative (0/8,181 FPR on held-out standards) rather than strictly calibrated to the fitted Student-$t$ likelihood. Additionally, Model B's `g_sat = max(0, 6.5 - G)` term is trained only on $6.0 \le G \le 10.5$ and linearly extrapolated to $G < 6.0$ (where bias reduction comes largely from the $C^*$ term $\beta_6 = -0.623$, and Model C independently vetoes all $G < 6.0$ stars).
2. **Parallax cross-match tolerance (`src/fetch_data.py`):** Implemented as `5 * sigma_comb + 2.5 mas` (matching `ASSUMPTIONS.md` §5), whereas `FREEZE.md` §2 wrote `+ 2.0 mas`.
3. **`gaia_dr2_hipparcos2_bnbr` cross-check (`FREEZE.md` §2):** Mentioned in `FREEZE.md` as an optional verification table where available, but not implemented in `src/fetch_data.py`; cross-matching relied directly on epoch-propagated 1991.25 $\to$ 2016.0 astrometry (`sep_arcsec <= 3.0"`, parallax + magnitude consistency).
4. **Model A empirical scatter binning (`src/models.py`):** `FREEZE.md` §5 described color/magnitude bins $\sigma_{\text{emp}}(c, G)$, whereas `ModelASplineZ` bins only in color `c` (6 bins across `[0.30, 1.60]`), and 5 of 6 bins clamp to the hardcoded `0.004 mag` minimum floor.

---

## 5. Exact Denominator-Consistent & Efficiency-Adjusted 95% CL Upper Limits
All numbers below are computed programmatically by `src/grief_audit.py` (`results/grief_audit.json`) using exact Poisson/Garwood one-sided 95% CL constants ($\mu_{95}(k=0) = -\ln(0.05) = 2.995732$; $\mu_{95}(k=2) = \chi^2_{0.95, 6}/2 = 6.295794$) and fine-grained combined Model A+B injection recall $\epsilon_{AB}$ ($N = 2,000$ trials/bin on held-out clean solar-color standards, `seed = 20261213`):

| Regime / Sample | $k$ | Searchable $N$ | $\Delta H_p$ Range (mag) | Recall $\epsilon_{AB}$ | Exact 95% CL Upper Limit |
|---|---:|---:|---|---:|---:|
| **Strict frozen pipeline** (no post-hoc Bulge veto) | 2 | 3,350 | $> 0.05$ | — (raw) | **`< 0.188%`** (`0.1879%`) |
| **Post-hoc non-Bulge $\cap$ normal-RUWE** (excl. 34 Bulge $\cup$ 20 `RUWE<0.75` = 41 stars) | **0** | **3,309** | **`[0.060, 4.0)`** | **`99.80%`** | **`< 0.091%`** (`0.0907%`) |
| Post-hoc non-Bulge $\cap$ normal-RUWE | 0 | 3,309 | `[0.055, 0.060)` | `93.20%` | **`< 0.097%`** (`0.0971%`) |
| Post-hoc non-Bulge $\cap$ normal-RUWE | 0 | 3,309 | `[0.050, 0.060)` | `77.90%` | **`< 0.116%`** (`0.1162%`) |
| Post-hoc non-Bulge $\cap$ normal-RUWE | 0 | 3,309 | `[0.050, 0.055)` | `63.75%` | **`< 0.142%`** (`0.1420%`) |
| Post-hoc non-Bulge only (excl. 34 Bulge) | 0 | 3,316 | `[0.060, 4.0)` | `99.80%` | **`< 0.091%`** (`0.0905%`) |
| **Uncrowded high latitude (`|b| > 20°`)** | **0** | **2,359** | **`[0.060, 4.0)`** | **`99.80%`** | **`< 0.127%`** (`0.1272%`) |

**Headline Conclusion:** Across `3,309` non-Bulge, normal-RUWE quiet single solar analogs within 100 pc (`57.4%` internal Model C retention of the `5,837` Hipparcos–Gaia solar analogs), we find **0** credible slow-fading technosignature candidates, placing an efficiency-adjusted 95% Poisson CL upper limit of **`< 0.091%`** for achromatic fading $\Delta H_p \in [0.06, 4.0)\text{ mag}$ over 24.75 years (`< 0.116%` in `[0.050, 0.060)` mag, `< 0.142%` in `[0.050, 0.055)` mag, `< 0.127%` at $|b| > 20^\circ$, and `< 0.188%` under the strict frozen-pipeline $k = 2$ count without post-hoc Bulge refutation).
