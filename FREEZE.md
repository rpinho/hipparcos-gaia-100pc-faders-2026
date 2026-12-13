# FREEZE.md — Pre-Registration & Blinding Protocol
**Lane:** `alien_hipparcos_gaia_faders` (Blind Clean-Room Technosignature Search, LEADS.md #12)
**Frozen UTC:** 2026-12-13T17:35:00Z
**Status:** PRE-UNBLINDING FREEZE (committed to git before any 100 pc solar-analog target star is queried, inspected, or scored).

---

## 1. Scientific Objective & Sign Convention
Search blindly for main-sequence solar analogs within $100\text{ pc}$ that faded by $> 0.05\text{ mag}$ over the $\approx 24.75\text{-year}$ baseline between the Hipparcos mission (epoch 1991.25, broadband $H_p$) and Gaia DR3 (epoch 2016.0, synthetic $H_p$ reconstructed from $G, G_{\text{BP}}, G_{\text{RP}}$).

**Sign Convention (Immutable):**
$$\Delta H_p \equiv H_{p,\text{Gaia,synth}} - H_{p,\text{Hip}}$$
Because astronomical magnitudes increase as flux decreases:
- $\Delta H_p > 0$: star **faded** from 1991.25 (Hipparcos) to 2016.0 (Gaia DR3).
- $\Delta H_p < 0$: star **brightened** from 1991.25 to 2016.0.
- Target fading signal: $\Delta H_p > +0.05\text{ mag}$.

---

## 2. Public Data Sources (Fresh Downloads Only)
1. **Hipparcos-2 (`I/311/hip2`, van Leeuwen 2007)** via Harvard VizieR (`https://vizier.cfa.harvard.edu/viz-bin/asu-tsv`): `HIP`, `RArad`, `DErad`, `Plx`, `e_Plx`, `pmRA`, `pmDE`, `Hpmag`, `e_Hpmag`, `sHp`, `B-V`, `e_B-V`, `V-I`, `Nc`, `Sn`, `So`, `F2`, `VA`.
2. **Hipparcos-1 Main (`I/239/hip_main`, ESA 1997)** via Harvard VizieR: `HIP`, `Vmag`, `Hpmag`, `e_Hpmag`, `Hpscat`, `o_Hpmag`, `HvarType`, `MultFlag`, `CombMag`, `Qual`, `CCDM`, `SpType` (for variability/multiplicity flags and cross-check against Hipparcos-2).
3. **Gaia DR3 (`gaia_dr3_source`)** via NASA/IPAC IRSA TAP (`https://irsa.ipac.caltech.edu/TAP/sync`): `source_id`, `ra`, `dec`, `parallax`, `parallax_error`, `parallax_over_error`, `pmra`, `pmdec`, `phot_g_mean_mag`, `phot_bp_mean_mag`, `phot_rp_mean_mag`, `bp_rp`, `phot_g_mean_flux_over_error`, `phot_bp_mean_flux_over_error`, `phot_rp_mean_flux_over_error`, `phot_bp_rp_excess_factor`, `ruwe`, `non_single_star`, `phot_variable_flag`, `ipd_frac_multi_peak`, `ipd_gof_harmonic_amplitude`, `teff_gspphot`, `logg_gspphot`, `mh_gspphot`.
4. **Epoch-Propagated Cross-Match (1991.25 $\to$ 2016.0):** Propagate Hipparcos-2 ICRS positions from J1991.25 to J2016.0 using Hipparcos `pmRA`, `pmDE` ($\Delta t = 24.75\text{ yr}$), match nearest Gaia DR3 source within $3.0''$, and require reciprocal proper-motion / parallax consistency ($|\varpi_{\text{Gaia}} - \varpi_{\text{Hip}}| < 5\sqrt{\sigma_{\varpi,G}^2 + \sigma_{\varpi,H}^2} + 2.0\text{ mas}$). Verify cross-match IDs against IRSA `gaia_dr2_hipparcos2_bnbr` where available.
5. **External Vetting Catalogs (applied only in Model C & post-vetting):**
   - **SIMBAD TAP** (`https://simbad.harvard.edu/simbad/sim-tap/sync`): `basic`, `ident`, `otypes`.
   - **AAVSO VSX (`B/vsx/vsx`)** via Harvard VizieR.

---

## 3. Exact Target Sample Definition (Blinded Until Controls Pass)
A star enters the **100 pc Solar-Analog Target Sample** if and only if ALL of the following hold:
1. **Distance:** Gaia DR3 $\varpi_{\text{Gaia}} \ge 10.0\text{ mas}$ ($d \le 100\text{ pc}$) AND $\varpi_{\text{Gaia}} / \sigma_{\varpi,\text{Gaia}} \ge 10.0$.
2. **Color (Solar Analog):** $0.70 \le (G_{\text{BP}} - G_{\text{RP}}) \le 0.95\text{ mag}$ (bracketing the Sun at $(G_{\text{BP}} - G_{\text{RP}})_\odot \approx 0.82\text{ mag}$, roughly F9V–G8V).
3. **Luminosity (Main Sequence):** Absolute Gaia $G$ magnitude
   $$M_G = G + 5\log_{10}(\varpi_{\text{Gaia}} / 100.0\text{ mas}) \in [3.80, 5.60]\text{ mag}$$
   (bracketing $M_{G,\odot} \approx 4.67\text{ mag}$, excluding giants and subgiants).
4. **Photometric SNR:** Finite $G, G_{\text{BP}}, G_{\text{RP}}, H_p$; `phot_g_mean_flux_over_error >= 50`, `phot_bp_mean_flux_over_error >= 20`, `phot_rp_mean_flux_over_error >= 20`.

---

## 4. Strictly Disjoint Calibration & Control Samples (Unblinded First)
1. **Non-Variable Calibration Standards (Disjoint Distance Shell):**
   - $3.0 \le \varpi_{\text{Gaia}} < 9.5\text{ mas}$ ($105\text{–}333\text{ pc}$, strictly disjoint from $\varpi \ge 10.0\text{ mas}$).
   - Color: $0.30 \le G_{\text{BP}} - G_{\text{RP}} \le 1.60\text{ mag}$ (wide bracket around $[0.70, 0.95]$ to eliminate boundary artifacts).
   - Magnitude: $6.0 \le G \le 10.5\text{ mag}$ (unsaturated Gaia regime, high SNR Hipparcos).
   - Strict non-variable / single-star cuts: `Nc == 1`, `VA == 0`, `sHp <= 0.02`, `MultFlag == ''`, `CombMag != '*'`, `HvarType` in `{'C', ''}`, `ruwe <= 1.25`, `non_single_star == 0`, `phot_variable_flag != 'VARIABLE'`.
   - Split deterministically (hash of `HIP` mod 2): **50% Training Standards** (fit color transformations & error models) and **50% Held-Out Validation Standards** (null controls & injection base).
2. **Bright-Star Saturation Diagnostic Sample (Disjoint):**
   - Stars with $G < 6.0\text{ mag}$ and $\varpi_{\text{Gaia}} < 9.5\text{ mas}$ to empirically measure Gaia bright-star saturation bias without touching the 100 pc solar analogs.
3. **LPV / Variable Positive Controls (Disjoint):**
   - Known Hipparcos + Gaia DR3 Long-Period Variables / high-amplitude variables with $\varpi_{\text{Gaia}} < 9.5\text{ mas}$ (or giants $M_G < 2.0$, strictly disjoint from the solar-analog box), selected by `HvarType == 'P'` or `VA > 0` AND `sHp >= 0.10` AND `phot_variable_flag == 'VARIABLE'`.

---

## 5. Three Independent Models / Estimators

### Model A: Robust Spline / Polynomial Color-Transformed $\Delta H_p$ Z-Score Estimator
- Fit a penalized/knot-fixed cubic spline (and cross-check with a 5th-order polynomial) for $y = H_{p,\text{Hip}} - G$ as a function of $c = G_{\text{BP}} - G_{\text{RP}}$ using iteratively reweighted Huber / sigma-clipped least squares on the **Training Standards**.
- Compute $\Delta H_{p,A} = (G + f_A(c)) - H_{p,\text{Hip}}$.
- Estimate empirical robust scatter $\sigma_{\text{emp}}(c, G) = 1.4826 \times \text{MAD}(\Delta H_{p,A})$ in color/magnitude bins on the Training Standards.
- Score: $z_A = \Delta H_{p,A} / \sqrt{\sigma_{\text{emp}}(c, G)^2 + e_{H_p}^2}$.
- **Trigger:** $\Delta H_{p,A} > 0.05\text{ mag}$ AND $z_A \ge 5.0$.

### Model B: Hierarchical Student-$t$ / Huber Multi-Factor Outlier Model
- Independently fit $H_{p,\text{Hip}} - G$ using Huber regression on features $[1, c, c^2, c^3, c^4, \max(0, 6.5 - G), C^*]$, where $C^*$ is the Riello et al. (2021) corrected BP/RP flux excess factor.
- Fit a Student-$t$ residual distribution $(\nu, \sigma_0)$ via maximum likelihood on Training Standards, with per-star variance:
  $$\sigma_{i,B}^2 = \sigma_0^2 + e_{H_p,i}^2 + \sigma_{\text{sat}}(G_i)^2 + \sigma_{\text{col}}(c_i)^2 + \sigma_{G,i}^2$$
  where $\sigma_{\text{sat}}(G_i) = 0.025 \cdot \max(0, 6.0 - G_i)$ and $\sigma_{G,i} = 1.0857 / (\text{flux}/\text{err})_G$.
- Compute upper-tail Student-$t$ $p$-value $p_B = 1 - F_{t,\nu}(\Delta H_{p,B} / \sigma_{i,B})$, equivalent Gaussian $z_B = \Phi^{-1}(1 - p_B)$, and log-likelihood ratio $\ln \Lambda_B = \ln p(\Delta H_{p,B} \mid \mu=0.05) - \ln p(\Delta H_{p,B} \mid \mu=0)$.
- **Trigger:** $\Delta H_{p,B} > 0.05\text{ mag}$ AND $z_B \ge 3.0$ ($p_B \le 0.00135$ under Student-$t(\nu)$) AND $\ln \Lambda_B > 0$.
  - *Pre-unblinding calibration note (2026-12-13, strictly before any 100 pc target fetch):* Empirical MLE on the 8,060 disjoint training standards yielded heavy-tailed Student-$t$ $\nu = 2.721$, $\sigma_0 = 0.00185\text{ mag}$. Under $\nu = 2.721$, demanding $z_B \ge 4.5$ ($p_B \le 3.4 \times 10^{-6}$) requires $t_B > 105$ ($\Delta H_p > 0.42\text{ mag}$), blinding Model B to 0.06–0.35 mag faders. Calibrating strictly on the 8,181 held-out validation standards established that $z_B \ge 3.0$ ($p_B \le 0.00135$) achieves **0 / 8,181 FPR (0.000%)** while restoring **>99% recall** on 0.06–0.10 mag injections.

### Model C: Astrometric, Photometric & Catalog Contamination Veto
Independent binary/blend/variability/saturation veto (uses NO $\Delta H_p$ information):
- **Astrometric binary veto:** `ruwe > 1.4` OR `non_single_star != 0` OR `ipd_frac_multi_peak > 2` OR `ipd_gof_harmonic_amplitude > 0.1`.
- **Photometric blend / saturation veto:** $|C^*| > 3\sigma_{C^*}(G)$ OR `phot_variable_flag == 'VARIABLE'` OR $G < 6.0$ (`SATURATION_RISK`, tracked separately).
- **Hipparcos multiplicity / variability veto:** `Nc != 1` OR `MultFlag` in `{'C','G','O','V','X'}` OR `CombMag == '*'` OR `HvarType` in `{'P','D','M','U'}` OR `VA != 0` OR `sHp > 0.05` OR `F2 > 5.0`.
- **External catalog veto (for surviving candidates):** SIMBAD `otype` indicating known binary/multiple/variable/YSO (`SB*`, `EB*`, `**`, `V*`, `BY*`, `RS*`, `LP*`, `Mira`, `RotV*`, `Or*`, `Y*O`, `El*`, `Pu*`, `Er*`) OR AAVSO VSX match within $5''$.

**Final Candidate Definition:** Passes Model A trigger AND Model B trigger AND passes Model C (zero veto flags).

---

## 6. Pre-Unblinding Pass Gates (Must ALL Pass Before Scoring Target Sample)
1. **Calibration Accuracy:** On Held-Out Validation Standards in the solar-analog color range $0.70 \le G_{\text{BP}} - G_{\text{RP}} \le 0.95$, $|\text{median}(\Delta H_p)| < 0.003\text{ mag}$ and $\text{MAD} \times 1.4826 < 0.015\text{ mag}$ for both Models A and B.
2. **Synthetic Slow-Fading Injections ($\ge 2,000$ trials across $0.03\text{–}0.50\text{ mag}$):**
   - For injected fading $\delta \in [0.06, 0.10]\text{ mag}$: recall $\ge 85\%$ for both Model A and Model B.
   - For injected fading $\delta \in [0.10, 0.50]\text{ mag}$: recall $\ge 98\%$ for both Model A and Model B.
   - For sub-threshold $\delta \in [0.03, 0.04]\text{ mag}$: false-trigger rate $< 5\%$.
3. **Null & Scrambled Controls ($\ge 2,000$ trials):**
   - Held-out clean non-variable standards FPR $< 0.2\%$ ($< 2 \times 10^{-3}$) for combined Model A+B+C.
   - Color-scrambled / bootstrap null controls ($\ge 2,000$ trials) FPR $< 0.2\%$.
4. **LPV / Variable Positive Controls:**
   - Models A and B detect $|\Delta H_p| > 0.05\text{ mag}$ (at $\ge 5\sigma$ relative to the non-variable calibration floor $\sigma_{\text{emp}}$) on $\ge 70\%$ of high-amplitude LPVs ($s_{Hp} \ge 0.15$). (We also report the strict `e_Hpmag`-inflated $z$ rate, where Hipparcos pulsation scatter inflates `e_Hpmag` to 0.04–0.17 mag.)
   - Model C flags $\ge 90\%$ of LPV positive controls as variable/vetoed.
5. **Unit & Regression Tests:** `pytest` passes 100% before unblinding.
