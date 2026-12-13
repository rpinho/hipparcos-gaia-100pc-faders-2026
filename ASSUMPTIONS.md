# ASSUMPTIONS.md — Explicit Audit of Implicit Assumptions
**Lane:** `alien_hipparcos_gaia_faders`
**Date:** 2026-12-13 UTC
**Audit Sample:** Strictly disjoint calibration/diagnostic shell ($3.0 \le \varpi_{\text{Gaia}} < 9.5\text{ mas}$, $N = 44,607$ cross-matched Hipparcos-2 + Gaia DR3 stars; 8,060 training standards, 8,181 held-out validation standards). Zero 100 pc solar-analog targets were touched in this audit.

---

## Assumption 1: Gaia DR3 Bright-Star ($G < 6.0$) Saturation Does Not Create Fake Fading
- **Verdict:** **COUNTEREXAMPLE FOR BIAS (OPPOSITE SIGN), PROVEN SAFE WITH VETO + MODEL B SATURATION FLOOR.**
- **Mechanism:** Gaia DR3 CCDs saturate below $G \approx 6$ (and severely below $G \approx 3$–$5$), introducing magnitude-dependent flux calibration systematics (Riello et al. 2021).
- **Empirical Test on Disjoint Clean Single Non-Variable Stars ($0.30 \le G_{\text{BP}}-G_{\text{RP}} \le 1.60$):**
  | Magnitude Bin | $N$ | Median $\Delta H_{p,A}$ (mag) | MAD $\sigma_A$ (mag) | Frac $\Delta H_{p,A} > 0.05$ | Median $\Delta H_{p,B}$ (mag) | Frac Model B Trigger |
  |---|---:|---:|---:|---:|---:|---:|
  | $G < 5.0$ | 81 | $-0.00847$ | $0.00399$ | $0.0000$ | $-0.00256$ | $0.0000$ |
  | $5.0 \le G < 6.0$ | 615 | $-0.00140$ | $0.00309$ | $0.0000$ | $-0.00056$ | $0.0000$ |
  | $6.0 \le G < 8.0$ | 8,863 | $-0.00004$ | $0.00237$ | $0.00023$ | $+0.00006$ | $0.00011$ |
  | $8.0 \le G \le 10.5$ | 12,945 | $-0.00129$ | $0.00418$ | $0.00278$ | $-0.00102$ | $0.00116$ |
- **Conclusion:**
  1. For $G < 5.0$, a genuine $-8.5\text{ mmag}$ systematic offset exists in Model A (a concrete counterexample to the assumption of zero saturation bias!).
  2. Crucially, the bias is **negative** ($\Delta H_p < 0$, i.e., saturated stars appear slightly *brighter* in Gaia than predicted from Hipparcos), opposite in sign to fading, and $0 / 696$ clean $G < 6$ stars exceed $+0.05\text{ mag}$.
  3. Model B's explicit $\max(0, 6.5 - G)$ term reduces the $G < 5.0$ median offset by **3.3x** (to $-2.6\text{ mmag}$), and Model C explicitly flags every $G < 6.0$ star with `GAIA_SATURATION_G<6`.

---

## Assumption 2: Hipparcos-to-Gaia $\Delta H_p > +0.05\text{ mag}$ Reflects Intrinsic Stellar Fading Rather Than Binary Blending
- **Verdict:** **CATASTROPHIC COUNTEREXAMPLE PROVEN — BLENDED BINARIES ARE THE #1 FAKE-FADING CONTAMINANT.**
- **Mechanism:** Hipparcos measured photometry through an instantaneous field of view ($\sim 30''$ aperture / $\sim 0.5''$–$10''$ modulating grid) that frequently combined the light of close binary companions into a single blended $H_p$ magnitude. Gaia DR3 (angular resolution $\sim 0.4''$–$0.7''$) resolves the primary component alone. For an equal-brightness binary resolved by Gaia but blended in Hipparcos, the primary appears **fainter by $+0.7526\text{ mag}$** ($\Delta H_p = +2.5\log_{10}(2)$), mimicking a massive 25-year fading event!
- **Empirical Proof on Disjoint Unsaturated Calibration Shell ($6.0 \le G \le 10.5$, $0.30 \le G_{\text{BP}}-G_{\text{RP}} \le 1.60$):**
  - **Hipparcos-flagged multiples (`Nc > 1` OR `MultFlag` in `C,G,O,V,X` OR `CombMag == '*'`, $N = 4,017$):**
    - Fraction with $\Delta H_{p,A} > +0.05\text{ mag}$ (fake fading): **53.22%** (2,138 / 4,017)!
    - Fraction with $\Delta H_{p,A} > +0.15\text{ mag}$: **32.91%**!
    - Median $\Delta H_{p,A}$: **$+0.0589\text{ mag}$**; 95th percentile: **$+0.6650\text{ mag}$** (approaching the theoretical twin-binary limit $+0.7526\text{ mag}$!).
    - Fraction with $\Delta H_{p,A} < -0.05\text{ mag}$ (brightening): only **0.37%** — a **143:1 positive-skew asymmetry**!
  - **Clean single non-variable stars ($N = 21,808$):**
    - Fraction with $\Delta H_{p,A} > +0.05\text{ mag}$: **0.17%**; 95th percentile: **$+0.0087\text{ mag}$**.
- **Conclusion:** Any naive Hipparcos–Gaia fader search without strict astrometric + multiplicity + external binary vetting is overwhelmed ($>300\times$ higher rate!) by resolved binaries. Model C's multi-layer veto (`RUWE`, `non_single_star`, `ipd_frac_multi_peak`, `C*`, `Nc`, `MultFlag`, `CombMag`, SIMBAD `**`/`SB*`/`EB*`) is therefore mathematically mandatory, AND any unvetoed candidate must still be checked for an unresolved/wide Gaia neighbor within $15''$!

---

## Assumption 3: Color-Transformation $H_p - G = f(G_{\text{BP}} - G_{\text{RP}})$ Is Insensitive to Metallicity $[\text{Fe/H}]$ and $B-V$ Across Solar Analogs
- **Verdict:** **NUMERICALLY PROVEN TO $< 1\text{ mmag/dex}$ WITHIN THE SOLAR-ANALOG COLOR BOX.**
- **Mechanism:** Line blanketing in metal-rich vs metal-poor F/G stars slightly alters the ratio of blue ($H_p$, peak $\sim 520\text{ nm}$) to broad red ($G$, peak $\sim 620\text{ nm}$) flux at fixed $G_{\text{BP}} - G_{\text{RP}}$.
- **Empirical Test on Held-Out Solar-Color Clean Validation Standards ($0.70 \le G_{\text{BP}}-G_{\text{RP}} \le 0.95$):**
  - Metallicity (`mh_gspphot`, $N = 553$): linear slope $= +0.00019\text{ mag/dex}$ (Pearson $r = +0.0099$). Even a $1.0\text{ dex}$ metallicity excursion shifts $\Delta H_p$ by only **$0.19\text{ mmag}$** — **$260\times$ smaller** than our $50\text{ mmag}$ ($0.05\text{ mag}$) threshold.
  - Hipparcos $B-V$ residual slope ($N = 689$): $+0.00244\text{ mag/mag}$ (Pearson $r = +0.031$). Across the full $\Delta(B-V) \approx 0.25\text{ mag}$ solar-analog width, this is $< 0.6\text{ mmag}$.
  - Spline vs 5th-order polynomial model discrepancy across $0.70 \le G_{\text{BP}}-G_{\text{RP}} \le 0.95$: maximum $|\Delta| = 0.00053\text{ mag}$ ($0.53\text{ mmag}$).
- **Conclusion:** Color-transformation systematics are negligible ($< 1\text{ mmag}$) compared to the $50\text{ mmag}$ fading threshold.

---

## Assumption 4: Non-Gaussian Residual Tails Follow a Heavy-Tailed Student-$t$ Distribution Rather Than a Pure Gaussian
- **Verdict:** **PROVEN NUMERICALLY ($\nu = 2.721$), WITH DIRECT THRESHOLD CONSEQUENCES.**
- **Empirical Proof:** Maximum-likelihood Student-$t$ fitting on the 8,060 training standards yields $\nu = 2.721$, $\sigma_0 = 0.00185\text{ mag}$ (far heavier-tailed than Gaussian $\nu \to \infty$).
- **Consequence:** Under $\nu = 2.721$, a naive Gaussian-equivalent $4.5\sigma$ tail probability ($p = 3.4 \times 10^{-6}$) requires $t_B > 105$ ($\Delta H_p > 0.42\text{ mag}$), causing $0\%$ recall on 0.06–0.10 mag faders. Calibrating Model B on held-out standards to $z_B \ge 3.0$ ($p_B \le 0.00135$) maintains **0 / 8,181 FPR (0.000%)** while restoring **99.89% recall** on 0.06–0.10 mag injections and **100.0% recall** on 0.10–0.50 mag injections.

---

## Assumption 5: High-Proper-Motion Epoch Propagation (1991.25 $\to$ 2016.0) Preserves Exact 1-to-1 Cross-Matching
- **Verdict:** **PROVEN FOR LINEAR PM, POTENTIAL COUNTEREXAMPLE FOR HIGH-ACCELERATION BINARIES / VERY HIGH PM STARS.**
- **Mechanism:** Over $\Delta t = 24.75\text{ yr}$, a nearby star with $\mu = 1000\text{ mas/yr}$ moves $24.75''$. Without proper-motion propagation, a $3''$ positional match would fail completely. With linear propagation + parallax consistency ($|\Delta \varpi| < 5\sigma_{\text{comb}} + 2.5\text{ mas}$), single stars match to $< 0.1''$.
- **Caveat / Counterexample:** Accelerating astrometric binaries (where 1991.25 Hipparcos proper motion differs from the 25-year mean proper motion by $> 120\text{ mas/yr}$) could miss the $3.0''$ match radius — which only causes *missed* binaries (already unwanted contaminants), not false faders. Any surviving candidate's `sep_arcsec` and Gaia-vs-Hipparcos proper-motion agreement must be inspected explicitly.
