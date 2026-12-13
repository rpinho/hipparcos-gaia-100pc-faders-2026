# STATUS.md — alien_hipparcos_gaia_faders
Last updated: 2026-12-13T18:35:00Z

## Phase
- [x] Workspace initialized & git repo created
- [x] `FREEZE.md` drafted & committed pre-unblinding (`1b305af`)
- [x] Disjoint calibration standards (44,607 stars; 8,060 train / 8,181 val) + LPV positives (1,570 total / 1,155 high-amp `sHp >= 0.15`) fetched
- [x] 3 independent models implemented (Models A, B, C)
- [x] 3,000 synthetic slow-fading injections + 3,000 scrambled nulls + 7,752 real held-out clean standard nulls + 1,155 LPV positives: **ALL 15/15 GATES PASSED**
- [x] `ASSUMPTIONS.md` written with numerical proofs & counterexamples
- [x] Pre-unblinding commit & tag (`pre-unblind-freeze`, `d1fa6e8`) committed BEFORE target fetch
- [x] Unblinded 100 pc solar analogs (`N = 5,837` total; `3,350` internal-clean) & vetted candidates (SIMBAD + VSX + Gaia 30" crowding audit)
- [x] `GRIEF.md` written (refuted both frozen-pipeline survivors as Galactic-Bulge Hipparcos-IFOV crowding blends)
- [x] R1 referee revisions applied (`src/grief_audit.py`, exact denominator/efficiency-adjusted 95% CL upper limits, explicit `FREEZE.md`-vs-code disclosures, HTTP retry/non-empty guards, `pyproject.toml`, **12/12 bare `pytest` passing**)
- [x] Clean fresh-clone R2 rerun verified (bare `pytest` 12/12 passed; `diff -u` on `controls_summary.json`, `unblinded_results.json`, and `grief_audit.json` = 0 bytes, bit-for-bit identical)

## Pre-Unblinding Control Metrics (Disjoint Calibration Shell, 3.0 <= plx < 9.5 mas)
- **Calibration (Solar-Analog Color Range $0.70 \le G_{\text{BP}}-G_{\text{RP}} \le 0.95$, $N_{\text{val}} = 732$):**
  - Model A (cubic B-spline): median bias = `-0.00039 mag`, MAD $\sigma$ = `0.00358 mag`, max spline-vs-poly5 diff = `0.00053 mag`
  - Model B (Huber + Student-$t$, $\nu = 2.721$, $\sigma_0 = 0.00185$): median bias = `-0.00061 mag`, MAD $\sigma$ = `0.00362 mag`
- **Synthetic Slow-Fading Injections ($N = 3,000$, amplitudes $0.03\text{–}0.50\text{ mag}$):**
  - `[0.03, 0.04)` sub-threshold: recall A = `3.17%`, B = `2.83%`, A+B = `2.83%` (gate `< 5%`)
  - `[0.04, 0.06)` boundary: recall A = `47.78%`, B = `45.33%`, A+B = `44.22%`
  - `[0.06, 0.10)` moderate: recall A = `100.00%`, B = `99.89%`, A+B = `99.89%` (gate `>= 85%`)
  - `[0.10, 0.50)` strong: recall A = `100.00%`, B = `100.00%`, A+B = `100.00%` (gate `>= 98%`)
- **Null Controls:**
  - Real clean held-out validation standards ($N = 7,752$): FP A = `1`, FP B = `0`, FP A+B = `0` (`FPR = 0.00000`, gate `< 0.002`)
  - Scrambled/bootstrap nulls ($N = 3,000$): FP A = `0`, FP B = `0`, FP A+B = `0` (`FPR = 0.00000`, gate `< 0.002`)
- **LPV Positive Controls ($N = 1,155$, `sHp >= 0.15`):**
  - Median $|\Delta H_{p,A}| = 0.2277\text{ mag}$
  - Excursion recovery ($|\Delta H_p| > 0.05$ at $\ge 5\sigma_{\text{floor}}$): Model A = `80.69%`, Model B = `79.91%` (gate `>= 70%`)
  - Strict pulsation-inflated `e_Hpmag` $z$-score recovery: Model A = `47.19%`, Model B = `45.28%`
  - Model C veto rate: `100.00%` (1,155 / 1,155, gate `>= 90%`)

## Unblinded 100 pc Solar-Analog Results & Exact 95% CL Upper Limits (`src/grief_audit.py`)
- **Cross-matched 100 pc Hipparcos–Gaia stars:** `20,874`
- **100 pc Solar Analogs ($0.70 \le G_{\text{BP}}-G_{\text{RP}} \le 0.95$, $3.80 \le M_G \le 5.60$):** `5,837` (`3,350` passing internal Model C, `57.39%` retention)
- **Clean Bulk Scatter:** Model A median `-0.00071 mag`, MAD $\sigma = 0.00316\text{ mag}$; Model B median `-0.00066 mag`, MAD $\sigma = 0.00337\text{ mag}$
- **Triggers:** Model A = `462`, Model B = `371`, Both A+B = `371`, Internal-clean A+B = `3`
  - **HIP 113786 (HD 218028):** $\Delta H_{p,A} = +0.1664\text{ mag}$ — **VETOED** by SIMBAD (`**`, `V*`, `Ro*`, `X`) & VSX (`ASAS J230236+7630.3`, `ROT`, $P = 2.598\text{ d}$).
  - **HIP 88739 (HD 165409):** $\Delta H_{p,A} = +0.0577\text{ mag}$, $\Delta H_{p,B} = +0.0532\text{ mag}$ — passed frozen Model C, **REFUTED in `GRIEF.md` / `src/grief_audit.py`** as Galactic-Bulge crowding blend ($l=+4.66^\circ, b=-2.75^\circ$, `RUWE=0.609`, 51 Gaia stars within $15''$ contributing $+0.0894\text{ mag}$, 229 within $30''$ contributing $+0.1806\text{ mag}$).
  - **HIP 88650 (HD 165155):** $\Delta H_{p,A} = +0.0519\text{ mag}$, $\Delta H_{p,B} = +0.0541\text{ mag}$ — passed frozen Model C, **REFUTED in `GRIEF.md` / `src/grief_audit.py`** as Galactic-Bulge crowding blend ($l=+1.38^\circ, b=-4.32^\circ$, `RUWE=0.616`, 59 Gaia stars within $15''$ contributing $+0.0360\text{ mag}$, 259 within $30''$ contributing $+0.1425\text{ mag}$).
- **Exact Efficiency-Adjusted 95% Poisson CL Upper Limits ($\mu_{95}(k=0) = -\ln(0.05) = 2.995732$, $\mu_{95}(k=2) = 6.295794$):**
  - Post-hoc non-Bulge $\cap$ normal-RUWE ($N = 3,309$, excluding 41 Bulge $\cup$ `RUWE < 0.75` stars, $k = 0$): **`< 0.091%`** (`0.0907%`) for $\Delta H_p \in [0.06, 4.0)\text{ mag}$ ($\epsilon_{AB} = 99.80\%$), **`< 0.097%`** in `[0.055, 0.060)` mag ($\epsilon_{AB} = 93.20\%$), **`< 0.116%`** in `[0.050, 0.060)` mag ($\epsilon_{AB} = 77.90\%$), **`< 0.142%`** in `[0.050, 0.055)` mag ($\epsilon_{AB} = 63.75\%$).
  - High latitude $|b| > 20^\circ$ ($N = 2,359$, $k = 0$): **`< 0.127%`** (`0.1272%` for $\Delta H_p \in [0.06, 4.0)\text{ mag}$).
  - Strict frozen-pipeline ($k = 2$, $N = 3,350$, no post-hoc Bulge veto): **`< 0.188%`** (`0.1879%`).
- **Disclosed `FREEZE.md`-vs-Code Deltas (see `GRIEF.md` §4):** Model B `sigma_col` variance-scale mismatch between `fit()` and `score()` (+ `g_sat` extrapolation below $G=6$), `+2.5 mas` vs `+2.0 mas` parallax tolerance, unimplemented `gaia_dr2_hipparcos2_bnbr` check, Model A color-only binning vs `(c, G)` with 5/6 bins clamping at `0.004 mag`, and Hipparcos $G \sim 9.5\text{–}10.5$ incompleteness at 100 pc.
