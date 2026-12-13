# REFEREE_R1.md — Independent Blind Clean-Room Referee Report

**Target Repository:** `hipparcos-gaia-100pc-faders-2026` (source lane `alien_hipparcos_gaia_faders`)
**Audited Commit:** `6595c008af656fae1882c01c6e9c53cdf5d4a326` (`HEAD -> main`, Lead #12)
**Audit Date (UTC):** 2026-12-13
**Standard:** Blind clean-room verification protocol
**Verdict:** **`VERDICT: MINOR REVISION`**

---

## Executive Summary

The pipeline, pre-registration discipline, control suite, fresh-clone reproducibility, and physical refutation of the two Galactic-Bulge survivors (`HIP 88739`, `HIP 88650`) are **scientifically sound and independently verified**. In a clean fresh clone pulling raw public data from VizieR, IRSA TAP, SIMBAD, and AAVSO VSX, all `9/9` pytest tests pass, all `15/15` pre-unblinding control gates pass, and every target count (`20,874` cross-matched 100 pc stars, `5,837` solar analogs, `3,350` internal-clean, `3` internal-clean A+B triggers, `2` frozen-pipeline survivors) reproduces identically.

However, I require a **MINOR REVISION** before acceptance to fix **one substantive statistical accounting error** in the headline upper limit (`GRIEF.md:51-52`, `STATUS.md:43`) and **three minor methodological/reproducibility gaps**:

1. **Upper-limit denominator & near-threshold efficiency accounting** (Major-for-upper-limit, Minor-overall): The quoted `< 0.090%` 95% CL limit for fading $> 0.05\text{ mag}$ uses `3.0 / 3,350` without (a) removing the post-hoc refuted Galactic-Bulge / low-`RUWE` stars from the denominator, or (b) accounting for the measured drop in detection efficiency in `[0.050, 0.060)` mag (`64.9%` in `[0.050, 0.055)` mag).
2. **Model B variance-scale mismatch between `fit()` and `score()`** (`src/models.py:318-326` vs `360-363`).
3. **Minor `FREEZE.md` vs code discrepancies** (`+2.0` vs `+2.5 mas` parallax tolerance; unimplemented `gaia_dr2_hipparcos2_bnbr` check; color-only vs color+magnitude bins in Model A).
4. **No committed script reproducing the `GRIEF.md` Bulge/crowding audit** and minor fetch/packaging robustness gaps.

---

## 1. Pre-Registration & Blinding Audit — **PASS**

Git history and artifact timestamps verify proper pre-unblinding ordering:

- `1b305af` (`2026-12-13 12:32:34 -0500`): Initial `FREEZE.md` committed before fetching target data.
- `results/controls_summary.json` (`12:50:30 -0500`): Disjoint calibration/control gates run on $3.0 \le \varpi_{\text{Gaia}} < 9.5\text{ mas}$ (`44,607` stars) and LPV positives (`1,570` stars).
- `d1fa6e8` (`12:51:14 -0500`, annotated/tagged `pre-unblind-freeze`): Freezes `src/`, `tests/`, `ASSUMPTIONS.md`, and updated `FREEZE.md`. Two calibration adjustments (`FREEZE.md:71-72` setting $z_B \ge 3.0$ for heavy-tailed $\nu = 2.721$; `FREEZE.md:95` evaluating LPV excursion against $\sigma_{\text{emp}}$) were made strictly on disjoint $105\text{–}333\text{ pc}$ standards and transparently logged pre-unblinding.
- `results/unblinded_results.json` & `results/external_veto_cache.json` (`12:54:54 -0500`): Target 100 pc sample unblinded **after** `pre-unblind-freeze`.
- `ee7b238` (`12:57:01 -0500`): Post-unblinding commit adds `GRIEF.md` and modifies `src/fetch_data.py:469-508` (replacing unsupported SIMBAD ADQL `STRING_AGG` with a two-step `oid` query) and `src/unblind.py:62-92` (restricting SIMBAD/VSX queries to internal-clean triggers). **Verified via `git diff d1fa6e8..6595c00 -- src/ FREEZE.md`:** zero changes to selection cuts, color models, or trigger thresholds.

---

## 2. Clean Fresh-Clone Reproducibility & Resource Audit — **PASS (with minor FP/packaging notes)**

Cloned `6595c00` into a clean temporary directory and executed under Python 3.14.9 (`uv`):

- **`pytest -v` (with `PYTHONPATH=.`):** **9/9 passed** in `7.73 s`. (Note: fails without `PYTHONPATH=.` because the repo has no `pyproject.toml` or `requirements.txt`.)
- **Fresh public data fetch (`src/fetch_data.py`):**
  - `--mode calibration`: `44,607` calibration stars (`sha256: d280264b...`), `1,570` LPV positives (`sha256: 9ac2982d...`).
  - `--mode target`: `20,874` cross-matched 100 pc stars (`sha256: fa6755d4...`), peak RSS `510 MB`.
  - *Robustness defect encountered during audit:* `src/fetch_data.py:72-110` has no HTTP retry logic and `parse_vizier_tsv` (`src/fetch_data.py:56-69`) silently returns `[]` on transient empty VizieR responses (one run returned `Hipparcos-2 rows: 0` without raising; a concurrent IRSA TAP call hit `ConnectionResetError(54)`). Sequential retry succeeded cleanly.
- **`src/controls.py`:** Ran in `8.38 s`, peak RSS **`286.7 MB`** (`< 0.4 GB`). All `15/15` gates, integer counts, recall rates, FPRs, and Model A metrics matched **100% identically**. Minor floating-point differences appeared in `model_b_nu` (`2.7213088` vs `2.7212927`, $\Delta = 1.6 \times 10^{-5}$) and `beta` ($\sim 10^{-8}$) due to `L-BFGS-B` / BLAS version differences across Python environments.
- **`src/unblind.py`:** Ran in `8.90 s`, peak RSS **`337.8 MB`** (`< 0.4 GB`).
  - `results/external_veto_cache.json`: **0 bytes diff (bit-for-bit identical)**.
  - `results/unblinded_results.json` (503 KB): **only 2 lines differed** (`median_delta_hp_b_clean` and `mad_sigma_delta_hp_b_clean`, at the `1.6e-10 mag` level). Every candidate, count, score, `z`-value, and veto reason matched **identically**.

---

## 3. Technical & Statistical Audit

### 3(a). Hipparcos `I/311/hip2` vs `I/239/hip_main` Units & Epoch Propagation — **PASS (minor discrepancies)**
- **Units verified live:** Direct query to Harvard VizieR `I/311/hip2` confirms `RArad` and `DErad` are served in **`deg`** (not radians) and `pmRA` is $\mu_{\alpha*} = \mu_\alpha \cos\delta$ in **`mas/yr`**. The guard at `src/fetch_data.py:182-184` and regression test `tests/test_pipeline.py:186-245` are valid.
- **Epoch propagation (`src/fetch_data.py:128-145`):** $\Delta t = 2016.0 - 1991.25 = 24.75\text{ yr}$ with $\Delta\alpha = \mu_{\alpha*}\Delta t / (3.6\times 10^6 \cos\delta)$ is accurate for non-polar stars; hand-check of `HIP 88739` reproduces `sep_arcsec = 0.0777"`. (Minor caveat: planar approximation + `np.clip(dec, -90, 90)` is inaccurate within $\sim 1^\circ$ of the celestial poles.)
- **Minor `FREEZE.md` vs code mismatches:**
  - `FREEZE.md:24` specifies parallax tolerance `5 * sigma_comb + 2.0 mas`, whereas `src/fetch_data.py:231` implements `+ 2.5 mas` (matching `ASSUMPTIONS.md:60`).
  - `FREEZE.md:24` states *"Verify cross-match IDs against IRSA `gaia_dr2_hipparcos2_bnbr` where available"*, which is not implemented anywhere in `src/`.

### 3(b). Gaia DR3 Synthetic $H_p$ Calibration & Saturation Handling — **MINOR ISSUE**
- **Zero-point & color accuracy:** Verified `< 0.7 mmag` median bias and `3.16–3.62 mmag` MAD scatter across `[0.70, 0.95]`, with `[Fe/H]` slope `0.19 mmag/dex` and spline-vs-poly5 max difference `0.53 mmag`.
- **Saturation (`G < 6.0`):** `ASSUMPTIONS.md:8-21` correctly identifies a `-8.5 mmag` offset at $G < 5.0$ (opposite sign to fading), and Model C (`src/models.py:442-444`) explicitly vetoes all `91` solar analogs with $G < 6.0$. Note that Model B's `g_sat = max(0, 6.5 - G)` (`src/models.py:277`) is trained only on $6.0 \le G \le 10.5$ (`src/models.py:137`) and linearly extrapolated to $G < 6.0$ (the bias reduction at $G < 5.0$ comes largely from the `C*` term $\beta_6 = -0.623$).
- **Model A binning discrepancy:** `FREEZE.md:61` specifies color/magnitude bins $\sigma_{\text{emp}}(c, G)$, but `src/models.py:173,210-218` bins only in color, and 5 of 6 bins clamp to the hardcoded `0.004` floor (`results/controls_summary.json:169-176`).
- **Model B `fit()` vs `score()` variance mismatch (Concrete Mathematical Defect):**
  - `ModelBStudentTHuber.fit()` (`src/models.py:318-326`) fits $(\nu = 2.721, \sigma_0 = 0.00185\text{ mag})$ using `var_known = e_hp^2 + sigma_g^2` **without** `sigma_col`.
  - `ModelBStudentTHuber.score()` (`src/models.py:362-363`) then adds `sigma_col >= 0.003 mag` in quadrature on top of `sigma_0`, inflating `sigma_tot` by ~58% relative to the MLE fit. While conservative (zero FPR), `z_B` is not strictly calibrated to the fitted Student-$t$ likelihood.

### 3(c). Upper-Limit Denominator & Selection-Efficiency Accounting — **REQUIRED REVISION**
`GRIEF.md:51-52` and `STATUS.md:43` claim:
> *"0 / 3,350 clean single solar analogs within 100 pc ... Upper Limit (95% Poisson CL, 0 events): $< 0.090\%$ ($3.0 / 3,350$) for fading $> 0.05\text{ mag}$."*

Three issues must be corrected in `GRIEF.md` and `STATUS.md`:

1. **Exact Poisson constant:** $-\ln(0.05) = 2.99573$, so $2.99573 / 3350 = 0.0894\%$ (whereas $3.0 / 3350 = 0.0896\%$, rounding to `0.090%`).
2. **Post-hoc Bulge/crowding denominator inconsistency:** The frozen `FREEZE.md` pipeline returned **$k = 2$** survivors (`HIP 88739`, `HIP 88650`), for which the strict frozen-pipeline 95% Poisson upper limit is $6.296 / 3350 = 0.188\%$. Refuting both survivors post-hoc via Galactic-Bulge crowding (`|l| < 15°, |b| < 6°`: **34** stars) and/or `RUWE < 0.75` (**20** stars; union **41** stars) requires removing those unsearchable stars from the denominator:
   - Excluding the 34 Bulge stars: $N = 3,316 \implies 2.9957 / 3316 = \mathbf{0.0903\%}$.
   - Excluding Bulge $\cup$ (`RUWE < 0.75`): $N = 3,309 \implies 2.9957 / 3309 = \mathbf{0.0905\%}$.
   - Restricting to uncrowded high latitude $|b| > 20^\circ$: $N = 2,359 \implies 2.9957 / 2359 = \mathbf{0.127\%}$.
3. **Missing detection-efficiency correction near `0.05 mag`:** Independent injection tests ($N = 2,000$ per bin on held-out clean solar-color standards) show that combined Model A+B recall $\epsilon(\Delta H_p)$ drops sharply right above `0.050 mag`:
   - `[0.050, 0.055)` mag: $\epsilon_{AB} = \mathbf{64.90\%}$ (efficiency-adjusted 95% CL on $N = 3,309$: **`< 0.139%`**).
   - `[0.055, 0.060)` mag: $\epsilon_{AB} = \mathbf{92.90\%}$ (efficiency-adjusted 95% CL on $N = 3,309$: **`< 0.097%`**).
   - `[0.050, 0.060)` mag: $\epsilon_{AB} = \mathbf{78.00\%}$ (efficiency-adjusted 95% CL on $N = 3,309$: **`< 0.116%`**).
   - `[0.060, 0.100)` mag: $\epsilon_{AB} = \mathbf{99.85\%}$ (efficiency-adjusted 95% CL on $N = 3,309$: **`< 0.091%`**).
   - `[0.100, 0.500)` mag: $\epsilon_{AB} = \mathbf{100.00\%}$ (95% CL on $N = 3,309$: **`< 0.091%`**).
   
   The headline upper limit must therefore be stated either as **`< 0.091%` for $\Delta H_p \in [0.06, 4.0)\text{ mag}$** (where efficiency is $\ge 99.85\%$, on $N = 3,309$ non-Bulge/normal-RUWE quiet single solar analogs, or `< 0.127%` at $|b| > 20^\circ$), alongside the efficiency-corrected `< 0.116%` (`[0.05, 0.06)` mag) / `< 0.139%` (`[0.050, 0.055)` mag) limits, and explicitly noting that `3,350 / 5,837` (`57.4%`) passed internal Model C (and that Hipparcos itself is magnitude-incomplete at $G \sim 9.5\text{–}10.5$ at $100\text{ pc}$).

### 3(d). Bulge IFOV Crowding Refutations (`HIP 88739`, `HIP 88650`) — **AIRTIGHT (add reproducible script)**
Independently verified against live IRSA `gaia_dr3_source` and freshly fetched `target_100pc.csv`:
- **`HIP 88739` (HD 165409):** $(l, b) = (+4.66^\circ, -2.75^\circ)$, `RUWE = 0.609`, `51` Gaia stars within $15''$ ($\Delta m = +0.0894\text{ mag}$), `229` within $30''$ ($\Delta m = +0.1807\text{ mag}$, brightest $G = 12.91$).
- **`HIP 88650` (HD 165155):** $(l, b) = (+1.38^\circ, -4.32^\circ)$, `RUWE = 0.616`, `59` Gaia stars within $15''$ ($\Delta m = +0.0360\text{ mag}$), `259` within $30''$ ($\Delta m = +0.1425\text{ mag}$, brightest $G = 13.81$).
- **Population checks verified identically:** `34` clean Bulge stars (`median = +0.00362`, `5/34 = 14.71%` with $\Delta H_{p,A} > 0.02$, all having `RUWE` $\in [0.609, 0.662]$); `20/3,350` (`0.60%`) clean stars with `RUWE < 0.75`; `2,359` stars at $|b| > 20^\circ$ (`median = -0.00062`, max $\Delta H_{p,A} = +0.0479$, zero $> 0.05$).
- **Physical validity:** Hipparcos's $\sim 37''$ FWHM IDT instantaneous field of view integrates incoherent background flux into DC photometry (`Hpmag`), whereas Gaia DR3's $\sim 0.4''$ PSF isolates the foreground star. The refutation is airtight.
- **Reproducibility gap:** Add a committed script (e.g., `src/grief_audit.py`) so all `GRIEF.md` Bulge/crowding numbers are reproducible from code rather than ad-hoc runs.

---

## Required Revisions for Acceptance

1. **Fix upper-limit reporting in `GRIEF.md:50-52` and `STATUS.md:43`:**
   - Report the exact Poisson constant ($-\ln(0.05) = 2.9957$), the post-hoc-consistent denominator ($N = 3,309$ excluding Bulge $\cup$ `RUWE < 0.75`, and $N = 2,359$ at $|b| > 20^\circ$, plus the strict frozen-pipeline $k=2$ limit $0.188\%$), and the efficiency-corrected threshold (`< 0.091%` for $\Delta H_p \in [0.06, 4.0)\text{ mag}$ where $\epsilon \ge 99.85\%$, vs `< 0.139%` in `[0.050, 0.055)` mag where $\epsilon = 64.9\%$).
2. **Disclose or reconcile Model B's `sigma_col` omission in `fit()` (`src/models.py:318-326` vs `362-363`)** and the minor `FREEZE.md` vs code deltas (`+2.5 mas`, color-only bins, `gaia_dr2_hipparcos2_bnbr`) in `GRIEF.md` / `ASSUMPTIONS.md`.
3. **Commit a small reproducible audit script** reproducing the `GRIEF.md` Bulge/RUWE/IRSA-crowding numbers, add non-empty/retry guards in `src/fetch_data.py:72-110`, and add `pyproject.toml` or `requirements.txt`.

**VERDICT: MINOR REVISION**
