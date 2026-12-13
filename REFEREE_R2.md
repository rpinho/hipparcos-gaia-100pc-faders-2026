# REFEREE_R2.md — Blind Clean-Room R2 Verification Report

**Target Repository:** `hipparcos-gaia-100pc-faders-2026` (source lane `alien_hipparcos_gaia_faders`)
**Audited Commit:** `8c8c171d30e1b3d6a324c557c5494bd6504fe19c` (`HEAD -> main`, Lead #12)
**Audit Date (UTC):** 2026-12-13
**Standard:** Blind clean-room verification protocol
**Verdict:** **`VERDICT: ACCEPT`**

---

## R2 Verification Checklist

1. **Frozen Pre-Unblinding Integrity (`git diff d1fa6e8..8c8c171 -- FREEZE.md src/models.py src/controls.py`):**
   - **PASS (0 bytes diff).** `FREEZE.md`, `src/models.py`, and `src/controls.py` are completely untouched since `pre-unblind-freeze` (`d1fa6e8`).

2. **R1 Item 1 — Reproducible `src/grief_audit.py` & Exact Denominator/Efficiency-Adjusted 95% CL Upper Limits:**
   - **PASS.** `src/grief_audit.py` (`results/grief_audit.json`) programmatically reproduces all Bulge/high-latitude population statistics (`34` Bulge, `20` `RUWE < 0.75`, `41` union, `3,309` searchable non-Bulge/normal-RUWE, `2,359` at `|b| > 20°`), IRSA Gaia DR3 5"/15"/30" crowding flux sums (`HIP 88739`, `HIP 88650`, `HIP 113786`), fine-grained near-threshold injection recall (`N = 2,000`/bin), and exact Garwood/Poisson 95% CL upper limits (`poisson_ul_95` using `chi2.ppf(0.95, 2*(k+1))/2`).
   - All arithmetic verified independently against `GRIEF.md:58-71` and `STATUS.md:43-46`:
     - Post-hoc non-Bulge $\cap$ normal-RUWE ($N = 3,309, k = 0$): **`< 0.091%`** (`0.0907%`) for $\Delta H_p \in [0.06, 4.0)\text{ mag}$ ($\epsilon_{AB} = 99.80\%$), **`< 0.097%`** in `[0.055, 0.060)` ($\epsilon_{AB} = 93.20\%$), **`< 0.116%`** in `[0.050, 0.060)` ($\epsilon_{AB} = 77.90\%$), **`< 0.142%`** in `[0.050, 0.055)` ($\epsilon_{AB} = 63.75\%$).
     - Uncrowded high latitude $|b| > 20^\circ$ ($N = 2,359, k = 0$): **`< 0.127%`** (`0.1272%` for $[0.06, 4.0)\text{ mag}$).
     - Strict frozen pipeline ($N = 3,350, k = 2$, no post-hoc Bulge veto): **`< 0.188%`** (`0.1879%`).
   - Hipparcos $G \sim 9.5\text{–}10.5$ incompleteness at 100 pc is explicitly disclosed (`GRIEF.md:43`, `STATUS.md:47`).

3. **R1 Item 2 — Explicit `FREEZE.md`-vs-Code Disclosures:**
   - **PASS.** `GRIEF.md:49-54` and `STATUS.md:47` explicitly and accurately disclose Model B's `sigma_col` variance-scale mismatch between `fit()` and `score()` (plus `g_sat` extrapolation below $G=6$), the `+2.5 mas` vs `+2.0 mas` parallax tolerance, the unimplemented `gaia_dr2_hipparcos2_bnbr` check, and Model A's color-only binning with `0.004 mag` floor.

4. **R1 Item 3 — Packaging, Fetch Guards, and Permanent Regression Tests:**
   - **PASS.** `pyproject.toml` added (`pythonpath = ["."]`, `testpaths = ["tests"]`); `src/fetch_data.py:72-158` adds `_request_with_retry` exponential backoff and a non-empty VizieR response guard (`allow_empty=True` for VSX cone searches); `tests/test_pipeline.py:282-327` adds 3 permanent regression tests (`test_poisson_ul_95_exact_math`, `test_icrs_to_galactic_bulge_coords`, `test_fetch_vizier_retry_and_empty_guard`).
   - Verified in a clean fresh clone of `8c8c171`: **bare `pytest -v` passed `12/12` in `1.12 s`** with no `PYTHONPATH` override.

---

## Final Decision

All R1 revision items are completely resolved with zero remaining fatal, statistical, or reproducibility defects.

**VERDICT: ACCEPT**
