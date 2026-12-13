# Blind 24.75-Year Hipparcos–Gaia DR3 Search for Slowly Fading Solar Analogs Within 100 pc

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25163598.svg)](https://doi.org/10.5281/zenodo.25163598)

A blind, pre-registered photometric technosignature search comparing **Hipparcos (epoch 1991.25)** and **Gaia DR3 (epoch 2016.0)** over a **24.75-year** baseline across **20,874** cross-matched stars within 100 pc (`5,837` solar analogs; `3,350` internal-clean; `3,309` non-Bulge, normal-`RUWE`), calibrated strictly on a disjoint `105–333 pc` reference shell (`44,607` stars) before unblinding.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, statistical analysis, adversarial refutation, and independent blind `CLEAN_ROOM` refereeing (Rounds 1 and 2) were performed with AI assistance. All counts, controls, crowding audits, and exact Poisson 95% CL upper limits are reproduced bit-for-bit from public VizieR, IRSA Gaia DR3 TAP, SIMBAD, and AAVSO VSX catalogs and locked by 12 automated pytest regression tests. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 2 ([`REFEREE_R2.md`](REFEREE_R2.md); Round 1 minor revision report in [`REFEREE_R1.md`](REFEREE_R1.md)), with zero post-freeze modifications to `FREEZE.md`, `src/models.py`, or `src/controls.py`.

---

## Headline Result

**Clean null result (`0` credible slow-fading technosignature solar analogs over 24.75 years across `3,309` non-Bulge, normal-`RUWE` 100 pc solar analogs), plus discovery of a Galactic-Bulge Hipparcos-IFOV background crowding bias:**

- **Pre-unblinding control gates (`15/15 PASS`, disjoint `105–333 pc` shell):**
  - Held-out clean validation standards (`N = 7,752`): **`0 / 7,752`** Model A+B false positives (`FPR = 0.00000`).
  - Scrambled/bootstrap nulls (`N = 3,000`): **`0 / 3,000`** Model A+B false positives (`FPR = 0.00000`).
  - Synthetic slow-fading injections (`N = 3,000`): `99.89%` recall in `[0.06, 0.10)` mag, `100.00%` in `[0.10, 0.50)` mag, `2.83%` sub-threshold `[0.03, 0.04)` mag.
  - Long-Period Variable (LPV) positives (`N = 1,155`, `sHp >= 0.15`): `80.69%` (Model A) / `79.91%` (Model B) excursion recovery; `100.00%` (`1,155 / 1,155`) Model C veto rate.
- **Unblinded 100 pc target sample:**
  - `20,874` cross-matched Hipparcos–Gaia DR3 stars within 100 pc $\to$ `5,837` solar analogs ($0.70 \le G_{\text{BP}} - G_{\text{RP}} \le 0.95$, $3.80 \le M_G \le 5.60$) $\to$ `3,350` passing internal Model C (`57.39%` retention; bulk MAD $\sigma = 0.00316\text{ mag}$ in Model A, `0.00337 mag` in Model B).
  - **3 internal-clean A+B triggers:**
    1. **HIP 113786 (HD 218028, $\Delta H_{p,A} = +0.1664\text{ mag}$):** Vetoed by frozen external catalogs — SIMBAD (`**`, `V*`, `Ro*`, `X`) & AAVSO VSX (`ASAS J230236+7630.3`, `ROT`, $P = 2.598\text{ d}$).
    2. **HIP 88739 (HD 165409, $\Delta H_{p,A} = +0.0577\text{ mag}$, $\Delta H_{p,B} = +0.0532\text{ mag}$):** Passed frozen Model C, **refuted** in [`GRIEF.md`](GRIEF.md) / [`src/grief_audit.py`](src/grief_audit.py) as a Galactic-Bulge Hipparcos-IFOV ($\text{FWHM} \approx 37''$) crowding blend ($l = +4.66^\circ, b = -2.75^\circ$, `RUWE = 0.609`; `51` Gaia stars within $15''$ contributing $+0.0894\text{ mag}$, `229` within $30''$ contributing $+0.1806\text{ mag}$).
    3. **HIP 88650 (HD 165155, $\Delta H_{p,A} = +0.0519\text{ mag}$, $\Delta H_{p,B} = +0.0541\text{ mag}$):** Passed frozen Model C, **refuted** as the same Galactic-Bulge Hipparcos-IFOV crowding blend ($l = +1.38^\circ, b = -4.32^\circ$, `RUWE = 0.616`; `59` Gaia stars within $15''$ contributing $+0.0360\text{ mag}$, `259` within $30''$ contributing $+0.1425\text{ mag}$).
- **Exact Efficiency-Adjusted 95% Poisson CL Upper Limits** ($\mu_{95}(k=0) = -\ln(0.05) = 2.995732$, $\mu_{95}(k=2) = 6.295794$, reproduced by [`src/grief_audit.py`](src/grief_audit.py)):

| Regime / Sample | $k$ | Searchable $N$ | $\Delta H_p$ Range (mag) | Recall $\epsilon_{AB}$ | Exact 95% CL Upper Limit |
|---|---:|---:|---|---:|---:|
| **Post-hoc non-Bulge $\cap$ normal-RUWE** (excl. 41 Bulge $\cup$ `RUWE < 0.75`) | **0** | **3,309** | **`[0.06, 4.0)`** | **`99.80%`** | **`< 0.091%`** (`0.0907%`) |
| Post-hoc non-Bulge $\cap$ normal-RUWE | 0 | 3,309 | `[0.055, 0.060)` | `93.20%` | **`< 0.097%`** (`0.0971%`) |
| Post-hoc non-Bulge $\cap$ normal-RUWE | 0 | 3,309 | `[0.050, 0.060)` | `77.90%` | **`< 0.116%`** (`0.1162%`) |
| Post-hoc non-Bulge $\cap$ normal-RUWE | 0 | 3,309 | `[0.050, 0.055)` | `63.75%` | **`< 0.142%`** (`0.1420%`) |
| **Uncrowded high latitude (`|b| > 20°`)** | **0** | **2,359** | **`[0.06, 4.0)`** | **`99.80%`** | **`< 0.127%`** (`0.1272%`) |
| **Strict frozen pipeline** (no post-hoc Bulge veto) | **2** | **3,350** | **`> 0.05`** | — (raw) | **`< 0.188%`** (`0.1879%`) |

### Key Physical Caveats & Disclosed Implementation Deltas (see [`GRIEF.md`](GRIEF.md) & [`ASSUMPTIONS.md`](ASSUMPTIONS.md))

1. **Galactic-Bulge Hipparcos-IFOV crowding bias:** Any future Hipparcos–Gaia fading search must include a pre-registered Gaia $15''$/$30''$ background-flux blend veto ($\Delta m_{\text{bg,15''}} < 0.01\text{ mag}$) and lower `RUWE >= 0.75` flag, as Gaia's internal BP/RP excess factor $C^*$ only probes $\sim 2''\text{–}3''$.
2. **Hipparcos magnitude incompleteness at 100 pc:** Hipparcos becomes incomplete at $G \sim 9.5\text{–}10.5\text{ mag}$ ($M_G \approx 4.5\text{–}5.5$ at 100 pc); the `5,837` solar analogs are the Hipparcos-observed subset, not a volume-complete census.
3. **Catastrophic or strongly reddened fading:** Cross-matching enforces `max_mag_diff = 4.0 mag`, and target selection uses 2016 Gaia DR3 color/luminosity cuts ($G_{\text{BP}} - G_{\text{RP}} \in [0.70, 0.95]$, $M_G \in [3.80, 5.60]$).
4. **Disclosed `FREEZE.md`-vs-code deltas:** Model B's `sigma_col` variance-scale conservatism between `fit()` and `score()` (+ `g_sat` extrapolation below $G=6$), `+2.5 mas` vs `+2.0 mas` parallax tolerance, unimplemented `gaia_dr2_hipparcos2_bnbr` check, and Model A color-only binning with `0.004 mag` floor are explicitly documented in [`GRIEF.md`](GRIEF.md) §4.

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Photometric, astrometric & selection assumptions with numerical proofs
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Pre-unblinding freeze specification (untouched since pre-unblind-freeze)
├── GRIEF.md                        # Adversarial audit, Bulge crowding refutation & exact 95% CL table
├── LICENSE                         # CC-BY-4.0
├── README.md                       # This file
├── REFEREE_R1.md                   # Independent blind CLEAN_ROOM referee audit — Round 1 (MINOR REVISION)
├── REFEREE_R2.md                   # Independent blind CLEAN_ROOM referee audit — Round 2 (VERDICT: ACCEPT)
├── STATUS.md                       # Summary of control gates, unblinding & R2 verification
├── pyproject.toml                  # Packaging & pytest configuration (pythonpath = ["."])
├── results/
│   ├── controls_summary.json       # 15/15 pre-unblinding control gate metrics
│   ├── external_veto_cache.json    # Cached SIMBAD & AAVSO VSX veto responses for triggers
│   ├── grief_audit.json            # Programmatic Bulge/RUWE/high-lat stats & exact 95% CL upper limits
│   ├── grief_crowding_cache.json   # IRSA Gaia DR3 5"/15"/30" background flux accounting for triggers
│   └── unblinded_results.json      # Full unblinded 100 pc solar-analog results
├── src/
│   ├── __init__.py
│   ├── controls.py                 # Pre-unblinding 15-gate calibration, injection & null control suite
│   ├── fetch_data.py               # VizieR, IRSA Gaia DR3 TAP, SIMBAD & VSX fetchers with retry/guards
│   ├── grief_audit.py              # Reproducible Bulge crowding & exact efficiency-adjusted 95% CL audit
│   ├── models.py                   # Model A (B-spline Z), Model B (Huber+Student-t), Model C (Vetter)
│   └── unblind.py                  # Blind-locked 100 pc solar-analog unblinding pipeline
└── tests/
    └── test_pipeline.py            # 12 permanent pytest regression tests
```

---

## Quick Reproduction

Requires Python 3.9+, `numpy`, `scipy`, `requests`, and `pytest`.

```bash
# 1. Run all 12 permanent regression tests (bare pytest works via pyproject.toml)
pytest -v

# 2. (Optional) Re-fetch raw public catalogs and reproduce all 3 result JSONs from scratch
python3 -m src.fetch_data --mode calibration
python3 -m src.controls
python3 -m src.fetch_data --mode target
python3 -m src.unblind
python3 -m src.grief_audit
```

---

## Citation

If you use this code, protocol, or analysis, please cite:

- Pinho, R. (2026). *Blind 24.75-Year Hipparcos–Gaia DR3 Search for Slowly Fading Solar Analogs Within 100 pc* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25163598 (Concept DOI: https://doi.org/10.5281/zenodo.25163597)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## License

This repository is released under **Creative Commons Attribution 4.0 International (CC BY 4.0)**. See [`LICENSE`](LICENSE).
