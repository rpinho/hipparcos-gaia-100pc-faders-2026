"""Permanent pytest regression suite for alien_hipparcos_gaia_faders."""

from __future__ import annotations

import math

from unittest.mock import MagicMock, patch

import numpy as np
import pytest

from src.fetch_data import (
    crossmatch_hip_gaia,
    fetch_vizier_table,
    parse_tap_csv,
    parse_vizier_tsv,
    propagate_hip_to_gaia_epoch,
)
from src.grief_audit import icrs_to_galactic_deg, poisson_ul_95
from src.models import (
    ModelASplineZ,
    ModelBStudentTHuber,
    ModelCContaminationVeto,
    compute_abs_mg,
    riello_c_star,
    riello_sigma_c_star,
    select_solar_analogs,
)


def test_sign_convention_fading_is_positive():
    """FREEZE.md sign convention: Delta_Hp = Hp_Gaia_synth - Hp_Hip > 0 means FADED."""
    rng = np.random.default_rng(42)
    n = 1500
    c = rng.uniform(0.35, 1.55, size=n)
    g = rng.uniform(6.2, 10.2, size=n)
    # Realistic smooth Hp - G(c) color curve
    true_offset = 0.05 + 0.12 * c + 0.06 * (c**2)
    hp = g + true_offset + rng.normal(0.0, 0.006, size=n)
    e_hp = np.full(n, 0.002)
    g_snr = np.full(n, 1000.0)
    ef = 1.162004 + 0.011464 * c + 0.049255 * c**2 - 0.005879 * c**3

    ma = ModelASplineZ().fit(c, g, hp, e_hp)
    mb = ModelBStudentTHuber().fit(c, g, hp, e_hp, g_snr, ef)

    # Star that FADED by +0.15 mag in Gaia (Gaia G is 0.15 mag fainter than expected)
    c_test = np.array([0.82, 0.82])
    g_base = np.array([8.0, 8.0])
    hp_base = g_base + (0.05 + 0.12 * c_test + 0.06 * c_test**2)
    # index 0: faded by +0.15 mag; index 1: brightened by -0.15 mag
    g_obs = np.array([8.15, 7.85])
    ef_test = 1.162004 + 0.011464 * c_test + 0.049255 * c_test**2 - 0.005879 * c_test**3

    sa = ma.score(c_test, g_obs, hp_base, np.array([0.002, 0.002]))
    sb = mb.score(c_test, g_obs, hp_base, np.array([0.002, 0.002]), np.array([1000.0, 1000.0]), ef_test)

    assert sa["delta_hp_a"][0] == pytest.approx(0.15, abs=0.01)
    assert sa["delta_hp_a"][1] == pytest.approx(-0.15, abs=0.01)
    assert bool(sa["trigger_a"][0]) is True
    assert bool(sa["trigger_a"][1]) is False

    assert sb["delta_hp_b"][0] == pytest.approx(0.15, abs=0.01)
    assert sb["delta_hp_b"][1] == pytest.approx(-0.15, abs=0.01)
    assert bool(sb["trigger_b"][0]) is True
    assert bool(sb["trigger_b"][1]) is False


def test_epoch_propagation_cos_dec_and_wrap():
    """Verify Hipparcos 1991.25 -> Gaia 2016.0 proper motion propagation."""
    ra = np.array([359.999, 10.0])
    dec = np.array([0.0, 60.0])
    # pmRA = pm_ra * cos(dec) = +1000 mas/yr (= 1 arcsec/yr); over 24.75 yr -> 24.75 arcsec
    pmra = np.array([1000.0, 1000.0])
    pmdec = np.array([0.0, -1000.0])

    ra2, dec2 = propagate_hip_to_gaia_epoch(ra, dec, pmra, pmdec, dt_yr=24.75)
    # At dec=0, dra = 24.75 / 3600 = 0.006875 deg -> wraps past 360 to ~0.005875 deg
    assert ra2[0] == pytest.approx((359.999 + 24.75 / 3600.0) % 360.0, abs=1e-7)
    # At dec=60, cos(60)=0.5 -> dra = 2 * 24.75 / 3600 deg
    assert ra2[1] == pytest.approx(10.0 + (24.75 / 3600.0) / math.cos(math.radians(60.0)), abs=1e-7)
    assert dec2[1] == pytest.approx(60.0 - 24.75 / 3600.0, abs=1e-7)


def test_riello_c_star_zero_on_locus():
    """Riello et al. (2021) C* must vanish on the nominal polynomial locus."""
    c = np.array([0.3, 0.82, 2.5, 4.5])
    ef = np.array([
        1.154360 + 0.033772 * 0.3 + 0.032277 * 0.09,
        1.162004 + 0.011464 * 0.82 + 0.049255 * 0.82**2 - 0.005879 * 0.82**3,
        1.162004 + 0.011464 * 2.5 + 0.049255 * 2.5**2 - 0.005879 * 2.5**3,
        1.057572 + 0.140537 * 4.5,
    ])
    c_star = riello_c_star(c, ef)
    assert np.allclose(c_star, 0.0, atol=1e-12)
    sig = riello_sigma_c_star(np.array([8.0]))[0]
    assert 0.005 < sig < 0.01


def test_model_c_veto_catches_contaminants_and_passes_clean_star():
    """Model C must independently flag RUWE, saturation, Hipparcos multiplicity, SIMBAD, and VSX."""
    clean = {
        "phot_g_mean_mag": 8.0,
        "bp_rp": 0.82,
        "phot_bp_rp_excess_factor": 1.201,
        "ruwe": 1.02,
        "non_single_star": 0,
        "phot_variable_flag": "NOT_AVAILABLE",
        "ipd_frac_multi_peak": 0.0,
        "ipd_gof_harmonic_amplitude": 0.01,
        "hip_nc": 1,
        "hip_va": 0,
        "shp": 0.012,
        "hip_f2": 0.5,
        "hip1_hvar_type": "C",
        "hip1_mult_flag": "",
        "hip1_comb_mag": "",
    }
    res = ModelCContaminationVeto.evaluate_row(clean)
    assert res["veto_passed"] is True
    assert res["veto_reasons"] == []

    # High RUWE binary
    b1 = dict(clean, ruwe=2.1)
    assert ModelCContaminationVeto.evaluate_row(b1)["veto_passed"] is False

    # Bright star saturation G < 6.0
    b2 = dict(clean, phot_g_mean_mag=5.2)
    r2 = ModelCContaminationVeto.evaluate_row(b2)
    assert r2["veto_passed"] is False
    assert r2["saturation_risk"] is True

    # Hipparcos blended binary CombMag='*'
    b3 = dict(clean, hip1_comb_mag="*")
    assert ModelCContaminationVeto.evaluate_row(b3)["veto_passed"] is False

    # SIMBAD SB* veto
    r4 = ModelCContaminationVeto.evaluate_row(clean, simbad_info={"otype": "SB*", "all_otypes": "Star|SB*"})
    assert r4["veto_passed"] is False

    # VSX variable veto
    r5 = ModelCContaminationVeto.evaluate_row(clean, vsx_info={"Name": "V1234", "Type": "BY"})
    assert r5["veto_passed"] is False


def test_select_solar_analogs_cuts():
    """Verify exact FREEZE.md Section 3 distance, color, and M_G cuts."""
    base = {
        "hip": 1,
        "parallax": 20.0,  # 50 pc -> DM = 3.49485
        "parallax_over_error": 200.0,
        "phot_g_mean_mag": 8.16,  # M_G = 4.665 (solar twin!)
        "bp_rp": 0.82,
        "hpmag": 8.30,
        "phot_g_mean_flux_over_error": 1000.0,
        "phot_bp_mean_flux_over_error": 500.0,
        "phot_rp_mean_flux_over_error": 500.0,
    }
    giant = dict(base, hip=2, phot_g_mean_mag=4.5)  # M_G = 1.0 -> giant
    far_star = dict(base, hip=3, parallax=9.5)  # 105 pc -> outside 100 pc
    red_dwarf = dict(base, hip=4, bp_rp=1.40)  # too red

    sel = select_solar_analogs([base, giant, far_star, red_dwarf])
    assert [r["hip"] for r in sel] == [1]
    assert compute_abs_mg(np.array([8.16]), np.array([20.0]))[0] == pytest.approx(4.66515, abs=1e-4)


def test_parse_vizier_tsv():
    sample = (
        "# comment\n"
        "HIP\tHpmag\tB-V\n"
        "\tmag\tmag\n"
        "------\t-------\t------\n"
        "100\t8.1234\t0.650\n"
        "101\t9.5000\t0.710\n"
    )
    rows = parse_vizier_tsv(sample)
    assert len(rows) == 2
    assert rows[0]["HIP"] == "100"
    assert rows[1]["B-V"] == "0.710"


def test_parse_tap_csv_regression_parallax_error_column():
    """Regression test: valid CSV header containing 'parallax_error' must not be misread as TAP ERROR."""
    csv_text = "source_id,parallax,parallax_error,phot_g_mean_mag\n123456789,12.5,0.02,8.1\n"
    rows = parse_tap_csv(csv_text)
    assert len(rows) == 1
    assert rows[0]["source_id"] == "123456789"
    assert rows[0]["parallax_error"] == "0.02"

    with pytest.raises(RuntimeError):
        parse_tap_csv("<VOTABLE><INFO name='QUERY_STATUS' value='ERROR'/></VOTABLE>")


def test_crossmatch_hip2_rarad_in_degrees_regression():
    """Regression test: VizieR I/311/hip2 returns RArad/DErad in degrees, not radians."""
    hip2 = [
        {
            "HIP": "4",
            "RArad": "0.00838188",
            "DErad": "-51.89354611",
            "Plx": "7.45",
            "e_Plx": "0.50",
            "pmRA": "62.64",
            "pmDE": "0.19",
            "Hpmag": "8.1498",
            "e_Hpmag": "0.0015",
            "sHp": "0.012",
            "B-V": "0.65",
            "e_B-V": "0.01",
            "V-I": "0.70",
            "Nc": "1",
            "Sn": "5",
            "F2": "0.5",
            "VA": "0",
        }
    ]
    # Propagate expected 2016.0 coordinates
    ra2016, dec2016 = propagate_hip_to_gaia_epoch(
        np.array([0.00838188]), np.array([-51.89354611]), np.array([62.64]), np.array([0.19])
    )
    gaia = [
        {
            "source_id": "999999999",
            "ra": f"{ra2016[0]:.8f}",
            "dec": f"{dec2016[0]:.8f}",
            "parallax": "7.50",
            "parallax_error": "0.02",
            "parallax_over_error": "375.0",
            "pmra": "62.6",
            "pmdec": "0.2",
            "phot_g_mean_mag": "8.05",
            "phot_bp_mean_mag": "8.45",
            "phot_rp_mean_mag": "7.63",
            "bp_rp": "0.82",
            "phot_g_mean_flux_over_error": "1000.0",
            "phot_bp_mean_flux_over_error": "500.0",
            "phot_rp_mean_flux_over_error": "500.0",
            "phot_bp_rp_excess_factor": "1.201",
            "ruwe": "1.01",
            "non_single_star": "0",
            "phot_variable_flag": "NOT_AVAILABLE",
            "ipd_frac_multi_peak": "0",
            "ipd_gof_harmonic_amplitude": "0.01",
            "teff_gspphot": "5800",
            "logg_gspphot": "4.4",
            "mh_gspphot": "0.0",
        }
    ]
    matched = crossmatch_hip_gaia(hip2, {}, gaia, max_sep_arcsec=3.0)
    assert len(matched) == 1
    assert matched[0]["hip"] == 4
    assert matched[0]["sep_arcsec"] < 0.05


def test_model_b_heavy_tail_student_t_sensitivity_regression():
    """Regression test: Model B with heavy-tailed Student-t (nu~2.7) must still detect 0.07 mag faders."""
    rng = np.random.default_rng(123)
    n = 2000
    c = rng.uniform(0.35, 1.55, size=n)
    g = rng.uniform(6.2, 10.2, size=n)
    true_offset = 0.05 + 0.12 * c + 0.06 * (c**2)
    # Heavy-tailed Student-t(df=2.8) noise with small core scatter (like real Hipparcos-Gaia standards)
    noise = rng.standard_t(df=2.8, size=n) * 0.0022
    hp = g + true_offset + noise
    e_hp = np.full(n, 0.0015)
    g_snr = np.full(n, 1500.0)
    ef = 1.162004 + 0.011464 * c + 0.049255 * c**2 - 0.005879 * c**3

    mb = ModelBStudentTHuber().fit(c, g, hp, e_hp, g_snr, ef)
    # Test 0.07 mag fader vs 0.00 mag null
    c_t = np.array([0.82, 0.82])
    g_base = np.array([8.0, 8.0])
    hp_t = g_base + (0.05 + 0.12 * c_t + 0.06 * c_t**2)
    g_t = np.array([8.07, 8.00])
    ef_t = 1.162004 + 0.011464 * c_t + 0.049255 * c_t**2 - 0.005879 * c_t**3
    sb = mb.score(c_t, g_t, hp_t, np.array([0.0015, 0.0015]), np.array([1500.0, 1500.0]), ef_t)
    assert bool(sb["trigger_b"][0]) is True
    assert bool(sb["trigger_b"][1]) is False


def test_poisson_ul_95_exact_math():
    """Lock exact Poisson 95% CL upper-limit math and efficiency adjustments."""
    # Exact k=0 constant: -ln(0.05) = 2.99573227...
    assert poisson_ul_95(0, 3309, 1.0) == pytest.approx(-math.log(0.05) / 3309.0, rel=1e-9)
    assert poisson_ul_95(0, 3309, 0.9985) * 100.0 == pytest.approx(0.09067, abs=5e-4)
    assert poisson_ul_95(0, 3309, 0.6490) * 100.0 == pytest.approx(0.13950, abs=5e-4)
    assert poisson_ul_95(0, 2359, 1.0) * 100.0 == pytest.approx(0.12699, abs=5e-4)
    # Strict frozen k=2 on N=3350: chi2.ppf(0.95, 6)/2 = 6.2957936
    assert poisson_ul_95(2, 3350, 1.0) * 100.0 == pytest.approx(0.18793, abs=5e-4)
    with pytest.raises(ValueError):
        poisson_ul_95(0, 0, 1.0)
    with pytest.raises(ValueError):
        poisson_ul_95(0, 100, 0.0)


def test_icrs_to_galactic_bulge_coords():
    """Lock Galactic coordinate conversion for HIP 88739, HIP 88650 (Bulge), and HIP 113786 (high lat)."""
    ra = np.array([271.731581, 271.489352, 345.650814])
    dec = np.array([-26.294399, -29.917254, 76.503999])
    l_s, b = icrs_to_galactic_deg(ra, dec)
    assert l_s[0] == pytest.approx(4.66, abs=0.05)
    assert b[0] == pytest.approx(-2.75, abs=0.05)
    assert l_s[1] == pytest.approx(1.38, abs=0.05)
    assert b[1] == pytest.approx(-4.32, abs=0.05)
    assert abs(b[2]) > 14.0


def test_fetch_vizier_retry_and_empty_guard():
    """Regression test: transient empty VizieR responses retry instead of silently returning []."""
    empty_resp = MagicMock(status_code=200, text="# empty transient response\n")
    valid_resp = MagicMock(
        status_code=200,
        text="HIP\tHpmag\n\tmag\n----\t-----\n100\t8.1234\n",
    )
    with patch("src.fetch_data.requests.request", side_effect=[empty_resp, valid_resp]), patch(
        "src.fetch_data.time.sleep"
    ):
        rows = fetch_vizier_table("I/311/hip2", ["HIP", "Hpmag"], {"Plx": ">=10"}, max_retries=2)
    assert len(rows) == 1
    assert rows[0]["HIP"] == "100"

    # Persistent empty raises when allow_empty=False, returns [] when allow_empty=True
    with patch("src.fetch_data.requests.request", return_value=empty_resp), patch("src.fetch_data.time.sleep"):
        with pytest.raises(RuntimeError):
            fetch_vizier_table("I/311/hip2", ["HIP"], {}, max_retries=2, allow_empty=False)
        assert fetch_vizier_table("B/vsx/vsx", ["Name"], {}, max_retries=1, allow_empty=True) == []




