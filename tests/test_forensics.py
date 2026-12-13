"""Permanent pytest regression suite for (516809) 2010 LC119 forensic pipeline."""

import sys
import os
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from forensics import compute_blend_fraction, run_all_models, consensus_verdict
from calibrate_controls import simulate_case


def test_blend_fraction_gaussian_psf():
    # Exact center of PSF, equal magnitude -> blend fraction = 1.0
    fb = compute_blend_fraction(np.array([0.0]), np.array([10.0]), obs_mag=10.0, fwhm_arcsec=6.5)
    assert np.isclose(fb, 1.0, atol=1e-6)
    # At half-FWHM (3.25"), weight = 0.5, equal mag -> 0.5
    fb_half = compute_blend_fraction(np.array([3.25]), np.array([10.0]), obs_mag=10.0, fwhm_arcsec=6.5)
    assert np.isclose(fb_half, 0.5, atol=1e-3)
    # 2.5 mag fainter at center -> 0.10
    fb_faint = compute_blend_fraction(np.array([0.0]), np.array([12.5]), obs_mag=10.0, fwhm_arcsec=6.5)
    assert np.isclose(fb_faint, 0.1, atol=1e-4)
    # Far away (20") -> negligible
    fb_far = compute_blend_fraction(np.array([20.0]), np.array([10.0]), obs_mag=10.0, fwhm_arcsec=6.5)
    assert fb_far < 1e-6


def test_upper_limits_excluded():
    """Regression test: ph_qual='U' (NaN sigmpro / snr < 3) must NOT create fake brightening."""
    data = simulate_case("FLAT", seed=101)
    # Inject a bogus bright upper limit with NaN error and SNR < 2
    data["w3"][0] = 8.0
    data["w3_err"][0] = np.nan
    data["w3_snr"][0] = 1.2
    res = run_all_models(data, n_boot=100, seed=42)
    assert res["consensus"] == "FLAT"


def test_h1_blend_veto():
    data = simulate_case("H1", seed=202)
    res = run_all_models(data, n_boot=100, seed=42)
    assert res["consensus"] == "H1"


def test_h2_triaxial_rotator_recovery():
    data = simulate_case("H2", seed=303)
    res = run_all_models(data, n_boot=100, seed=42)
    assert res["consensus"] == "H2"


def test_h3_color_shifting_outburst_recovery():
    data = simulate_case("H3", seed=404)
    res = run_all_models(data, n_boot=100, seed=42)
    assert res["consensus"] == "H3"


def test_h4_constant_color_sharp_step_recovery():
    data = simulate_case("H4", seed=505)
    res = run_all_models(data, n_boot=100, seed=42)
    assert res["consensus"] == "H4"


def test_consensus_requires_model_b_for_h4():
    """H4 consensus gate must require Model B BIC support."""
    v = consensus_verdict({"verdict": "H4"}, {"verdict": "H2"}, {"verdict": "H4"})
    assert v == "H2"
    v2 = consensus_verdict({"verdict": "H4"}, {"verdict": "H4"}, {"verdict": "H2"})
    assert v2 == "H4"


def test_regression_nested_h4_vs_h3_bic():
    """Regression: H4 nested inside H3 must compare Delta_BIC <= -10 against passive (FLAT/H2), not H3."""
    data = simulate_case("H4", seed=505)
    res = run_all_models(data, n_boot=100, seed=42)
    assert res["model_b"]["verdict"] == "H4"
    assert res["model_b"]["delta_bic_m4_vs_passive"] <= -10.0


def test_regression_pdm_period_cap():
    """Regression: PDM must only test multi-cycle periods P <= 0.65 * span_hr."""
    data = simulate_case("H4", seed=505)
    res = run_all_models(data, n_boot=100, seed=42)
    span_hr = (np.max(data["mjd"]) - np.min(data["mjd"])) * 24.0
    assert res["model_c"]["best_pdm_period_hr"] <= 0.65 * span_hr + 1e-6
    assert res["model_c"]["verdict"] == "H4"


def test_regression_color_evolution_and_spearman_metrics():
    """Regression (R1 #3.1 & #3.4): Verify programmatic E1/E2 color shift, no-gap linear slope, and n=18 vs n=14 Spearman."""
    import pandas as pd
    from unblind_lc119 import compute_color_evolution_metrics, monochromatic_t_bb_from_w3_w4

    # Synthetic 18-frame clean lightcurve with a -0.40 mag color warming between E1 and E2
    mjds = np.linspace(55361.3, 55363.2, 18)
    w3 = np.linspace(9.6, 8.0, 18)
    col = np.where(mjds < 55362.55, 2.33, 1.93)
    w4 = w3 - col
    df = pd.DataFrame({
        "mjd": mjds,
        "w3mpro": w3,
        "w3sigmpro": np.full(18, 0.04),
        "w4mpro": w4,
        "w4sigmpro": np.full(18, 0.12),
        "w3_minus_w4": col,
        "delta_au": np.full(18, 1.62),
        "scan_id": ["05520a"] * 18,
        "valid_w3": np.ones(18, dtype=bool),
        "valid_w4": np.array([False] * 4 + [True] * 14, dtype=bool),
        "h1_flagged": np.zeros(18, dtype=bool),
    })
    m = compute_color_evolution_metrics(df)
    assert m["spearman_w3_clean18"]["n"] == 18
    assert m["spearman_w3_joint14"]["n"] == 14
    assert np.isclose(m["spearman_w3_clean18"]["rho"], -1.0, atol=1e-6)
    assert np.isclose(m["epoch2_minus_epoch1"]["delta_c"], -0.40, atol=1e-6)
    assert m["epoch2_minus_epoch1"]["z_sigma"] > 4.0
    assert m["linear_trend_clean14"]["slope_mag_per_day"] < -0.2
    assert m["contiguous_6v6"]["delta_c"] < -0.2
    assert m["ascending_only_a_scan"]["delta_c"] < -0.3
    assert 215.0 < monochromatic_t_bb_from_w3_w4(2.334) < 222.0
    assert 253.0 < monochromatic_t_bb_from_w3_w4(1.928) < 260.0


def test_regression_multiepoch_ref_drift_not_vacuous():
    """Regression (R1 #3.3): Multi-epoch (>=6 frames) ref-star drift must ignore 1-frame stars that force median=0."""
    import pandas as pd
    from unblind_lc119 import compute_multiepoch_ref_drift

    rows = []
    # 20 single-epoch stars (would force naive median residual to 0.0000)
    for i in range(20):
        rows.append({"ra": 352.0 + i * 0.02, "dec": 0.0, "mjd": 55362.1, "w3mpro": 9.0, "w4mpro": 7.0})
    # 1 multi-epoch star with 8 frames having a true +0.05 mag E2 - E1 color shift
    for j, mjd in enumerate([55362.05, 55362.15, 55362.25, 55362.35, 55362.70, 55362.85, 55363.00, 55363.15]):
        shift = 0.05 if mjd >= 55362.60 else 0.0
        rows.append({"ra": 353.5, "dec": 0.1, "mjd": mjd, "w3mpro": 9.0 + shift, "w4mpro": 7.0})
    res = compute_multiepoch_ref_drift(pd.DataFrame(rows), min_frames=6)
    assert res["n_stars"] == 1
    assert res["n_rows"] == 8
    assert np.isclose(res["e2_minus_e1_dcol_mean"], 0.05, atol=1e-6)


