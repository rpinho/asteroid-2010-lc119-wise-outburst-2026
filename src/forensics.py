"""
Independent 3-Model Forensic Suite for Asteroid Mid-IR Brightening Anomalies.
Frozen prior to unblinding (516809) 2010 LC119.

Models:
  - Model A: Deterministic Forensic Veto Tree (model_a_veto)
  - Model B: Joint Multi-Band Bayesian / BIC Model Comparison (model_b_bic)
  - Model C: Non-Parametric Bootstrap & Permutation Forensics (model_c_nonparam)
"""

from __future__ import annotations
import numpy as np
from scipy import stats


def compute_blend_fraction(
    sep_arcsec: np.ndarray,
    bg_mag: np.ndarray,
    obs_mag: float,
    fwhm_arcsec: float,
) -> float:
    """Gaussian-PSF-weighted fractional flux contamination from static catalog sources."""
    if len(sep_arcsec) == 0 or not np.isfinite(obs_mag):
        return 0.0
    sigma = fwhm_arcsec / 2.354820045
    valid = np.isfinite(sep_arcsec) & np.isfinite(bg_mag)
    if not np.any(valid):
        return 0.0
    sep = np.asarray(sep_arcsec[valid], dtype=float)
    mag = np.asarray(bg_mag[valid], dtype=float)
    psf_weight = np.exp(-0.5 * (sep / sigma) ** 2)
    flux_ratio = 10.0 ** (-0.4 * (mag - obs_mag))
    return float(np.clip(np.sum(psf_weight * flux_ratio), 0.0, 1.0))


def _valid_masks(data: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (valid_w3, valid_w4, h1_flagged) boolean masks."""
    n = len(data["mjd"])
    w3 = np.asarray(data["w3"], dtype=float)
    w3e = np.asarray(data["w3_err"], dtype=float)
    w3s = np.asarray(data["w3_snr"], dtype=float)
    w4 = np.asarray(data["w4"], dtype=float)
    w4e = np.asarray(data["w4_err"], dtype=float)
    w4s = np.asarray(data["w4_snr"], dtype=float)

    valid_w3 = np.isfinite(w3) & np.isfinite(w3e) & (w3e > 0) & (w3s >= 3.0)
    valid_w4 = np.isfinite(w4) & np.isfinite(w4e) & (w4e > 0) & (w4s >= 3.0)

    qual = np.asarray(data.get("qual_frame", np.full(n, 10)), dtype=float)
    saa = np.asarray(data.get("saa_sep", np.full(n, 30.0)), dtype=float)
    astrom = np.asarray(data.get("astrom_offset", np.zeros(n)), dtype=float)
    w3r = np.asarray(data.get("w3_rchi2", np.ones(n)), dtype=float)
    w4r = np.asarray(data.get("w4_rchi2", np.ones(n)), dtype=float)
    fb3 = np.asarray(data.get("f_blend_w3", np.zeros(n)), dtype=float)
    fb4 = np.asarray(data.get("f_blend_w4", np.zeros(n)), dtype=float)
    cc = np.asarray(data.get("cc_flags", ["0000"] * n), dtype=str)
    moon = np.asarray(data.get("moon_masked", ["0000"] * n), dtype=str)

    cc_bad = np.array([len(s) >= 4 and (s[2] != "0" or s[3] != "0") for s in cc], dtype=bool)
    moon_bad = np.array([len(s) >= 4 and (s[2] != "0" or s[3] != "0") for s in moon], dtype=bool)

    rchi2_bad = (valid_w3 & np.isfinite(w3r) & (w3r > 5.0)) | (
        valid_w4 & np.isfinite(w4r) & (w4r > 5.0)
    )
    blend_bad = (fb3 > 0.15) | (fb4 > 0.15)

    h1_flagged = (
        (qual <= 0)
        | cc_bad
        | (saa <= 0)
        | moon_bad
        | (astrom > 3.0)
        | rchi2_bad
        | blend_bad
    )
    return valid_w3, valid_w4, h1_flagged


def _fit_joint_fourier(
    t_days: np.ndarray,
    w3: np.ndarray,
    w3e: np.ndarray,
    w4: np.ndarray,
    w4e: np.ndarray,
    v3: np.ndarray,
    v4: np.ndarray,
    periods_hr: np.ndarray,
    harmonics: int = 2,
) -> dict:
    """
    Vectorized joint weighted least-squares fit of a constant-color periodic Fourier model:
      m_W3(t) = m0 + sum_{k=1..H} [a_k cos(k w t) + b_k sin(k w t)]
      m_W4(t) = m_W3(t) - C0
    """
    t0 = np.min(t_days[v3 | v4])
    dt_hr = (t_days - t0) * 24.0

    t_obs = np.concatenate([dt_hr[v3], dt_hr[v4]])
    y_obs = np.concatenate([w3[v3], w4[v4]])
    s_obs = np.concatenate([w3e[v3], w4e[v4]])
    is_w4 = np.concatenate([np.zeros(np.sum(v3)), np.ones(np.sum(v4))])
    w_inv = 1.0 / s_obs
    n_obs = len(y_obs)
    n_p = len(periods_hr)
    n_params = 2 + 2 * harmonics

    # Build batched design matrix X of shape (n_p, n_obs, n_params)
    X = np.empty((n_p, n_obs, n_params), dtype=float)
    X[:, :, 0] = 1.0
    X[:, :, 1] = -is_w4[None, :]
    omegas = (2.0 * np.pi / periods_hr)[:, None]
    wt = omegas * t_obs[None, :]
    for k in range(1, harmonics + 1):
        phase = k * wt
        X[:, :, 2 * k] = np.cos(phase)
        X[:, :, 2 * k + 1] = np.sin(phase)

    Xw = X * w_inv[None, :, None]
    yw = y_obs * w_inv

    # Normal equations: (Xw^T Xw + eps I) beta = Xw^T yw
    XtX = np.einsum("pni,pnj->pij", Xw, Xw)
    XtX += 1e-10 * np.eye(n_params)[None, :, :]
    Xty = np.einsum("pni,n->pi", Xw, yw)
    betas = np.linalg.solve(XtX, Xty[:, :, None])[:, :, 0]

    preds = np.einsum("pni,pi->pn", X, betas)
    resids = (y_obs[None, :] - preds) * w_inv[None, :]
    chi2s = np.sum(resids * resids, axis=1)

    best_idx = int(np.argmin(chi2s))
    best_chi2 = float(chi2s[best_idx])
    best_p = float(periods_hr[best_idx])
    best_beta = betas[best_idx]

    span_hr = float(np.max(t_obs) - np.min(t_obs))
    grid_t = np.linspace(0.0, max(best_p, span_hr), 400)
    omega = 2.0 * np.pi / best_p
    model_curve = np.full_like(grid_t, best_beta[0])
    for k in range(1, harmonics + 1):
        model_curve += best_beta[2 * k] * np.cos(k * omega * grid_t)
        model_curve += best_beta[2 * k + 1] * np.sin(k * omega * grid_t)

    obs_grid_t = np.linspace(0.0, span_hr, 200)
    obs_curve = np.full_like(obs_grid_t, best_beta[0])
    for k in range(1, harmonics + 1):
        obs_curve += best_beta[2 * k] * np.cos(k * omega * obs_grid_t)
        obs_curve += best_beta[2 * k + 1] * np.sin(k * omega * obs_grid_t)

    dof = max(1, n_obs - (n_params + 1))
    return {
        "best_period_hr": best_p,
        "chi2": best_chi2,
        "dof": dof,
        "chi2_nu": best_chi2 / dof,
        "amp_full_cycle": float(np.ptp(model_curve)),
        "amp_obs_span": float(np.ptp(obs_curve)),
        "color_c0": float(best_beta[1]),
        "beta": best_beta,
        "n_obs": n_obs,
        "k_params": n_params + 1,
    }


def _fit_joint_ramp(
    t_days: np.ndarray,
    w3: np.ndarray,
    w3e: np.ndarray,
    w4: np.ndarray,
    w4e: np.ndarray,
    v3: np.ndarray,
    v4: np.ndarray,
    allow_color_shift: bool = False,
) -> dict:
    """
    Vectorized logistic step/ramp brightening model jointly fit to W3 and W4:
      S(t) = 1 / (1 + exp(-(t - t0) / tau))
      m_W3(t) = m0 + A3 * S(t)
      m_W4(t) = m0 - C0 + A4 * S(t)   [with A4 = A3 if not allow_color_shift]
    """
    t_min = float(np.min(t_days[v3 | v4]))
    t_max = float(np.max(t_days[v3 | v4]))
    span = max(0.05, t_max - t_min)

    t_obs = np.concatenate([t_days[v3], t_days[v4]]) - t_min
    y_obs = np.concatenate([w3[v3], w4[v4]])
    s_obs = np.concatenate([w3e[v3], w4e[v4]])
    is_w4 = np.concatenate([np.zeros(np.sum(v3)), np.ones(np.sum(v4))])
    w_inv = 1.0 / s_obs
    yw = y_obs * w_inv
    n_obs = len(y_obs)

    t0_grid = np.linspace(0.05 * span, 0.95 * span, 19)
    tau_grid = np.array([0.02, 0.05, 0.12, 0.25, 0.50, 1.0]) * span
    T0, TAU = np.meshgrid(t0_grid, tau_grid, indexing="ij")
    t0_flat = T0.ravel()
    tau_flat = TAU.ravel()
    n_g = len(t0_flat)

    z = np.clip(-(t_obs[None, :] - t0_flat[:, None]) / tau_flat[:, None], -40.0, 40.0)
    s_mat = 1.0 / (1.0 + np.exp(z))

    if allow_color_shift:
        n_lin = 4
        k_params = 6
        X = np.empty((n_g, n_obs, n_lin), dtype=float)
        X[:, :, 0] = 1.0
        X[:, :, 1] = -is_w4[None, :]
        X[:, :, 2] = s_mat * (1.0 - is_w4[None, :])
        X[:, :, 3] = s_mat * is_w4[None, :]
    else:
        n_lin = 3
        k_params = 5
        X = np.empty((n_g, n_obs, n_lin), dtype=float)
        X[:, :, 0] = 1.0
        X[:, :, 1] = -is_w4[None, :]
        X[:, :, 2] = s_mat

    Xw = X * w_inv[None, :, None]
    XtX = np.einsum("gni,gnj->gij", Xw, Xw) + 1e-10 * np.eye(n_lin)[None, :, :]
    Xty = np.einsum("gni,n->gi", Xw, yw)
    betas = np.linalg.solve(XtX, Xty[:, :, None])[:, :, 0]

    preds = np.einsum("gni,gi->gn", X, betas)
    resids = (y_obs[None, :] - preds) * w_inv[None, :]
    chi2s = np.sum(resids * resids, axis=1)

    best_idx = int(np.argmin(chi2s))
    best_chi2 = float(chi2s[best_idx])
    dof = max(1, n_obs - k_params)
    return {
        "chi2": best_chi2,
        "dof": dof,
        "chi2_nu": best_chi2 / dof,
        "t0_mjd": float(t0_flat[best_idx] + t_min),
        "tau_days": float(tau_flat[best_idx]),
        "beta": betas[best_idx],
        "n_obs": n_obs,
        "k_params": k_params,
    }


def _color_shift_stats(
    w3: np.ndarray,
    w3e: np.ndarray,
    w4: np.ndarray,
    w4e: np.ndarray,
    mask: np.ndarray,
) -> dict:
    """Weighted color difference between brightest 35% and faintest 35% of W3, plus linear color-mag slope."""
    idx = np.where(mask)[0]
    if len(idx) < 4:
        return {"delta_c": 0.0, "sigma_dc": np.inf, "z_dc": 0.0, "c_mean": np.nan, "c_std": np.nan}
    w3_m = w3[idx]
    c = w3_m - w4[idx]
    ce = np.hypot(w3e[idx], w4e[idx])
    order = np.argsort(w3_m)
    k = max(2, int(round(0.35 * len(order))))
    bright = order[:k]
    faint = order[-k:]

    def wmean(vals, errs):
        wt = 1.0 / np.maximum(errs, 1e-4) ** 2
        return float(np.sum(wt * vals) / np.sum(wt)), float(1.0 / np.sqrt(np.sum(wt)))

    cb, eb = wmean(c[bright], ce[bright])
    cf, ef = wmean(c[faint], ce[faint])
    dc = cb - cf
    sdc = float(np.hypot(eb, ef))
    cm, _ = wmean(c, ce)
    return {
        "delta_c": float(dc),
        "sigma_dc": sdc,
        "z_dc": float(abs(dc) / max(sdc, 1e-6)),
        "c_mean": cm,
        "c_std": float(np.std(c, ddof=1)),
    }


def model_a_veto(data: dict, periods_hr: np.ndarray | None = None) -> dict:
    """Model A: Deterministic Forensic Veto Tree."""
    if periods_hr is None:
        periods_hr = np.geomspace(2.2, 200.0, 250)

    t = np.asarray(data["mjd"], dtype=float)
    w3 = np.asarray(data["w3"], dtype=float)
    w3e = np.asarray(data["w3_err"], dtype=float)
    w4 = np.asarray(data["w4"], dtype=float)
    w4e = np.asarray(data["w4_err"], dtype=float)
    w3r = np.asarray(data.get("w3_rchi2", np.ones_like(t)), dtype=float)
    ref_dw3 = np.asarray(data.get("ref_delta_w3", np.zeros_like(t)), dtype=float)
    phase_deg = float(data.get("phase_angle_deg", 29.0))

    v3, v4, h1_bad = _valid_masks(data)
    c3 = v3 & (~h1_bad)
    c4 = v4 & (~h1_bad)
    cboth = c3 & c4

    n_valid_w3 = int(np.sum(v3))
    n_clean_w3 = int(np.sum(c3))
    n_flagged_w3 = int(np.sum(v3 & h1_bad))

    delta_w3_all = float(np.ptp(w3[v3])) if n_valid_w3 >= 2 else 0.0
    delta_w3_clean = float(np.ptp(w3[c3])) if n_clean_w3 >= 2 else 0.0
    delta_w4_clean = float(np.ptp(w4[c4])) if np.sum(c4) >= 2 else 0.0

    # H1 Gate 1: insufficient clean detections or amplitude collapse after veto
    if n_clean_w3 < 4:
        return {"verdict": "H1", "reason": "insufficient_clean_w3", "n_clean_w3": n_clean_w3, "delta_w3_clean": delta_w3_clean}
    if delta_w3_all >= 0.6 and delta_w3_clean < 0.6:
        return {
            "verdict": "H1",
            "reason": "amplitude_collapses_after_h1_veto",
            "delta_w3_all": delta_w3_all,
            "delta_w3_clean": delta_w3_clean,
            "n_flagged_w3": n_flagged_w3,
        }

    # H1 Gate 2: Co-framed reference star zero-point drift
    if np.std(ref_dw3[c3]) > 0.05 and delta_w3_clean > 0.1:
        r_ref, _ = stats.pearsonr(ref_dw3[c3], w3[c3])
        if np.isfinite(r_ref) and r_ref > 0.6 and np.ptp(ref_dw3[c3]) > 0.3 * delta_w3_clean:
            return {"verdict": "H1", "reason": "reference_star_zp_drift", "r_ref": float(r_ref)}

    # Flat / Noise check
    w3_wt = 1.0 / w3e[c3] ** 2
    w3_mean = np.sum(w3_wt * w3[c3]) / np.sum(w3_wt)
    chi2_flat_w3 = float(np.sum(((w3[c3] - w3_mean) / w3e[c3]) ** 2))
    chi2_nu_flat = chi2_flat_w3 / max(1, n_clean_w3 - 1)
    if delta_w3_clean < 0.5 or chi2_nu_flat < 2.0:
        return {
            "verdict": "FLAT",
            "reason": "consistent_with_constant_flux",
            "delta_w3_clean": delta_w3_clean,
            "chi2_nu_flat": chi2_nu_flat,
        }

    # H3 Gate: Color shift or PSF broadening
    cstats = _color_shift_stats(w3, w3e, w4, w4e, cboth)
    if abs(cstats["delta_c"]) >= 0.20 and cstats["z_dc"] >= 3.0:
        return {
            "verdict": "H3",
            "reason": "significant_color_shift",
            "delta_c": cstats["delta_c"],
            "z_dc": cstats["z_dc"],
            "delta_w3_clean": delta_w3_clean,
        }
    if np.sum(c3 & np.isfinite(w3r)) >= 6 and np.std(w3r[c3]) > 1e-4:
        r_psf, p_psf = stats.pearsonr(-w3[c3], w3r[c3])
        if np.isfinite(r_psf) and r_psf > 0.6 and p_psf < 0.01 and np.max(w3r[c3]) > 2.5:
            return {
                "verdict": "H3",
                "reason": "psf_broadening_with_brightness",
                "r_psf": float(r_psf),
                "p_psf": float(p_psf),
                "max_w3rchi2": float(np.max(w3r[c3])),
            }

    # H2 Gate: Constant-color periodic triaxial rotation
    rot = _fit_joint_fourier(t, w3, w3e, w4, w4e, c3, c4, periods_hr, harmonics=2)
    amp_eff = min(rot["amp_full_cycle"], max(delta_w3_clean, rot["amp_obs_span"]))
    a_b_raw = 10.0 ** (0.4 * amp_eff)
    a_b_corr = 10.0 ** (0.4 * amp_eff / (1.0 + 0.022 * phase_deg))

    # Also test monotonic ramp to check if non-periodic step fits vastly better than periodic
    ramp = _fit_joint_ramp(t, w3, w3e, w4, w4e, c3, c4, allow_color_shift=False)

    if rot["chi2_nu"] <= 2.5 and a_b_corr <= 4.0:
        # Check whether a sharp non-periodic step beats even the best periodic model by a huge margin
        # (e.g., a sudden step-function jump that a 2-harmonic Fourier cannot match)
        if ramp["chi2"] < rot["chi2"] - 12.0 and delta_w3_clean >= 1.0 and n_clean_w3 >= 8:
            return {
                "verdict": "H4",
                "reason": "sharp_nonperiodic_constant_color_step",
                "delta_w3_clean": delta_w3_clean,
                "rot_chi2_nu": rot["chi2_nu"],
                "ramp_chi2_nu": ramp["chi2_nu"],
                "a_b_raw": float(a_b_raw),
                "a_b_corr": float(a_b_corr),
                "delta_c": cstats["delta_c"],
            }
        return {
            "verdict": "H2",
            "reason": "consistent_with_triaxial_rotation",
            "best_period_hr": rot["best_period_hr"],
            "rot_chi2_nu": rot["chi2_nu"],
            "ramp_chi2_nu": ramp["chi2_nu"],
            "delta_w3_clean": delta_w3_clean,
            "delta_w4_clean": delta_w4_clean,
            "a_b_raw": float(a_b_raw),
            "a_b_corr": float(a_b_corr),
            "delta_c": cstats["delta_c"],
            "z_dc": cstats["z_dc"],
        }

    # H4 Residual Gate
    if delta_w3_clean >= 1.0 and n_clean_w3 >= 8:
        return {
            "verdict": "H4",
            "reason": "survives_h1_h2_h3_vetoes",
            "delta_w3_clean": delta_w3_clean,
            "rot_chi2_nu": rot["chi2_nu"],
            "ramp_chi2_nu": ramp["chi2_nu"],
            "a_b_raw": float(a_b_raw),
            "a_b_corr": float(a_b_corr),
            "delta_c": cstats["delta_c"],
        }

    return {
        "verdict": "H2",
        "reason": "fallback_rotation_marginal",
        "best_period_hr": rot["best_period_hr"],
        "rot_chi2_nu": rot["chi2_nu"],
        "delta_w3_clean": delta_w3_clean,
    }


def model_b_bic(data: dict, periods_hr: np.ndarray | None = None) -> dict:
    """Model B: Joint Multi-Band Bayesian / BIC Model Comparison."""
    if periods_hr is None:
        periods_hr = np.geomspace(2.2, 200.0, 250)

    t = np.asarray(data["mjd"], dtype=float)
    w3 = np.asarray(data["w3"], dtype=float)
    w3e = np.asarray(data["w3_err"], dtype=float)
    w4 = np.asarray(data["w4"], dtype=float)
    w4e = np.asarray(data["w4_err"], dtype=float)
    ref_dw3 = np.asarray(data.get("ref_delta_w3", np.zeros_like(t)), dtype=float)

    v3, v4, h1_bad = _valid_masks(data)
    c3 = v3 & (~h1_bad)
    c4 = v4 & (~h1_bad)

    n_clean_w3 = int(np.sum(c3))
    delta_w3_all = float(np.ptp(w3[v3])) if np.sum(v3) >= 2 else 0.0
    delta_w3_clean = float(np.ptp(w3[c3])) if n_clean_w3 >= 2 else 0.0

    # H1 explicit likelihood check
    if n_clean_w3 < 4 or (delta_w3_all >= 0.6 and delta_w3_clean < 0.6):
        return {"verdict": "H1", "reason": "h1_flagged_frames_drive_signal", "delta_w3_all": delta_w3_all, "delta_w3_clean": delta_w3_clean}
    if np.std(ref_dw3[c3]) > 0.05 and delta_w3_clean > 0.1:
        r_ref, _ = stats.pearsonr(ref_dw3[c3], w3[c3])
        if np.isfinite(r_ref) and r_ref > 0.6 and np.ptp(ref_dw3[c3]) > 0.3 * delta_w3_clean:
            return {"verdict": "H1", "reason": "reference_star_zp_drift", "r_ref": float(r_ref)}

    # Stack clean W3 + W4 for M0, M2, M3, M4
    y_obs = np.concatenate([w3[c3], w4[c4]])
    s_obs = np.concatenate([w3e[c3], w4e[c4]])
    is_w4 = np.concatenate([np.zeros(np.sum(c3)), np.ones(np.sum(c4))])
    n_obs = len(y_obs)
    ln_n = np.log(max(2, n_obs))

    # M0: Flat constant flux (2 params: m30, C0)
    w_inv = 1.0 / s_obs
    X0 = np.column_stack([np.ones(n_obs), -is_w4])
    b0, _, _, _ = np.linalg.lstsq(X0 * w_inv[:, None], y_obs * w_inv, rcond=None)
    chi2_m0 = float(np.sum(((y_obs - X0 @ b0) * w_inv) ** 2))
    bic_m0 = chi2_m0 + 2 * ln_n

    # M2: Constant-color 2-harmonic periodic rotator (7 params)
    m2 = _fit_joint_fourier(t, w3, w3e, w4, w4e, c3, c4, periods_hr, harmonics=2)
    bic_m2 = m2["chi2"] + m2["k_params"] * ln_n

    # M3: Color-shifting outburst/ramp (6 params)
    m3 = _fit_joint_ramp(t, w3, w3e, w4, w4e, c3, c4, allow_color_shift=True)
    bic_m3 = m3["chi2"] + m3["k_params"] * ln_n

    # M4: Constant-color non-periodic surge (5 params)
    m4 = _fit_joint_ramp(t, w3, w3e, w4, w4e, c3, c4, allow_color_shift=False)
    bic_m4 = m4["chi2"] + m4["k_params"] * ln_n

    bics = {"FLAT": bic_m0, "H2": bic_m2, "H3": bic_m3, "H4": bic_m4}

    # Decision rule (bug-fixed pre-unblinding):
    # H4 is nested inside H3 (Delta_k = -1), so H4 vs H3 cannot differ by -10 in BIC.
    # Instead: H4 requires Delta_BIC(H4 vs min(FLAT, H2)) <= -10.0 AND H3 does NOT beat H4 by >= 4.0.
    best_passive = min(bic_m0, bic_m2)
    h3_beats_h4 = (bic_m3 <= bic_m4 - 4.0)
    if bic_m0 <= min(bic_m2, bic_m3, bic_m4) + 6.0:
        verdict = "FLAT"
    elif h3_beats_h4 and bic_m3 < bic_m2 - 4.0:
        verdict = "H3"
    elif bic_m4 <= best_passive - 10.0 and not h3_beats_h4 and delta_w3_clean >= 1.0 and n_clean_w3 >= 8:
        verdict = "H4"
    elif bic_m3 < bic_m2 - 6.0 and h3_beats_h4:
        verdict = "H3"
    else:
        verdict = "H2"

    return {
        "verdict": verdict,
        "bics": {k: float(v) for k, v in bics.items()},
        "delta_bic_m4_vs_passive": float(bic_m4 - best_passive),
        "delta_bic_m3_vs_m4": float(bic_m3 - bic_m4),
        "best_period_hr": m2["best_period_hr"],
        "m2_chi2_nu": m2["chi2_nu"],
        "m3_chi2_nu": m3["chi2_nu"],
        "m4_chi2_nu": m4["chi2_nu"],
        "delta_w3_clean": delta_w3_clean,
    }


def model_c_nonparam(
    data: dict,
    n_boot: int = 500,
    rng: np.random.Generator | None = None,
) -> dict:
    """Model C: Non-Parametric Bootstrap & Permutation Forensics."""
    if rng is None:
        rng = np.random.default_rng(42)

    t = np.asarray(data["mjd"], dtype=float)
    w3 = np.asarray(data["w3"], dtype=float)
    w3e = np.asarray(data["w3_err"], dtype=float)
    w4 = np.asarray(data["w4"], dtype=float)
    w4e = np.asarray(data["w4_err"], dtype=float)
    astrom = np.asarray(data.get("astrom_offset", np.zeros_like(t)), dtype=float)
    w3r = np.asarray(data.get("w3_rchi2", np.ones_like(t)), dtype=float)
    fb3 = np.asarray(data.get("f_blend_w3", np.zeros_like(t)), dtype=float)
    ref_dw3 = np.asarray(data.get("ref_delta_w3", np.zeros_like(t)), dtype=float)

    v3, v4, h1_bad = _valid_masks(data)
    c3 = v3 & (~h1_bad)
    c4 = v4 & (~h1_bad)
    cboth = c3 & c4

    n_clean_w3 = int(np.sum(c3))
    delta_w3_all = float(np.ptp(w3[v3])) if np.sum(v3) >= 2 else 0.0
    delta_w3_clean = float(np.ptp(w3[c3])) if n_clean_w3 >= 2 else 0.0

    # 1. H1 non-parametric check
    if n_clean_w3 < 4 or (delta_w3_all >= 0.6 and delta_w3_clean < 0.6):
        return {"verdict": "H1", "reason": "h1_veto_amplitude_drop", "delta_w3_clean": delta_w3_clean}

    # Permutation test on all valid W3 frames: are bright frames significantly worse in astrom/rchi2/blend?
    idx_v3 = np.where(v3)[0]
    order_v3 = idx_v3[np.argsort(w3[idx_v3])]
    k35 = max(2, int(round(0.35 * len(order_v3))))
    bright_i = order_v3[:k35]
    faint_i = order_v3[-k35:]

    def perm_p_greater(arr):
        obs_diff = float(np.mean(arr[bright_i]) - np.mean(arr[faint_i]))
        if obs_diff <= 0:
            return 1.0, obs_diff
        pool = np.concatenate([arr[bright_i], arr[faint_i]])
        n_b = len(bright_i)
        cnt = 0
        for _ in range(n_boot):
            perm = rng.permutation(pool)
            if np.mean(perm[:n_b]) - np.mean(perm[n_b:]) >= obs_diff:
                cnt += 1
        return float((cnt + 1) / (n_boot + 1)), obs_diff

    p_ast, diff_ast = perm_p_greater(astrom)
    p_rchi, diff_rchi = perm_p_greater(w3r)
    p_fb, diff_fb = perm_p_greater(fb3)

    if (p_ast < 0.01 and diff_ast > 1.0) or (p_fb < 0.01 and diff_fb > 0.10):
        return {"verdict": "H1", "reason": "bright_frames_anomalous_astrom_or_blend", "p_ast": p_ast, "p_fb": p_fb}

    if np.std(ref_dw3[c3]) > 0.05 and delta_w3_clean > 0.1:
        r_ref, _ = stats.spearmanr(ref_dw3[c3], w3[c3])
        if np.isfinite(r_ref) and r_ref > 0.6 and np.ptp(ref_dw3[c3]) > 0.3 * delta_w3_clean:
            return {"verdict": "H1", "reason": "reference_star_zp_drift", "rho_ref": float(r_ref)}

    # Flatness check via bootstrap of W3 variance vs measurement error
    w3_c = w3[c3]
    w3e_c = w3e[c3]
    if delta_w3_clean < 0.5 or float(np.std(w3_c, ddof=1)) < 1.6 * float(np.median(w3e_c)):
        return {"verdict": "FLAT", "reason": "within_photometric_scatter", "delta_w3_clean": delta_w3_clean}

    # 2. Weighted bootstrap of W3 - W4 color shift
    cstats = _color_shift_stats(w3, w3e, w4, w4e, cboth)
    ci_lo, ci_hi = 0.0, 0.0
    if np.sum(cboth) >= 6:
        idx_b = np.where(cboth)[0]
        boot_dc = np.empty(n_boot)
        for b in range(n_boot):
            samp = rng.choice(idx_b, size=len(idx_b), replace=True)
            w3_s, w3e_s, w4_s, w4e_s = w3[samp], w3e[samp], w4[samp], w4e[samp]
            c_s = w3_s - w4_s
            ce_s = np.hypot(w3e_s, w4e_s)
            ord_s = np.argsort(w3_s)
            k35_s = max(2, int(round(0.35 * len(ord_s))))
            wt_b = 1.0 / np.maximum(ce_s[ord_s[:k35_s]], 1e-4) ** 2
            wt_f = 1.0 / np.maximum(ce_s[ord_s[-k35_s:]], 1e-4) ** 2
            boot_dc[b] = np.sum(wt_b * c_s[ord_s[:k35_s]]) / np.sum(wt_b) - np.sum(wt_f * c_s[ord_s[-k35_s:]]) / np.sum(wt_f)
        ci_lo, ci_hi = float(np.percentile(boot_dc, 2.5)), float(np.percentile(boot_dc, 97.5))
        if (ci_lo > 0.05 or ci_hi < -0.05) and abs(cstats["delta_c"]) >= 0.20:
            return {
                "verdict": "H3",
                "reason": "bootstrap_color_shift",
                "delta_c": cstats["delta_c"],
                "ci_95": [ci_lo, ci_hi],
            }

    if p_rchi < 0.01 and diff_rchi > 0.8 and np.max(w3r[c3]) > 2.5:
        return {"verdict": "H3", "reason": "bright_frames_psf_broadened", "p_rchi": p_rchi, "diff_rchi": diff_rchi}

    # 3. Non-parametric monotonicity vs periodicity (Spearman rho + Stellingwerf PDM)
    t_c = t[c3]
    rho_t, p_rho = stats.spearmanr(t_c, w3_c)
    rho_t = float(rho_t) if np.isfinite(rho_t) else 0.0
    p_rho = float(p_rho) if np.isfinite(p_rho) else 1.0

    # Stellingwerf PDM (5 phase bins) strictly over folding periods P <= 0.65 * span_hr
    # (P >= span_hr does not phase-fold; it merely bins contiguous time!)
    var_tot = float(np.var(w3_c, ddof=1))
    dt_hr = (t_c - np.min(t_c)) * 24.0
    span_hr = float(np.max(dt_hr))
    max_pdm_p = max(4.0, 0.65 * span_hr)
    pdm_periods = np.geomspace(2.2, max_pdm_p, 160)
    best_theta = 1.0
    best_pdm_p = np.nan
    if var_tot > 0 and n_clean_w3 >= 8:
        n_bins = 5
        for p_hr in pdm_periods:
            phase = (dt_hr / p_hr) % 1.0
            bins = np.floor(phase * n_bins).astype(int)
            bins = np.clip(bins, 0, n_bins - 1)
            s2_num = 0.0
            s2_den = 0
            for bi in range(n_bins):
                vals = w3_c[bins == bi]
                if len(vals) >= 2:
                    s2_num += (len(vals) - 1) * float(np.var(vals, ddof=1))
                    s2_den += len(vals) - 1
            if s2_den >= 3:
                theta = (s2_num / s2_den) / var_tot
                if theta < best_theta:
                    best_theta = float(theta)
                    best_pdm_p = float(p_hr)

    # Strict monotonicity + poor multi-cycle PDM + large constant-color amplitude => H4
    if abs(rho_t) >= 0.72 and p_rho < 0.005 and best_theta > 0.35 and delta_w3_clean >= 1.0 and n_clean_w3 >= 8:
        verdict = "H4"
    else:
        verdict = "H2"

    return {
        "verdict": verdict,
        "spearman_rho_t": rho_t,
        "spearman_p_t": p_rho,
        "best_pdm_theta": best_theta,
        "best_pdm_period_hr": best_pdm_p,
        "delta_c": cstats["delta_c"],
        "ci_95_dc": [ci_lo, ci_hi],
        "p_astrom_perm": p_ast,
        "p_rchi2_perm": p_rchi,
        "p_blend_perm": p_fb,
        "delta_w3_clean": delta_w3_clean,
    }


def consensus_verdict(res_a: dict, res_b: dict, res_c: dict) -> str:
    """
    Conservative consensus across the 3 independent models:
    - H4 is ONLY declared if at least 2 of 3 models (including Model B BIC) declare H4.
    - Otherwise, majority vote (breaking 3-way ties in favor of Model B).
    """
    va, vb, vc = res_a["verdict"], res_b["verdict"], res_c["verdict"]
    votes = [va, vb, vc]
    if votes.count("H4") >= 2 and vb == "H4":
        return "H4"
    # If not consensus H4, replace single-model H4 votes with H2 for majority
    adj = ["H2" if v == "H4" else v for v in votes]
    for label in ("H1", "FLAT", "H3", "H2"):
        if adj.count(label) >= 2:
            return label
    return vb if vb != "H4" else "H2"


def run_all_models(data: dict, n_boot: int = 500, seed: int = 42) -> dict:
    """Run all 3 frozen models + consensus on a target or synthetic lightcurve."""
    periods = np.geomspace(2.2, 200.0, 250)
    ra = model_a_veto(data, periods_hr=periods)
    rb = model_b_bic(data, periods_hr=periods)
    rc = model_c_nonparam(data, n_boot=n_boot, rng=np.random.default_rng(seed))
    cons = consensus_verdict(ra, rb, rc)
    return {"model_a": ra, "model_b": rb, "model_c": rc, "consensus": cons}
