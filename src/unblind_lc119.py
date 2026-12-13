"""
Unblinding & Full Forensic Analysis for (516809) 2010 LC119.
Runs the frozen 3-model forensic suite (from commit 59a971e) on:
  1. Real WISE 4-band L1b detections of (516809) 2010 LC119
  2. Real co-framed static reference star null tracks from the EXACT same WISE frames
Saves full machine-readable output to results/unblind_lc119.json.
"""

from __future__ import annotations
import json
import os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq

from forensics import compute_blend_fraction, run_all_models, _valid_masks, _fit_joint_fourier, _fit_joint_ramp, _color_shift_stats


# WISE zero-mag flux densities & isophotal wavelengths (Wright et al. 2010)
_H_PLANCK = 6.62607015e-34
_C_LIGHT = 2.99792458e8
_K_BOLTZ = 1.380649e-23
_AU_M = 1.495978707e11
_F0_W3, _F0_W4 = 31.674, 8.363
_L3_UM, _L4_UM = 11.5608, 22.0883


def _planck_b_nu(lam_um: float, temp_k: float) -> float:
    lam = lam_um * 1e-6
    nu = _C_LIGHT / lam
    return float((2.0 * _H_PLANCK * nu**3 / _C_LIGHT**2) / np.expm1(_H_PLANCK * nu / (_K_BOLTZ * temp_k)))


def monochromatic_t_bb_from_w3_w4(w3_minus_w4: float) -> float:
    """Monochromatic (11.56 / 22.09 um) blackbody color temperature from Vega W3 - W4."""
    def f(t_k: float) -> float:
        ratio = (_planck_b_nu(_L3_UM, t_k) / _F0_W3) / (_planck_b_nu(_L4_UM, t_k) / _F0_W4)
        return -2.5 * np.log10(ratio) - w3_minus_w4
    return float(brentq(f, 80.0, 2000.0))


def effective_diameter_km(w3_mag: float, temp_k: float, delta_au: float, eps: float = 0.9) -> float:
    """Effective isothermal blackbody diameter D_eff (km) from W3 flux density and T_BB."""
    f_w3_si = _F0_W3 * (10.0 ** (-0.4 * w3_mag)) * 1e-26
    b3 = _planck_b_nu(_L3_UM, temp_k)
    r_m = (delta_au * _AU_M) * np.sqrt(f_w3_si / (np.pi * eps * b3))
    return float(2.0 * r_m / 1000.0)


def _weighted_mean_err(vals: np.ndarray, errs: np.ndarray) -> tuple[float, float]:
    wt = 1.0 / np.maximum(errs, 1e-6) ** 2
    mean = float(np.sum(wt * vals) / np.sum(wt))
    err = float(1.0 / np.sqrt(np.sum(wt)))
    return mean, err


def _weighted_linear_slope(x: np.ndarray, y: np.ndarray, y_err: np.ndarray) -> dict:
    """Weighted linear regression y = a + b * (x - x0)."""
    w = 1.0 / np.maximum(y_err, 1e-6) ** 2
    x0 = float(np.mean(x))
    dx = x - x0
    X = np.column_stack([np.ones_like(dx), dx])
    XtWX = X.T @ (w[:, None] * X)
    cov = np.linalg.inv(XtWX)
    beta = cov @ (X.T @ (w * y))
    slope = float(beta[1])
    slope_err = float(np.sqrt(cov[1, 1]))
    return {
        "n": int(len(x)),
        "slope_mag_per_day": slope,
        "slope_err": slope_err,
        "z_sigma": float(abs(slope) / max(slope_err, 1e-9)),
    }


def compute_color_evolution_metrics(df: pd.DataFrame) -> dict:
    """Programmatically compute all headline color-evolution, T_BB, D_eff, and Spearman metrics."""
    clean_w3 = df[(~df["h1_flagged"]) & df["valid_w3"]].copy()
    clean_both = df[(~df["h1_flagged"]) & df["valid_w3"] & df["valid_w4"]].copy()
    clean_both["c_err"] = np.hypot(clean_both["w3sigmpro"].values, clean_both["w4sigmpro"].values)

    rho18, p18 = stats.spearmanr(clean_w3["mjd"].values, clean_w3["w3mpro"].values)
    rho14, p14 = stats.spearmanr(clean_both["mjd"].values, clean_both["w3mpro"].values)

    delta_med = float(np.nanmedian(clean_w3["delta_au"].values))

    def epoch_summary(sub: pd.DataFrame) -> dict:
        c_m, c_e = _weighted_mean_err(sub["w3_minus_w4"].values, sub["c_err"].values)
        w3_m, w3_e = _weighted_mean_err(sub["w3mpro"].values, sub["w3sigmpro"].values)
        w4_m, w4_e = _weighted_mean_err(sub["w4mpro"].values, sub["w4sigmpro"].values)
        t_bb = monochromatic_t_bb_from_w3_w4(c_m)
        d_eff = effective_diameter_km(float(np.median(sub["w3mpro"].values)), t_bb, delta_med)
        return {
            "n": int(len(sub)),
            "c_wmean": c_m,
            "c_werr": c_e,
            "w3_wmean": w3_m,
            "w3_werr": w3_e,
            "w4_wmean": w4_m,
            "w4_werr": w4_e,
            "t_bb_k": t_bb,
            "d_eff_km": d_eff,
        }

    e1 = clean_both[(clean_both["mjd"] >= 55362.00) & (clean_both["mjd"] <= 55362.45)]
    e2 = clean_both[clean_both["mjd"] >= 55362.60]
    s1 = epoch_summary(e1)
    s2 = epoch_summary(e2)
    dc = s2["c_wmean"] - s1["c_wmean"]
    edc = float(np.hypot(s1["c_werr"], s2["c_werr"]))

    # No-gap robustness checks: linear trends (n=14 all clean, n=12 high-SNR MJD>=55362.0),
    # contiguous 6-vs-6 split, and ascending-only (a-scan) split
    lin14 = _weighted_linear_slope(clean_both["mjd"].values, clean_both["w3_minus_w4"].values, clean_both["c_err"].values)
    hi12 = clean_both[clean_both["mjd"] >= 55362.00].sort_values("mjd")
    lin12 = _weighted_linear_slope(hi12["mjd"].values, hi12["w3_minus_w4"].values, hi12["c_err"].values)

    half = len(hi12) // 2
    c_first, e_first = _weighted_mean_err(hi12["w3_minus_w4"].values[:half], hi12["c_err"].values[:half])
    c_last, e_last = _weighted_mean_err(hi12["w3_minus_w4"].values[half:], hi12["c_err"].values[half:])
    dc_contig = c_last - c_first
    edc_contig = float(np.hypot(e_first, e_last))

    asc = clean_both[clean_both["scan_id"].astype(str).str.endswith("a")]
    asc_e1 = asc[(asc["mjd"] >= 55362.00) & (asc["mjd"] <= 55362.45)]
    asc_e2 = asc[asc["mjd"] >= 55362.60]
    ca1, ea1 = _weighted_mean_err(asc_e1["w3_minus_w4"].values, asc_e1["c_err"].values)
    ca2, ea2 = _weighted_mean_err(asc_e2["w3_minus_w4"].values, asc_e2["c_err"].values)
    dc_asc = ca2 - ca1
    edc_asc = float(np.hypot(ea1, ea2))

    return {
        "spearman_w3_clean18": {"n": int(len(clean_w3)), "rho": float(rho18), "p": float(p18)},
        "spearman_w3_joint14": {"n": int(len(clean_both)), "rho": float(rho14), "p": float(p14)},
        "epoch1_high_snr": s1,
        "epoch2_high_snr": s2,
        "epoch2_minus_epoch1": {
            "delta_c": float(dc),
            "err_dc": edc,
            "z_sigma": float(abs(dc) / max(edc, 1e-9)),
            "delta_t_bb_k": float(s2["t_bb_k"] - s1["t_bb_k"]),
            "delta_w3": float(s2["w3_wmean"] - s1["w3_wmean"]),
            "delta_w4": float(s2["w4_wmean"] - s1["w4_wmean"]),
        },
        "linear_trend_clean14": lin14,
        "linear_trend_high_snr12": lin12,
        "contiguous_6v6": {
            "n_first": int(half),
            "n_last": int(len(hi12) - half),
            "delta_c": float(dc_contig),
            "err_dc": edc_contig,
            "z_sigma": float(abs(dc_contig) / max(edc_contig, 1e-9)),
        },
        "ascending_only_a_scan": {
            "n_e1": int(len(asc_e1)),
            "n_e2": int(len(asc_e2)),
            "delta_c": float(dc_asc),
            "err_dc": edc_asc,
            "z_sigma": float(abs(dc_asc) / max(edc_asc, 1e-9)),
        },
    }


def compute_multiepoch_ref_drift(refs: pd.DataFrame, min_frames: int = 6) -> dict:
    """
    Compute non-vacuous E2 - E1 zero-point & color drift on multi-epoch static reference stars
    (strictly >= min_frames distinct MJDs, avoiding the single-epoch self-median-subtraction trap).
    """
    if len(refs) == 0:
        return {"n_stars": 0, "n_rows": 0}
    r = refs.copy()
    r["star_key"] = (
        np.round(r["ra"].values / 0.0015).astype(int).astype(str)
        + "_"
        + np.round(r["dec"].values / 0.0015).astype(int).astype(str)
    )
    r["col"] = r["w3mpro"] - r["w4mpro"]
    counts = r.groupby("star_key")["mjd"].nunique()
    good_keys = counts[counts >= min_frames].index
    rg = r[r["star_key"].isin(good_keys)].copy()
    if len(rg) == 0:
        return {"n_stars": 0, "n_rows": 0}

    rg["dw3"] = rg["w3mpro"] - rg.groupby("star_key")["w3mpro"].transform("median")
    rg["dw4"] = rg["w4mpro"] - rg.groupby("star_key")["w4mpro"].transform("median")
    rg["dcol"] = rg["col"] - rg.groupby("star_key")["col"].transform("median")

    e1 = rg[(rg["mjd"] >= 55362.00) & (rg["mjd"] <= 55362.45)]
    e2 = rg[rg["mjd"] >= 55362.60]

    def diff_stats(col_name: str) -> tuple[float, float]:
        v1 = e1[col_name].values
        v2 = e2[col_name].values
        if len(v1) < 2 or len(v2) < 2:
            return float("nan"), float("nan")
        d = float(np.mean(v2) - np.mean(v1))
        se = float(np.hypot(np.std(v1, ddof=1) / np.sqrt(len(v1)), np.std(v2, ddof=1) / np.sqrt(len(v2))))
        return d, se

    dw3_m, dw3_se = diff_stats("dw3")
    dw4_m, dw4_se = diff_stats("dw4")
    dcol_m, dcol_se = diff_stats("dcol")

    return {
        "min_frames": int(min_frames),
        "n_stars": int(len(good_keys)),
        "n_rows": int(len(rg)),
        "n_e1": int(len(e1)),
        "n_e2": int(len(e2)),
        "e2_minus_e1_dw3_mean": dw3_m,
        "e2_minus_e1_dw3_se": dw3_se,
        "e2_minus_e1_dw4_mean": dw4_m,
        "e2_minus_e1_dw4_se": dw4_se,
        "e2_minus_e1_dcol_mean": dcol_m,
        "e2_minus_e1_dcol_se": dcol_se,
    }


DATA_DIR = "data"
RESULTS_DIR = "results"


def build_reference_star_tracks(refs: pd.DataFrame) -> tuple[dict, list[dict]]:
    """
    Group co-framed reference stars by sky position (within 3 arcsec) to:
      1. Compute per-(scan_id, frame_num) median zero-point offset ref_delta_w3 / ref_delta_w4
      2. Build real-data null lightcurve tracks for static stars seen in >= 8 frames
    """
    if len(refs) == 0:
        return {}, []

    # Round RA/Dec to 0.001 deg (~3.6 arcsec) for fast grouping of static stars
    r = refs.copy()
    r["star_key"] = (
        np.round(r["ra"].values / 0.0015).astype(int).astype(str)
        + "_"
        + np.round(r["dec"].values / 0.0015).astype(int).astype(str)
    )
    counts = r.groupby("star_key")["mjd"].nunique()
    good_keys = counts[counts >= 6].index
    r_good = r[r["star_key"].isin(good_keys)].copy()

    # Compute per-star median W3 and W4, then residual per observation
    med_w3 = r_good.groupby("star_key")["w3mpro"].transform("median")
    med_w4 = r_good.groupby("star_key")["w4mpro"].transform("median")
    r_good["dw3"] = r_good["w3mpro"] - med_w3
    r_good["dw4"] = r_good["w4mpro"] - med_w4

    # Frame-level median zero-point offset
    frame_zp = {}
    for (scan_id, frame_num), grp in r_good.groupby(["scan_id", "frame_num"]):
        frame_zp[(str(scan_id), int(frame_num))] = {
            "dw3_med": float(np.median(grp["dw3"])),
            "dw4_med": float(np.median(grp["dw4"])),
            "n_stars": int(len(grp)),
        }

    # Build null tracks for stars with >= 8 distinct MJDs
    null_tracks = []
    for sk, grp in r_good.groupby("star_key"):
        grp = grp.sort_values("mjd").drop_duplicates(subset=["mjd"])
        if len(grp) < 8:
            continue
        null_tracks.append({
            "star_key": sk,
            "n_frames": int(len(grp)),
            "mjd": grp["mjd"].values,
            "w3": grp["w3mpro"].values,
            "w3_err": grp["w3sigmpro"].values,
            "w3_snr": grp["w3snr"].values,
            "w4": grp["w4mpro"].values,
            "w4_err": grp["w4sigmpro"].values,
            "w4_snr": grp["w4snr"].values,
            "astrom_offset": np.full(len(grp), 0.2),
            "qual_frame": grp["qual_frame"].values,
            "saa_sep": grp["saa_sep"].values,
            "cc_flags": grp["cc_flags"].astype(str).values,
            "moon_masked": grp["moon_masked"].astype(str).values,
            "w3_rchi2": grp["w3rchi2"].values,
            "w4_rchi2": grp["w4rchi2"].values,
            "f_blend_w3": np.zeros(len(grp)),
            "f_blend_w4": np.zeros(len(grp)),
            "ref_delta_w3": np.zeros(len(grp)),
            "phase_angle_deg": 29.0,
        })
    return frame_zp, null_tracks


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    matched_all = pd.read_csv(os.path.join(DATA_DIR, "wise_l1b_matched.csv"))
    aw_path = os.path.join(DATA_DIR, "allwise_static_neighbors.csv")
    aw = pd.read_csv(aw_path) if os.path.exists(aw_path) and os.path.getsize(aw_path) > 5 else pd.DataFrame()
    gaia_path = os.path.join(DATA_DIR, "gaia_dr3_neighbors.csv")
    gaia = pd.read_csv(gaia_path) if os.path.exists(gaia_path) and os.path.getsize(gaia_path) > 5 else pd.DataFrame()
    ref_path = os.path.join(DATA_DIR, "coframed_reference_stars.csv")
    refs = pd.read_csv(ref_path) if os.path.exists(ref_path) and os.path.getsize(ref_path) > 5 else pd.DataFrame()

    frame_zp, null_tracks = build_reference_star_tracks(refs)
    print(f"Total L1b matches (<=15\"): {len(matched_all)}")
    print(f"Co-framed reference frames with ZP: {len(frame_zp)}, static null tracks (>=8 frames): {len(null_tracks)}")

    # Primary association <= 5.0 arcsec (per FREEZE.md)
    matched = matched_all[matched_all["astrom_offset_arcsec"] <= 5.0].copy().reset_index(drop=True)
    # Keep track of original index for AllWISE/Gaia neighbor lookup
    matched["orig_idx"] = matched_all.index[matched_all["astrom_offset_arcsec"] <= 5.0]

    # Compute exact blend fractions & frame zero-point offsets per detection
    fb3_list, fb4_list, ref_dw3_list, ref_dw4_list, n_aw_list, min_aw_sep_list, n_gaia_list, min_gaia_sep_list = (
        [], [], [], [], [], [], [], []
    )
    for row in matched.itertuples():
        # AllWISE static neighbors
        if len(aw) > 0 and "det_idx" in aw.columns:
            sub_aw = aw[aw["det_idx"] == row.orig_idx]
        else:
            sub_aw = pd.DataFrame()
        if len(sub_aw) > 0:
            # Exclude upper limits in static catalog (where sigmpro is NaN)
            aw_w3_ok = sub_aw["w3sigmpro"].notna()
            aw_w4_ok = sub_aw["w4sigmpro"].notna()
            fb3 = compute_blend_fraction(
                sub_aw.loc[aw_w3_ok, "sep_arcsec"].values,
                sub_aw.loc[aw_w3_ok, "w3mpro"].values,
                float(row.w3mpro),
                6.5,
            )
            fb4 = compute_blend_fraction(
                sub_aw.loc[aw_w4_ok, "sep_arcsec"].values,
                sub_aw.loc[aw_w4_ok, "w4mpro"].values,
                float(row.w4mpro),
                12.0,
            )
            n_aw_list.append(int(len(sub_aw)))
            min_aw_sep_list.append(float(sub_aw["sep_arcsec"].min()))
        else:
            fb3, fb4 = 0.0, 0.0
            n_aw_list.append(0)
            min_aw_sep_list.append(np.nan)
        fb3_list.append(fb3)
        fb4_list.append(fb4)

        # Gaia DR3 static neighbors
        if len(gaia) > 0 and "det_idx" in gaia.columns:
            sub_g = gaia[gaia["det_idx"] == row.orig_idx]
        else:
            sub_g = pd.DataFrame()
        n_gaia_list.append(int(len(sub_g)))
        min_gaia_sep_list.append(float(sub_g["sep_arcsec"].min()) if len(sub_g) > 0 else np.nan)

        zp = frame_zp.get((str(row.scan_id), int(row.frame_num)), {"dw3_med": 0.0, "dw4_med": 0.0})
        ref_dw3_list.append(zp["dw3_med"])
        ref_dw4_list.append(zp["dw4_med"])

    matched["f_blend_w3"] = fb3_list
    matched["f_blend_w4"] = fb4_list
    matched["ref_delta_w3"] = ref_dw3_list
    matched["ref_delta_w4"] = ref_dw4_list
    matched["n_allwise_15as"] = n_aw_list
    matched["min_allwise_sep"] = min_aw_sep_list
    matched["n_gaia_15as"] = n_gaia_list
    matched["min_gaia_sep"] = min_gaia_sep_list
    matched["w3_minus_w4"] = matched["w3mpro"] - matched["w4mpro"]

    # Build target data dict for frozen 3-model suite
    target_data = {
        "mjd": matched["mjd"].values,
        "w3": matched["w3mpro"].values,
        "w3_err": matched["w3sigmpro"].values,
        "w3_snr": matched["w3snr"].values,
        "w4": matched["w4mpro"].values,
        "w4_err": matched["w4sigmpro"].values,
        "w4_snr": matched["w4snr"].values,
        "astrom_offset": matched["astrom_offset_arcsec"].values,
        "qual_frame": matched["qual_frame"].values,
        "saa_sep": matched["saa_sep"].values,
        "cc_flags": matched["cc_flags"].astype(str).values,
        "moon_masked": matched["moon_masked"].astype(str).values,
        "w3_rchi2": matched["w3rchi2"].values,
        "w4_rchi2": matched["w4rchi2"].values,
        "f_blend_w3": matched["f_blend_w3"].values,
        "f_blend_w4": matched["f_blend_w4"].values,
        "ref_delta_w3": matched["ref_delta_w3"].values,
        "phase_angle_deg": float(np.nanmedian(matched["phase_deg"].values)),
    }

    v3, v4, h1_bad = _valid_masks(target_data)
    matched["valid_w3"] = v3
    matched["valid_w4"] = v4
    matched["h1_flagged"] = h1_bad
    matched.to_csv(os.path.join(RESULTS_DIR, "lc119_forensic_table.csv"), index=False)

    print("\n=== FRAME-BY-FRAME FORENSIC TABLE (<= 5.0\" from WISE-centric Horizons) ===")
    cols_show = [
        "mjd", "astrom_offset_arcsec", "w3mpro", "w3sigmpro", "w3snr", "w3rchi2",
        "w4mpro", "w4sigmpro", "w4snr", "w4rchi2", "w3_minus_w4",
        "qual_frame", "cc_flags", "saa_sep", "moon_masked", "nb", "na", "f_blend_w3", "h1_flagged"
    ]
    print(matched[cols_show].to_string(index=True))

    # Run frozen 3-model suite with n_boot=2000 on real target
    target_res = run_all_models(target_data, n_boot=2000, seed=42)

    # Also evaluate real co-framed static reference star null tracks
    null_verdicts = {"FLAT": 0, "H1": 0, "H2": 0, "H3": 0, "H4": 0}
    null_deltas = []
    for i, trk in enumerate(null_tracks[:200]):
        r_null = run_all_models(trk, n_boot=200, seed=1000 + i)
        null_verdicts[r_null["consensus"]] += 1
        null_deltas.append(float(np.ptp(trk["w3"])))

    # Additional fine periodogram & diagnostic details
    c3 = v3 & (~h1_bad)
    c4 = v4 & (~h1_bad)
    periods_fine = np.geomspace(2.2, 200.0, 1000)
    rot_fine = _fit_joint_fourier(
        target_data["mjd"], target_data["w3"], target_data["w3_err"],
        target_data["w4"], target_data["w4_err"], c3, c4, periods_fine, harmonics=2
    )
    rot_1h = _fit_joint_fourier(
        target_data["mjd"], target_data["w3"], target_data["w3_err"],
        target_data["w4"], target_data["w4_err"], c3, c4, periods_fine, harmonics=1
    )
    ramp_c0 = _fit_joint_ramp(
        target_data["mjd"], target_data["w3"], target_data["w3_err"],
        target_data["w4"], target_data["w4_err"], c3, c4, allow_color_shift=False
    )
    ramp_dc = _fit_joint_ramp(
        target_data["mjd"], target_data["w3"], target_data["w3_err"],
        target_data["w4"], target_data["w4_err"], c3, c4, allow_color_shift=True
    )
    cstats = _color_shift_stats(
        target_data["w3"], target_data["w3_err"],
        target_data["w4"], target_data["w4_err"], c3 & c4
    )
    color_evol = compute_color_evolution_metrics(matched)
    ref_drift = compute_multiepoch_ref_drift(refs, min_frames=6)

    out = {
        "n_matched_15as": int(len(matched_all)),
        "n_matched_5as": int(len(matched)),
        "n_valid_w3": int(np.sum(v3)),
        "n_valid_w4": int(np.sum(v4)),
        "n_clean_w3": int(np.sum(c3)),
        "n_clean_w4": int(np.sum(c4)),
        "n_h1_flagged": int(np.sum(h1_bad)),
        "mjd_min": float(matched["mjd"].min()),
        "mjd_max": float(matched["mjd"].max()),
        "span_days": float(matched["mjd"].max() - matched["mjd"].min()),
        "phase_angle_deg": float(target_data["phase_angle_deg"]),
        "r_au_median": float(np.nanmedian(matched["r_au"].values)),
        "delta_au_median": float(np.nanmedian(matched["delta_au"].values)),
        "w3_min_clean": float(np.min(target_data["w3"][c3])) if np.any(c3) else None,
        "w3_max_clean": float(np.max(target_data["w3"][c3])) if np.any(c3) else None,
        "delta_w3_clean": float(np.ptp(target_data["w3"][c3])) if np.sum(c3) >= 2 else None,
        "w4_min_clean": float(np.min(target_data["w4"][c4])) if np.any(c4) else None,
        "w4_max_clean": float(np.max(target_data["w4"][c4])) if np.any(c4) else None,
        "delta_w4_clean": float(np.ptp(target_data["w4"][c4])) if np.sum(c4) >= 2 else None,
        "astrom_offset_median_arcsec": float(np.median(matched["astrom_offset_arcsec"])),
        "astrom_offset_max_arcsec": float(np.max(matched["astrom_offset_arcsec"])),
        "ref_zp_dw3_std": float(np.std(matched["ref_delta_w3"])),
        "ref_zp_dw3_ptp": float(np.ptp(matched["ref_delta_w3"])),
        "color_stats": cstats,
        "color_evolution": color_evol,
        "multiepoch_ref_drift": ref_drift,
        "target_results": target_res,
        "fine_fits": {
            "rot_2h": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in rot_fine.items()},
            "rot_1h": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in rot_1h.items()},
            "ramp_const_color": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in ramp_c0.items()},
            "ramp_free_color": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in ramp_dc.items()},
        },
        "real_null_tracks": {
            "n_evaluated": int(min(200, len(null_tracks))),
            "verdicts": null_verdicts,
            "median_delta_w3": float(np.median(null_deltas)) if null_deltas else None,
            "p95_delta_w3": float(np.percentile(null_deltas, 95)) if null_deltas else None,
            "max_delta_w3": float(np.max(null_deltas)) if null_deltas else None,
        },
    }

    with open(os.path.join(RESULTS_DIR, "unblind_lc119.json"), "w") as f:
        json.dump(out, f, indent=2, default=str)

    print("\n=== UNBLINDED 3-MODEL VERDICTS ===")
    print("Model A (Veto Tree):", target_res["model_a"])
    print("Model B (BIC):      ", target_res["model_b"])
    print("Model C (NonParam): ", target_res["model_c"])
    print("CONSENSUS VERDICT:  ", target_res["consensus"])
    print("Real co-framed null tracks:", out["real_null_tracks"])


if __name__ == "__main__":
    main()
