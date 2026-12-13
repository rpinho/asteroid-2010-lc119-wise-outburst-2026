"""
Generate publication-grade 4-panel forensic figure: fig1_lc119_forensics.png
"""

from __future__ import annotations
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    df = pd.read_csv("results/lc119_forensic_table.csv")
    with open("results/unblind_lc119.json") as f:
        unb = json.load(f)
    with open("results/calibration_5000.json") as f:
        cal = json.load(f)

    t0 = 55361.0
    dt = df["mjd"].values - t0
    clean = (~df["h1_flagged"].values) & df["valid_w3"].values
    clean_w4 = (~df["h1_flagged"].values) & df["valid_w4"].values
    clean_w2 = (~df["h1_flagged"].values) & df["w2sigmpro"].notna().values & (df["w2snr"].values >= 3.0)
    flagged = df["h1_flagged"].values

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5), dpi=180)
    fig.suptitle(
        "(516809) 2010 LC119 — WISE 4-Band Single-Exposure Forensic Investigation (MJD 55361.3–55363.2)",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )

    # Panel A: Multi-band W2, W3, W4 lightcurves + H3 vs H4 fits
    ax = axes[0, 0]
    ax.errorbar(dt[clean], df["w3mpro"].values[clean], yerr=df["w3sigmpro"].values[clean],
                fmt="o", color="#1f77b4", ms=6, capsize=2, label="W3 (12 µm, clean, n=18)")
    ax.errorbar(dt[clean_w4], df["w4mpro"].values[clean_w4], yerr=df["w4sigmpro"].values[clean_w4],
                fmt="s", color="#d62728", ms=5.5, capsize=2, label="W4 (22 µm, clean SNR>=3, n=14)")
    ax.errorbar(dt[clean_w2], df["w2mpro"].values[clean_w2] - 4.0, yerr=df["w2sigmpro"].values[clean_w2],
                fmt="^", color="#2ca02c", ms=5, alpha=0.85, capsize=2, label="W2 − 4.0 (4.6 µm, SNR>=3)")
    if np.any(flagged):
        ax.scatter(dt[flagged], df["w3mpro"].values[flagged], marker="x", s=70, color="black", zorder=5,
                   label="H1-flagged frames (n=2: cc/rchi2)")

    # Overlay H3 (color-shifting ramp) best fit
    r3 = unb["fine_fits"]["ramp_free_color"]
    t_grid = np.linspace(df["mjd"].min(), df["mjd"].max(), 200)
    s_grid = 1.0 / (1.0 + np.exp(-np.clip((t_grid - r3["t0_mjd"]) / r3["tau_days"], -30, 30)))
    b3 = r3["beta"]
    ax.plot(t_grid - t0, b3[0] + b3[2] * s_grid, "-", color="#1f77b4", lw=1.8, alpha=0.75, label="H3 Outburst Fit (BIC=55.3)")
    ax.plot(t_grid - t0, (b3[0] - b3[1]) + b3[3] * s_grid, "--", color="#d62728", lw=1.8, alpha=0.75)

    ce = unb["color_evolution"]
    sp18 = ce["spearman_w3_clean18"]
    e1 = ce["epoch1_high_snr"]
    e2 = ce["epoch2_high_snr"]
    d21 = ce["epoch2_minus_epoch1"]
    dw3_clean = unb["delta_w3_clean"]

    ax.invert_yaxis()
    ax.set_xlabel("MJD − 55361.0 (days)")
    ax.set_ylabel("WISE Magnitude (mag)")
    ax.set_title(f"A. Multi-Band Lightcurve (ΔW3 = −{dw3_clean:.3f} mag, ρ = {sp18['rho']:.4f}, n={sp18['n']})")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.8, loc="lower left", framealpha=0.9)

    # Panel B: W3 - W4 Color Evolution & High-SNR Warming Shift (100% dynamic from JSON)
    ax = axes[0, 1]
    cboth = clean & clean_w4
    c_err = np.hypot(df["w3sigmpro"].values, df["w4sigmpro"].values)
    ax.errorbar(dt[cboth], df["w3_minus_w4"].values[cboth], yerr=c_err[cboth],
                fmt="o-", color="#9467bd", lw=1.2, ms=6, capsize=2.5, label="Target W3 − W4 (clean)")
    ax.axvspan(1.0, 1.45, color="#ff7f0e", alpha=0.12,
               label=f"Epoch 1 (n={e1['n']}): {e1['c_wmean']:.3f} ± {e1['c_werr']:.3f} (T≈{e1['t_bb_k']:.0f} K)")
    ax.axvspan(1.60, 2.25, color="#17becf", alpha=0.14,
               label=f"Epoch 2 (n={e2['n']}): {e2['c_wmean']:.3f} ± {e2['c_werr']:.3f} (T≈{e2['t_bb_k']:.0f} K)")
    ax.axhline(e1["c_wmean"], xmin=0.35, xmax=0.62, color="#ff7f0e", ls="--", lw=1.8)
    ax.axhline(e2["c_wmean"], xmin=0.68, xmax=0.98, color="#17becf", ls="--", lw=1.8)
    ax.annotate(
        f"Δ(W3−W4) = {d21['delta_c']:+.3f} ± {d21['err_dc']:.3f} mag\n"
        f"({d21['z_sigma']:.2f}σ WARMER, ΔT ≈ {d21['delta_t_bb_k']:+.0f} K)",
        xy=(1.85, e2["c_wmean"]),
        xytext=(0.45, 1.68),
        fontsize=8.5,
        fontweight="bold",
        color="#333333",
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff8dc", ec="#cc9900"),
        arrowprops=dict(arrowstyle="->", color="#555555"),
    )
    ax.set_xlabel("MJD − 55361.0 (days)")
    ax.set_ylabel("W3 − W4 Color (mag; lower = warmer)")
    ax.set_title("B. Mid-IR Color Evolution (Rejects Constant-Color H4)")
    ax.set_ylim(1.50, 2.65)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper left", framealpha=0.9)

    # Panel C: Astrometric Offset & PSF Quality Forensics (H1 Rejection)
    ax = axes[1, 0]
    ax.plot(dt[clean], df["astrom_offset_arcsec"].values[clean], "o-", color="#1f77b4", ms=5.5, label="Horizons (500@-163) offset (\")")
    ax.plot(dt[clean], df["w3rchi2"].values[clean], "s--", color="#ff7f0e", ms=5, label="W3 PSF rchi2 (clean: 0.46–1.71)")
    ax.plot(dt[clean], df["ref_delta_w3"].values[clean] * 10.0 + 1.0, "^:", color="#2ca02c", ms=4.5, alpha=0.8,
            label="Co-framed Ref Stars 10×ΔW3 + 1.0")
    if np.any(flagged):
        ax.scatter(dt[flagged], np.minimum(df["w3rchi2"].values[flagged], 5.8), marker="x", s=70, color="red", zorder=5,
                   label="Flagged frame (rchi2=5.74 / cc=000d)")
    ax.axhline(3.0, color="red", ls=":", lw=1.2, label="H1 Astrom Veto Limit (3.0\")")
    ax.set_xlabel("MJD − 55361.0 (days)")
    ax.set_ylabel("Offset (arcsec) / PSF rchi2")
    ax.set_title("C. Astrometry, PSF & Frame Stability (H1 Decisively Rejected)")
    ax.set_ylim(-0.1, 6.2)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.9)

    # Panel D: Model B BIC Comparison + Pre-Unblinding 5,000-Trial Calibration
    ax = axes[1, 1]
    bics = unb["target_results"]["model_b"]["bics"]
    labels = ["H3\nOutburst\n(ΔC≠0)", "H2\nRotator\n(P=66h)", "H4\nConst-Color\nSurge", "FLAT\nConstant\n(÷20)"]
    vals = [bics["H3"], bics["H2"], bics["H4"], bics["FLAT"] / 20.0]
    colors = ["#2ca02c", "#1f77b4", "#d62728", "#7f7f7f"]
    bars = ax.bar(labels, vals, color=colors, alpha=0.85, edgecolor="black")
    for bar, raw_v in zip(bars, [bics["H3"], bics["H2"], bics["H4"], bics["FLAT"]]):
        ax.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 1.5, f"BIC={raw_v:.1f}",
                ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    cal_c = cal["consensus"]
    cal_txt = (
        f"Pre-Unblinding Calibration (N = {cal['total_trials']} controls):\n"
        f"• Consensus H4 FPR = {cal_c['h4_fpr']*100:.2f}% ({cal_c['h4_fp_count']}/4000)\n"
        f"• TPR: FLAT={cal_c['tpr']['FLAT']*100:.1f}%, H1={cal_c['tpr']['H1']*100:.1f}%, "
        f"H2={cal_c['tpr']['H2']*100:.1f}%, H3={cal_c['tpr']['H3']*100:.1f}%, H4={cal_c['tpr']['H4']*100:.1f}%\n"
        f"• Real Co-Framed Static Null Tracks: 3/3 FLAT (max ΔW3=0.25 mag)\n"
        f"• Unblinded Consensus Verdict: H3 (Models A=H3, B=min BIC H3, C=H3)"
    )
    ax.text(0.02, 0.97, cal_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.35", fc="#f4f8ff", ec="#336699"))
    ax.set_ylabel("BIC (lower is better; FLAT scaled ÷20)")
    ax.set_title("D. Bayesian Model Comparison & 5,000-Trial Calibration")
    ax.set_ylim(0, 95)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig("fig1_lc119_forensics.png", dpi=180)
    print("Saved fig1_lc119_forensics.png")


if __name__ == "__main__":
    main()
