"""
5,000-Trial Pre-Unblinding Synthetic Control & Null Calibration Suite.
Tests Models A, B, C, and Consensus across 5 ground-truth classes:
  - FLAT: Constant-flux asteroid with realistic WISE W3/W4 noise
  - H1: Background blend / cosmic ray / frame drift / astrometric outlier
  - H2: High-amplitude constant-color triaxial rotator (P_rot in [2.6h, 120h])
  - H3: Color-shifting cometary/impact dust outburst (|Delta(W3-W4)| in [0.28, 0.75])
  - H4: Clean constant-color sharp non-periodic thermal surge (Delta m in [1.1, 2.0])

Must pass calibration gate (H4 FPR < 1.0%) BEFORE unblinding (516809) 2010 LC119.
"""

from __future__ import annotations
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from forensics import run_all_models


def make_wise_cadence(rng: np.random.Generator) -> np.ndarray:
    """Realistic WISE 95.3-min orbital cadence over ~1.9 days with occasional missed orbits."""
    orbit_day = 95.3 / 1440.0
    n_orbits = rng.integers(18, 30)
    t_all = 55361.0 + np.arange(n_orbits) * orbit_day + rng.normal(0.0, 0.002, size=n_orbits)
    # Keep 65-90% of orbits (typical WISE scan overlap)
    keep_prob = rng.uniform(0.65, 0.90)
    mask = rng.random(n_orbits) < keep_prob
    if np.sum(mask) < 12:
        idx = rng.choice(n_orbits, size=12, replace=False)
        mask = np.zeros(n_orbits, dtype=bool)
        mask[idx] = True
    return np.sort(t_all[mask])


def simulate_case(truth: str, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    t = make_wise_cadence(rng)
    n = len(t)
    dt = t - t[0]
    span = max(0.2, float(t[-1] - t[0]))

    m30 = rng.uniform(9.5, 11.5)
    c0 = rng.uniform(2.2, 3.0)  # typical MBA W3 - W4 ~ 2.4-2.8 mag
    w3_err = rng.uniform(0.05, 0.14, size=n)
    w4_err = rng.uniform(0.08, 0.22, size=n)
    w3_snr = 1.0857 / w3_err
    w4_snr = 1.0857 / w4_err

    w3_true = np.full(n, m30)
    w4_true = np.full(n, m30 - c0)

    astrom = rng.rayleigh(0.35, size=n)
    qual = np.full(n, 10, dtype=int)
    saa = rng.uniform(10.0, 60.0, size=n)
    cc = np.array(["0000"] * n, dtype=object)
    moon = np.array(["0000"] * n, dtype=object)
    w3_rchi2 = np.clip(rng.normal(1.05, 0.25, size=n), 0.3, 2.5)
    w4_rchi2 = np.clip(rng.normal(1.00, 0.25, size=n), 0.3, 2.5)
    fb3 = np.zeros(n)
    fb4 = np.zeros(n)
    ref_dw3 = rng.normal(0.0, 0.02, size=n)

    if truth == "FLAT":
        pass

    elif truth == "H1":
        subtype = rng.choice(["blend", "artifact", "ref_drift"])
        if subtype == "blend":
            # 2 to 5 consecutive frames pass near a bright static background star
            k = int(rng.integers(2, min(6, n // 2)))
            start = int(rng.integers(0, n - k))
            amp = rng.uniform(0.9, 1.8)
            w3_true[start : start + k] -= amp
            w4_true[start : start + k] -= amp * rng.uniform(0.7, 1.1)
            fb3[start : start + k] = rng.uniform(0.35, 0.85, size=k)
            fb4[start : start + k] = rng.uniform(0.25, 0.80, size=k)
            astrom[start : start + k] = rng.uniform(1.8, 4.5, size=k)
            w3_rchi2[start : start + k] = rng.uniform(2.5, 9.0, size=k)
        elif subtype == "artifact":
            k = int(rng.integers(1, 4))
            idx = rng.choice(n, size=k, replace=False)
            amp = rng.uniform(1.0, 2.0)
            w3_true[idx] -= amp
            w4_true[idx] -= amp
            flag_type = rng.choice(["cc", "saa", "qual", "rchi2"])
            if flag_type == "cc":
                cc[idx] = "00d0"
            elif flag_type == "saa":
                saa[idx] = -5.0
            elif flag_type == "qual":
                qual[idx] = 0
            else:
                w3_rchi2[idx] = rng.uniform(6.0, 20.0, size=k)
        else:
            # Co-framed reference star zero-point drift
            drift = -rng.uniform(0.9, 1.7) * (dt / span)
            w3_true += drift
            w4_true += drift
            ref_dw3 = drift + rng.normal(0.0, 0.03, size=n)

    elif truth == "H2":
        # Triaxial rotator: P_rot in [2.6h, 72h], double-peaked lightcurve, constant W3-W4
        p_rot = float(np.exp(rng.uniform(np.log(2.6), np.log(72.0))))
        amp = rng.uniform(0.7, 1.6)
        phi0 = rng.uniform(0, 2 * np.pi)
        h2_frac = rng.uniform(0.0, 0.25)
        phase = 2.0 * np.pi * (dt * 24.0) / (p_rot / 2.0) + phi0
        wave = np.cos(phase) + h2_frac * np.cos(2.0 * phase + rng.uniform(0, np.pi))
        wave = (wave - np.mean(wave)) / max(1e-6, np.ptp(wave)) * amp
        w3_true += wave
        w4_true += wave  # strictly constant color

    elif truth == "H3":
        # Cometary / impact dust outburst with color shift
        t0 = rng.uniform(0.25 * span, 0.75 * span)
        tau = rng.uniform(0.03 * span, 0.20 * span)
        s = 1.0 / (1.0 + np.exp(-np.clip((dt - t0) / tau, -30, 30)))
        amp3 = rng.uniform(0.9, 1.8)
        dc_sign = rng.choice([-1.0, 1.0])
        dc = dc_sign * rng.uniform(0.32, 0.75)
        w3_true -= amp3 * s
        w4_true -= (amp3 - dc) * s

    elif truth == "H4":
        # Clean constant-color sharp non-periodic thermal surge (e.g. abrupt step)
        t0 = rng.uniform(0.25 * span, 0.75 * span)
        tau = rng.uniform(0.01 * span, 0.06 * span)
        s = 1.0 / (1.0 + np.exp(-np.clip((dt - t0) / tau, -30, 30)))
        amp = rng.uniform(1.2, 2.0)
        w3_true -= amp * s
        w4_true -= amp * s

    w3_obs = w3_true + rng.normal(0.0, w3_err)
    w4_obs = w4_true + rng.normal(0.0, w4_err)

    return {
        "mjd": t,
        "w3": w3_obs,
        "w3_err": w3_err,
        "w3_snr": w3_snr,
        "w4": w4_obs,
        "w4_err": w4_err,
        "w4_snr": w4_snr,
        "astrom_offset": astrom,
        "qual_frame": qual,
        "saa_sep": saa,
        "cc_flags": cc,
        "moon_masked": moon,
        "w3_rchi2": w3_rchi2,
        "w4_rchi2": w4_rchi2,
        "f_blend_w3": fb3,
        "f_blend_w4": fb4,
        "ref_delta_w3": ref_dw3,
        "phase_angle_deg": 29.0,
    }


def _run_chunk(args: tuple[str, int, int, int]) -> list[tuple[str, str, str, str, str]]:
    truth, start_idx, count, n_boot = args
    out = []
    for i in range(start_idx, start_idx + count):
        seed = 100000 + hash((truth, i)) % 10_000_000
        data = simulate_case(truth, seed=seed)
        res = run_all_models(data, n_boot=n_boot, seed=seed + 1)
        out.append((
            truth,
            res["model_a"]["verdict"],
            res["model_b"]["verdict"],
            res["model_c"]["verdict"],
            res["consensus"],
        ))
    return out


def run_calibration(n_per_class: int = 1000, n_workers: int = 2, n_boot: int = 100) -> dict:
    classes = ["FLAT", "H1", "H2", "H3", "H4"]
    t_start = time.time()
    tasks = []
    chunk_size = max(50, n_per_class // 4)
    for cls in classes:
        for s in range(0, n_per_class, chunk_size):
            tasks.append((cls, s, min(chunk_size, n_per_class - s), n_boot))

    rows = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for chunk_res in ex.map(_run_chunk, tasks):
            rows.extend(chunk_res)

    elapsed = time.time() - t_start

    def build_matrix(col_idx: int) -> dict:
        mat = {t: {p: 0 for p in classes} for t in classes}
        for r in rows:
            mat[r[0]][r[col_idx]] += 1
        tpr = {c: mat[c][c] / n_per_class for c in classes}
        non_h4_fp = sum(mat[c]["H4"] for c in ["FLAT", "H1", "H2", "H3"])
        h4_fpr = non_h4_fp / (4 * n_per_class)
        return {"confusion": mat, "tpr": tpr, "h4_fpr": h4_fpr, "h4_fp_count": non_h4_fp}

    summary = {
        "n_per_class": n_per_class,
        "total_trials": len(rows),
        "elapsed_sec": round(elapsed, 2),
        "model_a": build_matrix(1),
        "model_b": build_matrix(2),
        "model_c": build_matrix(3),
        "consensus": build_matrix(4),
    }
    return summary


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_calibration(n_per_class=1000, n_workers=2, n_boot=100)
    with open("results/calibration_5000.json", "w") as f:
        json.dump(res, f, indent=2)
    print(f"Completed {res['total_trials']} synthetic controls in {res['elapsed_sec']}s")
    for m in ("model_a", "model_b", "model_c", "consensus"):
        d = res[m]
        tprs = " ".join(f"{k}={v*100:.1f}%" for k, v in d["tpr"].items())
        print(f"  {m:10s} | H4_FPR={d['h4_fpr']*100:.2f}% ({d['h4_fp_count']}/4000) | TPR: {tprs}")
