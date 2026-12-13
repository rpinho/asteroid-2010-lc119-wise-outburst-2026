# Clean-Room Referee Report — Round 1 (`REFEREE_R1.md`)

- **Target Investigation:** `asteroid-2010-lc119-wise-outburst-2026` (Lead #27: `(516809) 2010 LC119`)
- **Reviewed Commits:** Pre-unblinding freeze `59a971ea98d235ff962cb7d8ece91a30a8ca31e5` → Unblinded `aaf96cdc15793593763e2f04b4ed586cfdf113ee`
- **Verification Environment:** Independent clean-room Python virtual environment
- **VERDICT:** **`VERDICT: MINOR REVISION`**

---

## 1. Executive Assessment

The core scientific conclusion—that `(516809) 2010 LC119` exhibited a **real, intrinsic mid-IR brightening (`ΔW3 = -1.618 mag`) with a significant warming `W3 − W4` color shift** that decisively rules out both instrumental/blend artifacts (`H1`) and a constant-color anomalous radiator (`H4`), favoring a dust outburst (`H3`) with an honestly disclosed slow-rotator (`H2`, `P_rot > 65 h`) caveat—**survives full independent clean-room verification and adversarial IRSA systematics testing**.

However, five concrete traceability and reporting defects (hardcoded/uncomputed headline numbers in `make_figure.py` and prose, an `α = 29.0°` vs `31.96°` phase-angle mismatch, a statistically vacuous `+0.0000 mag` reference-star median drift claim, a Spearman `ρ` sample-size mismatch, and minor pre-registration/calibration disclosures) must be corrected before final acceptance.

---

## 2. Independent Verification Summary (Clean-Room Execution)

| Check | Result | Exact Evidence |
|---|---|---|
| **Git Pre-Registration Ordering** | **PASS (with disclosure)** | `59a971e` (16:42:33) precedes `aaf96cd` (16:50:24). Zero post-freeze edits to `FREEZE.md`, `ASSUMPTIONS.md`, `src/forensics.py`, `src/calibrate_controls.py`, `tests/test_forensics.py`, `results/calibration_5000.json`. (`src/fetch_data.py` was refactored post-freeze for TAP cone batching/caching; see §3.5.) |
| **Fresh-Clone `pytest`** | **PASS (`9/9`)** | `9 passed in 3.06s` in clean clone at `aaf96cd`. |
| **Bit-for-Bit Rerun** | **PASS** | `python src/unblind_lc119.py` reproduces `results/unblind_lc119.json` and `results/lc119_forensic_table.csv` with zero byte diffs (`diff -u` empty). |
| **IRSA TAP Raw Provenance** | **PASS (`20/20`)** | Independent query of `allsky_4band_p1bs_psd` matches `20/20` `source_id`s with `max |Δw3mpro| = 0.0`, `max |Δw4mpro| = 0.0`, `max |Δmjd| = 0.0`. |
| **Horizons `500@-163` Geometry** | **PASS (code) / MISMATCH (prose)** | Law-of-cosines check on `(r = 1.919 au, Δ = 1.622 au, r_obs = 1.016 au)` gives `α = 31.95°`, matching `horizons_wise_ephem.csv` and `unblind_lc119.json` (`31.956°`), but prose states `29.0°` (§3.2). |
| **WISE W3/W4 Saturation (`w3sat, w4sat`)** | **PASS** | Independently queried from IRSA: `w3sat = 0.0` and `w4sat = 0.0` across all `20/20` frames. |
| **Sky Background Gradients (`w3sky, w4sky`)** | **PASS** | `w3sky ∈ [2520.5, 2567.2]` DN (`<1.8%`), `w4sky ∈ [956.8, 981.6]` DN (`<2.5%`). No significant correlation with `W3 − W4` (`ρ = -0.168, p = 0.60` for `w3sky`; `ρ = -0.329, p = 0.30` for `w4sky`). |
| **Detector Focal-Plane Position (`w3x, w4x`)** | **PASS** | Although `w3x` marches monotonically with time within `a`-scans (`33 → 989 px`), `b`-scans (`05517b`, `05521b`) at `w3x = 662–769 px` show cool Epoch 1 color (`2.341, 2.274`), whereas `a`-scans (`05540a`, `05544a`) at the exact same `w3x = 669–777 px` show warm Epoch 2 color (`1.922, 1.909`). Rules out focal-plane flat-field/PSF gradient. |
| **Aperture vs Profile-Fit Photometry** | **PASS (with nuance)** | Standard aperture (`w3mag − w4mag`) shows the same warming direction (`E1 = 2.220 ± 0.123 → E2 = 1.962 ± 0.103`, `ΔC = -0.258 ± 0.160 mag`, `1.61σ`, consistent within `<1σ` of profile-fit `-0.405 ± 0.084 mag`, lower SNR due to `~2×` larger aperture errors). `w3mpro − w3mag` is negligible (`+0.032` E1 vs `-0.014` E2). |
| **No-Gap & Single-Scan Robustness of Color Shift** | **PASS** | Removing the `MJD 55362.45–55362.60` gap: weighted linear trend across all `14` clean W3&W4 frames is `-0.367 ± 0.091 mag/day` (`4.01σ`); across all `12` high-SNR frames (`MJD >= 55362.0`) is `-0.432 ± 0.099 mag/day` (`4.38σ`); contiguous `6 vs 6` split gives `-0.355 ± 0.077 mag` (`4.62σ`); ascending-only (`a`-scan, `frame_num=121`) gives `-0.418 ± 0.095 mag` (`4.39σ`). |
| **H3 vs H2 & H4 Model Comparison** | **PASS** | `BIC(H3) = 55.28 < BIC(H2) = 58.53 < BIC(H4) = 65.35 ≪ BIC(FLAT) = 1122.10`. `ΔBIC(H3 vs H4) = -10.07` decisively rules out constant-color `H4`. `ΔBIC(H3 vs H2) = -3.26` is positive but non-decisive (`< 6`), and Model B's discrete gate (`src/forensics.py:481`, requiring `ΔBIC < -4.0`) outputs `H2`; this is honestly disclosed in `GRIEF.md:7-12`. |

---

## 3. Required Revisions (Exact `file:line` Citations)

### 3.1. Headline `4.84σ` / `T_BB` / `D_eff` / `Spearman ρ` Metrics Are Not Computed in Code or JSON (Hardcoded in `make_figure.py`)
- **Locations:**
  - `src/unblind_lc119.py:236-278` (`results/unblind_lc119.json` omits the Epoch 1 vs Epoch 2 high-SNR color shift, `T_BB`, `D_eff`, and Spearman `ρ` altogether).
  - `src/make_figure.py:59` (`ρ = −0.978` hardcoded), `src/make_figure.py:69-74` (`2.334 ± 0.061`, `1.928 ± 0.057`, `−0.405 ± 0.084 mag (4.84σ)`, `219 K`, `257 K` hardcoded as string literals rather than read from `results/unblind_lc119.json`).
  - `RESULTS.md:41-43`, `LAUNCH_FACTS.md:9`.
- **Required Fix:** Compute the high-SNR Epoch 1 vs Epoch 2 `W3 − W4` shift, no-gap linear color trend (`4.38σ` on `n = 12` high-SNR frames / `4.01σ` on `n = 14` clean frames), Planck `T_BB`, `D_eff`, and `Spearman(mjd, w3)` programmatically inside `src/unblind_lc119.py`, persist them to `results/unblind_lc119.json`, and have `src/make_figure.py` read them dynamically. Add a pytest regression test verifying the Epoch 1 vs Epoch 2 and continuous-trend calculations.

### 3.2. Solar Phase Angle Discrepancy (`α = 29.0°` in Prose vs `31.96°` in Data & JSON)
- **Locations:**
  - `RESULTS.md:27` (`solar phase angle α = 29.0°`)
  - `GRIEF.md:10` (`At solar phase angle α = 29.0°, Zappalà phase-angle shadowing (1 + 0.022 × 29° ≈ 1.64) means a 1.62 mag observed amplitude requires an intrinsic zero-phase amplitude Δm(0) ≈ 0.99 mag (a/b ≈ 2.49)`)
  - `LAUNCH_FACTS.md:4` (`α = 29.0°`)
  - Contrast with `results/unblind_lc119.json:12` (`"phase_angle_deg": 31.95599740411218`) and `data/horizons_wise_ephem.csv` (`31.94°–31.97°`, independently verified by law of cosines = `31.95°`).
- **Required Fix:** Correct `α` to `31.96°` across `RESULTS.md`, `GRIEF.md`, and `LAUNCH_FACTS.md`, and update the Zappalà calculation in `GRIEF.md:10` (`1 + 0.022 × 31.96° = 1.703`, `Δm(0) = 0.95 mag`, `a/b ≈ 2.40`).

### 3.3. Statistically Vacuous `+0.0000 mag` Co-Framed Reference Star Drift Claim
- **Locations:**
  - `RESULTS.md:21` (`Epoch 1 (n=63 star detections) and Epoch 2 (n=37 star detections) is ΔW3 = +0.0000 mag, ΔW4 = +0.0000 mag, Δ(W3−W4) = +0.0000 mag`)
  - `GRIEF.md:28` (`156 co-framed reference star detections (63 in Epoch 1, 37 in Epoch 2), yielding median ΔW3 = +0.0000, ΔW4 = +0.0000, Δ(W3−W4) = +0.0000`)
  - `LAUNCH_FACTS.md:7`, `README.md:6`.
- **Audit Finding:** Because `data/coframed_reference_stars.csv` (`156` rows) contains many stars observed in only `1–3` frames, subtracting each star's own median forces `median(residual) = 0.0000` identically by construction. Restricting to multi-epoch stars (`>= 6` frames: `6` stars, `48` rows; `E1 n=13`, `E2 n=9`), the actual `E2 − E1` mean shift is `ΔW3 = -0.014 mag`, `ΔW4 = -0.062 mag`, `Δ(W3 − W4) = +0.042 mag` (in the *opposite* direction to the target's `-0.405 mag` warming shift; across all `156` raw rows, the mean `E2 − E1` color shift is `+0.015 mag`).
- **Required Fix:** Compute the multi-epoch (`>= 6` frames) reference-star `E2 − E1` mean/median drift with uncertainties in `src/unblind_lc119.py` and replace the `+0.0000 mag` claims in `RESULTS.md`, `GRIEF.md`, `LAUNCH_FACTS.md`, and `README.md`.

### 3.4. Spearman `ρ` Sample-Size Mismatch (`n = 14` vs `n = 18`)
- **Locations:**
  - `RESULTS.md:34`, `LAUNCH_FACTS.md:8`, `README.md:7`, `src/make_figure.py:59` report `ρ = -0.9780, p = 1.55 × 10⁻⁹` alongside the `18` clean W3 detections.
- **Audit Finding:** On all `n = 18` clean W3 frames (`results/lc119_forensic_table.csv`), `scipy.stats.spearmanr(mjd, w3mpro)` yields **`ρ = -0.9897, p = 6.26 × 10⁻¹⁵`** (`-0.9780, p = 1.55 × 10⁻⁹` corresponds to the `n = 14` clean W3&W4 subset).
- **Required Fix:** Compute `Spearman(mjd, w3)` on `n = 18` clean W3 frames in `src/unblind_lc119.py` and report consistent numbers and sample sizes across all docs and Panel A of `fig1_lc119_forensics.png`.

### 3.5. Minor Pre-Registration, Calibration-Gate, and Bandpass Disclosures
- **Locations & Items to Disclose:**
  1. **Post-freeze `src/fetch_data.py` refactor (`59a971e..aaf96cd`):** Disclose explicitly in `RESULTS.md` that `src/fetch_data.py` was refactored post-freeze for TAP spatial-cone batching/caching (and `0.75°` cone around track center for co-framed reference stars) with zero edits to `src/forensics.py`, `src/calibrate_controls.py`, or `tests/test_forensics.py`.
  2. **Pre-unblinding calibration gate (`FREEZE.md:46` vs `RESULTS.md:19`):** `FREEZE.md:46` set `TPR >= 80%` for `H1, H2, H3, H4`. Model B met `>= 80%` on all four (`99.3%, 100.0%, 88.1%, 80.1%`), whereas the conservative Consensus classifier had `H3 TPR = 78.8%` and `H4 TPR = 70.4%` (trading TPR for `H4 FPR = 0.05%`). Disclose this explicitly.
  3. **WISE W3/W4 bandpass color correction (`RESULTS.md:41-43`):** Note that `T_BB = 218.8 K → 256.6 K` is a monochromatic (`11.56 / 22.09 µm`) blackbody estimate; WISE W3 bandpass color corrections (`Wright et al. 2010`) shift absolute `T_BB` by `~5–10 K` while preserving `ΔT_BB ≈ +35–40 K`.
  4. **Aperture-photometry cross-check:** Include the `w3sat = w4sat = 0`, sky-background, focal-plane `w3x/w4x`, and standard aperture (`w3mag − w4mag`) consistency checks in `GRIEF.md` or `RESULTS.md`.

---

## 4. Final Referee Verdict

**`VERDICT: MINOR REVISION`**

Once items 3.1–3.5 are addressed, re-run `pytest` and `src/unblind_lc119.py` + `src/make_figure.py` on a clean checkout to confirm bit-for-bit reproducibility of all headline numbers and updated figure.
