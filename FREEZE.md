# Pre-Registration & Analysis Freeze (`FREEZE.md`)

**Status:** FROZEN BEFORE UNBLINDING `(516809) 2010 LC119`
**Target:** `(516809) 2010 LC119` (WISE 4-band cryogenic apparition, MJD 55358–55368; plus any additional WISE/NEOWISE-R/optical archival epochs).

## 1. Hypotheses Under Test
- **H1 (Artifact / Background Blend / Frame Drift):** The apparent brightening is caused by a static background source (star/galaxy) within the W3/W4 PSF, a cosmic ray / latent / scattered-light artifact (`qual_frame`, `cc_flags`, `saa_sep`, `moon_masked`, `rchi2`), astrometric mismatch (`> 3.0"` from WISE-centric Horizons ephemeris), upper-limit confusion (`ph_qual = 'U'`), or frame-level photometric zero-point drift (measured on co-framed static reference stars).
- **H2 (High-Amplitude Passive Rotational Lightcurve):** Clean asteroid photometry whose `W3` and `W4` variation is explained by a rotating elongated/irregular triaxial body at constant `W3 − W4` color (including phase-angle amplitude enhancement `Δm(α) = Δm(0)(1 + m α)` and both short-period `2.2–48 h` and slow-rotator `48–200 h` regimes).
- **H3 (Cometary / Impact Dust Outburst):** Clean asteroid photometry showing a non-periodic brightening with either significant `W3 − W4` color shift (`|Δ(W3−W4)| >= 0.20 mag`), PSF broadening (`w3rchi2 > 2.5` correlated with brightness), or step-plus-decay morphology inconsistent with periodic rotation.
- **H4 (Unexplained Anomalous Thermal Event):** Clean asteroid photometry that survives ALL H1, H2, and H3 vetoes (`Δm_clean >= 1.0 mag` in both W3 and W4, zero H1 flags, zero static blend contamination `> 10%`, stable co-framed reference stars, constant `W3 − W4` color `|ΔC| < 0.15 mag`, AND physically impossible passive rotation even after phase-angle correction and slow-rotator checks).

## 2. Frozen Data Acquisition & Quality Criteria
1. **Ephemeris:** JPL Horizons observer code `500@-163` (WISE spacecraft-centric), 10-minute step, cubic spline interpolated to exact L1b frame `mjd`.
2. **WISE L1b Association:** Query IRSA TAP `allsky_4band_p1bs_psd` (and `neowiser_p1bs_psd` for W1/W2 reactivation epochs) within `15.0"` of the ephemeris track. Primary association radius: `<= 5.0"` (strict clean radius `<= 3.0"`).
3. **Detection vs Upper Limit:** A band is a valid detection ONLY if `sigmpro` is finite (not null) and `snr >= 3.0`. Upper limits (`ph_qual = 'U'`) are logged separately and excluded from weighted `χ²` fits.
4. **Static Background Catalogs:** Cross-match every detection's `(ra, dec)` against AllWISE (`allwise_p3as_psd`, radius `15"`), Gaia DR3 (`15"`), and Pan-STARRS1 (`15"`). Compute Gaussian-PSF-weighted contamination fraction `f_blend` using `σ_W3 = 6.5"/2.355 = 2.76"` and `σ_W4 = 12.0"/2.355 = 5.10"`.
5. **Co-Framed Reference Stars:** Extract up to 50 static AllWISE stars (`w3snr > 10`, `w4snr > 5`, `cc_flags = '0000'`, `qual_frame > 0`) in the EXACT same `(scan_id, frame_num)` frames as the target detections to measure frame zero-point stability and provide real-data null tracks.

## 3. Three Independent Forensic Models (Frozen Before Unblinding)

### Model A: Deterministic Forensic Veto Tree (`model_a_veto`)
- **Step 1 (H1 Veto):** Flag any frame with `qual_frame == 0`, `cc_flags[2:] != '00'`, `saa_sep <= 0`, `moon_masked[2:] != '00'`, `astrom_offset > 3.0"`, `w3rchi2 > 5.0`, `w4rchi2 > 5.0`, or static catalog `f_blend_W3 > 0.15` or `f_blend_W4 > 0.15`. Also check if removing H1-flagged frames reduces peak-to-trough `ΔW3` below `0.6 mag` OR if co-framed reference star drift explains `> 30%` of `ΔW3`. If so → **H1**.
- **Step 2 (H3 Outburst Veto):** On clean frames, compute bright-half vs faint-half `Δ(W3 − W4)` and weighted slope `d(W3 − W4)/dW3`. If `|Δ(W3 − W4)| >= 0.20 mag` at `>= 3σ` OR `w3rchi2` correlates positively with brightness (`r > 0.6`, `p < 0.01`, peak `w3rchi2 > 2.5`) → **H3**.
- **Step 3 (H2 Rotational Fit):** Fit double-peaked 2-harmonic Fourier lightcurve jointly to `(W3, W4)` with shared constant color `C_0` over `P_rot ∈ [2.2 h, 200.0 h]` (covering both normal and slow rotators). Compute reduced `χ²_ν,rot` and phase-angle-corrected intrinsic axial ratio `a/b_0 = 10^(0.4 * Δm_rot / (1 + 0.022 * α))`. If `χ²_ν,rot <= 2.5` AND `a/b_0 <= 4.0` → **H2**.
- **Step 4 (H4 Residual):** Only if Steps 1–3 all fail AND `ΔW3_clean >= 1.0 mag` (at `>= 5σ`) with `N_clean >= 8` → **H4**. (If `ΔW3_clean < 0.5 mag` → **FLAT/NOISE**.)

### Model B: Bayesian Joint Multi-Band Model Comparison (`model_b_bic`)
Computes exact Gaussian log-likelihood + BIC on joint `(W3, W4)` clean + flagged photometry with explicit generative models:
- `M0 (Flat Constant)`: `2` params (`m_30, C_0`).
- `M1 (Blend/Outlier Mixture)`: Flat intrinsic flux + catalog PSF-weighted blend flux + 1-parameter outlier/artifact component (`k = 4` params, plus astrometric/rchi2 log-likelihood penalty).
- `M2 (Constant-Color Periodic Rotator)`: `m_W3(t) = m_30 + A_1 cos(ωt) + B_1 sin(ωt) + A_2 cos(2ωt) + B_2 sin(2ωt)`, `m_W4(t) = m_W3(t) - C_0`, scanned over `P_rot ∈ [2.2 h, 200 h]` (`k = 7` params).
- `M3 (Color-Shifting Outburst / Ramp)`: Logistic/step-ramp in W3 with independent amplitude in W4 (`ΔC != 0`, `k = 6` params).
- `M4 (Constant-Color Non-Periodic Surge)`: Logistic/step-ramp in W3 with strictly identical amplitude in W4 (`ΔC = 0`, `k = 5` params), requiring `ΔBIC(M4 vs min(M0,M2)) <= -10.0` (strong Bayes factor `> 150:1` over passive models, since M4 is nested inside M3 with `Δk = -1`) AND `M3` does NOT beat `M4` by `>= 4.0` BIC, AND clean H1 checks to declare H4.

### Model C: Non-Parametric Bootstrap & Permutation Forensics (`model_c_nonparam`)
- Zero parametric lightcurve shape assumptions:
  1. Permutation test (2,000 permutations) comparing `astrom_offset`, `w3rchi2`, `f_blend` between brightest 35% and faintest 35% frames, plus empirical z-score of target `ΔW3` vs co-framed static neighbor stars.
  2. Weighted bootstrap (2,000 resamples) of bright-vs-faint color difference `ΔC_BF` and its 95% CI.
  3. Non-parametric Phase Dispersion Minimization (PDM, 5 phase bins) strictly over multi-cycle folding periods `P_rot ∈ [2.2 h, 0.65 × span]` vs Spearman monotonic rank correlation `|ρ(t, W3)|`.

## 4. Pre-Unblinding Calibration Gate
Before running Models A, B, C on real `(516809) 2010 LC119` data:
- Run `5,000` synthetic controls (1,000 each: Flat, H1 Blend/Artifact, H2 Rotator including fast & slow rotators, H3 Color-Shifting Outburst, H4 Constant-Color Non-Periodic Surge) sampled on a realistic WISE `95.3-min` cadence over `1.9 days`.
- Gate criteria:
  - False-positive H4 rate on `{Flat, H1, H2, H3}` MUST be `< 1.0%` (`< 40 / 4,000`) for the consensus classifier.
  - Recovery (TPR) on H1, H2, H3, H4 MUST be `>= 80%`.
- Commit `ASSUMPTIONS.md`, `FREEZE.md`, all model code, tests, and calibration results to git BEFORE unblinding `(516809) 2010 LC119`.
