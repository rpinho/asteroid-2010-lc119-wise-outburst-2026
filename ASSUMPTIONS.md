# Implicit Assumptions & Stress-Test Analysis (`ASSUMPTIONS.md`)

Target: `(516809) 2010 LC119` (Main-belt asteroid, `H = 17.10`, `D = 1.793 ± 0.013 km`, `p_V = 0.098 ± 0.009`, `a = 2.65 au`, `e = 0.281`).
Following `SWARM_IT_RULES.md` Rule #3 ("Effort max"), every implicit assumption in our forensic pipeline is listed below with either a mathematical/numerical proof or a concrete counterexample and mitigation.

---

## A1. Spacecraft-Centric Ephemeris Accuracy (WISE Parallax)
- **Implicit Assumption:** Querying JPL Horizons with geocentric observer code `500` would match WISE single-exposure positions to `< 1"`.
- **Counterexample (Why Geocentric Fails):** WISE orbits Earth at `~525 km` altitude (`r_LEO ≈ 6900 km`). At geocentric distance `Δ = 1.62 au ≈ 2.42 × 10^8 km`, the spacecraft parallax is `6900 / 2.42e8 rad ≈ 5.9"`! Using geocentric ephemerides would falsely induce up to `6"` astrometric offsets and falsely trigger H1 (background blend / astrometric mismatch).
- **Proof / Mitigation:** We MUST query JPL Horizons with observer code `500@-163` (WISE spacecraft-centric ephemeris) at 10-minute cadence over the full observation window and interpolate with a cubic spline in MJD. At 10-minute spacing, cubic spline interpolation error for an MBA moving at `~0.42 deg/day` (`~10.5"/10 min`) with orbital acceleration `< 0.002 deg/day²` is `< 0.001"` (negligible compared to WISE's `~0.4"` W3 astrometric uncertainty).

## A2. Constant `W3 − W4` Color Under Passive Triaxial Rotation
- **Implicit Assumption:** A rotating, uniformly-colored triaxial ellipsoid asteroid produces constant `W3 − W4` color as its projected cross-sectional area varies.
- **Mathematical Proof:** Under the Near-Earth Asteroid Thermal Model (NEATM) for a uniform-albedo, uniform-beaming-parameter (`η`) body at fixed heliocentric distance `r` and phase angle `α` over `1.9 days` (`Δr/r < 0.003`, `Δα < 0.5°`), the spectral flux density is `F_ν(λ, t) = A_proj(t) · B_ν(λ, T_eff(r, α, η))`. The flux ratio `F_ν(12 µm, t) / F_ν(22 µm, t) = B_ν(12 µm, T_eff) / B_ν(22 µm, T_eff)` is strictly independent of `A_proj(t)`, so `W3(t) - W4(t) = const`.
- **Concrete Counterexample:** High thermal inertia (`Γ > 200 J m⁻² K⁻¹ s⁻¹/²`) on a fast rotator or strong hemispherical albedo/regolith dichotomy can cause a small `W3 − W4` phase lag or modulation (`~0.05–0.12 mag`).
- **Mitigation:** Model A and Model B allow a tolerance of `|Δ(W3 − W4)| < 0.15 mag` for H2 (rotation) while requiring `|Δ(W3 − W4)| >= 0.20 mag` (or PSF broadening / non-periodic decay) to strongly favor H3 (dust outburst).

## A3. Phase-Angle Amplitude Enhancement (`a/b` Axial Ratio Mapping)
- **Implicit Assumption:** A `1.6 mag` rotational amplitude directly requires a physical axial ratio `a/b = 10^(0.4 × 1.6) = 4.37`, which would be extreme/unphysical for a main-belt asteroid.
- **Concrete Counterexample (Zappalà et al. 1990):** At non-zero solar phase angle `α`, self-shadowing across an elongated or irregular body amplifies the observed peak-to-trough lightcurve amplitude as `Δm(α) ≈ Δm(0) · (1 + m · α)` with empirical slope `m ≈ 0.015–0.030 deg⁻¹` (S-type `~0.030`, C-type `~0.015`). WISE observes near quadrature (`α ≈ 28°–31°` for `r = 1.92 au`, `Δ = 1.62 au`). At `α = 30°`, `1 + m α ≈ 1.45–1.90`! Therefore, an observed `Δm(30°) = 1.6 mag` can be produced by an intrinsic zero-phase amplitude `Δm(0) ≈ 0.84–1.10 mag`, corresponding to `a/b ≈ 2.17–2.76`—elongated, but well within the known LCDB main-belt asteroid distribution (e.g., `(1620) Geographos`, `(433) Eros`, `(216) Kleopatra`, and hundreds of small MBAs).
- **Mitigation:** We explicitly compute both the raw `a/b_obs = 10^(0.4 Δm)` AND the phase-angle-corrected `a/b_0 = 10^(0.4 Δm / (1 + m α))` using the exact Horizons phase angle `α` at MJD 55362.

## A4. WISE 95-Minute Orbital Cadence & Nyquist Aliasing
- **Implicit Assumption:** A Lomb-Scargle periodogram on WISE L1b data unambiguously recovers the true rotation period `P_rot`.
- **Concrete Counterexample:** WISE's sun-synchronous polar orbit has period `P_WISE ≈ 95.3 min` (`1.588 h`), sampling a target roughly every `1.59 h` or `3.18 h` (consecutive orbits) over `~1.5–2.0 days`. The sampling frequency `f_s ≈ 15.1 day⁻¹` creates strong spectral window aliases at `f_alias = |f_true ± k f_s|`. A true double-peaked rotation period of `P_rot = 4.0 h` (`f_lc = 2/P_rot = 12 day⁻¹`) aliases with `f_s = 15.1 day⁻¹` to `f_alias = 3.1 day⁻¹` (`P_lc ≈ 7.7 h`, `P_rot ≈ 15.5 h`), OR a true slow rotator (`P_rot ≈ 48–96 h`, i.e., `P_lc ≈ 24–48 h`) observed over `1.9 days` can appear as a nearly monotonic half-cycle brightening!
- **Numerical Proof / Mitigation:**
  1. Our synthetic control suite (`>= 5,000` trials) explicitly samples synthetic rotators on the EXACT WISE cadence (`~95.3 min` irregular sampling over `1.9 days`), including slow rotators (`P_rot` up to `96 h`) and fast rotators (`2.2–20 h`), so we measure the exact aliasing and monotonicity false-positive rates directly.
  2. We check whether a slow-rotator half-cycle (`P_rot > 48 h`) can mimic a monotonic brightening over 1.9 days (`1.9 days = 45.6 h`, so a `P_rot ≈ 180 h` rotator has a `45 h` quarter-period from trough to peak!). This is a critical degeneracy between H2 (very slow rotator) and H4 (monotonic constant-color surge), which we must explicitly test and disclose in `GRIEF.md`!

## A5. Background Blending & WISE PSF Wing Contamination
- **Implicit Assumption:** Checking only for a static source within `2"` of the asteroid rules out background blends.
- **Concrete Counterexample:** WISE PSF FWHM is `6.1"` (W1), `6.4"` (W2), `6.5"` (W3), and `12.0"` (W4). A bright static mid-IR star or galaxy located `4"–10"` away from a single exposure's asteroid position can blend into the W3/W4 PSF, boosting measured brightness, shifting the centroid by `1"–4"`, and inflating `w3rchi2` / `w4rchi2` (or setting `nb > 1` / `na > 0`).
- **Mitigation:** We cross-match EVERY single-exposure position against AllWISE (`allwise_p3as_psd`), Gaia DR3, and Pan-STARRS1 out to `15"` radius, compute exact Gaussian-PSF-weighted expected contamination flux in W3 and W4, check `nb`, `na`, `w3rchi2`, `w4rchi2`, `cc_flags`, `qual_frame`, `saa_sep`, `moon_masked`, AND inspect actual WISE L1b cutout FITS images if available.

## A6. Frame-Level Photometric Zero-Point / Background Stability
- **Implicit Assumption:** WISE L1b single-exposure `w3mpro` and `w4mpro` are photometrically stable to `< 0.05 mag` across consecutive scans.
- **Concrete Counterexample:** South Atlantic Anomaly (SAA) passages (`saa_sep <= 0`), Moon scattered light (`moon_masked`), latent images (`cc_flags`), or cryogen/detector temperature drifts can shift an entire frame's zero-point or add background noise.
- **Mitigation:** We extract `20–50` bright, non-variable static reference stars (`w3snr > 10`, `w4snr > 5`) from the EXACT same WISE frames (`scan_id`, `frame_num`) as the target detections, compute frame-by-frame median `ΔW3_ref` and `ΔW4_ref`, and use those real reference stars as an empirical null distribution.

## A7. Magnitude Errors & Upper Limits (`w3sigmpro`, `w4sigmpro`)
- **Implicit Assumption:** All `w3mpro` and `w4mpro` values in `allsky_4band_p1bs_psd` are real detections.
- **Concrete Counterexample:** When `w3snr < 2` (or `w4snr < 2`), WISE reports a 95% confidence **upper limit** in `w3mpro`/`w4mpro` with `w3sigmpro = NULL` (`ph_qual = 'U'`). Treating an upper limit as a detection creates fake brightening/fading trends!
- **Mitigation:** Strict filtering: only `w3sigmpro` finite (non-null) and `w3snr >= 3` count as W3 detections (similarly for W4, with upper limits tracked separately and never mixed into weighted chi-squared fits as point measurements).
