# Adversarial Self-Critique (`GRIEF.md`)

Following `SWARM_IT_RULES.md` Rule #6 ("Grief your own result"), we attack our own `H3` verdict as the harshest referee would and disclose every limitation or unresolved degeneracy.

---

## Attack 1: Could a Very Slow Rotator (`P_rot ≈ 66–180 h`) with Thermal Inertia / Albedo Dichotomy Explain Everything Without Any Outburst?
- **The Attack:** Our WISE baseline is only `1.92 days` (`46.04 hours`). We NEVER observed `(516809) 2010 LC119` return to its baseline `W3 ≈ 9.63` magnitude! In Model B (BIC), a constant-color `P_rot = 66.3 h` rotator (`BIC = 58.53`) is only `ΔBIC = +3.26` worse than `H3` (`BIC = 55.28`)—positive but NOT decisive (`< 6`), which is why Model B's discrete gate (`ΔBIC < -4.0`) outputs `H2`. If you allow a slow rotator to ALSO have a hemispherical thermal-inertia or albedo dichotomy (cooler dusty face `T ≈ 219 K` rotating into a warmer rocky/subsolar face `T ≈ 257 K`), couldn't that fit BOTH the `1.62 mag` rise AND the `-0.405 mag` color shift?
- **Honest Verdict on Attack 1:** **PARTIALLY VALID — EXPLICITLY DISCLOSED.**
  - At exact Horizons solar phase angle **`α = 31.96°`**, Zappalà phase-angle shadowing (`1 + 0.022 × 31.96° = 1.703`) means a `1.618 mag` observed amplitude requires an intrinsic zero-phase amplitude **`Δm(0) = 0.95 mag`** (**`a/b ≈ 2.40`**), which is elongated but physically possible for a `1.8 km` MBA.
  - However, a `+37.7 K` (`-0.405 mag` in `W3 − W4`) hemisphere temperature jump at fixed `r = 1.919 au` and fixed `α = 31.96°` over just `12 hours` is unusually large for a passive MBA (typical MBA rotational `W3 − W4` variation is `< 0.10 mag`), whereas micron-sized superheated dust in an expanding outburst naturally produces `ΔT ≈ +30–50 K`.
  - **Disclosure:** Because we lack post-MJD-55363 WISE observations (and optical follow-up during June 2010), we classify `(516809) 2010 LC119` as **primarily `H3` (dust outburst / thermal warming event)** while explicitly disclosing **an extreme slow rotator (`P_rot > 65 h`) with strong hemispherical thermal/albedo dichotomy** as an unexcluded natural astrophysical alternative. Crucially, BOTH `H3` and extreme `H2` decisively rule out `H4` (constant-color technosignature) and `H1` (artifact/blend).

## Attack 2: Why Did `W3` Show No PSF Broadening (`w3rchi2 = 0.46–1.71`) During a Supposed Dust Outburst?
- **The Attack:** If `(516809) 2010 LC119` ejected a dust cloud that doubled its effective diameter from `1.65 km` to `3.34 km`, shouldn't the WISE W3 PSF broaden?
- **Quantitative Counter-Proof:** At geocentric distance `Δ = 1.622 au = 2.43 × 10⁸ km`, WISE's W3 FWHM (`6.5"`) corresponds to **`7,650 km`** at the asteroid! Even if ejected dust expanded at `v_ej = 5–20 m/s` (typical MBA impact/sublimation ejecta speed) for `46 hours` (`1.66 × 10⁵ s`), the entire dust coma radius is only **`830–3,300 km` (`0.7"–2.8"`)**—strictly unresolved inside WISE's `6.5"` W3 PSF and `12.0"` W4 PSF! Therefore, point-source `w3rchi2 ≈ 1.0` is **100% expected** for a fresh (`< 2 day` old) MBA dust outburst at `1.62 au`.

## Attack 3: Detector Systematics (Saturation, Sky Gradients, Focal-Plane `w3x/w4x`, Aperture vs Profile-Fit)
- **The Attack:** Could WISE saturation, sky-background gradients, detector focal-plane (`w3x, w4x`) flat-fielding, or profile-fit photometry artifacts mimic a `-0.405 mag` warming shift?
- **Quantitative Counter-Proof (Independently Verified Against Raw IRSA L1b Columns):**
  - **Saturation:** `w3sat = 0.0` and `w4sat = 0.0` across all `20/20` frames (`W3 >= 8.02`, `> 4.2 mag` fainter than saturation; `W4 >= 6.05`, `> 6.4 mag` fainter than saturation).
  - **Sky Background:** `w3sky ∈ [2520.5, 2567.2]` DN (`< 1.8%` variation) and `w4sky ∈ [956.8, 981.6]` DN (`< 2.5%` variation), uncorrelated with `W3 − W4` (`p = 0.60` for `w3sky`, `p = 0.30` for `w4sky`).
  - **Focal-Plane Position (`w3x, w4x`):** Although `w3x` marches with time within `a`-scans, `b`-scans (`05517b, 05521b`) at `w3x = 662–769 px` show cool Epoch 1 color (`2.341, 2.274`), whereas `a`-scans (`05540a, 05544a`) at the exact same `w3x = 669–777 px` show warm Epoch 2 color (`1.922, 1.909`), ruling out focal-plane flat-field/PSF gradients.
  - **Standard Aperture Photometry (`w3mag − w4mag`):** Shows the same warming direction (`E1 = 2.220 ± 0.123 → E2 = 1.962 ± 0.103`, `ΔC = -0.258 ± 0.160 mag`, `1.61σ`, consistent within `< 1σ` of profile-fit `-0.405 ± 0.084 mag`, lower SNR due to `~2×` larger aperture errors).

## Attack 4: Did `W4` Eddington Bias or the `MJD 55362.45–55362.60` Split Choice Drive the Color Shift?
- **The Attack:** Could low-SNR early `W4` frames or cherry-picking the `E1/E2` boundary have artificially inflated the color shift?
- **Quantitative Counter-Proof:** Our pipeline already excludes `W4 SNR < 3.0`. Furthermore, removing the `MJD 55362.45–55362.60` gap completely preserves the warming signal at `> 4σ` across every test:
  - Weighted linear trend on all `n = 14` clean W3+W4 frames: **`-0.367 ± 0.091 mag/day` (`4.01σ`)**.
  - Weighted linear trend on all `n = 12` high-SNR frames (`MJD >= 55362.0`): **`-0.432 ± 0.098 mag/day` (`4.38σ`)**.
  - Contiguous `6 vs 6` high-SNR split: **`-0.355 ± 0.077 mag` (`4.62σ`)**.
  - Ascending-only (`a`-scan, `frame_num = 121`) E2 − E1: **`-0.418 ± 0.095 mag` (`4.39σ`)**.

## Attack 5: Multi-Epoch Co-Framed Reference Star Drift (Non-Vacuous Test)
- **The Attack:** Subtracting each star's own median across single-epoch stars forces `median(residual) = 0.0000` identically by construction.
- **Quantitative Counter-Proof:** Restricting strictly to multi-epoch static reference stars (`>= 6` distinct frames: `6` stars, `48` rows; `E1 n = 13`, `E2 n = 9`), the actual `E2 − E1` mean shift is `ΔW3 = -0.014 ± 0.016 mag`, `ΔW4 = -0.062 ± 0.054 mag`, and **`Δ(W3 − W4) = +0.042 ± 0.056 mag`**—consistent with zero (`< 1σ`) and in the **opposite direction** to the target's `-0.405 mag` warming shift.

## Attack 6: Monochromatic Blackbody vs WISE Bandpass Color Correction & `W2` Excess
- **Disclosure:** `T_BB = 218.8 K → 256.5 K` is a monochromatic (`11.56 / 22.09 µm`) blackbody estimate; WISE `W3` bandpass color corrections (Wright et al. 2010) shift absolute `T_BB` by `~5–10 K` while preserving `ΔT_BB ≈ +35–40 K`. The observed `W2 − W3 = 5.94 mag` (`~0.84 mag` brighter in W2 than a single isothermal `257 K` blackbody) is physically expected from a multi-temperature NEATM surface (subsolar `~290–310 K` + reflected sunlight) or superheated micron-sized dust.
