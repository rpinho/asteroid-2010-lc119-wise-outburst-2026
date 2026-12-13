# Forensic Investigation of the 2010 WISE Mid-IR Brightening and Thermal Warming Outburst of Main-Belt Asteroid `(516809) 2010 LC119`

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167732.svg)](https://doi.org/10.5281/zenodo.25167732)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

> **Status:** **REAL ACTIVE-ASTEROID THERMAL WARMING EVENT (`H3`) — `H1` ARTIFACT & `H4` CONSTANT-COLOR TECHNOSIGNATURE REJECTED** — Independently audited to `VERDICT: ACCEPT` in Round 2 by a blind `CLEAN_ROOM` referee ([`REFEREE_R2.md`](REFEREE_R2.md), audited commit `839e5ee77b02fc72a36d4a9f0aa4e6ea577598a4`).  
> **Not externally peer-reviewed.**

---

## Executive Summary

Main-belt asteroid **(516809) 2010 LC119** ($D = 1.793 \pm 0.013\text{ km}$, $p_V = 0.098 \pm 0.009$, $a = 2.65\text{ au}$, $e = 0.281$, $H = 17.10$) was previously flagged for a dramatic `~1.6 mag` brightening in WISE `W3` ($12\,\mu\text{m}$) and `W4` ($22\,\mu\text{m}$) over just `1.92 days` (`MJD 55361.28–55363.19`, June 14–16, 2010; $r = 1.919\text{ au}$, $\Delta = 1.622\text{ au}$, $\alpha = 31.96^\circ$), with an initial report suggesting constant color.

We conducted an independent, strictly **pre-registered** forensic investigation (`FREEZE.md`, `ASSUMPTIONS.md`, pre-unblinding freeze commit `59a971e`, calibrated on `5,000` synthetic controls before unblinding) directly from raw public **JPL SBDB**, **JPL Horizons** (WISE spacecraft-centric `500@-163`), **NASA/IPAC IRSA WISE 4-band L1b** (`allsky_4band_p1bs_psd`) and **AllWISE** (`allwise_p3as_psd`) catalogs, **co-framed reference stars**, and **ESA Gaia DR3**.

### Headline Findings

1. **Not an Instrumental Artifact or Background Blend (`H1` Rejected):**
   - `18/20` WISE 4-band L1b single-exposure detections are pristine point-source matches (`0.32"` median offset from WISE spacecraft-centric Horizons `500@-163`, `w3rchi2 = 0.46–1.71`, `2` frames cleanly vetoed by the pre-registered `H1` rule).
   - **AllWISE static blend `< 0.11%`** (`0` Gaia DR3 stars within `5"`), **zero W3/W4 saturation** (`w3sat = w4sat = 0`), flat sky background (`< 2.5%`), and focal-plane `w3x/w4x` flat-field/PSF gradients ruled out by `a`/`b`-scan overlap.
   - Multi-epoch co-framed reference stars (`>= 6` frames: `6` stars, `48` rows) show `E2 − E1` color drift **`+0.042 ± 0.056 mag`** — **opposite sign** to the target's warming shift — and `3/3` static null tracks (`>= 8` frames) classify as `FLAT`.
2. **Real, Monotonic Mid-IR Brightening + Significant Thermal Warming (`H4` Rejected):**
   - **`W3 (12 µm)`** brightens monotonically by **`-1.618 mag`** (`9.634 ± 0.119 → 8.016 ± 0.038`, **`4.44×` flux**; **`n = 18` clean Spearman `ρ = -0.9897`, `p = 6.26 × 10⁻¹⁵`**; `n = 14` joint W3+W4 `ρ = -0.9780`, `p = 1.55 × 10⁻⁹`). `W4 (22 µm)` brightens from `~7.5` to a plateau at `6.13 ± 0.05`, and `W2 (4.6 µm)` brightens from undetected (`~15.1`) to `14.00`.
   - **`W3 − W4` color shifts by `-0.405 ± 0.084 mag` (`4.84σ` WARMER)** between Epoch 1 (`MJD 55362.00–55362.45`) and Epoch 2 (`MJD 55362.60–55363.20`), corresponding to a monochromatic blackbody warming of **`T_BB: 218.8 K → 256.5 K`** ($\Delta T_{\text{BB}} = +37.7\text{ K}$). The warming shift is robust without any epoch gap (`n = 14` linear `-0.367 ± 0.091 mag/day`, `4.01σ`; `n = 12` high-SNR linear `-0.432 ± 0.098 mag/day`, `4.38σ`; contiguous `6v6` `-0.355 ± 0.077 mag`, `4.62σ`; ascending-only `a`-scan `-0.418 ± 0.095 mag`, `4.39σ`).
3. **Verdict (`H3`) & Honest Disclosure:**
   - All three pre-registered models (Model A, Model B minimum BIC, Model C bootstrap) select **`H3` — a real main-belt asteroid dust outburst / active-asteroid thermal warming event** caught in progress by WISE, decisively rejecting both `H1` (artifact/blend) and `H4` (constant-color anomalous radiator / technosignature, **`ΔBIC(H3 vs H4) = -10.07`**; `BIC(H3) = 55.28 < BIC(H2) = 58.53 < BIC(H4) = 65.35 ≪ BIC(FLAT) = 1122.10`).
   - **Secondary Natural Alternative Disclosed:** Because the WISE baseline spans only `1.92 days`, an extreme slow rotator (**`P_rot > 65 h`**, Zappalà-corrected $\Delta m(0) = 0.95\text{ mag}$, axis ratio $a/b \approx 2.40$ at $\alpha = 31.96^\circ$) with a strong hemispherical thermal/albedo dichotomy cannot be strictly excluded on this baseline alone (`GRIEF.md`).

![Forensic Analysis of (516809) 2010 LC119](fig1_lc119_forensics.png)

---

## Repository Structure

- [`FREEZE.md`](FREEZE.md) & [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Pre-unblinding registration, decision rules, and implicit assumption proofs/counterexamples (frozen at commit `59a971e` prior to unblinding).
- [`RESULTS.md`](RESULTS.md) & [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Exact forensic numbers, 3-model verdicts, and verified facts sheet.
- [`GRIEF.md`](GRIEF.md) — Adversarial self-critique (slow-rotator `P_rot > 65 h` alternative, Model B `ΔBIC` gate nuance, monochromatic `T_BB` bandpass caveat).
- [`REFEREE_R1.md`](REFEREE_R1.md) & [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind `CLEAN_ROOM` referee audits (`R1: MINOR REVISION` → `R2: VERDICT: ACCEPT` with bit-identical fresh-clone rerun).
- [`STATUS.md`](STATUS.md) — Investigation status and verification summary.
- [`src/`](src/) — Public archive fetcher (`fetch_data.py`), frozen forensic models (`forensics.py`), 5,000-trial control calibration (`calibrate_controls.py`), unblinded forensic runner (`unblind_lc119.py`), and dynamic figure generator (`make_figure.py`).
- [`tests/test_forensics.py`](tests/test_forensics.py) — `11` automated `pytest` unit and R1 regression tests.
- [`data/`](data/) & [`results/`](results/) — Cached public JPL/IRSA/Gaia query extracts (`< 250 KB` total) and frozen JSON/CSV outputs (`calibration_5000.json`, `unblind_lc119.json`, `lc119_forensic_table.csv`).

---

## Quick Reproduction

```bash
# 1. Install dependencies (Python >= 3.9)
python3 -m pip install -e .

# 2. Run all 11 unit & regression tests
pytest -v

# 3. Re-run 5,000 synthetic calibration controls (optional, ~15 s)
PYTHONPATH=src python3 src/calibrate_controls.py

# 4. Reproduce bit-identical unblinded forensic verdict, CSV table, and JSON
PYTHONPATH=src python3 src/unblind_lc119.py

# 5. Regenerate fig1_lc119_forensics.png dynamically from results/unblind_lc119.json
python3 src/make_figure.py
```

---

## Citation

If you use this code, pre-registration protocol, or forensic results, please cite the archived Zenodo release:

> Pinho, R. (2026). *Forensic Investigation of the 2010 WISE Mid-IR Brightening and Thermal Warming Outburst of Main-Belt Asteroid (516809) 2010 LC119* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25167732 (Concept DOI: https://doi.org/10.5281/zenodo.25167731)

```bibtex
@software{pinho_2026_asteroid_2010_lc119_outburst,
  author    = {Pinho, Ricardo},
  title     = {{Forensic Investigation of the 2010 WISE Mid-IR Brightening and Thermal Warming Outburst of Main-Belt Asteroid (516809) 2010 LC119}},
  year      = 2026,
  publisher = {Zenodo},
  version   = {1.0.0},
  doi       = {10.5281/zenodo.25167732},
  url       = {https://doi.org/10.5281/zenodo.25167732}
}
```

---

## Authorship, AI Disclosure & License

- **Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; pipeline implementation, statistical analysis, and independent blind `CLEAN_ROOM` refereeing were performed with AI assistance. All numerical results are reproduced directly from public NASA/IPAC IRSA, JPL SBDB/Horizons, and ESA Gaia DR3 archives and locked by 11 automated `pytest` regression tests.
- **License:** [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE)
