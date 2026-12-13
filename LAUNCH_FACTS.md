# LAUNCH_FACTS.md — MH370 7th-Arc Cramér-Rao Information Map & Coverage-Overlap Audit (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-crlb-arc-map-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25164909 (Concept DOI: `10.5281/zenodo.25164908`; Record: https://zenodo.org/records/25164909)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 **`VERDICT: ACCEPT`** (`14/14` pytest passed, Ashton et al. 2015 Tables 3/4/6/7/8/9 calibration verified, bit-for-bit fresh-clone reproducibility verified, all 3 R1 minor documentation revisions resolved cleanly with `FREEZE.md`, `src/`, `tests/`, and `results/` untouched — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed prior to unblinding (`2d6c219`); R2 audited commit `7f67fef` (Lead #51).
- **Canonical Determinism SHA-256:**
  - `results/preunblind_crlb_and_gates.json`: `e23fb2f44cc2f5abd3d9cf33fd9611a40295709dec7d29e13b73ca70c270735e`
  - `results/unblind_overlap.json`: `a66285d4735407c6bf96f753d887d26517b9d82b2c7cbb691f4b4d89277785c6`
  - `data/igrf_decl_2014-03-08.npz`: `6c97a4ae6ed0a528cdcb7dc74895895dc8c1f3fc6302045b19c9162092df7da3`
  - `data/ncep/uwnd.nc`: `779a486796ae743fddd5720febe0e99c3470e67dc75fd36f03d14e6dd0c53570`
  - `data/ncep/vwnd.nc`: `9ed2cc5d0394f3f1d219b5873d43891a24e0fb10cc90ee18db0560073ba9f6a1`

## Verified R2 Headline Numbers

### 1. Ashton et al. (2015) Forward-Model Physics Gate — PASS
- **Table 9 southern-cruise BFO RMS:** `0.705 Hz` (6 steady-cruise epochs `19:41:03–00:11:00`, gate `<= 2.0 Hz`).
- **Table 7/8 BFO sensitivity derivatives:** error `< 0.08 Hz` (`0.021–0.081 Hz`).
- **Table 3 KLIA BTO bias:** `-495,679.3 µs` (within `0.3 µs` of `-495,679 µs`).

### 2. Engine 1: Exact 7th-Arc Cramér–Rao Information Map (`25°S–40°S`, 4 Modes × 4 Nuisance Models)
- **Cross-arc 1σ CRLB:** pinned to **`4.03–5.52 km`** (`4.0–5.5 km`) everywhere across all 4 autopilot modes and 4 nuisance models.
- **Along-arc 1σ CRLB (`MODEL_A`, base steady-cruise):**
  - `TRUE_TRACK`: `190.7–220.9 km` (med `209.4 km`, max `@33.0°S`)
  - `MAG_TRACK`: `142.3–190.8 km` (med `151.7 km`, max `@25.0°S`)
  - `TRUE_HDG`: `119.7–195.4 km` (med `148.9 km`, max `@34.5°S`)
  - `MAG_HDG`: `91.6–180.1 km` (med `119.7 km`, min `@35.5°S`, max `@40.0°S`)
- **4-mode mean `MODEL_A` (full 31-latitude grid, `-40.0°` to `-25.0°`, `0.5°` spacing):**
  - Best-pinned at **`37.0°S`** (**`141.88 km`**).
  - Worst-pinned in the northern trough `25°S–30°S` (**`174.54 km`** at `25.0°S`) and southern tangent `39.5°S–40.0°S` (**`174.55 km`** at `40.0°S`).
- **Nuisance inflation (4-mode mean, full 31-latitude grid):**
  - `MODEL_B` (+OCXO bias & linear drift): `2.15×–3.52×` (`350.68–582.77 km`, `TRUE_TRACK` up to `1,126.4 km @32.5°S`).
  - `MODEL_C` (+2 mid-flight speed steps): `1.04×–1.30×` (`171.09–195.23 km`).
  - `MODEL_D` (joint OCXO + speed steps): `3.94×–6.92×` (`641.82–1,208.54 km`, max `@25.0°S`; `TRUE_TRACK` up to `2,418.4 km @25.0°S`, $\kappa(I) \sim 1.67\times 10^6$).

### 3. Engine 2: Profile-Likelihood & 3,040-Path Monte Carlo Attainment
- **`MODEL_A` (`2,240` paths, 100% convergence):** `prof/CRLB ∈ [0.978, 1.011]`, MC $\eta = \text{RMSE}/\text{CRLB}$ median **`1.010`** (`[0.901, 1.280]`).
- **`MODEL_C` (`400` paths, 100% convergence):** MC $\eta$ median **`1.092`** (`[0.945, 1.158]`).
- **`MODEL_B` (`400` paths, 100% convergence) — Concrete Local-FIM Breakdown:**
  - Non-Gaussian underestimation: `MAG_HDG` `-30.0°S` `prof/CRLB = 1.677` (`-31.0°S` MC **$\eta = 1.600$**, `226.3` vs `141.8 km`).
  - Bounded-MLE shrinkage below unbiased CRLB: `TRUE_TRACK` `-35.0°S` MC **$\eta = 0.648$** (`649.6` vs `1,003.8 km`).

### 4. Engine 3: 20,000-Null AR(1) Spatial-Autocorrelation Overlap Test — NULL
- **Synthetic AR(1) ($\phi = 0.7$, `20,000+` nulls) FPR at $\alpha = 0.05$:**
  - Naive i.i.d. permutation: **`20.0%`** (**4× inflated!**)
  - Stationary block bootstrap: **`6.0%`** (calibrated)
  - AAFT Fourier phase surrogate: **`2.0%`** (calibrated)
- **Real AusSeabed Phase-2 Full-Arc (`25°S–40°S`) Unsearched $U(\phi_7)$ vs `MEAN4_MODEL_A` ($\pm 20\,\text{NM}$):**
  - **NULL:** $\rho_S = +0.420$, $E = 1.837$, **$p_{\text{block}} = 0.0670$**, **$p_{\text{Fourier}} = 0.0890$** (vs falsely significant naive $p_{\text{perm}} = 0.0025$).
  - `MODEL_B` ($p_{\text{Four}} = 0.528$), `MODEL_C` ($p_{\text{Four}} = 0.951$), `MODEL_D` ($p_{\text{Four}} = 0.366$) are all null; sensitivity corridor widths (`±15 km`, `±50 km`) give identical null conclusions.
- **In-Corridor Interior Holes $H(\phi_7)$ (`32.5°S–39.25°S`, $n = 28$ bins, WFS-only):**
  - Sparse WFS holes: `0.73%` mean, `25/28` zeros, `3/28` non-zero bins (`-38.00°S` `1.08%`, `-38.50°S` `9.68%`, `-38.75°S` `9.68%`; `22.58%` at `narrow_15km`).
  - `MEAN4_MODEL_A` $\rho_S = -0.045$ ($p_{\text{block}} = 0.622, p_{\text{Four}} = 0.548$); `MODEL_D` $\rho_S = +0.147$ ($p_{\text{block}} = 0.257, p_{\text{Four}} = 0.263$).
- **Explicit WFS-Only vs 4-Layer 5 m Mosaic Disclosure:** All 3 southern WFS hole bins (`-38.00°S` to `-38.75°S`) are `0.00%` unsearched in the 4-layer 5 m AusSeabed mosaic (multi-vessel/AUV infill), whereas north of `-35.0°S` `15.7%–65.2%` of points inside the coarse WFS outer hull fall outside the narrower 5 m mosaic swath (`MEAN4_MODEL_D` remains null at $\rho_S = -0.0008, p_{\text{Fourier}} = 0.521$; see `GRIEF.md §G3`).
