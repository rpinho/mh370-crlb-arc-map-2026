# MH370 Exact 7th-Arc Cramér–Rao Information Map & AusSeabed Coverage-Overlap Audit (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25164909.svg)](https://doi.org/10.5281/zenodo.25164909)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A pre-registered Fisher Information Matrix (FIM) and Cramér–Rao Lower Bound (CRLB) information map along the **Malaysia Airlines Flight 370 (MH370)** 7th arc (`25°S–40°S`) across **4 autopilot modes** (`TRUE_TRACK`, `MAG_TRACK`, `TRUE_HDG`, `MAG_HDG`) and **4 nested nuisance models** (`MODEL_A` base steady-cruise, `MODEL_B` +OCXO bias/drift, `MODEL_C` +2 mid-flight speed steps, `MODEL_D` joint OCXO + speed steps), paired with a **3,040-path profile-likelihood and Monte Carlo attainment audit** and a **20,000-null AR(1) spatial-autocorrelation-controlled overlap test** against raw AusSeabed Phase-2 sonar coverage.

All forward-model equations, noise covariances, synthetic control gates, and overlap tests were frozen in [`FREEZE.md`](FREEZE.md) prior to unblinding any sonar coverage data.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 + R2) performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R2 **`VERDICT: ACCEPT`** (`14/14` pytest regressions passing, Ashton et al. 2015 Tables 3/4/6/7/8/9 calibration verified, bit-for-bit fresh-clone reproducibility verified — see [`REFEREE_R1.md`](REFEREE_R1.md) and [`REFEREE_R2.md`](REFEREE_R2.md)).

---

## Headline Scientific Findings

1. **Exact 7th-Arc Cramér–Rao Information Map (`25°S–40°S`, 4 Modes × 4 Nuisance Models):**
   - **Cross-arc CRLB** is tightly pinned to **`4.03–5.52 km`** (`4.0–5.5 km`) everywhere along the arc across all modes and nuisance models.
   - **4-mode mean along-arc `MODEL_A` CRLB** (full 31-latitude grid, `-40.0°` to `-25.0°`, `0.5°` spacing) is **best-pinned at `37.0°S` (`141.88 km`)** and **worst-pinned in the northern trough `25°S–30°S` (`174.54 km` base / `1,208.54 km` under joint OCXO + speed steps `MODEL_D`)** and the **southern tangent `39.5°S–40.0°S` (`174.55 km`)**.
   - **Nuisance inflation:** Adding mid-flight speed steps alone (`MODEL_C`) inflates the 4-mode mean CRLB modestly (`1.04×–1.30×`, `171.09–195.23 km`); adding OCXO bias + linear drift (`MODEL_B`) inflates `2.15×–3.52×` (`350.68–582.77 km`, `TRUE_TRACK` up to `1,126.4 km @32.5°S`); joint OCXO + speed steps (`MODEL_D`) explodes `3.94×–6.92×` (`641.82–1,208.54 km`, `TRUE_TRACK` up to `2,418.4 km @25.0°S`, $\kappa(I) \sim 1.67\times 10^6$).
2. **3,040-Path Profile-Likelihood & Monte Carlo Attainment — Concrete `MODEL_B` FIM Breakdown:**
   - Under `MODEL_A` (`2,240` paths), local FIM is exact: `prof/CRLB ∈ [0.978, 1.011]`, MC $\eta = \text{RMSE}/\text{CRLB}$ median **`1.010`** (`[0.901, 1.280]`). Under `MODEL_C` (`400` paths), median $\eta = \mathbf{1.092}$ (`[0.945, 1.158]`).
   - Under `MODEL_B` (+OCXO, `400` paths), local FIM **breaks down in both directions**: non-Gaussian underestimation in `MAG_HDG` (`-30.0°S` `prof/CRLB = 1.677`, `-31.0°S` MC **$\eta = 1.600$**) and bounded-MLE shrinkage below the unbiased CRLB in `TRUE_TRACK` (`-35.0°S` MC **$\eta = 0.648$**).
3. **20,000-Null AR(1) Spatial-Autocorrelation Overlap Test — NULL:**
   - On synthetic AR(1) ($\phi = 0.7$) nulls, naive i.i.d. permutation inflates the $\alpha = 0.05$ false-positive rate **4× (`20.0%`)**, whereas stationary block bootstrap (`6.0%`) and AAFT Fourier phase surrogates (`2.0%`) are properly calibrated.
   - Unblinded against raw AusSeabed Phase-2 WFS GeoJSONs (`6,763` polygons, `34,727` interior holes), **full-arc `25°S–40°S` overlap is NULL** (`MEAN4_MODEL_A`, $\pm 20\,\text{NM}$: $\rho_S = +0.420$, $E = 1.837$, **$p_{\text{block}} = 0.0670$, $p_{\text{Fourier}} = 0.0890$**, versus falsely significant naive $p_{\text{perm}} = 0.0025$). All nuisance models (`MODEL_B/C/D`) and sensitivity corridor widths (`±15 km`, `±50 km`) yield identical null conclusions.
   - **WFS-Only vs 4-Layer 5 m Mosaic Disclosure:** WFS-only in-corridor holes (`32.5°S–39.25°S`, $n=28$ bins) are null (`MEAN4_MODEL_A` $\rho_S = -0.045, p_{\text{block}} = 0.622, p_{\text{Fourier}} = 0.548$; `3/28` non-zero bins: `-38.00°S` `1.08%`, `-38.50°S` `9.68%`, `-38.75°S` `9.68%`). In the 4-layer 5 m AusSeabed sonar mosaic, all 3 southern WFS hole bins are completely infilled (`0.00%` unsearched), while north of `-35.0°S` `15.7%–65.2%` of points inside the coarse WFS outer hull fall outside the narrower 5 m mosaic swath (`MEAN4_MODEL_D` remains null at $\rho_S = -0.0008, p_{\text{Fourier}} = 0.521$; see [`GRIEF.md`](GRIEF.md) §G3).

---

## Summary Tables

### Along-Arc 1σ CRLB (`25°S–40°S`, Full 31-Latitude Grid)

| Mode / Ensemble | `MODEL_A` (Base) | `MODEL_B` (+OCXO) | `MODEL_C` (+2 Speed Steps) | `MODEL_D` (Joint OCXO + Speed) |
|---|---:|---:|---:|---:|
| **`TRUE_TRACK`** | `190.7–220.9 km` (med `209.4`) | up to `1,126.4 km` | — | up to `2,418.4 km` |
| **`MAG_TRACK`** | `142.3–190.8 km` (med `151.7`) | — | — | — |
| **`TRUE_HDG`** | `119.7–195.4 km` (med `148.9`) | — | — | — |
| **`MAG_HDG`** | `91.6–180.1 km` (med `119.7`) | FIM breakdown (`η = 1.600`) | — | — |
| **4-Mode Mean** | **`141.88–174.55 km`** (min `@37.0°S`) | **`350.68–582.77 km`** (`2.15×–3.52×`) | **`171.09–195.23 km`** (`1.04×–1.30×`) | **`641.82–1,208.54 km`** (`3.94×–6.92×`) |

*(Cross-arc 1σ CRLB is `4.03–5.52 km` everywhere across all modes and models. Full per-latitude tables are in [`results/preunblind_crlb_and_gates.json`](results/preunblind_crlb_and_gates.json).)*

### Unblinded AusSeabed Phase-2 Coverage-Overlap Audit (`±20 NM` Primary Corridor)

| Test | Statistic ($\rho_S$) | Naive $p_{\text{perm}}$ (Invalid) | Calibrated $p_{\text{block}}$ | Calibrated $p_{\text{Fourier}}$ | Verdict |
|---|---:|---:|---:|---:|---|
| Full-arc $U(\phi_7)$ vs `MEAN4_MODEL_A` | `+0.420` | `0.0025` (4× FPR inflated) | **`0.0670`** | **`0.0890`** | **NULL** |
| Full-arc $U(\phi_7)$ vs `MEAN4_MODEL_B` | `-0.026` | — | — | **`0.528`** | **NULL** |
| Full-arc $U(\phi_7)$ vs `MEAN4_MODEL_C` | `-0.610` | — | — | **`0.951`** | **NULL** |
| Full-arc $U(\phi_7)$ vs `MEAN4_MODEL_D` | `+0.064` | — | — | **`0.366`** | **NULL** |
| In-corridor WFS holes $H(\phi_7)$ vs `MEAN4_MODEL_A` | `-0.045` | — | **`0.622`** | **`0.548`** | **NULL** *(see WFS vs 5 m caveat)* |
| In-corridor WFS holes $H(\phi_7)$ vs `MEAN4_MODEL_D` | `+0.147` | — | **`0.257`** | **`0.263`** | **NULL** |

---

## Key Caveats & Limitations

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for proofs/counterexamples of all 6 implicit assumptions and [`GRIEF.md`](GRIEF.md) for 5 adversarial self-critiques:
- **Post-turn steady-cruise model:** Starts at `19:41:03 UTC` without an `18:22 UTC` primary-radar turn prior; excludes the anomalous `00:19:29` BFO (`182 Hz`, terminal descent).
- **WFS-only vs 4-layer 5 m mosaic:** The bundled unblinded JSON (`results/unblind_overlap.json`) evaluates the 3 raw AusSeabed Phase-2 WFS GeoJSON layers (`6,763` polygons, `34,727` holes). Raw `phase2_sss_deeptow.geojson` (`6.3 MB`) is omitted from git to keep the repository lightweight; set `MH370_SONAR_DIR` to re-run `src/run_unblind_overlap.py` from raw AusSeabed WFS GeoJSONs.

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                    # Audit of 6 implicit assumptions (proofs & counterexamples)
├── CITATION.cff                      # Machine-readable citation metadata
├── FREEZE.md                         # Pre-unblinding freeze (commit 2d6c219)
├── GRIEF.md                          # Adversarial referee self-critique (5 attacks)
├── LAUNCH_FACTS.md                   # Verified R2 headline receipt & social embargo notice
├── LICENSE                           # CC-BY-4.0 license
├── REFEREE_R1.md                     # Blind CLEAN_ROOM R1 audit (MINOR REVISION)
├── REFEREE_R2.md                     # Blind CLEAN_ROOM R2 sign-off (VERDICT: ACCEPT)
├── STATUS.md                         # Full compute, unblinding & fresh-clone verification log
├── pyproject.toml                    # Python dependencies & pytest configuration
├── data/
│   ├── igrf_decl_2014-03-08.npz      # IGRF-2014 magnetic declination grid (2014-03-08)
│   └── ncep/
│       ├── uwnd.nc                   # NCEP Reanalysis 250 hPa zonal wind (2014-03-07/08)
│       └── vwnd.nc                   # NCEP Reanalysis 250 hPa meridional wind (2014-03-07/08)
├── results/
│   ├── preunblind_crlb_and_gates.json # Engine 1 CRLB map, Engine 2 MC/profile, Engine 3 AR(1) gates
│   └── unblind_overlap.json          # Unblinded AusSeabed Phase-2 overlap results
├── src/
│   ├── __init__.py
│   ├── inmarsat_physics.py           # Ashton et al. (2015) BTO/BFO physics & 7th-arc solver
│   ├── autopilot.py                  # 4-mode backward RK4 trajectory & wind/IGRF interpolator
│   ├── crlb_fim.py                   # Exact FIM/CRLB engine & Richardson Jacobian verifier
│   ├── profile_mc.py                 # Profile-likelihood & 3,040-path MC attainment engine
│   ├── coverage_overlap.py           # Polygon/hole classifier & block/Fourier null engine
│   ├── run_preunblind.py             # Pre-unblinding Engine 1/2/3 compute runner
│   └── run_unblind_overlap.py        # Unblinded AusSeabed Phase-2 overlap runner
└── tests/
    └── test_pipeline.py              # 14 permanent physics, FIM, profile & overlap regression tests
```

---

## Reproducing From Scratch

Requires Python `>= 3.11`, `numpy`, `scipy`, and `pytest` (declared in `pyproject.toml`).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# 1. Run all 14 permanent physics, FIM, profile, and overlap regression tests
python -m pytest -v

# 2. Reproduce pre-unblinding Engine 1 CRLB map, Engine 2 profile/MC, and Engine 3 AR(1) gates
python -m src.run_preunblind

# 3. Reproduce unblinded AusSeabed Phase-2 overlap (requires raw AusSeabed WFS GeoJSONs)
MH370_SONAR_DIR=/path/to/ausseabed_wfs_geojsons python -m src.run_unblind_overlap
```

---

## Citation

If you use this code, data, or analysis, please cite:

```bibtex
@software{pinho_2026_mh370_crlb_arc_map,
  author       = {Pinho, Ricardo},
  title        = {{Exact 7th-Arc Cramér-Rao Information Map (25°S-40°S) and Spatial-Autocorrelation-Controlled AusSeabed Coverage-Overlap Audit for MH370}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25164909},
  url          = {https://doi.org/10.5281/zenodo.25164909}
}
```

See [`CITATION.cff`](CITATION.cff) for machine-readable metadata. Concept DOI (all versions): `10.5281/zenodo.25164908`.
