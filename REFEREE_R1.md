# REFEREE_R1.md — Independent Blind CLEAN_ROOM Audit of `mh370_crlb_arc_map` (Lead #51)

**Target Repo:** `mh370_crlb_arc_map` (published as `rpinho/mh370-crlb-arc-map-2026`)  
**Audited Commit:** `93b28deb7ca264b4814c930d985bc6530e32711b` (`HEAD`)  
**Audit Date (UTC):** 2026-12-13  
**Policy:** Strict adversarial blind CLEAN_ROOM audit under `SWARM_IT_RULES.md`; MH370 **SOCIAL EMBARGO** observed (GitHub + Zenodo only after `VERDICT: ACCEPT`; NO X/social).

---

## VERDICT: MINOR REVISION

The underlying 3-engine codebase (`src/*.py`), physics calibration, pre-registration discipline, bit-for-bit reproducibility, and core null scientific conclusion (**no statistically significant overlap** between high-CRLB 7th-arc troughs and AusSeabed Phase-2 unsearched/shadow-masked cells once spatial autocorrelation is controlled) are **scientifically sound and independently verified**.

However, I cannot issue `ACCEPT` until **three concrete factual/disclosure discrepancies** in the lane's summary documents (`STATUS.md`, `ASSUMPTIONS.md`, `GRIEF.md`) are corrected — specifically: (1) 4-mode mean CRLB extrema in `STATUS.md:10-11` and `ASSUMPTIONS.md:27` were accidentally computed from the 7-point `prof_lats` (`lats[::5]`) subset rather than the full 31-latitude grid (`37.0°S / 141.88 km` actual minimum vs reported `37.5°S / 145.4 km`); (2) `GRIEF.md:24` understates the peak WFS in-corridor hole fraction by >3× (`1.1%–2.9%` reported vs `9.68%` actual at `-38.50°S` and `-38.75°S`); and (3) `GRIEF.md` omits the material sensitivity of the WFS-only `in_corridor_holes` test (`ρ_S = -0.045, p = 0.548`, driven by only 3/28 non-zero bins) to WFS-only vs the 4-layer 5 m sonar mosaic (`mosaic5m_z10_S32_33.tif`–`S38_39.tif`), where all 3 southern WFS hole bins are completely infilled (`0.00%`).

---

## 1. Git Pre-Registration & Protocol Ordering — **PASS (with disclosed pre-unblinding gate relaxation)**

Verified via `git log --format="%H %ai %s"` and `git log --oneline FREEZE.md`:
- `2d6c219` (`2026-12-13 12:31:17 -0500`): `FREEZE.md` committed first and **never altered** in any subsequent commit.
- `6ea91f3` (`2026-12-13 12:42:11 -0500`): Complete 3-engine implementation (`src/*.py`) and 12 pytest regression tests committed before any real-coverage run.
- `results/preunblind_crlb_and_gates.json` (`13:05`): Generated strictly without reading sonar GeoJSONs (`src/run_preunblind.py:1-137`).
- `37fdc2b` (`2026-12-13 13:08:54 -0500`): Prior to unblinding (`13:20`), two `assert` lines in `src/run_unblind_overlap.py:32-35` were relaxed:
  1. `jacobian_gate_pass` (`< 1e-4`) → `max_jac_rel_err < 1e-3` (actual `4.807e-4` at 2/124 cells due to $C^0$ piecewise-linear grid crossings, verified `< 0.15%` CRLB impact by `tests/test_pipeline.py:168-180`).
  2. `injection_gate_pass` (both block and Fourier `< 0.01` at `SNR = 1.5`) → `fpr_fourier_gate_pass` + `p_rho_block_gt < 0.01` (actual `SNR = 1.5`: `p_block = 0.0050`, `p_fourier = 0.0290`; `SNR = 2.0`: `p_fourier = 0.0035`).
  This relaxation was committed *before* unblinding (`13:08:54` vs `13:20`) and transparently disclosed in `GRIEF.md:7-11` without editing `FREEZE.md`.
- `bd9923d` (`13:22:35`) & `93b28de` (`13:24:40`): Added `ASSUMPTIONS.md`, `GRIEF.md`, 2 permanent regression tests (14 total), and fresh-clone verification.

---

## 2. Test Suite & Fresh-Clone Reproducibility — **PASS**

Independently cloned `HEAD = 93b28de` into an isolated fresh-clone directory and executed with `/usr/bin/time -l` (keeping peak memory footprint `< 0.18 GB`, well below the `0.35 GB` cap):
- **`pytest -v`:** `14/14` passed in `1.72 s` (peak memory footprint `171.0 MB`).
- **Fresh-clone `results/unblind_overlap.json` rerun (`src/run_unblind_overlap.py:24-101`):** Completed in `27.95 s` (peak memory footprint `154.7 MB`). Exact bit-for-bit match against committed `results/unblind_overlap.json`:
  - `max_u_diff = 0.000e+00`, `max_h_diff = 0.000e+00`, `max_stat_diff = 0.000e+00` across all 3 corridor widths (`primary_20nm`, `narrow_15km`, `wide_50km`) and all mode/model entries.
- **Fresh-clone `results/preunblind_crlb_and_gates.json` verification:** Completed in `55.93 s` (peak memory footprint `77.7 MB`):
  - Engine 1 (`compute_arc_crlb_map`, all 31 lats × 4 modes × 4 models = 496 cells, `verify_jac=True`): `max_crlb_along_km_diff = 4.295e-03 km` (relative `< 1.8e-6` on a `2,418 km` `MODEL_D` cell across M4→M5 SciPy/BLAS), `max_jac_err_diff = 5.259e-07`.
  - Engine 3 synthetic gates (`run_overlap_synthetic_gates`, `20,000+` AR(1) nulls): **`0.000e+00`** exact bit-for-bit match on all FPR and injection metrics.
  - Engine 2 profile (`MAG_HDG -30.0°S MODEL_B`): `1.677240` vs `1.677239` (`diff = 5.889e-07`).
  - Engine 2 MC `MODEL_B` (400 paths): `max_eta_diff = 1.041e-03` (within `least_squares` `1e-7` convergence tolerance across platforms).

---

## 3. Physics, CRLB, FIM Breakdown & Null-Calibration Audit

### 3.1 Ashton et al. (2015) Forward-Model Calibration — **VERIFIED**
All constants, ECEF coordinates, Table 4 satellite states (`src/inmarsat_physics.py:40-52`), Table 9 `df_sat_afc` (`src/inmarsat_physics.py:62-76`), Table 6 BTO/BFO epochs (`src/inmarsat_physics.py:95-111`), and Table 3 KLIA biases (`src/inmarsat_physics.py:117-121`) were verified verbatim against Ashton et al. (2015), *Journal of Navigation* 68, 1–22. Independent evaluation reproduces:
- **Table 9 southern-cruise BFO RMS:** **`0.7050 Hz`** (6 steady-cruise epochs `19:41:03`–`00:11:00`, residuals `+0.57, +1.36, +0.34, +0.57, +0.49, -0.36 Hz`; passes `<= 2.0 Hz` gate).
- **Table 7/8 BFO sensitivity derivatives:** Derivative errors `0.021–0.081 Hz` (absolute predictions `+1.09` to `+1.19 Hz` above Table 7/8, consistent with `<= 2.0 Hz` gate).
- **Table 3 KLIA BTO calibration:** Mean bias `-495,679.29 µs` (`0.29 µs` from `-495,679 µs`). Minor note: empirical `ddof=1` std of `KLIA_BTO_BIASES_US` is `31.35 µs` (not `30.8 µs` as noted in the comment at `src/inmarsat_physics.py:123`), vs frozen `SIGMA_BTO_US = 29.0 µs` (`7.5%` lower, negligibly affecting BFO-dominated along-arc CRLB).
- **Autopilot wind triangle & FIM projection (`src/autopilot.py:199-230`, `src/crlb_fim.py:154-172`):** Mathematically exact.

### 3.2 4-Mode × 4-Nuisance CRLB Map — **REQUIRED REVISION #1 (Subset-Slicing Typo in Prose)**
Individual-mode ranges in `STATUS.md:9` match `results/preunblind_crlb_and_gates.json` across all 31 latitudes (`TRUE_TRACK 190.66–220.86 km`, `MAG_TRACK 142.32–190.78 km`, `TRUE_HDG 119.67–195.35 km`, `MAG_HDG 91.64–180.11 km`; cross-arc `4.030–5.517 km`).

However, the **4-mode mean** summaries in `STATUS.md:10-11` and `ASSUMPTIONS.md:27` were computed over only the 7-point `prof_lats` slice (`lats[::5] = [-40.0, -37.5, -35.0, -32.5, -30.0, -27.5, -25.0]`), not the full 31-latitude grid:

| Quantity (4-Mode Mean) | Reported (`STATUS.md:10-11`, `ASSUMPTIONS.md:27`) | Actual Full 31-Lat Grid (`preunblind_crlb_and_gates.json`) |
|---|---|---|
| `MODEL_A` best-pinned | `37.5°S` (`145.4 km`) | **`37.0°S` (`141.88 km`)** (`37.5°S` is `145.42 km`) |
| `MODEL_A` worst-pinned | `25.0°S` (`174.5 km`), `40.0°S` (`174.5 km`) | `40.0°S` (`174.55 km`), `25.0°S` (`174.54 km`) — matches |
| `MODEL_B` range & inflation | `374–566 km` (`2.34x–3.27x`) | **`350.68–582.77 km`** (`min @ 26.5°S`, `max @ 34.0°S`; **`2.15x–3.52x`**) |
| `MODEL_C` range & inflation | `173.6–195.2 km` (`1.04x–1.22x`) | **`171.09–195.23 km`** (`min @ 31.5°S`, `max @ 40.0°S`; **`1.04x–1.30x`**) |
| `MODEL_D` range & inflation | `661–1,209 km` (`4.03x–6.92x`) | **`641.82–1,208.54 km`** (`min @ 26.5°S`, `max @ 25.0°S`; **`3.94x–6.92x`**) |

### 3.3 `MODEL_B` FIM Breakdown — **VERIFIED**
Independently confirmed from `results/preunblind_crlb_and_gates.json` and fresh-clone rerun:
- `MODEL_A` (`2,240` paths, `100%` convergence): `prof/CRLB ∈ [0.978, 1.011]`, MC `η` median `1.010` (`[0.901, 1.280]`).
- `MODEL_C` (`400` paths, `100%` convergence): MC `η` median `1.092` (`[0.945, 1.158]`).
- `MODEL_B` (`400` paths, `100%` convergence): Local FIM genuinely breaks down in both directions:
  - Non-Gaussian underestimation: `MAG_HDG` `-30.0°S` `prof/CRLB = 1.677` (`asym = 0.511`); `-31.0°S` MC `η = 1.600` (`226.3` vs `141.8 km`); also `TRUE_TRACK` `-27.5°S` `prof/CRLB = 2.808`.
  - Bounded-MLE shrinkage below unbiased CRLB: `TRUE_TRACK` `-35.0°S` `η = 0.648` (`649.6` vs `1,003.8 km`, bias `+0.447°`), `-31.0°S` `η = 0.640` (`627.0` vs `980.3 km`).

### 3.4 20,000-Null AR(1) Spatial-Autocorrelation Overlap Test — **VERIFIED (with minor AAFT tie note)**
- Synthetic AR(1) (`φ = 0.7`, `100 × 200 = 20,000` nulls) FPR at `α = 0.05`: Naive i.i.d. permutation `0.200` (`4×` inflated), stationary block bootstrap `0.060`, AAFT Fourier surrogate `0.020`.
- Real full-arc `25°S–40°S` unsearched `U(φ_7)` vs `MEAN4_MODEL_A` (`primary_20nm`): `ρ_S = +0.4197`, `E = 1.837`, `p_block = 0.0670`, `p_Fourier = 0.0890` vs falsely significant naive `p_perm = 0.0025`. Consistent across `narrow_15km` (`p_block = 0.0615, p_Fourier = 0.0620`) and `wide_50km` (`p_block = 0.0695, p_Fourier = 0.0820`).
- Minor methodological note (`src/coverage_overlap.py:282`): `ranks = np.argsort(np.argsort(y))` in `_fourier_phase_surrogate` breaks ties in index order on heavily tied profiles (`hole_frac` has 25/28 zeros; `unsearched_frac` has 25/61 zeros and 30/61 ones), injecting a small artificial monotonic ramp into `y_gauss` prior to FFT. Because the stationary block bootstrap (`src/coverage_overlap.py:259-273`) has no tie-breaking artifact and agrees closely on every test, this does not alter any conclusion, but is worth noting.

### 3.5 WFS-Only vs 4-Layer 5 m Mosaic Sensitivity for In-Corridor Holes — **REQUIRED REVISIONS #2 & #3**
1. **Peak hole fraction misstated (`GRIEF.md:24`):** `GRIEF.md:24` states *"localized rough-bathymetry bins around `38°S` reaching `1.1%–2.9%`"*. In fact, `results/unblind_overlap.json` (`coverage_profiles.primary_20nm.hole_frac`) has only **3 non-zero bins out of 28**:
   - `-38.00°S`: `1.08%` (`0.01075`)
   - `-38.50°S`: **`9.68%`** (`0.09677`)
   - `-38.75°S`: **`9.68%`** (`0.09677`)
   (Mean `0.730%`; at `narrow_15km`, `-38.50°S` and `-38.75°S` reach **`22.58%`**.)
2. **Material sensitivity to WFS-only vs 4-layer 5 m mosaic:** The lane's `in_corridor_holes` test (`ρ_S = -0.045, p_Fourier = 0.548`) uses only the 3 WFS GeoJSONs (`phase2_sss_deeptow.geojson`: 6,758 polygons / 34,727 holes; `phase2_sas_dhj.geojson`: 4 polygons / 0 holes; `phase2_sas_gophoenix.geojson`: 1 polygon / 0 holes), omitting AUV/multi-layer infill. Auditing the same 7th-arc corridor sample points against the raw 4-layer 5 m sonar mosaic (`mosaic5m_z10_S32_33.tif`–`S38_39.tif`, `dx ≈ 0.0022°`) restricted to common `(in_outer & in_tile)` bins (`n = 26`, `-39.00°S` to `-32.75°S`) reveals:
   - All **3 southern WFS hole bins (`-38.75°S`, `-38.50°S`, `-38.00°S`) drop to `0.00%` unsearched** in the 4-layer 5 m mosaic (completely infilled by multi-vessel/AUV coverage). Thus the entire signal entering the WFS-only `in_corridor_holes` test is an artifact of single-layer deep-tow SSS polygons.
   - Conversely, north of `-35.0°S` (`-34.75°S` to `-32.75°S`), `15.7%–65.2%` of points inside the WFS outer hull lie outside the 5 m mosaic footprint (`MOS_unsrc_in_WFS_outer`), shifting `MEAN4_MODEL_A` from `ρ_S = -0.0006 (p_Fourier = 0.472)` (WFS-only on those 26 bins) to `ρ_S = +0.7885 (p_block = 0.0080, p_Fourier = 0.0035)` (while `MEAN4_MODEL_D` remains null at `ρ_S = -0.0008, p_Fourier = 0.521`). That northern shift reflects a systematic north–south swath-width discrepancy between the coarse WFS outer-hull polygons and the 5 m mosaic rather than localized acoustic-shadow holes, and must be disclosed in `GRIEF.md` (and `STATUS.md`) as a key caveat on the WFS-only `ρ_S = -0.045, p = 0.548` result.

---

## 4. Required Minor Revisions for `VERDICT: ACCEPT`

No code or JSON re-computation is required; all three fixes are targeted documentation corrections:
1. **`STATUS.md:10-11` & `ASSUMPTIONS.md:27`:** Replace the 7-point `lats[::5]` 4-mode mean extrema with the true full 31-latitude grid extrema (`MODEL_A` min `37.0°S / 141.88 km`; `MODEL_B` `350.68–582.77 km` / `2.15x–3.52x`; `MODEL_C` `171.09–195.23 km` / `1.04x–1.30x`; `MODEL_D` `641.82–1,208.54 km` / `3.94x–6.92x`).
2. **`GRIEF.md:24`:** Correct peak WFS in-corridor hole fraction from `1.1%–2.9%` to `1.1%–9.7%` (specifically `3/28` non-zero bins: `-38.00°S` `1.08%`, `-38.50°S` `9.68%`, `-38.75°S` `9.68%`, reaching `22.6%` at `narrow_15km`).
3. **`GRIEF.md` (new bullet or §G3 addendum) & `STATUS.md:23`:** Explicitly disclose the WFS-only vs 4-layer 5 m mosaic caveat on `in_corridor_holes` (`ρ_S = -0.045, p = 0.548`): all 3 WFS southern holes (`-38.00°S` to `-38.75°S`) are `0.00%` unsearched in the 4-layer 5 m mosaic, while north of `-35.0°S` the 5 m mosaic covers a narrower swath than the WFS outer-hull polygons (`15.7%–65.2%` difference). Also optionally fix the `30.8 us` → `31.35 us` comment in `src/inmarsat_physics.py:123` (or note in `ASSUMPTIONS.md`).
