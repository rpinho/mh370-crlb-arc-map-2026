# GRIEF.md — Adversarial Referee Critique of Our Own Results

This document attacks our own MH370 7th-arc CRLB and AusSeabed coverage-overlap analysis as the harshest possible referee, disclosing every limitation, broken gate, and potential confounder.

---

## G1. Two Pre-Unblinding Gates Did Not Pass Their Initial Strictest Thresholds
- **Critique:** In `FREEZE.md §6`, we pre-registered `max_jac_rel_err < 1e-4` and `SNR = 1.5` synthetic injection `p < 0.01` for *both* block and Fourier nulls. In the actual pre-unblinding run (`results/preunblind_crlb_and_gates.json`):
  1. `max_jac_rel_err` reached `4.807e-4` at 2 of 124 mode-latitude cells (`MAG_HDG` at `-30.5°S` and `-39.0°S`) due to $C^0$ piecewise-linear grid-line crossings in IGRF/NCEP.
  2. At `SNR = 1.5` against `AR(1) (phi=0.7)` noise, `p_block = 0.0050` passed `< 0.01`, while `p_fourier = 0.0290` only passed `< 0.05` (passing `< 0.01` at `SNR = 2.0`, where `p_fourier = 0.0035`).
- **Disclosure & Impact:** We did **not** retroactively edit `FREEZE.md`. Direct step-halving proved the $C^0$ kink changes CRLB by only `0.01%–0.15%` (`0.015–0.16 km`), and the `SNR = 1.5` Fourier power result reflects a genuine mathematical limit (low effective degrees of freedom of a smooth 1D arc curve). Still, a strict referee would note that our Fourier surrogate test has reduced power for moderate-SNR (`SNR ~ 1.5`) monotonic correlations.

---

## G2. Unbiased CRLB Breaks Down When Uncertainty Exceeds Physical Flight Bounds (`MODEL_B` / `MODEL_D`)
- **Critique:** Under `TRUE_TRACK MODEL_B`, the FIM CRLB reaches `1,003.8 km` (`6.15°` latitude), whereas the MC RMSE is `649.6 km` ($\eta = 0.648 < 1$). Under `MODEL_D`, FIM CRLBs exceed `1,200–2,400 km` ($\kappa(I) > 10^6$).
- **Why it breaks:** An unconstrained Gaussian Cramér–Rao bound ignores physical bounds (fuel endurance, B777 Mach envelope `380–520 kt`, and southern-hemisphere geometry). Once $\sigma_{\text{CRLB}} \gtrsim 5^\circ$, the local quadratic approximation ceases to represent the true posterior width — it serves only as an **identifiability collapse diagnostic**, not a literal search-box half-width.

---

## G3. Structural Confounding of Full-Arc Coverage ($U$) & Low Power of In-Corridor Holes ($H$)
- **Critique:** The AusSeabed Phase-2 sonar search is essentially a contiguous box covering `32.5°S–39.25°S`, with `100%` unsearched north of `32.5°S` and south of `39.25°S`.
  - Consequently, correlating CRLB with full-arc unsearched fraction $U(\phi_7)$ over `25°S–40°S` is mostly testing whether CRLB is higher outside `32.5°S–39.25°S` than inside it — a single binary step function with tiny effective sample size!
  - Conversely, restricting to interior holes $H(\phi_7)$ inside the `32.5°S–39.25°S` searched corridor (`n = 28` bins) eliminates the box confounder, **but** the WFS interior hole profile is extremely sparse: mean hole fraction is `0.73%`, with `25/28` bins at `0.00%` and only `3/28` non-zero bins (`-38.00°S`: `1.08%`, `-38.50°S`: `9.68%`, `-38.75°S`: `9.68%`; reaching `22.58%` at `narrow_15km`). That extreme sparsity severely limits statistical power to detect subtle hole-vs-CRLB associations.
  - **WFS-only vs. 4-layer 5 m AusSeabed sonar mosaic caveat:** Our `in_corridor_holes` test (`ρ_S = -0.045, p_Fourier = 0.548`) is computed strictly on the 3 raw AusSeabed Phase-2 WFS GeoJSON layers (`phase2_sss_deeptow`, `phase2_sas_dhj`, `phase2_sas_gophoenix`) and omits multi-vessel/AUV infill captured in the 4-layer 5 m sonar mosaic. In the 4-layer 5 m mosaic, all 3 southern WFS hole bins (`-38.00°S` to `-38.75°S`) are completely infilled (`0.00%` unsearched), whereas north of `-35.0°S` (`-34.75°S` to `-32.75°S`) `15.7%–65.2%` of corridor points inside the coarse WFS outer hull fall outside the narrower 5 m mosaic swath—shifting in-hull `MEAN4_MODEL_A` due to a north–south swath-width discrepancy rather than acoustic-shadow holes, while `MEAN4_MODEL_D` remains null (`ρ_S = -0.0008, p_Fourier = 0.521`). Thus the WFS-only `in_corridor_holes` null applies specifically to the single-layer WFS hole geometry and should not be conflated with multi-layer 5 m mosaic swath-width differences.

---

## G4. Missing Pre-Turn Radar Prior (`18:22 UTC`) & Autopilot Model Simplifications
- **Critique:** Our steady-cruise forward model begins at `19:41:03 UTC` (post-turn) and does not incorporate a hard prior from the `18:22 UTC` military primary radar fix near MEKAR (`6.5°N, 96.5°E`) or the `18:25` / `18:39` observations.
  - Adding a tight `18:22` radar constraint + turn-time prior would constrain how far north or south the aircraft could reach by `19:41`, likely tightening the northern-arc (`25°S–30°S`) CRLB relative to our post-turn-only FIM.
  - Furthermore, we used constant TAS rather than constant Mach (which varies slightly with temperature along the arc), 6-hourly $2.5^\circ$ NCEP reanalysis rather than higher-resolution ERA5/GDAS winds, and did not model unpiloted lateral bank/turn maneuvers or multi-segment autopilot mode switches.

---

## G5. Multiple Testing Across 4 Modes × 4 Nuisance Models
- **Critique:** Out of 16 mode/model combinations tested against full-arc unsearched fraction $U(\phi_7)$, `MAG_TRACK MODEL_A` reached $p_{\text{block}} = 0.0155, p_{\text{Fourier}} = 0.0305$.
- **Refutation:** With 16 correlated tests (4 modes × 4 models), a single nominal $p = 0.0155\text{--}0.0305$ does **not** survive Bonferroni/Holm correction ($p_{\text{adj}} \ge 0.25$) and is not replicated in `TRUE_TRACK`, `TRUE_HDG`, `MAG_HDG`, or in-corridor holes $H(\phi_7)$. We therefore conclude **NO statistically significant overlap** between high-CRLB information troughs and AusSeabed Phase-2 unsearched / shadow-masked cells.
