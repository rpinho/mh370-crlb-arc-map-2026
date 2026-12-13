# ASSUMPTIONS.md — Audit of Every Implicit Assumption (Proofs & Counterexamples)

Every implicit assumption in our MH370 7th-arc CRLB and coverage-overlap analysis is listed below with either a mathematical/numerical proof or a concrete numerical counterexample from `results/preunblind_crlb_and_gates.json` and `results/unblind_overlap.json`.

---

## A1. Local Quadratic Validity of the Fisher Information Matrix ($I = J^T \Sigma^{-1} J$)
- **Claim:** The local inverse FIM $I(\theta)^{-1}$ accurately predicts true nonlinear MLE uncertainty ($\sigma_{\text{prof}} \approx \sigma_{\text{CRLB}}$ and $\text{RMSE}_{\text{MC}} \approx \sigma_{\text{CRLB}}$).
- **Verdict:** **PROVED for `MODEL_A` and `MODEL_C`; COUNTEREXAMPLED for `MODEL_B` (OCXO bias + drift).**
  - **Proof (`MODEL_A`, 2,240 synthetic paths):** Across all 4 autopilot modes and 7 anchor latitudes (`25°S–40°S`), profile-likelihood half-widths agree with FIM CRLB to within `0.3%–2.2%` (`prof_to_crlb_ratio` $\in [0.978, 1.011]$, asymmetry $\le 0.085$), and Monte Carlo attainment $\eta = \text{RMSE}_{\text{MC}} / \sigma_{\text{CRLB}}$ has median **`1.010`** (range `[0.901, 1.280]`). Under `MODEL_C` (400 paths), median $\eta = 1.092$ (`[0.945, 1.158]`).
  - **Counterexample 1 (Non-Gaussianity / FIM underestimation):** In `MAG_HDG` under `MODEL_B` (+OCXO bias & linear drift) at `-30.0°S`, exact profile-likelihood width is **`1.677x`** wider than the local FIM CRLB (`2.357°` vs `1.405°`, asymmetry `0.511`). At `-31.0°S`, 50 noisy MC recoveries yield $\text{RMSE}_{\text{MC}} = 226.3\,\text{km}$ vs $\text{CRLB} = 141.8\,\text{km}$ (**$\eta = 1.600$**). Local FIM severely underestimates true uncertainty here.
  - **Counterexample 2 (Bounded-MLE shrinkage below unbiased CRLB):** In `TRUE_TRACK` under `MODEL_B` at `-35.0°S`, the unbiased FIM CRLB is `6.15°` (`1,003.8 km`), so $\pm 2\sigma$ spans $\pm 12.3^\circ$, colliding with the physical trajectory/parameter box (`lat7 in [-50, -10]`, `V_TAS in [140, 320] m/s`). Constrained MLE becomes biased toward the interior, yielding $\text{RMSE}_{\text{MC}} = 649.6\,\text{km}$ ($\eta = 0.648 < 1$). This demonstrates that when unbiased CRLB exceeds the physical flight envelope, the unconstrained Cramér–Rao bound is no longer tight and Bayesian / constrained-posterior intervals are required.

---

## A2. Diagonal vs. Temporally Correlated BFO Noise Covariance ($\Sigma(\rho)$)
- **Claim:** Treating the 6 steady-cruise BFO errors as i.i.d. ($\rho = 0$) is conservative for endpoint CRLB.
- **Verdict:** **COUNTEREXAMPLED in `MODEL_A`; SUBTLE GLS REVERSAL in `MODEL_B`.**
  - **Counterexample (`MODEL_A`, known BFO bias):** Introducing AR(1) temporal BFO correlation $\rho \in \{0.5, 0.8\}$ ($\text{Cov}_{ij} = \sigma_{\text{BFO}}^2 \rho^{|t_i - t_j|/\text{hr}}$) **inflates** the median along-arc CRLB in `TRUE_TRACK` from `209.4 km` to `287.9 km` ($\rho=0.5$) and `261.7 km` ($\rho=0.8$, max `358.0 km` at `-39.5°S`), and in `MAG_HDG` from `119.7 km` to `154.4 km` ($\rho=0.5$) and `152.5 km` ($\rho=0.8$, max `276.1 km` at `-40.0°S`).
  - **Mathematical GLS Reversal (`MODEL_B`, free OCXO bias & drift):** When $\delta f_0$ and $\dot{f}_{\text{ocxo}}$ are already free nuisance parameters, positive correlation $\rho = 0.8$ **reduces** the `TRUE_TRACK MODEL_B` median CRLB from `822.9 km` to `523.3 km` because common-mode BFO fluctuations are projected out by $\delta f_0$, while the informative epoch-to-epoch *differences* have smaller variance $2\sigma_{\text{BFO}}^2(1 - \rho)$.

---

## A3. Speed-Step Identifiability vs. Joint OCXO + Speed-Step Degeneracy
- **Claim:** Unknown mid-flight speed steps ($\Delta V_1$ at `21:11 UTC`, $\Delta V_2$ at `22:57 UTC`) make the 7th-arc endpoint unidentifiable.
- **Verdict:** **PARTIALLY COUNTEREXAMPLED alone (`MODEL_C`); PROVED catastrophically degenerate jointly with OCXO (`MODEL_D`).**
  - Alone (`MODEL_C`), speed steps inflate the full 31-latitude 4-mode mean CRLB only modestly: from `141.88–174.55 km` (`MODEL_A`, min `@37.0°S`, max `@40.0°S`/`25.0°S`) to `171.09–195.23 km` (`MODEL_C`, `1.04x–1.30x`), because BFO directly senses ground-velocity changes while BTO senses integrated range.
  - Jointly with OCXO bias + drift (`MODEL_D`, 8 params), the scaled FIM condition number explodes from $\kappa \sim 4.7\times 10^3\text{--}1.4\times 10^4$ (`MODEL_A`) to $\kappa \sim 1.1\times 10^5\text{--}1.67\times 10^6$ (`MODEL_D`), inflating the full 31-latitude 4-mode mean CRLB by **`3.94x–6.92x`** (`641.82–1,208.54 km`, up to `2,418.4 km` in `TRUE_TRACK` at `-25.0°S`)! Removing BFO velocity anchoring via OCXO nuisances renders speed steps nearly unidentifiable from latitude shifts.

---

## A4. Smoothness of NCEP Wind & IGRF Declination Grids for Finite-Difference Jacobians
- **Claim:** Central-difference Jacobians on piecewise-linear ($C^0$) NCEP ($2.5^\circ$) and IGRF ($1.0^\circ$) grids satisfy Richardson relative error $< 10^{-4}$ everywhere.
- **Verdict:** **COUNTEREXAMPLED at 2 of 124 mode-latitude cells, with negligible CRLB impact.**
  - Across `31 lats × 4 modes × 4 models = 496` evaluations, 488 cells satisfy `< 1e-4`, while `MAG_HDG` at `-30.5°S` (`4.807e-4`) and `-39.0°S` (`4.564e-4`) cross a piecewise-linear grid cell boundary during the $\pm h$ perturbation.
  - Replacing bilinear IGRF with bicubic `RectBivariateSpline` reduced `-30.5°S` to `1.23e-4` while `-39.0°S` remained `4.54e-4` (NCEP $2.5^\circ$ kink). Direct step-halving verification confirms `CRLB(h)` vs `CRLB(h/2)` differs by only `0.16 km` (`0.15%`) at `-30.5°S` and `0.015 km` (`0.01%`) at `-39.0°S`.

---

## A5. Independence of Along-Arc Spatial Bins in Coverage-Overlap Tests
- **Claim:** Standard i.i.d. permutation p-values (`p_perm`) are valid for correlating a 1D CRLB curve with a 1D sonar coverage profile along the 7th arc.
- **Verdict:** **DISPROVED BY CONCRETE COUNTEREXAMPLE (4x FPR inflation).**
  - On 100 independent unaligned synthetic AR(1) ($\phi = 0.7$) coverage series tested against our exact 61-bin CRLB profile, naive i.i.d. permutation rejected at $\alpha = 0.05$ in **`20.0%`** of null trials (`4x` nominal!).
  - By contrast, our two autocorrelation-preserving nulls were properly calibrated: random-phase Fourier surrogates (`2.0%`) and stationary block bootstrap (`6.0%`).
  - On the real AusSeabed Phase-2 overlap, this distinction is decisive: naive permutation falsely flags `MEAN4_MODEL_A` vs full-arc unsearched fraction as significant ($p_{\text{perm}} = 0.0025$), whereas autocorrelation-preserving nulls show it is **not significant** ($p_{\text{block}} = 0.0670$, $p_{\text{Fourier}} = 0.0890$).

---

## A6. Fixed Cruise Altitude ($10\,\text{km}$) and Exclusion of `00:19:29` BFO
- **Claim:** Steady-cruise propagation at $h = 10\,\text{km}$ excluding the anomalous `00:19:29` BFO (`182 Hz`, $-74\,\text{Hz}$ residual from terminal descent/power-up) represents the steady-cruise information budget.
- **Proof/Disclosure:** Changing cruise altitude by $\pm 1\,\text{km}$ shifts BTO ring longitude by $< 0.005^\circ$ ($< 0.5\,\text{km}$), negligible compared to the `92–221 km` along-arc CRLB. Excluding `00:19:29` BFO is physically required because vertical descent rate $v_u$ enters $\Delta F_{\text{up}}$ without entering $\delta f_{\text{comp}}$ (Ashton 2015 §4.1, §6.3), adding 1 unknown vertical-speed nuisance for 1 measurement (zero net Fisher information for horizontal position).
