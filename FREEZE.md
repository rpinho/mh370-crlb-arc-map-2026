# FREEZE.md — Pre-Registered Protocol for MH370 7th-Arc CRLB & Coverage-Overlap Audit (LEADS #51)

**Status:** FROZEN BEFORE UNBLINDING REAL 7TH-ARC COVERAGE OVERLAP  
**Date (UTC):** 2026-12-13  
**Lane:** `mh370_crlb_arc_map` (blind, clean-room under `SWARM_IT_RULES.md`)

---

## 1. Scientific Question
1. Along the MH370 7th Inmarsat BTO arc (`00:19:29 UTC`, latitudes `25°S–40°S`), where is the aircraft endpoint $(\phi_7, \lambda_7)$ **worst pinned** (highest Cramér–Rao Lower Bound / lowest Fisher Information) by the combined Inmarsat BTO + BFO observations across Boeing 777 autopilot path families and nuisance models (OCXO frequency bias/drift, speed steps)?
2. Does the local quadratic Fisher Information Matrix (FIM) accurately reflect true endpoint uncertainty, or do nonlinearities / nuisance degeneracies produce non-attainment ($\text{RMSE}_{\text{MC}} / \text{CRLB} > 1$)?
3. Do the worst-pinned (high-CRLB) segments of the 7th arc significantly overlap unsearched / shadow-masked cells in the raw AusSeabed Phase-2 sonar coverage polygons, both (a) across the full `25°S–40°S` arc and (b) restricted to interior acoustic-shadow/gap holes within the Phase-2 searched corridor?

---

## 2. Raw Data Inputs (Frozen Paths)
- **Inmarsat BTO/BFO & Ephemeris:** Ashton et al. (2015), *Journal of Navigation* 68, 1–22 (Tables 1–9).
- **Winds:** NCEP Reanalysis 250 hPa 6-hourly `uwnd.nc`, `vwnd.nc` (2014-03-07 12Z to 2014-03-08 12Z; bundled in `data/ncep/`).
- **Magnetic Declination:** IGRF-2014 grid `igrf_decl_2014-03-08.npz` (bundled in `data/`).
- **AusSeabed Phase-2 Coverage:** Raw WFS GeoJSONs (`phase2_sss_deeptow.geojson`, `phase2_sas_dhj.geojson`, `phase2_sas_gophoenix.geojson`; Geoscience Australia AusSeabed WFS, configurable via `MH370_SONAR_DIR`).

---

## 3. Forward Observation Model & Noise Covariance (Frozen)
### 3.1 Observations ($N_{\text{obs}} = 12$ post-turn steady-cruise measurements)
- **6 BTO epochs ($\mu\text{s}$):** `19:41:03` (11500), `20:41:05` (11740), `21:41:27` (12780), `22:41:22` (14540), `00:11:00` (18040), `00:19:29` (18400, logon-corrected by $-4600\,\mu\text{s}$).
- **6 steady-cruise BFO epochs (Hz):** `19:41:03` (111), `20:41:05` (141), `21:41:27` (168), `22:41:22` (204), `23:14:03` (217), `00:11:00` (252). (`00:19:29` BFO = 182 Hz is excluded from steady-cruise primary model due to terminal descent/power-up anomaly, as noted in Ashton 2015 §6.3.)

### 3.2 Physics Forward Model
- WGS-84 ellipsoid at cruise altitude $h = 10{,}000\,\text{m}$ (FL330–FL350).
- Satellite ECEF position $\mathbf{r}_s(t)$ and velocity $\mathbf{v}_s(t)$ interpolated via cubic Hermite spline from Ashton Table 4 (exact positions & velocities).
- **BTO equation (Ashton Eq. 1):**
  $$\text{BTO}(t) = \frac{2}{c}\left(\|\mathbf{r}_s(t) - \mathbf{r}_a(t)\| + \|\mathbf{r}_s(t) - \mathbf{r}_{\text{GES}}\|\right) + b_{\text{BTO}}, \quad b_{\text{BTO}} = -495{,}679\,\mu\text{s}.$$
- **BFO equation (Ashton Eq. 2):**
  $$\text{BFO}(t) = \Delta F_{\text{up}}(t) + \Delta F_{\text{down}}(t) + \delta f_{\text{comp}}(t) + \delta f_{\text{sat+AFC}}(t) + \delta f_{\text{bias}},$$
  with $f_{\text{up}} = 1646.6525\,\text{MHz}$, $f_{\text{down}} = 3615.1525\,\text{MHz}$, $\delta f_{\text{bias}} = 150.0\,\text{Hz}$, nominal equatorial satellite at $(0^\circ\text{N}, 64.5^\circ\text{E}, R_{\text{geo}} = 42{,}164\,\text{km})$ for $\delta f_{\text{comp}}$, and $\delta f_{\text{sat+AFC}}(t)$ interpolated from Ashton Table 9.
- **Validation Gate (Pre-Unblinding):** Forward model must reproduce Ashton Table 7, Table 8, and Table 9 BFO values to within $\le 2.0\,\text{Hz}$ RMS (matching the integer-rounded table entries) and BTO KLIA calibration (Table 3) to within $\le 1\,\mu\text{s}$ mean bias.

### 3.3 Noise Covariance $\Sigma$
- **Primary diagonal $\Sigma_0$:**
  - $\sigma_{\text{BTO}} = 29.0\,\mu\text{s}$ (empirical standard deviation of the 17 KLIA BTO calibration residuals in Ashton Table 3).
  - $\sigma_{\text{BFO}} = 3.5\,\text{Hz}$ (corresponding to the $\pm 7\,\text{Hz}$ $2\sigma$ validation envelope in Ashton §5.4).
- **Sensitivity covariances:**
  - $\Sigma_{\text{cons}}$: $\sigma_{\text{BFO}} = 5.0\,\text{Hz}$.
  - $\Sigma_{\text{corr}}(\rho)$: temporally correlated BFO errors $\text{Cov}(e_{\text{BFO},i}, e_{\text{BFO},j}) = \sigma_{\text{BFO}}^2 \rho^{|t_i - t_j| / 1\text{ hr}}$ with $\rho \in \{0.0, 0.5, 0.8\}$ (modelling unmodeled OCXO/satellite thermal correlation).

---

## 4. Path Families & Nuisance Hierarchy (Frozen)
Trajectories are integrated **backward** from $t_7 = \text{00:19:29 UTC}$ to $t_0 = \text{19:41:03 UTC}$ (RK4, $\Delta t = 120\,\text{s}$) in NCEP 250 hPa winds $(u(\phi,\lambda,t), v(\phi,\lambda,t))$ and IGRF-2014 declination $D(\phi,\lambda)$ under **4 Boeing 777 autopilot modes**:
1. `TRUE_TRACK`: Constant true track $\chi_T$, constant true airspeed $V_{\text{TAS}}$.
2. `MAG_TRACK`: Constant magnetic track $\chi_M$ ($\chi_T = \chi_M + D(\phi,\lambda)$), constant $V_{\text{TAS}}$.
3. `TRUE_HDG`: Constant true heading $\psi_T$, constant $V_{\text{TAS}}$, wind drift applied.
4. `MAG_HDG`: Constant magnetic heading $\psi_M$ ($\psi_T = \psi_M + D(\phi,\lambda)$), constant $V_{\text{TAS}}$, wind drift applied.

**Parameter vector hierarchy** (with 7th-arc endpoint $(\phi_7, \lambda_7)$ directly in $\theta$):
- **Model A (Base, 4 params):** $\theta_A = (\phi_7, \lambda_7, \alpha, V_{\text{TAS}})$.
- **Model B (+OCXO bias & drift, 6 params):** $\theta_B = (\phi_7, \lambda_7, \alpha, V_{\text{TAS}}, \delta f_0, \dot{f}_{\text{ocxo}})$.
- **Model C (+Speed-step nuisances, 6 params):** $\theta_C = (\phi_7, \lambda_7, \alpha, V_{\text{TAS}}, \Delta V_1, \Delta V_2)$ with smooth logistic speed transitions (width 10 min) at `21:11 UTC` and `22:57 UTC`.
- **Model D (Full nuisance, 8 params):** $\theta_D = (\phi_7, \lambda_7, \alpha, V_{\text{TAS}}, \delta f_0, \dot{f}_{\text{ocxo}}, \Delta V_1, \Delta V_2)$.

**Arc grid:** 31 anchor latitudes $\phi_7 \in [-40.0^\circ, -25.0^\circ]$ at $0.5^\circ$ spacing (with $\lambda_7(\phi_7)$ on the exact `00:19:29` BTO ring, and nominal $(\alpha^*, V_{\text{TAS}}^*)$ found by BTO+BFO nonlinear least squares constrained to $V_{\text{TAS}} \in [380, 520]\,\text{kt}$).

---

## 5. Three Independent Uncertainty & Overlap Engines (Frozen)
1. **Engine 1 (Jacobian FIM / CRLB):**
   - Compute $J = \partial h(\theta)/\partial \theta$ via central differences (verified against Richardson-extrapolated step-halving to $< 10^{-4}$ relative error).
   - Fisher Information Matrix $I(\theta) = J^T \Sigma^{-1} J$.
   - Along-arc endpoint CRLB: $\sigma_{\text{CRLB}}(\phi_7) = \sqrt{[(I(\theta))^{-1}]_{0,0}}$ (in degrees latitude) and $\sigma_{\text{CRLB},s}(\phi_7) = \sigma_{\text{CRLB}}(\phi_7) \cdot (ds/d\phi_7)$ (in km along the 7th arc), plus cross-arc CRLB $\sigma_{\text{CRLB},r}$ (km perpendicular to the 7th arc), effective Fisher Information $I_{\text{eff}}(\phi_7) = 1 / \sigma_{\text{CRLB}}(\phi_7)^2$, and nuisance inflation ratio $\text{CRLB}_D / \text{CRLB}_A$.
2. **Engine 2 (Profile-Likelihood Curvature & Monte Carlo Attainment):**
   - Profile $\Delta\chi^2_{\text{prof}}(\phi_7 + \delta\phi)$ on noiseless synthetic observations at each anchor $\phi_7$; extract $\sigma_{\text{prof}} = \tfrac{1}{2}(\delta\phi_+ - \delta\phi_-)$ at $\Delta\chi^2 = 1$ and compare $\sigma_{\text{prof}} / \sigma_{\text{CRLB}}$.
   - **Monte Carlo Swarm ($\ge 2{,}000$ synthetic paths):** Across anchor latitudes spanning `25°S–40°S` and all 4 modes, draw $y^{(m)} = h(\theta_{\text{true}}) + \epsilon^{(m)}$, $\epsilon^{(m)} \sim \mathcal{N}(0, \Sigma)$, solve nonlinear MLE $\hat{\theta}^{(m)}$ independently, verify $\text{RMSE}(\hat{\phi}_7) \ge (1 - 3/\sqrt{2 N_{\text{bin}}}) \sigma_{\text{CRLB}}$, and measure exact non-attainment factor $\eta = \text{RMSE}_{\text{MC}} / \sigma_{\text{CRLB}}$.
3. **Engine 3 (Spatial Coverage Overlap & Enrichment):**
   - Sample the 7th-arc corridor at $0.25^\circ$ latitude resolution (`25°S–40°S`, 61 bins) $\times$ cross-arc offsets within $\pm 37.04\,\text{km}$ ($\pm 20\,\text{NM}$; sensitivity checks at $\pm 15\,\text{km}$ and $\pm 50\,\text{km}$).
   - Classify each sample point against the union of Phase-2 polygons (`phase2_sss_deeptow`, `phase2_sas_dhj`, `phase2_sas_gophoenix`) with exact outer-ring minus interior-hole point-in-polygon testing:
     - $U(\phi_7)$: total unsearched fraction in the $\pm 20\,\text{NM}$ corridor.
     - $H(\phi_7)$: interior hole / shadow-mask fraction restricted to points inside the Phase-2 outer hull (and restricted to latitudes with Phase-2 outer-hull coverage $> 25\%$).
   - **Test statistics:** Spearman $\rho_S(\text{CRLB}, U)$, Spearman $\rho_S(\text{CRLB}, H)$, and top-quartile CRLB enrichment ratio $E = \bar{X}_{Q4} / \bar{X}_{Q1\text{--}3}$.
   - **Null controls ($\ge 2{,}000$ realizations each):**
     1. Autocorrelation-preserving stationary block-bootstrap / circular-shift null ($N = 2{,}000$).
     2. Random-phase Fourier surrogate null preserving exact power spectrum ($N = 2{,}000$).
     3. Naive i.i.d. permutation null ($N = 2{,}000$, reported solely to quantify spatial-autocorrelation inflation).

---

## 6. Pre-Unblinding Pass Gates (Must ALL Pass Before Scoring Real Coverage)
1. **Physics Gate:** BFO model matches Ashton Table 7, 8, 9 to $\le 2.0\,\text{Hz}$ RMS; BTO model matches Table 3 KLIA bias to $\le 1\,\mu\text{s}$.
2. **Jacobian Gate:** Central-difference vs step-halved Richardson Jacobian agrees to $< 10^{-4}$ relative Frobenius error at all anchor latitudes.
3. **MC Attainment Gate ($\ge 2{,}000$ synthetic paths):** Empirical RMSE obeys Cramér–Rao bound ($\eta \ge 0.90$ accounting for finite-sample variance) with zero unphysical $\eta \ll 1$ bugs.
4. **Engine 3 Injection & Null Calibration Gate ($\ge 2{,}000$ nulls):**
   - Planted synthetic high-CRLB gap injection ($\text{SNR} = 1.5$) recovered at $p < 0.01$.
   - Unaligned synthetic AR(1) null coverage produces calibrated false-positive rate in $[0.02, 0.09]$ at $\alpha = 0.05$.
5. **Git Commit Gate:** `FREEZE.md`, forward model, all 3 engines, and unit tests committed before executing `unblind_overlap.py` on real AusSeabed Phase-2 coverage.
