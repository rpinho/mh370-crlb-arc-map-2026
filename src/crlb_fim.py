"""Engine 1: Jacobian Fisher Information Matrix (FIM) & Cramér-Rao Lower Bound (CRLB)
across 4 autopilot modes and 4 nested nuisance models along the 7th arc (25°S-40°S).
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from src.autopilot import (
    AUTOPILOT_MODES,
    OBS_VECTOR_REAL,
    PARAM_MODELS,
    EnvironmentField,
    predict_observations,
)
from src.inmarsat_physics import (
    CRUISE_ALT_KM,
    SIGMA_BFO_HZ,
    SIGMA_BTO_US,
    WGS84_A_KM,
    WGS84_E2,
    arc_metric_km_per_deg,
    build_obs_covariance,
    solve_arc_lon,
)

# 31 anchor latitudes along the 7th arc: -40.0 to -25.0 at 0.5 deg spacing
ARC_LATS_31 = np.linspace(-40.0, -25.0, 31)

# Default central-difference step sizes by parameter name
_STEP_MAP = {
    "MODEL_A": np.array([1e-3, 1e-3, 1e-2, 1e-2], dtype=float),
    "MODEL_B": np.array([1e-3, 1e-3, 1e-2, 1e-2, 1e-2, 1e-3], dtype=float),
    "MODEL_C": np.array([1e-3, 1e-3, 1e-2, 1e-2, 1e-2, 1e-2], dtype=float),
    "MODEL_D": np.array([1e-3, 1e-3, 1e-2, 1e-2, 1e-2, 1e-3, 1e-2, 1e-2], dtype=float),
}

# Physical Boeing 777-200ER TAS bounds: 380 to 520 knots (195.5 to 267.5 m/s)
V_TAS_MIN_MPS = 380.0 * 0.514444
V_TAS_MAX_MPS = 520.0 * 0.514444


def compute_jacobian(theta: np.ndarray, mode: str, model: str,
                     env: EnvironmentField,
                     steps: np.ndarray | None = None) -> np.ndarray:
    """Central-difference Jacobian J = dh(theta)/dtheta of shape (12, p)."""
    th = np.asarray(theta, dtype=float)
    h_vec = _STEP_MAP[model] if steps is None else np.asarray(steps, dtype=float)
    p = len(th)
    J = np.empty((len(OBS_VECTOR_REAL), p), dtype=float)
    for j in range(p):
        d = np.zeros(p, dtype=float)
        d[j] = h_vec[j]
        yp = predict_observations(th + d, mode, model, env)
        ym = predict_observations(th - d, mode, model, env)
        J[:, j] = (yp - ym) / (2.0 * h_vec[j])
    return J


def verify_jacobian_richardson(theta: np.ndarray, mode: str, model: str,
                               env: EnvironmentField) -> tuple[np.ndarray, float]:
    """Compare central-difference J(h) against Richardson-extrapolated J_R = (4 J(h/2) - J(h))/3."""
    h = _STEP_MAP[model]
    J_h = compute_jacobian(theta, mode, model, env, steps=h)
    J_h2 = compute_jacobian(theta, mode, model, env, steps=0.5 * h)
    J_rich = (4.0 * J_h2 - J_h) / 3.0
    rel_err = float(np.linalg.norm(J_h - J_rich, ord="fro") / max(np.linalg.norm(J_rich, ord="fro"), 1e-12))
    return J_h, rel_err


def fit_nominal_at_lat(lat7_deg: float, mode: str, env: EnvironmentField,
                       Sigma_inv_sqrt: np.ndarray | None = None,
                       y_obs: np.ndarray = OBS_VECTOR_REAL) -> dict:
    """Fix (lat7, lon7) on the 00:19:29 7th arc and find constrained MLE (alpha*, v_tas*)."""
    lon7_deg = solve_arc_lon(lat7_deg)
    if Sigma_inv_sqrt is None:
        Sigma = build_obs_covariance(SIGMA_BTO_US, SIGMA_BFO_HZ, 0.0)
        Sigma_inv_sqrt = np.linalg.inv(np.linalg.cholesky(Sigma))

    # Reasonable initial guess: heading/track ~ 180 deg (or adjusted for mag declination)
    decl_mid = env.declination_deg(0.5 * lat7_deg, lon7_deg) if "MAG" in mode else 0.0
    alpha0 = 185.0 - decl_mid
    v0 = 235.0  # ~457 kt

    def res_fn(x: np.ndarray) -> np.ndarray:
        th = np.array([lat7_deg, lon7_deg, x[0], x[1]], dtype=float)
        y_pred = predict_observations(th, mode, "MODEL_A", env)
        return Sigma_inv_sqrt @ (y_pred - y_obs)

    sol = least_squares(
        res_fn,
        x0=np.array([alpha0, v0]),
        bounds=([120.0, V_TAS_MIN_MPS], [260.0, V_TAS_MAX_MPS]),
        xtol=1e-9, ftol=1e-9, gtol=1e-9,
    )
    chi2 = float(np.sum(sol.fun ** 2))
    return {
        "lat7_deg": float(lat7_deg),
        "lon7_deg": float(lon7_deg),
        "alpha_deg": float(sol.x[0]),
        "v_tas_mps": float(sol.x[1]),
        "chi2": chi2,
        "success": bool(sol.success),
    }


def _pad_theta(theta_a: np.ndarray, model: str) -> np.ndarray:
    """Embed 4-param MODEL_A vector into MODEL_A/B/C/D with zero nuisance nominal values."""
    if model == "MODEL_A":
        return theta_a.copy()
    if model in ("MODEL_B", "MODEL_C"):
        return np.concatenate([theta_a, np.zeros(2, dtype=float)])
    if model == "MODEL_D":
        return np.concatenate([theta_a, np.zeros(4, dtype=float)])
    raise ValueError(model)


def fim_and_crlb(theta: np.ndarray, mode: str, model: str, env: EnvironmentField,
                 Sigma: np.ndarray | None = None,
                 verify_jac: bool = False) -> dict:
    """Compute FIM I = J^T Sigma^-1 J and exact along-arc & cross-arc endpoint CRLBs."""
    if Sigma is None:
        Sigma = build_obs_covariance(SIGMA_BTO_US, SIGMA_BFO_HZ, 0.0)
    Sigma_inv = np.linalg.inv(Sigma)

    if verify_jac:
        J, jac_rel_err = verify_jacobian_richardson(theta, mode, model, env)
    else:
        J = compute_jacobian(theta, mode, model, env)
        jac_rel_err = np.nan

    I_mat = np.einsum("ki,kl,lj->ij", J, Sigma_inv, J)
    I_mat = 0.5 * (I_mat + I_mat.T)

    # Dimensionless condition number on correlation-scaled FIM
    diag = np.sqrt(np.maximum(np.diag(I_mat), 1e-30))
    I_scaled = I_mat / np.outer(diag, diag)
    eigvals = np.linalg.eigvalsh(I_scaled)
    cond_scaled = float(eigvals[-1] / max(eigvals[0], 1e-30))

    # Invert FIM cleanly
    try:
        C = np.linalg.inv(I_mat)
        singular = False
    except np.linalg.LinAlgError:
        C = np.linalg.pinv(I_mat, rcond=1e-12)
        singular = True

    lat7 = float(theta[0])
    crlb_lat_deg = float(np.sqrt(max(C[0, 0], 0.0)))
    crlb_lon_deg = float(np.sqrt(max(C[1, 1], 0.0)))

    # Project 2x2 (lat, lon) covariance into local East-North (km) then onto 7th-arc (tangent, normal)
    lat_rad = np.deg2rad(lat7)
    sin_lat = np.sin(lat_rad)
    M_km = WGS84_A_KM * (1.0 - WGS84_E2) / (1.0 - WGS84_E2 * sin_lat**2) ** 1.5
    N_km = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat**2)
    km_per_deg_n = (M_km + CRUISE_ALT_KM) * np.deg2rad(1.0)
    km_per_deg_e = (N_km + CRUISE_ALT_KM) * np.cos(lat_rad) * np.deg2rad(1.0)

    # Transform [lat, lon] -> [East_km, North_km]
    T_en = np.array([[0.0, km_per_deg_e], [km_per_deg_n, 0.0]], dtype=float)
    C_en = T_en @ C[:2, :2] @ T_en.T

    ds_dlat, tang_en = arc_metric_km_per_deg(lat7)
    norm_en = np.array([-tang_en[1], tang_en[0]], dtype=float)

    crlb_along_km = float(np.sqrt(max(float(tang_en @ C_en @ tang_en), 0.0)))
    crlb_cross_km = float(np.sqrt(max(float(norm_en @ C_en @ norm_en), 0.0)))
    crlb_along_metric_km = crlb_lat_deg * ds_dlat
    i_eff_km2 = float(1.0 / max(crlb_along_km ** 2, 1e-18))

    return {
        "lat7_deg": lat7,
        "lon7_deg": float(theta[1]),
        "mode": mode,
        "model": model,
        "crlb_lat_deg": crlb_lat_deg,
        "crlb_lon_deg": crlb_lon_deg,
        "crlb_along_km": crlb_along_km,
        "crlb_along_metric_km": crlb_along_metric_km,
        "crlb_cross_km": crlb_cross_km,
        "i_eff_km2": i_eff_km2,
        "cond_scaled": cond_scaled,
        "min_eig_scaled": float(eigvals[0]),
        "singular": singular,
        "jac_rel_err": jac_rel_err,
        "ds_dlat_km": ds_dlat,
        "fim": I_mat,
        "cov": C,
    }


def compute_arc_crlb_map(env: EnvironmentField,
                         lats: np.ndarray = ARC_LATS_31,
                         modes: tuple[str, ...] = AUTOPILOT_MODES,
                         models: tuple[str, ...] = PARAM_MODELS,
                         sigma_bto: float = SIGMA_BTO_US,
                         sigma_bfo: float = SIGMA_BFO_HZ,
                         bfo_rho_per_hr: float = 0.0,
                         verify_jac: bool = True) -> dict:
    """Compute complete CRLB map across all anchor latitudes, autopilot modes, and nuisance models."""
    Sigma = build_obs_covariance(sigma_bto, sigma_bfo, bfo_rho_per_hr)
    Sigma_inv_sqrt = np.linalg.inv(np.linalg.cholesky(Sigma))

    results = {
        "lats": [float(x) for x in lats],
        "sigma_bto": sigma_bto,
        "sigma_bfo": sigma_bfo,
        "bfo_rho_per_hr": bfo_rho_per_hr,
        "nominals": {},
        "grid": {},
    }

    for mode in modes:
        results["nominals"][mode] = []
        for model in models:
            results["grid"].setdefault(mode, {})[model] = []

        for lat7 in lats:
            nom = fit_nominal_at_lat(float(lat7), mode, env, Sigma_inv_sqrt=Sigma_inv_sqrt)
            results["nominals"][mode].append(nom)
            theta_a = np.array([nom["lat7_deg"], nom["lon7_deg"], nom["alpha_deg"], nom["v_tas_mps"]])

            for model in models:
                th = _pad_theta(theta_a, model)
                out = fim_and_crlb(th, mode, model, env, Sigma=Sigma, verify_jac=verify_jac)
                # Strip large matrices for lightweight JSON serialization
                rec = {k: v for k, v in out.items() if k not in ("fim", "cov")}
                rec["chi2_nom"] = nom["chi2"]
                rec["alpha_nom"] = nom["alpha_deg"]
                rec["v_tas_nom"] = nom["v_tas_mps"]
                results["grid"][mode][model].append(rec)

    return results
