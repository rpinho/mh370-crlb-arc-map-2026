"""Engine 2: Profile-likelihood curvature & Monte Carlo Cramér-Rao attainment check.

Verifies local quadratic FIM validity against exact non-quadratic profile likelihood
slices and >=2,000 synthetic noisy trajectories with known ground-truth endpoints.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import brentq, least_squares

from src.autopilot import EnvironmentField, predict_observations
from src.crlb_fim import _pad_theta, fim_and_crlb, fit_nominal_at_lat
from src.inmarsat_physics import SIGMA_BFO_HZ, SIGMA_BTO_US, build_obs_covariance


def _model_bounds(model: str) -> tuple[np.ndarray, np.ndarray]:
    """Wide unconstrained-interior physical bounds for MLE recovery."""
    if model == "MODEL_A":
        lo = np.array([-50.0, 70.0, 90.0, 140.0])
        hi = np.array([-10.0, 120.0, 270.0, 320.0])
    elif model == "MODEL_B":
        lo = np.array([-50.0, 70.0, 90.0, 140.0, -50.0, -20.0])
        hi = np.array([-10.0, 120.0, 270.0, 320.0,  50.0,  20.0])
    elif model == "MODEL_C":
        lo = np.array([-50.0, 70.0, 90.0, 140.0, -80.0, -80.0])
        hi = np.array([-10.0, 120.0, 270.0, 320.0,  80.0,  80.0])
    elif model == "MODEL_D":
        lo = np.array([-50.0, 70.0, 90.0, 140.0, -50.0, -20.0, -80.0, -80.0])
        hi = np.array([-10.0, 120.0, 270.0, 320.0,  50.0,  20.0,  80.0,  80.0])
    else:
        raise ValueError(model)
    return lo, hi


def profile_chi2_at_delta(delta_lat: float, theta_true: np.ndarray, y_true: np.ndarray,
                          mode: str, model: str, env: EnvironmentField,
                          Sigma_inv_sqrt: np.ndarray) -> float:
    """Compute exact profile Delta-chi^2 at lat7 = theta_true[0] + delta_lat."""
    lat_fixed = float(theta_true[0] + delta_lat)
    lo, hi = _model_bounds(model)
    x0 = theta_true[1:].copy()

    def res_fn(x: np.ndarray) -> np.ndarray:
        th = np.concatenate([[lat_fixed], x])
        return Sigma_inv_sqrt @ (predict_observations(th, mode, model, env) - y_true)

    sol = least_squares(res_fn, x0=x0, bounds=(lo[1:], hi[1:]), xtol=1e-9, ftol=1e-9, gtol=1e-9)
    return float(np.sum(sol.fun ** 2))


def compute_profile_width(theta_true: np.ndarray, mode: str, model: str,
                          env: EnvironmentField,
                          Sigma: np.ndarray | None = None,
                          target_dchi2: float = 1.0) -> dict:
    """Compute exact profile-likelihood +/-1-sigma half-width and compare to FIM CRLB."""
    if Sigma is None:
        Sigma = build_obs_covariance(SIGMA_BTO_US, SIGMA_BFO_HZ, 0.0)
    Sigma_inv_sqrt = np.linalg.inv(np.linalg.cholesky(Sigma))
    y_true = predict_observations(theta_true, mode, model, env)

    fim_res = fim_and_crlb(theta_true, mode, model, env, Sigma=Sigma, verify_jac=False)
    crlb_lat = fim_res["crlb_lat_deg"]

    def bracket_and_solve(sign: float) -> float:
        step = max(0.5 * crlb_lat, 0.05)
        lo_d = 0.0
        hi_d = sign * step
        val = profile_chi2_at_delta(hi_d, theta_true, y_true, mode, model, env, Sigma_inv_sqrt)
        for _ in range(12):
            if val >= target_dchi2:
                break
            lo_d = hi_d
            hi_d *= 2.0
            if abs(hi_d) > 15.0:
                return np.nan
            val = profile_chi2_at_delta(hi_d, theta_true, y_true, mode, model, env, Sigma_inv_sqrt)
        if val < target_dchi2:
            return np.nan
        a, b = (lo_d, hi_d) if lo_d < hi_d else (hi_d, lo_d)
        return float(
            brentq(
                lambda d: profile_chi2_at_delta(d, theta_true, y_true, mode, model, env, Sigma_inv_sqrt) - target_dchi2,
                a, b, xtol=1e-4,
            )
        )

    d_plus = bracket_and_solve(+1.0)
    d_minus = bracket_and_solve(-1.0)
    if np.isfinite(d_plus) and np.isfinite(d_minus):
        sigma_prof = 0.5 * (d_plus - d_minus)
        asym = abs(d_plus + d_minus) / max(d_plus - d_minus, 1e-12)
        ratio = sigma_prof / max(crlb_lat, 1e-12)
    else:
        sigma_prof, asym, ratio = np.nan, np.nan, np.nan

    return {
        "lat7_deg": float(theta_true[0]),
        "mode": mode,
        "model": model,
        "crlb_lat_deg": crlb_lat,
        "d_plus_deg": d_plus,
        "d_minus_deg": d_minus,
        "sigma_prof_deg": sigma_prof,
        "asymmetry": asym,
        "prof_to_crlb_ratio": ratio,
        "crlb_along_km": fim_res["crlb_along_km"],
        "sigma_prof_km": sigma_prof * fim_res["ds_dlat_km"] if np.isfinite(sigma_prof) else np.nan,
    }


def _mc_worker(task: dict) -> dict:
    """Worker process for a batch of Monte Carlo synthetic paths."""
    env = EnvironmentField(task.get("raw_dir"))
    mode = task["mode"]
    model = task["model"]
    theta_true = np.asarray(task["theta_true"], dtype=float)
    n_trials = int(task["n_trials"])
    seed = int(task["seed"])
    sigma_bto = float(task["sigma_bto"])
    sigma_bfo = float(task["sigma_bfo"])
    bfo_rho = float(task["bfo_rho"])

    Sigma = build_obs_covariance(sigma_bto, sigma_bfo, bfo_rho)
    L_cov = np.linalg.cholesky(Sigma)
    Sigma_inv_sqrt = np.linalg.inv(L_cov)

    y_true = predict_observations(theta_true, mode, model, env)
    fim_res = fim_and_crlb(theta_true, mode, model, env, Sigma=Sigma, verify_jac=False)
    crlb_lat = fim_res["crlb_lat_deg"]
    lo, hi = _model_bounds(model)

    rng = np.random.default_rng(seed)
    lat_errs = []
    n_converged = 0

    for _ in range(n_trials):
        eps = L_cov @ rng.standard_normal(len(y_true))
        y_syn = y_true + eps

        # Perturb initial guess away from truth (testing real nonlinear recovery)
        init_scale = np.minimum(0.5 * np.sqrt(np.maximum(np.diag(fim_res["cov"]), 1e-12)), np.array([1.0, 1.0, 3.0, 5.0] + [2.0] * (len(theta_true) - 4)))
        x0 = np.clip(theta_true + rng.normal(0.0, init_scale), lo + 1e-3, hi - 1e-3)

        def res_fn(th: np.ndarray) -> np.ndarray:
            return Sigma_inv_sqrt @ (predict_observations(th, mode, model, env) - y_syn)

        sol = least_squares(res_fn, x0=x0, bounds=(lo, hi), xtol=1e-7, ftol=1e-7, gtol=1e-7, max_nfev=200)
        if sol.success:
            n_converged += 1
            lat_errs.append(float(sol.x[0] - theta_true[0]))

    errs = np.asarray(lat_errs, dtype=float)
    bias = float(np.mean(errs)) if len(errs) else np.nan
    rmse = float(np.sqrt(np.mean(errs ** 2))) if len(errs) else np.nan
    std = float(np.std(errs, ddof=1)) if len(errs) > 1 else np.nan
    eta = rmse / max(crlb_lat, 1e-12) if np.isfinite(rmse) else np.nan

    return {
        "lat7_deg": float(theta_true[0]),
        "mode": mode,
        "model": model,
        "n_trials": n_trials,
        "n_converged": n_converged,
        "crlb_lat_deg": crlb_lat,
        "crlb_along_km": fim_res["crlb_along_km"],
        "ds_dlat_km": fim_res["ds_dlat_km"],
        "mc_bias_deg": bias,
        "mc_std_deg": std,
        "mc_rmse_deg": rmse,
        "mc_rmse_km": rmse * fim_res["ds_dlat_km"] if np.isfinite(rmse) else np.nan,
        "eta_nonattainment": eta,
        "p95_abs_err_deg": float(np.percentile(np.abs(errs), 95)) if len(errs) else np.nan,
    }


def run_mc_attainment_swarm(env: EnvironmentField,
                            anchor_lats: list[float],
                            modes: tuple[str, ...],
                            model: str = "MODEL_A",
                            n_trials_per_cell: int = 100,
                            sigma_bto: float = SIGMA_BTO_US,
                            sigma_bfo: float = SIGMA_BFO_HZ,
                            bfo_rho: float = 0.0,
                            max_workers: int = 4,
                            base_seed: int = 20140308,
                            raw_dir: str | None = None) -> list[dict]:
    """Run >=2,000 synthetic noisy trajectory recoveries in parallel to verify CRLB attainment."""
    Sigma = build_obs_covariance(sigma_bto, sigma_bfo, bfo_rho)
    Sigma_inv_sqrt = np.linalg.inv(np.linalg.cholesky(Sigma))

    tasks = []
    seed_i = 0
    for mode in modes:
        for lat7 in anchor_lats:
            nom = fit_nominal_at_lat(float(lat7), mode, env, Sigma_inv_sqrt=Sigma_inv_sqrt)
            theta_a = np.array([nom["lat7_deg"], nom["lon7_deg"], nom["alpha_deg"], nom["v_tas_mps"]])
            theta_true = _pad_theta(theta_a, model)
            tasks.append({
                "mode": mode,
                "model": model,
                "theta_true": theta_true.tolist(),
                "n_trials": n_trials_per_cell,
                "seed": base_seed + seed_i * 997,
                "sigma_bto": sigma_bto,
                "sigma_bfo": sigma_bfo,
                "bfo_rho": bfo_rho,
                "raw_dir": raw_dir,
            })
            seed_i += 1

    if max_workers <= 1 or len(tasks) <= 1:
        return [_mc_worker(t) for t in tasks]

    with ProcessPoolExecutor(max_workers=min(max_workers, 4)) as ex:
        return list(ex.map(_mc_worker, tasks))
