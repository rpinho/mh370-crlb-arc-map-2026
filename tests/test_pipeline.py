"""Permanent pytest regression suite for MH370 7th-arc CRLB & coverage-overlap pipeline."""

from __future__ import annotations

import numpy as np
import pytest

from src.autopilot import (
    AUTOPILOT_MODES,
    PARAM_MODELS,
    EnvironmentField,
    predict_observations,
    propagate_backward,
)
from src.coverage_overlap import (
    MultiPolygonCoverageIndex,
    evaluate_overlap_stats,
    points_in_ring,
)
from src.crlb_fim import _pad_theta, fim_and_crlb, fit_nominal_at_lat, verify_jacobian_richardson
from src.inmarsat_physics import (
    KLIA_BTO_BIASES_US,
    hms_to_sec,
    predict_bfo_hz,
    predict_bto_us,
    solve_arc_lon,
)
from src.profile_mc import compute_profile_width


@pytest.fixture(scope="module")
def env() -> EnvironmentField:
    return EnvironmentField()


def test_ashton_table3_bto_calibration():
    mean_bias = float(np.mean(KLIA_BTO_BIASES_US))
    assert abs(mean_bias - (-495679.0)) < 1.0


def test_ashton_table7_and_8_bfo_derivatives():
    t1707 = hms_to_sec(17, 7, 19)
    gs = 867.0 / 3600.0
    preds_trk = [
        float(predict_bfo_hz(t1707, 5.27, 102.79, gs * np.sin(np.deg2rad(trk)), gs * np.cos(np.deg2rad(trk))))
        for trk in (0.0, 25.0, 50.0)
    ]
    # Derivatives match Ashton Table 7 (132.6, 129.7, 121.1) to < 0.2 Hz
    assert abs((preds_trk[1] - preds_trk[0]) - (129.7 - 132.6)) < 0.2
    assert abs((preds_trk[2] - preds_trk[1]) - (121.1 - 129.7)) < 0.2

    preds_lat = [
        float(predict_bfo_hz(t1707, lat, 102.79, gs * np.sin(np.deg2rad(25.0)), gs * np.cos(np.deg2rad(25.0))))
        for lat in (0.27, 5.27, 10.27)
    ]
    # Derivatives match Ashton Table 8 (125.7, 129.7, 133.4) to < 0.2 Hz
    assert abs((preds_lat[1] - preds_lat[0]) - (129.7 - 125.7)) < 0.2
    assert abs((preds_lat[2] - preds_lat[1]) - (133.4 - 129.7)) < 0.2


def test_ashton_table9_southern_cruise_rms():
    table9 = [
        (hms_to_sec(19, 41,  3),   0.0, 93.7, 186, 800, 108),
        (hms_to_sec(20, 41,  5),  -7.5, 92.9, 182, 829, 143),
        (hms_to_sec(21, 41, 27), -15.0, 92.7, 180, 829, 170),
        (hms_to_sec(22, 41, 22), -22.5, 92.9, 179, 829, 203),
        (hms_to_sec(23, 14,  3), -26.6, 93.0, 179, 829, 222),
        (hms_to_sec( 0, 11,  0, True), -33.7, 93.0, 180, 829, 252),
    ]
    diffs = []
    for t, lat, lon, trk, gs, exp in table9:
        ve = (gs / 3600.0) * np.sin(np.deg2rad(trk))
        vn = (gs / 3600.0) * np.cos(np.deg2rad(trk))
        diffs.append(float(predict_bfo_hz(t, lat, lon, ve, vn)) - exp)
    rms = float(np.sqrt(np.mean(np.square(diffs))))
    assert rms <= 2.0, f"Table 9 BFO RMS {rms:.3f} Hz exceeds 2.0 Hz gate"


def test_seventh_arc_solver_exact():
    for lat in (-40.0, -34.7, -30.0, -25.0):
        lon = solve_arc_lon(lat)
        bto = float(predict_bto_us(hms_to_sec(0, 19, 29, True), lat, lon))
        assert abs(bto - 18400.0) < 1e-4


def test_rk4_step_convergence(env):
    lon = solve_arc_lon(-34.0)
    la1, lo1, _, _ = propagate_backward(-34.0, lon, 182.0, 235.0, "MAG_HDG", env, max_dt_sec=120.0)
    la2, lo2, _, _ = propagate_backward(-34.0, lon, 182.0, 235.0, "MAG_HDG", env, max_dt_sec=30.0)
    assert np.max(np.abs(la1 - la2)) < 1e-4
    assert np.max(np.abs(lo1 - lo2)) < 1e-4


@pytest.mark.parametrize("mode", AUTOPILOT_MODES)
def test_jacobian_richardson_and_nested_crlb_monotonicity(env, mode):
    nom = fit_nominal_at_lat(-34.0, mode, env)
    th_a = np.array([nom["lat7_deg"], nom["lon7_deg"], nom["alpha_deg"], nom["v_tas_mps"]])
    crlbs = {}
    for model in PARAM_MODELS:
        th = _pad_theta(th_a, model)
        _, rel_err = verify_jacobian_richardson(th, mode, model, env)
        assert rel_err < 1e-4, f"{mode}/{model} Jacobian Richardson error {rel_err:.2e} >= 1e-4"
        res = fim_and_crlb(th, mode, model, env, verify_jac=False)
        crlbs[model] = res["crlb_lat_deg"]
        assert np.isfinite(crlbs[model]) and crlbs[model] > 0.0

    # Schur-complement theorem: adding nuisance parameters cannot decrease CRLB
    assert crlbs["MODEL_B"] >= crlbs["MODEL_A"] * (1.0 - 1e-6)
    assert crlbs["MODEL_C"] >= crlbs["MODEL_A"] * (1.0 - 1e-6)
    assert crlbs["MODEL_D"] >= crlbs["MODEL_B"] * (1.0 - 1e-6)
    assert crlbs["MODEL_D"] >= crlbs["MODEL_C"] * (1.0 - 1e-6)


def test_profile_likelihood_matches_fim_locally(env):
    nom = fit_nominal_at_lat(-34.0, "TRUE_TRACK", env)
    th_a = np.array([nom["lat7_deg"], nom["lon7_deg"], nom["alpha_deg"], nom["v_tas_mps"]])
    pw = compute_profile_width(th_a, "TRUE_TRACK", "MODEL_A", env)
    assert 0.85 <= pw["prof_to_crlb_ratio"] <= 1.35


def test_multipolygon_hole_subtraction():
    outer = np.array([[0, 0], [10, 0], [10, 10], [0, 10], [0, 0]], dtype=float)
    hole = np.array([[3, 3], [7, 3], [7, 7], [3, 7], [3, 3]], dtype=float)
    idx = MultiPolygonCoverageIndex([(outer, [hole])])
    pts_x = np.array([1.0, 5.0, 12.0])
    pts_y = np.array([1.0, 5.0, 5.0])
    in_outer, searched = idx.classify_points(pts_x, pts_y)
    assert list(in_outer) == [True, True, False]
    assert list(searched) == [True, False, False]


def test_overlap_engine_recovers_synthetic_injection():
    rng = np.random.default_rng(42)
    x = np.linspace(1.0, 5.0, 61) + 0.5 * np.sin(np.linspace(0, 6, 61))
    y = 0.2 + 0.6 * (x - x.min()) / (x.max() - x.min()) + rng.normal(0, 0.08, size=61)
    res = evaluate_overlap_stats(x, y, n_null=500, block_len=5, seed=99)
    assert res["valid"]
    assert res["spearman_rho"] > 0.7
    assert res["p_rho_fourier_gt"] < 0.01
    assert res["p_rho_block_gt"] < 0.01


def test_fast_env_matches_scipy_regular_grid_interpolator(env):
    """Regression test: fast pure-math bilinear/trilinear lookup matches scipy to < 1e-12."""
    from scipy.interpolate import RegularGridInterpolator
    from scipy.io import netcdf_file
    from src.autopilot import default_raw_data_dir

    base = default_raw_data_dir()
    igrf = np.load(base / "igrf_decl_2014-03-08.npz")
    rgi_d = RegularGridInterpolator((igrf["lat"], igrf["lon"]), igrf["D"], method="linear")
    for lat, lon in [(-34.7, 93.28), (-25.3, 101.5), (-39.8, 85.1)]:
        assert abs(env.declination_deg(lat, lon) - float(rgi_d((lat, lon)))) < 1e-12

    uwnd_path = base / "ncep" / "uwnd.nc"
    if not uwnd_path.exists():
        uwnd_path = base / "uwnd.nc"
    with netcdf_file(str(uwnd_path), "r", mmap=False) as fu:
        t_sec = (np.asarray(fu.variables["time"][:], dtype=float) - 1877460.0) * 3600.0 - 14400.0
        lat_w = np.asarray(fu.variables["lat"][:], dtype=float)[::-1]
        lon_w = np.asarray(fu.variables["lon"][:], dtype=float)
        u_raw = np.asarray(fu.variables["uwnd"][:, 0, ::-1, :], dtype=float)
    rgi_u = RegularGridInterpolator((t_sec, lat_w, lon_w), u_raw, method="linear")
    u_fast, _ = env.wind_mps(15000.0, -33.2, 94.7)
    assert abs(u_fast - float(rgi_u((15000.0, -33.2, 94.7)))) < 1e-12


def test_c0_grid_kink_crlb_stability(env):
    """Regression test: MAG_HDG at -30.5S C0-grid crossing changes CRLB by < 0.5% on step-halving."""
    from src.crlb_fim import _STEP_MAP, compute_jacobian
    from src.inmarsat_physics import build_obs_covariance

    nom = fit_nominal_at_lat(-30.5, "MAG_HDG", env)
    th = np.array([nom["lat7_deg"], nom["lon7_deg"], nom["alpha_deg"], nom["v_tas_mps"]])
    Sinv = np.linalg.inv(build_obs_covariance())
    J1 = compute_jacobian(th, "MAG_HDG", "MODEL_A", env, steps=_STEP_MAP["MODEL_A"])
    J2 = compute_jacobian(th, "MAG_HDG", "MODEL_A", env, steps=0.5 * _STEP_MAP["MODEL_A"])
    c1 = float(np.sqrt(np.linalg.inv(np.einsum("ki,kl,lj->ij", J1, Sinv, J1))[0, 0]))
    c2 = float(np.sqrt(np.linalg.inv(np.einsum("ki,kl,lj->ij", J2, Sinv, J2))[0, 0]))
    assert abs(c1 - c2) / c2 < 5e-3
