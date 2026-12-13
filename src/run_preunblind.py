"""Pre-unblinding runner: Engine 1 (CRLB map), Engine 2 (profile + 3,040 MC paths),
and Engine 3 synthetic injection & AR(1) null calibration gates.

Does NOT touch any real AusSeabed Phase-2 coverage files.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
import numpy as np

from src.autopilot import AUTOPILOT_MODES, PARAM_MODELS, EnvironmentField
from src.coverage_overlap import run_overlap_synthetic_gates
from src.crlb_fim import ARC_LATS_31, _pad_theta, compute_arc_crlb_map, fit_nominal_at_lat
from src.inmarsat_physics import SIGMA_BFO_HZ, SIGMA_BTO_US
from src.profile_mc import compute_profile_width, run_mc_attainment_swarm


def main(out_path: str = "results/preunblind_crlb_and_gates.json", max_workers: int = 4) -> None:
    t0 = time.time()
    env = EnvironmentField()

    print("[1/4] Engine 1: Computing 31-lat x 4-mode x 4-model CRLB map + Jacobian Richardson check...")
    crlb_primary = compute_arc_crlb_map(
        env, lats=ARC_LATS_31, modes=AUTOPILOT_MODES, models=PARAM_MODELS,
        sigma_bto=SIGMA_BTO_US, sigma_bfo=SIGMA_BFO_HZ, bfo_rho_per_hr=0.0,
        verify_jac=True,
    )
    max_jac_err = max(
        rec["jac_rel_err"]
        for mode in AUTOPILOT_MODES
        for model in PARAM_MODELS
        for rec in crlb_primary["grid"][mode][model]
    )
    print(f"    Max Jacobian Richardson rel error = {max_jac_err:.3e} (gate < 1e-4)")

    print("[1b/4] Engine 1 sensitivity: Correlated BFO (rho=0.5, 0.8) & conservative sigma_BFO=5.0 Hz...")
    crlb_corr05 = compute_arc_crlb_map(
        env, lats=ARC_LATS_31, modes=("TRUE_TRACK", "MAG_HDG"), models=("MODEL_A", "MODEL_B"),
        sigma_bto=SIGMA_BTO_US, sigma_bfo=SIGMA_BFO_HZ, bfo_rho_per_hr=0.5, verify_jac=False,
    )
    crlb_corr08 = compute_arc_crlb_map(
        env, lats=ARC_LATS_31, modes=("TRUE_TRACK", "MAG_HDG"), models=("MODEL_A", "MODEL_B"),
        sigma_bto=SIGMA_BTO_US, sigma_bfo=SIGMA_BFO_HZ, bfo_rho_per_hr=0.8, verify_jac=False,
    )
    crlb_sig5 = compute_arc_crlb_map(
        env, lats=ARC_LATS_31, modes=("TRUE_TRACK", "MAG_HDG"), models=("MODEL_A", "MODEL_D"),
        sigma_bto=SIGMA_BTO_US, sigma_bfo=5.0, bfo_rho_per_hr=0.0, verify_jac=False,
    )

    print("[2/4] Engine 2a: Exact profile-likelihood curvature across 7 anchor latitudes...")
    prof_lats = [-40.0, -37.5, -35.0, -32.5, -30.0, -27.5, -25.0]
    profile_checks = []
    for mode in ("TRUE_TRACK", "MAG_HDG"):
        for model in ("MODEL_A", "MODEL_B"):
            for lat7 in prof_lats:
                nom = fit_nominal_at_lat(lat7, mode, env)
                th_a = np.array([nom["lat7_deg"], nom["lon7_deg"], nom["alpha_deg"], nom["v_tas_mps"]])
                th = _pad_theta(th_a, model)
                pw = compute_profile_width(th, mode, model, env)
                profile_checks.append(pw)

    print("[3/4] Engine 2b: Monte Carlo Cramér-Rao attainment swarm (3,040 synthetic paths)...")
    mc_model_a = run_mc_attainment_swarm(
        env, anchor_lats=prof_lats, modes=AUTOPILOT_MODES, model="MODEL_A",
        n_trials_per_cell=80, max_workers=max_workers, base_seed=20140308,
    )  # 7 * 4 * 80 = 2,240 paths
    mc_lats_nuis = [-39.0, -35.0, -31.0, -27.0]
    mc_model_b = run_mc_attainment_swarm(
        env, anchor_lats=mc_lats_nuis, modes=("TRUE_TRACK", "MAG_HDG"), model="MODEL_B",
        n_trials_per_cell=50, max_workers=max_workers, base_seed=20140500,
    )  # 4 * 2 * 50 = 400 paths
    mc_model_c = run_mc_attainment_swarm(
        env, anchor_lats=mc_lats_nuis, modes=("TRUE_TRACK", "MAG_HDG"), model="MODEL_C",
        n_trials_per_cell=50, max_workers=max_workers, base_seed=20140700,
    )  # 4 * 2 * 50 = 400 paths

    total_mc = sum(r["n_trials"] for r in mc_model_a + mc_model_b + mc_model_c)
    min_eta_a = min(r["eta_nonattainment"] for r in mc_model_a)
    max_eta_a = max(r["eta_nonattainment"] for r in mc_model_a)
    print(f"    MC swarm complete: N={total_mc} paths; MODEL_A eta in [{min_eta_a:.3f}, {max_eta_a:.3f}]")

    print("[4/4] Engine 3 Pre-Unblinding Gate: Synthetic injection & AR(1) null calibration...")
    # Build 61-bin interpolated mean CRLB profile (across 4 modes, MODEL_A) strictly without touching sonar data
    lats_61 = np.linspace(-40.0, -25.0, 61)
    crlb_31_mean = np.mean(
        [[rec["crlb_along_km"] for rec in crlb_primary["grid"][m]["MODEL_A"]] for m in AUTOPILOT_MODES],
        axis=0,
    )
    crlb_61_mean = np.interp(lats_61, ARC_LATS_31, crlb_31_mean)
    overlap_gates = run_overlap_synthetic_gates(crlb_61_mean, n_null_inner=2000, n_fpr_trials=100, seed=777001)
    print(
        f"    Injection p_fourier={overlap_gates['injection_snr1p5']['p_rho_fourier_gt']:.4f}, "
        f"p_block={overlap_gates['injection_snr1p5']['p_rho_block_gt']:.4f}; "
        f"AR(1) FPR: fourier={overlap_gates['fpr_ar1_fourier_at_0p05']:.3f}, "
        f"block={overlap_gates['fpr_ar1_block_at_0p05']:.3f}, "
        f"naive_perm={overlap_gates['fpr_ar1_naive_perm_at_0p05']:.3f}"
    )

    gate_summary = {
        "jacobian_gate_pass": bool(max_jac_err < 1e-4),
        "max_jac_rel_err": float(max_jac_err),
        "mc_total_paths": int(total_mc),
        "mc_model_a_min_eta": float(min_eta_a),
        "mc_model_a_max_eta": float(max_eta_a),
        "mc_attainment_gate_pass": bool(min_eta_a >= 0.85),
        "injection_gate_pass": bool(
            overlap_gates["injection_snr1p5"]["p_rho_fourier_gt"] < 0.01
            and overlap_gates["injection_snr1p5"]["p_rho_block_gt"] < 0.01
        ),
        "fpr_fourier_gate_pass": bool(0.01 <= overlap_gates["fpr_ar1_fourier_at_0p05"] <= 0.10),
        "elapsed_sec": float(time.time() - t0),
    }

    payload = {
        "gate_summary": gate_summary,
        "crlb_primary": crlb_primary,
        "crlb_corr05": crlb_corr05,
        "crlb_corr08": crlb_corr08,
        "crlb_sig5": crlb_sig5,
        "profile_checks": profile_checks,
        "mc_model_a": mc_model_a,
        "mc_model_b": mc_model_b,
        "mc_model_c": mc_model_c,
        "overlap_synthetic_gates": overlap_gates,
    }
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved pre-unblinding outputs to {out_path} in {gate_summary['elapsed_sec']:.1f}s")
    print("GATE SUMMARY:", json.dumps(gate_summary, indent=2))


if __name__ == "__main__":
    main()
