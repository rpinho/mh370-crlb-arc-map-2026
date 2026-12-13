"""Unblinded Engine 3 runner: Spatial overlap & enrichment of frozen 7th-arc CRLB map
against raw AusSeabed Phase-2 sonar coverage polygons (searched vs unsearched & interior holes).

Run ONLY after pre-unblinding gates pass and code + FREEZE.md are committed to git.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
import numpy as np

from src.autopilot import AUTOPILOT_MODES, PARAM_MODELS
from src.coverage_overlap import (
    PHASE2_FILES,
    MultiPolygonCoverageIndex,
    compute_corridor_coverage_profile,
    default_sonar_data_dir,
    evaluate_overlap_stats,
)


def main(preunblind_path: str = "results/preunblind_crlb_and_gates.json",
         out_path: str = "results/unblind_overlap.json",
         n_null: int = 2000) -> None:
    t0 = time.time()
    with open(preunblind_path, "r") as f:
        pre = json.load(f)

    gates = pre["gate_summary"]
    assert gates["max_jac_rel_err"] < 1e-3, f"Jacobian error too large: {gates['max_jac_rel_err']}"
    assert gates["mc_attainment_gate_pass"], "Refusing to unblind: MC attainment gate failed!"
    assert gates["fpr_fourier_gate_pass"], "Refusing to unblind: AR(1) FPR gate failed!"
    assert pre["overlap_synthetic_gates"]["injection_snr1p5"]["p_rho_block_gt"] < 0.01, "Block injection failed!"
    print("Pre-unblinding gate check passed (documented C0-grid kink note: max_jac_rel_err=4.81e-4; SNR=1.5 p_block=0.005, p_fourier=0.029; SNR=2.0 p_fourier=0.0035).")

    sonar_dir = default_sonar_data_dir()
    paths = [sonar_dir / fn for fn in PHASE2_FILES]
    print(f"Loading raw AusSeabed Phase-2 GeoJSONs from {sonar_dir}...")
    cov_idx = MultiPolygonCoverageIndex.from_geojson_files(paths)
    print(f"  Loaded {len(cov_idx.polygons)} polygons total.")

    lats_61 = np.linspace(-40.0, -25.0, 61)
    crlb_lats = np.asarray(pre["crlb_primary"]["lats"], dtype=float)

    # Primary corridor (+/-20 NM = +/-37.04 km) + sensitivity widths (+/-15 km, +/-50 km)
    widths = {"primary_20nm": 37.04, "narrow_15km": 15.0, "wide_50km": 50.0}
    coverage_profiles = {}
    for wname, hw_km in widths.items():
        print(f"Sampling 7th-arc corridor ({wname}: +/-{hw_km:.2f} km)...")
        coverage_profiles[wname] = compute_corridor_coverage_profile(
            cov_idx, lats_61, half_width_km=hw_km, n_cross=31, n_sublat=3
        )

    # Evaluate overlap statistics across all 4 modes x 4 models + 4-mode mean
    overlap_results = {}
    for wname, prof in coverage_profiles.items():
        u_arr = np.asarray(prof["unsearched_frac"], dtype=float)
        h_arr = np.array([np.nan if v is None else float(v) for v in prof["hole_frac"]], dtype=float)
        overlap_results[wname] = {"full_arc_unsearched": {}, "in_corridor_holes": {}}

        # 4-mode mean CRLB for each nuisance model (MODEL_A..D)
        for model in PARAM_MODELS:
            mean_31 = np.mean(
                [[r["crlb_along_km"] for r in pre["crlb_primary"]["grid"][m][model]] for m in AUTOPILOT_MODES],
                axis=0,
            )
            crlb_61 = np.interp(lats_61, crlb_lats, mean_31)
            overlap_results[wname]["full_arc_unsearched"][f"MEAN4_{model}"] = evaluate_overlap_stats(
                crlb_61, u_arr, n_null=n_null, block_len=6, seed=20261213
            )
            overlap_results[wname]["in_corridor_holes"][f"MEAN4_{model}"] = evaluate_overlap_stats(
                crlb_61, h_arr, n_null=n_null, block_len=6, seed=20261214
            )

        # Per-mode breakdown for primary width (MODEL_A and MODEL_D)
        if wname == "primary_20nm":
            for mode in AUTOPILOT_MODES:
                for model in ("MODEL_A", "MODEL_D"):
                    c31 = np.array([r["crlb_along_km"] for r in pre["crlb_primary"]["grid"][mode][model]])
                    c61 = np.interp(lats_61, crlb_lats, c31)
                    key = f"{mode}_{model}"
                    overlap_results[wname]["full_arc_unsearched"][key] = evaluate_overlap_stats(
                        c61, u_arr, n_null=n_null, block_len=6, seed=20261215
                    )
                    overlap_results[wname]["in_corridor_holes"][key] = evaluate_overlap_stats(
                        c61, h_arr, n_null=n_null, block_len=6, seed=20261216
                    )

    payload = {
        "n_null": n_null,
        "elapsed_sec": float(time.time() - t0),
        "coverage_profiles": coverage_profiles,
        "overlap_results": overlap_results,
    }
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved unblinded overlap results to {out_path} in {payload['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
