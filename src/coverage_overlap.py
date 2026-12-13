"""Engine 3: Spatial coverage overlap & autocorrelation-aware enrichment engine.

Provides:
  1. Pure-NumPy bounding-box indexed point-in-polygon with exact interior-hole subtraction
     for AusSeabed Phase-2 MultiPolygon GeoJSONs.
  2. 7th-arc corridor sampling (25°S-40°S, configurable cross-arc half-width).
  3. Three independent null-control ensembles (>=2,000 realizations each):
       - Stationary block-bootstrap null (preserves spatial autocorrelation)
       - Random-phase Fourier surrogate null (preserves exact power spectrum)
       - Naive i.i.d. permutation null (quantifies spatial autocorrelation inflation)
  4. Synthetic injection recovery & AR(1) null false-positive calibration gates.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

from src.inmarsat_physics import (
    CRUISE_ALT_KM,
    WGS84_A_KM,
    WGS84_E2,
    arc_metric_km_per_deg,
    solve_arc_lon,
)

PHASE2_FILES = (
    "phase2_sss_deeptow.geojson",
    "phase2_sas_dhj.geojson",
    "phase2_sas_gophoenix.geojson",
)


def default_sonar_data_dir() -> Path:
    """Locate raw AusSeabed Phase-2 GeoJSON directory (configurable via MH370_SONAR_DIR)."""
    env_dir = os.environ.get("MH370_SONAR_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parent.parent / "data" / "sonar"


def points_in_ring(px: np.ndarray, py: np.ndarray, ring: np.ndarray) -> np.ndarray:
    """Vectorized ray-casting point-in-polygon test for a single closed ring (N_v, 2)."""
    x1 = ring[:-1, 0]
    y1 = ring[:-1, 1]
    x2 = ring[1:, 0]
    y2 = ring[1:, 1]
    py_col = py[:, None]
    px_col = px[:, None]
    cond = (y1 > py_col) != (y2 > py_col)
    dy = np.where(y2 != y1, y2 - y1, 1.0)
    x_int = x1 + (py_col - y1) * (x2 - x1) / dy
    crossings = cond & (px_col < x_int)
    return (np.sum(crossings, axis=1) & 1) == 1


class MultiPolygonCoverageIndex:
    """Bounding-box indexed MultiPolygon collection with exact outer-ring minus holes."""

    def __init__(self, polygons: list[tuple[np.ndarray, list[np.ndarray]]]):
        """Each entry is (outer_ring_xy, [hole_ring_xy, ...])."""
        self.polygons = polygons
        n = len(polygons)
        self.bboxes = np.empty((n, 4), dtype=float)
        self.hole_bboxes: list[np.ndarray] = []
        for i, (outer, holes) in enumerate(polygons):
            self.bboxes[i] = [
                outer[:, 0].min(), outer[:, 0].max(),
                outer[:, 1].min(), outer[:, 1].max(),
            ]
            if holes:
                hb = np.empty((len(holes), 4), dtype=float)
                for j, h in enumerate(holes):
                    hb[j] = [h[:, 0].min(), h[:, 0].max(), h[:, 1].min(), h[:, 1].max()]
                self.hole_bboxes.append(hb)
            else:
                self.hole_bboxes.append(np.empty((0, 4), dtype=float))

    @classmethod
    def from_geojson_files(cls, paths: list[Path | str]) -> "MultiPolygonCoverageIndex":
        polygons: list[tuple[np.ndarray, list[np.ndarray]]] = []
        for p in paths:
            with open(p, "r") as f:
                gj = json.load(f)
            for feat in gj.get("features", []):
                geom = feat.get("geometry")
                if not geom:
                    continue
                gtype = geom["type"]
                coords = geom["coordinates"]
                poly_list = coords if gtype == "MultiPolygon" else [coords]
                for poly in poly_list:
                    outer = np.asarray(poly[0], dtype=float)[:, :2]
                    if len(outer) < 4:
                        continue
                    holes = [
                        np.asarray(ring, dtype=float)[:, :2]
                        for ring in poly[1:]
                        if len(ring) >= 4
                    ]
                    polygons.append((outer, holes))
        return cls(polygons)

    def classify_points(self, lons: np.ndarray, lats: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Classify query points (lon, lat).

        Returns:
          in_outer: bool array — True if point is inside at least one outer polygon ring.
          searched: bool array — True if point is inside at least one polygon AND outside all its holes.
        """
        px = np.asarray(lons, dtype=float)
        py = np.asarray(lats, dtype=float)
        n_pts = len(px)
        in_outer = np.zeros(n_pts, dtype=bool)
        searched = np.zeros(n_pts, dtype=bool)
        if n_pts == 0 or len(self.polygons) == 0:
            return in_outer, searched

        p_xmin, p_xmax = float(px.min()), float(px.max())
        p_ymin, p_ymax = float(py.min()), float(py.max())

        # Global bbox pre-filter
        cand_polys = np.where(
            (self.bboxes[:, 1] >= p_xmin) & (self.bboxes[:, 0] <= p_xmax) &
            (self.bboxes[:, 3] >= p_ymin) & (self.bboxes[:, 2] <= p_ymax)
        )[0]

        for idx in cand_polys:
            xmin, xmax, ymin, ymax = self.bboxes[idx]
            pt_idx = np.where(
                (px >= xmin) & (px <= xmax) & (py >= ymin) & (py <= ymax)
            )[0]
            if len(pt_idx) == 0:
                continue

            outer, holes = self.polygons[idx]
            inside = points_in_ring(px[pt_idx], py[pt_idx], outer)
            hit_idx = pt_idx[inside]
            if len(hit_idx) == 0:
                continue

            in_outer[hit_idx] = True

            # Check holes only for points not already marked searched by another polygon
            rem_mask = ~searched[hit_idx]
            check_idx = hit_idx[rem_mask]
            if len(check_idx) == 0:
                continue

            if not holes:
                searched[check_idx] = True
                continue

            in_any_hole = np.zeros(len(check_idx), dtype=bool)
            hb = self.hole_bboxes[idx]
            cx, cy = px[check_idx], py[check_idx]
            for j, hring in enumerate(holes):
                hxmin, hxmax, hymin, hymax = hb[j]
                sub = np.where(
                    (~in_any_hole) &
                    (cx >= hxmin) & (cx <= hxmax) &
                    (cy >= hymin) & (cy <= hymax)
                )[0]
                if len(sub) == 0:
                    continue
                in_any_hole[sub] |= points_in_ring(cx[sub], cy[sub], hring)

            searched[check_idx[~in_any_hole]] = True

        return in_outer, searched


def sample_arc_corridor(lat_centers: np.ndarray,
                        half_width_km: float = 37.04,
                        n_cross: int = 31,
                        n_sublat: int = 3) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generate (lons, lats, bin_idx) sample points along the 7th arc corridor."""
    dlat_bin = float(abs(lat_centers[1] - lat_centers[0]))
    sub_offsets = np.linspace(-0.5 * dlat_bin, 0.5 * dlat_bin, n_sublat + 2)[1:-1]
    cross_offsets_km = np.linspace(-half_width_km, half_width_km, n_cross)

    all_lons, all_lats, all_bins = [], [], []
    for b_idx, lat_c in enumerate(lat_centers):
        for dl in sub_offsets:
            lat0 = float(lat_c + dl)
            lon0 = solve_arc_lon(lat0)
            _, tang_en = arc_metric_km_per_deg(lat0)
            # Perpendicular unit vector in local (East, North)
            norm_e, norm_n = -tang_en[1], tang_en[0]

            lat_rad = np.deg2rad(lat0)
            sin_lat = np.sin(lat_rad)
            M_km = WGS84_A_KM * (1.0 - WGS84_E2) / (1.0 - WGS84_E2 * sin_lat**2) ** 1.5
            N_km = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat**2)
            deg_n_per_km = np.rad2deg(1.0 / (M_km + CRUISE_ALT_KM))
            deg_e_per_km = np.rad2deg(1.0 / ((N_km + CRUISE_ALT_KM) * np.cos(lat_rad)))

            d_lat = cross_offsets_km * norm_n * deg_n_per_km
            d_lon = cross_offsets_km * norm_e * deg_e_per_km
            all_lats.append(lat0 + d_lat)
            all_lons.append(lon0 + d_lon)
            all_bins.append(np.full(n_cross, b_idx, dtype=int))

    return np.concatenate(all_lons), np.concatenate(all_lats), np.concatenate(all_bins)


def compute_corridor_coverage_profile(cov_index: MultiPolygonCoverageIndex,
                                      lat_centers: np.ndarray,
                                      half_width_km: float = 37.04,
                                      n_cross: int = 31,
                                      n_sublat: int = 3) -> dict:
    """Compute per-latitude-bin unsearched fraction U(lat) and interior hole fraction H(lat)."""
    lons, lats, bins = sample_arc_corridor(lat_centers, half_width_km, n_cross, n_sublat)
    in_outer, searched = cov_index.classify_points(lons, lats)

    n_bins = len(lat_centers)
    unsearched_frac = np.empty(n_bins, dtype=float)
    outer_hull_frac = np.empty(n_bins, dtype=float)
    hole_frac = np.full(n_bins, np.nan, dtype=float)

    for i in range(n_bins):
        m = bins == i
        n_tot = int(np.sum(m))
        n_out = int(np.sum(in_outer[m]))
        n_srch = int(np.sum(searched[m]))
        unsearched_frac[i] = 1.0 - (n_srch / n_tot)
        outer_hull_frac[i] = n_out / n_tot
        if outer_hull_frac[i] >= 0.25 and n_out > 0:
            # Among points inside Phase-2 outer swath, fraction falling in interior holes
            hole_frac[i] = (n_out - n_srch) / n_out

    return {
        "lat_centers": lat_centers.tolist(),
        "half_width_km": half_width_km,
        "n_samples_total": int(len(lons)),
        "unsearched_frac": unsearched_frac.tolist(),
        "outer_hull_frac": outer_hull_frac.tolist(),
        "hole_frac": [None if np.isnan(x) else float(x) for x in hole_frac],
    }


def _enrichment_ratio(crlb: np.ndarray, y: np.ndarray) -> float:
    """Top-quartile CRLB mean of y divided by bottom-3-quartiles mean of y."""
    q75 = np.percentile(crlb, 75.0)
    hi = crlb >= q75
    lo = ~hi
    denom = float(np.mean(y[lo]))
    if denom <= 1e-12:
        return np.nan
    return float(np.mean(y[hi]) / denom)


def _stationary_block_surrogate(y: np.ndarray, block_len: int, rng: np.random.Generator) -> np.ndarray:
    """Generate a circular stationary block-bootstrap surrogate preserving local autocorrelation."""
    n = len(y)
    out = np.empty(n, dtype=float)
    pos = 0
    while pos < n:
        start = int(rng.integers(0, n))
        # Geometric block length with mean block_len
        L = int(rng.geometric(1.0 / max(block_len, 1)))
        for k in range(L):
            if pos >= n:
                break
            out[pos] = y[(start + k) % n]
            pos += 1
    return out


def _fourier_phase_surrogate(y: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Random-phase Fourier surrogate with exact rank-order amplitude adjustment (AAFT)."""
    n = len(y)
    y_sorted = np.sort(y)
    # Gaussianize ranks
    g = np.sort(rng.standard_normal(n))
    ranks = np.argsort(np.argsort(y))
    y_gauss = g[ranks]
    # Phase randomize
    fft_y = np.fft.rfft(y_gauss)
    phases = rng.uniform(0.0, 2.0 * np.pi, size=len(fft_y))
    phases[0] = 0.0
    if n % 2 == 0:
        phases[-1] = 0.0
    surr_g = np.fft.irfft(np.abs(fft_y) * np.exp(1j * phases), n=n)
    # Map back to exact marginal distribution of y
    return y_sorted[np.argsort(np.argsort(surr_g))]


def evaluate_overlap_stats(crlb: np.ndarray, y_cov: np.ndarray,
                           n_null: int = 2000,
                           block_len: int = 6,
                           seed: int = 20261213) -> dict:
    """Evaluate overlap of CRLB profile with coverage-gap metric y_cov under 3 null ensembles."""
    crlb = np.asarray(crlb, dtype=float)
    y_cov = np.asarray(y_cov, dtype=float)
    mask = np.isfinite(crlb) & np.isfinite(y_cov)
    x = crlb[mask]
    y = y_cov[mask]
    n = len(x)
    if n < 8 or np.std(y) < 1e-12 or np.std(x) < 1e-12:
        return {"n_bins": n, "valid": False}

    rho_obs = float(spearmanr(x, y).statistic)
    enrich_obs = _enrichment_ratio(x, y)

    rng = np.random.default_rng(seed)

    # 1. Stationary block-bootstrap null (autocorrelation-preserving)
    block_rhos = np.empty(n_null, dtype=float)
    block_enr = np.empty(n_null, dtype=float)
    for k in range(n_null):
        ys = _stationary_block_surrogate(y, block_len, rng)
        block_rhos[k] = spearmanr(x, ys).statistic if np.std(ys) > 1e-12 else 0.0
        block_enr[k] = _enrichment_ratio(x, ys)

    # 2. Random-phase Fourier surrogate null (power-spectrum preserving)
    four_rhos = np.empty(n_null, dtype=float)
    four_enr = np.empty(n_null, dtype=float)
    for k in range(n_null):
        ys = _fourier_phase_surrogate(y, rng)
        four_rhos[k] = spearmanr(x, ys).statistic
        four_enr[k] = _enrichment_ratio(x, ys)

    # 3. Naive i.i.d. permutation null
    perm_rhos = np.empty(n_null, dtype=float)
    perm_enr = np.empty(n_null, dtype=float)
    for k in range(n_null):
        ys = rng.permutation(y)
        perm_rhos[k] = spearmanr(x, ys).statistic
        perm_enr[k] = _enrichment_ratio(x, ys)

    def p_one_sided_gt(null_arr: np.ndarray, obs: float) -> float:
        valid = null_arr[np.isfinite(null_arr)]
        if len(valid) == 0 or not np.isfinite(obs):
            return np.nan
        return float((1 + np.sum(valid >= obs)) / (len(valid) + 1))

    def p_two_sided(null_arr: np.ndarray, obs: float) -> float:
        valid = null_arr[np.isfinite(null_arr)]
        if len(valid) == 0 or not np.isfinite(obs):
            return np.nan
        return float((1 + np.sum(np.abs(valid) >= abs(obs))) / (len(valid) + 1))

    return {
        "n_bins": n,
        "valid": True,
        "spearman_rho": rho_obs,
        "enrichment_q4_vs_q123": enrich_obs,
        "mean_y_q4": float(np.mean(y[x >= np.percentile(x, 75.0)])),
        "mean_y_q123": float(np.mean(y[x < np.percentile(x, 75.0)])),
        "n_null": n_null,
        "block_len": block_len,
        "p_rho_block_gt": p_one_sided_gt(block_rhos, rho_obs),
        "p_rho_block_2s": p_two_sided(block_rhos, rho_obs),
        "p_enr_block_gt": p_one_sided_gt(block_enr, enrich_obs),
        "p_rho_fourier_gt": p_one_sided_gt(four_rhos, rho_obs),
        "p_rho_fourier_2s": p_two_sided(four_rhos, rho_obs),
        "p_enr_fourier_gt": p_one_sided_gt(four_enr, enrich_obs),
        "p_rho_perm_gt": p_one_sided_gt(perm_rhos, rho_obs),
        "p_rho_perm_2s": p_two_sided(perm_rhos, rho_obs),
        "p_enr_perm_gt": p_one_sided_gt(perm_enr, enrich_obs),
    }


def _gen_ar1(n: int, phi: float, rng: np.random.Generator) -> np.ndarray:
    z = rng.standard_normal(n)
    y = np.empty(n, dtype=float)
    y[0] = z[0]
    s = np.sqrt(max(1.0 - phi * phi, 1e-6))
    for i in range(1, n):
        y[i] = phi * y[i - 1] + s * z[i]
    return y


def run_overlap_synthetic_gates(crlb_profile: np.ndarray,
                                n_null_inner: int = 2000,
                                n_fpr_trials: int = 100,
                                seed: int = 777001) -> dict:
    """Pre-unblinding gate: verify injection recovery (p < 0.01) & AR(1) null FPR calibration."""
    rng = np.random.default_rng(seed)
    x = np.asarray(crlb_profile, dtype=float)
    x_z = (x - np.mean(x)) / max(np.std(x), 1e-12)
    n = len(x)

    # 1. Synthetic injection (SNR = 1.5 added to AR(1) noise with phi=0.7)
    noise = _gen_ar1(n, 0.7, rng)
    y_inj = np.clip(0.35 + 0.18 * (1.5 * x_z + noise) / 2.0, 0.0, 1.0)
    inj_res = evaluate_overlap_stats(x, y_inj, n_null=n_null_inner, block_len=6, seed=seed + 1)

    # 2. Null FPR calibration on n_fpr_trials independent AR(1) (phi=0.7) unaligned coverage series
    # Use 200 inner surrogates per trial for fast calibration check across 100 trials (= 20,000 nulls)
    fp_block = 0
    fp_fourier = 0
    fp_perm = 0
    for t in range(n_fpr_trials):
        y_null = np.clip(0.35 + 0.2 * _gen_ar1(n, 0.7, rng), 0.0, 1.0)
        r = evaluate_overlap_stats(x, y_null, n_null=200, block_len=6, seed=seed + 100 + t)
        if r["p_rho_block_gt"] < 0.05:
            fp_block += 1
        if r["p_rho_fourier_gt"] < 0.05:
            fp_fourier += 1
        if r["p_rho_perm_gt"] < 0.05:
            fp_perm += 1

    return {
        "injection_snr1p5": inj_res,
        "fpr_trials": n_fpr_trials,
        "fpr_ar1_block_at_0p05": fp_block / n_fpr_trials,
        "fpr_ar1_fourier_at_0p05": fp_fourier / n_fpr_trials,
        "fpr_ar1_naive_perm_at_0p05": fp_perm / n_fpr_trials,
    }
