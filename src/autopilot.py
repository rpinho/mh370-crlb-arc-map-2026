"""Backward RK4 autopilot trajectory integrator in NCEP 250 hPa winds & IGRF-2014 declination.

Supports 4 Boeing 777 lateral autopilot modes:
  - TRUE_TRACK: Constant true track, constant TAS
  - MAG_TRACK:  Constant magnetic track (true track = mag track + IGRF declination), constant TAS
  - TRUE_HDG:   Constant true heading, constant TAS, wind drift applied
  - MAG_HDG:    Constant magnetic heading (true hdg = mag hdg + IGRF declination), constant TAS

And 4 nested parameterizations (FREEZE.md §4):
  - MODEL_A (4): [lat7, lon7, alpha_deg, v_tas_mps]
  - MODEL_B (6): [lat7, lon7, alpha_deg, v_tas_mps, df0_hz, dfdot_hz_hr]
  - MODEL_C (6): [lat7, lon7, alpha_deg, v_tas_mps, dv1_mps, dv2_mps]
  - MODEL_D (8): [lat7, lon7, alpha_deg, v_tas_mps, df0_hz, dfdot_hz_hr, dv1_mps, dv2_mps]
"""

from __future__ import annotations

import math
import os
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file

from src.inmarsat_physics import (
    BFO_BIAS_HZ,
    BFO_OBS_EPOCHS,
    BTO_OBS_EPOCHS,
    CRUISE_ALT_KM,
    T_END_SEC,
    WGS84_A_KM,
    WGS84_E2,
    hms_to_sec,
    predict_bfo_hz,
    predict_bto_us,
)

AUTOPILOT_MODES = ("TRUE_TRACK", "MAG_TRACK", "TRUE_HDG", "MAG_HDG")
PARAM_MODELS = ("MODEL_A", "MODEL_B", "MODEL_C", "MODEL_D")

PARAM_NAMES = {
    "MODEL_A": ("lat7_deg", "lon7_deg", "alpha_deg", "v_tas_mps"),
    "MODEL_B": ("lat7_deg", "lon7_deg", "alpha_deg", "v_tas_mps", "df0_hz", "dfdot_hz_hr"),
    "MODEL_C": ("lat7_deg", "lon7_deg", "alpha_deg", "v_tas_mps", "dv1_mps", "dv2_mps"),
    "MODEL_D": ("lat7_deg", "lon7_deg", "alpha_deg", "v_tas_mps", "df0_hz", "dfdot_hz_hr", "dv1_mps", "dv2_mps"),
}

# Reference times for OCXO linear drift and smooth speed steps (seconds since 2014-03-07 16:00 UTC)
T_OCXO_REF_SEC = hms_to_sec(22, 0, 0)
T_STEP1_SEC = hms_to_sec(21, 11, 0)
T_STEP2_SEC = hms_to_sec(22, 57, 0)
SPEED_STEP_WIDTH_SEC = 600.0  # 10-minute smooth logistic transition

# All unique sorted observation timestamps (ascending)
_ALL_OBS_TIMES = sorted(
    set([r[1] for r in BTO_OBS_EPOCHS] + [r[1] for r in BFO_OBS_EPOCHS])
)
_BTO_TIME_IDX = [_ALL_OBS_TIMES.index(r[1]) for r in BTO_OBS_EPOCHS]
_BFO_TIME_IDX = [_ALL_OBS_TIMES.index(r[1]) for r in BFO_OBS_EPOCHS]
OBS_VECTOR_REAL = np.array(
    [r[2] for r in BTO_OBS_EPOCHS] + [r[2] for r in BFO_OBS_EPOCHS],
    dtype=float,
)


def default_raw_data_dir() -> Path:
    """Locate raw NCEP + IGRF data directory (configurable via MH370_RAW_DIR)."""
    env_dir = os.environ.get("MH370_RAW_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parent.parent / "data"


class EnvironmentField:
    """Fast interpolator for NCEP 250 hPa winds (m/s) and IGRF-2014 declination (deg)."""

    def __init__(self, raw_dir: Path | str | None = None):
        base = Path(raw_dir) if raw_dir is not None else default_raw_data_dir()
        igrf_path = base / "igrf_decl_2014-03-08.npz"
        uwnd_path = base / "ncep" / "uwnd.nc"
        if not uwnd_path.exists():
            uwnd_path = base / "uwnd.nc"
        vwnd_path = uwnd_path.parent / "vwnd.nc"

        igrf = np.load(igrf_path)
        lat_d = np.asarray(igrf["lat"], dtype=float)
        lon_d = np.asarray(igrf["lon"], dtype=float)
        D = np.asarray(igrf["D"], dtype=float)
        self._d_lat0 = float(lat_d[0])
        self._d_dlat = float(lat_d[1] - lat_d[0])
        self._d_lon0 = float(lon_d[0])
        self._d_dlon = float(lon_d[1] - lon_d[0])
        self._d_nlat, self._d_nlon = D.shape
        self._D = D.tolist()

        # NCEP time: hours since 1800-01-01. 2014-03-07 12:00 UTC = 1877460.0 -> -4 hr from 16:00 UTC
        with netcdf_file(str(uwnd_path), "r", mmap=False) as fu:
            t_hr = np.asarray(fu.variables["time"][:], dtype=float)
            lat_w = np.asarray(fu.variables["lat"][:], dtype=float)
            lon_w = np.asarray(fu.variables["lon"][:], dtype=float)
            u_raw = np.asarray(fu.variables["uwnd"][:, 0, :, :], dtype=float)
        with netcdf_file(str(vwnd_path), "r", mmap=False) as fv:
            v_raw = np.asarray(fv.variables["vwnd"][:, 0, :, :], dtype=float)

        # Convert NCEP time to seconds since 2014-03-07 16:00:00 UTC
        # 1877460.0 is 2014-03-07 12:00:00 UTC = -14400 s
        t_sec = (t_hr - 1877460.0) * 3600.0 - 14400.0

        # Ensure lat_w is ascending
        if lat_w[0] > lat_w[-1]:
            lat_w = lat_w[::-1]
            u_raw = u_raw[:, ::-1, :]
            v_raw = v_raw[:, ::-1, :]

        self._w_t0 = float(t_sec[0])
        self._w_dt = float(t_sec[1] - t_sec[0])
        self._w_lat0 = float(lat_w[0])
        self._w_dlat = float(lat_w[1] - lat_w[0])
        self._w_lon0 = float(lon_w[0])
        self._w_dlon = float(lon_w[1] - lon_w[0])
        self._w_nt, self._w_nlat, self._w_nlon = u_raw.shape
        self._U = u_raw.tolist()
        self._V = v_raw.tolist()

    def declination_deg(self, lat_deg: float, lon_deg: float) -> float:
        fi = (lat_deg - self._d_lat0) / self._d_dlat
        fj = (lon_deg - self._d_lon0) / self._d_dlon
        i = math.floor(fi)
        j = math.floor(fj)
        if i < 0:
            i = 0
        elif i >= self._d_nlat - 1:
            i = self._d_nlat - 2
        if j < 0:
            j = 0
        elif j >= self._d_nlon - 1:
            j = self._d_nlon - 2
        wi = fi - i
        wj = fj - j
        D = self._D
        Di = D[i]
        Di1 = D[i + 1]
        return (1.0 - wi) * ((1.0 - wj) * Di[j] + wj * Di[j + 1]) + wi * ((1.0 - wj) * Di1[j] + wj * Di1[j + 1])

    def wind_mps(self, t_sec: float, lat_deg: float, lon_deg: float) -> tuple[float, float]:
        ft = (t_sec - self._w_t0) / self._w_dt
        fi = (lat_deg - self._w_lat0) / self._w_dlat
        fj = (lon_deg - self._w_lon0) / self._w_dlon
        it = math.floor(ft)
        i = math.floor(fi)
        j = math.floor(fj)
        if it < 0:
            it = 0
        elif it >= self._w_nt - 1:
            it = self._w_nt - 2
        if i < 0:
            i = 0
        elif i >= self._w_nlat - 1:
            i = self._w_nlat - 2
        if j < 0:
            j = 0
        elif j >= self._w_nlon - 1:
            j = self._w_nlon - 2
        wt = ft - it
        wi = fi - i
        wj = fj - j
        omt, omi, omj = 1.0 - wt, 1.0 - wi, 1.0 - wj

        U0, U1 = self._U[it], self._U[it + 1]
        V0, V1 = self._V[it], self._V[it + 1]
        u0 = omi * (omj * U0[i][j] + wj * U0[i][j + 1]) + wi * (omj * U0[i + 1][j] + wj * U0[i + 1][j + 1])
        u1 = omi * (omj * U1[i][j] + wj * U1[i][j + 1]) + wi * (omj * U1[i + 1][j] + wj * U1[i + 1][j + 1])
        v0 = omi * (omj * V0[i][j] + wj * V0[i][j + 1]) + wi * (omj * V0[i + 1][j] + wj * V0[i + 1][j + 1])
        v1 = omi * (omj * V1[i][j] + wj * V1[i][j + 1]) + wi * (omj * V1[i + 1][j] + wj * V1[i + 1][j + 1])
        return omt * u0 + wt * u1, omt * v0 + wt * v1


def _effective_tas_mps(t_sec: float, v_tas_mps: float, dv1_mps: float, dv2_mps: float) -> float:
    """Smooth piecewise TAS profile with optional speed steps at 21:11 and 22:57 UTC."""
    v = v_tas_mps
    if dv1_mps != 0.0:
        x1 = -(t_sec - T_STEP1_SEC) / SPEED_STEP_WIDTH_SEC
        s1 = 0.0 if x1 > 40.0 else (1.0 if x1 < -40.0 else 1.0 / (1.0 + math.exp(x1)))
        v += dv1_mps * s1
    if dv2_mps != 0.0:
        x2 = -(t_sec - T_STEP2_SEC) / SPEED_STEP_WIDTH_SEC
        s2 = 0.0 if x2 > 40.0 else (1.0 if x2 < -40.0 else 1.0 / (1.0 + math.exp(x2)))
        v += dv2_mps * s2
    return v


_DEG2RAD = math.pi / 180.0
_RAD2DEG = 180.0 / math.pi


def ground_velocity_km_s(t_sec: float, lat_deg: float, lon_deg: float,
                         mode: str, alpha_deg: float, v_tas_mps: float,
                         env: EnvironmentField,
                         dv1_mps: float = 0.0, dv2_mps: float = 0.0) -> tuple[float, float]:
    """Compute local East/North ground velocity (km/s) under the specified autopilot mode."""
    u_mps, v_mps = env.wind_mps(t_sec, lat_deg, lon_deg)
    tas = _effective_tas_mps(t_sec, v_tas_mps, dv1_mps, dv2_mps)

    if mode in ("MAG_TRACK", "MAG_HDG"):
        ang_deg = alpha_deg + env.declination_deg(lat_deg, lon_deg)
    else:
        ang_deg = alpha_deg

    ang = ang_deg * _DEG2RAD
    sa, ca = math.sin(ang), math.cos(ang)

    if mode in ("TRUE_TRACK", "MAG_TRACK"):
        w_perp = u_mps * ca - v_mps * sa
        w_par = u_mps * sa + v_mps * ca
        disc = tas * tas - w_perp * w_perp
        if disc < 1.0:
            disc = 1.0
        gs_mps = w_par + math.sqrt(disc)
        ve_mps = gs_mps * sa
        vn_mps = gs_mps * ca
    elif mode in ("TRUE_HDG", "MAG_HDG"):
        ve_mps = tas * sa + u_mps
        vn_mps = tas * ca + v_mps
    else:
        raise ValueError(f"Unknown autopilot mode: {mode}")

    return ve_mps * 1e-3, vn_mps * 1e-3


def _geodetic_rates_deg_s(lat_deg: float, ve_km_s: float, vn_km_s: float) -> tuple[float, float]:
    """Convert local (ve, vn) km/s to (dlat/dt, dlon/dt) deg/s on WGS-84 at CRUISE_ALT_KM."""
    lat_rad = lat_deg * _DEG2RAD
    sin_lat = math.sin(lat_rad)
    cos_lat = math.cos(lat_rad)
    if cos_lat < 1e-6:
        cos_lat = 1e-6
    denom = math.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
    M_km = WGS84_A_KM * (1.0 - WGS84_E2) / (denom * denom * denom)
    N_km = WGS84_A_KM / denom
    dlat_deg_s = (vn_km_s / (M_km + CRUISE_ALT_KM)) * _RAD2DEG
    dlon_deg_s = (ve_km_s / ((N_km + CRUISE_ALT_KM) * cos_lat)) * _RAD2DEG
    return dlat_deg_s, dlon_deg_s


def propagate_backward(lat7_deg: float, lon7_deg: float, alpha_deg: float, v_tas_mps: float,
                       mode: str, env: EnvironmentField,
                       dv1_mps: float = 0.0, dv2_mps: float = 0.0,
                       max_dt_sec: float = 120.0) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Integrate backward via RK4 from T_END_SEC (00:19:29) to T_START_SEC (19:41:03).

    Returns arrays (lats, lons, ve_kms, vn_kms) evaluated at _ALL_OBS_TIMES (ascending).
    """
    n_t = len(_ALL_OBS_TIMES)
    lats = np.empty(n_t, dtype=float)
    lons = np.empty(n_t, dtype=float)
    ves = np.empty(n_t, dtype=float)
    vns = np.empty(n_t, dtype=float)

    lat, lon = float(lat7_deg), float(lon7_deg)
    t_curr = _ALL_OBS_TIMES[-1]
    ve, vn = ground_velocity_km_s(t_curr, lat, lon, mode, alpha_deg, v_tas_mps, env, dv1_mps, dv2_mps)
    lats[-1], lons[-1], ves[-1], vns[-1] = lat, lon, ve, vn

    def rhs(t: float, la: float, lo: float) -> tuple[float, float]:
        v_e, v_n = ground_velocity_km_s(t, la, lo, mode, alpha_deg, v_tas_mps, env, dv1_mps, dv2_mps)
        return _geodetic_rates_deg_s(la, v_e, v_n)

    for idx in range(n_t - 2, -1, -1):
        t_next = _ALL_OBS_TIMES[idx]
        total_dt = t_next - t_curr  # negative (backward in time)
        n_steps = max(1, int(np.ceil(abs(total_dt) / max_dt_sec)))
        h = total_dt / n_steps
        t = t_curr
        for _ in range(n_steps):
            k1_la, k1_lo = rhs(t, lat, lon)
            k2_la, k2_lo = rhs(t + 0.5 * h, lat + 0.5 * h * k1_la, lon + 0.5 * h * k1_lo)
            k3_la, k3_lo = rhs(t + 0.5 * h, lat + 0.5 * h * k2_la, lon + 0.5 * h * k2_lo)
            k4_la, k4_lo = rhs(t + h, lat + h * k3_la, lon + h * k3_lo)
            lat += (h / 6.0) * (k1_la + 2.0 * k2_la + 2.0 * k3_la + k4_la)
            lon += (h / 6.0) * (k1_lo + 2.0 * k2_lo + 2.0 * k3_lo + k4_lo)
            t += h
        t_curr = t_next
        ve, vn = ground_velocity_km_s(t_curr, lat, lon, mode, alpha_deg, v_tas_mps, env, dv1_mps, dv2_mps)
        lats[idx], lons[idx], ves[idx], vns[idx] = lat, lon, ve, vn

    return lats, lons, ves, vns


def unpack_theta(theta: np.ndarray, model: str) -> dict[str, float]:
    """Unpack parameter vector for MODEL_A/B/C/D into named dictionary."""
    th = np.asarray(theta, dtype=float)
    out = {
        "lat7_deg": float(th[0]),
        "lon7_deg": float(th[1]),
        "alpha_deg": float(th[2]),
        "v_tas_mps": float(th[3]),
        "df0_hz": 0.0,
        "dfdot_hz_hr": 0.0,
        "dv1_mps": 0.0,
        "dv2_mps": 0.0,
    }
    if model == "MODEL_A":
        assert len(th) == 4
    elif model == "MODEL_B":
        assert len(th) == 6
        out["df0_hz"] = float(th[4])
        out["dfdot_hz_hr"] = float(th[5])
    elif model == "MODEL_C":
        assert len(th) == 6
        out["dv1_mps"] = float(th[4])
        out["dv2_mps"] = float(th[5])
    elif model == "MODEL_D":
        assert len(th) == 8
        out["df0_hz"] = float(th[4])
        out["dfdot_hz_hr"] = float(th[5])
        out["dv1_mps"] = float(th[6])
        out["dv2_mps"] = float(th[7])
    else:
        raise ValueError(f"Unknown model: {model}")
    return out


def predict_observations(theta: np.ndarray, mode: str, model: str,
                         env: EnvironmentField) -> np.ndarray:
    """Predict the 12-element observation vector [6 BTO (us), 6 BFO (Hz)] for theta."""
    p = unpack_theta(theta, model)
    lats, lons, ves, vns = propagate_backward(
        p["lat7_deg"], p["lon7_deg"], p["alpha_deg"], p["v_tas_mps"],
        mode=mode, env=env, dv1_mps=p["dv1_mps"], dv2_mps=p["dv2_mps"],
    )
    bto_pred = np.empty(len(BTO_OBS_EPOCHS), dtype=float)
    for i, t_idx in enumerate(_BTO_TIME_IDX):
        t_s = _ALL_OBS_TIMES[t_idx]
        bto_pred[i] = predict_bto_us(t_s, lats[t_idx], lons[t_idx])

    bfo_pred = np.empty(len(BFO_OBS_EPOCHS), dtype=float)
    for i, t_idx in enumerate(_BFO_TIME_IDX):
        t_s = _ALL_OBS_TIMES[t_idx]
        ocxo = p["df0_hz"] + p["dfdot_hz_hr"] * ((t_s - T_OCXO_REF_SEC) / 3600.0)
        bfo_pred[i] = predict_bfo_hz(
            t_s, lats[t_idx], lons[t_idx], ves[t_idx], vns[t_idx],
            bfo_bias_hz=BFO_BIAS_HZ + ocxo,
        )

    return np.concatenate([bto_pred, bfo_pred])
