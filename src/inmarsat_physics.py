"""Inmarsat 3F1 BTO & BFO physics forward model calibrated to Ashton et al. (2015).

All constants, ephemeris entries, and calibration tables are taken verbatim from
Ashton, Bruce, Colledge & Dickinson (2015), Journal of Navigation 68, 1-22.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicHermiteSpline, interp1d
from scipy.optimize import brentq

# Physical & WGS-84 constants
C_LIGHT_KM_S = 299792.458
WGS84_A_KM = 6378.137
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)

# Inmarsat 3F1 Classic Aero parameters (Ashton 2015)
F_UP_HZ = 1646.6525e6      # L-band uplink frequency (Hz)
F_DOWN_HZ = 3615.1525e6    # C-band downlink frequency (Hz)
BTO_BIAS_US = -495679.0    # Fixed KLIA calibration bias (Table 3)
BFO_BIAS_HZ = 150.0        # Fixed oscillator bias (Table 5)
NOMINAL_SAT_LON_DEG = 64.5
NOMINAL_SAT_RADIUS_KM = 42164.0
CRUISE_ALT_KM = 10.0       # 10,000 m nominal cruise altitude (Ashton §3.2)

# Perth Ground Earth Station ECEF (km), Ashton Table 2
GES_PERTH_ECEF_KM = np.array([-2368.8, 4881.1, -3342.0], dtype=float)
AES_KLIA_ECEF_KM = np.array([-1293.0, 6238.3, 303.5], dtype=float)

# Reference epoch: 2014-03-07 16:00:00 UTC = 0.0 s
def hms_to_sec(h: int, m: int, s: float, next_day: bool = False) -> float:
    """Seconds since 2014-03-07 16:00:00 UTC."""
    total_h = h + (24 if next_day else 0)
    return (total_h - 16) * 3600.0 + m * 60.0 + s


# Ashton Table 4: Inmarsat 3F1 Satellite ECEF position (km) and velocity (km/s)
_SAT_TABLE4 = [
    (hms_to_sec(16, 30, 0), 18122.9, 38080.0,  828.5, 0.00216, -0.00107,  0.06390),
    (hms_to_sec(16, 45, 0), 18124.8, 38079.0,  884.2, 0.00212, -0.00114,  0.05980),
    (hms_to_sec(16, 55, 0), 18126.1, 38078.3,  919.2, 0.00209, -0.00118,  0.05693),
    (hms_to_sec(17,  5, 0), 18127.3, 38077.6,  952.5, 0.00206, -0.00120,  0.05395),
    (hms_to_sec(18, 25, 0), 18136.7, 38071.8, 1148.5, 0.00188, -0.00117,  0.02690),
    (hms_to_sec(19, 40, 0), 18145.1, 38067.0, 1206.3, 0.00189, -0.00092, -0.00148),
    (hms_to_sec(20, 40, 0), 18152.1, 38064.0, 1159.7, 0.00200, -0.00077, -0.02422),
    (hms_to_sec(21, 40, 0), 18159.5, 38061.3, 1033.8, 0.00212, -0.00076, -0.04531),
    (hms_to_sec(22, 40, 0), 18167.2, 38058.3,  837.2, 0.00211, -0.00096, -0.06331),
    (hms_to_sec( 0, 10, 0, True), 18177.5, 38051.7, 440.0, 0.00160, -0.00151, -0.08188),
    (hms_to_sec( 0, 20, 0, True), 18178.4, 38050.8, 390.5, 0.00150, -0.00158, -0.08321),
]
_SAT_T = np.array([row[0] for row in _SAT_TABLE4], dtype=float)
_SAT_POS = np.array([row[1:4] for row in _SAT_TABLE4], dtype=float)
_SAT_VEL = np.array([row[4:7] for row in _SAT_TABLE4], dtype=float)

# Exact Hermite spline matching both position and velocity in Table 4
_SAT_SPLINE = CubicHermiteSpline(_SAT_T, _SAT_POS, _SAT_VEL, axis=0)
_SAT_VEL_SPLINE = _SAT_SPLINE.derivative()

# Ashton Table 9: Combined satellite thermal + Perth GES AFC offset (Hz)
_DF_SAT_AFC_TABLE = [
    (hms_to_sec(16, 30,  0),  29.0),
    (hms_to_sec(16, 42, 31),  27.0),
    (hms_to_sec(16, 55, 53),  26.0),
    (hms_to_sec(17,  7, 19),  24.2),  # Table 7/8 gives 24.2 Hz
    (hms_to_sec(18, 25, 27),  11.0),
    (hms_to_sec(18, 39, 58),   8.0),
    (hms_to_sec(19, 41,  3),  -1.0),
    (hms_to_sec(20, 41,  5),  -1.0),  # Eclipse kink
    (hms_to_sec(21, 41, 27), -18.0),
    (hms_to_sec(22, 41, 22), -29.0),
    (hms_to_sec(23, 14,  3), -33.0),
    (hms_to_sec( 0, 11,  0, True), -38.0),
    (hms_to_sec( 0, 19, 29, True), -38.0),
]
_DF_SAT_AFC_INTERP = interp1d(
    [r[0] for r in _DF_SAT_AFC_TABLE],
    [r[1] for r in _DF_SAT_AFC_TABLE],
    kind="linear",
    fill_value="extrapolate",
)

# Nominal equatorial satellite ECEF (km) used by aircraft AES Doppler compensation
_NOM_LON_RAD = np.deg2rad(NOMINAL_SAT_LON_DEG)
NOMINAL_SAT_ECEF_KM = np.array(
    [NOMINAL_SAT_RADIUS_KM * np.cos(_NOM_LON_RAD),
     NOMINAL_SAT_RADIUS_KM * np.sin(_NOM_LON_RAD),
     0.0],
    dtype=float,
)

# Ashton Table 6: Post-turn southern cruise measurements (19:41 to 00:19 UTC)
# Primary steady-cruise dataset: 6 BTOs + 6 BFOs = 12 observations
BTO_OBS_EPOCHS = [
    ("19:41:03", hms_to_sec(19, 41,  3), 11500.0),
    ("20:41:05", hms_to_sec(20, 41,  5), 11740.0),
    ("21:41:27", hms_to_sec(21, 41, 27), 12780.0),
    ("22:41:22", hms_to_sec(22, 41, 22), 14540.0),
    ("00:11:00", hms_to_sec( 0, 11,  0, True), 18040.0),
    ("00:19:29", hms_to_sec( 0, 19, 29, True), 18400.0),  # logon-corrected (-4600 us)
]

BFO_OBS_EPOCHS = [
    ("19:41:03", hms_to_sec(19, 41,  3), 111.0),
    ("20:41:05", hms_to_sec(20, 41,  5), 141.0),
    ("21:41:27", hms_to_sec(21, 41, 27), 168.0),
    ("22:41:22", hms_to_sec(22, 41, 22), 204.0),
    ("23:14:03", hms_to_sec(23, 14,  3), 217.0),
    ("00:11:00", hms_to_sec( 0, 11,  0, True), 252.0),
]

T_START_SEC = hms_to_sec(19, 41, 3)
T_END_SEC = hms_to_sec(0, 19, 29, True)

# Ashton Table 3: 17 KLIA BTO calibration biases (us) for empirical sigma_BTO
KLIA_BTO_BIASES_US = np.array([
    -495658, -495738, -495698, -495658, -495738, -495658, -495658,
    -495674, -495674, -495674, -495654,
    -495661, -495721, -495721, -495661, -495641, -495661,
], dtype=float)

SIGMA_BTO_US = 29.0  # Frozen in FREEZE.md (Table 3 empirical ddof=1 std = 30.8 us, ddof=0 = 29.9 us)
SIGMA_BFO_HZ = 3.5   # Frozen in FREEZE.md (+/-7 Hz 2-sigma envelope in Ashton §5.4)


def sat_state(t_sec: float | np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return satellite ECEF position (km) and velocity (km/s) at time t_sec."""
    return _SAT_SPLINE(t_sec), _SAT_VEL_SPLINE(t_sec)


def df_sat_afc(t_sec: float | np.ndarray) -> np.ndarray:
    """Interpolated satellite thermal + Perth GES AFC offset (Hz)."""
    return np.asarray(_DF_SAT_AFC_INTERP(t_sec), dtype=float)


def geodetic_to_ecef(lat_deg: float | np.ndarray, lon_deg: float | np.ndarray,
                     alt_km: float = CRUISE_ALT_KM) -> np.ndarray:
    """Convert WGS-84 geodetic (lat_deg, lon_deg, alt_km) to ECEF (km)."""
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    sin_lat = np.sin(lat)
    cos_lat = np.cos(lat)
    N = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat**2)
    x = (N + alt_km) * cos_lat * np.cos(lon)
    y = (N + alt_km) * cos_lat * np.sin(lon)
    z = (N * (1.0 - WGS84_E2) + alt_km) * sin_lat
    return np.stack([x, y, z], axis=-1)


def enu_vel_to_ecef(lat_deg: float | np.ndarray, lon_deg: float | np.ndarray,
                    ve_km_s: float | np.ndarray, vn_km_s: float | np.ndarray,
                    vu_km_s: float | np.ndarray = 0.0) -> np.ndarray:
    """Convert local ENU velocity (km/s) to ECEF velocity (km/s)."""
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    slat, clat = np.sin(lat), np.cos(lat)
    slon, clon = np.sin(lon), np.cos(lon)
    vx = -slon * ve_km_s - slat * clon * vn_km_s + clat * clon * vu_km_s
    vy =  clon * ve_km_s - slat * slon * vn_km_s + clat * slon * vu_km_s
    vz =                  clat * vn_km_s         + slat * vu_km_s
    return np.stack([vx, vy, vz], axis=-1)


def predict_bto_us(t_sec: float | np.ndarray, lat_deg: float | np.ndarray,
                   lon_deg: float | np.ndarray, alt_km: float = CRUISE_ALT_KM) -> np.ndarray:
    """Predict Inmarsat BTO (microseconds) using Ashton Eq. (1)."""
    r_s, _ = sat_state(t_sec)
    r_a = geodetic_to_ecef(lat_deg, lon_deg, alt_km)
    range_sat_ac = np.linalg.norm(r_s - r_a, axis=-1)
    range_sat_ges = np.linalg.norm(r_s - GES_PERTH_ECEF_KM, axis=-1)
    return (2.0 * (range_sat_ac + range_sat_ges) / C_LIGHT_KM_S) * 1e6 + BTO_BIAS_US


def predict_bfo_hz(t_sec: float | np.ndarray, lat_deg: float | np.ndarray,
                   lon_deg: float | np.ndarray, ve_km_s: float | np.ndarray,
                   vn_km_s: float | np.ndarray, vu_km_s: float | np.ndarray = 0.0,
                   alt_km: float = CRUISE_ALT_KM,
                   bfo_bias_hz: float = BFO_BIAS_HZ) -> np.ndarray:
    """Predict Inmarsat BFO (Hz) using Ashton Eq. (2)."""
    r_s, v_s = sat_state(t_sec)
    r_a = geodetic_to_ecef(lat_deg, lon_deg, alt_km)
    v_a = enu_vel_to_ecef(lat_deg, lon_deg, ve_km_s, vn_km_s, vu_km_s)

    # Uplink Doppler: positive when range rate is negative (moving toward sat)
    los_ac_sat = r_s - r_a
    u_ac_sat = los_ac_sat / np.linalg.norm(los_ac_sat, axis=-1, keepdims=True)
    df_up = (F_UP_HZ / C_LIGHT_KM_S) * np.sum(u_ac_sat * (v_a - v_s), axis=-1)

    # Downlink Doppler (sat to stationary Perth GES): positive when sat moves toward GES
    los_ges_sat = r_s - GES_PERTH_ECEF_KM
    u_ges_sat = los_ges_sat / np.linalg.norm(los_ges_sat, axis=-1, keepdims=True)
    df_down = -(F_DOWN_HZ / C_LIGHT_KM_S) * np.sum(u_ges_sat * v_s, axis=-1)

    # Aircraft AES Doppler compensation assuming nominal equatorial satellite (0N, 64.5E)
    # and horizontal velocity only (vu = 0 in AES compensation, Ashton §4.1)
    v_a_horiz = enu_vel_to_ecef(lat_deg, lon_deg, ve_km_s, vn_km_s, 0.0)
    los_nom = NOMINAL_SAT_ECEF_KM - r_a
    u_nom = los_nom / np.linalg.norm(los_nom, axis=-1, keepdims=True)
    df_comp = -(F_UP_HZ / C_LIGHT_KM_S) * np.sum(u_nom * v_a_horiz, axis=-1)

    return df_up + df_down + df_comp + df_sat_afc(t_sec) + bfo_bias_hz


def solve_arc_lon(lat_deg: float, t_sec: float = T_END_SEC,
                  bto_target_us: float = 18400.0,
                  alt_km: float = CRUISE_ALT_KM,
                  east_branch: bool = True) -> float:
    """Solve for longitude (deg E) on a BTO ring at fixed latitude."""
    def residual(lon: float) -> float:
        return float(predict_bto_us(t_sec, lat_deg, lon, alt_km) - bto_target_us)

    if east_branch:
        lo, hi = 65.0, 125.0
    else:
        lo, hi = 10.0, 64.0
    return float(brentq(residual, lo, hi, xtol=1e-10))


def arc_metric_km_per_deg(lat_deg: float, t_sec: float = T_END_SEC,
                          bto_target_us: float = 18400.0) -> tuple[float, np.ndarray]:
    """Return along-arc distance per degree latitude (km/deg) and local unit tangent (east, north)."""
    dlat = 1e-3
    lon_p = solve_arc_lon(lat_deg + dlat, t_sec, bto_target_us)
    lon_m = solve_arc_lon(lat_deg - dlat, t_sec, bto_target_us)
    dlon_dlat = (lon_p - lon_m) / (2.0 * dlat)

    lat_rad = np.deg2rad(lat_deg)
    sin_lat = np.sin(lat_rad)
    # Meridian & prime-vertical radii of curvature (km)
    M_km = WGS84_A_KM * (1.0 - WGS84_E2) / (1.0 - WGS84_E2 * sin_lat**2)**1.5
    N_km = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat**2)
    dn_dlat_km = (M_km + CRUISE_ALT_KM) * np.deg2rad(1.0)
    de_dlat_km = (N_km + CRUISE_ALT_KM) * np.cos(lat_rad) * np.deg2rad(dlon_dlat)
    ds_dlat = float(np.hypot(de_dlat_km, dn_dlat_km))
    tangent_en = np.array([de_dlat_km / ds_dlat, dn_dlat_km / ds_dlat], dtype=float)
    return ds_dlat, tangent_en


def build_obs_covariance(sigma_bto: float = SIGMA_BTO_US,
                         sigma_bfo: float = SIGMA_BFO_HZ,
                         bfo_rho_per_hr: float = 0.0) -> np.ndarray:
    """Build 12x12 observation covariance matrix Sigma for [6 BTOs, 6 BFOs]."""
    n_bto = len(BTO_OBS_EPOCHS)
    n_bfo = len(BFO_OBS_EPOCHS)
    n = n_bto + n_bfo
    Sigma = np.zeros((n, n), dtype=float)
    for i in range(n_bto):
        Sigma[i, i] = sigma_bto**2
    t_bfo = np.array([row[1] for row in BFO_OBS_EPOCHS], dtype=float) / 3600.0
    for i in range(n_bfo):
        for j in range(n_bfo):
            dt_hr = abs(t_bfo[i] - t_bfo[j])
            corr = (bfo_rho_per_hr ** dt_hr) if bfo_rho_per_hr > 0.0 else (1.0 if i == j else 0.0)
            Sigma[n_bto + i, n_bto + j] = (sigma_bfo**2) * corr
    return Sigma
