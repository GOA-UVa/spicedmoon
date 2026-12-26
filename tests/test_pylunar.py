import math
import os
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import pylunar

import spicedmoon as spm

KERNELS_PATH = Path(os.environ.get("SPICEDMOON_KERNELS", "kernels"))
SYNODIC_CYCLE = 29.530588853

TOL_AZ_DEG = 4.11
TOL_ZE_DEG = 2
TOL_MPA_DEG = 1
TOL_DOM_KM = 150
TOL_LAT_DEG = 0.9
TOL_LON_DEG = 0.85
TOT_SUNLON_DEG = 0.25

STATIONS = {
    "Valladolid": (41.6636, -4.70583, 705.0),
    "Izaña": (28.309283, -16.499143, 2373.0),
    "Oxford": (51.759, -1.256, 87.0),
    "Buenos Aires": (-34.6037, -58.3816, 25.0),
    "Sydney": (-33.8688, 151.2093, 58.0),
}

TIMES = [
    "2022-01-17 00:00:00",
    "2022-03-09 14:33:01",
    "2022-06-15 06:00:00",
    "2022-09-21 18:00:00",
    "2022-12-01 12:00:00",
]


def _decdeg2dms(dd: float):
    mnt, sec = divmod(dd * 3600, 60)
    deg, mnt = divmod(mnt, 60)
    return int(deg), int(mnt), int(sec)


@dataclass
class PyLunarData:
    azimuth: float
    zenith: float
    mpa: float
    earth_distance: float  # earth moon distance (not observer)
    latitude: float  # sub-earth geocentric latitude
    longitude: float  # sub-earth geocentric longitude
    solar_longitude: float


def _pylunar_az_zen_mpa(utc_time, lat, lon, alt) -> "PyLunarData":
    dt = datetime.strptime(utc_time, "%Y-%m-%d %H:%M:%S")
    mi = pylunar.MoonInfo(_decdeg2dms(lat), _decdeg2dms(lon))
    mi.observer.elevation = alt  # in m
    mi.observer.pressure = 0  # TODO check if this ok
    mi.update(dt)
    k = mi.fractional_phase()
    mpa = math.degrees(math.acos(2 * k - 1))
    phase = mi.phase_name()
    if "WAXING" in phase or phase == "FIRST_QUARTER":
        mpa = -mpa
    elif "WANING" not in phase and phase != "LAST_QUARTER":
        mpa = -mpa if mi.age() < (SYNODIC_CYCLE / 2.0) else mpa
    sunlon = 90.0 - mi.colong()
    sunlon = (sunlon + 180.0) % 360.0 - 180.0
    if sunlon == -180.0:
        sunlon = 180.0
    data = PyLunarData(
        mi.azimuth(),
        90.0 - mi.altitude(),
        mpa,
        mi.earth_distance(),
        mi.libration_lat(),
        mi.libration_lon(),
        sunlon,
    )
    return data


def _angle_diff(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


def test_get_moon_datas_matches_pylunar(tmp_path):
    for station, (lat, lon, alt) in STATIONS.items():
        mds = spm.get_moon_datas(
            lat,
            lon,
            alt,
            TIMES,
            str(KERNELS_PATH),
            custom_kernel_path=str(tmp_path),
        )
        for utc_time, md in zip(TIMES, mds):
            pdata = _pylunar_az_zen_mpa(utc_time, lat, lon, alt)
            assert _angle_diff(md.azimuth, pdata.azimuth) < TOL_AZ_DEG, (
                f"{station} {utc_time}: azimuth {md.azimuth} != {pdata.azimuth}"
            )
            assert abs(md.zenith - pdata.zenith) < TOL_ZE_DEG, (
                f"{station} {utc_time}: zenith {md.zenith} != {pdata.zenith}"
            )
            assert abs(md.mpa_deg - pdata.mpa) < TOL_MPA_DEG, (
                f"{station} {utc_time}: phase angle {md.mpa_deg} != {pdata.mpa}"
            )
            assert abs(md.dist_obs_moon - pdata.earth_distance) < TOL_DOM_KM, (
                f"{station} {utc_time}: earth-moon distance {md.dist_obs_moon} != {pdata.earth_distance}"
            )
            assert abs(md.lat_obs - pdata.latitude) < TOL_LAT_DEG, (
                f"{station} {utc_time}: latitude {md.lat_obs} != {pdata.latitude}"
            )
            assert abs(md.lon_obs - pdata.longitude) < TOL_LON_DEG, (
                f"{station} {utc_time}: longitude {md.lon_obs} != {pdata.longitude}"
            )
            lon_sun_deg = md.lon_sun_rad * 180 / math.pi
            assert abs(lon_sun_deg - pdata.solar_longitude) < TOT_SUNLON_DEG, (
                f"{station} {utc_time}: solar longitude {lon_sun_deg} != {pdata.solar_longitude}"
            )
