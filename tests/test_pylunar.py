from datetime import datetime
import os
from pathlib import Path
import math

import pylunar

import spicedmoon as spm
from spicedmoon.constants import BASIC_KERNELS, MOON_KERNELS

KERNELS_PATH = Path(os.environ.get("SPICEDMOON_KERNELS", "kernels"))
TOL_AZ_DEG = 4.11
TOL_ZE_DEG = 2
TOL_MPA_DEG = 1
SYNODIC_CYCLE = 29.530588853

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


def _pylunar_az_zen_mpa(utc_time, lat, lon):
    dt = datetime.strptime(utc_time, "%Y-%m-%d %H:%M:%S")
    mi = pylunar.MoonInfo(_decdeg2dms(lat), _decdeg2dms(lon))
    mi.update(dt)
    k = mi.fractional_phase()
    mpa = math.degrees(math.acos(2 * k - 1))
    phase = mi.phase_name()
    if "WAXING" in phase or phase == "FIRST_QUARTER":
        mpa = -mpa
    elif "WANING" not in phase and phase != "LAST_QUARTER":
        mpa = -mpa if mi.age() < (SYNODIC_CYCLE / 2.0) else mpa
    return mi.azimuth(), 90.0 - mi.altitude(), mpa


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
            expected_az, expected_zen, expected_mpa = _pylunar_az_zen_mpa(utc_time, lat, lon)
            assert _angle_diff(md.azimuth, expected_az) < TOL_AZ_DEG, (
                f"{station} {utc_time}: azimuth {md.azimuth} != {expected_az}"
            )
            assert abs(md.zenith - expected_zen) < TOL_ZE_DEG, (
                f"{station} {utc_time}: zenith {md.zenith} != {expected_zen}"
            )
            assert abs(md.mpa_deg - expected_mpa) < TOL_MPA_DEG, (
                f"{station} {utc_time}: phase angle {md.mpa_deg} != {expected_mpa}"
            )
