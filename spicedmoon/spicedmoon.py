"""
Deprecated compatibility shim for the old ``spicedmoon.spicedmoon`` module.
"""
import warnings

__all__ = [
    "MoonData",
    "MoonSunData",
    "get_moon_datas",
    "get_moon_datas_from_extra_kernels",
    "get_moon_datas_from_moon",
    "get_moon_datas_xyzs",
    "get_moon_datas_xyzs_no_zenith_azimuth",
    "get_sun_moon_datas",
]

with warnings.catch_warnings():
    warnings.simplefilter("ignore", FutureWarning)
    from .deprecated import (  # noqa: F401
        MoonData,
        MoonSunData,
        _furnsh_safer,
        get_moon_datas,
        get_moon_datas_from_extra_kernels,
        get_moon_datas_from_moon,
        get_moon_datas_xyzs,
        get_moon_datas_xyzs_no_zenith_azimuth,
        get_sun_moon_datas,
    )

warnings.warn(
    "`spicedmoon.spicedmoon` is deprecated and will be removed soon. Use directly `spicedmoon`.",
    FutureWarning,
    stacklevel=2,
)
