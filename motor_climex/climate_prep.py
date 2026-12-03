"""
Climate data acquisition + monthly -> 52-week interpolation helpers for
the CLIMEX-engine skill.

Two data paths are supported:

1. Live fetch via the free Open-Meteo Climate/Archive APIs (no API key,
   generous rate limits) -- good default for "as up to date as
   possible" point-based climatology.
2. A user-supplied CSV of monthly normals (12 rows) per location, for
   offline use or when a specific gridded product (WorldClim, CHELSA,
   CRU) has already been extracted with a GIS tool.

Both paths produce a WeeklyClimate object (climex_engine.WeeklyClimate)
via smooth periodic interpolation of the 12 monthly values to 52 weekly
values (a periodic cubic spline, matching how CLIMEX itself interpolates
monthly climatology into a weekly cycle for the "Compare Locations"
function -- see User Guide sec. 4).
"""

from __future__ import annotations

import datetime as dt
from typing import Optional

import numpy as np

try:
    import requests
except ImportError:  # pragma: no cover
    requests = None

from climex_engine import WeeklyClimate, N_WEEKS

DAYS_PER_MONTH = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
MONTH_MID_WEEK = np.cumsum(DAYS_PER_MONTH) - DAYS_PER_MONTH / 2  # day-of-year of each month's midpoint
MONTH_MID_WEEK = MONTH_MID_WEEK / 365.25 * N_WEEKS  # -> "week" units


def _periodic_spline_to_weekly(monthly: np.ndarray) -> np.ndarray:
    """Interpolate 12 monthly values to 52 weekly values with wrap-around
    continuity (so week 52 blends smoothly back into week 1)."""
    from scipy.interpolate import CubicSpline

    x = np.concatenate([MONTH_MID_WEEK - N_WEEKS, MONTH_MID_WEEK, MONTH_MID_WEEK + N_WEEKS])
    y = np.tile(monthly, 3)
    cs = CubicSpline(x, y)
    weeks = np.arange(N_WEEKS) + 0.5
    return cs(weeks)


def monthly_to_weekly_climate(
    tmin_monthly, tmax_monthly, precip_monthly,
    radiation_monthly=None, lat: Optional[float] = None,
) -> WeeklyClimate:
    tmin_w = _periodic_spline_to_weekly(np.asarray(tmin_monthly, dtype=float))
    tmax_w = _periodic_spline_to_weekly(np.asarray(tmax_monthly, dtype=float))
    precip_m = np.asarray(precip_monthly, dtype=float)
    # distribute monthly totals evenly across each month's ~4.35 weeks,
    # then smooth so the weekly rainfall cycle is continuous
    precip_w = _periodic_spline_to_weekly(precip_m / DAYS_PER_MONTH * (365.25 / N_WEEKS))
    precip_w = np.clip(precip_w, 0.0, None)

    radiation_w = None
    if radiation_monthly is not None:
        radiation_w = _periodic_spline_to_weekly(np.asarray(radiation_monthly, dtype=float))

    daylength_w = None
    if lat is not None:
        daylength_w = weekly_daylength(lat)

    return WeeklyClimate(
        tmin=tmin_w, tmax=tmax_w, rainfall=precip_w,
        radiation=radiation_w, daylength=daylength_w,
    )


def weekly_daylength(lat_deg: float) -> np.ndarray:
    """Analytical mean daylength (hours) for each of the 52 weeks at a
    given latitude (standard solar-declination approximation)."""
    lat = np.radians(lat_deg)
    doy = (np.arange(N_WEEKS) + 0.5) * 365.25 / N_WEEKS
    decl = np.radians(23.44) * np.sin(2 * np.pi * (doy - 81) / 365.25)
    cos_h = -np.tan(lat) * np.tan(decl)
    cos_h = np.clip(cos_h, -1.0, 1.0)
    hour_angle = np.arccos(cos_h)
    return 24.0 * hour_angle / np.pi


class ClimondGrid:
    """Nearest-neighbour lookup into a CliMond .npz cache produced by
    climond_export.py (land-only grid points, so a KD-tree is used rather
    than direct index arithmetic)."""

    def __init__(self, npz_path: str):
        from scipy.spatial import cKDTree

        d = np.load(npz_path)
        self.lat = d["lat"]
        self.lon = d["lon"]
        self.tmin = d["tmin"]
        self.tmax = d["tmax"]
        self.rain = d["rain"]
        self.rham = d["rham"]
        self.rhpm = d["rhpm"]
        self.location_id = d["location_id"]
        self._tree = cKDTree(np.column_stack([self.lat, self.lon]))
        self.step = float(np.min(np.diff(np.unique(self.lat))))

    def nearest(self, lat: float, lon: float) -> dict:
        dist, i = self._tree.query([lat, lon])
        return {
            "lat": lat, "lon": lon,
            "grid_lat": float(self.lat[i]), "grid_lon": float(self.lon[i]),
            "grid_distance_deg": float(dist),
            "location_id": int(self.location_id[i]),
            "tmin": self.tmin[i], "tmax": self.tmax[i], "precip": self.rain[i],
            "rham": self.rham[i], "rhpm": self.rhpm[i],
            "source": "climond",
        }


def fetch_openmeteo_climatology(lat: float, lon: float,
                                 start_year: int = 1991, end_year: int = 2020) -> dict:
    """Fetch a multi-decadal monthly climatology (Tmin, Tmax, precip) for
    one point from Open-Meteo's free historical archive API and average
    it into 12 monthly normals. No API key required.

    Returns dict with tmin, tmax, precip (each length-12 arrays, deg C
    / deg C / mm) plus the lat/lon and years used.
    """
    if requests is None:
        raise RuntimeError("The 'requests' package is required for live climate fetch "
                            "(pip install requests), or supply monthly normals manually.")

    url = "https://archive-api.open-meteo.com/v1/archive"
    params = {
        "latitude": lat,
        "longitude": lon,
        "start_date": f"{start_year}-01-01",
        "end_date": f"{end_year}-12-31",
        "daily": "temperature_2m_min,temperature_2m_max,precipitation_sum",
        "timezone": "UTC",
    }
    resp = requests.get(url, params=params, timeout=60)
    resp.raise_for_status()
    data = resp.json()["daily"]

    dates = [dt.date.fromisoformat(d) for d in data["time"]]
    tmin = np.array(data["temperature_2m_min"], dtype=float)
    tmax = np.array(data["temperature_2m_max"], dtype=float)
    precip = np.array(data["precipitation_sum"], dtype=float)
    months = np.array([d.month for d in dates])

    tmin_monthly = np.array([np.nanmean(tmin[months == m]) for m in range(1, 13)])
    tmax_monthly = np.array([np.nanmean(tmax[months == m]) for m in range(1, 13)])
    precip_monthly = np.array([np.nansum(precip[months == m]) / len(np.unique([d.year for d in dates]))
                                for m in range(1, 13)])

    return {
        "lat": lat, "lon": lon,
        "tmin": tmin_monthly, "tmax": tmax_monthly, "precip": precip_monthly,
        "start_year": start_year, "end_year": end_year,
    }
