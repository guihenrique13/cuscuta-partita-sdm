#!/usr/bin/env python3
"""
One-time exporter: reads a CliMond gridded climatology (.mm file, which
is in fact a Microsoft Jet/Access 4.0 database despite the extension --
verified via `xxd` header "Standard Jet DB") and dumps the `Locations`
+ `Monthly` tables into a compact .npz cache for fast nearest-neighbour
lookup, so climex_engine/climate_prep don't need to re-parse the ~1-2GB
Access database on every run.

Source: Kriticos, D.J. et al. (2012) CliMond: global high resolution
historical and future scenario climate surfaces for bioclimatic
modelling. Methods in Ecology & Evolution 3: 53-64.  Bundled with the
user's own licensed Dymex/CLIMEX installation
(software/Dymex - PPV690/MetData/*.mm).

Table schema (reverse-engineered):
  Locations: ContinentID, CountryID, StateID, LocationID, Latitude,
             Longitude, Elevation, ...
  Monthly:   ContinentID, CountryID, StateID, LocationID, Month (0-11),
             MinTemp (C), MaxTemp (C), Rainfall (mm/month),
             RHam, RHpm (% relative humidity, 9am/3pm), Evap (mm, often 0)

Usage:
    python climond_export.py --mm "path/to/CM30_1975H_V1.1.mm" --out cm30_1975.npz
"""

from __future__ import annotations

import argparse
import sys
import numpy as np

try:
    from access_parser import AccessParser
except ImportError:
    sys.exit("Requires the 'access_parser' package: pip install access_parser")


def export(mm_path: str, out_path: str):
    print(f"Parsing {mm_path} (Access/Jet DB) ...", file=sys.stderr)
    db = AccessParser(mm_path)

    loc = db.parse_table("Locations")
    n_loc = len(loc["LocationID"])
    loc_id = np.array(loc["LocationID"], dtype=np.int64)
    lat = np.array([float(x) if x is not None else np.nan for x in loc["Latitude"]])
    lon = np.array([float(x) if x is not None else np.nan for x in loc["Longitude"]])
    print(f"  {n_loc} locations", file=sys.stderr)

    mon = db.parse_table("Monthly")
    n_rows = len(mon["LocationID"])
    print(f"  {n_rows} monthly rows", file=sys.stderr)

    id_index = {int(lid): i for i, lid in enumerate(loc_id)}
    tmin = np.full((n_loc, 12), np.nan)
    tmax = np.full((n_loc, 12), np.nan)
    rain = np.full((n_loc, 12), np.nan)
    rham = np.full((n_loc, 12), np.nan)
    rhpm = np.full((n_loc, 12), np.nan)

    mlid = mon["LocationID"]
    mmonth = mon["Month"]
    mtmin = mon["MinTemp"]
    mtmax = mon["MaxTemp"]
    mrain = mon["Rainfall"]
    mrham = mon["RHam"]
    mrhpm = mon["RHpm"]

    for i in range(n_rows):
        lid = mlid[i]
        if lid is None:
            continue
        row = id_index.get(int(lid))
        if row is None:
            continue
        m = mmonth[i]
        if m is None or not (0 <= int(m) <= 11):
            continue
        m = int(m)
        tmin[row, m] = mtmin[i] if mtmin[i] is not None else np.nan
        tmax[row, m] = mtmax[i] if mtmax[i] is not None else np.nan
        rain[row, m] = mrain[i] if mrain[i] is not None else np.nan
        rham[row, m] = mrham[i] if mrham[i] is not None else np.nan
        rhpm[row, m] = mrhpm[i] if mrhpm[i] is not None else np.nan

    valid = ~np.isnan(lat) & ~np.isnan(lon) & ~np.isnan(tmin).any(axis=1) & ~np.isnan(tmax).any(axis=1)
    print(f"  {valid.sum()}/{n_loc} locations have complete lat/lon + monthly Tmin/Tmax", file=sys.stderr)

    np.savez_compressed(
        out_path,
        location_id=loc_id[valid], lat=lat[valid], lon=lon[valid],
        tmin=tmin[valid], tmax=tmax[valid], rain=rain[valid],
        rham=rham[valid], rhpm=rhpm[valid],
    )
    print(f"Wrote {out_path}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mm", required=True, help="Path to the CliMond .mm (Access/Jet DB) file")
    ap.add_argument("--out", required=True, help="Output .npz cache path")
    args = ap.parse_args()
    export(args.mm, args.out)


if __name__ == "__main__":
    main()
