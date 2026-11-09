#!/usr/bin/env python3
"""
CLI: run the CLIMEX-equivalent engine over a list of locations.

Usage
-----
python run_climex.py --points points.csv --params species_params.json --out results.csv

points.csv must have columns: name, lat, lon
species_params.json: see params_template.json for the schema (matches
ClimexParams field names in climex_engine.py 1:1).

By default climate normals (1991-2020) are fetched live per point via
the free Open-Meteo archive API (climate_prep.fetch_openmeteo_climatology).
Use --climate-cache to reuse/save a local cache (recommended for many
points, since each fetch is a network call).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))

from climex_engine import ClimexParams, run_climex
from climate_prep import monthly_to_weekly_climate, fetch_openmeteo_climatology, ClimondGrid


def load_params(path: str) -> ClimexParams:
    with open(path) as f:
        data = json.load(f)
    data = {k: v for k, v in data.items() if not k.startswith("_")}
    return ClimexParams(**data)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--points", required=True, help="CSV with columns: name, lat, lon")
    ap.add_argument("--params", required=True, help="Species parameter JSON (ClimexParams schema)")
    ap.add_argument("--out", required=True, help="Output CSV path")
    ap.add_argument("--climate-cache", default=None, help="JSON cache file for fetched climatologies")
    ap.add_argument("--start-year", type=int, default=1991)
    ap.add_argument("--end-year", type=int, default=2020)
    ap.add_argument("--sleep", type=float, default=1.0, help="Seconds between API calls (politeness)")
    ap.add_argument("--climate-source", choices=["climond", "openmeteo"], default="climond",
                    help="climond = offline CliMond grid cache (default); openmeteo = live API fetch")
    ap.add_argument("--climond-npz", default=None,
                    help="CliMond .npz cache from climond_export.py (default: data/external/climond/cm30_1975h.npz)")
    args = ap.parse_args()

    grid = None
    if args.climate_source == "climond":
        npz = args.climond_npz or str(Path(__file__).resolve().parents[4] / "data/external/climond/cm30_1975h.npz")
        if not Path(npz).exists():
            raise SystemExit(f"CliMond cache not found: {npz}\nRun climond_export.py first, or use --climate-source openmeteo")
        grid = ClimondGrid(npz)
        print(f"CliMond grid: {len(grid.lat)} points, step {grid.step:.3f} deg", file=sys.stderr)

    points = pd.read_csv(args.points)
    for col in ("name", "lat", "lon"):
        if col not in points.columns:
            raise SystemExit(f"points CSV must have a '{col}' column")

    params = load_params(args.params)

    cache = {}
    cache_path = Path(args.climate_cache) if args.climate_cache else None
    if cache_path and cache_path.exists():
        cache = json.loads(cache_path.read_text())

    rows = []
    for i, row in points.iterrows():
        key = f"{row['lat']:.3f}_{row['lon']:.3f}"
        if grid is not None:
            clim_data = grid.nearest(row["lat"], row["lon"])
        elif key in cache:
            clim_data = cache[key]
        else:
            print(f"[{i+1}/{len(points)}] fetching climatology for {row['name']} "
                  f"({row['lat']:.3f}, {row['lon']:.3f})...", file=sys.stderr)
            fetched = fetch_openmeteo_climatology(row["lat"], row["lon"], args.start_year, args.end_year)
            clim_data = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in fetched.items()}
            cache[key] = clim_data
            time.sleep(args.sleep)

        weekly = monthly_to_weekly_climate(
            clim_data["tmin"], clim_data["tmax"], clim_data["precip"], lat=row["lat"],
        )
        result = run_climex(weekly, params)

        rows.append({
            "name": row["name"], "lat": row["lat"], "lon": row["lon"],
            "EI": result["EI"], "GIa": round(result["GIa"], 2),
            "CS": round(result["CS"], 1), "HS": round(result["HS"], 1),
            "DS": round(result["DS"], 1), "WS": round(result["WS"], 1),
            "generations_per_year": result["generations_per_year"],
            "pdd_satisfied": result["pdd_satisfied"],
            "diapause_satisfied": result["diapause_satisfied"],
        })

    if cache_path:
        cache_path.write_text(json.dumps(cache))

    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out, index=False)
    print(f"Wrote {len(out_df)} results to {args.out}", file=sys.stderr)
    print(out_df.sort_values("EI", ascending=False).to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
