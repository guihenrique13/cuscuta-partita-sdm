#!/usr/bin/env python3
"""
Rough-and-ready parameter fitting: given known occurrence points (where
the species IS present) and a set of candidate parameter values for one
or two thresholds, pick the combination that maximises the fraction of
occurrences with EI > 0 while keeping the total "climatically suitable"
area implied by the stress thresholds as tight as possible (a crude
stand-in for CLIMEX's own genetic-algorithm parameter fitting, sec. 6.7
of the User Guide).

This is deliberately simple: for serious fitting, treat DV0-DV3/SM0-SM3
as a fixed "growth envelope" derived from ecophysiology literature, and
grid-search only the stress-accumulation rates (THCS, THHS, HDS, HWS)
against the known occurrence set, exactly as recommended in User Guide
sec. 6.1 ("run and re-run a parameter file with different parameter
values and note the differences...").
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))

from climex_engine import ClimexParams, run_climex
from climate_prep import monthly_to_weekly_climate, fetch_openmeteo_climatology


def evaluate(occurrence_points: pd.DataFrame, params: ClimexParams, climate_cache: dict) -> float:
    """Fraction of known-presence points with EI > 0 (sensitivity)."""
    hits = 0
    for _, row in occurrence_points.iterrows():
        key = f"{row['lat']:.3f}_{row['lon']:.3f}"
        clim_data = climate_cache[key]
        weekly = monthly_to_weekly_climate(clim_data["tmin"], clim_data["tmax"],
                                            clim_data["precip"], lat=row["lat"])
        res = run_climex(weekly, params)
        if res["EI"] > 0:
            hits += 1
    return hits / len(occurrence_points)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--occurrences", required=True, help="CSV with lat, lon of confirmed presences")
    ap.add_argument("--base-params", required=True, help="Base species parameter JSON to start from")
    ap.add_argument("--climate-cache", required=True, help="Climate cache JSON built by run_climex.py")
    ap.add_argument("--out", required=True, help="Output JSON for the best-fit parameters")
    args = ap.parse_args()

    occ = pd.read_csv(args.occurrences)
    cache = json.loads(Path(args.climate_cache).read_text())
    base = {k: v for k, v in json.loads(Path(args.base_params).read_text()).items()
            if not k.startswith("_")}

    # Grid-search stress accumulation rates: looser (lower rate) => more
    # tolerant => higher sensitivity but weaker discriminative power.
    cs_rates = [0.0, 0.02, 0.05, 0.1]
    hs_rates = [0.0, 0.02, 0.05, 0.1]

    best = None
    for cs_rate, hs_rate in itertools.product(cs_rates, hs_rates):
        trial = dict(base)
        trial["THCS"] = cs_rate
        trial["THHS"] = hs_rate
        params = ClimexParams(**trial)
        sens = evaluate(occ, params, cache)
        print(f"THCS={cs_rate} THHS={hs_rate} -> sensitivity={sens:.2f}", file=sys.stderr)
        if best is None or sens > best[0]:
            best = (sens, trial)

    sens, best_params = best
    Path(args.out).write_text(json.dumps(best_params, indent=2))
    print(f"Best sensitivity={sens:.2f}, written to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
