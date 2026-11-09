#!/usr/bin/env python3
"""
Grid-wide Ecoclimatic Index map: runs climex_engine.run_climex over every
point of a CliMond .npz cache (from climond_export.py) and writes a CSV
plus a PNG map.

Usage
-----
python map_ei.py --params species.json --npz data/external/climond/cm30_1975h.npz \
    --out-csv ei.csv --out-png ei.png [--bbox minlon,minlat,maxlon,maxlat] \
    [--occurrences points.csv] [--limit N] [--workers N]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))

from climex_engine import ClimexParams, run_climex
from climate_prep import monthly_to_weekly_climate

_PARAMS: ClimexParams | None = None
_OUT_KEYS = ("EI", "GIa", "CS", "HS", "DS", "WS")


def _init_worker(params_dict: dict):
    global _PARAMS
    _PARAMS = ClimexParams(**params_dict)


def _run_point(args):
    lat, tmin, tmax, rain = args
    try:
        weekly = monthly_to_weekly_climate(tmin, tmax, rain, lat=lat)
        res = run_climex(weekly, _PARAMS)
        return tuple(float(res[k]) for k in _OUT_KEYS)
    except Exception:
        return (np.nan,) * len(_OUT_KEYS)


def load_params(path: str) -> dict:
    data = json.loads(Path(path).read_text())
    return {k: v for k, v in data.items() if not k.startswith("_")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--params", required=True)
    ap.add_argument("--npz", required=True)
    ap.add_argument("--out-csv", required=True)
    ap.add_argument("--out-png", required=True)
    ap.add_argument("--bbox", default=None, help="minlon,minlat,maxlon,maxlat")
    ap.add_argument("--occurrences", default=None, help="CSV with lat,lon columns")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    params_dict = load_params(args.params)
    d = np.load(args.npz)
    lat, lon = d["lat"], d["lon"]
    tmin, tmax, rain = d["tmin"], d["tmax"], d["rain"]

    mask = np.ones(len(lat), dtype=bool)
    if args.bbox:
        minlon, minlat, maxlon, maxlat = map(float, args.bbox.split(","))
        mask &= (lon >= minlon) & (lon <= maxlon) & (lat >= minlat) & (lat <= maxlat)
    idx = np.nonzero(mask)[0]
    if args.limit:
        idx = idx[: args.limit]
    n = len(idx)
    print(f"Running {n} grid points ...", file=sys.stderr)

    tasks = ((float(lat[i]), tmin[i], tmax[i], rain[i]) for i in idx)
    t0 = time.time()
    out = np.full((n, len(_OUT_KEYS)), np.nan)
    chunk = max(1, n // 200)
    with Pool(args.workers, initializer=_init_worker, initargs=(params_dict,)) as pool:
        for k, row in enumerate(pool.imap(_run_point, tasks, chunksize=chunk)):
            out[k] = row
            if (k + 1) % 5000 == 0 or k + 1 == n:
                print(f"  {k + 1}/{n}  ({time.time() - t0:.0f}s)", file=sys.stderr)
    elapsed = time.time() - t0

    header = "lat,lon," + ",".join(_OUT_KEYS)
    table = np.column_stack([lat[idx], lon[idx], out])
    np.savetxt(args.out_csv, table, delimiter=",", header=header, comments="", fmt="%.4f")

    ei = out[:, 0]
    failed = int(np.isnan(ei).sum())
    ok = ei[~np.isnan(ei)]
    print(f"Done in {elapsed:.1f}s. failed={failed}. EI min={ok.min():.1f} mean={ok.mean():.1f} "
          f"max={ok.max():.1f} | EI>0: {100 * (ok > 0).mean():.1f}%", file=sys.stderr)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    la, lo = lat[idx], lon[idx]
    step = float(np.min(np.diff(np.unique(la)))) if len(np.unique(la)) > 1 else 0.5
    fig, ax = plt.subplots(figsize=(11, 8))
    ax.set_facecolor("#dfe6ee")
    span = max(lo.max() - lo.min(), la.max() - la.min(), 1)
    size = max(0.3, (fig.get_figwidth() * 72 / span * step) ** 2 * 0.9)
    sc = ax.scatter(lo, la, c=ei, s=size, marker="s", cmap="YlOrRd", vmin=0, vmax=100,
                    linewidths=0, edgecolors="none")
    if failed:
        bad = np.isnan(ei)
        ax.scatter(lo[bad], la[bad], c="#999999", s=size, marker="s", linewidths=0)
    if args.occurrences:
        import csv
        with open(args.occurrences) as f:
            rows = list(csv.DictReader(f))
        olat = np.array([float(r["lat"]) for r in rows if r.get("lat") not in (None, "")])
        olon = np.array([float(r["lon"]) for r in rows if r.get("lon") not in (None, "")])
        ax.scatter(olon, olat, c="black", s=6, zorder=5, label=f"occurrences (n={len(olat)})")
        ax.legend(loc="lower left")
    ax.set_xlim(lo.min() - step, lo.max() + step)
    ax.set_ylim(la.min() - step, la.max() + step)
    ax.set_aspect("equal")
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_title(args.title or f"Ecoclimatic Index — {Path(args.params).stem} — {Path(args.npz).stem}")
    fig.colorbar(sc, ax=ax, label="EI (0-100)", shrink=0.8)
    fig.tight_layout()
    fig.savefig(args.out_png, dpi=150)
    print(f"Wrote {args.out_csv} and {args.out_png}", file=sys.stderr)


if __name__ == "__main__":
    main()
