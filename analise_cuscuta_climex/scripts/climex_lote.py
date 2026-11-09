"""Utilitários para rodar o motor CLIMEX (skill climex-model) em lote:
grade CliMond inteira (ou recorte) e pontos de ocorrência."""
from __future__ import annotations

import sys
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / ".claude/skills/climex-model/scripts"))

from climate_prep import monthly_to_weekly_climate  # noqa: E402
from climex_engine import ClimexParams, run_climex  # noqa: E402

NPZ30 = ROOT / "data/external/climond/cm30_1975h.npz"
NPZ10 = ROOT / "data/external/climond/cm10_1975h.npz"
NPZ10_2080 = ROOT / "data/external/climond/cm10_2080_a2.npz"

NPZ30_V3 = ROOT / "data/external/climond/cm30_2000h_v3.npz"
NPZ30_ACCESS1 = ROOT / "data/external/climond/cm30_access1_rcp85_2050.npz"
NPZ30_CNRM = ROOT / "data/external/climond/cm30_cnrm_rcp85_2050.npz"

KEYS = ("EI", "GIa", "TI", "MI", "CS", "HS", "DS", "WS")

_P: ClimexParams | None = None


def _init(pd):
    global _P
    _P = ClimexParams(**pd)


def _one(args):
    lat, tmin, tmax, rain = args
    try:
        r = run_climex(monthly_to_weekly_climate(tmin, tmax, rain, lat=lat), _P)
        out = []
        for k in KEYS:
            v = r.get(k, np.nan)
            v = float(np.mean(v)) * (100 if k in ("TI", "MI") else 1) if np.ndim(v) else float(v)
            out.append(v)
        return tuple(out)
    except Exception:
        return (np.nan,) * len(KEYS)


@lru_cache(maxsize=4)
def load_grid(npz: str):
    d = np.load(npz)
    return d["lat"], d["lon"], d["tmin"], d["tmax"], d["rain"]


def run_idx(params: dict, npz: str, idx: np.ndarray, workers: int | None = None) -> np.ndarray:
    lat, lon, tmin, tmax, rain = load_grid(str(npz))
    tasks = [(float(lat[i]), tmin[i], tmax[i], rain[i]) for i in idx]
    with get_context("fork").Pool(workers, initializer=_init, initargs=(clean(params),)) as pool:
        res = pool.map(_one, tasks, chunksize=max(1, len(tasks) // 400))
    return np.array(res)


def bbox_idx(npz, bbox=None):
    lat, lon, *_ = load_grid(str(npz))
    m = np.ones(len(lat), bool)
    if bbox:
        a, b, c, d = bbox
        m &= (lon >= a) & (lon <= c) & (lat >= b) & (lat <= d)
    return np.nonzero(m)[0]


def nearest_idx(npz, lats, lons):
    from scipy.spatial import cKDTree

    lat, lon, *_ = load_grid(str(npz))
    _, i = cKDTree(np.column_stack([lat, lon])).query(np.column_stack([lats, lons]))
    return i


def clean(params: dict) -> dict:
    """Converte da convenção CLIMEX (taxas de frio/seca negativas) para o motor
    (taxas positivas) e remove chaves que o motor não conhece."""
    fields = set(ClimexParams.__dataclass_fields__)
    out = {k: v for k, v in params.items() if k in fields}
    for k in ("THCS", "DHCS", "THCSA", "HDS"):
        if k in out:
            out[k] = abs(out[k])
    return out
