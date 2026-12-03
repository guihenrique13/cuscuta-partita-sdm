"""CLIMEX future scenarios: CU_24 on RCP 8.5 2040-2059 (ACCESS1-0 and CNRM-CM5).

Uses CM30 V3 baseline (1981-2010) and both GCMs from the professor's updated
CliMond databases. Generates:
    figuras/fig_climex_future_rcp85.png    EI current vs 2 GCMs
    figuras/fig_climex_agreement.png       Agreement map between GCMs
    tabelas/area_classes_rcp85.csv         Area by EI class per scenario
    tabelas/ei_ocorrencias_rcp85.csv       EI at occurrences per scenario
    dados/grades/ei_cm30v3_*.csv           Grid CSVs

Usage:
    python 08b_cenario_futuro_rcp85.py [--rodada CU_24]
"""
import argparse
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
from climex_lote import (  # noqa: E402
    KEYS,
    NPZ30_ACCESS1,
    NPZ30_CNRM,
    NPZ30_V3,
    ROOT,
    bbox_idx,
    load_grid,
    nearest_idx,
    run_idx,
)

_spec = importlib.util.spec_from_file_location("mapas", AQUI / "03_mapas.py")
mp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mp)

BASE = ROOT / "analise_cuscuta_climex"
FIG, TAB, GRADES = BASE / "figuras", BASE / "tabelas", BASE / "dados/grades"
BBOX = (-82, -56, -34, 13)
STEP = 0.5
NOMES_CL = ["Inadequado", "Marginal", "Adequado", "Ótimo"]
ESTR = ["CS", "HS", "DS", "WS"]

SCENARIOS = {
    "current": ("CliMond 1981–2010 (CM30 V3)", NPZ30_V3),
    "ACCESS1-0": ("ACCESS1-0 RCP 8.5 (2040–2059)", NPZ30_ACCESS1),
    "CNRM-CM5": ("CNRM-CM5 RCP 8.5 (2040–2059)", NPZ30_CNRM),
}


def km2(lat, step=STEP):
    return (111.32 * step) ** 2 * np.cos(np.radians(lat))


def limitante(df):
    s = df[ESTR]
    gi0 = np.where(df.MI <= df.TI, "MI=0", "TI=0")
    lim = s.idxmax(axis=1).where(s.max(axis=1) >= 100, pd.Series(gi0, index=df.index))
    return lim.where(df.EI <= 0, "EI>0")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rodada", default="CU_24")
    a = ap.parse_args()
    params = json.loads((BASE / "dados/rodadas.json").read_text())[a.rodada]

    GRADES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    TAB.mkdir(exist_ok=True)

    # ── run CLIMEX on all scenarios ──────────────────────────────────────────
    results = {}
    for name, (label, npz) in SCENARIOS.items():
        cache = GRADES / f"ei_cm30v3_{name}.csv"
        lat, lon, res = mp.rodar(params, npz, BBOX, cache)
        df = pd.DataFrame(res, columns=KEYS)
        df.insert(0, "lon", lon)
        df.insert(0, "lat", lat)
        df["cl"] = mp.classe(df.EI.values)
        df["area"] = km2(lat)
        results[name] = df
        # cópia com o nome usado pelos scripts 06, 11-16, 18 e 21
        alias = {"current": "cm30v3", "ACCESS1-0": "access1_rcp85", "CNRM-CM5": "cnrm_rcp85"}[name]
        tag = a.rodada.replace("_", "")
        shutil.copyfile(cache, GRADES / f"ei_america_sul_{alias}_{tag}.csv")
        n_ok = (df.EI > 0).sum()
        print(f"{name}: {len(df)} cells, {n_ok} with EI>0 ({100*n_ok/len(df):.1f}%)")

    cur = results["current"]

    # ── area table ───────────────────────────────────────────────────────────
    area_rows = []
    for name in SCENARIOS:
        df = results[name]
        for k, cl in enumerate(NOMES_CL):
            a = df.area[df.cl == k].sum()
            area_rows.append({
                "scenario": name,
                "class": cl,
                "area_km2": round(a, 0),
                "pct": round(100 * a / df.area.sum(), 1),
            })
    area_tab = pd.DataFrame(area_rows)
    area_tab.to_csv(TAB / "area_classes_rcp85.csv", index=False)

    print("\nArea by class (millions km²):")
    pivot = area_tab.pivot(index="class", columns="scenario", values="area_km2").reindex(NOMES_CL) / 1e6
    print(pivot.round(3).to_string())

    # ── GCM agreement ────────────────────────────────────────────────────────
    # merge on lat/lon (grids may differ slightly)
    a1 = results["ACCESS1-0"]
    cn = results["CNRM-CM5"]
    merged = cur[["lat", "lon", "EI", "cl"]].merge(
        a1[["lat", "lon", "EI", "cl"]], on=["lat", "lon"], suffixes=("_cur", "_a1"), how="inner"
    ).merge(
        cn[["lat", "lon", "EI", "cl"]].rename(columns={"EI": "EI_cn", "cl": "cl_cn"}),
        on=["lat", "lon"], how="inner"
    )
    both_suit = ((merged.cl_a1 > 0) & (merged.cl_cn > 0)).sum()
    only_a1 = ((merged.cl_a1 > 0) & (merged.cl_cn == 0)).sum()
    only_cn = ((merged.cl_a1 == 0) & (merged.cl_cn > 0)).sum()
    both_un = ((merged.cl_a1 == 0) & (merged.cl_cn == 0)).sum()
    print(f"\nGCM agreement: both suitable={both_suit}, only ACCESS1-0={only_a1}, "
          f"only CNRM-CM5={only_cn}, both unsuitable={both_un}")

    # ── occurrences ──────────────────────────────────────────────────────────
    occ = pd.read_csv(BASE / "dados/ocorrencias_cuscuta_partita_limpas.csv")
    occ_rows = []
    for name, (_, npz) in SCENARIOS.items():
        idx = nearest_idx(npz, occ.lat.values, occ.lon.values)
        res = run_idx(params, npz, idx)
        for i in range(len(occ)):
            row = {"scenario": name, "lat": occ.lat.iloc[i], "lon": occ.lon.iloc[i],
                   "conjunto": occ.conjunto.iloc[i]}
            for j, k in enumerate(KEYS):
                row[k] = round(float(res[i, j]), 1)
            row["class"] = NOMES_CL[int(mp.classe(np.array([row["EI"]]))[0])]
            occ_rows.append(row)
    occ_tab = pd.DataFrame(occ_rows)
    occ_tab.to_csv(TAB / "ei_ocorrencias_rcp85.csv", index=False)

    for name in SCENARIOS:
        sub = occ_tab[occ_tab.scenario == name]
        cal_sub = sub[sub.conjunto == "calibracao"]
        print(f"\n{name}: calibracao EI>0 = {(cal_sub.EI > 0).sum()}/{len(cal_sub)}, "
              f"median EI = {cal_sub.EI.median():.1f}")

    # ── figures ──────────────────────────────────────────────────────────────
    print("\nGenerating figures...")
    cal = occ[occ.conjunto == "calibracao"]
    val_occ = occ[occ.conjunto == "validacao"]

    # Fig: 3-panel EI maps
    fig, axs = plt.subplots(1, 3, figsize=(18, 7))
    for ax, name in zip(axs, SCENARIOS):
        df = results[name]
        mp.mapa_ei(ax, df.lat.values, df.lon.values, df.EI.values, BBOX, STEP, estados=True)
        ax.scatter(cal.lon, cal.lat, s=7, c="black", edgecolors="white", linewidths=0.3, zorder=5)
        ax.scatter(val_occ.lon, val_occ.lat, s=26, marker="^", c="#7b1fa2", edgecolors="white",
                   linewidths=0.5, zorder=6)
        label, _ = SCENARIOS[name]
        ax.set_title(label, fontsize=10)
    mp.legenda(axs[0])
    fig.suptitle("CLIMEX Ecoclimatic Index (EI) — Cuscuta partita (CU_24)", fontsize=12)
    fig.savefig(FIG / "fig_climex_future_rcp85.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Fig: agreement map
    agree = np.select([
        (merged.cl_cur > 0) & (merged.cl_a1 > 0) & (merged.cl_cn > 0),
        (merged.cl_cur > 0) & ((merged.cl_a1 == 0) | (merged.cl_cn == 0)),
        (merged.cl_cur == 0) & (merged.cl_a1 > 0) & (merged.cl_cn > 0),
        (merged.cl_cur == 0) & ((merged.cl_a1 > 0) | (merged.cl_cn > 0)),
    ], [1, 2, 3, 4], 0)

    cats = [
        ("Unsuitable in all", "#f2f2f2"),
        ("Suitable: current + both GCMs", "#2e7d32"),
        ("Suitable: current only (lost)", "#b2182b"),
        ("Suitable: both GCMs only (gained)", "#1b7837"),
        ("Suitable: one GCM only", "#f4a582"),
    ]
    cm = ListedColormap([c for _, c in cats])

    fig, ax = plt.subplots(figsize=(10, 8))
    img, ext = mp.raster(merged.lat.values, merged.lon.values, agree, BBOX, STEP)
    ax.set_facecolor("#dce9f2")
    ax.imshow(img, origin="lower", extent=ext, cmap=cm,
              norm=BoundaryNorm(np.arange(-0.5, 5), 5), interpolation="nearest", zorder=1)
    mp.contornos(ax, BBOX, estados=True)
    ax.set_xlim(BBOX[0], BBOX[2])
    ax.set_ylim(BBOX[1], BBOX[3])
    ax.set_aspect("equal")
    ax.scatter(cal.lon, cal.lat, s=7, c="black", edgecolors="white", linewidths=0.3, zorder=5)
    ax.legend(handles=[Patch(fc=c, ec="#777", lw=0.4, label=n) for n, c in cats],
              loc="lower left", fontsize=8, framealpha=0.92)
    ax.set_title("CLIMEX agreement between GCMs — Cuscuta partita (RCP 8.5, 2040–2059)", fontsize=11)
    fig.savefig(FIG / "fig_climex_agreement.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    print("Done.")


if __name__ == "__main__":
    main()
