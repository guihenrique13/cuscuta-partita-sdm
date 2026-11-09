"""Comparison: CLIMEX vs. ensemble SDM for Cuscuta partita.

Computes niche overlap (Schoener's D, Warren's I), generates agreement maps,
scatter plots, and comparative area tables for current and future scenarios.

Usage:
    python 11_comparacao.py
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
from climex_lote import ROOT  # noqa: E402

_spec = importlib.util.spec_from_file_location("mapas", AQUI / "03_mapas.py")
mp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mp)

BASE = ROOT / "analise_cuscuta_climex"
FIG, TAB, GRADES, DADOS = BASE / "figuras", BASE / "tabelas", BASE / "dados/grades", BASE / "dados"
BBOX = (-82, -56, -34, 13)
STEP = 0.5

CLIMEX_FILES = {
    "current": "ei_america_sul_cm30v3_CU24.csv",
    "ACCESS1-0": "ei_america_sul_access1_rcp85_CU24.csv",
    "CNRM-CM5": "ei_america_sul_cnrm_rcp85_CU24.csv",
}
ENSEMBLE_FILES = {
    "current": "ensemble_cm30v3.csv",
    "ACCESS1-0": "ensemble_access1_rcp85.csv",
    "CNRM-CM5": "ensemble_cnrm_rcp85.csv",
}


def schoener_d(p, q):
    p = p / p.sum()
    q = q / q.sum()
    return 1 - 0.5 * np.abs(p - q).sum()


def warren_i(p, q):
    p = p / p.sum()
    q = q / q.sum()
    return 1 - 0.5 * np.sum((np.sqrt(p) - np.sqrt(q)) ** 2)


def km2(lat, step=STEP):
    return (111.32 * step) ** 2 * np.cos(np.radians(lat))


def main():
    print("Loading CLIMEX and ensemble grids...")

    scenarios = {}
    for name in CLIMEX_FILES:
        cx_path = GRADES / CLIMEX_FILES[name]
        en_path = GRADES / ENSEMBLE_FILES[name]

        if not cx_path.exists():
            print(f"  CLIMEX not found: {cx_path}")
            continue
        if not en_path.exists():
            print(f"  Ensemble not found: {en_path}")
            continue

        cx = pd.read_csv(cx_path)
        en = pd.read_csv(en_path)

        cx["_lat"] = cx.lat.round(3)
        cx["_lon"] = cx.lon.round(3)
        en["_lat"] = en.lat.round(3)
        en["_lon"] = en.lon.round(3)

        merged = cx.merge(en[["_lat", "_lon", "prob_ensemble"]], on=["_lat", "_lon"], how="inner")
        merged.drop(columns=["_lat", "_lon"], inplace=True)
        merged["area"] = km2(merged.lat.values)

        ei_max = merged.EI.max()
        merged["ei_norm"] = merged.EI / ei_max if ei_max > 0 else 0

        scenarios[name] = merged
        print(f"  {name}: {len(merged)} common cells")

    if "current" not in scenarios:
        print("ERROR: current scenario not found. Run 08b and 10 first.")
        sys.exit(1)

    # ── niche overlap ────────────────────────────────────────────────────────
    print("\nNiche overlap (CLIMEX vs. Ensemble):")
    overlap_rows = []
    for name, df in scenarios.items():
        valid = ~np.isnan(df.ei_norm.values) & ~np.isnan(df.prob_ensemble.values)
        p = np.maximum(df.ei_norm.values[valid], 0)
        q = np.maximum(df.prob_ensemble.values[valid], 0)
        if p.sum() > 0 and q.sum() > 0:
            d = schoener_d(p, q)
            i = warren_i(p, q)
        else:
            d, i = np.nan, np.nan
        overlap_rows.append({"scenario": name, "schoener_d": round(d, 4), "warren_i": round(i, 4)})
        print(f"  {name}: D={d:.4f}, I={i:.4f}")

    pd.DataFrame(overlap_rows).to_csv(TAB / "overlap_climex_ensemble.csv", index=False)

    # ── agreement ────────────────────────────────────────────────────────────
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    cal = occ[occ.conjunto == "calibracao"]
    val_occ = occ[occ.conjunto == "validacao"]

    metrics = pd.read_csv(TAB / "ensemble_metricas.csv")
    ens_thr = metrics[metrics.algorithm == "Ensemble"].threshold.values[0]

    area_comp_rows = []
    for name, df in scenarios.items():
        ei_suit = df.EI > 0
        ens_suit = df.prob_ensemble >= ens_thr
        a = df.area.values
        both = ei_suit & ens_suit
        only_cx = ei_suit & ~ens_suit
        only_en = ~ei_suit & ens_suit
        neither = ~ei_suit & ~ens_suit
        agree_pct = 100 * (both.sum() + neither.sum()) / len(df)
        area_comp_rows.append({
            "scenario": name,
            "both_suitable_km2": round(a[both].sum(), 0),
            "only_climex_km2": round(a[only_cx].sum(), 0),
            "only_ensemble_km2": round(a[only_en].sum(), 0),
            "both_unsuitable_km2": round(a[neither].sum(), 0),
            "agreement_pct": round(agree_pct, 1),
        })
        print(f"\n{name}: agreement={agree_pct:.1f}%")
        print(f"  Both suitable: {both.sum()}, Only CLIMEX: {only_cx.sum()}, "
              f"Only Ensemble: {only_en.sum()}, Neither: {neither.sum()}")

    pd.DataFrame(area_comp_rows).to_csv(TAB / "agreement_climex_ensemble.csv", index=False)

    # ── validation ───────────────────────────────────────────────────────────
    cur = scenarios["current"]
    tree = cKDTree(np.column_stack([cur.lat.values, cur.lon.values]))
    print("\nValidation at occurrence points:")
    for label, pts in [("calibration", cal), ("validation", val_occ)]:
        dist, idx = tree.query(np.column_stack([pts.lat.values, pts.lon.values]))
        cx_hit = (cur.EI.values[idx] > 0).sum()
        en_hit = (cur.prob_ensemble.values[idx] >= ens_thr).sum()
        print(f"  {label} (n={len(pts)}): CLIMEX={cx_hit}/{len(pts)}, Ensemble={en_hit}/{len(pts)}")

    # ── figures ──────────────────────────────────────────────────────────────
    print("\nGenerating figures...")
    FIG.mkdir(exist_ok=True)

    # Fig 1: side-by-side current
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))
    mp.mapa_ei(ax1, cur.lat.values, cur.lon.values, cur.EI.values, BBOX, STEP, estados=True)
    ax1.scatter(cal.lon, cal.lat, s=6, c="black", edgecolors="white", linewidths=0.2, zorder=5)
    ax1.set_title("CLIMEX: Ecoclimatic Index (EI)", fontsize=11)
    mp.legenda(ax1)

    img, ext = mp.raster(cur.lat.values, cur.lon.values, cur.prob_ensemble.values, BBOX, STEP)
    ax2.set_facecolor("#dce9f2")
    im = ax2.imshow(img, origin="lower", extent=ext, cmap="RdYlGn", vmin=0, vmax=1,
                    interpolation="nearest", zorder=1)
    mp.contornos(ax2, BBOX, estados=True)
    ax2.set_xlim(BBOX[0], BBOX[2])
    ax2.set_ylim(BBOX[1], BBOX[3])
    ax2.set_aspect("equal")
    ax2.scatter(cal.lon, cal.lat, s=6, c="black", edgecolors="white", linewidths=0.2, zorder=5)
    ax2.set_title("Ensemble SDM: probability", fontsize=11)
    fig.colorbar(im, ax=ax2, shrink=0.6, label="Probability")
    fig.suptitle("CLIMEX vs. Ensemble SDM — Cuscuta partita (current climate)", fontsize=13)
    fig.savefig(FIG / "fig_comparison_current.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Fig 2: agreement map current
    cats = [
        ("Both unsuitable", "#f2f2f2"),
        ("Both suitable", "#2e7d32"),
        ("Only CLIMEX", "#e0632b"),
        ("Only Ensemble", "#4f9bd9"),
    ]
    cm = ListedColormap([c for _, c in cats])

    fig, ax = plt.subplots(figsize=(10, 8))
    ei_suit = cur.EI.values > 0
    ens_suit = cur.prob_ensemble.values >= ens_thr
    agree = np.select([ei_suit & ens_suit, ei_suit & ~ens_suit, ~ei_suit & ens_suit], [1, 2, 3], 0)
    img, ext = mp.raster(cur.lat.values, cur.lon.values, agree, BBOX, STEP)
    ax.set_facecolor("#dce9f2")
    ax.imshow(img, origin="lower", extent=ext, cmap=cm,
              norm=BoundaryNorm(np.arange(-0.5, 4), 4), interpolation="nearest", zorder=1)
    mp.contornos(ax, BBOX, estados=True)
    ax.set_xlim(BBOX[0], BBOX[2])
    ax.set_ylim(BBOX[1], BBOX[3])
    ax.set_aspect("equal")
    ax.scatter(cal.lon, cal.lat, s=6, c="black", edgecolors="white", linewidths=0.2, zorder=5)
    ax.legend(handles=[Patch(fc=c, ec="#777", lw=0.4, label=n) for n, c in cats],
              loc="lower left", fontsize=8, framealpha=0.92)
    ax.set_title("Agreement CLIMEX vs. Ensemble — current climate", fontsize=11)
    fig.savefig(FIG / "fig_agreement_current.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Fig 3: scatter EI vs ensemble
    dist_c, idx_c = tree.query(np.column_stack([cal.lat.values, cal.lon.values]))
    dist_v, idx_v = tree.query(np.column_stack([val_occ.lat.values, val_occ.lon.values]))

    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(cur.EI.values[idx_c], cur.prob_ensemble.values[idx_c],
               s=30, c="#1f77b4", alpha=0.7, label=f"Calibration (n={len(cal)})")
    ax.scatter(cur.EI.values[idx_v], cur.prob_ensemble.values[idx_v],
               s=50, marker="^", c="#d62728", alpha=0.9, label=f"Validation (n={len(val_occ)})")
    ax.axhline(ens_thr, color="gray", ls="--", lw=0.8, alpha=0.6)
    ax.axvline(0, color="gray", ls=":", lw=0.8, alpha=0.6)
    rho, pval = spearmanr(cur.EI.values[idx_c], cur.prob_ensemble.values[idx_c])
    ax.text(0.05, 0.95, f"Spearman rho = {rho:.3f} (p = {pval:.2e})",
            transform=ax.transAxes, fontsize=9, va="top")
    ax.set_xlabel("CLIMEX Ecoclimatic Index (EI)")
    ax.set_ylabel("Ensemble probability")
    ax.legend(fontsize=9)
    ax.set_title("EI vs. Ensemble at occurrence points", fontsize=11)
    fig.savefig(FIG / "fig_scatter_ei_vs_ensemble.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # Fig 4: 3-panel agreement
    fig, axs = plt.subplots(1, 3, figsize=(18, 7))
    titles = {"current": "Current (1981–2010)", "ACCESS1-0": "ACCESS1-0 RCP 8.5",
              "CNRM-CM5": "CNRM-CM5 RCP 8.5"}
    for ax, name in zip(axs, scenarios):
        df = scenarios[name]
        es = df.EI.values > 0
        en = df.prob_ensemble.values >= ens_thr
        ag = np.select([es & en, es & ~en, ~es & en], [1, 2, 3], 0)
        img, ext = mp.raster(df.lat.values, df.lon.values, ag, BBOX, STEP)
        ax.set_facecolor("#dce9f2")
        ax.imshow(img, origin="lower", extent=ext, cmap=cm,
                  norm=BoundaryNorm(np.arange(-0.5, 4), 4), interpolation="nearest", zorder=1)
        mp.contornos(ax, BBOX, estados=True)
        ax.set_xlim(BBOX[0], BBOX[2])
        ax.set_ylim(BBOX[1], BBOX[3])
        ax.set_aspect("equal")
        comp = [r for r in area_comp_rows if r["scenario"] == name][0]
        ax.set_title(f"{titles[name]}\nAgreement: {comp['agreement_pct']}%", fontsize=10)
    axs[0].legend(handles=[Patch(fc=c, ec="#777", lw=0.4, label=n) for n, c in cats],
                  loc="lower left", fontsize=7.5, framealpha=0.92)
    fig.suptitle("CLIMEX vs. Ensemble agreement — Cuscuta partita", fontsize=12)
    fig.savefig(FIG / "fig_agreement_all_scenarios.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    print("\nDone.")
    print(f"  {TAB / 'overlap_climex_ensemble.csv'}")
    print(f"  {TAB / 'agreement_climex_ensemble.csv'}")
    print(f"  {FIG / 'fig_comparison_current.png'}")
    print(f"  {FIG / 'fig_agreement_current.png'}")
    print(f"  {FIG / 'fig_scatter_ei_vs_ensemble.png'}")
    print(f"  {FIG / 'fig_agreement_all_scenarios.png'}")


if __name__ == "__main__":
    main()
