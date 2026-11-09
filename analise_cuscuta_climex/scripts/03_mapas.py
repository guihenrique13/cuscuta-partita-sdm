"""Mapas de Índice Ecoclimático (EI) de Cuscuta partita.

Classes de EI iguais às de Silva et al. (2017): inadequado (EI = 0),
marginal (0 < EI < 10), adequado (10 <= EI < 20) e ótimo (EI >= 20).

Uso:
    python 03_mapas.py CU_20            # gera todas as figuras para a rodada
    python 03_mapas.py CU_20 --rapido   # só América do Sul em CM30 (inspeção)
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import shapefile  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from climex_lote import KEYS, NPZ10, NPZ30, ROOT, bbox_idx, load_grid, run_idx  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
FIG = BASE / "figuras"
NE = ROOT / "data/external/ne_50m"

CLASSES = [
    ("Inadequado (EI = 0)", "#f2f2f2"),
    ("Marginal (0 < EI < 10)", "#f6d04d"),
    ("Adequado (10 ≤ EI < 20)", "#4f9bd9"),
    ("Ótimo (EI ≥ 20)", "#e0632b"),
]
CMAP = ListedColormap([c for _, c in CLASSES])
NORM = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], CMAP.N)

REGIOES = {
    "mundo": (-180, -60, 180, 84),
    "america_sul": (-82, -56, -34, 13),
    "validacao": (-80, 0, -60, 14),
}


def classe(ei):
    c = np.full(ei.shape, np.nan)
    c[ei <= 0] = 0
    c[(ei > 0) & (ei < 10)] = 1
    c[(ei >= 10) & (ei < 20)] = 2
    c[ei >= 20] = 3
    return c


def raster(lat, lon, val, bbox, step):
    # origem alinhada aos centros das células da grade (CM30 usa .25/.75)
    a = bbox[0] + ((lon.min() - bbox[0]) % step) if len(lon) else bbox[0]
    b = bbox[1] + ((lat.min() - bbox[1]) % step) if len(lat) else bbox[1]
    c, d = bbox[2], bbox[3]
    nx = int(round((c - a) / step)) + 1
    ny = int(round((d - b) / step)) + 1
    img = np.full((ny, nx), np.nan)
    ix = np.clip(np.round((lon - a) / step).astype(int), 0, nx - 1)
    iy = np.clip(np.round((lat - b) / step).astype(int), 0, ny - 1)
    img[iy, ix] = val
    ext = (a - step / 2, a + step * (nx - 0.5), b - step / 2, b + step * (ny - 0.5))
    return img, ext


_SHAPES = {}


def contornos(ax, bbox, estados=False):
    for nome, lw in (("ne_50m_admin_0_countries", 0.45),) + ((("ne_50m_admin_1_states_provinces", 0.2),) if estados else ()):
        if nome not in _SHAPES:
            _SHAPES[nome] = shapefile.Reader(str(NE / f"{nome}.shp"))
        rd = _SHAPES[nome]
        for rec, shp in zip(rd.records(), rd.shapes()):
            if nome.endswith("provinces") and rec["adm0_a3"] != "BRA":
                continue
            x0, y0, x1, y1 = shp.bbox
            if x1 < bbox[0] or x0 > bbox[2] or y1 < bbox[1] or y0 > bbox[3]:
                continue
            pts = np.array(shp.points)
            parts = list(shp.parts) + [len(pts)]
            for i in range(len(parts) - 1):
                seg = pts[parts[i]:parts[i + 1]]
                ax.plot(seg[:, 0], seg[:, 1], color="#555555", lw=lw, zorder=3)


def mapa_ei(ax, lat, lon, ei, bbox, step, estados=False):
    img, ext = raster(lat, lon, classe(ei), bbox, step)
    ax.set_facecolor("#dce9f2")
    ax.imshow(img, origin="lower", extent=ext, cmap=CMAP, norm=NORM, interpolation="nearest", zorder=1)
    contornos(ax, bbox, estados)
    ax.set_xlim(bbox[0], bbox[2])
    ax.set_ylim(bbox[1], bbox[3])
    ax.set_aspect("equal")
    ax.tick_params(labelsize=8)
    ax.set_xlabel("Longitude (°)", fontsize=9)
    ax.set_ylabel("Latitude (°)", fontsize=9)


def legenda(ax, extra=(), loc="lower left"):
    h = [Patch(facecolor=c, edgecolor="#777777", lw=0.4, label=n) for n, c in CLASSES] + list(extra)
    ax.legend(handles=h, loc=loc, fontsize=7.5, framealpha=0.92)


def rodar(params, npz, bbox, cache):
    if cache.exists():
        df = pd.read_csv(cache)
        return df.lat.values, df.lon.values, df[list(KEYS)].values
    idx = bbox_idx(npz, bbox)
    lat, lon, *_ = load_grid(str(npz))
    res = run_idx(params, npz, idx)
    df = pd.DataFrame(res, columns=KEYS)
    df.insert(0, "lon", lon[idx])
    df.insert(0, "lat", lat[idx])
    df.round(3).to_csv(cache, index=False)
    return lat[idx], lon[idx], res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rodada")
    ap.add_argument("--rapido", action="store_true")
    ap.add_argument("--sufixo", default="")
    a = ap.parse_args()

    params = json.loads((BASE / "dados/rodadas.json").read_text())[a.rodada]
    occ = pd.read_csv(BASE / "dados/ocorrencias_cuscuta_partita_limpas.csv")
    cal, val = occ[occ.conjunto == "calibracao"], occ[occ.conjunto == "validacao"]
    cache_dir = BASE / "dados/grades"
    cache_dir.mkdir(exist_ok=True)
    pt_cal = Line2D([], [], marker="o", ls="", mfc="black", mec="white", mew=0.4, ms=4.5, label=f"Ocorrências – calibração (n={len(cal)})")
    pt_val = Line2D([], [], marker="^", ls="", mfc="#7b1fa2", mec="white", mew=0.5, ms=6.5, label=f"Ocorrências – validação (n={len(val)})")

    def pontos(ax, qual=("cal", "val")):
        if "cal" in qual:
            ax.scatter(cal.lon, cal.lat, s=9, c="black", edgecolors="white", linewidths=0.3, zorder=5)
        if "val" in qual:
            ax.scatter(val.lon, val.lat, s=34, marker="^", c="#7b1fa2", edgecolors="white", linewidths=0.5, zorder=6)

    if a.rapido:
        b = REGIOES["america_sul"]
        lat, lon, r = rodar(params, NPZ30, b, cache_dir / f"_tmp_{a.rodada}_as30.csv")
        fig, ax = plt.subplots(figsize=(7, 7.5))
        mapa_ei(ax, lat, lon, r[:, 0], b, 0.5)
        pontos(ax)
        legenda(ax, [pt_cal, pt_val])
        ax.set_title(f"{a.rodada} – EI (CliMond CM30)", fontsize=10)
        fig.savefig(FIG / f"_inspecao_{a.rodada}.png", dpi=110, bbox_inches="tight")
        return

    tag = a.sufixo or a.rodada
    # Figura 1 — mundo (CM30, 0,5°)
    b = REGIOES["mundo"]
    lat, lon, r = rodar(params, NPZ30, b, cache_dir / f"ei_mundo_cm30_{tag}.csv")
    fig, ax = plt.subplots(figsize=(12, 5.6))
    mapa_ei(ax, lat, lon, r[:, 0], b, 0.5)
    pontos(ax)
    legenda(ax, [pt_cal, pt_val])
    ax.set_title("Índice Ecoclimático (EI) de Cuscuta partita – clima atual (CliMond 1961–1990, 30')", fontsize=10.5, style="italic")
    fig.savefig(FIG / "fig1_ei_mundial.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figura 2 — América do Sul (CM10)
    b = REGIOES["america_sul"]
    lat, lon, r = rodar(params, NPZ10, b, cache_dir / f"ei_america_sul_cm10_{tag}.csv")
    fig, ax = plt.subplots(figsize=(8, 8.6))
    mapa_ei(ax, lat, lon, r[:, 0], b, 1 / 6, estados=True)
    pontos(ax)
    legenda(ax, [pt_cal, pt_val])
    ax.set_title("EI de Cuscuta partita na América do Sul (CliMond 10')", fontsize=10.5)
    fig.savefig(FIG / "fig2_ei_america_do_sul.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figura 4 — estresses anuais na América do Sul
    nomes = {"CS": "Estresse de frio (CS)", "HS": "Estresse de calor (HS)", "DS": "Estresse de seca (DS)", "WS": "Estresse úmido (WS)"}
    fig, axs = plt.subplots(2, 2, figsize=(10, 11))
    for ax, k in zip(axs.flat, nomes):
        img, ext = raster(lat, lon, np.clip(r[:, KEYS.index(k)], 0, 100), b, 1 / 6)
        ax.set_facecolor("#dce9f2")
        im = ax.imshow(np.ma.masked_where(img <= 0, img), origin="lower", extent=ext, cmap="Reds", vmin=0, vmax=100, interpolation="nearest", zorder=2)
        land, _ = raster(lat, lon, np.zeros(len(lat)), b, 1 / 6)
        ax.imshow(np.where(np.isnan(land), np.nan, 0), origin="lower", extent=ext, cmap=ListedColormap(["#f7f7f7"]), interpolation="nearest", zorder=1)
        contornos(ax, b)
        ax.set_xlim(b[0], b[2]); ax.set_ylim(b[1], b[3]); ax.set_aspect("equal")
        ax.set_title(nomes[k], fontsize=10); ax.tick_params(labelsize=7)
    fig.colorbar(im, ax=axs, shrink=0.5, label="Índice de estresse anual (0–100; 100 = letal)")
    fig.savefig(FIG / "fig4_estresses_america_do_sul.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Figura 3 — região de validação (norte da América do Sul / Caribe)
    b = REGIOES["validacao"]
    m = (lon >= b[0]) & (lon <= b[2]) & (lat >= b[1]) & (lat <= b[3])
    fig, ax = plt.subplots(figsize=(9, 6.6))
    mapa_ei(ax, lat[m], lon[m], r[m, 0], b, 1 / 6)
    pontos(ax, ("val",))
    for _, o in val.iterrows():
        ax.annotate(o.pais, (o.lon, o.lat), xytext=(4, 3), textcoords="offset points", fontsize=7, zorder=7)
    legenda(ax, [pt_val], loc="lower right")
    ax.set_title("Validação: EI de Cuscuta partita no norte da América do Sul e Caribe", fontsize=10.5)
    fig.savefig(FIG / "fig3_validacao.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("figuras ok")


if __name__ == "__main__":
    main()
