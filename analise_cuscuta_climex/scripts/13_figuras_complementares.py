"""Complementary article figures in the modern style (sensitivity, validation, ensemble).

Produces fig5_sensibilidade, fig6_sensibilidade_mapas, fig_validacao_regiao,
fig_ensemble_importancia and fig_ensemble_futuro from existing tables, grids
and the sensitivity cache written by 06_sensibilidade.py.

Usage:
    python 13_figuras_complementares.py            # Portuguese labels
    python 13_figuras_complementares.py --lang en  # English labels, files suffixed _en
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

import estilo_mapas as st  # noqa: E402
from climex_lote import NPZ30_V3, ROOT, load_grid  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
FIG, GRADES, DADOS, TAB = BASE / "figuras", BASE / "dados/grades", BASE / "dados", BASE / "tabelas"

BBOX_SA = (-82, -56, -34, 13)
BBOX_VAL = (-80, 0, -60, 14)
STEP = 0.5

DEC_C, INC_C = "#3d7fd0", "#d98a1f"
ALG_C = {"MaxEnt": "#0b7fb0", "RF": "#d98a1f", "GLM": "#b8418a", "GBM": "#159a7c"}
DIFF_CMAP = LinearSegmentedColormap.from_list(
    "diff", ["#8f2d1f", "#d9785a", "#f0d2c4", "#ecebe6", "#c7dfe8", "#5fa3c0", "#165f7e"])
VAL_C = "#6a1b9a"

TXT = {
    "pt": dict(
        dec="Redução do parâmetro", inc="Aumento do parâmetro",
        a0="Área com EI > 0", a20="Área ótima (EI ≥ 20)",
        dx="Variação da área em relação ao modelo final (%)",
        diff="EI perturbado − EI do modelo final",
        climex="CLIMEX · classes de EI", ens="Ensemble · probabilidade",
        hit="Predita corretamente", miss="Não predita",
        thr="Limiar TSS", prob="Probabilidade de adequabilidade (ensemble)",
        imp="Importância por permutação (ΔAUC)", mean="Média (4 algoritmos)",
        cur="Clima atual · 1981–2010", acc="SSP2-4.5 · 2041–2060 · 5 GCMs",
        cnr="SSP5-8.5 · 2041–2060 · 5 GCMs", above="da área acima do limiar",
        vars={"BIO1": "temperatura média anual", "BIO2": "amplitude térmica diurna",
              "BIO4": "sazonalidade da temperatura", "BIO12": "precipitação anual",
              "BIO15": "sazonalidade da precipitação", "BIO18": "precip. do trimestre mais quente"},
        countries={"Colômbia": "Colômbia", "Venezuela": "Venezuela", "Curaçao": "Curaçao"},
    ),
    "en": dict(
        dec="Parameter decrease", inc="Parameter increase",
        a0="Area with EI > 0", a20="Optimal area (EI ≥ 20)",
        dx="Change in area relative to final model (%)",
        diff="Perturbed EI − final-model EI",
        climex="CLIMEX · EI classes", ens="Ensemble · probability",
        hit="Correctly predicted", miss="Missed",
        thr="TSS threshold", prob="Suitability probability (ensemble)",
        imp="Permutation importance (ΔAUC)", mean="Mean (4 algorithms)",
        cur="Current climate · 1981–2010", acc="SSP2-4.5 · 2041–2060 · 5 GCMs",
        cnr="SSP5-8.5 · 2041–2060 · 5 GCMs", above="of area above threshold",
        vars={"BIO1": "annual mean temperature", "BIO2": "mean diurnal range",
              "BIO4": "temperature seasonality", "BIO12": "annual precipitation",
              "BIO15": "precipitation seasonality", "BIO18": "precip. of warmest quarter"},
        countries={"Colômbia": "Colombia", "Venezuela": "Venezuela", "Curaçao": "Curaçao"},
    ),
}


def num(v, fmt, lang):
    s = format(v, fmt).replace("-", "−")
    return s.replace(".", ",") if lang == "pt" else s


def save(fig, name, lang):
    out = FIG / (f"{name}.png" if lang == "pt" else f"{name}_en.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"  {out.name}")


def colorbar(fig, im, axs, label, lang, pad=0.08, ticks=None):
    cb = fig.colorbar(im, ax=axs, orientation="horizontal", fraction=0.05, pad=pad, aspect=50, shrink=0.55)
    cb.outline.set_visible(False)
    cb.ax.tick_params(size=0, labelsize=6.5)
    cb.set_label(label, fontsize=7)
    if ticks is not None:
        cb.set_ticks(ticks)
    cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: num(v, "g", lang)))
    return cb


def clean_axes(ax):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(size=0, labelsize=6.8)
    ax.grid(axis="x", color="#ececec", lw=0.6)
    ax.set_axisbelow(True)


def fig_tornado(T, lang):
    tab = pd.read_csv(TAB / "sensibilidade_parametros.csv")
    tab = tab[tab.parametro != "(base)"]
    rows = []
    for k, d in tab.groupby("parametro", sort=False):
        lo, hi = d.iloc[0], d.iloc[-1]
        rows.append(dict(p=k, slo=lo.passo, shi=hi.passo, lo0=lo.d_area_ei0_pct, hi0=hi.d_area_ei0_pct,
                         lo20=lo.d_area_ei20_pct, hi20=hi.d_area_ei20_pct))
    ex = pd.DataFrame(rows)
    ex["amp"] = ex[["lo0", "hi0", "lo20", "hi20"]].abs().max(axis=1)
    ex = ex.sort_values("amp", ascending=False).head(12).iloc[::-1]
    y = np.arange(len(ex))
    lim = np.ceil(ex[["lo0", "hi0", "lo20", "hi20"]].abs().max().max() / 2) * 2 + 2

    fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.0), sharey=True, gridspec_kw=dict(wspace=0.08))
    for i, (ax, (clo, chi), tit) in enumerate(zip(axs, (("lo0", "hi0"), ("lo20", "hi20")), (T["a0"], T["a20"]))):
        clean_axes(ax)
        for col, off, c in ((clo, 0.19, DEC_C), (chi, -0.19, INC_C)):
            vals = ex[col].values
            ax.barh(y + off, vals, height=0.36, color=c, lw=0)
            for yy, v in zip(y + off, vals):
                if abs(v) >= 2:
                    ax.text(v + (0.4 if v > 0 else -0.4), yy, num(v, "+.1f", lang), va="center",
                            ha="left" if v > 0 else "right", fontsize=6, color=st.INK)
        ax.axvline(0, color="#8a8a8a", lw=0.6)
        ax.set_xlim(-lim, lim)
        ax.set_title(tit, fontsize=8)
        ax.set_xlabel(T["dx"], fontsize=7)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: num(v, "+g", lang) if v else "0"))
        st.panel_letter(ax, "ab"[i])
    sep = "," if lang == "pt" else "."
    labels = [f"{r.p}  ({r.slo.replace('-', '−')} / {r.shi})".replace("0.0", f"0{sep}0") for r in ex.itertuples()]
    axs[0].set_yticks(y, labels)
    axs[0].tick_params(axis="y", labelsize=6.8, labelcolor=st.INK)
    fig.legend(handles=[Patch(fc=DEC_C, label=T["dec"]), Patch(fc=INC_C, label=T["inc"])],
               loc="upper center", bbox_to_anchor=(0.55, 0.0), ncol=2, handlelength=1.2)
    save(fig, "fig5_sensibilidade", lang)
    return ex.iloc[::-1][["p", "lo0", "hi0", "lo20", "hi20"]]


def fig_sens_maps(T, lang):
    z = np.load(GRADES / "sensibilidade_ei_cm30v3_amostra.npz")
    base, alt, idx, ng = z["base"], z["alt"], z["idx"], int(z["ng"])
    lat_all, lon_all, *_ = load_grid(str(NPZ30_V3))
    lat_s, lon_s = lat_all[idx[:ng]], lon_all[idx[:ng]]
    tab = pd.read_csv(TAB / "sensibilidade_parametros.csv")
    tab = tab[tab.parametro != "(base)"].reset_index(drop=True)
    full = pd.read_csv(GRADES / "ei_america_sul_cm30v3_CU24.csv")
    _, nn = cKDTree(np.column_stack([lat_s, lon_s])).query(np.column_stack([full.lat.values, full.lon.values]))

    panels = []
    for k in ("DV2", "DV0", "HWS"):
        rows = tab.index[tab.parametro == k]
        for i in (rows[0], rows[-1]):
            panels.append((k, tab.passo[i], tab.valor[i], alt[i][:ng] - base[:ng]))
    vmax = 20

    fig, axs = plt.subplots(2, 3, figsize=(7.0, 6.6), gridspec_kw=dict(wspace=0.05, hspace=0.18))
    for j, (k, step, val, d) in enumerate(panels):
        ax = axs[j % 2, j // 2]
        land = st.base(ax, BBOX_SA, grid_step=20)
        img, ext = st.raster(full.lat.values, full.lon.values, d[nn], BBOX_SA, STEP)
        im = st.overlay(ax, land, img, ext, cmap=DIFF_CMAP, vmin=-vmax, vmax=vmax)
        ax.set_title(f"{k} {step.replace('-', '−')}  ·  {num(val, 'g', lang)}", fontsize=7.5)
        st.panel_letter(ax, "abcdef"[(j % 2) * 3 + j // 2])
        ax.tick_params(labelleft=j < 2, labelbottom=j % 2 == 1)
    cb = colorbar(fig, im, axs, T["diff"], lang, pad=0.06, ticks=[-20, -10, 0, 10, 20])
    cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: ("≤ " if v == -20 else "≥ " if v == 20 else "") + num(v, "+g" if v else "g", lang)))
    save(fig, "fig6_sensibilidade_mapas", lang)


def fig_validation(T, lang, thr):
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    val = occ[occ.conjunto == "validacao"].reset_index(drop=True)
    cx = pd.read_csv(GRADES / "ei_america_sul_cm30v3_CU24.csv")
    en = pd.read_csv(GRADES / "ensemble_cm30v3.csv")
    _, icx = cKDTree(np.column_stack([cx.lat, cx.lon])).query(np.column_stack([val.lat, val.lon]))
    _, ien = cKDTree(np.column_stack([en.lat, en.lon])).query(np.column_stack([val.lat, val.lon]))
    hit_cx = cx.EI.values[icx] > 0
    hit_en = en.prob_ensemble.values[ien] >= thr

    m = (cx.lon >= BBOX_VAL[0] - 1) & (cx.lon <= BBOX_VAL[2] + 1) & (cx.lat >= BBOX_VAL[1] - 1) & (cx.lat <= BBOX_VAL[3] + 1)
    me = (en.lon >= BBOX_VAL[0] - 1) & (en.lon <= BBOX_VAL[2] + 1) & (en.lat >= BBOX_VAL[1] - 1) & (en.lat <= BBOX_VAL[3] + 1)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(wspace=0.05))
    st.ei_map(a1, cx.lat[m].values, cx.lon[m].values, cx.EI[m].values, BBOX_VAL, STEP, grid_step=5)
    land = st.base(a2, BBOX_VAL, grid_step=5)
    img, ext = st.raster(en.lat[me].values, en.lon[me].values, en.prob_ensemble[me].values, BBOX_VAL, STEP)
    im = st.overlay(a2, land, img, ext, cmap=st.PROB_CMAP, vmin=0, vmax=1)
    a2.contour(np.nan_to_num(img), levels=[thr], extent=ext, origin="lower", colors="#d0503a", linewidths=0.8, zorder=6)
    a2.tick_params(labelleft=False)
    a2.set_xticks([-75, -70, -65, -60])

    for ax, hits, tit, letter in ((a1, hit_cx, T["climex"], "a"), (a2, hit_en, T["ens"], "b")):
        ax.scatter(val.lon[hits], val.lat[hits], s=46, marker="^", c=VAL_C, edgecolors="white", linewidths=0.7, zorder=8)
        ax.scatter(val.lon[~hits], val.lat[~hits], s=46, marker="^", facecolors="white", edgecolors=VAL_C, linewidths=1.2, zorder=8)
        ax.set_title(f"{tit}  ·  {hits.sum()}/{len(val)}", fontsize=8)
        for name, (x, yy) in {"Colômbia": (-74.6, 6.6), "Venezuela": (-66.5, 7.2), "Curaçao": (-68.9, 13.0)}.items():
            ax.text(x, yy, T["countries"][name], fontsize=6.3, color=st.MUTED, ha="center", style="italic", zorder=9)
        ax.annotate("Bogotá", (-74.107, 4.65), xytext=(5, -2), textcoords="offset points", fontsize=6, color=st.INK, zorder=9)
        st.panel_letter(ax, letter)

    cax = a2.inset_axes([1.03, 0.15, 0.03, 0.7])
    cb = fig.colorbar(im, cax=cax)
    cb.outline.set_visible(False)
    cb.ax.tick_params(size=0, labelsize=6.3)
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: num(v, ".1f", lang)))
    handles = st.ei_handles(lang) + [
        Line2D([], [], marker="^", ls="", mfc=VAL_C, mec="white", ms=6.5, label=T["hit"]),
        Line2D([], [], marker="^", ls="", mfc="white", mec=VAL_C, mew=1.2, ms=6.5, label=T["miss"]),
        Line2D([], [], color="#d0503a", lw=1, label=f"{T['thr']} = {num(thr, '.3f', lang)}"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.04), ncol=4, handlelength=1.2,
               columnspacing=1.2, fontsize=6.5)
    save(fig, "fig_validacao_regiao", lang)
    return val.assign(climex=hit_cx, ensemble=hit_en)[["pais", "lat", "lon", "year", "climex", "ensemble"]]


def fig_importance(T, lang):
    d = pd.read_csv(TAB / "ensemble_variaveis.csv")
    d = d[d.algorithm.isin(ALG_C)]
    piv = d.pivot(index="variable", columns="algorithm", values="delta_auc")
    piv["mean"] = piv[list(ALG_C)].mean(axis=1)
    piv = piv.sort_values("mean")
    y = np.arange(len(piv))

    fig, ax = plt.subplots(figsize=(4.6, 2.9))
    clean_axes(ax)
    ax.hlines(y, 0, piv["mean"], color="#cfcfcf", lw=2.2, zorder=1)
    for off, (alg, c) in zip((0.24, 0.08, -0.08, -0.24), ALG_C.items()):
        ax.scatter(piv[alg], y + off, s=22, color=c, edgecolors="white", linewidths=0.5, zorder=3, label=alg)
    ax.scatter(piv["mean"], y, s=60, marker="D", color=st.INK, edgecolors="white", linewidths=0.8, zorder=4, label=T["mean"])
    for yy, v in zip(y, piv["mean"]):
        ax.text(v, yy + 0.34, num(v, ".3f", lang), ha="center", va="bottom", fontsize=6, color=st.INK)
    ax.set_yticks(y, [f"{v} · {T['vars'][v]}" for v in piv.index])
    ax.tick_params(axis="y", labelcolor=st.INK)
    ax.set_xlim(-0.005, piv[list(ALG_C)].max().max() * 1.08)
    ax.set_ylim(-0.6, len(piv) - 0.3)
    ax.set_xlabel(T["imp"], fontsize=7)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: num(v, ".2f", lang)))
    ax.legend(loc="lower right", fontsize=6.5, handletextpad=0.3, frameon=True, facecolor="white", edgecolor="none", framealpha=0.9)
    save(fig, "fig_ensemble_importancia", lang)
    return piv


def fig_future(T, lang, thr):
    files = {"cur": "ensemble_cm30v3.csv", "acc": "ensemble_cmip6_ssp245_consenso.csv", "cnr": "ensemble_cmip6_ssp585_consenso.csv"}
    shares = {}
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 4.0), gridspec_kw=dict(wspace=0.08))
    for i, (ax, (k, f)) in enumerate(zip(axs, files.items())):
        e = pd.read_csv(GRADES / f).rename(columns={"prob_media": "prob_ensemble"})
        area = st.cell_area(e.lat.values, STEP)
        share = 100 * area[e.prob_ensemble.values >= thr].sum() / area.sum()
        shares[k] = share
        land = st.base(ax, BBOX_SA)
        img, ext = st.raster(e.lat.values, e.lon.values, e.prob_ensemble.values, BBOX_SA, STEP)
        im = st.overlay(ax, land, img, ext, states=True, bbox=BBOX_SA, cmap=st.PROB_CMAP, vmin=0, vmax=1)
        ax.contour(np.nan_to_num(img), levels=[thr], extent=ext, origin="lower", colors="#d0503a", linewidths=0.7, zorder=6)
        ax.set_title(f"{T[k]}\n{num(share, '.1f', lang)}% {T['above']}", fontsize=7.5)
        st.panel_letter(ax, "abc"[i])
        if i:
            ax.tick_params(labelleft=False)
    cb = colorbar(fig, im, axs, T["prob"], lang, pad=0.07)
    cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: num(v, ".1f", lang)))
    axs[0].legend(handles=[Line2D([], [], color="#d0503a", lw=1, label=f"{T['thr']} = {num(thr, '.3f', lang)}")],
                  loc="lower left", fontsize=6.5, frameon=True, facecolor="white", edgecolor="none", framealpha=0.88)
    save(fig, "fig_ensemble_futuro", lang)
    return shares


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lang", choices=["pt", "en"], default="pt")
    lang = ap.parse_args().lang
    T = TXT[lang]
    st.setup()
    thr = float(pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm").loc["Ensemble", "threshold"])

    top = fig_tornado(T, lang)
    print(top.head(6).round(1).to_string(index=False))
    fig_sens_maps(T, lang)
    print(fig_validation(T, lang, thr).to_string(index=False))
    print(fig_importance(T, lang).round(3).to_string())
    print({k: round(v, 2) for k, v in fig_future(T, lang, thr).items()})


if __name__ == "__main__":
    main()
