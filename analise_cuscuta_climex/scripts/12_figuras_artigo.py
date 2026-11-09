"""Article figures (maps + scatter) from existing grid CSVs, modern style.

Uses CU_24 CLIMEX grids (CM30 V3 baseline and CMIP6 2041-2060 five-GCM consensus
for SSP2-4.5 and SSP5-8.5, from 15_cenarios_cmip6.py)
and ensemble predictions. Run after 10_ensemble_sdm.py and 11_comparacao.py,
since those scripts also write some of these filenames in the older style.

Usage:
    python 12_figuras_artigo.py            # Portuguese labels
    python 12_figuras_artigo.py --lang en  # English labels, files suffixed _en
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
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))

import estilo_mapas as st  # noqa: E402
from climex_lote import ROOT  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
FIG, GRADES, DADOS, TAB = BASE / "figuras", BASE / "dados/grades", BASE / "dados", BASE / "tabelas"

BBOX_SA = (-82, -56, -34, 13)
BBOX_WORLD = (-180, -58, 180, 80)
STEP = 0.5

TXT = {
    "pt": dict(
        cal="Calibração", val="Validação", cur="Clima atual\n1981–2010",
        acc="SSP2-4.5 · 2041–2060\nconsenso de 5 GCMs", cnr="SSP5-8.5 · 2041–2060\nconsenso de 5 GCMs",
        stress=["Estresse de frio (CS)", "Estresse de calor (HS)", "Estresse de seca (DS)", "Estresse úmido (WS)"],
        stress_cb="Índice de estresse anual (100 = letal)",
        change=["Adequado: atual e futuro", "Perda (≥ 3 de 5 GCMs)", "Ganho (≥ 3 de 5 GCMs)", "Ganho (1–2 GCMs)", "Inadequado em todos"],
        agree=["Ambos inadequados", "Ambos adequados", "Apenas CLIMEX", "Apenas ensemble"],
        agree_pct="concordância", prob="Probabilidade de adequabilidade (ensemble)",
        thr="Limiar TSS", climex_t="CLIMEX · Índice Ecoclimático", ens_t="Ensemble\nponderado (TSS)",
        excl="TSS = 0,70", ei_ax="Índice Ecoclimático (EI)", prob_ax="Probabilidade (ensemble)",
        ensemble="Ensemble",
    ),
    "en": dict(
        cal="Calibration", val="Validation", cur="Current climate\n1981–2010",
        acc="SSP2-4.5 · 2041–2060\nfive-GCM consensus", cnr="SSP5-8.5 · 2041–2060\nfive-GCM consensus",
        stress=["Cold stress (CS)", "Heat stress (HS)", "Dry stress (DS)", "Wet stress (WS)"],
        stress_cb="Annual stress index (100 = lethal)",
        change=["Suitable: current and future", "Loss (≥ 3 of 5 GCMs)", "Gain (≥ 3 of 5 GCMs)", "Gain (1–2 GCMs)", "Unsuitable in all"],
        agree=["Both unsuitable", "Both suitable", "CLIMEX only", "Ensemble only"],
        agree_pct="agreement", prob="Suitability probability (ensemble)",
        thr="TSS threshold", climex_t="CLIMEX · Ecoclimatic Index", ens_t="TSS-weighted\nensemble",
        excl="TSS = 0.70", ei_ax="Ecoclimatic Index (EI)", prob_ax="Ensemble probability",
        ensemble="Ensemble",
    ),
}


def grid(name):
    df = pd.read_csv(GRADES / name)
    df["_lat"], df["_lon"] = df.lat.round(3), df.lon.round(3)
    return df


def save(fig, name, lang):
    out = FIG / (f"{name}.png" if lang == "pt" else f"{name}_en.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"  {out.name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lang", choices=["pt", "en"], default="pt")
    lang = ap.parse_args().lang
    T = TXT[lang]
    st.setup()

    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    cal, val = occ[occ.conjunto == "calibracao"], occ[occ.conjunto == "validacao"]
    thr = pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm").loc["Ensemble", "threshold"]

    def points(ax, s=7):
        ax.scatter(cal.lon, cal.lat, s=s, c="#111111", edgecolors="white", linewidths=0.35, zorder=7)
        ax.scatter(val.lon, val.lat, s=s * 3, marker="^", c="#6a1b9a", edgecolors="white",
                   linewidths=0.5, zorder=8)

    pt_handles = [
        Line2D([], [], marker="o", ls="", mfc="#111111", mec="white", ms=4.5, label=f"{T['cal']} (n = {len(cal)})"),
        Line2D([], [], marker="^", ls="", mfc="#6a1b9a", mec="white", ms=6, label=f"{T['val']} (n = {len(val)})"),
    ]

    sa = {
        "cur": grid("ei_america_sul_cm30v3_CU24.csv"),
        "acc": grid("ei_america_sul_cmip6_ssp245_consenso_CU24.csv").rename(columns={"EI_mediana": "EI"}),
        "cnr": grid("ei_america_sul_cmip6_ssp585_consenso_CU24.csv").rename(columns={"EI_mediana": "EI"}),
    }
    ens = {
        "cur": grid("ensemble_cm30v3.csv"),
        "acc": grid("ensemble_cmip6_ssp245_consenso.csv").rename(columns={"prob_media": "prob_ensemble"}),
        "cnr": grid("ensemble_cmip6_ssp585_consenso.csv").rename(columns={"prob_media": "prob_ensemble"}),
    }

    # Figure 1 — world EI
    g = pd.read_csv(GRADES / "ei_mundo_cm30v3_CU24.csv")
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    st.ei_map(ax, g.lat.values, g.lon.values, g.EI.values, BBOX_WORLD, STEP, grid_step=30)
    points(ax, s=5)
    fig.legend(handles=st.ei_handles(lang) + pt_handles, loc="upper center", ncol=3,
               bbox_to_anchor=(0.5, 0.06), handlelength=1.2, columnspacing=1.4)
    save(fig, "fig1_ei_global", lang)

    # Figure 2 — South America, current + 2 GCMs, with class-share bars
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 4.1), gridspec_kw=dict(wspace=0.08))
    for i, (ax, k) in enumerate(zip(axs, ["cur", "acc", "cnr"])):
        d = sa[k]
        st.ei_map(ax, d.lat.values, d.lon.values, d.EI.values, BBOX_SA, STEP, states=True)
        points(ax)
        ax.set_title(T[k], fontsize=8)
        st.panel_letter(ax, "abc"[i])
        st.class_bar(ax, d.EI.values, st.cell_area(d.lat.values, STEP), lang)
        if i:
            ax.tick_params(labelleft=False)
    fig.legend(handles=st.ei_handles(lang) + pt_handles, loc="upper center", ncol=3,
               bbox_to_anchor=(0.5, 0.06), handlelength=1.2, columnspacing=1.4)
    save(fig, "fig2_ei_sa_scenarios", lang)

    # Figure 3 — annual stress indices
    d = sa["cur"]
    fig, axs = plt.subplots(1, 4, figsize=(7.4, 3.0), gridspec_kw=dict(wspace=0.06))
    for i, (ax, k, name) in enumerate(zip(axs, ["CS", "HS", "DS", "WS"], T["stress"])):
        land = st.base(ax, BBOX_SA, grid_step=20)
        img, ext = st.raster(d.lat.values, d.lon.values, np.clip(d[k].values, 0, 100), BBOX_SA, STEP)
        im = st.overlay(ax, land, np.ma.masked_where(~(img > 0), img), ext,
                        cmap=st.STRESS_CMAP, vmin=0, vmax=100)
        ax.set_title(name, fontsize=7.5)
        st.panel_letter(ax, "abcd"[i])
        if i:
            ax.tick_params(labelleft=False, labelbottom=False)
    cb = fig.colorbar(im, ax=axs, orientation="horizontal", fraction=0.05, pad=0.08, aspect=50, shrink=0.6)
    cb.outline.set_visible(False)
    cb.ax.tick_params(size=0, labelsize=6.5)
    cb.set_label(T["stress_cb"], fontsize=7)
    save(fig, "fig3_stresses_sa", lang)

    # Figure 4 — CLIMEX change under CMIP6 (2041–2060): majority rule over five GCMs
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 4.6), gridspec_kw=dict(wspace=0.06))
    dec = "," if lang == "pt" else "."
    for i, (ax, k) in enumerate(zip(axs, ["acc", "cnr"])):
        m = sa["cur"][["_lat", "_lon", "lat", "EI"]].merge(sa[k][["_lat", "_lon", "n_gcm_EI_pos"]], on=["_lat", "_lon"])
        c, n = m.EI.values > 0, m.n_gcm_EI_pos.values
        cat = np.select([c & (n >= 3), c & (n < 3), ~c & (n >= 3), ~c & (n >= 1)], [0, 1, 2, 3], 4)
        area = st.cell_area(m.lat.values, STEP)
        land = st.base(ax, BBOX_SA)
        img, ext = st.raster(m._lat.values, m._lon.values, cat, BBOX_SA, STEP)
        st.overlay(ax, land, img, ext, states=True, bbox=BBOX_SA,
                   cmap=ListedColormap(st.CHANGE_COLORS), norm=BoundaryNorm(np.arange(-0.5, 5), 5))
        points(ax)
        ax.set_title(T[k], fontsize=8)
        st.panel_letter(ax, "ab"[i])
        if i:
            ax.tick_params(labelleft=False)
        tot = area.sum()
        hs = [Patch(fc=col, ec="none", label=f"{100 * area[cat == j].sum() / tot:.1f}%".replace(".", dec))
              for j, col in enumerate(st.CHANGE_COLORS)]
        ax.legend(handles=hs, loc="lower left", fontsize=6.3, handlelength=1.1,
                  facecolor="white", framealpha=0.88, frameon=True, edgecolor="none")
        print(f"  change {k}: " + ", ".join(f"{T['change'][j]}={100 * area[cat == j].sum() / tot:.1f}" for j in range(5)))
    fig.legend(handles=[Patch(fc=col, ec="none", label=lab) for lab, col in zip(T["change"], st.CHANGE_COLORS)],
               loc="upper center", ncol=3, bbox_to_anchor=(0.5, 0.07), handlelength=1.2, columnspacing=1.2)
    save(fig, "fig4_gcm_agreement", lang)

    # Figure 5 — ensemble: individual algorithms + weighted ensemble
    e = ens["cur"]
    cols = [("prob_maxent", "MaxEnt"), ("prob_rf", "Random Forest"), ("prob_glm", "GLM"),
            ("prob_gbm", "GBM"), ("prob_ensemble", T["ens_t"])]
    fig, axs = plt.subplots(1, 5, figsize=(7.4, 2.7), gridspec_kw=dict(wspace=0.05))
    for i, (ax, (col, title)) in enumerate(zip(axs, cols)):
        land = st.base(ax, BBOX_SA, grid_step=20)
        img, ext = st.raster(e.lat.values, e.lon.values, e[col].values, BBOX_SA, STEP)
        im = st.overlay(ax, land, img, ext, cmap=st.PROB_CMAP, vmin=0, vmax=1)
        ax.set_title(title, fontsize=7, linespacing=1.15, fontweight="semibold" if col == "prob_ensemble" else "normal",
                     color=st.INK)
        st.panel_letter(ax, "abcde"[i])
        if i:
            ax.tick_params(labelleft=False, labelbottom=False)
    cb = fig.colorbar(im, ax=axs, orientation="horizontal", fraction=0.05, pad=0.1, aspect=50, shrink=0.55)
    cb.outline.set_visible(False)
    cb.ax.tick_params(size=0, labelsize=6.5)
    cb.set_label(T["prob"], fontsize=7)
    if lang == "pt":
        cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.1f}".replace(".", ",")))
    save(fig, "fig_ensemble_algorithms", lang)

    # Figure 6 — CLIMEX vs ensemble, current climate
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 4.6), gridspec_kw=dict(wspace=0.06))
    d = sa["cur"]
    st.ei_map(a1, d.lat.values, d.lon.values, d.EI.values, BBOX_SA, STEP, states=True)
    points(a1)
    a1.set_title(T["climex_t"], fontsize=8)
    st.panel_letter(a1, "a")
    a1.legend(handles=st.ei_handles(lang), loc="lower left", fontsize=6.5, handlelength=1.1,
              facecolor="white", framealpha=0.88, frameon=True, edgecolor="none")
    land = st.base(a2, BBOX_SA)
    img, ext = st.raster(e.lat.values, e.lon.values, e.prob_ensemble.values, BBOX_SA, STEP)
    im = st.overlay(a2, land, img, ext, states=True, bbox=BBOX_SA, cmap=st.PROB_CMAP, vmin=0, vmax=1)
    cs = a2.contour(np.nan_to_num(img), levels=[thr], extent=ext, origin="lower",
                    colors="#d0503a", linewidths=0.7, zorder=6)
    points(a2)
    a2.tick_params(labelleft=False)
    a2.set_title(T["ens_t"], fontsize=8)
    st.panel_letter(a2, "b")
    a2.legend(handles=[Line2D([], [], color="#d0503a", lw=1, label=f"{T['thr']} = {thr:.3f}".replace(".", "," if lang == "pt" else "."))],
              loc="lower left", fontsize=6.5, facecolor="white", framealpha=0.88, frameon=True, edgecolor="none")
    cax = a2.inset_axes([1.03, 0.25, 0.035, 0.5])
    cb = fig.colorbar(im, cax=cax)
    cb.outline.set_visible(False)
    cb.ax.tick_params(size=0, labelsize=6.5)
    cb.set_label(T["prob_ax"], fontsize=7)
    if lang == "pt":
        cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.1f}".replace(".", ",")))
    save(fig, "fig_comparison_current", lang)

    # Figure 7 — agreement CLIMEX × ensemble, three scenarios
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.9), gridspec_kw=dict(wspace=0.08))
    for i, (ax, k) in enumerate(zip(axs, ["cur", "acc", "cnr"])):
        mm = sa[k][["_lat", "_lon", "EI"]].merge(ens[k][["_lat", "_lon", "prob_ensemble"]], on=["_lat", "_lon"])
        es, en = mm.EI.values > 0, mm.prob_ensemble.values >= thr
        ag = np.select([es & en, es & ~en, ~es & en], [1, 2, 3], 0)
        land = st.base(ax, BBOX_SA)
        img, ext = st.raster(mm._lat.values, mm._lon.values, ag, BBOX_SA, STEP)
        st.overlay(ax, land, img, ext, states=True, bbox=BBOX_SA,
                   cmap=ListedColormap(st.AGREE_COLORS), norm=BoundaryNorm(np.arange(-0.5, 4), 4))
        aa = st.cell_area(mm.lat.values if "lat" in mm else mm._lat.values, STEP)
        agr = 100 * aa[(ag == 1) | (ag == 0)].sum() / aa.sum()
        pct = f"{agr:.1f}".replace(".", "," if lang == "pt" else ".")
        ax.set_title(f"{T[k]}\n{pct}% {T['agree_pct']}", fontsize=7.5)
        st.panel_letter(ax, "abc"[i])
        if i:
            ax.tick_params(labelleft=False)
    order = [1, 2, 3, 0]
    fig.legend(handles=[Patch(fc=st.AGREE_COLORS[j], ec="none", label=T["agree"][j]) for j in order],
               loc="upper center", ncol=4, bbox_to_anchor=(0.5, 0.08), handlelength=1.2)
    save(fig, "fig_agreement_all_scenarios", lang)

    # Figure 8 — EI vs ensemble probability at occurrences
    cur = sa["cur"][["_lat", "_lon", "lat", "lon", "EI"]].merge(
        ens["cur"][["_lat", "_lon", "prob_ensemble"]], on=["_lat", "_lon"])
    tree = cKDTree(np.column_stack([cur.lat.values, cur.lon.values]))
    _, ic = tree.query(np.column_stack([cal.lat.values, cal.lon.values]))
    _, iv = tree.query(np.column_stack([val.lat.values, val.lon.values]))
    rho, p = spearmanr(cur.EI.values[ic], cur.prob_ensemble.values[ic])
    fig, ax = plt.subplots(figsize=(3.6, 3.2))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(True, color="#ececec", lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=7, size=3, color="#b9b9b9")
    ax.axhline(thr, color="#d0503a", ls=(0, (4, 3)), lw=0.8)
    ax.axvspan(-2, 0, color="#d6d3ca", alpha=0.5, lw=0)
    ax.scatter(cur.EI.values[ic], cur.prob_ensemble.values[ic], s=18, c="#0b7fb0", alpha=0.75,
               edgecolors="white", linewidths=0.5, label=f"{T['cal']} (n = {len(cal)})")
    ax.scatter(cur.EI.values[iv], cur.prob_ensemble.values[iv], s=34, marker="^", c="#6a1b9a",
               edgecolors="white", linewidths=0.6, label=f"{T['val']} (n = {len(val)})")
    ax.text(ax.get_xlim()[1], thr, f" {T['thr']}", color="#d0503a", fontsize=6.5, va="bottom", ha="right")
    sep = "," if lang == "pt" else "."
    ax.text(0.02, 0.98, f"Spearman ρ = {rho:.3f}".replace(".", sep) + f"   p = {p:.2f}".replace(".", sep),
            transform=ax.transAxes, fontsize=7, va="top")
    ax.set_xlim(-2, None)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel(T["ei_ax"], fontsize=7.5)
    ax.set_ylabel(T["prob_ax"], fontsize=7.5)
    ax.legend(loc="upper right", fontsize=6.5, bbox_to_anchor=(1, 0.92))
    if lang == "pt":
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.1f}".replace(".", ",")))
    save(fig, "fig_scatter_ei_vs_ensemble", lang)

    print("Done.")


if __name__ == "__main__":
    main()
