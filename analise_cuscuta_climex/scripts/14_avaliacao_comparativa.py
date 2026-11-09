"""Fair comparison of CLIMEX vs. ensemble that does not reward over-prediction.

Sensitivity at each model's own threshold favours the model that predicts the
larger area (CLIMEX EI > 0 covers ~60% of South America, the ensemble ~15%).
This script compares the two on equal footing:

1. Sensitivity vs. proportion of predicted area (omission curves): both scores
   are ranked over the study area and cut at the same area fractions.
   The area under that curve (AUC_area) is 0.5 for a random model.
2. Continuous Boyce index (Hirzel et al. 2006), presence-only, area-weighted.
3. TSS with random pseudo-absences at each model's operating threshold and at
   its best threshold (Yoon & Lee 2023).
4. Spearman correlation EI × ensemble probability over the whole study area,
   within EI > 0 cells, and at occurrences.

Usage:
    python 14_avaliacao_comparativa.py [--lang en]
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
from matplotlib.ticker import FuncFormatter  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import estilo_mapas as st  # noqa: E402
from climex_lote import ROOT  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
GRADES, DADOS, TAB, FIG = BASE / "dados/grades", BASE / "dados", BASE / "tabelas", BASE / "figuras"
STEP = 0.5
SEED = 42
FRACS = [0.05, 0.10, 0.20, 0.30, 0.40, 0.60]


def area_curve(score, area, idx):
    """Sensitivity at every predicted-area fraction; ties are resolved conservatively
    (a tied block of cells is either entirely in or out)."""
    order = np.argsort(-score, kind="stable")
    s_sorted = score[order]
    cum = np.cumsum(area[order]) / area.sum()
    # last position of each tie block
    ends = np.r_[np.nonzero(np.diff(s_sorted))[0], len(s_sorted) - 1]
    frac_at = cum[ends]
    thr_at = s_sorted[ends]
    occ_s = score[idx]
    sens = np.array([(occ_s >= t).mean() for t in thr_at])
    return np.r_[0, frac_at], np.r_[0, sens]


def sens_at(fr, se, f):
    """Sensitivity achievable without exceeding area fraction f (step function)."""
    return se[fr <= f + 1e-12].max()


def auc_area(fr, se):
    return np.trapezoid(np.r_[se, 1.0], np.r_[fr, 1.0])


def boyce(score, area, idx, n_win=10, width=0.1):
    """Continuous Boyce index on ranks (scale-free, so EI and probability are comparable)."""
    r = pd.Series(score).rank(pct=True).values
    centres = np.linspace(width / 2, 1 - width / 2, 101)
    pe, oe = [], []
    for c in centres:
        inw = (r >= c - width / 2) & (r <= c + width / 2)
        a = area[inw].sum() / area.sum()
        if a == 0:
            continue
        p = ((r[idx] >= c - width / 2) & (r[idx] <= c + width / 2)).sum() / len(idx)
        pe.append(p / a)
        oe.append(c)
    pe = np.array(pe)
    ok = ~np.isnan(pe)
    return spearmanr(np.array(oe)[ok], pe[ok]).statistic


def tss_at(score, idx_p, idx_a, thr):
    sens = (score[idx_p] >= thr).mean()
    spec = (score[idx_a] < thr).mean()
    return sens + spec - 1, sens, spec


def best_tss(score, idx_p, idx_a):
    cand = np.unique(score[np.r_[idx_p, idx_a]])
    best = max((tss_at(score, idx_p, idx_a, t) + (t,) for t in cand), key=lambda x: x[0])
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lang", choices=["pt", "en"], default="pt")
    lang = ap.parse_args().lang
    dec = "," if lang == "pt" else "."
    st.setup()

    cx = pd.read_csv(GRADES / "ei_america_sul_cm30v3_CU24.csv")
    en = pd.read_csv(GRADES / "ensemble_cm30v3.csv")
    for d in (cx, en):
        d["k"] = list(zip(d.lat.round(3), d.lon.round(3)))
    m = cx[["k", "lat", "lon", "EI"]].merge(en[["k", "prob_ensemble"]], on="k").dropna()
    area = st.cell_area(m.lat.values, STEP)
    ei, pr = m.EI.values, m.prob_ensemble.values
    thr = pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm").loc["Ensemble", "threshold"]

    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    tree = cKDTree(m[["lat", "lon"]].values)
    sets = {}
    for nome, sub in (("calibracao", occ[occ.conjunto == "calibracao"]), ("validacao", occ[occ.conjunto == "validacao"])):
        _, i = tree.query(sub[["lat", "lon"]].values)
        sets[nome] = np.unique(i)
    rng = np.random.default_rng(SEED)
    pool = np.setdiff1d(np.arange(len(m)), np.r_[sets["calibracao"], sets["validacao"]])
    w = area[pool] / area[pool].sum()
    absent = rng.choice(pool, size=min(5000, len(pool)), replace=False, p=w)

    rows, curves = [], {}
    for modelo, score, op_thr in (("CLIMEX", ei, 1e-9), ("Ensemble", pr, thr)):
        for conj, idx in sets.items():
            fr, se = area_curve(score, area, idx)
            curves[(modelo, conj)] = (fr, se)
            t_op, s_op, e_op = tss_at(score, idx, absent, op_thr)
            t_b, s_b, e_b, thr_b = best_tss(score, idx, absent)
            row = dict(modelo=modelo, conjunto=conj, n_celulas=len(idx),
                       area_predita_pct=round(100 * area[score >= op_thr].sum() / area.sum(), 1),
                       sens_limiar_proprio=round(s_op, 3), auc_area=round(auc_area(fr, se), 3),
                       boyce=round(boyce(score, area, idx), 3),
                       tss_limiar_proprio=round(t_op, 3), espec_limiar_proprio=round(e_op, 3),
                       tss_max=round(t_b, 3), limiar_tss_max=round(thr_b, 4))
            for f in FRACS:
                row[f"sens_area_{int(f * 100)}"] = round(sens_at(fr, se, f), 3)
            rows.append(row)
    tab = pd.DataFrame(rows)
    tab.to_csv(TAB / "avaliacao_comparativa.csv", index=False)

    rho_all = spearmanr(ei, pr)
    pos = ei > 0
    rho_pos = spearmanr(ei[pos], pr[pos])
    rho_occ = spearmanr(ei[sets["calibracao"]], pr[sets["calibracao"]])
    q = pd.DataFrame([
        dict(recorte="area_estudo", n=len(ei), rho=rho_all.statistic, p=rho_all.pvalue),
        dict(recorte="celulas_EI_maior_0", n=int(pos.sum()), rho=rho_pos.statistic, p=rho_pos.pvalue),
        dict(recorte="ocorrencias_calibracao", n=len(sets["calibracao"]), rho=rho_occ.statistic, p=rho_occ.pvalue),
    ]).round(4)
    q.to_csv(TAB / "correlacao_climex_ensemble.csv", index=False)
    pd.set_option("display.width", 250)
    print(tab.to_string(index=False))
    print(q.to_string(index=False))

    # Figure: omission curves (sensitivity vs predicted area)
    T = dict(pt=dict(cal="Calibração", val="Validação independente", x="Proporção da área de estudo predita como adequada",
                     y="Sensibilidade", rnd="Modelo aleatório", op="limiar adotado"),
             en=dict(cal="Calibration", val="Independent validation", x="Proportion of study area predicted suitable",
                     y="Sensitivity", rnd="Random model", op="adopted threshold"))[lang]
    cores = {"CLIMEX": "#9e2f24", "Ensemble": "#2a7f9e"}
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True, gridspec_kw=dict(wspace=0.08))
    for ax, conj, letra in zip(axs, ("calibracao", "validacao"), "ab"):
        ax.plot([0, 1], [0, 1], color="#b9b9b9", lw=0.8, ls=(0, (4, 3)), label=T["rnd"])
        for modelo in ("CLIMEX", "Ensemble"):
            fr, se = curves[(modelo, conj)]
            r = tab[(tab.modelo == modelo) & (tab.conjunto == conj)].iloc[0]
            lab = f"{modelo} · AUC$_{{área}}$ = {r.auc_area:.2f}".replace(".", dec) if lang == "pt" else \
                f"{modelo} · AUC$_{{area}}$ = {r.auc_area:.2f}"
            ax.step(fr, se, where="post", color=cores[modelo], lw=1.6, label=lab)
            ax.plot(r.area_predita_pct / 100, r.sens_limiar_proprio, "o", ms=6, mfc=cores[modelo],
                    mec="white", mew=1, zorder=5)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1.03)
        ax.set_title(T["cal" if conj == "calibracao" else "val"] + f" (n = {len(sets[conj])})", fontsize=8)
        ax.set_xlabel(T["x"], fontsize=7)
        ax.grid(True, color="#ececec", lw=0.6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(size=3, color="#b9b9b9")
        fmt = FuncFormatter(lambda v, _: f"{v:.1f}".replace(".", dec))
        ax.xaxis.set_major_formatter(fmt)
        ax.yaxis.set_major_formatter(fmt)
        ax.legend(loc="lower right", fontsize=6.3)
        ax.text(0.02, 0.98, letra, transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")
    axs[0].set_ylabel(T["y"], fontsize=7.5)
    axs[1].text(0.98, 0.32, f"● = {T['op']}", transform=axs[1].transAxes, fontsize=6.3, ha="right",
                color=st.MUTED)
    out = FIG / ("fig_curvas_omissao.png" if lang == "pt" else "fig_curvas_omissao_en.png")
    fig.savefig(out)
    plt.close(fig)
    print(out.name)


if __name__ == "__main__":
    main()
