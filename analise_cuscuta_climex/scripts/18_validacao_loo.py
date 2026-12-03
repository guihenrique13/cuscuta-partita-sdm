"""Leave-one-cell-out (jackknife) sensitivity of the independent-validation
comparison between CLIMEX and the ensemble.

The 11 independent records fall in 10 grid cells (0.5 deg). For each cell
removed, the remaining 9 cells are evaluated with exactly the same metric
functions used in 14_avaliacao_comparativa.py / 16_mess_bootstrap.py
(AUC_area, continuous Boyce on ranks, sensitivity at each model's own
threshold, max TSS against the same 5000 area-weighted pseudo-absences), and
the difference ensemble - CLIMEX is recorded.

Note: with only 9 presence cells the Boyce index (Spearman over 101 moving
windows of width 0.1) is computed from very few presences per window and is
unstable; interpret its jackknife range with care.

Outputs: tabelas/validacao_loo.csv, artigo/tab_validacao_loo.tex

Usage:
    python 18_validacao_loo.py
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import estilo_mapas as st  # noqa: E402
from climex_lote import ROOT  # noqa: E402


def _mod(name, file):
    spec = importlib.util.spec_from_file_location(name, AQUI / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


av = _mod("avaliacao", "14_avaliacao_comparativa.py")

BASE = ROOT / "analise_cuscuta_climex"
GRADES, TAB, DADOS, ART = BASE / "dados/grades", BASE / "tabelas", BASE / "dados", BASE / "artigo"
STEP = 0.5
METRICS = ["auc_area", "boyce", "sens", "tss_max"]


def load():
    cx = pd.read_csv(GRADES / "ei_america_sul_cm30v3_CU24.csv")
    en = pd.read_csv(GRADES / "ensemble_cm30v3.csv")
    for d in (cx, en):
        d["k"] = list(zip(d.lat.round(3), d.lon.round(3)))
    m = cx[["k", "lat", "lon", "EI"]].merge(en[["k", "prob_ensemble"]], on="k").dropna()
    area = st.cell_area(m.lat.values, STEP)
    thr = float(pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm").loc["Ensemble", "threshold"])
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    tree = cKDTree(m[["lat", "lon"]].values)
    _, ic = tree.query(occ[occ.conjunto == "calibracao"][["lat", "lon"]].values)
    val = occ[occ.conjunto == "validacao"].copy()
    _, ivr = tree.query(val[["lat", "lon"]].values)
    val["cell"] = ivr
    ic, iv = np.unique(ic), np.unique(ivr)
    # same pseudo-absence draw as scripts 14 and 16
    rng = np.random.default_rng(av.SEED)
    pool = np.setdiff1d(np.arange(len(m)), np.r_[ic, iv])
    absent = rng.choice(pool, size=min(5000, len(pool)), replace=False, p=area[pool] / area[pool].sum())
    return m, area, thr, val, iv, absent


def main():
    m, area, thr, val, iv, absent = load()
    scores = {"CLIMEX": (m.EI.values, 1e-9), "Ensemble": (m.prob_ensemble.values, thr)}

    def metrics(score, op_thr, idx):
        fr, se = av.area_curve(score, area, idx)
        return dict(auc_area=av.auc_area(fr, se), boyce=av.boyce(score, area, idx),
                    sens=av.tss_at(score, idx, absent, op_thr)[1],
                    tss_max=av.best_tss(score, idx, absent)[0])

    def row(label, idx, extra):
        r = dict(extra, removida=label, n_celulas=len(idx))
        for mod, (s, t) in scores.items():
            for k, v in metrics(s, t, idx).items():
                r[f"{k}_{mod.lower()}"] = v
        for k in METRICS:
            r[f"dif_{k}"] = r[f"{k}_ensemble"] - r[f"{k}_climex"]
        return r

    rows = [row("nenhuma (completo)", iv, dict(pais="", localidades="", n_registros=len(val),
                                               lat=np.nan, lon=np.nan, ei=np.nan, prob=np.nan))]
    for c in iv:
        recs = val[val.cell == c]
        loc = "; ".join(f"{l} ({int(y)})" if isinstance(l, str) else f"s/ localidade ({int(y)})"
                        for l, y in zip(recs.locality, recs.year))
        rows.append(row(f"celula_{c}", iv[iv != c], dict(
            pais="/".join(dict.fromkeys(recs.pais)), localidades=loc, n_registros=len(recs),
            lat=round(m.lat.values[c], 2), lon=round(m.lon.values[c], 2),
            ei=float(m.EI.values[c]), prob=float(m.prob_ensemble.values[c]))))
    t = pd.DataFrame(rows)
    t.round(4).to_csv(TAB / "validacao_loo.csv", index=False)

    full, jk = t.iloc[0], t.iloc[1:]
    pd.set_option("display.width", 250)
    cols = ["pais", "lat", "lon", "ei", "prob"] + [c for c in t.columns if c.endswith(("_climex", "_ensemble")) or c.startswith("dif_")]
    print(t[cols].round(3).to_string())
    print("\nSummary over the 10 removals (min / max, sign flips, most influential):")
    for k in METRICS:
        d = jk[f"dif_{k}"]
        infl = (d - full[f"dif_{k}"]).abs().idxmax()
        print(f"{k:9s} CLIMEX {jk[f'{k}_climex'].min():.3f}-{jk[f'{k}_climex'].max():.3f} | "
              f"Ens {jk[f'{k}_ensemble'].min():.3f}-{jk[f'{k}_ensemble'].max():.3f} | "
              f"dif full {full[f'dif_{k}']:.3f}, {d.min():.3f}-{d.max():.3f}, "
              f"n(dif<=0)={(d <= 0).sum()} n(sign flip)={(np.sign(d) != np.sign(full[f'dif_{k}'])).sum()} | "
              f"most infl: {t.loc[infl, 'pais']} ({t.loc[infl, 'lat']}, {t.loc[infl, 'lon']}) dif={d[infl]:.3f}")

    # LaTeX table (Portuguese, decimal comma)
    f = lambda v: f"{v:.2f}".replace(".", ",").replace("-", "$-$")  # noqa: E731
    lines = [r"\begin{table}[!htbp]", r"\centering", r"\small", r"\setlength{\tabcolsep}{3.5pt}",
             r"\caption{Análise \textit{leave-one-cell-out} da validação independente (10 células, 11 registros). "
             r"Cada linha remove uma célula e recalcula as métricas com as nove restantes. "
             r"AUC$_{\text{área}}$ e índice de Boyce contínuo (sobre postos); "
             r"CLX = CLIMEX; Ens = ensemble; $\Delta$ = Ens $-$ CLX. Sensibilidade no limiar próprio de cada modelo "
             r"(CLIMEX: $\EI > 0$; ensemble: máximo TSS). "
             r"O índice de Boyce com nove presenças é instável e deve ser lido com cautela.}",
             r"\label{tab:validacao_loo}",
             r"\begin{tabular}{lrrrrrrrrr}", r"\toprule",
             r" & \multicolumn{3}{c}{AUC$_{\text{área}}$} & \multicolumn{3}{c}{Boyce} & \multicolumn{3}{c}{Sensibilidade} \\",
             r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}",
             r"Célula removida & CLX & Ens & $\Delta$ & CLX & Ens & $\Delta$ & CLX & Ens & $\Delta$ \\",
             r"\midrule"]

    def cells(r):
        return " & ".join(
            x for k in ("auc_area", "boyce", "sens")
            for x in (f(r[f"{k}_climex"]), f(r[f"{k}_ensemble"]), f(r[f"dif_{k}"])))

    lines.append(r"Nenhuma (completo) & " + cells(full) + r" \\")
    lines.append(r"\midrule")
    for _, r in jk.iterrows():
        lab = f"{r.pais} ({f(r.lat)}; {f(r.lon)})"
        if r.n_registros > 1:
            lab += r"$^{a}$"
        lines.append(lab + " & " + cells(r) + r" \\")
    lines.append(r"\midrule")
    for nome, fn in (("Mínimo", "min"), ("Máximo", "max")):
        lines.append(nome + " & " + " & ".join(
            f(getattr(jk[f"{k}_{s}" if s != "dif" else f"dif_{k}"], fn)())
            for k in ("auc_area", "boyce", "sens") for s in ("climex", "ensemble", "dif")) + r" \\")
    lines.append(r"$\Delta \leq 0$" + "".join(
        f" & & & {int((jk[f'dif_{k}'] <= 0).sum())}/10" for k in ("auc_area", "boyce", "sens")) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}",
              r"\par\smallskip{\footnotesize $^{a}$Célula com dois registros. "
              r"Coordenadas do centro da célula (lat; lon).}",
              r"\end{table}"]
    ART.mkdir(exist_ok=True)
    (ART / "tab_validacao_loo.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", ART / "tab_validacao_loo.tex")


if __name__ == "__main__":
    main()
