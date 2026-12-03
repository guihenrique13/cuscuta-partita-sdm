"""Avaliação aninhada (nested spatial-block CV) do ensemble correlativo de Cuscuta partita.

Responde ao revisor: no script 10, os limiares (máximo TSS) e os pesos do ensemble
(TSS médio por partição, exclusão TSS < 0,4) são escolhidos sobre as mesmas predições
fora da amostra usadas para reportar o desempenho. Aqui:

  laço externo = as mesmas 4 partições de blocos espaciais de 5° do script 10;
  para cada partição externo k, usando APENAS as 3 partições de treino:
    - validação cruzada interna em blocos (cada uma das 3 partições de treino é
      retida uma vez, mesmos blocos de 5°) -> predições OOF internas;
    - TSS interno por algoritmo -> pesos e regra de exclusão;
    - limiar de máximo TSS por algoritmo e para o ensemble nas OOF internas;
    - ajuste dos modelos nas 3 partições de treino, predição da partição k;
    - AUC (sem limiar) e TSS/sens./espec. no limiar escolhido internamente.

Também: (i) reprodução exata das métricas do script 10 (AUC 0,916; TSS 0,790);
(ii) sensibilidade de hiperparâmetros avaliada no laço interno (e no externo).

Preparação de dados (variáveis, presenças, background por grupo-alvo, blocos, sementes)
idêntica ao script 10, importando suas funções.

Uso:
    python 19_ensemble_aninhado.py            # aninhado + hiperparâmetros
    python 19_ensemble_aninhado.py --sem-hp   # só aninhado
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.spatial import cKDTree
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

import elapid

warnings.filterwarnings("ignore")
HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
_spec = importlib.util.spec_from_file_location("ens10", HERE / "10_ensemble_sdm.py")
ens10 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ens10)

from climex_lote import NPZ30_V3, ROOT, bbox_idx, load_grid  # noqa: E402

SEED, N_FOLDS, BBOX = ens10.SEED, ens10.N_FOLDS, ens10.BBOX
best_tss = ens10.best_tss
TAB = ens10.TAB
ART = ens10.BASE / "artigo"
ALGOS = ["MaxEnt", "RF", "GLM", "GBM"]

# configuração usada no script 10 (padrão) e grade de sensibilidade
DEFAULT = {
    "MaxEnt": {"beta": 2},
    "RF": {"min_samples_leaf": 1, "max_features": "sqrt"},
    "GLM": {"C": 1.0},
    "GBM": {"max_depth": 5, "learning_rate": 0.1},
}
GRID = {
    "MaxEnt": [{"beta": b} for b in (1, 2, 3, 5)],
    "RF": [{"min_samples_leaf": l, "max_features": f} for l in (1, 5) for f in ("sqrt", 0.5)],
    "GLM": [{"C": c} for c in (0.1, 1.0, 10.0)],
    "GBM": [{"max_depth": d, "learning_rate": lr} for d in (3, 5) for lr in (0.05, 0.1)],
}


# ─── dados: idêntico ao script 10 (passos 1-5, apenas clima atual) ──────────
def prepara_dados(n_bg_req=10_000):
    rng = np.random.default_rng(SEED)
    idx = bbox_idx(NPZ30_V3, BBOX)
    lat_all, lon_all, tmin, tmax, rain = load_grid(str(NPZ30_V3))
    lat, lon = lat_all[idx], lon_all[idx]
    B = ens10.bioclim(tmin[idx], tmax[idx], rain[idx])
    ok = B.notna().all(axis=1).values
    VARS = ens10.escolhe_vars(B[ok])
    X = B[VARS].values

    cal = pd.read_csv(ens10.DADOS / "ocorrencias_calibracao.csv")
    tree = cKDTree(np.column_stack([lat, lon]))

    def get_cells(lats, lons, max_dist=0.35):
        dist, i = tree.query(np.column_stack([lats, lons]))
        mask = (dist <= max_dist) & ok[i]
        return np.unique(i[mask])

    pres_cells = get_cells(cal.lat.values, cal.lon.values)
    master = pd.read_csv(ROOT / "data/processed/cuscuta_dados_geral_regularizado.csv").dropna(subset=["lat", "lon"])
    tg_cells = get_cells(master.lat.values, master.lon.values)
    w = np.cos(np.radians(lat)) * ok.astype(float)
    for c in tg_cells:
        if c < len(w):
            w[c] += 0.5
    w[pres_cells] = 0
    w = w / w.sum()
    n_bg = min(n_bg_req, int((w > 0).sum() * 0.8))
    bg_cells = rng.choice(len(lat), size=n_bg, replace=False, p=w)

    folds_all, _, _ = ens10.spatial_blocks(lat, lon)
    Xp, Xb = X[pres_cells], X[bg_cells]
    Xa = np.vstack([Xp, Xb])
    y = np.r_[np.ones(len(Xp)), np.zeros(len(Xb))]
    f = np.r_[folds_all[pres_cells], folds_all[bg_cells]]
    return Xa, y, f, VARS


# ─── modelos ────────────────────────────────────────────────────────────────
def fit_predict(algo, hp, Xtr, ytr, Xte, scaler_X=None):
    """Ajusta e prediz. scaler_X: dados para ajustar o StandardScaler (padrão = Xtr)."""
    if algo == "MaxEnt":
        m = elapid.MaxentModel(feature_types=["linear", "quadratic", "hinge"],
                               beta_multiplier=hp["beta"], transform="cloglog",
                               n_cpus=1, random_state=SEED)
        m.fit(Xtr, ytr)
        return m.predict(Xte)
    sc = StandardScaler().fit(Xtr if scaler_X is None else scaler_X)
    if algo == "RF":
        m = RandomForestClassifier(n_estimators=500, max_depth=None, random_state=SEED, n_jobs=1,
                                   min_samples_leaf=hp["min_samples_leaf"], max_features=hp["max_features"])
    elif algo == "GLM":
        m = LogisticRegression(max_iter=1000, random_state=SEED, C=hp["C"])
    else:
        m = GradientBoostingClassifier(n_estimators=200, random_state=SEED,
                                       max_depth=hp["max_depth"], learning_rate=hp["learning_rate"])
    m.fit(sc.transform(Xtr), ytr)
    return m.predict_proba(sc.transform(Xte))[:, 1]


def metr_thr(y, p, thr):
    """Sens., espec. e TSS num limiar fixo (classe positiva: p >= thr, como roc_curve)."""
    pos = p >= thr
    sens = pos[y == 1].mean()
    spec = (~pos[y == 0]).mean()
    return sens + spec - 1, sens, spec


def cv_oof(algo, hp, X, y, f, fold_ids, scaler_all=None):
    """CV em blocos sobre as partições fold_ids; devolve OOF e TSS/AUC por partição."""
    oof = np.full(len(y), np.nan)
    rows = []
    for k in fold_ids:
        tr = np.isin(f, fold_ids) & (f != k)
        te = f == k
        oof[te] = fit_predict(algo, hp, X[tr], y[tr], X[te],
                              scaler_X=None if scaler_all is None else scaler_all)
        t, thr, s, e = best_tss(y[te], oof[te])
        rows.append({"fold": k, "auc": roc_auc_score(y[te], oof[te]), "tss": t, "sens": s, "spec": e})
    return oof, pd.DataFrame(rows)


def pesos(tss_medio):
    w = {a: (max(0, t) if t > 0.4 else 0) for a, t in tss_medio.items()}
    tot = sum(w.values())
    if tot == 0:
        w, tot = {a: 1.0 for a in tss_medio}, len(tss_medio)
    return {a: v / tot for a, v in w.items()}


def wmean(preds, w):
    num = sum(w[a] * preds[a] for a in w if w[a] > 0)
    return num / sum(v for v in w.values() if v > 0)


# ─── 1. reprodução do script 10 (não aninhado) ─────────────────────────────
def nao_aninhado(X, y, f):
    folds = list(range(N_FOLDS))
    scaler_all = X  # script 10 ajusta o StandardScaler em todos os dados
    oof, fm = {}, {}
    res = Parallel(n_jobs=4)(delayed(cv_oof)(a, DEFAULT[a], X, y, f, folds, scaler_all) for a in ALGOS)
    for a, (o, d) in zip(ALGOS, res):
        oof[a], fm[a] = o, d
    w = pesos({a: fm[a].tss.mean() for a in ALGOS})
    oof["Ensemble"] = wmean(oof, w)
    _, fm["Ensemble"] = None, pd.DataFrame(
        [dict(zip(["fold", "auc", "tss", "sens", "spec"],
                  [k, roc_auc_score(y[f == k], oof["Ensemble"][f == k]), *(lambda r: (r[0], r[2], r[3]))(best_tss(y[f == k], oof["Ensemble"][f == k]))]))
         for k in folds])
    rows = []
    for a in ALGOS + ["Ensemble"]:
        _, thr_pool, _, _ = best_tss(y, oof[a])
        # TSS por partição no limiar único escolhido nas OOF combinadas
        tp = pd.DataFrame([dict(zip(["tss", "sens", "spec"], metr_thr(y[f == k], oof[a][f == k], thr_pool)))
                           for k in folds])
        rows.append({"algoritmo": a, "auc_nao_aninhado": fm[a].auc.mean(), "auc_nao_aninhado_dp": fm[a].auc.std(),
                     "tss_nao_aninhado_otimo_particao": fm[a].tss.mean(),
                     "tss_nao_aninhado_otimo_particao_dp": fm[a].tss.std(),
                     "sens_nao_aninhado": fm[a].sens.mean(), "espec_nao_aninhado": fm[a].spec.mean(),
                     "limiar_nao_aninhado": thr_pool,
                     "tss_nao_aninhado_limiar_combinado": tp.tss.mean(),
                     "tss_nao_aninhado_limiar_combinado_dp": tp.tss.std(),
                     "peso_nao_aninhado": w.get(a, np.nan)})
    return pd.DataFrame(rows), w


# ─── 2. avaliação aninhada ─────────────────────────────────────────────────
def externo(k, X, y, f, hp_cfg=None):
    """Um passo do laço externo: tudo escolhido nas 3 partições de treino."""
    hp_cfg = hp_cfg or DEFAULT
    inner_folds = [j for j in range(N_FOLDS) if j != k]
    tr = f != k
    te = f == k
    Xt, yt, ft = X[tr], y[tr], f[tr]
    oof_in, tss_in, auc_in, thr_in, p_out = {}, {}, {}, {}, {}
    for a in ALGOS:
        o, d = cv_oof(a, hp_cfg[a], Xt, yt, ft, inner_folds)
        oof_in[a], tss_in[a], auc_in[a] = o, d.tss.mean(), d.auc.mean()
        thr_in[a] = best_tss(yt, o)[1]
        p_out[a] = fit_predict(a, hp_cfg[a], Xt, yt, X[te])
    w = pesos(tss_in)
    ens_in = wmean(oof_in, w)
    thr_in["Ensemble"] = best_tss(yt, ens_in)[1]
    p_out["Ensemble"] = wmean(p_out, w)
    rows = []
    for a in ALGOS + ["Ensemble"]:
        tss, s, e = metr_thr(y[te], p_out[a], thr_in[a])
        tss_opt = best_tss(y[te], p_out[a])[0]
        rows.append({"particao_externa": k, "algoritmo": a, "n_pres_teste": int(y[te].sum()),
                     "n_bg_teste": int((1 - y[te]).sum()),
                     "auc": roc_auc_score(y[te], p_out[a]), "tss": tss, "sens": s, "espec": e,
                     "tss_otimo_externo": tss_opt, "limiar_interno": thr_in[a],
                     "peso_interno": w.get(a, np.nan), "tss_interno": tss_in.get(a, np.nan)})
    return pd.DataFrame(rows), p_out, te


# ─── 3. sensibilidade de hiperparâmetros ───────────────────────────────────
def hp_um(a, hp, k, X, y, f):
    inner_folds = [j for j in range(N_FOLDS) if j != k]
    tr, te = f != k, f == k
    o, d = cv_oof(a, hp, X[tr], y[tr], f[tr], inner_folds)
    thr = best_tss(y[tr], o)[1]
    p = fit_predict(a, hp, X[tr], y[tr], X[te])
    tss, s, e = metr_thr(y[te], p, thr)
    return {"algoritmo": a, "config": ";".join(f"{kk}={vv}" for kk, vv in hp.items()),
            "padrao": hp == DEFAULT[a], "particao_externa": k,
            "auc_interno": d.auc.mean(), "tss_interno": d.tss.mean(),
            "auc_externo": roc_auc_score(y[te], p), "tss_externo": tss}


def fmt(x, nd=3):
    if pd.isna(x):
        return "---"
    x = round(float(x), nd) + 0.0  # evita "-0,000"
    return f"{x:.{nd}f}".replace(".", "{,}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sem-hp", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    X, y, f, VARS = prepara_dados()
    print(f"Variáveis: {VARS}; presenças={int(y.sum())}, background={int((1 - y).sum())}")
    for k in range(N_FOLDS):
        print(f"  partição {k}: {int(y[f == k].sum())} presenças, {int((1 - y[f == k]).sum())} bg")

    # 1. reprodução
    na, w_na = nao_aninhado(X, y, f)
    print("\nNão aninhado (reprodução do script 10):")
    print(na.round(3).to_string(index=False))
    ref = pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm")
    for _, r in na.iterrows():
        rr = ref.loc[r.algoritmo]
        print(f"  {r.algoritmo}: AUC {r.auc_nao_aninhado:.3f} (script10 {rr.mean_auc}) "
              f"TSS {r.tss_nao_aninhado_otimo_particao:.3f} (script10 {rr.mean_tss}) "
              f"limiar {r.limiar_nao_aninhado:.4f} (script10 {rr.threshold})")
    print(f"  ({time.time() - t0:.0f}s)")

    # 2. aninhado
    res = Parallel(n_jobs=4)(delayed(externo)(k, X, y, f) for k in range(N_FOLDS))
    per = pd.concat([r[0] for r in res], ignore_index=True)
    print("\nAninhado, por partição externa:")
    print(per.round(3).to_string(index=False))
    # predições externas combinadas (todas as partições)
    pooled = {}
    for a in ALGOS + ["Ensemble"]:
        p = np.full(len(y), np.nan)
        for _, po, te in res:
            p[te] = po[a]
        pooled[a] = p
    agg = per.groupby("algoritmo", sort=False).agg(
        auc_aninhado=("auc", "mean"), auc_aninhado_dp=("auc", "std"),
        tss_aninhado=("tss", "mean"), tss_aninhado_dp=("tss", "std"),
        sens_aninhado=("sens", "mean"), espec_aninhado=("espec", "mean"),
        limiar_interno_medio=("limiar_interno", "mean"),
        limiar_interno_min=("limiar_interno", "min"), limiar_interno_max=("limiar_interno", "max"),
        peso_interno_medio=("peso_interno", "mean"),
        tss_otimo_externo=("tss_otimo_externo", "mean")).reset_index()
    agg["auc_aninhado_combinado"] = [roc_auc_score(y, pooled[a]) for a in agg.algoritmo]
    out = na.merge(agg, on="algoritmo")
    out["otimismo_auc"] = out.auc_nao_aninhado - out.auc_aninhado
    out["otimismo_tss"] = out.tss_nao_aninhado_otimo_particao - out.tss_aninhado
    out["otimismo_tss_vs_limiar_combinado"] = out.tss_nao_aninhado_limiar_combinado - out.tss_aninhado
    out.round(4).to_csv(TAB / "ensemble_aninhado.csv", index=False)
    per.round(4).to_csv(TAB / "ensemble_aninhado_particoes.csv", index=False)
    print("\nResumo:")
    print(out.round(3).T.to_string())

    # tabela LaTeX
    nomes = {"MaxEnt": "MaxEnt", "RF": "Random Forest", "GLM": "GLM", "GBM": "GBM", "Ensemble": "Ensemble"}
    L = [r"\begin{table}[!htbp]", r"\centering",
         r"\caption{Avaliação aninhada em blocos espaciais (5°, 4 partições externas). Em cada partição "
         r"externa, limiares (máximo TSS), pesos do ensemble e regra de exclusão (TSS $< 0{,}4$) foram "
         r"definidos por validação cruzada interna em blocos restrita às três partições de treino e "
         r"aplicados à partição retida. ``Não aninhado'': valores da Tabela~\ref{tab:metrics} (TSS no "
         r"limiar ótimo de cada partição de teste). Média $\pm$ DP entre partições externas; "
         r"$\Delta$ = não aninhado $-$ aninhado; Sens., Espec. e TSS no limiar interno; "
         r"Peso = média dos pesos internos.}",
         r"\label{tab:ensemble_aninhado}", r"\footnotesize\setlength{\tabcolsep}{3.5pt}",
         r"\begin{tabular}{lccccccc}", r"\toprule",
         r" & \multicolumn{2}{c}{AUC} & \multicolumn{2}{c}{TSS} & & & \\",
         r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}",
         r"Algoritmo & Aninhado & $\Delta$ & Aninhado & $\Delta$ & Sens. & Espec. & Peso \\", r"\midrule"]
    for _, r in out.iterrows():
        line = (f"{nomes[r.algoritmo]} & ${fmt(r.auc_aninhado)} \\pm {fmt(r.auc_aninhado_dp)}$ & "
                f"${fmt(r.otimismo_auc)}$ & ${fmt(r.tss_aninhado)} \\pm {fmt(r.tss_aninhado_dp)}$ & "
                f"${fmt(r.otimismo_tss)}$ & ${fmt(r.sens_aninhado)}$ & ${fmt(r.espec_aninhado)}$ & "
                f"{'---' if r.algoritmo == 'Ensemble' else '$' + fmt(r.peso_interno_medio) + '$'} \\\\")
        if r.algoritmo == "Ensemble":
            L.append(r"\midrule")
            line = r"\textbf{Ensemble}" + line[len("Ensemble"):]
        L.append(line)
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    ART.mkdir(exist_ok=True)
    (ART / "tab_ensemble_aninhado.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"\nTabela: {ART / 'tab_ensemble_aninhado.tex'}  ({time.time() - t0:.0f}s)")

    if args.sem_hp:
        return
    # 3. hiperparâmetros
    jobs = [(a, hp, k) for a in ALGOS for hp in GRID[a] for k in range(N_FOLDS)]
    hp_rows = Parallel(n_jobs=4, verbose=5)(delayed(hp_um)(a, hp, k, X, y, f) for a, hp, k in jobs)
    hpd = pd.DataFrame(hp_rows)
    hpd.round(4).to_csv(TAB / "ensemble_hiperparametros_particoes.csv", index=False)
    hs = hpd.groupby(["algoritmo", "config", "padrao"], sort=False).agg(
        auc_interno=("auc_interno", "mean"), tss_interno=("tss_interno", "mean"),
        tss_interno_dp=("tss_interno", "std"),
        auc_externo=("auc_externo", "mean"), tss_externo=("tss_externo", "mean"),
        tss_externo_dp=("tss_externo", "std")).reset_index()
    # configuração que seria escolhida pelo TSS interno em cada partição externa
    best = hpd.loc[hpd.groupby(["algoritmo", "particao_externa"]).tss_interno.idxmax()]
    hs["n_vezes_escolhida_interno"] = [int(((best.algoritmo == r.algoritmo) & (best.config == r.config)).sum())
                                       for _, r in hs.iterrows()]
    hs.round(4).to_csv(TAB / "ensemble_hiperparametros.csv", index=False)
    print("\nHiperparâmetros:")
    print(hs.round(3).to_string(index=False))
    sel = best.groupby("algoritmo").agg(tss_externo_selecao_interna=("tss_externo", "mean"),
                                        auc_externo_selecao_interna=("auc_externo", "mean"))
    print("\nDesempenho externo se o hiperparâmetro fosse escolhido no laço interno:")
    print(sel.round(3))
    sel.round(4).to_csv(TAB / "ensemble_hiperparametros_selecao.csv")
    print(f"\nTempo total: {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
