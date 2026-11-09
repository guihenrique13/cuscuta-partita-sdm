"""Métricas de desempenho do modelo final (CU_23) além da taxa de acerto:
sensibilidade com IC 95% (Wilson), AUC e TSS com pseudo-ausências (fundo
aleatório ponderado por área e fundo alvo-grupo com outras Cuscuta), índice
de Boyce contínuo (Hirzel et al. 2006), sensibilidade × prevalência (base do
CxIC; Early et al. 2022) e curva de limiares de EI. As ocorrências são
filtradas para 1 por célula de 10' antes das métricas.

Também roda o modelo nos pontos de coleta próprios do PE Biribiri
(Diamantina-MG) como validação local da borda fria.

Usa a grade já calculada em dados/grades/ei_america_sul_cm10_final.csv.
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import norm, spearmanr  # noqa: E402
from sklearn.metrics import roc_auc_score, roc_curve  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from climex_lote import KEYS, NPZ10, ROOT, nearest_idx, run_idx  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
TAB = BASE / "tabelas"
FIG = BASE / "figuras"
GRADE = BASE / "dados/grades/ei_america_sul_cm10_final.csv"
GERAL = ROOT / "data/processed/cuscuta_dados_geral_regularizado.csv"
BBOX = (-82, -56, -34, 13)
N_FUNDO = 10_000
LIMIARES = (0, 5, 10, 20)
rng = np.random.default_rng(2026)


def wilson(k, n, conf=0.95):
    z = norm.ppf(0.5 + conf / 2)
    p = k / n
    c = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return c - h, c + h


def celula(grade, lat, lon):
    """Índice da célula mais próxima da grade (filtragem espacial 1 por célula)."""
    _, i = cKDTree(grade[["lat", "lon"]].values).query(np.column_stack([lat, lon]))
    return i


def tss(ei_p, ei_a, t):
    """TSS = sensibilidade + especificidade − 1, com adequado = EI > t."""
    return (ei_p > t).mean() + (ei_a <= t).mean() - 1


def boyce(ei_p, ei_grade, peso, nbins=101, janela=0.1):
    """Índice de Boyce contínuo (janela móvel): Spearman entre a média de
    EI da janela e a razão P/E (freq. de presenças / freq. de área)."""
    lo, hi = 0.0, ei_grade.max()
    w = janela * (hi - lo)
    centros = np.linspace(lo + w / 2, hi - w / 2, nbins)
    pe = []
    for c in centros:
        mp = (ei_p >= c - w / 2) & (ei_p <= c + w / 2)
        ma = (ei_grade >= c - w / 2) & (ei_grade <= c + w / 2)
        e = peso[ma].sum() / peso.sum()
        pe.append(mp.mean() / e if e > 0 else np.nan)
    pe = np.array(pe)
    ok = ~np.isnan(pe)
    # janelas repetidas (mesmo P/E consecutivo) não entram na correlação
    ok &= np.r_[True, np.diff(np.where(np.isnan(pe), -1, pe)) != 0]
    return spearmanr(centros[ok], pe[ok]).statistic, centros, pe


def fundo_aleatorio(grade):
    p = np.cos(np.radians(grade.lat.values))
    return rng.choice(len(grade), N_FUNDO, replace=False, p=p / p.sum())


def fundo_alvo_grupo(grade):
    d = pd.read_csv(GERAL)
    d = d[(d.species != "Cuscuta partita") & d.lat.notna()
          & d.lon.between(BBOX[0], BBOX[2]) & d.lat.between(BBOX[1], BBOX[3])]
    return np.unique(celula(grade, d.lat.values, d.lon.values)), d.species.nunique()


def metricas():
    grade = pd.read_csv(GRADE)
    ei = grade.EI.values
    area = np.cos(np.radians(grade.lat.values))
    occ = pd.read_csv(TAB / "ei_por_ocorrencia.csv")
    linhas = []

    def reg(grupo, metrica, valor, obs=""):
        linhas.append({"grupo": grupo, "metrica": metrica, "valor": round(float(valor), 4), "obs": obs})

    # 1. Sensibilidade (taxa de acerto, EI > 0) com IC de Wilson — registros brutos e filtrados
    pres = {}
    for conj in ("calibracao", "validacao"):
        o = occ[occ.conjunto == conj]
        k, n = int((o.EI > 0).sum()), len(o)
        a, b = wilson(k, n)
        reg(conj, "sensibilidade_EI>0", k / n, f"{k}/{n} registros; IC95% Wilson {a:.3f}–{b:.3f}")
        cel = np.unique(celula(grade, o.lat.values, o.lon.values))
        pres[conj] = cel
        k2, n2 = int((ei[cel] > 0).sum()), len(cel)
        a, b = wilson(k2, n2)
        reg(conj, "sensibilidade_EI>0_filtrada", k2 / n2, f"{k2}/{n2} células 10'; IC95% Wilson {a:.3f}–{b:.3f}")
    todas = np.unique(np.r_[pres["calibracao"], pres["validacao"]])
    ei_p = ei[todas]
    reg("todas", "n_celulas_presenca", len(todas), "1 registro por célula de 10'")

    # 2. AUC e TSS com dois fundos
    fundos = {"aleatorio": fundo_aleatorio(grade)}
    fundos["alvo_grupo"], nsp = fundo_alvo_grupo(grade)
    # alvo-grupo: remove células que também têm C. partita
    fundos["alvo_grupo"] = np.setdiff1d(fundos["alvo_grupo"], todas)
    rocs = {}
    for nome, idx in fundos.items():
        ei_a = ei[idx]
        y = np.r_[np.ones(len(ei_p)), np.zeros(len(ei_a))]
        s = np.r_[ei_p, ei_a]
        obs = f"{len(idx)} pontos de fundo" + (f" ({nsp} outras espécies de Cuscuta)" if nome == "alvo_grupo" else ", ponderado por cos(lat)")
        reg(nome, "AUC", roc_auc_score(y, s), obs)
        reg(nome, "TSS_EI>0", tss(ei_p, ei_a, 0), "limiar EI > 0")
        ts = np.unique(np.r_[0, s])
        vals = np.array([tss(ei_p, ei_a, t) for t in ts])
        reg(nome, "TSS_max", vals.max(), f"limiar EI > {ts[vals.argmax()]:.1f}")
        for t in LIMIARES:
            reg(nome, f"especificidade_EI>{t}", (ei_a <= t).mean())
        rocs[nome] = roc_curve(y, s)[:2]

    # 3. Boyce contínuo (presença × área disponível ponderada)
    b, centros, pe = boyce(ei_p, ei, area)
    reg("todas", "Boyce_continuo", b, "janela 10% da amplitude de EI, 101 janelas")

    # 4. Sensibilidade × prevalência por limiar (base do CxIC)
    curva = []
    for t in np.arange(0, 41):
        sens = (ei_p > t).mean()
        prev = area[ei > t].sum() / area.sum()
        curva.append((t, sens, prev))
        if t in LIMIARES:
            reg("todas", f"sensibilidade_EI>{t}", sens)
            reg("todas", f"prevalencia_EI>{t}", prev, "fração da área da América do Sul")
            reg("todas", f"sens_menos_prev_EI>{t}", sens - prev, "ganho sobre modelo nulo (CxIC)")
    curva = np.array(curva)

    df = pd.DataFrame(linhas)
    df.to_csv(TAB / "metricas_validacao.csv", index=False)
    print(df.to_string(index=False))
    figura(centros, pe, b, curva, rocs, df)


def figura(centros, pe, b, curva, rocs, df):
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3))
    ax = axs[0]
    ax.plot(centros, pe, color="#e0632b", lw=1.6)
    ax.axhline(1, color="#777777", ls="--", lw=0.8)
    ax.set_xlabel("EI (centro da janela)", fontsize=9)
    ax.set_ylabel("Razão P/E (observado / esperado)", fontsize=9)
    ax.set_title(f"(a) Índice de Boyce contínuo = {b:.2f}", fontsize=10)

    ax = axs[1]
    ax.plot(curva[:, 0], curva[:, 1], color="black", lw=1.6, label="Sensibilidade (presenças com EI > limiar)")
    ax.plot(curva[:, 0], curva[:, 2], color="#4f9bd9", lw=1.6, label="Prevalência (fração da área com EI > limiar)")
    for t in LIMIARES:
        ax.axvline(t, color="#bbbbbb", lw=0.6, zorder=0)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Limiar de EI", fontsize=9)
    ax.set_ylabel("Proporção", fontsize=9)
    ax.set_title("(b) Sensibilidade × prevalência", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower left")

    ax = axs[2]
    rot = {"aleatorio": ("Fundo aleatório", "#4f9bd9"), "alvo_grupo": ("Fundo alvo-grupo (outras Cuscuta)", "#e0632b")}
    for nome, (fpr, tpr) in rocs.items():
        auc = df[(df.grupo == nome) & (df.metrica == "AUC")].valor.iloc[0]
        tmax = df[(df.grupo == nome) & (df.metrica == "TSS_max")].valor.iloc[0]
        ax.plot(fpr, tpr, color=rot[nome][1], lw=1.6, label=f"{rot[nome][0]}: AUC {auc:.2f}, TSS máx {tmax:.2f}")
    ax.plot([0, 1], [0, 1], color="#777777", ls="--", lw=0.8)
    ax.set_xlabel("1 − especificidade", fontsize=9)
    ax.set_ylabel("Sensibilidade", fontsize=9)
    ax.set_title("(c) Curva ROC com pseudo-ausências", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower right")
    for a in axs:
        a.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "fig7_boyce_limiares.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def pontos_pebi():
    """Roda CU_23 nos pontos de coleta P1–P5 (PE Biribiri, Cwb, 990–1200 m)."""
    params = json.loads((BASE / "dados/rodadas.json").read_text())["CU_23"]
    pts = pd.read_csv(BASE / "dados/pontos_coleta_PEBI.csv")
    idx = nearest_idx(NPZ10, pts.lat.values, pts.lon.values)
    res = pd.DataFrame(run_idx(params, NPZ10, idx), columns=KEYS).round(2)
    out = pd.concat([pts, res], axis=1)
    out["celula_10min"] = idx
    out.to_csv(TAB / "ei_pontos_PEBI.csv", index=False)
    print(out[["ponto", "altitude_m", "celula_10min", "EI", "GIa", "CS", "HS", "DS", "WS"]].to_string(index=False))


if __name__ == "__main__":
    metricas()
    pontos_pebi()
