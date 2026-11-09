"""Cenário futuro: rodada final (CU_23) no clima de 2080 (CliMond 10',
CSIRO-Mk3.0, SRES A2), comparado ao clima atual (1961–1990), na América do Sul.

Um único GCM e cenário SRES, como em Silva et al. (2017); não é um ensemble
CMIP6. Saídas:
    figuras/fig8_ei_2080.png               EI atual × 2080
    figuras/fig9_mudanca_classes_2080.png  ganho/perda, ΔEI e fator limitante
    tabelas/area_classes_2080.csv          área por classe (atual × 2080)
    tabelas/ei_ocorrencias_2080.csv        EI nas ocorrências (atual × 2080)

Uso:
    python 08_cenario_futuro.py [--rodada CU_23]
"""
import argparse
import ast
import importlib.util
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import ListedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
from climex_lote import KEYS, NPZ10, NPZ10_2080, nearest_idx, run_idx  # noqa: E402


def _importa(nome):
    spec = importlib.util.spec_from_file_location(nome.replace(".py", "").lstrip("0123456789_"), AQUI / nome)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _funcoes(nome):
    """Só as funções e constantes de um script que roda tudo ao ser importado
    (05_estatisticas.py), sem executar o corpo."""
    arv = ast.parse((AQUI / nome).read_text())
    arv.body = [n for n in arv.body if isinstance(n, (ast.Import, ast.ImportFrom, ast.FunctionDef))
                or (isinstance(n, ast.Assign) and {getattr(t, "id", "") for t in n.targets} & {"BASE", "NE", "OUT"})]
    ns = {"__file__": str(AQUI / nome)}
    exec(compile(arv, nome, "exec"), ns)
    return ns


mp = _importa("03_mapas.py")
est = _funcoes("05_estatisticas.py")
km2, atribui = est["km2"], est["atribui"]

BASE = mp.BASE
FIG, TAB, GRADES = BASE / "figuras", BASE / "tabelas", BASE / "dados/grades"
BBOX = mp.REGIOES["america_sul"]
STEP = 1 / 6
NOMES_CL = ["Inadequado", "Marginal", "Adequado", "Ótimo"]
REG = {**dict.fromkeys("AC AM AP PA RO RR TO".split(), "Norte"),
       **dict.fromkeys("AL BA CE MA PB PE PI RN SE".split(), "Nordeste"),
       **dict.fromkeys("DF GO MS MT".split(), "Centro-Oeste"),
       **dict.fromkeys("ES MG RJ SP".split(), "Sudeste"),
       **dict.fromkeys("PR RS SC".split(), "Sul")}
ESTR = ["CS", "HS", "DS", "WS"]


def limitante(df):
    """Fator limitante nas células com EI = 0: estresse que atinge 100 ou,
    se nenhum atinge, GI = 0 (sem crescimento), separado em MI=0 (umidade do
    solo nunca passa de SM0) e TI=0 (temperatura fora de DV0–DV3). Células com
    EI > 0: 'EI>0'."""
    s = df[ESTR]
    gi0 = np.where(df.MI <= df.TI, "MI=0", "TI=0")
    lim = s.idxmax(axis=1).where(s.max(axis=1) >= 100, pd.Series(gi0, index=df.index))
    return lim.where(df.EI <= 0, "EI>0")


def tabela_areas(sa, fu, por=None):
    """Área (km²) por classe no presente e em 2080, e a variação."""
    linhas = []
    grupos = [("América do Sul", np.ones(len(sa), bool))] if por is None else \
        [(g, (sa[por] == g).values) for g in sorted(sa[por].dropna().unique())]
    for nome, m in grupos:
        a = sa.area.values[m]
        for k, cl in enumerate(NOMES_CL):
            atual = a[sa.cl.values[m] == k].sum()
            fut = a[fu.cl.values[m] == k].sum()
            linhas.append({"unidade": nome, "classe": cl, "area_atual_km2": atual, "area_2080_km2": fut,
                           "variacao_km2": fut - atual,
                           "variacao_pct": 100 * (fut - atual) / atual if atual > 0 else np.nan,
                           "pct_unidade_atual": 100 * atual / a.sum(), "pct_unidade_2080": 100 * fut / a.sum()})
    return pd.DataFrame(linhas)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rodada", default="CU_23")
    a = ap.parse_args()
    params = json.loads((BASE / "dados/rodadas.json").read_text())[a.rodada]

    # ── grades ────────────────────────────────────────────────────────────────
    sa = pd.read_csv(GRADES / "ei_america_sul_cm10_final.csv")
    lat, lon, r = mp.rodar(params, NPZ10_2080, BBOX, GRADES / "ei_america_sul_cm10_2080_final.csv")
    fu = pd.DataFrame(r, columns=KEYS)
    fu.insert(0, "lon", lon)
    fu.insert(0, "lat", lat)
    fu = sa[["lat", "lon"]].merge(fu, on=["lat", "lon"], how="left")
    falta = fu.EI.isna().sum()
    print(f"células atuais: {len(sa)}; sem par em 2080: {falta}")
    assert falta == 0, "grades atual e 2080 não coincidem"

    for d in (sa, fu):
        d["cl"] = mp.classe(d.EI.values)
    sa["area"] = km2(sa.lat, STEP)
    sa["pais"] = atribui(sa, "ne_50m_admin_0_countries.shp", "NAME_PT")
    sa["uf"] = atribui(sa, "ne_50m_admin_1_states_provinces.shp", "postal", lambda rec: rec["adm0_a3"] == "BRA")
    sa["regiao"] = sa.uf.map(REG)

    # ── tabela de áreas ───────────────────────────────────────────────────────
    t_as = tabela_areas(sa, fu)
    t_as.insert(0, "escala", "America do Sul")
    t_br = tabela_areas(sa, fu, "regiao")
    t_br.insert(0, "escala", "Brasil - regiao")
    m_br = sa.regiao.notna().values
    t_brt = tabela_areas(sa[m_br].reset_index(drop=True), fu[m_br].reset_index(drop=True))
    t_brt["unidade"] = "Brasil"
    t_brt.insert(0, "escala", "Brasil")
    area_pais = sa.groupby("pais").area.sum().sort_values(ascending=False)
    top = area_pais.head(12).index
    m_p = sa.pais.isin(top).values
    t_p = tabela_areas(sa[m_p].reset_index(drop=True), fu[m_p].reset_index(drop=True), "pais")
    t_p.insert(0, "escala", "Pais")
    tab = pd.concat([t_as, t_brt, t_br, t_p], ignore_index=True)
    tab.round(2).to_csv(TAB / "area_classes_2080.csv", index=False)
    print("\nAmérica do Sul (milhões km²):")
    print((t_as.set_index("classe")[["area_atual_km2", "area_2080_km2", "variacao_km2"]] / 1e6).round(3).join(
        t_as.set_index("classe")[["variacao_pct"]].round(1)).to_string())
    print("\nBrasil % por classe (atual → 2080):")
    print(t_brt.set_index("classe")[["pct_unidade_atual", "pct_unidade_2080"]].round(1).to_string())

    # matriz de transição de classes (área, milhões km²)
    trans = pd.crosstab(pd.Categorical(sa.cl.map(dict(enumerate(NOMES_CL))), NOMES_CL),
                        pd.Categorical(fu.cl.map(dict(enumerate(NOMES_CL))), NOMES_CL),
                        values=sa.area, aggfunc="sum", rownames=["atual"], colnames=["2080"], dropna=False).fillna(0) / 1e6
    print("\nTransição de classes (milhões km², linhas = atual):")
    print(trans.round(3).to_string())

    # fator limitante
    lim_a, lim_f = limitante(sa), limitante(fu)
    for nome, lim in (("atual", lim_a), ("2080", lim_f)):
        ina = lim != "EI>0"
        print(f"fator limitante {nome} (% da área EI=0):",
              (100 * sa.area[ina].groupby(lim[ina]).sum() / sa.area[ina].sum()).round(1).to_dict())

    # ── ocorrências ───────────────────────────────────────────────────────────
    occ = pd.read_csv(BASE / "dados/ocorrencias_cuscuta_partita_limpas.csv")
    idx = nearest_idx(NPZ10, occ.lat.values, occ.lon.values)
    atual = run_idx(params, NPZ10, idx)
    fut = run_idx(params, NPZ10_2080, idx)
    ref = pd.read_csv(TAB / "ei_por_ocorrencia.csv")
    dif = np.abs(np.round(atual[:, 0], 1) - ref.EI.values).max()
    print(f"\nverificação: |EI recalculado − ei_por_ocorrencia.csv| máx = {dif:.3f}")
    oc = occ[["pais", "conjunto", "lat", "lon", "locality", "year"]].copy()
    for k in ("EI", "GIa", "CS", "HS", "DS", "WS"):
        j = KEYS.index(k)
        oc[f"{k}_atual"] = np.round(atual[:, j], 1)
        oc[f"{k}_2080"] = np.round(fut[:, j], 1)
    oc["classe_atual"] = [NOMES_CL[int(c)] for c in mp.classe(oc.EI_atual.values)]
    oc["classe_2080"] = [NOMES_CL[int(c)] for c in mp.classe(oc.EI_2080.values)]
    oc["delta_EI"] = (oc.EI_2080 - oc.EI_atual).round(1)
    fu_oc = pd.DataFrame(fut, columns=KEYS)
    oc["limitante_2080"] = limitante(fu_oc).replace("EI>0", "").values
    oc.to_csv(TAB / "ei_ocorrencias_2080.csv", index=False)
    for cj, g in oc.groupby("conjunto"):
        perde = ((g.EI_atual > 0) & (g.EI_2080 <= 0)).mean() * 100
        cai = (mp.classe(g.EI_2080.values) < mp.classe(g.EI_atual.values)).mean() * 100
        print(f"{cj}: n={len(g)}; perdem EI>0: {perde:.1f}%; caem de classe: {cai:.1f}%; "
              f"ΔEI mediano = {g.delta_EI.median():.1f}; classes 2080: {g.classe_2080.value_counts().to_dict()}")
    print("limitante 2080 nas ocorrências que ficam inadequadas:", oc.limitante_2080[oc.EI_2080 <= 0].value_counts().to_dict())

    # ── figura 8: EI atual × 2080 ─────────────────────────────────────────────
    cal, val = occ[occ.conjunto == "calibracao"], occ[occ.conjunto == "validacao"]
    fig, axs = plt.subplots(1, 2, figsize=(14, 8))
    for ax, d, tit in zip(axs, (sa, fu), ("Clima atual (1961–1990)", "2080 – CSIRO-Mk3.0, SRES A2")):
        mp.mapa_ei(ax, d.lat.values, d.lon.values, d.EI.values, BBOX, STEP, estados=True)
        ax.scatter(cal.lon, cal.lat, s=7, c="black", edgecolors="white", linewidths=0.3, zorder=5)
        ax.scatter(val.lon, val.lat, s=26, marker="^", c="#7b1fa2", edgecolors="white", linewidths=0.5, zorder=6)
        ax.set_title(tit, fontsize=11)
    mp.legenda(axs[0])
    fig.suptitle("Índice Ecoclimático (EI) de Cuscuta partita na América do Sul (CliMond 10')", fontsize=12, style="italic")
    fig.savefig(FIG / "fig8_ei_2080.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # ── figura 9: mudança de classe, ΔEI, fator limitante ─────────────────────
    ca, cf = sa.cl.values, fu.cl.values
    mud = np.select([(ca == 0) & (cf == 0), (ca == 0) & (cf > 0), (ca > 0) & (cf == 0), cf > ca, cf < ca],
                    [0, 1, 2, 3, 4], 5)
    cats_mud = [("Inadequado nos dois períodos", "#f2f2f2"), ("Ganho (torna-se adequado)", "#1b7837"),
                ("Perda (torna-se inadequado)", "#b2182b"), ("Sobe de classe", "#a6dba0"),
                ("Desce de classe", "#f4a582"), ("Mesma classe", "#d9d9d9")]
    lim_cod = {"EI>0": 0, "CS": 1, "HS": 2, "DS": 3, "WS": 4, "MI=0": 5, "TI=0": 6}
    cats_lim = [("EI > 0", "#ffffff"), ("Frio (CS)", "#4575b4"), ("Calor (HS)", "#d73027"),
                ("Seca (DS)", "#fdae61"), ("Umidade (WS)", "#74add1"),
                ("GI = 0: solo seco (MI = 0)", "#8c510a"), ("GI = 0: temperatura (TI = 0)", "#7f7f7f")]

    fig, axs = plt.subplots(2, 2, figsize=(13, 14))

    def base(ax, val, cmap, norm, tit):
        img, ext = mp.raster(sa.lat.values, sa.lon.values, val, BBOX, STEP)
        ax.set_facecolor("#dce9f2")
        im = ax.imshow(img, origin="lower", extent=ext, cmap=cmap, norm=norm, interpolation="nearest", zorder=1)
        mp.contornos(ax, BBOX, estados=True)
        ax.set_xlim(BBOX[0], BBOX[2]); ax.set_ylim(BBOX[1], BBOX[3]); ax.set_aspect("equal")
        ax.tick_params(labelsize=7); ax.set_title(tit, fontsize=10.5)
        return im

    from matplotlib.colors import BoundaryNorm
    cm_m = ListedColormap([c for _, c in cats_mud])
    base(axs[0, 0], mud, cm_m, BoundaryNorm(np.arange(-0.5, 6), 6), "(a) Mudança de classe de EI (atual → 2080)")
    axs[0, 0].legend(handles=[Patch(fc=c, ec="#777", lw=0.4, label=n) for n, c in cats_mud], loc="lower left", fontsize=7.5, framealpha=0.92)

    dei = (fu.EI - sa.EI).values
    lim_abs = np.nanpercentile(np.abs(dei), 99)
    im = base(axs[0, 1], dei, "RdBu", TwoSlopeNorm(0, -lim_abs, lim_abs), "(b) Variação do EI (2080 − atual)")
    fig.colorbar(im, ax=axs[0, 1], shrink=0.6, label="ΔEI")

    cm_l = ListedColormap([c for _, c in cats_lim])
    for ax, lim, tit in ((axs[1, 0], lim_a, "(c) Fator limitante – clima atual"), (axs[1, 1], lim_f, "(d) Fator limitante – 2080")):
        base(ax, lim.map(lim_cod).values, cm_l, BoundaryNorm(np.arange(-0.5, 7), 7), tit)
    axs[1, 0].legend(handles=[Patch(fc=c, ec="#777", lw=0.4, label=n) for n, c in cats_lim], loc="lower left", fontsize=7.5, framealpha=0.92)
    fig.suptitle("Cuscuta partita – mudanças projetadas para 2080 (CSIRO-Mk3.0, SRES A2)", fontsize=12, style="italic", y=0.92)
    fig.savefig(FIG / "fig9_mudanca_classes_2080.png", dpi=250, bbox_inches="tight")
    plt.close(fig)
    print("figuras ok")


if __name__ == "__main__":
    main()
