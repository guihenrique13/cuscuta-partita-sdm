"""Estatísticas de área por classe de EI (mundo, continentes, países, Brasil
por região) e fator limitante nas células inadequadas, para o relatório.
Área de cada célula ponderada por cos(latitude)."""
from pathlib import Path

import numpy as np
import pandas as pd
import shapefile
from matplotlib.path import Path as MPath

BASE = Path(__file__).resolve().parents[1]
NE = BASE.parent / "data/external/ne_50m"
OUT = BASE / "tabelas"


def classe(ei):
    return np.select([ei <= 0, ei < 10, ei < 20], ["Inadequado", "Marginal", "Adequado"], "Ótimo")


def km2(lat, step):
    return (111.32 * step) ** 2 * np.cos(np.radians(lat))


def atribui(df, shp, campo, filtro=None):
    rd = shapefile.Reader(str(NE / shp))
    rot = np.full(len(df), None, dtype=object)
    xy = df[["lon", "lat"]].values
    for rec, s in zip(rd.records(), rd.shapes()):
        if filtro and not filtro(rec):
            continue
        x0, y0, x1, y1 = s.bbox
        m = (xy[:, 0] >= x0) & (xy[:, 0] <= x1) & (xy[:, 1] >= y0) & (xy[:, 1] <= y1) & (rot == None)  # noqa: E711
        if not m.any():
            continue
        pts = np.array(s.points)
        parts = list(s.parts) + [len(pts)]
        dentro = np.zeros(m.sum(), bool)
        for i in range(len(parts) - 1):
            dentro |= MPath(pts[parts[i]:parts[i + 1]]).contains_points(xy[m])
        idx = np.nonzero(m)[0][dentro]
        rot[idx] = rec[campo]
    return rot


def tabela(df, por):
    t = df.pivot_table(index=por, columns="classe", values="area", aggfunc="sum", fill_value=0)
    t = t.reindex(columns=["Inadequado", "Marginal", "Adequado", "Ótimo"], fill_value=0)
    t["Total"] = t.sum(1)
    for c in ["Marginal", "Adequado", "Ótimo"]:
        t[f"%{c}"] = 100 * t[c] / t.Total
    return t


mundo = pd.read_csv(BASE / "dados/grades/ei_mundo_cm30_final.csv")
mundo["classe"] = classe(mundo.EI.values)
mundo["area"] = km2(mundo.lat, 0.5)
mundo["continente"] = atribui(mundo, "ne_50m_admin_0_countries.shp", "CONTINENT")
mundo["pais"] = atribui(mundo, "ne_50m_admin_0_countries.shp", "NAME_PT")
g = mundo.groupby("classe").area.sum()
print("MUNDO (milhões km2):", (g / 1e6).round(2).to_dict(), " % terra:", (100 * g / g.sum()).round(1).to_dict())
tc = tabela(mundo.dropna(subset=["continente"]), "continente")
print((tc[["Ótimo", "Adequado", "Marginal"]] / 1e6).round(2).join(tc[["%Ótimo", "%Adequado", "%Marginal"]].round(1)).to_string())
tp = tabela(mundo.dropna(subset=["pais"]), "pais").sort_values("Ótimo", ascending=False).head(15)
print((tp[["Ótimo"]] / 1e6).round(2).join(tp[["%Ótimo"]].round(1)).to_string())
tc.round(1).to_csv(OUT / "area_classes_continentes.csv")
tp.round(1).to_csv(OUT / "area_classes_paises_top15.csv")

sa = pd.read_csv(BASE / "dados/grades/ei_america_sul_cm10_final.csv")
sa["classe"] = classe(sa.EI.values)
sa["area"] = km2(sa.lat, 1 / 6)
sa["uf"] = atribui(sa, "ne_50m_admin_1_states_provinces.shp", "postal", lambda r: r["adm0_a3"] == "BRA")
reg = {**dict.fromkeys("AC AM AP PA RO RR TO".split(), "Norte"),
       **dict.fromkeys("AL BA CE MA PB PE PI RN SE".split(), "Nordeste"),
       **dict.fromkeys("DF GO MS MT".split(), "Centro-Oeste"),
       **dict.fromkeys("ES MG RJ SP".split(), "Sudeste"),
       **dict.fromkeys("PR RS SC".split(), "Sul")}
br = sa.dropna(subset=["uf"]).copy()
br["regiao"] = br.uf.map(reg)
tr = tabela(br, "regiao")
print(tr[["%Ótimo", "%Adequado", "%Marginal"]].round(1).to_string())
gb = br.groupby("classe").area.sum()
print("BRASIL % :", (100 * gb / gb.sum()).round(1).to_dict())
tr.round(1).to_csv(OUT / "area_classes_brasil_regioes.csv")

ina = sa[sa.EI <= 0]
lim = ina[["CS", "HS", "DS", "WS"]].idxmax(axis=1).where(ina[["CS", "HS", "DS", "WS"]].max(axis=1) >= 100, "GI=0")
print("fator limitante (células EI=0, Am. Sul):", (100 * lim.value_counts(normalize=True)).round(1).to_dict())
