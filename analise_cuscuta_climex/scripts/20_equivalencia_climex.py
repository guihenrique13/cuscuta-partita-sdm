"""Teste de equivalência do motor Python (skill climex-model) contra saídas do
CLIMEX oficial que existem no repositório.

NÃO há, no repositório, nenhuma saída do CLIMEX oficial para Cuscuta partita.
Os únicos arquivos de saída oficiais com índices por localidade, acompanhados
dos parâmetros e dos dados climáticos que os geraram, são:

1. `Bufo marinus Reference.csv` (pasta de modelos do CLIMEX/DYMEX): função
   "Compare Locations (1 species)", espécie "Bufo marinus - Cane toad",
   estações meteorológicas da Austrália, rodado em 02/03/2005. Índices: EI, GI,
   CS, DS, HS. Parâmetros: `Species/Bufo marinus - Cane toad.cxp` (modificado
   em 04/08/2003, portanto anterior à rodada). Clima: banco de estações
   `MetData/CX_Station_Metdata.mm` (médias mensais).
2. `cu21.csv` (mesma pasta, 12/10/2019): grade CliMond CM10 1975H (565.803
   células), índices EI, CS, HS, DS, WS. O arquivo não traz o nome da espécie;
   os parâmetros são inferidos da linha "CU_21" de
   `data/processed/climex_params/Parameters_Tested.xlsx` (planilha do
   orientador, 2015-2019, de outra espécie, não Cuscuta). A atribuição é uma
   hipótese e o resultado deve ser lido como tal.

Para cada índice: n, média e máximo do desvio absoluto, correlação de Pearson e
proporção de valores idênticos após arredondamento para inteiro (o CLIMEX
exporta inteiros). Para o EI: concordância de classe (0; 0-10; 10-20; >= 20) e
concordância EI > 0. Estresses do CLIMEX acima de 100 são truncados em 100
(o motor trunca; o EI é zero nos dois casos).

O motor é rodado com seus padrões (evap_coef = 0,8; Smax = 100 mm) e não com o
coeficiente 0,5 usado para Cuscuta.

Saídas: tabelas/equivalencia_climex.csv, tabelas/equivalencia_climex_pontos.csv,
        artigo/tab_equivalencia.tex

Resultado da hipótese 2: NÃO confirmada (DS oficial = 0 em todas as 565.801
células, EI r = 0,18); cu21.csv não foi gerado com a linha CU_21. Fica no CSV
como registro, fora da tabela do artigo.

Uso: python 20_equivalencia_climex.py [--sem-cm10]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import climex_lote as cl  # noqa: E402
from climate_prep import monthly_to_weekly_climate  # noqa: E402
from climex_engine import ClimexParams, run_climex  # noqa: E402

CXDIR = ROOT / "software/Dymex - PPV690/Models/Climex"
STATIONS = ROOT / "software/Dymex - PPV690/MetData/CX_Station_Metdata.mm"
BUFO_OUT = CXDIR / "Bufo marinus Reference.csv"
BUFO_CXP = CXDIR / "Species/Bufo marinus - Cane toad.cxp"
CU21_OUT = CXDIR / "cu21.csv"
PARAM_XLSX = ROOT / "data/processed/climex_params/Parameters_Tested.xlsx"
TAB = ROOT / "analise_cuscuta_climex/tabelas"
ART = ROOT / "analise_cuscuta_climex/artigo"
SCRATCH_JSON = TAB / "_bufo_params.json"

INDICES = ["EI", "GI", "CS", "HS", "DS", "WS"]


def ei_class(x):
    x = np.asarray(x, float)
    return np.select([x <= 0, x < 10, x < 20], [0, 1, 2], 3)


def metrics(off: np.ndarray, py: np.ndarray) -> dict:
    off = np.asarray(off, float)
    py = np.asarray(py, float)
    ok = ~np.isnan(off) & ~np.isnan(py)
    off, py = off[ok], py[ok]
    d = np.abs(py - off)
    r = np.corrcoef(off, py)[0, 1] if off.std() > 0 and py.std() > 0 else np.nan
    return {
        "n": int(ok.sum()),
        "media_oficial": off.mean(),
        "media_python": py.mean(),
        "dif_media": float((py - off).mean()),
        "mae": d.mean(),
        "dif_max": d.max(),
        "r_pearson": r,
        "pct_identico": 100 * np.mean(np.round(py) == np.round(off)),
        "pct_dif_le_5": 100 * np.mean(d <= 5),
    }


# ------------------------------------------------------------------ Bufo
def read_climex_csv(path: Path) -> pd.DataFrame:
    lines = path.read_text(errors="replace").splitlines()
    k = next(i for i, l in enumerate(lines) if l.startswith('"Continent"'))
    from io import StringIO

    return pd.read_csv(StringIO("\n".join(lines[k:])))


def load_stations() -> pd.DataFrame:
    from access_parser import AccessParser

    db = AccessParser(str(STATIONS))
    loc = pd.DataFrame(db.parse_table("Locations"))
    cty = pd.DataFrame(db.parse_table("Countries"))
    sta = pd.DataFrame(db.parse_table("States"))
    loc = loc.merge(cty, on=["ContinentID", "CountryID"]).merge(
        sta, on=["ContinentID", "CountryID", "StateID"], how="left")
    mon = pd.DataFrame(db.parse_table("Monthly"))
    arr = {}
    for v in ("MinTemp", "MaxTemp", "Rainfall"):
        piv = mon.pivot_table(index="LocationID", columns="Month", values=v)
        arr[v] = piv.reindex(loc["LocationID"]).to_numpy()
    loc["tmin"] = list(arr["MinTemp"])
    loc["tmax"] = list(arr["MaxTemp"])
    loc["rain"] = list(arr["Rainfall"])
    return loc


def bufo_params() -> dict:
    subprocess.run([sys.executable, str(ROOT / "motor_climex/cxp_to_params.py"),
                    "--cxp", str(BUFO_CXP), "--out", str(SCRATCH_JSON)], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    p = json.loads(SCRATCH_JSON.read_text())
    SCRATCH_JSON.unlink()
    return cl.clean(p)


def run_bufo() -> pd.DataFrame:
    off = read_climex_csv(BUFO_OUT)
    st = load_stations()
    st = st[st["CountryName"] == "Australia"]
    m = off.merge(st, left_on=["State", "Location"], right_on=["StateName", "LocationName"], how="left")
    falt = m["LocationID"].isna().sum()
    if falt:
        print(f"  Bufo: {falt} localidades sem estação correspondente (descartadas)")
    m = m[m["LocationID"].notna()].copy()
    P = ClimexParams(**bufo_params())
    rows = []
    for _, r in m.iterrows():
        res = run_climex(monthly_to_weekly_climate(r.tmin, r.tmax, r.rain, lat=r.Latitude), P)
        rows.append({"EI_py": res["EI"], "GI_py": res["GIa"], "CS_py": res["CS"],
                     "HS_py": res["HS"], "DS_py": res["DS"], "WS_py": res["WS"]})
    out = pd.concat([m[["State", "Location", "Latitude", "Longitude", "EI", "GI", "CS", "DS", "HS"]]
                     .reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    out.insert(0, "referencia", "Bufo marinus (estações, Austrália)")
    return out


# ------------------------------------------------------------------ CU_21 (CM10)
def cu21_params() -> dict:
    d = pd.read_excel(PARAM_XLSX, header=None)
    names = d.iloc[1].tolist()
    row = d[d[0].astype(str).str.strip() == "CU_21"].iloc[0].tolist()
    vals = {}
    for i, (n, v) in enumerate(zip(names, row)):
        if i == 0 or not isinstance(n, str):
            continue
        vals.setdefault(n.strip(), []).append(v)
    g = lambda k, j=0: float(vals[k][j])  # noqa: E731
    p = {k: g(k) for k in ("SM0", "SM1", "SM2", "SM3", "DV1", "DV2", "TTCS", "THCS", "DTCS",
                           "DHCS", "TTHS", "THHS", "DTHS", "DHHS", "SMDS", "HDS", "SMWS", "HWS", "PDD")}
    p["DV0"], p["DV3"] = g("DV0"), g("DV3")
    p["DVCS"] = g("DVCS")
    p["DVHS"] = g("DVHS")
    return cl.clean(p)


def run_cu21() -> pd.DataFrame:
    off = read_climex_csv(CU21_OUT)
    z = np.load(cl.NPZ10)
    pos = pd.Series(np.arange(len(z["location_id"])), index=z["location_id"])
    off = off[off["Location"].isin(pos.index)].copy()
    idx = pos.loc[off["Location"]].to_numpy()
    dlat = np.abs(z["lat"][idx] - off["Latitude"].to_numpy()).max()
    dlon = np.abs(z["lon"][idx] - off["Longitude"].to_numpy()).max()
    print(f"  CM10: {len(idx)} células pareadas por LocationID; |dlat|max={dlat:.3f}, |dlon|max={dlon:.3f}")
    res = cl.run_idx(cu21_params(), cl.NPZ10, idx)
    k = {kk: i for i, kk in enumerate(cl.KEYS)}
    out = off[["Location", "Latitude", "Longitude", "EI", "CS", "DS", "HS", "WS"]].reset_index(drop=True)
    for name, key in (("EI", "EI"), ("GI", "GIa"), ("CS", "CS"), ("HS", "HS"), ("DS", "DS"), ("WS", "WS")):
        out[f"{name}_py"] = res[:, k[key]]
    out.insert(0, "referencia", "CU_21 (CliMond CM10, hipótese)")
    return out


# ------------------------------------------------------------------ resumo
def summarize(df: pd.DataFrame, ref: str) -> list[dict]:
    rows = []
    for ix in INDICES:
        if ix not in df or f"{ix}_py" not in df:
            continue
        o = df[ix].astype(float)
        if ix != "EI" and ix != "GI":
            o = o.clip(upper=100)
        rows.append({"referencia": ref, "indice": ix, **metrics(o, df[f"{ix}_py"])})
    eo, ep = df["EI"].astype(float).to_numpy(), df["EI_py"].astype(float).to_numpy()
    ok = ~np.isnan(eo) & ~np.isnan(ep)
    eo, ep = eo[ok], ep[ok]
    for r in rows:
        if r["indice"] == "EI":
            r["pct_mesma_classe"] = 100 * np.mean(ei_class(eo) == ei_class(ep))
            r["pct_concord_EI0"] = 100 * np.mean((eo > 0) == (ep > 0))
            r["n_oficial_EI0"] = int((eo > 0).sum())
            r["n_python_EI0"] = int((ep > 0).sum())
    return rows


def fmt(x, nd=1):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "--"
    s = f"{x:.{nd}f}".replace(".", "{,}")
    return s.replace("-", "$-$")


def write_tex(tab: pd.DataFrame, path: Path):
    lab = {"Bufo marinus (estações, Austrália)": r"\textit{Bufo marinus}, estações (Austrália)$^{a}$",
           "CU_21 (CliMond CM10, hipótese)": r"Rodada CU\_21, CliMond CM10$^{b}$"}
    L = [r"\begin{table}[!htbp]", r"\centering", r"\small", r"\setlength{\tabcolsep}{3.5pt}",
         r"\caption{Comparação entre a reimplementação em Python e saídas do CLIMEX oficial "
         r"disponíveis (não há saída oficial para \textit{C.~partita}). Motor rodado com os "
         r"parâmetros dos arquivos de espécie e os mesmos dados climáticos. DAM = desvio "
         r"absoluto médio; Máx = maior desvio absoluto; $r$ = correlação de Pearson; "
         r"Idênt. = \% de valores iguais após arredondamento; Classe = \% de localidades na "
         r"mesma classe de EI (0; 0--10; 10--20; $\geq$20); EI$>$0 = \% de concordância "
         r"presença/ausência de adequabilidade. Estresses oficiais acima de 100 truncados em 100.}",
         r"\label{tab:equivalencia}",
         r"\begin{tabular}{llrrrrrrrr}", r"\toprule",
         r"Referência & Índice & $n$ & Média ofic. & Média Py & DAM & Máx & $r$ & Idênt. (\%) & Classe / EI$>$0 (\%) \\",
         r"\midrule"]
    first = True
    for ref, g in tab.groupby("referencia", sort=False):
        if not first:
            L.append(r"\midrule")
        first = False
        for j, (_, r) in enumerate(g.iterrows()):
            extra = ""
            if r["indice"] == "EI":
                extra = f"{fmt(r['pct_mesma_classe'])} / {fmt(r['pct_concord_EI0'])}"
            name = lab.get(ref, ref) if j == 0 else ""
            L.append(f"{name} & {r['indice']} & {int(r['n'])} & {fmt(r['media_oficial'])} & "
                     f"{fmt(r['media_python'])} & {fmt(r['mae'])} & {fmt(r['dif_max'])} & "
                     f"{fmt(r['r_pearson'], 2)} & {fmt(r['pct_identico'])} & {extra} \\\\")
    L += [r"\bottomrule", r"\end{tabular}",
          r"\par\smallskip{\footnotesize $^{a}$Saída oficial de 2005 (\textit{Compare Locations}), "
          r"banco de estações do CLIMEX; parâmetros do arquivo \textit{Bufo marinus - Cane toad.cxp} "
          r"(2003), com os índices de estresse de frio, calor e seca ativos. O motor usa "
          r"evapotranspiração aproximada (Hargreaves; coeficiente 0,8), não o balanço hídrico do CLIMEX.}",
          r"\end{table}"]
    path.write_text("\n".join(L) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sem-cm10", action="store_true", help="pula a comparação CU_21 em CM10")
    a = ap.parse_args()
    print("Bufo marinus ...")
    bufo = run_bufo()
    rows = summarize(bufo, bufo["referencia"].iloc[0])
    pts = [bufo]
    if not a.sem_cm10:
        print("CU_21 (CM10) ...")
        cu = run_cu21()
        rows += summarize(cu, cu["referencia"].iloc[0])
        pts.append(cu.sample(n=min(20000, len(cu)), random_state=1))
    tab = pd.DataFrame(rows)
    tab.to_csv(TAB / "equivalencia_climex.csv", index=False, float_format="%.4f")
    pd.concat(pts, ignore_index=True).to_csv(TAB / "equivalencia_climex_pontos.csv", index=False,
                                             float_format="%.3f")
    # Só a referência com parâmetros comprovados entra na tabela do artigo: a
    # atribuição de cu21.csv à linha CU_21 da planilha não se confirmou (o DS
    # oficial é zero em todas as células, incompatível com SMDS/HDS da linha).
    ART.mkdir(exist_ok=True)
    write_tex(tab[tab["referencia"].str.startswith("Bufo")], ART / "tab_equivalencia.tex")
    pd.set_option("display.width", 250)
    print(tab.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
