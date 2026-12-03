"""Síntese das rodadas de calibração CLIMEX (CU_1 a CU_24) nos dados atuais.

Resposta ao revisor: mostra, para cada rodada, o que mudou, quantas
ocorrências passaram a EI > 0 e quanto a área predita cresceu, separando
ajustes com ganho biológico plausível de ajustes que só "afrouxam" o modelo.

Configuração idêntica à usada no artigo para o modelo final:
- parâmetros: dados/rodadas.json (CU_1..CU_24; CU_24 = CU_23 com evap_coef 0,4);
- clima: CliMond CM30 V3, linha de base 1981-2010 (NPZ30_V3), grade completa
  (sem subamostragem) no recorte da América do Sul 82°W-34°W, 56°S-13°N
  (6.514 células);
- ocorrências: dados/ocorrencias_cuscuta_partita_limpas.csv (125 calibração,
  11 validação), atribuídas à célula mais próxima DENTRO do recorte (mesmo
  procedimento de 14_avaliacao_comparativa.py, que reproduz a mediana 40,2);
- área: células de 0,5° ponderadas por cos(lat) (km² = (111,32*0,5)² cos lat).

Para contexto, conta também as ocorrências de calibração com EI > 0 na linha
de base antiga (CM30 1961-1990, NPZ30), em que CU_1..CU_23 foram escolhidas.

Cada rodada é comparada com a sua rodada-base ("pai"): a rodada anterior com
menos parâmetros diferentes (empate -> a mais recente). As rodadas não formam
uma cadeia linear (CU_11-18 partem de CU_7; CU_19-23 de CU_17).
Custo marginal = Δárea(EI>0) / Δocorrências recuperadas, só quando Δn > 0.

Saídas: tabelas/sintese_rodadas.csv e artigo/tab_sintese_rodadas.tex
Uso: python 17_sintese_rodadas.py
"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
from climex_lote import NPZ30, NPZ30_V3, ROOT, bbox_idx, load_grid, run_idx  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
BBOX = (-82, -56, -34, 13)
STEP = 0.5
EVAP_PADRAO_MOTOR = 0.8  # ClimexParams.evap_coef quando a rodada não define

_spec = importlib.util.spec_from_file_location("calib", AQUI / "02_calibracao.py")
_cal = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_cal)
MOTIVOS = {k: v[1] for k, v in _cal.RODADAS.items()}
MOTIVOS["CU_24"] = ("Coef. evapotranspiração 0,4 (Cuscuta áfila); recupera pontos do semiárido "
                    "com MI = 0 na linha de base 1981-2010")

FASES = [  # (rótulo, rodadas)
    ("Temperatura, umidade e estresses (coef. ET 0,8)", [f"CU_{i}" for i in range(1, 11)]),
    ("Coeficiente de ET e limites de umidade", [f"CU_{i}" for i in range(11, 19)]),
    ("Estresse úmido e frio por graus-dia", [f"CU_{i}" for i in range(19, 24)]),
    ("Rodada final", ["CU_24"]),
]


def num(x, d=1):
    return f"{x:.{d}f}".replace(".", ",").replace("-", "$-$")


def fmtv(x):
    return f"{x:g}"


def norm(p):
    q = dict(p)
    q.setdefault("evap_coef", EVAP_PADRAO_MOTOR)
    return q


def diff(a, b):
    return {k: (a.get(k), b.get(k)) for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)}


def grade(npz):
    """Índices, lat e lon das células do recorte da América do Sul."""
    idx = bbox_idx(npz, BBOX)
    lat, lon, *_ = load_grid(str(npz))
    return idx, lat[idx], lon[idx]


def main():
    rod = {k: norm(v) for k, v in json.loads((BASE / "dados/rodadas.json").read_text()).items()}
    nomes = list(rod)
    occ = pd.read_csv(BASE / "dados/ocorrencias_cuscuta_partita_limpas.csv")
    cal, val = occ[occ.conjunto == "calibracao"], occ[occ.conjunto == "validacao"]

    # grade atual (V3) e antiga (1961-1990)
    idx3, lat3, lon3 = grade(NPZ30_V3)
    t3 = cKDTree(np.column_stack([lat3, lon3]))
    ic = t3.query(cal[["lat", "lon"]].values)[1]
    iv = t3.query(val[["lat", "lon"]].values)[1]
    area = (111.32 * STEP) ** 2 * np.cos(np.radians(lat3))
    A = area.sum()
    idx0, lat0, lon0 = grade(NPZ30)
    ic0 = cKDTree(np.column_stack([lat0, lon0])).query(cal[["lat", "lon"]].values)[1]

    res = {}
    for k in nomes:
        ei = run_idx(rod[k], NPZ30_V3, idx3)[:, 0]
        ei0 = run_idx(rod[k], NPZ30, idx0[np.unique(ic0)])[:, 0]
        ei0 = pd.Series(ei0, index=np.unique(ic0)).reindex(ic0).values
        res[k] = dict(ei=ei, ec=ei[ic], ev=ei[iv], ec0=ei0)
        print(k, f"cal {np.sum(ei[ic] > 0)}/{len(ic)}  área EI>0 {100 * area[ei > 0].sum() / A:.1f}%", flush=True)

    linhas = []
    for j, k in enumerate(nomes):
        r = res[k]
        if j == 0:
            pai, d = "", {}
        else:
            cands = [(len(diff(rod[c], rod[k])), -i, c) for i, c in enumerate(nomes[:j])]
            _, _, pai = min(cands)
            d = diff(rod[pai], rod[k])
        mud = "; ".join(f"{p} {fmtv(a)}→{fmtv(b)}" for p, (a, b) in d.items()) or "base"
        a0 = 100 * area[r["ei"] > 0].sum() / A
        a20 = 100 * area[r["ei"] >= 20].sum() / A
        lin = dict(
            rodada=k, rodada_base=pai, mudancas=mud,
            cal_n_EI_pos=int(np.sum(r["ec"] > 0)), cal_n=len(ic),
            cal_pct_EI_pos=round(100 * np.mean(r["ec"] > 0), 1),
            cal_pct_EI_ge20=round(100 * np.mean(r["ec"] >= 20), 1),
            cal_EI_mediana=round(float(np.median(r["ec"])), 1),
            val_n_EI_pos=int(np.sum(r["ev"] > 0)), val_n=len(iv),
            area_pct_EI_pos=round(a0, 2), area_pct_EI_ge20=round(a20, 2),
            area_Mkm2_EI_pos=round(area[r["ei"] > 0].sum() / 1e6, 3),
            area_Mkm2_EI_ge20=round(area[r["ei"] >= 20].sum() / 1e6, 3),
            cal_n_EI_pos_base1961_1990=int(np.sum(r["ec0"] > 0)),
            motivo=MOTIVOS.get(k, ""),
        )
        if pai:
            p = res[pai]
            dn = lin["cal_n_EI_pos"] - int(np.sum(p["ec"] > 0))
            da0 = a0 - 100 * area[p["ei"] > 0].sum() / A
            da20 = a20 - 100 * area[p["ei"] >= 20].sum() / A
            ganhos = int(np.sum((r["ec"] > 0) & (p["ec"] <= 0)))
            perdas = int(np.sum((r["ec"] <= 0) & (p["ec"] > 0)))
            lin.update(delta_cal_n=dn, cal_recuperadas=ganhos, cal_perdidas=perdas,
                       delta_area_pp_EI_pos=round(da0, 2), delta_area_pp_EI_ge20=round(da20, 2),
                       delta_area_Mkm2_EI_pos=round(da0 / 100 * A / 1e6, 3),
                       custo_pp_por_ocorrencia=round(da0 / dn, 2) if dn > 0 else np.nan,
                       custo_mil_km2_por_ocorrencia=round(da0 / 100 * A / 1e3 / dn, 1) if dn > 0 else np.nan)
        linhas.append(lin)
    df = pd.DataFrame(linhas)
    # linhagem do modelo final
    lin_final, k = [], "CU_24"
    base = dict(zip(df.rodada, df.rodada_base))
    while k:
        lin_final.append(k)
        k = base[k]
    df["na_linhagem_final"] = df.rodada.isin(lin_final)
    df.to_csv(BASE / "tabelas/sintese_rodadas.csv", index=False)
    print(df.drop(columns=["motivo"]).to_string())
    print("linhagem:", " <- ".join(lin_final))
    escrever_tex(df, lin_final[::-1], A)


def tex_mud(s):
    import re
    s = re.sub(r" \S+→", " ", s)  # só o novo valor (o anterior está na rodada-base)
    return (s.replace("→", r"$\to$").replace("_", r"\_").replace("evap\\_coef", "ET")
            .replace("-", "$-$").replace(".", ","))


def linha_tex(r):
    dn = "" if pd.isna(r.get("delta_cal_n")) else (f"{int(r.delta_cal_n):+d}" if r.delta_cal_n else "0").replace("-", "$-$")
    da = "" if pd.isna(r.get("delta_area_pp_EI_pos")) else \
        (f"{r.delta_area_pp_EI_pos:+.1f}".replace(".", ",").replace("-", "$-$"))
    cu = "" if pd.isna(r.get("custo_pp_por_ocorrencia")) else num(r.custo_pp_por_ocorrencia, 2)
    return (f"{r.rodada.replace('_', chr(92) + '_')} & {tex_mud(r.mudancas)} & "
            f"{r.cal_n_EI_pos} ({num(r.cal_pct_EI_pos)}) & {r.val_n_EI_pos} & "
            f"{num(r.area_pct_EI_pos)} & {num(r.area_pct_EI_ge20)} & {dn} & {da} & {cu} \\\\")


CAB = r"""\toprule
Rodada & Novos valores & Cal.\ EI$>$0 & Val. & \multicolumn{2}{c}{Área (\%)} & $\Delta n$ & $\Delta$área & Custo \\
\cmidrule(lr){5-6}
 & & $n$ (\%) & $n$/11 & EI$>$0 & EI$\geq$20 & & (p.p.) & (p.p./oc.) \\
\midrule"""


def escrever_tex(df, linhagem, A):
    d = df.set_index("rodada")
    out = [r"% Gerado por scripts/17_sintese_rodadas.py -- não editar à mão.",
           r"% Tabela principal: linhagem do modelo final; tabela suplementar: todas as rodadas.",
           r"\begin{table}[!htbp]", r"\centering",
           r"\caption{Síntese da calibração do CLIMEX ao longo da linhagem que levou ao modelo final "
           r"(CU\_24). Cada rodada parte da rodada-base listada na linha anterior. Valores recalculados com "
           r"os dados atuais: 125 ocorrências de calibração, 11 de validação, CliMond 1981--2010 (30'), "
           r"área da América do Sul (82°W--34°W, 56°S--13°N) ponderada por $\cos(\text{lat})$. "
           r"$\Delta n$: variação no número de ocorrências de calibração com EI$>$0; $\Delta$área: variação "
           r"da área com EI$>$0 (pontos percentuais); custo: $\Delta$área/$\Delta n$ quando $\Delta n>0$ (negativo: a área diminuiu ao recuperar ocorrências). "
           r"Novos valores: parâmetros alterados em relação à rodada-base (CU\_1: DV0 15, DV1 25, DV2 33, DV3 38, SM0 0,1, SM1 0,3, SM2 1,0, SM3 1,5, TTCS 5, THCS $-$0,001, TTHS 39, THHS 0,001, SMDS 0,1, HDS $-$0,005, SMWS 1,5, HWS 0,002, PDD 600). ET: coeficiente de evapotranspiração (CU\_1: 0,8, padrão do motor).}",
           r"\label{tab:sintese_rodadas}", r"\small", r"\setlength{\tabcolsep}{2.5pt}",
           r"\begin{tabular}{@{}l>{\raggedright\arraybackslash}p{2.8cm}rrrrrrr@{}}", CAB]
    out += [linha_tex(pd.Series(d.loc[k].to_dict() | {"rodada": k})) for k in linhagem]
    out += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]

    # suplementar: todas as rodadas por fase
    out += [r"% ---- Tabela suplementar (todas as rodadas) ----",
            r"\begin{table}[!htbp]", r"\centering",
            r"\caption{Todas as rodadas de calibração do CLIMEX, agrupadas por fase. Rodada-base entre "
            r"parênteses; demais convenções como na Tabela~\ref{tab:sintese_rodadas}.}",
            r"\label{tab:sintese_rodadas_sup}", r"\small", r"\setlength{\tabcolsep}{2.5pt}",
            r"\begin{tabular}{@{}l>{\raggedright\arraybackslash}p{2.8cm}rrrrrrr@{}}", CAB]
    for i, (rot, ks) in enumerate(FASES):
        if i:
            out.append(r"\midrule")
        out.append(rf"\multicolumn{{9}}{{@{{}}l}}{{\textit{{{rot}}}}} \\")
        for k in ks:
            r = d.loc[k].rename(None).to_dict() | {"rodada": k}
            if r["rodada_base"]:
                r["mudancas"] = f"({r['rodada_base']}) " + r["mudancas"]
            out.append(linha_tex(pd.Series(r)))
    out += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    # Tabela principal e suplementar em arquivos separados (texto principal / apêndice)
    txt = "\n".join(out) + "\n"
    marca = "% ---- Tabela suplementar (todas as rodadas) ----"
    principal, sup = txt.split(marca, 1)
    (BASE / "artigo").mkdir(exist_ok=True)
    (BASE / "artigo/tab_sintese_rodadas.tex").write_text(principal)
    (BASE / "artigo/tab_sintese_rodadas_sup.tex").write_text(
        "% Gerado por scripts/17_sintese_rodadas.py -- não editar à mão.\n" + marca + sup)


if __name__ == "__main__":
    if "--so-tex" in sys.argv:  # regenera só o .tex a partir do CSV já calculado
        t = pd.read_csv(BASE / "tabelas/sintese_rodadas.csv", keep_default_na=False, na_values=[""])
        t["rodada_base"] = t.rodada_base.fillna("")
        b, k, lf = dict(zip(t.rodada, t.rodada_base)), "CU_24", []
        while k:
            lf.append(k)
            k = b[k]
        escrever_tex(t, lf[::-1], None)
    else:
        main()
