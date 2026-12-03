"""Gera as planilhas no formato dos modelos da disciplina:

- tabelas/Parameters_Tested_Cuscuta_partita.xlsx: todas as rodadas (CU_n)
  no layout de Parameters_Tested.xlsx + colunas de resultado;
- tabelas/CLIMEX_parameter_Cuscuta_partita.xlsx: parâmetros finais com
  referências, dados fisiológicos da literatura, validação ponto a ponto e
  lista de referências.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

sys.path.insert(0, str(Path(__file__).parent))
from climex_lote import NPZ10, ROOT, nearest_idx, run_idx  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
FINAL = "CU_23"
BOLD = Font(bold=True)
HEAD = PatternFill("solid", fgColor="DDEBF7")
WRAP = Alignment(wrap_text=True, vertical="top")

rodadas = json.loads((BASE / "dados/rodadas.json").read_text())
metr = pd.read_csv(BASE / "tabelas/rodadas_calibracao.csv").set_index("rodada")


def classe(ei):
    return "Inadequado" if ei <= 0 else "Marginal" if ei < 10 else "Adequado" if ei < 20 else "Ótimo"


# ---------------------------------------------------------------- testadas
dst = BASE / "tabelas/Parameters_Tested_Cuscuta_partita.xlsx"
shutil.copy(ROOT / "data/processed/climex_params/Parameters_Tested.xlsx", dst)
wb = load_workbook(dst)
ws = wb["Sheet1"]
ws.title = "Parametros_testados"
for row in ws.iter_rows(min_row=3, max_row=ws.max_row):
    for c in row:
        c.value = None

cols = {ws.cell(2, j).value: j for j in range(2, 53) if ws.cell(2, j).value}
# colunas repetidas no modelo (DV0/DV3/MTS/*DV4 aparecem de novo em AQ-AY)
fixas = {"AQ": "DV0", "AR": "DV3", "AS": 7, "AT": "DVCS", "AU": 100, "AV": 7, "AW": "DVHS", "AX": 100, "AY": 7}
extra = ["evap_coef", "cal_EI>0", "cal_EI>=10", "cal_EI>=20", "cal_EI_mediana",
         "val_EI>0", "val_EI>=10", "val_EI>=20", "area_EI>0_AS", "area_EI>=20_AS", "motivo"]
rotulo = {
    "evap_coef": "Coef. evapotranspiração", "cal_EI>0": "% calib. EI>0", "cal_EI>=10": "% calib. EI≥10",
    "cal_EI>=20": "% calib. EI≥20", "cal_EI_mediana": "EI mediano calib.", "val_EI>0": "% valid. EI>0",
    "val_EI>=10": "% valid. EI≥10", "val_EI>=20": "% valid. EI≥20", "area_EI>0_AS": "% área Am. Sul EI>0",
    "area_EI>=20_AS": "% área Am. Sul EI≥20", "motivo": "O que mudou / por quê",
}
c0 = 53  # BA
ws.cell(1, c0, "Resultados (motor aberto, CliMond 10'; área em 30')").font = BOLD
for k, name in enumerate(extra):
    ws.cell(2, c0 + k, rotulo[name]).font = BOLD
    ws.column_dimensions[get_column_letter(c0 + k)].width = 14
ws.column_dimensions[get_column_letter(c0 + len(extra) - 1)].width = 60

for i, (nome, p) in enumerate(rodadas.items()):
    r = 3 + i
    p = dict(p)
    p.setdefault("evap_coef", 0.8)
    p["DVCS"], p["DVHS"] = p["DV0"], p["DV3"]
    ws.cell(r, 1, nome + (" (FINAL)" if nome == FINAL else ""))
    for j in range(2, 42):
        key = ws.cell(2, j).value
        ws.cell(r, j, p.get(key, 0))
    for letra, val in fixas.items():
        j = ws[f"{letra}2"].column
        ws.cell(r, j, p[val] if isinstance(val, str) else val)
    ws.cell(r, cols["PDD"], p["PDD"])
    for k, name in enumerate(extra):
        ws.cell(r, c0 + k, p["evap_coef"] if name == "evap_coef" else metr.loc[nome, name])
    if nome == FINAL:
        for j in range(1, c0 + len(extra)):
            ws.cell(r, j).fill = PatternFill("solid", fgColor="FFF2CC")
wb.save(dst)

# ---------------------------------------------------------------- final
p = rodadas[FINAL]
occ = pd.read_csv(BASE / "dados/ocorrencias_cuscuta_partita_limpas.csv")
res = run_idx(p, NPZ10, nearest_idx(NPZ10, occ.lat.values, occ.lon.values))
occ["EI"], occ["GIa"] = res[:, 0].round(1), res[:, 1].round(1)
for k, n in zip(("CS", "HS", "DS", "WS"), range(4, 8)):
    occ[k] = res[:, n].round(1)
occ["classe_EI"] = occ.EI.map(classe)
occ.to_csv(BASE / "tabelas/ei_por_ocorrencia.csv", index=False)

REF = {
    1: "SARIĆ-KRSMANOVIĆ, M. et al. Temperature effects on Cuscuta campestris Yunk. seed germination. Pesticidi i Fitomedicina, v. 28, n. 3, p. 187-193, 2013. DOI: 10.2298/PIF1303187S.",
    2: "BENVENUTI, S. et al. Germination ecology, emergence and host detection in Cuscuta campestris. Weed Research, v. 45, n. 4, p. 270-278, 2005. DOI: 10.1111/j.1365-3180.2005.00460.x.",
    3: "CRUZ NETO, O. et al. A holoparasitic plant severely reduces the vegetative and reproductive performance of its host plant in the Caatinga, a Brazilian seasonally dry forest. Acta Botanica Brasilica, v. 31, n. 1, p. 147-152, 2017. DOI: 10.1590/0102-33062016abb0361.",
    4: "NEPOMUCENO, S. C.; BURIL, M. T. Disentangling Cuscuta identification in Brazil: a first taxonomic contribution to the northeast region species. Rodriguésia, v. 72, e01852019, 2021. DOI: 10.1590/2175-7860202172058.",
    5: "KRITICOS, D. J. et al. CLIMEX Version 4: exploring the effects of climate on plants, animals and diseases. Canberra: CSIRO, 2015. 184 p.",
    6: "SILVA, R. S. et al. Assessing the impact of global warming on worldwide open field tomato cultivation through CSIRO-Mk3·0 global climate model. The Journal of Agricultural Science, v. 155, n. 3, p. 407-420, 2017. DOI: 10.1017/S0021859616000654.",
    7: "KRITICOS, D. J. et al. CliMond: global high-resolution historical and future scenario climate surfaces for bioclimatic modelling. Methods in Ecology and Evolution, v. 3, n. 1, p. 53-64, 2012. DOI: 10.1111/j.2041-210X.2011.00134.x.",
    8: "SUTHERST, R. W.; MAYWALD, G. F. A computerised system for matching climates in ecology. Agriculture, Ecosystems & Environment, v. 13, n. 3-4, p. 281-299, 1985. DOI: 10.1016/0167-8809(85)90016-7.",
    9: "GBIF.org; iDigBio; iNaturalist. Registros de ocorrência de Cuscuta partita (ver data/processed/cuscuta_dados_geral_regularizado.csv).",
}

TAB = [
    # índice, parâmetro, mnemônico, valor, unidade, refs, justificativa
    ("Temperatura", "Temperatura limite inferior", "DV0", p["DV0"], "°C", "1, 2", "Germinação nula a 15 °C em C. campestris (1, 2); reduzido para 12 °C na calibração para manter ocorrências do planalto de Diamantina-MG (~1.200 m) com EI > 0."),
    ("Temperatura", "Temperatura ótima inferior", "DV1", p["DV1"], "°C", "1", "Faixa de germinação crescente entre 15 e 30 °C (1); ajustado junto com DV0."),
    ("Temperatura", "Temperatura ótima superior", "DV2", p["DV2"], "°C", "1", "Germinação máxima a 30-33 °C (1)."),
    ("Temperatura", "Temperatura limite superior", "DV3", p["DV3"], "°C", "1", "Sem germinação a ≥ 39 °C (1)."),
    ("Umidade", "Umidade do solo limite inferior", "SM0", p["SM0"], "–", "3, calibração", "Espécie anual da Caatinga, ativa só na estação chuvosa sobre ervas anuais (Zornia diphylla) (3); valor baixo para manter áreas < 500 mm/ano."),
    ("Umidade", "Umidade do solo ótima inferior", "SM1", p["SM1"], "–", "calibração", "Ajustado às ocorrências do semiárido."),
    ("Umidade", "Umidade do solo ótima superior", "SM2", p["SM2"], "–", "calibração", "Ajustado."),
    ("Umidade", "Umidade do solo limite superior", "SM3", p["SM3"], "–", "6", "Valor na faixa usada para plantas tropicais em CLIMEX (6)."),
    ("Umidade", "Coeficiente de evapotranspiração", "—", p["evap_coef"], "–", "5", "Manual CLIMEX (5, sec. 5.3.3): padrão 0,8; reduz com menor área foliar. Cuscuta é áfila; 0,5 foi o menor valor que tirou as ocorrências da Caatinga seca de MI = 0."),
    ("Estresse de frio", "Limiar de temperatura", "TTCS", p["TTCS"], "°C", "calibração", "Espécie tropical; limita Andes e Sul."),
    ("Estresse de frio", "Taxa de acúmulo (temperatura)", "THCS", p["THCS"], "semana⁻¹", "calibração", ""),
    ("Estresse de frio", "Limiar de graus-dia", "DTCS", p["DTCS"], "°C·dia/semana", "calibração", "Separa o inverno do Sul (~17 GD/semana) do planalto de MG (~35 GD/semana)."),
    ("Estresse de frio", "Taxa de acúmulo (graus-dia)", "DHCS", p["DHCS"], "semana⁻¹", "calibração", ""),
    ("Estresse de calor", "Limiar de temperatura", "TTHS", p["TTHS"], "°C", "1", "Acima do limite de germinação (39 °C) (1)."),
    ("Estresse de calor", "Taxa de acúmulo", "THHS", p["THHS"], "semana⁻¹", "calibração", "Pouco ativo na América do Sul com médias mensais."),
    ("Estresse de seca", "Limiar de umidade", "SMDS", p["SMDS"], "–", "3, calibração", "Brando: a espécie sobrevive à seca como semente."),
    ("Estresse de seca", "Taxa de acúmulo", "HDS", p["HDS"], "semana⁻¹", "calibração", ""),
    ("Estresse úmido", "Limiar de umidade", "SMWS", p["SMWS"], "–", "calibração", "Ausência de registros na Amazônia úmida."),
    ("Estresse úmido", "Taxa de acúmulo", "HWS", p["HWS"], "semana⁻¹", "calibração", ""),
    ("Graus-dia", "Graus-dia por geração (acima de DV0)", "PDD", p["PDD"], "°C·dia", "calibração", "Ciclo anual curto; sem dado específico para C. partita."),
]

wb = Workbook()
ws = wb.active
ws.title = "Parametros_finais"
ws.append([f"Tabela 1. Parâmetros CLIMEX usados para Cuscuta partita (rodada {FINAL})"])
ws["A1"].font = Font(bold=True, size=12)
ws.append(["Índice", "Parâmetro", "Mnemônico", "Valor", "Unidade", "Referência", "Justificativa"])
for c in ws[2]:
    c.font, c.fill = BOLD, HEAD
for row in TAB:
    ws.append(list(row))
ws.append([])
ws.append(["Processos não usados: Light Index, Diapause Index, estresses de interação (CDX, CWX, HDX, HWX)."])
ws.append(["Taxas de frio/seca em convenção CLIMEX (negativas). Referências numeradas na aba 'Referencias'."])
for col, w in zip("ABCDEFG", (16, 36, 12, 9, 14, 14, 90)):
    ws.column_dimensions[col].width = w
for r in ws.iter_rows(min_row=3):
    for c in r:
        c.alignment = WRAP

ws = wb.create_sheet("Dados_fisiologicos")
ws.append(["Dados de literatura usados para as temperaturas cardeais (congênere C. campestris; não há ensaio publicado para C. partita)"])
ws["A1"].font = BOLD
ws.append(["Temperatura (°C)", "Resultado", "Espécie", "Referência"])
for c in ws[2]:
    c.font, c.fill = BOLD, HEAD
for row in [(15, "Sem germinação (sementes escarificadas)", "C. campestris", 1),
            ("30 e 33", "Germinação máxima", "C. campestris", 1),
            ("≥ 39", "Sem germinação", "C. campestris", 1),
            ("< 15", "Germinação desprezível", "C. campestris", 2),
            ("~30", "Germinação ótima", "C. campestris", 2)]:
    ws.append(list(row))
ws.append([])
ws.append(["Observação de campo", "Ocorre na Caatinga (Parnamirim-PE, 8°05'S 39°34'W) parasitando Zornia diphylla, erva anual da estação chuvosa", "C. partita", 3])
for col, w in zip("ABCD", (18, 70, 16, 12)):
    ws.column_dimensions[col].width = w

ws = wb.create_sheet("Validacao")
val = occ[occ.conjunto == "validacao"]
ws.append(["Validação: ocorrências fora do Brasil, não usadas na calibração (CliMond 10')"])
ws["A1"].font = BOLD
hdr = ["País", "Localidade", "Ano", "Lat", "Lon", "EI", "Classe", "CS", "DS", "WS"]
ws.append(hdr)
for c in ws[2]:
    c.font, c.fill = BOLD, HEAD
for _, o in val.iterrows():
    ws.append([o.pais, o.locality if isinstance(o.locality, str) else "", None if pd.isna(o.year) else int(o.year),
               o.lat, o.lon, o.EI, o.classe_EI, o.CS, o.DS, o.WS])
cal = occ[occ.conjunto == "calibracao"]
ws.append([])
resumo = [
    ("Calibração (Brasil)", len(cal), (cal.EI > 0).mean(), (cal.EI >= 10).mean(), (cal.EI >= 20).mean()),
    ("Validação (fora do Brasil)", len(val), (val.EI > 0).mean(), (val.EI >= 10).mean(), (val.EI >= 20).mean()),
]
ws.append(["Conjunto", "n", "% EI > 0", "% EI ≥ 10", "% EI ≥ 20"])
for c in ws[ws.max_row]:
    c.font, c.fill = BOLD, HEAD
for nome, n, a, b, c in resumo:
    ws.append([nome, n, round(100 * a, 1), round(100 * b, 1), round(100 * c, 1)])
for col, w in zip("ABCDEFGHIJ", (26, 50, 8, 9, 9, 8, 12, 8, 8, 8)):
    ws.column_dimensions[col].width = w

ws = wb.create_sheet("Referencias")
ws.append(["Nº", "Referência (ABNT)"])
for c in ws[1]:
    c.font, c.fill = BOLD, HEAD
for k, t in REF.items():
    ws.append([k, t])
ws.column_dimensions["B"].width = 150
wb.save(BASE / "tabelas/CLIMEX_parameter_Cuscuta_partita.xlsx")

print(val[["pais", "lat", "lon", "EI", "classe_EI", "CS", "WS"]].to_string())
for r in resumo:
    print(r)
