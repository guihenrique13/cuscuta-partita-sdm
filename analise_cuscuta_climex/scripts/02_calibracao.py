"""Calibração manual (tentativa e erro, como no manual do CLIMEX, sec. 6.1)
dos parâmetros de Cuscuta partita. Cada rodada é uma linha 'CU_n' no formato
da planilha modelo Parameters_Tested.xlsx.

Taxas seguem a convenção do CLIMEX (THCS/DHCS/HDS negativas); o wrapper
converte para o motor.

Métricas por rodada:
- cal_EI>0 / cal_EI>=10 / cal_EI>=20: % das ocorrências de calibração (Brasil)
  em cada classe de EI;
- val_*: idem para as ocorrências de validação (fora do Brasil) — só olhadas
  para conferir, não usadas para escolher parâmetros;
- area_EI>0_AS / area_EI>=20_AS: % das células da América do Sul (CM30)
  preditas como adequadas (controle contra modelo 'tudo adequado').
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from climex_lote import NPZ10, NPZ30, ROOT, bbox_idx, nearest_idx, run_idx  # noqa: E402

BASE = ROOT / "analise_cuscuta_climex"
BBOX_AS = (-82, -56, -34, 13)

# Ponto de partida (CU_1): literatura de germinação de Cuscuta + template
# semiárido do CLIMEX. As demais rodadas mudam um grupo de cada vez.
CU1 = dict(
    SM0=0.1, SM1=0.3, SM2=1.0, SM3=1.5,
    DV0=15, DV1=25, DV2=33, DV3=38,
    LT1=0, LT0=0, DPD0=0, DPT0=0, DPT1=0, DPD=0, DPSW=0,
    TTCS=5, THCS=-0.001, DTCS=0, DHCS=0, TTCSA=0, THCSA=0,
    TTHS=39, THHS=0.001, DTHS=0, DHHS=0,
    SMDS=0.1, HDS=-0.005, SMWS=1.5, HWS=0.002,
    PDD=600,
)


def v(base, **kw):
    d = dict(base)
    d.update(kw)
    return d


RODADAS = {}
RODADAS["CU_1"] = (CU1, "Base: temperaturas cardeais de germinação de Cuscuta; umidade do template semiárido")
RODADAS["CU_2"] = (v(CU1, DV0=12, DV1=22), "DV0/DV1 menores: planalto (Diamantina ~1200 m) com EI baixo")
RODADAS["CU_3"] = (v(CU1, DV0=12, DV1=22, DV2=32, DV3=36), "DV2/DV3 menores, testar sensibilidade ao calor")
RODADAS["CU_4"] = (v(CU1, DV0=12, DV1=22, SM1=0.2, SM2=0.8), "SM1/SM2 menores (espécie de ambiente seco)")
RODADAS["CU_5"] = (v(CU1, DV0=12, DV1=22, SM1=0.2, SM2=0.8, SMWS=1.2, HWS=0.005), "Estresse úmido mais forte (limitar Amazônia)")
RODADAS["CU_6"] = (v(CU1, DV0=12, DV1=22, SM1=0.2, SM2=0.8, SMWS=1.1, HWS=0.01), "Estresse úmido ainda mais forte")
RODADAS["CU_7"] = (v(CU1, DV0=12, DV1=22, SM1=0.2, SM2=0.8, SMWS=1.2, HWS=0.005, SMDS=0.05, HDS=-0.002), "Estresse seco mais brando (Caatinga é seca metade do ano)")
RODADAS["CU_8"] = (v(CU1, DV0=12, DV1=22, SM1=0.2, SM2=0.8, SMWS=1.2, HWS=0.005, SMDS=0.05, HDS=-0.002, TTCS=8, THCS=-0.002), "Estresse de frio mais forte (ausente no Sul do Brasil)")
RODADAS["CU_9"] = (v(CU1, DV0=12, DV1=22, SM1=0.2, SM2=0.8, SMWS=1.2, HWS=0.005, SMDS=0.05, HDS=-0.002, TTCS=8, THCS=-0.002, PDD=800), "PDD maior")
RODADAS["CU_10"] = (v(CU1, DV0=12, DV1=22, SM1=0.2, SM2=0.8, SMWS=1.2, HWS=0.005, SMDS=0.05, HDS=-0.002, TTCS=8, THCS=-0.002, TTHS=40, THHS=0.002), "Estresse de calor TTHS 40 / THHS 0,002")

# CU_1-CU_10 deixaram ~1/3 das ocorrências da Caatinga seca (<700 mm/ano) com
# MI = 0: o balanço hídrico do motor (Hargreaves, coef. 0,8) nunca umedece o
# solo ali. O manual (sec. 5.3.3) permite ajustar o coeficiente de
# evapotranspiração por espécie ("reduz com menor área foliar"): Cuscuta é
# áfila e as hospedeiras são ervas anuais, então testamos 0,6-0,4.
B7 = RODADAS["CU_7"][0]
RODADAS["CU_11"] = (v(B7, evap_coef=0.6), "Coef. evapotranspiração 0,6")
RODADAS["CU_12"] = (v(B7, evap_coef=0.5), "Coef. evapotranspiração 0,5")
RODADAS["CU_13"] = (v(B7, evap_coef=0.4), "Coef. evapotranspiração 0,4")
RODADAS["CU_14"] = (v(B7, evap_coef=0.5, SM0=0.02, SM1=0.15), "SM0/SM1 menores com coef. 0,5")
RODADAS["CU_15"] = (v(B7, evap_coef=0.5, SM0=0.02, SM1=0.15, SMWS=1.3, HWS=0.01), "Idem + estresse úmido SMWS 1,3 / HWS 0,01")
RODADAS["CU_16"] = (v(B7, evap_coef=0.5, SM0=0.02, SM1=0.15, SMWS=1.2, HWS=0.02), "Idem + estresse úmido SMWS 1,2 / HWS 0,02")
RODADAS["CU_17"] = (v(B7, evap_coef=0.5, SM0=0.02, SM1=0.15, SMWS=1.3, HWS=0.01, TTCS=10, THCS=-0.002), "Frio TTCS 10 / THCS -0,002")
RODADAS["CU_18"] = (v(B7, evap_coef=0.5, SM0=0.02, SM1=0.15, SMWS=1.3, HWS=0.01, DV0=15, DV1=24), "DV0 15 / DV1 24 (volta ao limite de germinação)")

# CU_17 acerta calibração/validação, mas prevê Amazônia e Pampa como ótimos.
# Estresse úmido mais forte e frio por graus-dia (DTCS/DHCS): o planalto de
# Diamantina (~35 GD/semana no inverno acima de 12 °C) passa, o Sul (~17) não.
B17 = RODADAS["CU_17"][0]
RODADAS["CU_19"] = (v(B17, SMWS=1.2, HWS=0.01), "Estresse úmido SMWS 1,2 / HWS 0,01")
RODADAS["CU_20"] = (v(B17, SMWS=1.2, HWS=0.01, DTCS=25, DHCS=-0.0005), "Idem + frio por graus-dia DTCS 25 / DHCS -0,0005")
RODADAS["CU_21"] = (v(B17, SMWS=1.2, HWS=0.01, DTCS=25, DHCS=-0.001), "Idem, DHCS -0,001")
RODADAS["CU_22"] = (v(B17, SMWS=1.15, HWS=0.015, DTCS=25, DHCS=-0.001), "Estresse úmido SMWS 1,15 / HWS 0,015")
RODADAS["CU_23"] = (v(B17, SMWS=1.2, HWS=0.01, DTCS=30, DHCS=-0.001), "DTCS 30")
RODADAS["CU_24"] = (v(RODADAS["CU_23"][0], evap_coef=0.4),
                   "Rodada final: CU_23 com coeficiente de evapotranspiração 0,4 (base CliMond V3)")


def metricas(ei_cal, ei_val, ei_as):
    pct = lambda a, t: 100 * np.mean(a >= t) if t > 0 else 100 * np.mean(a > 0)
    return {
        "cal_EI>0": pct(ei_cal, 0), "cal_EI>=10": pct(ei_cal, 10), "cal_EI>=20": pct(ei_cal, 20),
        "cal_EI_mediana": float(np.median(ei_cal)),
        "val_EI>0": pct(ei_val, 0), "val_EI>=10": pct(ei_val, 10), "val_EI>=20": pct(ei_val, 20),
        "area_EI>0_AS": pct(ei_as, 0), "area_EI>=20_AS": pct(ei_as, 20),
    }


def main(nomes=None):
    cal = pd.read_csv(BASE / "dados/ocorrencias_calibracao.csv")
    val = pd.read_csv(BASE / "dados/ocorrencias_validacao.csv")
    i_cal = nearest_idx(NPZ10, cal.lat.values, cal.lon.values)
    i_val = nearest_idx(NPZ10, val.lat.values, val.lon.values)
    i_as = bbox_idx(NPZ30, BBOX_AS)

    linhas = []
    for nome, (p, motivo) in RODADAS.items():
        if nomes and nome not in nomes:
            continue
        ei_cal = run_idx(p, NPZ10, i_cal)[:, 0]
        ei_val = run_idx(p, NPZ10, i_val)[:, 0]
        ei_as = run_idx(p, NPZ30, i_as)[:, 0]
        m = metricas(ei_cal, ei_val, ei_as)
        linhas.append({"rodada": nome, **p, **{k: round(x, 1) for k, x in m.items()}, "motivo": motivo})
        print(nome, {k: round(x, 1) for k, x in m.items()}, flush=True)

    out = BASE / "tabelas/rodadas_calibracao.csv"
    df = pd.DataFrame(linhas)
    if out.exists() and nomes:
        old = pd.read_csv(out)
        df = pd.concat([old[~old.rodada.isin(df.rodada)], df])
    df.to_csv(out, index=False)
    (BASE / "dados/rodadas.json").write_text(json.dumps({k: v[0] for k, v in RODADAS.items()}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:] or None)
