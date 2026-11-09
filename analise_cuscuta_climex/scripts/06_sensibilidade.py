"""Análise de sensibilidade dos parâmetros CLIMEX (rodada final CU_24).

Protocolo de Taylor & Kumar (2012): um parâmetro alterado por vez, demais
fixos na rodada final.
- Temperaturas (DV0–DV3, TTCS, DTCS, TTHS): ±1 e ±2 °C.
- Umidade (SM0–SM3, SMDS, SMWS): −0,02, −0,01, +0,01, +0,02 (valor absoluto).
- Taxas de estresse (THCS, DHCS, THHS, HDS, HWS), PDD e coef. de evaporação:
  ±10 % (escolha própria; a literatura não fixa esse passo).

Métricas por alteração, na América do Sul (CliMond 30', baseline 1981-2010 V3):
área com EI > 0 e com EI ≥ 20 (milhões de km²) e sua variação relativa; R²
célula a célula entre EI base e alterado; ocorrências por classe de EI e
ocorrências que passam a EI = 0.

Uso:
    python 06_sensibilidade.py              # amostra sistemática de 1 a cada 4 células
    python 06_sensibilidade.py --completo   # todas as células
"""
import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from climex_lote import KEYS, NPZ30_V3, ROOT, bbox_idx, load_grid, nearest_idx, run_idx  # noqa: E402

_spec = importlib.util.spec_from_file_location("mapas", Path(__file__).parent / "03_mapas.py")
mapas = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mapas)

BASE = ROOT / "analise_cuscuta_climex"
FIG = BASE / "figuras"
TAB = BASE / "tabelas"
BBOX = mapas.REGIOES["america_sul"]
STEP = 0.5

TEMP = ["DV0", "DV1", "DV2", "DV3", "TTCS", "DTCS", "TTHS"]
UMID = ["SM0", "SM1", "SM2", "SM3", "SMDS", "SMWS"]
TAXA = ["THCS", "DHCS", "THHS", "HDS", "HWS", "PDD", "evap_coef"]


def km2(lat, step):
    # mesma fórmula de 05_estatisticas.py (aquele script roda tudo ao ser importado)
    return (111.32 * step) ** 2 * np.cos(np.radians(lat))


def alteracoes(p):
    """Lista (parâmetro, grupo, rótulo do passo, dicionário alterado)."""
    out = []
    for k in TEMP:
        for d in (-2, -1, 1, 2):
            out.append((k, "temperatura", f"{d:+d} °C", d, {**p, k: p[k] + d}))
    for k in UMID:
        for d in (-0.02, -0.01, 0.01, 0.02):
            out.append((k, "umidade", f"{d:+.2f}", d, {**p, k: round(max(p[k] + d, 0.0), 4)}))
    for k in TAXA:
        for f in (-0.1, 0.1):
            # taxas negativas (convenção CLIMEX) alteradas na magnitude
            out.append((k, "taxa", f"{f:+.0%}", f, {**p, k: p[k] * (1 + f)}))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--completo", action="store_true")
    a = ap.parse_args()
    t0 = time.time()

    p = json.loads((BASE / "dados/rodadas.json").read_text())["CU_24"]
    passo = 1 if a.completo else 4
    idx_g = bbox_idx(NPZ30_V3, BBOX)[::passo]
    lat_all, lon_all, *_ = load_grid(str(NPZ30_V3))
    lat, lon = lat_all[idx_g], lon_all[idx_g]
    area = km2(lat, STEP) * passo  # cada célula amostrada representa `passo` células

    occ = pd.read_csv(BASE / "dados/ocorrencias_cuscuta_partita_limpas.csv")
    cal = occ[occ.conjunto == "calibracao"]
    val = occ[occ.conjunto == "validacao"]
    idx_o = nearest_idx(NPZ30_V3, occ.lat.values, occ.lon.values)
    idx = np.concatenate([idx_g, idx_o])
    ng = len(idx_g)
    iei = KEYS.index("EI")

    cache = BASE / f"dados/grades/sensibilidade_ei_cm30v3_{'completo' if a.completo else 'amostra'}.npz"
    lista = alteracoes(p)
    if cache.exists():
        z = np.load(cache)
        base, ei_alt = z["base"], z["alt"]
    else:
        base = run_idx(p, NPZ30_V3, idx)[:, iei]
        ei_alt = np.empty((len(lista), len(idx)))
        for i, (k, _, rot, _, q) in enumerate(lista):
            ei_alt[i] = run_idx(q, NPZ30_V3, idx)[:, iei]
            print(f"[{i + 1}/{len(lista)}] {k} {rot}  ({time.time() - t0:.0f} s)", flush=True)
        np.savez_compressed(cache, base=base, alt=ei_alt, idx=idx, ng=ng)

    # verificação: alteração nula reproduz a grade CU_24 (CM30 V3)
    ref = pd.read_csv(BASE / "dados/grades/ei_america_sul_cm30v3_CU24.csv")
    ref = ref.set_index([ref.lat.round(3), ref.lon.round(3)]).EI
    chave = pd.MultiIndex.from_arrays([np.round(lat, 3), np.round(lon, 3)])
    dif = np.nanmax(np.abs(ref.reindex(chave).values - base[:ng]))
    print(f"Verificação: diferença máxima de EI em relação à grade final = {dif:.4f}")

    eb, ebo = base[:ng], base[ng:]
    a0, a20 = area[eb > 0].sum(), area[eb >= 20].sum()
    cls = ["Inadequado", "Marginal", "Adequado", "Ótimo"]
    linhas = [dict(parametro="(base)", grupo="", passo="", valor=np.nan,
                   area_ei0_Mkm2=a0 / 1e6, area_ei20_Mkm2=a20 / 1e6, d_area_ei0_pct=0.0, d_area_ei20_pct=0.0, r2=1.0,
                   **{f"ocor_{c}": int((mapas.classe(ebo) == j).sum()) for j, c in enumerate(cls)},
                   ocor_perdidas=0, ocor_perdidas_coord="")]
    for (k, g, rot, _, q), e in zip(lista, ei_alt):
        eg, eo = e[:ng], e[ng:]
        b0, b20 = area[eg > 0].sum(), area[eg >= 20].sum()
        perd = (ebo > 0) & (eo <= 0)
        linhas.append(dict(
            parametro=k, grupo=g, passo=rot, valor=q[k],
            area_ei0_Mkm2=b0 / 1e6, area_ei20_Mkm2=b20 / 1e6,
            d_area_ei0_pct=100 * (b0 - a0) / a0, d_area_ei20_pct=100 * (b20 - a20) / a20,
            r2=np.corrcoef(eb, eg)[0, 1] ** 2,
            **{f"ocor_{c}": int((mapas.classe(eo) == j).sum()) for j, c in enumerate(cls)},
            ocor_perdidas=int(perd.sum()),
            ocor_perdidas_coord="; ".join(f"{r.lat:.2f},{r.lon:.2f} ({r.conjunto[:3]})" for r in occ[perd].itertuples()),
        ))
    tab = pd.DataFrame(linhas)
    tab.round(4).to_csv(TAB / "sensibilidade_parametros.csv", index=False)

    # ── Figura 5: tornado com o passo extremo de cada parâmetro ──────────────
    ext = tab[tab.parametro != "(base)"].copy()
    extremos = []
    for k, d in ext.groupby("parametro", sort=False):
        lo, hi = d.iloc[0], d.iloc[-1]  # menor e maior alteração
        extremos.append(dict(parametro=k, grupo=lo.grupo, passo_lo=lo.passo, passo_hi=hi.passo,
                             lo0=lo.d_area_ei0_pct, hi0=hi.d_area_ei0_pct,
                             lo20=lo.d_area_ei20_pct, hi20=hi.d_area_ei20_pct))
    ex = pd.DataFrame(extremos)
    ex["amp"] = ex[["lo0", "hi0", "lo20", "hi20"]].abs().max(axis=1)
    ex = ex.sort_values("amp")
    fig, axs = plt.subplots(1, 2, figsize=(11, 7.5), sharey=True)
    y = np.arange(len(ex))
    rot_y = [f"{r.parametro}  ({r.passo_lo} / {r.passo_hi})" for r in ex.itertuples()]
    for ax, (clo, chi), tit in zip(axs, (("lo0", "hi0"), ("lo20", "hi20")),
                                   ("Área com EI > 0", "Área com EI ≥ 20 (ótima)")):
        ax.barh(y, ex[clo], color="#4f9bd9", label="Redução do parâmetro")
        ax.barh(y, ex[chi], color="#e0632b", alpha=0.85, label="Aumento do parâmetro")
        ax.axvline(0, color="black", lw=0.6)
        ax.set_title(tit, fontsize=10)
        ax.set_xlabel("Variação da área em relação à rodada final (%)", fontsize=9)
        ax.tick_params(labelsize=8)
        ax.grid(axis="x", color="#dddddd", lw=0.5)
    axs[0].set_yticks(y, rot_y)
    axs[0].legend(fontsize=8, loc="lower left")
    fig.suptitle("Sensibilidade dos parâmetros CLIMEX de Cuscuta partita – América do Sul (CliMond 30', 1981–2010)",
                 fontsize=10.5)
    fig.tight_layout()
    fig.savefig(FIG / "fig5_sensibilidade_rascunho.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # ── Figura 6: variação de EI para os três parâmetros mais sensíveis ─────
    # amostra preenchida na grade completa pelo vizinho mais próximo (só para o mapa)
    from scipy.spatial import cKDTree
    idx_c = bbox_idx(NPZ30_V3, BBOX)
    lat_c, lon_c = lat_all[idx_c], lon_all[idx_c]
    _, viz = cKDTree(np.column_stack([lat, lon])).query(np.column_stack([lat_c, lon_c]))
    top = ex.sort_values("amp", ascending=False).parametro.head(3).tolist()
    fig, axs = plt.subplots(3, 2, figsize=(9.5, 15))
    for lin, k in enumerate(top):
        ii = [i for i, t in enumerate(lista) if t[0] == k]
        for col, i in enumerate((ii[0], ii[-1])):
            ax = axs[lin, col]
            dei = ei_alt[i][:ng] - eb
            img, e = mapas.raster(lat_c, lon_c, dei[viz], BBOX, STEP)
            ax.set_facecolor("#dce9f2")
            im = ax.imshow(img, origin="lower", extent=e, cmap="RdBu", vmin=-20, vmax=20,
                           interpolation="nearest", zorder=1)
            mapas.contornos(ax, BBOX)
            ax.set_xlim(BBOX[0], BBOX[2]); ax.set_ylim(BBOX[1], BBOX[3]); ax.set_aspect("equal")
            ax.tick_params(labelsize=7)
            ax.set_title(f"{k} {lista[i][2]} (valor = {lista[i][4][k]:g})", fontsize=9.5)
    fig.colorbar(im, ax=axs, shrink=0.4, extend="both", label="EI alterado − EI da rodada final")
    fig.savefig(FIG / "fig6_sensibilidade_mapas_rascunho.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    print(ex.sort_values("amp", ascending=False).round(1).to_string(index=False))
    print(f"Tempo total: {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
