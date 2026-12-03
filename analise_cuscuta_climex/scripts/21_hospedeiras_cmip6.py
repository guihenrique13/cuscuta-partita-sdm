"""Hospedeiras de Cuscuta partita no desenho final do artigo (CU_24, CliMond V3, CMIP6).

Refaz a análise do script 09 (que usava CU_23, CliMond 10' 1975h e o cenário
2080 A2 do CSIRO-Mk3.0) com as mesmas bases do artigo:

- grade CliMond CM30 V3 (1981–2010, 30') na América do Sul;
- as mesmas variáveis bioclimáticas do ensemble (10_ensemble_sdm.escolhe_vars);
- EI da rodada final CU_24 (atual e cinco GCMs do CMIP6, 2041–2060,
  SSP2-4.5 e SSP5-8.5, gerados por 15_cenarios_cmip6.py);
- probabilidade do ensemble final de C. partita (atual e CMIP6).

Para cada hospedeira com >= 15 células: MaxEnt (elapid; linear, quadrática,
hinge), multiplicador de regularização 1–4 escolhido por validação cruzada em
blocos espaciais de 5°, background alvo-grupo (todas as hospedeiras + C.
partita). Limiar: 10º percentil da adequabilidade nas presenças de treino.

Futuro: a hospedeira é considerada adequada numa célula se passar do limiar em
>= 3 dos 5 GCMs (maioria); o EI usa a mediana dos 5 GCMs, como no artigo.

Os registros do GBIF vêm do cache de dados/hospedeiras/ (baixado pelo script 09).

Saídas (sufixo _cmip6, não substituem as do script 09):
    tabelas/hospedeiras_registros_cmip6.csv
    tabelas/hospedeiras_maxent_cmip6.csv
    tabelas/hospedeiras_sobreposicao_cmip6.csv
    tabelas/hospedeiras_area_ei_cmip6.csv
    tabelas/hospedeiras_area_ei_gcm_cmip6.csv
    tabelas/hospedeiras_ocorrencias_cmip6.csv
    figuras/fig_hospedeiras_riqueza_cmip6_{pt,en}.png
    figuras/fig_hospedeiras_ei_cmip6_{pt,en}.png

Uso:
    python 21_hospedeiras_cmip6.py                      # os três conjuntos
    python 21_hospedeiras_cmip6.py caatinga completo    # conjuntos escolhidos

Conjuntos: diamantina (lista original, saídas sem sufixo), caatinga (Z. diphylla +
hospedeiras de etiquetas de herbário do Nordeste) e completo (todas).
"""
from __future__ import annotations

import importlib.util
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.ndimage import gaussian_filter  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
from climex_lote import NPZ30_V3, ROOT, bbox_idx, load_grid  # noqa: E402
import estilo_mapas as st  # noqa: E402


def _mod(name, file):
    spec = importlib.util.spec_from_file_location(name, AQUI / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


h09 = _mod("hosp09", "09_hospedeiras_maxent.py")
ens = _mod("ensemble", "10_ensemble_sdm.py")

BASE = ROOT / "analise_cuscuta_climex"
DADOS, TAB, FIG = BASE / "dados", BASE / "tabelas", BASE / "figuras"
GRADES = DADOS / "grades"
CLIMOND = ROOT / "data/external/climond"
BBOX = (-82, -56, -34, 13)
STEP = 0.5
SEED = 42
N_MIN = 15
GCMS = ["ACCESS-CM2", "EC-Earth3-Veg", "IPSL-CM6A-LR", "MIROC6", "MPI-ESM1-2-HR"]
SSPS = ["ssp245", "ssp585"]
MAIORIA = 3
CP = "Cuscuta partita"

# Hospedeiras nomeadas em etiquetas de herbário de C. partita (GBIF; evidência em
# dados/hospedeiras/hospedeiras_etiquetas_herbario.csv)
HERB = "etiqueta de herbário (GBIF)"
HOSP_HERBARIO = [
    ("Calliandra depauperata", "Fabaceae", f"Caatinga, PE – {HERB}", ""),
    ("Chamaecrista nictitans", "Fabaceae", f"Caatinga, PB; Curaçao – {HERB}", ""),
    ("Chamaecrista ramosa", "Fabaceae", f"Caatinga, PB – {HERB}", ""),
    ("Sida cordifolia", "Malvaceae", f"Caatinga, PE – {HERB}", ""),
    ("Herissantia crispa", "Malvaceae", f"Caatinga, BA – {HERB}", ""),
    ("Diodella teres", "Rubiaceae", f"Caatinga, RN – {HERB}", ""),
    ("Staelia aurea", "Rubiaceae", f"Caatinga, RN – {HERB}", ""),
    ("Tarenaya spinosa", "Cleomaceae", f"Caatinga, RN – {HERB}", "etiqueta: Cleome spinosa"),
    ("Stylosanthes acuminata", "Fabaceae", f"Cerrado, MS – {HERB}", ""),
    ("Croton ovalifolius", "Euphorbiaceae", f"Falcón, Venezuela – {HERB}", ""),
    ("Euploca ternata", "Boraginaceae", f"Falcón, Venezuela – {HERB}", "etiqueta: Heliotropium ternatum"),
]
CAATINGA = ["Zornia diphylla", "Calliandra depauperata", "Chamaecrista nictitans", "Chamaecrista ramosa",
            "Sida cordifolia", "Herissantia crispa", "Diodella teres", "Staelia aurea", "Tarenaya spinosa"]
_TODAS = {h[0]: h for h in h09.HOSPEDEIRAS + HOSP_HERBARIO}
CONJUNTOS = {
    # sufixo de saída, lista de hospedeiras
    "diamantina": ("", [h[0] for h in h09.HOSPEDEIRAS]),
    "caatinga": ("_caatinga", CAATINGA),
    "completo": ("_completo", list(_TODAS)),
}

TXT = {
    "pt": {"atual": "Atual (1981–2010)", "ssp245": "SSP2-4.5 (2041–2060)", "ssp585": "SSP5-8.5 (2041–2060)",
           "riq": "Nº de hospedeiras com clima adequado", "occ": "Ocorrências de C. partita",
           "cl": ["Inadequado (EI = 0)", "Marginal (0 < EI < 10)", "EI ≥ 10 sem hospedeira",
                  "EI ≥ 10 com ≥ 1 hospedeira"],
           "mi": "mil km²"},
    "en": {"atual": "Current (1981–2010)", "ssp245": "SSP2-4.5 (2041–2060)", "ssp585": "SSP5-8.5 (2041–2060)",
           "riq": "No. of hosts with suitable climate", "occ": "C. partita records",
           "cl": ["Unsuitable (EI = 0)", "Marginal (0 < EI < 10)", "EI ≥ 10, no host",
                  "EI ≥ 10, ≥ 1 host"],
           "mi": "thousand km²"},
}


def num(v, lang, fmt=",.0f"):
    s = format(v, fmt)
    return s.replace(",", " ").replace(".", ",") if lang == "pt" else s.replace(",", " ")


def main(conjunto):
    t0 = time.time()
    SUF, NOMES = CONJUNTOS[conjunto]
    LISTA = [_TODAS[n] for n in NOMES]
    print(f"=== conjunto {conjunto}: {len(LISTA)} hospedeiras ===")
    idx = bbox_idx(NPZ30_V3, BBOX)
    lat_all, lon_all, tmin, tmax, rain = load_grid(str(NPZ30_V3))
    lat, lon = lat_all[idx], lon_all[idx]
    B0 = ens.bioclim(tmin[idx], tmax[idx], rain[idx])
    ok = B0.notna().all(axis=1).values
    VARS = ens.escolhe_vars(B0[ok])
    print("variáveis:", VARS, "| células válidas:", ok.sum())
    X0 = B0[VARS].values
    area = st.cell_area(lat, STEP)
    tree = cKDTree(np.column_stack([lat, lon]))

    def celulas(la, lo, max_dist=0.35):
        dist, i = tree.query(np.column_stack([la, lo]))
        return np.unique(i[(dist <= max_dist) & ok[i]])

    def alinha(df):
        _, i = cKDTree(np.column_stack([df.lat.values, df.lon.values])).query(np.column_stack([lat, lon]))
        return i

    # clima futuro (mesmos npz do script 15)
    Xf = {}
    for g in GCMS:
        for s in SSPS:
            npz = CLIMOND / f"cm30_cmip6_{g}_{s}_2050.npz"
            i = bbox_idx(npz, BBOX)
            la, lo, tn, tx, rn = load_grid(str(npz))
            assert np.allclose(la[i], lat, atol=1e-3) and np.allclose(lo[i], lon, atol=1e-3), npz
            Xf[(g, s)] = ens.bioclim(tn[i], tx[i], rn[i])[VARS].values

    # EI CU_24 e ensemble de C. partita
    cur = pd.read_csv(GRADES / "ei_america_sul_cm30v3_CU24.csv")
    EI = {"atual": cur.EI.values[alinha(cur)]}
    EIg = {}
    for s in SSPS:
        for g in GCMS:
            d = pd.read_csv(GRADES / f"ei_america_sul_cmip6_{g}_{s}_CU24.csv")
            EIg[(g, s)] = d.EI.values[alinha(d)]
        EI[s] = np.median([EIg[(g, s)] for g in GCMS], axis=0)
    e0 = pd.read_csv(GRADES / "ensemble_cm30v3.csv")
    ENS = {"atual": e0.prob_ensemble.values[alinha(e0)]}
    for s in SSPS:
        ps = []
        for g in GCMS:
            d = pd.read_csv(GRADES / f"ensemble_cmip6_{g}_{s}.csv")
            ps.append(d.prob_ensemble.values[alinha(d)])
        ENS[s] = np.mean(ps, axis=0)
    thr_ens = float(pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm").loc["Ensemble", "threshold"])

    # ocorrências de C. partita e das hospedeiras
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    cel = {CP: celulas(occ.lat.values, occ.lon.values)}
    reg = [{"especie": CP, "familia": "Convolvulaceae", "registro_hospedeira": "parasita", "usageKey": "",
            "n_gbif_bruto": len(occ), "n_limpo": len(occ), "n_celulas_30min": len(cel[CP]),
            "observacao": "ocorrências limpas (01_ocorrencias.py)"}]
    for nome, fam, onde, obs in LISTA:
        df, meta = h09.gbif(nome)
        d = h09.limpa(df)
        c = celulas(d.lat.values, d.lon.values) if len(d) else np.array([], int)
        cel[nome] = c
        nota = [x for x in (obs, "" if len(c) >= N_MIN else f"< {N_MIN} células: não modelada") if x]
        reg.append({"especie": nome, "familia": fam, "registro_hospedeira": onde, "usageKey": meta["usageKey"],
                    "n_gbif_bruto": len(df), "n_limpo": len(d), "n_celulas_30min": len(c),
                    "observacao": "; ".join(nota)})
        print(f"{nome}: {len(d)} registros limpos, {len(c)} células")
    reg = pd.DataFrame(reg)

    # background alvo-grupo (densidade suavizada de todos os registros, grade de 1°)
    todas = np.concatenate(list(cel.values()))
    img, _ = st.raster(lat, lon, np.zeros(len(lat)), BBOX, 1.0)
    dens = np.zeros_like(img)
    a0 = BBOX[0] + ((lon.min() - BBOX[0]) % 1.0)
    b0 = BBOX[1] + ((lat.min() - BBOX[1]) % 1.0)
    gx = np.clip(np.round((lon - a0) / 1.0).astype(int), 0, img.shape[1] - 1)
    gy = np.clip(np.round((lat - b0) / 1.0).astype(int), 0, img.shape[0] - 1)
    np.add.at(dens, (gy[todas], gx[todas]), 1)
    dens = gaussian_filter(dens, sigma=2)
    w = dens[gy, gx]
    w = (w / w.max() + 0.02) * ok
    n_bg = min(10_000, int(ok.sum() * 0.8))
    bg = np.random.default_rng(SEED).choice(len(lat), size=n_bg, replace=False, p=w / w.sum())
    fmap, bid = h09.blocos(lat, lon)
    print(f"background: {n_bg} células")

    # MaxEnt por hospedeira
    hosts = [n for n, *_ in LISTA if len(cel[n]) >= N_MIN]
    p0, pf, thr, desemp = {}, {}, {}, []
    for nome in hosts:
        c = cel[nome]
        bgi = np.setdiff1d(bg, c)
        fp = np.array([fmap[b] for b in bid[c]])
        fbi = np.array([fmap[b] for b in bid[bgi]])
        m, beta, (auc, sd, nf) = h09.ajusta(X0[c], X0[bgi], fp, fbi)
        p = np.full(len(lat), np.nan)
        p[ok] = m.predict(X0[ok])
        p0[nome] = p
        for k, X in Xf.items():
            q = np.full(len(lat), np.nan)
            v = ok & ~np.isnan(X).any(axis=1)
            q[v] = m.predict(X[v])
            pf[(nome, *k)] = q
        t = float(np.quantile(p[c], 0.10))
        thr[nome] = t
        auc_tr = roc_auc_score(np.r_[np.ones(len(c)), np.zeros(len(bgi))], np.r_[p[c], p[bgi]])
        lin = {"especie": nome, "n_celulas": len(c), "beta_multiplier": beta, "auc_cv_blocos": round(auc, 3),
               "auc_cv_dp": round(sd, 3), "n_grupos_cv": nf, "auc_treino": round(auc_tr, 3),
               "limiar_p10": round(t, 4), "area_atual_mil_km2": round(area[p >= t].sum() / 1e3, 1)}
        for s in SSPS:
            n_ok = np.sum([pf[(nome, g, s)] >= t for g in GCMS], axis=0)
            lin[f"area_{s}_mil_km2"] = round(area[n_ok >= MAIORIA].sum() / 1e3, 1)
        desemp.append(lin)
        print(f"  {nome}: beta={beta} AUC_cv={auc:.3f}±{sd:.3f}")
    desemp = pd.DataFrame(desemp)

    # presença de hospedeira por célula
    def adequada(nome, per):
        if per == "atual":
            return p0[nome] >= thr[nome]
        return np.sum([pf[(nome, g, per)] >= thr[nome] for g in GCMS], axis=0) >= MAIORIA

    RIQ = {per: np.sum([adequada(n, per) for n in hosts], axis=0) for per in ("atual", *SSPS)}

    # sobreposição de nicho (D de Schoener, I de Warren) C. partita × hospedeira
    sob = []
    for nome in hosts:
        lin = {"hospedeira": nome}
        for per in ("atual", *SSPS):
            hp = p0[nome] if per == "atual" else np.mean([pf[(nome, g, per)] for g in GCMS], axis=0)
            v = ok & ~np.isnan(hp) & ~np.isnan(ENS[per]) & ~np.isnan(EI[per])
            D, I = h09.sobreposicao(ENS[per][v] + 1e-9, hp[v] + 1e-9)
            De, Ie = h09.sobreposicao(np.clip(EI[per][v], 0, None) + 1e-9, hp[v] + 1e-9)
            lin |= {f"D_ensemble_{per}": round(D, 3), f"I_ensemble_{per}": round(I, 3),
                    f"D_EI_{per}": round(De, 3), f"I_EI_{per}": round(Ie, 3)}
        sob.append(lin)
    sob = pd.DataFrame(sob)

    # área adequada com e sem hospedeira
    def linha_area(per, gcm, ei, riq, ensp):
        out = {"periodo": per, "gcm": gcm}
        for nome, msk in (("EI_pos", ei > 0), ("EI_ge10", ei >= 10), ("ensemble", ensp >= thr_ens)):
            a1, a2 = area[msk].sum(), area[msk & (riq >= 1)].sum()
            out |= {f"area_{nome}_mil_km2": round(a1 / 1e3, 1), f"area_{nome}_com_hosp_mil_km2": round(a2 / 1e3, 1),
                    f"reducao_{nome}_pct": round(100 * (1 - a2 / a1), 1) if a1 else np.nan}
        return out

    areas = [linha_area(per, "consenso" if per != "atual" else "CliMond 1981-2010", EI[per], RIQ[per], ENS[per])
             for per in ("atual", *SSPS)]
    areas = pd.DataFrame(areas)
    por_gcm = []
    for g in GCMS:
        for s in SSPS:
            riq = np.sum([pf[(n, g, s)] >= thr[n] for n in hosts], axis=0)
            e = pd.read_csv(GRADES / f"ensemble_cmip6_{g}_{s}.csv")
            por_gcm.append(linha_area(s, g, EIg[(g, s)], riq, e.prob_ensemble.values[alinha(e)]))
    por_gcm = pd.DataFrame(por_gcm)

    # hospedeiras nas células com registro de C. partita
    _, io = tree.query(occ[["lat", "lon"]].values)
    po = occ[["conjunto", "lat", "lon"]].copy()
    po["EI_atual"] = EI["atual"][io]
    po["n_hosp_atual"] = RIQ["atual"][io]
    for n in hosts:
        po[n] = adequada(n, "atual")[io].astype(int)

    TAB.mkdir(exist_ok=True)
    reg.to_csv(TAB / f"hospedeiras_registros_cmip6{SUF}.csv", index=False)
    desemp.to_csv(TAB / f"hospedeiras_maxent_cmip6{SUF}.csv", index=False)
    sob.to_csv(TAB / f"hospedeiras_sobreposicao_cmip6{SUF}.csv", index=False)
    areas.to_csv(TAB / f"hospedeiras_area_ei_cmip6{SUF}.csv", index=False)
    por_gcm.to_csv(TAB / f"hospedeiras_area_ei_gcm_cmip6{SUF}.csv", index=False)
    po.to_csv(TAB / f"hospedeiras_ocorrencias_cmip6{SUF}.csv", index=False)

    # figuras
    st.setup()
    nh = len(hosts)
    riq_cmap = ListedColormap(plt.get_cmap("YlGn")(np.linspace(0.05, 0.95, nh + 1)))
    riq_norm = BoundaryNorm(np.arange(-0.5, nh + 1.5), nh + 1)
    cores = ["#d6d3ca", "#f6dc8c", "#9ecae1", "#08519c"]
    for lang, T in TXT.items():
        fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.5), gridspec_kw=dict(wspace=0.06))
        for i, per in enumerate(("atual", *SSPS)):
            ax = axs[i]
            land = st.base(ax, BBOX, grid_step=20)
            r = RIQ[per].astype(float)
            r[~ok] = np.nan
            img, ext = st.raster(lat, lon, r, BBOX, STEP)
            im = st.overlay(ax, land, img, ext, cmap=riq_cmap, norm=riq_norm)
            if i == 0:
                ax.scatter(occ.lon, occ.lat, s=3, c="#c0392b", edgecolors="white", linewidths=0.2, zorder=7)
            ax.set_title(T[per], fontsize=7.5)
            ax.tick_params(labelleft=i == 0)
            st.panel_letter(ax, "abc"[i])
        cb = fig.colorbar(im, ax=axs, orientation="horizontal", shrink=0.5, pad=0.08, ticks=range(nh + 1))
        cb.set_label(f"{T['riq']} (n = {nh})")
        cb.outline.set_visible(False)
        fig.savefig(FIG / f"fig_hospedeiras_riqueza_cmip6{SUF}_{lang}.png")
        plt.close(fig)

        fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.7), gridspec_kw=dict(wspace=0.06))
        for i, per in enumerate(("atual", *SSPS)):
            ax = axs[i]
            ar = areas.iloc[i]
            e = EI[per]
            cat = np.select([e <= 0, e < 10, RIQ[per] < 1], [0, 1, 2], 3).astype(float)
            cat[~ok | np.isnan(e)] = np.nan
            land = st.base(ax, BBOX, grid_step=20)
            img, ext = st.raster(lat, lon, cat, BBOX, STEP)
            st.overlay(ax, land, img, ext, cmap=ListedColormap(cores), vmin=-0.5, vmax=3.5)
            if i == 0:
                ax.scatter(occ.lon, occ.lat, s=3, c="black", edgecolors="white", linewidths=0.2, zorder=7)
            ax.set_title(f"{T[per]}\nEI ≥ 10: {num(ar.area_EI_ge10_mil_km2, lang)} → "
                         f"{num(ar.area_EI_ge10_com_hosp_mil_km2, lang)} {T['mi']} "
                         f"(−{num(ar.reducao_EI_ge10_pct, lang, '.1f')}%)", fontsize=6.8)
            ax.tick_params(labelleft=i == 0)
            st.panel_letter(ax, "abc"[i])
        hs = [Patch(fc=c, ec="none", label=r) for c, r in zip(cores, T["cl"])]
        hs.append(Line2D([], [], marker="o", ls="", mfc="black", mec="white", ms=3.5, label=T["occ"]))
        fig.legend(handles=hs, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.04), fontsize=6.8)
        fig.savefig(FIG / f"fig_hospedeiras_ei_cmip6{SUF}_{lang}.png")
        plt.close(fig)

    pd.set_option("display.width", 200)
    print(reg.to_string(index=False))
    print(desemp.to_string(index=False))
    print(sob.to_string(index=False))
    print(areas.to_string(index=False))
    print(por_gcm.groupby("periodo")[["reducao_EI_pos_pct", "reducao_EI_ge10_pct", "reducao_ensemble_pct"]]
          .agg(["min", "max"]).to_string())
    print(f"ocorrências de C. partita com >= 1 hospedeira adequada: {(po.n_hosp_atual >= 1).mean() * 100:.1f}% "
          f"(n = {len(po)})")
    print(f"tempo {time.time() - t0:.0f}s")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("conjuntos", nargs="*", default=list(CONJUNTOS), choices=list(CONJUNTOS))
    for c in ap.parse_args().conjuntos:
        main(c)
