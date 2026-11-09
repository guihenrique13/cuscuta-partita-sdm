"""Guilda de hospedeiras de Cuscuta partita e modelos correlativos (MaxEnt).

1. Baixa do GBIF os registros das hospedeiras documentadas (Caatinga: Zornia
   diphylla, Cruz Neto et al. 2017; campo rupestre de Diamantina-MG: artigo
   AbreuCM_Cuscuta) na América do Sul e limpa (0/0, coordenadas inteiras,
   incerteza > 10 km, 1 registro por célula 10').
2. Calcula as 19 variáveis bioclimáticas a partir das normais mensais do
   CliMond (1975h e 2080 A2 CSIRO-Mk3.0) e escolhe um subconjunto com |r| < 0,7.
3. Ajusta MaxEnt (elapid; linear, quadrática, hinge) para C. partita e cada
   hospedeira com >= 15 células. O multiplicador de regularização (1-4) é
   escolhido por validação cruzada em blocos espaciais de 5° (4 grupos).
   Background: 10 000 células sorteadas com peso proporcional à densidade
   suavizada de todos os registros (alvo-grupo: hospedeiras + C. partita),
   para compensar o viés de amostragem.
4. Sobreposição de nicho C. partita × hospedeira (D de Schoener e I de Warren;
   Warren et al. 2008), atual e 2080.
5. Riqueza de hospedeiras previstas e mapa integrado: EI >= 10 com pelo
   menos uma hospedeira climaticamente adequada.

Uso:
    python 09_hospedeiras_maxent.py            # usa cache do GBIF se existir
    python 09_hospedeiras_maxent.py --baixar   # força novo download
"""
import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import elapid  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import requests  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.ndimage import gaussian_filter  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from climex_lote import NPZ10, NPZ10_2080, ROOT, bbox_idx, load_grid  # noqa: E402

_spec = importlib.util.spec_from_file_location("mapas", Path(__file__).parent / "03_mapas.py")
mapas = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mapas)

BASE = ROOT / "analise_cuscuta_climex"
DADOS, TAB, FIG = BASE / "dados", BASE / "tabelas", BASE / "figuras"
HOSP_DIR = DADOS / "hospedeiras"
BBOX = (-82, -56, -34, 13)
STEP = 1 / 6
SEED = 42

HOSPEDEIRAS = [
    # nome, família, onde foi registrada como hospedeira, observação
    ("Zornia diphylla", "Fabaceae", "Caatinga (Cruz Neto et al. 2017)", ""),
    ("Calliandra fasciculata", "Fabaceae", "Campo rupestre, Diamantina-MG", ""),
    ("Microlicia martiana", "Melastomataceae", "Campo rupestre, Diamantina-MG", ""),
    ("Miconia fallax", "Melastomataceae", "Campo rupestre, Diamantina-MG", ""),
    ("Macairea radula", "Melastomataceae", "Campo rupestre, Diamantina-MG", ""),
    ("Piptolepis pilosa", "Asteraceae", "Campo rupestre, Diamantina-MG", ""),
    ("Lycopodiella alopecuroides", "Lycopodiaceae", "Campo rupestre, Diamantina-MG", ""),
    ("Melinis minutiflora", "Poaceae", "Campo rupestre, Diamantina-MG", "exótica invasora (origem africana)"),
]
N_MIN = 15
MAX_REG = 20000
ORDEM_BIO = [1, 12, 4, 15, 5, 6, 14, 2, 17, 10, 11, 16, 18, 19, 3, 7, 8, 9, 13]


# ─── GBIF ────────────────────────────────────────────────────────────────────
def gbif(nome, forcar=False):
    arq = HOSP_DIR / (nome.replace(" ", "_") + ".csv")
    if arq.exists() and not forcar:
        return pd.read_csv(arq), json.loads((arq.with_suffix(".json")).read_text())
    m = requests.get("https://api.gbif.org/v1/species/match", params={"name": nome, "kingdom": "Plantae"}, timeout=60).json()
    key = m.get("acceptedUsageKey") or m.get("usageKey")
    meta = {"usageKey": key, "match": m.get("scientificName"), "matchType": m.get("matchType")}
    rows, off = [], 0
    while off < MAX_REG:
        p = {
            "taxonKey": key, "hasCoordinate": "true", "hasGeospatialIssue": "false", "occurrenceStatus": "PRESENT",
            "decimalLatitude": f"{BBOX[1]},{BBOX[3]}", "decimalLongitude": f"{BBOX[0]},{BBOX[2]}",
            "limit": 300, "offset": off,
        }
        for t in range(4):
            try:
                r = requests.get("https://api.gbif.org/v1/occurrence/search", params=p, timeout=120).json()
                break
            except Exception:
                time.sleep(3 * (t + 1))
        else:
            raise RuntimeError(f"GBIF falhou para {nome}")
        for o in r["results"]:
            rows.append({k: o.get(k) for k in ("key", "scientificName", "decimalLatitude", "decimalLongitude",
                                                  "coordinateUncertaintyInMeters", "year", "countryCode", "basisOfRecord")})
        off += 300
        if r.get("endOfRecords", True):
            break
    df = pd.DataFrame(rows)
    HOSP_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(arq, index=False)
    arq.with_suffix(".json").write_text(json.dumps(meta, ensure_ascii=False))
    return df, meta


def limpa(df):
    if df.empty:
        return df
    d = df.rename(columns={"decimalLatitude": "lat", "decimalLongitude": "lon"}).dropna(subset=["lat", "lon"])
    d = d[~((d.lat == 0) | (d.lon == 0))]
    d = d[~((d.lat % 1 == 0) & (d.lon % 1 == 0))]  # coordenadas inteiras: provável centroide
    d = d[~d.basisOfRecord.isin(["FOSSIL_SPECIMEN", "LIVING_SPECIMEN"])]
    if "coordinateUncertaintyInMeters" in d:
        d = d[~(d.coordinateUncertaintyInMeters > 10_000)]
    return d


# ─── bioclimáticas ───────────────────────────────────────────────────────────
def bioclim(tmin, tmax, rain):
    """BIO1–BIO19 (definições do WorldClim/dismo) a partir de normais mensais (n, 12)."""
    tav = (tmin + tmax) / 2
    q = lambda a: sum(np.roll(a, -k, axis=1) for k in range(3))  # noqa: E731 (trimestre começando no mês i)
    tq, pq = q(tav) / 3, q(rain)
    r = np.arange(len(tav))
    b = {}
    b[1] = tav.mean(1)
    b[2] = (tmax - tmin).mean(1)
    b[5] = tmax.max(1)
    b[6] = tmin.min(1)
    b[7] = b[5] - b[6]
    b[3] = 100 * b[2] / np.where(b[7] == 0, np.nan, b[7])
    b[4] = 100 * tav.std(1)
    b[8] = tq[r, pq.argmax(1)]
    b[9] = tq[r, pq.argmin(1)]
    b[10] = tq.max(1)
    b[11] = tq.min(1)
    b[12] = rain.sum(1)
    b[13] = rain.max(1)
    b[14] = rain.min(1)
    b[15] = 100 * rain.std(1, ddof=1) / (1 + rain.mean(1))
    b[16] = pq.max(1)
    b[17] = pq.min(1)
    b[18] = pq[r, tq.argmax(1)]
    b[19] = pq[r, tq.argmin(1)]
    return pd.DataFrame({f"BIO{k}": b[k] for k in range(1, 20)})


def escolhe_vars(X, rmax=0.7, nmax=6):
    c = X.corr().abs()
    sel = []
    for k in ORDEM_BIO:
        v = f"BIO{k}"
        if all(c.loc[v, s] < rmax for s in sel):
            sel.append(v)
        if len(sel) == nmax:
            break
    return sel


# ─── MaxEnt ──────────────────────────────────────────────────────────────────
def modelo(beta):
    return elapid.MaxentModel(feature_types=["linear", "quadratic", "hinge"], beta_multiplier=beta,
                              transform="cloglog", n_cpus=2, random_state=SEED)


def blocos(lat, lon, k=4, tam=5.0):
    bid = (np.floor((lat + 90) / tam) * 1000 + np.floor((lon + 180) / tam)).astype(int)
    u = np.unique(bid)
    perm = np.random.default_rng(SEED).permutation(len(u))
    return dict(zip(u, perm % k)), bid


def ajusta(Xp, Xb, fp, fb, betas=(1, 2, 3, 4)):
    res = {}
    for beta in betas:
        aucs = []
        for f in range(4):
            tp, tb = fp == f, fb == f
            if tp.sum() < 2 or (~tp).sum() < 5:
                continue
            m = modelo(beta)
            X = np.vstack([Xp[~tp], Xb[~tb]])
            y = np.r_[np.ones((~tp).sum()), np.zeros((~tb).sum())]
            m.fit(X, y)
            s = m.predict(np.vstack([Xp[tp], Xb[tb]]))
            aucs.append(roc_auc_score(np.r_[np.ones(tp.sum()), np.zeros(tb.sum())], s))
        res[beta] = (np.mean(aucs), np.std(aucs), len(aucs)) if aucs else (np.nan, np.nan, 0)
    # maior AUC; em empate (< 0,005) prefere o modelo mais regularizado
    best = max(res, key=lambda b: (round(res[b][0], 2) if np.isfinite(res[b][0]) else -1, b))
    m = modelo(best)
    m.fit(np.vstack([Xp, Xb]), np.r_[np.ones(len(Xp)), np.zeros(len(Xb))])
    return m, best, res[best]


def sobreposicao(p, q):
    p, q = p / p.sum(), q / q.sum()
    return 1 - 0.5 * np.abs(p - q).sum(), 1 - 0.5 * ((np.sqrt(p) - np.sqrt(q)) ** 2).sum()


def km2(lat):
    return (111.32 * STEP) ** 2 * np.cos(np.radians(lat))


# ─── mapas ───────────────────────────────────────────────────────────────────
def base_ax(ax, img, ext, **kw):
    ax.set_facecolor("#dce9f2")
    im = ax.imshow(img, origin="lower", extent=ext, interpolation="nearest", zorder=1, **kw)
    mapas.contornos(ax, BBOX)
    ax.set_xlim(BBOX[0], BBOX[2]); ax.set_ylim(BBOX[1], BBOX[3]); ax.set_aspect("equal")
    ax.tick_params(labelsize=7)
    return im


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baixar", action="store_true")
    a = ap.parse_args()
    t0 = time.time()

    # grade da América do Sul (mesma ordem de bbox_idx usada nas grades de EI)
    idx = bbox_idx(NPZ10, BBOX)
    lat_all, lon_all, tmin, tmax, rain = load_grid(str(NPZ10))
    lat, lon = lat_all[idx], lon_all[idx]
    _, _, tmin2, tmax2, rain2 = load_grid(str(NPZ10_2080))
    B0 = bioclim(tmin[idx], tmax[idx], rain[idx])
    B1 = bioclim(tmin2[idx], tmax2[idx], rain2[idx])
    ok = B0.notna().all(1).values & B1.notna().all(1).values
    VARS = escolhe_vars(B0[ok])
    print("variáveis:", VARS)
    X0, X1 = B0[VARS].values, B1[VARS].values
    area = km2(lat)
    tree = cKDTree(np.column_stack([lat, lon]))

    def celulas(la, lo):
        dist, i = tree.query(np.column_stack([la, lo]))
        i = i[(dist <= 0.25)]
        i = i[ok[i]]
        return np.unique(i)

    # EI do CLIMEX (atual e 2080)
    ei0 = pd.read_csv(DADOS / "grades/ei_america_sul_cm10_final.csv")
    assert np.allclose(ei0.lat.values, lat, atol=1e-3) and np.allclose(ei0.lon.values, lon, atol=1e-3)
    cache2080 = DADOS / "grades/ei_america_sul_cm10_2080_final.csv"
    if not cache2080.exists():
        print("calculando EI 2080 (CU_23)...")
        params = json.loads((DADOS / "rodadas.json").read_text())["CU_23"]
        mapas.rodar(params, NPZ10_2080, BBOX, cache2080)
    ei1 = pd.read_csv(cache2080)
    EI0, EI1 = ei0.EI.values, ei1.EI.values

    # ocorrências
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    especies = {"Cuscuta partita": celulas(occ.lat.values, occ.lon.values)}
    reg = [{"especie": "Cuscuta partita", "familia": "Convolvulaceae", "registro_hospedeira": "parasita",
            "usageKey": "", "n_gbif_bruto": len(occ), "n_limpo": len(occ), "n_celulas_10min": len(especies["Cuscuta partita"]),
            "observacao": "ocorrências limpas (01_ocorrencias.py)"}]
    for nome, fam, onde, obs in HOSPEDEIRAS:
        df, meta = gbif(nome, a.baixar)
        d = limpa(df)
        c = celulas(d.lat.values, d.lon.values) if len(d) else np.array([], int)
        especies[nome] = c
        reg.append({"especie": nome, "familia": fam, "registro_hospedeira": onde, "usageKey": meta["usageKey"],
                    "n_gbif_bruto": len(df), "n_limpo": len(d), "n_celulas_10min": len(c),
                    "observacao": "; ".join(x for x in (obs, "" if len(c) >= N_MIN else f"< {N_MIN} células: não modelada") if x)})
        print(f"{nome}: {len(df)} brutos, {len(c)} células")
    reg = pd.DataFrame(reg)

    # background alvo-grupo
    todas = np.concatenate([v for v in especies.values()])
    img, ext = mapas.raster(lat, lon, np.zeros(len(lat)), BBOX, 1.0)
    dens = np.zeros_like(img)
    a0 = BBOX[0] + ((lon.min() - BBOX[0]) % 1.0)
    b0 = BBOX[1] + ((lat.min() - BBOX[1]) % 1.0)
    gx = np.clip(np.round((lon - a0) / 1.0).astype(int), 0, img.shape[1] - 1)
    gy = np.clip(np.round((lat - b0) / 1.0).astype(int), 0, img.shape[0] - 1)
    np.add.at(dens, (gy[todas], gx[todas]), 1)
    dens = gaussian_filter(dens, sigma=2)
    w = dens[gy, gx]
    w = (w / w.max() + 0.02) * ok  # piso de 2 % garante cobertura de áreas pouco amostradas
    rng = np.random.default_rng(SEED)
    bg = rng.choice(len(lat), size=10_000, replace=False, p=w / w.sum())
    fmap, bid = blocos(lat, lon)
    fb = np.array([fmap[b] for b in bid[bg]])

    # modelos
    pred0, pred1, thr, desemp = {}, {}, {}, []
    for nome, c in especies.items():
        if len(c) < N_MIN:
            continue
        bgi = np.setdiff1d(bg, c)
        fp = np.array([fmap[b] for b in bid[c]])
        fbi = np.array([fmap[b] for b in bid[bgi]])
        m, beta, (auc, sd, nf) = ajusta(X0[c], X0[bgi], fp, fbi)
        p0 = np.full(len(lat), np.nan); p1 = np.full(len(lat), np.nan)
        p0[ok] = m.predict(X0[ok]); p1[ok] = m.predict(X1[ok])
        t = np.quantile(p0[c], 0.10)
        auc_tr = roc_auc_score(np.r_[np.ones(len(c)), np.zeros(len(bgi))], np.r_[p0[c], p0[bgi]])
        pred0[nome], pred1[nome], thr[nome] = p0, p1, t
        desemp.append({"especie": nome, "n_celulas": len(c), "beta_multiplier": beta, "auc_cv_blocos": round(auc, 3),
                       "auc_cv_dp": round(sd, 3), "n_grupos_cv": nf, "auc_treino": round(auc_tr, 3), "limiar_p10": round(t, 4),
                       "area_adequada_atual_mil_km2": round(area[p0 >= t].sum() / 1e3, 1),
                       "area_adequada_2080_mil_km2": round(area[p1 >= t].sum() / 1e3, 1)})
        print(f"  {nome}: beta={beta} AUC_cv={auc:.3f}±{sd:.3f}")
    desemp = pd.DataFrame(desemp)

    # sobreposição de nicho
    cp = "Cuscuta partita"
    sob = []
    for nome in pred0:
        if nome == cp:
            continue
        D0, I0 = sobreposicao(pred0[cp][ok], pred0[nome][ok])
        D1, I1 = sobreposicao(pred1[cp][ok], pred1[nome][ok])
        De, Ie = sobreposicao(np.clip(EI0[ok], 0, None) + 1e-9, pred0[nome][ok])
        sob.append({"hospedeira": nome, "D_atual": round(D0, 3), "I_atual": round(I0, 3), "D_2080": round(D1, 3),
                    "I_2080": round(I1, 3), "D_EI_CLIMEX_atual": round(De, 3), "I_EI_CLIMEX_atual": round(Ie, 3)})
    sob = pd.DataFrame(sob)

    # riqueza de hospedeiras e EI com hospedeira
    hosts = [n for n in pred0 if n != cp]
    rich0 = np.sum([pred0[n] >= thr[n] for n in hosts], axis=0)
    rich1 = np.sum([pred1[n] >= thr[n] for n in hosts], axis=0)
    areas = []
    for per, EI, rich in (("atual", EI0, rich0), ("2080", EI1, rich1)):
        a_ei = area[EI >= 10].sum()
        a_h = area[(EI >= 10) & (rich >= 1)].sum()
        areas.append({"periodo": per, "area_EI_ge10_mil_km2": round(a_ei / 1e3, 1),
                      "area_EI_ge10_com_hospedeira_mil_km2": round(a_h / 1e3, 1),
                      "reducao_pct": round(100 * (1 - a_h / a_ei), 1)})
    areas = pd.DataFrame(areas)

    TAB.mkdir(exist_ok=True)
    reg.to_csv(TAB / "hospedeiras_registros.csv", index=False)
    desemp.to_csv(TAB / "maxent_desempenho.csv", index=False)
    sob.to_csv(TAB / "sobreposicao_nicho.csv", index=False)
    areas.to_csv(TAB / "area_ei_com_hospedeira.csv", index=False)
    (TAB / "maxent_variaveis.txt").write_text("Variáveis bioclimáticas usadas (|r| < 0,7): " + ", ".join(VARS) + "\n")

    # Figura 10 — CLIMEX × MaxEnt para C. partita
    pc = pred0[cp]
    rho = spearmanr(EI0[ok], pc[ok]).statistic
    bin_c, bin_m = EI0 > 0, pc >= thr[cp]
    conc = np.mean(bin_c[ok] == bin_m[ok])
    fig, axs = plt.subplots(1, 3, figsize=(16, 6.4))
    img, ext = mapas.raster(lat, lon, mapas.classe(EI0), BBOX, STEP)
    base_ax(axs[0], img, ext, cmap=mapas.CMAP, norm=mapas.NORM)
    mapas.legenda(axs[0])
    axs[0].set_title("CLIMEX: classes de EI (CU_23)", fontsize=10)
    img, ext = mapas.raster(lat, lon, pc, BBOX, STEP)
    im = base_ax(axs[1], img, ext, cmap="viridis", vmin=0, vmax=1)
    fig.colorbar(im, ax=axs[1], shrink=0.6, label="Adequabilidade MaxEnt (cloglog)")
    axs[1].set_title("MaxEnt (variáveis bioclimáticas)", fontsize=10)
    cat = np.where(bin_c & bin_m, 3, np.where(bin_c, 2, np.where(bin_m, 1, 0))).astype(float)
    cat[~ok] = np.nan
    cores = ["#f2f2f2", "#8e44ad", "#f6d04d", "#2e7d32"]
    img, ext = mapas.raster(lat, lon, cat, BBOX, STEP)
    base_ax(axs[2], img, ext, cmap=ListedColormap(cores), vmin=-0.5, vmax=3.5)
    rot = ["Inadequado nos dois", "Só MaxEnt", "Só CLIMEX (EI > 0)", "Adequado nos dois"]
    axs[2].legend(handles=[Patch(fc=c, ec="#777", lw=0.4, label=r) for c, r in zip(cores, rot)], loc="lower left", fontsize=7.5)
    axs[2].set_title(f"Concordância binária: {100 * conc:.1f}% das células", fontsize=10)
    for ax in axs:
        ax.scatter(occ.lon, occ.lat, s=5, c="black", edgecolors="white", linewidths=0.2, zorder=5)
    fig.suptitle(f"Cuscuta partita – modelo mecanístico (CLIMEX) × correlativo (MaxEnt); ρ de Spearman EI × MaxEnt = {rho:.2f}",
                 fontsize=11, style="italic")
    fig.savefig(FIG / "fig10_climex_vs_maxent.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Figura 11 — riqueza de hospedeiras
    fig, axs = plt.subplots(1, 2, figsize=(12, 6.6))
    nh = len(hosts)
    cmap = plt.get_cmap("YlGn", nh + 1)
    for ax, rich, per in ((axs[0], rich0, "Clima atual (1961–1990)"), (axs[1], rich1, "2080 – CSIRO-Mk3.0, SRES A2")):
        r = rich.astype(float); r[~ok] = np.nan
        img, ext = mapas.raster(lat, lon, r, BBOX, STEP)
        im = base_ax(ax, img, ext, cmap=cmap, vmin=-0.5, vmax=nh + 0.5)
        ax.set_title(per, fontsize=10)
    axs[0].scatter(occ.lon, occ.lat, s=6, c="#c0392b", edgecolors="white", linewidths=0.2, zorder=5)
    cb = fig.colorbar(im, ax=axs, shrink=0.6, ticks=range(nh + 1))
    cb.set_label(f"Nº de hospedeiras com clima adequado (de {nh} modeladas)")
    fig.suptitle("Riqueza prevista de hospedeiras de Cuscuta partita (MaxEnt, limiar 10º percentil)", fontsize=11)
    fig.savefig(FIG / "fig11_riqueza_hospedeiras.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Figura 12 — EI com restrição de hospedeira
    cores = ["#f2f2f2", "#f6d04d", "#9ecae1", "#08519c"]
    fig, axs = plt.subplots(1, 2, figsize=(12, 6.6))
    for ax, EI, rich, per, ar in ((axs[0], EI0, rich0, "Clima atual", areas.iloc[0]), (axs[1], EI1, rich1, "2080 (CSIRO-Mk3.0, A2)", areas.iloc[1])):
        cat = np.select([EI <= 0, EI < 10, rich < 1], [0, 1, 2], 3).astype(float)
        cat[np.isnan(EI)] = np.nan
        img, ext = mapas.raster(lat, lon, cat, BBOX, STEP)
        base_ax(ax, img, ext, cmap=ListedColormap(cores), vmin=-0.5, vmax=3.5)
        ax.set_title(f"{per}: EI ≥ 10 = {ar.area_EI_ge10_mil_km2 / 1e3:.2f} mi km²; com hospedeira = "
                     f"{ar.area_EI_ge10_com_hospedeira_mil_km2 / 1e3:.2f} mi km² (−{ar.reducao_pct:.0f}%)", fontsize=8.5)
    rot = ["Inadequado (EI = 0)", "Marginal (0 < EI < 10)", "EI ≥ 10 sem hospedeira adequada", "EI ≥ 10 com ≥ 1 hospedeira adequada"]
    axs[0].legend(handles=[Patch(fc=c, ec="#777", lw=0.4, label=r) for c, r in zip(cores, rot)]
                  + [Line2D([], [], marker="o", ls="", mfc="black", mec="white", ms=4, label="Ocorrências de C. partita")],
                  loc="lower left", fontsize=7.5)
    axs[0].scatter(occ.lon, occ.lat, s=6, c="black", edgecolors="white", linewidths=0.2, zorder=5)
    fig.suptitle("Adequabilidade climática de Cuscuta partita (CLIMEX) restrita à presença potencial de hospedeiras", fontsize=11)
    fig.savefig(FIG / "fig12_ei_com_hospedeira.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    print(reg.to_string(index=False)); print(desemp.to_string(index=False)); print(sob.to_string(index=False))
    print(areas.to_string(index=False))
    print(f"Spearman EI×MaxEnt = {rho:.3f}; concordância binária = {conc:.3f}; tempo {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
