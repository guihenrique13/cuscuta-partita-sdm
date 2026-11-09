"""CMIP6 future scenarios (2041-2060, SSP2-4.5 and SSP5-8.5) for CLIMEX and the ensemble.

Climate: WorldClim 2.1 (10') monthly tmin/tmax/prec, baseline 1970-2000 and five
CMIP6 GCMs. Anomalies (future - baseline; precipitation as a ratio) are aggregated
to the 30' CliMond cells and applied to the CliMond CM30 V3 baseline (1981-2010)
by the change-factor (delta) method. Relative humidity is kept at the CliMond
baseline because WorldClim does not provide it. Outputs are new files and do not
replace the CMIP5/RCP 8.5 results.

Outputs:
    data/external/worldclim_cmip6/                     raw WorldClim downloads
    data/external/climond/cm30_cmip6_<gcm>_<ssp>_2050.npz
    dados/grades/ei_america_sul_cmip6_<gcm>_<ssp>_CU24.csv
    dados/grades/ei_america_sul_cmip6_<ssp>_consenso_CU24.csv
    dados/grades/ensemble_cmip6_<gcm>_<ssp>.csv, ensemble_cmip6_<ssp>_consenso.csv
    tabelas/area_classes_cmip6.csv, ensemble_area_cmip6.csv,
    tabelas/overlap_agreement_cmip6.csv, ei_ocorrencias_cmip6.csv

Usage:
    python 15_cenarios_cmip6.py
"""
from __future__ import annotations

import importlib.util
import json
import sys
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from scipy.spatial import cKDTree
from sklearn.preprocessing import StandardScaler

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
from climex_lote import NPZ30_V3, ROOT, load_grid  # noqa: E402


def _mod(name, file):
    spec = importlib.util.spec_from_file_location(name, AQUI / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


mp = _mod("mapas", "03_mapas.py")
ens = _mod("ensemble", "10_ensemble_sdm.py")

BASE = ROOT / "analise_cuscuta_climex"
GRADES, TAB, DADOS = BASE / "dados/grades", BASE / "tabelas", BASE / "dados"
RAW = ROOT / "data/external/worldclim_cmip6"
CLIMOND = ROOT / "data/external/climond"
BBOX = (-82, -56, -34, 13)
STEP = 0.5
GCMS = ["ACCESS-CM2", "EC-Earth3-Veg", "IPSL-CM6A-LR", "MIROC6", "MPI-ESM1-2-HR"]
SSPS = ["ssp245", "ssp585"]
VARS_WC = ["tmin", "tmax", "prec"]
URL_BASE = "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_{v}.zip"
URL_FUT = "https://geodata.ucdavis.edu/cmip6/10m/{g}/{s}/wc2.1_10m_{v}_{g}_{s}_2041-2060.tif"
NOMES_CL = ["Inadequado", "Marginal", "Adequado", "Ótimo"]
UA = {"User-Agent": "cuscuta-sdm-research/1.0"}


def baixar(url, dest):
    if dest.exists() and dest.stat().st_size > 0:
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r, open(tmp, "wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)
    tmp.rename(dest)
    print(f"  baixado {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")


def agrega30(a):
    """(12, 1080, 2160) at 10' -> (12, 360, 720) at 30' by nan-mean of 3x3 blocks."""
    a = a.reshape(12, 360, 3, 720, 3)
    with np.errstate(invalid="ignore"):
        return np.nanmean(a, axis=(2, 4))


def le_base(v):
    z = RAW / f"wc2.1_10m_{v}.zip"
    out = np.empty((12, 1080, 2160), dtype=np.float32)
    with zipfile.ZipFile(z) as zf:
        for m in range(12):
            nome = f"wc2.1_10m_{v}_{m + 1:02d}.tif"
            with rasterio.open(f"zip://{z}!{nome}") as r:
                b = r.read(1).astype(np.float32)
                b[b == r.nodata] = np.nan
                out[m] = b
    return agrega30(out)


def le_fut(g, s, v):
    with rasterio.open(RAW / f"wc2.1_10m_{v}_{g}_{s}_2041-2060.tif") as r:
        a = r.read().astype(np.float32)
        if r.nodata is not None:
            a[a == r.nodata] = np.nan
    return agrega30(a)


def celulas(lat, lon):
    return ((90 - lat) / STEP).astype(int), ((lon + 180) / STEP).astype(int)


def preenche(anom, lat, lon):
    """Nearest-valid fill for CliMond cells without WorldClim data (small islands, coast)."""
    ok = ~np.isnan(anom).any(axis=1)
    if ok.all():
        return anom, 0
    t = cKDTree(np.column_stack([lat[ok], lon[ok]]))
    _, j = t.query(np.column_stack([lat[~ok], lon[~ok]]))
    anom = anom.copy()
    anom[~ok] = anom[ok][j]
    return anom, int((~ok).sum())


def delta_npz(g, s, base_wc, cm, rows, cols):
    dest = CLIMOND / f"cm30_cmip6_{g}_{s}_2050.npz"
    if dest.exists():
        return dest
    lat, lon = cm["lat"], cm["lon"]
    fut = {v: le_fut(g, s, v) for v in VARS_WC}
    d_tmin, n1 = preenche((fut["tmin"] - base_wc["tmin"])[:, rows, cols].T, lat, lon)
    d_tmax, _ = preenche((fut["tmax"] - base_wc["tmax"])[:, rows, cols].T, lat, lon)
    pb, pf = base_wc["prec"][:, rows, cols].T, fut["prec"][:, rows, cols].T
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(pb >= 1, np.clip(pf / pb, 0, 5), np.nan)
    diff = pf - pb
    ratio, _ = preenche(np.where(np.isnan(pb), np.nan, np.nan_to_num(ratio, nan=-1)), lat, lon)
    diff, _ = preenche(diff, lat, lon)
    rain = np.where(ratio >= 0, cm["rain"] * ratio, np.maximum(cm["rain"] + diff, 0))
    tmin = cm["tmin"] + d_tmin
    tmax = cm["tmax"] + d_tmax
    inv = tmax < tmin
    mid = (tmin + tmax) / 2
    tmin, tmax = np.where(inv, mid, tmin), np.where(inv, mid, tmax)
    np.savez_compressed(dest, location_id=cm["location_id"], lat=lat, lon=lon, tmin=tmin, tmax=tmax,
                        rain=rain, rham=cm["rham"], rhpm=cm["rhpm"])
    print(f"  {dest.name}: {n1} células preenchidas pelo vizinho mais próximo")
    return dest


def km2(lat):
    return (111.32 * STEP) ** 2 * np.cos(np.radians(lat))


def schoener_d(p, q):
    p, q = p / p.sum(), q / q.sum()
    return 1 - 0.5 * np.abs(p - q).sum()


def warren_i(p, q):
    p, q = p / p.sum(), q / q.sum()
    return 1 - 0.5 * np.sum((np.sqrt(p) - np.sqrt(q)) ** 2)


def treina_ensemble():
    """Refits the final ensemble exactly as 10_ensemble_sdm.py does (same data, seed,
    background draw and model settings); CV weights and threshold are read from its table."""
    idx = ens.bbox_idx(NPZ30_V3, BBOX)
    lat_all, lon_all, tmin, tmax, rain = load_grid(str(NPZ30_V3))
    lat, lon = lat_all[idx], lon_all[idx]
    B0 = ens.bioclim(tmin[idx], tmax[idx], rain[idx])
    ok = B0.notna().all(axis=1).values
    VARS = ens.escolhe_vars(B0[ok])
    X0 = B0[VARS].values
    cal = pd.read_csv(DADOS / "ocorrencias_calibracao.csv")
    tree = cKDTree(np.column_stack([lat, lon]))

    def cells(la, lo, max_dist=0.35):
        dist, i = tree.query(np.column_stack([la, lo]))
        return np.unique(i[(dist <= max_dist) & ok[i]])

    pres = cells(cal.lat.values, cal.lon.values)
    master = pd.read_csv(ROOT / "data/processed/cuscuta_dados_geral_regularizado.csv").dropna(subset=["lat", "lon"])
    tg = cells(master.lat.values, master.lon.values)
    w = np.cos(np.radians(lat)) * ok.astype(float)
    for c in tg:
        w[c] += 0.5
    w[pres] = 0
    w = w / w.sum()
    rng = np.random.default_rng(ens.SEED)
    n_bg = min(10_000, int((w > 0).sum() * 0.8))
    bg = rng.choice(len(lat), size=n_bg, replace=False, p=w)
    X_all = np.vstack([X0[pres], X0[bg]])
    y_all = np.r_[np.ones(len(pres)), np.zeros(len(bg))]
    scaler = StandardScaler().fit(X_all)

    met = pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm")
    wts = {a: (met.loc[a, "mean_tss"] if met.loc[a, "mean_tss"] > 0.4 else 0) for a in ens.ALGORITHMS}
    tot = sum(wts.values())
    wts = {a: v / tot for a, v in wts.items()}
    thr = float(met.loc["Ensemble", "threshold"])

    models = {}
    for a in ens.ALGORITHMS:
        if wts[a] == 0:
            continue
        if a == "MaxEnt":
            m = ens.elapid.MaxentModel(feature_types=["linear", "quadratic", "hinge"], beta_multiplier=2,
                                       transform="cloglog", n_cpus=2, random_state=ens.SEED)
            m.fit(X_all, y_all)
            models[a] = m.predict
        else:
            m = ens.ALGORITHMS[a]()
            m.fit(scaler.transform(X_all), y_all)
            models[a] = lambda X, m=m: m.predict_proba(scaler.transform(X))[:, 1]

    def projeta(npz):
        i = ens.bbox_idx(npz, BBOX)
        la, lo, tn, tx, rn = load_grid(str(npz))
        X = ens.bioclim(tn[i], tx[i], rn[i])[VARS].values
        v = ~np.isnan(X).any(axis=1)
        out = pd.DataFrame({"lat": la[i], "lon": lo[i]})
        tot_p = np.zeros(len(X))
        for a, f in models.items():
            p = np.full(len(X), np.nan)
            p[v] = f(X[v])
            out[f"prob_{a.lower()}"] = p
            tot_p += wts[a] * np.nan_to_num(p)
        out["prob_ensemble"] = np.where(v, tot_p, np.nan)
        return out

    return projeta, thr, wts


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    print("Download WorldClim 2.1 (10')...")
    for v in VARS_WC:
        baixar(URL_BASE.format(v=v), RAW / f"wc2.1_10m_{v}.zip")
        for g in GCMS:
            for s in SSPS:
                baixar(URL_FUT.format(g=g, s=s, v=v), RAW / f"wc2.1_10m_{v}_{g}_{s}_2041-2060.tif")
    tam = sum(f.stat().st_size for f in RAW.iterdir()) / 1e6
    print(f"  total em disco: {tam:.0f} MB")

    print("Delta sobre CliMond CM30 V3...")
    cm = dict(np.load(NPZ30_V3))
    rows, cols = celulas(cm["lat"], cm["lon"])
    base_wc = {v: le_base(v) for v in VARS_WC}
    npzs = {(g, s): delta_npz(g, s, base_wc, cm, rows, cols) for g in GCMS for s in SSPS}

    params = json.loads((DADOS / "rodadas.json").read_text())["CU_24"]
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    cur = pd.read_csv(GRADES / "ei_america_sul_cm30v3_CU24.csv")
    key = lambda d: list(zip(d.lat.round(3), d.lon.round(3)))  # noqa: E731

    print("CLIMEX CU_24...")
    area_rows, occ_rows, cx = [], [], {}

    def classes(name, ssp, gcm, lat, ei):
        a = km2(lat)
        c = mp.classe(ei)
        for k, nome in enumerate(NOMES_CL):
            area_rows.append({"ssp": ssp, "gcm": gcm, "scenario": name, "class": nome,
                              "area_km2": round(a[c == k].sum(), 0), "pct": round(100 * a[c == k].sum() / a.sum(), 1)})

    classes("current", "current", "CliMond 1981-2010", cur.lat.values, cur.EI.values)
    t_occ = None
    for (g, s), npz in npzs.items():
        cache = GRADES / f"ei_america_sul_cmip6_{g}_{s}_CU24.csv"
        lat, lon, res = mp.rodar(params, npz, BBOX, cache)
        df = pd.read_csv(cache)
        cx[(g, s)] = df
        classes(f"{g}_{s}", s, g, df.lat.values, df.EI.values)
        if t_occ is None:
            t_occ = cKDTree(np.column_stack([df.lat.values, df.lon.values]))
        _, i = t_occ.query(occ[["lat", "lon"]].values)
        for j, r in enumerate(occ.itertuples()):
            occ_rows.append({"ssp": s, "gcm": g, "conjunto": r.conjunto, "lat": r.lat, "lon": r.lon,
                             "EI": df.EI.values[i[j]]})
        print(f"  {g} {s}: {(df.EI > 0).mean() * 100:.1f}% das células com EI>0")

    cons = {}
    for s in SSPS:
        m = None
        for g in GCMS:
            d = cx[(g, s)][["lat", "lon", "EI"]].rename(columns={"EI": g})
            m = d if m is None else m.merge(d, on=["lat", "lon"])
        e = m[GCMS].values
        m["EI_mediana"] = np.median(e, axis=1)
        m["n_gcm_EI_pos"] = (e > 0).sum(axis=1)
        m[["lat", "lon", "EI_mediana", "n_gcm_EI_pos"]].to_csv(
            GRADES / f"ei_america_sul_cmip6_{s}_consenso_CU24.csv", index=False)
        cons[s] = m
        classes(f"consenso_{s}", s, "consenso (mediana 5 GCMs)", m.lat.values, m.EI_mediana.values)
    pd.DataFrame(area_rows).to_csv(TAB / "area_classes_cmip6.csv", index=False)
    po = pd.DataFrame(occ_rows)
    po.to_csv(TAB / "ei_ocorrencias_cmip6.csv", index=False)

    print("Ensemble...")
    projeta, thr, wts = treina_ensemble()
    chk = projeta(NPZ30_V3)
    ref = pd.read_csv(GRADES / "ensemble_cm30v3.csv")
    dif = np.nanmax(np.abs(chk.prob_ensemble.values - ref.prob_ensemble.values))
    print(f"  pesos {wts}; limiar {thr}; diferença máx. vs ensemble_cm30v3.csv = {dif:.2e}")
    ens_rows = []
    a0 = km2(ref.lat.values)
    ens_rows.append({"ssp": "current", "gcm": "CliMond 1981-2010",
                     "pct_area_acima_limiar": round(100 * a0[ref.prob_ensemble >= thr].sum() / a0.sum(), 2)})
    ens_cons = {}
    for s in SSPS:
        m = None
        for g in GCMS:
            p = projeta(npzs[(g, s)])
            p.to_csv(GRADES / f"ensemble_cmip6_{g}_{s}.csv", index=False)
            a = km2(p.lat.values)
            ens_rows.append({"ssp": s, "gcm": g,
                             "pct_area_acima_limiar": round(100 * a[p.prob_ensemble >= thr].sum() / a.sum(), 2)})
            d = p[["lat", "lon", "prob_ensemble"]].rename(columns={"prob_ensemble": g})
            m = d if m is None else m.merge(d, on=["lat", "lon"])
        pr = m[GCMS].values
        m["prob_media"] = pr.mean(axis=1)
        m["n_gcm_acima_limiar"] = (pr >= thr).sum(axis=1)
        m[["lat", "lon", "prob_media", "n_gcm_acima_limiar"]].to_csv(
            GRADES / f"ensemble_cmip6_{s}_consenso.csv", index=False)
        a = km2(m.lat.values)
        ens_rows.append({"ssp": s, "gcm": "consenso (média 5 GCMs)",
                         "pct_area_acima_limiar": round(100 * a[m.prob_media >= thr].sum() / a.sum(), 2)})
        ens_cons[s] = m
    pd.DataFrame(ens_rows).to_csv(TAB / "ensemble_area_cmip6.csv", index=False)

    print("Sobreposição e concordância...")
    ov = []
    for s in SSPS:
        c = cons[s][["lat", "lon", "EI_mediana"]]
        e = ens_cons[s][["lat", "lon", "prob_media"]]
        c = c.assign(k=key(c))
        e = e.assign(k=key(e))
        mm = c.merge(e[["k", "prob_media"]], on="k")
        p = np.maximum(mm.EI_mediana.values / mm.EI_mediana.max(), 0)
        q = np.maximum(mm.prob_media.values, 0)
        es, en = mm.EI_mediana.values > 0, mm.prob_media.values >= thr
        a = km2(mm.lat.values)
        ov.append({"ssp": s, "schoener_d": round(schoener_d(p, q), 4), "warren_i": round(warren_i(p, q), 4),
                   "agreement_pct": round(100 * ((es & en) | (~es & ~en)).mean(), 1),
                   "both_suitable_km2": round(a[es & en].sum(), 0), "only_climex_km2": round(a[es & ~en].sum(), 0),
                   "only_ensemble_km2": round(a[~es & en].sum(), 0), "both_unsuitable_km2": round(a[~es & ~en].sum(), 0)})
    pd.DataFrame(ov).to_csv(TAB / "overlap_agreement_cmip6.csv", index=False)

    print("\nResumo")
    at = pd.DataFrame(area_rows)
    print(at[at.gcm.str.startswith(("consenso", "CliMond"))].pivot(index="class", columns="scenario", values="pct")
          .reindex(NOMES_CL).to_string())
    cal = po[po.conjunto == "calibracao"]
    print(cal.groupby(["ssp", "gcm"]).EI.agg(n_EI_pos=lambda x: int((x > 0).sum()), mediana="median").to_string())
    print(pd.DataFrame(ens_rows).to_string(index=False))
    print(pd.DataFrame(ov).to_string(index=False))


if __name__ == "__main__":
    main()
