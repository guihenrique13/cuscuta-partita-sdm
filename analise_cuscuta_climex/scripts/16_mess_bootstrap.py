"""Extrapolation (MESS) under CMIP6 futures and bootstrap uncertainty of the
independent-validation comparison between CLIMEX and the ensemble.

1. MESS (Elith et al. 2010) of each CMIP6 GCM x SSP (2041-2060) against the
   current climate of the study area (the ensemble's background domain), for
   the six bioclimatic variables used by the ensemble. Reports the share of the
   study area with MESS < 0, the most dissimilar variable, and how much of the
   ensemble's future suitable area lies in non-analogue climate.
2. Bootstrap (2000 resamples of the 10 validation cells) of AUC_area, Boyce
   index and maximum TSS for both models and of their difference.

Outputs: tabelas/mess_cmip6.csv, tabelas/bootstrap_validacao.csv,
         figuras/fig_mess_cmip6.png (and _en).

Usage:
    python 16_mess_bootstrap.py [--lang en]
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import estilo_mapas as st  # noqa: E402
from climex_lote import NPZ30_V3, ROOT, load_grid  # noqa: E402


def _mod(name, file):
    spec = importlib.util.spec_from_file_location(name, AQUI / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


ens = _mod("ensemble", "10_ensemble_sdm.py")
av = _mod("avaliacao", "14_avaliacao_comparativa.py")

BASE = ROOT / "analise_cuscuta_climex"
GRADES, TAB, DADOS, FIG = BASE / "dados/grades", BASE / "tabelas", BASE / "dados", BASE / "figuras"
CLIMOND = ROOT / "data/external/climond"
BBOX = (-82, -56, -34, 13)
STEP = 0.5
GCMS = ["ACCESS-CM2", "EC-Earth3-Veg", "IPSL-CM6A-LR", "MIROC6", "MPI-ESM1-2-HR"]
SSPS = ["ssp245", "ssp585"]
N_BOOT = 2000
SEED = 42


def bio(npz):
    i = ens.bbox_idx(npz, BBOX)
    la, lo, tn, tx, rn = load_grid(str(npz))
    return la[i], lo[i], ens.bioclim(tn[i], tx[i], rn[i])


def mess(ref, new):
    """Multivariate environmental similarity surface (Elith et al. 2010).
    ref: (n_ref, k) reference values; new: (n, k). Returns (mess, index of most dissimilar variable)."""
    sims = np.empty(new.shape)
    for j in range(ref.shape[1]):
        r = np.sort(ref[:, j])
        lo, hi = r[0], r[-1]
        rng = hi - lo
        f = np.searchsorted(r, new[:, j], side="right") / len(r) * 100
        s = np.where(f == 0, (new[:, j] - lo) / rng * 100,
                     np.where(f <= 50, 2 * f,
                              np.where(f < 100, 2 * (100 - f), (hi - new[:, j]) / rng * 100)))
        sims[:, j] = s
    return sims.min(axis=1), sims.argmin(axis=1)


def part_mess(lang):
    lat0, lon0, B0 = bio(NPZ30_V3)
    ok0 = B0.notna().all(axis=1).values
    VARS = ens.escolhe_vars(B0[ok0])
    ref = B0.loc[ok0, VARS].values
    area_all = st.cell_area(lat0, STEP)
    thr = float(pd.read_csv(TAB / "ensemble_metricas.csv").set_index("algorithm").loc["Ensemble", "threshold"])
    rows, neg = [], {}
    key0 = pd.Index(list(zip(lat0.round(3), lon0.round(3))))
    for s in SSPS:
        cnt = np.zeros(len(lat0), int)
        for g in GCMS:
            la, lo, B = bio(CLIMOND / f"cm30_cmip6_{g}_{s}_2050.npz")
            assert np.allclose(la, lat0) and np.allclose(lo, lon0)
            ok = ok0 & B.notna().all(axis=1).values
            m, mod = mess(ref, np.nan_to_num(B[VARS].values))
            m[~ok] = np.nan
            isneg = ok & (m < 0)
            cnt += isneg
            e = pd.read_csv(GRADES / f"ensemble_cmip6_{g}_{s}.csv")
            ek = pd.Series(e.prob_ensemble.values, index=list(zip(e.lat.round(3), e.lon.round(3))))
            p = ek.reindex(key0).values
            suit = p >= thr
            a = area_all
            mods = pd.Series(np.array(VARS)[mod[isneg]]).value_counts()
            rows.append(dict(ssp=s, gcm=g,
                             pct_area_mess_neg=round(100 * a[isneg].sum() / a[ok0].sum(), 2),
                             pct_ens_suit_mess_neg=round(100 * a[suit & isneg].sum() / max(a[suit].sum(), 1), 2),
                             var_mais_dissimilar=mods.index[0] if len(mods) else "",
                             pct_var_mais_dissimilar=round(100 * mods.iloc[0] / mods.sum(), 1) if len(mods) else 0))
        neg[s] = cnt
    tab = pd.DataFrame(rows)
    for s in SSPS:
        c = neg[s]
        rows.append(dict(ssp=s, gcm="≥3 de 5 GCMs",
                         pct_area_mess_neg=round(100 * area_all[c >= 3].sum() / area_all[ok0].sum(), 2)))
    tab = pd.DataFrame(rows)
    tab.to_csv(TAB / "mess_cmip6.csv", index=False)
    print(tab.to_string(index=False))

    # occurrences in non-analogue climate (>=3 GCMs)
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    _, io = cKDTree(np.column_stack([lat0, lon0])).query(occ[["lat", "lon"]].values)
    for s in SSPS:
        print(s, "occurrences in MESS<0 (>=3 GCMs):", int((neg[s][io] >= 3).sum()), "/", len(io))

    T = dict(pt=dict(t={"ssp245": "SSP2-4.5 · 2041–2060", "ssp585": "SSP5-8.5 · 2041–2060"},
                     lab=["Clima com análogo", "MESS < 0 em 1–2 GCMs", "MESS < 0 em ≥ 3 GCMs"]),
             en=dict(t={"ssp245": "SSP2-4.5 · 2041–2060", "ssp585": "SSP5-8.5 · 2041–2060"},
                     lab=["Analogue climate", "MESS < 0 in 1–2 GCMs", "MESS < 0 in ≥ 3 GCMs"]))[lang]
    cols = ["#d6d3ca", "#e8b04a", "#9e2f24"]
    dec = "," if lang == "pt" else "."
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 4.6), gridspec_kw=dict(wspace=0.06))
    for i, (ax, s) in enumerate(zip(axs, SSPS)):
        c = neg[s]
        cat = np.select([c >= 3, c >= 1], [2, 1], 0).astype(float)
        cat[~ok0] = np.nan
        land = st.base(ax, BBOX)
        img, ext = st.raster(lat0, lon0, cat, BBOX, STEP)
        st.overlay(ax, land, img, ext, states=True, bbox=BBOX,
                   cmap=ListedColormap(cols), norm=BoundaryNorm(np.arange(-0.5, 3), 3))
        ax.set_title(T["t"][s], fontsize=8)
        st.panel_letter(ax, "ab"[i])
        if i:
            ax.tick_params(labelleft=False)
        hs = [Patch(fc=col, ec="none",
                    label=f"{100 * area_all[(cat == j)].sum() / area_all[ok0].sum():.1f}%".replace(".", dec))
              for j, col in enumerate(cols)]
        ax.legend(handles=hs, loc="lower left", fontsize=6.3, handlelength=1.1,
                  facecolor="white", framealpha=0.88, frameon=True, edgecolor="none")
    fig.legend(handles=[Patch(fc=c, ec="none", label=l) for c, l in zip(cols, T["lab"])],
               loc="upper center", ncol=3, bbox_to_anchor=(0.5, 0.06), handlelength=1.2)
    out = FIG / ("fig_mess_cmip6.png" if lang == "pt" else "fig_mess_cmip6_en.png")
    fig.savefig(out)
    plt.close(fig)
    print(out.name)


def part_bootstrap():
    cx = pd.read_csv(GRADES / "ei_america_sul_cm30v3_CU24.csv")
    en = pd.read_csv(GRADES / "ensemble_cm30v3.csv")
    for d in (cx, en):
        d["k"] = list(zip(d.lat.round(3), d.lon.round(3)))
    m = cx[["k", "lat", "lon", "EI"]].merge(en[["k", "prob_ensemble"]], on="k").dropna()
    area = st.cell_area(m.lat.values, STEP)
    occ = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")
    tree = cKDTree(m[["lat", "lon"]].values)
    _, ic = tree.query(occ[occ.conjunto == "calibracao"][["lat", "lon"]].values)
    _, iv = tree.query(occ[occ.conjunto == "validacao"][["lat", "lon"]].values)
    ic, iv = np.unique(ic), np.unique(iv)
    rng = np.random.default_rng(av.SEED)
    pool = np.setdiff1d(np.arange(len(m)), np.r_[ic, iv])
    absent = rng.choice(pool, size=min(5000, len(pool)), replace=False, p=area[pool] / area[pool].sum())
    scores = {"CLIMEX": m.EI.values, "Ensemble": m.prob_ensemble.values}

    def metrics(score, idx):
        fr, se = av.area_curve(score, area, idx)
        return dict(auc_area=av.auc_area(fr, se), boyce=av.boyce(score, area, idx),
                    tss_max=av.best_tss(score, idx, absent)[0])

    obs = {k: metrics(v, iv) for k, v in scores.items()}
    rb = np.random.default_rng(SEED)
    boot = {k: {mt: [] for mt in obs["CLIMEX"]} for k in scores}
    for _ in range(N_BOOT):
        s = rb.choice(iv, size=len(iv), replace=True)
        for k, v in scores.items():
            r = metrics(v, s)
            for mt, val in r.items():
                boot[k][mt].append(val)
    rows = []
    for mt in obs["CLIMEX"]:
        a, b = np.array(boot["CLIMEX"][mt]), np.array(boot["Ensemble"][mt])
        d = b - a
        ok = ~np.isnan(d)
        rows.append(dict(metrica=mt,
                         climex=round(obs["CLIMEX"][mt], 3),
                         climex_ic95=f"{np.nanpercentile(a, 2.5):.3f}–{np.nanpercentile(a, 97.5):.3f}",
                         ensemble=round(obs["Ensemble"][mt], 3),
                         ensemble_ic95=f"{np.nanpercentile(b, 2.5):.3f}–{np.nanpercentile(b, 97.5):.3f}",
                         dif_ens_menos_climex=round(obs["Ensemble"][mt] - obs["CLIMEX"][mt], 3),
                         dif_ic95=f"{np.percentile(d[ok], 2.5):.3f}–{np.percentile(d[ok], 97.5):.3f}",
                         prop_dif_maior_0=round(float((d[ok] > 0).mean()), 3)))
    t = pd.DataFrame(rows)
    t.to_csv(TAB / "bootstrap_validacao.csv", index=False)
    pd.set_option("display.width", 250)
    print(t.to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lang", choices=["pt", "en"], default="pt")
    ap.add_argument("--skip-boot", action="store_true")
    a = ap.parse_args()
    st.setup()
    part_mess(a.lang)
    if not a.skip_boot:
        part_bootstrap()


if __name__ == "__main__":
    main()
