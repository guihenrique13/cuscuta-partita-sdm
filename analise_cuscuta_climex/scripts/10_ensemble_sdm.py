"""Ensemble de modelos correlativos (MaxEnt + RF + GLM + GBM) para Cuscuta partita.

Complementa o modelo mecanicista CLIMEX (scripts 02-08): treina quatro algoritmos
com validação cruzada em blocos espaciais, monta ensemble ponderado por TSS, e
projeta para o clima atual e dois cenários futuros (ACCESS1-0 e CNRM-CM5, RCP 8.5,
2040-2059). As variáveis preditoras são BIO1-BIO19 calculadas a partir das normais
mensais do CliMond (baseline 1981-2010, CM30 V3).

Uso:
    python 10_ensemble_sdm.py               # padrão: baseline V3 + 2 GCMs
    python 10_ensemble_sdm.py --n-bg 5000   # menos pseudo-ausências (mais rápido)
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import roc_auc_score, roc_curve  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

import elapid  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from climex_lote import (  # noqa: E402
    NPZ30_ACCESS1,
    NPZ30_CNRM,
    NPZ30_V3,
    ROOT,
    bbox_idx,
    load_grid,
    nearest_idx,
)

_spec = importlib.util.spec_from_file_location("mapas", Path(__file__).parent / "03_mapas.py")
mapas = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mapas)

BASE = ROOT / "analise_cuscuta_climex"
DADOS, TAB, FIG = BASE / "dados", BASE / "tabelas", BASE / "figuras"
BBOX = (-82, -56, -34, 13)
STEP = 0.5  # 30 arcmin
SEED = 42
N_FOLDS = 4
BLOCK_SIZE = 5.0
ORDEM_BIO = [1, 12, 4, 15, 5, 6, 14, 2, 17, 10, 11, 16, 18, 19, 3, 7, 8, 9, 13]

CENARIOS = {
    "current": NPZ30_V3,
    "ACCESS1-0_rcp85_2050": NPZ30_ACCESS1,
    "CNRM-CM5_rcp85_2050": NPZ30_CNRM,
}

ALGORITHMS = {
    "MaxEnt": None,
    "RF": lambda: RandomForestClassifier(n_estimators=500, max_depth=None, random_state=SEED, n_jobs=-1),
    "GLM": lambda: LogisticRegression(max_iter=1000, random_state=SEED),
    "GBM": lambda: GradientBoostingClassifier(n_estimators=200, max_depth=5, random_state=SEED),
}


# ─── bioclimatic variables ──────────────────────────────────────────────────
def bioclim(tmin, tmax, rain):
    """BIO1-BIO19 from monthly normals (n, 12). Same as script 09."""
    tav = (tmin + tmax) / 2
    q = lambda a: sum(np.roll(a, -k, axis=1) for k in range(3))  # noqa: E731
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


def escolhe_vars(X, rmax=0.7, nmax=8):
    """Select uncorrelated variables in order of ecological importance."""
    c = X.corr().abs()
    sel = []
    for k in ORDEM_BIO:
        v = f"BIO{k}"
        if v not in c.columns:
            continue
        if all(c.loc[v, s] < rmax for s in sel):
            sel.append(v)
        if len(sel) == nmax:
            break
    return sel


# ─── spatial blocks ─────────────────────────────────────────────────────────
def spatial_blocks(lat, lon, k=N_FOLDS, size=BLOCK_SIZE):
    """Assign spatial block fold IDs based on lat/lon grid."""
    bid = (np.floor((lat + 90) / size) * 1000 + np.floor((lon + 180) / size)).astype(int)
    u = np.unique(bid)
    perm = np.random.default_rng(SEED).permutation(len(u))
    mapping = dict(zip(u, perm % k))
    folds = np.array([mapping[b] for b in bid])
    return folds, bid, mapping


# ─── TSS computation ────────────────────────────────────────────────────────
def best_tss(y_true, y_prob):
    """Threshold maximizing TSS over all observed prediction values (a fixed 0-1
    grid misses the very low probabilities produced under strong class imbalance)."""
    fpr, tpr, thr = roc_curve(y_true, y_prob)
    i = int(np.argmax(tpr - fpr))
    return tpr[i] - fpr[i], float(min(thr[i], 1.0)), tpr[i], 1 - fpr[i]


def km2(lat, step=STEP):
    return (111.32 * step) ** 2 * np.cos(np.radians(lat))


# ─── map helpers ────────────────────────────────────────────────────────────
def base_ax(ax, lat, lon, val, **kw):
    ax.set_facecolor("#dce9f2")
    img, ext = mapas.raster(lat, lon, val, BBOX, STEP)
    im = ax.imshow(img, origin="lower", extent=ext, interpolation="nearest", zorder=1, **kw)
    mapas.contornos(ax, BBOX)
    ax.set_xlim(BBOX[0], BBOX[2])
    ax.set_ylim(BBOX[1], BBOX[3])
    ax.set_aspect("equal")
    ax.tick_params(labelsize=7)
    return im


# ─── main ───────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-bg", type=int, default=10_000, help="Number of background points")
    args = ap.parse_args()
    t0 = time.time()
    rng = np.random.default_rng(SEED)

    # ── 1. load grid and compute bioclimatic variables ──────────────────────
    print("Loading grids and computing bioclimatic variables...")
    grids = {}
    bio_grids = {}
    for name, npz_path in CENARIOS.items():
        idx = bbox_idx(npz_path, BBOX)
        lat_all, lon_all, tmin, tmax, rain = load_grid(str(npz_path))
        lat, lon = lat_all[idx], lon_all[idx]
        B = bioclim(tmin[idx], tmax[idx], rain[idx])
        ok = B.notna().all(axis=1).values
        grids[name] = {"idx": idx, "lat": lat, "lon": lon, "ok": ok}
        bio_grids[name] = B
        print(f"  {name}: {len(idx)} cells, {ok.sum()} complete")

    lat = grids["current"]["lat"]
    lon = grids["current"]["lon"]
    ok = grids["current"]["ok"]
    B0 = bio_grids["current"]

    # ── 2. select variables ─────────────────────────────────────────────────
    VARS = escolhe_vars(B0[ok])
    print(f"Selected variables: {VARS}")
    X_grids = {}
    for name in CENARIOS:
        X_grids[name] = bio_grids[name][VARS].values

    # ── 3. load occurrences ─────────────────────────────────────────────────
    cal = pd.read_csv(DADOS / "ocorrencias_calibracao.csv")
    val = pd.read_csv(DADOS / "ocorrencias_validacao.csv")
    occ_all = pd.read_csv(DADOS / "ocorrencias_cuscuta_partita_limpas.csv")

    tree = cKDTree(np.column_stack([lat, lon]))

    def get_cells(lats, lons, max_dist=0.35):
        dist, i = tree.query(np.column_stack([lats, lons]))
        mask = (dist <= max_dist) & ok[i]
        return np.unique(i[mask])

    pres_cells = get_cells(cal.lat.values, cal.lon.values)
    val_cells = get_cells(val.lat.values, val.lon.values)
    print(f"Presence cells: {len(pres_cells)} calibration, {len(val_cells)} validation")

    # ── 4. generate pseudo-absences ─────────────────────────────────────────
    # target-group background: use other Cuscuta species for sampling bias correction
    master = pd.read_csv(ROOT / "data/processed/cuscuta_dados_geral_regularizado.csv")
    master = master.dropna(subset=["lat", "lon"])
    tg_cells = get_cells(master.lat.values, master.lon.values)

    # weighted sampling: cos(lat) * density kernel of target group
    w = np.cos(np.radians(lat)) * ok.astype(float)
    # boost cells near target group records
    for c in tg_cells:
        if c < len(w):
            w[c] += 0.5
    w[pres_cells] = 0  # exclude presence cells from background
    w = w / w.sum()

    n_bg = min(args.n_bg, int((w > 0).sum() * 0.8))
    bg_cells = rng.choice(len(lat), size=n_bg, replace=False, p=w)
    print(f"Background points: {n_bg}")

    # ── 5. prepare training data ────────────────────────────────────────────
    X_pres = X_grids["current"][pres_cells]
    X_bg = X_grids["current"][bg_cells]

    folds_all, _, fold_map = spatial_blocks(lat, lon)
    f_pres = folds_all[pres_cells]
    f_bg = folds_all[bg_cells]

    # ── 6. train and evaluate algorithms ────────────────────────────────────
    print("\nTraining models with spatial block cross-validation...")
    scaler = StandardScaler().fit(np.vstack([X_pres, X_bg]))

    algo_results = {}
    algo_models = {}
    algo_metrics = []
    oof_p = {a: np.full(len(X_pres), np.nan) for a in ALGORITHMS}
    oof_b = {a: np.full(len(X_bg), np.nan) for a in ALGORITHMS}
    importance_rows = []
    rng_imp = np.random.default_rng(SEED)

    for algo_name in ALGORITHMS:
        print(f"\n  {algo_name}:")
        fold_metrics = []

        for fold in range(N_FOLDS):
            tr_p = f_pres != fold
            te_p = f_pres == fold
            tr_b = f_bg != fold
            te_b = f_bg == fold

            if te_p.sum() < 2 or tr_p.sum() < 5:
                continue

            X_train = np.vstack([X_pres[tr_p], X_bg[tr_b]])
            y_train = np.r_[np.ones(tr_p.sum()), np.zeros(tr_b.sum())]
            X_test = np.vstack([X_pres[te_p], X_bg[te_b]])
            y_test = np.r_[np.ones(te_p.sum()), np.zeros(te_b.sum())]

            if algo_name == "MaxEnt":
                m = elapid.MaxentModel(
                    feature_types=["linear", "quadratic", "hinge"],
                    beta_multiplier=2, transform="cloglog",
                    n_cpus=2, random_state=SEED,
                )
                m.fit(X_train, y_train)
                predict = m.predict
            else:
                m = ALGORITHMS[algo_name]()
                m.fit(scaler.transform(X_train), y_train)
                predict = lambda X, m=m: m.predict_proba(scaler.transform(X))[:, 1]  # noqa: E731
            prob_test = predict(X_test)
            oof_p[algo_name][te_p] = prob_test[: te_p.sum()]
            oof_b[algo_name][te_b] = prob_test[te_p.sum():]

            auc = roc_auc_score(y_test, prob_test)
            tss, thr, sens, spec = best_tss(y_test, prob_test)
            for vi, var in enumerate(VARS):
                X_perm = X_test.copy()
                X_perm[:, vi] = rng_imp.permutation(X_perm[:, vi])
                importance_rows.append({"algorithm": algo_name, "variable": var, "fold": fold,
                                        "base_auc": auc, "permuted_auc": roc_auc_score(y_test, predict(X_perm))})
            fold_metrics.append({"fold": fold, "auc": auc, "tss": tss, "threshold": thr,
                                 "sensitivity": sens, "specificity": spec})
            print(f"    fold {fold}: AUC={auc:.3f} TSS={tss:.3f}")

        fm = pd.DataFrame(fold_metrics)
        mean_auc = fm.auc.mean()
        mean_tss = fm.tss.mean()

        # fit final model on all data
        X_all = np.vstack([X_pres, X_bg])
        y_all = np.r_[np.ones(len(X_pres)), np.zeros(len(X_bg))]

        if algo_name == "MaxEnt":
            final_model = elapid.MaxentModel(
                feature_types=["linear", "quadratic", "hinge"],
                beta_multiplier=2, transform="cloglog",
                n_cpus=2, random_state=SEED,
            )
            final_model.fit(X_all, y_all)
        else:
            final_model = ALGORITHMS[algo_name]()
            final_model.fit(scaler.transform(X_all), y_all)

        # threshold from pooled out-of-fold predictions (training-data thresholds are
        # optimistic for flexible learners such as RF, which memorise the presences)
        okf = ~np.isnan(np.r_[oof_p[algo_name], oof_b[algo_name]])
        _, best_thr, _, _ = best_tss(y_all[okf], np.r_[oof_p[algo_name], oof_b[algo_name]][okf])

        algo_models[algo_name] = final_model
        algo_results[algo_name] = {"mean_auc": mean_auc, "mean_tss": mean_tss, "threshold": best_thr}
        algo_metrics.append({
            "algorithm": algo_name,
            "mean_auc": round(mean_auc, 3),
            "sd_auc": round(fm.auc.std(), 3),
            "mean_tss": round(mean_tss, 3),
            "sd_tss": round(fm.tss.std(), 3),
            "mean_sensitivity": round(fm.sensitivity.mean(), 3),
            "mean_specificity": round(fm.specificity.mean(), 3),
            "threshold": round(best_thr, 4),
            "n_folds": len(fm),
        })
        print(f"  → mean AUC={mean_auc:.3f} TSS={mean_tss:.3f} threshold={best_thr:.4f}")

    # ── 7. project to grids ─────────────────────────────────────────────────
    print("\nProjecting to grids...")
    predictions = {}
    for scenario_name in CENARIOS:
        X_grid = X_grids[scenario_name]
        ok_s = grids[scenario_name]["ok"]
        pred = {}
        for algo_name, model in algo_models.items():
            p = np.full(len(X_grid), np.nan)
            valid = ok_s & ~np.isnan(X_grid).any(axis=1)
            if algo_name == "MaxEnt":
                p[valid] = model.predict(X_grid[valid])
            else:
                p[valid] = model.predict_proba(scaler.transform(X_grid[valid]))[:, 1]
            pred[algo_name] = p
        predictions[scenario_name] = pred
        print(f"  {scenario_name}: done")

    # ── 8. build ensemble ───────────────────────────────────────────────────
    print("\nBuilding TSS-weighted ensemble...")
    # only include algorithms with TSS > 0.4
    weights = {}
    for algo_name in ALGORITHMS:
        tss = algo_results[algo_name]["mean_tss"]
        w = max(0, tss) if tss > 0.4 else 0
        weights[algo_name] = w
    total_w = sum(weights.values())
    if total_w == 0:
        warnings.warn("No algorithm met TSS > 0.4 threshold; using equal weights")
        weights = {k: 1.0 for k in ALGORITHMS}
        total_w = len(ALGORITHMS)
    norm_weights = {k: v / total_w for k, v in weights.items()}
    print(f"  Weights: {', '.join(f'{k}={v:.3f}' for k, v in norm_weights.items())}")

    ensemble_preds = {}
    for scenario_name in CENARIOS:
        n = len(grids[scenario_name]["lat"])
        ens = np.zeros(n)
        count = np.zeros(n)
        for algo_name, w in norm_weights.items():
            if w > 0:
                p = predictions[scenario_name][algo_name]
                valid = ~np.isnan(p)
                ens[valid] += w * p[valid]
                count[valid] += w
        ens = np.where(count > 0, ens / count, np.nan)
        ensemble_preds[scenario_name] = ens

    # ensemble evaluated on out-of-fold predictions, fold by fold
    def wmean(parts):
        num = sum(norm_weights[a] * parts[a] for a in norm_weights if norm_weights[a] > 0)
        return num / sum(w for w in norm_weights.values() if w > 0)

    ens_oof_p, ens_oof_b = wmean(oof_p), wmean(oof_b)
    ens_folds = []
    for fold in range(N_FOLDS):
        te_p, te_b = f_pres == fold, f_bg == fold
        if te_p.sum() < 2 or np.isnan(ens_oof_p[te_p]).any():
            continue
        yt = np.r_[np.ones(te_p.sum()), np.zeros(te_b.sum())]
        pt = np.r_[ens_oof_p[te_p], ens_oof_b[te_b]]
        t_, _, s_, e_ = best_tss(yt, pt)
        ens_folds.append({"auc": roc_auc_score(yt, pt), "tss": t_, "sens": s_, "spec": e_})
    ef = pd.DataFrame(ens_folds)
    y_oof = np.r_[np.ones(len(ens_oof_p)), np.zeros(len(ens_oof_b))]
    p_oof = np.r_[ens_oof_p, ens_oof_b]
    okf = ~np.isnan(p_oof)
    _, ens_thr, _, _ = best_tss(y_oof[okf], p_oof[okf])
    ens_auc, ens_tss = ef.auc.mean(), ef.tss.mean()
    print(f"  Ensemble (CV): AUC={ens_auc:.3f}±{ef.auc.std():.3f} TSS={ens_tss:.3f}±{ef.tss.std():.3f} "
          f"threshold={ens_thr:.4f}")

    algo_metrics.append({
        "algorithm": "Ensemble",
        "mean_auc": round(ens_auc, 3),
        "sd_auc": round(ef.auc.std(), 3),
        "mean_tss": round(ens_tss, 3),
        "sd_tss": round(ef.tss.std(), 3),
        "mean_sensitivity": round(ef.sens.mean(), 3),
        "mean_specificity": round(ef.spec.mean(), 3),
        "threshold": round(ens_thr, 4),
        "n_folds": len(ef),
    })

    # ── 9. variable importance (permutation on held-out folds) ──────────────
    importance = (pd.DataFrame(importance_rows)
                  .assign(delta_auc=lambda d: d.base_auc - d.permuted_auc)
                  .groupby(["algorithm", "variable"], as_index=False)
                  [["base_auc", "permuted_auc", "delta_auc"]].mean().round(4))

    # ── 10. area statistics ─────────────────────────────────────────────────
    print("\nComputing area statistics...")
    area_rows = []
    for scenario_name in CENARIOS:
        s_lat = grids[scenario_name]["lat"]
        s_area = km2(s_lat)
        ens = ensemble_preds[scenario_name]
        binary = (ens >= ens_thr).astype(float)
        binary[np.isnan(ens)] = np.nan
        total = s_area[~np.isnan(ens)].sum()
        suitable = s_area[binary == 1].sum()
        area_rows.append({
            "scenario": scenario_name,
            "total_area_km2": round(total, 0),
            "suitable_area_km2": round(suitable, 0),
            "suitable_pct": round(100 * suitable / total, 1),
            "mean_probability": round(np.nanmean(ens), 4),
        })
        for algo_name in ALGORITHMS:
            p = predictions[scenario_name][algo_name]
            thr = algo_results[algo_name]["threshold"]
            b = (p >= thr).astype(float)
            b[np.isnan(p)] = np.nan
            s = s_area[b == 1].sum()
            area_rows.append({
                "scenario": scenario_name + f"_{algo_name}",
                "total_area_km2": round(total, 0),
                "suitable_area_km2": round(s, 0),
                "suitable_pct": round(100 * s / total, 1),
                "mean_probability": round(np.nanmean(p), 4),
            })

    # ── 11. save outputs ────────────────────────────────────────────────────
    print("\nSaving outputs...")
    TAB.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    (DADOS / "grades").mkdir(exist_ok=True)

    pd.DataFrame(algo_metrics).to_csv(TAB / "ensemble_metricas.csv", index=False)
    importance.to_csv(TAB / "ensemble_variaveis.csv", index=False)
    pd.DataFrame(area_rows).to_csv(TAB / "ensemble_area_classes.csv", index=False)

    # save grid predictions
    grid_files = {
        "current": "ensemble_cm30v3.csv",
        "ACCESS1-0_rcp85_2050": "ensemble_access1_rcp85.csv",
        "CNRM-CM5_rcp85_2050": "ensemble_cnrm_rcp85.csv",
    }
    for scenario_name, fname in grid_files.items():
        s_lat = grids[scenario_name]["lat"]
        s_lon = grids[scenario_name]["lon"]
        df = pd.DataFrame({"lat": s_lat, "lon": s_lon})
        for algo_name in ALGORITHMS:
            df[f"prob_{algo_name.lower()}"] = predictions[scenario_name][algo_name]
        df["prob_ensemble"] = ensemble_preds[scenario_name]
        df.to_csv(DADOS / "grades" / fname, index=False)

    # ── 12. figures ─────────────────────────────────────────────────────────
    print("Generating figures...")

    # Fig: ensemble probability map (current)
    fig, ax = plt.subplots(1, 1, figsize=(10, 8))
    im = base_ax(ax, lat, lon, ensemble_preds["current"], cmap="RdYlGn", vmin=0, vmax=1)
    ax.scatter(occ_all.lon, occ_all.lat, s=8, c="black", edgecolors="white", linewidths=0.3, zorder=5)
    fig.colorbar(im, ax=ax, shrink=0.6, label="Ensemble probability")
    ax.set_title("Ensemble SDM: climatic suitability of Cuscuta partita\n"
                 "(CliMond 1981–2010, 30′)", fontsize=11)
    fig.savefig(FIG / "fig_ensemble_current.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Fig: 4-panel per algorithm (current)
    fig, axs = plt.subplots(2, 2, figsize=(14, 12))
    for ax, algo_name in zip(axs.flat, ALGORITHMS):
        p = predictions["current"][algo_name]
        im = base_ax(ax, lat, lon, p, cmap="RdYlGn", vmin=0, vmax=1)
        ax.scatter(occ_all.lon, occ_all.lat, s=4, c="black", edgecolors="white", linewidths=0.2, zorder=5)
        r = algo_results[algo_name]
        ax.set_title(f"{algo_name} (AUC={r['mean_auc']:.3f}, TSS={r['mean_tss']:.3f})", fontsize=10)
    fig.colorbar(im, ax=axs, shrink=0.4, label="Probability")
    fig.suptitle("Individual algorithm predictions — Cuscuta partita", fontsize=12)
    fig.savefig(FIG / "fig_ensemble_algorithms.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # Fig: variable importance
    imp_mean = importance.groupby("variable")["delta_auc"].mean().sort_values(ascending=True)
    fig, ax = plt.subplots(figsize=(8, max(4, len(VARS) * 0.6)))
    colors = plt.cm.viridis(np.linspace(0.3, 0.9, len(imp_mean)))
    ax.barh(imp_mean.index, imp_mean.values, color=colors)
    ax.set_xlabel("Mean ΔAUC (permutation importance)")
    ax.set_title("Variable importance across algorithms", fontsize=11)
    ax.axvline(0, color="gray", lw=0.5)
    fig.savefig(FIG / "fig_ensemble_importance.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # Fig: future projections (3-panel: current + 2 GCMs)
    fig, axs = plt.subplots(1, 3, figsize=(18, 7))
    titles = {
        "current": "Current (1981–2010)",
        "ACCESS1-0_rcp85_2050": "ACCESS1-0 RCP 8.5 (2040–2059)",
        "CNRM-CM5_rcp85_2050": "CNRM-CM5 RCP 8.5 (2040–2059)",
    }
    for ax, scenario_name in zip(axs, CENARIOS):
        s_lat = grids[scenario_name]["lat"]
        s_lon = grids[scenario_name]["lon"]
        ens = ensemble_preds[scenario_name]
        binary = np.where(np.isnan(ens), np.nan, np.where(ens >= ens_thr, 1, 0))
        im = base_ax(ax, s_lat, s_lon, binary, cmap=ListedColormap(["#f2f2f2", "#2e7d32"]), vmin=-0.5, vmax=1.5)
        ax.scatter(occ_all.lon, occ_all.lat, s=6, c="red", edgecolors="white", linewidths=0.2, zorder=5)
        ar = [r for r in area_rows if r["scenario"] == scenario_name][0]
        ax.set_title(f"{titles[scenario_name]}\n{ar['suitable_pct']}% suitable", fontsize=10)
    axs[0].legend(handles=[
        Patch(fc="#f2f2f2", ec="#777", lw=0.4, label="Unsuitable"),
        Patch(fc="#2e7d32", ec="#777", lw=0.4, label="Suitable"),
    ], loc="lower left", fontsize=8)
    fig.suptitle(f"Ensemble SDM binary predictions (threshold={ens_thr:.3f}, TSS={ens_tss:.3f})", fontsize=12)
    fig.savefig(FIG / "fig_ensemble_future.png", dpi=250, bbox_inches="tight")
    plt.close(fig)

    # ── summary ─────────────────────────────────────────────────────────────
    print("\n" + "=" * 60)
    print("ENSEMBLE SDM RESULTS")
    print("=" * 60)
    print(f"\nVariables: {VARS}")
    print(f"\nAlgorithm metrics:")
    print(pd.DataFrame(algo_metrics).to_string(index=False))
    print(f"\nEnsemble weights: {norm_weights}")
    print(f"\nArea statistics:")
    print(pd.DataFrame([r for r in area_rows if "_" not in r["scenario"] or "rcp85" in r["scenario"]]).to_string(index=False))
    print(f"\nTime: {time.time() - t0:.0f}s")
    print(f"\nOutputs saved to:")
    print(f"  {TAB / 'ensemble_metricas.csv'}")
    print(f"  {TAB / 'ensemble_variaveis.csv'}")
    print(f"  {TAB / 'ensemble_area_classes.csv'}")
    print(f"  {DADOS / 'grades/ensemble_cm30v3.csv'}")
    print(f"  {FIG / 'fig_ensemble_current.png'}")
    print(f"  {FIG / 'fig_ensemble_algorithms.png'}")
    print(f"  {FIG / 'fig_ensemble_importance.png'}")
    print(f"  {FIG / 'fig_ensemble_future.png'}")


if __name__ == "__main__":
    main()
