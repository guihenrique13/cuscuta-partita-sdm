"""Modern map style for article figures (plate carrée, Natural Earth outlines)."""
from __future__ import annotations

import numpy as np
import shapefile
import matplotlib as mpl
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path as MPath
from matplotlib.ticker import FixedLocator, FuncFormatter

from climex_lote import ROOT

NE = ROOT / "data/external/ne_50m"

OCEAN = "#eef2f5"
LAND = "#eceae4"
BORDER = "#5c5c5c"
INK = "#2b2b2b"
MUTED = "#6b6b6b"
GRID = "#ffffff"

EI_CLASSES = {
    "pt": ["Inadequado (EI = 0)", "Marginal (0 < EI < 10)", "Adequado (10 ≤ EI < 20)", "Ótimo (EI ≥ 20)"],
    "en": ["Unsuitable (EI = 0)", "Marginal (0 < EI < 10)", "Suitable (10 ≤ EI < 20)", "Optimal (EI ≥ 20)"],
}
EI_COLORS = ["#d6d3ca","#f6dc8c", "#e8894a", "#9e2f24"]
EI_CMAP = ListedColormap(EI_COLORS)
EI_NORM = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], 4)

PROB_CMAP = LinearSegmentedColormap.from_list(
    "prob", ["#f3f1ea", "#c9e3d6", "#6fb9b0", "#2a7f9e", "#1b3f73", "#120f3d"])
STRESS_CMAP = LinearSegmentedColormap.from_list(
    "stress", ["#fbeee2", "#f2b58c", "#d9653f", "#9c2a26", "#4f1016"])

AGREE_COLORS = ["#d6d3ca", "#0b7fb0", "#d98a1f", "#b8418a"]
CHANGE_COLORS = ["#3d7fd0", "#d0503a", "#159a7c", "#cf9a1c", "#d6d3ca"]


def setup():
    mpl.rcParams.update({
        "font.family": ["Inter", "DejaVu Sans"],
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.titleweight": "semibold",
        "axes.titlelocation": "left",
        "axes.titlepad": 6,
        "axes.edgecolor": "#b9b9b9",
        "axes.linewidth": 0.5,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "xtick.major.pad": 2,
        "ytick.major.pad": 2,
        "legend.frameon": False,
        "legend.fontsize": 7,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def classify(ei):
    c = np.full(ei.shape, np.nan)
    c[ei <= 0] = 0
    c[(ei > 0) & (ei < 10)] = 1
    c[(ei >= 10) & (ei < 20)] = 2
    c[ei >= 20] = 3
    return c


def raster(lat, lon, val, bbox, step):
    a = bbox[0] + ((lon.min() - bbox[0]) % step)
    b = bbox[1] + ((lat.min() - bbox[1]) % step)
    nx = int(round((bbox[2] - a) / step)) + 1
    ny = int(round((bbox[3] - b) / step)) + 1
    img = np.full((ny, nx), np.nan)
    ix = np.clip(np.round((lon - a) / step).astype(int), 0, nx - 1)
    iy = np.clip(np.round((lat - b) / step).astype(int), 0, ny - 1)
    img[iy, ix] = val
    ext = (a - step / 2, a + step * (nx - 0.5), b - step / 2, b + step * (ny - 0.5))
    return img, ext


_CACHE: dict = {}


def _paths(name, bbox, only_bra=False):
    key = (name, bbox, only_bra)
    if key in _CACHE:
        return _CACHE[key]
    rd = shapefile.Reader(str(NE / f"{name}.shp"))
    verts, codes = [], []
    for rec, shp in zip(rd.records(), rd.shapes()):
        if only_bra and rec["adm0_a3"] != "BRA":
            continue
        x0, y0, x1, y1 = shp.bbox
        if x1 < bbox[0] or x0 > bbox[2] or y1 < bbox[1] or y0 > bbox[3]:
            continue
        pts = np.asarray(shp.points)
        parts = list(shp.parts) + [len(pts)]
        for i in range(len(parts) - 1):
            seg = pts[parts[i]:parts[i + 1]]
            if len(seg) < 3:
                continue
            verts.extend(seg)
            codes.extend([MPath.MOVETO] + [MPath.LINETO] * (len(seg) - 1))
    path = MPath(np.asarray(verts), codes)
    _CACHE[key] = path
    return path


def _deg(v, ns):
    v = int(round(v))
    if v == 0:
        return "0°"
    return f"{abs(v)}°{ns[0] if v > 0 else ns[1]}"


def base(ax, bbox, grid_step=10, states=False):
    ax.set_facecolor(OCEAN)
    land = _paths("ne_50m_admin_0_countries", bbox)
    ax.add_patch(PathPatch(land, fc=LAND, ec="none", zorder=0))
    ax.set_xlim(bbox[0], bbox[2])
    ax.set_ylim(bbox[1], bbox[3])
    ax.set_aspect("equal")
    xs = np.arange(np.ceil(bbox[0] / grid_step) * grid_step, bbox[2] + 0.1, grid_step)
    ys = np.arange(np.ceil(bbox[1] / grid_step) * grid_step, bbox[3] + 0.1, grid_step)
    ax.xaxis.set_major_locator(FixedLocator(xs))
    ax.yaxis.set_major_locator(FixedLocator(ys))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: _deg(v, "EW")))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: _deg(v, "NS")))
    ax.grid(True, color=GRID, lw=0.5, alpha=0.9, zorder=4)
    ax.set_axisbelow(False)
    return land


def overlay(ax, land_path, img, ext, states=False, bbox=None, **kw):
    im = ax.imshow(img, origin="lower", extent=ext, interpolation="nearest", zorder=1, **kw)
    clip = PathPatch(land_path, transform=ax.transData, fc="none", ec="none")
    ax.add_patch(clip)
    im.set_clip_path(clip)
    if states and bbox is not None:
        ax.add_patch(PathPatch(_paths("ne_50m_admin_1_states_provinces", bbox, only_bra=True),
                               fc="none", ec=BORDER, lw=0.18, alpha=0.6, zorder=5))
    ax.add_patch(PathPatch(land_path, fc="none", ec=BORDER, lw=0.35, zorder=5))
    return im


def ei_map(ax, lat, lon, ei, bbox, step, grid_step=10, states=False):
    land = base(ax, bbox, grid_step)
    img, ext = raster(lat, lon, classify(ei), bbox, step)
    overlay(ax, land, img, ext, states=states, bbox=bbox, cmap=EI_CMAP, norm=EI_NORM)


def ei_handles(lang="pt"):
    return [Patch(fc=c, ec="none", label=n) for n, c in zip(EI_CLASSES[lang], EI_COLORS)]


def panel_letter(ax, letter):
    ax.text(0.96, 0.03, letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="bottom", ha="right", zorder=10)


def class_bar(ax, ei, area, lang="pt"):
    """Thin stacked bar of area share per EI class, drawn below the map."""
    c = classify(ei)
    shares = np.array([area[c == k].sum() for k in range(4)])
    shares = shares / shares.sum()
    bx = ax.inset_axes([0.0, -0.105, 1.0, 0.03])
    left = 0.0
    for k, s in enumerate(shares):
        bx.barh(0, s, left=left, color=EI_COLORS[k], height=1, edgecolor="white", lw=1)
        if s > 0.06:
            col = "white" if k == 3 else INK
            bx.text(left + s / 2, 0, f"{100 * s:.0f}%", ha="center", va="center",
                    fontsize=6.3, color=col)
        left += s
    bx.set_xlim(0, 1)
    bx.set_ylim(-0.5, 0.5)
    bx.axis("off")


def cell_area(lat, step):
    return (111.32 * step) ** 2 * np.cos(np.radians(lat))
