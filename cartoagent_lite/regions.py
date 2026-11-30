# Provenance: moved 2026-11-29 from cartoagent/roi.py (SHAPE_DEFAULTS, pick_factors, target_mass, gene_mass, Grid,
#   parse_bbox, density_maps, components, merge_circles, fit_circle, circle, roi_stats, detect, the punkst ring check,
#   roi_doc, write_roi, write_roi_collection, catalog_zoom, roi_zoom) and cartoagent/commands/roi.py (auto_scale,
#   factor_legend, _result_set, _punkst_image, _figure, _finish, render_overview, place_labels, background's
#   highlight composition, ds_bounds, load_bounds) and cartoagent/colors.py (write_punkst_color_table, hex_to_rgb)
#   (seqscope/cartoagent, Apache-2.0) at c6a0d46de81908530b2244cc23dc1ce94d5c6cb2. The numpy smoothing, labelling
#   and outline, the ring arrays in place of shapely, bookmark_settings and the script are new. See PROVENANCE.tsv.
"""regions — find regions where chosen factors dominate (immune infiltrates, compact structures), write them as
CartoScope ROI files, draw a review figure, and write the settings of a Bookmark file for them.

Needs numpy, pandas and matplotlib; no scipy, no shapely. Coordinates are µm in the Catalog frame (y up).

Detection (`detect`, deterministic; every value is an argument and is printed and written by the script):
 1. target factors: given, or picked from marker genes (pick_factors: each gene votes for the factor that holds
    the largest share of its model-matrix weight; a voted factor is kept when it holds at least min_share of the
    markers' weight).
 2. per molecule, target mass = sum of P over the top-3 labels whose K is a target.
 3. total and target mass on a `grid` µm grid, gaussian-smoothed (`sigma` µm; `_gaussian`, equal to scipy's
    gaussian_filter with mode 'constant'); target fraction = smoothed target / smoothed total.
 4. mask = fraction >= min_frac and smoothed density >= min_density molecules/µm²; 8-connected components
    (`_label8`, equal to scipy's label with a 3 x 3 structure); components smaller than a circle of radius
    min_radius/2 are dropped.
 5. the outline step (`outline`, an argument): circle: equal-area circle per component, overlapping circles merged
    and refit; blob: the outline of the component's grid cells, closed by one cell, simplified by half a cell,
    holes filled, grown by `pad`, overlapping blobs merged (`numpy_outline`). cartoagent passes its own (shapely)
    outline here, so the two tools may draw slightly different blob outlines for the same request.
 6. keep candidates whose equal-area radius minus the pad is in [min_radius, max_radius] and whose target mass
    (molecules inside, `inside`: an argument too) is >= min_mass.
 7. score = target mass / molecules inside; ROIs numbered by descending score.

`SHAPE_DEFAULTS` are the starting values for a kind of shape (blob, circle), not values tuned on a Dataset; the
skill says when to change them, and the script names every value it used.

ROI files: a CartoScope single-ROI wrapper per region (`roi_doc`, `write_roi`) and one FeatureCollection of all
(`write_roi_collection`); rings are written rounded to 1e-4 µm, exterior rings only, with the vertices that punkst
would refuse moved by at most 0.2 µm (`punkst_safe_rings`).

Script (exit 0 done, 2 a stop with one sentence after 'error: '):

    python3 regions.py detect --dataset ADDRESS --model ID --factors K,K [values] --name NAME --out-dir DIR \
        [--work DIR] [--box xmin,ymin,xmax,ymax] [--bookmark]
    python3 regions.py detect --dataset ADDRESS --model ID --factors-list

It writes <name>.rois.geojson, <name>.<roi_id>.geojson, <name>.rois.tsv, <name>.overview.png, <name>.detect.txt
(and <name>.factors.tsv with --marker-genes, <name>.bookmark.yaml with --bookmark) into --out-dir; punkst, the
molecule table and the count grid go into --work.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import re
import sys
import textwrap
import time
from dataclasses import dataclass, field
from pathlib import Path

PACKAGES = ("numpy", "pandas", "matplotlib")


def missing_packages():
    return [p for p in PACKAGES if importlib.util.find_spec(p) is None]


def packages_sentence(missing):
    return ("Finding regions needs the Python packages numpy, pandas and matplotlib, and "
            f"{', '.join(missing)} cannot be imported here. Install them with: "
            "python3 -m pip install numpy pandas matplotlib")


_MISSING = missing_packages()
if _MISSING:
    if __name__ == "__main__":
        print(f"error: {packages_sentence(_MISSING)}", file=sys.stderr)
        sys.exit(2)
    raise ImportError(packages_sentence(_MISSING))

if __package__ in (None, ""):  # direct script invocation: put the cartoagent-lite folder on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

DEFAULT_COLOR = "#00FFAA"
WRITE_DIGITS = 4            # coordinates are written rounded to 1e-4 µm
PUNKST_SCALE = 10           # punkst snaps GeoJSON coordinates to llround(x * 10) (region_query.cpp)
DEFAULT_ZOOM = 18           # CartoScope zoomLevel when the Catalog states none
# PROVISIONAL: no CartoStore catalog.yaml states a CartoScope zoom yet, so these key names are a guess
ZOOM_KEYS = ("zoomLevel", "zoom")
SHAPE_DEFAULTS = {   # starting values per kind of shape (compact structures: circles; infiltrates: blobs)
    "circle": dict(sigma=8.0, min_frac=0.5, min_radius=40.0, max_radius=200.0, min_mass=500.0, pad=0.0),
    "blob": dict(sigma=12.0, min_frac=0.3, min_radius=25.0, max_radius=None, min_mass=1000.0, pad=0.0),
}
GRID_UM, MIN_DENSITY, PICK_MIN_SHARE = 4.0, 0.05, 0.1     # starting values of --grid, --min-density, --pick-min-share
BOX_MARGIN = 200.0          # µm read around a --box when no --max-radius is given (cartoagent's value)
MISSING_HEX = "#808080"
DIM = 0.4                   # brightness of the other factors under the highlighted ones in the review figure
TABLE_COLS = ["roi_id", "kind", "cx", "cy", "radius", "area", "score", "n_molecules", "factors", "genes",
              "target_mass", "min_frac", "sigma"]


class RegionsError(ValueError):
    """Something the user can fix; str(e) is one plain sentence."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


# ---------------------------------------------------------------- ROIs as ring arrays

@dataclass
class Roi:
    """A region: name, geometry and properties. geom: a list of closed exterior rings ((n, 2) float arrays, µm),
    or anything `rings_of` reads (a GeoJSON geometry dict, an object with __geo_interface__)."""
    name: str
    geom: object
    props: dict = field(default_factory=dict)

    @property
    def color(self):
        return self.props.get("color", DEFAULT_COLOR)


def _close_ring(r):
    r = np.asarray(r, dtype=float)[:, :2]
    if len(r) and not np.array_equal(r[0], r[-1]):
        r = np.vstack([r, r[:1]])
    return r


def rings_of(obj):
    """Closed exterior rings ((n, 2) float arrays) of a Roi (or anything with .geom), a list of rings, a GeoJSON
    Polygon / MultiPolygon dict, or an object with __geo_interface__ (shapely). Holes are not returned."""
    if hasattr(obj, "geom") and not isinstance(obj, (list, tuple, dict, np.ndarray)):
        obj = obj.geom
    if hasattr(obj, "__geo_interface__") and not isinstance(obj, dict):
        obj = obj.__geo_interface__
    if isinstance(obj, dict):
        t, c = obj.get("type"), obj.get("coordinates")
        if t == "Polygon":
            return [_close_ring(c[0])] if c else []
        if t == "MultiPolygon":
            return [_close_ring(p[0]) for p in c if p]
        if t == "GeometryCollection":
            return [r for g in obj.get("geometries") or [] for r in rings_of(g)]
        raise RegionsError(f"an ROI geometry of type {t} has no area")
    if isinstance(obj, np.ndarray) and obj.ndim == 2:
        return [_close_ring(obj)]
    return [_close_ring(r) for r in obj]


def ring_area(ring):
    """Signed area of a ring (counter-clockwise > 0), shoelace."""
    r = np.asarray(ring, dtype=float)
    x, y = r[:, 0], r[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def rings_area(rings):
    return float(sum(abs(ring_area(r)) for r in rings))


def rings_bounds(rings):
    a = np.vstack([np.asarray(r)[:, :2] for r in rings])
    return float(a[:, 0].min()), float(a[:, 1].min()), float(a[:, 0].max()), float(a[:, 1].max())


def ring_centroid(ring):
    """(cx, cy) of a simple closed ring (area-weighted polygon centroid)."""
    r = np.asarray(ring, dtype=float)
    x, y = r[:, 0], r[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cross = x * y1 - x1 * y
    a = cross.sum() / 2
    if a == 0:
        return float(x.mean()), float(y.mean())
    return float(((x + x1) * cross).sum() / (6 * a)), float(((y + y1) * cross).sum() / (6 * a))


def inside_rings(geom, x, y):
    """Point-in-ROI mask (any ring) with matplotlib's path test."""
    from matplotlib.path import Path as MplPath
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    pts = np.column_stack([x, y])
    out = np.zeros(len(x), dtype=bool)
    for r in rings_of(geom):
        out |= MplPath(r).contains_points(pts)
    return out


# ---------------------------------------------------------------- target, grid, smoothing, components

def pick_factors(mm, genes, min_share=PICK_MIN_SHARE, note=_quiet):
    """Target factors for marker genes from a genes x factors model matrix.

    Each gene votes for its top-share factor; voted factors with gene-averaged share >= min_share are kept.
    Returns (factors sorted by share, table K share mass_frac enrichment votes picked). Genes missing from the
    matrix are dropped with a note (RegionsError if none remain)."""
    have = [g for g in genes if g in mm.index]
    miss = [g for g in genes if g not in mm.index]
    if miss:
        note("marker genes not in the model matrix (dropped): %s", ", ".join(miss))
    if not have:
        raise RegionsError(f"none of the marker genes {genes} is in the model matrix")
    sub = mm.loc[have].astype(float)
    share = sub.div(sub.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    tab = pd.DataFrame({"K": [int(k) for k in mm.columns],
                        "share": share.mean(axis=0).to_numpy(),
                        "mass_frac": (sub.sum(axis=0) / sub.to_numpy().sum()).to_numpy(),
                        "enrichment": ((sub.sum(axis=0) / mm.sum(axis=0)) /
                                       (sub.to_numpy().sum() / mm.to_numpy().sum())).to_numpy()})
    votes = share.idxmax(axis=1)
    tab["votes"] = [",".join(g for g, k in votes.items() if k == K) for K in tab["K"]]
    tab["picked"] = (tab["votes"] != "") & (tab["share"] >= min_share)
    tab = tab.sort_values(["share", "K"], ascending=[False, True]).reset_index(drop=True)
    picked = [int(k) for k in tab.loc[tab["picked"], "K"]]
    if not picked:
        raise RegionsError(f"no factor holds >= {min_share} of the markers' weight; "
                           "lower --pick-min-share or give --factors")
    return picked, tab


def target_mass(df, lid, factors):
    """Per-molecule mass of the target factors: sum of P over top-k slots with K in factors."""
    fs = np.asarray(sorted(factors))
    out = np.zeros(len(df))
    for i in (1, 2, 3):
        k, p = f"{lid}_K{i}", f"{lid}_P{i}"
        if k in df.columns:
            out += np.where(np.isin(df[k].to_numpy(), fs), df[p].to_numpy(dtype=float), 0.0)
    return out


def gene_mass(df, genes):
    """Per-molecule mass of the target genes: 1 for a molecule of one of `genes`, else 0 (no model involved)."""
    return np.isin(df["gene"].astype(str).to_numpy(), np.asarray(sorted(genes))).astype(float)


class Grid:
    """Regular grid over bounds; cell (row j, col i) covers x0+i*g .. and y0+j*g .. (row 0 = ymin)."""

    def __init__(self, bounds, step):
        self.x0, self.y0, x1, y1 = map(float, bounds)
        self.step = float(step)
        self.nx = int(math.floor((x1 - self.x0) / step)) + 1
        self.ny = int(math.floor((y1 - self.y0) / step)) + 1

    @property
    def shape(self):
        return (self.ny, self.nx)

    @property
    def extent(self):
        return (self.x0, self.x0 + self.nx * self.step, self.y0, self.y0 + self.ny * self.step)

    def index(self, x, y):
        i = np.clip(((np.asarray(x) - self.x0) // self.step).astype(np.int64), 0, self.nx - 1)
        j = np.clip(((np.asarray(y) - self.y0) // self.step).astype(np.int64), 0, self.ny - 1)
        return j, i

    def accumulate(self, x, y, w=None):
        j, i = self.index(x, y)
        return np.bincount(j * self.nx + i, weights=w, minlength=self.nx * self.ny).astype(float).reshape(self.shape)


def parse_bbox(s):
    """'xmin,ymin,xmax,ymax' (µm) -> tuple of floats, or None for an empty value."""
    if not s:
        return None
    try:
        v = [float(x) for x in str(s).split(",")]
    except ValueError:
        v = []
    if len(v) != 4 or v[0] >= v[2] or v[1] >= v[3]:
        raise RegionsError(f"the box must be xmin,ymin,xmax,ymax with min < max, got '{s}'")
    return tuple(v)


def _gaussian(a, sigma, truncate=4.0):
    """scipy.ndimage.gaussian_filter(a, sigma, mode='constant') (cval 0, default truncate 4), with numpy alone."""
    a = np.asarray(a, dtype=float)
    r = int(truncate * float(sigma) + 0.5)
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / float(sigma)) ** 2)
    k /= k.sum()
    for axis in (0, 1):
        n = a.shape[axis]
        a = np.apply_along_axis(lambda v: np.convolve(v, k, mode="full")[r:r + n], axis, a)
    return a


def _label8(mask):
    """8-connected components of a boolean mask: (labels int32 array, n), numbered in raster order as
    scipy.ndimage.label(mask, structure=np.ones((3, 3))) numbers them."""
    mask = np.asarray(mask, dtype=bool)
    lab = np.zeros(mask.shape, dtype=np.int32)
    n = 0
    ny, nx = mask.shape
    for j0, i0 in zip(*np.nonzero(mask)):
        if lab[j0, i0]:
            continue
        n += 1
        lab[j0, i0] = n
        stack = [(j0, i0)]
        while stack:
            j, i = stack.pop()
            for dj in (-1, 0, 1):
                a = j + dj
                if a < 0 or a >= ny:
                    continue
                for di in (-1, 0, 1):
                    b = i + di
                    if 0 <= b < nx and mask[a, b] and not lab[a, b]:
                        lab[a, b] = n
                        stack.append((a, b))
    return lab, n


def density_maps(df, tmass, grid, sigma):
    """Raw and smoothed (total, target) rasters and the smoothed target fraction."""
    x, y = df["x"].to_numpy(), df["y"].to_numpy()
    tot = grid.accumulate(x, y)
    tgt = grid.accumulate(x, y, tmass)
    s = sigma / grid.step
    stot = _gaussian(tot, s)
    stgt = _gaussian(tgt, s)
    frac = np.divide(stgt, stot, out=np.zeros_like(stot), where=stot > 1e-9)
    return {"tot": tot, "tgt": tgt, "stot": stot, "stgt": stgt, "frac": frac,
            "density": stot / grid.step ** 2}


def components(maps, grid, min_frac, min_density, min_area=0.0, note=_quiet):
    """Connected components of the thresholded fraction map -> list of boolean cell masks (grid shape), one per
    component of at least min_area µm², in label order."""
    mask = (maps["frac"] >= min_frac) & (maps["density"] >= min_density)
    lab, n = _label8(mask)
    if n == 0:
        return []
    sizes = np.bincount(lab.ravel())[1:] * grid.step ** 2
    keep = np.nonzero(sizes >= min_area)[0] + 1
    note("mask: %d component(s); %d with area >= %.0f µm²", n, len(keep), min_area)
    return [lab == c for c in keep]


def circle(cx, cy, r, n=72):
    """Closed ring of the regular n-gon inscribed in the circle (area 0.13% low for n=72)."""
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ring = np.column_stack([cx + r * np.cos(t), cy + r * np.sin(t)])
    return np.vstack([ring, ring[:1]])


def merge_circles(items, fit):
    """Equal-area circles per item; overlapping circles are merged (refit on the union). fit(group of items) ->
    (cx, cy, r). Returns (circles, groups)."""
    groups = [[g] for g in items]
    while True:
        circ = [fit(gs) for gs in groups]
        merged = False
        for a in range(len(circ)):
            for b in range(a + 1, len(circ)):
                (xa, ya, ra), (xb, yb, rb) = circ[a], circ[b]
                if math.hypot(xa - xb, ya - yb) < ra + rb:
                    groups[a] += groups.pop(b)
                    merged = True
                    break
            if merged:
                break
        if not merged:
            return circ, groups


def fit_circle_cells(masks, grid):
    """(cx, cy, r) of the union of grid-cell masks: the centroid of the cells and the equal-area radius."""
    u = np.logical_or.reduce(masks)
    j, i = np.nonzero(u)
    if len(j) == 0:
        raise RegionsError("a component has no cells")
    cx = grid.x0 + (i.mean() + 0.5) * grid.step
    cy = grid.y0 + (j.mean() + 0.5) * grid.step
    return float(cx), float(cy), math.sqrt(len(j) * grid.step ** 2 / math.pi)


# ---------------------------------------------------------------- the numpy outline

def _close1(m):
    """Binary closing by one cell (3 x 3) of a mask padded by at least 2, then cells that touch only at a corner are
    bridged (so every outline is one simple ring)."""
    d = np.zeros_like(m)
    for dj in (-1, 0, 1):
        for di in (-1, 0, 1):
            d |= np.roll(np.roll(m, dj, 0), di, 1)
    e = np.ones_like(m)
    for dj in (-1, 0, 1):
        for di in (-1, 0, 1):
            e &= np.roll(np.roll(d, dj, 0), di, 1)
    return _bridge(e)


def _bridge(e):
    e = e.copy()
    while True:
        a, b, c, dd = e[:-1, :-1], e[1:, 1:], e[:-1, 1:], e[1:, :-1]
        diag = a & b & ~c & ~dd
        anti = c & dd & ~a & ~b
        if not diag.any() and not anti.any():
            return e
        e[:-1, 1:] |= diag
        e[:-1, :-1] |= anti


def _dilate(m, cells):
    """Grow a mask by a disk of `cells` cells (padded enough by the caller)."""
    if cells <= 0:
        return m
    out = m.copy()
    for dj in range(-cells, cells + 1):
        for di in range(-cells, cells + 1):
            if dj * dj + di * di <= cells * cells:
                out |= np.roll(np.roll(m, dj, 0), di, 1)
    return out


def _outer_ring(m):
    """The outer outline of the cells of a padded mask as grid-corner points (i, j): the largest ring traced."""
    nxt = {}
    for j, i in zip(*np.nonzero(m)):
        if not m[j - 1, i]:
            nxt[(i, j)] = (i + 1, j)
        if not m[j, i + 1]:
            nxt[(i + 1, j)] = (i + 1, j + 1)
        if not m[j + 1, i]:
            nxt[(i + 1, j + 1)] = (i, j + 1)
        if not m[j, i - 1]:
            nxt[(i, j + 1)] = (i, j)
    rings = []
    while nxt:
        start = next(iter(nxt))
        ring, p = [start], nxt.pop(start)
        while p != start:
            ring.append(p)
            p = nxt.pop(p)
        rings.append(np.array(ring, dtype=float))
    return max(rings, key=lambda r: abs(ring_area(r)))


def _simplify(r, tol):
    """Douglas-Peucker on an open ring of corner points (split at the first point and the point farthest from it)."""
    def dp(pts):
        if len(pts) < 3:
            return pts
        a, b = pts[0], pts[-1]
        ab = b - a
        n = math.hypot(*ab)
        d = (np.abs(ab[0] * (pts[:, 1] - a[1]) - ab[1] * (pts[:, 0] - a[0])) / n if n > 0
             else np.hypot(pts[:, 0] - a[0], pts[:, 1] - a[1]))
        k = int(np.argmax(d))
        if d[k] <= tol:
            return np.array([a, b])
        return np.vstack([dp(pts[:k + 1])[:-1], dp(pts[k:])])
    far = int(np.argmax(np.hypot(r[:, 0] - r[0, 0], r[:, 1] - r[0, 1])))
    first = dp(r[:far + 1])
    second = dp(np.vstack([r[far:], r[:1]]))
    return np.vstack([first[:-1], second[:-1]])


def numpy_outline(comps, grid, shape, pad, note=_quiet):
    """The outline step of `detect` with numpy alone: candidates [{kind, geom, cx, cy, r, area, bounds}] from the
    component cell masks. circle: equal-area circle per component, overlapping circles merged (merge_circles);
    blob: each component closed by one cell and grown by `pad` (rounded to whole cells), components that then
    overlap merged, the outer outline traced (holes filled) and simplified by half a cell."""
    out = []
    if shape == "circle":
        circ, _ = merge_circles(comps, lambda gs: fit_circle_cells(gs, grid))
        if len(circ) < len(comps):
            note("merged %d overlapping circles into %d", len(comps), len(circ))
        for cx, cy, r in circ:
            r += pad
            ring = circle(cx, cy, r)
            out.append({"kind": "circle", "geom": [ring], "cx": cx, "cy": cy, "r": r,
                        "area": abs(ring_area(ring)), "bounds": rings_bounds([ring])})
        return out
    grow = int(round(pad / grid.step)) if pad else 0
    margin = 2 + grow
    shown = []                                     # (global flat cell indices of the closed mask) per component
    W = grid.nx + 2 * margin
    for m in comps:
        j, i = np.nonzero(m)
        j0, j1, i0, i1 = j.min(), j.max(), i.min(), i.max()
        crop = np.zeros((j1 - j0 + 1 + 2 * margin, i1 - i0 + 1 + 2 * margin), dtype=bool)
        crop[j - j0 + margin, i - i0 + margin] = True
        c = _dilate(_close1(crop), grow)
        cj, ci = np.nonzero(c)
        shown.append((cj + j0) * W + (ci + i0))     # global (padded-grid) indices
    parent = list(range(len(shown)))

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a in range(len(shown)):
        for b in range(a + 1, len(shown)):
            if root(a) != root(b) and np.intersect1d(shown[a], shown[b], assume_unique=True).size:
                parent[root(b)] = root(a)
    groups = {}
    for a in range(len(shown)):
        groups.setdefault(root(a), []).append(a)
    if len(groups) < len(shown):
        note("merged %d overlapping blobs into %d", len(shown), len(groups))
    for members in groups.values():
        idx = np.unique(np.concatenate([shown[a] for a in members]))
        gj, gi = idx // W, idx % W                  # padded-grid rows / cols (offset by `margin`)
        j0, i0 = gj.min() - 2, gi.min() - 2
        crop = np.zeros((gj.max() - j0 + 3, gi.max() - i0 + 3), dtype=bool)
        crop[gj - j0, gi - i0] = True
        ring = _simplify(_outer_ring(_bridge(crop)), 0.5)
        ring[:, 0] += i0 - margin
        ring[:, 1] += j0 - margin
        xy = np.column_stack([grid.x0 + ring[:, 0] * grid.step, grid.y0 + ring[:, 1] * grid.step])
        xy = np.vstack([xy, xy[:1]])
        area = abs(ring_area(xy))
        cx, cy = ring_centroid(xy)
        out.append({"kind": "blob", "geom": [xy], "cx": cx, "cy": cy, "r": math.sqrt(area / math.pi),
                    "area": area, "bounds": rings_bounds([xy])})
    return out


# ---------------------------------------------------------------- detection

def roi_stats(geom, bounds, x, y, tmass, inside=inside_rings):
    """(n_molecules, target_mass) of the molecules inside geom (bounds: its xmin, ymin, xmax, ymax)."""
    xmin, ymin, xmax, ymax = bounds
    sel = np.nonzero((x >= xmin) & (x <= xmax) & (y >= ymin) & (y <= ymax))[0]
    ins = sel[inside(geom, x[sel], y[sel])]
    return int(len(ins)), float(tmass[ins].sum())


def detect(df, lid, factors, shape="circle", grid=GRID_UM, sigma=None, min_frac=None, min_density=MIN_DENSITY,
           min_mass=None, min_radius=None, max_radius=None, pad=None, bounds=None, centre_box=None,
           prefix="roi", genes=None, outline=None, inside=None, note=_quiet):
    """Detect ROIs in a decode table (columns x y [gene] <lid>_K1.._P3). Returns (table, [Roi], maps, Grid, params).

    The target mass of a molecule is the P of the target factors, or with `genes` (model-free) 1 for a molecule of
    one of those genes. Unset values take the SHAPE_DEFAULTS of `shape`. centre_box: keep only ROIs whose centre lies
    in (xmin, ymin, xmax, ymax). outline(comps, grid, shape, pad) -> candidates [{kind, geom, cx, cy, r, area,
    bounds}] (default numpy_outline); inside(geom, x, y) -> bool mask (default inside_rings): the two steps that
    need geometry. note(fmt, *args) receives the progress lines."""
    if shape not in SHAPE_DEFAULTS:
        raise RegionsError(f"unknown ROI shape '{shape}' ({', '.join(SHAPE_DEFAULTS)})")
    outline = outline or (lambda c, g, s, p: numpy_outline(c, g, s, p, note=note))
    inside = inside or inside_rings
    par = dict(SHAPE_DEFAULTS[shape])
    for k, v in dict(sigma=sigma, min_frac=min_frac, min_mass=min_mass, min_radius=min_radius,
                     max_radius=max_radius, pad=pad).items():
        if v is not None:
            par[k] = v
    par.update(shape=shape, grid=grid, min_density=min_density, factors=sorted(factors),
               genes=sorted(genes) if genes else None, target="genes" if genes else "factors")
    if bounds is None:
        bounds = (df["x"].min(), df["y"].min(), df["x"].max(), df["y"].max())
    g = Grid(bounds, grid)
    tm = gene_mass(df, genes) if genes else target_mass(df, lid, factors)
    maps = density_maps(df, tm, g, par["sigma"])
    comps = components(maps, g, par["min_frac"], min_density, min_area=math.pi * (par["min_radius"] / 2) ** 2,
                       note=note)
    x, y = df["x"].to_numpy(), df["y"].to_numpy()
    cands = outline(comps, g, shape, par["pad"]) if comps else []
    rows, dropped = [], {"radius": 0, "mass": 0, "centre": 0}
    for c in cands:
        cx, cy, r = c["cx"], c["cy"], c["r"]
        if centre_box is not None and not (centre_box[0] <= cx <= centre_box[2] and
                                           centre_box[1] <= cy <= centre_box[3]):
            dropped["centre"] += 1
            continue
        r0 = r - par["pad"]   # size filter on the unpadded radius
        if r0 < par["min_radius"] or (par["max_radius"] is not None and r0 > par["max_radius"]):
            dropped["radius"] += 1
            continue
        n, mass = roi_stats(c["geom"], c["bounds"], x, y, tm, inside)
        if mass < par["min_mass"]:
            dropped["mass"] += 1
            continue
        rows.append(dict(kind=c["kind"], cx=cx, cy=cy, radius=r, area=c["area"], score=mass / max(n, 1),
                         n_molecules=n, target_mass=mass, geom=c["geom"]))
    note("%d candidate ROI(s): %d kept, %d dropped by radius [%s, %s], %d by min mass %.0f%s",
         len(cands), len(rows), dropped["radius"], par["min_radius"], par["max_radius"],
         dropped["mass"], par["min_mass"],
         f", {dropped['centre']} with centre outside the bbox" if centre_box is not None else "")
    par["dropped"] = dict(dropped)
    par["n_components"] = len(comps)
    par["n_candidates"] = len(cands)
    rows.sort(key=lambda r: (-r["score"], r["cx"], r["cy"]))
    rois, recs = [], []
    width = max(2, len(str(len(rows))))
    for i, r in enumerate(rows, 1):
        rid = f"{prefix}_{i:0{width}d}"
        geom = r.pop("geom")
        rois.append(Roi(rid, geom, {"kind": r["kind"], "score": round(r["score"], 4)}))
        recs.append({"roi_id": rid, **r, "factors": ",".join(map(str, sorted(factors))),
                     "genes": ",".join(sorted(genes)) if genes else "",
                     "min_frac": par["min_frac"], "sigma": par["sigma"]})
    return pd.DataFrame(recs, columns=TABLE_COLS), rois, maps, g, par


def sample_bounds(full, box):
    """box clipped to the Sample's bounds (the Sample's bounds when box is None)."""
    full = tuple(full)
    if box is None:
        return full
    b = (max(box[0], full[0]), max(box[1], full[1]), min(box[2], full[2]), min(box[3], full[3]))
    if b[0] >= b[2] or b[1] >= b[3]:
        raise RegionsError(f"the box {tuple(box)} does not overlap the Sample {full}")
    return b


def load_bounds(full, box, shape, max_radius=None, pad=None):
    """Bounds whose molecules are read for a box: the box grown by the largest ROI radius + pad (so ROIs centred
    inside it are whole), clipped to the Sample. None when there is no box (the whole Sample)."""
    if box is None:
        return None
    margin = (max_radius or SHAPE_DEFAULTS[shape]["max_radius"] or BOX_MARGIN) + (pad or 0.0)
    return sample_bounds(full, (box[0] - margin, box[1] - margin, box[2] + margin, box[3] + margin))


# ---------------------------------------------------------------- ring check for punkst

def _punkst_ints(ring):
    """Ring coords as punkst sees them: llround(x*10), closing point and repeats dropped,
    collinear vertices trimmed (Clipper TrimCollinear)."""
    a = np.asarray(ring, dtype=float)[:, :2] * PUNKST_SCALE
    p = (np.sign(a) * np.floor(np.abs(a) + 0.5)).astype(np.int64)
    while len(p) > 1 and (p[0] == p[-1]).all():
        p = p[:-1]
    keep = np.r_[True, (np.diff(p, axis=0) != 0).any(axis=1)]
    p = p[keep]
    while len(p) >= 3:
        prv, nxt = np.roll(p, 1, axis=0), np.roll(p, -1, axis=0)
        cross = (p[:, 0] - prv[:, 0]) * (nxt[:, 1] - prv[:, 1]) - (p[:, 1] - prv[:, 1]) * (nxt[:, 0] - prv[:, 0])
        if (cross != 0).all():
            break
        p = p[np.r_[np.flatnonzero(cross == 0)[0] != np.arange(len(p))]]
    return p


def punkst_bad_vertices(ring):
    """Vertex indices (of `_punkst_ints(ring)`) that make punkst reject the ring.

    punkst's has_self_intersection() uses Clipper2 SegmentsIntersect(inclusive=true), which returns
    true whenever the start of one segment lies on the infinite LINE of a non-parallel,
    non-adjacent segment. Rings traced on a regular grid (detect blobs) hit this all the
    time, and punkst then aborts with "No valid Polygon or MultiPolygon rings".
    Returns (ints, bad_index_array); an empty array means punkst accepts the ring.
    """
    p = _punkst_ints(ring)
    n = len(p)
    if n < 4:
        return p, (np.arange(n) if n < 3 else np.array([], dtype=int))
    a, d = p.astype(float), (np.roll(p, -1, axis=0) - p).astype(float)
    i, j = np.triu_indices(n, k=2)
    adj = (i == 0) & (j == n - 1)
    i, j = i[~adj], j[~adj]
    ai, aj, bi, bj = a[i], a[j], a[i] + d[i], a[j] + d[j]
    shared = ((ai == aj).all(1) | (ai == bj).all(1) | (bi == aj).all(1) | (bi == bj).all(1))
    d1, d2 = d[i], d[j]
    cp = d1[:, 1] * d2[:, 0] - d2[:, 1] * d1[:, 0]
    dx, dy = ai[:, 0] - aj[:, 0], ai[:, 1] - aj[:, 1]
    t1 = dx * d2[:, 1] - dy * d2[:, 0]
    t2 = dx * d1[:, 1] - dy * d1[:, 0]
    pass1 = np.where(t1 > 0, (cp >= 0) & (t1 <= cp), (cp <= 0) & (t1 >= cp))
    hit2 = np.where(t2 > 0, (cp > 0) & (t2 <= cp), (cp < 0) & (t2 >= cp))
    inter = (cp != 0) & ((t1 == 0) | (pass1 & ((t2 == 0) | hit2)))
    bad = shared | inter
    return p, np.unique(np.r_[i[bad], j[bad]])


def punkst_ok_rings(rings):
    """True if punkst keeps every ring (see punkst_bad_vertices)."""
    return all(len(punkst_bad_vertices(r)[1]) == 0 for r in rings)


def ring_simple(ring):
    """True for a closed ring of at least 3 distinct points whose edges cross or touch nowhere but at shared
    corners of neighbouring edges, and with an area (what shapely calls a valid polygon shell)."""
    r = _close_ring(ring)
    p = r[:-1]
    n = len(p)
    if n < 3 or abs(ring_area(r)) <= 0:
        return False
    a, b = p, np.roll(p, -1, axis=0)
    i, j = np.triu_indices(n, k=1)
    nb = (j == i + 1) | ((i == 0) & (j == n - 1))
    i, j = i[~nb], j[~nb]
    p1, p2, p3, p4 = a[i], b[i], a[j], b[j]

    def orient(u, v, w):
        return np.sign((v[:, 0] - u[:, 0]) * (w[:, 1] - u[:, 1]) - (v[:, 1] - u[:, 1]) * (w[:, 0] - u[:, 0]))

    def on_seg(u, v, w):   # w on segment u-v, given collinear
        return ((np.minimum(u[:, 0], v[:, 0]) <= w[:, 0]) & (w[:, 0] <= np.maximum(u[:, 0], v[:, 0])) &
                (np.minimum(u[:, 1], v[:, 1]) <= w[:, 1]) & (w[:, 1] <= np.maximum(u[:, 1], v[:, 1])))
    o1, o2, o3, o4 = orient(p1, p2, p3), orient(p1, p2, p4), orient(p3, p4, p1), orient(p3, p4, p2)
    cross = (o1 != o2) & (o3 != o4) & (o1 != 0) & (o2 != 0) & (o3 != 0) & (o4 != 0)
    touch = (((o1 == 0) & on_seg(p1, p2, p3)) | ((o2 == 0) & on_seg(p1, p2, p4)) |
             ((o3 == 0) & on_seg(p3, p4, p1)) | ((o4 == 0) & on_seg(p3, p4, p2)))
    # neighbouring edges may only share their corner: a fold back along the previous edge is a touch too
    k = np.arange(n)
    u, v, w = a[k], b[k], b[(k + 1) % n]
    fold = (orient(u, v, w) == 0) & ((w[:, 0] - v[:, 0]) * (u[:, 0] - v[:, 0]) +
                                     (w[:, 1] - v[:, 1]) * (u[:, 1] - v[:, 1]) > 0)
    return not (cross.any() or touch.any() or fold.any())


def punkst_nudge(ring, tries=60, valid=None):
    """Move the vertices punkst would refuse by 0.1 to 0.2 µm until punkst accepts the ring (deterministic: the
    random steps are seeded by the ring's length). ring: closed (n+1, 2). Returns (closed ring, moves) or (None,
    moves) when no acceptable ring was found in `tries` rounds, or the result is not a simple ring (valid(ring),
    default ring_simple)."""
    valid = valid or ring_simple
    ring = np.asarray(ring, dtype=float)[:-1, :2].copy()
    rng = np.random.default_rng(len(ring))
    moved = 0
    for _ in range(tries):
        ints, bad = punkst_bad_vertices(np.vstack([ring, ring[:1]]))
        if len(bad) == 0:
            break
        # map punkst-int vertices back to ring rows by nearest position
        pts = ints[bad] / PUNKST_SCALE
        rows = np.unique(np.argmin(((ring[None, :, :] - pts[:, None, :]) ** 2).sum(-1), axis=1))
        ring[rows] += rng.choice([-1, 1], size=(len(rows), 2)) * rng.uniform(0.1, 0.2, size=(len(rows), 2))
        ring = np.round(ring, WRITE_DIGITS)
        moved += len(rows)
    else:
        return None, moved
    out = np.vstack([ring, ring[:1]])
    if not valid(out):
        return None, moved
    return out, moved


def punkst_safe_rings(rings, label="roi", note=_quiet):
    """Rings punkst accepts: each refused ring nudged (punkst_nudge); a ring that cannot be made acceptable is kept
    as it is, with a note."""
    out = []
    for r in rings:
        if punkst_ok_rings([r]):
            out.append(r)
            continue
        new, moved = punkst_nudge(r)
        if new is None:
            note("ROI %s: could not make the ring acceptable to punkst", label)
            out.append(r)
        else:
            note("ROI %s: nudged %d vertex move(s) by <= 0.2 µm so punkst accepts the ring", label, moved)
            out.append(new)
    return out


def _round_rings(rings, ndigits=WRITE_DIGITS):
    return [np.round(np.asarray(r, dtype=float), ndigits) for r in rings]


def tool_rings(geom, label="roi", note=_quiet):
    """The rings exactly as the writers write them: exterior rings only, rounded to 1e-4 µm, nudged so punkst
    accepts them. Apply it once before writing one ROI to several files, so the nudge (and its note) happens once."""
    rings = [r for r in rings_of(geom) if len(r) >= 4]
    if not rings:
        raise RegionsError(f"ROI {label}: no ring with an area")
    return _round_rings(punkst_safe_rings(_round_rings(rings), label, note))


def _coords(rings):
    """MultiPolygon coordinates (closed exterior rings), rounded as written."""
    return [[r.tolist()] for r in _round_rings(rings)]


def catalog_zoom(cats, note=_quiet):
    """The zoom level a catalog.yaml states (top level, or under assets.sge), else None. cats: one catalog dict or
    a list of them."""
    if isinstance(cats, dict):
        cats = [cats]
    for cat in cats or []:
        sge = (cat.get("assets") or {}).get("sge") if isinstance(cat.get("assets"), dict) else None
        for where in (cat, sge if isinstance(sge, dict) else {}):
            for k in ZOOM_KEYS:
                v = where.get(k)
                if isinstance(v, (int, float, str)) and not isinstance(v, bool):
                    try:
                        return int(v)
                    except ValueError:
                        note("catalog %s %r is not a zoom level; using %d", k, v, DEFAULT_ZOOM)
    return None


def roi_zoom(cats=None, zoom=None):
    """zoomLevel to write: `zoom` when given, else the Catalog's (catalog_zoom), else DEFAULT_ZOOM."""
    if zoom is not None:
        return int(zoom)
    z = catalog_zoom(cats) if cats is not None else None
    return DEFAULT_ZOOM if z is None else z


def roi_doc(geom, name, color=DEFAULT_COLOR, catalog_id="", zoom=DEFAULT_ZOOM, note=_quiet, **props):
    """CartoScope single-ROI wrapper dict (MultiPolygon, exterior rings only). Extra keyword arguments go into the
    Feature's properties. CartoScope refuses an upload whose catalogId differs from the loaded Dataset."""
    rings = tool_rings(geom, name, note)
    return {
        "catalogId": catalog_id or "",
        "expectedLoadingOption": "all",
        "zoomLevel": int(zoom),
        "title": name,
        "color": color,
        "geometry": {
            "type": "Feature",
            "properties": dict(props),
            "geometry": {"type": "MultiPolygon", "coordinates": _coords(rings)},
        },
    }


def write_roi(path, geom, name, color=DEFAULT_COLOR, catalog_id="", zoom=DEFAULT_ZOOM, note=_quiet, **props):
    """Write the CartoScope wrapper format (loads in CartoScope, punkst and pmpoint). Returns the path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(roi_doc(geom, name, color, catalog_id, zoom, note, **props), indent=2) + "\n")
    return path


def write_roi_collection(path, rois, note=_quiet):
    """Write several ROIs (objects with name, props and geom; color from props, else DEFAULT_COLOR) as a
    FeatureCollection (properties: the plain props, title, name, color). For punkst this file means the UNION of
    all ROIs; use one file per ROI to extract each."""
    feats = []
    for r in rois:
        rings = tool_rings(r.geom, r.name, note)
        props = {k: v for k, v in r.props.items() if not isinstance(v, (dict, list))}
        props.update(title=r.name, name=r.name, color=r.props.get("color", DEFAULT_COLOR))
        feats.append({"type": "Feature", "properties": props,
                      "geometry": {"type": "MultiPolygon", "coordinates": _coords(rings)}})
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"type": "FeatureCollection", "features": feats}, indent=2) + "\n")
    return path


def write_detect_outputs(prefix, table, rois, color=DEFAULT_COLOR, catalog_id="", zoom=DEFAULT_ZOOM, note=_quiet):
    """<prefix>.rois.tsv, <prefix>.rois.geojson and <prefix>.<roi_id>.geojson per ROI. Returns the paths."""
    from cartoagent_lite.tables import write_tsv
    for r in rois:
        r.props["color"] = color
        r.geom = tool_rings(r.geom, r.name, note)     # nudge once
    outs = [write_tsv(table, f"{prefix}.rois.tsv")]
    outs.append(write_roi_collection(f"{prefix}.rois.geojson", rois))
    for r, rec in zip(rois, table.to_dict("records")):
        genes = rec.get("genes")
        target = ({"genes": genes, "target": "genes"} if isinstance(genes, str) and genes
                  else {"factors": rec["factors"]})
        outs.append(write_roi(f"{prefix}.{r.name}.geojson", r.geom, r.name, color, catalog_id=catalog_id, zoom=zoom,
                              kind=rec["kind"], score=round(rec["score"], 4), radius=round(rec["radius"], 2),
                              **target))
    return [str(o) for o in outs]


# ---------------------------------------------------------------- the review figure

def auto_scale(bounds, max_px=4000, min_scale=0.5):
    """µm per pixel so that the longer side has at most max_px pixels."""
    span = max(bounds[2] - bounds[0], bounds[3] - bounds[1])
    return max(min_scale, round(span / max_px, 2))


def factor_legend(factors, names, colours):
    """[(text, hex)] of the target factors: 'K: name' and the factor's colour (names, colours: {K: ...})."""
    return [(f"{k}: {names[k]}" if k in names else str(k), colours.get(k, "#ffffff")) for k in factors]


def hex_to_rgb(h):
    """'#ff6565' or 'ff6565' (or '#f66') -> (255, 101, 101)."""
    s = str(h).strip().lstrip("#")
    if len(s) == 3:
        s = "".join(c * 2 for c in s)
    if len(s) != 6:
        raise RegionsError(f"not a hex color: {h!r}")
    try:
        return tuple(int(s[i:i + 2], 16) for i in (0, 2, 4))
    except ValueError:
        raise RegionsError(f"not a hex color: {h!r}") from None


def write_punkst_color_table(colours, path, note=_quiet):
    """Write a colour table for punkst `--in-color` from {K: '#rrggbb'}: rows for K = 0..max(K) in order (punkst
    assigns lines to factors 0, 1, ... in file order); gaps are grey."""
    by_k = {int(k): v for k, v in colours.items() if int(k) >= 0}
    n = (max(by_k) + 1) if by_k else 0
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    gaps = 0
    with open(path, "w") as fh:
        fh.write("R\tG\tB\tColor_hex\tName\n")
        for k in range(n):
            if k not in by_k:
                gaps += 1
            r, g, b = hex_to_rgb(by_k.get(k, MISSING_HEX))
            fh.write(f"{r}\t{g}\t{b}\t#{r:02x}{g:02x}{b:02x}\t{k}\n")
    if gaps:
        note("%s: %d label(s) without a color written as grey", path, gaps)
    return path


def result_set(columns, decode_id):
    """Index of `<decode_id>_K1` among the *_K1 columns of a genes_all export header (punkst --result-set)."""
    ks = [h[:-3] for h in columns if h.endswith("_K1")]
    if decode_id not in ks:
        raise RegionsError(f"the molecule table has no {decode_id}_K1 column (it has {ks})")
    return ks.index(decode_id)


def draw_pixel_args(prefix, rs, bounds, scale, out_png, colors=None, channels=None):
    """Arguments of `punkst draw-pixel-factors` (no program name) over bounds: one result set `rs` of a genes_all
    export (None: a decode's own binary .bin). colors: an --in-color table; channels: ([K], [hex])."""
    src = (["--binary"] if rs is None else ["--result-set", rs, "--suppress-kp-warnings"])
    args = ["draw-pixel-factors", "--in", prefix, "--filter", *src, "--scale", scale,
            "--xmin", bounds[0], "--ymin", bounds[1], "--xmax", bounds[2], "--ymax", bounds[3], "--out", out_png]
    if channels is not None:
        args += ["--channel-list", *channels[0], "--color-list", *channels[1]]
    else:
        args += ["--in-color", colors]
    return [str(a) for a in args]


def read_png(path):
    """RGB array (row 0 = the image's first row) of a PNG."""
    from PIL import Image   # matplotlib depends on Pillow
    return np.asarray(Image.open(path).convert("RGB"))


def compose_highlight(full, hi, dim=DIM, others=None):
    """The review picture: the target factors (hi) at full brightness over the other labelled pixels, drawn in
    `others` (a hex colour) or, when None, the full map (full) dimmed by `dim`."""
    h, w = min(full.shape[0], hi.shape[0]), min(full.shape[1], hi.shape[1])
    if others:
        img = np.zeros_like(full[:h, :w])
        img[full[:h, :w].sum(axis=2) > 0] = np.array(hex_to_rgb(others), dtype=np.uint8)
    else:
        img = (full[:h, :w] * dim).astype(np.uint8)
    on = hi[:h, :w].sum(axis=2) > 0
    img[on] = hi[:h, :w][on]
    return img


def _figure(w, h):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    long_in = 12.0
    fw, fh = (long_in, max(3.0, long_in * h / w)) if w >= h else (max(3.0, long_in * w / h), long_in)
    fig, ax = plt.subplots(figsize=(fw, fh), dpi=200)
    ax.set_facecolor("black")
    return fig, ax, fw


def _finish(fig, ax, rois, out_png, title, legend, label, fw, span, styles=None):
    import matplotlib.patheffects as pe
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    styles = styles or {}
    for r in sorted(rois, key=lambda r: styles.get(r.name, {}).get("highlight", False)):   # highlighted on top
        st = styles.get(r.name, {})
        for ring in rings_of(r.geom):
            ax.plot(ring[:, 0], ring[:, 1], color=st.get("color", r.color), lw=st.get("lw", 0.8),
                    alpha=st.get("alpha", 1.0))
    if title:
        ax.set_title("\n".join(textwrap.wrap(title, max(30, int(fw * 14)))), fontsize=6)
    if legend:
        ax.legend(handles=[Patch(color=c, label=t) for t, c in legend], fontsize=5, loc="best", framealpha=0.6)
    fig.tight_layout()
    if label:   # after layout, so label extents are final
        place_labels(fig, ax, rois, 0.004 * span, [pe.withStroke(linewidth=1.5, foreground="black")])
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, facecolor="white", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    return out_png


def render_overview(img, bounds, scale, rois, out_png, title="", legend=None, label=True, styles=None):
    """matplotlib figure: the map (img, row 0 = ymin, drawn at the top: y down) + ROI outlines and names. rois:
    objects with name, color and geom (rings_of). styles: {name: {color, lw, alpha, highlight}}. Returns out_png."""
    w, h = bounds[2] - bounds[0], bounds[3] - bounds[1]
    fig, ax, fw = _figure(w, h)
    if img is not None:
        ax.imshow(img, origin="lower", interpolation="nearest",
                  extent=(bounds[0], bounds[0] + img.shape[1] * scale, bounds[1], bounds[1] + img.shape[0] * scale))
    ax.set_xlim(bounds[0], bounds[2])
    ax.set_ylim(bounds[3], bounds[1])   # y down (row 0 = ymin at the top)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=5)
    ax.set_xlabel("x (µm)", fontsize=6)
    ax.set_ylabel("y (µm)", fontsize=6)
    return _finish(fig, ax, rois, out_png, title, legend, label, fw, max(w, h), styles)


def _box_hits(box, rings):
    """True when the rectangle (x0, y0, x1, y1) and the filled rings intersect (touching counts)."""
    x0, y0, x1, y1 = box
    corners = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
    edges_b = np.stack([corners, np.roll(corners, -1, axis=0)], axis=1)
    for r in rings:
        if ((r[:, 0] >= x0) & (r[:, 0] <= x1) & (r[:, 1] >= y0) & (r[:, 1] <= y1)).any():
            return True
        if inside_rings([r], corners[:, 0], corners[:, 1]).any():
            return True
        p1, p2 = r[:-1], r[1:]
        for q1, q2 in edges_b:
            d1 = np.sign((q2[0] - q1[0]) * (p1[:, 1] - q1[1]) - (q2[1] - q1[1]) * (p1[:, 0] - q1[0]))
            d2 = np.sign((q2[0] - q1[0]) * (p2[:, 1] - q1[1]) - (q2[1] - q1[1]) * (p2[:, 0] - q1[0]))
            d3 = np.sign((p2[:, 0] - p1[:, 0]) * (q1[1] - p1[:, 1]) - (p2[:, 1] - p1[:, 1]) * (q1[0] - p1[:, 0]))
            d4 = np.sign((p2[:, 0] - p1[:, 0]) * (q2[1] - p1[:, 1]) - (p2[:, 1] - p1[:, 1]) * (q2[0] - p1[:, 0]))
            if ((d1 * d2 <= 0) & (d3 * d4 <= 0)).any():
                return True
    return False


def place_labels(fig, ax, rois, gap, stroke):
    """ROI names next to their outlines: above, else below/right/left (tall frames, e.g. a long tissue strip:
    left, else right/above/below, so the name does not sit on the next structure along the strip). Picks the
    first spot that overlaps neither a label already placed nor another ROI outline and stays on the map, else
    the first spot clear of labels (greedy; large ROIs first, so small neighbours move)."""
    renderer = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    placed = []
    frame = ax.get_window_extent(renderer)
    rr = {id(r): rings_of(r.geom) for r in rois}
    for r in sorted(rois, key=lambda r: -rings_area(rr[id(r)])):
        minx, miny, maxx, maxy = rings_bounds(rr[id(r)])
        cx, cy = (minx + maxx) / 2, (miny + maxy) / 2
        top, bottom = (miny - gap, maxy + gap) if ax.yaxis_inverted() else (maxy + gap, miny - gap)
        spots = [(cx, top, "center", "bottom"), (cx, bottom, "center", "top"),
                 (maxx + gap, cy, "left", "center"), (minx - gap, cy, "right", "center")]
        x_lo, x_hi = sorted(ax.get_xlim())
        y_lo, y_hi = sorted(ax.get_ylim())
        if (y_hi - y_lo) > 1.5 * (x_hi - x_lo):
            spots = [spots[3], spots[2], spots[0], spots[1]]
        others = [rr[id(o)] for o in rois if o is not r]
        best, fallback = None, None
        for x, y, ha, va in spots:
            t = ax.text(x, y, r.name, color="white", fontsize=5, ha=ha, va=va, path_effects=stroke)
            bb = t.get_window_extent(renderer)
            t.remove()
            if any(bb.expanded(1.05, 1.1).overlaps(p) for p in placed):
                continue
            if bb.x0 < frame.x0 or bb.x1 > frame.x1 or bb.y0 < frame.y0 or bb.y1 > frame.y1:
                continue                     # would leave the map
            (x0, y0), (x1, y1) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
            fallback = fallback or (x, y, ha, va)
            box = (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))
            if not any(_box_hits(box, g) for g in others):
                best = (x, y, ha, va)
                break
        x, y, ha, va = best or fallback or spots[0]
        t = ax.text(x, y, r.name, color="white", fontsize=5, ha=ha, va=va, path_effects=stroke)
        placed.append(t.get_window_extent(renderer))


# ---------------------------------------------------------------- the Bookmark settings

def _yaml_text(s):
    return json.dumps(str(s), ensure_ascii=False)


def bookmark_settings(dataset, model, rois_file, title, description, catalog=None, color=DEFAULT_COLOR):
    """The text of a Bookmark settings file (skill cartoscope-bookmark): the Catalog's default background, the
    factor layer of `model` in raster mode when the Catalog gives one, the ROI file (a path relative to where the
    settings file is written), and a view that fits the ROIs. catalog: the loaded Catalog (bookmark_file.Catalog,
    or its data dict) to read the background and the modes from."""
    data = getattr(catalog, "data", catalog) or {}
    assets = data.get("assets") or {}
    basemap = assets.get("basemap") if isinstance(assets.get("basemap"), dict) else {}
    lines = ["# Bookmark settings written by regions.py detect --bookmark: the detected regions over the factor map.",
             "# Write the Bookmark file with bookmark_file.py write, then check it with bookmark_file.py check.",
             f"title: {_yaml_text(title)}",
             f"description: {_yaml_text(description)}",
             f"dataset: {dataset}", "", "layers:"]
    bg = None
    if "sge" in basemap:
        bg = "sge"
    elif basemap:
        bg = next(iter(basemap))
    if bg is not None:
        lines += ["  - kind: background", f"    id: {bg}"]
        entry = basemap.get(bg)
        if isinstance(entry, dict) and entry.get("default") and entry.get("dark") and entry.get("light"):
            lines.append(f"    variant: {entry['default']}")
        lines.append("    opacity: 0.8")
    lines += ["  - kind: factor", f"    id: {model}"]
    f = next((x for x in assets.get("factors") or [] if isinstance(x, dict) and str(x.get("id")) == str(model)), {})
    if isinstance(f.get("pmtiles"), dict) and f["pmtiles"].get("raster"):
        lines.append("    mode: raster")
    lines += ["    opacity: 0.8", "", "rois:", f"  - file: {rois_file}", f"    color: \"{color}\"", "",
              "view:", "  fit: rois", ""]
    return "\n".join(lines)


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(prog="regions.py", description="Find regions where chosen factors dominate and "
                                "write them as CartoScope ROI files, with a review figure, a table and the settings "
                                "of a Bookmark file.")
    sub = p.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("detect", help="find regions in one model of a deployed Dataset")
    src = d.add_argument_group("Dataset")
    src.add_argument("--dataset", required=True, metavar="ADDRESS",
                     help="the Catalog address: s3://bucket/path[/catalog.yaml] or its https://bucket.s3.amazonaws.com "
                          "form; read anonymously over https. A CartoStore Dataset id or a CartoScope dataset link "
                          "is looked up in the CartoStore index first")
    src.add_argument("--catalog-dir", metavar="DIR",
                     help="read the Dataset's small files from a local copy of its folder instead of the network")
    src.add_argument("--model", required=True, metavar="ID", help="the model (layer) id as the Catalog writes it")
    tg = d.add_argument_group("target (no default: give --factors or --marker-genes)")
    tg.add_argument("--factors", metavar="K,K", help="the factors that make up the regions")
    tg.add_argument("--marker-genes", metavar="G,G", help="marker genes that pick the factors (each gene votes for "
                    "the factor holding most of its model weight)")
    tg.add_argument("--pick-min-share", type=float, metavar="S",
                    help=f"share of the markers' weight a voted factor needs (starting value {PICK_MIN_SHARE})")
    tg.add_argument("--factors-list", action="store_true",
                    help="print the model's factors with their names and top genes, and stop")
    v = d.add_argument_group("values (starting values of the shape when not given; every value used is printed)")
    v.add_argument("--shape", choices=tuple(SHAPE_DEFAULTS), default="blob",
                   help="blob (irregular: infiltrates, nests; default) or circle (compact, round structures)")
    for opt, key, what in (("--sigma", "sigma", "smoothing in µm"), ("--min-frac", "min_frac",
                           "target share of the smoothed molecules"), ("--min-mass", "min_mass",
                           "target mass inside a region"), ("--min-radius", "min_radius", "µm"),
                           ("--max-radius", "max_radius", "µm"), ("--pad", "pad", "µm added around each region")):
        starts = ", ".join(f"{s} {SHAPE_DEFAULTS[s][key]}" for s in SHAPE_DEFAULTS)
        v.add_argument(opt, type=float, metavar="X", help=f"{what} (starting values: {starts})")
    v.add_argument("--grid", type=float, metavar="UM", help=f"grid step in µm (starting value {GRID_UM:g})")
    v.add_argument("--min-density", type=float, metavar="D",
                   help=f"smoothed molecules per µm² (starting value {MIN_DENSITY})")
    v.add_argument("--box", metavar="XMIN,YMIN,XMAX,YMAX",
                   help="look only in this part of the Sample (µm); regions whose centre lies outside are dropped")
    o = d.add_argument_group("output")
    o.add_argument("--name", default="roi", help="first part of the file names and of the region ids (default roi)")
    o.add_argument("--out-dir", default="results/regions", metavar="DIR",
                   help="the results folder (default results/regions)")
    o.add_argument("--work", default="work", metavar="DIR",
                   help="the working folder for punkst, the molecule table and the count grid (default work)")
    o.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an "
                   "earlier download into --work, PATH, else the punkst release build for this machine is downloaded)")
    o.add_argument("--color", default=DEFAULT_COLOR, help=f"outline colour of the ROIs (default {DEFAULT_COLOR})")
    o.add_argument("--keep-molecules", action="store_true",
                   help="keep the whole-Sample molecule table in --work (large); it is reused by the next run")
    o.add_argument("--bookmark", action="store_true",
                   help="also write <name>.bookmark.yaml: Bookmark settings with these ROIs over the factor map")
    return p


def _reading(fetch):
    def wrapped(url, start=None, length=None):
        print(f"read {url}", flush=True)
        return fetch(url, start, length)
    return wrapped


def _open_catalog(args):
    from cartoagent_lite import bookmark_file as bf
    addr = bf.parse_address(args.dataset)
    fetch = bf.folder_fetcher(args.catalog_dir, addr.https_folder) if args.catalog_dir else bf.http_fetcher()
    return bf.load_catalog(addr, _reading(fetch))


def names_colours(catalog, model):
    """({K: name}, names table key or None, {K: '#rrggbb'}) of a model, from the Catalog's small tables."""
    from cartoagent_lite import dotplot as dp
    entry = catalog.factor(model)
    nkey = next((k for k in dp.NAME_KEYS if entry.get(k)), None)
    names = dp._alias_names(catalog.table(entry[nkey])) if nkey else {}
    colours = dp._rgb_colours(catalog.table(entry["rgb"])) if entry.get("rgb") else {}
    return names, nkey, colours


def metainfo_size(text):
    """(xmin, ymin, xmax, ymax) of the top-level `size:` block of a metainfo.yaml text, or None. Only that block is
    read (the rest of the file may use YAML this package's reader does not take)."""
    lines = text.splitlines()
    for n, line in enumerate(lines):
        if line.rstrip() == "size:":
            got = {}
            for sub in lines[n + 1:]:
                if sub and not sub[0].isspace():
                    break
                m = re.match(r"^\s+(xmin|ymin|xmax|ymax)\s*:\s*['\"]?([-+0-9.eE]+)['\"]?\s*$", sub)
                if m:
                    got[m.group(1)] = float(m.group(2))
            if len(got) == 4:
                return tuple(got[k] for k in ("xmin", "ymin", "xmax", "ymax"))
            return None
    return None


def catalog_bounds(catalog):
    """(xmin, ymin, xmax, ymax) µm of the Sample: metainfo.yaml `size` beside the Catalog, else the extent in the
    header of genes_all.pmtiles; None when neither can be read."""
    from cartoagent_lite import bookmark_file as bf
    try:
        b = metainfo_size(catalog.read("metainfo.yaml").decode("utf-8-sig", "replace"))
        if b is not None:
            return b
    except bf.FetchError:
        pass
    try:
        _, b, _ = catalog.pixel_fields()
        return tuple(b) if b else None
    except bf.FetchError:
        return None


def top_genes(catalog, model, n=6):
    """{K: [genes]} of a model: the info table's TopGene_pval column, else the marker table by p-value."""
    entry = catalog.factor(model)
    out = {}
    if entry.get("info"):
        for r in catalog.table(entry["info"]):
            k, g = str(r.get("Factor", "")).strip(), r.get("TopGene_pval") or ""
            if re.fullmatch(r"\d+", k):
                out[int(k)] = [x.strip() for x in g.split(",") if x.strip()][:n]
    if not out and entry.get("de"):
        from cartoagent_lite import dotplot as dp
        de = dp.published_de(catalog.table(entry["de"]))
        for k, t in de.sort_values(["K", "log10p"], ascending=[True, False]).groupby("K"):
            out[int(k)] = list(t["gene"])[:n]
    return out


def _factors_list(catalog, model):
    names, nkey, _ = names_colours(catalog, model)
    genes = top_genes(catalog, model)
    ks = sorted(set(names) | set(genes))
    draft = " (draft names: the Catalog's alias_ai table, written by an AI and not reviewed)" if nkey == "alias_ai" else ""
    print(f"factors of {model}{draft}:")
    print("K\tname\ttop genes")
    for k in ks:
        print(f"{k}\t{names.get(k, '')}\t{', '.join(genes.get(k, []))}")
    return 0


def parse_factors(s, n=None):
    """'3,5' -> [3, 5], checked against 0..n-1."""
    toks = [t.strip() for t in str(s or "").split(",") if t.strip()]
    try:
        ks = [int(t) for t in toks]
    except ValueError:
        raise RegionsError(f"--factors must be comma-separated label numbers, got '{s}'") from None
    bad = [k for k in ks if k < 0 or (n is not None and k >= n)]
    if bad:
        raise RegionsError(f"factor(s) {bad} are not labels of this model (0..{(n or 0) - 1})")
    return sorted(set(ks))


def _model_matrix(catalog, model):
    from cartoagent_lite import dotplot as dp
    entry = catalog.factor(model)
    if not entry.get("model"):
        raise RegionsError(f"Model {model} publishes no model table, so --marker-genes cannot pick factors; give "
                           "--factors.")
    return dp.counts_frame(pd.DataFrame(catalog.table(entry["model"])), catalog.link(entry["model"]))


def _values_text(par, box):
    keys = ("shape", "grid", "sigma", "min_frac", "min_density", "min_radius", "max_radius", "min_mass", "pad")
    out = [f"{k.replace('_', '-')} {par[k]}" for k in keys]
    if box:
        out.append(f"box {','.join(f'{v:g}' for v in box)}")
    return ", ".join(out)


def molecules_source(catalog):
    """The https link of the Catalog's genes_all.pmtiles (assets.sge.all); RegionsError when it names none."""
    sge_all = (catalog.assets.get("sge") or {}).get("all")
    if not sge_all:
        raise RegionsError("The Catalog names no genes_all.pmtiles (assets.sge.all), so the molecules cannot be read.")
    return catalog.link(sge_all)


def molecules_prefix(work, catalog_id, box=None):
    """<work>/molecules/<catalog id>/<all | box_x0_y0_x1_y1>/genes_all: where the molecule table of a box (or of
    the whole Sample) is kept in the working folder. Every script that reads molecules uses this one place, so a
    box read once is not read again."""
    tag = "all" if box is None else "box_" + "_".join(f"{v:g}" for v in box)
    return Path(work) / "molecules" / str(catalog_id) / tag / "genes_all"


def read_molecules(binary, catalog, work, box=None, say=print):
    """The molecule table of a box (xmin, ymin, xmax, ymax in µm; None: the whole Sample) of a deployed Dataset:
    `punkst export-pmtiles` over the Catalog's genes_all.pmtiles into the working folder (molecules_prefix), or the
    table an earlier run left there. Returns the prefix (<prefix>.tsv, <prefix>.index). `say` gets one line that
    says what is read."""
    from cartoagent_lite import punkst_run as pr
    src = molecules_source(catalog)
    exp = molecules_prefix(work, catalog.address.catalog_id, box)
    if Path(f"{exp}.tsv").exists() and Path(f"{exp}.index").exists() and Path(f"{exp}.done").exists():
        say(f"molecules: {exp}.tsv (read earlier)")
    else:
        what = "the whole Sample (every molecule: the whole file is streamed)" if box is None else \
            f"the box {', '.join(f'{v:g}' for v in box)} µm"
        say(f"reading the molecules of {what} with punkst from {src}")
        sys.stdout.flush()
        Path(f"{exp}.done").unlink(missing_ok=True)
        pr.export_pmtiles(binary, src, exp, box=box)
        Path(f"{exp}.done").write_text("complete\n")
    return exp


def _run_detect(args):
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import region_counts as rc
    t0 = time.time()
    catalog = _open_catalog(args)
    entry = catalog.factor(args.model)
    if args.factors_list:
        return _factors_list(catalog, args.model)
    if not args.factors and not args.marker_genes:
        raise RegionsError("Give the factors that make up the regions with --factors K,K (or --marker-genes G,G); "
                           "--factors-list prints the model's factors with their names and top genes.")
    if args.pick_min_share is not None and not args.marker_genes:
        raise RegionsError("--pick-min-share goes with --marker-genes")
    names, nkey, colours = names_colours(catalog, args.model)
    n_labels = (max(colours) + 1) if colours else None
    out_dir, work = Path(args.out_dir), Path(args.work)
    prefix = out_dir / args.name
    outputs, notes_lines = [], []
    factors = parse_factors(args.factors, n_labels) if args.factors else []
    pick_tab = None
    if args.marker_genes:
        genes = [g.strip() for g in args.marker_genes.split(",") if g.strip()]
        share = PICK_MIN_SHARE if args.pick_min_share is None else args.pick_min_share
        picked, pick_tab = pick_factors(_model_matrix(catalog, args.model), genes, share, note=_note)
        pick_tab.insert(1, "name", [names.get(int(k), str(k)) for k in pick_tab["K"]])
        from cartoagent_lite.tables import write_tsv
        outputs.append(str(write_tsv(pick_tab.head(10), f"{prefix}.factors.tsv")))
        print("factors picked by the marker genes " + ", ".join(genes) + f" (share >= {share}): "
              + ", ".join(f"{k} {names.get(k, '')}".strip() for k in picked))
        factors = sorted(set(factors) | set(picked))
    draft = nkey == "alias_ai"
    print(f"factors: {', '.join(f'{k} {names.get(k, str(k))}' for k in factors)}"
          + (" (draft names: the Catalog's alias_ai table, not reviewed)" if draft else ""))
    full = catalog_bounds(catalog)
    box = parse_bbox(args.box)
    if full is None:
        if box:
            raise RegionsError("The extent of this Sample could not be read, so --box cannot be checked against it.")
    bounds = sample_bounds(full, box) if full else None
    lb = load_bounds(full, box, args.shape, args.max_radius, args.pad) if box else None
    molecules_source(catalog)       # no genes_all.pmtiles: stop before punkst is looked for
    decode_id = str(entry.get("decode_id") or args.model)
    binary = pr.require(pr.ensure(work, args.punkst, note=lambda m: print(m, flush=True)),
                        ("export-pmtiles", "draw-pixel-factors"))
    print(f"punkst: {binary}")
    exp = read_molecules(binary, catalog, work, lb)
    cols = ["x", "y", "count"] + [f"{decode_id}_{c}{i}" for c in "KP" for i in (1, 2, 3)]
    from cartoagent_lite.tables import read_header
    hdr = [rc.RENAME.get(h, h) for h in read_header(f"{exp}.tsv")]
    cols = [c for c in cols if c in hdr or c in ("x", "y", "count", f"{decode_id}_K1")]
    df = rc.read_export(f"{exp}.tsv", cols)
    rc.check_export_labels(rc.label_shares(df, [decode_id]), f"{exp}.tsv", note=_note)
    if bounds is None:
        bounds = (float(df["x"].min()), float(df["y"].min()), float(df["x"].max()), float(df["y"].max()))
    print(f"{len(df):,} molecules read ({time.time() - t0:.0f} s)", flush=True)
    grid = GRID_UM if args.grid is None else args.grid
    min_density = MIN_DENSITY if args.min_density is None else args.min_density
    table, rois, maps, g, par = detect(
        df, decode_id, factors, shape=args.shape, grid=grid, sigma=args.sigma, min_frac=args.min_frac,
        min_density=min_density, min_mass=args.min_mass, min_radius=args.min_radius, max_radius=args.max_radius,
        pad=args.pad, bounds=lb or bounds, centre_box=bounds if box else None, prefix=args.name,
        note=lambda fmt, *a: print(fmt % a if a else fmt, flush=True))
    given = {"sigma": args.sigma, "min_frac": args.min_frac, "min_mass": args.min_mass,
             "min_radius": args.min_radius, "max_radius": args.max_radius, "pad": args.pad,
             "grid": args.grid, "min_density": args.min_density}
    starting = [k.replace("_", "-") for k, v in given.items() if v is None]
    print(f"values: {_values_text(par, box)}")
    print(f"starting values of the {args.shape} shape (not given): {', '.join(starting) or 'none'}")
    work.mkdir(parents=True, exist_ok=True)
    gfile = work / f"{args.name}.grid.npz"
    np.savez_compressed(gfile, tot=maps["tot"].astype(np.float32), tgt=maps["tgt"].astype(np.float32),
                        x0=g.x0, y0=g.y0, step=g.step)
    zoom = roi_zoom(catalog.data)
    outputs = write_detect_outputs(prefix, table, rois, args.color, catalog.address.catalog_id, zoom,
                                   note=lambda fmt, *a: print(fmt % a if a else fmt, flush=True)) + outputs
    # one-region files of an earlier run of this name (more regions then): region ids are renumbered, so they go
    written = {Path(o).name for o in outputs}
    stale = [p for p in sorted(out_dir.glob("*.geojson")) if p.name not in written
             and re.fullmatch(re.escape(f"{args.name}.{args.name}_") + r"\d+\.geojson", p.name)]
    for p in stale:
        p.unlink()
    if stale:
        print(f"removed {len(stale)} one-region file(s) of an earlier run in {out_dir}: "
              + ", ".join(p.name for p in stale))
    # the review figure: the target factors in their colours over the dimmed factor map, punkst on the same export
    scale = auto_scale(bounds)
    rs = result_set(hdr, decode_id)
    with_dir = work / "figure"
    with_dir.mkdir(parents=True, exist_ok=True)
    cmap = write_punkst_color_table(colours, with_dir / "cmap.tsv", note=_note)
    pr.run(binary, draw_pixel_args(exp, rs, bounds, scale, with_dir / "full.png", colors=cmap))
    ch = ([str(k) for k in factors], [colours.get(k, "#ffffff") for k in factors])
    pr.run(binary, draw_pixel_args(exp, rs, bounds, scale, with_dir / "hi.png", channels=ch))
    img = compose_highlight(read_png(with_dir / "full.png"), read_png(with_dir / "hi.png"))
    what = f"factors {','.join(map(str, factors))}"
    title = (f"{catalog.address.catalog_id} {args.model}: {len(rois)} {args.shape} ROI(s), {what}, "
             f"min_frac {par['min_frac']}, sigma {par['sigma']} µm")
    legend = factor_legend(factors, names, colours)
    outputs.append(str(render_overview(img, bounds, scale, rois, f"{prefix}.overview.png", title, legend=legend)))
    if not args.keep_molecules:
        for ext in (".tsv", ".index", ".done"):
            Path(f"{exp}{ext}").unlink(missing_ok=True)
    for r in table.itertuples(index=False):
        print(f"{r.roi_id}  {r.kind:<6} c=({r.cx:.1f}, {r.cy:.1f}) r={r.radius:.1f} µm  score {r.score:.3f}  "
              f"target mass {r.target_mass:,.0f}  molecules {r.n_molecules:,}")
    fnames = ", ".join(f"{k} {names.get(k, str(k))}" for k in factors)
    words = _detect_words(args, catalog, par, factors, fnames, draft, table, box, lb, len(df), pick_tab)
    txt = Path(f"{prefix}.detect.txt")
    txt.write_text(words, encoding="utf-8")
    outputs.append(str(txt))
    if args.bookmark:
        desc = (f"{len(rois)} regions where factors {fnames}{' (draft names)' if draft else ''} hold at least "
                f"{par['min_frac']:.0%} of the smoothed molecules ({args.shape}, target mass >= {par['min_mass']:g}); "
                "detected, not drawn by hand.")
        text = bookmark_settings(args.dataset, args.model, f"{args.name}.rois.geojson",
                                 f"{catalog.address.catalog_id}: {args.name} regions ({args.model})", desc, catalog,
                                 args.color)
        bm = Path(f"{prefix}.bookmark.yaml")
        bm.write_text(text, encoding="utf-8")
        outputs.append(str(bm))
    print(f"{len(table)} ROI(s) on {catalog.address.catalog_id} {args.model}, factors {fnames}")
    for o in outputs:
        print(o)
    print(f"done in {time.time() - t0:.0f} s")
    return 0


def _detect_words(args, catalog, par, factors, fnames, draft, table, box, lb, n_mol, pick_tab):
    d = par["dropped"]
    lines = [f"Regions of {catalog.address.address}, model {args.model}.",
             "",
             f"Target factors: {fnames}" + (" (draft names: the Catalog's alias_ai table, written by an AI and not "
                                             "reviewed)" if draft else "") + ".",
             ]
    if pick_tab is not None:
        lines.append(f"They were picked by the marker genes {args.marker_genes} (share >= "
                     f"{PICK_MIN_SHARE if args.pick_min_share is None else args.pick_min_share}; table "
                     f"{args.name}.factors.tsv)" + (f" together with --factors {args.factors}" if args.factors else "")
                     + ".")
    lines += [
        f"Molecules read: {n_mol:,} ({'the whole Sample' if lb is None else 'the box ' + ', '.join(f'{v:g}' for v in lb) + ' um, the asked box plus a margin'}).",
        "",
        "Values used (a value not given on the command line is the starting value of the shape, not a value tuned "
        "on this Dataset):",
        f"  {_values_text(par, box)}.",
        "",
        "Steps: each molecule's target mass is the sum of the posterior of its top-3 labels that are target factors; "
        f"total and target mass were summed on a {par['grid']:g} um grid and smoothed (sigma {par['sigma']:g} um); "
        f"cells where the target share is at least {par['min_frac']:g} and the smoothed density at least "
        f"{par['min_density']:g} molecules per um2 make the mask; its 8-connected parts are the candidates "
        f"({'equal-area circles' if par['shape'] == 'circle' else 'outlines of the grid cells, closed by one cell, simplified by half a cell, holes filled'}).",
        f"Candidates: {par['n_components']} mask part(s) large enough, {par['n_candidates']} candidate(s); dropped: "
        f"{d['radius']} by radius (outside {par['min_radius']:g} to "
        f"{'no maximum' if par['max_radius'] is None else format(par['max_radius'], 'g')} um), {d['mass']} by target "
        f"mass (below {par['min_mass']:g})" + (f", {d['centre']} with the centre outside the box" if box else "")
        + f"; kept: {len(table)}.",
        "Score: the share of the molecules inside a region that belong to the target factors. Ids are numbered by "
        "descending score; they change when a value changes, so copy a chosen region under a name of its own.",
        "",
        "Regions (centre x, y um; equal-area radius um; score; molecules):",
    ]
    for r in table.itertuples(index=False):
        lines.append(f"  {r.roi_id}: {r.cx:.0f}, {r.cy:.0f}; {r.radius:.0f}; {r.score:.2f}; {r.n_molecules:,}")
    lines += ["", "The regions were detected from the factor map, not drawn by hand. Look at "
              f"{args.name}.overview.png before using them.", ""]
    return "\n".join(lines)


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as package   # run as a script, this file is also __main__
    from cartoagent_lite import cartostore
    args = _parser().parse_args(argv)
    try:
        if args.dataset:   # an id, a CartoScope dataset link or a name of data/catalogs.json -> its address
            args.dataset = cartostore.resolve_for_script(args.dataset)
        return _run_detect(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (RegionsError, package.RegionsError, pr.PunkstError, bf.BookmarkFileError, dp.DotplotError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
