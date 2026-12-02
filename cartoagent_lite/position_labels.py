#!/usr/bin/env python3
# Provenance: the point-in-square and point-in-polygon labels and the attach by position are moved from
#   seqscope/cartoagent cartoagent/molecules.py (square_half_side, assign_squares, assign_polygons,
#   attach_polygon_layer), MIT, at 4659b1c. Transform: adapt (numpy only: the nearest square centre is found on a
#   grid of buckets instead of scipy's cKDTree, and the point-in-polygon test is a crossing test instead of shapely's
#   STRtree; the polygons come from pmtiles_read instead of pmpoint). See PROVENANCE.tsv.
"""position_labels — the cluster of the square or cell that holds each molecule, found by position.

Some Datasets give a molecule no cell id: Visium HD records (one gene in one 2 µm bin, at the bin centre) and
other platforms without segmentation. A layer `<model>-cell` then reaches the molecules by position:

- a square-bin model (SpaceRanger's 8 or 16 µm squares): each position takes the cluster of the square that holds
  it (the nearest square centre, within half a side plus 0.01 µm; the squares are axis-aligned);
- a cell model: each position takes the cluster of the cell outline that holds it (a crossing test); a position
  inside two outlines takes the first one listed, and the count of such positions with two clusters is kept.

A position in no square or cell, or in one without a cluster, has no label (K = -1), never a class of its own.
Molecules on one position (all records of one bin) are looked up once.

    from cartoagent_lite import position_labels as PL
    polys = PL.boundary_polygons(catalog, "spaceranger-sq008", box)
    stats = PL.attach(df, "spaceranger-sq008-cell", polys)

numpy and pandas only; no outside program.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

SQUARE_TOL = 0.01     # µm slack of the point-in-square test (squares are centre +- half side, axis-aligned)
_KEY_OFFSET = 1 << 30


class PositionError(ValueError):
    """A stop with one sentence for the user."""


# ---------------------------------------------------------------- squares

def square_half_side(rings, n=1000):
    """Half the side (µm) of square outlines: the median over up to n rings ((k, 2) arrays or lists of [x, y])."""
    h = []
    for r in list(rings)[:n]:
        a = np.asarray(r, dtype=float).reshape(-1, 2)
        h.append(max(np.ptp(a[:, 0]), np.ptp(a[:, 1])) / 2)
    return float(np.median(h)) if h else float("nan")


def _bucket_key(gx, gy):
    return (gx.astype(np.int64) + _KEY_OFFSET) * (2 * _KEY_OFFSET) + (gy.astype(np.int64) + _KEY_OFFSET)


def assign_squares(px, py, cx, cy, ck, half, tol=SQUARE_TOL):
    """The square label of each point: the nearest centre in the largest of the x and y distances, if within
    half + tol (axis-aligned squares, centre +- half: an exact point-in-square test). Returns (K, square index),
    -1 where the point is in no square. The centres are put in buckets of one side; a point's square can only be
    in its own bucket or the eight around it."""
    px, py = np.asarray(px, dtype=float), np.asarray(py, dtype=float)
    cx, cy = np.asarray(cx, dtype=float), np.asarray(cy, dtype=float)
    k = np.full(len(px), -1, dtype=np.int64)
    idx = np.full(len(px), -1, dtype=np.int64)
    if len(px) == 0 or len(cx) == 0:
        return k, idx
    reach = float(half) + float(tol)
    if not np.isfinite(reach) or reach <= 0:
        raise PositionError("The squares of this model have no size, so molecules cannot be placed in them.")
    side = 2 * reach
    ckey = _bucket_key(np.floor(cx / side), np.floor(cy / side))
    order = np.argsort(ckey, kind="stable")
    skey = ckey[order]
    gx, gy = np.floor(px / side), np.floor(py / side)
    best = np.full(len(px), np.inf)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            q = _bucket_key(gx + dx, gy + dy)
            lo = np.searchsorted(skey, q, side="left")
            hi = np.searchsorted(skey, q, side="right")
            n = hi - lo
            for j in range(int(n.max()) if len(n) else 0):
                sel = np.nonzero(n > j)[0]
                i = order[lo[sel] + j]
                d = np.maximum(np.abs(px[sel] - cx[i]), np.abs(py[sel] - cy[i]))
                better = d < best[sel]
                best[sel[better]] = d[better]
                idx[sel[better]] = i[better]
    ok = best <= reach
    idx[~ok] = -1
    k[ok] = np.asarray(ck)[idx[ok]]
    return k, idx


# ---------------------------------------------------------------- cell outlines

def inside_ring(px, py, ring):
    """Which points lie inside one ring ((k, 2), closed or not): the even-odd crossing test."""
    r = np.asarray(ring, dtype=float).reshape(-1, 2)
    xs, ys = r[:, 0], r[:, 1]
    xj, yj = np.roll(xs, 1), np.roll(ys, 1)
    keep = ys != yj
    xs, ys, xj, yj = xs[keep], ys[keep], xj[keep], yj[keep]
    if not len(xs):
        return np.zeros(len(px), dtype=bool)
    p_y = np.asarray(py, dtype=float)[:, None]
    p_x = np.asarray(px, dtype=float)[:, None]
    cross = ((ys > p_y) != (yj > p_y)) & (p_x < (xj - xs) * (p_y - ys) / (yj - ys) + xs)
    return (cross.sum(axis=1) % 2).astype(bool)


def assign_polygons(px, py, rings, pk):
    """The polygon label of each point (inside_ring). rings: one outer ring per polygon; pk: the label of each
    polygon. A point inside several polygons takes the first one listed. Returns (K, polygon index, the number of
    points inside polygons of different labels)."""
    px, py = np.asarray(px, dtype=float), np.asarray(py, dtype=float)
    k = np.full(len(px), -1, dtype=np.int64)
    idx = np.full(len(px), -1, dtype=np.int64)
    if len(px) == 0 or len(rings) == 0:
        return k, idx, 0
    pk = np.asarray(pk)
    order = np.argsort(px, kind="stable")
    sx = px[order]
    conflict = np.zeros(len(px), dtype=bool)
    for g, ring in enumerate(rings):
        r = np.asarray(ring, dtype=float).reshape(-1, 2)
        if len(r) < 3:
            continue
        lo, hi = np.searchsorted(sx, r[:, 0].min(), "left"), np.searchsorted(sx, r[:, 0].max(), "right")
        if lo >= hi:
            continue
        cand = order[lo:hi]
        cand = cand[(py[cand] >= r[:, 1].min()) & (py[cand] <= r[:, 1].max())]
        if not len(cand):
            continue
        hit = cand[inside_ring(px[cand], py[cand], r)]
        new = hit[idx[hit] < 0]
        old = hit[idx[hit] >= 0]
        idx[new] = g
        k[new] = pk[g]
        conflict[old[k[old] != pk[g]]] = True
    return k, idx, int(conflict.sum())


# ---------------------------------------------------------------- the layer

def family(entry):
    """'square' for a square-bin model's Catalog entry, else 'cell'."""
    from cartoagent_lite import datasets as D
    return "square" if D.model_family(entry.get("id"), entry) == "square" else "cell"


def boundary_polygons(catalog, model, box):
    """The squares or cell outlines of a model whose bounding box meets `box` (µm), read with pmtiles_read from the
    Catalog's boundaries file (from the catalog's `local_dir`, a local copy of its folder, when the file is there): {"ids", "K" (the cluster, -1 where none), "rings" (outer rings), "x", "y" (the centre
    of each ring's bounding box), "family", "source"}. One entry per outer ring: a cell in pieces that do not touch
    gives one entry per piece, with the same id and cluster."""
    from cartoagent_lite import pmtiles_read as pt
    entry = catalog.factor(model)
    pm = entry.get("pmtiles") if isinstance(entry.get("pmtiles"), dict) else {}
    if not pm.get("boundaries"):
        raise PositionError(f"The Catalog names no file of outlines for model {model}, so its clusters cannot be "
                            "placed on the molecules here.")
    src = catalog.link(pm["boundaries"])
    local = getattr(catalog, "local_dir", None)
    path = Path(local) / str(pm["boundaries"]) if local else None
    try:
        rows = list(pt.cells(str(path) if path is not None and path.is_file() else src, box=box))
    except pt.TilesError as e:
        raise PositionError(str(e)) from None
    ids = [str(r["id"]) for r in rows for _ in r["parts"]]
    ks = np.array([_as_k(r["attrs"].get("topK")) for r in rows for _ in r["parts"]], dtype=np.int64)
    rings = [np.asarray(part, dtype=float) for r in rows for part in r["parts"]]
    cx = np.array([(r[:, 0].min() + r[:, 0].max()) / 2 for r in rings]) if rings else np.zeros(0)
    cy = np.array([(r[:, 1].min() + r[:, 1].max()) / 2 for r in rings]) if rings else np.zeros(0)
    return {"ids": ids, "K": ks, "rings": rings, "x": cx, "y": cy, "family": family(entry), "source": src}


def _as_k(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return -1
    return int(f) if np.isfinite(f) and f >= 0 and f == int(f) else -1


def label_positions(x, y, count, polys):
    """(K per molecule, polygon index per molecule, stats) for molecules at (x, y) with `count`: each distinct
    position (x, y at 0.01 µm) is looked up once. polys: boundary_polygons' dict (or the same keys; squares may give
    "half", half their side, in place of reading it from their rings). stats: how,
    n_molecules, n_positions, positions_inside, in_cell, labeled, labeled_count_frac, n_polygons,
    unlabeled_polygon_molecules, positions_in_conflicting_polygons."""
    import pandas as pd
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    key = np.round(x * 100).astype(np.int64) * 4_000_000_000 + np.round(y * 100).astype(np.int64)
    codes, _ = pd.factorize(key, sort=False)
    _, first = np.unique(codes, return_index=True)
    ux, uy = x[first], y[first]
    n_conflict = 0
    if polys["family"] == "square":
        half = polys.get("half") or square_half_side(polys["rings"])
        k, idx = assign_squares(ux, uy, polys["x"], polys["y"], polys["K"], half)
        how = f"point in square (nearest centre, half side {half:.3f} µm)"
    else:
        k, idx, n_conflict = assign_polygons(ux, uy, polys["rings"], polys["K"])
        how = "point in polygon (crossing test)"
    kk = k[codes].astype("int16") if len(codes) else np.zeros(0, dtype="int16")
    ii = idx[codes] if len(codes) else np.zeros(0, dtype=np.int64)
    cnt = np.asarray(count, dtype=float)
    inside = ii >= 0
    st = {"how": how, "n_molecules": int(len(x)), "n_positions": int(len(ux)),
          "positions_inside": int((idx >= 0).sum()), "in_cell": int(inside.sum()), "labeled": int((kk >= 0).sum()),
          "labeled_count_frac": round(float(cnt[kk >= 0].sum() / max(cnt.sum(), 1)), 6),
          "n_polygons": int(len(set(polys["ids"]))) if "ids" in polys else int(len(polys["rings"])),
          "unlabeled_polygon_molecules": int((inside & (kk < 0)).sum()),
          "positions_in_conflicting_polygons": int(n_conflict)}
    return kk, ii, st


def attach(df, lid, polys):
    """Add <lid>_K1 and <lid>_P1 (1 where labelled, else 0) to a molecule table (columns x, y, count) by position
    (label_positions). Returns (polygon index per molecule, stats with 'layer' and 'source')."""
    kk, ii, st = label_positions(df["x"].to_numpy(dtype=float), df["y"].to_numpy(dtype=float),
                                 df["count"].to_numpy(dtype=float), polys)
    df[f"{lid}_K1"] = kk
    df[f"{lid}_P1"] = (kk >= 0).astype("float32")
    return ii, {"layer": lid, "source": polys.get("source"), **st}
