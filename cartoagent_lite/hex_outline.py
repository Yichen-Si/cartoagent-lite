# Provenance: authored for cartoagent-lite 2026-10-17 (port of earlier prototype code by the same author (not distributed): region -> ROI outlines for
#   CartoScope bookmark export, timed on real layers before porting). numpy only; no geometry library.
"""Region outlines on a hexagon lattice, exactly, as GeoJSON MultiPolygons.

A region is a set of pointy-top hexagons on one lattice: rows pitch * sqrt(3) / 2 apart, alternate rows shifted pitch / 2.
Its outline is every hexagon edge whose neighbour across it is not in the region. Edges are chained into rings on integer
vertex keys, so rings close exactly; outer rings keep the hexagons' winding and holes the opposite, and each hole goes to
the smallest outer ring that contains it. Every hexagon centre of a region lies inside its outline under the even-odd
rule, and no other region's centre does.

`simplify` (Douglas-Peucker per ring, tolerance in pitches) shrinks the vertex count ~5-10x at 1 pitch, which is what keeps
a whole-layer bookmark near the size of bookmarks CartoScope already stores; edge hexagons can then fall either side.

Sections: with a section id per hexagon (an annotview build's `sec`), the lattice is fitted per section, so sections on
lattices offset from each other (separate builds, or copies placed apart) each get exact outlines.

Frame: coordinates stay in the input frame (an `annotview` build's raw hexagon coordinates). A CartoScope ROI needs the
dataset's CartoScope frame; that transform is not applied here.

  python -m cartoagent_lite.hex_outline --view DIR --name NAME [--layer tree] [--simplify 1.0]
      reads DIR/<NAME>.json (an annotview build) and writes DIR/rois_<NAME>_<layer>.geojson (exact), plus
      DIR/rois_<NAME>_<layer>_s<k>.geojson when --simplify k > 0
"""
import argparse
import base64
import json
import os
import sys
import time

import numpy as np

# vertex k of a pointy-top hexagon in integer units (x in pitch / 2, y in R / 2 with R = pitch / sqrt(3)); edge k runs k -> k+1
_VX = (0, 1, 1, 0, -1, -1)
_VY = (-2, -1, 1, 2, 1, -1)
_NB = ((1, -1), (2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1))   # the neighbour across edge k, in (column, row) lattice steps


def lattice(x, y, pitch):
    """Hexagon centres -> integer (column, row) on the brick lattice, plus the origin (x0, y0). Columns count pitch / 2,
    rows pitch * sqrt(3) / 2; a centre's column and row share parity. Refuses coordinates that are not on one lattice."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ux, uy = pitch / 2.0, pitch * np.sqrt(3) / 2.0
    y0 = float(np.median(y - np.round(y / uy) * uy)); r = np.round((y - y0) / uy).astype(np.int64)
    x0 = float(np.median(x - np.round(x / ux) * ux)); c = np.round((x - x0) / ux).astype(np.int64)
    if ((c + r) % 2 != 0).mean() > 0.5:
        c, x0 = c - 1, x0 + ux
    off = ((c + r) % 2 != 0).mean()
    err = max(np.abs(x - (x0 + c * ux)).max(), np.abs(y - (y0 + r * uy)).max()) if len(x) else 0.0
    if off > 0.01 or err > pitch / 4:
        raise ValueError(f"not one hexagon lattice at pitch {pitch}: {off:.3f} of centres off parity, max offset {err:.3g}")
    return c, r, x0, y0


def _rings(cells):
    nxt = {}
    for c, r in cells:
        for k, (dc, dr) in enumerate(_NB):
            if (c + dc, r + dr) not in cells:
                a = (c + _VX[k], 3 * r + _VY[k]); b = (c + _VX[(k + 1) % 6], 3 * r + _VY[(k + 1) % 6])
                nxt.setdefault(a, []).append(b)
    rings = []
    while nxt:
        start = next(iter(nxt)); ring = [start]; v = start
        while True:                      # in-degree = out-degree everywhere, so the walk returns to its start
            ends = nxt[v]; w = ends.pop()
            if not ends:
                del nxt[v]
            ring.append(w); v = w
            if v == start:
                break
        rings.append(ring)
    return rings


def _area2(ring):
    a = np.asarray(ring, float)
    return float(np.sum(a[:-1, 0] * a[1:, 1] - a[1:, 0] * a[:-1, 1]))


def inside(pt, rings):
    """Even-odd point-in-polygon over any number of closed rings (holes and separate pieces alike)."""
    x, y = pt; hit = 0
    for ring in rings:
        a = np.asarray(ring, float); x1, y1, x2, y2 = a[:-1, 0], a[:-1, 1], a[1:, 0], a[1:, 1]
        cross = (y1 > y) != (y2 > y)
        xs = (x2 - x1) * (y - y1) / np.where(y2 == y1, 1.0, y2 - y1) + x1
        hit += int(np.count_nonzero(cross & (x < xs)))
    return hit % 2 == 1


def outline(c, r, x0, y0, pitch):
    """Integer lattice cells of one region -> list of polygons, each [outer, hole, ...] of (x, y) rings, first == last."""
    cells = set(zip(np.asarray(c).tolist(), np.asarray(r).tolist()))
    rings = _rings(cells)
    ref = np.sign(_area2([(_VX[k], _VY[k]) for k in range(6)] + [(_VX[0], _VY[0])]))
    outer = [g for g in rings if np.sign(_area2(g)) == ref]; holes = [g for g in rings if np.sign(_area2(g)) != ref]
    polys = [[o] for o in outer]
    for h in holes:
        p = np.mean(np.asarray(h[:-1], float), 0)
        cand = [(abs(_area2(o)), i) for i, o in enumerate(outer) if inside(p, [o])]
        if cand:
            polys[min(cand)[1]].append(h)
        else:                            # a hole whose vertex mean falls outside every outer: keep it as its own piece
            polys.append([h[::-1]])
    R = pitch / np.sqrt(3)
    return [[[(x0 + X * pitch / 2.0, y0 + Y * R / 2.0) for X, Y in ring] for ring in poly] for poly in polys]


def simplify(ring, tol):
    """Douglas-Peucker on a closed ring (first == last), split at the vertex farthest from the first; keeps >= 4 points."""
    a = np.asarray(ring, float)[:-1]
    if len(a) < 8 or tol <= 0:
        return ring
    far = int(np.argmax(((a - a[0]) ** 2).sum(1)))
    b = np.vstack([a, a[:1]]); keep = np.zeros(len(b), bool); keep[[0, far, len(a)]] = True; stack = [(0, far), (far, len(a))]
    while stack:
        i, j = stack.pop()
        if j - i < 2:
            continue
        p, q = b[i], b[j]; seg = q - p; L = float(np.hypot(*seg)) or 1.0
        d = np.abs(seg[0] * (b[i + 1:j, 1] - p[1]) - seg[1] * (b[i + 1:j, 0] - p[0])) / L
        k = int(np.argmax(d))
        if d[k] > tol:
            m = i + 1 + k; keep[m] = True; stack += [(i, m), (m, j)]
    out = [tuple(v) for v in b[keep]]
    return out if len(out) >= 4 else ring


def layer_outlines(x, y, labels, pitch, mask=None, tol_pitch=0.0, digits=1, prefix="region", sections=None):
    """One GeoJSON Feature per region id >= 0 (restricted to mask), coordinates rounded to `digits`. sections: a section id
    per hexagon; the lattice is then fitted per section (the sections of one slide may sit on lattices offset from each
    other) and a region's pieces in every section go into its one MultiPolygon."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    labels = np.asarray(labels); mask = np.ones(len(labels), bool) if mask is None else np.asarray(mask, bool)
    sec = np.zeros(len(labels), np.int64) if sections is None else np.asarray(sections)
    fits = []
    for s in np.unique(sec):
        ms = np.flatnonzero(sec == s)
        try:
            fits.append((ms, lattice(x[ms], y[ms], pitch)))
        except ValueError as e:
            raise ValueError(f"section {s}: {e}") from None
    feats = []
    for reg in sorted(set(labels[mask & (labels >= 0)].tolist())):
        m = mask & (labels == reg)
        polys = []
        for ms, (c, r, x0, y0) in fits:
            sel = m[ms]
            if sel.any():
                polys += outline(c[sel], r[sel], x0, y0, pitch)
        if tol_pitch > 0:
            polys = [[simplify(ring, tol_pitch * pitch) for ring in poly] for poly in polys]
        geo = [[[[round(float(px), digits), round(float(py), digits)] for px, py in ring] for ring in poly] for poly in polys]
        feats.append({"type": "Feature", "properties": {"title": f"{prefix}_{reg}", "region": int(reg), "hexagons": int(m.sum())},
                      "geometry": {"type": "MultiPolygon", "coordinates": geo}})
    return feats


def _dec(s, dtype):
    return np.frombuffer(base64.b64decode(s), dtype)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--view", required=True, help="an annotview build directory")
    ap.add_argument("--name", required=True)
    ap.add_argument("--layer", default="tree")
    ap.add_argument("--simplify", type=float, default=1.0, help="also write a copy simplified at this many pitches (0: none)")
    a = ap.parse_args(argv)
    D = json.load(open(os.path.join(a.view, a.name + ".json")))
    if a.layer not in D["layers"]:
        sys.exit(f"layer {a.layer!r} not in {sorted(D['layers'])}")
    x, y = _dec(D["x"], "<f4").astype(float), _dec(D["y"], "<f4").astype(float)
    inn, lab, p = _dec(D["inn"], "u1").astype(bool), _dec(D["layers"][a.layer], "<i4"), float(D["pitch"])
    sec = _dec(D["sec"], "<i4") if "sec" in D else None          # an annotview build: one lattice fit per section
    for tol in ([0.0] + ([a.simplify] if a.simplify > 0 else [])):
        t0 = time.time(); feats = layer_outlines(x, y, lab, p, inn, tol, prefix=a.layer, sections=sec)
        if not feats:
            sys.exit(f"layer {a.layer!r}: no region in tissue")
        fc = {"type": "FeatureCollection", "features": feats,
              "properties": {"name": a.name, "build": D.get("build"), "layer": a.layer, "simplified_pitch": tol,
                             "frame": D.get("frame", "raw hex coordinates") + " (not the CartoScope frame)"}}
        out = os.path.join(a.view, f"rois_{a.name}_{a.layer}" + (f"_s{tol:g}" if tol else "") + ".geojson")
        with open(out, "w") as f:
            json.dump(fc, f, separators=(",", ":"))
        nv = sum(len(g) for ft in feats for pl in ft["geometry"]["coordinates"] for g in pl)
        print(f"{out}: {len(feats)} regions, {nv:,} vertices, {os.path.getsize(out) / 1e6:.2f} MB, {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
