#!/usr/bin/env python3
# Provenance: moved 2026-12-02 from seqscope/cartoagent cartoagent/profile.py (MIT) at 4659b1c, unchanged in what it
#   computes (the axis and its projection, the band, the bins, the profile tables, the summary, the zone rows), and
#   the table helpers of cartoagent/commands/_plot/profile.py (table_kind, display_values, smooth2d, the bins of a
#   table, the labels shown, aggregate_profile). cartoagent now takes this code from here through cartoagent/lite.py.
#   New here: the band and zone outlines without shapely (band_rings), the plain figure, its caption, the settings
#   file and the script. See PROVENANCE.tsv.
"""axis_profile — how labels and genes change along an axis drawn through the tissue.

    python3 cartoagent_lite/axis_profile.py --dataset ADDRESS --models MODEL[,LAYER] \
        (--axis-file AXIS.geojson | --axis X0,Y0,X1,Y1[,..]) [--band UM | --depth-range DMIN,DMAX] \
        [--mask LAYER:K,K] [--bin UM] [--depth-bin UM] [--hard] [--genes G,G] [--zones S0,S1,..,end] \
        [--rois FILE ..] [--out-dir DIR] [--work DIR]

The axis is a line of vertices in µm, as CartoScope shows them (y up). Each molecule is placed on its nearest point
of the line: `s` is the distance along the line from the first vertex, `d` the distance from the line, > 0 on the
LEFT of the direction of travel in the y-up view (so on the RIGHT in images drawn y-down). Molecules whose nearest
point lies beyond an end are dropped: the band has flat ends. The band keeps dmin <= d <= dmax (`--band B` is
[-B, B]); `--mask LAYER:K,K` keeps the molecules whose most probable label of LAYER is one of K; `--rois` keeps those
inside the ROIs.

Only sums happen here, no test. Weights are those of composition.py: a molecule adds count x P to each of its up to
three labels (default), or its count to its most probable label (--hard). Per bin of `--bin` µm along s, per layer and
label: mass, fraction (of the bin's labelled mass), per1k (per 1000 molecules of the bin), n_molecules (most probable
label) and coverage (labelled mass / molecules); `--depth-bin` adds bins along d; `--genes` adds gene counts per bin.
The summary gives per label its share and where its mass sits along s (mean, 10/50/90 % points, peak bins).

Zones (`--zones S0,S1,..`): the band between consecutive positions along the axis, written as CartoScope ROI files,
for tests between zones with region_de.py or composition.py. A mask is a rule per molecule and cannot be part of an
outline: a zone file holds the band only. Outlines are drawn without shapely (band_rings): exact where the band does
not fold onto itself (a bend tighter than the band width; noted), and not cut to the --rois.

Results (plain files in --out-dir; <name> is --name, default `axis`): <name>.profile.tsv, <name>.profile.summary.tsv,
<name>.profile2d.tsv (--depth-bin), <name>.profile.genes.tsv (--genes), <name>.profile.axis.geojson (the axis),
<name>.profile.band.geojson (the band as an ROI: draw it on a map and look at it before reading any curve),
<name>.zones.rois.geojson, <name>.zoneNN.geojson and <name>.zones.tsv (--zones), a plain figure
<name>.profile.{png,pdf} (one panel per layer, no caption text in it) with <name>.profile.caption.md, a gene figure
<name>.profile.genes.{png,pdf} with its caption file, and <name>.profile.settings.txt (the values used). Working
files (punkst's tables) go to --work. Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).
cartoagent's `profile axis` and `plot profile` use the functions of this file.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

PROFILE_COLS = ["layer", "bin", "s_start", "s_mid", "s_end", "K", "name", "color", "mass", "fraction",
                "per1k", "n_molecules", "coverage"]
PROFILE_EXTRA = ["bin_molecules", "bin_count", "labeled_mass", "weight", "sample", "dataset"]
PROFILE2D_COLS = ["layer", "bin", "s_start", "s_mid", "s_end", "dbin", "d_start", "d_mid", "d_end", "K",
                  "name", "color", "mass", "fraction", "per1k", "n_molecules", "coverage"]
GENES_COLS = ["bin", "s_start", "s_mid", "s_end", "gene", "count", "per1k", "bin_count"]
SUMMARY_COLS = ["layer", "K", "name", "color", "mass", "share", "mean_s", "s_q10", "s_q50", "s_q90",
                "peak_mass_s", "peak_mass", "peak_fraction_s", "peak_fraction"]
ZONES_COLS = ["zone", "s_start", "s_end", "d_min", "d_max", "area_um2", "n_molecules", "count", "file"]
ZONE_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
               "#bcbd22", "#17becf"]
SIGN_CONVENTION = "d > 0 left of the travel direction (y-up frame); right of it in y-down images"
EXTRACT_PAD = 1.0          # µm added around the band for the read; the exact band is applied per molecule
ARC_STEP = math.pi / 64    # angle step of the round corners of an outline
BIN_KEEP = ("s_start", "s_mid", "s_end", "dbin", "d_start", "d_mid", "d_end", "coverage", "bin_molecules",
            "bin_count", "labeled_mass", "weight", "sample", "dataset")
VALUE_COLS = {"frac": "fraction", "mass": "mass", "per1k": "per1k"}
Y_LABELS = {"fraction": "fraction of labelled mass", "mass": "molecules (mass)", "per1k": "per 1000 molecules",
            "count": "molecules"}
DEFAULT_BAND, DEFAULT_BIN, DEFAULT_TOP, DEFAULT_MIN_COUNT = 100.0, 25.0, 8, 100.0


class AxisProfileError(ValueError):
    """A stop with one sentence for the user."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


# ---------------------------------------------------------------- the axis

class Axis:
    """A line of vertices in µm with the projection of points to (s, d)."""

    def __init__(self, coords, source=None, note=_quiet):
        c = np.asarray(coords, dtype=float).reshape(-1, 2)
        if len(c) < 2:
            raise AxisProfileError("the axis needs at least 2 vertices")
        if not np.isfinite(c).all():
            raise AxisProfileError("axis coordinates must be finite numbers")
        seg = np.hypot(*np.diff(c, axis=0).T)
        keep = np.r_[True, seg > 1e-9]
        if not keep.all():
            note("axis: dropping %d repeated vertex(es)", int((~keep).sum()))
            c = c[keep]
            if len(c) < 2:
                raise AxisProfileError("the axis has no length (all vertices coincide)")
        self.coords, self.source = c, source
        self.seg_len = np.hypot(*np.diff(c, axis=0).T)
        self.cum = np.r_[0.0, np.cumsum(self.seg_len)]
        self.length = float(self.cum[-1])

    def project(self, x, y):
        """(s, d, inside) per point: arc length of the nearest axis point, signed distance (> 0 left of
        the travel direction, y-up frame) and whether the nearest point is not beyond an end."""
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        n = len(x)
        best = np.full(n, np.inf)
        s = np.zeros(n)
        d = np.zeros(n)
        inside = np.ones(n, dtype=bool)
        nseg = len(self.seg_len)
        for i in range(nseg):
            ax, ay = self.coords[i]
            ux, uy = (self.coords[i + 1] - self.coords[i]) / self.seg_len[i]
            px, py = x - ax, y - ay
            t = px * ux + py * uy                                   # along the segment, µm
            tc = np.clip(t, 0.0, self.seg_len[i])
            qx, qy = px - tc * ux, py - tc * uy                      # point minus its nearest point
            dist2 = qx * qx + qy * qy
            better = dist2 < best - 1e-12
            if not better.any():
                continue
            best = np.where(better, dist2, best)
            s = np.where(better, self.cum[i] + tc, s)
            # sign: cross(u, p - q); for a point off a vertex (q = vertex) this is the side w.r.t. this segment
            cross = ux * qy - uy * qx
            sign = np.where(cross >= 0, 1.0, -1.0)
            d = np.where(better, sign * np.sqrt(dist2), d)
            out = np.zeros(n, dtype=bool)
            if i == 0:
                out |= t < 0
            if i == nseg - 1:
                out |= t > self.seg_len[i]
            inside = np.where(better, ~out, inside)
        return s, d, inside

    def _offset(self, h, s0, s1):
        """Points of the outline's side at signed distance h from the axis piece s0..s1, as `project` divides the
        plane: round on the outer side of a bend, the meeting point of the two offset segments (on the bisector)
        on the inner side; a piece that starts on a bent vertex takes that vertex's round corner. An end close to
        a bend on its inner side stops at the bisector and follows it out to the meeting point."""
        c, L, cum = self.coords, self.seg_len, self.cum
        u = np.diff(c, axis=0) / L[:, None]
        nrm = np.c_[-u[:, 1], u[:, 0]]                          # left normal
        last, nv = len(L) - 1, len(c)
        sig, r = (1.0 if h > 0 else -1.0), abs(h)

        def seg_at(s):
            return min(int(np.searchsorted(cum, s, side="right")) - 1, last)

        def at(s, i, dist):
            return c[i] + (s - cum[i]) * u[i] + sig * dist * nrm[i]

        def bend(j):
            """(inner: h lies on the inner side of interior vertex j, k: tan of half the turn)."""
            if not 0 < j < nv - 1:
                return False, 0.0
            turn = u[j - 1][0] * u[j][1] - u[j - 1][1] * u[j][0]  # > 0: left turn, outer side = right (d < 0)
            dot = float(np.dot(u[j - 1], u[j]))
            if (abs(turn) < 1e-12 and dot > 0) or 1.0 + dot < 1e-9 or h == 0:
                return False, 0.0
            return (turn > 0) == (h > 0), abs(turn) / (1.0 + dot)

        def miter(j):
            m = (nrm[j - 1] + nrm[j]) / (1.0 + float(np.dot(nrm[j - 1], nrm[j])))
            return c[j] + h * m

        def corner(j, take_round):
            turn = u[j - 1][0] * u[j][1] - u[j - 1][1] * u[j][0]
            dot = float(np.dot(u[j - 1], u[j]))
            if h == 0:
                return [c[j]]
            if abs(turn) < 1e-12 and dot > 0:
                return [c[j] + h * nrm[j]]
            if bend(j)[0]:
                return [miter(j)]
            if not take_round:
                return [c[j] + h * nrm[j - 1]]
            a0 = math.atan2(*(sig * nrm[j - 1])[::-1])
            a1 = math.atan2(*(sig * nrm[j])[::-1])
            da = (a1 - a0 + math.pi) % (2 * math.pi) - math.pi
            ang = a0 + da * np.linspace(0.0, 1.0, max(3, int(math.ceil(abs(da) / ARC_STEP)) + 1))
            return list(c[j] + r * np.c_[np.cos(ang), np.sin(ang)])

        pts, placed = [], set()
        i0 = seg_at(s0)
        if 0 < i0 and abs(s0 - cum[i0]) < 1e-9:                  # starts on a bent vertex: its round corner
            pts += corner(i0, True)
            placed.add(i0)
        else:
            (inn_n, k_n), (inn_p, k_p) = bend(i0 + 1), bend(i0)
            if inn_n and cum[i0 + 1] - s0 < r * k_n:             # just before an inner bend: cap, then bisector
                pts += [at(s0, i0, (cum[i0 + 1] - s0) / k_n), miter(i0 + 1)]
                placed.add(i0 + 1)
            elif inn_p and s0 - cum[i0] < r * k_p:               # just after an inner bend
                pts += [at(s0, i0, (s0 - cum[i0]) / k_p), miter(i0)]
            else:
                pts.append(at(s0, i0, r))
        for j in range(1, nv - 1):
            if s0 < cum[j] < s1 - 1e-9 and j not in placed:
                pts += corner(j, True)
        i1 = seg_at(s1)
        if 0 < i1 <= last and abs(s1 - cum[i1]) < 1e-9:          # ends on a bent vertex: up to its corner
            pts += corner(i1, False)
        elif i1 + 1 < nv - 1 and abs(s1 - cum[i1 + 1]) < 1e-9:
            pts += corner(i1 + 1, False)
        else:
            (inn_n, k_n), (inn_p, k_p) = bend(i1 + 1), bend(i1)
            if inn_n and cum[i1 + 1] - s1 < r * k_n:             # just before an inner bend: bisector, then cap
                pts += [miter(i1 + 1), at(s1, i1, (cum[i1 + 1] - s1) / k_n)]
            elif inn_p and s1 - cum[i1] < r * k_p:               # just after an inner bend
                pts.append(at(s1, i1, (s1 - cum[i1]) / k_p))
            else:
                pts.append(at(s1, i1, r))
        return pts

    def band_rings(self, dmin, dmax, s0=0.0, s1=None, note=_quiet):
        """[ring]: the outline of the points whose nearest axis point has s in [s0, s1] and d in [dmin, dmax], as
        one closed ring (an (n, 2) array, µm). Exact while the band does not fold onto itself; a sampled check
        notes the share of points where the outline and the projection disagree when it is above 1 %."""
        s1 = self.length if s1 is None else min(float(s1), self.length)
        s0 = max(0.0, float(s0))
        if not s1 > s0:
            raise AxisProfileError(f"empty axis piece between s = {s0:g} and {s1:g}")
        if not dmax > dmin:
            raise AxisProfileError(f"zone s = {s0:g}..{s1:g}, d = {dmin:g}..{dmax:g} has no area")
        left = self._offset(dmax, s0, s1)
        right = self._offset(dmin, s0, s1)
        if dmin < 0 < dmax:            # the ends pass through the axis itself (they bend there at a bent vertex)
            on = self._offset(0.0, s0, s1)
            pts = left + on[-1:] + right[::-1] + on[:1]
        else:
            pts = left + right[::-1]
        ring = _no_spikes(np.asarray(pts, dtype=float))
        ring = np.vstack([ring, ring[:1]])
        self._check_rings([ring], dmin, dmax, s0, s1, note)
        return [ring]

    def _check_rings(self, rings, dmin, dmax, s0, s1, note=_quiet, n=20000):
        """The share of sampled points where the outline and the projection disagree (noted above 1 %)."""
        from cartoagent_lite.regions import inside_rings, rings_bounds
        x0, y0, x1, y1 = rings_bounds(rings)
        pad = 0.05 * max(x1 - x0, y1 - y0)
        rng = np.random.default_rng(0)
        x, y = rng.uniform(x0 - pad, x1 + pad, n), rng.uniform(y0 - pad, y1 + pad, n)
        s, d, inside = self.project(x, y)
        sel = inside & (s >= s0) & ((s < s1) | (s1 >= self.length)) & (d >= dmin) & (d <= dmax)
        inpoly = inside_rings(rings, x, y)
        ref = max(int(sel.sum()), 1)
        bad = int((sel != inpoly).sum())
        if bad > 0.01 * ref:
            note("band outline s = %g..%g differs from the projection on %.1f%% of sampled points (the band folds "
                 "onto another part of the axis: a tight bend or vertices closer than the band width); the outline "
                 "is approximate there", s0, s1, 100.0 * bad / ref)
        return bad / ref

    def to_geojson(self, name="axis", **props):
        return {"type": "Feature", "properties": {"name": name, "length_um": round(self.length, 3), **props},
                "geometry": {"type": "LineString", "coordinates": [[round(float(a), 4), round(float(b), 4)]
                                                                     for a, b in self.coords]}}


def _no_spikes(ring, tol=1e-9):
    """An open ring without repeated points and without points on a straight line between their neighbours
    (also where the outline goes out and straight back)."""
    pts = [p for i, p in enumerate(ring) if i == 0 or np.hypot(*(p - ring[i - 1])) > tol]
    changed = True
    while changed and len(pts) > 3:
        changed = False
        for i in range(len(pts)):
            a, b, c = pts[i - 1], pts[i], pts[(i + 1) % len(pts)]
            v, w = b - a, c - b
            if np.hypot(*w) <= tol or abs(v[0] * w[1] - v[1] * w[0]) <= tol * max(1.0, np.hypot(*v) * np.hypot(*w)):
                del pts[i]
                changed = True
                break
    return np.asarray(pts)


def coords_from_text(spec):
    """'X0,Y0,X1,Y1[,..]' (µm) -> (n, 2) array."""
    try:
        v = [float(t) for t in str(spec).replace(";", ",").split(",") if t.strip()]
    except ValueError:
        v = []
    if len(v) < 4 or len(v) % 2:
        raise AxisProfileError(f"--axis needs X0,Y0,X1,Y1[,X2,Y2..] in um (an even number >= 4 of values), "
                               f"got '{spec}'")
    return np.array(v).reshape(-1, 2)


def lines_of(doc):
    """The lines ((n, 2) arrays) of a GeoJSON document: a bare geometry, a Feature, a FeatureCollection, a
    CartoScope wrapper or a list of them; a MultiLineString gives each of its lines."""
    if isinstance(doc, list):
        for d in doc:
            yield from lines_of(d)
        return
    if not isinstance(doc, dict):
        return
    typ = doc.get("type")
    if typ == "FeatureCollection":
        for f in doc.get("features") or []:
            yield from lines_of(f)
    elif typ == "Feature":
        if doc.get("geometry"):
            yield from lines_of(doc["geometry"])
    elif typ == "LineString":
        yield np.asarray([p[:2] for p in doc.get("coordinates") or []], dtype=float).reshape(-1, 2)
    elif typ == "MultiLineString":
        for line in doc.get("coordinates") or []:
            yield np.asarray([p[:2] for p in line], dtype=float).reshape(-1, 2)
    elif "geometry" in doc:   # CartoScope wrapper
        yield from lines_of(doc["geometry"])


def coords_from_file(path):
    """The vertices of the one line of a GeoJSON file -> (n, 2) array."""
    p = Path(path)
    if not p.exists():
        raise AxisProfileError(f"axis file not found: {path}")
    try:
        doc = json.loads(p.read_text())
    except json.JSONDecodeError as e:
        raise AxisProfileError(f"{path}: not JSON ({e})")
    lines = list(lines_of(doc))
    if len(lines) != 1:
        raise AxisProfileError(f"{path}: expected exactly one LineString (the axis), found {len(lines)}")
    return lines[0]


def parse_range(spec, what="--depth-range"):
    try:
        a, b = (float(t) for t in str(spec).split(","))
    except ValueError:
        raise AxisProfileError(f"{what} needs DMIN,DMAX in um, got '{spec}'")
    if not a < b:
        raise AxisProfileError(f"{what}: DMIN must be < DMAX, got '{spec}'")
    return a, b


def parse_masks(specs, what="--mask"):
    """LAYER:K,K (repeatable) -> [(layer, set of K)]."""
    out = []
    for spec in specs or []:
        layer, sep, ks = str(spec).rpartition(":")
        try:
            vals = {int(k) for k in ks.split(",") if k.strip()}
        except ValueError:
            vals = set()
        if not sep or not layer or not vals:
            raise AxisProfileError(f"{what} needs LAYER:K,K with integer K, got '{spec}'")
        out.append((layer, vals))
    return out


def parse_breaks(spec, length=None, what="--write-zones"):
    """'S0,S1,..' in um; the word 'end' stands for the axis length."""
    try:
        v = [float(length if t.strip().lower() == "end" and length is not None else t)
             for t in str(spec).split(",") if t.strip()]
    except ValueError:
        v = []
    if len(v) < 2 or any(b <= a for a, b in zip(v, v[1:])):
        raise AxisProfileError(f"{what} needs >= 2 increasing positions S0,S1,.. in um, got '{spec}'")
    if length is not None and (v[0] < 0 or v[-1] > length + 1e-6):
        raise AxisProfileError(f"{what} positions must lie in 0..{length:.1f} (the axis length), got '{spec}'")
    return v


def read_box(bounds, pad=EXTRACT_PAD):
    """The box read for a band of these bounds: padded by `pad` µm and rounded outward (a stable key)."""
    return (float(np.floor(bounds[0] - pad)), float(np.floor(bounds[1] - pad)), float(np.ceil(bounds[2] + pad)),
            float(np.ceil(bounds[3] + pad)))


# ---------------------------------------------------------------- the molecules of the band

def select(df, axis, dmin, dmax, inside=None, masks=()):
    """Molecules of the band (adds columns s, d). inside: None, or a function (x, y) -> bool array (the ROIs).
    masks: [(layer, Ks)]. Returns (table, counts) where counts records how many molecules each step kept."""
    s, d, ok = axis.project(df["x"].to_numpy(), df["y"].to_numpy())
    keep = ok & (d >= dmin) & (d <= dmax)
    counts = {"extracted": int(len(df)), "in_band": int(keep.sum())}
    if inside is not None:
        keep &= inside(df["x"].to_numpy(), df["y"].to_numpy())
        counts["in_roi"] = int(keep.sum())
    for layer, ks in masks:
        col = f"{layer}_K1"
        if col not in df.columns:
            raise AxisProfileError(f"--mask layer '{layer}' is not in the molecule table")
        keep &= np.isin(df[col].to_numpy(), list(ks))
        counts[f"mask {layer}:{','.join(map(str, sorted(ks)))}"] = int(keep.sum())
    out = df.loc[keep].copy()
    out["s"], out["d"] = s[keep], d[keep]
    return out.reset_index(drop=True), counts


def bin_edges(length, width):
    """Bin edges 0, width, 2*width, .., length (the last bin may be shorter)."""
    if width <= 0:
        raise AxisProfileError("bin width must be > 0")
    n = max(1, int(np.ceil(length / width - 1e-9)))
    e = width * np.arange(n + 1, dtype=float)
    e[-1] = length
    return e


def depth_edges(dmin, dmax, width):
    """d bin edges from dmin in steps of width (the last bin ends at dmax and may be shorter)."""
    return dmin + bin_edges(dmax - dmin, width)


def bin_index(v, edges):
    i = np.searchsorted(edges, v, side="right") - 1
    return np.clip(i, 0, len(edges) - 2)


# ---------------------------------------------------------------- the sums

def label_mass(g, lid, hard, n, idx, nb):
    """(nb x n) mass and K1 molecule counts by index `idx` (0..nb-1) for one layer."""
    from cartoagent_lite.composition import slots
    mass = np.zeros(nb * n)
    for k, w in slots(g, lid, hard):
        ok = k >= 0
        mass += np.bincount(idx[ok] * n + k[ok], weights=w[ok], minlength=nb * n)
    k1 = g[f"{lid}_K1"].to_numpy().astype(np.int64)
    ok = k1 >= 0
    nmol = np.bincount(idx[ok] * n + k1[ok], minlength=nb * n)
    return mass.reshape(nb, n), nmol.reshape(nb, n)


def n_labels(lay, g, hard, note=_quiet):
    from cartoagent_lite import composition as C
    return C.n_labels(lay, [k for k, _ in C.slots(g, lay.id, hard)], note)


def profile_table(g, layers, edges, hard=False, identity=None, note=_quiet):
    """Long table PROFILE_COLS + PROFILE_EXTRA (one row per bin x layer x K, zero rows included). layers: objects
    with id, n_labels, names {K: name} and colors {K: hex} (composition.Layer); identity: columns with one value
    (sample, dataset)."""
    from cartoagent_lite.composition import names_colors
    nb = len(edges) - 1
    idx = bin_index(g["s"].to_numpy(), edges)
    cnt = g["count"].to_numpy(dtype=float)
    bin_count = np.bincount(idx, weights=cnt, minlength=nb)
    bin_mol = np.bincount(idx, minlength=nb)
    rows = []
    for ly in layers:
        n = n_labels(ly, g, hard, note)
        mass, nmol = label_mass(g, ly.id, hard, n, idx, nb)
        lab = mass.sum(axis=1)
        names, colors = names_colors(ly, n)
        with np.errstate(invalid="ignore", divide="ignore"):
            frac = mass / lab[:, None]
            per1k = 1000.0 * mass / bin_count[:, None]
            cov = lab / bin_count
        b = np.repeat(np.arange(nb), n)
        rows.append(pd.DataFrame({
            "layer": ly.id, "bin": b, "s_start": edges[b], "s_mid": (edges[b] + edges[b + 1]) / 2,
            "s_end": edges[b + 1], "K": np.tile(np.arange(n), nb), "name": np.tile(names, nb),
            "color": np.tile(colors, nb), "mass": mass.ravel(), "fraction": frac.ravel(),
            "per1k": per1k.ravel(), "n_molecules": nmol.ravel(), "coverage": np.repeat(cov, n),
            "bin_molecules": np.repeat(bin_mol, n), "bin_count": np.repeat(bin_count, n),
            "labeled_mass": np.repeat(lab, n), "weight": "top" if hard else "posterior",
            **(identity or {})}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=PROFILE_COLS + PROFILE_EXTRA)


def profile2d_table(g, layers, edges, dedges, hard=False, identity=None, note=_quiet):
    """Long table PROFILE2D_COLS (+ bin_count labeled_mass weight and the identity columns); only (bin, dbin)
    cells holding molecules are written, each with every K of the layer."""
    from cartoagent_lite.composition import names_colors
    nb, nd = len(edges) - 1, len(dedges) - 1
    cell = bin_index(g["s"].to_numpy(), edges) * nd + bin_index(g["d"].to_numpy(), dedges)
    cnt = g["count"].to_numpy(dtype=float)
    ccount = np.bincount(cell, weights=cnt, minlength=nb * nd)
    occupied = np.flatnonzero(np.bincount(cell, minlength=nb * nd) > 0)
    rows = []
    for ly in layers:
        n = n_labels(ly, g, hard, note)
        mass, nmol = label_mass(g, ly.id, hard, n, cell, nb * nd)
        mass, nmol = mass[occupied], nmol[occupied]
        lab = mass.sum(axis=1)
        cc = ccount[occupied]
        names, colors = names_colors(ly, n)
        with np.errstate(invalid="ignore", divide="ignore"):
            frac = mass / lab[:, None]
            per1k = 1000.0 * mass / cc[:, None]
            cov = lab / cc
        bi, di = np.repeat(occupied // nd, n), np.repeat(occupied % nd, n)
        rows.append(pd.DataFrame({
            "layer": ly.id, "bin": bi, "s_start": edges[bi], "s_mid": (edges[bi] + edges[bi + 1]) / 2,
            "s_end": edges[bi + 1], "dbin": di, "d_start": dedges[di], "d_mid": (dedges[di] + dedges[di + 1]) / 2,
            "d_end": dedges[di + 1], "K": np.tile(np.arange(n), len(occupied)),
            "name": np.tile(names, len(occupied)), "color": np.tile(colors, len(occupied)),
            "mass": mass.ravel(), "fraction": frac.ravel(), "per1k": per1k.ravel(), "n_molecules": nmol.ravel(),
            "coverage": np.repeat(cov, n), "bin_count": np.repeat(cc, n), "labeled_mass": np.repeat(lab, n),
            "weight": "top" if hard else "posterior", **(identity or {})}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=PROFILE2D_COLS)


def genes_table(g, genes, edges):
    """Per (bin, gene): molecule count (sum of `count`) and per 1000 molecules of the bin."""
    nb = len(edges) - 1
    idx = bin_index(g["s"].to_numpy(), edges)
    cnt = g["count"].to_numpy(dtype=float)
    bin_count = np.bincount(idx, weights=cnt, minlength=nb)
    gene = g["gene"].astype(str).to_numpy()
    rows = []
    for name in genes:
        m = gene == name
        c = np.bincount(idx[m], weights=cnt[m], minlength=nb)
        with np.errstate(invalid="ignore", divide="ignore"):
            per1k = 1000.0 * c / bin_count
        rows.append(pd.DataFrame({"bin": np.arange(nb), "s_start": edges[:-1], "s_mid": (edges[:-1] + edges[1:]) / 2,
                                  "s_end": edges[1:], "gene": name, "count": c, "per1k": per1k,
                                  "bin_count": bin_count}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=GENES_COLS)


def weighted_quantiles(v, w, qs):
    """Quantiles of v with weights w (lower weighted quantile: smallest v whose cumulative weight >= q)."""
    w = np.asarray(w, dtype=float)
    if w.sum() <= 0:
        return [np.nan] * len(qs)
    o = np.argsort(v, kind="stable")
    v, cw = np.asarray(v)[o], np.cumsum(w[o])
    cw /= cw[-1]
    return [float(v[min(np.searchsorted(cw, q - 1e-12), len(v) - 1)]) for q in qs]


def summary_table(g, layer_ids, prof, hard=False, peak_min_count=0.0):
    """Per (layer, K): SUMMARY_COLS, from the molecules (mean / quantiles of s) and the profile (peaks).
    The fraction peak only considers bins holding >= peak_min_count molecules (a near-empty bin can
    have any fraction); the mass peak considers every bin."""
    from cartoagent_lite.composition import slots
    s = g["s"].to_numpy()
    rows = []
    for lid in layer_ids:
        p = prof[prof.layer == lid]
        n = int(p["K"].max()) + 1 if len(p) else 0
        tot = np.zeros(n)
        mean_s = np.full(n, np.nan)
        qs = np.full((n, 3), np.nan)
        per_k = {}
        for k, w in slots(g, lid, hard):
            for kk in np.unique(k[k >= 0]):
                m = k == kk
                ss, ww = per_k.get(kk, ([], []))
                per_k[kk] = (ss + [s[m]], ww + [w[m]])
        for kk, (ss, ww) in per_k.items():
            sv, wv = np.concatenate(ss), np.concatenate(ww)
            tot[kk] = wv.sum()
            if tot[kk] > 0:
                mean_s[kk] = float((sv * wv).sum() / tot[kk])
                qs[kk] = weighted_quantiles(sv, wv, (0.1, 0.5, 0.9))
        lab = tot.sum()
        for kk in range(n):
            pk = p[p.K == kk]
            if pk.empty:
                continue
            im = pk["mass"].idxmax() if pk["mass"].max() > 0 else None
            fr = pk["fraction"].where(pk["bin_count"] >= peak_min_count).fillna(-1)
            jf = fr.idxmax() if fr.max() > 0 else None
            rows.append({"layer": lid, "K": kk, "name": pk["name"].iloc[0], "color": pk["color"].iloc[0],
                         "mass": tot[kk], "share": tot[kk] / lab if lab > 0 else np.nan, "mean_s": mean_s[kk],
                         "s_q10": qs[kk, 0], "s_q50": qs[kk, 1], "s_q90": qs[kk, 2],
                         "peak_mass_s": pk.at[im, "s_mid"] if im is not None else np.nan,
                         "peak_mass": pk.at[im, "mass"] if im is not None else 0.0,
                         "peak_fraction_s": pk.at[jf, "s_mid"] if jf is not None else np.nan,
                         "peak_fraction": pk.at[jf, "fraction"] if jf is not None else 0.0})
    return pd.DataFrame(rows, columns=SUMMARY_COLS)


def zone_rows(zones, g, dmin, dmax, files=None):
    """ZONES_COLS rows: per zone (name, s_start, s_end, area in µm²) its s range, band, area, and the band molecules
    (count, n) whose s lies in it."""
    files = files or {}
    rows = []
    for name, a, b, area in zones:
        m = (g["s"] >= a) & (g["s"] < b)
        rows.append({"zone": name, "s_start": a, "s_end": b, "d_min": dmin, "d_max": dmax, "area_um2": area,
                     "n_molecules": int(m.sum()), "count": float(g.loc[m, "count"].sum()),
                     "file": str(files.get(name, ""))})
    return rows


# ---------------------------------------------------------------- profile tables, as figures read them

def table_kind(df):
    """'genes', 'profile2d' or 'profile' from the columns."""
    if "gene" in df.columns:
        return "genes"
    if "dbin" in df.columns:
        return "profile2d"
    miss = [c for c in PROFILE_COLS if c not in df.columns]
    if miss:
        raise AxisProfileError(f"not a profile table: missing columns {miss} (expected {' '.join(PROFILE_COLS)})")
    return "profile"


def smooth(v, n):
    """Centred rolling mean over n values (n <= 1: unchanged)."""
    if n <= 1:
        return v
    return pd.Series(v).rolling(n, center=True, min_periods=1).mean().to_numpy()


def display_values(v, ok, n):
    """Values drawn for one series: bins failing the molecule floor (ok False) are NaN, the centred rolling
    mean over n bins uses the remaining bins only and never fills a blanked bin."""
    v = np.where(ok, np.asarray(v, dtype=float), np.nan)
    return np.where(ok, smooth(v, n), np.nan) if n > 1 else v


def smooth2d(M, n):
    """Rolling mean over n s-columns of a (d x s) matrix; NaN cells (blank) stay NaN."""
    if n <= 1:
        return M
    valid = np.isfinite(M)
    out = pd.DataFrame(M).T.rolling(n, center=True, min_periods=1).mean().T.to_numpy().copy()
    out[~valid] = np.nan
    return out


def bin_frame(d):
    """One row per bin: s_start s_mid s_end bin_count coverage (first row of each bin)."""
    cols = [c for c in ("s_start", "s_mid", "s_end", "bin_count", "coverage") if c in d.columns]
    return d.groupby("bin")[cols].first().sort_index()


def choose_labels(d, layer, keep, top, grouped=False, note=_quiet):
    """The labels a figure shows for one layer: those of `keep` ({layer or '*': [K]}) in the table, else every
    group (grouped), else the `top` heaviest with mass."""
    tot = d.groupby("K")["mass"].sum().sort_values(ascending=False)
    want = keep.get(layer, []) + [k for k in keep.get("*", []) if k not in keep.get(layer, [])]
    if want:
        absent = [k for k in want if k not in tot.index]
        if absent:
            note("%s: label(s) %s not in the table", layer, absent)
        return [k for k in want if k in tot.index]
    if grouped:   # every group, in group order (no lumping)
        return sorted(int(k) for k in tot.index)
    return [int(k) for k in tot.index[:top] if tot[k] > 0]


def aggregate_profile(df, groups):
    """A profile or profile2d table (label level) -> group level per (layer, bin[, dbin]): mass and n_molecules
    summed; fraction = mass / the bin's labelled mass; per1k = 1000 * mass / bin_count; coverage and the bin columns
    kept. K = group K (groups.index), name = group, color = group colour, plus `members` ('K,K'), `background` and
    `groups` (the file). groups: a groups.Groups."""
    from cartoagent_lite.groups import UNGROUPED
    if "groups" in df.columns and df["groups"].notna().any():
        raise AxisProfileError("this profile table is already grouped (has a `groups` column)")
    names = {lid: dict(zip(g["K"].astype(int), g["name"].astype(str))) for lid, g in df.groupby("layer", sort=False)}
    keys = ["layer", "bin"] + (["dbin"] if "dbin" in df.columns else [])
    parts = []
    for lid, g in df.groupby("layer", sort=False):
        mp = groups.resolve(lid, names[lid])
        g = g.assign(group=g["K"].astype(int).map(lambda k: mp.get(int(k), UNGROUPED)))
        mem = {}
        for k, grp in sorted(mp.items()):
            mem.setdefault(grp, []).append(str(int(k)))
        carry = [c for c in BIN_KEEP if c in g.columns and c not in keys]
        agg = g.groupby(keys + ["group"], sort=False).agg(
            mass=("mass", "sum"), n_molecules=("n_molecules", "sum"), **{c: (c, "first") for c in carry})
        agg = agg.reset_index()
        lab = agg.groupby(keys)["mass"].transform("sum")
        bc = agg["bin_count"] if "bin_count" in agg.columns else np.nan
        with np.errstate(invalid="ignore", divide="ignore"):
            agg["fraction"] = np.where(lab > 0, agg["mass"] / lab, np.nan)
            agg["per1k"] = 1000.0 * agg["mass"] / bc
        agg["K"] = agg["group"].map(groups.index)
        agg["name"] = agg["group"]
        agg["color"] = agg["group"].map(groups.color)
        agg["members"] = agg["group"].map(lambda grp: ",".join(mem.get(grp, [])))
        agg["background"] = agg["group"].map(groups.is_background)
        parts.append(agg.drop(columns="group"))
    out = pd.concat(parts, ignore_index=True)
    out["groups"] = groups.source
    first = [c for c in (["layer", "bin", "s_start", "s_mid", "s_end", "dbin", "d_start", "d_mid", "d_end", "K",
                          "name", "color", "mass", "fraction", "per1k", "n_molecules", "coverage"]) if c in out.columns]
    out = out[first + [c for c in out.columns if c not in first]]
    return out.sort_values(keys + ["K"], kind="stable").reset_index(drop=True)


def breaks_shown(breaks, length):
    """The zone positions worth a line in a figure: those strictly inside the axis."""
    return [float(b) for b in breaks or () if 0 < float(b) < length - 1e-6]


def parse_keep(specs):
    """['K,K', 'LAYER:K,K', ..] -> {layer or '*': [K]}."""
    out = {}
    for spec in specs or []:
        layer, _, ks = str(spec).rpartition(":")
        try:
            vals = [int(k) for k in ks.split(",") if k.strip()]
        except ValueError:
            vals = []
        if not vals:
            raise AxisProfileError(f"--keep needs [LAYER:]K,K with integer K, got '{spec}'")
        out.setdefault(layer or "*", []).extend(v for v in vals if v not in out.get(layer or "*", []))
    return out


# ---------------------------------------------------------------- the plain figures

def draw_profile(prof, prefix, layers=None, keep=None, top=DEFAULT_TOP, smooth_bins=1, min_count=DEFAULT_MIN_COUNT,
                 breaks=(), stacked=False, value="fraction", label_mode="K:name", font_size=6.5, dpi=300,
                 note=_quiet):
    """One panel per layer: the shown labels along the axis (lines, or stacked areas), the other labels summed
    into a grey line; bins with fewer molecules than min_count are blank (grey band). No caption text in the
    figure. Returns (paths, info)."""
    import matplotlib
    matplotlib.use("Agg")
    from cartoagent_lite import figstyle as fs
    fs.style(font_size)
    prof = prof.copy()
    prof["K"] = prof["K"].astype(int)
    layers = list(layers or dict.fromkeys(prof["layer"]))
    keep = keep or {}
    n = len(layers)
    w, fh, gap = 70.0, 24.0, 7.0
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=fs.mm(w + 70, n * fh + (n - 1) * gap + 12))
    info = {"shown": {}, "value": value, "smooth": smooth_bins, "min_count": min_count, "stacked": stacked,
            "coverage": {}, "blank_bins": {}}
    for i, lay in enumerate(layers):
        d = prof[prof.layer == lay]
        y0 = 9 + (n - 1 - i) * (fh + gap)
        ax = fs.add_axes_mm(fig, 12, y0, w, fh)
        ks = choose_labels(d, lay, keep, top, note=note)
        info["shown"][lay] = ks
        bins = bin_frame(d)
        piv = d.pivot_table(index="bin", columns="K", values=value, aggfunc="sum").reindex(bins.index)
        first = d.drop_duplicates("K").set_index("K")
        series = [(k, piv[k].to_numpy(float) if k in piv.columns else np.zeros(len(bins)),
                   fs.label_text(k, first["name"].get(k), label_mode), first["color"].get(k, fs.MISSING_HEX))
                  for k in ks]
        rest = [k for k in piv.columns if k not in ks]
        if rest:
            series.append(("other", piv[rest].sum(axis=1, min_count=1).to_numpy(float),
                           f"other labels ({len(rest)})", fs.OTHER_COLOR))
        if not series:
            raise AxisProfileError(f"{lay}: nothing to draw (none of the labels asked for is in the table)")
        ok = bins["bin_count"].to_numpy(float) >= min_count
        ys = [display_values(v, ok, smooth_bins) for _, v, _, _ in series]
        cov = bins["coverage"].to_numpy(float)
        info["coverage"][lay] = (float(np.nanmin(cov[ok])), float(np.nanmax(cov[ok]))) if ok.any() else None
        info["blank_bins"][lay] = int((~ok).sum())
        if stacked:
            xe = np.c_[bins["s_start"].to_numpy(float), bins["s_end"].to_numpy(float)].ravel()
            ax.stackplot(xe, np.repeat(np.nan_to_num(np.vstack(ys)), 2, axis=1), colors=[c for *_, c in series],
                         lw=0.2, edgecolor="white", labels=[t for _, _, t, _ in series])
            if value == "fraction":
                ax.set_ylim(0, 1)
        else:
            x = bins["s_mid"].to_numpy(float)
            for v, (k, _, t, c) in zip(ys, series):
                ax.plot(x, v, color=c, lw=1.0 if k != "other" else 0.8, ls="-" if k != "other" else "--", label=t)
            ax.set_ylim(bottom=0)
        ax.set_xlim(float(bins["s_start"].min()), float(bins["s_end"].max()))
        for b in breaks:
            ax.axvline(b, color=fs.MUTED, lw=0.5, ls=(0, (3, 2)), zorder=0)
        for s0, s1 in zip(bins["s_start"][~ok], bins["s_end"][~ok]):
            ax.axvspan(s0, s1, color=fs.MASK_COLOR, lw=0, zorder=-1)
        ax.set_title(lay, loc="left")
        ax.set_ylabel(Y_LABELS[value] if n == 1 or i == n // 2 else "")
        if i == n - 1:
            ax.set_xlabel("position along the axis (µm)")
        ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), ncol=1 if len(series) <= 9 else 2)
    return fs.save_figure(fig, prefix, dpi=dpi), info


def draw_genes(genes, prefix, smooth_bins=1, min_count=DEFAULT_MIN_COUNT, breaks=(), font_size=6.5, dpi=300):
    """Gene curves along the axis, per 1000 molecules of the bin; no caption text in the figure. Returns paths."""
    import matplotlib
    matplotlib.use("Agg")
    from cartoagent_lite import figstyle as fs
    fs.style(font_size)
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=fs.mm(120, 40))
    ax = fs.add_axes_mm(fig, 12, 9, 70, 28)
    bins = genes.groupby("bin")[["s_start", "s_mid", "s_end", "bin_count"]].first().sort_index()
    ok = bins["bin_count"].to_numpy(float) >= min_count
    cmap = matplotlib.colormaps["tab10"]
    for i, name in enumerate(dict.fromkeys(genes["gene"])):
        v = genes[genes.gene == name].set_index("bin")["per1k"].reindex(bins.index).to_numpy(float)
        ax.plot(bins["s_mid"].to_numpy(float), display_values(v, ok, smooth_bins), color=cmap(i % 10), lw=1.0,
                label=name)
    ax.set_ylim(bottom=0)
    ax.set_xlim(float(bins["s_start"].min()), float(bins["s_end"].max()))
    for b in breaks:
        ax.axvline(b, color=fs.MUTED, lw=0.5, ls=(0, (3, 2)), zorder=0)
    for s0, s1 in zip(bins["s_start"][~ok], bins["s_end"][~ok]):
        ax.axvspan(s0, s1, color=fs.MASK_COLOR, lw=0, zorder=-1)
    ax.set_xlabel("position along the axis (µm)")
    ax.set_ylabel(Y_LABELS["per1k"])
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0))
    return fs.save_figure(fig, prefix, dpi=dpi)


def caption(info, axis, dmin, dmax, bin_um, hard, masks, dataset=None, names_note=None):
    """The caption of the profile figure (markdown, beside the image)."""
    lines = [f"**Labels along an axis.** Share of each label along an axis of {axis.length:.0f} µm drawn through "
             f"the tissue ({len(axis.coords)} vertices; position 0 is the first vertex), in bins of {bin_um:g} µm, "
             f"for the molecules from {dmin:g} to {dmax:g} µm of the axis (d > 0 left of the direction of travel "
             "as CartoScope shows the tissue)."]
    lines.append("Each molecule adds its count to its most probable label." if hard else
                 "Each molecule adds count × probability to each of its three most probable labels.")
    if masks:
        lines.append("Only molecules whose most probable label is one of "
                     + "; ".join(f"{m}: {', '.join(map(str, sorted(k)))}" for m, k in masks) + " are counted.")
    if info.get("smooth", 1) > 1:
        lines.append(f"Curves are a centred rolling mean over {info['smooth']} bins (display only).")
    lines.append(f"Bins with fewer than {info['min_count']:g} molecules are blank (grey band). The grey dashed line "
                 "sums the labels not drawn.")
    cov = [f"{lay} {c[0]:.0%}-{c[1]:.0%}" for lay, c in info.get("coverage", {}).items() if c]
    if cov:
        lines.append("Labelled share of the molecules per bin: " + "; ".join(cov) + ".")
    lines.append("One axis on one tissue section is one observation; the curves describe, they do not test.")
    if names_note:
        lines.append(names_note)
    if dataset:
        lines.append(f"Dataset: {dataset}.")
    return " ".join(lines)


def settings_text(dataset, layers, axis, dmin, dmax, bin_um, depth_bin, hard, masks, genes, breaks, rois, counts,
                  punkst=None, figure=None, box=None):
    """The settings file: the values used, one per line."""
    lines = [f"dataset: {dataset}", "layers: " + ", ".join(layers),
             f"axis: {axis.source}; {len(axis.coords)} vertices, length {axis.length:.1f} µm; vertices "
             + " ".join(f"{x:g},{y:g}" for x, y in axis.coords.round(3)),
             f"band: d from {dmin:g} to {dmax:g} µm ({SIGN_CONVENTION})",
             f"bin: {bin_um:g} µm" + (f"; depth bin: {depth_bin:g} µm" if depth_bin else ""),
             "weights: " + ("hard (count of the most probable label)" if hard else
                            "count x P over the three most probable labels"),
             "mask: " + ("; ".join(f"{m}:{','.join(map(str, sorted(k)))}" for m, k in masks) if masks else "none"),
             "genes: " + (",".join(genes) if genes else "none"),
             "zones: " + (",".join(f"{b:g}" for b in breaks) if breaks else "none"),
             "rois: " + (", ".join(map(str, rois)) if rois else "none"),
             f"read box (µm): {','.join(f'{v:g}' for v in box)}" if box else "read box: none",
             "molecules: " + ", ".join(f"{k} {v:,}" for k, v in counts.items()),
             f"punkst: {punkst}" if punkst else "punkst: not run"]
    if figure:
        lines.append(f"figure: value {figure['value']}; smooth {figure['smooth']} bins; blank below "
                     f"{figure['min_count']:g} molecules; " + ("stacked" if figure["stacked"] else "lines") + "; "
                     + "; ".join(f"{k}: {','.join(map(str, v))}" for k, v in figure["shown"].items()))
    lines += ["", "Only sums: a difference between positions is tested with the zone files (region_de.py), not "
              "read off the curves. The zone outlines are the band's; a mask is not part of them, and they are not "
              "cut to the ROIs."]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="axis_profile.py",
        description="How labels (programs, cell clusters) and genes change along an axis drawn through the tissue: "
                    "the molecules near the axis are read with punkst, placed along it and summed per bin. Writes "
                    "the profile tables, the axis and its band as files for a map, a plain figure with its caption "
                    "file, a settings file and, with --zones, one ROI file per zone for tests between zones.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--models", required=True, metavar="LAYER,LAYER",
                   help="the layers to profile: factor models, and CELLMODEL-cell for the clusters of segmented cells")
    ax = p.add_mutually_exclusive_group(required=True)
    ax.add_argument("--axis-file", metavar="FILE", help="GeoJSON with one LineString (the axis), in µm")
    ax.add_argument("--axis", metavar="X0,Y0,X1,Y1[,..]", help="the axis vertices in µm (position 0 is the first)")
    p.add_argument("--band", type=float, default=DEFAULT_BAND,
                   help=f"keep molecules within this distance of the axis, µm (default {DEFAULT_BAND:g})")
    p.add_argument("--depth-range", metavar="DMIN,DMAX",
                   help="keep DMIN <= d <= DMAX µm instead, d > 0 on the left of the direction of travel as "
                        "CartoScope shows the tissue (write --depth-range=-50,100 when DMIN is negative)")
    p.add_argument("--mask", action="append", default=[], metavar="LAYER:K,K",
                   help="keep only molecules whose most probable label of LAYER is one of K (repeatable)")
    p.add_argument("--bin", type=float, default=DEFAULT_BIN, help=f"bin width along the axis, µm (default "
                                                                  f"{DEFAULT_BIN:g})")
    p.add_argument("--depth-bin", type=float, help="also bin by the distance from the axis, µm (profile2d table)")
    p.add_argument("--hard", action="store_true", help="count each molecule for its most probable label only")
    p.add_argument("--genes", metavar="G,G", help="genes: counts per bin (a table and a figure)")
    p.add_argument("--zones", metavar="S0,S1,..", help="positions along the axis (µm; 'end' = its length): one ROI "
                                                       "file per zone between them")
    p.add_argument("--rois", nargs="+", default=[], metavar="FILE",
                   help="ROI files: keep only the molecules inside them")
    p.add_argument("--peak-min-count", type=float, default=100.0,
                   help="summary: the fraction peak looks only at bins with at least this many molecules (default "
                        "100)")
    f = p.add_argument_group("figure")
    f.add_argument("--keep", action="append", default=[], metavar="[LAYER:]K,K",
                   help="labels to draw (default: the --top heaviest of each layer)")
    f.add_argument("--top", type=int, default=DEFAULT_TOP, help=f"labels per layer (default {DEFAULT_TOP})")
    f.add_argument("--smooth", type=int, default=1, help="rolling mean over N bins, for display only (default 1)")
    f.add_argument("--min-count", type=float, default=DEFAULT_MIN_COUNT,
                   help=f"blank bins with fewer molecules (default {DEFAULT_MIN_COUNT:g})")
    f.add_argument("--stacked", action="store_true", help="stacked areas instead of lines")
    f.add_argument("--label-mode", choices=("K", "name", "K:name"), default="K:name")
    f.add_argument("--no-plot", action="store_true", help="no figure")
    f.add_argument("--font-size", type=float, default=6.5, help="font size in pt (default 6.5)")
    f.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--allow-partial-labels", action="store_true",
                   help="go on when most molecules came back without a label (say so in the report)")
    p.add_argument("--fill-cell-labels", action="store_true",
                   help="for a CELLMODEL-cell layer: read in Python the clusters of the cells that punkst returned "
                        "without one (slower)")
    p.add_argument("--out-dir", default="results/profile", metavar="DIR",
                   help="the results folder (default results/profile)")
    p.add_argument("--work", default="work", metavar="DIR", help="the working folder (default work)")
    p.add_argument("--name", default="axis", help="first part of the file names (default axis)")
    p.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                                                    "download, PATH, else the release build is downloaded)")
    return p


def _run(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    from cartoagent_lite.tables import write_tsv
    models = [m.strip() for m in args.models.split(",") if m.strip()]
    if not models or len(set(models)) != len(models):
        raise AxisProfileError("Give each layer once in --models, separated by commas.")
    coords = coords_from_file(args.axis_file) if args.axis_file else coords_from_text(args.axis)
    axis = Axis(coords, source=args.axis_file or "--axis", note=_note)
    if args.depth_range:
        dmin, dmax = parse_range(args.depth_range)
    else:
        if args.band <= 0:
            raise AxisProfileError("--band must be above 0.")
        dmin, dmax = -float(args.band), float(args.band)
    if args.bin <= 0 or (args.depth_bin is not None and args.depth_bin <= 0) or args.smooth < 1 or args.top < 1:
        raise AxisProfileError("--bin and --depth-bin must be above 0, --smooth and --top at least 1.")
    masks = parse_masks(args.mask)
    breaks = parse_breaks(args.zones, axis.length, "--zones") if args.zones else None
    genes = list(dict.fromkeys(g.strip() for g in str(args.genes or "").split(",") if g.strip()))
    keep = parse_keep(args.keep)
    rois = []
    for f in args.rois:
        from cartoagent_lite.region_counts import read_roi_features
        rois += [R.rings_of(feat["geometry"]) for _, feat in read_roi_features(f)]
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    load = models + [m for m, _ in masks if m not in models]
    layers, alias_ai = [], []
    for m in load:
        cm = C.cell_model(catalog, m)
        if not cm:
            C.decode_id(catalog, m)
        if m in models:
            layers.append(C.layer_of(catalog, m))
            if R.names_colours(catalog, cm or m)[1] == "alias_ai":
                alias_ai.append(m)
    band = axis.band_rings(dmin, dmax, note=_note)
    box = read_box(R.rings_bounds(band))
    regions = C.plan([], [("axis", box)])
    binary = pr.require(pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True)), ["export-pmtiles"])
    table = C.molecule_table(binary, catalog, load, regions, args.work, allow=args.allow_partial_labels,
                             note=_note, say=lambda m: print(m, flush=True), fill_cells=args.fill_cell_labels)
    if genes:
        have = set(table["gene"].astype(str))
        absent = [g for g in genes if g not in have]
        if absent:
            _note("no molecule of %s near the axis (is it on the panel?)", ", ".join(absent))
    rings = [r for rs in rois for r in rs]
    g, counts = select(table, axis, dmin, dmax, inside=(lambda x, y: R.inside_rings(rings, x, y)) if rois else None,
                       masks=masks)
    if g.empty:
        raise AxisProfileError("No molecule lies in the band: check the axis coordinates (µm), the band, the ROIs "
                               "and the mask.")
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = str(out / args.name)
    identity = {"sample": catalog.address.catalog_id, "dataset": catalog.address.catalog_id}
    edges = bin_edges(axis.length, args.bin)
    prof = profile_table(g, layers, edges, hard=args.hard, identity=identity, note=_note)
    summ = summary_table(g, [ly.id for ly in layers], prof, hard=args.hard, peak_min_count=args.peak_min_count)
    paths = [str(write_tsv(prof, f"{stem}.profile.tsv")), str(write_tsv(summ, f"{stem}.profile.summary.tsv"))]
    if args.depth_bin:
        paths.append(str(write_tsv(profile2d_table(g, layers, edges, depth_edges(dmin, dmax, args.depth_bin),
                                                   hard=args.hard, identity=identity, note=_note),
                                   f"{stem}.profile2d.tsv")))
    gt = genes_table(g, genes, edges) if genes else None
    if gt is not None:
        paths.append(str(write_tsv(gt, f"{stem}.profile.genes.tsv")))
    zoom = R.roi_zoom(catalog.data)
    cid = catalog.address.catalog_id
    ap = Path(f"{stem}.profile.axis.geojson")
    ap.write_text(json.dumps(axis.to_geojson(name=f"{args.name} axis", d_min=dmin, d_max=dmax, bin_um=args.bin),
                             indent=2) + "\n")
    paths += [str(ap), str(R.write_roi(f"{stem}.profile.band.geojson", band, f"{args.name}_band", catalog_id=cid,
                                       zoom=zoom, note=_note))]
    if breaks:
        zones, files = [], {}
        for i, (a, b) in enumerate(zip(breaks, breaks[1:]), start=1):
            zr = axis.band_rings(dmin, dmax, a, b, note=_note)
            name = f"zone{i:02d}"
            color = ZONE_COLORS[(i - 1) % len(ZONE_COLORS)]
            files[name] = R.write_roi(f"{stem}.{name}.geojson", zr, name, color, catalog_id=cid, zoom=zoom,
                                      note=_note, s_start=a, s_end=b, d_min=dmin, d_max=dmax)
            zones.append(R.Roi(name, zr, {"color": color, "s_start": a, "s_end": b, "d_min": dmin, "d_max": dmax}))
        coll = R.write_roi_collection(f"{stem}.zones.rois.geojson", zones, note=_note)
        rows = zone_rows([(z.name, z.props["s_start"], z.props["s_end"], R.rings_area(z.geom)) for z in zones], g,
                         dmin, dmax, files)
        paths += [str(coll)] + [str(v) for v in files.values()]
        paths.append(str(write_tsv(pd.DataFrame(rows, columns=ZONES_COLS), f"{stem}.zones.tsv")))
        if masks:
            _note("the zone files hold the band only: the mask (a rule per molecule) is not part of them")
    names_note = (f"The label names of {' and '.join(alias_ai)} come from the Dataset's alias_ai table: written by "
                  "an AI, not reviewed (draft names).") if alias_ai else None
    figure = None
    if not args.no_plot:
        figs, figure = draw_profile(prof, f"{stem}.profile", keep=keep, top=args.top, smooth_bins=args.smooth,
                                    min_count=args.min_count, breaks=breaks_shown(breaks, axis.length),
                                    stacked=args.stacked,
                                    label_mode=args.label_mode, font_size=args.font_size, dpi=args.dpi, note=_note)
        cap = Path(f"{stem}.profile.caption.md")
        cap.write_text(caption(figure, axis, dmin, dmax, args.bin, args.hard, masks, dataset, names_note) + "\n",
                       encoding="utf-8")
        paths += figs + [str(cap)]
        if gt is not None:
            paths += draw_genes(gt, f"{stem}.profile.genes", smooth_bins=args.smooth, min_count=args.min_count,
                                breaks=breaks_shown(breaks, axis.length), font_size=args.font_size, dpi=args.dpi)
            gcap = Path(f"{stem}.profile.genes.caption.md")
            gcap.write_text(f"**Genes along an axis.** Molecules of each gene per 1000 molecules of the bin, in bins "
                            f"of {args.bin:g} µm along an axis of {axis.length:.0f} µm, for the molecules from "
                            f"{dmin:g} to {dmax:g} µm of the axis. Bins with fewer than {args.min_count:g} molecules "
                            "are blank" + (f"; curves are a rolling mean over {args.smooth} bins" if args.smooth > 1
                                           else "") + f". Dataset: {dataset}.\n", encoding="utf-8")
            paths.append(str(gcap))
    st = Path(f"{stem}.profile.settings.txt")
    st.write_text(settings_text(dataset, models, axis, dmin, dmax, args.bin, args.depth_bin, args.hard, masks, genes,
                                breaks, args.rois, counts, binary, figure, box), encoding="utf-8")
    paths.append(str(st))
    print(f"profile along the axis: {axis.length:.1f} µm, {len(axis.coords)} vertices; d {dmin:g}..{dmax:g} µm; "
          f"bin {args.bin:g} µm; {'hard' if args.hard else 'weighted'}")
    print("  molecules: " + ", ".join(f"{k} {v:,}" for k, v in counts.items()))
    total = float(g["count"].sum())
    for ly in layers:
        sl = summ[summ.layer == ly.id]
        cov = float(sl["mass"].sum()) / total if total > 0 else float("nan")
        top = sl.nlargest(4, "mass")
        print(f"  {ly.id:<18} labelled {cov:.3f}; top: "
              + ", ".join(f"{r.K}:{r.name} {r.share:.1%} (s50 {r.s_q50:.0f})" for r in top.itertuples()))
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: axis_profile.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import composition as C
    from cartoagent_lite import dotplot as dp
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (AxisProfileError, C.CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:      # PunkstError, RegionsError, TilesError: one sentence each
        if type(e).__name__ not in ("PunkstError", "RegionsError", "TilesError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
