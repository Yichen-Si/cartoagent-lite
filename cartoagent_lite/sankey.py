#!/usr/bin/env python3
# Provenance: the alluvial drawing (spread_positions, band_path, alluvial_layout, alluvial, the group brackets) is
#   moved from seqscope/cartoagent cartoagent/plotting.py and the lumping and order of the nodes (lump_small,
#   order_nodes) from cartoagent/commands/sankey.py, MIT, at 5aa9141. Transform: adapt (lump_small and order_nodes
#   take the codes of the nodes that are not labels as arguments). The drawing has no outside source: it is
#   cartoagent's own (from miniagent). The Sankey of a crosstab table, its tables, the caption, the settings file and
#   the script are new. See PROVENANCE.tsv.
"""sankey — flows between the labels of two layers on the same molecules, drawn from a crosstab table.

    python3 cartoagent_lite/sankey.py TABLE.crosstab.tsv [--roi NAME ..] [--out-dir DIR]

The table is the one crosstab.py writes (or the installed command's `crosstab`): one row per region and pair of
labels, with the summed weight of the molecules that carry both (`joint`). For each region the figure has the labels
of layer A on the left and those of layer B on the right; the band between two labels is as wide as their joint
mass, and a node is as tall as its label's mass. Both columns are on one scale. With a cell layer, the rows for
molecules in no cell (K -1) and in a cell without a cluster (K -2) are nodes of their own on that side: both columns
then hold every molecule labelled in the other layer. Labels below --min-node of their column are one node, `other
labels`; labels below --min-label have no text. Nodes are ordered by mass in the first column, and in the second by
the mean place of the nodes their bands come from (fewer crossings; --order mass for largest first).

Results (plain files in --out-dir): <name>.<region>.sankey.{png,pdf} (no title and no caption text in the figure),
<name>.<region>.sankey.caption.md, <name>.sankey.tsv (the bands: roi layer_from K_from label_from layer_to K_to
label_to mass frac_of_from frac_of_to color_from color_to), <name>.sankey.nodes.tsv (roi layer column K label color
mass pct members; pct = mass / the column's total) and <name>.sankey.settings.txt. No punkst is needed.
Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

The flows describe; they are not tests.
"""

from __future__ import annotations

import argparse
import importlib.util
import re
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

UNLABELED_K, OTHER_K = -1, -2          # the installed command's nodes that are not labels
NO_CELL_K, NO_CLUSTER_K = -1, -2       # the crosstab table's rows for molecules with no cell cluster
LUMPED_K = -3                          # 'other labels' of this script (beside NO_CELL_K and NO_CLUSTER_K)
OUTSIDE = {NO_CELL_K: ("no cell", "#bdbdbd"), NO_CLUSTER_K: ("cell without a cluster", "#dedede")}
LUMPED = "other labels"
DEFAULT_MIN_NODE = 0.01
DEFAULT_MIN_LABEL = 0.01
WIDTH_MM, HEIGHT_MM = 70.0, 60.0
ORDERS = ("barycenter", "mass")
FLOW_COLS = ["roi", "layer_from", "K_from", "label_from", "layer_to", "K_to", "label_to", "mass", "frac_of_from",
             "frac_of_to", "color_from", "color_to"]
NODE_COLS = ["roi", "layer", "column", "K", "label", "color", "mass", "pct", "members"]


class SankeyError(ValueError):
    """A stop with one sentence for the user."""


# ---------------------------------------------------------------- the nodes

def lump_small(masses, min_node, keep=(UNLABELED_K,), other=OTHER_K):
    """{K: K or `other`}: labels below min_node of the column total go to `other`; the keys in `keep` stay."""
    tot = sum(masses.values())
    if not min_node or tot <= 0:
        return {k: k for k in masses}
    return {k: (k if (k in keep or m / tot >= min_node) else other) for k, m in masses.items()}


def order_nodes(res, how, group_k=None, tail=(OTHER_K, UNLABELED_K)):
    """Per column, the node K list top to bottom: the labels, then the keys of `tail` that are there, in that order
    (by default 'Other labels' then 'Unlabeled'). group_k (per column {K: group K}): 'groups' orders by group, then
    mass. 'mass': largest first. 'barycenter': the first column by mass, each later node at the mean place of the
    nodes its bands come from (fewer crossings)."""
    def end(ks):
        return [k for k in tail if k in ks]
    cols = []
    for ci, mass in enumerate(res["nodes"]):
        ks = [k for k in mass if k >= 0]
        if how == "groups" and group_k is not None:
            body = sorted(ks, key=lambda k: (group_k[ci].get(k, 1 << 30), -mass[k], k))
        elif how == "groups":
            body = sorted(ks)
        elif how == "mass" or ci == 0:
            body = sorted(ks, key=lambda k: -mass[k])
        else:
            prev = {k: i for i, k in enumerate(cols[-1])}
            f = res["flows"][ci - 1]

            def bary(k):
                w = [(prev[a], v) for (a, b), v in f.items() if b == k and a in prev]
                tw = sum(v for _, v in w)
                return (sum(p * v for p, v in w) / tw if tw else len(prev), -mass[k])
            body = sorted(ks, key=bary)
        cols.append(body + end(mass))
    return cols


# ---------------------------------------------------------------- the drawing (moved from cartoagent/plotting.py)

UNLABELED_COLOR = "#d9d9d9"   # 'Unlabeled' nodes of a Sankey (missing in that layer)
PT_TO_MM = 25.4 / 72


def spread_positions(ys, min_gap, lo=None, hi=None):
    """Move sorted label centres `ys` apart so neighbours are >= min_gap (least movement: a
    forward then a backward pass, clamped to [lo, hi] when given). Returns a new list."""
    ys = [float(y) for y in ys]
    n = len(ys)
    if n == 0:
        return ys
    out = list(ys)
    for i in range(1, n):
        out[i] = max(out[i], out[i - 1] + min_gap)
    if hi is not None and out[-1] > hi:
        out[-1] = hi
    for i in range(n - 2, -1, -1):
        out[i] = min(out[i], out[i + 1] - min_gap)
    if lo is not None and out[0] < lo:
        out[0] = lo
        for i in range(1, n):
            out[i] = max(out[i], out[i - 1] + min_gap)
    return out


def band_path(x0, x1, y0t, y0b, y1t, y1b, curvature=0.5):
    """Closed path of a smooth band from [y0t, y0b] at x0 to [y1t, y1b] at x1 (cubic Beziers)."""
    from matplotlib.path import Path as MPath
    c = curvature * (x1 - x0)
    verts = [(x0, y0t), (x0 + c, y0t), (x1 - c, y1t), (x1, y1t), (x1, y1b),
             (x1 - c, y1b), (x0 + c, y0b), (x0, y0b), (x0, y0t)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO,
             MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    return MPath(verts, codes)


def alluvial_layout(columns, flows, height, gap, small=None, small_gap=None, align="center"):
    """Node and band geometry (mm, y down) for `alluvial`.

    columns: [{'nodes': [{'key', 'mass', ...}] in top-to-bottom order}]; flows: [(col, key_from,
    key_to, mass)] between column col and col+1. Node heights are proportional to mass on one
    scale for all columns (the tallest column fills `height` minus its gaps; `small(col, node)` True
    -> a narrower `small_gap` after that node, so tiny nodes do not spread a column). Bands leave a node in
    the order of their targets and enter in the order of their sources. align: 'center' (a shorter column sits
    in the middle of `height`) or 'top' (every column starts at the top). Returns (nodes
    {(col, key): (y0, y1)}, bands [(col, key_from, key_to, mass, y0t, y0b, y1t, y1b)])."""
    small_gap = gap if small_gap is None else small_gap

    def gaps(ci, c):   # gap after each node but the last
        ns = c["nodes"]
        return [small_gap if (small and (small(ci, ns[i]) or small(ci, ns[i + 1]))) else gap
                for i in range(len(ns) - 1)] + [0.0]
    tot = [sum(n["mass"] for n in c["nodes"]) for c in columns]
    gp = [gaps(ci, c) for ci, c in enumerate(columns)]
    scale = min((height - sum(g)) / t for t, g in zip(tot, gp) if t > 0) if any(tot) else 1.0
    nodes, order = {}, {}
    for ci, c in enumerate(columns):
        used = tot[ci] * scale + sum(gp[ci])
        y = 0.0 if align == "top" else (height - used) / 2
        for i, n in enumerate(c["nodes"]):
            h = n["mass"] * scale
            nodes[(ci, n["key"])] = (y, y + h)
            order[(ci, n["key"])] = i
            y += h + gp[ci][i]
    out_off = {k: v[0] for k, v in nodes.items()}
    in_off = dict(out_off)
    fl = [f for f in flows if f[3] > 0 and (f[0], f[1]) in nodes and (f[0] + 1, f[2]) in nodes]
    bands = {}
    for f in sorted(fl, key=lambda f: (f[0], order[(f[0], f[1])], order[(f[0] + 1, f[2])])):
        ci, a, b, m = f
        h = m * scale
        y0 = out_off[(ci, a)]
        out_off[(ci, a)] += h
        bands[(ci, a, b)] = [y0, y0 + h]
    for f in sorted(fl, key=lambda f: (f[0], order[(f[0] + 1, f[2])], order[(f[0], f[1])])):
        ci, a, b, m = f
        h = m * scale
        y1 = in_off[(ci + 1, b)]
        in_off[(ci + 1, b)] += h
        bands[(ci, a, b)] += [y1, y1 + h]
    return nodes, [(ci, a, b, m, *bands[(ci, a, b)]) for ci, a, b, m in fl]


def alluvial(fig, columns, flows, x, y, width, height, node_w=2.6, gap=1.6, band_alpha=0.45,
             band_color="source", min_label=0.01, label_fontsize=None, title_fontsize=None,
             footers=None, label_gap=1.0, node_edge=None, footer_fontsize=None, label_weight="normal",
             brackets=None, align="center", small_gap=None, label_collide="spread", label_box=True):
    """node_edge: (colour, width in pt) outline of every node (default: a thin grey edge on near-white nodes only).
    brackets: per column a list of {'first', 'last' (node keys), 'label', 'color'}: a bracket beyond the node
    labels spanning the nodes first..last, with its label outside it (label groups, `sankey --group-headers`);
    drawn on the first and last columns only (inner columns would cross the bands).
    align: 'center' (default) or 'top' columns (alluvial_layout). gap: mm between nodes; small_gap: mm next to a
    node below min_label (default 0.35 x gap). label_collide: 'spread' (default: labels that would overlap move
    apart both ways, a leader line joins a moved label to its node) or 'down' (each label that would overlap the
    one above moves down only, no leader lines; labels may then end below the diagram: the footers move below
    the lowest label, and the geometry's 'label_bottom' says how far down, in mm, the labels reach, so the caller
    can leave that room under the axes). label_box False: middle-column labels keep their white halo
    but lose the pale box behind them.
    Draw an alluvial (Sankey) diagram into a new axes at (x, y) mm of size width x height mm.

    columns: [{'title': str, 'nodes': [{'key', 'label', 'color', 'mass', 'pct'}]}] (nodes in
    top-to-bottom order; 'pct' in [0, 1] is appended to the label, e.g. 'B cell 41%').
    flows: [(col, key_from, key_to, mass)]. Labels: left of the first column, right of the others
    (with a white halo over bands), spread apart so they never overlap (a thin leader line joins a
    moved label to its node); nodes below `min_label` of their column are not labelled.
    footers: per-column small text under the column (e.g. coverage). Returns (ax, geometry dict
    with node boxes {(col, key): (x0, x1, y0, y1)} in mm, y down)."""
    import matplotlib
    from matplotlib import patheffects
    from matplotlib.patches import PathPatch, Rectangle

    from cartoagent_lite import figstyle as fst
    fs = label_fontsize or matplotlib.rcParams["font.size"]
    ax = fst.add_axes_mm(fig, x, y, width, height)
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.set_axis_off()
    nc = len(columns)
    xs = [0.0] if nc == 1 else [i * (width - node_w) / (nc - 1) for i in range(nc)]
    nodes, bands = alluvial_layout(columns, flows, height, gap,
                                   small=lambda ci, n: n.get("pct") is None or n["pct"] < min_label,
                                   small_gap=0.35 * gap if small_gap is None else small_gap, align=align)
    colors = {(ci, n["key"]): n["color"] for ci, c in enumerate(columns) for n in c["nodes"]}
    for ci, a, b, m, y0t, y0b, y1t, y1b in bands:
        c = colors[(ci, a)] if band_color == "source" else colors[(ci + 1, b)] if band_color == "target" \
            else "#9e9e9e"
        ax.add_patch(PathPatch(band_path(xs[ci] + node_w, xs[ci + 1], y0t, y0b, y1t, y1b), facecolor=c,
                               edgecolor="none", alpha=band_alpha, lw=0, zorder=1))
    geom = {}
    halo = [patheffects.withStroke(linewidth=1.6, foreground="white")]
    line_h = fs * PT_TO_MM * 1.15
    texts = {}
    label_bottom = height   # the lowest label edge (mm, y down); below `height` only with label_collide 'down'
    for ci, c in enumerate(columns):
        labs = []
        for n in c["nodes"]:
            y0, y1 = nodes[(ci, n["key"])]
            ec, elw = (node_edge if node_edge else
                       (fst.swatch_edge(n["color"]) if n["color"] else "none", 0.3))
            ax.add_patch(Rectangle((xs[ci], y0), node_w, max(y1 - y0, 0.05), facecolor=n["color"],
                                   edgecolor=ec, lw=elw, zorder=3))
            geom[(ci, n["key"])] = (xs[ci], xs[ci] + node_w, y0, y1)
            if n.get("pct") is not None and n["pct"] >= min_label:
                labs.append(((y0 + y1) / 2, f"{n['label']} {100 * n['pct']:.0f}%"))
        if not labs:
            continue
        want = [yc for yc, _ in labs]
        if label_collide == "down":   # each label at its node, or just below the one above it
            got = []
            for yc in want:
                got.append(yc if not got else max(yc, got[-1] + line_h))
            label_bottom = max(label_bottom, got[-1] + line_h / 2)
        else:
            got = spread_positions(want, line_h, lo=line_h / 2 - 1.0, hi=height - line_h / 2 + 0.6)
        left = ci == 0 and nc > 1
        xt = xs[ci] - label_gap if left else xs[ci] + node_w + label_gap
        inner = not (left or ci == nc - 1)   # a middle column: its labels lie over the bands leaving it
        for (yc, txt), yl in zip(labs, got):
            if abs(yl - yc) > 0.3 and label_collide != "down":
                xa = xs[ci] if left else xs[ci] + node_w
                xm = xt + (0.6 if left else -0.6) * label_gap
                ax.plot([xa, xm], [yc, yl], color=fst.MUTED, lw=0.3, zorder=4)
            texts.setdefault(ci, []).append(
                ax.text(xt, yl, txt, ha="right" if left else "left", va="center", fontsize=fs, color=fst.INK,
                        fontweight=label_weight, zorder=5, path_effects=halo if inner else None,
                        # a pale backing, so the text reads on a dark or busy band (the band still shows through)
                        bbox={"facecolor": "white", "alpha": 0.72, "edgecolor": "none", "pad": 0.5}
                        if inner and label_box else None))
    if brackets:
        _alluvial_brackets(fig, ax, brackets, texts, nodes, xs, node_w, label_gap, fs)
    tfs = title_fontsize or matplotlib.rcParams["axes.titlesize"]
    for ci, c in enumerate(columns):
        xa = xs[ci] + node_w / 2
        if c.get("title"):
            ax.text(xa, -2.0, c["title"], ha="center", va="bottom", fontsize=tfs, fontweight="bold", clip_on=False)
        if footers and footers[ci]:
            ax.text(xa, label_bottom + 2.2, footers[ci], ha="center", va="top",
                    fontsize=footer_fontsize if footer_fontsize else fs - 0.5, color=fst.MUTED,
                    clip_on=False)
    return ax, {"nodes": geom, "x": xs, "node_w": node_w, "width": width, "height": height,
                "label_bottom": label_bottom}


BRACKET_TICK = 0.8   # mm: the bracket's end ticks, pointing back at the nodes
BRACKET_GAP = 1.2    # mm between the node labels and the bracket


def _alluvial_brackets(fig, ax, brackets, texts, nodes, xs, node_w, label_gap, fsize):
    """Group brackets of `alluvial` on the first and last columns: a vertical line beyond the labels from the
    top of the first node to the bottom of the last, end ticks toward the nodes, the label outside."""
    from cartoagent_lite import figstyle as fst
    nc = len(xs)
    r = fst.renderer(fig)
    inv = ax.transData.inverted()
    for ci in sorted({0, nc - 1}):
        items = brackets[ci] if ci < len(brackets) else None
        if not items:
            continue
        left = ci == 0 and nc > 1
        ext = [inv.transform(t.get_window_extent(r)) for t in texts.get(ci, [])]
        if left:
            edge = min([e[:, 0].min() for e in ext] + [xs[ci] - label_gap]) - BRACKET_GAP
        else:
            edge = max([e[:, 0].max() for e in ext] + [xs[ci] + node_w + label_gap]) + BRACKET_GAP
        tick = BRACKET_TICK if left else -BRACKET_TICK
        for b in items:
            if (ci, b["first"]) not in nodes or (ci, b["last"]) not in nodes:
                continue
            y0, y1 = nodes[(ci, b["first"])][0], nodes[(ci, b["last"])][1]
            ax.plot([edge + tick, edge, edge, edge + tick], [y0, y0, y1, y1], color=b.get("color") or fst.MUTED,
                    lw=0.6, solid_capstyle="butt", clip_on=False, zorder=4)
            if b.get("label"):
                ax.text(edge - tick, (y0 + y1) / 2, b["label"], ha="right" if left else "left", va="center",
                        fontsize=fsize, fontweight="bold", color=fst.INK, clip_on=False, zorder=5)


# ---------------------------------------------------------------- the Sankey of a crosstab table

def from_crosstab(d, min_node=DEFAULT_MIN_NODE):
    """The Sankey of one region's rows of a crosstab table: {nodes: [{K: mass}, {K: mass}], flows: [{(K_a, K_b):
    mass}], members: [{K: K or LUMPED_K}] x 2, total}. Rows with K < 0 (molecules with no cell cluster) are nodes of
    their own; labels below min_node of their column are one node LUMPED_K."""
    ka, kb, j = d["K_a"].astype(int).to_numpy(), d["K_b"].astype(int).to_numpy(), d["joint"].to_numpy(dtype=float)
    ok = np.isfinite(j) & (j > 0)
    ka, kb, j = ka[ok], kb[ok], j[ok]
    raw = [{}, {}]
    for a, b, v in zip(ka, kb, j):
        raw[0][int(a)] = raw[0].get(int(a), 0.0) + float(v)
        raw[1][int(b)] = raw[1].get(int(b), 0.0) + float(v)
    members = [lump_small(m, min_node, keep=(NO_CELL_K, NO_CLUSTER_K), other=LUMPED_K) for m in raw]
    nodes = []
    for m, lut in zip(raw, members):
        out = {}
        for k, v in m.items():
            out[lut[k]] = out.get(lut[k], 0.0) + v
        nodes.append(out)
    flows = {}
    for a, b, v in zip(ka, kb, j):
        key = (members[0][int(a)], members[1][int(b)])
        flows[key] = flows.get(key, 0.0) + float(v)
    return {"nodes": nodes, "flows": [flows], "members": members, "total": float(j.sum())}


def tables(d, res, order, label_mode="name"):
    """(bands, nodes) DataFrames of one region (FLOW_COLS, NODE_COLS)."""
    from cartoagent_lite import figstyle as fs
    roi = str(d["roi"].iloc[0])
    lays = [str(d["layer_a"].iloc[0]), str(d["layer_b"].iloc[0])]
    info = []
    for side in ("a", "b"):
        names = dict(zip(d[f"K_{side}"].astype(int), d[f"name_{side}"].astype(str)))
        colors = dict(zip(d[f"K_{side}"].astype(int), d[f"color_{side}"])) if f"color_{side}" in d.columns else {}
        info.append((names, colors))

    def label(k, names):
        if k == LUMPED_K:
            return LUMPED
        if k < 0:
            return OUTSIDE.get(k, (names.get(k, str(k)), None))[0]
        return fs.label_text(k, names.get(k), label_mode)

    def color(k, colors):
        if k == LUMPED_K:
            return fs.OTHER_COLOR
        if k < 0:
            return OUTSIDE.get(k, (None, fs.MISSING_HEX))[1]
        c = colors.get(k)
        return c if isinstance(c, str) and c.startswith("#") else fs.MISSING_HEX

    rows, look = [], {}
    tot = res["total"]
    for ci, (mass, (names, colors)) in enumerate(zip(res["nodes"], info)):
        mem = {}
        for k, t in res["members"][ci].items():
            mem.setdefault(t, []).append(k)
        for k in order[ci]:
            lab, col = label(k, names), color(k, colors)
            look[(ci, k)] = (lab, col, mass[k])
            rows.append({"roi": roi, "layer": lays[ci], "column": ci, "K": k, "label": lab, "color": col,
                         "mass": mass[k], "pct": mass[k] / tot if tot else np.nan,
                         "members": ",".join(str(x) for x in sorted(mem.get(k, []))) if k == LUMPED_K else ""})
    nodes = pd.DataFrame(rows, columns=NODE_COLS)
    pos = [{k: i for i, k in enumerate(o)} for o in order]
    frows = []
    for (a, b), v in sorted(res["flows"][0].items(), key=lambda kv: (pos[0].get(kv[0][0], 99), pos[1].get(kv[0][1], 99))):
        la, ca, ma = look[(0, a)]
        lb, cb, mb = look[(1, b)]
        frows.append({"roi": roi, "layer_from": lays[0], "K_from": a, "label_from": la, "layer_to": lays[1], "K_to": b,
                      "label_to": lb, "mass": v, "frac_of_from": v / ma if ma else np.nan,
                      "frac_of_to": v / mb if mb else np.nan, "color_from": ca, "color_to": cb})
    return pd.DataFrame(frows, columns=FLOW_COLS), nodes


def draw(nodes, flows, prefix, titles, min_label=DEFAULT_MIN_LABEL, band_color="source", width=WIDTH_MM,
         height=HEIGHT_MM, font_size=None, dpi=300):
    """The figure of one region: two columns of nodes and the bands between them, the column titles above them, no
    title and no caption text. Writes <prefix>.png and .pdf; returns (paths, geometry)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from cartoagent_lite import figstyle as fst
    fs_ = font_size or fst.FONT_SIZE
    fst.style(fs_)
    cols = []
    for ci, g in nodes.groupby("column", sort=True):
        cols.append({"title": titles[ci], "nodes": [
            {"key": int(r.K), "label": r.label, "color": r.color, "mass": float(r.mass), "pct": float(r.pct)}
            for r in g.itertuples()]})
    fl = [(0, int(r.K_from), int(r.K_to), float(r.mass)) for r in flows.itertuples()]
    char = 0.52 * fs_ * PT_TO_MM

    def side(ci):
        shown = [len(f"{n['label']} 100%") for n in cols[ci]["nodes"] if n["pct"] >= min_label]
        return max(shown + [len(titles[ci]) // 2, 6]) * char + 3

    left_w, right_w = side(0), side(1)
    tline = (fs_ + 0.5) * PT_TO_MM * 1.25
    top, bottom = 2.5 + tline, 3.0
    W, H = left_w + width + right_w, bottom + height + top
    fig = plt.figure(figsize=fst.mm(W, H))
    _, geom = alluvial(fig, cols, fl, left_w, bottom, width, height, band_color=band_color, min_label=min_label,
                        label_fontsize=fs_, title_fontsize=fs_ + 0.5)
    paths = fst.save_figure(fig, str(prefix), dpi=dpi, formats=("png", "pdf"))
    geom.update(width_mm=round(W, 1), height_mm=round(H, 1))
    return paths, geom


def caption(d, res, nodes, weights=None, dataset=None, min_node=DEFAULT_MIN_NODE, min_label=DEFAULT_MIN_LABEL,
            source=None):
    """The caption of one region's figure, plain text."""
    roi, la, lb = str(d["roi"].iloc[0]), str(d["layer_a"].iloc[0]), str(d["layer_b"].iloc[0])
    outside = sorted({int(k) for k in d["K_a"].astype(int) if k < 0} | {int(k) for k in d["K_b"].astype(int) if k < 0},
                     reverse=True)
    cell_side = la if (d["K_a"].astype(int) < 0).any() else lb
    other_side = lb if cell_side == la else la
    cov = float(d["both_coverage"].iloc[0]) if "both_coverage" in d.columns and len(d) else float("nan")
    text = (f"Flows between the labels of {la} (left) and {lb} (right) on the molecules of {roi}"
            + (f" of {dataset}" if dataset else "") + f", from the crosstab table{f' {source}' if source else ''}. A "
            "band is as wide as the molecules that carry both labels, and a node as tall as its label's molecules; "
            "both columns are on one scale" + (f" ({weights})" if weights else "") + ". ")
    if outside:
        text += (f"Both columns hold the {res['total']:,.0f} molecules that have a label of {other_side}. On the side "
                 f"of {cell_side}, 'no cell' are those outside every cell"
                 + (" and 'cell without a cluster' those in a cell that has no cluster" if NO_CLUSTER_K in outside
                    else "") + ". ")
    else:
        text += (f"Both columns hold the {res['total']:,.0f} molecules labelled in both layers"
                 + (f" ({100 * cov:.1f} % of the region's molecules)" if np.isfinite(cov) else "") + ". ")
    lumped = nodes[nodes["K"] == LUMPED_K]
    counts = ", ".join(f"{len(r.members.split(','))} of {r.layer}" for r in lumped.itertuples())
    text += (f"Labels below {100 * min_node:g} % of their column are one grey node, 'other labels'"
             + (f" ({counts})" if counts else "")
             + f"; nodes below {100 * min_label:g} % have no text. The percentages are shares of the column. The left "
             "column is ordered by size; each node on the right sits near the nodes its bands come from. The flows "
             "describe one region of one Sample; they are not tests.")
    return text


def _weights(table_path):
    """The weights line of the crosstab's settings file beside the table, or None."""
    st = Path(re.sub(r"\.tsv$", "", str(table_path)) + ".settings.txt")
    if not st.is_file():
        return None
    for line in st.read_text(encoding="utf-8").splitlines():
        if line.startswith("weights: "):
            w = line[len("weights: "):].split(";")[0].strip()
            return w + ")" * max(0, w.count("(") - w.count(")"))     # the cut may leave a bracket open
    return None


def _parser():
    p = argparse.ArgumentParser(
        prog="sankey.py",
        description="Flows between the labels of two layers, drawn from a crosstab table (crosstab.py, or the "
                    "installed command's crosstab): per region the labels of layer A on the left, those of layer B "
                    "on the right, a band as wide as the molecules that carry both. Writes the figure of each region "
                    "with its caption file, the tables of the bands and the nodes, and a settings file. No punkst "
                    "is needed.")
    p.add_argument("table", metavar="TABLE.crosstab.tsv", help="the crosstab table")
    p.add_argument("--roi", action="append", default=[], metavar="NAME",
                   help="the region to draw (repeatable; default: every region of the table)")
    p.add_argument("--min-node", type=float, default=DEFAULT_MIN_NODE,
                   help=f"labels below this share of their column are one node 'other labels' (default "
                        f"{DEFAULT_MIN_NODE}; 0 = every label)")
    p.add_argument("--min-label", type=float, default=DEFAULT_MIN_LABEL,
                   help=f"nodes below this share of their column have no text (default {DEFAULT_MIN_LABEL})")
    p.add_argument("--order", choices=ORDERS, default="barycenter",
                   help="order of the right column: barycenter (near the nodes its bands come from; default) or "
                        "mass (largest first)")
    p.add_argument("--label-mode", choices=("K", "name", "K:name"), default="name",
                   help="node labels (default name)")
    p.add_argument("--band-color", choices=("source", "target", "grey"), default="source",
                   help="band colour: of the left node (default), of the right node, or grey")
    p.add_argument("--titles", metavar="A,B", help="column titles (default: the layer ids)")
    p.add_argument("--width", type=float, default=WIDTH_MM, help=f"diagram width in mm without the labels (default "
                                                                 f"{WIDTH_MM:g})")
    p.add_argument("--height", type=float, default=HEIGHT_MM, help=f"diagram height in mm (default {HEIGHT_MM:g})")
    p.add_argument("--font-size", type=float, default=6.5, help="font size in pt (default 6.5)")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--dataset", metavar="ADDRESS", help="the Dataset's address, only to name it in the caption")
    p.add_argument("--out-dir", default="results/sankey", metavar="DIR",
                   help="the results folder (default results/sankey)")
    p.add_argument("--name", help="first part of the file names (default: the table's name)")
    return p


def _run(args):
    from cartoagent_lite.tables import read_tsv, write_tsv
    if not 0 <= args.min_node < 1 or not 0 <= args.min_label <= 1 or args.width <= 0 or args.height <= 0 \
            or args.font_size <= 0:
        raise SankeyError("--min-node and --min-label must be shares from 0 to 1, and --width, --height and "
                          "--font-size above 0.")
    path = Path(args.table)
    if not path.is_file():
        raise SankeyError(f"The crosstab table {args.table} was not found.")
    ct = read_tsv(path)
    need = {"roi", "layer_a", "K_a", "name_a", "layer_b", "K_b", "name_b", "joint"}
    if not need <= set(ct.columns):
        raise SankeyError(f"{args.table} is not a crosstab table: it lacks "
                          f"{', '.join(sorted(need - set(ct.columns)))}.")
    ct["roi"] = ct["roi"].astype(str)
    rois = list(dict.fromkeys(ct["roi"]))
    if args.roi:
        bad = [r for r in args.roi if r not in rois]
        if bad:
            raise SankeyError(f"The table has no region {bad[0]}; it has {', '.join(rois)}.")
        rois = list(args.roi)
    titles = [t.strip() for t in args.titles.split(",")] if args.titles else None
    if titles and len(titles) != 2:
        raise SankeyError("--titles takes two titles, A,B.")
    weights = _weights(path)
    name = args.name or re.sub(r"(\.crosstab)?\.tsv$", "", path.name)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    all_flows, all_nodes, paths, lines = [], [], [], []
    for roi in rois:
        d = ct[ct["roi"] == roi]
        if len({*d["layer_a"].astype(str)}) != 1 or len({*d["layer_b"].astype(str)}) != 1:
            raise SankeyError(f"The rows of {roi} hold more than one pair of layers; give a table of one pair.")
        res = from_crosstab(d, args.min_node)
        if not res["total"] > 0:
            print(f"note: {roi}: no molecule carries a label of both layers; no figure", file=sys.stderr)
            continue
        order = order_nodes(res, args.order, tail=(LUMPED_K, NO_CELL_K, NO_CLUSTER_K))
        flows, nodes = tables(d, res, order, args.label_mode)
        all_flows.append(flows)
        all_nodes.append(nodes)
        pre = out / f"{name}.{_safe(roi)}.sankey"
        figs, geom = draw(nodes, flows, pre, titles or [str(d["layer_a"].iloc[0]), str(d["layer_b"].iloc[0])],
                          min_label=args.min_label, band_color=args.band_color, width=args.width, height=args.height,
                          font_size=args.font_size, dpi=args.dpi)
        cap = Path(f"{pre}.caption.md")
        cap.write_text(caption(d, res, nodes, weights, args.dataset, args.min_node, args.min_label, path.name)
                       + "\n", encoding="utf-8")
        paths += figs + [str(cap)]
        print(f"{roi}: {res['total']:,.0f} molecules in the flows")
        for ci in (0, 1):
            g = nodes[nodes["column"] == ci]
            print(f"  {g['layer'].iloc[0]:<20} " + ", ".join(f"{r.label} {100 * r.pct:.0f}%" for r in g.itertuples()
                                                            if r.pct >= args.min_label))
        lines.append(f"region {roi}: {res['total']:,.1f} molecules in the flows; nodes "
                     f"{len(nodes[nodes.column == 0])} + {len(nodes[nodes.column == 1])}; figure "
                     f"{geom['width_mm']} x {geom['height_mm']} mm")
    if not all_nodes:
        raise SankeyError("No region of the table has a molecule labelled in both layers.")
    tabs = [str(write_tsv(pd.concat(all_flows, ignore_index=True), out / f"{name}.sankey.tsv")),
            str(write_tsv(pd.concat(all_nodes, ignore_index=True), out / f"{name}.sankey.nodes.tsv"))]
    st = out / f"{name}.sankey.settings.txt"
    st.write_text("\n".join([f"crosstab table: {path}",
                              f"weights: {weights or 'as in the crosstab table (its settings file was not found)'}",
                              f"other labels: labels below {args.min_node:g} of their column (--min-node)",
                              f"node text: nodes from {args.min_label:g} of their column (--min-label)",
                              f"order: first column by mass; second column {args.order}",
                              f"band colour: {args.band_color}; diagram {args.width:g} x {args.height:g} mm"]
                             + lines + ["", "The flows describe; they are not tests."]) + "\n", encoding="utf-8")
    for p_ in tabs + paths + [str(st)]:
        print(p_)
    return 0


def _safe(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)) or "region"


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: sankey.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except SankeyError as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
