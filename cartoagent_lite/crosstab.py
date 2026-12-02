#!/usr/bin/env python3
# Provenance: the joint mass of two layers (joint_matrix), the crosstab table (crosstab) and its colour columns
#   (add_colors) are moved from seqscope/cartoagent cartoagent/summaries.py and cartoagent/commands/crosstab.py, the
#   agreement of the two layers (agreement) from cartoagent/stats.py (table_agreement) and the choice of the rows
#   and columns to draw (select, matrix) from cartoagent/commands/plot.py (crosstab_select, crosstab_matrix), MIT,
#   at 345257e. Transform: adapt (errors are CrosstabError, notes go to a `note` callback, a layer is
#   composition.Layer). The rows for molecules in no cell, the summary, the plain heatmap, its caption, the settings
#   file and the script are new. See PROVENANCE.tsv.
"""crosstab — two layers on the same molecules: which label of layer A goes with which label of layer B.

    python3 cartoagent_lite/crosstab.py --dataset ADDRESS --a LAYER --b LAYER \
        --rois FILE [FILE ..] [--box NAME=xmin,ymin,xmax,ymax ..] [--out-dir DIR] [--work DIR]

A layer is a model decoded per pixel (a factor model; the pixel layer of a cell model) or `<cell model>-cell`, the
clusters of segmented cells (each molecule takes the cluster of its cell). The molecules inside each region are
read with punkst, with both layers on every molecule (composition.molecule_table).

Table <name>.crosstab.tsv, one row per region and pair of labels (the labels with mass in the region):
roi layer_a K_a name_a layer_b K_b name_b joint expected log2oe frac_of_a frac_of_b log10p total both_coverage
color_a color_b. The numbers are those of cartoagent's `crosstab`:
- joint = the summed weight of the molecules labelled in both layers: count x P_a x P_b over the up to three most
  probable labels of each layer (--hard: count, for the most probable label of each);
- expected = row sum x column sum / total; log2oe = log2((joint + 0.5) / (expected + 0.5));
- frac_of_a = joint / row sum; frac_of_b = joint / column sum; total = the sum of joint;
- both_coverage = the share of the region's molecules labelled in both layers;
- log10p is empty: the test is punkst's and is run by the installed command only.

With a `-cell` layer, the molecules that have a label of the other layer but none of the cell layer follow as rows
of their own (K = -1 `no cell`: outside every cell; K = -2 `cell without a cluster`: in a cell that has no cluster):
joint = their summed weight by the other layer's label; on the cell layer's side the share is within that row; on
the other side it is the share of ALL the region's molecules of that label (so it says how much of a factor lies
outside cells); expected and log2oe are empty, and these rows are not part of total, of the shares of the other
rows or of the agreement.

--groups GROUPS.tsv merges the labels of both layers into label groups first (groups.py has the file's form): the
table then has one row per pair of groups (K = the group's number, name and colour the group's), with the columns
groups, members_a, members_b (the layer's own K in each group), background_a and background_b.

Other results (plain files in --out-dir): <name>.crosstab.summary.tsv (per region: molecules, the shares labelled in
both, in no cell and in a cell without a cluster, and the agreement of the two layers, NMI and ARI),
<name>.<region>.crosstab.{png,pdf} (a heatmap, no caption text in it), <name>.<region>.crosstab.caption.md and
<name>.crosstab.settings.txt (the values used). Working files (punkst's tables) go to --work.
Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

The numbers describe; none is a test. Molecules of one region are not independent observations.
"""

from __future__ import annotations

import argparse
import importlib.util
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

    from cartoagent_lite import composition as C
    CompositionError = C.CompositionError
else:                                  # the script stops in main(); keep the module importable
    CompositionError = ValueError

PSEUDO = 0.5                      # log2oe pseudocount
CROSSTAB_COLS = ["roi", "layer_a", "K_a", "name_a", "layer_b", "K_b", "name_b", "joint", "expected",
                 "log2oe", "frac_of_a", "frac_of_b", "log10p"]
SUMMARY_COLS = ["roi", "layer_a", "layer_b", "molecules", "labelled_in_both", "no_cell", "cell_without_cluster",
                "nmi", "ari"]
MISSING_HEX = "#808080"
NO_CELL_K, NO_CLUSTER_K = -1, -2
OUTSIDE = {NO_CELL_K: ("no cell", "#bdbdbd"), NO_CLUSTER_K: ("cell without a cluster", "#dedede")}
VALUES = ("frac_of_a", "frac_of_b", "log2oe")
DEFAULT_MIN_SHARE = 0.005     # a label below this share of the joint mass is not drawn (the table keeps it)
DEFAULT_MIN_CELL = 5.0        # log2oe is drawn only where joint or expected reaches this
DEFAULT_VLIM = 4.0            # colour limit of log2oe
CELL_MM = 3.2
FONT_SIZE = 6.5
ANNOT_MAX_CELLS = 600         # values are printed in the cells up to this many cells
DEFAULTS_NOTE = ("The drawing defaults (--min-share 0.005, log2oe drawn from 5 molecules and limited to +-4) are "
                 "cartoagent's and were chosen on one kidney study; they change only the figure. The 60 µm margin "
                 "around a region for reading cells fits cells of ordinary size.")


class CrosstabError(CompositionError):
    """A stop with one sentence for the user."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


# ---------------------------------------------------------------- the sums

def joint_matrix(df, a, b, na, nb, hard=False):
    """(na x nb) joint mass of the layers with column prefixes a and b: the sum over molecules of count * P_a(k) *
    P_b(l) over the label slots of both (hard: count for K1_a x K1_b). Only molecules labelled in both count."""
    J = np.zeros(na * nb)
    sb = C.slots(df, b, hard)
    for ka, wa in C.slots(df, a, hard):
        for kb, wb in sb:
            ok = (ka >= 0) & (kb >= 0)
            if not ok.any():
                continue
            # w_a * w_b / count = count * P_a * P_b (hard: count)
            cnt = df["count"].to_numpy(dtype=float)[ok]
            J += np.bincount(ka[ok] * nb + kb[ok], weights=wa[ok] * wb[ok] / cnt, minlength=na * nb)
    return J.reshape(na, nb)


def block(J, roi, la, lb, names_a, names_b, total_cov, identity=None):
    """The rows of one region from its joint matrix: the labels with mass in each layer, every pair of them."""
    rs, cs, tot = J.sum(1), J.sum(0), J.sum()
    ia, ib = np.nonzero(rs > 0)[0], np.nonzero(cs > 0)[0]
    KA, KB = np.repeat(ia, len(ib)), np.tile(ib, len(ia))
    joint = J[KA, KB]
    exp = rs[KA] * cs[KB] / tot if tot > 0 else np.zeros(len(KA))
    return pd.DataFrame({
        "roi": roi, "layer_a": la, "K_a": KA, "name_a": [names_a(k) for k in KA],
        "layer_b": lb, "K_b": KB, "name_b": [names_b(k) for k in KB], "joint": joint,
        "expected": exp, "log2oe": np.log2((joint + PSEUDO) / (exp + PSEUDO)),
        "frac_of_a": joint / rs[KA], "frac_of_b": joint / cs[KB], "log10p": np.nan,
        "total": tot, "both_coverage": total_cov, **(identity or {})})


def crosstab(table, la, lb, hard=False, identity=None, note=_quiet):
    """Long crosstab table (CROSSTAB_COLS + total both_coverage + the `identity` columns) of a molecule table
    (columns count, roi, <layer>_K1 ..) for the layers la and lb (id, n_labels, names). log10p is empty. Rows: every
    (K_a, K_b) with K_a among the labels of A with mass in the region and K_b likewise."""
    for ly in (la, lb):
        if f"{ly.id}_K1" not in table.columns:
            raise CrosstabError(f"molecule table has no columns for layer '{ly.id}'")
    if la.id == lb.id:
        raise CrosstabError("--a and --b must be different layers")
    na = C.n_labels(la, [k for k, _ in C.slots(table, la.id)], note)
    nb = C.n_labels(lb, [k for k, _ in C.slots(table, lb.id)], note)
    nam_a, nam_b = la.names or {}, lb.names or {}
    names_a = [nam_a.get(k, str(k)) for k in range(na)]
    names_b = [nam_b.get(k, str(k)) for k in range(nb)]
    out = []
    for roi_name, g in table.groupby("roi", sort=False, observed=True):
        J = joint_matrix(g, la.id, lb.id, na, nb, hard)
        both = (g[f"{la.id}_K1"].to_numpy() >= 0) & (g[f"{lb.id}_K1"].to_numpy() >= 0)
        cnt = g["count"].to_numpy(dtype=float)
        out.append(block(J, roi_name, la.id, lb.id, names_a.__getitem__, names_b.__getitem__,
                         cnt[both].sum() / cnt.sum() if cnt.sum() else np.nan, identity))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=CROSSTAB_COLS)


def add_colors(ct, colors_a, colors_b):
    """color_a / color_b columns from {K: '#rrggbb'} (grey when a label has none; the rows of OUTSIDE their own)."""
    ca = {**colors_a, **{k: v[1] for k, v in OUTSIDE.items()}}
    cb = {**colors_b, **{k: v[1] for k, v in OUTSIDE.items()}}
    ct["color_a"] = [ca.get(int(k), MISSING_HEX) for k in ct["K_a"]]
    ct["color_b"] = [cb.get(int(k), MISSING_HEX) for k in ct["K_b"]]
    return ct


def agreement(table):
    """{'nmi', 'ari', 'n'} of a contingency table (rows = labels of A, columns = labels of B, cells = counts or
    weighted counts of the items labelled in both; zero rows and columns are ignored).

    nmi: normalized mutual information, 2 I(A;B) / (H(A) + H(B)), 0 = independent, 1 = one labelling determines the
    other. ari: adjusted Rand index from the table (Hubert and Arabie 1985), with x (x - 1) / 2 pairs for a cell of
    x; 0 = chance, 1 = the same partition. With fractional cells (weighted joints) the pair counts are the same
    formula on real numbers, so ARI is then an approximation; use hard labels for a strict ARI. Both are NaN when a
    side has a single label or the table is empty. Descriptive: no test, no p-value."""
    J = np.asarray(table, np.float64)
    J = J[J.sum(axis=1) > 0][:, J.sum(axis=0) > 0] if J.size else J
    n = float(J.sum()) if J.size else 0.0
    if n <= 0 or min(J.shape) < 2:
        return {"nmi": math.nan, "ari": math.nan, "n": n}
    pa, pb, pj = J.sum(axis=1) / n, J.sum(axis=0) / n, J / n
    nz = pj > 0
    mi = float((pj[nz] * np.log(pj[nz] / np.outer(pa, pb)[nz])).sum())
    ha, hb = float(-(pa * np.log(pa)).sum()), float(-(pb * np.log(pb)).sum())

    def c2(x):
        return float((x * (x - 1) / 2).sum())

    sij, sa, sb = c2(J), c2(J.sum(axis=1)), c2(J.sum(axis=0))
    exp = sa * sb / (n * (n - 1) / 2) if n > 1 else math.nan
    mx = (sa + sb) / 2
    return {"nmi": max(0.0, 2 * mi / (ha + hb)) if ha + hb > 0 else math.nan,
            "ari": (sij - exp) / (mx - exp) if n > 1 and mx != exp else math.nan, "n": n}


def joint_table(ct):
    """The K_a x K_b joint matrix (DataFrame) of one region's rows, the rows of OUTSIDE left out."""
    d = ct[(ct["K_a"].astype(int) >= 0) & (ct["K_b"].astype(int) >= 0)]
    return d.pivot_table(index="K_a", columns="K_b", values="joint", aggfunc="sum", fill_value=0.0)


# ---------------------------------------------------------------- molecules with no cell cluster

def outside_rows(g, roi, la, lb, cell_side, total, both_cov, hard=False):
    """The rows of one region for the molecules that have a label of the other layer but none of the cell layer
    (module doc): K = NO_CELL_K for molecules in no cell, NO_CLUSTER_K for molecules in a cell without a cluster.
    cell_side: 'a' or 'b', the side of the '-cell' layer. Returns (rows, {no_cell, cell_without_cluster}: their
    shares of the region's molecules)."""
    cl, ol = (la, lb) if cell_side == "a" else (lb, la)
    other = "b" if cell_side == "a" else "a"
    inc = C.in_cell(g)
    unlabelled = g[f"{cl.id}_K1"].to_numpy() < 0
    cnt = g["count"].to_numpy(dtype=float)
    n = C.n_labels(ol, [k for k, _ in C.slots(g, ol.id)])
    names = ol.names or {}

    def mass(sub):
        m = np.zeros(n)
        for k, w in C.slots(sub, ol.id, hard):
            ok = k >= 0
            m += np.bincount(k[ok], weights=w[ok], minlength=n)
        return m

    whole = mass(g)
    shares, rows = {}, []
    for code, mask, key in ((NO_CELL_K, unlabelled & ~inc, "no_cell"),
                            (NO_CLUSTER_K, unlabelled & inc, "cell_without_cluster")):
        shares[key] = float(cnt[mask].sum() / cnt.sum()) if cnt.sum() else math.nan
        m = mass(g[mask]) if mask.any() else np.zeros(n)
        ks = np.nonzero(m > 0)[0]
        if not len(ks):
            continue
        t = pd.DataFrame({
            "roi": roi, "layer_a": la.id, "K_a": 0, "name_a": "", "layer_b": lb.id, "K_b": 0, "name_b": "",
            "joint": m[ks], "expected": np.nan, "log2oe": np.nan, "frac_of_a": np.nan, "frac_of_b": np.nan,
            "log10p": np.nan, "total": total, "both_coverage": both_cov})
        t[f"K_{cell_side}"], t[f"name_{cell_side}"] = code, OUTSIDE[code][0]
        t[f"K_{other}"], t[f"name_{other}"] = ks, [names.get(int(k), str(k)) for k in ks]
        t[f"frac_of_{cell_side}"] = m[ks] / m.sum()
        t[f"frac_of_{other}"] = m[ks] / whole[ks]
        rows.append(t)
    return rows, shares


def with_outside(table, la, lb, cell_sides=(), hard=False, note=_quiet):
    """(crosstab table with the rows of outside_rows after each region's rows, summary table SUMMARY_COLS).
    cell_sides: the sides ('a', 'b') whose layer is a '-cell' layer; none: the plain crosstab."""
    ct = crosstab(table, la, lb, hard=hard, note=note)
    parts, summ = [], []
    for roi, g in table.groupby("roi", sort=False, observed=True):
        d = ct[ct["roi"] == roi]
        tot = float(d["total"].iloc[0]) if len(d) else 0.0
        cov = float(d["both_coverage"].iloc[0]) if len(d) else math.nan
        parts.append(d)
        shares = {"no_cell": math.nan, "cell_without_cluster": math.nan}
        for side in cell_sides[:1]:          # two cell layers at once: only the first gets its rows
            rows, shares = outside_rows(g, roi, la, lb, side, tot, cov, hard)
            parts += rows
        agree = agreement(joint_table(d).to_numpy()) if len(d) else {"nmi": math.nan, "ari": math.nan}
        summ.append({"roi": roi, "layer_a": la.id, "layer_b": lb.id, "molecules": float(g["count"].sum()),
                     "labelled_in_both": cov, **shares, "nmi": agree["nmi"], "ari": agree["ari"]})
    out = pd.concat(parts, ignore_index=True) if parts else ct
    for c in ("K_a", "K_b"):
        out[c] = out[c].astype(int)
    return out, pd.DataFrame(summ, columns=SUMMARY_COLS)


# ---------------------------------------------------------------- what the figure shows

def select(d, min_share=DEFAULT_MIN_SHARE, top_rows=None, top_cols=None, rows_k=None, cols_k=None):
    """Rows (K_a) and columns (K_b) of one (roi, layer_a, layer_b) block to show. Returns (joint K_a x K_b
    DataFrame, rows Series K -> mass, cols Series, dropped {rows, cols, row_mass_share, col_mass_share}): rows and
    columns with at least `min_share` of the joint mass, heaviest first, capped by top_rows / top_cols; rows_k /
    cols_k (explicit lists, in this order; absent labels skipped) replace that rule on their axis."""
    joint = d.pivot_table(index="K_a", columns="K_b", values="joint", aggfunc="sum", fill_value=0.0)
    total = joint.to_numpy().sum()
    rs, cs = joint.sum(axis=1), joint.sum(axis=0)
    rows = rs[rs >= min_share * total].sort_values(ascending=False)
    cols = cs[cs >= min_share * total].sort_values(ascending=False)
    if top_rows:
        rows = rows.head(top_rows)
    if top_cols:
        cols = cols.head(top_cols)
    if rows_k:
        rows = rs.reindex([k for k in rows_k if k in rs.index])
    if cols_k:
        cols = cs.reindex([k for k in cols_k if k in cs.index])
    dropped = {"rows": sorted(int(k) for k in rs.index if k not in rows.index),
               "cols": sorted(int(k) for k in cs.index if k not in cols.index)}
    dropped["row_mass_share"] = float(rs.drop(rows.index).sum() / total) if total else 0.0
    dropped["col_mass_share"] = float(cs.drop(cols.index).sum() / total) if total else 0.0
    return joint, rows, cols, dropped


def matrix(d, value, min_share=DEFAULT_MIN_SHARE, top_rows=None, top_cols=None, min_cell=DEFAULT_MIN_CELL,
           rows_k=None, cols_k=None):
    """Pivot one (roi, layer_a, layer_b) block. Returns (values, joint, dropped) with rows K_a and columns K_b,
    after dropping light rows/columns; log2oe cells below min_cell are NaN. rows_k / cols_k: explicit label lists
    (in this order; labels absent from the block are skipped) that replace the selection on that axis."""
    joint, rows, cols, dropped = select(d, min_share, top_rows, top_cols, rows_k, cols_k)
    val = d.pivot_table(index="K_a", columns="K_b", values=value, aggfunc="sum", fill_value=np.nan)
    val = val.reindex(index=rows.index, columns=cols.index)
    j = joint.reindex(index=rows.index, columns=cols.index).fillna(0.0)
    if value == "log2oe":
        ex = d.pivot_table(index="K_a", columns="K_b", values="expected", aggfunc="sum", fill_value=0.0)
        ex = ex.reindex(index=rows.index, columns=cols.index).fillna(0.0)
        val = val.where((j >= min_cell) | (ex >= min_cell))
    else:
        val = val.fillna(0.0)
    return val, j, dropped


def diagonal_order(joint):
    """(row positions, column positions) of a joint matrix: rows heaviest first, each column under the row that
    holds most of it (heavier columns first within a row)."""
    j = np.asarray(joint, dtype=float)
    rows = list(np.argsort(-j.sum(axis=1), kind="stable"))
    pos = {r: i for i, r in enumerate(rows)}
    best = j.argmax(axis=0) if j.size else np.zeros(0, int)
    cols = sorted(range(j.shape[1]), key=lambda c: (pos[int(best[c])], -j[best[c], c], c))
    return rows, cols


# ---------------------------------------------------------------- the figure

def draw_heatmap(ct, prefix, value="frac_of_a", min_share=DEFAULT_MIN_SHARE, min_cell=DEFAULT_MIN_CELL,
                 vlim=DEFAULT_VLIM, label_mode="K:name", font_size=FONT_SIZE, cell_mm=CELL_MM, dpi=300):
    """The heatmap of one region's crosstab rows: layer A in rows, layer B in columns, rows heaviest first and
    each column under its heaviest row, the labels' colours beside them, values x 100 in the cells (shares) or the
    log2 ratio. The rows of OUTSIDE (no cell, cell without a cluster) come last, after a gap. No title and no
    caption text in the figure. Writes <prefix>.png and .pdf; returns (paths, info)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    from cartoagent_lite import figstyle as fs
    if value not in VALUES:
        raise CrosstabError(f"The heatmap shows {', '.join(VALUES[:-1])} or {VALUES[-1]}, not {value}.")
    fs.style(font_size)
    ct = ct.copy()
    ct["K_a"], ct["K_b"] = ct["K_a"].astype(int), ct["K_b"].astype(int)
    d = ct[(ct["K_a"] >= 0) & (ct["K_b"] >= 0)]
    if not len(d) or not float(d["joint"].sum()) > 0:
        raise CrosstabError("No molecule of this region is labelled in both layers, so there is nothing to draw.")
    val, joint, dropped = matrix(d, value, min_share, min_cell=min_cell)
    ro, co = diagonal_order(joint.to_numpy())
    rk, ck = [int(joint.index[i]) for i in ro], [int(joint.columns[j]) for j in co]
    v = val.to_numpy(dtype=float)[np.ix_(ro, co)]
    out = ct[(ct["K_a"] < 0) | (ct["K_b"] < 0)]
    out_rows = sorted((int(k) for k in out.loc[out["K_a"] < 0, "K_a"].unique()), reverse=True)   # -1 before -2
    out_cols = sorted((int(k) for k in out.loc[out["K_b"] < 0, "K_b"].unique()), reverse=True)

    def outside(axis_k, own, other, keys):
        m = np.full((len(axis_k), len(keys)), np.nan)
        for i, code in enumerate(axis_k):
            s = out[out[own] == code].set_index(other)[value]
            m[i] = [s.get(k, 0.0 if value != "log2oe" else np.nan) for k in keys]
        return m

    vr = outside(out_rows, "K_a", "K_b", ck)             # extra rows under the block
    vc = outside(out_cols, "K_b", "K_a", rk).T           # extra columns right of the block
    na, nb = dict(zip(ct.K_a, ct.name_a.astype(str))), dict(zip(ct.K_b, ct.name_b.astype(str)))
    ca = dict(zip(ct.K_a, ct["color_a"])) if "color_a" in ct.columns else {}
    cb = dict(zip(ct.K_b, ct["color_b"])) if "color_b" in ct.columns else {}

    def lab(k, names):
        return names.get(k, "") if k < 0 else fs.label_text(k, names.get(k), label_mode)

    rl, cl = [lab(k, na) for k in rk + out_rows], [lab(k, nb) for k in ck + out_cols]
    log = value == "log2oe"
    cmap = fs.cmap(fs.DIV_CMAP if log else "Blues")
    vmin, vmax = (-vlim, vlim) if log else (0.0, 1.0)
    char = 0.5 * font_size * 0.3528 * 1.05                       # mm per character, roughly
    lab_w = max([len(s) for s in rl] + [4]) * char + 2
    lab_h = max([len(s) for s in cl] + [4]) * char + 2
    strip, gap, sep = 1.6, 0.6, 1.5
    mw, mh = len(ck) * cell_mm, len(rk) * cell_mm
    ew, eh = len(out_cols) * cell_mm, len(out_rows) * cell_mm
    W = lab_w + strip + gap + mw + (sep + ew if ew else 0) + 4 + 26
    H = 6 + (eh + sep if eh else 0) + mh + gap + strip + lab_h + 2
    fig = plt.figure(figsize=fs.mm(W, H))

    def axes(x, y, w, h):
        return fig.add_axes([x / W, y / H, w / W, h / H])

    x0, y0 = lab_w + strip + gap, 6 + (eh + sep if eh else 0)
    small = max(font_size - 1.5, 4)
    im = None
    n_cells = v.size + vr.size + vc.size

    def panel(x, y, vals, rows_k, cols_k, row_labels, col_labels, rcol, ccol):
        nonlocal im
        nr, nc = vals.shape
        ax = axes(x, y, nc * cell_mm, nr * cell_mm)
        im = ax.imshow(np.ma.masked_invalid(vals), cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto",
                       extent=(0, nc, nr, 0), interpolation="none")
        if n_cells <= ANNOT_MAX_CELLS:
            for i in range(nr):
                for j in range(nc):
                    x_ = vals[i, j]
                    if np.isfinite(x_) and (abs(x_) >= 1.0 if log else x_ >= 0.1):
                        rgba = cmap(im.norm(x_))
                        dark = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2] < 0.5
                        ax.text(j + 0.5, i + 0.5, f"{x_:.1f}" if log else f"{100 * x_:.0f}", ha="center",
                                va="center", fontsize=small, color="white" if dark else fs.INK)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        if row_labels is not None:
            rs = axes(lab_w, y, strip, nr * cell_mm)
            for k, c in enumerate(rcol):
                rs.add_patch(Rectangle((0, k), 1, 1, color=c, lw=0))
            rs.set_xlim(0, 1)
            rs.set_ylim(nr, 0)
            rs.set_yticks(np.arange(nr) + 0.5, row_labels)
            rs.set_xticks([])
            rs.tick_params(axis="y", length=0, pad=1.5)
            for sp in rs.spines.values():
                sp.set_visible(False)
        if col_labels is not None:
            cs = axes(x, y + nr * cell_mm + gap, nc * cell_mm, strip)
            for k, c in enumerate(ccol):
                cs.add_patch(Rectangle((k, 0), 1, 1, color=c, lw=0))
            cs.set_xlim(0, nc)
            cs.set_ylim(0, 1)
            cs.set_xticks(np.arange(nc) + 0.5, col_labels, rotation=90)
            cs.set_yticks([])
            cs.xaxis.tick_top()
            cs.tick_params(axis="x", length=0, pad=1.5)
            for sp in cs.spines.values():
                sp.set_visible(False)
        return ax

    colr = [ca.get(k, MISSING_HEX) for k in rk + out_rows]
    colc = [cb.get(k, MISSING_HEX) for k in ck + out_cols]
    main = panel(x0, y0, v, rk, ck, rl[:len(rk)], cl[:len(ck)], colr[:len(rk)], colc[:len(ck)])
    if eh:
        panel(x0, 6, vr, out_rows, ck, rl[len(rk):], None, colr[len(rk):], None)
    if ew:
        panel(x0 + mw + sep, y0, vc, rk, out_cols, None, cl[len(ck):], None, colc[len(ck):])
    la, lb = str(ct["layer_a"].iloc[0]), str(ct["layer_b"].iloc[0])
    fig.text((lab_w - 1.5) / W, (y0 + mh + gap + strip + 1) / H, la, ha="right", va="bottom", fontsize=font_size,
             fontweight="bold")
    fig.text((x0 + mw / 2) / W, 2.0 / H, lb, ha="center", va="bottom", fontsize=font_size, fontweight="bold")
    h = min(16.0, max(8.0, len(rk) * cell_mm * 0.6))
    cax = axes(x0 + mw + (sep + ew if ew else 0) + 4, y0 + mh - h, 1.8, h)
    cbar = fig.colorbar(im, cax=cax)
    cbar.outline.set_linewidth(0.4)
    cbar.ax.tick_params(width=0.4, length=1.5)
    title = {"frac_of_a": "share of row", "frac_of_b": "share of column", "log2oe": "log2 obs/exp"}[value]
    cax.set_title(title, loc="left", fontsize=max(font_size - 0.5, 5), fontweight="normal", pad=3)
    del main
    paths = fs.save_figure(fig, str(prefix), dpi=dpi, formats=("png", "pdf"))
    return paths, {"rows": rk, "cols": ck, "outside_rows": [int(k) for k in out_rows],
                   "outside_cols": [int(k) for k in out_cols], "dropped": dropped, "value": value,
                   "width_mm": round(W, 1), "height_mm": round(H, 1)}


def caption(ct, summ, info, hard, min_share, dataset=None, names_note=None):
    """The caption of one region's heatmap, plain text."""
    roi, la, lb = str(ct["roi"].iloc[0]), str(ct["layer_a"].iloc[0]), str(ct["layer_b"].iloc[0])
    s = summ[summ["roi"].astype(str) == roi].iloc[0]
    weight = ("each molecule counted once, for its most probable label in each layer" if hard else
              "each molecule shared among its up to three most probable labels of each layer by their probabilities")
    what = {"frac_of_a": "the share of the row's molecules that carry the column's label (x 100, shown from 10; "
                         "each row adds up to 100)",
            "frac_of_b": "the share of the column's molecules that carry the row's label (x 100, shown from 10; "
                         "each column adds up to 100)",
            "log2oe": "log2 of the observed mass over the mass expected if the two layers were independent (with "
                      "0.5 added to both; shown where either reaches 5 molecules, numbers from 1 in size)"}
    text = (f"{la} (rows) against {lb} (columns) on the molecules of {roi}"
            + (f" of {dataset}" if dataset else "") + f" labelled in both layers ({100 * s.labelled_in_both:.1f} % of "
            f"its {s.molecules:,.0f} molecules), {weight}. A cell is {what[info['value']]}. Rows are ordered by "
            "mass, heaviest first; each column sits under the row that holds most of it. Labels below "
            f"{100 * min_share:g} % of the mass are not drawn"
            + (f" ({len(info['dropped']['rows'])} rows with {100 * info['dropped']['row_mass_share']:.1f} % and "
               f"{len(info['dropped']['cols'])} columns with {100 * info['dropped']['col_mass_share']:.1f} % of the "
               "mass)" if info["dropped"]["rows"] or info["dropped"]["cols"] else "")
            + ". The strips show each label's colour.")
    extra = info["outside_rows"] or info["outside_cols"]
    if extra:
        side = "rows" if info["outside_rows"] else "columns"
        own = "frac_of_a" if info["outside_rows"] else "frac_of_b"
        text += (f" The {side} set apart are molecules with no cell cluster: in no cell "
                 f"({100 * s.no_cell:.1f} % of the region's molecules)"
                 + (f", or in a cell that has no cluster ({100 * s.cell_without_cluster:.1f} %)"
                    if NO_CLUSTER_K in extra else "") + ". "
                 + ("Their cells show how these molecules divide among the labels of the other layer."
                    if info["value"] == own else
                    "Their cells show the share of all the region's molecules of that label that lie there."
                    if info["value"] != "log2oe" else "They have no expected mass and stay empty."))
    if np.isfinite(s.nmi):
        text += (f" Agreement of the two layers over the molecules labelled in both: NMI {s.nmi:.3f}, ARI "
                 f"{s.ari:.3f} (0 = unrelated, 1 = the same partition).")
    text += " The numbers describe one region of one Sample; none is a test."
    if names_note:
        text += " " + names_note
    return text


def settings_text(dataset, la, lb, regions, hard, table, summ, value, min_share, punkst=None, extra=()):
    """The settings file: the values used, one per line (`extra`: more lines, such as the groups)."""
    lines = [f"dataset: {dataset}",
             f"layer A (rows): {la.id} ({la.n_labels} labels)",
             f"layer B (columns): {lb.id} ({lb.n_labels} labels)",
             "weights: " + ("hard (count, for the most probable label K1 of each layer)" if hard else
                            "weighted (count x P_a x P_b over the up to three most probable labels of each layer; "
                            "the default, as in cartoagent's crosstab)"),
             f"log2oe pseudocount: {PSEUDO:g}",
             "log10p: not computed (punkst's test is run by the installed command only)",
             f"punkst: {punkst}" if punkst else "punkst: not run"] + list(extra)
    for name, feats in regions:
        ex = table.attrs.get("exports", {}).get(name)
        lab = table.attrs.get("labelled", {}).get(name, {})
        lines.append(f"region {name}: {len(feats)} outline(s); molecule table {ex}; labelled share "
                     + (", ".join(f"{m} {v:.4f}" for m, v in lab.items() if v is not None) or "none read"))
        lines += C.cell_lines(table, name)
    for r in summ.itertuples():
        lines.append(f"region {r.roi}: {r.molecules:,.0f} molecules; labelled in both {r.labelled_in_both:.4f}"
                     + (f"; in no cell {r.no_cell:.4f}; in a cell without a cluster {r.cell_without_cluster:.4f}"
                        if np.isfinite(r.no_cell) else "")
                     + (f"; NMI {r.nmi:.4f}; ARI {r.ari:.4f}" if np.isfinite(r.nmi) else ""))
    lines += [f"heatmap value: {value}",
              f"heatmap: labels with at least {min_share:g} of the joint mass (--min-share); the table holds every "
              "label",
              "",
              DEFAULTS_NOTE,
              "NMI and ARI are computed from the joint table of the molecules labelled in both layers; with weighted "
              "counts ARI is an approximation (use --hard for the usual ARI). The numbers describe; none is a test."]
    return "\n".join(lines) + "\n"


def write_results(ct, summ, table, out_dir, name, la, lb, regions, dataset, hard=False, value="frac_of_a",
                  min_share=DEFAULT_MIN_SHARE, draw=True, label_mode="K:name", font_size=FONT_SIZE, cell_mm=CELL_MM,
                  dpi=300, punkst=None, names_note=None, note=_quiet, extra_settings=()):
    """Write the result files into out_dir; returns their paths in order."""
    from cartoagent_lite.tables import write_tsv
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{name}.crosstab"
    paths = [str(write_tsv(ct, f"{stem}.tsv")), str(write_tsv(summ, f"{stem}.summary.tsv"))]
    if draw:
        for roi in dict.fromkeys(ct["roi"].astype(str)):
            d = ct[ct["roi"].astype(str) == roi]
            pre = out / f"{name}.{C._safe(roi)}.crosstab"
            try:
                figs, info = draw_heatmap(d, pre, value=value, min_share=min_share, label_mode=label_mode,
                                          font_size=font_size, cell_mm=cell_mm, dpi=dpi)
            except CrosstabError as e:
                note("%s: %s", roi, e)
                continue
            cap = Path(f"{pre}.caption.md")
            cap.write_text(caption(d, summ, info, hard, min_share, dataset, names_note) + "\n", encoding="utf-8")
            paths += figs + [str(cap)]
    st = Path(f"{stem}.settings.txt")
    st.write_text(settings_text(dataset, la, lb, regions, hard, table, summ, value, min_share, punkst,
                                extra_settings), encoding="utf-8")
    paths.append(str(st))
    return paths


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="crosstab.py",
        description="Two layers on the same molecules: which label of layer A goes with which label of layer B, "
                    "inside each ROI or box of a deployed Dataset. A layer is a model decoded per pixel or "
                    "CELLMODEL-cell (the clusters of segmented cells). The molecules are read with punkst. Writes "
                    "the table, a summary with the agreement of the two layers, a heatmap per region with its "
                    "caption file, and a settings file.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--a", required=True, metavar="LAYER", help="the row layer, for example CELLMODEL-cell")
    p.add_argument("--b", required=True, metavar="LAYER", help="the column layer, for example a factor model")
    p.add_argument("--rois", nargs="+", default=[], metavar="FILE",
                   help="ROI files (CartoScope GeoJSON, µm); every ROI is one region, named by its title")
    p.add_argument("--box", action="append", default=[], metavar="NAME=xmin,ymin,xmax,ymax",
                   help="a box in µm as one more region (repeatable), for example a control region")
    p.add_argument("--hard", action="store_true",
                   help="count each molecule once, for its most probable label in each layer (default: weighted "
                        "by the probabilities of its up to three most probable labels)")
    p.add_argument("--value", choices=VALUES, default="frac_of_a",
                   help="what the heatmap shows: frac_of_a (share of each row; default), frac_of_b (share of each "
                        "column) or log2oe (log2 observed / expected)")
    p.add_argument("--min-share", type=float, default=DEFAULT_MIN_SHARE,
                   help=f"a label below this share of the joint mass is not drawn (default {DEFAULT_MIN_SHARE})")
    p.add_argument("--groups", metavar="GROUPS.tsv",
                   help="merge the labels of both layers into label groups first (a groups table; groups.py checks "
                        "one)")
    p.add_argument("--label-mode", choices=("K", "name", "K:name"), default=None,
                   help="labels on the heatmap (default K:name; name with --groups)")
    p.add_argument("--no-plot", action="store_true", help="no figure")
    p.add_argument("--allow-partial-labels", action="store_true",
                   help="go on when most molecules of a region came back without a label (say so in the report)")
    p.add_argument("--fill-cell-labels", action="store_true",
                   help="for a CELLMODEL-cell layer: read in Python the clusters of the cells that punkst returned "
                        "without one (slower)")
    p.add_argument("--font-size", type=float, default=FONT_SIZE, help=f"font size in pt (default {FONT_SIZE})")
    p.add_argument("--cell-mm", type=float, default=CELL_MM, help=f"heatmap cell size in mm (default {CELL_MM})")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--out-dir", default="results/crosstab", metavar="DIR",
                   help="the results folder (default results/crosstab)")
    p.add_argument("--work", default="work", metavar="DIR", help="the working folder (default work)")
    p.add_argument("--name", help="first part of the file names (default <layer A>_x_<layer B>)")
    p.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                                                    "download, PATH, else the release build is downloaded)")
    return p


def _run(args):
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    if not 0 <= args.min_share <= 1 or args.font_size <= 0 or args.cell_mm <= 0:
        raise CrosstabError("--min-share must be between 0 and 1, and --font-size and --cell-mm above 0.")
    a, b = args.a.strip(), args.b.strip()
    if a == b:
        raise CrosstabError("Give two different layers in --a and --b.")
    regions = C.plan(args.rois, [C.parse_box(x) for x in args.box])
    groups = None
    if args.groups:
        from cartoagent_lite import groups as G
        groups = G.load_groups(args.groups, note=_note)
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    layers, alias_ai, cell_sides = [], [], []
    for side, m in (("a", a), ("b", b)):
        cm = C.cell_model(catalog, m)
        if cm:
            cell_sides.append(side)
        else:
            C.decode_id(catalog, m)
        layers.append(C.layer_of(catalog, m))
        if R.names_colours(catalog, cm or m)[1] == "alias_ai":
            alias_ai.append(m)
    la, lb = layers
    binary = pr.require(pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True)), ["export-pmtiles"])
    table = C.molecule_table(binary, catalog, [a, b], regions, args.work, allow=args.allow_partial_labels,
                             note=_note, say=lambda m: print(m, flush=True), fill_cells=args.fill_cell_labels)
    for r in table.attrs["empty"]:
        _note("region %s holds no molecule of this Dataset: no rows for it", r)
    names_note = (f"The names of {' and '.join(alias_ai)} come from the Dataset's alias_ai table: written by an "
                  "AI, not reviewed (draft names).") if alias_ai else None
    extra, maps = [], None
    if groups is not None:
        table, (la, lb), maps = G.remap(table, [la, lb], groups)
        extra = G.settings_lines(groups, maps)
        names_note = (f"The labels are merged into the groups of {Path(args.groups).name}; the settings file lists "
                      "the labels of each group." + (" " + names_note if names_note else ""))
    ct, summ = with_outside(table, la, lb, tuple(cell_sides), hard=args.hard, note=_note)
    ct = add_colors(ct, la.colors, lb.colors)
    if groups is not None:
        ct = G.annotate_crosstab(ct, groups, maps)
    name = args.name or f"{C._safe(a)}_x_{C._safe(b)}" + ("_groups" if groups is not None else "")
    paths = write_results(ct, summ, table, args.out_dir, name, la, lb, regions, dataset, hard=args.hard,
                          value=args.value, min_share=args.min_share, draw=not args.no_plot,
                          label_mode=args.label_mode or ("name" if groups is not None else "K:name"),
                          font_size=args.font_size, cell_mm=args.cell_mm, dpi=args.dpi, punkst=binary,
                          names_note=names_note, note=_note, extra_settings=extra)
    print(f"crosstab {a} x {b} ({'hard: most probable label only' if args.hard else 'weighted over the three most probable labels'})")
    for r in summ.itertuples():
        d = ct[(ct["roi"] == r.roi) & (ct["K_a"] >= 0) & (ct["K_b"] >= 0)].nlargest(3, "joint")
        print(f"  {str(r.roi):<14} {r.molecules:>10,.0f} molecules, labelled in both {r.labelled_in_both:.3f}"
              + (f", no cell {r.no_cell:.3f}, cell without a cluster {r.cell_without_cluster:.3f}"
                 if np.isfinite(r.no_cell) else "")
              + (f", NMI {r.nmi:.3f} ARI {r.ari:.3f}" if np.isfinite(r.nmi) else "") + "; top: "
              + ", ".join(f"({int(t.K_a)}:{t.name_a}, {int(t.K_b)}:{t.name_b}) {t.joint:.1f}"
                          for t in d.itertuples()))
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: crosstab.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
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
    except (CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:      # PunkstError, RegionsError, TilesError: one sentence each
        if type(e).__name__ not in ("PunkstError", "RegionsError", "TilesError", "GroupsError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
