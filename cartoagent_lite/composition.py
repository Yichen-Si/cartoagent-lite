#!/usr/bin/env python3
# Provenance: the weights of a molecule (slots), the composition table and its one-line summary are moved from
#   seqscope/cartoagent cartoagent/summaries.py (slots, composition, composition_summary), and the choice of the
#   bar segments from cartoagent/commands/plot.py (composition_bars), MIT, at 4c064bee. Transform: adapt (errors
#   are CompositionError, notes go to a `note` callback, a layer is the small Layer below instead of cartoagent's
#   Dataset layer). The several-layer molecule table read with punkst, the plain bar figure, the caption, the
#   settings file and the script are new. The join of a cell model's cluster labels to the molecules (attach_cells,
#   NO_CELL, CELL_MARGIN) is moved from cartoagent/molecules.py (attach_cell_layer) at 345257e. See PROVENANCE.tsv.
"""composition — what regions are made of: the share of molecules each factor of a model has inside each region.

    python3 cartoagent_lite/composition.py --dataset ADDRESS --models MODEL[,MODEL] \
        --rois FILE [FILE ..] [--box NAME=xmin,ymin,xmax,ymax ..] [--out-dir DIR] [--work DIR]

A region is an ROI of an ROI file (CartoScope GeoJSON, µm; every ROI of every file is one region, named by its
title) or a box. The molecules inside each region are read with punkst from the Dataset's molecule file, with the
labels of every model asked for (`molecule_table`: one table, columns x y gene count roi and, per model,
<model>_K1 <model>_P1 .. _K3 _P3: the three most probable factors of the molecule's pixel and their
probabilities). A model decoded per pixel is read from those columns (factor models, and the pixel layer of a
cell model). The clusters of segmented cells are the layer `<cell model>-cell`: each molecule takes the cluster of
the cell it lies in (columns <layer>_K1 and _P1 only). The molecule file gives each molecule's cell id; the cluster
of each cell is read with punkst from the cell model's file of cells (its column topK), for the box of the region
plus 60 µm. A molecule in no cell, or in a cell that has no cluster, has no label of that layer.

Weights (the same as cartoagent's `composition`):
- weighted (default): a molecule adds count x P to each of its up to three factors;
- --hard: a molecule adds its count to its most probable factor only.

Table <name>.composition.tsv, one row per region, model and factor (zero rows included, so regions line up):
roi layer K name color mass n_molecules fraction coverage total_count labeled_mass.
mass = the summed weight of factor K; fraction = mass / labeled_mass (the share shown); labeled_mass = the mass of
all factors; total_count = the molecules of the region; coverage = labeled_mass / total_count; n_molecules = the
molecules whose most probable factor is K. Every share rests on these counts: read them with the share.

--groups GROUPS.tsv merges the labels into label groups first (groups.py has the file's form): a molecule's labels
that fall in one group are added up, and the table has one row per group (K = the group's number, name and colour
the group's) with the columns groups, members (the layer's own K in the group) and background.

Other results (plain files in --out-dir): <name>.composition.summary.tsv (per region and model the top factors),
<name>.composition.{png,pdf} (bars, no caption text in the figure), <name>.composition.caption.md and
<name>.composition.settings.txt (the values used). Working files (punkst's tables) go to --work.
Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

Shares describe; they are not tests. Two regions of one Sample are one observation each.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

COMPOSITION_COLS = ["roi", "layer", "K", "name", "color", "mass", "n_molecules", "fraction", "coverage"]
SUMMARY_COLS = ["roi", "layer", "top_factors", "classified_pct", "unassigned_pct", "total_count", "n_genes"]
MISSING_HEX = "#808080"
SLOTS = ("K1", "P1", "K2", "P2", "K3", "P3")
BASE_COLS = ["x", "y", "gene", "count"]
DEFAULT_TOP = 10              # factors drawn per model before the rest is one grey 'other' segment
DEFAULT_MIN_FRACTION = 0.01   # a factor below this share in every region goes to 'other'
BAR_KINDS = ("stacked", "grouped")
NO_CELL = ("UNASSIGNED", "", "nan", "NA", "-1")   # cell_id values that mean "in no cell"
CELL_MARGIN = 60.0            # µm around a region when the cells are read (a cell can straddle the edge)
CELL_SUFFIX = "-cell"         # '<cell model>-cell': the clusters of segmented cells
REGION_COLORS = ("#4477aa", "#ee6677", "#228833", "#ccbb44", "#66ccee", "#aa3377", "#bbbbbb", "#222222")


class CompositionError(ValueError):
    """A stop with one sentence for the user."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


@dataclass
class Layer:
    """One set of labels in a molecule table: id (the columns are <id>_K1 ..), the number of labels, {K: name} and
    {K: '#rrggbb'}."""
    id: str
    n_labels: int = 0
    names: dict = field(default_factory=dict)
    colors: dict = field(default_factory=dict)


# ---------------------------------------------------------------- the sums

def slots(df, lid, hard=False):
    """[(K int array, w float array)] per label slot of a layer; w = 0 where missing. Weighted (default): w_i =
    count * P_i for K_i >= 0 and P_i > 0, over the slots the table has (up to 3). hard: one slot, w = count for
    K1 >= 0."""
    cnt = df["count"].to_numpy(dtype=float)
    if f"{lid}_K1" not in df.columns:
        raise CompositionError(f"molecule table has no columns for layer '{lid}'")
    out = []
    for i in ((1,) if hard else (1, 2, 3)):
        kc, pc = f"{lid}_K{i}", f"{lid}_P{i}"
        if kc not in df.columns:
            break
        k = df[kc].to_numpy().astype(np.int64)
        if hard:
            w = np.where(k >= 0, cnt, 0.0)
        else:
            p = df[pc].to_numpy(dtype=float)
            w = np.where((k >= 0) & (p > 0), cnt * p, 0.0)
        out.append((np.where(w > 0, k, -1), w))
    return out


def gene_mass(table, slot_list, n):
    """Genes by labels of a molecule table from weights: gene, '0' .. 'n-1' (floats), each (K, w) pair of
    slot_list (slots(...)) adding w to the molecule's gene and label K. Every gene of the table is a row; genes
    sorted. Moved from cartoagent/summaries.py (pseudobulk)."""
    genes = table["gene"].astype(str).to_numpy()
    uniq, gi = np.unique(genes, return_inverse=True)
    mat = np.zeros(len(uniq) * n)
    for k, w in slot_list:
        ok = k >= 0
        mat += np.bincount(gi[ok] * n + k[ok], weights=w[ok], minlength=len(uniq) * n)
    t = pd.DataFrame(mat.reshape(len(uniq), n), columns=[str(k) for k in range(n)])
    t.insert(0, "gene", uniq)
    return t


def n_labels(lay, ks, note=_quiet):
    """Label count of a layer: its declared n_labels, widened to the largest K seen (with a note)."""
    n = lay.n_labels or 0
    kmax = max((int(k.max()) for k in ks if len(k)), default=-1)
    if kmax >= n:
        note("%s: label %d >= n_labels %d; widening", lay.id, kmax, n)
        n = kmax + 1
    return n


def names_colors(lay, n):
    """([name of K], [colour of K]) for K = 0..n-1: str(K) and grey where the layer gives none."""
    names, col = lay.names or {}, lay.colors or {}
    return [names.get(k, str(k)) for k in range(n)], [col.get(k, MISSING_HEX) for k in range(n)]


def composition(table, layers, hard=False, identity=None, note=_quiet):
    """Long table roi layer K name color mass n_molecules fraction coverage total_count labeled_mass (+ the
    `identity` columns, the same value in every row) of a molecule table (columns count, roi, <layer>_K1 ..) for
    `layers` (Layer objects). One row per K in 0..n_labels-1 (zero mass included, so regions line up);
    n_molecules = rows with K1 == K."""
    rows = []
    for ly in layers:
        if f"{ly.id}_K1" not in table.columns:
            raise CompositionError(f"molecule table has no columns for layer '{ly.id}'")
    for roi_name, g in table.groupby("roi", sort=False, observed=True):
        total = float(g["count"].sum())
        for ly in layers:
            sl = slots(g, ly.id, hard)
            n = n_labels(ly, [k for k, _ in sl], note)
            mass = np.zeros(n)
            for k, w in sl:
                ok = k >= 0
                mass += np.bincount(k[ok], weights=w[ok], minlength=n)
            k1 = g[f"{ly.id}_K1"].to_numpy().astype(np.int64)
            nmol = np.bincount(k1[k1 >= 0], minlength=n)
            lab = mass.sum()
            names, colors = names_colors(ly, n)
            rows.append(pd.DataFrame({
                "roi": roi_name, "layer": ly.id, "K": np.arange(n), "name": names, "color": colors,
                "mass": mass, "n_molecules": nmol, "fraction": mass / lab if lab > 0 else np.nan,
                "coverage": lab / total if total > 0 else np.nan, "total_count": total, "labeled_mass": lab,
                **(identity or {})}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=COMPOSITION_COLS)


def summary(comp, table=None, top=3, genes=None, n_genes=5, roi_genes=None):
    """One row per (roi, layer) of a composition table: top_factors = the `top` labels by mass as 'K:name=pct%'
    joined by ' | ' (pct = 100 * fraction; zero-mass labels left out), classified_pct = 100 * coverage and
    unassigned_pct = 100 - classified_pct (shares of the region's total count), total_count, n_genes (distinct
    genes of the region in `table`, when given; else roi_genes {roi: n}). genes: {layer: {K: [genes]}} adds
    top_genes = 'K: g1,g2 | K: ..' for the same labels, n_genes genes each."""
    ngen = ({str(r): int(g["gene"].nunique()) for r, g in table.groupby("roi", sort=False, observed=True)}
            if table is not None and len(table) else {str(k): v for k, v in (roi_genes or {}).items()})
    rows = []
    for (roi, lid), g in comp.groupby(["roi", "layer"], sort=False):
        t = g[g["mass"] > 0].sort_values(["mass", "K"], ascending=[False, True]).head(top)
        cov = float(g["coverage"].iloc[0]) if len(g) else float("nan")
        row = {"roi": roi, "layer": lid,
               "top_factors": " | ".join(f"{int(r.K)}:{r.name}={100 * r.fraction:.1f}%" for r in t.itertuples()),
               "classified_pct": 100 * cov, "unassigned_pct": 100 - 100 * cov,
               "total_count": float(g["total_count"].iloc[0]) if "total_count" in g else np.nan,
               "n_genes": ngen.get(str(roi), np.nan)}
        if genes is not None:
            gl = genes.get(lid) or {}
            row["top_genes"] = " | ".join(f"{int(r.K)}: {','.join(gl.get(int(r.K), [])[:n_genes])}"
                                          for r in t.itertuples())
        rows.append(row)
    cols = SUMMARY_COLS + (["top_genes"] if genes is not None else [])
    return pd.DataFrame(rows, columns=cols)


def bars(df, layers, rois, top, min_fraction, missing=False, keep=None, sort_k=False, order=None, last=None,
         note=_quiet):
    """The segments of each bar of a composition table. Returns (bars, kept, lumped): bars = [(roi, layer,
    coverage, [(K | 'other' | 'missing', width)])], kept = {layer: [K by total fraction]}, lumped = {layer: {K:
    max fraction}}. A label is kept when its largest fraction reaches min_fraction, the `top` first of them by
    summed fraction (0: all); the others are one 'other' segment. missing: widths are shares of all molecules and
    the unlabelled rest is a 'missing' segment. keep = {layer or '*': [K]}: labels always kept. order: None = by
    total fraction (by K with sort_k); 'given' = the order of the labels in `df`; 'share' = by total fraction with
    the K of last = {layer: {K}} at the end."""
    kept, lumped = {}, {}
    keep = keep or {}
    for lay in layers:
        d = df[df.layer == lay]
        mx = d.groupby("K")["fraction"].max()
        tot = d.groupby("K")["fraction"].sum().sort_values(ascending=False)
        auto = [k for k in tot.index if mx[k] >= min_fraction][:top] if top else \
            [k for k in tot.index if mx[k] >= min_fraction]
        forced = [k for k in keep.get(lay, []) + keep.get("*", []) if k in tot.index]
        absent = [k for k in keep.get(lay, []) if k not in tot.index]
        if absent:
            note("%s: --keep label(s) %s not in the table", lay, absent)
        keep_set = set(auto) | set(forced)
        keep_l = [k for k in tot.index if k in keep_set]
        if order == "given":
            kept[lay] = [int(k) for k in dict.fromkeys(d["K"]) if k in keep_set]
        elif order == "share":
            back = (last or {}).get(lay, set())
            kept[lay] = [int(k) for k in keep_l if int(k) not in back] + [int(k) for k in keep_l if int(k) in back]
        else:
            kept[lay] = sorted(int(k) for k in keep_l) if sort_k else [int(k) for k in keep_l]
        lumped[lay] = {int(k): float(mx[k]) for k in tot.index if k not in keep_set and mx[k] > 0}
    out = []
    for roi in rois:
        for lay in layers:
            d = df[(df.roi == roi) & (df.layer == lay)]
            if d.empty:
                continue
            cov = float(d["coverage"].iloc[0])
            scale = cov if missing else 1.0
            frac = d.groupby("K")["fraction"].sum()
            segs = [(k, float(frac.get(k, 0.0)) * scale) for k in kept[lay]]
            other = float(frac[[k for k in frac.index if int(k) in lumped[lay]]].sum()) * scale
            if other > 0:
                segs.append(("other", other))
            if missing and cov < 1:
                segs.append(("missing", 1 - cov))
            out.append((roi, lay, cov, segs))
    return out, kept, lumped


# ---------------------------------------------------------------- the molecule table of several models

def decode_id(catalog, model):
    """The prefix of a model's label columns in the molecule file (the Catalog entry's decode_id), or a stop when
    the model was not decoded per pixel."""
    entry = catalog.factor(model)
    dec = entry.get("decode_id")
    if not dec:
        raise CompositionError(f"Model {model} has no per-pixel labels in this Dataset's molecule file, so its "
                               "composition cannot be read here; give a factor model.")
    return str(dec)


def cell_model(catalog, layer):
    """The cell or square-bin model of the layer '<model>-cell', or None for another layer. Stops when the Catalog
    names no file of cells for that model (a square-bin model needs its file of squares, `boundaries`)."""
    from cartoagent_lite import position_labels as PL
    lid = str(layer)
    if not lid.endswith(CELL_SUFFIX):
        return None
    mid = lid[:-len(CELL_SUFFIX)]
    entry = catalog.factor(mid)
    pm = entry.get("pmtiles") if isinstance(entry.get("pmtiles"), dict) else {}
    have = pm.get("boundaries") if PL.family(entry) == "square" else (pm.get("cells") or pm.get("boundaries"))
    if not have:
        raise CompositionError(f"The Catalog names no file of cells for model {mid}, so the layer {lid} cannot be "
                               "read here.")
    return mid


def by_position(catalog, model, has_cell_ids):
    """True when the clusters of a '-cell' layer reach the molecules by position (position_labels): always for a
    square-bin model, and for a cell model when the molecules carry no cell id (Visium HD) or the Catalog names no
    file of cells. Otherwise they are joined on the molecule's cell id."""
    from cartoagent_lite import position_labels as PL
    entry = catalog.factor(model)
    pm = entry.get("pmtiles") if isinstance(entry.get("pmtiles"), dict) else {}
    if PL.family(entry) == "square":
        return True
    return bool(pm.get("boundaries")) and (not has_cell_ids or not pm.get("cells"))


def layer_of(catalog, model):
    """The Layer of a model, or of '<cell model>-cell': its id, the number of labels, names and colours from the
    Catalog's small tables."""
    from cartoagent_lite import datasets as D
    from cartoagent_lite import regions as R
    mid = cell_model(catalog, model) or model
    entry = catalog.factor(mid)
    names, _, colours = R.names_colours(catalog, mid)
    n = entry.get("n_factors")
    if not (isinstance(n, int) and not isinstance(n, bool) and n > 0):
        n = D.k_from_id(mid) or ((max(colours) + 1) if colours else 0)
    return Layer(str(model), int(n), dict(names), dict(colours))


# ---------------------------------------------------------------- the clusters of segmented cells

def in_cell(df):
    """Boolean array: the molecule's cell_id is a real id (NO_CELL lists the values that mean 'in no cell')."""
    if "cell_id" not in df.columns:
        return np.zeros(len(df), dtype=bool)
    return (df["cell_id"].notna() & ~df["cell_id"].astype(str).isin(NO_CELL)).to_numpy()


def attach_cells(df, lid, labels):
    """Add <lid>_K1 and <lid>_P1 to a molecule table from each molecule's cell: `labels` is a table cell_id, K
    (the cluster of each cell; rows without a K are dropped, the first row of a cell counts). A molecule in no
    cell, or in a cell without a cluster, gets K = -1 and P = 0. Returns {n_molecules, in_cell, labeled,
    unresolved_cells: molecules in a cell that has no cluster}."""
    lab = labels.dropna().drop_duplicates("cell_id")
    lut = pd.Series(pd.to_numeric(lab["K"], errors="coerce").values, index=lab["cell_id"].astype(str))
    cid = df["cell_id"].astype(str)
    k = cid.map(lut)
    inc = ~cid.isin(NO_CELL) & df["cell_id"].notna()
    unresolved = int((inc & k.isna()).sum())
    k = k.fillna(-1).astype("int16")
    df[f"{lid}_K1"] = k.values
    df[f"{lid}_P1"] = (k.values >= 0).astype("float32")
    return {"n_molecules": len(df), "in_cell": int(inc.sum()), "labeled": int((k >= 0).sum()),
            "unresolved_cells": unresolved}


def region_box(feats, pad=0.0):
    """(xmin, ymin, xmax, ymax) of a region's outlines ((title, feature) pairs), widened by pad µm."""
    from cartoagent_lite import regions as R
    pts = np.concatenate([r for _, f in feats for r in R.rings_of(f["geometry"])])
    return (float(pts[:, 0].min() - pad), float(pts[:, 1].min() - pad),
            float(pts[:, 0].max() + pad), float(pts[:, 1].max() + pad))


def cell_labels(binary, catalog, model, box, prefix, log=None, note=_quiet):
    """The cluster of each cell of a cell model inside a box: a table cell_id, K. `punkst export-pmtiles` of the
    model's file of cells (one point per cell with its id and its cluster, the column topK) into <prefix>.tsv; a
    table left by an earlier run (<prefix>.done) is not read again. A cell the file gives no cluster has K empty,
    and a note says how many. Returns (table, info) with info = {source, cells, no_cluster}."""
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite.tables import read_tsv
    entry = catalog.factor(model)
    src = catalog.link(entry["pmtiles"]["cells"])
    done = Path(f"{prefix}.done")
    if not (done.exists() and Path(f"{prefix}.tsv").exists()):
        pr.export_pmtiles(binary, src, prefix, box=box, log=log)
        done.write_text("complete\n")
    info = {"source": src, "cells": 0, "no_cluster": 0}
    if Path(f"{prefix}.tsv").stat().st_size == 0:
        return pd.DataFrame({"cell_id": [], "K": []}), info
    df = read_tsv(f"{prefix}.tsv", dtype={"cell_id": str})
    if "cell_id" not in df.columns:
        raise CompositionError(f"The file of cells of model {model} has no cell ids, so its clusters cannot be "
                               "joined to the molecules.")
    k = pd.to_numeric(df["topK"], errors="coerce") if "topK" in df.columns else pd.Series(np.nan, index=df.index)
    info.update(cells=len(df), no_cluster=int(k.isna().sum()))
    if info["no_cluster"]:
        note("%d of %d cells of %s near this region have no cluster; their molecules have no label",
             info["no_cluster"], info["cells"], model)
    return pd.DataFrame({"cell_id": df["cell_id"].astype(str).to_numpy(), "K": k.to_numpy(dtype=float)}), info


def parse_box(text):
    """'NAME=xmin,ymin,xmax,ymax' or 'xmin,ymin,xmax,ymax' (µm) -> (name, (xmin, ymin, xmax, ymax)); the name of
    an unnamed box is 'box'."""
    name, _, rest = str(text).rpartition("=")
    try:
        v = [float(x) for x in rest.split(",")]
    except ValueError:
        v = []
    if len(v) != 4 or v[0] >= v[2] or v[1] >= v[3]:
        raise CompositionError(f"--box must be NAME=xmin,ymin,xmax,ymax in µm with min < max, got '{text}'.")
    return (name.strip() or "box"), tuple(v)


def box_feature(name, box):
    """(title, GeoJSON feature) of a box, the form region_counts.plan_regions gives for an ROI."""
    x0, y0, x1, y1 = box
    ring = [[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]
    return name, {"type": "Feature", "properties": {"title": name, "name": name},
                  "geometry": {"type": "MultiPolygon", "coordinates": [[ring]]}}


def plan(roi_files=(), boxes=()):
    """[(region name, [(title, feature)])]: one region per ROI of the ROI files, then one per box ((name, box)
    pairs). Two regions with one name are refused."""
    from cartoagent_lite import region_counts as rc
    out = rc.plan_regions(list(roi_files), pool=False) if roi_files else []
    for name, box in boxes:
        out.append((name, [box_feature(name, box)]))
    names = [n for n, _ in out]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        raise CompositionError(f"Two regions are named {dup[0]}; give each region its own name.")
    if not out:
        raise CompositionError("Give at least one region: --rois FILE or --box NAME=xmin,ymin,xmax,ymax.")
    return out


def read_layers(path, decodes, columns=BASE_COLS):
    """The molecules of one punkst table with the label columns of several models: `columns` (of x y gene count),
    then per model <model>_K1 <model>_P1 .. _K3 _P3. decodes: {model: prefix of its columns in the file}. A model
    the file keeps one label for gets K2, K3 = -1 and P2, P3 = 0. Stops when a model's columns are missing."""
    from cartoagent_lite import region_counts as rc
    from cartoagent_lite.tables import read_header
    hdr = [rc.RENAME.get(h, h) for h in read_header(path)]
    miss = [m for m, d in decodes.items() if f"{d}_K1" not in hdr]
    if miss:
        have = sorted({h[:-3] for h in hdr if h.endswith("_K1")})
        raise CompositionError(f"The molecule file has no labels of {', '.join(miss)}; it has "
                               f"{', '.join(have) or 'none'}.")
    want = list(columns) + [f"{d}_{s}" for d in decodes.values() for s in SLOTS if f"{d}_{s}" in hdr]
    df = rc.read_export(path, list(dict.fromkeys(want)))
    out = df[[c for c in columns if c in df.columns]].copy()     # a file without cell ids has no cell_id column
    for m, d in decodes.items():
        for s in SLOTS:
            src = f"{d}_{s}"
            out[f"{m}_{s}"] = df[src].to_numpy() if src in df.columns else (
                np.full(len(df), -1, dtype=np.int16) if s[0] == "K" else np.zeros(len(df), np.float32))
    return out


def _safe(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)) or "region"


def molecule_table(binary, catalog, models, regions, work, allow=False, note=_quiet, log=None, say=None):
    """The molecules inside each region with the labels of every layer in `models`: columns x y gene count roi and
    <model>_K1 .. <model>_P3 per model decoded per pixel (read_layers); a molecule inside two regions appears once
    per region. A layer '<cell model>-cell' adds the column cell_id (after count) and <layer>_K1, _P1: the cluster
    of the molecule's cell (cell_labels over the region's box plus CELL_MARGIN, attach_cells).
    regions: plan(...). One `punkst export-pmtiles` per region over the Catalog's genes_all.pmtiles into
    <work>/regions/<catalog id>/; a region read before (the same outline) is not read again. The label check
    (region_counts.check_export_labels) stops when a model's labels came back empty, unless allow.
    attrs: layers (the models), exports {region: file}, labelled {region: {model: share}}, empty [regions with no
    molecule], cells {region: {layer: the counts of attach_cells and cell_labels}}."""
    from cartoagent_lite import position_labels as PL
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import region_counts as rc
    from cartoagent_lite import regions as R
    from cartoagent_lite.tables import read_header
    models = [str(m) for m in models]
    cell_layers = {m: cell_model(catalog, m) for m in models}
    cell_layers = {m: c for m, c in cell_layers.items() if c}
    decodes = {m: decode_id(catalog, m) for m in models if m not in cell_layers}
    base_cols = BASE_COLS + (["cell_id"] if cell_layers else [])
    cells = {}
    src = R.molecules_source(catalog)
    base = Path(work) / "regions" / _safe(catalog.address.catalog_id)
    parts, exports, labelled, empty = [], {}, {}, []
    for name, feats in regions:
        prefix = base / _safe(name)
        geo = Path(rc._region_file(feats, base / f"{_safe(name)}.new.geojson"))
        kept, done = base / f"{_safe(name)}.geojson", Path(f"{prefix}.done")
        same = kept.exists() and done.exists() and Path(f"{prefix}.tsv").exists() and \
            kept.read_text() == geo.read_text()
        if same:
            geo.unlink()
            if say:
                say(f"molecules of {name}: {prefix}.tsv (read earlier)")
        else:
            done.unlink(missing_ok=True)
            geo.replace(kept)
            if say:
                say(f"reading the molecules of {name} with punkst from {src}")
            pr.export_pmtiles(binary, src, prefix, roi_file=kept, log=log)
            done.write_text("complete\n")
            for c in set(cell_layers.values()):      # the region changed: its cells are read again
                Path(f"{prefix}.{_safe(c)}-cells.box{int(CELL_MARGIN)}.done").unlink(missing_ok=True)
        path = f"{prefix}.tsv"
        exports[name] = path
        if Path(path).stat().st_size == 0:
            empty.append(name)
            continue
        df = read_layers(path, decodes, base_cols)
        if not len(df):
            empty.append(name)
            continue
        has_ids = "cell_id" in {rc.RENAME.get(h, h) for h in read_header(path)}
        if cell_layers and "cell_id" not in df.columns:
            raise CompositionError("The molecules of this Dataset carry no cell ids, so the clusters of cells "
                                   "cannot be joined to them here.")
        try:
            shares = rc.check_export_labels(rc.label_shares(df.rename(columns={
                f"{m}_K1": f"{d}_K1" for m, d in decodes.items()}), list(decodes.values())), path, allow=allow,
                note=note) if decodes else {}
        except R.RegionsError as e:
            raise CompositionError(str(e)) from None
        labelled[name] = {m: shares.get(d) for m, d in decodes.items()}
        placed = False
        for lid, c in cell_layers.items():
            if by_position(catalog, c, has_ids):
                if say:
                    say(f"reading the outlines of {c} around {name}")
                try:
                    polys = PL.boundary_polygons(catalog, c, region_box(feats, 1.0))
                except PL.PositionError as e:
                    raise CompositionError(str(e)) from None
                idx, st = PL.attach(df, lid, polys)
                if not has_ids and not placed:     # the first layer placed by position stands for 'in a cell'
                    ids = np.asarray(polys["ids"] + ["UNASSIGNED"], dtype=object)
                    df["cell_id"] = pd.Categorical(ids[np.where(idx >= 0, idx, len(polys["ids"]))])
                    placed = True
                cells.setdefault(name, {})[lid] = st
                if say:
                    say(f"{lid} [{name}]: {st['how']}; {st['positions_inside']:,} of {st['n_positions']:,} "
                        f"positions inside, {st['labeled']:,} of {st['n_molecules']:,} molecules labelled")
                continue
            if not has_ids:
                raise CompositionError(f"The molecules of this Dataset carry no cell id and the Catalog names no "
                                       f"cell outlines for model {c}, so the layer {lid} cannot be read here.")
            if say:
                say(f"reading the cells of {c} around {name} with punkst")
            lab, info = cell_labels(binary, catalog, c, region_box(feats, CELL_MARGIN),
                                    f"{prefix}.{_safe(c)}-cells.box{int(CELL_MARGIN)}", log=log, note=note)
            cells.setdefault(name, {})[lid] = {**attach_cells(df, lid, lab), **info}
        df.insert(len(base_cols), "roi", pd.Categorical.from_codes(np.zeros(len(df), dtype=np.int8), [name]))
        df = df[base_cols + ["roi"] + [f"{m}_{s}" for m in models for s in SLOTS if f"{m}_{s}" in df.columns]]
        parts.append(df)
    if not parts:
        raise CompositionError("punkst found no molecule inside the regions given; check their coordinates (µm).")
    out = parts[0] if len(parts) == 1 else pd.concat(parts, ignore_index=True)
    out.attrs.update(layers=models, exports=exports, labelled=labelled, empty=empty, cells=cells)
    return out


def aggregate_composition(binary, catalog, models, layers, regions, work, hard=False, allow=False, note=_quiet,
                          threads=4):
    """Build composition from one Punkst scan over the named ROIs."""
    from tempfile import TemporaryDirectory
    from cartoagent_lite import punkst_run as pr, region_counts as rc, regions as R, roi_cache, roi_summaries

    required = {"--pmtiles-factor-prefix", "--roi-top-rank", "--roi-max-rank"}
    if not required <= pr.options(binary, "tiles2rois") or not all(ly.n_labels for ly in layers):
        return None
    decodes = [(decode_id(catalog, model), int(ly.n_labels)) for model, ly in zip(models, layers)]
    overrides = [roi_cache.catalog_fields(catalog.factor(m)) for m in models]
    if len({d for d, _ in decodes}) != len(decodes) or any(fields != overrides[0] for fields in overrides[1:]):
        return None
    source = R.molecules_source(catalog)
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="composition-rois.", dir=work) as tmp:
        geo = rc._region_file([item for _, members in regions for item in members], Path(tmp) / "cache-roi.geojson")
        hit = roi_cache.cached_roi(binary, source, geo, decodes, work, fields=overrides[0])
        shapes = [(name, {"type": "MultiPolygon", "coordinates": [
            poly for _, feature in members
            for poly in (feature["geometry"]["coordinates"] if feature["geometry"]["type"] == "MultiPolygon"
                         else [feature["geometry"]["coordinates"]])
        ]}) for name, members in regions]
        summary, genes, _ = roi_summaries.run_summary(
            source, shapes, decodes, tmp, lambda cmd: pr.run(binary, cmd), threads,
            cached=hit, fields=overrides[0])
    rows, labelled, empty = [], {}, []
    for name, _ in regions:
        labelled[name] = {}
        for ly, (decode, k) in zip(layers, decodes):
            mass, records, total, assigned, _ = roi_summaries.model_summary(summary, name, decode, k, hard)
            if not total:
                break
            checked = rc.check_export_labels({decode: (assigned, total)}, hit or source, allow=allow, note=note)
            labelled[name][ly.id] = checked.get(decode)
            names, colors = names_colors(ly, k)
            lab = mass.sum()
            rows.append(pd.DataFrame({
                "roi": name, "layer": ly.id, "K": np.arange(k), "name": names, "color": colors,
                "mass": mass, "n_molecules": records, "fraction": mass / lab if lab else np.nan,
                "coverage": lab / total, "total_count": float(total), "labeled_mass": lab}))
        else:
            continue
        empty.append(name)
    if not rows:
        raise CompositionError("punkst found no molecule inside the regions given; check their coordinates (µm).")
    meta = pd.DataFrame()
    meta.attrs.update(labelled=labelled, empty=empty, roi_genes={name: len(g) for name, g in genes.items()},
                      roi_summary_source=str(hit or source), roi_summary_cached=bool(hit))
    return pd.concat(rows, ignore_index=True), meta


# ---------------------------------------------------------------- the figure

def _text_color(hexcolor):
    h = str(hexcolor).lstrip("#")
    try:
        r, g, b = (int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))
    except ValueError:
        return "#222222"
    return "white" if 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.5 else "#222222"


def draw_bars(comp, prefix, kind="stacked", top=DEFAULT_TOP, min_fraction=DEFAULT_MIN_FRACTION, label_mode="K:name",
              font_size=None, dpi=300, formats=("png", "pdf")):
    """The bar figure of a composition table, one block per model. stacked: one horizontal bar per region, its
    segments the factors' shares of the labelled molecules, the factors beyond `top` or below `min_fraction` as
    one grey segment, the region's molecule count at the right, the factors' key beside the bars. grouped: one
    group of bars per factor kept, one bar per region. A segment holds its factor's number where it fits, unless
    label_mode is 'name' (label groups). No title and no caption text in the figure. Writes
    <prefix>.png and .pdf; returns (paths, info) with info = {kept, lumped, rois, layers}."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    from cartoagent_lite import figstyle as fs
    if kind not in BAR_KINDS:
        raise CompositionError(f"The bars are {' or '.join(BAR_KINDS)}, not {kind}.")
    font_size = font_size or fs.FONT_SIZE
    fs.style(font_size)
    df = comp[comp["K"].astype(int) >= 0].copy()
    df["K"] = df["K"].astype(int)
    df["roi"] = df["roi"].astype(str)
    rois, layers = list(dict.fromkeys(df["roi"])), list(dict.fromkeys(df["layer"]))
    segs, kept, lumped = bars(df, layers, rois, top, min_fraction)
    small = max(font_size - 0.5, 5)
    char = 0.5 * font_size * 0.3528 * 1.05                      # mm per character, roughly
    left = max(len(r) for r in rois) * char + 4 if kind == "stacked" else 10
    keys = {}
    for lay in layers:
        d = df[df.layer == lay].drop_duplicates("K").set_index("K")
        keys[lay] = [(fs.label_text(k, d["name"].get(k), label_mode), d["color"].get(k, MISSING_HEX))
                     for k in kept[lay]] + ([(f"other factors ({len(lumped[lay])})", fs.OTHER_COLOR)]
                                            if lumped[lay] else [])
    line = font_size * 0.3528 * 1.35
    if kind == "stacked":
        plot_w, bar_h, step = 60.0, 3.2, 4.4
        heights = [max(len(rois) * step, (len(keys[lay]) + 1) * line) for lay in layers]
        key_w = max(len(t) for lay in layers for t, _ in keys[lay] + [(lay, "")]) * char + 6
        n_w = max(len(f"n = {v:,.0f}") for v in df["total_count"]) * char + 3
        W = left + plot_w + n_w + key_w + 2
    else:
        nbar = max(len(kept[lay]) + bool(lumped[lay]) for lay in layers)
        plot_w = max(30.0, nbar * (len(rois) * 2.2 + 2.0))
        heights = [30.0] * len(layers)
        key_w = max(len(f"{r} (n = {v:,.0f})") for r, v in zip(df["roi"], df["total_count"])) * char + 6
        W = left + plot_w + key_w + 2
    gap, bottom = 12.0, 9.0
    H = bottom + sum(heights) + gap * (len(layers) - 1) + 5
    fig = plt.figure(figsize=fs.mm(W, H))
    y_top = H - 5
    for lay, h in zip(layers, heights):
        ax = fig.add_axes([left / W, (y_top - h) / H, plot_w / W, h / H])
        y_top -= h + gap
        mine = [b for b in segs if b[1] == lay]
        d = df[df.layer == lay]
        cmap = dict(zip(d["K"], d["color"]))
        tot = {r: float(v) for r, v in zip(d["roi"], d["total_count"])}
        if kind == "stacked":
            for i, (roi, _, _, ss) in enumerate(mine):
                x = 0.0
                for k, w in ss:
                    c = fs.OTHER_COLOR if isinstance(k, str) else cmap.get(k, MISSING_HEX)
                    ax.barh(i, 100 * w, left=100 * x, height=bar_h / step, color=c, edgecolor="white", lw=0.4)
                    if not isinstance(k, str) and w * plot_w >= 3.5 and label_mode != "name":
                        ax.text(100 * (x + w / 2), i, str(k), ha="center", va="center", fontsize=small,
                                color=_text_color(c))
                    x += w
                ax.text(102, i, f"n = {tot.get(roi, 0):,.0f}", ha="left", va="center", fontsize=small,
                        color=fs.MUTED)
            ax.set_yticks(range(len(mine)), [b[0] for b in mine])
            ax.set_ylim(len(mine) - 0.5, -0.5)
            ax.set_xlim(0, 100)
            ax.set_xticks([0, 25, 50, 75, 100])
            ax.set_xlabel("% of labelled molecules")
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", length=0)
            handles = [Patch(facecolor=c, edgecolor="none", label=t) for t, c in keys[lay]]
            ax.legend(handles=handles, title=lay, loc="upper left", alignment="left",
                      bbox_to_anchor=(1 + (n_w + 2) / plot_w, 1.0))
        else:
            ks = kept[lay] + (["other"] if lumped[lay] else [])
            width = 0.8 / max(len(mine), 1)
            for j, (roi, _, _, ss) in enumerate(mine):
                vals = dict(ss)
                ax.bar([i + (j - (len(mine) - 1) / 2) * width for i in range(len(ks))],
                       [100 * vals.get(k, 0.0) for k in ks], width=width,
                       color=REGION_COLORS[j % len(REGION_COLORS)], edgecolor="white", lw=0.3,
                       label=f"{roi} (n = {tot.get(roi, 0):,.0f})")
            ax.set_xticks(range(len(ks)), [str(k) for k in ks])
            ax.set_xlim(-0.6, len(ks) - 0.4)
            ax.set_xlabel(f"factor of {lay}")
            ax.set_ylabel("% of labelled molecules")
            ax.legend(loc="upper left", alignment="left", bbox_to_anchor=(1 + 3 / plot_w, 1.0))
    paths = fs.save_figure(fig, str(prefix), dpi=dpi, formats=formats)
    return paths, {"kept": kept, "lumped": {k: sorted(v) for k, v in lumped.items()}, "rois": rois,
                   "layers": layers, "width_mm": round(W, 1), "height_mm": round(H, 1)}


def caption(comp, info, kind, hard, top, min_fraction, dataset=None, names_note=None, numbers=True):
    """The caption of the bar figure, plain text. numbers: the segments hold their factor's number."""
    rois, layers = info["rois"], info["layers"]
    weight = ("each molecule counted once, for its most probable factor" if hard else
              "each molecule shared among its up to three most probable factors by their probabilities")
    n = comp.drop_duplicates("roi")
    counts = "; ".join(f"{r}: {float(v):,.0f} molecules" for r, v in zip(n["roi"].astype(str), n["total_count"]))
    shape = (("One bar per region; a segment is a factor's share"
              + (", with the factor's number in it where it fits." if numbers else ".")) if kind == "stacked" else
             "One group of bars per factor and one bar per region.")
    lump = [f"{len(info['lumped'][lay])} of {lay}" for lay in layers if info["lumped"].get(lay)]
    text = (f"Composition of {len(rois)} region{'s' if len(rois) != 1 else ''} ({', '.join(rois)})"
            + (f" of {dataset}" if dataset else "") + f" by the factors of {', '.join(layers)}: the share of the "
            f"labelled molecules of a region that each factor has, {weight}. {shape} Shown are the factors that "
            f"reach {100 * min_fraction:g} % in a region"
            + (f", at most the {top} largest per model" if top else "")
            + ("; the other factors (" + ", ".join(lump) + ") are one grey segment or bar" if lump else "")
            + f". Molecules read: {counts}. Shares describe one Sample; they are not tests.")
    if names_note:
        text += " " + names_note
    return text


def cell_lines(table, region):
    """The settings lines of the cell layers of one region: what was joined, and what was lost."""
    out = []
    for lid, c in (table.attrs.get("cells", {}).get(region) or {}).items():
        if "how" in c:            # placed by position (position_labels)
            out.append(f"region {region}, {lid}: clusters placed by position, {c['how']}, from the outlines in "
                       f"{c['source']} (column topK; outlines that meet the region's box); {c['positions_inside']:,} "
                       f"of {c['n_positions']:,} molecule positions lie inside one, {c['labeled']:,} of "
                       f"{c['n_molecules']:,} molecules got a cluster ({100 * c['labeled_count_frac']:.1f} % of the "
                       f"count), {c['unlabeled_polygon_molecules']:,} lie in one without a cluster"
                       + (f"; {c['positions_in_conflicting_polygons']:,} positions lie in two outlines of different "
                          "clusters (the first one listed was kept)" if c["positions_in_conflicting_polygons"] else ""))
            continue
        out.append(f"region {region}, {lid}: cell clusters read with punkst from {c['source']} (column topK, box of "
                   f"the region plus {CELL_MARGIN:g} µm; joined on cell_id); {c['in_cell']:,} of "
                   f"{c['n_molecules']:,} molecules lie in a cell, {c['labeled']:,} got a cluster, "
                   f"{c['unresolved_cells']:,} lie in a cell without a cluster; {c['no_cluster']:,} of {c['cells']:,} "
                   f"cells have no cluster")
    return out


def settings_text(dataset, layers, regions, hard, top, min_fraction, kind, table, punkst=None, extra=()):
    """The settings file: the values used, one per line (`extra`: more lines, such as the groups)."""
    lines = [f"dataset: {dataset}",
             "models: " + ", ".join(f"{ly.id} ({ly.n_labels} factors)" for ly in layers),
             "weights: " + ("hard (count, for the most probable factor K1 only)" if hard else
                            "weighted (count x P over the up to three most probable factors K1..K3; the default, "
                            "as in cartoagent's composition)"),
             f"punkst: {punkst}" if punkst else "punkst: not run"] + list(extra)
    for name, feats in regions:
        ex = table.attrs.get("exports", {}).get(name)
        lab = table.attrs.get("labelled", {}).get(name, {})
        src = (table.attrs.get("roi_summary_source") or ex)
        kind_read = ("weighted ROI" if table.attrs.get("roi_summary_cached") else "PMTiles ROI summary"
                     if table.attrs.get("roi_summary_source") else "molecule table")
        lines.append(f"region {name}: {len(feats)} outline(s); {kind_read} {src}; labelled share "
                     + (", ".join(f"{m} {v:.4f}" for m, v in lab.items() if v is not None) or "none read"))
        lines += cell_lines(table, name)
    lines += [f"bars: {kind}",
              f"factors drawn per model: at most {top} (--top; 0 = all), each reaching {min_fraction:g} of a "
              "region's labelled molecules (--min-fraction); the rest is one grey 'other' segment. These two only "
              "change the figure: the table holds every factor.",
              "",
              "fraction = mass / labeled_mass; coverage = labeled_mass / total_count. Shares describe; they are not "
              "tests."]
    return "\n".join(lines) + "\n"


def write_results(comp, table, out_dir, name, layers, regions, dataset, hard=False, kind="stacked", top=DEFAULT_TOP,
                  min_fraction=DEFAULT_MIN_FRACTION, draw=True, label_mode="K:name", font_size=None, dpi=300,
                  punkst=None, names_note=None, summary_top=3, extra_settings=()):
    """Write the result files into out_dir; returns their paths in order."""
    from cartoagent_lite.tables import write_tsv
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{name}.composition"
    paths = [str(write_tsv(comp, f"{stem}.tsv")),
             str(write_tsv(summary(comp, table, top=summary_top, roi_genes=table.attrs.get("roi_genes")),
                           f"{stem}.summary.tsv"))]
    if draw:
        figs, info = draw_bars(comp, stem, kind=kind, top=top, min_fraction=min_fraction, label_mode=label_mode,
                               font_size=font_size, dpi=dpi)
        paths += figs
        cap = Path(f"{stem}.caption.md")
        cap.write_text(caption(comp, info, kind, hard, top, min_fraction, dataset, names_note,
                               numbers=label_mode != "name") + "\n",
                       encoding="utf-8")
        paths.append(str(cap))
    st = Path(f"{stem}.settings.txt")
    st.write_text(settings_text(dataset, layers, regions, hard, top, min_fraction, kind, table, punkst,
                                extra_settings), encoding="utf-8")
    paths.append(str(st))
    return paths


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="composition.py",
        description="What regions are made of: the share of molecules each factor of a model has inside each ROI "
                    "or box of a deployed Dataset. The molecules are read with punkst. Writes the table (with the "
                    "counts each share rests on), a bar figure with its caption file and a settings file.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--models", required=True, metavar="MODEL[,MODEL]",
                   help="one or several layers: models decoded per pixel (factor models), for example "
                        "MODEL_A,MODEL_B, and CELLMODEL-cell for the clusters of segmented cells")
    p.add_argument("--rois", nargs="+", default=[], metavar="FILE",
                   help="ROI files (CartoScope GeoJSON, µm); every ROI is one region, named by its title")
    p.add_argument("--box", action="append", default=[], metavar="NAME=xmin,ymin,xmax,ymax",
                   help="a box in µm as one more region (repeatable), for example a control region")
    p.add_argument("--hard", action="store_true",
                   help="count each molecule once, for its most probable factor (default: weighted by the "
                        "probabilities of its up to three most probable factors)")
    p.add_argument("--bars", choices=BAR_KINDS, default="stacked",
                   help="stacked: one bar per region (default); grouped: one group of bars per factor")
    p.add_argument("--top", type=int, default=DEFAULT_TOP,
                   help=f"factors drawn per model, the rest is one grey segment (default {DEFAULT_TOP}; 0 = all)")
    p.add_argument("--min-fraction", type=float, default=DEFAULT_MIN_FRACTION,
                   help=f"a factor below this share in every region is not drawn on its own (default "
                        f"{DEFAULT_MIN_FRACTION})")
    p.add_argument("--groups", metavar="GROUPS.tsv",
                   help="merge the labels into label groups first (a groups table; groups.py checks one)")
    p.add_argument("--label-mode", choices=("K", "name", "K:name"), default=None,
                   help="factor labels in the key (default K:name; name with --groups)")
    p.add_argument("--no-plot", action="store_true", help="no figure")
    p.add_argument("--allow-partial-labels", action="store_true",
                   help="go on when most molecules of a region came back without a label (say so in the report)")
    p.add_argument("--font-size", type=float, default=6.5, help="font size in pt (default 6.5)")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--out-dir", default="results/composition", metavar="DIR",
                   help="the results folder (default results/composition)")
    p.add_argument("--work", default="work", metavar="DIR", help="the working folder (default work)")
    p.add_argument("--threads", type=int, default=4, help="Punkst workers for ROI summaries")
    p.add_argument("--name", help="first part of the file names (default: the models, joined by _)")
    p.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                                                    "download, PATH, else the release build is downloaded)")
    return p


def _open(dataset, catalog_dir):
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    if not catalog_dir:
        dataset = cartostore.resolve_for_script(dataset)
    addr = bf.parse_address(dataset)
    fetch = bf.folder_fetcher(catalog_dir, addr.https_folder) if catalog_dir else bf.http_fetcher()

    def reading(url, start=None, length=None):
        print(f"read {url}", flush=True)
        return fetch(url, start, length)
    catalog = bf.load_catalog(addr, reading)
    catalog.local_dir = catalog_dir or None       # position_labels reads outline files from here when they are there
    return catalog, dataset


def _run(args):
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    if args.top < 0 or not 0 <= args.min_fraction <= 1 or args.font_size <= 0:
        raise CompositionError("--top must be 0 or more, --min-fraction between 0 and 1 and --font-size above 0.")
    models = [m.strip() for m in args.models.split(",") if m.strip()]
    if not models or len(set(models)) != len(models):
        raise CompositionError("Give each model once in --models, separated by commas.")
    regions = plan(args.rois, [parse_box(b) for b in args.box])
    groups = None
    if args.groups:
        from cartoagent_lite import groups as G
        groups = G.load_groups(args.groups, note=_note)
    catalog, dataset = _open(args.dataset, args.catalog_dir)
    layers, alias_ai = [], []
    for m in models:
        cm = cell_model(catalog, m)
        if not cm:
            decode_id(catalog, m)
        layers.append(layer_of(catalog, m))
        if R.names_colours(catalog, cm or m)[1] == "alias_ai":
            alias_ai.append(m)
    binary = pr.require(pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True)), ["export-pmtiles"])
    aggregated = (aggregate_composition(binary, catalog, models, layers, regions, args.work,
                                        hard=args.hard, allow=args.allow_partial_labels, note=_note,
                                        threads=max(1, args.threads))
                  if groups is None and not any(cell_model(catalog, m) for m in models) else None)
    if aggregated is not None:
        comp, table = aggregated
    else:
        table = molecule_table(binary, catalog, models, regions, args.work, allow=args.allow_partial_labels,
                               note=_note, say=lambda m: print(m, flush=True))
    for r in table.attrs["empty"]:
        _note("region %s holds no molecule of this Dataset: no rows for it", r)
    names_note = (f"The factor names of {' and '.join(alias_ai)} come from the Dataset's alias_ai table: written "
                  "by an AI, not reviewed (draft names).") if alias_ai else None
    extra = []
    if groups is not None:
        table, layers, maps = G.remap(table, layers, groups)
        extra = G.settings_lines(groups, maps)
        names_note = (f"The labels are merged into the groups of {Path(args.groups).name}; the settings file lists "
                      "the labels of each group." + (" " + names_note if names_note else ""))
    if aggregated is None:
        comp = composition(table, layers, hard=args.hard, note=_note)
    if groups is not None:
        comp = G.annotate_composition(comp, groups, maps)
    name = args.name or "_".join(_safe(m) for m in models) + ("_groups" if groups is not None else "")
    paths = write_results(comp, table, args.out_dir, name, layers, regions, dataset, hard=args.hard, kind=args.bars,
                          top=args.top, min_fraction=args.min_fraction, draw=not args.no_plot,
                          label_mode=args.label_mode or ("name" if groups is not None else "K:name"),
                          font_size=args.font_size, dpi=args.dpi, punkst=binary, names_note=names_note,
                          extra_settings=extra)
    print(f"composition ({'hard: most probable factor only' if args.hard else 'weighted over the three most probable factors'})")
    for (roi, lid), g in comp.groupby(["roi", "layer"], sort=False):
        t = g.nlargest(3, "mass")
        print(f"  {str(roi):<14} {lid:<14} {float(g['total_count'].iloc[0]):>10,.0f} molecules, labelled "
              f"{float(g['coverage'].iloc[0]):.3f}; top: "
              + ", ".join(f"{int(r.K)}:{r.name} {r.fraction:.1%}" for r in t.itertuples() if r.mass > 0))
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: composition.py needs the Python packages {', '.join(_MISSING)}; install them with "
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
