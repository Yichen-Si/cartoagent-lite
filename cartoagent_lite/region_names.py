#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02. New file: the inputs of the spatial annotation loop
#   (annotview.py, catalog.py; ChangHee Lee) for the regions of a quick partition (partition.py) of a deployed
#   Dataset. The view document has the layout annotview.build writes, and the region genes its ranking
#   (annotview.region_evidence); nothing of the loop is copied or changed. Transform: author. See PROVENANCE.tsv.
"""region_names — name the regions of a quick partition of a deployed Dataset, with no model fit.

    python3 cartoagent_lite/region_names.py inputs --partition PREFIX --dataset ADDRESS [--model MODEL]
        [--fine-model MODEL] [--domains] [--genes model|molecules] [--markers FILE] [--round N]
        [--no-dataset-names] [--out-dir DIR] [--name NAME] [--work DIR] [--punkst PATH]
    python3 cartoagent_lite/region_names.py names --view DIR --name NAME [--out-dir DIR] [--no-plot]

`inputs` reads the files of one partition (PREFIX.assignments.tsv.gz, PREFIX.classes.tsv, PREFIX.metrics.json) and
the Dataset's published tables, and writes what the first rounds of the annotation loop read:

  <name>.view/                   the annotation view: <name>.json, labels_<name>.json, annotate.html, manifest.json
                                 (the files annotview.py build writes), genes.txt (the gene list of the model, the
                                 `--universe` of catalog.py) and no_home_check.pair_verdicts.tsv (a table with no row:
                                 no home check was run, so every light is grey, "not measured")
  <name>.composition.<model>.tsv per region the mean probability of every factor of the model
  <name>.markers.tsv             per region its genes, ranked
  <name>.packets.factors.json    the evidence packets of the factors (round 0, genes only)
  <name>.packets.regions.json    the evidence packets of the regions (catalog.py evidence wrote them)
  <name>.names.tsv               the names table of the regions (every name a draft)
  <name>.settings.txt            the values used

The regions are the classes of the partition (layer `class`; the id of class C07 is 7); --domains adds every
domain as a second layer (`domain`). A hexagon under the size floor is in no region. The whole frame is one
Tissue section, number 0.

Composition: the mean of the hexagons' factor probabilities, from the hexagon file of --model (default: the
model of the partition). --fine-model adds a second model as the loop's programs.

Region genes, two ways (--genes):
  model      (default) the gene shares the factors imply: sum over factors of (share of the factor in the region)
             x (share of the gene in the factor's published gene table). No molecule is read, so it needs no punkst
             and runs in seconds. Its limit: a region can only show genes its factors carry, so it is the
             composition said in genes, not a second line of evidence.
  molecules  the molecules inside the region's outline, read with punkst and counted by gene. This is measured,
             and slower (every molecule of the regions is downloaded). The outline is the partition's alpha
             shape, so it also holds hexagons under the floor that lie inside it.
Either way a gene is ranked by sqrt(share in the region) - sqrt(share in all regions' frame), as annotview does.

The agent then reads <name>.packets.regions.json, writes a proposals file and merges it with catalog.py merge
(unchanged). `names` reads the labels back: <name>.names.tsv, and per layer a map with the
names in its legend (<name>.names.<layer>.png, colours and names in <name>.names.<layer>.legend.tsv, caption in
<name>.names.<layer>.caption.md; above 30 regions the legend is in the table only). Every name is a
draft: this script never marks a name approved. Nothing is uploaded.

Needs numpy and pandas; matplotlib for the map. Exit 0 done; 2 wrong usage or a stop (one sentence on stderr
after `error: `).
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib.util
import io
import json
import shutil
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

K_TOP = 12                  # genes listed per factor (the default of annotview.py build --k-top)
TOP_TERMS = 5               # marker-reference terms listed per item, when a marker reference is given
LEGEND_MAX = 30             # the legend is drawn in the figure up to this many regions; above it, in the legend table only
UNKNOWN = "unknown"
VERDICT_COLS = ["factor", "bed", "verdict", "enrichment", "residency"]
NAME_COLS = ["layer", "region", "class", "name", "status", "confidence", "pass", "genes", "n_hex", "area_um2",
             "top_factors", "evidence"]


class NamesError(ValueError):
    """A stop with one sentence for the user."""


# ---------------------------------------------------------------- the partition

def read_partition(prefix):
    """The files of one partition -> dict(df, xy, P, fids, classes, metrics). prefix: the path of its files up to
    the first ending (DIR/partition_t12-f24)."""
    from cartoagent_lite import partition as PT
    prefix = str(prefix)
    for end in (".assignments.tsv.gz", ".classes.tsv", ".metrics.json"):
        if not Path(prefix + end).is_file():
            raise NamesError(f"{prefix}{end} was not found; give --partition the path of the partition's files "
                             "without the ending, for example results/tissue-domains/partition_t12-f24.")
    try:
        df, P, fids = PT.read_assignments(prefix + ".assignments.tsv.gz")
    except PT.PartitionError as e:
        raise NamesError(str(e)) from None
    classes = pd.read_csv(prefix + ".classes.tsv", sep="\t", dtype={"class": str}, keep_default_na=False)
    metrics = json.loads(Path(prefix + ".metrics.json").read_text())
    return dict(df=df, xy=df[["x", "y"]].to_numpy(np.float64), P=P, fids=fids, classes=classes, metrics=metrics)


def region_layers(part, domains=False):
    """({layer: region id per hexagon, -1 none}, {layer: {region id: class token}}): layer `class` (ids 1.. in the
    order of the classes table) and, with domains, layer `domain` (the partition's domain numbers)."""
    df, tokens = part["df"], [str(c) for c in part["classes"]["class"]]
    if not tokens or len(set(tokens)) != len(tokens):
        raise NamesError("The classes table of the partition is empty or lists a class twice.")
    idx = {t: i + 1 for i, t in enumerate(tokens)}
    cls = np.array([idx.get(str(c), -1) for c in df["class"]], np.int64)
    layers, names = {"class": cls}, {"class": {i: t for t, i in idx.items()}}
    if domains:
        dom = df["domain"].to_numpy(np.int64)
        layers["domain"] = np.where(dom > 0, dom, -1)
        names["domain"] = {int(d): str(c) for d, c in zip(dom, df["class"]) if d > 0}
    return layers, names


# ---------------------------------------------------------------- composition and genes

def match_rows(xy, xy2, step=0.1):
    """For every row of xy the row of xy2 with the same centre, or a stop. Centres are compared on a grid of
    `step` µm and on the same grid moved by half a step, so two copies of one centre that differ in the last
    written digit always meet."""
    rows = np.full(len(xy), -1, np.int64)
    for shift in (0.0, 0.5):
        key = {tuple(k): i for i, k in enumerate(np.floor(np.asarray(xy2) / step + shift).astype(np.int64).tolist())}
        got = np.array([key.get(tuple(k), -1) for k in np.floor(np.asarray(xy) / step + shift).astype(np.int64).tolist()],
                       np.int64)
        rows = np.where(rows < 0, got, rows)
    if (rows < 0).any():
        raise NamesError(f"{int((rows < 0).sum()):,} hexagons of the partition are not in the hexagon file of the "
                         "other model; choose a model made on the same hexagons (the same number after t).")
    return rows


def gene_matrix(matrix, k, model):
    """(genes, B (G, k) float64) of a published gene-by-factor table whose columns are 0 .. k-1, or a stop."""
    cols = [str(i) for i in range(k)]
    if [str(c) for c in matrix.columns] != cols:
        raise NamesError(f"The gene table of model {model} does not have the factor columns 0 to {k - 1} of its "
                         "hexagon file, so factor numbers cannot be matched.")
    B = matrix.to_numpy(np.float64)
    if not np.isfinite(B).all() or (B < 0).any() or (B.sum(0) <= 0).any():
        raise NamesError(f"The gene table of model {model} holds a negative or missing value, or a factor with no "
                         "gene weight.")
    return [str(g) for g in matrix.index], B


def modelled_shares(lab, C, B):
    """({region id: gene shares}, gene shares of every hexagon of the frame) implied by the factors: the region's
    mean factor probabilities times the factors' gene shares."""
    Bn = B / B.sum(0, keepdims=True)

    def shares(m):
        c = C[m].mean(0)
        return Bn @ (c / max(c.sum(), 1e-300))
    return {int(r): shares(lab == r) for r in np.unique(lab[lab >= 0])}, shares(np.ones(len(lab), bool))


def counted_shares(counts, genes):
    """The same pair from counted molecules: counts {region id: {gene: count}}; the frame is all regions together."""
    idx = {g: i for i, g in enumerate(genes)}
    out, tot = {}, np.zeros(len(genes))
    for r, c in counts.items():
        v = np.zeros(len(genes))
        for g, n in c.items():
            if g in idx:
                v[idx[g]] += float(n)
        if v.sum() <= 0:
            raise NamesError(f"No molecule of the model's genes was counted in region {r}.")
        tot += v
        out[int(r)] = v / v.sum()
    return out, tot / tot.sum()


def region_evidence(lab, C, top, genes, shares, frame, n_genes, comp_top):
    """{region id: {hex, sections, comp, genes, programs, fine_domains}} of one layer, as annotview.region_evidence
    writes it. genes: [[gene, score]] with score = sqrt(share in the region) - sqrt(share in the frame), above 0."""
    from cartoagent_lite.annotview import _sig
    out, sbg = {}, np.sqrt(frame)
    for r in sorted(shares):
        m = lab == r
        comp = C[m].mean(0)
        sc = np.sqrt(shares[r]) - sbg
        rank = [j for j in np.argsort(-sc, kind="stable") if shares[r][j] > 0 and sc[j] > 0][:n_genes]
        tp = top[m]
        tp = tp[tp >= 0]
        pu, pc = np.unique(tp, return_counts=True)
        po = np.argsort(-pc, kind="stable")[:comp_top]
        out[int(r)] = dict(hex=int(m.sum()), sections=[0],
                           comp=[[int(j), round(float(comp[j]), 4)] for j in np.argsort(-comp, kind="stable")[:comp_top]],
                           genes=[[genes[j], _sig(sc[j])] for j in rank],
                           programs=[[int(pu[j]), round(float(pc[j] / len(tp)), 4)] for j in po],
                           fine_domains=[])
    return out


# ---------------------------------------------------------------- the view and its tables

def build_view(view_dir, name, xy, pitch, layers, C, top, genes, B, model_files, spec_share_min, fine=None,
               shares=None, label=None, source=None):
    """Write the annotation view of the regions: <view>/<name>.json, labels_<name>.json (kept when it is of this
    build), annotate.html and manifest.json, as annotview.build does. C: (N, k) factor probabilities; top: the top
    program per hexagon (-1 without a second model); genes, B: the gene table of the factors; fine: (genes, B) of
    the second model or None; shares: {layer: (region shares, frame shares)}, default the modelled ones.
    Returns dict(data, labels, build, regions)."""
    from cartoagent_lite import annotview as AV
    AV._id_ok(name)
    k = C.shape[1]
    factors = AV.gene_tables(genes, B, np.arange(k), K_TOP, spec_share_min=spec_share_min)
    programs = AV.gene_tables(fine[0], fine[1], np.arange(fine[1].shape[1]), K_TOP,
                              spec_share_min=spec_share_min) if fine else {}
    regions = {}
    for ln, lab in layers.items():
        sh, frame = (shares or {}).get(ln) or modelled_shares(lab, C, B)
        regions[ln] = region_evidence(lab, C, top, genes, sh, frame, AV.REGION_GENES, AV.COMP_TOP)
    n = len(xy)
    fd = np.full(n, -1, np.int64)
    bid = AV._build_id(layers, fd, [], top, [], model_files)
    out = Path(view_dir)
    dp, lp = out / f"{name}.json", out / f"labels_{name}.json"
    try:
        L = AV._load_labels(str(lp), name, bid)
    except ValueError:
        raise NamesError(f"{lp} holds labels of another set of regions; move the folder {out} aside or give "
                         "another --name.") from None
    out.mkdir(parents=True, exist_ok=True)
    mp, man = AV._manifest(str(out), name, label or name, dict(data=dp.name, labels=lp.name))
    doc = dict(name=name, build=bid, n=n, pitch=float(pitch), frame="µm of the Dataset (x right, y down)", k=int(k),
               fine_k=len(programs), x=AV._b64(xy[:, 0], "<f4"), y=AV._b64(xy[:, 1], "<f4"),
               sec=AV._b64(np.zeros(n), "<i4"), inn=AV._b64(np.ones(n), "u1"),
               layers={ln: AV._b64(v, "<i4") for ln, v in layers.items()}, top=AV._b64(top, "<i4"),
               fd=AV._b64(fd, "<i4"), regions=regions, rounds={}, factors=factors, programs=programs,
               fine_domains=[], kept=dict(fine=[], large=[]), excluded_factors=[], calibration=None,
               settings=dict(k_top=K_TOP, region_genes=AV.REGION_GENES, spec_share_min=float(spec_share_min)),
               source=source or {})
    for p, o in ((dp, doc), (lp, L), (Path(mp), man)):
        AV._dump(str(p), o)
    shutil.copyfile(AV.PAGE_SRC, out / AV.PAGE_NAME)
    return dict(data=str(dp), labels=str(lp), build=bid, regions={ln: len(r) for ln, r in regions.items()})


def top_text(comp, names):
    return "|".join(f"{j}:{names.get(int(j), str(j))}:{s:.3f}" for j, s in comp)


def composition_table(layers, tokens, C, names):
    """One row per region: layer, region, class, n_hex, top_factors, then the mean probability of every factor."""
    rows = []
    for ln, lab in layers.items():
        for r in np.unique(lab[lab >= 0]):
            c = C[lab == r].mean(0)
            top = [(int(j), float(c[j])) for j in np.argsort(-c, kind="stable")[:5]]
            rows.append([ln, int(r), tokens[ln][int(r)], int((lab == r).sum()), top_text(top, names)]
                        + [round(float(v), 5) for v in c])
    return pd.DataFrame(rows, columns=["layer", "region", "class", "n_hex", "top_factors"]
                        + [f"p{j}" for j in range(C.shape[1])])


def markers_table(doc, tokens, how):
    rows = [[ln, int(r), tokens[ln][int(r)], i + 1, g, s, how]
            for ln, R in doc["regions"].items() for r, e in sorted(R.items(), key=lambda t: int(t[0]))
            for i, (g, s) in enumerate(e["genes"])]
    return pd.DataFrame(rows, columns=["layer", "region", "class", "rank", "gene", "score", "genes_from"])


def names_table(doc, labels, area_of_hex=None):
    """The names table of the regions: one row per region of every layer. status is `draft` for a named region and
    `unnamed` for one with no label or the label unknown; never approved."""
    from cartoagent_lite.factor_catalog import cited_genes
    L = labels.get("labels", {})
    fname = {int(i): e["label"] for i, e in L.get("factor", {}).items() if e.get("label")}
    tokens = (doc.get("source") or {}).get("tokens") or {}
    rows = []
    for ln, R in doc["regions"].items():
        for r, e in sorted(R.items(), key=lambda t: int(t[0])):
            lab = L.get(f"region_{ln}", {}).get(str(r)) or {}
            name = str(lab.get("label") or "")
            named = bool(name) and name.lower() != UNKNOWN
            rows.append([ln, int(r), (tokens.get(ln) or {}).get(str(r), ""), name, "draft" if named else "unnamed",
                         lab.get("confidence", ""), lab.get("pass", ""), ", ".join(cited_genes(lab.get("evidence"))),
                         e["hex"], round(e["hex"] * area_of_hex, 1) if area_of_hex else "",
                         top_text(e["comp"], fname), lab.get("evidence", "")])
    return pd.DataFrame(rows, columns=NAME_COLS)


def region_colors(n):
    """n colours for regions as '#rrggbb': the strong, then the pale colours of matplotlib's tab20 and the colours of
    tab20b, without the greys (grey is kept for 'in no region'); with more regions than colours the list repeats."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_hex
    tab = plt.get_cmap("tab20").colors
    cols = [tab[i] for i in list(range(0, 20, 2)) + list(range(1, 20, 2)) if i not in (14, 15)]
    cols += list(plt.get_cmap("tab20b").colors)
    return [to_hex(cols[i % len(cols)]) for i in range(n)]


def draw_names(xy, lab, entries, path, dpi=200, legend=True):
    """Hexagons coloured by region (entries: [(region id, text)]), the names in a legend beside the map when
    `legend`; hexagons in no region light grey; y points down. No caption text in the figure. Returns the colours."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from cartoagent_lite.partition import UNDER_FLOOR
    palette = region_colors(len(entries))
    w, h = np.ptp(xy[:, 0]) or 1.0, np.ptp(xy[:, 1]) or 1.0
    fh = float(np.clip(6.0 * h / w, 2.5, 9.0))
    fw = float(np.clip(fh * w / h, 3.0, 7.0))
    fig, ax = plt.subplots(figsize=(fw, fh))
    size = max(0.1, (72.0 * min(fw / w, fh / h) * np.sqrt(w * h / max(len(xy), 1))) ** 2 * 0.35)
    none = lab < 0
    ax.scatter(xy[none, 0], xy[none, 1], s=size, c=UNDER_FLOOR, linewidths=0, rasterized=True)
    handles = []
    for i, (r, text) in enumerate(entries):
        m = lab == r
        col = palette[i]
        ax.scatter(xy[m, 0], xy[m, 1], s=size, color=col, linewidths=0, rasterized=True)
        handles.append(Line2D([], [], marker="s", ls="", color=col, markersize=6, label=text))
    handles.append(Line2D([], [], marker="s", ls="", color=UNDER_FLOOR, markersize=6, label="in no region"))
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xlabel("x (µm)", fontsize=7)
    ax.set_ylabel("y (µm)", fontsize=7)
    ax.tick_params(labelsize=6)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if legend:
        ax.legend(handles=handles, title="Draft names", loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=6.5,
                  title_fontsize=7, frameon=False, ncol=1 if len(handles) <= 16 else 2)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")          # tight: a long name stays inside the picture
    plt.close(fig)
    return palette


# ---------------------------------------------------------------- the Dataset

def _hexagons(catalog, model, catalog_dir, xy):
    """(C (N, k), top factor per hexagon) of a model on the partition's hexagons, read from its hexagon file."""
    from cartoagent_lite import partition as PT
    try:
        xy2, P, fids, lab0, _src = PT.hexagon_arrays(catalog, model, catalog_dir=catalog_dir, say=print)
    except PT.PartitionError as e:
        raise NamesError(str(e)) from None
    if not np.array_equal(fids, np.arange(len(fids))):
        raise NamesError(f"The factor columns of model {model} are not numbered 0 to {len(fids) - 1}.")
    rows = match_rows(xy, xy2)
    return P[rows].astype(np.float64), fids[lab0][rows].astype(np.int64)


def _gene_table(catalog, model, work):
    """(genes, matrix DataFrame, path of the copy in work, link) of a model's published gene-by-factor table."""
    from cartoagent_lite import annotate_labels as al
    from cartoagent_lite import datasets as ds
    entry = catalog.factor(model)
    try:
        got = al.read_inputs(catalog, model, ds.model_family(model, entry), Path(work) / "region-names" / model)
    except al.AnnotateError as e:
        raise NamesError(str(e)) from None
    return got["matrix"], str(got["model"]), got["model_link"]


def molecule_counts(binary, catalog, model, geojson, layer, ids, work):
    """{region id: {gene: molecules}} inside the partition's outlines of one layer, read with punkst. ids: {ROI
    title: region id}."""
    from cartoagent_lite import region_counts as rc
    feats = [f for f in json.loads(Path(geojson).read_text())["features"]
             if f["properties"].get("level") == layer and f["properties"]["title"] in ids]
    if len(feats) != len(ids):
        raise NamesError(f"{geojson} does not hold an outline for every {layer} of the partition.")
    roi = Path(work) / "region-names" / f"{layer}.rois.geojson"
    roi.parent.mkdir(parents=True, exist_ok=True)
    roi.write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    _tables, _plan, exports = rc.region_tables(binary, catalog, model, [str(roi)], Path(work) / "region-names",
                                               pool=False, note=lambda fmt, *a: print(fmt % a, file=sys.stderr))
    out = {}
    for title, path in exports.items():
        t = rc.read_export(path, ["gene", "count"])
        out[ids[title]] = t.groupby("gene")["count"].sum().to_dict()
    return out


def _dataset_names(catalog, model, k):
    """{factor: (name, where it is from)} of the Dataset's own names table; {} when it has none."""
    from cartoagent_lite import annotate_labels as al
    try:
        cur = al.current_names(catalog, model, range(k))
    except Exception:
        return {}
    said = {"catalog_alias": "the Dataset's reviewed names table", "alias_ai": "the Dataset's names table written "
            "by an AI (a draft)"}
    return {int(f): (v["current"], said[v["source"]]) for f, v in cur.items() if v["source"] in said}


def _open(dataset, catalog_dir):
    from cartoagent_lite import partition as PT
    return PT._open(dataset, catalog_dir)


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(prog="region_names.py", description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("inputs", help="write the annotation view, the tables and the evidence packets of the regions")
    i.add_argument("--partition", required=True, metavar="PREFIX",
                   help="the path of the partition's files without the ending (DIR/partition_t12-f24)")
    i.add_argument("--dataset", required=True, metavar="ADDRESS", help="the Dataset of the partition: an id, an "
                   "s3:// or https:// address of its catalog.yaml, or a CartoScope link")
    i.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset from a local copy of its folder")
    i.add_argument("--model", help="the model whose factors give the composition and the genes (default: the "
                   "model of the partition)")
    i.add_argument("--fine-model", help="a second model on the same hexagons, shown as the loop's programs")
    i.add_argument("--domains", action="store_true", help="add every domain of the partition as a second layer")
    i.add_argument("--genes", choices=("model", "molecules"), default="model", help="where region genes come from: "
                   "the factors' gene tables (default, no punkst), or the molecules inside the outlines (punkst)")
    i.add_argument("--markers", metavar="FILE", help="the user's marker reference; its hits are added to the packets")
    i.add_argument("--top-terms", type=int, default=TOP_TERMS, help="marker-reference terms listed per item "
                   f"(default {TOP_TERMS})")
    i.add_argument("--spec-share-min", type=float, default=None, help="a gene is listed as specific to a factor "
                   "only with at least this share of it (default: half of an even share, 1 / (2 x genes))")
    i.add_argument("--round", dest="round_no", type=int, default=1, help="the round of the region packets "
                   "(default 1)")
    i.add_argument("--no-dataset-names", action="store_true", help="do not take the Dataset's own factor names as "
                   "pass 1 of the labels")
    i.add_argument("--out-dir", default="results/spatial-annotation", metavar="DIR", help="results folder")
    i.add_argument("--name", help="first part of the file names (default: the last part of --partition)")
    i.add_argument("--work", default="work", metavar="DIR", help="working files (copies of the gene tables; with "
                   "--genes molecules punkst's files)")
    i.add_argument("--punkst", metavar="PATH", help="the punkst program, for --genes molecules")
    n = sub.add_parser("names", help="write the names table and the map with the names in its legend")
    n.add_argument("--view", required=True, metavar="DIR", help="the <name>.view folder")
    n.add_argument("--name", required=True)
    n.add_argument("--out-dir", metavar="DIR", help="results folder (default: the folder that holds the view)")
    n.add_argument("--no-plot", action="store_true", help="no map")
    n.add_argument("--dpi", type=int, default=200, help="PNG resolution (default 200)")
    return p


def _inputs(args):
    from cartoagent_lite import annotview as AV
    from cartoagent_lite import catalog as CT
    from cartoagent_lite import datasets as ds
    from cartoagent_lite import partition as PT
    from cartoagent_lite.tables import write_tsv
    part = read_partition(args.partition)
    name = args.name or Path(args.partition).name
    out, work = Path(args.out_dir), Path(args.work)
    view = out / f"{name}.view"
    catalog = _open(args.dataset, args.catalog_dir)
    pmodel = str(part["metrics"].get("model") or "")
    model = ds.canonical_model_id(args.model or pmodel)
    if not model:
        raise NamesError("The partition's metrics file names no model; give --model.")
    xy, pitch = part["xy"], float(part["metrics"].get("hex_pitch") or 0)
    if pitch <= 0:
        raise NamesError("The partition's metrics file gives no hexagon spacing.")
    layers, tokens = region_layers(part, args.domains)
    if model == pmodel:
        C = part["P"].astype(np.float64)
        if not np.array_equal(part["fids"], np.arange(C.shape[1])):
            raise NamesError(f"The factor columns of model {model} are not numbered 0 to {C.shape[1] - 1}.")
    else:
        C, _top = _hexagons(catalog, model, args.catalog_dir, xy)
    matrix, mfile, mlink = _gene_table(catalog, model, work)
    genes, B = gene_matrix(matrix, C.shape[1], model)
    fine, top, model_files, flink = None, np.full(len(xy), -1, np.int64), [mfile], None
    if args.fine_model:
        fmodel = ds.canonical_model_id(args.fine_model)
        FC, top = _hexagons(catalog, fmodel, args.catalog_dir, xy)
        fmat, ffile, flink = _gene_table(catalog, fmodel, work)
        fine = gene_matrix(fmat, FC.shape[1], fmodel)
        model_files.append(ffile)
    spec = args.spec_share_min if args.spec_share_min is not None else 1.0 / (2 * len(genes))
    if not 0 <= spec < 1 or args.top_terms < 1 or args.round_no < 1:
        raise NamesError("--spec-share-min must be at least 0 and under 1, and --top-terms and --round at least 1.")
    shares = None
    if args.genes == "molecules":
        from cartoagent_lite import molecules as M
        binary = M.reader(str(work), args.punkst)      # None: the molecules are read with Python (slower)
        print(f"punkst: {binary or 'not run'}")
        gj, shares = args.partition + ".geojson", {}
        if not Path(gj).is_file():
            raise NamesError(f"{gj} was not found; --genes molecules reads the outlines of the partition from it.")
        feats = json.loads(Path(gj).read_text())["features"]
        for ln in layers:
            ids = ({f["properties"]["title"]: next(i for i, t in tokens["class"].items()
                                                   if t == f["properties"].get("class_token"))
                    for f in feats if f["properties"].get("level") == "class"} if ln == "class" else
                   {f["properties"]["title"]: int(f["properties"]["domain_id"])
                    for f in feats if f["properties"].get("level") == "domain"})
            shares[ln] = counted_shares(molecule_counts(binary, catalog, model, gj, ln, ids, work), genes)
    source = dict(route="a quick partition of a deployed Dataset, no fit", dataset=catalog.address.catalog_id,
                  partition=str(Path(args.partition).resolve()), model=model, fine_model=args.fine_model or None,
                  genes_from=args.genes, tokens={ln: {str(i): t for i, t in d.items()} for ln, d in tokens.items()})
    res = build_view(view, name, xy, pitch, layers, C, top, genes, B, model_files, spec, fine=fine, shares=shares,
                     label=f"{catalog.address.catalog_id} {model}", source=source)
    doc = AV._read_doc(str(view), name)
    (view / "genes.txt").write_text("gene\n" + "\n".join(genes) + "\n")
    if fine:
        (view / "genes.programs.txt").write_text("gene\n" + "\n".join(fine[0]) + "\n")
    verdicts = view / "no_home_check.pair_verdicts.tsv"
    verdicts.write_text("\t".join(VERDICT_COLS) + "\n")
    labels = json.loads(Path(res["labels"]).read_text())
    dnames = {} if args.no_dataset_names else _dataset_names(catalog, model, C.shape[1])
    quiet = io.StringIO()
    pnames = _dataset_names(catalog, fmodel, FC.shape[1]) if fine and not args.no_dataset_names else {}
    have = labels.get("labels", {})
    ent = {kind: {str(f): dict(label=n, confidence=CT.PROVISIONAL,
                               evidence=f"genes: none cited (provisional) | sources: {src} | round 0")
                  for f, (n, src) in d.items()}
           for kind, d in (("factor", dnames), ("program", pnames)) if d and not have.get(kind)}
    if ent:
        with contextlib.redirect_stdout(quiet):
            AV.merge_labels(str(view), name, dict(name=name, build=res["build"], labels=ent), 1)
    cat = CT.load_catalog(args.markers) if args.markers else dict(
        path="no marker reference", sha256=hashlib.sha256(b"").hexdigest(), terms=[])
    uni = dict(universe=fine[0] if fine else genes, region_universe=genes if fine else None, top=args.top_terms)
    packets = {"factors": out / f"{name}.packets.factors.json", "regions": out / f"{name}.packets.regions.json"}
    with contextlib.redirect_stdout(quiet), contextlib.redirect_stderr(quiet):
        CT.evidence(str(view), name, cat, round_no=0, out=str(packets["factors"]), **uni)
        CT.evidence(str(view), name, cat, round_no=args.round_no, out=str(packets["regions"]),
                    verdicts=str(verdicts), kinds=["region"], **uni)
    fnames = {f: n for f, (n, _s) in dnames.items()}
    paths = [view, write_tsv(composition_table(layers, tokens, C, fnames), out / f"{name}.composition.{model}.tsv")]
    if fine:
        paths.append(write_tsv(composition_table(layers, tokens, FC,
                                                 {f: n for f, (n, _s) in pnames.items()}), out / f"{name}.composition.{fmodel}.tsv"))
    paths.append(write_tsv(markers_table(doc, tokens, args.genes), out / f"{name}.markers.tsv"))
    paths += list(packets.values())
    labels = json.loads(Path(res["labels"]).read_text())
    paths.append(write_tsv(names_table(doc, labels, PT.hex_area_um2(pitch)), out / f"{name}.names.tsv"))
    st = out / f"{name}.settings.txt"
    st.write_text("\n".join([
        f"Dataset: {catalog.address.catalog_id}", f"partition: {Path(args.partition).resolve()}",
        f"model of the partition: {pmodel}", f"model of the composition and the genes: {model} ({mlink})",
        f"second model (programs): {args.fine_model or 'none'}" + (f" ({flink})" if flink else ""),
        "regions: " + "; ".join(f"layer {ln}, {n} regions" for ln, n in res["regions"].items()),
        f"hexagons: {len(xy):,}, of which in no region (under the size floor): {int((layers['class'] < 0).sum()):,}",
        f"region genes from: {args.genes}" + (" (the factors' gene tables weighted by the region's mean factor "
                                              "probabilities; no molecule was read)" if args.genes == "model" else
                                              " (molecules inside the partition's outlines, read with punkst)"),
        f"genes listed per region: {AV.REGION_GENES}; per factor: {K_TOP}; factors listed per region: {AV.COMP_TOP}",
        f"specific-gene share floor: {spec:g}" + ("" if args.spec_share_min is not None else
                                                  f" (half of an even share over {len(genes)} genes)"),
        f"marker reference: {args.markers or 'none'}" + (f"; terms listed per item: {args.top_terms}"
                                                         if args.markers else ""),
        "factor names at the start: " + ("none" if not dnames else sorted({s for _n, s in dnames.values()})[0]
                                         + ", merged as pass 1, provisional")
        + ("; the programs' names the same way" if pnames else ""),
        f"round of the region packets: {args.round_no}", f"build: {res['build']}",
        "Not measured on this route: the home check (every light is grey), fine domains, sections (the frame is "
        "one section, 0), agreement over repeated fits.", "Every name is a draft until the user approves it."])
        + "\n", encoding="utf-8")
    paths.append(st)
    print(f"{len(xy):,} hexagons; " + "; ".join(f"layer {ln}: {n} regions" for ln, n in res["regions"].items())
          + f"; model {model}" + (f", programs {args.fine_model}" if fine else "") + f"; build {res['build']}")
    print(f"Region genes are from the {'factor gene tables' if args.genes == 'model' else 'molecules'}.")
    print("Read the region packets, write a proposals file and merge it with catalog.py merge; then run "
          "region_names.py names. Every name is a draft.")
    for p_ in paths:
        print(p_)
    return 0


def _names(args):
    from cartoagent_lite import annotview as AV
    from cartoagent_lite import partition as PT
    from cartoagent_lite.tables import write_tsv
    view, name = Path(args.view), args.name
    try:
        doc = AV._read_doc(str(view), name)
        labels = AV._load_labels(str(view / f"labels_{name}.json"), name, doc["build"])
    except ValueError as e:
        raise NamesError(f"The view cannot be read ({e}).") from None
    out = Path(args.out_dir) if args.out_dir else view.parent
    out.mkdir(parents=True, exist_ok=True)
    t = names_table(doc, labels, PT.hex_area_um2(doc["pitch"]))
    paths = [write_tsv(t, out / f"{name}.names.tsv")]
    xy = np.column_stack([AV._unb64(doc["x"], "<f4"), AV._unb64(doc["y"], "<f4")]).astype(np.float64)
    for ln in doc["regions"]:
        rows = t[t["layer"] == ln]
        if args.no_plot:
            continue
        lab = AV._unb64(doc["layers"][ln], "<i4").astype(np.int64)
        entries = [(int(r.region), f"{r['class'] or r.region}  {r['name'] or 'unnamed'}") for _i, r in rows.iterrows()]
        png = out / f"{name}.names.{ln}.png"
        in_figure = len(rows) <= LEGEND_MAX
        colors = draw_names(xy, lab, entries, png, dpi=args.dpi, legend=in_figure)
        leg = out / f"{name}.names.{ln}.legend.tsv"
        with open(leg, "w", encoding="utf-8") as fh:
            fh.write("region\tcolor\tname\n")
            for (r, text), col in zip(entries, colors):
                fh.write(f"{r}\t{col}\t{text}\n")
        repeats = len(set(colors)) < len(colors)
        cap = out / f"{name}.names.{ln}.caption.md"
        src = doc.get("source") or {}
        cap.write_text(f"Regions of {src.get('dataset', name)} (layer {ln}: {len(rows)} regions of a quick partition, "
                       f"model {src.get('model', '')}), coloured by region. "
                       + ("The names are in the legend. " if in_figure else
                          f"With {len(rows)} regions the legend is not drawn: the colour and name of each region "
                          f"are in {leg.name}. ")
                       + ("There are more regions than colours, so some colours are used twice: tell such regions "
                          "apart by position and the legend table. " if repeats else "") +
                       f"{int((rows['status'] == 'draft').sum())} names are drafts proposed by an agent from the "
                       "genes and the factor make-up of each region; none is approved, and "
                       f"{int((rows['status'] == 'unnamed').sum())} regions have no name. Light grey hexagons are "
                       "in no region (under the size floor of the partition). y points down. The regions are not "
                       "tested for stability over repeated fits, and no home check was run.\n", encoding="utf-8")
        paths += [png, leg, cap]
    n = int((t["status"] == "draft").sum())
    print(f"{len(t)} regions: {n} with a draft name, {len(t) - n} unnamed. No name is approved.")
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: region_names.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import datasets as ds
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite import pmtiles_read as T
    args = _parser().parse_args(argv)
    try:
        return _inputs(args) if args.cmd == "inputs" else _names(args)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (cartostore.StoreError, ds.DatasetsError, T.TilesError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, FileNotFoundError) as e:   # NamesError, punkst_run.PunkstError, regions.RegionsError,
        msg = str(e)                               # and the refusals of annotview and catalog
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
