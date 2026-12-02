#!/usr/bin/env python3
# Provenance: the gene sets (their file, the command-line form and the matching labels), the shares table, its
#   summary per set and layer, and the matching recomputed from another file are moved from seqscope/cartoagent
#   cartoagent/markershares.py (GeneSet, parse_match, read_gene_sets, parse_gene_set_args, combine, all_genes,
#   apply_match_file, items_for, resolve_targets, matching_ks, shares, per_column, matching_mask, has_match,
#   match_summary, recompute_matching), MIT, at 5aa9141. Transform: adapt (errors are MarkerSharesError, notes go to a
#   `note` callback, a layer is composition.Layer; recompute_matching no longer fails on a table whose `match`
#   column is empty). The plain bar figure, the caption, the settings file and the script are new. See
#   PROVENANCE.tsv.
"""marker_shares — where the molecules of marker genes go: for each gene set, the share of its molecules that each
label of a layer receives inside regions.

    python3 cartoagent_lite/marker_shares.py --dataset ADDRESS --models LAYER[,LAYER] \
        (--gene-sets FILE | --gene-set NAME=G1,G2 ..) --rois FILE [FILE ..] [--box NAME=xmin,ymin,xmax,ymax ..] \
        [--out-dir DIR] [--work DIR]

A gene set is a few marker genes of one cell type or structure. Give the sets on the command line (--gene-set
NAME=G1,G2, repeatable) or in a gene-sets file (tab-separated; '#' lines and blank lines are skipped; columns read by
name):

    set       gene              match
    Immune    PTPRC,CD3E,MS4A1  t12-f48:10,13,17;cells-cell:LymphocyteInfiltrate
    Tubule    UMOD              t12-f48:0,2
    Tubule    AQP2,GATM

- `set` and `gene` are needed; a `gene` cell may hold a comma list. The sets keep the file's order.
- `match` (optional): the labels that count as the set's own, in items separated by ';': `LAYER:T,T` or `T,T` (no
  layer: every layer that has no item of its own). A label T is a number K or a label name; with --groups, a group
  name. An item for a model also holds for its `-cell` layer unless that layer has an item of its own. Which labels
  match is the user's decision: the file records it. Names that hold ',' or ';' must be given as K.
- `class` (optional) is read by the installed command's marker ceiling only.

The molecules inside each region are read with punkst, with every layer of --models on each molecule (as
composition.py and crosstab.py read them); only the molecules of the sets' genes are counted.

Table <name>.marker-shares.tsv, one row per set, layer, unit and label: set layer K name mass fraction coverage
roi|gene n_molecules matching color total_mass labeled_mass genes match. The same numbers as the installed command's
`composition --gene-sets`:
- unit (column roi, or gene with --per gene): the region, or the marker gene, the row sums; `pooled` sums all of them;
- mass: the set's molecules the label receives. Default: each molecule counts once, for its most probable label
  (K1). --soft: a molecule is shared among its up to three most probable labels by their probabilities;
- K -1 `No call`: the molecules no label receives (no label of that layer; with --soft also the probability left
  beyond the third label), so that the fractions of a set, layer and unit add up to 1;
- fraction = mass / the set's molecules in the unit (total_mass); coverage = labelled mass / total_mass;
- n_molecules: the molecules whose most probable label is K; matching: the label is one of the set's matching labels
  in this layer (empty when the match names none for the layer).

<name>.marker-shares.summary.tsv gives per set, layer and unit the share in the matching labels (match_share) and,
when coverage is below 1, the same share of the labelled molecules only (match_share_of_labelled). Other results:
<name>.marker-shares.{png,pdf} (one bar per set and unit for each layer, no caption text in the figure),
<name>.marker-shares.caption.md and <name>.marker-shares.settings.txt. Working files go to --work.
Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

Shares describe; they are not tests.
"""

from __future__ import annotations

import argparse
import importlib.util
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

POOLED = "pooled"
NO_CALL = "No call"
NO_CALL_K = -1
NO_CALL_HEX = "#ffffff"
PER = ("roi", "gene")
COLUMNS = ["set", "layer", "K", "name", "mass", "fraction", "coverage", "<per>", "n_molecules", "matching"]
SUMMARY_COLS = ["set", "layer", "<per>", "total_mass", "coverage", "no_call_share", "match_share",
                "match_share_of_labelled", "matching_labels"]
DEFAULT_TOP = 8               # labels drawn per layer before the rest is one grey segment
DEFAULT_MIN_FRACTION = 0.05   # a label below this share in every bar goes to the grey segment


class MarkerSharesError(ValueError):
    """A stop with one sentence for the user."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


def columns(per):
    """The columns of a shares table made with --per `per`."""
    return [per if c == "<per>" else c for c in COLUMNS]


# ---------------------------------------------------------------- gene sets

@dataclass
class GeneSet:
    name: str
    genes: list = field(default_factory=list)
    match: list = field(default_factory=list)     # [(layer key or None, [labels])]
    match_text: str = ""
    klass: str = None                             # the `class` column (the installed command's ceiling)


def _key(layer):
    """Layer id compared in any spelling (t12_f48 = t12-f48, any case)."""
    return str(layer).strip().lower().replace("_", "-")


def parse_match(text, layers=None):
    """`match` text -> [(layer key or None, [labels])]. An item 'X:T,T' is read as LAYER:labels when X has no space
    (or, given `layers`, when X names one of them, '-cell' included); else the whole item is labels."""
    out = []
    known = {_key(lid) for lid in layers or ()}
    for item in str(text or "").split(";"):
        item = item.strip()
        if not item:
            continue
        layer, sep, rest = item.partition(":")
        lk = _key(layer)
        if sep and layer.strip() and (lk in known or (not known and " " not in layer.strip())):
            targets = [t.strip() for t in rest.split(",") if t.strip()]
            if not targets:
                raise MarkerSharesError(f"The match item '{item}' names no label after '{layer}:'.")
            out.append((lk, targets))
        else:
            out.append((None, [t.strip() for t in item.split(",") if t.strip()]))
    return out


def _split_genes(cell):
    return [g.strip() for g in str(cell).replace(" ", ",").split(",") if g.strip() and g.strip().lower() != "nan"]


def read_gene_sets(path):
    """[GeneSet] from a gene-sets file (module doc), in file order. Stops on a missing column or an empty set."""
    p = Path(path)
    if not p.is_file():
        raise MarkerSharesError(f"The gene-sets file {path} was not found.")
    df = pd.read_csv(p, sep="\t", comment="#", dtype=str, keep_default_na=False, skip_blank_lines=True)
    df.columns = [str(c).strip().lower() for c in df.columns]
    miss = [c for c in ("set", "gene") if c not in df.columns]
    if miss:
        raise MarkerSharesError(f"The gene-sets file {path} needs the columns set and gene; it lacks "
                                f"{', '.join(miss)} (it has {', '.join(df.columns)}).")
    sets = {}
    for r in df.itertuples(index=False):
        name = str(r.set).strip()
        if not name:
            continue
        gs = sets.setdefault(name, GeneSet(name))
        for g in _split_genes(r.gene):
            if g not in gs.genes:
                gs.genes.append(g)
        m = str(getattr(r, "match", "") or "").strip()
        if m and m not in gs.match_text.split(";"):
            gs.match_text = ";".join(x for x in (gs.match_text, m) if x)
        k = str(getattr(r, "class", "") or "").strip()
        if k:
            if gs.klass and gs.klass != k:
                raise MarkerSharesError(f"In {path} the set '{name}' has two classes ('{gs.klass}', '{k}').")
            gs.klass = k
    out = list(sets.values())
    for gs in out:
        if not gs.genes:
            raise MarkerSharesError(f"In {path} the set '{gs.name}' has no genes.")
        gs.match = parse_match(gs.match_text)
    if not out:
        raise MarkerSharesError(f"The gene-sets file {path} holds no gene set.")
    return out


def parse_gene_set_args(specs):
    """--gene-set NAME=G1,G2 values -> [GeneSet] (no match)."""
    out = []
    for spec in specs or []:
        name, sep, genes = str(spec).partition("=")
        gl = _split_genes(genes)
        if not sep or not name.strip() or not gl:
            raise MarkerSharesError(f"--gene-set needs NAME=G1,G2, not '{spec}'.")
        out.append(GeneSet(name.strip(), list(dict.fromkeys(gl))))
    return out


def combine(*groups):
    """The lists of GeneSet one after the other; a set name given twice stops."""
    out, seen = [], set()
    for grp in groups:
        for gs in grp or []:
            if gs.name in seen:
                raise MarkerSharesError(f"The gene set '{gs.name}' is given twice.")
            seen.add(gs.name)
            out.append(gs)
    return out


def all_genes(sets):
    """Every marker gene of the sets, in order, once."""
    return list(dict.fromkeys(g for gs in sets for g in gs.genes))


def apply_match_file(sets, path):
    """Replace the match of `sets` by the `match` column of a gene-sets file (by set name)."""
    other = {gs.name: gs for gs in read_gene_sets(path)}
    for gs in sets:
        if gs.name in other:
            gs.match, gs.match_text = other[gs.name].match, other[gs.name].match_text
    return sets


# ---------------------------------------------------------------- the matching labels

def items_for(match, layer_id):
    """The match labels that hold for `layer_id`: its own items, else its model's (for '<model>-cell'), else the
    items without a layer. None when nothing holds."""
    lk = _key(layer_id)
    own = [t for k, ts in match if k == lk for t in ts]
    if own:
        return own
    if lk.endswith("-cell"):
        base = [t for k, ts in match if k == lk[:-len("-cell")] for t in ts]
        if base:
            return base
    free = [t for k, ts in match if k is None for t in ts]
    return free or None


def resolve_targets(targets, names, layer_id, strict=True, groups=None, note=_quiet):
    """The set of K for `targets` (K numbers or names, any case) given {K: name}. groups: {group name: [K]}, so that
    a group name stands for its member K. An unknown target stops when strict, else it is skipped with a note."""
    by_name = {}
    for k, n in names.items():
        by_name.setdefault(str(n).strip().lower(), set()).add(int(k))
    gl = {str(g).strip().lower(): set(map(int, ks)) for g, ks in (groups or {}).items()}
    out, bad = set(), []
    for t in targets:
        s = str(t).strip()
        try:
            k = int(s)
        except ValueError:
            k = None
        if k is not None and k in names:
            out.add(k)
        elif s.lower() in by_name:
            out |= by_name[s.lower()]
        elif s.lower() in gl:
            out |= gl[s.lower()]
        else:
            bad.append(s)
    if bad:
        msg = (f"match for layer {layer_id}: {', '.join(bad)} is not a label of the layer (labels: "
               + ", ".join(f"{k}:{names[k]}" for k in sorted(names)[:40]) + (" ..." if len(names) > 40 else "") + ")")
        if strict:
            raise MarkerSharesError(msg + ".")
        note("%s; skipped", msg)
    return out


def matching_ks(gs, layer_id, names, groups=None, note=_quiet):
    """The set of matching K of a GeneSet in a layer, or None when its match says nothing about the layer. The labels
    of an item that names the layer must exist (else a stop); those of an item without a layer may be missing in
    some layers."""
    targets = items_for(gs.match, layer_id)
    if targets is None:
        return None
    own = any(k is not None for k, _ in gs.match if k in (_key(layer_id), _key(layer_id).removesuffix("-cell")))
    return resolve_targets(targets, names, layer_id, strict=own, groups=groups, note=note)


# ---------------------------------------------------------------- the shares

def _unit_rows(g, lid, hard, n):
    """total, labelled mass, mass per K (0..n-1), n_molecules per K, molecules with no K1, No call mass."""
    from cartoagent_lite import composition as C
    total = float(g["count"].sum())
    mass = np.zeros(n)
    for k, w in C.slots(g, lid, hard):
        ok = k >= 0
        if ok.any():
            mass += np.bincount(k[ok], weights=w[ok], minlength=n)[:n]
    k1 = g[f"{lid}_K1"].to_numpy().astype(np.int64)
    nmol = np.bincount(k1[k1 >= 0], minlength=n)[:n]
    lab = float(mass.sum())
    return total, lab, mass, nmol, int((k1 < 0).sum()), max(total - lab, 0.0)


def shares(df, layers, sets, hard=True, per="roi", identity=None, groups=None, note=_quiet):
    """Long shares table (module doc) of a molecule table `df` (columns count roi gene <layer>_K1 ..) for the layers
    `layers` (composition.Layer: id, n_labels, names, colors). per: 'roi' or 'gene' (rows per region or per marker
    gene, besides the pooled rows). identity: more columns with one value each. groups: {layer id: {group name: [K]}}
    for group names in the match."""
    from cartoagent_lite import composition as C
    if per not in PER:
        raise MarkerSharesError(f"--per must be one of {', '.join(PER)}, not '{per}'.")
    gene = df["gene"].astype(str)
    rows = []
    for lay in layers:
        if f"{lay.id}_K1" not in df.columns:
            raise MarkerSharesError(f"The molecule table has no columns for the layer {lay.id}.")
        n = C.n_labels(lay, [df[f"{lay.id}_K1"].to_numpy().astype(np.int64)], note)
        names, colors = C.names_colors(lay, n)
        nm = dict(enumerate(names))
        for gs in sets:
            sub = df[gene.isin(gs.genes).to_numpy()]
            ks = matching_ks(gs, lay.id, nm, groups=(groups or {}).get(lay.id), note=note)
            if not len(sub):
                note("set %s: no molecules of %s in the table", gs.name, ", ".join(gs.genes))
            units = [(POOLED, sub)]
            if per == "roi":
                units += [(str(r), g) for r, g in sub.groupby("roi", sort=False, observed=True)]
            else:
                sg = sub["gene"].astype(str)
                units += [(gn, sub[(sg == gn).to_numpy()]) for gn in gs.genes]
            for unit, g in units:
                total, lab, mass, nmol, n_nc, nocall = _unit_rows(g, lay.id, hard, n)
                frac = (mass / total) if total > 0 else np.full(n, np.nan)
                cov = lab / total if total > 0 else np.nan
                match = (pd.Series([k in ks for k in range(n)], dtype=object) if ks is not None
                         else pd.Series([None] * n, dtype=object))
                base = {"set": gs.name, "layer": lay.id}
                rows.append(pd.DataFrame({
                    **base, "K": np.arange(n), "name": names, "mass": mass, "fraction": frac, "coverage": cov,
                    per: unit, "n_molecules": nmol, "matching": match, "color": colors,
                    "total_mass": total, "labeled_mass": lab}))
                rows.append(pd.DataFrame([{
                    **base, "K": NO_CALL_K, "name": NO_CALL, "mass": nocall,
                    "fraction": nocall / total if total > 0 else np.nan, "coverage": cov, per: unit,
                    "n_molecules": n_nc, "matching": False if ks is not None else None, "color": NO_CALL_HEX,
                    "total_mass": total, "labeled_mass": lab}]))
    cols = columns(per) + ["color", "total_mass", "labeled_mass"]
    out = pd.concat(rows, ignore_index=True)[cols] if rows else pd.DataFrame(columns=cols)
    info = {gs.name: gs for gs in sets}
    out["genes"] = out["set"].map(lambda s: ",".join(info[s].genes))
    out["match"] = out["set"].map(lambda s: info[s].match_text)
    for c, v in (identity or {}).items():
        out[c] = v
    return out


def per_column(tab):
    """'roi' or 'gene': the unit column of a shares table."""
    for c in PER:
        if c in tab.columns:
            return c
    raise MarkerSharesError("This is not a marker-shares table: it has neither a roi nor a gene column.")


def _truthy(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    s = str(v).strip().lower()
    if s in ("true", "1", "yes", "t"):
        return True
    if s in ("false", "0", "no", "f"):
        return False
    return None


def matching_mask(tab):
    """Boolean Series: the rows whose `matching` is true (missing -> False)."""
    return tab["matching"].map(lambda v: _truthy(v) is True).astype(bool)


def has_match(tab):
    """Boolean Series: the rows of a (set, layer) for which the table records a match (true or false)."""
    return tab["matching"].map(lambda v: _truthy(v) is not None).astype(bool)


def match_summary(tab):
    """One row per set, layer and unit: set layer <per> total_mass coverage no_call_share match_share
    match_share_of_labelled matching_labels. match_share is NaN when no match is recorded for the layer;
    match_share_of_labelled (= match_share / coverage) only when coverage is below 1."""
    per = per_column(tab)
    t = tab.copy()
    t["_m"] = matching_mask(t)
    t["_h"] = has_match(t)
    rows = []
    for (s, lid, u), g in t.groupby(["set", "layer", per], sort=False):
        tot = float(g["total_mass"].iloc[0])
        cov = float(g["coverage"].iloc[0]) if pd.notna(g["coverage"].iloc[0]) else np.nan
        known = bool(g["_h"].any())
        ms = float(g.loc[g["_m"], "fraction"].sum()) if known and tot > 0 else np.nan
        ofl = ms / cov if known and np.isfinite(ms) and np.isfinite(cov) and 0 < cov < 1 else np.nan
        lab = g[g["_m"]]
        rows.append({"set": s, "layer": lid, per: u, "total_mass": tot, "coverage": cov,
                     "no_call_share": float(g.loc[g["K"] == NO_CALL_K, "fraction"].sum()) if tot > 0 else np.nan,
                     "match_share": ms, "match_share_of_labelled": ofl,
                     "matching_labels": " + ".join(f"{int(k)}:{n}" for k, n in zip(lab["K"], lab["name"]))})
    return pd.DataFrame(rows, columns=[per if c == "<per>" else c for c in SUMMARY_COLS])


def recompute_matching(tab, sets, groups=None, note=_quiet):
    """A copy of a shares table whose `matching` and `match` columns come from `sets` (a gene-sets file's match),
    resolved against each layer's K and names in the table. Sets not in `sets` keep their values."""
    out = tab.copy()
    out["matching"] = out["matching"].astype(object)
    out["match"] = out["match"].astype(object) if "match" in out.columns else ""
    info = {gs.name: gs for gs in sets}
    for (s, lid), g in out.groupby(["set", "layer"], sort=False):
        gs = info.get(s)
        if gs is None:
            continue
        names = {int(k): str(n) for k, n in zip(g["K"], g["name"]) if int(k) >= 0}
        ks = matching_ks(gs, lid, names, groups=(groups or {}).get(lid), note=note)
        idx = g.index
        if ks is None:
            out.loc[idx, "matching"] = None
        else:
            out.loc[idx, "matching"] = [bool(int(k) in ks) for k in g["K"]]
        out.loc[idx, "match"] = gs.match_text
    return out


# ---------------------------------------------------------------- the figure

def _bars(tab, lay, per, top, min_fraction):
    """(rows [(set, unit, total, {K: fraction}, match_share)], kept K list, lumped K list) of one layer."""
    d = tab[tab["layer"] == lay]
    lab = d[d["K"].astype(int) >= 0]
    mx = lab.groupby("K")["fraction"].max().fillna(0.0)
    tot = lab.groupby("K")["fraction"].sum().sort_values(ascending=False)
    kept = [int(k) for k in tot.index if mx[k] >= min_fraction][:top] if top else \
        [int(k) for k in tot.index if mx[k] >= min_fraction]
    lumped = [int(k) for k in tot.index if int(k) not in kept and mx[k] > 0]
    summ = match_summary(d).set_index(["set", per]) if len(d) else None
    rows = []
    for (s, u), g in d.groupby(["set", per], sort=False):
        f = dict(zip(g["K"].astype(int), g["fraction"].fillna(0.0)))
        ms = summ.loc[(s, u), "match_share"] if summ is not None else np.nan
        rows.append((s, u, float(g["total_mass"].iloc[0]), f, float(ms)))
    # the units of a set: pooled last
    order = []
    for s in dict.fromkeys(r[0] for r in rows):
        mine = [r for r in rows if r[0] == s]
        order += [r for r in mine if r[1] != POOLED] + [r for r in mine if r[1] == POOLED]
    return order, kept, lumped


def draw_shares(tab, prefix, top=DEFAULT_TOP, min_fraction=DEFAULT_MIN_FRACTION, label_mode="K:name",
                font_size=None, dpi=300, formats=("png", "pdf")):
    """The bar figure of a shares table, one block per layer: one horizontal bar per set and unit (the regions, or
    the genes, then `all`), its segments the labels' shares of the set's molecules, the labels beyond `top` or below
    `min_fraction` as one grey segment and No call in white; at the right the molecules of the bar and, where the
    match is given, the share in the matching labels. No title and no caption text in the figure. Writes
    <prefix>.png and .pdf; returns (paths, info)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    from cartoagent_lite import figstyle as fs
    font_size = font_size or fs.FONT_SIZE
    fs.style(font_size)
    per = per_column(tab)
    layers = list(dict.fromkeys(tab["layer"]))
    blocks = {lay: _bars(tab, lay, per, top, min_fraction) for lay in layers}
    small = max(font_size - 0.5, 5)
    char = 0.5 * font_size * 0.3528 * 1.05                      # mm per character, roughly

    def unit_label(s, u):
        return f"{s} · {'all' if u == POOLED else u}"

    left = max(len(unit_label(r[0], r[1])) for rows, _, _ in blocks.values() for r in rows) * char + 3
    keys = {}
    for lay in layers:
        d = tab[(tab["layer"] == lay) & (tab["K"].astype(int) >= 0)].drop_duplicates("K").set_index("K")
        _, kept, lumped = blocks[lay]
        keys[lay] = ([(fs.label_text(k, d["name"].get(k), label_mode), d["color"].get(k, fs.MISSING_HEX))
                      for k in kept] + ([(f"other labels ({len(lumped)})", fs.OTHER_COLOR)] if lumped else [])
                     + [(NO_CALL.lower(), NO_CALL_HEX)])
    plot_w, step, bar_h = 55.0, 4.4, 3.2
    line = font_size * 0.3528 * 1.35
    n_w = max(len(f"n = {r[2]:,.0f}   matching 100%") for rows, _, _ in blocks.values() for r in rows) * char + 3
    key_w = max(len(t) for lay in layers for t, _ in keys[lay] + [(lay, "")]) * char + 6
    heights = [max(len(blocks[lay][0]) * step, (len(keys[lay]) + 1) * line) for lay in layers]
    gap, bottom = 12.0, 9.0
    W = left + plot_w + n_w + key_w + 2
    H = bottom + sum(heights) + gap * (len(layers) - 1) + 5
    fig = plt.figure(figsize=fs.mm(W, H))
    y_top = H - 5
    for lay, h in zip(layers, heights):
        rows, kept, lumped = blocks[lay]
        ax = fig.add_axes([left / W, (y_top - h) / H, plot_w / W, h / H])
        y_top -= h + gap
        d = tab[(tab["layer"] == lay) & (tab["K"].astype(int) >= 0)]
        cmap = dict(zip(d["K"].astype(int), d["color"]))
        for i, (s, u, total, f, ms) in enumerate(rows):
            segs = [(k, f.get(k, 0.0)) for k in kept] + [("other", sum(f.get(k, 0.0) for k in lumped)),
                                                         ("nocall", f.get(NO_CALL_K, 0.0))]
            x = 0.0
            for k, w in segs:
                if w <= 0:
                    continue
                c = fs.OTHER_COLOR if k == "other" else NO_CALL_HEX if k == "nocall" else cmap.get(k, fs.MISSING_HEX)
                ax.barh(i, 100 * w, left=100 * x, height=bar_h / step, color=c,
                        edgecolor="#9e9e9e" if k == "nocall" else "white", lw=0.4)
                x += w
            txt = f"n = {total:,.0f}" + (f"   matching {100 * ms:.0f}%" if np.isfinite(ms) else "")
            ax.text(102, i, txt, ha="left", va="center", fontsize=small, color=fs.MUTED)
        ax.set_yticks(range(len(rows)), [unit_label(r[0], r[1]) for r in rows])
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xlabel("% of the set's molecules")
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        handles = [Patch(facecolor=c, edgecolor="#9e9e9e" if c == NO_CALL_HEX else "none", lw=0.4, label=t)
                   for t, c in keys[lay]]
        ax.legend(handles=handles, title=lay, loc="upper left", alignment="left",
                  bbox_to_anchor=(1 + (n_w + 2) / plot_w, 1.0))
    paths = fs.save_figure(fig, str(prefix), dpi=dpi, formats=formats)
    return paths, {"layers": layers, "kept": {lay: b[1] for lay, b in blocks.items()},
                   "lumped": {lay: b[2] for lay, b in blocks.items()}, "per": per,
                   "width_mm": round(W, 1), "height_mm": round(H, 1)}


def caption(tab, info, sets, hard, top, min_fraction, regions, dataset=None, names_note=None):
    """The caption of the bar figure, plain text."""
    per = info["per"]
    weight = ("each molecule counted once, for its most probable label" if hard else
              "each molecule shared among its up to three most probable labels by their probabilities")
    sets_txt = "; ".join(f"{gs.name}: {', '.join(gs.genes)}" for gs in sets)
    text = (f"Where the molecules of marker genes go, inside {', '.join(regions)}" + (f" of {dataset}" if dataset
                                                                                     else "")
            + f". For each gene set ({sets_txt}) and each layer ({', '.join(info['layers'])}), a bar shows the share of "
            f"the set's molecules that each label receives, {weight}; one bar per "
            + ("region" if per == "roi" else "marker gene") + " and one for all of them together ('all'). White is "
            "'no call': molecules with no label of that layer (for cell clusters, molecules outside cells or in a cell "
            "without a cluster). Labels drawn: those that reach "
            f"{100 * min_fraction:g} % in a bar" + (f", at most {top} per layer" if top else "")
            + "; the others are one grey segment. At the right: the set's molecules in the bar (n) and, where the "
            "gene-sets file names the set's matching labels for the layer, their share. Shares describe one Sample; "
            "they are not tests, and a few hundred molecules give a rough share.")
    if names_note:
        text += " " + names_note
    return text


def settings_text(dataset, layers, regions, sets, hard, per, table, genes_missing, top, min_fraction, punkst=None,
                  extra=()):
    """The settings file: the values used, one per line."""
    from cartoagent_lite import composition as C
    lines = [f"dataset: {dataset}",
             "layers: " + ", ".join(f"{ly.id} ({ly.n_labels} labels)" for ly in layers),
             "weights: " + ("hard (count, for the most probable label K1 only; the default, as in the installed "
                            "command's marker shares)" if hard else
                            "soft (count x P over the up to three most probable labels K1..K3; --soft)"),
             f"rows: per {'region' if per == 'roi' else 'marker gene'}, and pooled over all of them",
             f"punkst: {punkst}" if punkst else "punkst: not run"] + list(extra)
    for gs in sets:
        lines.append(f"gene set {gs.name}: {', '.join(gs.genes)}; match: {gs.match_text or 'none given'}")
    if genes_missing:
        lines.append("genes with no molecule in any region: " + ", ".join(genes_missing))
    for name, feats in regions:
        ex = table.attrs.get("exports", {}).get(name)
        lines.append(f"region {name}: {len(feats)} outline(s); molecule table {ex}")
        lines += C.cell_lines(table, name)
    lines += [f"figure: labels reaching {min_fraction:g} of a bar (--min-fraction), at most {top} per layer (--top; "
              "0 = all); the rest is one grey segment. These two only change the figure: the table holds every label.",
              "",
              "fraction = mass / the set's molecules in the unit (total_mass); No call (K -1) = the molecules no label "
              "receives; coverage = 1 - the No call fraction. Shares describe; they are not tests."]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="marker_shares.py",
        description="Where the molecules of marker genes go: for each gene set, the share of its molecules that each "
                    "label of a layer receives inside each ROI or box of a deployed Dataset. The molecules are read "
                    "with punkst. Writes the table, a summary with the share in the matching labels, a bar figure "
                    "with its caption file and a settings file.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--models", required=True, metavar="LAYER[,LAYER]",
                   help="the layers: factor models, and CELLMODEL-cell for the clusters of segmented cells")
    p.add_argument("--gene-sets", metavar="FILE",
                   help="gene-sets file: columns set, gene (one gene or a comma list per row) and, optional, match "
                        "(the set's own labels: items LAYER:K,K or LAYER:NAME separated by ';')")
    p.add_argument("--gene-set", action="append", default=[], metavar="NAME=G1,G2",
                   help="one gene set on the command line (no match); repeatable; adds to --gene-sets")
    p.add_argument("--rois", nargs="+", default=[], metavar="FILE",
                   help="ROI files (CartoScope GeoJSON, µm); every ROI is one region, named by its title")
    p.add_argument("--box", action="append", default=[], metavar="NAME=xmin,ymin,xmax,ymax",
                   help="a box in µm as one more region (repeatable), for example a control region")
    p.add_argument("--per", choices=PER, default="roi",
                   help="besides the pooled rows, rows per region (roi, the default) or per marker gene (gene)")
    p.add_argument("--soft", action="store_true",
                   help="share each molecule among its up to three most probable labels by their probabilities "
                        "(default: each molecule counts once, for its most probable label)")
    p.add_argument("--groups", metavar="GROUPS.tsv",
                   help="merge the labels into label groups first (a groups table; groups.py checks one); the match "
                        "may then name groups")
    p.add_argument("--top", type=int, default=DEFAULT_TOP,
                   help=f"labels drawn per layer, the rest is one grey segment (default {DEFAULT_TOP}; 0 = all)")
    p.add_argument("--min-fraction", type=float, default=DEFAULT_MIN_FRACTION,
                   help=f"a label below this share in every bar is not drawn on its own (default "
                        f"{DEFAULT_MIN_FRACTION})")
    p.add_argument("--label-mode", choices=("K", "name", "K:name"), default=None,
                   help="labels in the key (default K:name; name with --groups)")
    p.add_argument("--no-plot", action="store_true", help="no figure")
    p.add_argument("--allow-partial-labels", action="store_true",
                   help="go on when most molecules of a region came back without a label (say so in the report)")
    p.add_argument("--fill-cell-labels", action="store_true",
                   help="for a CELLMODEL-cell layer: read in Python the clusters of the cells that punkst returned "
                        "without one (slower)")
    p.add_argument("--font-size", type=float, default=6.5, help="font size in pt (default 6.5)")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--out-dir", default="results/marker-shares", metavar="DIR",
                   help="the results folder (default results/marker-shares)")
    p.add_argument("--work", default="work", metavar="DIR", help="the working folder (default work)")
    p.add_argument("--name", help="first part of the file names (default: the layers, joined by _)")
    p.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                                                    "download, PATH, else the release build is downloaded)")
    return p


def _run(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    from cartoagent_lite.tables import write_tsv
    if args.top < 0 or not 0 <= args.min_fraction <= 1 or args.font_size <= 0:
        raise MarkerSharesError("--top must be 0 or more, --min-fraction between 0 and 1 and --font-size above 0.")
    models = [m.strip() for m in args.models.split(",") if m.strip()]
    if not models or len(set(models)) != len(models):
        raise MarkerSharesError("Give each layer once in --models, separated by commas.")
    sets = combine(read_gene_sets(args.gene_sets) if args.gene_sets else [], parse_gene_set_args(args.gene_set))
    if not sets:
        raise MarkerSharesError("Give the marker genes: --gene-sets FILE or --gene-set NAME=G1,G2.")
    genes = all_genes(sets)
    regions = C.plan(args.rois, [C.parse_box(b) for b in args.box])
    groups = None
    if args.groups:
        from cartoagent_lite import groups as G
        groups = G.load_groups(args.groups, note=_note)
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    layers, alias_ai = [], []
    for m in models:
        cm = C.cell_model(catalog, m)
        if not cm:
            C.decode_id(catalog, m)
        layers.append(C.layer_of(catalog, m))
        if R.names_colours(catalog, cm or m)[1] == "alias_ai":
            alias_ai.append(m)
    binary = pr.require(pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True)), ["export-pmtiles"])
    table = C.molecule_table(binary, catalog, models, regions, args.work, allow=args.allow_partial_labels,
                             note=_note, say=lambda m: print(m, flush=True), fill_cells=args.fill_cell_labels)
    for r in table.attrs["empty"]:
        _note("region %s holds no molecule of this Dataset: no rows for it", r)
    attrs = dict(table.attrs)
    table = table[table["gene"].astype(str).isin(genes).to_numpy()].reset_index(drop=True)
    table.attrs.update(attrs)
    seen = set(table["gene"].astype(str))
    missing = [g for g in genes if g not in seen]
    if missing:
        _note("no molecule of %s in the regions (check the spelling; a gene that is not on the panel has none)",
              ", ".join(missing))
    names_note = (f"The names of {' and '.join(alias_ai)} come from the Dataset's alias_ai table: written by an AI, "
                  "not reviewed (draft names).") if alias_ai else None
    extra = []
    if groups is not None:
        table, layers, maps = G.remap(table, layers, groups)
        extra = G.settings_lines(groups, maps)
        names_note = (f"The labels are merged into the groups of {Path(args.groups).name}; the settings file lists "
                      "the labels of each group." + (" " + names_note if names_note else ""))
    hard = not args.soft
    tab = shares(table, layers, sets, hard=hard, per=args.per, note=_note)
    if groups is not None:
        tab = G.annotate_composition(tab, groups, maps)
    summ = match_summary(tab)
    name = args.name or "_".join(C._safe(m) for m in models) + ("_groups" if groups is not None else "")
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{name}.marker-shares"
    paths = [str(write_tsv(tab, f"{stem}.tsv")), str(write_tsv(summ, f"{stem}.summary.tsv"))]
    if not args.no_plot:
        figs, info = draw_shares(tab, stem, top=args.top, min_fraction=args.min_fraction,
                                 label_mode=args.label_mode or ("name" if groups is not None else "K:name"),
                                 font_size=args.font_size, dpi=args.dpi)
        cap = Path(f"{stem}.caption.md")
        cap.write_text(caption(tab, info, sets, hard, args.top, args.min_fraction, [n for n, _ in regions], dataset,
                               names_note) + "\n", encoding="utf-8")
        paths += figs + [str(cap)]
    st = Path(f"{stem}.settings.txt")
    st.write_text(settings_text(dataset, layers, regions, sets, hard, args.per, table, missing, args.top,
                                args.min_fraction, binary, extra), encoding="utf-8")
    paths.append(str(st))
    print(f"marker shares ({'hard: most probable label only' if hard else 'soft: over the three most probable labels'}"
          f"; rows per {args.per} and pooled)")
    for r in summ[summ[args.per] == POOLED].itertuples(index=False):
        sub = tab[(tab["set"] == r.set) & (tab["layer"] == r.layer) & (tab[args.per] == POOLED)
                  & (tab["K"] >= 0)].nlargest(3, "mass")
        top = ", ".join(f"{int(t.K)}:{t.name} {t.fraction:.1%}" for t in sub.itertuples() if t.mass > 0)
        line = f"  {r.set:<14} {r.layer:<20} n {r.total_mass:,.0f}  coverage {r.coverage:.3f}"
        if pd.notna(r.match_share):
            line += f"  in matching labels {r.match_share:.1%}"
            if pd.notna(r.match_share_of_labelled):
                line += f" ({r.match_share_of_labelled:.1%} of labelled)"
        print(line + f"  top: {top}")
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: marker_shares.py needs the Python packages {', '.join(_MISSING)}; install them with "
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
    except (MarkerSharesError, C.CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:      # PunkstError, RegionsError, TilesError, GroupsError: one sentence
        if type(e).__name__ not in ("PunkstError", "RegionsError", "TilesError", "GroupsError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
