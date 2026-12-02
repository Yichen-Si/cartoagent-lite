#!/usr/bin/env python3
# Provenance: the functions min_hex_from_area .. subfloor_table and the steps of partition() are moved 2026-12-02
#   from seqscope/cartoagent cartoagent/domains.py and cartoagent/commands/domains.py (MIT) at 4659b1c, which
#   adapted cartoagent_lite/domains.py (ChangHee Lee) and carto-ops-custom scripts/a2_subfloor_sweep.py.
#   Transform: adapt (errors are PartitionError; the core steps are called from domains.py, not copied).
#   cartoagent now takes this code from here through cartoagent/lite.py. The reading of a deployed Dataset, the
#   plain map, the caption, the settings file and the script are new. See PROVENANCE.tsv.
"""partition — the quick tissue-domain map of a deployed Dataset, from the hexagons of one factor model. No new fit.

    python3 cartoagent_lite/partition.py --dataset ADDRESS --model MODEL (--min-area-um2 A | --min-hex N)
        [--box xmin,ymin,xmax,ymax] [--roi FILE] [--smooth N] [--alpha UM] [--link-factor F] [--cos-cut C]
        [--labels CLASS_LABELS.tsv] [--factors K,K] [--out-dir DIR] [--name NAME]

No punkst: the script reads the model's hexagon file (pmtiles_read.hexagons: every hexagon once, with the
probability of every factor) over https. It needs numpy, pandas, scipy and, for the map, matplotlib.

Steps (cartoagent_lite/domains.py has each one): the top factor of every hexagon; --smooth rounds of a majority
vote over the six nearest hexagons; connected groups of hexagons with one label (linked within --link-factor x the
hexagon spacing) are the domains; a domain smaller than the floor is left out ("under the floor"); an outline per
domain (alpha shape, --alpha µm); the domains are grouped into classes by the similarity of their mean factor
probabilities (average linkage, merged while the cosine is at least --cos-cut).

What the map is and is not: its domains are areas where one factor of this model leads, and its classes group
similar domains. The classes are not tested for stability over repeated fits, thin structures under the floor are
not found, and no gene check is run: those need the full pipeline (cartoagent_lite/tissue_domains.py, on a
server). The printed numbers (coverage, boundary density, number of domains) advise; the user picks a run from
the maps.

The size floor has no default: give --min-area-um2 or --min-hex (the script stops and asks for one). The other
values have starting values set on one study (the Xenium mouse pup) and are options: change them and look at the
map. <name>.settings.txt keeps the values used.

Files in --out-dir: <name>.geojson (CartoScope ROIs: classes DOM.<CLASS>, domains DOM.<CLASS>/D###),
<name>.assignments.tsv.gz (one row per hexagon), <name>.classes.tsv, <name>.subfloor.tsv (the groups under the
floor, largest first: candidates for a follow-up, never findings), <name>.metrics.json, <name>.map.png with
<name>.map.caption.md, and <name>.settings.txt. Class labels given with --labels are drafts until the user
approves them. Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).
"""

from __future__ import annotations

import argparse
import gzip
import importlib.util
import json
import math
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "scipy")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

KNN_K = 6                   # the six neighbours of a hexagon
TOP_FACTORS = 5             # factors listed per class and domain
HEX_DECIMALS = 6            # probabilities are kept with six decimals, as cartoagent keeps them
# Starting values, set on the Xenium mouse pup (18 µm hexagons) by the author of domains.py; cartoagent has no
# defaults for them and names these in its help. The size floor has no default (it changes the map most); the pup's
# was 46,580 µm² (166 hexagons of 18 µm), named in the help of --min-area-um2.
DEFAULTS = {"smooth": 10, "alpha": 90.0, "link_factor": 1.6, "cos_cut": 0.90}
PUP_FLOOR_UM2 = 46580.0
NO_FLOOR = ("Give the size floor of a domain with --min-hex N (hexagons) or --min-area-um2 A (µm²); it has no "
            "default because it decides which small structures are left out.")
CLASS_COLS = ["class", "raw_tokens", "label_status", "n_domains", "n_hex", "area_um2", "cohesion", "member_domains",
              "top_factors"]
ASSIGN_COLS = ["x", "y", "topK", "factor", "domain", "component", "class"]
PALETTE = ["#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#b07aa1", "#76b7b2", "#edc948", "#ff9da7", "#9c755f",
           "#86bcb6", "#d37295", "#8cd17d", "#b6992d", "#499894", "#fabfd2", "#a0cbe8", "#ffbe7d", "#d4a6c8",
           "#f1ce63", "#79706e"]
UNDER_FLOOR = "#dddddd"


class PartitionError(ValueError):
    """A stop the user can act on; the message is one sentence."""


# ---------------------------------------------------------------- small pieces

def hex_area_um2(pitch):
    """The area (µm²) of one hexagon of a lattice whose centres are `pitch` µm apart: sqrt(3)/2 x pitch². The area of a
    domain or class is its number of hexagons times this (in both packages), not the area of its outline."""
    return math.sqrt(3) / 2.0 * float(pitch) ** 2


def min_hex_from_area(area_um2, pitch):
    """Smallest hexagon count whose area reaches area_um2 µm² on a lattice of this pitch (a hexagon of centre spacing
    p covers sqrt(3)/2 p²); rounded up, so a kept domain is never smaller than the area asked."""
    return max(1, int(math.ceil(float(area_um2) / (math.sqrt(3) / 2.0 * float(pitch) ** 2) - 1e-9)))


def cohesion_at(n, merges, cut):
    """Per domain, the weakest internal merge similarity of its group at this cut (1.0 for a singleton)."""
    cl = [[i] for i in range(n)]
    ms = [1.0] * n
    for a, b, sim in merges:
        if sim < cut:
            break
        cl[a] = cl[a] + cl[b]
        cl[b] = []
        ms[a] = min(ms[a], ms[b], sim)
    coh = [1.0] * n
    for g in cl:                     # ms lives on the absorber == g[0]
        for i in g:
            coh[i] = ms[g[0]]
    return coh


def read_labels(path, note=None):
    """A labels file (class_token<TAB>label; '#' comments) -> (dict, n_skipped). Lines without a tab-separated label
    are skipped and counted (said through `note`)."""
    p = Path(path)
    if not p.exists():
        raise PartitionError(f"labels TSV not found: {p} (class_token<TAB>label)")
    labels, n_bad = {}, 0
    for line in p.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 2 or not parts[1].strip():
            n_bad += 1
            continue
        labels[parts[0].strip()] = parts[1].strip()
    if n_bad and note:
        note(f"{p}: skipped {n_bad} line(s) with no tab-separated label (check for stray tokens)")
    return labels, n_bad


def top_factors(P, rows, factor_ids, names=None, k=TOP_FACTORS):
    """'K:name:share|...' of the k factors with the largest mean probability over `rows` (name left out when
    unknown)."""
    prof = np.asarray(P[rows]).mean(0)
    out = []
    for i in np.argsort(-prof)[:k]:
        fid = int(factor_ids[i])
        name = (names or {}).get(fid) or (names or {}).get(str(fid)) or ""
        name = "" if str(name) == str(fid) else name      # a bare K is no name
        out.append(f"{fid}{':' + str(name) if name else ''}:{prof[i]:.3f}")
    return "|".join(out)


# ---------------------------------------------------------------- the partition

def partition(xy, P, lab0, *, smooth, alpha=None, link_factor, cos_cut, min_hex=None, min_area_um2=None):
    """The steps of the partition on hexagon centres xy (N, 2), probabilities P (N, F) and the top-factor column
    lab0 (N,). Give the floor as min_hex (hexagons) or min_area_um2. Returns a dict: tree, nbr, pitch, min_hex,
    lab (smoothed labels), comp (every connected group, 0.. by size), sizes, dom (0.. by size, -1 under the floor),
    n_domains, metrics, merges and cls_of (class index per domain). Domains of one size keep the order of their
    first hexagon. `alpha` is not used here (the outlines are drawn by the caller); it is kept in the result."""
    from cartoagent_lite import domains as D
    if (min_hex is None) == (min_area_um2 is None):
        raise PartitionError("Give the size floor once, as hexagons or as an area.")
    if len(xy) <= KNN_K:
        raise PartitionError(f"There are {len(xy)} hexagons there; a partition needs more than {KNN_K}.")
    tree, nbr = D.knn(xy, KNN_K)
    pitch = D.median_pitch(xy, tree)
    floor = int(min_hex) if min_hex is not None else min_hex_from_area(min_area_um2, pitch)
    lab = D.smooth_majority(lab0, nbr, smooth, nlab=P.shape[1])
    comp, sizes = D.components(lab, xy, tree, link_factor, pitch)
    n_domains = int((sizes >= floor).sum())
    dom = np.where(comp < n_domains, comp, -1).astype(np.int32)
    met = D.partition_metrics(lab, dom, nbr)
    R = D.domain_profiles(P, dom, n_domains)
    merges = D.upgma_merges(R)
    cls_of = np.asarray(D.classes_at(n_domains, merges, cos_cut), np.int32)
    return {"tree": tree, "nbr": nbr, "pitch": pitch, "min_hex": floor, "lab": lab, "comp": comp, "sizes": sizes,
            "dom": dom, "n_domains": n_domains, "metrics": met, "merges": merges, "cls_of": cls_of, "alpha": alpha}


def final_labels(dom, cls_of, n_domains, labels=None):
    """({class index: final label}, per-hexagon label with '-' under the floor). The tokens are C01.. by size;
    `labels` (token -> label) renames them."""
    from cartoagent_lite import domains as D
    tok, _, _, _ = D.class_tokens(dom, cls_of, n_domains)
    final = {c: (labels or {}).get(t, t) for c, t in tok.items()}
    return final, np.array([final[int(cls_of[d])] if d >= 0 else "-" for d in dom], dtype=object)


def class_table(geojson, P, factor_ids, dom, n_domains, merges, pitch, names=None, labels=None):
    """One row per class of a partition GeoJSON made by domains.build_partition_geojson (CLASS_COLS). area_um2 is
    the number of hexagons times the area of one hexagon (hex_area_um2)."""
    from cartoagent_lite import domains as D
    hex_area = hex_area_um2(pitch)
    raw = {}
    for t, lab in (labels or {}).items():
        raw.setdefault(lab, []).append(t)
    rows = []
    for f in geojson["features"]:
        pr = f["properties"]
        if pr.get("level") != "class":
            continue
        idx = [int(m[1:]) - 1 for m in pr["member_domains"].split(",") if m]
        rows.append({"class": pr["class_token"], "raw_tokens": ",".join(sorted(raw.get(pr["class_token"], [])))
                     or pr["class_token"], "label_status": "draft" if labels else "unlabelled",
                     "n_domains": pr["n_domains"], "n_hex": pr["n_hex"], "area_um2": round(pr["n_hex"] * hex_area, 1),
                     "cohesion": D.union_cohesion(n_domains, merges, idx), "member_domains": pr["member_domains"],
                     "top_factors": top_factors(P, np.isin(dom, idx), factor_ids, names)})
    return pd.DataFrame(rows, columns=CLASS_COLS)


# ---------------------------------------------------------------- the files of a partition

def write_assignments(path, xy, topk, factor, dom, comp, cls_label, P, factor_ids, n_mol=None):
    """<name>.assignments.tsv.gz: x y topK factor domain component class [n_mol] p<K>...: one row per hexagon.
    topK is the hexagon's own top factor, factor the smoothed label, domain 1.. (0 = under the floor), component
    1.. (every connected group, by size), class the final class label ('-' under the floor), then the
    probabilities."""
    # x / y as preformatted text (rounded to 0.001 µm): float_format below is for the probabilities only, and %.5g
    # on coordinates of 10,000 µm or more would round them to whole µm or coarser
    xs, ys = (np.char.mod("%.10g", np.round(np.asarray(xy[:, i], np.float64), 3)) for i in (0, 1))
    df = pd.DataFrame({"x": xs, "y": ys, "topK": topk, "factor": factor,
                       "domain": np.where(dom >= 0, dom + 1, 0), "component": comp + 1, "class": cls_label})
    if n_mol is not None:
        df["n_mol"] = n_mol
    post = pd.DataFrame(np.asarray(P, np.float64), columns=[f"p{int(k)}" for k in factor_ids])
    df = pd.concat([df, post], axis=1)
    with gzip.open(path, "wt") as fh:
        df.to_csv(fh, sep="\t", index=False, float_format="%.5g")
    return Path(path)


def read_assignments(path):
    """The assignments table -> (df, P (N, F) float32, factor_ids). Refuses missing columns and non-finite values."""
    p = Path(path)
    if not p.exists():
        raise PartitionError(f"assignments not found: {p} (the partition writes it)")
    df = pd.read_csv(p, sep="\t", dtype={"class": str}, keep_default_na=False, na_values=[""])
    miss = [c for c in ASSIGN_COLS if c not in df.columns]
    pcols = [c for c in df.columns if isinstance(c, str) and c.startswith("p") and c[1:].isdigit()]
    if miss or not pcols:
        raise PartitionError(f"{p}: not a partition assignments table (missing {', '.join(miss) or 'posteriors'})")
    num = df[["x", "y"] + pcols].to_numpy(np.float64)
    if not np.isfinite(num).all():
        raise PartitionError(f"{p}: non-finite coordinates or posteriors: the table is damaged")
    return df, df[pcols].to_numpy(np.float32), np.array([int(c[1:]) for c in pcols])


def subfloor_table(df, P, factor_ids, want=(), weights=None):
    """Rank the groups under the floor (assignment rows with domain 0).

    Per hexagon: probabilities renormalised to sum 1; top factor j; top mass = theta_j x weight; factor k mass =
    theta_k x weight, where weight is the hexagon's molecule count when measured, else 1 (hexagon units). Per
    group: n_hex, n_mol (sum of counts, or NaN), the dominant factor by summed top mass and its share, and the
    mass of each wanted factor. Rows by n_hex descending. Returns (table, census, n_zero) where census is the
    weighted dominant-factor mass over the whole territory under the floor, largest first."""
    una = df["domain"].to_numpy() == 0
    rows = np.flatnonzero(una)
    K = P.shape[1]
    col = {int(f): i for i, f in enumerate(factor_ids)}
    miss = [k for k in want if int(k) not in col]
    if miss:
        raise PartitionError(f"--factors {','.join(map(str, miss))}: not factors of this model "
                             f"({int(factor_ids.min())}..{int(factor_ids.max())})")
    th = np.asarray(P[rows], np.float64)
    s = th.sum(1)
    zero = s <= 0
    th = np.where(zero[:, None], 0.0, th / np.where(zero, 1.0, s)[:, None])
    w = np.ones(len(rows)) if weights is None else np.asarray(weights, np.float64)[rows]
    top = np.where(zero, 0, th.argmax(1))
    top_m = th[np.arange(len(rows)), top] * w
    comp = df["component"].to_numpy()[rows]
    uniq, inv = np.unique(comp, return_inverse=True)
    D = len(uniq)
    dm = np.zeros((D, K))
    np.add.at(dm, (inv, top), top_m)
    d_hex = np.bincount(inv, minlength=D)
    d_mol = np.bincount(inv, weights=w, minlength=D) if weights is not None else np.full(D, np.nan)
    d_top = dm.argmax(1) if D else np.zeros(0, int)
    d_share = dm.max(1) / np.maximum(dm.sum(1), 1e-9) if D else np.zeros(0)
    out = pd.DataFrame({"component": uniq.astype(int), "n_hex": d_hex.astype(int), "n_mol": d_mol,
                        "top_factor": factor_ids[d_top].astype(int) if D else np.zeros(0, int),
                        "top_share": np.round(d_share, 3)})
    for k in want:
        out[f"f{int(k)}_mass"] = np.bincount(inv, weights=th[:, col[int(k)]] * w, minlength=D)
    out = out.sort_values(["n_hex", "component"], ascending=[False, True], kind="stable").reset_index(drop=True)
    fc = np.zeros(K)
    np.add.at(fc, top, w)
    order = np.argsort(-fc, kind="stable")
    census = [{"factor": int(factor_ids[j]), "mass": float(fc[j]), "share": float(fc[j] / max(fc.sum(), 1e-12))}
              for j in order if fc[j] > 0]
    return out, census, int(zero.sum())


# ---------------------------------------------------------------- reading a deployed Dataset

def hexagon_arrays(catalog, model, box=None, rois=None, catalog_dir=None, say=None):
    """(xy (N, 2), P (N, F) float32, factor_ids (F,), lab0 (N,) = column of the top factor, the file read) of a
    model's hexagon file: every hexagon once; with a box (xmin, ymin, xmax, ymax in µm) or ROI geometries, the
    hexagons whose centre is inside. The label is the file's topK, not the largest stored probability: the
    probabilities are rounded in the tiles, and at ties topK carries the true winner."""
    from cartoagent_lite import datasets as ds
    from cartoagent_lite import pmtiles_read as T
    entry = catalog.factor(model)
    _key, value = ds.hexagon_file(entry)
    if value is None:
        raise PartitionError(ds.hexagon_stop(entry, model) or f"The Catalog lists no hexagon file for model {model}.")
    local = Path(catalog_dir) / str(value) if catalog_dir else None
    src = str(local) if local is not None and local.exists() else catalog.link(value)
    if say:
        say(f"read {src}")
    h = T.hexagons(T.open_archive(src), box)
    xy = np.column_stack([h["x"], h["y"]]).astype(np.float64)
    keep = np.ones(len(xy), bool)
    if box is not None:
        keep &= (xy[:, 0] >= box[0]) & (xy[:, 0] <= box[2]) & (xy[:, 1] >= box[1]) & (xy[:, 1] <= box[3])
    if rois:
        from cartoagent_lite import regions as R
        inside = np.zeros(len(xy), bool)
        for g in rois:
            inside |= R.inside_rings(g, xy[:, 0], xy[:, 1])
        keep &= inside
    fids = np.array([int(f) for f in h["factors"]])
    if not len(fids):
        raise PartitionError(f"The hexagon file of model {model} has no factor columns.")
    xy = xy[keep]
    P = np.round(h["P"][keep].astype(np.float64), HEX_DECIMALS).astype(np.float32)
    topk = h["topK"][keep].astype(np.int64)
    if not len(xy):
        raise PartitionError("No hexagon has its centre there.")
    col_of = np.full(int(max(fids.max(), topk.max())) + 1, -1, np.int32)
    col_of[fids] = np.arange(len(fids), dtype=np.int32)
    if (topk < 0).any() or (col_of[topk] < 0).any():
        raise PartitionError(f"The hexagon file of model {model} names top factors that are not among its factor "
                             "columns.")
    return xy, P, fids, col_of[topk], src


def factor_names(catalog, model):
    """{factor: name} from the model's published tables, or {} when they cannot be read (names only decorate)."""
    try:
        from cartoagent_lite import compare_models as cm
        return {int(k): str(v) for k, v in (cm.load_side(catalog, model).names or {}).items()}
    except Exception:
        return {}


# ---------------------------------------------------------------- figure, caption, settings

def draw_map(xy, dom, cls_hex, order, path, dpi=200):
    """Hexagons coloured by class (under the floor light grey), each class marked with its label at the middle of
    its hexagons; y points down (image rows). No caption text in the figure. Returns the path, or
    None when no domain is kept."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    kept = dom >= 0
    if not kept.any():
        return None
    w, h = np.ptp(xy[:, 0]) or 1.0, np.ptp(xy[:, 1]) or 1.0
    fh = float(np.clip(7.0 * h / w, 2.5, 10.0))
    fw = float(np.clip(fh * w / h + 1.0, 3.0, 8.0))       # the page follows the Sample's shape
    fig, ax = plt.subplots(figsize=(fw, fh))
    per_um = 72.0 * min((fw - 1.0) / w, fh / h)             # points per µm, about
    size = max(0.1, (per_um * np.sqrt(w * h / max(len(xy), 1))) ** 2 * 0.35)
    ax.scatter(xy[~kept, 0], xy[~kept, 1], s=size, c=UNDER_FLOOR, linewidths=0, rasterized=True)
    col = {t: PALETTE[i % len(PALETTE)] for i, t in enumerate(order)}
    ax.scatter(xy[kept, 0], xy[kept, 1], s=size, c=[col[t] for t in cls_hex[kept]], linewidths=0, rasterized=True)
    for t in order:
        m = cls_hex == t
        if m.any():
            ax.text(float(np.median(xy[m, 0])), float(np.median(xy[m, 1])), t, fontsize=6, ha="center", va="center",
                    bbox=dict(fc="white", alpha=0.65, lw=0, pad=0.6))
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xlabel("x (µm)", fontsize=7)
    ax.set_ylabel("y (µm)", fontsize=7)
    ax.tick_params(labelsize=6)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    return str(path)


def caption(label, model, res, s, n_classes, labels):
    m = res["metrics"]
    return (f"Quick tissue-domain map of {label}, model {model}: {m['n_hex']:,} hexagons, {res['n_domains']} domains "
            f"in {n_classes} classes, coloured by class; {m['fragment_frac']:.0%} of the hexagons are under the size "
            f"floor of {res['min_hex']} hexagons (light grey). A domain is an area where one factor leads after "
            f"{s['smooth']} rounds of smoothing; classes group domains whose mean factor make-up is similar (cosine "
            f"at least {s['cos_cut']:g}). y points down. The classes are not tested for stability over repeated "
            "fits, thin structures under the floor are not shown, and no gene check was run. "
            + ("Class labels are drafts." if labels else "Classes carry their size rank (C01 is the largest)."))


def settings_text(label, model, src, res, s, box=None, rois=None, labels=None, floor_as="area"):
    lines = [f"Dataset: {label}", f"model: {model}", f"hexagon file: {src}",
             f"region: {'box ' + str(box) if box else 'the whole Sample'}" + (f"; ROI files {', '.join(rois)}" if rois
                                                                              else ""),
             f"hexagon spacing measured (µm): {res['pitch']:.4g}",
             f"smooth (rounds of the majority vote over the 6 nearest hexagons): {s['smooth']}",
             (f"size floor: {s['min_area_um2']:g} µm², which is {res['min_hex']} hexagons at this spacing"
              if floor_as == "area" else f"size floor: {res['min_hex']} hexagons"),
             f"link factor (hexagons of one label closer than this times the spacing are one domain): "
             f"{s['link_factor']:g}",
             f"alpha (µm; triangles with a larger circumradius are left out of a domain's outline): {s['alpha']:g}",
             f"cos cut (domains merge into one class while their cosine similarity is at least this): "
             f"{s['cos_cut']:g}",
             f"class labels: {labels if labels else 'none (size ranks C01, C02, ..)'}",
             "The size floor was given by the user. The other values, unless given, are starting values set on one "
             "study (the Xenium mouse pup, 18 µm hexagons).",
             "Domains of one size are numbered in the order of their first hexagon."]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- the script

def _parser():
    d = DEFAULTS
    p = argparse.ArgumentParser(
        prog="partition.py", description="The quick tissue-domain map of a deployed Dataset from the hexagons of "
                                         "one factor model: domains, classes, CartoScope ROIs and a map. No new fit.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: a CartoStore id, or the address of its catalog.yaml (s3:// or https://)")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset from a local copy of its folder")
    p.add_argument("--model", required=True, help="the factor model, for example t12-f24 (a smaller K gives "
                                                  "tissue-scale domains, a larger K program-scale patches)")
    p.add_argument("--box", metavar="xmin,ymin,xmax,ymax", help="only the hexagons whose centre is in this box (µm)")
    p.add_argument("--roi", action="append", default=[], metavar="FILE",
                   help="only the hexagons whose centre is inside the ROIs of this GeoJSON file (repeatable)")
    g = p.add_argument_group("values of the steps (the size floor has no default; the other defaults are starting "
                             "values set on one study, the Xenium mouse pup)")
    g.add_argument("--smooth", type=int, default=d["smooth"], help=f"rounds of the majority vote (default "
                                                                    f"{d['smooth']})")
    f = g.add_mutually_exclusive_group()
    f.add_argument("--min-area-um2", type=float, default=None,
                   help=f"size floor of a domain as an area in µm² (no default; give it or --min-hex. The mouse pup "
                        f"study used {PUP_FLOOR_UM2:g}, 166 hexagons of 18 µm)")
    f.add_argument("--min-hex", type=int, default=None, help="size floor of a domain in hexagons, instead of an area "
                                                             "(no default)")
    g.add_argument("--alpha", type=float, default=d["alpha"], help=f"alpha-shape radius in µm (default {d['alpha']:g})")
    g.add_argument("--link-factor", type=float, default=d["link_factor"],
                   help=f"hexagons of one label closer than this times the spacing are one domain (default "
                        f"{d['link_factor']:g})")
    g.add_argument("--cos-cut", type=float, default=d["cos_cut"],
                   help=f"domains merge into one class while their cosine similarity is at least this (default "
                        f"{d['cos_cut']:g})")
    p.add_argument("--labels", metavar="TSV", help="class labels: class_token<TAB>label lines (C01<TAB>CORTEX); two "
                                                   "tokens with one label merge; labels are drafts")
    p.add_argument("--factors", default="", metavar="K,K", help="factors to add a mass column for in the table of "
                                                                "groups under the floor")
    p.add_argument("--no-plot", action="store_true", help="no map")
    p.add_argument("--dpi", type=int, default=200, help="PNG resolution (default 200)")
    p.add_argument("--out-dir", default="results/tissue-domains", metavar="DIR",
                   help="results folder (default results/tissue-domains)")
    p.add_argument("--name", default=None, help="first part of the file names (default partition_<model>)")
    return p


def _open(dataset, catalog_dir):
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    if not catalog_dir:
        dataset = cartostore.resolve_for_script(dataset)
    addr = bf.parse_address(dataset)
    fetch = bf.folder_fetcher(catalog_dir, addr.https_folder) if catalog_dir else bf.http_fetcher()
    return bf.load_catalog(addr, fetch)


def _box(text):
    if not text:
        return None
    try:
        v = tuple(float(x) for x in str(text).split(","))
    except ValueError:
        v = ()
    if len(v) != 4 or v[0] >= v[2] or v[1] >= v[3]:
        raise PartitionError(f"--box must be xmin,ymin,xmax,ymax in µm with min < max, got '{text}'.")
    return v


def _run(args):
    from cartoagent_lite import datasets as ds
    from cartoagent_lite import domains as D
    from cartoagent_lite import region_counts as rc
    from cartoagent_lite.tables import write_tsv
    s = {k: getattr(args, k) for k in ("smooth", "alpha", "link_factor", "cos_cut")}
    if args.min_hex is None and args.min_area_um2 is None:
        raise PartitionError(NO_FLOOR)
    floor_as = "hex" if args.min_hex is not None else "area"
    s["min_area_um2"] = None if floor_as == "hex" else args.min_area_um2
    floor = args.min_hex if floor_as == "hex" else s["min_area_um2"]
    if s["smooth"] < 0 or s["alpha"] <= 0 or s["link_factor"] <= 0 or floor <= 0:
        raise PartitionError("--smooth must be 0 or more; --alpha, --link-factor and the size floor must be above 0.")
    box = _box(args.box)
    try:
        want = [int(k) for k in args.factors.split(",") if k.strip()]
    except ValueError:
        raise PartitionError(f"--factors takes factor numbers separated by commas, got '{args.factors}'.") from None
    labels = read_labels(args.labels, note=lambda m: print(m, file=sys.stderr))[0] if args.labels else None
    rois = [f["geometry"] for path in args.roi for _t, f in rc.read_roi_features(path)]
    catalog = _open(args.dataset, args.catalog_dir)
    model = ds.canonical_model_id(args.model)
    xy, P, fids, lab0, src = hexagon_arrays(catalog, model, box, rois, args.catalog_dir, say=print)
    res = partition(xy, P, lab0, smooth=s["smooth"], alpha=s["alpha"], link_factor=s["link_factor"],
                    cos_cut=s["cos_cut"], min_hex=args.min_hex if floor_as == "hex" else None,
                    min_area_um2=s["min_area_um2"])
    dom, cls_of, n_domains = res["dom"], res["cls_of"], res["n_domains"]
    if not n_domains:
        raise PartitionError(f"No domain reaches the size floor of {res['min_hex']} hexagons; lower --min-area-um2 "
                             "or --min-hex, or raise --smooth.")
    names = factor_names(catalog, model)
    label = catalog.address.catalog_id
    name = args.name or f"partition_{model}"
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    note = (f"{model} top factor + {s['smooth']}x 6-NN majority, components within {s['link_factor']:g} x pitch "
            f"({res['pitch']:.3g} µm), min {res['min_hex']} hexagons, alpha {s['alpha']:g} µm, UPGMA cos_cut "
            f"{s['cos_cut']:g}")
    try:
        gj = D.build_partition_geojson(xy, P, fids, dom, cls_of, n_domains, s["alpha"], labels, names, note)
    except SystemExit as e:               # domains.py stops this way when an outline has no ring
        raise PartitionError(f"An alpha of {s['alpha']:g} µm gives no outline for some domains; give a larger "
                             "--alpha, or a larger size floor to leave the sliver domains out.") from e
    paths = [out / f"{name}.geojson"]
    paths[0].write_text(json.dumps(gj), encoding="utf-8")
    final, cls_label = final_labels(dom, cls_of, n_domains, labels)
    paths.append(write_assignments(out / f"{name}.assignments.tsv.gz", xy, fids[lab0], fids[res["lab"]], dom,
                                   res["comp"], cls_label, P, fids))
    classes = class_table(gj, P, fids, dom, n_domains, res["merges"], res["pitch"], names, labels)
    paths.append(write_tsv(classes, out / f"{name}.classes.tsv"))
    df = pd.DataFrame({"domain": np.where(dom >= 0, dom + 1, 0), "component": res["comp"] + 1})
    sub, census, _zero = subfloor_table(df, P, fids, want)
    sub.insert(4, "top_factor_name", [names.get(int(k), str(k)) for k in sub["top_factor"]])
    paths.append(write_tsv(sub.drop(columns=["n_mol"]), out / f"{name}.subfloor.tsv"))
    met = dict(res["metrics"], model=model, dataset=label, hex_pitch=round(res["pitch"], 4), smooth=s["smooth"],
               min_hex=res["min_hex"], min_area_um2=s["min_area_um2"], alpha=s["alpha"],
               link_factor=s["link_factor"], cos_cut=s["cos_cut"], n_classes=len(classes),
               n_subfloor_components=int((res["sizes"] < res["min_hex"]).sum()), hex_source=src,
               label_status="draft" if labels else "unlabelled")
    paths.append(out / f"{name}.metrics.json")
    paths[-1].write_text(json.dumps(met, indent=2) + "\n", encoding="utf-8")
    if not args.no_plot:
        order = list(dict.fromkeys(classes["class"]))
        png = draw_map(xy, dom, cls_label, order, out / f"{name}.map.png", dpi=args.dpi)
        if png:
            cap = out / f"{name}.map.caption.md"
            cap.write_text(caption(label, model, res, s, len(classes), labels) + "\n", encoding="utf-8")
            paths += [png, cap]
    st = out / f"{name}.settings.txt"
    st.write_text(settings_text(label, model, src, res, s, box=args.box, rois=args.roi, labels=args.labels,
                                floor_as=floor_as), encoding="utf-8")
    paths.append(st)
    m = res["metrics"]
    print(f"{m['n_hex']:,} hexagons, spacing {res['pitch']:.3g} µm; size floor {res['min_hex']} hexagons")
    print(f"{n_domains} domains in {len(classes)} classes (cos cut {s['cos_cut']:g}); coverage {m['coverage']:.3f}, "
          f"under the floor {m['fragment_frac']:.3f}, boundary density {m['boundary_density']:.3f}")
    print(classes[["class", "n_domains", "n_hex", "cohesion", "top_factors"]].to_string(index=False))
    una = int((dom < 0).sum())
    print(f"Under the floor: {una:,} hexagons in {len(sub):,} groups. Their leading factors:")
    for c in census[:8]:
        print(f"  {c['factor']:<4} {names.get(c['factor'], ''):<28} {c['mass']:>9,.0f} hexagons ({c['share']:.3f})")
    print("A size floor can leave out every instance of a small tissue: read the table of groups under the floor "
          "before any count or conclusion. They are candidates for a follow-up, not findings.")
    if labels:
        print("Class labels are drafts until the user approves them.")
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: partition.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import datasets as ds
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite import pmtiles_read as T
    from cartoagent_lite import regions as R
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (PartitionError, ds.DatasetsError, T.TilesError, bf.BookmarkFileError, R.RegionsError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
