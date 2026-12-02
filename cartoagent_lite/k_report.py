#!/usr/bin/env python3
# Provenance: new file (2026-12-02). The rules are ksuggest.py's (ChangHee Lee: fit_stats, twin_pairs, k_rules); the
#   choice of the hexagons every model has (common_hexagons) is moved from seqscope/cartoagent cartoagent/modelqc.py
#   (align_hexes, MIT), with the nearest-neighbour search in numpy. The script, the table, the figure and the
#   settings file are new. See PROVENANCE.tsv.
"""k_report — which K: a report on the factor models a Dataset publishes, one model per K.

    python3 cartoagent_lite/k_report.py --dataset ADDRESS [--models M1,M2,..] [--out-dir DIR]

Rule of thumb first: the fits saturate, so a larger K is almost always the better fit. What a larger K costs is
near-empty factors: factors that are the top factor of almost no hexagon. So the report shows, per model, how many
factors are near-empty and how many are in use, before anything else.

Read (no punkst, no molecules, no cells): each model's gene-by-factor table and its hexagon file (the top factor of
every hexagon), over https or from --catalog-dir. The models must lie on the same hexagons (one hexagon width).

Per model:
  near_empty            factors that are the top factor of fewer than --near-empty-share of the hexagons
  in_use                K minus near_empty
  scattered             factors whose hexagons seldom agree with their neighbours: fewer than --incoh of them carry the
                        most frequent top factor of their --neighbours nearest hexagons. A thin structure or single
                        scattered cells read as scattered too, so look before calling one noise
  noise_layers          near-empty or scattered factors (what the two rules count)
  coherence             the share of all hexagons that agree with their neighbours
  near_duplicate_pairs  pairs of factors whose gene profiles have cosine >= --distinct-max; max_similarity is the
                        largest cosine between two factors
  region_rule, programs_rule   "ok" or what failed (below)

The two rules are ksuggest.py's, here without seed stability (one published model per K). Both stop at the first K
whose noise layers exceed max(1, --noise-max-share x K) and take the largest K that passes. The region rule (K_low,
tissue regions) also asks coherence >= best - --low-coh-tol and near-duplicate pairs <= max(1, --twin-max-share x
K). The programs rule (K_fine) asks coherence >= best - --fine-coh-tol and has no near-duplicate condition.
Coherence falls as K grows, so both rules lean to a small K: read them after the rule of thumb. They suggest; you
choose K.

The defaults of the options are starting values (ksuggest's, set on one or two other studies); the settings file
states the values used.

Results (plain files in --out-dir): <name>.tsv (one row per model), <name>.factors.tsv (one row per factor),
<name>.{png,pdf} (factors in use and near-empty per model, and coherence; no caption text in it),
<name>.caption.md and <name>.settings.txt. Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after
`error: `).

cartoagent's `models qc` calls the same functions and adds what needs more: seed stability, artefact genes, block
maps, the step rule on segmented cells, Parameter files and Records.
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

#: the options' defaults: option -> (value, what it is). Starting values of ksuggest.py, set on one or two studies.
DEFAULTS = {
    "near_empty_share": 0.001, "incoh": 0.2, "neighbours": 6, "distinct_max": 0.8, "noise_max_share": 0.25,
    "twin_max_share": 0.1, "low_coh_tol": 0.05, "fine_coh_tol": 0.1,
}
DEFAULTS_NOTE = ("The defaults of these values are the starting values of ksuggest.py (ChangHee Lee), set on one or "
                 "two other studies; they are not tuned on this Dataset.")
RULE_OF_THUMB = ("Rule of thumb: the fits saturate, so a larger K is almost always the better fit; what it costs is "
                 "near-empty factors. Prefer the largest K, and check its near-empty factors.")
TABLE_COLS = ["model", "k", "hexagons", "near_empty", "in_use", "scattered", "noise_layers", "coherence",
              "max_similarity", "near_duplicate_pairs", "region_rule", "programs_rule"]
FACTOR_COLS = ["model", "factor", "name", "hexagon_share", "coherence", "near_empty", "scattered",
               "near_duplicate_of"]
USE_COLOR, EMPTY_COLOR = "#3b6fb6", "#e69f00"
FONT_SIZE = 6.5


class KReportError(ValueError):
    """A problem the user can fix; str(e) is one sentence."""


# ---------------------------------------------------------------- the hexagons every model has

def common_hexagons(xy_by_model):
    """(xy (N, 2), {model: row indices (N,)}) of the hexagons every model has: the first model's centres, and in
    each other model the nearest centre within a quarter of the hexagon spacing. Stops when fewer than half of the
    first model's hexagons are found in another model (another hexagon width)."""
    from cartoagent_lite.nearest import knn
    mids = list(xy_by_model)
    xy0 = np.asarray(xy_by_model[mids[0]], np.float64).reshape(-1, 2)
    if len(xy0) < 2:
        raise KReportError(f"Model {mids[0]} has {len(xy0)} hexagons there, too few to compare.")
    tol = 0.25 * float(np.median(knn(xy0, 1)[1][:, 0]))
    keep = np.ones(len(xy0), bool)
    idx = {mids[0]: np.arange(len(xy0))}
    for m in mids[1:]:
        other = np.asarray(xy_by_model[m], np.float64).reshape(-1, 2)
        if not len(other):
            raise KReportError(f"Model {m} has no hexagons there.")
        j, d = knn(other, 1, xy0)
        ok = d[:, 0] <= tol
        if ok.mean() < 0.5:
            raise KReportError(f"Only {ok.mean():.0%} of the hexagons of {mids[0]} are hexagons of {m}, so the two "
                               "were not fitted on the same hexagons; compare models of one hexagon width.")
        keep &= ok
        idx[m] = j[:, 0]
    return xy0[keep], {m: idx[m][keep] for m in mids}


# ---------------------------------------------------------------- the report

def check_settings(s):
    """The settings with every default filled in; stops on a value out of range."""
    out = dict(DEFAULTS)
    out.update({k: v for k, v in (s or {}).items() if v is not None})
    for key in ("near_empty_share", "incoh", "distinct_max", "noise_max_share", "twin_max_share"):
        v = out[key]
        if not (isinstance(v, (int, float)) and np.isfinite(v) and 0 <= v <= 1):
            raise KReportError(f"--{key.replace('_', '-')} must be a number from 0 to 1, got {v}.")
    for key in ("low_coh_tol", "fine_coh_tol"):
        if not (np.isfinite(out[key]) and out[key] >= 0):
            raise KReportError(f"--{key.replace('_', '-')} must be 0 or more, got {out[key]}.")
    if int(out["neighbours"]) < 1:
        raise KReportError("--neighbours must be 1 or more.")
    out["neighbours"] = int(out["neighbours"])
    return out


def report(models, xy, settings=None):
    """(table, factors, rules, settings): the K report of models that lie on the same hexagons.

    models: [{"model": id, "B": (G, K) gene-by-factor table, "lab": (N,) top factor of each hexagon (0..K-1),
    "names": {factor: name} (optional)}]; xy: (N, 2) the hexagons' centres. table: TABLE_COLS, one row per model,
    smallest K first; factors: FACTOR_COLS; rules: ksuggest.k_rules' result."""
    from cartoagent_lite import ksuggest as ks
    s = check_settings(settings)
    xy = np.asarray(xy, np.float64).reshape(-1, 2)
    if len(xy) <= s["neighbours"]:
        raise KReportError(f"There are {len(xy)} hexagons there, too few for {s['neighbours']} neighbours each.")
    nbr = ks.neighbours(xy, s["neighbours"])
    rows, frows = [], []
    for m in sorted(models, key=lambda x: (np.asarray(x["B"]).shape[1], str(x["model"]))):
        B = np.asarray(m["B"], np.float64)
        K = B.shape[1]
        lab = np.asarray(m["lab"], np.int64)
        if len(lab) != len(xy) or (len(lab) and (lab.min() < 0 or lab.max() >= K)):
            raise KReportError(f"The hexagons of model {m['model']} name a top factor outside 0 to {K - 1}.")
        fr, coh, max_cos, n_pairs = ks.fit_stats(lab, nbr, None, B, (), s["near_empty_share"], s["incoh"], None,
                                                 s["distinct_max"])
        like = {}
        for a, b, _c in ks.twin_pairs(B, s["distinct_max"])[2]:
            like.setdefault(a, []).append(b)
            like.setdefault(b, []).append(a)
        names = m.get("names") or {}
        for f in fr:
            k = f["factor"]
            frows.append({"model": m["model"], "factor": k, "name": names.get(k, str(k)),
                          "hexagon_share": f["share"], "coherence": f["coherence"], "near_empty": f["tiny"],
                          "scattered": f["incoherent"], "near_duplicate_of": ",".join(map(str, like.get(k, [])))})
        n_empty = sum(f["tiny"] for f in fr)
        rows.append({"model": m["model"], "k": K, "hexagons": len(xy), "near_empty": n_empty, "in_use": K - n_empty,
                     "scattered": sum(f["incoherent"] for f in fr), "noise_layers": sum(f["noise"] for f in fr),
                     "coherence": coh, "max_similarity": max_cos, "near_duplicate_pairs": n_pairs})
    T = pd.DataFrame(rows)
    rules = ks.k_rules(T.rename(columns={"noise_layers": "noise", "near_duplicate_pairs": "twins"}), s)
    for key in ("region", "programs"):
        T[f"{key}_rule"] = [rules[key]["reasons"][m] for m in T["model"]]
    return T[TABLE_COLS], pd.DataFrame(frows, columns=FACTOR_COLS), rules, s


def thumb_line(T):
    """One sentence on the largest K: how many of its factors are near-empty."""
    r = T.iloc[-1]
    return (f"The largest K is {r['model']}: {int(r['near_empty'])} of its {int(r['k'])} factors are near-empty and "
            f"{int(r['in_use'])} are in use.")


def rule_lines(rules):
    return [f"{r['rule']}: {r['pick'] or 'no model passes'} ({r['text']})" for r in (rules["region"],
                                                                                   rules["programs"])]


# ---------------------------------------------------------------- figure, caption, settings

def draw(T, prefix, font_size=FONT_SIZE, dpi=300):
    """Two plain panels: the factors of each model, in use and near-empty; and the coherence of each model. No
    caption text in the figure. Returns the paths."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from cartoagent_lite import figstyle
    figstyle.style(font_size)
    n = len(T)
    w = max(26.0, 9.0 * n)
    fig, (a, b) = plt.subplots(1, 2, figsize=figstyle.mm(2 * w + 34, 44), gridspec_kw={"wspace": 0.55})
    x = np.arange(n)
    a.bar(x, T["in_use"], width=0.7, color=USE_COLOR, label="in use")
    a.bar(x, T["near_empty"], width=0.7, bottom=T["in_use"], color=EMPTY_COLOR, label="near-empty")
    for i, r in enumerate(T.itertuples()):
        if r.near_empty:
            a.text(i, r.k, str(int(r.near_empty)), ha="center", va="bottom", fontsize=font_size - 0.5)
    a.set_ylabel("factors")
    a.set_ylim(0, float(T["k"].max()) * 1.12)
    a.legend(loc="upper left")
    b.plot(x, T["coherence"], "-o", color=figstyle.INK, markersize=2.5)
    b.set_ylabel("coherence")
    b.set_ylim(0, 1)
    for ax in (a, b):
        ax.set_xticks(x)
        ax.set_xticklabels(T["model"], rotation=45 if n > 3 else 0, ha="right" if n > 3 else "center")
        ax.set_xlim(-0.6, n - 0.4)
    return figstyle.save_figure(fig, prefix, dpi=dpi)


def caption(label, T, rules, s):
    return (f"Factor models of {label}, smallest K first, on {int(T['hexagons'].iloc[0]):,} hexagons. Left: the "
            f"factors of each model; near-empty factors (the top factor of fewer than {100 * s['near_empty_share']:g} "
            f"% of the hexagons) are counted above each bar. Right: coherence, the share of hexagons whose top factor "
            f"is the most frequent one among their {s['neighbours']} nearest hexagons. {RULE_OF_THUMB} "
            f"{thumb_line(T)} The rules, which lean to a small K: " + "; ".join(
                f"the {r['rule']} takes {r['pick'] or 'no model'}" for r in (rules["region"], rules["programs"]))
            + ". They suggest; the choice of K is yours.")


def settings_text(label, T, rules, s, box=None, source=None):
    lines = [f"dataset: {label}",
             f"models: {', '.join(f'{m} (K={k})' for m, k in zip(T['model'], T['k']))}",
             f"hexagons every model has: {int(T['hexagons'].iloc[0]):,}" + (f" (box {box})" if box else ""),
             f"near-empty share (a factor that is the top factor of a smaller share of the hexagons is near-empty): "
             f"{s['near_empty_share']:g}",
             f"neighbours (nearest hexagons a hexagon is compared with): {s['neighbours']}",
             f"incoh (a factor is scattered when a smaller share of its hexagons agree with their neighbours): "
             f"{s['incoh']:g}",
             f"distinct max (two factors at or above this cosine are a near-duplicate pair): {s['distinct_max']:g}",
             f"noise max share (the rules stop at the first K with more noise layers than max(1, this x K)): "
             f"{s['noise_max_share']:g}",
             f"twin max share (region rule: near-duplicate pairs allowed, max(1, this x K)): {s['twin_max_share']:g}",
             f"low coh tol (region rule: coherence within this of the best): {s['low_coh_tol']:g}",
             f"fine coh tol (programs rule: coherence within this of the best): {s['fine_coh_tol']:g}",
             "seed stability: not measured (one published model per K), so the rules have no stability condition",
             "artefact genes: not checked (noise layers = near-empty or scattered factors)"]
    lines += rule_lines(rules)
    if source:
        lines.append(source)
    lines += ["", RULE_OF_THUMB, DEFAULTS_NOTE,
              "The numbers describe; they are not tests. No punkst was run: only the published model tables and "
              "hexagon files were read."]
    return "\n".join(lines) + "\n"


def write_results(T, F, rules, s, out_dir, name, label, draw_figure=True, font_size=FONT_SIZE, dpi=300, box=None):
    """Write the result files into out_dir; returns their paths in order."""
    from cartoagent_lite.tables import write_tsv
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = [str(write_tsv(T, out / f"{name}.tsv")), str(write_tsv(F, out / f"{name}.factors.tsv"))]
    if draw_figure:
        paths += draw(T, out / name, font_size=font_size, dpi=dpi)
        cap = out / f"{name}.caption.md"
        cap.write_text(caption(label, T, rules, s) + "\n", encoding="utf-8")
        paths.append(str(cap))
    st = out / f"{name}.settings.txt"
    st.write_text(settings_text(label, T, rules, s, box=box), encoding="utf-8")
    paths.append(str(st))
    return paths


# ---------------------------------------------------------------- reading a Dataset

def hexagon_width(model):
    """The hexagon width in a model id t{w}-f{n}, or None."""
    m = re.match(r"^t(\d+)-f\d+$", str(model))
    return int(m.group(1)) if m else None


def choose_models(catalog, spec):
    """The model ids to report: the given list, or every factor model (t{w}-f{n}) of the Catalog that has a hexagon
    file. Stops when the automatic list holds several hexagon widths."""
    from cartoagent_lite import datasets as ds
    listed = ds.models(catalog.address, catalog.data, catalog.fetcher)
    if spec and spec.strip().lower() != "auto":
        want = [ds.canonical_model_id(x.strip()) for x in spec.split(",") if x.strip()]
        known = {m["id"] for m in listed}
        bad = [m for m in want if m not in known]
        if bad:
            raise KReportError(f"The Catalog has no model {bad[0]}; its factor models are "
                               f"{', '.join(m['id'] for m in listed if m['family'] == 'lda') or 'none'}.")
        return list(dict.fromkeys(want))
    lda = [m["id"] for m in listed if m["family"] == "lda" and m.get("hexagons")]
    if not lda:
        raise KReportError("This Dataset publishes no factor model with a hexagon file, so there is nothing to "
                           "report.")
    widths = {}
    for m in lda:
        widths.setdefault(hexagon_width(m), []).append(m)
    if len(widths) > 1:
        raise KReportError("The factor models were fitted on hexagons of several widths ("
                           + "; ".join(",".join(v) for v in widths.values())
                           + "); give the models of one width with --models.")
    return lda


def read_model(catalog, model, box=None, catalog_dir=None, say=print):
    """{"model", "B", "names", "xy", "lab"} of one model: its gene-by-factor table and the centre and top factor of
    each hexagon (with a box: the hexagons whose centre is inside)."""
    from cartoagent_lite import compare_models as cm
    from cartoagent_lite import datasets as ds
    from cartoagent_lite import pmtiles_read as P
    entry = catalog.factor(model)
    key, value = ds.hexagon_file(entry)
    if value is None:
        raise KReportError(ds.hexagon_stop(entry, model) or f"The Catalog lists no hexagon file for model {model}.")
    side = cm.load_side(catalog, model)
    cols = sorted(side.ks)
    if cols != list(range(len(cols))):
        raise KReportError(f"The gene table of model {model} does not have the factor columns 0 to {len(cols) - 1}.")
    local = Path(catalog_dir) / str(value) if catalog_dir else None
    src = str(local) if local is not None and local.exists() else catalog.link(value)
    say(f"read {src}")
    h = P.hexagons(P.open_archive(src), box)
    xy = np.column_stack([h["x"], h["y"]]).astype(np.float64)
    lab = h["topK"].astype(np.int64)
    if box is not None:                # as cartoagent's `models qc --bbox`: the hexagons whose centre is inside
        inside = (xy[:, 0] >= box[0]) & (xy[:, 0] <= box[2]) & (xy[:, 1] >= box[1]) & (xy[:, 1] <= box[3])
        xy, lab = xy[inside], lab[inside]
    _u, first = np.unique(np.round(xy, 2), axis=0, return_index=True)       # a hexagon stored twice counts once
    first = np.sort(first)
    return {"model": str(model), "B": side.matrix[cols].to_numpy(np.float64), "names": side.names,
            "xy": xy[first], "lab": lab[first]}


def on_common_hexagons(models):
    """(models with `lab` on the hexagons every model has, xy)."""
    xy, idx = common_hexagons({m["model"]: m["xy"] for m in models})
    return [dict(m, lab=m["lab"][idx[m["model"]]]) for m in models], xy


# ---------------------------------------------------------------- the script

def _parser():
    d = DEFAULTS
    p = argparse.ArgumentParser(
        prog="k_report.py",
        description="Which K: for the factor models a Dataset publishes, how many factors of each are near-empty, "
                    "its coherence, its near-duplicate factor pairs and what the two K rules say, from the "
                    "published model tables and hexagon files (no punkst). Writes a table per model, a table per "
                    "factor, a plain figure with its caption file and a settings file.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Catalog address of the Dataset (s3://bucket/path/catalog.yaml) or its CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset from a local copy of its folder")
    p.add_argument("--models", default="auto", metavar="auto|M1,M2,..",
                   help="the models to report (default auto: every factor model with a hexagon file)")
    p.add_argument("--box", metavar="xmin,ymin,xmax,ymax", help="only the hexagons whose centre is in this box (µm)")
    g = p.add_argument_group("values of the report (defaults: starting values set on one or two other studies; the "
                             "settings file states the values used)")
    g.add_argument("--near-empty-share", type=float, default=d["near_empty_share"],
                   help="a factor is near-empty when it is the top factor of a smaller share of the hexagons "
                        "(default %(default)s)")
    g.add_argument("--incoh", type=float, default=d["incoh"],
                   help="a factor is scattered when a smaller share of its hexagons agree with their neighbours "
                        "(default %(default)s)")
    g.add_argument("--neighbours", type=int, default=d["neighbours"],
                   help="nearest hexagons a hexagon is compared with (default %(default)s, a hexagon's ring)")
    g.add_argument("--distinct-max", type=float, default=d["distinct_max"],
                   help="two factors of one model at or above this cosine are a near-duplicate pair (default "
                        "%(default)s)")
    g.add_argument("--noise-max-share", type=float, default=d["noise_max_share"],
                   help="both rules stop at the first K with more noise layers than max(1, this x K) (default "
                        "%(default)s)")
    g.add_argument("--twin-max-share", type=float, default=d["twin_max_share"],
                   help="region rule: at most max(1, this x K) near-duplicate pairs (default %(default)s)")
    g.add_argument("--low-coh-tol", type=float, default=d["low_coh_tol"],
                   help="region rule: coherence within this of the best (default %(default)s)")
    g.add_argument("--fine-coh-tol", type=float, default=d["fine_coh_tol"],
                   help="programs rule: coherence within this of the best (default %(default)s)")
    p.add_argument("--no-plot", action="store_true", help="no figure")
    p.add_argument("--font-size", type=float, default=FONT_SIZE, help=f"font size in pt (default {FONT_SIZE})")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--out-dir", default="results/k-report", metavar="DIR",
                   help="the results folder (default results/k-report)")
    p.add_argument("--name", default="k-report", help="first part of the file names (default k-report)")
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
        raise KReportError(f"--box must be xmin,ymin,xmax,ymax in µm with min < max, got '{text}'.")
    return v


def _run(args):
    s = check_settings({k: getattr(args, k) for k in DEFAULTS})
    box = _box(args.box)
    if args.font_size <= 0:
        raise KReportError("--font-size must be above 0.")
    catalog = _open(args.dataset, args.catalog_dir)
    mids = choose_models(catalog, args.models)
    models = [read_model(catalog, m, box, args.catalog_dir) for m in mids]
    for m in models:
        if not len(m["xy"]):
            raise KReportError(f"Model {m['model']} has no hexagons" + (" in the box." if box else "."))
    models, xy = on_common_hexagons(models)
    T, F, rules, s = report(models, xy, s)
    label = catalog.address.catalog_id
    paths = write_results(T, F, rules, s, args.out_dir, args.name, label, draw_figure=not args.no_plot,
                          font_size=args.font_size, dpi=args.dpi, box=args.box)
    print(T.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(RULE_OF_THUMB)
    print(thumb_line(T))
    for ln in rule_lines(rules):
        print(ln)
    if len(T) < 2:
        print("One model only: the rules compare several K, so they say little here.")
    print("The rules suggest; you choose K.")
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: k_report.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import compare_models as cm
    from cartoagent_lite import datasets as ds
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite import pmtiles_read as P
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (KReportError, cm.CompareError, dp.DotplotError, ds.DatasetsError, P.TilesError,
            bf.BookmarkFileError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
