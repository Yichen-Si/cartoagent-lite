#!/usr/bin/env python3
# Provenance: the contrast file of punkst's test across inputs (contrast_rows, pair_contrasts, contrast_text) and
#   its reader (read_contrast_file, group_label) are moved from seqscope/cartoagent cartoagent/commands/de.py
#   (run_samples, read_contrast_file, _group_label), MIT, at 5aa9141. Transform: adapt (errors are SampleDeError).
#   The reading of the Samples, one region per Sample, the caption, the settings file and the script are new; the
#   tables and the volcano figure are region_de.py's. See PROVENANCE.tsv.
"""sample_de — which genes differ between two groups of Samples of a Multi-sample dataset, within each factor,
with one region per Sample.

    python3 cartoagent_lite/sample_de.py --dataset MULTI --model MODEL --sheet SHEET.tsv --a CONTROL --b DISEASE \
        --roi SAMPLE=FILE [SAMPLE=FILE ..] [--box SAMPLE=xmin,ymin,xmax,ymax ..] [--out-dir DIR] [--work DIR]

MULTI is a Multi-sample dataset (its CartoStore id or the address of its multi-catalog.yaml); MODEL a factor model
fitted on all Samples together. The Sample sheet (samples.py has its form) gives each Sample's group in the column
--group-by (default condition); --a and --b name the two groups. Every Sample compared needs one region: an ROI
file (CartoScope GeoJSON, µm; all ROIs of the file are taken together) or a box. Samples of the two groups with no
region are left out, with a note. Whole Samples are not read here: that is gigabytes per Sample, and stays with
the installed cartoagent command.

The test is punkst's `multi-conditional-de-pixel`: it reads the molecules inside each Sample's region with the
three most probable factors of each molecule's pixel, bins them into grid units (20 µm) per factor, and fits per
gene and factor a binomial model with robust standard errors over the units of group A against those of group B.
Results (plain files in --out-dir): <name>.sample-de.tsv (one row per factor and gene, columns as region_de.py
writes them: beta above 0 means higher in B; fdr; low_n; absent_in), <name>.sample-de.abundance.tsv, a volcano
figure (<name>.sample-de.volcano.png|pdf) with its caption file, <name>.sample-de.contrast.tsv (the design given
to punkst) and <name>.sample-de.settings.txt with every value used. Working files go to --work.
Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

What the result can carry: the observations of this test are grid units inside the regions, not Samples. With one
or two Samples per group a small p says that these regions differ; it does not say that the condition does. A
gene should also point the same way in each Sample before it is believed.
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]

SUBCOMMAND = "multi-conditional-de-pixel"
# the columns of a contrast file that are not contrasts (punkst's names)
CONTRAST_META = {"anno", "anno_prefix", "pts", "pts_prefix", "pmtiles", "region", "label", "confusion"}


class SampleDeError(ValueError):
    """A stop with one sentence for the user."""


def _note(fmt, *args):
    print("note: " + (fmt % args if args else fmt), file=sys.stderr, flush=True)


def _say(m):
    print(m, flush=True)


# ---------------------------------------------------------------- the contrast file

def pair_contrasts(labels):
    """(pairs of row numbers, contrast names) for every pair of rows, A before B: each row is its own group."""
    pairs = [(i, j) for i in range(len(labels)) for j in range(i + 1, len(labels))]
    return pairs, [f"{labels[i]}_vs_{labels[j]}" for i, j in pairs]


def contrast_text(sources, regions, labels, names, signs, columns=("pmtiles",)):
    """The text of a punkst contrast file. One row per input: its source cells (`columns`: 'pmtiles', or 'anno'
    and 'pts'), its region file, its label, then -1 / 0 / 1 per contrast column (`names`). sources: one tuple of
    cells per row; signs: one list per row."""
    lines = ["\t".join(list(columns) + ["region", "label"] + list(names))]
    for src, reg, lab, sg in zip(sources, regions, labels, signs):
        lines.append("\t".join([str(x) for x in src] + [str(reg), str(lab)] + [str(int(x)) for x in sg]))
    return "\n".join(lines) + "\n"


def pair_signs(n, pairs):
    """The -1 / 0 / 1 cells of row idx for every pair contrast: -1 when it is the pair's A, 1 when its B."""
    return [[-1 if i == idx else 1 if j == idx else 0 for i, j in pairs] for idx in range(n)]


def read_contrast_file(path):
    """Parse a punkst contrast file as punkst does (multi_cde_pixel readContrastDesignFile): tab-separated
    when the header has `region` or an empty cell, else tabs or spaces; '#' and empty rows skipped; a row's
    label is its `label` cell or, empty, its row index. Returns {"has_region", "labels", "inputs" (per row:
    'pmtiles' when its pmtiles cell is set, else 'anno'), "contrasts": {name: (labels of the -1 rows (A), labels of
    the +1 rows (B))}, "excluded": {name: labels of the 0 rows}}."""
    p = Path(path)
    if not p.is_file():
        raise SampleDeError(f"--contrast {path}: no such file")
    lines = p.read_text().splitlines()
    if not lines:
        raise SampleDeError(f"--contrast {path}: the file is empty")
    hdr = lines[0].split("\t")
    ws = "region" not in hdr and "" not in hdr

    def split(line):
        return [x for x in line.replace(" ", "\t").split("\t") if x] if ws else line.split("\t")

    hdr = split(lines[0])
    col = {h: i for i, h in reversed(list(enumerate(hdr)))}   # first column of each name, as punkst
    meta = {col[h] for h in CONTRAST_META if h in col}
    ccols = [i for i in range(len(hdr)) if i not in meta]
    if not ccols:
        raise SampleDeError(f"--contrast {path}: no contrast column (values -1/0/1) next to "
                            f"{', '.join(sorted(CONTRAST_META & set(hdr)))}")
    names = [hdr[i] or str(n) for n, i in enumerate(ccols)]
    has_region = "region" in col
    labels, signs, kinds = [], [], []
    for line in lines[1:]:
        if not line or line.startswith("#"):
            continue
        tok = split(line)
        if len(tok) != len(hdr):
            raise SampleDeError(f"--contrast {path}: a row has {len(tok)} columns, the header {len(hdr)}: "
                                f"{line}")
        lab = tok[col["label"]] if "label" in col else ""
        labels.append(lab or str(len(labels)))
        kinds.append("pmtiles" if "pmtiles" in col and tok[col["pmtiles"]] else "anno")
        try:
            signs.append([int(tok[i]) for i in ccols])
        except ValueError:
            raise SampleDeError(f"--contrast {path}: contrast values must be -1, 0 or 1: {line}") from None
    if not labels:
        raise SampleDeError(f"--contrast {path}: a header but no rows")
    contrasts, excluded = {}, {}
    for j, name in enumerate(names):
        a = [lab for lab, s in zip(labels, signs) if s[j] == -1]
        b = [lab for lab, s in zip(labels, signs) if s[j] == 1]
        if not a or not b:
            raise SampleDeError(f"--contrast {path}: contrast {name} needs at least one -1 row (A) and one "
                                "+1 row (B)")
        contrasts[name] = (a, b)
        excluded[name] = [lab for lab, s in zip(labels, signs) if s[j] == 0]
    return {"has_region": has_region, "labels": labels, "inputs": kinds, "contrasts": contrasts,
            "excluded": excluded}


def group_label(rows):
    """The name of a group of contrast-file rows in `direction` and `absent_in`: its row label, or 'l1+l2'."""
    return "+".join(dict.fromkeys(rows))


# ---------------------------------------------------------------- one region per Sample

def sample_regions(rois=(), boxes=(), lut=None):
    """{Sample key: [(title, feature)]} from 'SAMPLE=FILE' and 'SAMPLE=xmin,ymin,xmax,ymax'. lut: {spelling:
    key}. A Sample may be given once."""
    from cartoagent_lite import composition as C
    from cartoagent_lite import region_counts as rc
    out = {}
    for spec, is_box in [(s, False) for s in rois] + [(s, True) for s in boxes]:
        name, sep, value = str(spec).partition("=")
        name, value = name.strip(), value.strip()
        if not sep or not name or not value:
            raise SampleDeError(f"Give each region as SAMPLE={'xmin,ymin,xmax,ymax' if is_box else 'FILE'}, not "
                                f"'{spec}'.")
        if lut is not None and name not in lut:
            raise SampleDeError(f"{name} is not a Sample of this Dataset; its Samples are "
                                f"{', '.join(dict.fromkeys(lut.values()))}.")
        key = lut[name] if lut is not None else name
        if key in out:
            raise SampleDeError(f"Sample {key} has two regions; give one region per Sample.")
        if is_box:
            _, box = C.parse_box(value)
            out[key] = [C.box_feature(f"box {value}", box)]
        else:
            feats = rc.read_roi_features(value)
            if not feats:
                raise SampleDeError(f"The ROI file {value} holds no ROI.")
            out[key] = feats
    return out


def run_test(binary, multi, model, keys, regions, labels, signs, contrast, prefix, grid_size=20, min_count=10,
             min_gene_total=30, min_prob=None, threads=1, log=None):
    """Run `punkst multi-conditional-de-pixel` on one region per Sample. keys: the Samples; regions: {key:
    [(title, feature)]}; labels: one row label per Sample; signs: -1 (A), 1 (B) per Sample; contrast: the name of
    the contrast column. punkst's tables are <prefix>.<contrast>.tsv, .da.tsv, <prefix>.nobs.tsv and .sums.tsv.
    Returns {sources, features, n_genes, regions, contrast_file, layer}."""
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import region_de as rde
    from cartoagent_lite import regions as R
    from cartoagent_lite.roi_cache import catalog_fields
    cats = [multi.catalog(k) for k in keys]
    decs = {C.decode_id(c, model) for c in cats}
    lay = C.layer_of(cats[0], model)
    if len(decs) != 1 or len({C.layer_of(c, model).n_labels for c in cats}) != 1 or not lay.n_labels:
        raise SampleDeError(f"The Samples do not agree on model {model}, so it cannot be tested across them.")
    fields = [catalog_fields(c.factor(model)) for c in cats]
    if any(item != fields[0] for item in fields[1:]):
        raise SampleDeError("The Samples specify different molecule PMTiles fields.")
    genes = sorted(set().union(*(set(rde.panel_genes(c)) for c in cats)))
    feats = Path(f"{prefix}.features.txt")
    feats.parent.mkdir(parents=True, exist_ok=True)
    feats.write_text("\n".join(genes) + "\n")
    srcs = [R.molecules_source(c) for c in cats]
    files = {k: rde.region_file(regions[k], f"{prefix}.{lab}.geojson") for k, lab in zip(keys, labels)}
    cf = Path(f"{prefix}.contrast.tsv")
    cf.write_text(contrast_text([(s,) for s in srcs], [files[k] for k in keys], labels, [contrast],
                                [[s] for s in signs]))
    for stale in (f"{prefix}.{contrast}.tsv", f"{prefix}.{contrast}.da.tsv", f"{prefix}.nobs.tsv",
                  f"{prefix}.sums.tsv"):
        Path(stale).unlink(missing_ok=True)
    flags = pr.pixel_source_args("", decs.pop(), lay.n_labels, feats, fields=fields[0])[2:]
    pr.run(binary, pr.multi_conditional_de_args(["--contrast", str(cf)], flags, prefix, grid_size=grid_size,
                                                min_count=min_count, min_gene_total=min_gene_total,
                                                threads=threads, min_prob=min_prob), log=log)
    return {"sources": dict(zip(keys, srcs)), "features": str(feats), "n_genes": len(genes), "regions": files,
            "contrast_file": str(cf), "layer": lay}


def units_per_sample(prefix, labels, keys):
    """{Sample: {K: grid units}} from punkst's nobs table (its `Data` column holds the row labels)."""
    from cartoagent_lite import region_de as rde
    nobs = rde._nobs(prefix)
    out = {k: {} for k in keys}
    if nobs is None:
        return out
    by = dict(zip(labels, keys))
    for lab, k, n in zip(nobs["Data"].astype(str), nobs["Slice"].astype(int), nobs["nUnits"].astype(int)):
        if lab in by:
            out[by[lab]][int(k)] = int(n)
    return out


def caption(info, a, b, keys_a, keys_b, fdr, keep_low_n, min_units, label_top, chosen, dataset=None, model=None,
            names_note=None):
    """The caption of the volcano figure, plain text."""
    per = "; ".join(f"factor {k}: {x} higher in {a}, {y} higher in {b}, of {n} genes tested"
                    for k, (x, y, n) in info["counts"].items())
    text = (f"Genes that differ between {a} ({len(keys_a)} Sample{'s' if len(keys_a) != 1 else ''}: "
            f"{', '.join(keys_a)}) and {b} ({len(keys_b)}: {', '.join(keys_b)})"
            + (f" of {dataset}" if dataset else "") + ", one region per Sample, within "
            + (f"factors of {model}" if model else "factors") + f": one panel per factor ({chosen}). Each point is "
            "a gene; x is beta, punkst's estimate, on a log scale, of the change of the gene's share of the factor's "
            f"molecules between the groups (beta > 0: higher in {b}); y is -log10 p. Coloured points have a false "
            f"discovery rate below {fdr:g} (Benjamini-Hochberg over all factors and genes tested)"
            + ("" if keep_low_n else f" in a factor with at least {min_units} grid units in each group")
            + f"; blue: higher in {a}, red: higher in {b}; grey: the others. Named: up to {label_top} genes per "
            f"side, by p. {per}.")
    if info["n_capped"]:
        text += (f" {info['n_capped']} point{'s' if info['n_capped'] != 1 else ''} above -log10 p "
                 f"{info['ymax']:.1f} are drawn as triangles at the top.")
    text += (" A gene absent from one group has a beta set by a pseudocount: read it as a bound. The observations "
             "of the test are grid units inside the regions, not Samples: with few Samples per group it says that "
             "these regions differ, not that the condition does.")
    if names_note:
        text += " " + names_note
    return text


def settings_text(dataset, model, lay, a, b, keys_a, keys_b, left_out, run, opts, summ, prefix, units, sheet,
                  group_by, figure=None, punkst=None):
    """The settings file: the values used, one per line."""
    lines = [f"dataset: {dataset}",
             f"model: {model} ({lay.n_labels} factors), fitted on all Samples together",
             f"Sample sheet: {sheet}; groups from column {group_by}",
             f"group A ({a}): {', '.join(keys_a)}",
             f"group B ({b}): {', '.join(keys_b)}",
             f"Samples of the two groups left out (no region given): {', '.join(left_out) or 'none'}",
             f"contrast: {a}_vs_{b}; beta > 0 means higher in {b}",
             f"test: punkst {SUBCOMMAND} ({punkst})" if punkst else f"test: punkst {SUBCOMMAND}",
             f"design given to punkst: {run['contrast_file']}",
             f"genes tested: the {run['n_genes']} genes of the Samples' panels ({run['features']})",
             f"grid unit: {opts['grid_size']:g} µm (--grid-size; cartoagent's value 20)",
             f"minimum count of a factor in a grid unit: {opts['min_count']:g} (--min-count; cartoagent's value 10)",
             f"minimum count of a gene in a factor, all regions together: {opts['min_gene_total']:g} "
             "(--min-gene-total; cartoagent's value 30 with regions)",
             "minimum probability for a molecule to count in a factor: "
             + (f"{opts['min_prob']:g} (--min-prob)" if opts.get("min_prob") is not None else
                "punkst's own value, 0.01 (--min-prob not given)"),
             "false discovery rate: Benjamini-Hochberg over every row punkst wrote for the contrast",
             "p value cut of the table: " + (f"rows with p above {opts['max_pval']:g} dropped after the false "
                                              "discovery rate was computed (--max-pval)"
                                              if opts.get("max_pval") is not None else "none (--max-pval not given)"),
             f"low_n: a factor with fewer than {opts['min_units']} grid units in one group, all its Samples "
             "together (--min-units; cartoagent's value 10)",
             f"rows: {summ['rows']} ({summ['rows_tested']} tested, {summ['rows_low_n']} low_n); "
             f"{summ['rows_fdr05_not_low_n']} with fdr < 0.05 and not low_n, "
             f"{summ['rows_fdr05_not_low_n_absent_in_one']} of them absent from one group",
             f"punkst's tables: {prefix}.{a}_vs_{b}.tsv, .da.tsv, {prefix}.nobs.tsv, {prefix}.sums.tsv",
             "regions and molecules read:"]
    for k in keys_a + keys_b:
        n = sum(units.get(k, {}).values())
        lines.append(f"  {k}: region {run['regions'][k]}; molecules {run['sources'][k]}; {n} grid units over all "
                     "factors")
    if figure:
        lines += [f"figure: factors {', '.join(str(k) for k in figure['factors'])} ({figure['chosen']})",
                  f"figure: coloured below a false discovery rate of {figure['fdr']:g} (--fdr; cartoagent's value "
                  "0.05)" + ("" if figure["keep_low_n"] else ", low_n rows never coloured (--keep-low-n colours them)"),
                  f"figure: up to {figure['label_top']} genes named per side (--label-top)"]
    lines += ["", "The observations of this test are grid units inside the regions, not Samples. With few Samples "
                  "per group it says that these regions differ, not that the condition does."]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- the script

def _parser():
    from cartoagent_lite import region_de as rde
    T = rde.TEST
    p = argparse.ArgumentParser(
        prog="sample_de.py",
        description="Which genes differ between two groups of Samples of a Multi-sample dataset, within each "
                    "factor of a model fitted on all Samples together, with one region per Sample (punkst's test, "
                    "grid units as observations).")
    p.add_argument("--dataset", required=True, metavar="MULTI",
                   help="the Multi-sample dataset: its CartoStore id or the address of its multi-catalog.yaml")
    p.add_argument("--model", required=True, help="a factor model fitted on all Samples together")
    p.add_argument("--sheet", required=True, metavar="SHEET.tsv", help="the Sample sheet (samples.py has its form)")
    p.add_argument("--group-by", default="condition", metavar="COLUMN",
                   help="the column of the Sample sheet that gives the groups [condition]")
    p.add_argument("--a", required=True, metavar="GROUP", help="group A (the reference, for example the controls)")
    p.add_argument("--b", required=True, metavar="GROUP", help="group B (beta above 0 means higher here)")
    p.add_argument("--roi", nargs="+", action="extend", default=[], metavar="SAMPLE=FILE",
                   help="the region of a Sample: an ROI file (all its ROIs together); several after one --roi, "
                        "or the option repeated")
    p.add_argument("--box", nargs="+", action="extend", default=[], metavar="SAMPLE=xmin,ymin,xmax,ymax",
                   help="the region of a Sample: a box in µm; several after one --box, or the option repeated")
    p.add_argument("--name", help="first part of the result file names [<model>.<A>_vs_<B>]")
    p.add_argument("--out-dir", default="results/sample-de", help="results folder [results/sample-de]")
    p.add_argument("--work", default="work", help="working folder (punkst, its tables) [work]")
    p.add_argument("--punkst", help="path of the punkst program (default: found or downloaded)")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the small Catalog files from this local copy")
    p.add_argument("--threads", type=int, default=4, help="threads of punkst [4]")
    g = p.add_argument_group("the test (defaults are cartoagent's; the settings file states each)")
    g.add_argument("--grid-size", type=float, default=T["grid_size"], help="grid unit in µm [20]")
    g.add_argument("--min-count", type=float, default=T["min_count"], help="least count of a factor in a unit [10]")
    g.add_argument("--min-gene-total", type=float, default=T["min_gene_total"],
                   help="least count of a gene in a factor, all regions together [30]")
    g.add_argument("--min-prob", type=float, default=None, help="least probability for a molecule to count")
    g.add_argument("--max-pval", type=float, default=None, help="drop rows with p above this (after the fdr)")
    g.add_argument("--min-units", type=int, default=T["min_units"],
                   help="low_n: fewer grid units than this in one group [10]")
    f = p.add_argument_group("the figure")
    f.add_argument("--factors", metavar="K,K", help="the factors to draw (default: those with most molecules)")
    f.add_argument("--max-factors", type=int, default=rde.DEFAULT_PANELS, help="panels without --factors [4]")
    f.add_argument("--fdr", type=float, default=T["fdr"], help="false discovery rate of a coloured point [0.05]")
    f.add_argument("--keep-low-n", action="store_true", help="colour low_n rows too")
    f.add_argument("--label-top", type=int, default=rde.DEFAULT_LABEL_TOP, help="genes named per side [5]")
    f.add_argument("--genes", metavar="G,G", help="genes to name as well")
    f.add_argument("--label-mode", default="K:name", choices=("K", "name", "K:name"), help="panel titles [K:name]")
    f.add_argument("--font-size", type=float, default=6.5, help="font size in points [6.5]")
    f.add_argument("--dpi", type=int, default=300, help="resolution of the PNG [300]")
    f.add_argument("--no-plot", action="store_true", help="write the tables only")
    return p


def _fmt(x, spec):
    return x if isinstance(x, str) else ("NA" if x is None else format(x, spec))


def _run(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import region_de as rde
    from cartoagent_lite import regions as R
    from cartoagent_lite import samples as S
    from cartoagent_lite.tables import write_tsv
    if args.grid_size <= 0 or args.min_units < 0 or not 0 < args.fdr <= 1 or args.label_top < 0 \
            or args.max_factors < 1 or args.threads < 1 or args.font_size <= 0:
        raise SampleDeError("--grid-size, --threads, --max-factors and --font-size must be above 0, and --fdr "
                            "between 0 and 1.")
    if args.a == args.b:
        raise SampleDeError("--a and --b name the same group.")
    multi = S.open_multi(args.dataset, args.catalog_dir, say=_say)
    model = S.check_joint(multi, args.model)
    sheet = S.read_sheet(args.sheet, multi.samples, multi.id)
    gmap = {k: v[args.group_by] for k, v in sheet.items() if args.group_by in v}
    values = list(dict.fromkeys(gmap.values()))
    for g in (args.a, args.b):
        if g not in values:
            raise SampleDeError(f"The Sample sheet has no Sample with {args.group_by} {g}; its values are "
                                f"{', '.join(values) or 'none'}.")
    regions = sample_regions(args.roi, args.box, S.sample_lookup(multi.samples, multi.id))
    other = [k for k in regions if gmap.get(k) not in (args.a, args.b)]
    if other:
        raise SampleDeError(f"Sample {other[0]} has a region but is in neither {args.a} nor {args.b} in the "
                            "Sample sheet.")
    keys_a = [k for k in multi.keys if gmap.get(k) == args.a and k in regions]
    keys_b = [k for k in multi.keys if gmap.get(k) == args.b and k in regions]
    left = [k for k in multi.keys if gmap.get(k) in (args.a, args.b) and k not in regions]
    if not keys_a or not keys_b:
        raise SampleDeError(f"Give a region (--roi SAMPLE=FILE or --box SAMPLE=xmin,ymin,xmax,ymax) for at least "
                            f"one Sample of {args.a} and one of {args.b}.")
    if left:
        _note("no region for %d Sample%s of the two groups: left out (the settings file lists them)", len(left),
              "" if len(left) == 1 else "s")
    keys = keys_a + keys_b
    la, lb = rde.safe_name(args.a), rde.safe_name(args.b)
    labels = [rde.safe_name(k) for k in keys]
    if len(set(labels)) != len(labels) or la == lb:
        raise SampleDeError("Two Samples or the two groups get the same name once unusual characters are taken "
                            "out; rename them in the Sample sheet.")
    contrast = f"{la}_vs_{lb}"
    signs = [-1] * len(keys_a) + [1] * len(keys_b)
    try:
        C.decode_id(multi.catalog(keys[0]), model)
    except C.CompositionError:
        raise SampleDeError(f"Model {model} has no per-pixel labels in the molecule files, so genes cannot be "
                            "tested within its factors; give a factor model.") from None
    binary = pr.require(pr.ensure(args.work, args.punkst, note=_say), [SUBCOMMAND])
    name = args.name or f"{C._safe(model)}.{contrast}"
    prefix = Path(args.work) / "sample-de" / C._safe(multi.id) / C._safe(name)
    _say(f"testing {la} ({len(keys_a)} Samples) against {lb} ({len(keys_b)}) within the factors of {model} with "
         "punkst (reads the molecules of every region; a minute or more)")
    run = run_test(binary, multi, model, keys, regions, labels, signs, contrast, prefix, grid_size=args.grid_size,
                   min_count=args.min_count, min_gene_total=args.min_gene_total, min_prob=args.min_prob,
                   threads=args.threads, log=f"{prefix}.punkst.log")
    lay = run["layer"]
    data_a, data_b = labels[:len(keys_a)], labels[len(keys_a):]
    t = rde.tidy_pixel(prefix, la, lb, lay.names, args.min_units, contrast=contrast, data_a=data_a, data_b=data_b)
    n_all = len(t)
    if not n_all:
        raise SampleDeError(f"punkst tested no gene: the regions hold too few molecules with a factor of {model}; "
                            "check their coordinates (µm) or give larger regions.")
    t, dropped = rde.filter_max_pval(t, args.max_pval)
    da = rde.tidy_da(prefix, la, lb, lay.names, args.min_units, contrast=contrast, data_a=data_a, data_b=data_b)
    summ = rde.summarize(t, da, la, lb, n_all, dropped)
    units = units_per_sample(prefix, labels, keys)
    empty = [k for k in keys if not sum(units[k].values())]
    if empty:
        _note("no grid unit in the region of %s: check its coordinates (µm)", ", ".join(empty))
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{name}.sample-de"
    design = Path(f"{stem}.contrast.tsv")
    design.write_text(Path(run["contrast_file"]).read_text())
    paths = [str(write_tsv(t, f"{stem}.tsv")), str(write_tsv(da, f"{stem}.abundance.tsv")), str(design)]
    names_note = ("The factor names come from the Dataset's alias_ai table: written by an AI, not reviewed (draft "
                  "names).") if R.names_colours(multi.catalog(keys[0]), model)[1] == "alias_ai" else None
    figure = None
    if not args.no_plot and len(t):
        factors = rde._factors(args.factors)
        chosen = "the factors asked for"
        if not factors:
            factors = rde.factors_by_molecules(t, args.max_factors, args.keep_low_n)
            chosen = f"the {len(factors)} with most molecules in the regions"
        force = [x.strip() for x in (args.genes or "").split(",") if x.strip()]
        figs, info = rde.draw_volcano(t, f"{stem}.volcano", factors, fdr=args.fdr, keep_low_n=args.keep_low_n,
                                      label_top=args.label_top, genes=force, label_mode=args.label_mode,
                                      font_size=args.font_size, dpi=args.dpi)
        cap = Path(f"{stem}.volcano.caption.md")
        cap.write_text(caption(info, la, lb, keys_a, keys_b, args.fdr, args.keep_low_n, args.min_units,
                               args.label_top, chosen, multi.id, model, names_note) + "\n", encoding="utf-8")
        paths += figs + [str(cap)]
        figure = dict(info, chosen=chosen, fdr=args.fdr, keep_low_n=args.keep_low_n, label_top=args.label_top)
    st = Path(f"{stem}.settings.txt")
    st.write_text(settings_text(args.dataset, model, lay, la, lb, keys_a, keys_b, left, run,
                                dict(grid_size=args.grid_size, min_count=args.min_count,
                                     min_gene_total=args.min_gene_total, min_prob=args.min_prob,
                                     max_pval=args.max_pval, min_units=args.min_units),
                                summ, prefix, units, args.sheet, args.group_by, figure, binary), encoding="utf-8")
    paths.append(str(st))
    print(f"sample-de  {model}  {la} ({len(keys_a)} Samples) against {lb} ({len(keys_b)}): {summ['rows']} rows "
          f"({summ['rows_low_n']} low_n), {summ['rows_fdr05_not_low_n']} with fdr < 0.05 and at least "
          f"{args.min_units} grid units in both groups ({summ['rows_fdr05_not_low_n_absent_in_one']} of them absent "
          f"from one group); beta > 0 = higher in {lb}")
    for r in summ["top"]:
        print(f"  {r['K']:>3} {r['name'][:28]:<28} {r['gene']:<10} beta {_fmt(r['beta'], '+.2f')}  log10p "
              f"{_fmt(r['log10p'], '.1f')}  higher in {r['direction']}"
              + (f"  [absent in {r['absent_in']}]" if r["absent_in"] else ""))
    _note("the observations of this test are grid units inside the regions, not Samples: with few Samples per "
          "group it says that these regions differ, not that the condition does")
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: sample_de.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import composition as C
    from cartoagent_lite import datasets as D
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite import region_de as rde
    from cartoagent_lite import samples as S
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except (SampleDeError, S.SamplesError, rde.RegionDeError, C.CompositionError, D.DatasetsError, dp.DotplotError,
            bf.BookmarkFileError) as e:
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
