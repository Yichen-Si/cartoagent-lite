#!/usr/bin/env python3
# Provenance: tidy_published is moved 2026-12-02 from seqscope/cartoagent cartoagent/commands/markers.py (MIT) at
#   4659b1c. Transform: adapt (notes go to a `note` callback; the ranking is region_de.rank, as there). cartoagent
#   now takes it from here through cartoagent/lite.py. The table of every label (label_table), the settings file
#   and the script are new. See PROVENANCE.tsv.
"""programs — what the labels of a model are, from the small tables a Dataset publishes.

    python3 cartoagent_lite/programs.py --dataset ADDRESS --model MODEL [--labels K,K] [--top 15]
        [--rank-by log10p|fc] [--out-dir DIR]

No punkst and no molecules: the script reads the model's published marker table (`de`: gene, factor, fold change,
p-value, from the fit), its gene-by-label count table and its names.

<name>.labels.tsv, one row per label of the model: K, name, share (the label's share of all counts of the count
table), n_markers (its rows of the marker table that pass the cutoffs) and top_genes (its first --top genes, each
with its fold change). Read it to find the labels that carry a named biology: by genes, never by name.

<name>.markers.tsv, one row per label (all, or --labels) and marker gene, the first --top per label: layer K name
rank gene fold_change log10p chi2 count gene_total frac_in_K share_of_gene. The first twelve columns are those of
cartoagent's `markers` for a published table (count and frac_in_K are empty: the marker table has no counts per
label). share_of_gene = the label's share of the gene's counts in the count table (what the dot size of the marker
dot plot shows): a marker far down the list matters when the label holds most of that gene.

<name>.programs.settings.txt has the values used. The names a Dataset publishes are often written by an AI and not
reviewed: every name is a draft until the user approves it. Exit 0 done; 2 wrong usage or a stop (one sentence on
stderr after `error: `).
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

MIN_FC = 1.5                # a marker row needs at least this fold change (cartoagent's default)
MAX_PVAL = 1e-3             # ... and at most this p-value (cartoagent's default)
TOP = 15
RANK_BY = ("log10p", "fc")
PUBLISHED_COLS = ("gene", "factor", "Chi2", "FoldChange", "gene_total", "log10pval")


class ProgramsError(ValueError):
    """An input or option is unusable; str(e) is one sentence."""


def _quiet(fmt, *args):
    pass


def tidy_published(de, layer_id, names, rank_by="log10p", top=20, factors=None, min_fc=MIN_FC, max_pval=MAX_PVAL,
                   note=_quiet):
    """Tidy a published `gene factor Chi2 pval FoldChange gene_total log10pval` table: the rows that pass min_fc
    and max_pval, of the labels `factors` (None: all), ranked within each label (region_de.rank) and cut to `top`.
    Columns: region_de.MARKER_COLS and frac_in_K (count and frac_in_K are empty: the table has no counts)."""
    from cartoagent_lite import region_de as rde
    miss = [c for c in PUBLISHED_COLS if c not in de.columns]
    if miss:
        raise ProgramsError(f"The published marker table lacks the column(s) {', '.join(miss)}.")
    t = pd.DataFrame({"layer": layer_id, "K": pd.to_numeric(de["factor"]).astype(int)})
    t["name"] = [names.get(int(k), str(k)) for k in t["K"]]
    t["rank"] = 0
    t["gene"] = de["gene"].astype(str).to_numpy()
    t["fold_change"] = pd.to_numeric(de["FoldChange"]).astype(float).to_numpy()
    t["log10p"] = pd.to_numeric(de["log10pval"]).astype(float).to_numpy()
    t["chi2"] = pd.to_numeric(de["Chi2"]).astype(float).to_numpy()
    t["count"] = np.nan
    t["gene_total"] = pd.to_numeric(de["gene_total"]).astype(float).to_numpy()
    t["frac_in_K"] = np.nan
    n0 = len(t)
    t = t[(t["fold_change"] >= min_fc) & (t["log10p"] >= -np.log10(max_pval))]
    if len(t) < n0:
        note("published DE: %d of %d rows pass FoldChange >= %g and p <= %g", len(t), n0, min_fc, max_pval)
    if factors is not None:
        t = t[t["K"].isin(factors)]
    return rde.rank(t, ["K"], rank_by, top, note=note)[rde.MARKER_COLS + ["frac_in_K"]]


def gene_shares(counts):
    """{(gene, K): the label's share of the gene's counts} of a gene-by-label count table (columns int K)."""
    ks = [c for c in counts.columns if isinstance(c, (int, np.integer)) and c >= 0]
    v = counts[ks].to_numpy(dtype=float)
    tot = v.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.where(tot > 0, v / tot, np.nan)
    return pd.DataFrame(s, index=counts.index.astype(str), columns=ks)


def label_table(markers, counts, names, n_labels, top=TOP):
    """One row per label 0..n_labels-1: K, name, share (of all counts of the count table), n_markers and top_genes
    ('GENE (fold change)', the first `top` of the ranked `markers` table of every label)."""
    ks = [c for c in counts.columns if isinstance(c, (int, np.integer)) and c >= 0]
    mass = counts[ks].sum(axis=0)
    total = float(mass.sum())
    rows = []
    for k in range(int(n_labels)):
        m = markers[markers["K"] == k].sort_values("rank")
        rows.append({"K": k, "name": names.get(k, str(k)),
                     "share": float(mass.get(k, 0.0)) / total if total > 0 else float("nan"),
                     "n_markers": int(len(m)),
                     "top_genes": ", ".join(f"{g} ({fc:.3g})" for g, fc in zip(m["gene"].head(top),
                                                                             m["fold_change"].head(top)))})
    return pd.DataFrame(rows, columns=["K", "name", "share", "n_markers", "top_genes"])


def read_published(catalog, model):
    """(marker table as a DataFrame with the published columns, its link) of a model, or a stop."""
    entry = catalog.factor(model)
    if not entry.get("de"):
        raise ProgramsError(f"Model {model} publishes no marker table (no `de` entry in the Catalog); use the "
                            "marker dot plot of regions instead.")
    return pd.DataFrame(catalog.table(entry["de"])), catalog.link(entry["de"])


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="programs.py",
        description="What the labels of a model are, from the tables a Dataset publishes: every label with its "
                    "size and top marker genes, and the marker genes of chosen labels. No punkst, no molecules.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--model", required=True, metavar="MODEL", help="a model of the Dataset")
    p.add_argument("--labels", metavar="K,K", help="the labels of the marker table (default: all)")
    p.add_argument("--top", type=int, default=TOP, help=f"marker genes per label (default {TOP})")
    p.add_argument("--rank-by", choices=RANK_BY, default="log10p",
                   help="rank the genes of a label by p-value (default) or by fold change (helps rare labels)")
    p.add_argument("--min-fc", type=float, default=MIN_FC,
                   help=f"a marker row needs at least this fold change (default {MIN_FC:g}, cartoagent's)")
    p.add_argument("--max-pval", type=float, default=MAX_PVAL,
                   help=f"a marker row needs at most this p-value (default {MAX_PVAL:g}, cartoagent's)")
    p.add_argument("--out-dir", default="results/programs", metavar="DIR",
                   help="the results folder (default results/programs)")
    p.add_argument("--name", help="first part of the file names (default: the model)")
    return p


def _run(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite.tables import write_tsv
    if args.top < 1 or args.min_fc <= 0 or not 0 < args.max_pval <= 1:
        raise ProgramsError("--top must be 1 or more, --min-fc above 0 and --max-pval between 0 and 1.")
    try:
        labels = [int(v) for v in str(args.labels or "").split(",") if v.strip()] or None
    except ValueError:
        raise ProgramsError("--labels takes whole numbers separated by commas, for example 3,7.") from None
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    de, de_link = read_published(catalog, args.model)
    pub = dp.published_tables(catalog, args.model)
    K = max(len(pub.labels), (max(pub.labels) + 1) if pub.labels else 0)
    bad = [k for k in (labels or []) if not 0 <= k < K]
    if bad:
        raise ProgramsError(f"--labels: {', '.join(map(str, bad))} is outside 0 to {K - 1} of {args.model}.")
    names = {int(k): str(v) for k, v in (pub.names or {}).items()}
    every = tidy_published(de, args.model, names, args.rank_by, args.top, None, args.min_fc, args.max_pval)
    passing = tidy_published(de, args.model, names, args.rank_by, 10 ** 9, None, args.min_fc, args.max_pval)
    lab = label_table(every, pub.counts, names, K, args.top)
    lab["n_markers"] = [int((passing["K"] == k).sum()) for k in lab["K"]]
    mk = every if labels is None else every[every["K"].isin(labels)]
    shares = gene_shares(pub.counts)
    mk = mk.assign(share_of_gene=[float(shares.at[g, k]) if g in shares.index and k in shares.columns else np.nan
                                  for g, k in zip(mk["gene"], mk["K"])])
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / (args.name or C._safe(args.model))
    paths = [str(write_tsv(lab, f"{stem}.labels.tsv")), str(write_tsv(mk, f"{stem}.markers.tsv"))]
    draft = pub.names_key == "alias_ai"
    st = Path(f"{stem}.programs.settings.txt")
    st.write_text("\n".join([
        f"dataset: {dataset}", f"model: {args.model} ({K} labels)",
        f"marker table: {de_link} (the model's published table; nothing was computed again)",
        f"count table: {pub.counts_from} (Catalog key `{pub.counts_key}`): share and share_of_gene",
        "names: " + (f"the Catalog's `{pub.names_key}` table" + (", written by an AI and not reviewed (draft names)"
                                                               if draft else "") if pub.names_key else "none"),
        f"labels of the marker table: {'all' if labels is None else ','.join(map(str, labels))}",
        f"rank_by: {args.rank_by}; top: {args.top}; min_fc: {args.min_fc:g}; max_pval: {args.max_pval:g}",
        "", "The marker table comes from the fit of the model on the whole data; a region can differ."]) + "\n",
        encoding="utf-8")
    paths.append(str(st))
    print(f"{args.model}: {K} labels" + ("; the names are drafts written by an AI" if draft else ""))
    show = lab if labels is None else lab[lab["K"].isin(labels)]
    for r in show.itertuples(index=False):
        genes = ", ".join(r.top_genes.split(", ")[:5]) if r.top_genes else "no marker row"
        print(f"  {r.K:>3} {str(r.name)[:30]:<30} {r.share:6.2%}  {genes}")
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: programs.py needs the Python packages {', '.join(_MISSING)}; install them with "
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
    except (ProgramsError, C.CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:
        if type(e).__name__ not in ("RegionDeError", "DatasetsError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
