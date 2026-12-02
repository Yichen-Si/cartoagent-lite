#!/usr/bin/env python3
# Provenance: the tidy tables of punkst's test of two regions within each factor (tidy_pixel, _add_nobs, tidy_da,
#   filter_max_pval, summarize) are moved from seqscope/cartoagent cartoagent/commands/de.py; what a volcano figure
#   shows (de_sides, de_significant, de_top_genes, factor_order, volcano_ymax, label_positions) from
#   cartoagent/commands/plot.py (de_sides, de_significant, de_top_genes, de_factor_order, _volcano); the tidy table
#   of the quick screen (rank, read_dechisq, base_tidy, tidy_compare) from cartoagent/commands/markers.py, MIT, at
#   345257e. Transform: adapt (errors are RegionDeError, notes go to a `note` callback, the false discovery rate
#   is a function the caller may pass). fdr_from_log10p, the reading of the two regions, the plain volcano figure,
#   the caption, the settings files and the script are new. See PROVENANCE.tsv.
"""region_de — which genes differ between two regions of one Sample, within each factor of a model.

    python3 cartoagent_lite/region_de.py --dataset ADDRESS --model MODEL \
        --a FILE [FILE ..] [--a-box xmin,ymin,xmax,ymax ..] --b FILE [FILE ..] [--b-box ..] \
        [--screen] [--out-dir DIR] [--work DIR]

Region A and region B are each one ROI or a set of ROIs taken together: every ROI of the ROI files given
(CartoScope GeoJSON, µm; --a-title keeps only the ROIs with these titles) and every box.

The test (default). `punkst conditional-de-region-pixel` reads the molecules of both regions from the Dataset's
molecule file with the three most probable factors of each molecule's pixel, bins them into grid units (20 µm)
per factor, and fits, per gene and factor, a binomial model with robust standard errors, so the units and not the
single molecules are the observations. Table <name>.region-de.tsv, one row per factor and gene tested:
contrast K name gene beta se log10p fdr count_a count_b direction absent_in pi_a pi_b total_count n_units_a
factor_count_a n_units_b factor_count_b low_n [beta_deconv fc_deconv log10p_deconv].
beta > 0 means higher in B; direction names the higher region; fdr is Benjamini-Hochberg over all rows; count_a,
count_b: the gene's count in the factor in each region; absent_in: the region where that count is below 1 (beta
is then a bound, not an estimate); low_n: the factor has fewer than --min-units grid units in one region (do not
read such rows). <name>.region-de.abundance.tsv: per factor its count in A and B and the ratio of its shares.
<name>.region-de.volcano.{png,pdf}: beta against -log10 p, one panel per factor (--factors, else the factors with
most molecules), with <name>.region-de.volcano.caption.md beside it (no caption text in the figure).

The quick screen (--screen). The genes-by-factor counts of each region (each molecule shared among its up to
three factors by their probabilities; --hard: counted once) go to `punkst de-chisq` with two inputs: within each
factor, a chi-square test of the gene's count in A against B. It treats every molecule as independent, so its
p-values are far too small for tissue; use it to find candidates, and the test above to report them. Table
<name>.screen.tsv: layer K name rank gene fold_change log10p chi2 count gene_total frac_in_K label_a label_b
count_a count_b factor_total_a factor_total_b direction low_n (fold_change > 1: higher in A).

Every run writes a settings file (<name>.region-de.settings.txt or <name>.screen.settings.txt) with each
threshold used. Results are plain files in --out-dir; punkst's own tables go to --work.
Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

Two regions of one Sample are one observation each: the test says the regions differ, not why, and not that a
condition differs.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

TIDY_COLS = ["contrast", "K", "name", "gene", "beta", "se", "log10p", "fdr", "count_a", "count_b", "direction"]
MARKER_COLS = ["layer", "K", "name", "rank", "gene", "fold_change", "log10p", "chi2", "count", "gene_total"]
COMPARE_COLS = ["label_a", "label_b", "count_a", "count_b", "factor_total_a", "factor_total_b", "direction",
                "low_n"]
SUBCOMMAND = "conditional-de-region-pixel"
# the values of cartoagent's `de region` and `plot de`
TEST = dict(grid_size=20, min_count=10, min_gene_total=30, min_units=10, fdr=0.05)
# the values of cartoagent's `markers --compare`
SCREEN = dict(min_fc=1.5, max_pval=1e-3, min_count=10, min_gene_total=20, min_factor_total=100, top=20)
SIDE_COLORS = ("#2166ac", "#b2182b")   # higher in A (beta < 0), higher in B (beta > 0)
NS_COLOR = "#c8c8c8"
DEFAULT_PANELS = 4            # factors drawn when none is named
DEFAULT_LABEL_TOP = 5         # genes named per side of a panel
PANEL_MM = 45.0
SCREEN_NOTE = ("The screen treats every molecule as an independent observation, so its p-values are far too small "
               "for tissue: it finds candidates. Report genes from the test within factors (run without --screen).")


class RegionDeError(ValueError):
    """A stop with one sentence for the user."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


def safe_name(s):
    """A label punkst and file names accept: letters, digits, '-', '_', '.'; anything else becomes '_'."""
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in str(s)) or "x"


# ---------------------------------------------------------------- the tidy tables of the test

def fdr_from_log10p(log10p):
    """Benjamini-Hochberg q-values from -log10 p, in log space: stat_tests.bh_from_log10p (the one copy)."""
    from cartoagent_lite import stat_tests
    return stat_tests.bh_from_log10p(log10p)


def filter_max_pval(t, max_pval):
    """Rows with p <= max_pval (log10p >= -log10 max_pval); call after the FDR is computed.
    Returns (table, n_dropped)."""
    if max_pval is None or max_pval >= 1:
        return t, 0
    keep = t["log10p"].astype(float) >= -np.log10(max_pval)
    return t[keep].reset_index(drop=True), int((~keep).sum())


def _names(names, ks):
    return [names.get(int(k), str(k)) for k in ks]


def _read(path):
    from cartoagent_lite.tables import read_tsv
    return read_tsv(path)


def _nobs(prefix):
    p = Path(f"{prefix}.nobs.tsv")
    return _read(p) if p.exists() else None


def _raw(path, what):
    p = Path(path)
    if not p.exists():
        raise RegionDeError(f"punkst wrote no {p.name} ({what}): the regions may hold no molecules of the "
                            "decode, or no (gene, factor) pair reached --min-gene-total")
    return _read(p)


def _rows(data):
    """The `Data` labels (punkst aux outputs) that make up one group: a label or a list of them."""
    return [str(x) for x in ([data] if isinstance(data, str) else data)]


def tidy_pixel(prefix, label_a, label_b, names, min_units=10, contrast=None, data_a=None, data_b=None, fdr=None):
    """Tidy a conditional pixel DE output (`<prefix>.<contrast>.tsv`, nobs, sums).
    A = group 0 (Pi0), B = group 1 (Pi1); beta = punkst Beta (> 0: higher in B). data_a / data_b: the
    `Data` labels of nobs/sums summed into each group (default: label_a / label_b; a contrast-file group
    of several rows lists all of them). fdr: the function that gives q-values from log10p (default
    fdr_from_log10p)."""
    contrast = contrast or f"{label_a}_vs_{label_b}"
    raw = _raw(f"{prefix}.{contrast}.tsv", "conditional DE")
    t = pd.DataFrame({"contrast": contrast, "K": raw["Slice"].astype(int)})
    t["name"] = _names(names, t["K"])
    t["gene"] = raw["Feature"].astype(str)
    t["beta"] = raw["Beta"].astype(float)
    t["se"] = np.nan
    t["log10p"] = raw["log10p"].astype(float)
    t["fdr"] = (fdr or fdr_from_log10p)(t["log10p"])
    groups = (_rows(label_a if data_a is None else data_a), _rows(label_b if data_b is None else data_b))
    sums = _read(f"{prefix}.sums.tsv") if Path(f"{prefix}.sums.tsv").exists() else None
    for data, col in zip(groups, ("count_a", "count_b")):
        if sums is None:
            t[col] = np.nan
            continue
        s = sums[sums["Data"].astype(str).isin(data)]
        s = s.assign(K=s["Slice"].astype(int), gene=s["Feature"].astype(str), n=s["TotalCount"].astype(float))
        lut = s.groupby(["K", "gene"])["n"].sum().to_dict()
        t[col] = [lut.get((k, g), 0.0) for k, g in zip(t["K"], t["gene"])]
    t["direction"] = np.where(t["beta"] > 0, label_b, np.where(t["beta"] < 0, label_a, "none"))
    # a gene (almost) absent from one group: punkst's beta is then set by its pseudocount (--pseudo-rel), so
    # it is a bound, not an estimate, and many genes of a factor share it
    t["absent_in"] = np.where(t["count_a"] < 1, label_a, np.where(t["count_b"] < 1, label_b, ""))
    t["pi_a"] = raw["Pi0"].astype(float)
    t["pi_b"] = raw["Pi1"].astype(float)
    t["total_count"] = raw["TotalCount"].astype(float)
    _add_nobs(t, _nobs(prefix), *groups, min_units)
    if "Beta_deconv" in raw.columns:
        done = raw["log10p_deconv"].astype(float) >= 0
        t["beta_deconv"] = raw["Beta_deconv"].where(done)
        t["fc_deconv"] = raw["FC_deconv"].where(done)
        t["log10p_deconv"] = raw["log10p_deconv"].where(done)
    if "p_perm" in raw.columns:
        t["p_perm"] = raw["p_perm"].astype(float).where(raw["p_perm"].astype(float) >= 0)
    t = t.sort_values(["K", "log10p"], ascending=[True, False], kind="mergesort").reset_index(drop=True)
    return t[TIDY_COLS + [c for c in t.columns if c not in TIDY_COLS]]


def _add_nobs(t, nobs, data_a, data_b, min_units):
    """n_units_* / factor_count_* per row's factor, summed over each group's `Data` labels; low_n."""
    if nobs is None:
        for c in ("n_units_a", "n_units_b", "factor_count_a", "factor_count_b"):
            t[c] = np.nan
        t["low_n"] = True
        return t
    for data, sfx in ((_rows(data_a), "a"), (_rows(data_b), "b")):
        s = nobs[nobs["Data"].astype(str).isin(data)]
        s = s.assign(K=s["Slice"].astype(int), nu=s["nUnits"].astype(int), tc=s["TotalCount"].astype(float))
        g = s.groupby("K")[["nu", "tc"]].sum()
        nu, tc = g["nu"].to_dict(), g["tc"].to_dict()
        t[f"n_units_{sfx}"] = [int(nu.get(int(k), 0)) for k in t["K"]]
        t[f"factor_count_{sfx}"] = [float(tc.get(int(k), 0.0)) for k in t["K"]]
    t["low_n"] = t[["n_units_a", "n_units_b"]].min(axis=1) < min_units
    return t


def tidy_da(prefix, label_a, label_b, names, min_units=10, contrast=None, data_a=None, data_b=None):
    """Tidy differential abundance (`.da.tsv`): fc = B fraction / A fraction."""
    contrast = contrast or f"{label_a}_vs_{label_b}"
    raw = _raw(f"{prefix}.{contrast}.da.tsv", "differential abundance")
    t = pd.DataFrame({"contrast": contrast, "K": raw["Slice"].astype(int)})
    t["name"] = _names(names, t["K"])
    t["count_a"] = raw["Count0"].astype(float)
    t["count_b"] = raw["Count1"].astype(float)
    t["fc"] = raw["FC"].astype(float)
    t["log10p"] = raw["log10p"].astype(float)
    _add_nobs(t, _nobs(prefix), label_a if data_a is None else data_a, label_b if data_b is None else data_b,
              min_units)
    t["direction"] = np.where(t["fc"] > 1, label_b, label_a)
    return t.drop(columns=["factor_count_a", "factor_count_b"])


def _num(x, nd=4):
    """JSON-safe number: NaN -> None, +-inf -> 'inf' / '-inf' (a p-value that underflowed), else rounded."""
    x = float(x)
    if np.isnan(x):
        return None
    if np.isinf(x):
        return "inf" if x > 0 else "-inf"
    return round(x, nd)


def summarize(t, da, label_a, label_b, n_all, dropped, top=10):
    """Counts and the strongest rows of one contrast (rows with enough units only)."""
    ok = t[~t["low_n"].astype(bool)]
    sig = ok[ok["fdr"] < 0.05].sort_values("log10p", ascending=False, kind="mergesort")
    da_ok = da[~da["low_n"].astype(bool)].sort_values("log10p", ascending=False)
    return {"label_a": label_a, "label_b": label_b, "rows": len(t), "rows_tested": n_all,
            "rows_dropped_max_pval": dropped, "rows_low_n": int(t["low_n"].astype(bool).sum()),
            "rows_fdr05_not_low_n": int(len(sig)),
            "rows_fdr05_not_low_n_absent_in_one": int((sig["absent_in"] != "").sum()),
            "factors_not_low_n": sorted(int(k) for k in ok["K"].unique()),
            "top": [{"K": int(r.K), "name": str(r.name), "gene": str(r.gene), "beta": _num(r.beta),
                     "log10p": _num(r.log10p, 2), "fdr": _num(r.fdr, 6), "direction": str(r.direction),
                     "n_units_a": int(r.n_units_a), "n_units_b": int(r.n_units_b),
                     "absent_in": str(r.absent_in) or None}
                    for r in sig.head(top).itertuples(index=False)],
            "abundance": [{"K": int(r.K), "name": str(r.name), "fc": _num(r.fc), "log10p": _num(r.log10p, 2),
                           "direction": str(r.direction)} for r in da_ok.head(5).itertuples(index=False)]}


# ---------------------------------------------------------------- what a volcano figure shows

def de_sides(d):
    """(label_a, label_b) of one contrast: from `direction` (B = the side with beta > 0), else the
    contrast name `A_vs_B`."""
    c = str(d["contrast"].iloc[0])
    a, _, b = c.partition("_vs_")
    pos = d.loc[d["beta"] > 0, "direction"].astype(str)
    neg = d.loc[d["beta"] < 0, "direction"].astype(str)
    b = pos.mode().iloc[0] if len(pos) else (b or "B")
    a = neg.mode().iloc[0] if len(neg) else (a or "A")
    return a, b


def de_significant(d, fdr=0.05, keep_low_n=False):
    """Boolean Series: fdr < `fdr` and (unless keep_low_n) not low_n."""
    sig = d["fdr"].astype(float) < fdr
    if "low_n" in d.columns and not keep_low_n:
        sig &= ~d["low_n"].astype(str).str.lower().eq("true")
    return sig.fillna(False)


def de_top_genes(d, sig, n, force=()):
    """{K: [genes]}: per factor the top `n` significant genes per direction by log10p (then
    |beta|), B side first; plus `force` genes present for that K."""
    out = {}
    d = d.assign(_sig=sig.to_numpy(), _abs=d["beta"].abs())
    for k, g in d.groupby("K", sort=False):
        genes = []
        s = g[g["_sig"]]
        for side in (s[s["beta"] > 0], s[s["beta"] < 0]):
            genes += list(side.sort_values(["log10p", "_abs"], ascending=False, kind="mergesort")["gene"].head(n))
        genes += [x for x in force if x in set(g["gene"]) and x not in genes]
        out[int(k)] = genes
    return out


def factor_order(d, sig, max_factors):
    """(factors to draw, factors left out): the factors with significant rows, most rows first, at most
    max_factors of them. Both lists are empty when no row is significant."""
    n = d[sig].groupby("K").size().sort_values(ascending=False, kind="mergesort")
    ks = [int(k) for k in n.index]
    return ks[:max_factors], ks[max_factors:]


def factors_by_molecules(d, n=DEFAULT_PANELS, keep_low_n=False):
    """The n factors with most molecules in the two regions together (factor_count_a + factor_count_b), largest
    first; factors flagged low_n are left out unless keep_low_n or nothing else is there."""
    f = d.drop_duplicates("K")
    low = f["low_n"].astype(str).str.lower().eq("true") if "low_n" in f.columns else pd.Series(False, index=f.index)
    if not keep_low_n and (~low).any():
        f = f[~low]
    tot = f["factor_count_a"].astype(float).fillna(0) + f["factor_count_b"].astype(float).fillna(0)
    order = tot.sort_values(ascending=False, kind="mergesort").index
    return [int(k) for k in f.loc[order, "K"].head(n)]


def volcano_ymax(d, sel, sig, ymax=None):
    """The top of the -log10 p axis for the rows `sel`: `ymax` when given; else the 99th percentile of the
    significant rows x 1.1, unless the true maximum is close to it (within 1.5 x); at least 1."""
    if ymax:
        return ymax
    lp_sig = d.loc[sel & sig, "log10p"]
    lp_fin = d.loc[sel, "log10p"][np.isfinite(d.loc[sel, "log10p"])]
    ref = lp_sig[np.isfinite(lp_sig)]
    ref = ref if len(ref) else lp_fin
    p99 = float(np.percentile(ref, 99)) * 1.1 if len(ref) else 1.0
    mx = float(lp_fin.max()) if len(lp_fin) else p99
    return max(mx if mx <= 1.5 * p99 else p99, 1.0)


def label_positions(x, yc, genes, sg, lab, xm, step, ty_max):
    """Where the gene names of one panel go: [(gene, x, y, text x, text y, ha, significant)] for the genes in
    `lab`, the right side (beta > 0) first, each side from the top down, each name pushed down by `step` so that
    names do not overlap and none is above ty_max. A name points outward, except for a point in the outer half of
    the axis (|x| > xm / 2), whose name points inward so that it stays inside the frame."""
    out = []
    for side in (x > 0, x <= 0):
        pts = sorted(((yi, xi, gene, ok) for xi, yi, gene, ok, sd in zip(x, yc, genes, sg, side)
                      if sd and gene in lab), reverse=True)
        prev = None
        for yi, xi, gene, ok in pts:
            ty = min(yi + step * 0.3, ty_max) if prev is None else min(yi + step * 0.3, ty_max, prev - step)
            prev = ty
            outw = (1 if xi > 0 else -1) * (-1 if abs(xi) > 0.5 * xm else 1)
            out.append((gene, xi, yi, xi + xm * 0.06 * outw, ty, "left" if outw > 0 else "right", ok))
    return out


# ---------------------------------------------------------------- the tidy table of the quick screen

def gene_counts(df, lid, n, hard=False):
    """Genes by factors of a molecule table for one model: gene, '0' .. 'n-1'. Weighted (default): a molecule adds
    count x P to each of its up to three factors (cartoagent's pseudobulk); hard: its count to its top factor."""
    from cartoagent_lite import composition as C
    from cartoagent_lite import region_counts as rc
    if hard:
        return rc.counts(df, f"{lid}_K1", n)
    return C.gene_mass(df, C.slots(df, lid), n)


def write_counts(t, path):
    """A genes-by-factors table as `punkst de-chisq` reads it: gene, 0 .. n-1, four decimals."""
    from cartoagent_lite.tables import write_tsv
    return write_tsv(t, path, float_format="%.4f")


def read_counts(path):
    """A table written by write_counts as a frame indexed by gene with integer columns 0 .. n-1."""
    df = _read(path)
    df = df.set_index(df.columns[0])
    df.index = df.index.astype(str)
    df.index.name = "gene"
    df.columns = [int(c) for c in df.columns]
    return df.astype(float)


def rank(df, keys, rank_by, top, note=_quiet):
    """Rank rows within `keys` by log10p (then chi2), or by effect size |log2 fold_change| (then log10p): for
    compare tables the B side has fold_change < 1, so the strongest B genes are the smallest fold changes."""
    df = df.copy()
    if rank_by == "log10p":
        sort = ["log10p", "chi2"]
    else:
        with np.errstate(divide="ignore"):
            df["_effect"] = np.abs(np.log2(df["fold_change"].astype(float).clip(lower=0.0)))
        sort = ["_effect", "log10p"]
    df = df.sort_values(keys + sort, ascending=[True] * len(keys) + [False, False], kind="mergesort")
    df = df.drop(columns=["_effect"], errors="ignore")
    df["rank"] = df.groupby(keys, sort=False).cumcount() + 1
    n0 = len(df)
    if top and top > 0:
        df = df[df["rank"] <= top]
        if len(df) < n0:
            note("kept the top %d genes per label: %d of %d rows", top, len(df), n0)
    return df.reset_index(drop=True)


def read_dechisq(raw):
    """punkst de-chisq output; an empty file (no row passed the cutoffs) gives an empty table."""
    p = Path(raw)
    if not p.exists():
        raise RegionDeError(f"punkst de-chisq wrote no {p}")
    if p.stat().st_size == 0:
        return pd.DataFrame(columns=["gene", "factor", "Chi2", "pval", "FoldChange", "gene_total", "log10pval",
                                     "Count1", "Count2"])
    return _read(p)


def base_tidy(raw, layer_id, names):
    df = read_dechisq(raw)
    t = pd.DataFrame({"layer": layer_id, "K": df["factor"].astype(int)})
    t["name"] = [names.get(int(k), str(k)) for k in t["K"]]
    t["rank"] = 0
    t["gene"] = df["gene"].astype(str)
    t["fold_change"] = df["FoldChange"].astype(float)
    t["log10p"] = df["log10pval"].astype(float)
    t["chi2"] = df["Chi2"].astype(float)
    t["gene_total"] = df["gene_total"].astype(float)
    return t, df


def tidy_compare(raw, pb_a, pb_b, label_a, label_b, layer_id, names, rank_by="log10p", top=20,
                 factors=None, min_factor_total=100, note=_quiet):
    """Tidy pairwise de-chisq output. fold_change > 1: higher in A (the first input). pb_a, pb_b: the two count
    tables (index gene, integer columns), for the factors' totals."""
    t, df = base_tidy(raw, layer_id, names)
    if factors is not None:
        keep = t["K"].isin(factors)
        t, df = t[keep], df[keep]
    t["count"] = df["Count1"].astype(float).to_numpy()
    t["frac_in_K"] = np.nan
    t["label_a"], t["label_b"] = label_a, label_b
    t["count_a"] = df["Count1"].astype(float).to_numpy()
    t["count_b"] = df["Count2"].astype(float).to_numpy()
    ta, tb = pb_a.sum(axis=0), pb_b.sum(axis=0)
    t["factor_total_a"] = [float(ta.get(k, 0.0)) for k in t["K"]]
    t["factor_total_b"] = [float(tb.get(k, 0.0)) for k in t["K"]]
    t["direction"] = np.where(t["fold_change"] > 1, label_a, label_b)
    # de-chisq's FC is meaningless when the label is absent on one side (T = 0): say so instead
    t.loc[t["factor_total_a"] <= 0, "direction"] = f"absent:{label_a}"
    t.loc[t["factor_total_b"] <= 0, "direction"] = f"absent:{label_b}"
    t["low_n"] = (t[["factor_total_a", "factor_total_b"]].min(axis=1) < min_factor_total)
    t = rank(t, ["K", "direction"], rank_by, top, note=note)
    return t[MARKER_COLS + ["frac_in_K"] + COMPARE_COLS]


# ---------------------------------------------------------------- the two regions

def panel_genes(catalog):
    """The genes of the Dataset's panel, sorted: the list punkst tests (without it punkst would scan the whole
    molecule file for the names)."""
    if not (catalog.assets.get("sge") or {}).get("counts"):
        raise RegionDeError("This Catalog names no gene count table (assets.sge.counts), so the genes to test are "
                            "not known.")
    return sorted(catalog._gene_bins())


def region_set(roi_files=(), boxes=(), titles=(), side="A"):
    """[(title, feature)] of one side: every ROI of the ROI files (only those titled as `titles` when given), then
    every box ('xmin,ymin,xmax,ymax' or 'NAME=xmin,..')."""
    from cartoagent_lite import composition as C
    from cartoagent_lite import region_counts as rc
    feats = []
    for f in roi_files:
        feats += rc.read_roi_features(f)
    if titles:
        have = [t for t, _ in feats]
        miss = [t for t in titles if t not in have]
        if miss:
            raise RegionDeError(f"No ROI of region {side} is titled {miss[0]}; the files hold "
                                f"{', '.join(have) or 'no ROI'}.")
        feats = [(t, f) for t, f in feats if t in titles]
    for i, b in enumerate(boxes):
        name, box = C.parse_box(b)
        feats.append(C.box_feature(name if name != "box" else f"box {i + 1}", box))
    if not feats:
        raise RegionDeError(f"Give region {side}: ROI files (--{side.lower()} FILE) or a box "
                            f"(--{side.lower()}-box xmin,ymin,xmax,ymax).")
    return feats


def set_name(feats, given, side):
    """The label of a side: the name given, else the title of its one ROI, else 'A' or 'B' (also for one box given
    without a name, so that two such boxes do not share a name)."""
    one = feats[0][0] if len(feats) == 1 else ""
    return safe_name(given or (one if one and one != "box 1" else side))


def region_file(feats, path):
    """One GeoJSON Feature with every outline of a side (exterior rings, nudged so punkst accepts them), as
    punkst's --region-neg and --region-pos read it."""
    coords = []
    for _, f in feats:
        geom = f["geometry"]
        coords.extend(geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]])
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"title": Path(path).stem},
         "geometry": {"type": "MultiPolygon", "coordinates": coords}}]}) + "\n")
    return str(path)


def run_test(binary, catalog, model, feats_a, feats_b, label_a, label_b, prefix, grid_size=TEST["grid_size"],
             min_count=TEST["min_count"], min_gene_total=TEST["min_gene_total"], min_prob=None, threads=1, log=None,
             work=None):
    """Run `punkst conditional-de-region-pixel` for two sides; punkst's tables are <prefix>.<A>_vs_<B>.tsv,
    .da.tsv, <prefix>.nobs.tsv and .sums.tsv. Returns {source, features, n_genes, regions: {label: file}}."""
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    from cartoagent_lite import region_counts as RC, roi_cache
    dec = C.decode_id(catalog, model)
    lay = C.layer_of(catalog, model)
    if not lay.n_labels:
        raise RegionDeError(f"The Catalog does not say how many factors model {model} has, so it cannot be tested.")
    genes = panel_genes(catalog)
    feats = Path(f"{prefix}.features.txt")
    feats.parent.mkdir(parents=True, exist_ok=True)
    feats.write_text("\n".join(genes) + "\n")
    files = {label_a: region_file(feats_a, f"{prefix}.{label_a}.geojson"),
             label_b: region_file(feats_b, f"{prefix}.{label_b}.geojson")}
    src = R.molecules_source(catalog)
    fields = roi_cache.catalog_fields(catalog.factor(model))
    hit = None
    if work is not None and (Path(work) / "weighted-rois").is_dir() and "--factor-model" in pr.options(
            binary, "conditional-de-region-pixel"):
        from tempfile import TemporaryDirectory

        with TemporaryDirectory(prefix="de-cache-roi.", dir=work) as scratch:
            geo = RC._region_file([*feats_a, *feats_b], Path(scratch) / "union.geojson")
            hit = roi_cache.cached_roi(binary, src, geo, [(dec, lay.n_labels)], work, fields=fields)
    anno = (["--anno", hit, "--binary", "--factor-model", dec, "--K", lay.n_labels, "--features", feats]
            if hit else pr.pixel_source_args(src, dec, lay.n_labels, feats, fields=fields))
    for stale in (f"{prefix}.{label_a}_vs_{label_b}.tsv", f"{prefix}.{label_a}_vs_{label_b}.da.tsv",
                  f"{prefix}.nobs.tsv", f"{prefix}.sums.tsv"):
        Path(stale).unlink(missing_ok=True)
    pr.run(binary, pr.conditional_de_region_args(
        anno, files[label_a], files[label_b], label_a, label_b,
        prefix, grid_size=grid_size, min_count=min_count, min_gene_total=min_gene_total, threads=threads,
        min_prob=min_prob), log=log)
    return {"source": str(hit or src), "features": str(feats), "n_genes": len(genes), "regions": files, "layer": lay}


# ---------------------------------------------------------------- the figure

def draw_volcano(t, prefix, factors, fdr=TEST["fdr"], keep_low_n=False, label_top=DEFAULT_LABEL_TOP, genes=(),
                 label_mode="K:name", font_size=None, panel_mm=PANEL_MM, ncol=None, dpi=300,
                 formats=("png", "pdf")):
    """The volcano figure of one contrast: one panel per factor, beta (x) against -log10 p (y), a point per gene.
    Coloured: fdr below `fdr` and, unless keep_low_n, not low_n (blue: higher in A, red: higher in B); the rest
    grey. The strongest `label_top` genes of each side are named. Points above the top of the axis are drawn as
    triangles on it. No title and no caption text in the figure. Writes <prefix>.png and .pdf; returns
    (paths, info)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    from cartoagent_lite import figstyle as fs
    font_size = font_size or fs.FONT_SIZE
    fs.style(font_size)
    d = t.copy()
    d["K"] = d["K"].astype(int)
    d["beta"], d["log10p"] = d["beta"].astype(float), d["log10p"].astype(float)
    missing = [k for k in factors if k not in set(d["K"])]
    if missing:
        raise RegionDeError(f"Factor {missing[0]} has no row in the table; the factors tested are "
                            f"{', '.join(str(k) for k in sorted(set(d['K'])))}.")
    sig = de_significant(d, fdr, keep_low_n)
    la, lb = de_sides(d)
    names = dict(zip(d["K"], d["name"].astype(str)))
    sel = d["K"].isin(factors)
    ymax = volcano_ymax(d, sel, sig)
    top = de_top_genes(d[sel], sig[sel], label_top, genes)
    n = len(factors)
    ncol = ncol or min(4, n)
    nrow = -(-n // ncol)
    w, h = panel_mm, panel_mm * 0.85
    gx, gy, left, bottom, head = 9.0, 13.0, 10.0, 8.0, 10.0
    W, H = left + ncol * w + (ncol - 1) * gx + 2, bottom + nrow * h + (nrow - 1) * gy + head
    fig = plt.figure(figsize=fs.mm(W, H))
    small = max(font_size - 1.0, 4.5)
    counts, n_capped = {}, 0
    for i, k in enumerate(factors):
        r, c = divmod(i, ncol)
        ax = fig.add_axes([(left + c * (w + gx)) / W, (bottom + (nrow - 1 - r) * (h + gy)) / H, w / W, h / H])
        m = (d["K"] == k).to_numpy()
        g, sg = d[m], sig[m].to_numpy()
        x, y = g["beta"].to_numpy(), g["log10p"].to_numpy()
        capped = (~np.isfinite(y) | (y > ymax)) & ~np.isnan(y)
        n_capped += int(capped.sum())
        yc = np.where(capped, ymax, y)
        col = np.where(~sg, NS_COLOR, np.where(x > 0, SIDE_COLORS[1], SIDE_COLORS[0]))
        order = np.argsort(sg, kind="mergesort")          # coloured points on top
        for mk, pick in (("o", ~capped[order]), ("^", capped[order])):
            o = order[pick]
            ax.scatter(x[o], yc[o], s=np.where(sg[o], 5, 2.5), c=col[o], marker=mk, linewidths=0,
                       rasterized=len(o) > 2000)
        ax.axvline(0, color=fs.MUTED, lw=0.4, ls=(0, (2, 2)), zorder=0)
        xm = float(np.nanmax(np.abs(x))) if len(x) and np.isfinite(x).any() else 1.0
        xm = xm or 1.0
        ax.set_xlim(-xm * 1.15, xm * 1.15)
        ax.set_ylim(0, ymax * 1.08)
        step = ymax * 1.08 / h * 2.4
        for gene, xi, yi, tx, ty, ha, ok in label_positions(x, yc, g["gene"].astype(str), sg,
                                                            set(top.get(int(k), [])), xm, step,
                                                            ymax * 1.08 - step * 0.5):
            ax.annotate(gene, (xi, yi), xytext=(tx, ty), textcoords="data", ha=ha, va="center", fontsize=small,
                        color=fs.INK if ok else fs.MUTED,
                        arrowprops=dict(arrowstyle="-", lw=0.3, color=fs.MUTED, shrinkA=0, shrinkB=1.5))
        ax.set_title(fs.label_text(k, names.get(k), label_mode), loc="left", fontsize=font_size)
        ax.set_xlabel("beta")
        if c == 0:
            ax.set_ylabel("-log10 p")
        counts[int(k)] = (int((sg & (x < 0)).sum()), int((sg & (x > 0)).sum()), int(m.sum()))
    handles = [Line2D([], [], marker="o", ls="", ms=3, color=c, label=s) for s, c in (
        (f"higher in {la}", SIDE_COLORS[0]), (f"higher in {lb}", SIDE_COLORS[1]), ("not significant", NS_COLOR))]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(left / W, 1.0), ncol=3)
    paths = fs.save_figure(fig, str(prefix), dpi=dpi, formats=formats)
    return paths, {"factors": [int(k) for k in factors], "label_a": la, "label_b": lb, "counts": counts,
                   "ymax": float(ymax), "n_capped": n_capped, "labeled": top,
                   "names": {int(k): names.get(k) for k in factors}, "width_mm": round(W, 1),
                   "height_mm": round(H, 1)}


def caption(info, fdr, keep_low_n, min_units, label_top, chosen, dataset=None, model=None, names_note=None):
    """The caption of the volcano figure, plain text."""
    la, lb = info["label_a"], info["label_b"]
    per = "; ".join(f"factor {k}: {a} higher in {la}, {b} higher in {lb}, of {n} genes tested"
                    for k, (a, b, n) in info["counts"].items())
    text = (f"Genes that differ between {la} and {lb}"
            + (f" of {dataset}" if dataset else "") + " within "
            + (f"factors of {model}" if model else "factors") + f": one panel per factor ({chosen}). Each point is "
            "a gene; x is beta, punkst's estimate, on a log scale, of the change of the gene's share of the factor's "
            f"molecules between the regions (beta > 0: higher in {lb}); y is -log10 p. Coloured points have a false "
            f"discovery rate below {fdr:g} (Benjamini-Hochberg over all factors and genes tested)"
            + ("" if keep_low_n else f" in a factor with at least {min_units} grid units in each region")
            + f"; blue: higher in {la}, red: higher in {lb}; grey: the others. Named: up to {label_top} genes per "
            f"side, by p. {per}.")
    if info["n_capped"]:
        text += (f" {info['n_capped']} point{'s' if info['n_capped'] != 1 else ''} above -log10 p "
                 f"{info['ymax']:.1f} are drawn as triangles at the top.")
    text += (" A gene absent from one region has a beta set by a pseudocount: read it as a bound. The two regions "
             "are one Sample: the test says that they differ, not why.")
    if names_note:
        text += " " + names_note
    return text


def test_settings(dataset, model, lay, label_a, label_b, feats_a, feats_b, run, opts, summ, prefix, figure=None,
                  punkst=None):
    """The settings file of the test: the values used, one per line."""
    lines = [f"dataset: {dataset}",
             f"model: {model} ({lay.n_labels} factors)",
             f"region A ({label_a}): {len(feats_a)} outline(s): {', '.join(t for t, _ in feats_a)}; "
             f"file {run['regions'][label_a]}",
             f"region B ({label_b}): {len(feats_b)} outline(s): {', '.join(t for t, _ in feats_b)}; "
             f"file {run['regions'][label_b]}",
             f"contrast: {label_a}_vs_{label_b}; beta > 0 means higher in {label_b}",
             f"test: punkst {SUBCOMMAND} ({punkst})" if punkst else f"test: punkst {SUBCOMMAND}",
             f"molecules read from: {run['source']}",
             f"genes tested: the {run['n_genes']} genes of the panel ({run['features']})",
             f"grid unit: {opts['grid_size']:g} µm (--grid-size; cartoagent's value 20)",
             f"minimum count of a factor in a grid unit: {opts['min_count']:g} (--min-count; cartoagent's value 10)",
             f"minimum count of a gene in a factor, both regions together: {opts['min_gene_total']:g} "
             "(--min-gene-total; cartoagent's value 30)",
             "minimum probability for a molecule to count in a factor: "
             + (f"{opts['min_prob']:g} (--min-prob)" if opts.get("min_prob") is not None else
                "punkst's own value, 0.01 (--min-prob not given)"),
             "false discovery rate: Benjamini-Hochberg over every row punkst wrote for the contrast",
             "p value cut of the table: " + (f"rows with p above {opts['max_pval']:g} dropped after the false "
                                              "discovery rate was computed (--max-pval)"
                                              if opts.get("max_pval") is not None else "none (--max-pval not given)"),
             f"low_n: a factor with fewer than {opts['min_units']} grid units in one region (--min-units; "
             "cartoagent's value 10)",
             "fold change cut: none; beta is punkst's estimate, on a log scale",
             f"rows: {summ['rows']} ({summ['rows_tested']} tested, {summ['rows_low_n']} low_n); "
             f"{summ['rows_fdr05_not_low_n']} with fdr < 0.05 and not low_n, "
             f"{summ['rows_fdr05_not_low_n_absent_in_one']} of them absent from one region",
             f"punkst's tables: {prefix}.{label_a}_vs_{label_b}.tsv, .da.tsv, {prefix}.nobs.tsv, {prefix}.sums.tsv"]
    if figure:
        lines += [f"figure: factors {', '.join(str(k) for k in figure['factors'])} ({figure['chosen']})",
                  f"figure: coloured below a false discovery rate of {figure['fdr']:g} (--fdr; cartoagent's value "
                  "0.05)" + ("" if figure["keep_low_n"] else ", low_n rows never coloured (--keep-low-n colours them)"),
                  f"figure: up to {figure['label_top']} genes named per side (--label-top)",
                  f"figure: top of the -log10 p axis {figure['ymax']:.2f}; {figure['n_capped']} point(s) above it "
                  "drawn as triangles"]
    lines += ["", "The two regions are one Sample, one observation each: the test says that the regions differ, "
                  "not that a condition does."]
    return "\n".join(lines) + "\n"


def screen_settings(dataset, model, lay, label_a, label_b, feats_a, feats_b, table, opts, t, raw, punkst=None):
    """The settings file of the quick screen."""
    ex = table.attrs.get("exports", {})
    lab = table.attrs.get("labelled", {})
    lines = [f"dataset: {dataset}", f"model: {model} ({lay.n_labels} factors)"]
    for side, name, feats in (("A", label_a, feats_a), ("B", label_b, feats_b)):
        share = (lab.get(name) or {}).get(model)
        lines.append(f"region {side} ({name}): {len(feats)} outline(s): {', '.join(x for x, _ in feats)}; molecule "
                     f"table {ex.get(name)}; labelled share " + (f"{share:.4f}" if share is not None else "not read"))
    lines += [f"comparison: {label_a} against {label_b}; fold_change > 1 means higher in {label_a}",
              f"test: punkst de-chisq with two count tables ({punkst})" if punkst else "test: punkst de-chisq",
              "counts: " + ("hard (each molecule counted once, for its most probable factor; --hard)" if opts["hard"]
                            else "weighted (count x P over the up to three most probable factors; the default, as "
                                 "in cartoagent's markers --compare)"),
              f"fold change: at least {opts['min_fc']:g} either way (--min-fc; cartoagent's value 1.5)",
              f"p value: at most {opts['max_pval']:g} (--max-pval; cartoagent's value 0.001)",
              f"minimum count of a gene in a factor: {opts['min_count']:g} (--min-count; cartoagent's value 10)",
              f"minimum count of a gene over all factors: {opts['min_gene_total']:g} (--min-gene-total; "
              "cartoagent's value 20 for two regions)",
              f"low_n: a factor with a total below {opts['min_factor_total']:g} in one region (--min-factor-total; "
              "cartoagent's value 100)",
              f"rows kept: the top {opts['top']} per factor and direction by {opts['rank_by']} (--top, --rank-by)"
              if opts["top"] else f"rows kept: all, ranked by {opts['rank_by']}",
              f"rows: {len(t)}; factors with a row: {t['K'].nunique()}",
              f"punkst's table: {raw}",
              "", SCREEN_NOTE]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="region_de.py",
        description="Which genes differ between two regions of one Sample, within each factor of a model. The "
                    "test is punkst's (grid units as observations); --screen runs the quick chi-square screen "
                    "instead. Writes the table, a volcano figure with its caption file, and a settings file with "
                    "every threshold used.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--model", required=True, metavar="MODEL", help="the factor model to test within")
    for side in ("a", "b"):
        up = side.upper()
        p.add_argument(f"--{side}", nargs="+", default=[], metavar="FILE",
                       help=f"region {up}: ROI files (CartoScope GeoJSON, µm); all their ROIs together")
        p.add_argument(f"--{side}-title", nargs="+", default=[], metavar="TITLE",
                       help=f"region {up}: only the ROIs with these titles")
        p.add_argument(f"--{side}-box", action="append", default=[], metavar="xmin,ymin,xmax,ymax",
                       help=f"region {up}: a box in µm (repeatable)")
        p.add_argument(f"--{side}-name", metavar="NAME",
                       help=f"the name of region {up} in the tables (default: the title of its one ROI, else {up})")
    p.add_argument("--screen", action="store_true",
                   help="the quick screen instead of the test: punkst de-chisq on the two regions' gene counts "
                        "per factor (candidates only: its p-values are too small for tissue)")
    g = p.add_argument_group("the test within factors")
    g.add_argument("--grid-size", type=float, default=TEST["grid_size"], help="grid unit in µm (default 20)")
    g.add_argument("--min-units", type=int, default=TEST["min_units"],
                   help="flag low_n when a factor has fewer grid units than this in one region (default 10)")
    g.add_argument("--min-prob", type=float, help="least probability for a molecule to count in a factor "
                                                  "(default: punkst's, 0.01)")
    g.add_argument("--threads", type=int, default=4, help="threads punkst uses (default 4)")
    g = p.add_argument_group("both")
    g.add_argument("--min-count", type=float, default=10,
                   help="test: least count of a factor in a grid unit; screen: least count of a gene in a factor "
                        "(default 10)")
    g.add_argument("--min-gene-total", type=float,
                   help="test: least count of a gene in a factor over both regions (default 30); screen: least "
                        "count of a gene over all factors (default 20)")
    g.add_argument("--max-pval", type=float,
                   help="test: drop rows with p above this, after the false discovery rate (default: keep all); "
                        "screen: punkst's p value cut (default 0.001)")
    g.add_argument("--factors", metavar="K,K", help="test: the factors drawn (default: the "
                                                    f"{DEFAULT_PANELS} with most molecules); screen: only these "
                                                    "factors in the table")
    g = p.add_argument_group("the figure of the test")
    g.add_argument("--max-factors", type=int, default=DEFAULT_PANELS,
                   help=f"panels drawn when --factors is not given (default {DEFAULT_PANELS})")
    g.add_argument("--fdr", type=float, default=TEST["fdr"], help="false discovery rate below which a gene is "
                                                                   "coloured (default 0.05)")
    g.add_argument("--keep-low-n", action="store_true", help="also colour genes of factors flagged low_n")
    g.add_argument("--label-top", type=int, default=DEFAULT_LABEL_TOP,
                   help=f"genes named per side of a panel (default {DEFAULT_LABEL_TOP})")
    g.add_argument("--genes", metavar="GENE,GENE", help="genes to name in every panel that has them")
    g.add_argument("--label-mode", choices=("K", "name", "K:name"), default="K:name",
                   help="panel titles (default K:name)")
    g.add_argument("--no-plot", action="store_true", help="no figure")
    g.add_argument("--font-size", type=float, default=6.5, help="font size in pt (default 6.5)")
    g.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    g = p.add_argument_group("the quick screen")
    g.add_argument("--min-fc", type=float, default=SCREEN["min_fc"], help="fold change cut, either way (default 1.5)")
    g.add_argument("--min-factor-total", type=float, default=SCREEN["min_factor_total"],
                   help="flag low_n when a factor's total in one region is below this (default 100)")
    g.add_argument("--rank-by", choices=("log10p", "fc"), default="log10p", help="rank genes by p (default) or by "
                                                                                 "fold change")
    g.add_argument("--top", type=int, default=SCREEN["top"], help="rows kept per factor and direction (default 20; "
                                                                  "0 = all)")
    g.add_argument("--hard", action="store_true", help="count each molecule once, for its most probable factor")
    g.add_argument("--allow-partial-labels", action="store_true",
                   help="go on when most molecules of a region came back without a label (say so in the report)")
    p.add_argument("--out-dir", default="results/region-de", metavar="DIR",
                   help="the results folder (default results/region-de)")
    p.add_argument("--work", default="work", metavar="DIR", help="the working folder (default work)")
    p.add_argument("--name", help="first part of the file names (default: MODEL.A_vs_B)")
    p.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                                                    "download, PATH, else the release build is downloaded)")
    return p


def _factors(text):
    if not text:
        return None
    try:
        return [int(x) for x in text.split(",") if x.strip()]
    except ValueError:
        raise RegionDeError(f"--factors must be factor numbers separated by commas, got '{text}'.") from None


def _fmt(x, spec):
    return x if isinstance(x, str) else ("NA" if x is None else format(x, spec))


def _say(m):
    print(m, flush=True)


def _run_test(args, catalog, dataset, lay, feats_a, feats_b, la, lb, name, names_note):
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite.tables import write_tsv
    binary = pr.require(pr.ensure(args.work, args.punkst, note=_say), [SUBCOMMAND])
    prefix = Path(args.work) / "region-de" / C._safe(catalog.address.catalog_id) / C._safe(name)
    mgt = TEST["min_gene_total"] if args.min_gene_total is None else args.min_gene_total
    _say(f"testing {la} against {lb} within the factors of {args.model} with punkst (reads the molecules of both "
         "regions; a minute or more)")
    run = run_test(binary, catalog, args.model, feats_a, feats_b, la, lb, prefix, grid_size=args.grid_size,
                   min_count=args.min_count, min_gene_total=mgt, min_prob=args.min_prob, threads=args.threads,
                   log=f"{prefix}.punkst.log", work=args.work)
    t = tidy_pixel(prefix, la, lb, lay.names, args.min_units)
    n_all = len(t)
    if not n_all:
        raise RegionDeError(f"punkst tested no gene: {la} or {lb} holds too few molecules with a factor of "
                            f"{args.model} for the test; check the coordinates (µm) or give larger regions.")
    t, dropped = filter_max_pval(t, args.max_pval)
    da = tidy_da(prefix, la, lb, lay.names, args.min_units)
    summ = summarize(t, da, la, lb, n_all, dropped)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{name}.region-de"
    paths = [str(write_tsv(t, f"{stem}.tsv")), str(write_tsv(da, f"{stem}.abundance.tsv"))]
    figure = None
    if not args.no_plot and len(t):
        factors = _factors(args.factors)
        chosen = "the factors asked for"
        if not factors:
            factors = factors_by_molecules(t, args.max_factors, args.keep_low_n)
            chosen = f"the {len(factors)} with most molecules in the two regions"
        force = [x.strip() for x in (args.genes or "").split(",") if x.strip()]
        figs, info = draw_volcano(t, f"{stem}.volcano", factors, fdr=args.fdr, keep_low_n=args.keep_low_n,
                                  label_top=args.label_top, genes=force, label_mode=args.label_mode,
                                  font_size=args.font_size, dpi=args.dpi)
        cap = Path(f"{stem}.volcano.caption.md")
        cap.write_text(caption(info, args.fdr, args.keep_low_n, args.min_units, args.label_top, chosen, dataset,
                               args.model, names_note) + "\n", encoding="utf-8")
        paths += figs + [str(cap)]
        figure = dict(info, chosen=chosen, fdr=args.fdr, keep_low_n=args.keep_low_n, label_top=args.label_top)
    st = Path(f"{stem}.settings.txt")
    st.write_text(test_settings(dataset, args.model, lay, la, lb, feats_a, feats_b, run,
                                dict(grid_size=args.grid_size, min_count=args.min_count, min_gene_total=mgt,
                                     min_prob=args.min_prob, max_pval=args.max_pval, min_units=args.min_units),
                                summ, prefix, figure, binary), encoding="utf-8")
    paths.append(str(st))
    print(f"region-de  {args.model}  {la} against {lb}: {summ['rows']} rows ({summ['rows_low_n']} low_n), "
          f"{summ['rows_fdr05_not_low_n']} with fdr < 0.05 and at least {args.min_units} grid units in both regions "
          f"({summ['rows_fdr05_not_low_n_absent_in_one']} of them absent from one region); beta > 0 = higher in {lb}")
    for r in summ["top"]:
        print(f"  {r['K']:>3} {r['name'][:28]:<28} {r['gene']:<10} beta {_fmt(r['beta'], '+.2f')}  log10p {_fmt(r['log10p'], '.1f')}  "
              f"higher in {r['direction']}" + (f"  [absent in {r['absent_in']}]" if r["absent_in"] else ""))
    for p_ in paths:
        print(p_)
    return 0


def _run_screen(args, catalog, dataset, lay, feats_a, feats_b, la, lb, name):
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite.tables import write_tsv
    binary = pr.require(pr.ensure(args.work, args.punkst, note=_say), ["export-pmtiles", "de-chisq"])
    table = C.molecule_table(binary, catalog, [args.model], [(la, feats_a), (lb, feats_b)], args.work,
                             allow=args.allow_partial_labels, note=_note, say=_say)
    if table.attrs["empty"]:
        raise RegionDeError(f"Region {table.attrs['empty'][0]} holds no molecule of this Dataset; check its "
                            "coordinates (µm).")
    n = C.n_labels(lay, [k for k, _ in C.slots(table, args.model, args.hard)], note=_note)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pbs = [gene_counts(table[table["roi"].astype(str) == lab], args.model, n, args.hard).set_index("gene")
           for lab in (la, lb)]
    pbs[0], pbs[1] = pbs[0].align(pbs[1], join="outer", fill_value=0.0)
    files = []
    for pb, lab in zip(pbs, (la, lb)):
        files.append(str(write_counts(pb.reset_index(), out / f"{name}.{lab}.counts.tsv")))
    pbs = [read_counts(f) for f in files]            # the values as the files hold them
    mgt = SCREEN["min_gene_total"] if args.min_gene_total is None else args.min_gene_total
    mp = SCREEN["max_pval"] if args.max_pval is None else args.max_pval
    raw = Path(args.work) / "region-de" / C._safe(catalog.address.catalog_id) / f"{C._safe(name)}.dechisq.tsv"
    raw.parent.mkdir(parents=True, exist_ok=True)
    raw.unlink(missing_ok=True)
    pr.run(binary, pr.de_chisq_pair_args(files[0], files[1], raw, min_fc=args.min_fc, max_pval=mp,
                                         min_count=args.min_count, min_gene_total=mgt),
           log=f"{raw}.punkst.log")
    t = tidy_compare(raw, pbs[0], pbs[1], la, lb, args.model, lay.names, args.rank_by, args.top,
                     _factors(args.factors), args.min_factor_total, note=_note)
    stem = out / f"{name}.screen"
    paths = [str(write_tsv(t, f"{stem}.tsv"))] + files
    st = Path(f"{stem}.settings.txt")
    st.write_text(screen_settings(dataset, args.model, lay, la, lb, feats_a, feats_b, table,
                                  dict(hard=args.hard, min_fc=args.min_fc, max_pval=mp, min_count=args.min_count,
                                       min_gene_total=mgt, min_factor_total=args.min_factor_total, top=args.top,
                                       rank_by=args.rank_by), t, raw, binary), encoding="utf-8")
    paths.append(str(st))
    print(f"quick screen  {args.model}  {la} against {lb}: {len(t)} rows in {t['K'].nunique()} factors; "
          f"fold_change > 1 = higher in {la}")
    for (k, direction), g in t.groupby(["K", "direction"], sort=True):
        g = g.sort_values("rank").head(6)
        print(f"  {int(k):>3} {str(g['name'].iloc[0])[:28]:<28} {str(direction)[:16]:<16}"
              + (" low_n " if bool(g["low_n"].any()) else "       ")
              + ", ".join(f"{gene} ({fc:.2g})" for gene, fc in zip(g["gene"], g["fold_change"])))
    _note(SCREEN_NOTE)
    for p_ in paths:
        print(p_)
    return 0


def _run(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite import regions as R
    if args.grid_size <= 0 or args.min_units < 0 or not 0 < args.fdr <= 1 or args.label_top < 0 \
            or args.max_factors < 1 or args.threads < 1 or args.min_fc < 1 or args.font_size <= 0:
        raise RegionDeError("--grid-size, --threads, --max-factors and --font-size must be above 0, --fdr between 0 "
                            "and 1, and --min-fc at least 1.")
    feats_a = region_set(args.a, args.a_box, args.a_title, "A")
    feats_b = region_set(args.b, args.b_box, args.b_title, "B")
    la, lb = set_name(feats_a, args.a_name, "A"), set_name(feats_b, args.b_name, "B")
    if la == lb:
        raise RegionDeError(f"Both regions are named {la}; give each its own name with --a-name and --b-name.")
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    try:
        C.decode_id(catalog, args.model)
    except C.CompositionError:
        raise RegionDeError(f"Model {args.model} has no per-pixel labels in this Dataset's molecule file, so genes "
                            "cannot be tested within its factors; give a factor model.") from None
    lay = C.layer_of(catalog, args.model)
    names_note = (f"The factor names of {args.model} come from the Dataset's alias_ai table: written by an AI, not "
                  "reviewed (draft names).") if R.names_colours(catalog, args.model)[1] == "alias_ai" else None
    name = args.name or f"{C._safe(args.model)}.{la}_vs_{lb}"
    if args.screen:
        return _run_screen(args, catalog, dataset, lay, feats_a, feats_b, la, lb, name)
    return _run_test(args, catalog, dataset, lay, feats_a, feats_b, la, lb, name, names_note)


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: region_de.py needs the Python packages {', '.join(_MISSING)}; install them with "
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
    except (RegionDeError, C.CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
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
