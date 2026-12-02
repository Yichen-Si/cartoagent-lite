#!/usr/bin/env python3
# Provenance: the Sample-level tables (shares, contrasts, abundance_shift, patterns, pairs, replicate_table, the
#   bulk profiles, similarity and the sex tables) are moved from seqscope/cartoagent cartoagent/samplestats.py, and
#   what the strip plot shows (group_order, pick_contrast, pick_factors, stat_text, the drawing) from
#   cartoagent/commands/_plot/da.py, MIT, at 5aa9141. Transform: adapt (the tests are stat_tests.py's; errors of
#   the script are SamplesError). Their own sources: carto-ops-custom scripts/ms_condition_shift.py,
#   ms_replicates.py and ms_bulk_markers.py, and miniagent compare-conditions/scripts/composition_shift.py. The
#   opening of a Multi-sample dataset, the Sample sheet file, the profile figure, the captions, the settings
#   files and the script are new. See PROVENANCE.tsv.
"""samples — compare the Samples of a Multi-sample dataset: one Sample is one observation.

    python3 cartoagent_lite/samples.py sheet     --dataset MULTI --out SHEET.tsv
    python3 cartoagent_lite/samples.py abundance --dataset MULTI --model MODEL --sheet SHEET.tsv \
        [--group-by condition] [--order control,disease] [--out-dir DIR]
    python3 cartoagent_lite/samples.py profile   --dataset MULTI --model MODEL [--out-dir DIR]

MULTI is a Multi-sample dataset: its CartoStore id, or the address of its multi-catalog.yaml. MODEL must be fitted
on all Samples together, so that factor K means the same in every Sample. Only small published tables are read
(each Sample's count table per gene and factor); no punkst is needed, and a run takes seconds.

sheet      writes a first Sample sheet: one row per Sample with its name and the disease field of the CartoStore
           index as `condition`. It is a draft: check every row, and write where each value came from (`basis`).
abundance  for each factor, its share of every Sample's molecules, compared between the groups of Samples that
           the Sample sheet gives (--group-by names the column). Per contrast A_vs_B: the number of Samples, mean
           and median share, the log2 fold of the medians (above 0 = higher in B), a two-sided rank-sum
           permutation p and a Benjamini-Hochberg q over the factors. Tables <name>.abundance.tsv (per factor and
           contrast) and <name>.abundance.shares.tsv (per Sample and factor), a figure with one dot per Sample
           (<name>.abundance.png|pdf, caption in <name>.abundance.caption.md) and <name>.abundance.settings.txt
           with every value used. Options: paired Samples (--pair-by), replicates of one donor (--replicates-by,
           --covariate), fold changes with no test (--descriptive).
profile    how much of each factor each Sample has, and how alike the Samples are, to spot an odd Sample:
           <name>.profile.shares.tsv (Sample by factor, %), <name>.profile.samples.tsv (per Sample: molecules, top
           factors, the most similar Sample), <name>.profile.similarity.tsv, .markers.tsv, .enriched.tsv, .sex.tsv,
           a bar figure (<name>.profile.png|pdf) with its caption, and <name>.profile.settings.txt.

A Sample sheet is a tab-separated file: a column `sample` (the Sample's key or its Dataset id), one column per
field (condition, donor, ...), and optionally `basis` (where the values came from). The Catalog holds no such
facts: the sheet is what the user says about the Samples.

Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

What a result can carry: with few Samples per group no test can reach a small p (the tables give the smallest p
the design allows); a difference between two groups of Samples is a difference between those Samples, and says
nothing about donors that were not sampled.
"""

from __future__ import annotations

import argparse
import importlib.util
import math
import sys
from collections import Counter
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

    from cartoagent_lite import stat_tests as stats

PSEUDO = 1e-5          # share pseudocount of the log2 fold of medians (ms_condition_shift.py PSEUDO)
LOG_PSEUDO = 1e-5      # share pseudocount of the log10 share in the replicate ICC (ms_replicates.py)
FOLD_PSEUDO_PCT = 1e-3  # pseudocount, in %, of the replicate folds (ms_replicates.py)
COV_CLIP = 1e-4        # covariate share clipped to [1e-4, 1 - 1e-4] before the logit (ms_replicates.py)
REST = "rest"

# Thresholds, with the values cartoagent uses. The first two are conventions; the others were chosen by the
# authors of the scripts they came from, on one study each, and stay options for that reason.
ABUNDANCE = dict(q_max=0.05, min_log2fc=1.0, min_share=0.02, min_fold=2.0, icc_min=0.5, icc_p=0.05,
                 section_fold=5.0, covariate_r=0.8, replicate_min_pct=0.1, n_perm=20000, icc_perm=5000, seed=0)
PROFILE = dict(top=20, min_per10k=2.0, male_y_cpm=5.0, female_y_cpm=0.5)

# Pan-tissue lineage markers of the profile (ms_bulk_markers.py DEFAULT); matched without regard to case.
DEFAULT_MARKERS = ("EPCAM CDH1 KRT7 KRT8 KRT18 KRT19 KRT5 KRT14 TP63 SOX2 NKX2-1 NAPSA SFTPC SFTPB ABCA3 AGER "
                   "HOPX MUC5AC MUC5B MUC1 CDX2 HNF4A HNF1B PAX8 WT1 GATA3 ESR1 PGR AR KLK3 NKX3-1 MLANA PMEL "
                   "SOX10 TYR ALB CHGA SYP INSM1 ASCL1 MKI67 TOP2A PTPRC CD3E MS4A1 CD68 COL1A1 PECAM1 VIM "
                   "CDKN2A NQO1 AKR1C3 XIST RPS4Y1 DDX3Y").split()
SEX_F = ("XIST", "TSIX")
SEX_Y = ("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "EIF2S3Y")

SHEET_MISSING = ("", "todo", "tbd", "?")   # a value written as one of these counts as not given
# categorical slots in fixed order; the groups are also named on the axis
GROUP_COLORS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300")
PANEL_W_PER_GROUP = 9.0   # mm
PANEL_H = 30.0            # mm
DEFAULT_PANELS = 12


class SamplesError(ValueError):
    """A stop with one sentence for the user."""


def _note(fmt, *args):
    print("note: " + (fmt % args if args else fmt), file=sys.stderr, flush=True)


def _quiet(fmt, *args):
    return None


# ================================================================ shares

def shares_from_profile(mat):
    """(share per factor, total mass) of one Sample from its gene x factor count table (columns are factor ids)."""
    col = mat.sum(axis=0).astype(float)
    col.index = [int(c) for c in col.index]
    total = float(col.sum())
    return (col / total if total > 0 else col * 0.0), total


def share_matrix(profiles, n_factors):
    """Samples x factors share DataFrame (columns 0..n-1, zero for a factor a Sample lacks) and the total mass of
    each Sample, from {Sample: gene x factor count table}."""
    rows, totals = {}, {}
    for s, mat in profiles.items():
        sh, tot = shares_from_profile(mat)
        rows[s] = sh.reindex(range(n_factors), fill_value=0.0)
        totals[s] = tot
    W = pd.DataFrame(rows).T.reindex(columns=range(n_factors), fill_value=0.0)
    return W.astype(float), pd.Series(totals, dtype=float)


def shares_from_composition(comp, layer, lut, roi=None):
    """(Samples x factors share DataFrame, coverage per Sample, {K: name}) from composition tables that carry a
    `sample` column (columns sample roi layer K name fraction coverage). `lut` maps any spelling of a Sample (key,
    Dataset id, folder) to its key. Each Sample must have exactly one ROI for the layer (or `roi` names it)."""
    need = {"sample", "roi", "layer", "K", "fraction"}
    miss = need - set(comp.columns)
    if miss:
        raise ValueError(f"not a composition table: missing columns {sorted(miss)}")
    df = comp[(comp["layer"].astype(str) == str(layer)) & (pd.to_numeric(comp["K"]) >= 0)].copy()
    if roi is not None:
        df = df[df["roi"].astype(str) == str(roi)]
    if df.empty:
        raise ValueError(f"no composition rows for layer {layer}" + (f" and ROI {roi}" if roi else ""))
    df["K"] = df["K"].astype(int)
    unknown = sorted({str(s) for s in df["sample"]} - set(lut))
    if unknown:
        raise ValueError(f"composition rows of Samples not in the Dataset: {', '.join(unknown)}")
    df["key"] = [lut[str(s)] for s in df["sample"]]
    many = df.groupby("key")["roi"].nunique()
    many = many[many > 1]
    if len(many):
        raise ValueError(f"Sample(s) {', '.join(many.index)} have several ROIs for {layer} "
                         f"({', '.join(sorted(df['roi'].astype(str).unique()))}): name one")
    if df.duplicated(["key", "K"]).any():
        raise ValueError("a Sample appears more than once for one label (concatenated the same table twice?)")
    W = df.pivot(index="key", columns="K", values="fraction").fillna(0.0).astype(float)
    cov = (df.groupby("key")["coverage"].first().astype(float) if "coverage" in df.columns
           else pd.Series(np.nan, index=W.index))
    names = dict(zip(df["K"], df["name"].astype(str))) if "name" in df.columns else {}
    return W, cov, names


def block_shares(hexes, n_factors, um, min_hex):
    """Per-block mean hexagon posterior (n_blocks x n_factors) of one Sample's hexagon table (columns x, y and
    0..n-1; a missing posterior counts as 0). Blocks are um x um squares on the hexagon centres; blocks with fewer
    than min_hex hexagons are dropped."""
    if um <= 0:
        raise ValueError("block size must be positive")
    P = hexes[[k for k in range(n_factors)]].to_numpy(dtype=float) if len(hexes) else np.zeros((0, n_factors))
    P = np.nan_to_num(P, nan=0.0)
    XY = hexes[["x", "y"]].to_numpy(dtype=float) if len(hexes) else np.zeros((0, 2))
    if not len(XY):
        return np.zeros((0, n_factors))
    b = np.floor(XY / um).astype(np.int64)
    _, inv, cnt = np.unique(b, axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    S = np.zeros((len(cnt), n_factors))
    np.add.at(S, inv, P)
    keep = cnt >= min_hex
    return S[keep] / cnt[keep, None]


# ================================================================ design

def contrasts(order):
    """[(A, B)]: every pair of groups in order (A before B), then each group against the rest (A = 'rest') when
    there are three or more groups (with two, 'rest' repeats the pair)."""
    out = [(order[i], order[j]) for i in range(len(order)) for j in range(i + 1, len(order))]
    if len(order) >= 3:
        out += [(REST, g) for g in order]
    return out


def contrast_name(a, b):
    return f"{a}_vs_{b}"


def contrast_mask(groups, a, b):
    """(mask A, mask B) over the observations for contrast (a, b)."""
    g = np.asarray(groups)
    mb = g == b
    ma = ~mb if a == REST else g == a
    return ma, mb


def min_design_p(n_a, n_b):
    """Smallest two-sided rank-sum p the design can give: 2 / C(n_a + n_b, n_a), capped at 1 (1 for 1 vs 1)."""
    if n_a < 1 or n_b < 1:
        return 1.0
    return min(1.0, 2.0 / math.comb(n_a + n_b, n_a))


def unreplicated(order, n):
    """Pairs of groups (A, B) with one Sample each: a test between Samples always gives p = 1 for them."""
    return [(a, b) for a, b in contrasts(order) if a != REST and n[a] == 1 and n[b] == 1]


def log2_fold(med_a, med_b):
    return float(np.log2((med_b + PSEUDO) / (med_a + PSEUDO)))


# ================================================================ abundance shift

def _medians(W, groups, mask):
    v = W[mask]
    return float(np.median(v)) if len(v) else float("nan")


def abundance_shift(W, groups, order, names=None, n_perm=20000, seed=0, blocks=None, descriptive=False,
                    q_max=0.05, min_log2fc=1.0, min_share=0.02, min_fold=2.0, coverage=None, test_label=None):
    """Tidy table: one row per factor x contrast, plus a per-factor pattern.

    W: Samples x factors shares (fractions); groups: one group per Sample (same order as W's rows); order: the
    groups in order. Per contrast A_vs_B (every pair of groups in order, and each group against the rest with
    three or more groups): n per group, mean and median share (%), log2fc = log2((median_B + 1e-5) /
    (median_A + 1e-5)) (above 0: higher in B), p (stat_tests.perm_ranksum), q (stat_tests.bh over the factors of
    the contrast) and min_p_design (the smallest p the design can give). blocks: optional (block shares array,
    block groups) to test over blocks instead of Samples. descriptive: fold changes and flags only (no test; p
    and q are NaN, pattern 'not tested'). Each test uses its own seeded permutations, so one factor's p does not
    depend on which other factors were tested."""
    names = names or {}
    Wv = W.to_numpy(dtype=float)
    G = np.asarray([str(g) for g in groups])
    K = W.shape[1]
    cons = contrasts(order)
    rows = []
    for k in range(K):
        for a, b in cons:
            ma, mb = contrast_mask(G, a, b)
            x = Wv[:, k]
            med_a, med_b = _medians(x, G, ma), _medians(x, G, mb)
            lfc = log2_fold(med_a, med_b)
            r = {"K": int(W.columns[k]), "name": names.get(int(W.columns[k]), str(W.columns[k])),
                 "contrast": contrast_name(a, b), "group_a": a, "group_b": b,
                 "n_a": int(ma.sum()), "n_b": int(mb.sum()),
                 "mean_pct_a": 100 * float(x[ma].mean()), "mean_pct_b": 100 * float(x[mb].mean()),
                 "median_pct_a": 100 * med_a, "median_pct_b": 100 * med_b, "log2fc": lfc}
            if coverage is not None:
                cov = np.asarray(coverage, float)
                r["coverage_a"] = float(np.nanmean(cov[ma])) if np.isfinite(cov[ma]).any() else float("nan")
                r["coverage_b"] = float(np.nanmean(cov[mb])) if np.isfinite(cov[mb]).any() else float("nan")
            if descriptive:
                r["max_pct"] = 100 * max(med_a, med_b)
                r["flagged"] = bool(max(med_a, med_b) >= min_share and abs(lfc) >= math.log2(min_fold))
                r["p"] = float("nan")
            else:
                if blocks is not None:
                    BW, BG = blocks
                    ba, bb = contrast_mask(BG, a, b)
                    xa, xb = BW[ba, k], BW[bb, k]
                    bmed_a = float(np.median(xa)) if len(xa) else float("nan")
                    bmed_b = float(np.median(xb)) if len(xb) else float("nan")
                    r.update(n_blocks_a=int(ba.sum()), n_blocks_b=int(bb.sum()), block_median_pct_a=100 * bmed_a,
                             block_median_pct_b=100 * bmed_b, block_log2fc=log2_fold(bmed_a, bmed_b))
                    ta, tb = xa, xb
                else:
                    ta, tb = x[ma], x[mb]
                r["min_p_design"] = min_design_p(len(ta), len(tb))
                if len(ta) == 0 or len(tb) == 0 or not (ta.any() or tb.any()):
                    p = 1.0                                  # nothing to rank
                else:
                    vals = np.concatenate([ta, tb])
                    labs = np.array(["A"] * len(ta) + ["B"] * len(tb))
                    p = stats.perm_ranksum(vals, labs, n_perm=n_perm, seed=seed, order=("A", "B"))
                r["p"] = p
            rows.append(r)
    tab = pd.DataFrame(rows)
    if descriptive:
        tab["q"] = float("nan")
        tab["test"] = test_label or "descriptive (no test)"
    else:
        tab["q"] = float("nan")
        for a, b in cons:
            m = tab["contrast"] == contrast_name(a, b)
            tab.loc[m, "q"] = stats.bh(tab.loc[m, "p"].to_numpy())
        tab["test"] = test_label or "samples"
    pats = patterns(tab, order, descriptive=descriptive, q_max=q_max, min_log2fc=min_log2fc,
                    blocks=blocks is not None)
    tab["pattern"] = tab["K"].map(pats)
    return tab


def patterns(tab, order, descriptive=False, q_max=0.05, min_log2fc=1.0, blocks=False):
    """{K: pattern} along the group order, from the first-vs-last contrast: 'up' / 'down' when its q < q_max and
    |log2 fold| >= min_log2fc (with blocks, the block fold must agree in sign); with three or more groups,
    '-graded' when every middle group's median lies between the ends, else '-ends'; 'middle-shift' when only a
    first-vs-middle contrast passes; 'flat' otherwise; 'not tested' in a descriptive run or with a single group."""
    out = {}
    if len(order) < 2:
        return {int(k): "not tested" for k in tab["K"].unique()} if len(tab) else out
    first, last, mid = order[0], order[-1], list(order[1:-1])
    for k, g in tab.groupby("K", sort=False):
        k = int(k)
        if descriptive:
            out[k] = "not tested"
            continue
        by = {r["contrast"]: r for r in g.to_dict("records")}
        end = by[contrast_name(first, last)]
        agree = True
        if blocks and "block_log2fc" in end:
            agree = bool(np.sign(end["block_log2fc"]) == np.sign(end["log2fc"]))
        if end["q"] < q_max and abs(end["log2fc"]) >= min_log2fc and agree:
            d = "up" if end["log2fc"] > 0 else "down"
            if not mid:
                out[k] = d
                continue
            meds = {first: end["median_pct_a"], last: end["median_pct_b"]}
            for m in mid:
                meds[m] = by[contrast_name(first, m)]["median_pct_b"]
            lo, hi = min(meds[first], meds[last]), max(meds[first], meds[last])
            out[k] = f"{d}-graded" if all(lo <= meds[m] <= hi for m in mid) else f"{d}-ends"
        elif mid and any(by[contrast_name(first, m)]["q"] < q_max
                         and abs(by[contrast_name(first, m)]["log2fc"]) >= min_log2fc for m in mid):
            out[k] = "middle-shift"
        else:
            out[k] = "flat"
    return out


def find_pairs(keys, groups, pair_values, order):
    """{pair value: (Sample A, Sample B)} for values shared by exactly two Samples of two different groups, A in
    the earlier group of `order`. Empty values and values starting with 'unknown' are ignored."""
    by = {}
    for s, g, v in zip(keys, groups, pair_values):
        v = "" if v is None else str(v).strip()
        if v and not v.lower().startswith("unknown") and g in order:
            by.setdefault(v, []).append((s, g))
    out = {}
    for v, ss in sorted(by.items()):
        if len(ss) == 2 and ss[0][1] != ss[1][1]:
            ss.sort(key=lambda t: order.index(t[1]))
            out[v] = (ss[0][0], ss[1][0])
    return out


def paired_folds(W, groups_by_sample, pairs, names=None):
    """Per pair and factor: log2((share_B + 1e-5) / (share_A + 1e-5)), A the earlier group of the pair."""
    names = names or {}
    rows = []
    for v, (sa, sb) in pairs.items():
        for k in W.columns:
            a, b = float(W.loc[sa, k]), float(W.loc[sb, k])
            rows.append({"K": int(k), "name": names.get(int(k), str(k)), "pair": v, "sample_a": sa,
                         "group_a": groups_by_sample[sa], "sample_b": sb, "group_b": groups_by_sample[sb],
                         "pct_a": 100 * a, "pct_b": 100 * b, "log2fc": log2_fold(a, b)})
    return pd.DataFrame(rows, columns=["K", "name", "pair", "sample_a", "group_a", "sample_b", "group_b", "pct_a",
                                       "pct_b", "log2fc"])


def add_pair_summary(tab, pair_tab):
    """n_pairs and pair_log2fc_median columns on the contrast table, from the pairs spanning exactly A and B."""
    tab = tab.copy()
    tab["n_pairs"] = 0
    tab["pair_log2fc_median"] = float("nan")
    if pair_tab is None or pair_tab.empty:
        return tab
    for (k, ga, gb), g in pair_tab.groupby(["K", "group_a", "group_b"]):
        m = (tab["K"] == k) & (tab["group_a"] == ga) & (tab["group_b"] == gb)
        tab.loc[m, "n_pairs"] = len(g)
        tab.loc[m, "pair_log2fc_median"] = float(np.median(g["log2fc"]))
    return tab


def shares_long(W, used, gmap, order, names, totals, coverage=None, units=None, pairs=None):
    """One row per Sample and factor: sample group group_rank K name share_pct total (+ coverage, unit, pair): the
    observations the figure draws. units, pairs: {Sample: value} or None."""
    rows = []
    for k in used:
        for f in W.columns:
            r = {"sample": k, "group": gmap[k], "group_rank": order.index(gmap[k]) if gmap[k] in order else -1,
                 "K": int(f), "name": names.get(int(f), str(f)), "share_pct": 100 * float(W.loc[k, f]),
                 "total": float(totals.get(k, np.nan))}
            if coverage is not None:
                r["coverage"] = float(coverage.get(k, np.nan))
            if units is not None:
                r["unit"] = str(units.get(k, ""))
            if pairs is not None:
                v = pairs.get(k)
                r["pair"] = "" if v is None else str(v)
            rows.append(r)
    return pd.DataFrame(rows)


def summarize(tab, rep_tab, order, n, q_max=0.05, min_log2fc=1.0):
    """A small dict of what the tables hold: Samples per group, per contrast the factors below q_max and how many
    of them are up or down by at least min_log2fc, the patterns, the replicate classes."""
    s = {"n_per_group": {g: int(n[g]) for g in order}}
    if tab is not None:
        per = {}
        for c, g in tab.groupby("contrast", sort=False):
            r = {"group_a": g["group_a"].iloc[0], "group_b": g["group_b"].iloc[0], "n_a": int(g["n_a"].iloc[0]),
                 "n_b": int(g["n_b"].iloc[0])}
            if "flagged" in g:
                r["flagged"] = int(g["flagged"].sum())
            else:
                hit = (g["q"] < q_max) & (g["log2fc"].abs() >= min_log2fc)
                r.update(n_q_below=int((g["q"] < q_max).sum()), up=int((hit & (g["log2fc"] > 0)).sum()),
                         down=int((hit & (g["log2fc"] < 0)).sum()), min_p_design=float(g["min_p_design"].max()))
            per[c] = r
        s["contrasts"] = per
        s["patterns"] = dict(Counter(tab.drop_duplicates("K")["pattern"]))
    if rep_tab is not None:
        s["replicate_patterns"] = dict(Counter(rep_tab["replicate_pattern"]))
    return s


# ================================================================ replicates

def covariate_logit(W, factors):
    """Logit of the summed share of `factors` per Sample (clipped to [1e-4, 1 - 1e-4]): the composition
    covariate of the replicate ICC."""
    c = W[[int(f) for f in factors]].sum(axis=1).to_numpy(dtype=float)
    c = np.clip(c, COV_CLIP, 1 - COV_CLIP)
    return np.log(c / (1 - c))


def replicate_table(W, units, names=None, covariate=None, min_share_pct=0.1, n_perm=5000, seed=0, icc_min=0.5,
                    p_max=0.05, section_fold=5.0, cov_r=0.8):
    """Per factor: does its share vary between units (donors), or between the Samples of one unit?

    The log10 share (pseudocount 1e-5) of every Sample, optionally the residuals on `covariate` (one value per
    Sample), gives the one-way ICC by unit and its permutation p (stat_tests.icc_oneway). The Sample with the
    largest share is compared with the median of the other Samples of its unit (log10_fold_vs_replicates) and of
    all other Samples (log10_fold_vs_all), in % with a 1e-3 pseudocount. Class: 'unit-consistent' (ICC >= icc_min
    and p < p_max), else 'section-specific' (the top Sample >= section_fold x every replicate of its unit and
    >= section_fold x the median of all others), else 'composition-driven' (|r_covariate| >= cov_r), else
    'flat / mixed'. Factors whose mean share is below min_share_pct (%) are kept with class 'too rare' and no ICC."""
    names = names or {}
    keys = list(W.index)
    u = [str(x) for x in units]
    rows = []
    for k in W.columns:
        v = 100 * W[k].to_numpy(dtype=float)                       # % of the Sample's mass
        base = {"K": int(k), "name": names.get(int(k), str(k)), "mean_pct": float(v.mean())}
        if v.mean() < min_share_pct:
            rows.append({**base, "r_covariate": float("nan"), "icc_unit": float("nan"), "p_icc": float("nan"),
                         "top_sample": "", "log10_fold_vs_replicates": float("nan"),
                         "log10_fold_vs_all": float("nan"), "replicate_pattern": "too rare",
                         **{f"pct_{s}": x for s, x in zip(keys, v)}})
            continue
        y = np.log10(v / 100 + LOG_PSEUDO)
        res = stats.icc_oneway(y, u, n_perm=n_perm, seed=seed, covariate=covariate)
        top = int(np.argmax(v))
        rep = [v[j] for j in range(len(keys)) if u[j] == u[top] and j != top]
        oth = [v[j] for j in range(len(keys)) if j != top]
        rep_fold = (math.log10((v[top] + FOLD_PSEUDO_PCT) / (float(np.median(rep)) + FOLD_PSEUDO_PCT))
                    if rep else float("nan"))
        all_fold = (math.log10((v[top] + FOLD_PSEUDO_PCT) / (float(np.median(oth)) + FOLD_PSEUDO_PCT))
                    if oth else float("nan"))
        sect = (bool(rep) and all(v[top] >= section_fold * (x + FOLD_PSEUDO_PCT) for x in rep)
                and all_fold >= math.log10(section_fold))
        if np.isfinite(res.icc) and res.icc >= icc_min and res.p < p_max:
            pat = "unit-consistent"
        elif sect:
            pat = "section-specific"
        elif np.isfinite(res.r_covariate) and abs(res.r_covariate) >= cov_r:
            pat = "composition-driven"
        else:
            pat = "flat / mixed"
        rows.append({**base, "r_covariate": res.r_covariate, "icc_unit": res.icc, "p_icc": res.p,
                     "top_sample": keys[top], "log10_fold_vs_replicates": rep_fold, "log10_fold_vs_all": all_fold,
                     "replicate_pattern": pat, **{f"pct_{s}": x for s, x in zip(keys, v)}})
    return pd.DataFrame(rows)


# ================================================================ profiles

def bulk_matrix(profiles):
    """(Samples x genes count DataFrame) from {Sample: gene totals Series}; genes are the union (0 where absent)."""
    df = pd.DataFrame({s: pd.Series(v, dtype=float) for s, v in profiles.items()}).T.fillna(0.0)
    return df.reindex(columns=sorted(df.columns))


def per10k(C):
    """Counts per 10,000 of each Sample's total."""
    tot = C.sum(axis=1).replace(0, np.nan)
    return (1e4 * C.div(tot, axis=0)).fillna(0.0)


def match_genes(panel, wanted):
    """([panel names of the wanted genes, in wanted order], [wanted genes not in the panel]); case does not count,
    so mouse symbols (Epcam, Xist) match human ones."""
    up = {}
    for g in panel:
        up.setdefault(str(g).upper(), str(g))
    hit, miss = [], []
    for w in wanted:
        g = up.get(str(w).upper())
        (hit if g is not None else miss).append(g if g is not None else w)
    return list(dict.fromkeys(hit)), miss


def markers_table(C, markers):
    """Wide table: gene, then one column per Sample of counts per 10k; the first row, gene 'total_M', holds each
    Sample's total count in millions."""
    F = per10k(C)
    rows = [{"gene": "total_M", **{s: C.loc[s].sum() / 1e6 for s in C.index}}]
    rows += [{"gene": g, **{s: F.loc[s, g] for s in C.index}} for g in markers]
    return pd.DataFrame(rows, columns=["gene"] + list(C.index))


def enriched_table(C, top=20, min_per10k=2.0):
    """Per Sample, the genes most enriched over the mean of the other Samples (fold of per-10k values, the other
    mean floored at 1e-3), among genes with at least min_per10k per 10k in that Sample.
    Tidy: sample rank gene per10k others_mean_per10k fold."""
    F = per10k(C)
    genes = np.asarray(F.columns)
    Fv = F.to_numpy()
    rows = []
    for i, s in enumerate(F.index):
        oth = np.delete(Fv, i, 0).mean(0)
        L = np.where(Fv[i] >= min_per10k, Fv[i] / np.maximum(oth, 1e-3), 0.0)
        for r, j in enumerate([j for j in np.argsort(-L, kind="mergesort")[:top] if L[j] > 0], 1):
            rows.append({"sample": s, "rank": r, "gene": genes[j], "per10k": Fv[i, j],
                         "others_mean_per10k": oth[j], "fold": L[j]})
    return pd.DataFrame(rows, columns=["sample", "rank", "gene", "per10k", "others_mean_per10k", "fold"])


def similarity(C):
    """Sample x Sample Pearson r of log1p(per-10k) profiles. With three or more Samples the shared gene baseline
    (each gene's mean over Samples) is removed first; with two Samples that centring would force r = -1, so the
    plain profiles are correlated. Returns (DataFrame, centred)."""
    L = np.log1p(per10k(C).to_numpy())
    centred = L.shape[0] >= 3
    if centred:
        L = L - L.mean(0, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        R = np.corrcoef(L)
    R = np.atleast_2d(R)
    R = (R + R.T) / 2                                # exactly symmetric
    np.fill_diagonal(R, 1.0)
    return pd.DataFrame(R, index=C.index, columns=C.index), centred


def _sex_genes(names, wanted):
    """Genes of `names` matching `wanted` without regard to case (mouse Xist, Ddx3y, Eif2s3y ... as well)."""
    w = {x.upper() for x in wanted}
    return [g for g in names if str(g).upper() in w]


def pooled_raw(raw):
    """True when every Sample's raw panel table is identical (one pooled table published under every Sample), so
    it cannot separate Samples."""
    vals = [tuple(sorted((str(g), float(c)) for g, c in d.items())) for d in raw.values()]
    return len(vals) > 1 and len(set(vals)) == 1


def sex_table_raw(raw, male_cpm=5.0, female_cpm=0.5, y_relative=None):
    """Per Sample, XIST (and TSIX) and Y-gene counts per million of the raw panel ({Sample: {gene: count}}).

    Call: 'unknown (no Y gene in panel)' when no Y gene was probed; else 'male' when Y cpm >= male_cpm, 'female'
    when < female_cpm, 'ambiguous (low Y)' between. Imaging panels have a probe background, so with y_relative R a
    'male' whose Y cpm is below R x the median of the upper half of Samples becomes 'female (relative: Y at probe
    background)'. Without R that rule is not applied."""
    rows = []
    for s, d in raw.items():
        T = float(sum(d.values()))
        f = _sex_genes(d, SEX_F)
        y = _sex_genes(d, SEX_Y)
        ycpm = 1e6 * sum(d[g] for g in y) / T if T > 0 else float("nan")
        xcpm = 1e6 * sum(d[g] for g in f) / T if f and T > 0 else float("nan")
        if not y:
            call = "unknown (no Y gene in panel)"
        else:
            call = "male" if ycpm >= male_cpm else ("female" if ycpm < female_cpm else "ambiguous (low Y)")
        rows.append({"sample": s, "total_M": T / 1e6, "XIST_cpm": xcpm, "Y_cpm": ycpm,
                     "F_genes_in_panel": ",".join(f), "Y_genes_in_panel": ",".join(y), "sex_call": call,
                     "source": "raw panel (genes_bin_counts.json)"})
    tab = pd.DataFrame(rows)
    ref = _upper_half_median(tab["Y_cpm"]) if len(tab) else 0.0
    if y_relative is not None and ref > 0:
        m = (tab["sex_call"] == "male") & (tab["Y_cpm"] < y_relative * ref)
        tab.loc[m, "sex_call"] = f"female (relative: Y at probe background, < {y_relative:g}x the male Samples)"
    tab["y_reference_cpm"] = ref
    return tab


def _upper_half_median(v):
    v = sorted(float(x) for x in v if np.isfinite(x))
    return float(np.median(v[len(v) // 2:])) if v else 0.0


def sex_table_pseudobulk(C, y_relative=None):
    """Sex check from the per-Sample count tables of a model (Samples x genes counts), used when the raw panel is
    pooled or missing. Only a RELATIVE call is possible: with y_relative R a Sample is 'female' when its Y cpm is
    below R x the median of the upper half of Samples and 'male' otherwise, and only when at least one Sample
    falls below the cut (else the cohort may be one sex and the call is unknown). Without R no call is made."""
    genes = list(C.columns)
    f = _sex_genes(genes, SEX_F)
    y = _sex_genes(genes, SEX_Y)
    T = C.sum(axis=1)
    yc = (1e6 * C[y].sum(axis=1) / T) if y else pd.Series(float("nan"), index=C.index)
    xc = (1e6 * C[f].sum(axis=1) / T) if f else pd.Series(float("nan"), index=C.index)
    ref = _upper_half_median(yc) if y else 0.0
    split = bool(y) and y_relative is not None and ref > 0 and bool((yc < y_relative * ref).any())
    rows = []
    for s in C.index:
        if not y:
            call = "unknown (no Y gene in the model)"
        elif y_relative is None:
            call = "not called (relative call needs --y-relative)"
        elif not split:
            call = "unknown (no relative Y split; one-sex cohort?)"
        else:
            call = "female" if yc[s] < y_relative * ref else "male"
        rows.append({"sample": s, "total_M": float(T[s]) / 1e6, "XIST_cpm": float(xc[s]), "Y_cpm": float(yc[s]),
                     "F_genes_in_panel": ",".join(f), "Y_genes_in_panel": ",".join(y), "sex_call": call,
                     "source": "model pseudobulk (raw panel pooled or missing): relative call",
                     "y_reference_cpm": ref})
    return pd.DataFrame(rows)


def sample_overview(W, totals, sim, names=None, top=3):
    """One row per Sample: sample, total_M (its molecules with a factor, millions), top_factors (the `top` largest
    shares, 'K name (x%)'), most_similar (the Sample whose gene profile correlates best with it) and
    r_most_similar (that correlation). An odd Sample resembles no other one: its r_most_similar is low."""
    names = names or {}
    rows = []
    for s in W.index:
        v = W.loc[s].sort_values(ascending=False, kind="mergesort").head(top)
        tops = "; ".join(f"{int(k)} {names.get(int(k), '')}".strip() + f" ({100 * x:.1f}%)" for k, x in v.items())
        r = {"sample": s, "total_M": float(totals.get(s, np.nan)) / 1e6, "top_factors": tops}
        if sim is not None and len(sim) > 1 and s in sim.index:
            o = sim.loc[s].drop(labels=[s])
            r.update(most_similar=str(o.idxmax()), r_most_similar=float(o.max()))
        rows.append(r)
    return pd.DataFrame(rows)


# ================================================================ what the strip plot shows

def group_order(shares):
    """The groups of a shares table in the order of the analysis (group_rank); groups left out (-1) are dropped."""
    g = shares.drop_duplicates("group").sort_values("group_rank")
    return [str(x) for x in g["group"] if int(g.loc[g["group"] == x, "group_rank"].iloc[0]) >= 0]


def pick_contrast(tab, order, want=None):
    """The contrast whose numbers rank the factors: `want`, else first group vs last group, else the first one.
    ValueError when `want` is not in the table."""
    if tab is None:
        return None
    names = list(dict.fromkeys(tab["contrast"]))
    if want:
        if want not in names:
            raise ValueError(f"contrast {want} not in the table (contrasts: {', '.join(names)})")
        return want
    end = f"{order[0]}_vs_{order[-1]}"
    return end if end in names else (names[0] if names else None)


def pick_factors(tab, shares, contrast, factors=None, top=DEFAULT_PANELS):
    """The factors to draw: `factors` (ids, in that order; ValueError for one not in the table), else the `top`
    factors of the contrast by q (a run with no test: flagged first), then by |log2 fold|."""
    have = list(dict.fromkeys(int(k) for k in shares["K"]))
    if factors:
        want = [int(x) for x in factors]
        bad = [k for k in want if k not in have]
        if bad:
            raise ValueError(f"factors {bad} not in the table")
        return want
    if tab is None or contrast is None:
        return have[:top]
    t = tab[tab["contrast"] == contrast].copy()
    t["_a"] = -t["log2fc"].abs()
    if "flagged" in t.columns:
        t["_f"] = ~t["flagged"].astype(str).str.lower().isin(("true", "1"))
        t = t.sort_values(["_f", "_a", "K"])
    else:
        t = t.sort_values(["q", "_a", "K"], na_position="last")
    return [int(k) for k in t["K"].head(top)]


def stat_text(tab, contrast, k):
    """The line above a panel: the contrast's log2 fold and q, read from the table (no statistics are computed
    when a figure is drawn)."""
    if tab is None or contrast is None:
        return None
    r = tab[(tab["contrast"] == contrast) & (tab["K"] == k)]
    if not len(r):
        return None
    r = r.iloc[0]
    lfc = f"log2FC {r['log2fc']:+.2f}"
    if pd.isna(r.get("q")):
        flag = str(r.get("flagged", "")).lower() in ("true", "1")
        return f"{lfc}{' (flagged)' if flag else ''}, no test"
    q = r["q"]
    return f"{lfc}, q {q:.2g}" if q >= 1e-3 else f"{lfc}, q {q:.1e}"


def _jitter(n, width=0.18):
    """Offsets that spread n dots across a group's slot (the same every run)."""
    if n <= 1:
        return np.zeros(n)
    return np.linspace(-width, width, n)


def draw_strips(shares, factors, order, labels, stats_by_k=None, pairs=False, ncol=4, log_y=False, width=None,
                font_size=None, title=None):
    """The strip figure: one small panel per factor, one dot per Sample (its share of the Sample's molecules, %),
    the groups along x in `order` with n under each, a bar at each group median. labels: {K: panel title}.
    stats_by_k: {K: text} drawn in small grey above the panel (None: no such line). pairs: join the two Samples
    of each pair (column `pair`) with a grey line. No caption text in the figure. Returns the matplotlib figure."""
    import matplotlib.pyplot as plt

    from cartoagent_lite import figstyle as P
    font_size = font_size or P.FONT_SIZE
    stats_by_k = stats_by_k or {}
    ncol = max(1, min(ncol, len(factors)))
    nrow = math.ceil(len(factors) / ncol)
    pw = (width or PANEL_W_PER_GROUP * len(order) + 6.0)
    gap_x, gap_y, left, top_m, bottom = 12.0, 16.0, 12.0, 6.0, 12.0
    W = left + ncol * pw + (ncol - 1) * gap_x + 4.0
    H = top_m + nrow * PANEL_H + (nrow - 1) * gap_y + bottom
    fig = plt.figure(figsize=P.mm(W, H))
    gcol = {g: GROUP_COLORS[i] if i < len(GROUP_COLORS) else P.OTHER_COLOR for i, g in enumerate(order)}
    n_per = shares.drop_duplicates("sample").groupby("group")["sample"].count().to_dict()
    for i, k in enumerate(factors):
        r, c = divmod(i, ncol)
        x0 = left + c * (pw + gap_x)
        y0 = bottom + (nrow - 1 - r) * (PANEL_H + gap_y)
        ax = P.add_axes_mm(fig, x0, y0, pw, PANEL_H)
        d = shares[shares["K"] == k]
        for gi, g in enumerate(order):
            v = d[d["group"] == g].sort_values("share_pct")
            if not len(v):
                continue
            xs = gi + _jitter(len(v))
            ax.scatter(xs, v["share_pct"], s=9, color=gcol[g], edgecolors="white", linewidths=0.4, zorder=3)
            med = float(np.median(v["share_pct"]))
            ax.plot([gi - 0.3, gi + 0.3], [med, med], color=P.INK, lw=0.9, zorder=2.5, solid_capstyle="butt")
        if pairs and "pair" in d.columns:
            pos = {}
            for gi, g in enumerate(order):
                v = d[d["group"] == g].sort_values("share_pct")
                for xo, (_, row) in zip(_jitter(len(v)), v.iterrows()):
                    pos[row["sample"]] = (gi + xo, row["share_pct"])
            for _, pg in d[d["pair"].fillna("").astype(str) != ""].groupby("pair"):
                pts = [pos[s] for s in pg["sample"] if s in pos]
                if len(pts) == 2:
                    ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=P.OTHER_COLOR, lw=0.5, zorder=2)
        ax.set_xlim(-0.6, len(order) - 0.4)
        ax.set_xticks(range(len(order)), [f"{g}\n(n={n_per.get(g, 0)})" for g in order])
        if log_y:
            ax.set_yscale("log")
        else:
            ax.set_ylim(bottom=0)
        ax.set_ylabel("% of Sample" if c == 0 else "")
        st = stats_by_k.get(k)
        ax.set_title(labels[k], loc="left", fontsize=font_size, pad=9 if st else 3)
        if st:
            ax.text(0, 1.03, st, transform=ax.transAxes, ha="left", va="bottom", fontsize=max(font_size - 1, 5),
                    color=P.MUTED)
    if title:
        fig.suptitle(title, x=left / W, ha="left", y=1 - 0.5 / H, fontsize=font_size + 0.5)
    return fig


def strip_caption(order, contrast, tab, shares, factors, test, group_by="group", names_note=None, stats=True):
    """The caption of the strip figure, plain text (it goes into a file beside the image)."""
    n = shares.drop_duplicates("sample").groupby("group")["sample"].count().to_dict()
    parts = [f"Share of each Factor in each Sample (% of the Sample's mass; one dot per Sample), by {group_by}: "
             + ", ".join(f"{g} (n = {n.get(g, 0)})" for g in order) + ". Bars: group medians."]
    if contrast and tab is not None and stats:
        a, b = contrast.split("_vs_", 1) if "_vs_" in contrast else (contrast, "")
        if test and test.startswith("descriptive"):
            parts.append(f"Text: log2 fold of the medians, {b} over {a} (> 0 = higher in {b}); descriptive, no test.")
        else:
            parts.append(f"Text: log2 fold of the medians, {b} over {a} (> 0 = higher in {b}), and the Benjamini-"
                         f"Hochberg q of a two-sided rank-sum permutation test ({test}) over all Factors of the "
                         "contrast.")
            if test and test.startswith("within-section"):
                parts.append("The test is over spatial blocks of the same sections: a difference consistent across "
                             "the tissue, not replicated across Samples.")
    parts.append(f"Factors shown: {', '.join(str(k) for k in factors)}.")
    if names_note:
        parts.append(f"Factor names are {names_note}.")
    return " ".join(parts) + "\n"


# ================================================================ the Sample sheet

def sample_lookup(samples, multi_id=None):
    """{spelling: Sample key} for [{key, id}]: the key, the Sample's Dataset id and '<multi id>-<key>'."""
    lut = {}
    for s in samples:
        for name in (s["key"], s.get("id"), f"{multi_id}-{s['key']}" if multi_id else None):
            if name:
                lut.setdefault(str(name), s["key"])
    return lut


def read_sheet(path, samples, multi_id=None):
    """{Sample key: {field: value}} of a Sample sheet file (tab-separated: `sample`, one column per field,
    optionally `basis`), in the order of `samples` ([{key, id}]). A row names a Sample by its key or its Dataset
    id. Values '', TODO, TBD and ? count as not given. Stops on a file without a `sample` column, a row that is
    not a Sample of the Dataset, and a Sample given twice."""
    from cartoagent_lite.tables import read_tsv
    p = Path(path).expanduser()
    if not p.is_file():
        raise SamplesError(f"The Sample sheet {p} was not found.")
    df = read_tsv(p, dtype=str, keep_default_na=False, na_values=[])
    if "sample" not in df.columns:
        raise SamplesError(f"The Sample sheet {p} needs a column named sample, then one column per field "
                           "(such as condition).")
    lut = sample_lookup(samples, multi_id)
    out, seen = {}, {}
    for r in df.to_dict("records"):
        name = str(r.pop("sample")).strip()
        if name not in lut:
            raise SamplesError(f"The Sample sheet names {name}, which is not a Sample of this Dataset; its Samples "
                               f"are {', '.join(s['key'] for s in samples)}.")
        k = lut[name]
        if k in seen:
            raise SamplesError(f"The Sample sheet gives Sample {k} more than once.")
        seen[k] = name
        out[k] = {str(f).strip(): str(v).strip() for f, v in r.items()
                  if v is not None and str(v).strip().lower() not in SHEET_MISSING}
    return {s["key"]: out[s["key"]] for s in samples if s["key"] in out}


def sheet_groups(sheet, field, keys, order=None, note=_quiet):
    """({Sample: group}, order, Samples used) for the column `field` of a Sample sheet. Samples with no value, and
    Samples of a group not in `order`, are left out with a note."""
    fields = sorted({f for v in sheet.values() for f in v} - {"basis"})
    if field not in fields:
        raise SamplesError(f"The Sample sheet has no column {field}; its columns are {', '.join(fields) or 'none'}.")
    gmap = {k: sheet[k][field] for k in keys if field in sheet.get(k, {})}
    lacking = [k for k in keys if k not in gmap]
    if lacking:
        note("no %s in the Sample sheet for %s: left out", field, ", ".join(lacking))
    seen = list(dict.fromkeys(gmap.values()))
    order = list(order) if order else seen
    if len(set(order)) != len(order):
        raise SamplesError(f"--order names a group twice: {', '.join(order)}.")
    bad = [g for g in order if g not in seen]
    if bad:
        raise SamplesError(f"--order names {bad[0]}, which is not a value of {field}; its values are "
                           f"{', '.join(seen)}.")
    dropped = [k for k in gmap if gmap[k] not in order]
    if dropped:
        note("Samples of groups not in --order left out: %s", ", ".join(f"{k} ({gmap[k]})" for k in dropped))
    used = [k for k in keys if k in gmap and gmap[k] in order]
    return gmap, order, used


def draft_sheet(multi, index=None):
    """The rows of a first Sample sheet: sample, condition (the disease field of the CartoStore index, empty when
    the index has no row for the Sample), name, dataset_id, basis."""
    rows = []
    for s in multi.samples:
        row = None
        if index is not None:
            hit = index.lookup(s["id"])
            row = hit[1] if hit and hit[0] == "dataset" else None
        dis = str((row or {}).get("disease") or "").strip()
        rows.append({"sample": s["key"], "condition": dis, "name": str((row or {}).get("name") or "").strip(),
                     "dataset_id": s["id"],
                     "basis": "CartoStore index, field disease (draft: check it)" if dis else ""})
    return pd.DataFrame(rows, columns=["sample", "condition", "name", "dataset_id", "basis"])


# ================================================================ a Multi-sample dataset and its Samples

class Multi:
    """A Multi-sample dataset: the content of its multi-catalog.yaml and the Catalog of each Sample.

    address: the bookmark_file.Address of the multi-catalog.yaml; data: its content; id: the Dataset id;
    samples: [{key, id, address}] in the file's order; catalog(key): the Sample's own Catalog (read once)."""

    def __init__(self, address, data, fetcher):
        from cartoagent_lite import datasets as D
        self.address, self.data, self.fetcher = address, data, fetcher
        self.id = str(data.get("id") or address.catalog_id)
        self.samples = D.sample_addresses(address, data)
        self._catalogs = {}

    @property
    def keys(self):
        return [s["key"] for s in self.samples]

    def joint_models(self):
        """The ids of the models fitted on all Samples together (the models the multi-catalog.yaml lists)."""
        from cartoagent_lite import datasets as D
        return [str(e["id"]) for e in D._factor_entries(self.data) if e.get("id") is not None]

    def catalog(self, key):
        from cartoagent_lite import bookmark_file as bf
        if key not in self._catalogs:
            s = next((x for x in self.samples if x["key"] == key), None)
            if s is None:
                raise SamplesError(f"{key} is not a Sample of {self.id}; its Samples are {', '.join(self.keys)}.")
            self._catalogs[key] = bf.load_catalog(s["address"], self.fetcher, sample_of_multi=True)
        return self._catalogs[key]


def open_multi(dataset, catalog_dir=None, say=None):
    """The Multi of what the user gave: a CartoStore Multi-sample dataset id, or the address of a
    multi-catalog.yaml (or of its folder). catalog_dir: a local copy of the Dataset's folder, read instead of the
    network. Stops with one sentence when the Dataset holds one Sample."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import datasets as D
    ref = str(dataset or "").strip()
    if not catalog_dir and not cartostore.is_address(ref):
        res = cartostore.resolve_dataset(ref, multisample=True)
        if res.how != "address":
            print(f"dataset {ref} = {res.address}", flush=True)
        ref = res.address
    addr = bf.parse_address(ref)
    fetch = bf.folder_fetcher(catalog_dir, addr.https_folder) if catalog_dir else bf.http_fetcher()

    def reading(url, start=None, length=None):
        if say:
            say(f"read {url}")
        return fetch(url, start, length)
    addr, data = D.read_catalog(ref, reading)
    if not D.is_multi(data) or not D.multi_samples(data):
        raise SamplesError(f"{addr.uri} holds one Sample; this script compares the Samples of a Multi-sample "
                           "dataset: give its id or the address of its multi-catalog.yaml.")
    multi = Multi(addr, data, reading)
    if len(multi.samples) < 2:
        raise SamplesError(f"{multi.id} lists one Sample, so there is nothing to compare.")
    return multi


def model_id(model):
    """'<cell model>-cell' names the clusters of a cell model: its tables are the model's."""
    m = str(model or "").strip()
    return m[:-5] if m.endswith("-cell") else m


def check_joint(multi, model):
    """Stop unless `model` was fitted on all Samples together (its factors then mean the same in every Sample)."""
    mid = model_id(model)
    joint = multi.joint_models()
    if mid in joint:
        return mid
    entry = next((f for f in multi.catalog(multi.keys[0]).factors() if str(f["id"]) == mid), None)
    if entry is None:
        raise SamplesError(f"{multi.id} has no model {mid}; the models fitted on all Samples together are "
                           f"{', '.join(joint) or 'none'}.")
    if entry.get("analysis_type") == "multi-sample":
        return mid
    raise SamplesError(f"Model {mid} was fitted on each Sample alone, so its factors do not mean the same in "
                       f"every Sample; the models fitted on all Samples together are {', '.join(joint) or 'none'}.")


def sample_counts(catalog, model):
    """(gene x factor counts of one Sample, the link read): the Sample's own count table of the model (the
    Catalog's `post`). Stops when the Catalog names none, or names the table shared by all Samples."""
    from cartoagent_lite import dotplot as dp
    entry = catalog.factor(model)
    post = entry.get("post")
    if not post:
        raise SamplesError(f"Sample {catalog.address.catalog_id} publishes no count table of its own for model "
                           f"{model} (no `post` entry in its Catalog).")
    if entry.get("shared_post") and str(entry["shared_post"]) == str(post):
        raise SamplesError(f"The count table of model {model} in Sample {catalog.address.catalog_id} is the one "
                           "shared by all Samples, so it cannot tell the Samples apart.")
    link = catalog.link(post)
    counts = dp.counts_frame(pd.DataFrame(catalog.table(post)), link)
    counts = counts[[c for c in counts.columns if isinstance(c, int) and c >= 0]]
    if counts.shape[1] == 0:
        raise SamplesError(f"The count table {link} has no factor columns named 0, 1, 2, ...")
    return counts, link


def model_names(multi, model):
    """(number of factors, {K: name}, names table key or None, {K: colour}) of a joint model, from the first
    Sample's Catalog."""
    from cartoagent_lite import composition as C
    from cartoagent_lite import regions as R
    cat = multi.catalog(multi.keys[0])
    lay = C.layer_of(cat, model)
    names, nkey, colours = R.names_colours(cat, model)
    return int(lay.n_labels), {int(k): str(v) for k, v in names.items()}, nkey, colours


def read_profiles(multi, model, keys, say=None):
    """({Sample: gene x factor counts}, {Sample: link}) for the Samples `keys`."""
    profiles, src = {}, {}
    for k in keys:
        profiles[k], src[k] = sample_counts(multi.catalog(k), model)
    return profiles, src


def raw_panels(multi, keys):
    """{Sample: {gene: count}} of the raw panel tables (genes_bin_counts.json), or None when a Sample has none."""
    from cartoagent_lite import datasets as D
    out = {}
    for k in keys:
        cat = multi.catalog(k)
        try:
            gc = D.gene_counts(cat.address, cat.data, multi.fetcher)
        except D.DatasetsError:
            return None
        out[k] = {g: float(c) for g, c in gc.items() if c is not None}
    return out


# ================================================================ the profile figure

def profile_table(W, names, colours, totals):
    """The shares of every Sample in the form of a composition table (roi = the Sample), so that the composition
    bar figure draws them: roi layer K name color mass n_molecules fraction coverage."""
    rows = []
    for s in W.index:
        tot = float(totals.get(s, 0.0))
        for k in W.columns:
            f = float(W.loc[s, k])
            rows.append({"roi": s, "layer": "", "K": int(k), "name": names.get(int(k), str(k)),
                         "color": colours.get(int(k), "#808080"), "mass": f * tot, "n_molecules": f * tot,
                         "fraction": f, "coverage": 1.0, "total_count": tot, "labeled_mass": tot})
    return pd.DataFrame(rows)


# ================================================================ the script

def _fmt_g(x):
    return f"{x:g}"


def abundance_settings(dataset, model, n_fac, sheet, group_by, order, n, used, left_out, src, opts, summ,
                       names_key=None):
    """The settings file of `abundance`: the values used, one per line."""
    o = opts
    lines = [f"dataset: {dataset}",
             f"model: {model} ({n_fac} factors), fitted on all Samples together",
             f"Sample sheet: {sheet}",
             f"groups: column {group_by}; " + ", ".join(f"{g} (n = {n[g]})" for g in order),
             f"Samples used: {', '.join(used)}",
             f"Samples left out: {', '.join(left_out) or 'none'}",
             "shares: each Sample's own count table of the model (the Catalog's post), summed over genes; share = "
             "the factor's sum / the sum of all factors",
             "contrast: A_vs_B, log2fc = log2((median share of B + 1e-5) / (median share of A + 1e-5)); above 0 "
             "means higher in B"]
    if o["descriptive"]:
        lines += ["test: none (--descriptive): fold changes only",
                  f"flagged: larger group median share at least {o['min_share']:g} (--min-share; cartoagent's value "
                  f"0.02, chosen on one study) and a fold change of at least {o['min_fold']:g} either way "
                  "(--min-fold; cartoagent's value 2)"]
    else:
        lines += [f"test: two-sided rank-sum permutation p over Samples, {o['n_perm']} shuffles (--n-perm; "
                  f"cartoagent's value 20000), seed {o['seed']} (--seed); written in Python (stat_tests.py), punkst "
                  "has no test of Samples",
                  "q: Benjamini-Hochberg over the factors of one contrast",
                  f"pattern: q below {o['q_max']:g} (--q-max; cartoagent's value 0.05) and |log2fc| at least "
                  f"{o['min_log2fc']:g} (--min-log2fc; cartoagent's value 1)"]
    if o.get("pair_by"):
        lines.append(f"pairs: column {o['pair_by']} (--pair-by); a value shared by exactly two Samples of two "
                     "groups is a pair")
    if o.get("replicates_by"):
        lines += [f"replicates: column {o['replicates_by']} (--replicates-by); one-way ICC of the log10 share "
                  f"(pseudocount 1e-5), {o['icc_perm']} permutations (--icc-perm; cartoagent's value 5000)",
                  "covariate: " + (f"the summed share of factors {o['covariate']} (--covariate), as a logit"
                                   if o.get("covariate") else "none"),
                  f"unit-consistent: ICC at least {o['icc_min']:g} (--icc-min; cartoagent's value 0.5) and p below "
                  f"{o['icc_p']:g} (--icc-p; cartoagent's value 0.05)",
                  f"section-specific: the top Sample at least {o['section_fold']:g} times every replicate of its "
                  "unit and the median of all others (--section-fold; cartoagent's value 5, chosen on one study)",
                  f"composition-driven: |r| with the covariate at least {o['covariate_r']:g} (--covariate-r; "
                  "cartoagent's value 0.8, chosen on one study)",
                  f"too rare: mean share below {o['replicate_min_pct']:g} % (--replicate-min-pct; cartoagent's value "
                  "0.1, chosen on one study)"]
    if names_key == "alias_ai":
        lines.append("factor names: the Dataset's alias_ai table, written by an AI and not reviewed (draft names)")
    for c, r in (summ.get("contrasts") or {}).items():
        if "flagged" in r:
            lines.append(f"result {c}: n {r['n_a']} vs {r['n_b']}; {r['flagged']} factors flagged (no test)")
        else:
            lines.append(f"result {c}: n {r['n_a']} vs {r['n_b']}; {r['n_q_below']} factors with q below "
                         f"{o['q_max']:g} ({r['up']} up, {r['down']} down by the fold cut); the smallest p this "
                         f"design can give is {r['min_p_design']:.3g}")
    lines += ["count tables read:"] + [f"  {k}: {v}" for k, v in src.items()]
    lines += ["", "One Sample is one observation. The result is about these Samples; with few Samples per group "
                  "no test can reach a small p."]
    return "\n".join(lines) + "\n"


def profile_settings(dataset, model, n_fac, keys, source, src, opts, notes, names_key=None):
    lines = [f"dataset: {dataset}",
             f"model: {model} ({n_fac} factors), fitted on all Samples together",
             f"Samples: {', '.join(keys)}",
             "shares: each Sample's own count table of the model (the Catalog's post), summed over genes",
             "gene profile of a Sample: " + ("the raw panel counts (genes_bin_counts.json; --source raw)"
                                             if source == "raw" else
                                             "its count table summed over factors (--source post)"),
             "similarity: Pearson r of log1p(counts per 10,000)" + (", each gene's mean over Samples removed first"
                                                                    if notes["centred"] else ""),
             f"enriched genes: the {opts['top']} with the largest fold over the mean of the other Samples (--top), "
             f"among genes with at least {opts['min_per10k']:g} per 10,000 in the Sample (--min-per10k; "
             "cartoagent's value 2, chosen on one study)",
             f"sex check: {notes['sex_source'] or 'not made'}; male at or above {opts['male_y_cpm']:g} Y counts "
             f"per million (--male-y-cpm; cartoagent's value 5), female below {opts['female_y_cpm']:g} "
             "(--female-y-cpm; cartoagent's value 0.5), both chosen on one study; relative rule "
             + (f"with {opts['y_relative']:g} (--y-relative)" if opts.get("y_relative") is not None
                else "not applied (--y-relative not given; it has no default)"),
             f"marker genes not found: {', '.join(notes['missing']) or 'none'}"]
    if notes.get("pooled"):
        lines.append("raw panel: the same table under every Sample, so it cannot tell the Samples apart")
    if names_key == "alias_ai":
        lines.append("factor names: the Dataset's alias_ai table, written by an AI and not reviewed (draft names)")
    lines += ["count tables read:"] + [f"  {k}: {v}" for k, v in src.items()]
    lines += ["", "These tables are evidence for a Sample sheet, not facts of the Catalog: a sex call or a group "
                  "read from them is a reading, to be written down with its basis."]
    return "\n".join(lines) + "\n"


def _csv(s):
    return [x.strip() for x in str(s).split(",") if x.strip()] if s else []


def _ints(text, flag):
    try:
        return [int(x) for x in _csv(text)]
    except ValueError:
        raise SamplesError(f"{flag} takes factor numbers separated by commas, got '{text}'.") from None


def _say(m):
    print(m, flush=True)


def _parser():
    p = argparse.ArgumentParser(
        prog="samples.py",
        description="Compare the Samples of a Multi-sample dataset from its small published tables (no punkst): a "
                    "first Sample sheet, the share of each factor in every Sample with a test between groups of "
                    "Samples, and the profile of every Sample.")
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(q, model=True):
        q.add_argument("--dataset", required=True, metavar="MULTI",
                       help="the Multi-sample dataset: its CartoStore id or the address of its multi-catalog.yaml")
        if model:
            q.add_argument("--model", required=True,
                           help="a model fitted on all Samples together (for example t12-f24)")
            q.add_argument("--out-dir", default="results/samples", help="results folder [results/samples]")
            q.add_argument("--name", help="first part of the result file names [the model id]")
            q.add_argument("--font-size", type=float, default=6.5, help="font size of the figure in points [6.5]")
            q.add_argument("--dpi", type=int, default=300, help="resolution of the PNG [300]")
            q.add_argument("--no-plot", action="store_true", help="write the tables only")
        q.add_argument("--catalog-dir", metavar="DIR",
                       help="read the Dataset's files from this local copy of its folder instead of the network")

    s = sub.add_parser("sheet", help="write a first Sample sheet from the CartoStore index (a draft to check)")
    common(s, model=False)
    s.add_argument("--out", required=True, metavar="SHEET.tsv", help="the Sample sheet file to write")
    s.add_argument("--index", metavar="DIR|URL", help="read the CartoStore index from here")

    a = sub.add_parser("abundance", help="the share of each factor in every Sample, compared between groups")
    common(a)
    a.add_argument("--sheet", required=True, metavar="SHEET.tsv",
                   help="the Sample sheet: columns sample, one per field (condition, donor, ...), basis")
    a.add_argument("--group-by", default="condition", metavar="COLUMN",
                   help="the column of the Sample sheet that gives the groups [condition]")
    a.add_argument("--order", help="the groups in order, separated by commas (A before B; default: as they appear)")
    a.add_argument("--pair-by", metavar="COLUMN", help="a column naming paired Samples (for example donor)")
    a.add_argument("--replicates-by", metavar="COLUMN",
                   help="a column naming the unit the Samples are replicates of (for example donor): adds the ICC")
    a.add_argument("--covariate", metavar="K,K",
                   help="factors whose summed share is a covariate of the ICC (needs --replicates-by)")
    a.add_argument("--descriptive", action="store_true", help="fold changes and flags only, no test")
    g = a.add_argument_group("thresholds (defaults are cartoagent's; the settings file states each)")
    g.add_argument("--q-max", type=float, default=ABUNDANCE["q_max"], help="q below which a contrast counts [0.05]")
    g.add_argument("--min-log2fc", type=float, default=ABUNDANCE["min_log2fc"],
                   help="|log2 fold| a contrast needs to count [1]")
    g.add_argument("--min-share", type=float, default=ABUNDANCE["min_share"],
                   help="--descriptive: least group median share of a flagged factor [0.02, chosen on one study]")
    g.add_argument("--min-fold", type=float, default=ABUNDANCE["min_fold"],
                   help="--descriptive: least fold change of a flagged factor [2]")
    g.add_argument("--icc-min", type=float, default=ABUNDANCE["icc_min"], help="ICC of a unit-consistent factor [0.5]")
    g.add_argument("--icc-p", type=float, default=ABUNDANCE["icc_p"], help="p of a unit-consistent factor [0.05]")
    g.add_argument("--section-fold", type=float, default=ABUNDANCE["section_fold"],
                   help="fold that makes the top Sample section-specific [5, chosen on one study]")
    g.add_argument("--covariate-r", type=float, default=ABUNDANCE["covariate_r"],
                   help="|r| with the covariate that makes a factor composition-driven [0.8, chosen on one study]")
    g.add_argument("--replicate-min-pct", type=float, default=ABUNDANCE["replicate_min_pct"],
                   help="factors with a mean share below this many percent get no ICC [0.1, chosen on one study]")
    g.add_argument("--n-perm", type=int, default=ABUNDANCE["n_perm"], help="shuffles of the rank-sum test [20000]")
    g.add_argument("--icc-perm", type=int, default=ABUNDANCE["icc_perm"], help="permutations of the ICC [5000]")
    g.add_argument("--seed", type=int, default=ABUNDANCE["seed"], help="random seed [0]")
    f = a.add_argument_group("the figure")
    f.add_argument("--factors", metavar="K,K", help="the factors to draw, in this order (default: --top)")
    f.add_argument("--top", type=int, default=DEFAULT_PANELS,
                   help="without --factors: the factors with the smallest q, then the largest fold [12]")
    f.add_argument("--contrast", metavar="A_vs_B", help="the contrast that ranks the factors [first vs last group]")
    f.add_argument("--stats", action="store_true",
                   help="print the contrast's log2 fold and q above each panel (default: the table has them)")
    f.add_argument("--pairs", action="store_true", help="join the two Samples of each pair (--pair-by)")
    f.add_argument("--ncol", type=int, default=4, help="panels per row [4]")
    f.add_argument("--log-y", action="store_true", help="log10 y axis")
    f.add_argument("--label-mode", default="K:name", choices=("K", "name", "K:name"), help="panel titles [K:name]")

    r = sub.add_parser("profile", help="how much of each factor each Sample has, and how alike the Samples are")
    common(r)
    r.add_argument("--source", choices=("post", "raw"), default="post",
                   help="gene profile of a Sample: its count table summed over factors (post) or the raw panel "
                        "counts (raw) [post]")
    r.add_argument("--markers", metavar="G,G", help="marker genes of the markers table [a pan-tissue panel]")
    r.add_argument("--top", type=int, default=PROFILE["top"], help="enriched genes listed per Sample [20]")
    r.add_argument("--min-per10k", type=float, default=PROFILE["min_per10k"],
                   help="least counts per 10,000 of an enriched gene [2, chosen on one study]")
    r.add_argument("--male-y-cpm", type=float, default=PROFILE["male_y_cpm"],
                   help="Y counts per million at or above which a Sample is called male [5, chosen on one study]")
    r.add_argument("--female-y-cpm", type=float, default=PROFILE["female_y_cpm"],
                   help="Y counts per million below which a Sample is called female [0.5, chosen on one study]")
    r.add_argument("--y-relative", type=float, default=None,
                   help="relative sex call for panels with a probe background (no default: it differs by platform)")
    r.add_argument("--top-factors", type=int, default=12, help="factors drawn before the rest is one segment [12]")
    return p


def _run_sheet(args):
    from cartoagent_lite import cartostore
    from cartoagent_lite.tables import write_tsv
    multi = open_multi(args.dataset, args.catalog_dir, say=_say)
    try:
        index = cartostore.load_index(args.index) if (args.index or not args.catalog_dir) else None
    except cartostore.StoreError:
        index = None
    df = draft_sheet(multi, index)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(df, out)
    vals = Counter(v for v in df["condition"] if v)
    print(f"Sample sheet (draft)  {multi.id}: {len(df)} Samples; condition from the index: "
          + (", ".join(f"{k} ({v})" for k, v in vals.items()) or "none: fill in the column"))
    _note("the sheet is a draft: check every row, and write where each value came from in the column basis")
    print(out)
    return 0


def _label(k, names, mode, room_mm=None, font_size=6.5):
    """The title of a panel; with room_mm, cut to what fits that width (a long name would run into the next
    panel), ending in '…'."""
    from cartoagent_lite import figstyle as fs
    text = fs.label_text(k, names.get(k), mode)
    if room_mm:
        n = max(6, int(room_mm / (0.58 * font_size * 0.3528)))
        if len(text) > n:
            text = text[:n - 1].rstrip() + "…"
    return text


def _run_abundance(args):
    from cartoagent_lite import figstyle as fs
    from cartoagent_lite.tables import write_tsv
    if args.n_perm < 1 or args.icc_perm < 1 or args.top < 1 or args.ncol < 1 or args.font_size <= 0:
        raise SamplesError("--n-perm, --icc-perm, --top, --ncol and --font-size must be above 0.")
    if args.covariate and not args.replicates_by:
        raise SamplesError("--covariate adjusts the ICC of replicates: add --replicates-by COLUMN.")
    multi = open_multi(args.dataset, args.catalog_dir, say=_say)
    model = check_joint(multi, args.model)
    sheet = read_sheet(args.sheet, multi.samples, multi.id)
    gmap, order, used = sheet_groups(sheet, args.group_by, multi.keys, _csv(args.order), note=_note)
    if len(order) < 2:
        raise SamplesError(f"Column {args.group_by} gives one group ({', '.join(order)}), so there is nothing to "
                           "compare.")
    n = Counter(gmap[k] for k in used)
    un = unreplicated(order, n)
    if un and not args.descriptive:
        raise SamplesError(f"{un[0][0]} and {un[0][1]} have one Sample each, so a test between Samples always "
                           "gives p = 1: add --descriptive for fold changes with no test.")
    n_fac, names, nkey, _ = model_names(multi, model)
    profiles, src = read_profiles(multi, model, used)
    W, totals = share_matrix(profiles, n_fac)
    W = W.reindex(used)
    groups = [gmap[k] for k in used]
    tab = abundance_shift(W, groups, order, names, n_perm=args.n_perm, seed=args.seed,
                          descriptive=args.descriptive, q_max=args.q_max, min_log2fc=args.min_log2fc,
                          min_share=args.min_share, min_fold=args.min_fold)
    pair_tab = rep_tab = None
    pair_of = unit_of = None
    if args.pair_by:
        pair_of = {k: sheet[k].get(args.pair_by) for k in used}
        if all(v is None for v in pair_of.values()):
            raise SamplesError(f"The Sample sheet has no value of {args.pair_by} for the Samples used.")
        pairs = find_pairs(used, groups, [pair_of[k] for k in used], order)
        if not pairs:
            _note("no value of %s is shared by exactly two Samples of two different groups", args.pair_by)
        pair_tab = paired_folds(W, gmap, pairs, names)
        tab = add_pair_summary(tab, pair_tab)
    if args.replicates_by:
        lacking = [k for k in used if args.replicates_by not in sheet[k]]
        if lacking:
            raise SamplesError(f"The Sample sheet has no value of {args.replicates_by} for {', '.join(lacking)}.")
        unit_of = {k: sheet[k][args.replicates_by] for k in used}
        units = [unit_of[k] for k in used]
        if len(set(units)) == len(units):
            raise SamplesError(f"Every {args.replicates_by} has one Sample, so there are no replicates to compare.")
        cov = None
        if args.covariate:
            cf = _ints(args.covariate, "--covariate")
            bad = [x for x in cf if x not in W.columns]
            if bad:
                raise SamplesError(f"--covariate names factor {bad[0]}; model {model} has factors 0 to {n_fac - 1}.")
            cov = covariate_logit(W, cf)
        rep_tab = replicate_table(W, units, names, covariate=cov, min_share_pct=args.replicate_min_pct,
                                  n_perm=args.icc_perm, seed=args.seed, icc_min=args.icc_min, p_max=args.icc_p,
                                  section_fold=args.section_fold, cov_r=args.covariate_r)
        tab["replicate_pattern"] = tab["K"].map(dict(zip(rep_tab["K"], rep_tab["replicate_pattern"])))
    shares = shares_long(W, used, gmap, order, names, totals, units=unit_of, pairs=pair_of)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{args.name or model}.abundance"
    paths = [str(write_tsv(tab, f"{stem}.tsv")), str(write_tsv(shares, f"{stem}.shares.tsv"))]
    if pair_tab is not None:
        paths.append(str(write_tsv(pair_tab, f"{stem}.pairs.tsv")))
    if rep_tab is not None:
        paths.append(str(write_tsv(rep_tab, f"{stem}.replicates.tsv")))
    summ = summarize(tab, rep_tab, order, n, args.q_max, args.min_log2fc)
    test = str(tab["test"].iloc[0])
    if not args.no_plot:
        try:
            contrast = pick_contrast(tab, order, args.contrast)
            factors = pick_factors(tab, shares, contrast, _ints(args.factors, "--factors"), args.top)
        except ValueError as e:
            raise SamplesError(f"The figure cannot be drawn: {e}.") from None
        fs.style(args.font_size)
        room = PANEL_W_PER_GROUP * len(order) + 6.0 + 10.0          # a panel and most of the gap beside it
        labels = {k: _label(k, names, args.label_mode, room, args.font_size) for k in factors}
        st = {k: stat_text(tab, contrast, k) for k in factors} if args.stats else None
        fig = draw_strips(shares, factors, order, labels, st, pairs=args.pairs, ncol=args.ncol, log_y=args.log_y,
                          font_size=args.font_size)
        paths += fs.save_figure(fig, str(stem), dpi=args.dpi)
        cap = Path(f"{stem}.caption.md")
        note = "the Dataset's AI-written draft names (not reviewed)" if nkey == "alias_ai" else None
        text = strip_caption(order, contrast, tab, shares, factors, test, args.group_by, note, stats=args.stats)
        if not args.stats:
            text = text.rstrip("\n") + (f" The fold changes and q values of {contrast} are in the table "
                                        f"{stem.name}.tsv.\n")
        cap.write_text(text, encoding="utf-8")
        paths.append(str(cap))
    st_file = Path(f"{stem}.settings.txt")
    opts = dict(vars(args))
    st_file.write_text(abundance_settings(args.dataset, model, n_fac, args.sheet, args.group_by, order, n, used,
                                          [k for k in multi.keys if k not in used], src, opts, summ, nkey),
                       encoding="utf-8")
    paths.append(str(st_file))
    print(f"abundance  {multi.id}  model {model}  groups " + ", ".join(f"{g} (n={n[g]})" for g in order))
    for c, r in summ["contrasts"].items():
        if "flagged" in r:
            print(f"  {c:<32} n {r['n_a']} vs {r['n_b']}  flagged {r['flagged']} (no test)")
        else:
            warn = "  (this design cannot reach p < 0.05)" if r["min_p_design"] > 0.05 else ""
            print(f"  {c:<32} n {r['n_a']} vs {r['n_b']}  q<{args.q_max:g}: {r['n_q_below']}  up {r['up']}  "
                  f"down {r['down']}{warn}")
    print("  patterns: " + ", ".join(f"{k} {v}" for k, v in Counter(tab.drop_duplicates("K")["pattern"])
                                     .most_common()))
    if rep_tab is not None:
        print(f"  replicates by {args.replicates_by}: " + ", ".join(
            f"{k} {v}" for k, v in Counter(rep_tab["replicate_pattern"]).most_common()))
    for p_ in paths:
        print(p_)
    return 0


def _run_profile(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite.tables import write_tsv
    if args.top < 1 or args.top_factors < 1 or args.font_size <= 0:
        raise SamplesError("--top, --top-factors and --font-size must be above 0.")
    multi = open_multi(args.dataset, args.catalog_dir, say=_say)
    model = check_joint(multi, args.model)
    keys = multi.keys
    n_fac, names, nkey, colours = model_names(multi, model)
    profiles, src = read_profiles(multi, model, keys)
    W, totals = share_matrix(profiles, n_fac)
    W = W.reindex(keys)
    post_C = bulk_matrix({k: m.sum(axis=1) for k, m in profiles.items()}).reindex(keys)
    raw = raw_panels(multi, keys)
    pooled = raw is not None and pooled_raw(raw)
    if args.source == "raw":
        if raw is None:
            raise SamplesError("A Sample of this Dataset publishes no raw panel table (genes_bin_counts.json); use "
                               "--source post.")
        if pooled:
            _note("the raw panel table is the same under every Sample: the raw profiles cannot tell them apart")
        Cm = bulk_matrix(raw).reindex(keys)
    else:
        Cm = post_C
    wanted = _csv(args.markers) or list(DEFAULT_MARKERS)
    markers, missing = match_genes(Cm.columns, wanted)
    mk = markers_table(Cm, markers)
    enr = enriched_table(Cm, top=args.top, min_per10k=args.min_per10k)
    sim, centred = similarity(Cm)
    if raw is not None and not pooled:
        sex = sex_table_raw(raw, male_cpm=args.male_y_cpm, female_cpm=args.female_y_cpm, y_relative=args.y_relative)
        sex_source = "the raw panel"
    else:
        _note("raw panel %s: sex check from the model's count tables (relative call only)",
              "the same under every Sample" if pooled else "missing")
        sex = sex_table_pseudobulk(post_C, y_relative=args.y_relative)
        sex_source = "the model's count tables (relative call only)"
    over = sample_overview(W, totals, sim, names)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{args.name or model}.profile"
    wide = (100 * W).copy()
    wide.columns = [str(c) for c in wide.columns]
    wide.insert(0, "sample", wide.index)
    simf = sim.copy()
    simf.insert(0, "sample", simf.index)
    paths = [str(write_tsv(wide, f"{stem}.shares.tsv")), str(write_tsv(over, f"{stem}.samples.tsv")),
             str(write_tsv(simf, f"{stem}.similarity.tsv", float_format="%.4f")),
             str(write_tsv(mk, f"{stem}.markers.tsv", float_format="%.4g")),
             str(write_tsv(enr, f"{stem}.enriched.tsv", float_format="%.4g")),
             str(write_tsv(sex, f"{stem}.sex.tsv", float_format="%.4g"))]
    if not args.no_plot:
        comp = profile_table(W, names, colours, totals)
        figs, info = C.draw_bars(comp, str(stem), top=args.top_factors, font_size=args.font_size, dpi=args.dpi)
        cap = Path(f"{stem}.caption.md")
        text = (f"Share of each factor of model {model} in every Sample of {multi.id}: one bar per Sample, its "
                "segments the factors' shares of the Sample's molecules that have a factor, the molecule count at "
                f"the right. Shown by name: the {len(info['kept'].get('', []))} factors with the largest shares; "
                "the others are one grey segment. A Sample whose bar differs from all others is worth a look "
                f"({stem.name}.samples.tsv gives each Sample's most similar Sample).")
        if nkey == "alias_ai":
            text += " The factor names are the Dataset's AI-written draft names (not reviewed)."
        cap.write_text(text + "\n", encoding="utf-8")
        paths += list(figs) + [str(cap)]
    st_file = Path(f"{stem}.settings.txt")
    st_file.write_text(profile_settings(args.dataset, model, n_fac, keys, args.source, src, dict(vars(args)),
                                        dict(centred=centred, sex_source=sex_source, missing=missing,
                                             pooled=pooled), nkey), encoding="utf-8")
    paths.append(str(st_file))
    print(f"profile  {multi.id}  model {model}  {len(keys)} Samples")
    for r in over.to_dict("records"):
        line = f"  {r['sample']:<20} {r['total_M']:8.2f} M  {r['top_factors']}"
        if "most_similar" in r:
            line += f"  | most similar: {r['most_similar']} (r {r['r_most_similar']:.2f})"
        print(line)
    if "r_most_similar" in over.columns and len(over) >= 3:
        odd = over.sort_values("r_most_similar", kind="mergesort").iloc[0]
        print(f"  least like any other Sample: {odd['sample']} (its most similar Sample, {odd['most_similar']}, "
              f"has r {odd['r_most_similar']:.2f})")
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: samples.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import composition as C
    from cartoagent_lite import datasets as D
    from cartoagent_lite import dotplot as dp
    args = _parser().parse_args(argv)
    try:
        return {"sheet": _run_sheet, "abundance": _run_abundance, "profile": _run_profile}[args.cmd](args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except (SamplesError, C.CompositionError, D.DatasetsError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
