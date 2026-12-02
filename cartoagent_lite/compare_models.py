#!/usr/bin/env python3
# Provenance: the gene selection, distributions, transforms, similarity, ranks, top genes, the pairs and matched
#   tables and the heatmap order are moved from seqscope/cartoagent cartoagent/compare.py (MIT) at
#   4c064be2; the one-to-one matching and the row order in numpy, the heatmap, the caption and the script are new.
#   Transform: adapt (errors are CompareError, notes go to a `warn` callback, the matching and the row order are
#   arguments so that cartoagent passes its scipy functions). The agreement in space (spatial_crosstab,
#   add_spatial, spatial_agreement) is moved from the same file at 345257e. See PROVENANCE.tsv.
"""compare_models — which factors of model A match those of model B, from the published model tables only.

    python3 cartoagent_lite/compare_models.py --a ADDRESS:MODEL --b ADDRESS:MODEL [--out-dir DIR] [--name N]

A side is "<Catalog address or CartoStore id>:<model>" (s3://bucket/path/catalog.yaml:MODEL, or ID:MODEL). The two
sides may be models of one Dataset or of two. Only the small tables the Catalog publishes are read: the model's
gene-by-factor table (`model`, or `post` for a model of segmented cells), its names and its colours. No punkst.

Steps (cartoagent's `compare-models` without --spatial does the same, with the same defaults):

 1. genes: shared (in both tables), panel (shared and on both Datasets' gene panels), or a FILE (one gene per
    line). Genes with no count in either model are left out.
 2. each factor's gene distribution over those genes: p_k(g) = M[g, k] / sum_g M[g, k].
 3. transform: none p | sqrt sqrt(p) | log log(p + eps) | clr log(p + eps) - mean_g | enrich log((p + eps) /
    (mean_k p + eps)), eps = 0.1 / n_genes.
 4. similarity of every factor of A with every factor of B: cosine, pearson or spearman.
 5. ranks (1 = most similar) within each row and column; mutual_best = both 1. One-to-one pairs: the assignment
    with the largest summed similarity (min(K_a, K_b) pairs); a pair below --min-similarity is `weak` (forced by
    the one-to-one rule, not a correspondence); the other factors of the larger model are listed as unmatched with
    their most similar partner.

--spatial (two models of one Dataset, both decoded per pixel; needs punkst and --rois or --box): the molecules
inside the regions are read once with both models' labels (composition.molecule_table), and the joint mass of every
pair of factors, count x P_a x P_b over the up to three most probable factors of each model, is written in the
crosstab layout (<name>.spatial.crosstab.tsv; crosstab.py). The pairs and matched tables gain, summed over the
regions: spatial_joint, spatial_frac_of_a (the share of A's mass that lies on molecules of B's factor),
spatial_frac_of_b, spatial_log2oe, spatial_mass_a, spatial_mass_b; the matched table also spatial_best_b,
spatial_best_frac_of_a, spatial_agrees (the gene-profile partner is also the factor that shares most molecules) and
empty_factor. A second heatmap <name>.spatial.{png,pdf} shows spatial_frac_of_a, with its caption file.

Similarities describe; they are not tests. The defaults (cosine, none, 0.5) were chosen on one kidney study (two
fits of one tissue, against where the factors lie); the settings file says so and states the values used.

Results (plain files in --out-dir): <name>.compare-models.tsv (every pair), <name>.compare-models.matched.tsv,
<name>.similarity.{png,pdf} (the heatmap, no caption text in it), <name>.similarity.caption.md and
<name>.settings.txt; with --spatial the files named above. Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after `error: `).

The matching and the row order are numpy here (`one_to_one`, `cluster_order`). cartoagent passes its scipy
functions instead, so its files stay as they were: the pairs are the same unless two similarities tie; the row order
can differ.
"""

from __future__ import annotations

import argparse
import importlib.util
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

TRANSFORMS = ("none", "sqrt", "log", "clr", "enrich")
METRICS = ("cosine", "pearson", "spearman")
GENE_SETS = ("shared", "panel")
DEFAULT_METRIC, DEFAULT_TRANSFORM = "cosine", "none"
DEFAULT_MIN_SIMILARITY = 0.5
DEFAULT_TOP_GENES = 8
MIN_GENES = 10
PAIR_COLS = ["K_a", "name_a", "K_b", "name_b", "similarity", "rank_in_a", "rank_in_b", "mutual_best"]
MATCH_COLS = ["status", "K_a", "name_a", "K_b", "name_b", "similarity", "mutual_best", "rank_in_a", "rank_in_b",
              "second_b", "second_sim", "margin", "top_genes_a", "top_genes_b", "shared_top_genes"]
MISSING_HEX = "#808080"
CELL_MM = 2.4
FONT_SIZE = 6.5
ANNOT_MAX_CELLS = 200       # values are printed in the cells up to this many cells
DEFAULTS_NOTE = ("The defaults (metric cosine, transform none, --min-similarity 0.5) were chosen on one kidney study "
                 "(two fits of one tissue), where the most similar factor by these settings agreed most often with "
                 "the factor found at the same places. They are a starting point, not a rule.")


class CompareError(ValueError):
    """A problem the user can fix; str(e) is one sentence."""


def _note(fmt, *args):
    print("note: " + (fmt % args if args else fmt), file=sys.stderr, flush=True)


# ---------------------------------------------------------------- one side

@dataclass
class Model:
    """One side of a comparison: a model with its gene x factor table (int columns), names and colours.

    dataset: the Dataset's name (its Catalog folder); sample: the Sample (a single-Sample Catalog: the Dataset's
    name, as cartoagent writes it); panel: the Dataset's genes (a set) or None when not read."""
    model: str
    matrix: "pd.DataFrame"
    names: dict = field(default_factory=dict)
    colors: dict = field(default_factory=dict)
    dataset: str = ""
    sample: str | None = None
    panel: set | None = None
    names_key: str | None = None

    @property
    def label(self):
        return ":".join([p for p in (self.dataset, self.sample if self.sample != self.dataset else None) if p]
                        + [self.model])

    @property
    def layer(self):
        return self.model

    @property
    def ks(self):
        return [int(k) for k in self.matrix.columns]


def clean_matrix(mat, what="the model"):
    """The gene x factor table with integer factor columns only, numbers (empty = 0), gene names as text and
    repeated gene rows summed."""
    keep = [c for c in mat.columns if isinstance(c, (int, np.integer))]
    if not keep:
        raise CompareError(f"The gene table of {what} has no factor columns named 0, 1, 2, ...")
    mat = mat[keep].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mat.index = mat.index.astype(str)
    return mat.groupby(level=0).sum()


def split_side(spec):
    """'ADDRESS:MODEL' or 'ID:MODEL' -> (dataset, model). The model is after the last ':'."""
    s = str(spec or "").strip()
    head, sep, model = s.rpartition(":")
    if not sep or not head or not model or "/" in model:
        raise CompareError(f"'{s}' does not name a model: write it as <Catalog address or CartoStore id>:<model>, "
                           "for example s3://bucket/path/catalog.yaml:MODEL.")
    return head, model


def load_side(catalog, model, want_panel=False, warn=_note):
    """The Model of `model` in a Catalog (bookmark_file.load_catalog): the gene table (`model`, else `post`),
    names (alias, else alias_ai) and colours (rgb). want_panel: also the Dataset's gene panel."""
    from cartoagent_lite import dotplot as dp
    entry = catalog.factor(model)
    key = next((k for k in dp.COUNT_KEYS if entry.get(k)), None)
    if key is None:
        raise CompareError(f"Model {model} publishes no gene-by-factor table (no `model` or `post` entry in the "
                           "Catalog), so it cannot be compared here.")
    raw = pd.DataFrame(catalog.table(entry[key]))
    mat = clean_matrix(dp.counts_frame(raw, catalog.link(entry[key])), model)
    nkey = next((k for k in dp.NAME_KEYS if entry.get(k)), None)
    names = dp._alias_names(catalog.table(entry[nkey])) if nkey else {}
    colours = dp._rgb_colours(catalog.table(entry["rgb"])) if entry.get("rgb") else {}
    panel = None
    if want_panel:
        from cartoagent_lite import datasets as ds
        try:
            panel = set(ds.gene_counts(catalog.address, catalog.data, catalog.fetcher))
        except ds.DatasetsError as e:
            warn("%s: no gene panel (%s); 'panel' uses the model's genes", catalog.address.catalog_id, e)
    cid = catalog.address.catalog_id
    return Model(model=str(model), matrix=mat, names=names, colors=colours, dataset=cid, sample=cid, panel=panel,
                 names_key=nkey)


# ---------------------------------------------------------------- genes, distributions, similarity

def read_gene_file(path):
    p = Path(path)
    if not p.exists():
        raise CompareError(f"The gene list {path} was not found.")
    genes = []
    for line in p.read_text().splitlines():
        tok = line.strip().split("\t")[0].split(",")[0].strip()
        if tok and not tok.startswith("#"):
            genes.append(tok)
    if genes and genes[0].lower() in ("gene", "genes", "feature"):
        genes = genes[1:]
    return genes


def _panel_of(side, warn=_note):
    panel = getattr(side, "panel", None)
    if panel is None:
        warn("%s: no spatial gene panel found; 'panel' falls back to the matrix genes", side.label)
        return set(side.matrix.index)
    return set(panel)


def select_genes(a, b, how="shared", panel=None, warn=_note):
    """Sorted genes used for the comparison (module doc, step 1) and notes. panel(side) -> set of genes (default:
    the side's `panel`)."""
    panel = panel or (lambda s: _panel_of(s, warn))
    ga, gb = set(a.matrix.index), set(b.matrix.index)
    shared = ga & gb
    notes = {"genes_a": len(ga), "genes_b": len(gb), "shared": len(shared)}
    if how == "shared":
        genes = shared
    elif how == "panel":
        genes = shared & panel(a) & panel(b)
        notes["panel"] = len(genes)
    else:
        want = read_gene_file(how)
        genes = shared & set(want)
        notes["file"] = str(how)
        notes["file_genes"] = len(want)
        miss = [g for g in want if g not in shared]
        if miss:
            warn("%d of %d genes in %s are not in both models (e.g. %s)", len(miss), len(want), how,
                 ", ".join(miss[:5]))
    genes = sorted(genes)
    if genes:
        ta = a.matrix.loc[genes].sum(axis=1)
        tb = b.matrix.loc[genes].sum(axis=1)
        zero = [g for g in genes if ta[g] <= 0 or tb[g] <= 0]
        if zero:
            notes["dropped_zero"] = len(zero)
            genes = [g for g in genes if g not in set(zero)]
    if len(genes) < MIN_GENES:
        raise CompareError(f"only {len(genes)} genes to compare {a.label} and {b.label} ({notes}); check --genes")
    notes["used"] = len(genes)
    return genes, notes


def distributions(mat, genes):
    """genes x K matrix of per-factor gene distributions p_k(g) over `genes`. A factor with no mass over these
    genes is an all-zero column (its similarity is NaN)."""
    m = mat.loc[genes].to_numpy(dtype=float)
    tot = m.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(tot > 0, m / np.where(tot > 0, tot, 1.0), 0.0)


def transform(p, how="none"):
    """Transform a genes x K distribution matrix (module doc, step 3)."""
    if how not in TRANSFORMS:
        raise CompareError(f"unknown transform '{how}' ({', '.join(TRANSFORMS)})")
    eps = 0.1 / max(p.shape[0], 1)
    if how == "none":
        return p
    if how == "sqrt":
        return np.sqrt(p)
    lp = np.log(p + eps)
    if how == "log":
        return lp
    if how == "clr":
        return lp - lp.mean(axis=0, keepdims=True)
    return lp - np.log(p.mean(axis=1, keepdims=True) + eps)     # enrich


def _rank_cols(x):
    """Column-wise average ranks (for spearman)."""
    return pd.DataFrame(x).rank(axis=0).to_numpy()


def similarity(xa, xb, metric="cosine"):
    """K_a x K_b similarity between the columns of two genes x K matrices."""
    if metric not in METRICS:
        raise CompareError(f"unknown metric '{metric}' ({', '.join(METRICS)})")
    a, b = np.asarray(xa, dtype=float), np.asarray(xb, dtype=float)
    if metric == "spearman":
        a, b = _rank_cols(a), _rank_cols(b)
    if metric in ("pearson", "spearman"):
        a = a - a.mean(axis=0, keepdims=True)
        b = b - b.mean(axis=0, keepdims=True)
    na, nb = np.linalg.norm(a, axis=0), np.linalg.norm(b, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        s = (a.T @ b) / np.outer(na, nb)
    s[~np.isfinite(s)] = np.nan
    return s


def ranks(sim):
    """(rank_in_a, rank_in_b): rank of each cell within its row / its column (1 = most similar)."""
    s = pd.DataFrame(np.nan_to_num(sim, nan=-np.inf))
    ra = s.rank(axis=1, ascending=False, method="min").to_numpy().astype(int)
    rb = s.rank(axis=0, ascending=False, method="min").to_numpy().astype(int)
    return ra, rb


def top_genes(p, genes, n=5):
    """{column index: [genes]}: top genes per factor by p_k(g) * log2(p_k(g) / mean_k p(g)) (weight x
    specificity), from the untransformed distributions."""
    eps = 0.1 / max(p.shape[0], 1)
    score = p * np.log2((p + eps) / (p.mean(axis=1, keepdims=True) + eps))
    out = {}
    for j in range(p.shape[1]):
        idx = np.argsort(-score[:, j])[:n]
        out[j] = [genes[i] for i in idx if score[i, j] > 0]
    return out


# ---------------------------------------------------------------- one-to-one matching and the order of the matrix

def _assign_min(cost):
    """Rows -> columns of a cost matrix with rows <= columns, least total cost (the Hungarian method with
    potentials, O(n^2 m)). Returns col[i] for each row i."""
    n, m = cost.shape
    u, v = np.zeros(n + 1), np.zeros(m + 1)
    p = np.zeros(m + 1, dtype=int)          # p[j]: the row (1-based) given column j; 0 = none
    way = np.zeros(m + 1, dtype=int)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = np.full(m + 1, np.inf)
        used = np.zeros(m + 1, dtype=bool)
        while True:
            used[j0] = True
            i0 = p[j0]
            free = ~used[1:]
            cur = cost[i0 - 1] - u[i0] - v[1:]
            better = free & (cur < minv[1:])
            minv[1:][better] = cur[better]
            way[1:][better] = j0
            cand = np.where(free, minv[1:], np.inf)
            j1 = int(np.argmin(cand)) + 1
            delta = cand[j1 - 1]
            u[p[used]] += delta
            v[used] -= delta
            minv[1:][free] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while j0:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
    col = np.full(n, -1, dtype=int)
    for j in range(1, m + 1):
        if p[j]:
            col[p[j] - 1] = j - 1
    return col


def one_to_one(sim):
    """[(i, j)] pairing rows and columns with the largest summed similarity (min(rows, cols) pairs, by row);
    NaN counts as -1. numpy; equal to scipy's linear_sum_assignment unless two pairings tie."""
    s = np.nan_to_num(np.asarray(sim, dtype=float), nan=-1.0)
    if s.size == 0:
        return []
    if s.shape[0] <= s.shape[1]:
        col = _assign_min(-s)
        return [(i, int(col[i])) for i in range(s.shape[0])]
    row = _assign_min(-s.T)
    return sorted((int(row[j]), j) for j in range(s.shape[1]))


def _average_linkage(d):
    """Merges [(a, b)] of average-linkage clustering of a distance matrix; clusters are numbered as scipy does
    (leaves 0..n-1, the k-th merge n+k)."""
    n = d.shape[0]
    dist = d.astype(float).copy()
    np.fill_diagonal(dist, np.inf)
    ids, size, merges = list(range(n)), [1] * n, []
    active = np.ones(n, dtype=bool)
    for step in range(n - 1):
        sub = np.where(active[:, None] & active[None, :], dist, np.inf)
        i, j = divmod(int(np.argmin(sub)), n)
        i, j = min(i, j), max(i, j)
        merges.append((ids[i], ids[j]))
        ni, nj = size[i], size[j]
        new = (dist[i] * ni + dist[j] * nj) / (ni + nj)
        dist[i, :], dist[:, i] = new, new
        dist[i, i] = np.inf
        active[j] = False
        dist[j, :], dist[:, j] = np.inf, np.inf
        ids[i], size[i] = n + step, ni + nj
    return merges


def cluster_order(mat):
    """Row order of a matrix by average-linkage clustering of its rows (euclidean distance), with the leaves of
    every merge turned so that the sum of distances between neighbouring rows is least (optimal leaf ordering).
    numpy; n <= 2 or no distances: as is."""
    x = np.nan_to_num(np.asarray(mat, dtype=float))
    n = x.shape[0]
    if n <= 2:
        return np.arange(n)
    sq = (x * x).sum(axis=1)
    d = np.sqrt(np.maximum(sq[:, None] + sq[None, :] - 2 * x @ x.T, 0.0))
    np.fill_diagonal(d, 0.0)
    if not np.isfinite(d).all() or d.max() == 0:
        return np.arange(n)
    merges = _average_linkage(d)
    # optimal leaf ordering: for each cluster, best[(l, r)] = least cost of an order that starts at l and ends at r
    leaves = {i: [i] for i in range(n)}
    cost = {i: np.zeros((1, 1)) for i in range(n)}
    back = {}
    for k, (a, b) in enumerate(merges):
        c = n + k
        la, lb = leaves[a], leaves[b]
        ca, cb = cost[a], cost[b]
        dab = d[np.ix_(la, lb)]
        # A from l to m, the step m -> q, B from q to r: least over m, q
        t = ca[:, :, None] + dab[None, :, :]              # l, m, q
        t_arg = t.argmin(axis=1)                          # l, q -> m
        t_min = t.min(axis=1)
        u = t_min[:, :, None] + cb[None, :, :]            # l, q, r
        u_arg = u.argmin(axis=1)                          # l, r -> q
        u_min = u.min(axis=1)                             # l (in A), r (in B)
        na, nb = len(la), len(lb)
        full = np.full((na + nb, na + nb), np.inf)
        full[:na, na:] = u_min
        full[na:, :na] = u_min.T
        leaves[c], cost[c] = la + lb, full
        back[c] = (a, b, t_arg, u_arg)
    root = n + len(merges) - 1

    def unfold(c, li, ri):
        """Leaves of cluster c in order from its li-th leaf to its ri-th leaf (indices into leaves[c])."""
        if c < n:
            return [c]
        a, b, t_arg, u_arg = back[c]
        na = len(leaves[a])
        if li >= na:                                      # the order runs B -> A: unfold A -> B and turn it round
            return unfold(c, ri, li)[::-1]
        r = ri - na
        q = int(u_arg[li, r])
        m = int(t_arg[li, q])
        return unfold(a, li, m) + unfold(b, q, r)

    full = cost[root]
    li, ri = divmod(int(np.argmin(full)), full.shape[0])
    if li > ri:
        li, ri = ri, li
    return np.array(unfold(root, li, ri))


def heatmap_order(sim, pairs, order=None):
    """(row order, column order) putting matched pairs on the diagonal. Rows: `order` of the similarity profiles
    (default cluster_order); columns: each row's partner in row order, unmatched columns right after the column of
    their most similar row."""
    order = order or cluster_order
    s = np.nan_to_num(sim, nan=0.0)
    rows = list(order(s))
    pos = {r: i for i, r in enumerate(rows)}
    partner = {j: i for i, j in pairs}
    keys = []
    for j in range(s.shape[1]):
        if j in partner:
            keys.append((pos[partner[j]], 0, 0.0, j))
        else:
            best = int(np.argmax(s[:, j]))
            keys.append((pos[best], 1, -s[best, j], j))
    cols = [k[-1] for k in sorted(keys)]
    return rows, cols


# ---------------------------------------------------------------- the tables

def compare(a, b, genes="shared", metric=DEFAULT_METRIC, how=DEFAULT_TRANSFORM, n_top=DEFAULT_TOP_GENES,
            min_similarity=DEFAULT_MIN_SIMILARITY, match=None, order=None, panel=None, warn=_note):
    """Similarity of every factor pair. Returns (pairs DataFrame, matched DataFrame, info dict).

    a, b: sides with label, model (layer), dataset, sample, matrix (genes x int K), names, colors. match(sim) ->
    [(i, j)] (default one_to_one); order(matrix) -> row order (default cluster_order); panel(side) -> genes on the
    side's panel. Matched-table status: matched, weak (below min_similarity: forced by the one-to-one rule, not a
    correspondence), unmatched_a / unmatched_b (left over from the larger model, with their most similar
    partner)."""
    match = match or one_to_one
    gl, gnotes = select_genes(a, b, genes, panel=panel, warn=warn)
    pa, pb = distributions(a.matrix, gl), distributions(b.matrix, gl)
    sim = similarity(transform(pa, how), transform(pb, how), metric)
    ra, rb = ranks(sim)
    ka, kb = a.ks, b.ks
    I, J = np.meshgrid(np.arange(len(ka)), np.arange(len(kb)), indexing="ij")
    I, J = I.ravel(), J.ravel()
    pairs = pd.DataFrame({
        "K_a": [ka[i] for i in I], "name_a": [a.names.get(ka[i], str(ka[i])) for i in I],
        "K_b": [kb[j] for j in J], "name_b": [b.names.get(kb[j], str(kb[j])) for j in J],
        "similarity": sim[I, J], "rank_in_a": ra[I, J], "rank_in_b": rb[I, J]})
    pairs["mutual_best"] = (pairs.rank_in_a == 1) & (pairs.rank_in_b == 1)
    pairs["color_a"] = [a.colors.get(ka[i], MISSING_HEX) for i in I]
    pairs["color_b"] = [b.colors.get(kb[j], MISSING_HEX) for j in J]
    pairs["model_a"], pairs["model_b"] = a.label, b.label
    pairs["dataset_a"], pairs["sample_a"], pairs["layer_a"] = a.dataset, a.sample, a.layer
    pairs["dataset_b"], pairs["sample_b"], pairs["layer_b"] = b.dataset, b.sample, b.layer
    pairs["metric"], pairs["transform"], pairs["n_genes"] = metric, how, len(gl)
    pairs = pairs.sort_values(["K_a", "rank_in_a", "K_b"]).reset_index(drop=True)

    tga, tgb = top_genes(pa, gl, n_top), top_genes(pb, gl, n_top)
    matched = match(sim)
    rows = []
    s = np.nan_to_num(sim, nan=-np.inf)

    def second(i, j):
        order_ = [jj for jj in np.argsort(-s[i]) if jj != j]
        return (kb[order_[0]], float(sim[i, order_[0]])) if order_ else (None, np.nan)

    for i, j in matched:
        sb, ss = second(i, j)
        rows.append({"status": "matched", "K_a": ka[i], "K_b": kb[j], "similarity": float(sim[i, j]),
                     "rank_in_a": int(ra[i, j]), "rank_in_b": int(rb[i, j]), "second_b": sb, "second_sim": ss,
                     "margin": float(sim[i, j]) - ss if np.isfinite(ss) else np.nan, "i": i, "j": j})
    mi, mj = {i for i, _ in matched}, {j for _, j in matched}
    for i in range(len(ka)):
        if i not in mi:
            j = int(np.argmax(s[i]))
            sb, ss = second(i, j)
            rows.append({"status": "unmatched_a", "K_a": ka[i], "K_b": kb[j], "similarity": float(sim[i, j]),
                         "rank_in_a": int(ra[i, j]), "rank_in_b": int(rb[i, j]), "second_b": sb,
                         "second_sim": ss, "margin": float(sim[i, j]) - ss if np.isfinite(ss) else np.nan,
                         "i": i, "j": j})
    for j in range(len(kb)):
        if j not in mj:
            i = int(np.argmax(s[:, j]))
            rows.append({"status": "unmatched_b", "K_a": ka[i], "K_b": kb[j], "similarity": float(sim[i, j]),
                         "rank_in_a": int(ra[i, j]), "rank_in_b": int(rb[i, j]), "second_b": None,
                         "second_sim": np.nan, "margin": np.nan, "i": i, "j": j})
    m = pd.DataFrame(rows)
    m.loc[(m.status == "matched") & ~(m.similarity >= min_similarity), "status"] = "weak"
    m["name_a"] = [a.names.get(k, str(k)) for k in m.K_a]
    m["name_b"] = [b.names.get(k, str(k)) for k in m.K_b]
    m["mutual_best"] = (m.rank_in_a == 1) & (m.rank_in_b == 1)
    m["top_genes_a"] = [",".join(tga[i]) for i in m.i]
    m["top_genes_b"] = [",".join(tgb[j]) for j in m.j]
    m["shared_top_genes"] = [",".join(g for g in tga[i] if g in set(tgb[j])) for i, j in zip(m.i, m.j)]
    m["model_a"], m["model_b"] = a.label, b.label
    m = m.drop(columns=["i", "j"])
    m["_o"] = m.status.map({"matched": 0, "weak": 1, "unmatched_a": 2, "unmatched_b": 3})
    m = m.sort_values(["_o", "similarity"], ascending=[True, False]).drop(columns="_o")
    m = m[MATCH_COLS + ["model_a", "model_b"]].reset_index(drop=True)
    rows_o, cols_o = heatmap_order(sim, matched, order)
    info = {"genes": gnotes, "metric": metric, "transform": how, "n_a": len(ka), "n_b": len(kb),
            "n_matched": int((m.status == "matched").sum()), "n_weak": int((m.status == "weak").sum()),
            "min_similarity": min_similarity, "n_mutual_best": int(pairs.mutual_best.sum()),
            "order_a": [ka[i] for i in rows_o], "order_b": [kb[j] for j in cols_o],
            "genes_used": gl}
    return pairs, m, info


# ---------------------------------------------------------------- agreement in space

def spatial_crosstab(a, b, df, col_a="a", col_b="b", pvalue=None, coverage=None):
    """Crosstab rows (the layout of crosstab.py) of model A x model B on a molecule table that holds both models'
    labels (columns <col_a>_K1 .. and <col_b>_K1 ..), per roi. layer_a / layer_b are the model labels;
    both_coverage = `coverage`. pvalue(g, col_a, col_b) -> a table K_a K_b log10p of one region, or None (the test
    is punkst's; the installed command passes it)."""
    from cartoagent_lite import crosstab as X
    ka, kb = a.ks, b.ks
    na, nb = max(ka) + 1, max(kb) + 1
    out = []
    for roi, g in df.groupby("roi", sort=False):
        J = X.joint_matrix(g, col_a, col_b, na, nb)
        t = X.block(J, roi, a.label, b.label, lambda k: a.names.get(int(k), str(k)),
                    lambda k: b.names.get(int(k), str(k)), np.nan if coverage is None else float(coverage),
                    {"sample": f"{a.sample}|{b.sample}", "dataset": f"{a.dataset}|{b.dataset}"})
        if pvalue is not None:
            pdt = pvalue(g, col_a, col_b)
            if pdt is not None and len(pdt):
                key = pd.MultiIndex.from_arrays([t.K_a, t.K_b])
                pk = pd.MultiIndex.from_arrays([pdt.K_a.astype(int), pdt.K_b.astype(int)])
                t["log10p"] = pd.Series(pdt["log10p"].to_numpy(), index=pk).reindex(key).to_numpy()
        out.append(t)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=X.CROSSTAB_COLS)


def add_spatial(pairs, matched, ct):
    """The pairs and matched tables with the columns of the agreement in space, summed over the regions of the
    crosstab `ct`: spatial_joint, spatial_frac_of_a, spatial_frac_of_b, spatial_log2oe, spatial_mass_a,
    spatial_mass_b; on the matched table also spatial_best_b, spatial_best_frac_of_a, spatial_agrees and
    empty_factor."""
    from cartoagent_lite import crosstab as X
    j = ct.groupby(["K_a", "K_b"])["joint"].sum()
    J = j.unstack(fill_value=0.0)
    rs, cs, tot = J.sum(axis=1), J.sum(axis=0), J.to_numpy().sum()
    long = J.stack().rename("spatial_joint").reset_index()
    long["spatial_frac_of_a"] = long.spatial_joint / long.K_a.map(rs).replace(0, np.nan)
    long["spatial_frac_of_b"] = long.spatial_joint / long.K_b.map(cs).replace(0, np.nan)
    exp = long.K_a.map(rs) * long.K_b.map(cs) / tot if tot > 0 else 0.0
    long["spatial_log2oe"] = np.log2((long.spatial_joint + X.PSEUDO) / (exp + X.PSEUDO))
    cols = ["spatial_joint", "spatial_frac_of_a", "spatial_frac_of_b", "spatial_log2oe"]
    out = []
    for t in (pairs, matched):
        t = t.merge(long, on=["K_a", "K_b"], how="left")
        # a pair absent from the crosstab (a factor with no mass here) shares 0: write 0, not an empty cell;
        # spatial_mass_a/_b (the factor's mass) = 0 marks such empty factors
        t[cols] = t[cols].fillna(0.0)
        t["spatial_mass_a"] = t.K_a.map(rs).fillna(0.0)
        t["spatial_mass_b"] = t.K_b.map(cs).fillna(0.0)
        out.append(t)
    # the factor of B that shares most of each A factor's mass, for the matched table
    best = long[long.spatial_joint > 0].sort_values("spatial_frac_of_a", ascending=False) \
        .drop_duplicates("K_a").set_index("K_a")
    m = out[1]
    m["spatial_best_b"] = m.K_a.map(best["K_b"])
    m["spatial_best_frac_of_a"] = m.K_a.map(best["spatial_frac_of_a"]).fillna(0.0)
    m["spatial_agrees"] = m.spatial_best_b == m.K_b
    m["empty_factor"] = (m.spatial_mass_a <= 0) | (m.spatial_mass_b <= 0)
    return out[0], m


def spatial_agreement(matched):
    """How often the gene-profile match is also the factor that shares most molecules, for the pairs of status
    `matched` (empty factors left out): {n_matched, n_agree, mass_share_agree}, mass_share_agree being the share
    of all A mass carried by the agreeing pairs."""
    m = matched[matched.status == "matched"]
    if "empty_factor" in m:
        m = m[~m["empty_factor"].astype(bool)]
    total = float(matched.drop_duplicates("K_a").loc[lambda d: d.K_a >= 0, "spatial_mass_a"].sum()) \
        if "spatial_mass_a" in matched else 0.0
    agree = m[m.spatial_agrees]
    return {"n_matched": int(len(m)), "n_agree": int(len(agree)),
            "mass_share_agree": round(float(agree.spatial_mass_a.sum()) / total, 4) if total > 0 else None}


def spatial_caption(a_label, b_label, agr, regions, counts, names_note=None):
    """The caption of the heatmap of the agreement in space, plain text."""
    text = (f"Where the factors of {a_label} (rows) and {b_label} (columns) lie on the same molecules, in "
            f"{len(regions)} region{'s' if len(regions) != 1 else ''} ({', '.join(regions)}; {counts:,.0f} "
            "molecules). Each cell is the share of the row factor's mass that lies on molecules of the column "
            "factor (x 100, shown from 10), each molecule shared among its up to three most probable factors of "
            "each model by their probabilities. Boxes mark the one-to-one pairs with the largest summed share; rows "
            "are ordered by average-linkage clustering, each column sits under its boxed row. The strips show each "
            "factor's colour in its model."
            + (f" Of the {agr['n_matched']} pairs matched by gene profile, {agr['n_agree']} are also the pair that "
               f"shares most molecules" + (f" ({100 * agr['mass_share_agree']:.0f} % of A's mass)"
                                           if agr.get("mass_share_agree") is not None else "") + "."
               if agr and agr["n_matched"] else "")
            + " Shares describe these regions of one Sample; they are not tests.")
    if names_note:
        text += " " + names_note
    return text


# ---------------------------------------------------------------- the heatmap

def pairs_matrix(pairs, value="similarity"):
    """(values K_a x K_b DataFrame, names_a, names_b, colours_a, colours_b, (label_a, label_b)) of a pairs table."""
    if value not in pairs.columns:
        raise CompareError(f"The table has no column '{value}'.")
    d = pairs.copy()
    d["K_a"], d["K_b"] = d["K_a"].astype(int), d["K_b"].astype(int)
    m = d.pivot_table(index="K_a", columns="K_b", values=value, aggfunc="first")
    na = dict(zip(d.K_a, d.name_a.astype(str)))
    nb = dict(zip(d.K_b, d.name_b.astype(str)))
    ca = dict(zip(d.K_a, d["color_a"])) if "color_a" in d.columns else {}
    cb = dict(zip(d.K_b, d["color_b"])) if "color_b" in d.columns else {}
    first = lambda c, default: (str(d[c].iloc[0]) if c in d.columns else default)   # noqa: E731
    return m, na, nb, ca, cb, (first("model_a", "A"), first("model_b", "B"))


def draw_heatmap(pairs, prefix, label_mode="K:name", font_size=FONT_SIZE, cell_mm=CELL_MM, dpi=300, match=None,
                 order=None, value="similarity", value_title=None):
    """The similarity heatmap of a pairs table: model A in rows, model B in columns, matched pairs on the diagonal
    and boxed, values x100 in the cells (up to ANNOT_MAX_CELLS cells), the factors' colours beside their labels. No
    title and no caption text in the figure. value: the column drawn (default similarity; spatial_frac_of_a
    for the agreement in space), value_title the word above the colour bar. Writes <prefix>.png and .pdf; returns
    (paths, info)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    from cartoagent_lite import figstyle as fs
    fs.style(font_size)
    match = match or one_to_one
    m, na, nb, ca, cb, (la, lb) = pairs_matrix(pairs, value)
    val = m.to_numpy(dtype=float)
    matched = match(val)
    ro, co = heatmap_order(val, matched, order)
    rk, ck = [int(m.index[i]) for i in ro], [int(m.columns[j]) for j in co]
    v = val[np.ix_(ro, co)]
    rl = [fs.label_text(k, na.get(k), label_mode) for k in rk]
    cl = [fs.label_text(k, nb.get(k), label_mode) for k in ck]
    finite = v[np.isfinite(v)]
    neg = bool(finite.size and finite.min() < 0)
    vmin, vmax = (-1.0 if neg else 0.0), 1.0
    cmap = fs.cmap(fs.DIV_CMAP if neg else "Blues")
    char = 0.5 * font_size * 0.3528 * 1.05                       # mm per character, roughly
    lab_w = max([len(s) for s in rl] + [4]) * char + 2
    lab_h = max([len(s) for s in cl] + [4]) * char + 2
    strip, gap = 1.6, 0.6
    mw, mh = len(ck) * cell_mm, len(rk) * cell_mm
    W = lab_w + strip + gap + mw + 4 + 26
    H = 6 + mh + gap + strip + lab_h + 2
    fig = plt.figure(figsize=fs.mm(W, H))

    def axes(x, y, w, h):
        return fig.add_axes([x / W, y / H, w / W, h / H])

    x0, y0 = lab_w + strip + gap, 6
    ax = axes(x0, y0, mw, mh)
    rs = axes(x0 - strip - gap, y0, strip, mh)
    cs = axes(x0, y0 + mh + gap, mw, strip)
    im = ax.imshow(np.ma.masked_invalid(v), cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto",
                   extent=(0, len(ck), len(rk), 0), interpolation="none")
    rpos, cpos = {r: i for i, r in enumerate(ro)}, {c: j for j, c in enumerate(co)}
    for i, j in matched:
        ax.add_patch(Rectangle((cpos[j], rpos[i]), 1, 1, fill=False, ec=fs.INK, lw=0.5))
    if v.size <= ANNOT_MAX_CELLS:
        small = max(font_size - 1.5, 4)
        for i in range(v.shape[0]):
            for j in range(v.shape[1]):
                if np.isfinite(v[i, j]) and abs(v[i, j]) >= 0.1:
                    rgba = cmap(im.norm(v[i, j]))
                    dark = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2] < 0.5
                    ax.text(j + 0.5, i + 0.5, f"{100 * v[i, j]:.0f}", ha="center", va="center", fontsize=small,
                            color="white" if dark else fs.INK)
    for k, c in enumerate(ca.get(x, MISSING_HEX) for x in rk):
        rs.add_patch(Rectangle((0, k), 1, 1, color=c, lw=0))
    for k, c in enumerate(cb.get(x, MISSING_HEX) for x in ck):
        cs.add_patch(Rectangle((k, 0), 1, 1, color=c, lw=0))
    rs.set_xlim(0, 1)
    rs.set_ylim(len(rk), 0)
    cs.set_xlim(0, len(ck))
    cs.set_ylim(0, 1)
    rs.set_yticks(np.arange(len(rl)) + 0.5, rl)
    rs.set_xticks([])
    rs.tick_params(axis="y", length=0, pad=1.5)
    cs.set_xticks(np.arange(len(cl)) + 0.5, cl, rotation=90)
    cs.set_yticks([])
    cs.xaxis.tick_top()
    cs.tick_params(axis="x", length=0, pad=1.5)
    for a_ in (ax, rs, cs):
        for sp in a_.spines.values():
            sp.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    rs.set_ylabel(la, labelpad=2)
    ax.set_xlabel(lb, labelpad=3)
    metric = value_title or (str(pairs["metric"].iloc[0]) if "metric" in pairs.columns else "similarity")
    h = min(16.0, max(8.0, len(rk) * cell_mm * 0.6))
    cax = axes(x0 + mw + 4, y0 + mh - h, 1.8, h)
    cbar = fig.colorbar(im, cax=cax)
    cbar.outline.set_linewidth(0.4)
    cbar.ax.tick_params(width=0.4, length=1.5)
    cax.set_title(metric, loc="left", fontsize=max(font_size - 0.5, 5), fontweight="normal", pad=3)
    paths = fs.save_figure(fig, str(prefix), dpi=dpi, formats=("png", "pdf"))
    info = {"rows": rk, "cols": ck, "matched": [[int(m.index[i]), int(m.columns[j])] for i, j in matched],
            "vmin": vmin, "vmax": vmax, "width_mm": round(W, 1), "height_mm": round(H, 1)}
    return paths, info


def caption(a_label, b_label, info, pairs, matched, names_note=None):
    """The caption of the heatmap, plain text."""
    g = info["genes"]
    rule = {"shared": "the genes of both models' tables", "panel": "the genes of both tables that are on both gene "
            "panels"}.get(info.get("gene_rule", "shared"), f"the genes of the file {info.get('gene_rule')} that "
                                                             "both tables have")
    n_m = int((matched.status == "matched").sum())
    n_w = int((matched.status == "weak").sum())
    text = (f"Similarity of the factors of {a_label} (rows) and {b_label} (columns). Each cell is the "
            f"{info['metric']} similarity of the two factors' gene distributions (transform {info['transform']}) "
            f"over {g['used']} genes: {rule}, without genes that have no count in either model. "
            "Boxes mark the one-to-one pairs with the largest summed similarity; numbers are similarities x 100 "
            "(shown from 10). Rows are ordered by average-linkage clustering of their similarities; each column sits "
            "under its matched row, and a column without a match sits next to its most similar row. The strips "
            f"show each factor's colour in its model. {n_m} pairs reach the similarity "
            f"{info['min_similarity']:g} and {n_w} pairs are below it (a pair below it is forced by the one-to-one "
            f"rule, not a correspondence); {info['n_mutual_best']} pairs are each other's best. Similarities "
            "describe; they are not tests.")
    if names_note:
        text += " " + names_note
    return text


def settings_text(args_like, info, a, b, order_name="numpy average linkage with optimal leaf ordering",
                  match_name="numpy one-to-one assignment (largest summed similarity)", spatial=None):
    """The settings file: the values used, one per line, and where the defaults came from."""
    g = info["genes"]
    lines = [
        f"model A: {a.label} ({len(a.ks)} factors, {g['genes_a']} genes in its table)",
        f"model B: {b.label} ({len(b.ks)} factors, {g['genes_b']} genes in its table)",
        f"genes: {args_like['genes']} ({g['used']} used; {g['shared']} in both tables"
        + (f"; {g['dropped_zero']} left out with no count in one model" if g.get("dropped_zero") else "") + ")",
        f"metric: {info['metric']}",
        f"transform: {info['transform']}",
        f"min similarity (below it a one-to-one pair is weak): {info['min_similarity']:g}",
        f"top genes per factor in the matched table: {args_like['top_genes']}",
        f"one-to-one matching: {match_name}",
        f"row order of the heatmap: {order_name}",
    ]
    if spatial:
        lines += [f"agreement in space: {ln}" for ln in spatial]
    lines += [
        "",
        DEFAULTS_NOTE,
        "Similarities describe; they are not tests. "
        + ("The molecules of the regions were read with punkst." if spatial else
           "No punkst was run: only the published model tables were read."),
    ]
    return "\n".join(lines) + "\n"


def write_results(pairs, matched, info, a, b, out_dir, name, args_like, draw=True, label_mode="K:name",
                  font_size=FONT_SIZE, cell_mm=CELL_MM, dpi=300, spatial=None):
    """Write the result files into out_dir; returns their paths in order. spatial: {crosstab, agreement, regions,
    molecules, lines} of the agreement in space (its crosstab table, a second heatmap with its caption, and its
    lines in the settings file)."""
    from cartoagent_lite.tables import write_tsv
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = [str(write_tsv(pairs, out / f"{name}.compare-models.tsv")),
             str(write_tsv(matched, out / f"{name}.compare-models.matched.tsv"))]
    if draw:
        figs, _ = draw_heatmap(pairs, out / f"{name}.similarity", label_mode=label_mode, font_size=font_size,
                               cell_mm=cell_mm, dpi=dpi)
        paths += figs
        notes = []
        for side in (a, b):
            if getattr(side, "names_key", None) == "alias_ai":
                notes.append(side.label)
        names_note = (f"The names of {' and '.join(notes)} come from the Dataset's alias_ai table: written by an AI, "
                      "not reviewed (draft names).") if notes else None
        cap = out / f"{name}.similarity.caption.md"
        cap.write_text(caption(a.label, b.label, dict(info, gene_rule=args_like["genes"]), pairs, matched,
                               names_note) + "\n", encoding="utf-8")
        paths.append(str(cap))
        if spatial:
            figs, _ = draw_heatmap(pairs, out / f"{name}.spatial", label_mode=label_mode, font_size=font_size,
                                   cell_mm=cell_mm, dpi=dpi, value="spatial_frac_of_a", value_title="share of row")
            cap = out / f"{name}.spatial.caption.md"
            cap.write_text(spatial_caption(a.label, b.label, spatial["agreement"], spatial["regions"],
                                           spatial["molecules"], names_note) + "\n", encoding="utf-8")
            paths += figs + [str(cap)]
    if spatial:
        paths.insert(2, str(write_tsv(spatial["crosstab"], out / f"{name}.spatial.crosstab.tsv")))
    st = out / f"{name}.settings.txt"
    st.write_text(settings_text(args_like, info, a, b, spatial=(spatial or {}).get("lines")), encoding="utf-8")
    paths.append(str(st))
    return paths


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="compare_models.py",
        description="Which factors of model A match those of model B: the similarity of their gene distributions, "
                    "from the model tables a Dataset publishes (no punkst). Writes the table of every pair, the "
                    "one-to-one pairs, a heatmap with its caption file and a settings file.")
    p.add_argument("--a", required=True, metavar="DATASET:MODEL",
                   help="model A (rows): <Catalog address or CartoStore id>:<model>, for example "
                        "s3://bucket/path/catalog.yaml:MODEL")
    p.add_argument("--b", required=True, metavar="DATASET:MODEL",
                   help="model B (columns), of the same Dataset or another one")
    p.add_argument("--catalog-dir-a", metavar="DIR", help="read A's Dataset from a local copy of its folder")
    p.add_argument("--catalog-dir-b", metavar="DIR", help="read B's Dataset from a local copy of its folder")
    p.add_argument("--genes", default="shared", metavar="shared|panel|FILE",
                   help="genes compared: shared (in both tables; default), panel (shared and on both gene panels: "
                        "use it across platforms), or a file with one gene per line")
    p.add_argument("--metric", choices=METRICS, default=DEFAULT_METRIC,
                   help=f"similarity of the gene distributions (default {DEFAULT_METRIC})")
    p.add_argument("--transform", choices=TRANSFORMS, default=DEFAULT_TRANSFORM,
                   help=f"applied to the distributions first (default {DEFAULT_TRANSFORM})")
    p.add_argument("--min-similarity", type=float, default=DEFAULT_MIN_SIMILARITY,
                   help="one-to-one pairs below this are 'weak' (default %(default)s; chosen on one kidney study)")
    p.add_argument("--top-genes", type=int, default=DEFAULT_TOP_GENES,
                   help=f"top genes per factor in the matched table (default {DEFAULT_TOP_GENES})")
    g = p.add_argument_group("agreement in space (two models of one Dataset, both decoded per pixel; needs punkst)")
    g.add_argument("--spatial", action="store_true",
                   help="also read the molecules inside --rois / --box with both models' labels and say where the "
                        "factors of the two models lie on the same molecules")
    g.add_argument("--rois", nargs="+", default=[], metavar="FILE",
                   help="ROI files (CartoScope GeoJSON, µm) for --spatial; every ROI is one region")
    g.add_argument("--box", action="append", default=[], metavar="NAME=xmin,ymin,xmax,ymax",
                   help="a box in µm as one more region for --spatial (repeatable)")
    g.add_argument("--allow-partial-labels", action="store_true",
                   help="go on when most molecules of a region came back without a label (say so in the report)")
    g.add_argument("--work", default="work", metavar="DIR", help="the working folder (default work)")
    g.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                                                    "download, PATH, else the release build is downloaded)")
    p.add_argument("--no-plot", action="store_true", help="no heatmap")
    p.add_argument("--label-mode", choices=("K", "name", "K:name"), default="K:name",
                   help="factor labels on the heatmap (default K:name)")
    p.add_argument("--font-size", type=float, default=FONT_SIZE, help=f"font size in pt (default {FONT_SIZE})")
    p.add_argument("--cell-mm", type=float, default=CELL_MM, help=f"heatmap cell size in mm (default {CELL_MM})")
    p.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--out-dir", default="results/compare-models", metavar="DIR",
                   help="the results folder (default results/compare-models)")
    p.add_argument("--name", help="first part of the file names (default <model A>_vs_<model B>)")
    return p


def _safe(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s))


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
    return bf.load_catalog(addr, reading)


def _run(args):
    if args.top_genes < 0 or args.cell_mm <= 0 or args.font_size <= 0:
        raise CompareError("--top-genes must be 0 or more, and --cell-mm and --font-size above 0.")
    sides = []
    catalogs = {}
    for spec, cdir in ((args.a, args.catalog_dir_a), (args.b, args.catalog_dir_b)):
        ds, model = split_side(spec)
        key = (ds, cdir)
        if key not in catalogs:
            catalogs[key] = _open(ds, cdir)
        sides.append(load_side(catalogs[key], model, want_panel=args.genes == "panel"))
    a, b = sides
    if (args.rois or args.box) and not args.spatial:
        raise CompareError("--rois and --box are for --spatial; add --spatial or leave them out.")
    if args.spatial:
        if len(catalogs) != 1:
            raise CompareError("--spatial needs two models of one Dataset: the factors of two Datasets do not lie "
                               "on the same molecules.")
        if a.model == b.model:
            raise CompareError("--spatial needs two different models.")
    if a.label == b.label:
        _note("comparing %s with itself", a.label)
    print(f"A = {a.label} ({len(a.ks)} factors, {len(a.matrix)} genes); B = {b.label} ({len(b.ks)} factors, "
          f"{len(b.matrix)} genes)")
    pairs, matched, info = compare(a, b, args.genes, args.metric, args.transform, args.top_genes,
                                   args.min_similarity)
    name = args.name or f"{_safe(a.model)}_vs_{_safe(b.model)}"
    spatial = None
    if args.spatial:
        pairs, matched, spatial = _spatial(args, next(iter(catalogs.values())), a, b, pairs, matched)
    paths = write_results(pairs, matched, info, a, b, args.out_dir, name,
                          {"genes": args.genes, "top_genes": args.top_genes}, draw=not args.no_plot,
                          label_mode=args.label_mode, font_size=args.font_size, cell_mm=args.cell_mm, dpi=args.dpi,
                          spatial=spatial)
    m = matched[matched.status == "matched"]
    med = f"{float(m.similarity.median()):.3f}" if len(m) else "-"
    print(f"{a.label} vs {b.label}: {info['genes']['used']} genes ({args.genes}), {args.metric}/{args.transform}; "
          f"{len(m)} matched pairs (+{info['n_weak']} weak < {args.min_similarity:g}), {info['n_mutual_best']} "
          f"mutual best; median matched similarity {med}")
    for r in m.head(8).itertuples():
        print(f"  {r.K_a}:{r.name_a} <-> {r.K_b}:{r.name_b}  {r.similarity:.3f}"
              + (" (mutual best)" if r.mutual_best else ""))
    if len(m) > 8:
        print(f"  ... {len(m) - 8} more in {paths[1]}")
    if spatial:
        for ln in spatial["lines"]:
            print(f"agreement in space: {ln}")
    for p_ in paths:
        print(p_)
    return 0


def _spatial(args, catalog, a, b, pairs, matched):
    """The agreement in space of the script: (pairs, matched, {crosstab, agreement, regions, molecules, lines})."""
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    try:
        regions = C.plan(args.rois, [C.parse_box(x) for x in args.box])
        binary = pr.require(pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True)),
                            ["export-pmtiles"])
        table = C.molecule_table(binary, catalog, [a.model, b.model], regions, args.work,
                                 allow=args.allow_partial_labels, note=_note, say=lambda m: print(m, flush=True))
    except C.CompositionError as e:
        raise CompareError(str(e)) from None
    for r in table.attrs["empty"]:
        _note("region %s holds no molecule of this Dataset", r)
    ct = spatial_crosstab(a, b, table, col_a=a.model, col_b=b.model, coverage=1.0)
    pairs, matched = add_spatial(pairs, matched, ct)
    agr = spatial_agreement(matched)
    names = [str(r) for r in dict.fromkeys(table["roi"].astype(str))]
    counts = float(table["count"].sum())
    empty = matched[matched["empty_factor"]]
    lines = [f"regions {', '.join(names)}; {counts:,.0f} molecules read with punkst ({binary}), both models' labels "
             "on each molecule",
             "joint mass of a pair of factors = count x P_a x P_b over the up to three most probable factors of each "
             "model (as cartoagent's compare-models --spatial)",
             f"{agr['n_agree']} of {agr['n_matched']} pairs matched by gene profile are also the pair that shares "
             "most molecules" + (f" ({100 * agr['mass_share_agree']:.0f} % of A's mass)"
                                 if agr["mass_share_agree"] is not None else "")]
    if len(empty):
        ea = sorted(int(k) for k in empty.loc[empty.spatial_mass_a <= 0, "K_a"] if k >= 0)
        eb = sorted(int(k) for k in empty.loc[empty.spatial_mass_b <= 0, "K_b"] if k >= 0)
        lines.append(f"factors with no mass in these regions (their pairs are not correspondences): A "
                     f"{ea or '-'}, B {eb or '-'}")
    return pairs, matched, {"crosstab": ct, "agreement": agr, "regions": names, "molecules": counts,
                            "lines": lines}


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: compare_models.py needs the Python packages {', '.join(_MISSING)}; install them with "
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
    except (CompareError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except ValueError as e:      # punkst_run.PunkstError, regions.RegionsError: one sentence each
        if type(e).__name__ not in ("PunkstError", "RegionsError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
