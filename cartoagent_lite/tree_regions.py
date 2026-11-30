# Provenance: ported 2026-10-16 from earlier prototype code by the same author (not distributed): mixture tree / class cut / QC scripts. The consensus
#   mixture, the area-weighted cost-complexity pruning (prune_path), sym_match, class_cut and harmonize are adapted from it; the
#   connectivity-constrained Ward tree (ward_tree) is written here (the prototype used scikit-learn, which cartoagent-lite does not
#   depend on). See PROVENANCE.tsv.
"""tree_regions — tissue regions from a per-section Ward tree on a consensus mixture of the K = k domain-seed fits, harmonized
into slide-wide classes.

Every dataset value comes from the declared profile (--profile NAME|PATH; data/profiles/<name>/tree_regions.json, keys in
lower case below; docs/profiles.md). No profile: a required value refuses (ProfileRequired names it) and the technical-factor
detector is UNMEASURED.

  1 consensus   the K = k seed fits (results.tsv + model.tsv per seed; the kit's domain seeds, k from --k or the profile)
                joined onto the hex-file rows; each seed's factors matched to seed 1's by Hungarian assignment on the cosine
                of their gene profiles (each factor's gene weights / their sum, L2-normalised); the consensus mixture is the
                mean of the aligned posteriors. seed_agreement records each match's profile cosine and posterior r and refuses
                a seed that does not match (median < align_refuse). Technical factors (top tech_top model genes holding >=
                tech_min_hits names matching tech_genes or in tech_extra, AND one section holding >= tech_section_share of
                their usage, concentrated there tech_section_enrich-fold; technical_factors) are dropped and the rows
                renormalised (--keep-technical keeps them; one section finds none; no gene names declared: UNMEASURED)
  2 in-tissue   peel.in_tissue: molecules >= the profile's peel.dense_frac x the mean of the row's section
  3 tree        per section, one Ward tree on the sqrt of the row-normalised consensus over its in-tissue rows, merges only
                between clusters linked within LINK x pitch (one tree fragment per connected piece of tissue). Sections with
                fewer than min_section_rows in-tissue rows get no tree and are reported
  4 λ path      area-weighted cost-complexity pruning on the grid lams_logspace (um^2 x squared Hellinger per region): a node
                is kept when its own cost E + λ is no worse than its children's best; E sums hexagon area x Ward merge cost.
                The regions of one λ are kept subtrees (contiguous, disjoint, exhaustive over the tree rows) and nest across λ
  5 harmonize   at every λ, the regions of >= min_region_um2 are profiled by their mean consensus composition and grouped
                into classes by PR #36's rule (kit.gap_cut + kit.kit_classes), with class_cut's cross-section nearest
                neighbour for serial sections (which rule set the cut, both cuts and both band counts are written per λ).
                More than maxreg regions, or no clean cut -> no classes at that λ
  6 choose λ    the LARGEST (coarsest) λ with a clean cut and >= min_classes classes, or the clean-cut λ whose class count
                is nearest a target (--target-classes), or a λ given on the grid
  7 describe    per class: hexagons, regions, sections, top consensus factors, top background-subtracted genes

Outputs in <out>/: lambda_path.tsv (LAMBDA_COLS: lam regions kept_regions cut classes status rule own_cut own_band cross_cut
cross_band, one row per λ); for the chosen λ and its grid neighbours tree_<lam>_rows.npz + tree_<lam>_beds.tsv (the peel's
region-file format: every hex-file row in file order, bed = class id or -1; one stable row per class; a neighbour without a
clean cut has no classes, see its status in `files`) and classes_<lam>.tsv; tree_report.json (chosen_lam, cut_rule,
neighbour_lams, excluded_factors, technical_candidates with their per-section usage, seed_alignment with each matched
factor's cosine and posterior r, every setting, sections_skipped with their in-tissue row counts, the chosen λ's files).
<lam> is the λ written with no decimals ("4642").

Usage:
  python3 -m cartoagent_lite.tree_regions build --hex hex.txt --features hex.feature.stats.tsv --results k24_s1.results.tsv \\
      k24_s2.results.tsv k24_s3.results.tsv --models k24_s1.model.tsv k24_s2.model.tsv k24_s3.model.tsv --lattice-um 18 \\
      [--units-per-um 1] [--sections sections.npz] --out tree/ --profile pup_xenium5k [--lam auto|N] \\
      [--min-classes N | --target-classes N] [--keep-technical] [--tech-regex R] [--tech-extra g1 g2 ...] [--k K]
GATE lines (each profile value, its provenance class and what it removed) go to stderr.
"""
import argparse
import heapq
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from cartoagent_lite import kit, profiles
from cartoagent_lite.peel import in_tissue, profiles_from_file
from cartoagent_lite.punkst_io import kdtree_join, read_beta, read_hex_index, read_results

# Dataset values live in the declared profile (cartoagent_lite.profiles; data/profiles/<name>/tree_regions.json, docs/profiles.md):
# the λ grid (lams_logspace), min_region_um2, maxreg, min_classes, min_section_rows, missing_max, align_min, align_refuse,
# k, and the technical-factor detector (tech_genes, tech_extra, tech_top, tech_min_hits, tech_section_share,
# tech_section_enrich). With no profile a required value refuses (profiles.ProfileRequired) and the technical-factor
# detector is UNMEASURED (no gene names: nothing is excluded and the run says UNMEASURED, never "none").
#
# Two constants stay here because they are lattice geometry, the same on every dataset (PHYSICAL), expressed in units of the
# declared pitch p: on a hexagonal lattice the six nearest neighbours sit at 1 p and the next ring at sqrt(3) p = 1.73 p.
LINK = 1.6                              # tree adjacency: rows within LINK x pitch = exactly the first ring (1 p < 1.6 p < 1.73 p)
RESULTS_JOIN = 0.6                      # a results row joins its hex row within this x pitch: a coordinate tolerance on the
                                        # same lattice (two hex centres are >= 1 p apart; kdtree_join refuses a double hit)
PROFILE_MODULE = "tree_regions"         # the profile fragment this module reads
REQUIRED_KEYS = ("lams_logspace", "min_region_um2", "maxreg", "min_section_rows", "missing_max", "align_min",
                 "align_refuse")        # every build needs these (min_classes, k and the tech_* keys: see build)
TECH_NUM_KEYS = ("tech_top", "tech_min_hits", "tech_section_share", "tech_section_enrich")


def _gate(msg):
    """A gate / profile line on stderr (never into an output file: docs/profiles.md, byte-identity rule)."""
    print(f"GATE {msg}", file=sys.stderr, flush=True)


def lams_from_spec(spec):
    """The λ grid np.logspace(start, stop, num) from the profile's lams_logspace [start, stop, num]."""
    if not (isinstance(spec, (list, tuple)) and len(spec) == 3):
        raise ValueError(f"{PROFILE_MODULE}.lams_logspace: [start, stop, num] for np.logspace, got {spec!r}")
    return np.logspace(spec[0], spec[1], int(spec[2]))


def settings(profile):
    """The required values of a profile (a name, path, Profile or None = the empty profile), read at once: {key: value} for
    REQUIRED_KEYS plus lams (the grid). A missing key raises profiles.ProfileRequired naming it. -> (Profile, dict)."""
    prof = profiles.load(profile)
    s = {k: prof.get(PROFILE_MODULE, k) for k in REQUIRED_KEYS}
    s["lams"] = lams_from_spec(s["lams_logspace"])
    return prof, s


class _NotGiven:
    """Sentinel: an argument the caller did not give (distinct from an explicit None)."""

    def __repr__(self):
        return "NOT_GIVEN"


NOT_GIVEN = _NotGiven()


def tech_matches(tech, genes):
    """The model genes the technical-factor detector's declared names hit: re.search(regex) or a member of extra."""
    rx = re.compile(tech["regex"]) if tech["regex"] is not None else None
    extra = set(tech["extra"])
    return [g for g in genes if g in extra or (rx is not None and rx.search(g))]


def tech_settings(profile, regex=None, extra=NOT_GIVEN, need=True):
    """The technical-factor detector's settings: regex / extra given explicitly win, else the profile's tech_genes /
    tech_extra (extra NOT_GIVEN = the profile's; an explicit None = no extra genes, the pre-profile meaning). Neither declared -> profiles.UNMEASURED (the detector cannot run: no gene names). One declared -> the other
    contributes nothing (regex None / extra ()). need: the numeric keys (TECH_NUM_KEYS) are required (ProfileRequired);
    need False reads them as UNMEASURED when absent (report only). -> dict(regex, extra, top, min_hits, max_share,
    min_enrich) or UNMEASURED."""
    prof = profiles.load(profile)
    rx = regex if regex is not None else prof.get(PROFILE_MODULE, "tech_genes", default=profiles.UNMEASURED)
    if extra is NOT_GIVEN:                           # not given: the profile's list; an explicit None = no extra genes
        ex = prof.get(PROFILE_MODULE, "tech_extra", default=profiles.UNMEASURED)
    else:
        ex = () if extra is None else extra
    if profiles.is_unmeasured(rx) and profiles.is_unmeasured(ex):
        return profiles.UNMEASURED
    if not profiles.is_unmeasured(ex) and (isinstance(ex, str) or not all(isinstance(g, str) for g in ex)):
        raise ValueError(f"tech_extra: a list of gene names, got {ex!r}")   # checked before tuple() splits a string
    rx = None if profiles.is_unmeasured(rx) else rx
    ex = () if profiles.is_unmeasured(ex) else tuple(ex)
    if rx is None and not ex:                        # no regex and an empty list: no gene names at all -> the detector
        return profiles.UNMEASURED                   # cannot run (UNMEASURED, never "none found")
    num = {k: (prof.get(PROFILE_MODULE, k) if need else prof.get(PROFILE_MODULE, k, default=profiles.UNMEASURED))
           for k in TECH_NUM_KEYS}
    if rx is not None:
        re.compile(rx)
    return dict(regex=rx, extra=ex, top=num["tech_top"], min_hits=num["tech_min_hits"],
                max_share=num["tech_section_share"], min_enrich=num["tech_section_enrich"])


def hex_area_um2(pitch_um):
    """Hexagon area (um^2) on a lattice of pitch pitch_um: sqrt(3)/2 x p^2 (= kit.area_floor's PUP_HEX_AREA x (p/18)^2)."""
    return math.sqrt(3) / 2 * float(pitch_um) ** 2


def lam_tag(lam):
    """The λ as written in file names: no decimals."""
    return f"{float(lam):.0f}"


def grid_index(lam, lams):
    """Index of λ on the grid: the exact value or its file-name tag (no decimals; the tags of a logspace grid are distinct). None when
    off the grid."""
    lam = float(lam)
    hit = [i for i, v in enumerate(lams) if math.isclose(v, lam, rel_tol=1e-6) or lam_tag(v) == lam_tag(lam)]
    return hit[0] if hit else None


# ------------------------------------------------------------------ 1 consensus -------------------------------------
def _l2(A):
    return A / np.maximum(np.linalg.norm(A, axis=1, keepdims=True), 1e-300)


def consensus(P, M):
    """P: list of (N, K) seed posteriors on the same rows; M: list of (K, G) factor profiles (each factor's gene weights /
    their sum). Seed k's columns are matched to seed 1's by Hungarian assignment on the cosine of the L2-normalised profiles.
    -> (C = mean of the aligned posteriors, perms: perms[k][j] = the seed-k column placed at seed-1 column j)."""
    assert len(P) == len(M) and len(P) >= 1, f"{len(P)} posteriors for {len(M)} models"
    N, K = P[0].shape
    for s, (p, m) in enumerate(zip(P, M)):
        assert p.shape == (N, K), f"seed {s + 1}: posteriors {p.shape}, seed 1 {(N, K)}"
        assert m.shape[0] == K and m.shape[1] == M[0].shape[1], f"seed {s + 1}: model {m.shape}, seed 1 {M[0].shape}"
    C = np.asarray(P[0], np.float64).copy()
    perms = [np.arange(K)]
    ref = _l2(M[0])
    for s in range(1, len(P)):
        i, j = linear_sum_assignment(-(ref @ _l2(M[s]).T))
        perm = np.empty(K, np.int64)
        perm[i] = j
        C += np.asarray(P[s], np.float64)[:, perm]
        perms.append(perm)
    return C / len(P), perms


def seed_agreement(P, M, perms, *, floor, refuse, log=None):
    """How well each seed's matched factors agree with seed 1's, on both sides of the fit: cos = the cosine of the matched
    gene profiles (what consensus matched on), r = the Pearson r of the matched posterior columns over the rows (a seed whose
    results and model are not one fit, e.g. --models in another order than --results, matches well on profiles and badly
    here). Factors below `floor` on either are logged; a seed whose median cos or median r is below `refuse` is refused
    (ValueError). floor / refuse: the profile's align_min / align_refuse. -> {"seed<k>": {perm, cos, r, below}} for k >= 2."""
    out = {}
    ref = _l2(M[0])
    for s in range(1, len(P)):
        perm = np.asarray(perms[s])
        cos = (ref * _l2(M[s])[perm]).sum(1)
        a, b = np.asarray(P[0], np.float64), np.asarray(P[s], np.float64)[:, perm]
        a, b = a - a.mean(0), b - b.mean(0)
        r = (a * b).sum(0) / np.maximum(np.sqrt((a * a).sum(0) * (b * b).sum(0)), 1e-300)
        below = [int(j) for j in np.flatnonzero((cos < floor) | (r < floor))]
        out[f"seed{s + 1}"] = dict(perm=perm.tolist(), cos=[round(float(v), 4) for v in cos], r=[round(float(v), 4) for v in r],
                                   below=below)
        if log and below:
            log(f"seed {s + 1}: {len(below)} matched factor(s) below {floor} (profile cosine or posterior r): seed-1 factors "
                f"{below}")
        if np.median(cos) < refuse or np.median(r) < refuse:
            raise ValueError(f"seed {s + 1}: its factors do not match seed 1's (median profile cosine {np.median(cos):.2f}, "
                             f"median posterior r {np.median(r):.2f}; refused below {refuse}): another fit, or --models not in "
                             f"the order of --results")
    return out


def load_seeds(results, models, hx, hy, tol, *, k, missing_max, log=None):
    """Each seed's results.tsv joined onto the hex rows (hx, hy) within tol raw units (punkst_io.kdtree_join), and its
    model.tsv. Hex rows without a result row get zeros and are counted; more than missing_max (the profile's) of the hex rows
    missing, or of a seed's result rows off the hex rows, is refused. Model genes must be the same, in the same order, in
    every seed. -> (P list of (N, k), M list of (k, G) factor profiles, genes)."""
    assert len(results) == len(models) and results, f"{len(results)} results files for {len(models)} models"
    n = len(hx)
    P, M, genes = [], [], None
    for s, (rpath, mpath) in enumerate(zip(results, models)):
        xy, R, fid = read_results(rpath)
        if R.shape[1] != k or not np.array_equal(fid, np.arange(k)):
            raise ValueError(f"{rpath}: not a K={k} fit (factor columns {fid[:6].tolist()}..., {R.shape[1]} in all)")
        try:
            ii, ok, _ = kdtree_join(hx, hy, xy[:, 0], xy[:, 1], tol)
        except ValueError as e:                      # two result rows within tol of one hex row
            raise ValueError(f"{rpath}: {e} (two result rows within {tol} raw units of one hex row: another lattice?)") from e
        off = int((~ok).sum())
        if off > missing_max * len(ok):
            raise ValueError(f"{rpath}: {off} of {len(ok)} result rows are not on a hex row within {tol} raw units")
        p = np.zeros((n, k))
        p[ii[ok]] = R[ok]
        miss = n - int(ok.sum())
        if miss > missing_max * n:
            raise ValueError(f"{rpath}: {miss} of {n} hex rows ({miss / n:.1%}) have no result row (> {missing_max:.0%})")
        with open(mpath) as fh:                      # read_beta falls back to columns 1..k: check the header first
            hdr = fh.readline().rstrip("\n").split("\t")
        fcols = [c for c in hdr if c.strip().lstrip("-").isdigit()]
        if fcols != [str(i) for i in range(k)]:
            raise ValueError(f"{mpath}: not a K={k} model (factor columns {fcols[:6]}..., {len(fcols)} in all)")
        g, B = read_beta(mpath, k)
        if genes is None:
            genes = g
        elif g != genes:
            raise ValueError(f"{mpath}: model genes differ from seed 1's ({len(g)} vs {len(genes)} genes, or another order)")
        colsum = B.sum(0)
        if (colsum <= 0).any():
            raise ValueError(f"{mpath}: factor(s) {np.flatnonzero(colsum <= 0).tolist()} have no gene weight")
        P.append(p)
        M.append((B / colsum).T)
        if log:
            log(f"seed {s + 1}: {int(ok.sum()):,} result rows on {n:,} hex rows; {miss} hex rows without a result; "
                f"{off} result rows off the hex rows")
    return P, M, genes


def technical_factors(C, sec, genes, M1, *, regex, extra, top, min_hits, max_share, min_enrich, detail=False):
    """Consensus factors (seed-1 ids) that are technical: at least min_hits of the factor's top `top` genes (M1: seed 1's
    (K, G) profiles) match `regex` (None: no regex) or are in `extra`, AND one section holds at least max_share of its usage
    (column sum of C over the given rows) AND the factor is concentrated there: that section's usage share >= min_enrich x its row share, or
    the usage outside it <= its row share outside / min_enrich (the second route catches a factor confined to a section
    holding most of the rows, where the first cannot reach min_enrich). The concentration term is what makes the section
    test bite on two sections, where the larger of two usage shares is always >= 0.5: a factor used evenly by both is kept.
    One section -> [] (a section-specific factor cannot be told apart). detail -> (ids, {factor: hits, section,
    usage_shares (per section, ascending id), row_shares, enrichment, depletion, excluded}) for every factor reaching
    min_hits. Every setting comes from tech_settings (the profile); a dataset that declares no technical gene names never
    reaches this function (the detector is UNMEASURED and build says so)."""
    sec = np.asarray(sec)
    assert len(sec) == len(C), f"sections: one id per row ({len(C)}), got {len(sec)}"
    assert M1.shape == (C.shape[1], len(genes)), f"model {M1.shape} vs {C.shape[1]} factors x {len(genes)} genes"
    us = np.unique(sec)
    if len(us) < 2:
        return ([], {}) if detail else []
    rx = re.compile(regex) if regex is not None else None
    tech = np.array([(rx is not None and bool(rx.search(g))) or g in extra for g in genes])
    tot = C.sum(0)
    per = np.vstack([C[sec == q].sum(0) for q in us]) / np.maximum(tot, 1e-300)       # (S, K) usage share per section
    rows = np.array([(sec == q).sum() for q in us], np.float64) / len(sec)             # (S,) row share per section
    top_s = per.argmax(0)
    out, info = [], {}
    for f in range(C.shape[1]):
        hits = int(tech[np.argsort(-M1[f], kind="stable")[:top]].sum())
        if hits < min_hits or tot[f] <= 0:
            continue
        q = int(top_s[f])
        enrich = float(per[q, f] / rows[q])
        deplete = float((1 - rows[q]) / max(1 - per[q, f], 1e-300))      # under-use outside that section
        ex = bool(per[q, f] >= max_share and max(enrich, deplete) >= min_enrich)
        if ex:
            out.append(int(f))
        info[int(f)] = dict(hits=hits, section=int(us[q]), usage_shares=[round(float(v), 4) for v in per[:, f]],
                            row_shares=[round(float(v), 4) for v in rows], enrichment=round(enrich, 3),
                            depletion=round(min(deplete, 1e6), 3), excluded=ex)
    return (out, info) if detail else out


def drop_factors(C, ex):
    """C with the columns ex zeroed and every row renormalised (floor 1e-12)."""
    C = np.array(C, np.float64, copy=True)
    if len(ex):
        C[:, list(ex)] = 0.0
    return C / np.maximum(C.sum(1, keepdims=True), 1e-12)


# ------------------------------------------------------------------ 3 the tree --------------------------------------
def ward_tree(X, xy, link_radius):
    """Connectivity-constrained Ward tree. -> one fragment per connected component of the link_radius pair graph of xy:
    (rows (m,) int64 into X, children (m-1, 2) int64, dist (m-1,)). Only clusters joined by an edge are merged; the cost of a
    merge is na nb / (na + nb) ||mu_a - mu_b||^2 and dist = sqrt(2 cost) (scipy's Ward heights, so the sum of dist^2 / 2 is the
    fragment's total sum of squares). Children use scipy ids: leaves 0..m-1, merge s -> m + s. Fragments of 1-2 rows have no
    merges. Merges come off a heap of adjacent pairs (stale entries skipped); ties go to the lower merged ids."""
    X = np.asarray(X, np.float64)
    xy = np.asarray(xy, np.float64)
    n = len(X)
    assert xy.shape == (n, 2), f"xy {xy.shape} for {n} rows"
    if n == 0:
        return []
    pr = cKDTree(xy).query_pairs(r=float(link_radius), output_type="ndarray")
    A = csr_matrix((np.ones(2 * len(pr)), (np.r_[pr[:, 0], pr[:, 1]], np.r_[pr[:, 1], pr[:, 0]])), shape=(n, n))
    nf, fr = connected_components(A, directed=False)
    order = np.argsort(fr, kind="stable")
    bounds = np.r_[0, np.cumsum(np.bincount(fr, minlength=nf))]
    out = []
    for f in range(nf):
        rows = order[bounds[f]:bounds[f + 1]]
        m = len(rows)
        if m < 3:
            out.append((rows.astype(np.int64), np.zeros((0, 2), np.int64), np.zeros(0)))
            continue
        sub = A[rows][:, rows].tocsr()
        ch, d = _ward_component(X[rows], sub)
        out.append((rows.astype(np.int64), ch, d))
    return out


def _ward_component(X, adj):
    m, D = X.shape
    size = np.zeros(2 * m - 1)
    size[:m] = 1.0
    mu = np.zeros((2 * m - 1, D))
    mu[:m] = X
    alive = np.zeros(2 * m - 1, bool)
    alive[:m] = True
    nbr = [set(adj.indices[adj.indptr[i]:adj.indptr[i + 1]].tolist()) for i in range(m)]
    heap = []
    for i in range(m):
        js = np.array([j for j in nbr[i] if j > i], np.int64)
        if len(js):
            c = (0.5 * ((X[js] - X[i]) ** 2).sum(1))        # na = nb = 1
            heap += [(float(v), i, int(j)) for v, j in zip(c, js)]
    heapq.heapify(heap)
    ch = np.zeros((m - 1, 2), np.int64)
    dist = np.zeros(m - 1)
    for s in range(m - 1):
        while True:
            assert heap, f"Ward tree: no adjacent pair left after {s} of {m - 1} merges (the component is not connected)"
            cost, a, b = heapq.heappop(heap)
            if alive[a] and alive[b]:
                break
        v = m + s
        ch[s] = (a, b)
        dist[s] = math.sqrt(2.0 * max(cost, 0.0))
        size[v] = size[a] + size[b]
        mu[v] = (size[a] * mu[a] + size[b] * mu[b]) / size[v]
        alive[a] = alive[b] = False
        alive[v] = True
        nb = (nbr[a] | nbr[b]) - {a, b}
        nbr[a] = nbr[b] = None
        nbr.append(nb)
        for c in nb:
            nc = nbr[c]
            nc.discard(a)
            nc.discard(b)
            nc.add(v)
        if nb:
            cs = np.fromiter(nb, np.int64, len(nb))
            w = size[cs] * size[v] / (size[cs] + size[v])
            cost_c = w * ((mu[cs] - mu[v]) ** 2).sum(1)
            for cc, c in zip(cost_c, cs):
                heapq.heappush(heap, (float(cc), int(c), v))     # c < v always: the new id is the largest
    return ch, dist


def section_trees(C, xy, sec, intissue, pitch_raw, *, min_rows, link=LINK, log=None):
    """One Ward tree per section on X = sqrt of the row-normalised C over the section's in-tissue rows, linked within
    link x pitch_raw. Fragment rows are global row ids. Sections with fewer than min_rows (the profile's min_section_rows)
    in-tissue rows get no tree.
    -> ({section: fragments}, skipped {section: in-tissue rows})."""
    C = np.asarray(C, np.float64)
    n = len(C)
    sec = np.asarray(sec)
    intissue = np.asarray(intissue, bool)
    assert xy.shape == (n, 2) and sec.shape == (n,) and intissue.shape == (n,), "C, xy, sec, intissue: one row each"
    X = np.sqrt(C / np.maximum(C.sum(1, keepdims=True), 1e-12))
    trees, skipped = {}, {}
    for q in np.unique(sec):
        ids = np.flatnonzero((sec == q) & intissue)
        if len(ids) < min_rows:
            skipped[int(q)] = int(len(ids))
            if log:
                log(f"section {int(q)}: {len(ids)} in-tissue rows (< {min_rows}): no tree")
            continue
        frags = ward_tree(X[ids], xy[ids], link * pitch_raw)
        trees[int(q)] = [(ids[r], c, d) for r, c, d in frags]
        if log:
            log(f"section {int(q)}: {len(ids):,} in-tissue rows, {len(frags)} tree fragment(s)")
    return trees, skipped


# ------------------------------------------------------------------ 4 the λ path ------------------------------------
def prune_path(frags, a_hex, lams):
    """Area-weighted cost-complexity pruning for every λ in lams (the profile's grid, settings()["lams"]). -> labels (L, n_rows_total) over the concatenated fragment
    rows, and the row order (the fragments' row ids). E[v] = E[a] + E[b] + a_hex d^2 / 2; a node is kept when E + λ is no
    worse than its children's best. Regions are kept subtrees: contiguous, disjoint, exhaustive, nested across λ."""
    lams = np.asarray(lams, np.float64)
    L = len(lams)
    allrows = np.concatenate([f[0] for f in frags]) if frags else np.zeros(0, np.int64)
    lab = np.full((L, len(allrows)), -1, np.int64)
    off, rid = 0, 0
    for rows, ch, d in frags:
        m = len(rows)
        if not len(ch):                                  # 1-2 row fragment: one region at every λ
            lab[:, off:off + m] = np.arange(rid, rid + L)[:, None]
            rid += L
            off += m
            continue
        nn = m + len(ch)
        E = np.zeros(nn)
        F = np.zeros((nn, L))
        keep = np.zeros((nn, L), bool)
        F[:m] = lams
        keep[:m] = True
        for s in range(len(ch)):
            a, b = ch[s]
            v = m + s
            E[v] = E[a] + E[b] + a_hex * d[s] ** 2 / 2
            own, split = E[v] + lams, F[a] + F[b]
            keep[v] = own <= split
            F[v] = np.where(keep[v], own, split)
        # leaf ranges in a DFS order so a kept node labels its rows in one slice
        order, start, end, st = [], np.zeros(nn, int), np.zeros(nn, int), [(nn - 1, 0)]
        while st:
            x, ph = st.pop()
            if x < m:
                start[x] = len(order)
                order.append(x)
                end[x] = len(order)
                continue
            if ph == 0:
                start[x] = len(order)
                st += [(x, 1), (ch[x - m, 1], 0), (ch[x - m, 0], 0)]
            else:
                end[x] = len(order)
        order = np.array(order)
        for li in range(L):
            st = [nn - 1]
            while st:
                x = st.pop()
                if keep[x, li]:
                    lab[li, off + order[start[x]:end[x]]] = rid
                    rid += 1
                else:
                    st += list(ch[x - m])
        off += m
    return lab, allrows


def region_path(trees, n, a_hex, lams):
    """Global region id per row (n rows) for every λ: (L, n) int64, sections numbered in ascending order, -1 outside the
    trees."""
    R = np.full((len(lams), n), -1, np.int64)
    nxt = np.zeros(len(lams), np.int64)
    for q in sorted(trees):
        lab, rr = prune_path(trees[q], a_hex, lams)
        for li in range(len(lams)):
            u, inv = np.unique(lab[li], return_inverse=True)
            R[li, rr] = nxt[li] + inv
            nxt[li] += len(u)
    return R


# ------------------------------------------------------------------ partition comparison ----------------------------
def sym_match(a, b):
    """Symmetric hexagon-weighted best Jaccard between two label vectors over the same rows. Labels < 0 are unassigned: they
    are not regions, but every region keeps its FULL size (conditioning on joint coverage would inflate the score).
    -> (score, coverage = share of rows assigned in both)."""
    a, b = np.asarray(a), np.asarray(b)
    assert a.shape == b.shape, f"{a.shape} vs {b.shape}"
    ma, mb = a >= 0, b >= 0
    if not ma.any() or not mb.any():
        return np.nan, 0.0
    ua, ia = np.unique(a[ma], return_inverse=True)
    ub, ib = np.unique(b[mb], return_inverse=True)
    sa, sb = np.bincount(ia), np.bincount(ib)
    IA = np.full(len(a), -1)
    IA[ma] = ia
    IB = np.full(len(b), -1)
    IB[mb] = ib
    ok = ma & mb
    code = IA[ok].astype(np.int64) * len(ub) + IB[ok]
    ba, bb = np.zeros(len(ua)), np.zeros(len(ub))
    if ok.any():
        pc, cnt = np.unique(code, return_counts=True)
        pa, pb = pc // len(ub), pc % len(ub)
        J = cnt / (sa[pa] + sb[pb] - cnt)
        np.maximum.at(ba, pa, J)
        np.maximum.at(bb, pb, J)
    return float(((ba * sa).sum() / sa.sum() + (bb * sb).sum() / sb.sum()) / 2), float(ok.mean())


def rand_index(a, b):
    """Plain Rand index: the share of row pairs on which the two labellings agree (same / different), from the contingency
    table (as kit.adjusted_rand). Fewer than two rows -> 1.0."""
    a, b = np.asarray(a), np.asarray(b)
    assert a.shape == b.shape, f"{a.shape} vs {b.shape}"
    n = len(a)
    if n < 2:
        return 1.0
    _, ia = np.unique(a, return_inverse=True)
    _, ib = np.unique(b, return_inverse=True)
    T = np.zeros((ia.max() + 1, ib.max() + 1), np.int64)
    np.add.at(T, (ia, ib), 1)

    def c2(x):
        return (x.astype(np.float64) * (x - 1) / 2).sum()

    tot = n * (n - 1) / 2
    return float((tot + 2 * c2(T) - c2(T.sum(1)) - c2(T.sum(0))) / tot)


# ------------------------------------------------------------------ 5 harmonize -------------------------------------
def class_cut(P, s, detail=False, *, profile=None):
    """Class cut for region profiles P (regions x factors) in sections s. PR #36's gap cut (kit.gap_cut with sections)
    takes each region's nearest neighbour in its OWN section. On serial sections (near-copies of each other) a region's
    closest match is its twin in another section, and its closest match in its own section is often a different tissue, so
    that cut alone can sit low enough to merge distinct tissues. The cut is therefore the higher of it and kit.gap_rule on
    each region's nearest neighbour in ANOTHER section; when only one of the two rules finds a cut, that one is the cut (the
    own-section rule refuses when fewer than kit.band_min regions reach its band, which a slide of serial copies with few
    regions per section can do while the cross-section rule still finds a clean gap). One section: kit.gap_cut exactly.
    profile: the declared dataset profile (a name, Profile or kit.kit_params dict; the gap rule's kit.* values).
    -> (cut or None, C = kit.sqrt_cosine(P)); detail -> (cut, C, info) with info = rule ("own-section", "cross-section",
    or None without a cut), own_cut, own_band, cross_cut, cross_band (band = regions in the gap rule's search band;
    cross_* None on one section)."""
    s = np.asarray(s)
    kp = kit.kit_params(profile)
    own, C = kit.gap_cut(P, sections=s, profile=kp)
    info = dict(rule="own-section" if own is not None else None, own_cut=own,
                own_band=kit.band_count(kit.nn_cosines(C, s), profile=kp) if len(C) else 0, cross_cut=None, cross_band=None)
    cut = own
    if len(np.unique(s)) > 1:
        Cw = C.copy()
        np.fill_diagonal(Cw, -1)
        pv = np.sort(np.where(s[:, None] != s[None, :], Cw, -1).max(1))[::-1]
        x = kit.gap_rule(pv, profile=kp)
        info.update(cross_cut=x, cross_band=kit.band_count(pv, profile=kp))
        if x is not None and (cut is None or x > cut):
            cut = x
            info["rule"] = "cross-section"
    return (cut, C, info) if detail else (cut, C)


def harmonize(reg, sec, comp, min_hex, *, maxreg, detail=False, profile=None):
    """reg: region id per row (-1 none); sec: section per row; comp: (n, K) composition per row. Regions of >= min_hex rows
    are profiled by their mean composition and grouped by class_cut + kit.kit_classes; smaller regions stay unassigned.
    maxreg: the profile's (above it the cut is not attempted); profile: the declared dataset profile (class_cut's gap rule).
    -> (class id per row, 0-based, -1 none; status "too many regions (N)" | "no clean cut" | "cut 0.xxx, N classes").
    A failure returns -1 everywhere. detail -> (cls, status, class_cut's info; {} when the cut was not attempted)."""
    reg = np.asarray(reg)
    sec = np.asarray(sec)
    assert reg.shape == sec.shape == (len(comp),), "reg, sec, comp: one row each"
    ok = reg >= 0

    def ret(cls, st, info=None):
        return (cls, st, info or {}) if detail else (cls, st)

    if not ok.any():
        return ret(np.full(len(reg), -1), "no clean cut")
    u, inv = np.unique(reg[ok], return_inverse=True)
    size = np.bincount(inv)
    prof = np.zeros((len(u), comp.shape[1]))
    np.add.at(prof, inv, comp[ok])
    prof /= size[:, None]
    rs = np.zeros(len(u), np.int64)
    rs[inv] = sec[ok]
    keep = np.flatnonzero(size >= min_hex)
    if len(keep) > maxreg:
        return ret(np.full(len(reg), -1), f"too many regions ({len(keep)})")
    cut, C, info = class_cut(prof[keep], rs[keep], detail=True, profile=profile)
    if cut is None:
        return ret(np.full(len(reg), -1), "no clean cut", info)
    cls = np.full(len(u), -1)
    cls[keep] = kit.kit_classes(C, cut) - 1
    out = np.full(len(reg), -1)
    out[ok] = cls[inv]
    return ret(out, f"cut {cut:.3f}, {len(np.unique(cls[cls >= 0]))} classes", info)


CUT_INFO = ("rule", "own_cut", "own_band", "cross_cut", "cross_band")      # class_cut's detail, one column each
LAMBDA_COLS = ("lam", "regions", "kept_regions", "cut", "classes", "status") + CUT_INFO   # lambda_path.tsv


def _status_cut(status):
    m = re.match(r"^cut (\S+), (\d+) classes$", status)
    return (float(m.group(1)), int(m.group(2))) if m else (None, 0)


def lambda_path(R, sec, comp, min_hex, lams, *, maxreg, log=None, profile=None):
    """harmonize at every λ. -> (rows: one dict per λ with lam, regions, kept_regions, cut, classes, status, and class_cut's
    rule, own_cut, own_band, cross_cut, cross_band (None when the cut was not attempted); cls (L, n))."""
    assert len(R) == len(lams), f"{len(R)} region rows for {len(lams)} λ"
    rows, cls = [], np.full(R.shape, -1, np.int64)
    for li, lam in enumerate(lams):
        r = R[li]
        size = np.bincount(r[r >= 0]) if (r >= 0).any() else np.zeros(0, np.int64)
        size = size[size > 0]
        cls[li], status, info = harmonize(r, sec, comp, min_hex, maxreg=maxreg, detail=True, profile=profile)
        cut, ncl = _status_cut(status)
        rows.append(dict(lam=float(lam), regions=int(len(size)), kept_regions=int((size >= min_hex).sum()), cut=cut,
                         classes=ncl, status=status, **{k: info.get(k) for k in CUT_INFO}))
        if log:
            how = ""
            if info.get("rule") == "cross-section":
                own = "no clean cut" if info["own_cut"] is None else f"{info['own_cut']:.3f}"
                how = f" (cross-section cut; own-section rule: {own}, {info['own_band']} regions in its band)"
            log(f"λ {lam:.0f}: {len(size):,} regions, {rows[-1]['kept_regions']:,} >= {min_hex} hexagons; {status}{how}")
    return rows, cls


def choose_lambda(rows, min_classes=None, target_classes=None):
    """target_classes None: the LARGEST λ with a clean cut and >= min_classes classes (min_classes then required: the
    profile's, or given). target_classes N: among the clean-cut
    λ on the coarse branch, the one whose class count is closest to N on a log scale (max/min of the two counts), a tie going
    to the larger λ; min_classes is not used. The coarse branch runs from the largest λ reaching the most classes to the finest
    λ reaching the fewest classes coarser than it (small wiggles inside are kept). Finer than the peak the class cut merges the many small regions back into fewer
    classes (real slides: 75 classes at λ 10 with a seed ARI of 0.30); far coarse, the count can climb again as leftover
    pieces become their own classes (34 classes at the coarsest λ, fine-program purity 0.10). Neither is the same kind of cut,
    so neither is chosen. No candidate -> ValueError listing every row."""
    table = "\n".join(f"  λ {r['lam']:.0f}: {r['regions']} regions, {r['kept_regions']} kept; {r['status']}" for r in rows)
    if target_classes is not None:
        assert target_classes >= 1, target_classes
        ok = [r for r in rows if r["cut"] is not None and r["classes"] >= 1]
        if not ok:
            raise ValueError(f"no λ gives a clean cut:\n{table}")
        top = max(r["classes"] for r in ok)
        peak = max(r["lam"] for r in ok if r["classes"] == top)
        side = [r for r in ok if r["lam"] >= peak]                # the coarse branch: from the peak to the coarse-side minimum
        low = min(r["classes"] for r in side)
        end = min(r["lam"] for r in side if r["classes"] == low)
        ok = [r for r in side if r["lam"] <= end]
        # distance = max/min of (classes, target) as an exact fraction: equal ratios tie exactly (no float log rounding)
        return float(min(ok, key=lambda r: (Fraction(max(r["classes"], target_classes), min(r["classes"], target_classes)),
                                            -r["lam"]))["lam"])
    if min_classes is None:
        raise ValueError("choose_lambda: min_classes is required without target_classes (the profile's "
                         f"{PROFILE_MODULE}.min_classes, or --min-classes)")
    ok = [r["lam"] for r in rows if r["cut"] is not None and r["classes"] >= min_classes]
    if not ok:
        raise ValueError(f"no λ gives a clean cut with >= {min_classes} classes:\n{table}")
    return float(max(ok))


# ------------------------------------------------------------------ 7 describe --------------------------------------
def class_top_factors(cls, comp, intissue, n_top=3):
    """{class: [(factor, share)]}: the n_top largest mean composition shares over the class's in-tissue rows."""
    cls = np.asarray(cls)
    intissue = np.asarray(intissue, bool)
    out = {}
    for c in np.unique(cls[(cls >= 0) & intissue]):
        mean = comp[(cls == c) & intissue].mean(0)
        top = np.argsort(-mean, kind="stable")[:n_top]
        out[int(c)] = [(int(j), float(mean[j])) for j in top]
    return out


def class_top_genes(hexfile, cls, intissue, genes, n_top=6):
    """{class: [gene]}: one pass over the hex file (row i <-> cls[i]). Genes ranked by sqrt share in the class minus sqrt
    share in all in-tissue rows; a gene is ranked only if it is detected in the class AND enriched."""
    cls = np.asarray(cls)
    intissue = np.asarray(intissue, bool)
    assert cls.shape == intissue.shape, "cls, intissue: one row each"
    ids = np.unique(cls[(cls >= 0) & intissue])
    ncls = int(ids.max()) + 1 if len(ids) else 0
    dom = np.where(intissue, np.where(cls >= 0, cls, ncls), -1)
    G = profiles_from_file(hexfile, dom, ncls + 1, len(genes)).astype(np.float64)
    bg = G.sum(0)
    sbg = np.sqrt(bg / max(bg.sum(), 1))
    out = {}
    for c in ids:
        sh = np.sqrt(G[c] / max(G[c].sum(), 1))
        score = sh - sbg
        rank = np.argsort(-score, kind="stable")
        good = (G[c] > 0) & (score > 0)
        out[int(c)] = [genes[j] for j in rank if good[j]][:n_top]
    return out


def _fmt_factors(tf):
    return "; ".join(f"F{j} {100 * s:.0f}%" for j, s in tf)


def write_regions(prefix, x, y, cls, intissue, sec, tops=None):
    """Region files in the peel format: <prefix>_rows.npz (x, y float32, bed int32 = class or -1, intissue bool, round int8
    zeros), one row per hex-file row in file order; <prefix>_beds.tsv (bed stable n_hex n_rows n_sections top_factors
    top_genes), one stable row per class, ascending. n_hex and n_rows are both the rows of the class (tree rows are in-tissue
    by construction). tops: {"factors": class_top_factors, "genes": class_top_genes} (report-only columns).
    -> (rows path, beds path)."""
    n = len(x)
    cls = np.asarray(cls)
    assert len(y) == n and cls.shape == (n,) and len(intissue) == n and len(sec) == n, \
        f"x, y, cls, intissue, sec must hold the {n} hex rows"
    tops = tops or {}
    tf, tg = tops.get("factors", {}), tops.get("genes", {})
    rows_path, beds_path = f"{prefix}_rows.npz", f"{prefix}_beds.tsv"
    bed = np.where(cls >= 0, cls, -1).astype(np.int32)
    np.savez_compressed(rows_path, x=np.asarray(x, np.float32), y=np.asarray(y, np.float32), bed=bed,
                        intissue=np.asarray(intissue, bool), round=np.zeros(n, np.int8))
    ids = np.unique(bed[bed >= 0])
    with open(beds_path, "w") as fh:
        fh.write("bed\tstable\tn_hex\tn_rows\tn_sections\ttop_factors\ttop_genes\n")
        for b in ids:
            m = bed == b
            fh.write(f"{int(b)}\t1\t{int(m.sum())}\t{int(m.sum())}\t{len(np.unique(np.asarray(sec)[m]))}\t"
                     f"{_fmt_factors(tf.get(int(b), []))}\t{', '.join(tg.get(int(b), []))}\n")
    back = sorted(int(l.split("\t", 1)[0]) for l in open(beds_path).readlines()[1:])
    assert back == ids.tolist(), f"{beds_path}: beds {back[:5]}... do not match the row beds {ids[:5].tolist()}..."
    assert all(int((bed == b).sum()) > 0 for b in back), f"{beds_path}: a bed with no rows"
    return rows_path, beds_path


def write_classes(path, cls, reg, sec, intissue, tops=None):
    """classes_<lam>.tsv: class n_hex n_regions n_sections sections top_factors top_genes."""
    tops = tops or {}
    tf, tg = tops.get("factors", {}), tops.get("genes", {})
    with open(path, "w") as fh:
        fh.write("class\tn_hex\tn_regions\tn_sections\tsections\ttop_factors\ttop_genes\n")
        for c in np.unique(cls[cls >= 0]):
            m = cls == c
            ss = np.unique(sec[m])
            fh.write(f"{int(c)}\t{int(m.sum())}\t{len(np.unique(reg[m]))}\t{len(ss)}\t{','.join(str(int(q)) for q in ss)}\t"
                     f"{_fmt_factors(tf.get(int(c), []))}\t{', '.join(tg.get(int(c), []))}\n")
    return path


# ------------------------------------------------------------------ build -------------------------------------------
def _sections(sections, n, hx, hy, tol):
    if sections is None:
        return np.zeros(n, np.int64)
    if isinstance(sections, str):
        z = np.load(sections)
        sec = np.asarray(z["section"], np.int64)
        if len(sec) != n:
            raise ValueError(f"{sections}: {len(sec)} section ids for {n} hex rows")
        if "x" in z.files and not (np.allclose(z["x"], hx, atol=tol) and np.allclose(z["y"], hy, atol=tol)):
            raise ValueError(f"{sections}: its x, y are not the hex file's rows (another hex build?)")
    else:
        sec = np.asarray(sections, np.int64)
    if sec.shape != (n,) or sec.min() < 0 or len(np.unique(sec)) != sec.max() + 1:
        raise ValueError(f"sections: one id per hex row ({n}), ids 0..S-1 with no empty id")
    return sec


def _rep(v):
    """A setting as written to tree_report.json: the UNMEASURED sentinel as the string "UNMEASURED"."""
    return "UNMEASURED" if profiles.is_unmeasured(v) else v


def _prov(prof, key, given):
    """Provenance class of a value for a GATE line: "given" when passed explicitly, else the profile's class word."""
    if given:
        return "given"
    return profiles.provenance_class(prof.provenance(PROFILE_MODULE, key)) if prof.has(PROFILE_MODULE, key) else "UNMEASURED"


def build(hexfile, features, results, models, sections, lattice_um, out, units_per_um=None, lam="auto",
          min_classes=None, exclude_technical=True, tech_regex=None, tech_extra=NOT_GIVEN, k=None, log=print,
          target_classes=None, profile=None):
    """Build the tree regions into `out` (module docstring steps 1-7). results / models: one K=k results.tsv and model.tsv
    per seed, the first is the reference. sections: a sections.npz path (`section` per hex row), an (N,) id array or None
    (one section). lam: "auto" (choose_lambda at min_classes, or nearest to target_classes when given) or a λ on the
    profile's grid (its value or its file-name tag).
    profile: the declared dataset profile (a name under data/profiles/, a directory, a profiles.Profile, or None = the empty
    profile). Every dataset value is read from it before any work (settings(); ProfileRequired names a missing key).
    min_classes / k / tech_regex / tech_extra given here win over the profile; None = the profile's. min_classes is needed
    only for lam "auto" without target_classes. tech_regex / tech_extra: the technical gene names (technical_factors);
    tech_extra () or None = none; NOT_GIVEN (the default) = the profile's. Neither given nor declared: the technical-factor
    detector is UNMEASURED (nothing excluded; the log, tree_report.json `technical_status` and its settings say UNMEASURED).
    Declared names that match no gene of the model: also UNMEASURED (technical_status says so; nothing could be identified,
    which is not "none found"). units_per_um None = the profile's thin_tier.units_per_um (profiles.units_per_um).
    -> summary dict (lam, classes, cut, rows, beds, classes_tsv, report, excluded_factors, sections_skipped, neighbour_lams)."""
    t0 = time.time()
    prof, S = settings(profile)                          # every required value first: refuse before any work
    units_per_um = profiles.units_per_um(units_per_um, prof)
    from cartoagent_lite.peel import peel_params
    dense_frac = peel_params(prof)["dense_frac"]         # the in-tissue cut (peel.dense_frac)
    kprm = kit.kit_params(prof)                          # the class cut's gap rule (kit.band, band_min, gap_sides_frac, gap_ratio)
    lams = S["lams"]
    given = dict(k=k is not None, min_classes=min_classes is not None, tech_genes=tech_regex is not None,
                 tech_extra=tech_extra is not NOT_GIVEN)
    if k is None:
        k = prof.get(PROFILE_MODULE, "k")
    if min_classes is None:
        mc = prof.get(PROFILE_MODULE, "min_classes", default=profiles.UNMEASURED)
        if profiles.is_unmeasured(mc) and lam == "auto" and target_classes is None:
            prof.get(PROFILE_MODULE, "min_classes")      # genuinely needed: ProfileRequired names the key
        min_classes = None if profiles.is_unmeasured(mc) else mc
    tech = tech_settings(prof, tech_regex, tech_extra, need=bool(exclude_technical))
    tech_declared = not profiles.is_unmeasured(tech)     # gene names declared or given (the report's settings)
    tech_measured = tech_declared                        # ... and they hit a gene of the model (set after the models load)
    tech_status = (f"UNMEASURED: profile '{prof.name}' declares no {PROFILE_MODULE}.tech_genes / tech_extra and none "
                   f"was given (or only an empty list), so technical factors cannot be identified; nothing was excluded (not 'none found')")
    lattice_um, units_per_um = float(lattice_um), float(units_per_um)
    assert lattice_um > 0 and units_per_um > 0, (lattice_um, units_per_um)
    if target_classes is not None and lam != "auto":
        raise ValueError(f"target_classes {target_classes} needs lam='auto' (got λ {lam})")
    if lam != "auto":
        hit = grid_index(lam, lams)
        if hit is None:
            raise ValueError(f"λ {lam} is not on the grid: {', '.join(lam_tag(v) for v in lams)}")
    _gate(f"tree_regions profile '{prof.name}'" + (f" ({prof.path})" if prof.path else "") + ": "
          + ", ".join(f"{key}={S[key]} ({_prov(prof, key, False)})" for key in REQUIRED_KEYS)
          + f", k={k} ({_prov(prof, 'k', given['k'])}), min_classes={min_classes} ({_prov(prof, 'min_classes', given['min_classes'])})")
    for f in [hexfile, features] + list(results) + list(models):
        if not os.path.exists(f):
            raise FileNotFoundError(f)
    os.makedirs(out, exist_ok=True)
    pitch = lattice_um * units_per_um
    _, hx, hy, tot = read_hex_index(hexfile)
    n = len(hx)
    feats = kit.read_features(features)
    log(f"=== TREE REGIONS === {n:,} hex rows, lattice {lattice_um:g} um (pitch {pitch:g} raw units), {len(results)} seed(s)")
    sec = _sections(sections, n, hx, hy, pitch / 4)
    intis, _ = in_tissue(tot, sec, dense_frac)
    log(f"{len(np.unique(sec))} section(s); {int(intis.sum()):,} in-tissue rows")
    P, M, mgenes = load_seeds(results, models, hx, hy, RESULTS_JOIN * pitch, k=k, missing_max=S["missing_max"], log=log)
    C, perms = consensus(P, M)
    align = seed_agreement(P, M, perms, floor=S["align_min"], refuse=S["align_refuse"], log=log)
    excluded, tech_info = [], {}
    if exclude_technical and tech_declared and not tech_matches(tech, mgenes):
        tech_measured = False                            # the declared names hit no gene of this model: nothing can be identified
        tech_status = (f"UNMEASURED: the technical gene names (tech_genes={tech['regex']}, tech_extra={list(tech['extra'])}; "
                       f"{_prov(prof, 'tech_genes', given['tech_genes'])}) match none of the model's {len(mgenes)} genes, so "
                       f"technical factors cannot be identified; nothing was excluded (not 'none found')")
    if exclude_technical and tech_measured:
        excluded, tech_info = technical_factors(C[intis], sec[intis], mgenes, M[0], detail=True, **tech)
    if exclude_technical:                                # measured or UNMEASURED: drop_factors also renormalises each row
        C = drop_factors(C, excluded)                    # (a row one seed lacks has mass 2/3 in the consensus; pre-sweep path)
    if exclude_technical and not tech_measured:
        log(f"consensus of {len(P)} seed(s); technical factors: {tech_status}")
        _gate(f"tree_regions technical-factor detector: {tech_status}")
    else:
        log(f"consensus of {len(P)} seed(s); technical factors excluded: {excluded or 'none'}"
            + "".join(f"; F{f} has {v['hits']} technical top genes, kept (section {v['section']} holds {v['usage_shares']} "
                      f"of its usage for {v['row_shares']} of the rows)" for f, v in tech_info.items() if not v["excluded"]))
        if exclude_technical:
            _gate(f"tree_regions technical factors: tech_genes={tech['regex']} ({_prov(prof, 'tech_genes', given['tech_genes'])})"
                  f", tech_extra={list(tech['extra'])} ({_prov(prof, 'tech_extra', given['tech_extra'])}), top={tech['top']}, "
                  f"min_hits={tech['min_hits']}, share={tech['max_share']}, enrich={tech['min_enrich']} "
                  f"({_prov(prof, 'tech_min_hits', False)}): removed {len(excluded)} of {C.shape[1]} factors {excluded}")
    trees, skipped = section_trees(C, np.column_stack([hx, hy]), sec, intis, pitch, min_rows=S["min_section_rows"], log=log)
    _gate(f"tree_regions.min_section_rows={S['min_section_rows']}: removed {len(skipped)} of {len(np.unique(sec))} "
          f"section(s) {skipped}")
    if not trees:
        raise ValueError(f"no section has >= {S['min_section_rows']} in-tissue rows: no tree (in-tissue rows per section "
                         f"{skipped})")
    a_hex = hex_area_um2(lattice_um)
    min_hex = int(math.ceil(S["min_region_um2"] / a_hex))
    R = region_path(trees, n, a_hex, lams)
    rows, cls = lambda_path(R, sec, C, min_hex, lams, maxreg=S["maxreg"], log=log, profile=kprm)
    _gate(f"tree_regions.min_region_um2={S['min_region_um2']} ({min_hex} hexagons): regions left unprofiled per λ "
          + ", ".join(f"{lam_tag(r['lam'])}:{r['regions'] - r['kept_regions']}/{r['regions']}" for r in rows)
          + f"; tree_regions.maxreg={S['maxreg']}: {sum(r['status'].startswith('too many') for r in rows)} λ refused")
    with open(os.path.join(out, "lambda_path.tsv"), "w") as fh:
        fh.write("\t".join(LAMBDA_COLS) + "\n")

        def cell(v):
            return "" if v is None else f"{v:.3f}" if isinstance(v, float) else str(v)
        for r in rows:
            fh.write(f"{r['lam']:.6g}\t" + "\t".join(cell(r[c]) for c in LAMBDA_COLS[1:]) + "\n")
    chosen = choose_lambda(rows, min_classes, target_classes) if lam == "auto" else float(lams[hit])
    li = grid_index(chosen, lams)
    if rows[li]["cut"] is None:
        raise ValueError(f"λ {lam_tag(chosen)}: {rows[li]['status']}: no classes to write")
    if target_classes is not None:
        log(f"target {target_classes} classes -> λ {lam_tag(chosen)} gives {rows[li]['classes']}")
    neigh = [j for j in (li - 1, li + 1) if 0 <= j < len(lams)]
    hex_xy = (hx, hy)
    files = {}
    for j in [li] + neigh:
        tag = lam_tag(lams[j])
        tops = dict(factors=class_top_factors(cls[j], C, intis), genes=class_top_genes(hexfile, cls[j], intis, feats))
        rp, bp = write_regions(os.path.join(out, f"tree_{tag}"), *hex_xy, cls[j], intis, sec, tops)
        cp = write_classes(os.path.join(out, f"classes_{tag}.tsv"), cls[j], R[j], sec, intis, tops)
        files[tag] = dict(rows=rp, beds=bp, classes=cp, status=rows[j]["status"])
    tag = lam_tag(chosen)
    report = dict(
        chosen_lam=chosen, chosen_tag=tag, chosen_status=rows[li]["status"], cut=rows[li]["cut"], classes=rows[li]["classes"],
        cut_rule={c: rows[li][c] for c in CUT_INFO},
        neighbour_lams=[float(lams[j]) for j in neigh], files=files, excluded_factors=excluded,
        technical_candidates={str(f): v for f, v in tech_info.items()}, seed_alignment=align,
        sections_skipped={str(q): v for q, v in skipped.items()}, n_rows=n, n_intissue=int(intis.sum()),
        n_sections=int(len(np.unique(sec))),
        settings=dict(hexfile=os.path.abspath(hexfile), features=os.path.abspath(features),
                      sections=(os.path.abspath(sections) if isinstance(sections, str) else
                                "one section" if sections is None else "id array"),
                      results=[os.path.abspath(p) for p in results], models=[os.path.abspath(p) for p in models],
                      lattice_um=lattice_um, units_per_um=units_per_um, k=k, lam=lam, lams=lams.tolist(),
                      min_classes=min_classes, target_classes=target_classes, min_region_um2=S["min_region_um2"],
                      min_region_hex=min_hex, maxreg=S["maxreg"],
                      min_section_rows=S["min_section_rows"], link=LINK, results_join=RESULTS_JOIN,
                      missing_max=S["missing_max"], exclude_technical=bool(exclude_technical),
                      tech_regex=_rep(tech) if not tech_declared else tech["regex"],
                      tech_extra=_rep(tech) if not tech_declared else list(tech["extra"]),
                      tech_top=_rep(tech if not tech_declared else tech["top"]),
                      tech_min_hits=_rep(tech if not tech_declared else tech["min_hits"]),
                      tech_section_share=_rep(tech if not tech_declared else tech["max_share"]),
                      tech_section_enrich=_rep(tech if not tech_declared else tech["min_enrich"]),
                      align_min=S["align_min"], align_refuse=S["align_refuse"]))
    if exclude_technical and not tech_measured:          # only then: a declared detector's report keeps its exact keys
        report["technical_status"] = tech_status
    rpath = os.path.join(out, "tree_report.json")
    with open(rpath, "w") as fh:
        json.dump(report, fh, indent=1)
    log(f"chosen λ {tag}: {rows[li]['status']} ({time.time() - t0:.0f}s)")
    return dict(lam=chosen, classes=rows[li]["classes"], cut=rows[li]["cut"], rows=files[tag]["rows"],
                beds=files[tag]["beds"], classes_tsv=files[tag]["classes"], report=rpath, excluded_factors=excluded,
                sections_skipped=skipped, neighbour_lams=report["neighbour_lams"], lambda_rows=rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="consensus -> per-section Ward trees -> λ path -> classes -> region files")
    b.add_argument("--hex", required=True, help="punkst hex file (key x y n_features n_molecules tokens)")
    b.add_argument("--features", required=True, help="the hex build's own feature.stats.tsv (index order)")
    b.add_argument("--results", required=True, nargs="+", help="K=--k results.tsv per seed; first = reference")
    b.add_argument("--models", required=True, nargs="+", help="the seeds' model.tsv, in the same order")
    b.add_argument("--lattice-um", required=True, type=float, help="hexagon lattice pitch in micrometres")
    b.add_argument("--units-per-um", type=float, default=None,
                   help="raw coordinate units per micrometre (Stereo-seq: 2; default: the profile's thin_tier.units_per_um)")
    b.add_argument("--sections", help="sections.npz with `section` per hex row (the orchestrator's sections stage); default one section")
    b.add_argument("--out", required=True)
    b.add_argument("--lam", default="auto", help="auto (the coarsest λ with >= --min-classes classes) or a λ on the grid")
    b.add_argument("--min-classes", type=int, default=None,
                   help="default: the profile's tree_regions.min_classes (needed only for --lam auto without --target-classes)")
    b.add_argument("--target-classes", type=int, help="auto: the λ whose class count is nearest this (log scale; replaces --min-classes)")
    b.add_argument("--keep-technical", action="store_true", help="keep the technical factors in the consensus")
    b.add_argument("--tech-regex", default=None,
                   help="technical gene names (re.search; default: the profile's tree_regions.tech_genes; neither: the "
                        "technical-factor detector is UNMEASURED)")
    b.add_argument("--tech-extra", nargs="*", default=None,
                   help="further technical gene names (default: the profile's tree_regions.tech_extra; the flag alone: none)")
    b.add_argument("--k", type=int, default=None, help="factors in the seed fits (default: the profile's tree_regions.k)")
    profiles.add_cli_arg(b)
    a = ap.parse_args(argv)
    if len(a.results) != len(a.models):
        ap.error(f"{len(a.results)} --results for {len(a.models)} --models")
    t0 = time.time()
    r = build(a.hex, a.features, a.results, a.models, a.sections, a.lattice_um, a.out, units_per_um=a.units_per_um,
              lam=a.lam if a.lam == "auto" else float(a.lam), min_classes=a.min_classes, exclude_technical=not a.keep_technical,
              tech_regex=a.tech_regex, tech_extra=NOT_GIVEN if a.tech_extra is None else a.tech_extra, k=a.k,
              target_classes=a.target_classes,
              log=lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True), profile=a.profile)
    print(f"TREE_REGIONS_DONE lam={lam_tag(r['lam'])} classes={r['classes']}")


if __name__ == "__main__":
    main()
