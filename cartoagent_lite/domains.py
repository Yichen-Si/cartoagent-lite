#!/usr/bin/env python3
# Provenance: ported 2026-08-11 from earlier analysis code by the same author (not distributed).
#   For cartoagent-lite Workstream A (domain partition): smooth / connected domains, alpha-shape
#   polygonize, UPGMA tissue classes. Transform: adapt. Import record: PROVENANCE.tsv.
#   2026-11-30: the hexagon table is read with cartoagent_lite.pmtiles_read (Python) instead of
#   `pmpoint export-polygon`; same bytes, so the same partition. load_hex_table reads NA (a posterior the
#   hexagon file leaves out) as 0. The hexagon file is the one the Catalog names (hex, else hex_coarse; never
#   hex_fine), no longer the guessed name `{model}.pmtiles`.
#   2026-12-02: shared with seqscope/cartoagent (cartoagent/domains.py calls these functions). components() and the
#   `stable` argument of connected_domains (components of one size keep the order of their first hexagon),
#   the empty-table guard of partition_metrics and the vectorised triangle test of alpha_shape_polys (the same
#   rings, checked on 672 point sets) come from there. The default order of connected_domains is unchanged.
"""Domain partition: FICTURE hexagon argmax map -> smoothed contiguous domains
-> two-level (class/domain) GeoJSON for CartoScope upload.

This is a library for an INTERACTIVE loop: every knob (model, smoothing
iterations, min domain size, alpha, class cut) is a runtime parameter. The
expected cycle is: run -> inspect metrics + local render (and/or upload the
candidate to an unsaved CartoScope session) -> adjust parameters -> re-run ->
only then label classes and save a bookmark.

Input is the per-hexagon factor layer shipped with every CartoStore catalog
(the file its catalog.yaml names under `hex`, or under `hex_coarse` in older
catalogs; never `hex_fine`, whose hexagons overlap), read over https with
cartoagent_lite.pmtiles_read (the table `pmpoint export-polygon` writes, same
bytes): X, Y centroid + full per-factor posterior columns + topK/topP. No punkst
scratch outputs and no outside program are needed.

Pipeline (validated on the Xenium P1 pup against 14 hand-drawn organ ROIs,
ARI-selected K=24 s=10 there):
  argmax per hexagon -> iterated 6-NN majority vote (hex-lattice equivalent of
  morphological opening/closing) -> connected components (link within
  1.6x hex pitch) -> min-size filter -> alpha-shape polygons per domain
  -> UPGMA classes on domain profiles.

Deviations from the source, both deliberate:
  * Granularity comes from the catalog's own coarse models (f48/f96/f192),
    not dedicated coarse punkst re-fits (those exist only on scratch).
  * UPGMA profiles are mean factor posteriors (sqrt -> L2 -> cosine), not
    per-domain gene profiles; gene-profile UPGMA is the upgrade path if class
    grouping disappoints (needs a molecule export).

Also the coarse-layer reports the thin tier reads: domain_mean_share (each domain's mean posterior) and coarse_families.

Requires numpy + scipy (optional extra; cartoagent_lite.thin_tier needs them too, the rest of cartoagent_lite stays stdlib):
  python3 -m cartoagent_lite.domains --profile pup_xenium5k ...

The CLI defaults (smoothing 10, min-hex 200, alpha 90, link 1.6 x the inferred pitch, cos cut 0.90) are the PUP's: they come from
the declared dataset profile (data/profiles/<name>/domains.json, docs/profiles.md); a value given on the command line wins, and a
value neither given nor declared refuses (profiles.ProfileRequired). Stays in code: knn k = 6 (the hexagonal lattice's six
neighbours, PHYSICAL) and the top-5 factors of the GeoJSON properties (UI).
"""

import argparse
import gzip
import json
import os
import re
import sys

if __package__ in (None, ""):  # direct script invocation: put repo root on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    import numpy as np
    from scipy.spatial import Delaunay, cKDTree
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    HAVE_DEPS = True
except ImportError:  # pragma: no cover - exercised via tests' skip path
    HAVE_DEPS = False

DEPS_MSG = (
    "cartoagent_lite.domains needs numpy+scipy (as does cartoagent_lite.thin_tier; the rest of cartoagent_lite is stdlib).\n"
    "Run it inside an env that has them, e.g.:\n"
    "  python3 -m cartoagent_lite.domains ..."
)


def require_deps():
    if not HAVE_DEPS:
        raise SystemExit(DEPS_MSG)


# ── hexagon table ────────────────────────────────────────────────────────────

def dataset_base(cfg):
    """Where the Dataset's files are: its http_base, else its s3_base (read over https without an account)."""
    base = cfg.get("http_base") or cfg.get("s3_base")
    if not base:
        raise SystemExit(f"Catalog '{cfg.get('catalog_id', '?')}' has no http_base or s3_base, "
                         "so its hexagon layer cannot be read.")
    return base.rstrip("/")


def hexagon_source(base, model_id):
    """(Catalog key, address) of a model's hexagon file: the file the Dataset's catalog.yaml in `base` (a link or a
    local folder) names under 'hex', else under 'hex_coarse' (cartoagent_lite.datasets.hexagon_file; the file
    under 'hex_fine' has hexagons that overlap and is never used). Stops with one sentence when the Catalog cannot
    be read or names no hexagon file for the model."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import datasets, miniyaml, pmtiles_read
    base = pmtiles_read.to_https(base)   # an s3:// base is read over https, as the hexagon file is
    where = f"{base}/catalog.yaml"
    try:
        if re.match(r"^https?://", base, re.I):
            raw = bf.http_fetcher()(where)
        else:
            with open(os.path.join(base, "catalog.yaml"), "rb") as fh:
                raw = fh.read()
        data = miniyaml.load(raw.decode("utf-8-sig"))
    except (bf.FetchError, OSError) as e:
        raise SystemExit(f"error: the Catalog {where} could not be read ({e}), so the hexagon file of {model_id} "
                         "is not known.") from None
    except (miniyaml.YamlError, UnicodeDecodeError) as e:
        raise SystemExit(f"error: the Catalog {where} is not read here: {e}.") from None
    entry = next((e for e in datasets._factor_entries(data if isinstance(data, dict) else {})
                  if datasets.canonical_model_id(e.get("id") or e.get("model_id")) == model_id), None)
    if entry is None:
        raise SystemExit(f"error: model {model_id} is not in the Catalog {where}.")
    key, name = datasets.hexagon_file(entry)
    if key is None:
        raise SystemExit("error: " + (datasets.hexagon_stop(entry, model_id)
                                      or f"The Catalog {where} names no hexagon file for model {model_id}."))
    return key, name if re.match(r"^(https?|s3)://", name, re.I) else f"{base}/{name}"


def run_export_hex(base, model_id, output_tsv_path, zoom):
    """Write the per-hexagon factor layer of `model_id` at `zoom` as a table: one row per stored hexagon piece (a
    hexagon cut at a tile edge has one row per piece), X, Y centre, one posterior column per factor (NA where the
    file leaves a small posterior out), then topK (factor id) and topP (its posterior). These are the bytes
    `pmpoint export-polygon --zoom Z` writes. The file is the one hexagon_source finds in the Catalog of `base`; a
    file under 'hex_coarse' is said so. A read that fails stops with one sentence."""
    from cartoagent_lite import pmtiles_read
    key, source = hexagon_source(base, model_id)
    source = pmtiles_read.to_https(source)
    print(f"Reading the hexagons of {source} at zoom {zoom}", file=sys.stderr)
    if key == "hex_coarse":
        print(f"  the Catalog lists no 'hex' file for {model_id}: its 'hex_coarse' file is used (hexagons that do "
              "not overlap)", file=sys.stderr)
    try:
        res = pmtiles_read.polygon_table(source, output_tsv_path, zoom=zoom, vertices=False)
    except pmtiles_read.TilesError as e:
        raise SystemExit(f"error: {e}") from None
    print(f"  {res['rows']:,} rows from {res['tiles']:,} tiles ({res['bytes_read']:,} bytes read in "
          f"{res['requests']} request(s))", file=sys.stderr)
    return output_tsv_path


def load_hex_table(path):
    """Parse the hex-layer TSV -> (xy (N,2) f64, P (N,F) f32, factor_ids (F,) int,
    lab (N,) int32 = column index of the dominant factor).

    Column order is whatever the pmtiles stored (lexical "0","1","10",...);
    factor_ids maps P's columns back to factor ids. The label basis is the
    topK column, not argmax(P): posteriors are rounded in the tiles, and at
    ties topK carries the true pre-rounding winner (~0.01% of pup rows).
    Load-time validation still catches the column-order trap (pts2tiles
    taught it): topK's own posterior must equal the row max. NA (a posterior
    the hexagon file leaves out because it is small) is read as 0.
    """
    require_deps()
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[:2] != ["X", "Y"] or header[-2:] != ["topK", "topP"]:
            raise SystemExit(f"unexpected hex-table header in {path}: {header[:3]}...{header[-2:]}")
        factor_ids = np.array([int(c) for c in header[2:-2]])
        data = np.loadtxt((line.replace("\tNA", "\t0") for line in fh), dtype=np.float32, delimiter="\t")
    if data.ndim == 1:
        data = data[None, :]
    xy = data[:, :2].astype(np.float64)
    P = data[:, 2:-2]
    topk, topp = data[:, -2].astype(int), data[:, -1]
    col_of = np.full(factor_ids.max() + 1, -1, np.int32)
    col_of[factor_ids] = np.arange(len(factor_ids), dtype=np.int32)
    if (topk > factor_ids.max()).any() or (col_of[topk] < 0).any():
        raise SystemExit(f"{path}: topK ids not among factor columns — column misparse?")
    lab = col_of[topk]
    if not np.allclose(P.max(1), topp, atol=1e-4):
        raise SystemExit(f"{path}: topP != max(posteriors) — column misparse?")
    if not np.allclose(P[np.arange(len(P)), lab], P.max(1), atol=1e-4):
        raise SystemExit(f"{path}: topK's posterior != row max — column misparse?")
    return xy, P, factor_ids, lab


# ── partition core (segment.py port) ─────────────────────────────────────────

def knn(xy, k=6):
    """(tree, nbr (N,k)) — k nearest neighbors excluding self (6 = hex lattice)."""
    require_deps()
    tree = cKDTree(xy)
    _, nbr = tree.query(xy, k=k + 1, workers=-1)
    return tree, nbr[:, 1:]

def median_pitch(xy, tree=None):
    """Median 1-NN distance over the raw rows — inferred, not assumed.

    NOT the lattice constant: pmtiles exports duplicate many hexagons at
    few-µm coordinate offsets (distributed across the whole layer — measured,
    not tile-seam bounded), so the median 1-NN over raw rows can sit well
    below the true pitch (13.35 vs 18.00 on t18). Callers use it relatively
    (CC link radius, join tolerance); do not read the value as the lattice
    pitch.
    """
    require_deps()
    tree = tree or cKDTree(xy)
    d, _ = tree.query(xy, k=2, workers=-1)
    return float(np.median(d[:, 1]))


def smooth_majority(lab, nbr, iters, nlab=None, block=200_000):
    """Iterated k-NN majority vote = morphological opening/closing on the hex lattice.

    Verbatim port of segment.py smooth() (self vote breaks ties toward
    stability), computed in row blocks: the flat bincount is N*nlab int64,
    which at f192 x 710k hexes would be ~1.1 GB per iteration unblocked.
    """
    require_deps()
    cur = np.asarray(lab).copy()
    N = len(cur)
    nlab = nlab or int(cur.max()) + 1
    for _ in range(int(iters)):
        nxt = np.empty_like(cur)
        for s in range(0, N, block):
            e = min(s + block, N)
            n = e - s
            base = np.arange(n, dtype=np.int64) * nlab
            flat = (cur[nbr[s:e]].astype(np.int64) + base[:, None]).ravel()
            cnt = np.bincount(flat, minlength=n * nlab).reshape(n, nlab)
            cnt[np.arange(n), cur[s:e]] += 1
            nxt[s:e] = cnt.argmax(1).astype(cur.dtype)
        cur = nxt
    return cur


DOMAIN_KEYS = ("smooth", "min_hex", "alpha", "link_factor", "cos_cut")


def domain_settings(profile, given=None, keys=DOMAIN_KEYS):
    """The partition's runtime parameters `keys`: each value in `given` (not None) wins, else the declared dataset profile's
    domains.<key> (smooth, min_hex, alpha, link_factor, cos_cut; the Xenium P1 pup's 10 / 200 / 90.0 / 1.6 / 0.90). A value
    needed and neither given nor declared raises profiles.ProfileRequired; the profile is not read when every value is given.
    -> {key: value}."""
    from cartoagent_lite import profiles
    given = dict(given or {})
    need = [k for k in keys if given.get(k) is None]
    prof = profiles.load(profile) if need else None
    return {k: (given[k] if given.get(k) is not None else prof.get("domains", k)) for k in keys}


def components(lab, xy, tree, link_factor, pitch=None):
    """Connected components of same-label hexagons linked within link_factor x pitch -> (comp (N,) 0..C-1 numbered
    by descending size, sizes (C,)). Components of one size keep the order of their first hexagon, so the numbers
    do not depend on how the sort breaks ties."""
    require_deps()
    pitch = pitch or median_pitch(xy, tree)
    pairs = tree.query_pairs(r=pitch * float(link_factor), output_type="ndarray")
    if len(pairs):
        same = pairs[lab[pairs[:, 0]] == lab[pairs[:, 1]]]
    else:
        same = np.zeros((0, 2), np.int64)
    G = csr_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(len(lab),) * 2)
    _, comp = connected_components(G, directed=False)
    sizes = np.bincount(comp)
    order = np.argsort(-sizes, kind="stable")
    rank = np.empty(len(sizes), np.int32)
    rank[order] = np.arange(len(sizes), dtype=np.int32)
    return rank[comp], sizes[order]


def connected_domains(lab, xy, tree, min_size=None, link_factor=None, pitch=None, *, profile=None, stable=False):
    """Connected components of same-label hexagons -> (dom (N,), n_kept).

    dom is a compact 0..n_kept-1 relabeling ordered by descending size;
    hexagons in components < min_size get -1 (dropped as fragments).
    min_size / link_factor None -> the declared dataset profile's domains.min_hex / domains.link_factor
    (no profile: profiles.ProfileRequired).
    stable=True: domains of one size keep the order of their first hexagon (components()); the default leaves
    that order to the sort, as the runs of record were made.
    """
    require_deps()
    s = domain_settings(profile, dict(min_hex=min_size, link_factor=link_factor), keys=("min_hex", "link_factor"))
    min_size, link_factor = s["min_hex"], s["link_factor"]
    if stable:
        comp, sizes = components(lab, xy, tree, link_factor, pitch)
        n_kept = int((sizes >= int(min_size)).sum())   # sizes descend, so the kept ones are the first n_kept
        return np.where(comp < n_kept, comp, -1).astype(np.int32), n_kept
    pitch = pitch or median_pitch(xy, tree)
    pairs = tree.query_pairs(r=pitch * link_factor, output_type="ndarray")
    same = pairs[lab[pairs[:, 0]] == lab[pairs[:, 1]]]
    G = csr_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(len(lab),) * 2)
    _, comp = connected_components(G, directed=False)
    sizes = np.bincount(comp)
    keep_ids = np.where(sizes >= min_size)[0]
    keep_ids = keep_ids[np.argsort(-sizes[keep_ids])]
    remap = np.full(len(sizes), -1, np.int32)
    remap[keep_ids] = np.arange(len(keep_ids), dtype=np.int32)
    return remap[comp], len(keep_ids)


def partition_metrics(lab, dom, nbr):
    """The advisor numbers printed per candidate run (not an auto-picker)."""
    require_deps()
    n = len(lab)
    kept = dom >= 0
    cov = float(kept.mean()) if n else 0.0
    sizes = np.bincount(dom[kept]) if kept.any() else np.array([0])
    diff = (lab[:, None] != lab[nbr]).mean() if n else 0.0
    return {
        "n_hex": int(n),
        "n_labels_used": int(len(np.unique(lab))),
        "n_domains": int(dom.max()) + 1 if kept.any() else 0,
        "coverage": round(cov, 4),
        "fragment_frac": round(1 - cov, 4),
        "boundary_density": round(float(diff), 4),
        "median_domain_hex": int(np.median(sizes)),
        "max_domain_hex": int(sizes.max()),
    }


# ── alpha-shape polygonize (domains_to_geojson.py port, verbatim) ────────────

def alpha_shape_polys(pts, alpha):
    """Concave hull rings for a point set (Delaunay, circumradius < alpha).

    Returns closed rings (first == last vertex). A domain with a hole yields
    the hole as a SEPARATE ring stacked as its own polygon, not an interior
    ring — the source behaved the same for all 265 reviewed pup domains.
    """
    require_deps()
    pts = np.asarray(pts, np.float64)
    if len(pts) < 4:
        return []
    try:
        tri = Delaunay(pts)
    except Exception as e:                  # QhullError: a flat set (a 1-wide ribbon along one lattice row) has no area and no ring
        if type(e).__name__ != "QhullError":
            raise
        return []
    s = tri.simplices                        # the circumradius test and the edge count for all triangles at once
    a, b, c = pts[s[:, 0]], pts[s[:, 1]], pts[s[:, 2]]
    la, lb, lc = np.linalg.norm(b - c, axis=1), np.linalg.norm(a - c, axis=1), np.linalg.norm(a - b, axis=1)
    sp = (la + lb + lc) / 2
    ar = np.maximum(sp * (sp - la) * (sp - lb) * (sp - lc), 1e-12) ** 0.5
    keep = s[la * lb * lc / (4 * ar) < alpha]
    if not len(keep):
        return []
    e = np.stack([keep[:, [0, 1]], keep[:, [1, 2]], keep[:, [2, 0]]], axis=1).reshape(-1, 2)
    e = np.sort(e, axis=1)
    uniq, first, counts = np.unique(e, axis=0, return_index=True, return_counts=True)
    bnd = uniq[counts == 1]
    if not len(bnd):
        return []
    bnd = bnd[np.argsort(first[counts == 1], kind="stable")]   # first-seen order, as a loop over the triangles gives
    adj = {}
    for i, j in bnd.tolist():
        adj.setdefault(i, []).append(j)
        adj.setdefault(j, []).append(i)
    rings, seen = [], set()
    for start in list(adj):
        if start in seen:
            continue
        ring, cur, prev = [start], start, None
        seen.add(start)
        while True:
            nxts = [n for n in adj.get(cur, []) if n != prev]
            nxts = [n for n in nxts if n not in seen or n == start]
            if not nxts:
                break
            nxt = nxts[0]
            if nxt == start:
                break
            ring.append(nxt)
            seen.add(nxt)
            prev, cur = cur, nxt
        if len(ring) >= 4:
            rings.append(ring)
    return [[[float(pts[i][0]), float(pts[i][1])] for i in r]
            + [[float(pts[r[0]][0]), float(pts[r[0]][1])]] for r in rings]


# ── UPGMA tissue classes (domain_sharing2.py port, factor-profile deviation) ─

def domain_mean_share(P, dom, n_domains):
    """Mean posterior of every program over each domain's rows -> (n_domains, F) float64; a domain with no row is all 0.
    dom = -1 rows belong to no domain."""
    require_deps()
    dom = np.asarray(dom); ins = np.where(dom >= 0)[0]
    order = ins[np.argsort(dom[ins], kind="stable")]; cnt = np.bincount(dom[ins], minlength=n_domains)
    S = np.zeros((n_domains, P.shape[1])); ends = np.cumsum(cnt); starts = ends - cnt
    for d in np.where(cnt > 0)[0]:                            # per domain, summed in float64, without a float64 copy of all of P
        S[d] = np.asarray(P[order[starts[d]:ends[d]]]).sum(0, dtype=np.float64)
    return S / np.maximum(cnt, 1)[:, None]


def domain_profiles(P, dom, n_domains):
    """Mean posterior per domain -> sqrt -> L2 normalize (cos_sqrtP basis)."""
    require_deps()
    R = np.sqrt(domain_mean_share(P, dom, n_domains))
    R /= np.maximum(np.linalg.norm(R, axis=1, keepdims=True), 1e-12)
    return R


def coarse_families(P, coarse_dom, bed, min_share):
    """Coarse families (thin-tier Amendment 18 §3): a domain d joins program L's family when L's mean share over d reaches
    `min_share` but its bed's does not (over every row of the bed, sub-floor pieces included) — a small tissue the bed-averaged
    profile hides. Several such programs: the one with the largest share in d. The final pipeline's call: thin-tier coarse
    domains inside the A9 peel beds, min_share = the run's C1 floor (0.15).

    coarse_dom (N,) domain id (-1 = none); bed (N,) the containing bed id (-1 = none). Each domain must lie in ONE bed: a domain
    whose rows carry two different bed ids >= 0 is refused (ValueError); a domain with no row in any bed has no family.
    Returns ((N,) program column or -1, number of domains with no bed)."""
    require_deps()
    coarse_dom = np.asarray(coarse_dom); bed = np.asarray(bed)
    n_dom = int(coarse_dom.max()) + 1 if len(coarse_dom) else 0
    D = domain_mean_share(P, coarse_dom, n_dom)
    inb = bed >= 0
    ub, bi = np.unique(bed[inb], return_inverse=True)
    bidx = np.full(len(bed), -1); bidx[inb] = bi
    B = domain_mean_share(P, bidx, len(ub))
    fam = np.full(len(coarse_dom), -1); no_bed = 0
    for d in range(n_dom):
        rows = coarse_dom == d
        if not rows.any(): continue          # an unused id is not a domain (ids need not be contiguous)
        beds = np.unique(bidx[rows & inb])
        if len(beds) > 1:
            raise ValueError(f"coarse domain {d} spans beds {ub[beds].tolist()} — coarse domains must nest in beds")
        if len(beds) == 0:
            no_bed += 1; continue
        hid = (D[d] >= min_share) & (B[beds[0]] < min_share)
        if hid.any():
            fam[rows] = int(np.where(hid)[0][np.argmax(D[d, hid])])
    return fam, no_bed


def upgma_classes(R, cos_cut):
    """Greedy average-linkage on cosine similarity, merge while max >= cos_cut (no default: the CLI takes it from --cos-cut or
    the declared dataset profile's domains.cos_cut, 0.90 on the pup).

    Cut of the merge log — upgma_merges() is the ONE implementation of the
    loop, classes_at() applies the cut. Returns class index per domain as an
    int32 array (callers index and .max() it); classes are ordered by
    descending total membership later at GeoJSON build.
    """
    require_deps()
    return np.asarray(classes_at(len(R), upgma_merges(R), cos_cut), np.int32)


def upgma_merges(R):
    """Full UPGMA merge log to a single root (no cut): [(a, b, sim), ...].

    THE merge loop: the source's hand-rolled UPGMA (cluster-mean similarity
    update) run to the root; a is the absorber, b the absorbed, sim the
    cluster-mean cosine at merge time. Replaying a prefix with
    classes_at(cut=c) reproduces upgma_classes(R, c) exactly (same argmax scan
    order, both stop at the first sim < c).
    """
    require_deps()
    n = len(R)
    S = R @ R.T
    M = S.copy()
    np.fill_diagonal(M, -1)
    alive = list(range(n))
    nmemb = np.ones(n)
    merges = []
    while len(alive) > 1:
        sub = M[np.ix_(alive, alive)]
        f = int(np.argmax(sub))
        a, b = alive[f // len(alive)], alive[f % len(alive)]
        merges.append((a, b, float(sub.max())))
        na, nb = nmemb[a], nmemb[b]
        M[a, :] = (na * M[a, :] + nb * M[b, :]) / (na + nb)
        M[:, a] = M[a, :]
        M[a, a] = -1
        M[b, :] = -1
        M[:, b] = -1
        nmemb[a] = na + nb
        alive.remove(b)
    return merges


def classes_at(n, merges, cut):
    """Replay the merge log while sim >= cut -> cls_of, the same compact class
    indexing as upgma_classes (enumeration of survivors in leaf order).
    ALWAYS a plain list of ints, numpy or not — pure-python on the log, so
    callers without numpy can replay from JSON."""
    cl = [[i] for i in range(n)]
    for a, b, sim in merges:
        if sim < cut:
            break
        cl[a] = cl[a] + cl[b]
        cl[b] = []
    out = [0] * n
    for ci, g in enumerate([g for g in cl if g]):
        for i in g:
            out[i] = ci
    return out


def union_cohesion(n, merges, doms):
    """Sim of the merge that FIRST puts every domain in `doms` in one cluster
    (None if the log never unites them, 1.0 for a single domain).

    For a label hand-merged from several clusters at some cut, the min of the
    per-cluster cohesions over-states how tight it is — the parts only join
    BELOW the cut, and this is that honest height. Pure-python like
    classes_at."""
    want = set(doms)
    if len(want) < 2:
        return 1.0
    cl = [{i} for i in range(n)]
    for a, b, sim in merges:
        cl[a] |= cl[b]
        cl[b] = set()
        if want <= cl[a]:
            return sim
    return None


# ── two-level GeoJSON (DOM.LABEL/D### convention) ────────────────────────────

def class_tokens(dom, cls_of, n_domains):
    """Size-ranked C01.. token per raw UPGMA class index.

    These raw tokens are the STABLE pre-rename keys: the assignments TSV always
    carries them, so a re-run with `--labels` does not rewrite the per-hex
    table. The GeoJSON titles carry the FINAL labels (renamed and possibly
    merged). Consumers that need to go from an assignments row to a GeoJSON
    title join through the labels TSV (`class_token<TAB>label`); without
    `--labels` the two coincide.
    """
    require_deps()
    dom = np.asarray(dom)
    dom_sizes = np.bincount(dom[dom >= 0], minlength=n_domains)
    cls_sizes = {}
    for d in range(n_domains):
        cls_sizes[cls_of[d]] = cls_sizes.get(cls_of[d], 0) + int(dom_sizes[d])
    cls_order = sorted(cls_sizes, key=lambda c: -cls_sizes[c])
    return {c: f"C{r + 1:02d}" for r, c in enumerate(cls_order)}, cls_sizes, cls_order, dom_sizes


def build_partition_geojson(xy, P, factor_ids, dom, cls_of, n_domains, alpha,
                            labels=None, alias_map=None, source_note=""):
    """FeatureCollection: one feature per domain (DOM.<CLS>/D###) + one per
    class (DOM.<CLS>, MultiPolygon over member rings). Class tokens default to
    C01.. by size rank; `labels` (class token -> human label) renames them —
    the labeling loop's re-entry point. The repo GeoJSON is the hierarchy SSOT
    (the CartoScope Asset schema has no parent/group field).
    """
    require_deps()
    cls_token, cls_sizes, cls_order, dom_sizes = class_tokens(dom, cls_of, n_domains)
    if labels:
        cls_token = {c: labels.get(t, t) for c, t in cls_token.items()}
    # Two tokens mapped to the same label = a MERGE: group by final label so the
    # class feature is emitted once (duplicate titles break deleteRois).
    merged_sizes, merged_order = {}, []
    for c in cls_order:
        t = cls_token[c]
        if t not in merged_sizes:
            merged_order.append(t)
        merged_sizes[t] = merged_sizes.get(t, 0) + cls_sizes[c]
    cls_order = merged_order

    def top_factors(d, k=5):
        prof = P[dom == d].mean(0)
        idx = np.argsort(-prof)[:k]
        out = []
        for i in idx:
            fid = int(factor_ids[i])
            name = (alias_map or {}).get(fid) or (alias_map or {}).get(str(fid)) or ""
            out.append(f"{fid}{':' + name if name else ''}:{prof[i]:.3f}")
        return "|".join(out)

    feats, class_rings = [], {}
    dropped_doms, dropped_cls = [], []
    for d in range(n_domains):
        pts = xy[dom == d]
        rings = alpha_shape_polys(pts, alpha)
        if not rings:
            dropped_doms.append(f"D{d + 1:03d}")
            continue
        rings.sort(key=len, reverse=True)
        tok = cls_token[cls_of[d]]
        class_rings.setdefault(tok, []).extend(rings)
        feats.append({
            "type": "Feature",
            "geometry": {"type": "MultiPolygon", "coordinates": [[r] for r in rings]},
            "properties": {
                "title": f"DOM.{tok}/D{d + 1:03d}",
                "level": "domain",
                "domain_id": int(d + 1),
                "class_token": tok,
                "n_hex": int(dom_sizes[d]),
                "top_factors": top_factors(d),
                "source": source_note,
            },
        })
    for tok in cls_order:
        rings = class_rings.get(tok)
        if not rings:
            dropped_cls.append(tok)
            continue
        members = [f["properties"]["domain_id"] for f in feats
                   if f["properties"]["level"] == "domain" and f["properties"]["class_token"] == tok]
        feats.append({
            "type": "Feature",
            "geometry": {"type": "MultiPolygon", "coordinates": [[r] for r in rings]},
            "properties": {
                "title": f"DOM.{tok}",
                "level": "class",
                "class_token": tok,
                "n_domains": len(members),
                "n_hex": int(merged_sizes[tok]),
                "member_domains": ",".join(f"D{m:03d}" for m in members),
                "source": source_note,
            },
        })
    if dropped_doms or dropped_cls:
        raise SystemExit(
            f"alpha={alpha} yielded no rings for {len(dropped_doms)} domain(s) "
            f"{','.join(dropped_doms) or '-'} and {len(dropped_cls)} class(es) "
            f"{','.join(dropped_cls) or '-'}; the assignments table still "
            "assigns hexes to them, so GeoJSON and TSV would stop being the "
            "ONE mapping. Re-run with a larger --alpha (or a larger --min-hex "
            "to drop the sliver domains outright).")
    return {"type": "FeatureCollection", "features": feats}


def render_partition(xy, dom, cls_of, path, dpi=150, labels=None):
    """Quick local map for the inspect step (matplotlib, guarded)."""
    require_deps()
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib missing — skipping render", file=sys.stderr)
        return None
    kept = dom >= 0
    if not kept.any() or len(cls_of) == 0:
        print("no kept domains — skipping render", file=sys.stderr)
        return None
    cls_hex = np.where(kept, cls_of[np.maximum(dom, 0)], -1)
    n_cls = int(cls_of.max()) + 1
    tok, _, _, _ = class_tokens(dom, cls_of, int(dom.max()) + 1)
    if labels:
        tok = {c: labels.get(t, t) for c, t in tok.items()}
    cmap = plt.get_cmap("tab20", max(n_cls, 1))
    fig, ax = plt.subplots(figsize=(10, 16))
    ax.scatter(xy[~kept, 0], xy[~kept, 1], s=0.3, c="0.85", linewidths=0)
    ax.scatter(xy[kept, 0], xy[kept, 1], s=0.3, c=cls_hex[kept], cmap=cmap, linewidths=0)
    for c in range(n_cls):
        m = kept & (cls_hex == c)
        if m.any():
            cx, cy = xy[m, 0].mean(), xy[m, 1].mean()
            ax.text(cx, cy, tok.get(c, f"c{c}"), fontsize=7, ha="center",
                    bbox=dict(fc="white", alpha=0.6, lw=0, pad=1))
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_title(os.path.basename(path))
    fig.tight_layout()
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    return path


# ── CLI ──────────────────────────────────────────────────────────────────────

def main(argv=None):
    require_deps()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--catalog", help="catalog name in catalogs.json (for export + aliases)")
    ap.add_argument("--model", required=True, help="model id, e.g. t18-f192")
    ap.add_argument("--hex-tsv", help="existing hex-layer TSV (skips export)")
    ap.add_argument("--workdir", default="domain_partition", help="output directory")
    ap.add_argument("--smooth", type=int, default=None, help="majority-vote iterations (default: the profile's domains.smooth)")
    ap.add_argument("--min-hex", type=int, default=None, help="min hexagons per domain (default: the profile's domains.min_hex)")
    ap.add_argument("--alpha", type=float, default=None,
                    help="alpha-shape radius in dataset coordinate units "
                         "(um for the shipped catalogs; default: the profile's domains.alpha)")
    ap.add_argument("--link-factor", type=float, default=None,
                    help="CC link radius / hex pitch (default: the profile's domains.link_factor)")
    ap.add_argument("--cos-cut", type=float, default=None, help="UPGMA cos_sqrtP merge cut (default: the profile's domains.cos_cut)")
    ap.add_argument("--labels", help="TSV class_token<TAB>label to rename classes (labeling loop)")
    ap.add_argument("--zoom", type=int, help="export zoom override")
    ap.add_argument("--no-render", action="store_true")
    from cartoagent_lite import profiles
    profiles.add_cli_arg(ap)                     # a value given on the command line wins over the profile's
    args = ap.parse_args(argv)
    s = domain_settings(args.profile, dict(smooth=args.smooth, min_hex=args.min_hex, alpha=args.alpha,
                                           link_factor=args.link_factor, cos_cut=args.cos_cut))   # refuse before any export / IO
    args.smooth, args.min_hex, args.alpha, args.link_factor, args.cos_cut = (s[k] for k in DOMAIN_KEYS)

    os.makedirs(args.workdir, exist_ok=True)
    hex_tsv = args.hex_tsv or os.path.join(args.workdir, f"hex_{args.model}.tsv")
    alias_map = None
    if args.catalog:
        from cartoagent_lite.catalogs import get_catalog
        from cartoagent_lite.roi_annotate import fetch_alias_ai, load_alias_map
        cfg = get_catalog(args.catalog)
        if args.model not in cfg["decode_ids"]:
            raise SystemExit(
                f"model '{args.model}' is not in catalog '{args.catalog}'. "
                f"Available: {', '.join(cfg['decode_ids'])}")
        stamp = hex_tsv + ".source"  # line 1: catalog_id, line 2: export zoom
        want_zoom = args.zoom or cfg["zoom"]
        if not os.path.exists(hex_tsv):
            # atomic BOTH ways: the multi-hundred-MB export is the real
            # interruption window — a killed export must not leave a
            # truncated table the next run "reuses" (unstamped, note only) —
            # and an interrupted stamp write must not leave an empty file
            # that later reads as a '' catalog mismatch
            try:
                run_export_hex(dataset_base(cfg), args.model, hex_tsv + ".tmp", want_zoom)
            except BaseException:
                if os.path.exists(hex_tsv + ".tmp"):
                    os.unlink(hex_tsv + ".tmp")
                raise
            os.replace(hex_tsv + ".tmp", hex_tsv)
            with open(stamp + ".tmp", "w") as fh:
                fh.write(f"{cfg['catalog_id']}\n{want_zoom}\n")
            os.replace(stamp + ".tmp", stamp)
        elif os.path.exists(stamp):
            lines = open(stamp).read().splitlines()
            was = lines[0].strip() if lines else ""
            if was != cfg["catalog_id"]:
                raise SystemExit(
                    f"{hex_tsv} was exported from catalog_id '{was}' but --catalog "
                    f"{args.catalog} is '{cfg['catalog_id']}' — registry model ids "
                    "collide across catalogs, so this cache is another dataset. "
                    f"Delete {hex_tsv} and {stamp}, or use a different --workdir.")
            # the hex lattice is zoom-specific: a zoom-12 run silently reusing a
            # zoom-18 export would report metrics of a lattice it never built.
            # Pre-upgrade sidecars carry no zoom line — reuse is allowed but SAID.
            was_zoom = lines[1].strip() if len(lines) > 1 else ""
            if was_zoom and was_zoom != str(want_zoom):
                raise SystemExit(
                    f"{hex_tsv} was exported at zoom {was_zoom} but this run wants "
                    f"zoom {want_zoom} — the hex lattice is zoom-specific, so this "
                    f"cache is a different lattice. Delete {hex_tsv} and {stamp}, "
                    "or use a different --workdir.")
            print(f"reusing existing {hex_tsv} (stamp OK: catalog '{was}'"
                  + (f", zoom {was_zoom}" if was_zoom
                     else ", zoom unstamped — pre-upgrade sidecar") + ")",
                  file=sys.stderr)
        else:
            print(f"reusing existing {hex_tsv}; the cache is not catalog-stamped "
                  f"(no {os.path.basename(stamp)} sidecar — fresh exports write "
                  f"one) — ensure it was exported from catalog '{args.catalog}' "
                  "(registry model ids collide across catalogs)", file=sys.stderr)
        try:
            alias_path = fetch_alias_ai(cfg, args.model, cache_dir=args.workdir)
            alias_map = load_alias_map(alias_path) if alias_path else None
        except Exception as e:  # aliases are evidence garnish, never a blocker
            print(f"alias fetch failed ({e}) — continuing without", file=sys.stderr)
    elif not os.path.exists(hex_tsv):
        raise SystemExit("need --catalog (to export) or an existing --hex-tsv")

    print(f"Loading {hex_tsv}", file=sys.stderr)
    xy, P, factor_ids, lab0 = load_hex_table(hex_tsv)
    tree, nbr = knn(xy)
    pitch = median_pitch(xy, tree)
    lab = smooth_majority(lab0, nbr, args.smooth, nlab=P.shape[1])
    dom, n_domains = connected_domains(lab, xy, tree, args.min_hex, args.link_factor, pitch)
    print(f"GATE domains.min_hex={args.min_hex}: {int((dom < 0).sum()):,} of {len(dom):,} hexagons in components under it "
          f"(dropped as fragments); {n_domains} domains kept", file=sys.stderr)
    met = partition_metrics(lab, dom, nbr)
    met.update(model=args.model, smooth=args.smooth, min_hex=args.min_hex,
               hex_pitch=round(pitch, 2))
    print(json.dumps(met, indent=2))

    R = domain_profiles(P, dom, n_domains)
    cls_of = upgma_classes(R, args.cos_cut)
    print(f"classes: {cls_of.max() + 1 if n_domains else 0} (cut {args.cos_cut})")

    labels = None
    if args.labels:
        labels, n_bad = {}, 0
        with open(args.labels) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2 or not parts[1].strip():
                    n_bad += 1
                    continue
                labels[parts[0]] = parts[1]
        if n_bad:
            print(f"{args.labels}: skipped {n_bad} line(s) with no tab-separated "
                  "label (hand-edited file — check for stray tokens)", file=sys.stderr)
    stem = f"partition_{args.model}_s{args.smooth}_m{args.min_hex}"
    note = (f"FICTURE {args.model} argmax + {args.smooth}x 6NN majority, "
            f"min {args.min_hex} hex, alpha={args.alpha} dataset units "
            f"(um for the shipped catalogs), cos_cut={args.cos_cut}")
    gj = build_partition_geojson(xy, P, factor_ids, dom, cls_of, n_domains,
                                 args.alpha, labels, alias_map, note)
    gj_path = os.path.join(args.workdir, stem + ".geojson")
    with open(gj_path, "w") as fh:
        json.dump(gj, fh)
    n_dom_feats = sum(1 for f in gj["features"] if f["properties"]["level"] == "domain")
    n_cls_feats = len(gj["features"]) - n_dom_feats
    print(f"WROTE {gj_path} ({n_dom_feats} domains + {n_cls_feats} classes)")

    asg_path = os.path.join(args.workdir, stem + "_assignments.tsv.gz")
    tok, _, _, _ = class_tokens(dom, cls_of, n_domains)
    with gzip.open(asg_path, "wt") as fh:
        fh.write("x\ty\tfactor\tdomain\tclass\n")
        for i in range(len(xy)):
            c = tok[cls_of[dom[i]]] if dom[i] >= 0 else "-"
            fh.write(f"{xy[i, 0]:.2f}\t{xy[i, 1]:.2f}\t{factor_ids[lab[i]]}\t"
                     f"{dom[i] + 1 if dom[i] >= 0 else 0}\t{c}\n")
    print(f"WROTE {asg_path}")

    if not args.no_render:
        png = render_partition(xy, dom, cls_of, os.path.join(args.workdir, stem + "_map.png"),
                               labels=labels)
        if png:
            print(f"WROTE {png}")


if __name__ == "__main__":
    main()
