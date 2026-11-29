#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-16 with cartoagent_lite/tree_regions.py (port of earlier prototype code by the same author (not distributed):
#   mixture tree / class cut self-tests). OFFLINE, synthetic (numpy default_rng, fixed seeds). SKIPS (exit 0) when numpy/scipy
#   are absent.
"""cartoagent_lite.tree_regions on synthetic data.

  - ward_tree: with every pair linked, its merge heights are scipy's Ward heights and the sum of d^2 / 2 is the total sum of
    squares; on two strips 3 pitch apart it gives two fragments, every merge joins two clusters that share an edge, and a
    2-row fragment has no merges
  - prune_path (two tissues side by side): full coverage at every λ, some λ gives exactly the two tissues, regions nest
    across λ, a 1-2-row fragment is one region at every λ
  - sym_match / rand_index: identical labels score 1, a constant scores < 1, the [0,0,-1] vs [-1,0,0] case is 1/3 at full
    region sizes, a big region holding a small structure scores low; Rand is 1 on relabelled copies
  - class_cut: 3 serial near-copy sections keep their tissues apart where the within-section gap cut merges them; one
    section is kit.gap_cut exactly
  - consensus: column-permuted noisy seeds are aligned back to seed 1
  - harmonize: its three status strings
  - build on two offset copies of a 6 x 6-block slide (24 tissues: 12 covering two blocks, 12 alone; K = 25 seed fits whose
    posteriors encode the tissue, factor 24 technical and used in the second copy only): region files cover every hex row
    in the peel format, 24 classes each spanning both copies, the technical factor excluded (and nothing excluded on one
    section), the coarsest grid λ with >= min_classes chosen, a class's top genes are its tissue's markers; > 1 % missing
    seed rows and a λ off the grid refuse
  - choose_lambda: no λ reaching min_classes refuses, naming every row

Run: python3 tests/test_tree_regions.py
"""
import json
import os
import shutil
import sys
import tempfile
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_tree_regions: numpy/scipy not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import kit  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite import tree_regions as TR  # noqa: E402

QUIET = lambda m: None  # noqa: E731
# Every assertion below was written for the pup defaults: run it under the pup profile, named explicitly.
PUP = profiles.load("pup_xenium5k")
_, PS = TR.settings(PUP)                         # the required tree_regions values (lams = the λ grid)
LAMS = PS["lams"]
TECHS = TR.tech_settings(PUP)                    # the technical-factor detector's settings (regex, extra, top, ...)
NB, BS, PITCH, KF, NT = 6, 9, 18.0, 25, 24       # blocks per side, hexagons per block side, pitch (um = raw), factors, tissues
NG = 60                                          # tissue genes g0..g59; then the technical genes
TECH = ["Rpl1", "Rpl2", "Rpl3", "Rps1", "Rps2", "mt-Co1", "mt-Nd1", "Rplp9"]


def lattice(n, pitch=PITCH):
    ii, jj = (a.ravel() for a in np.meshgrid(np.arange(n), np.arange(n)))
    return (ii + 0.5 * (jj % 2)) * pitch, jj * pitch * np.sqrt(3) / 2, ii, jj


# ------------------------------------------------------------------ ward_tree --------------------------------------
def test_ward_matches_scipy():
    from scipy.cluster.hierarchy import ward
    rng = np.random.default_rng(0)
    X = np.r_[rng.normal(0, 0.3, (20, 4)), rng.normal(1, 0.3, (20, 4))]
    xy = rng.random((40, 2))
    frags = TR.ward_tree(X, xy, 10.0)
    assert len(frags) == 1, len(frags)
    rows, ch, d = frags[0]
    assert ch.shape == (39, 2) and d.shape == (39,), (ch.shape, d.shape)
    Z = ward(X[rows])
    assert np.allclose(np.sort(d), np.sort(Z[:, 2]), rtol=1e-9), (np.sort(d)[-3:], np.sort(Z[:, 2])[-3:])
    sse = ((X - X.mean(0)) ** 2).sum()
    assert abs((d ** 2 / 2).sum() - sse) < 1e-9 * sse, ((d ** 2 / 2).sum(), sse)
    used = set(ch.ravel().tolist())
    assert used == set(range(2 * 40 - 2)), "every node but the root is merged exactly once"


def test_ward_connectivity():
    rng = np.random.default_rng(0)
    x, y, ii, jj = lattice(12)
    keep = (jj < 4) | (jj >= 7)                     # two strips: rows 0-3 and 7-11 (3 rows of glass ~ 3 pitch apart)
    xy = np.column_stack([x, y])[keep]
    xy = np.r_[xy, [[1000.0, 1000.0], [1000.0 + PITCH, 1000.0]]]     # a 2-row fragment far away
    X = rng.random((len(xy), 3))
    frags = TR.ward_tree(X, xy, TR.LINK * PITCH)
    sizes = sorted(len(f[0]) for f in frags)
    assert sizes == [2, 48, 60], sizes
    from scipy.spatial import cKDTree
    edges = set(map(tuple, cKDTree(xy).query_pairs(r=TR.LINK * PITCH, output_type="ndarray").tolist()))
    for rows, ch, d in frags:
        if len(rows) == 2:
            assert ch.shape == (0, 2) and d.shape == (0,), "a 2-row fragment has no merges"
            continue
        m = len(rows)
        members = {i: {int(rows[i])} for i in range(m)}
        for s, (a, b) in enumerate(ch):
            A, B = members.pop(int(a)), members.pop(int(b))
            assert any((min(p, q), max(p, q)) in edges for p in A for q in B), f"merge {s} joins clusters with no edge"
            members[m + s] = A | B
        assert len(members) == 1


# ------------------------------------------------------------------ prune_path (two tissues) -----------------------
def test_prune_path():
    rng = np.random.default_rng(0)
    n = 60
    X = np.r_[rng.normal(0, .05, (30, 3)), rng.normal(1, .05, (30, 3))]
    xy = np.column_stack([np.arange(n) * PITCH, np.zeros(n)])          # a 1-D strip: tissue 1 then tissue 2
    frags = TR.ward_tree(X, xy, TR.LINK * PITCH)
    assert len(frags) == 1 and len(frags[0][1]) == n - 1
    frags = frags + [(np.array([n]), np.zeros((0, 2), np.int64), np.zeros(0)),
                     (np.array([n + 1, n + 2]), np.zeros((0, 2), np.int64), np.zeros(0))]
    lab, rr = TR.prune_path(frags, 1.0, LAMS)
    L = len(LAMS)
    assert lab.shape == (L, n + 3) and (lab >= 0).all(), "coverage at every λ"
    o = np.argsort(rr)
    lab = lab[:, o]
    two = [li for li in range(L) if len(np.unique(lab[li, :n])) == 2]
    assert two, "some λ gives exactly the two tissues"
    T = lab[two[0], :n]
    assert len(np.unique(T[:30])) == 1 and len(np.unique(T[30:])) == 1 and T[0] != T[-1], "the two tissues"
    for li in range(1, L):                                                # nesting
        fine, coarse = lab[li - 1], lab[li]
        for r in np.unique(fine):
            assert len(np.unique(coarse[fine == r])) == 1, f"λ {li}: a finer region spans two coarser ones"
    for li in range(L):                                                   # small fragments: one region each, never shared
        assert lab[li, n + 1] == lab[li, n + 2] and lab[li, n] != lab[li, n + 1]
        assert not np.isin(lab[li, n:], lab[li, :n]).any()
    R = TR.region_path({0: frags[:1], 1: frags[1:]}, n + 4, 1.0, LAMS)   # row n + 3 is in no tree
    assert R.shape == (L, n + 4) and (R[:, :n + 3] >= 0).all() and (R[:, n + 3] == -1).all()
    assert all(not np.isin(R[li, n:n + 3], R[li, :n]).any() for li in range(L)), "sections get disjoint region ids"


def test_section_trees_skip():
    rng = np.random.default_rng(0)
    x, y, _, _ = lattice(10)
    xy = np.r_[np.column_stack([x, y]), np.column_stack([x[:10], y[:10]]) + 5000.0]
    sec = np.r_[np.zeros(100, int), np.ones(10, int)]
    C = rng.dirichlet(np.ones(5), len(xy))
    intis = np.ones(len(xy), bool)
    intis[5] = False
    trees, skipped = TR.section_trees(C, xy, sec, intis, PITCH, min_rows=PS["min_section_rows"])
    assert list(trees) == [0] and skipped == {1: 10}, (list(trees), skipped)
    rows = np.concatenate([f[0] for f in trees[0]])
    assert sorted(rows.tolist()) == [i for i in range(100) if i != 5], "tree rows = the section's in-tissue rows"


# ------------------------------------------------------------------ sym_match / rand_index ---------------------------
def test_sym_match_rand():
    L = np.r_[np.zeros(30, int), np.ones(30, int)]
    assert TR.sym_match(L, L) == (1.0, 1.0)
    assert TR.sym_match(L, np.zeros(60, int))[0] < 1
    s, cov = TR.sym_match(np.array([0, 0, -1]), np.array([-1, 0, 0]))
    assert abs(s - 1 / 3) < 1e-9 and abs(cov - 1 / 3) < 1e-9, (s, cov)
    big = np.r_[np.zeros(45, int), np.ones(15, int)]
    small = np.full(60, -1)
    small[:10] = 0
    s, cov = TR.sym_match(big, small)
    assert s < 0.3 and abs(cov - 10 / 60) < 1e-12, (s, cov)
    assert np.isnan(TR.sym_match(np.full(4, -1), np.zeros(4, int))[0])
    rng = np.random.default_rng(0)
    a = rng.integers(0, 5, 200)
    perm = rng.permutation(5) + 10
    assert TR.rand_index(a, perm[a]) == 1.0
    assert TR.rand_index(a, rng.integers(0, 5, 200)) < 0.9
    # Rand by pair counting on a small case
    a, b = np.array([0, 0, 1, 1, 2]), np.array([0, 0, 0, 1, 1])
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    want = sum((a[i] == a[j]) == (b[i] == b[j]) for i, j in pairs) / len(pairs)
    assert abs(TR.rand_index(a, b) - want) < 1e-12, (TR.rand_index(a, b), want)


# ------------------------------------------------------------------ class_cut ----------------------------------------
def test_class_cut_serial_collapse():
    rng = np.random.default_rng(0)
    T, S, U = 30, 3, 10
    base = rng.gamma(0.3, 1.0, (T, 24))
    base = 0.3 * base.mean(0) + 0.7 * base
    P = np.vstack([np.vstack([base * np.exp(0.1 * rng.standard_normal(base.shape)), rng.gamma(0.3, 1.0, (U, 24))])
                   for _ in range(S)])
    s = np.repeat(np.arange(S), T + U)
    w, C = kit.gap_cut(P, sections=s, profile=PUP)
    c, _ = TR.class_cut(P, s, profile=PUP)
    nw = len(np.unique(kit.kit_classes(C, w)))
    nc = len(np.unique(kit.kit_classes(C, c)))
    assert abs(nc - (T + S * U)) <= 2 and nw < nc - 10, (w, nw, c, nc)
    c2, _, info = TR.class_cut(P, s, detail=True, profile=PUP)
    assert c2 == c and info["rule"] == "cross-section" and info["own_cut"] == w and info["cross_cut"] == c, info
    assert info["own_band"] > 0 and info["cross_band"] > 0, info
    # the own-section rule finds no cut (6 tissues x 3 copies + 9 one-section regions): the cut is the cross-section rule's,
    # and the detail says so
    rng = np.random.default_rng(0)
    b6 = rng.gamma(0.3, 1.0, (6, 24))
    b6 = 0.3 * b6.mean(0) + 0.7 * b6
    P6 = np.vstack([b6 * np.exp(0.1 * rng.standard_normal(b6.shape)) for _ in range(3)] + [rng.gamma(0.3, 1.0, (9, 24))])
    s6 = np.r_[np.repeat(np.arange(3), 6), np.zeros(9, int)]
    c6, _, i6 = TR.class_cut(P6, s6, detail=True, profile=PUP)
    assert kit.gap_cut(P6, sections=s6, profile=PUP)[0] is None and c6 is not None, (c6, i6)
    assert i6["rule"] == "cross-section" and i6["own_cut"] is None and i6["cross_cut"] == c6, i6
    return P, T, U


def test_class_cut_single_section_unchanged(P, T, U):
    P1 = P[:T + U]
    s1 = np.zeros(len(P1), int)
    assert TR.class_cut(P1, s1, profile=PUP)[0] == kit.gap_cut(P1, sections=s1, profile=PUP)[0]
    info = TR.class_cut(P1, s1, detail=True, profile=PUP)[2]
    assert info["cross_cut"] is None and info["cross_band"] is None and info["rule"] in ("own-section", None), info


# ------------------------------------------------------------------ consensus ----------------------------------------
def test_consensus_alignment():
    rng = np.random.default_rng(0)
    N, K, G = 500, 8, 40
    M1 = rng.gamma(0.5, 1.0, (K, G))
    M1 /= M1.sum(1, keepdims=True)
    P1 = rng.dirichlet(np.ones(K) * 0.5, N)
    P, M, perms = [P1], [M1], []
    for _ in range(2):
        pm = rng.permutation(K)                     # seed-k column pm[j] holds seed-1 factor j
        Pk = np.zeros_like(P1)
        Pk[:, pm] = P1 + rng.normal(0, 0.01, P1.shape)
        Mk = np.zeros_like(M1)
        Mk[pm] = M1 * np.exp(rng.normal(0, 0.05, M1.shape))
        P.append(Pk)
        M.append(Mk)
        perms.append(pm)
    C, got = TR.consensus(P, M)
    assert np.array_equal(got[0], np.arange(K))
    for k in (1, 2):
        assert np.array_equal(got[k], perms[k - 1]), (got[k], perms[k - 1])
    assert np.abs(C - P1).max() < 0.05, np.abs(C - P1).max()
    try:
        TR.consensus([P1, P1[:10]], [M1, M1])
    except AssertionError:
        pass
    else:
        raise AssertionError("rows must be equal across seeds")


# ------------------------------------------------------------------ harmonize ----------------------------------------
def region_fixture(rng, T=24, per=3, sections=2, rows=12):
    """Regions of `rows` rows each: per tissue `per` regions per section, compositions = tissue profile x jitter."""
    base = np.ones((T, T)) + 6 * np.eye(T)
    reg, sec, comp = [], [], []
    rid = 0
    for q in range(sections):
        for t in range(T):
            for _ in range(per if t < T // 2 else 1):
                p = base[t] * np.exp(rng.normal(0, 0.12, T))
                comp.append(np.tile(p / p.sum(), (rows, 1)))
                reg += [rid] * rows
                sec += [q] * rows
                rid += 1
    return np.array(reg), np.array(sec), np.vstack(comp)


def test_harmonize_status():
    rng = np.random.default_rng(0)
    reg, sec, comp = region_fixture(rng)
    cls, st = TR.harmonize(reg, sec, comp, 10, maxreg=5, profile=PUP)
    assert st.startswith("too many regions (") and (cls == -1).all(), st
    m = reg < 15
    cls, st = TR.harmonize(reg[m], sec[m], comp[m], 10, maxreg=PS["maxreg"], profile=PUP)
    assert st == "no clean cut" and (cls == -1).all(), st
    cls, st = TR.harmonize(reg, sec, comp, 10, maxreg=PS["maxreg"], profile=PUP)
    assert st.startswith("cut 0.") and st.endswith(f"{len(np.unique(cls[cls >= 0]))} classes"), st
    cls2, st2 = TR.harmonize(reg, sec, comp, 13, maxreg=PS["maxreg"], profile=PUP)   # every region below min_hex
    assert st2 == "no clean cut" and (cls2 == -1).all(), st2


def test_choose_lambda_refuses():
    rows = [dict(lam=10.0, regions=500, kept_regions=30, cut=0.9, classes=12, status="cut 0.900, 12 classes"),
            dict(lam=100.0, regions=40, kept_regions=30, cut=None, classes=0, status="no clean cut")]
    assert TR.choose_lambda(rows, 10) == 10.0
    try:
        TR.choose_lambda(rows, 40)
    except ValueError as e:
        assert "λ 10:" in str(e) and "λ 100:" in str(e) and "no clean cut" in str(e), e
    else:
        raise AssertionError("no λ with >= 40 classes must refuse")
    # target_classes: nearest on a log scale, no-cut rows skipped, a tie goes to the larger λ, min_classes ignored
    def r(lam, ncl, cut=0.5):
        return dict(lam=lam, regions=ncl * 3, kept_regions=ncl * 2, cut=cut, classes=ncl, status=f"{ncl} classes")
    rows = [r(10.0, 160), r(100.0, 80), r(1000.0, 40), r(10000.0, 20), r(100000.0, 60, cut=None)]
    assert TR.choose_lambda(rows, target_classes=60) == 100.0      # |log 80/60| < |log 40/60|; the 60-class row has no cut
    assert TR.choose_lambda(rows, target_classes=1000) == 10.0
    assert TR.choose_lambda(rows, 500, target_classes=20) == 10000.0
    assert TR.choose_lambda([r(10.0, 20), r(100.0, 80)], target_classes=40) == 100.0   # 20 and 80 equidistant from 40
    assert TR.choose_lambda([r(10.0, 9), r(100.0, 4)], target_classes=6) == 100.0      # 9/6 = 6/4: an exact tie, not a float one
    # finer than the class-count peak the cut merges regions back into fewer classes: never chosen, even when nearest
    fine_side = [r(10.0, 75), r(100.0, 160), r(1000.0, 114), r(10000.0, 54), r(100000.0, 30)]
    assert TR.choose_lambda(fine_side, target_classes=80) == 1000.0, "picked the fine-side collapse"   # 114 (1.43x) beats 54 (1.48x); 75 is fine-side
    assert TR.choose_lambda(fine_side, target_classes=200) == 100.0                     # the peak itself is on the branch
    # far coarse the count can climb again (leftover pieces): the branch ends at the coarse-side minimum
    coarse_up = [r(100.0, 160), r(1000.0, 78), r(10000.0, 33), r(100000.0, 15), r(1e6, 20), r(1e7, 34)]
    assert TR.choose_lambda(coarse_up, target_classes=40) == 10000.0, "picked the coarse-end uptick"
    # a small wiggle inside the branch (112 -> 114) does not end it
    wiggle = [r(100.0, 160), r(1000.0, 112), r(10000.0, 114), r(100000.0, 54), r(1e6, 30)]
    assert TR.choose_lambda(wiggle, target_classes=60) == 100000.0, "a wiggle cut the branch short"
    try:
        TR.choose_lambda([r(10.0, 0, cut=None)], target_classes=40)
    except ValueError as e:
        assert "λ 10:" in str(e), e
    else:
        raise AssertionError("no clean cut must refuse with a target too")


# ------------------------------------------------------------------ build --------------------------------------------
def write_slide(d, seed=0, copies=2, drop_seed3=0.0):
    """Two offset copies of a 6 x 6-block slide (BS x BS hexagons per block) as a punkst hex file + feature file + three
    K = 25 seed fits and models. Tissue t: factor t (posteriors) and 8 marker genes (counts). Factor 24 is technical: its
    model's top genes are TECH, and only the second copy uses it. -> dict(tis, copy, markers, feats, x, y)."""
    rng = np.random.default_rng(seed)
    n = NB * BS
    x, y, ii, jj = lattice(n)
    blk = (jj // BS) * NB + ii // BS
    bi, bj = np.arange(NB * NB) % NB, np.arange(NB * NB) // NB
    while True:                                                       # a two-block tissue's blocks never touch
        tis_of_blk = rng.permutation(np.r_[np.repeat(np.arange(12), 2), np.arange(12, NT)])
        same = (tis_of_blk[:, None] == tis_of_blk[None, :]) & ~np.eye(NB * NB, dtype=bool)
        touch = (np.abs(bi[:, None] - bi[None, :]) <= 1) & (np.abs(bj[:, None] - bj[None, :]) <= 1)
        if not (same & touch).any():
            break
    feats = [f"g{g}" for g in range(NG)] + TECH
    F = len(feats)
    markers = np.vstack([rng.choice(NG, 8, replace=False) for _ in range(NT)])
    gprof = np.full((NT, F), 1.0)
    gprof[:, NG:] = 0.2
    for t in range(NT):
        gprof[t, markers[t]] += 6.0
    gprof /= gprof.sum(1, keepdims=True)
    theta = np.ones((NT, KF)) + 20 * np.eye(NT, KF)                   # tissue compositions (cos ~0.7 apart); factor 24 off
    theta[:, NT] = 1e-3
    X, Y, TIS, CP, POST, CNT = [], [], [], [], [], []
    jit = np.exp(rng.normal(0, 0.12, (NB * NB, KF)))                  # per-block jitter: same-tissue blocks ~0.99 apart
    for c in range(copies):                                           # (a block and its copy share it: twins ~1)
        th = theta[tis_of_blk[blk]] * jit[blk]
        if c == 1:
            th[:, NT] = 0.35 * th[:, :NT].sum(1) / (1 - 0.35)           # the technical factor: 35 % of every second-copy row
        p = th * np.exp(rng.normal(0, 0.05, th.shape))
        POST.append(p / p.sum(1, keepdims=True))
        CNT.append(rng.poisson(gprof[tis_of_blk[blk]] * 60))
        X.append(x + c * (n * PITCH + 600.0))
        Y.append(y)
        TIS.append(tis_of_blk[blk])
        CP.append(np.full(len(x), c))
    x, y, tis, cp, post, cnt = (np.concatenate(v) for v in (X, Y, TIS, CP, POST, CNT))
    keys = [f"{i:08x}" for i in range(len(x))]
    with open(f"{d}/hex.txt", "w") as fh:
        for i in range(len(x)):
            nz = np.flatnonzero(cnt[i])
            fh.write(f"{keys[i]}\t{x[i] + 0.3 * PITCH:.4f}\t{y[i]:.4f}\t{len(nz)}\t{cnt[i].sum()}\t"
                     + "\t".join(f"{g} {cnt[i, g]}" for g in nz) + "\n")
    with open(f"{d}/feat.tsv", "w") as fh:
        fh.write("#feature\tcount\n" + "".join(f"{g}\t{cnt[:, j].sum()}\n" for j, g in enumerate(feats)))
    beta = np.full((F, KF), 0.5)
    beta[:, :NT] = gprof.T * 1000
    beta[NG:, NT] = 1000.0                                            # factor 24: the technical genes on top
    dropped = np.arange(len(x)) % 199 == 5                             # punkst drops a few rows
    for s in (1, 2, 3):
        pm = np.arange(KF) if s == 1 else rng.permutation(KF)         # seed-s column pm[j] holds seed-1 factor j
        Ps = np.zeros_like(post)
        Ps[:, pm] = post * np.exp(rng.normal(0, 0.02, post.shape))
        Ps /= Ps.sum(1, keepdims=True)
        Bs = np.zeros_like(beta)
        Bs[:, pm] = beta * np.exp(rng.normal(0, 0.02, beta.shape))
        drop = dropped | ((rng.random(len(x)) < drop_seed3) if s == 3 else False)
        with open(f"{d}/s{s}.results.tsv", "w") as fh:
            fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(KF))) + "\n")
            for i in np.flatnonzero(~drop):
                fh.write(f"{keys[i]}\t{x[i]:.4f}\t{y[i]:.4f}\t" + "\t".join(f"{v:.5f}" for v in Ps[i]) + "\n")
        with open(f"{d}/s{s}.model.tsv", "w") as fh:
            fh.write("Feature\t" + "\t".join(map(str, range(KF))) + "\n")
            for j, g in enumerate(feats):
                fh.write(g + "\t" + "\t".join(f"{v:.4f}" for v in Bs[j]) + "\n")
    np.savez(f"{d}/sections.npz", x=x + 0.3 * PITCH, y=y, section=cp)
    return dict(tis=tis, copy=cp, markers=markers, feats=feats, x=x, y=y)


def build(d, out, **kw):
    kw.setdefault("min_classes", 20)
    kw.setdefault("profile", "pup_xenium5k")
    return TR.build(f"{d}/hex.txt", f"{d}/feat.tsv", [f"{d}/s{s}.results.tsv" for s in (1, 2, 3)],
                    [f"{d}/s{s}.model.tsv" for s in (1, 2, 3)], kw.pop("sections", f"{d}/sections.npz"), PITCH, out,
                    k=KF, log=QUIET, **kw)


def test_build_two_sections(tmp):
    d = f"{tmp}/slide"
    os.makedirs(d)
    S = write_slide(d)
    r = build(d, f"{d}/tree")
    n = len(S["x"])
    rep = json.load(open(r["report"]))
    assert r["excluded_factors"] == [NT] and rep["excluded_factors"] == [NT], r["excluded_factors"]
    assert rep["seed_alignment"].keys() == {"seed2", "seed3"} and rep["sections_skipped"] == {}
    # the coarsest grid λ with a cut and >= 20 classes
    rows = r["lambda_rows"]
    ok = [x["lam"] for x in rows if x["cut"] is not None and x["classes"] >= 20]
    assert r["lam"] == max(ok) and np.isclose(LAMS, r["lam"]).any(), (r["lam"], ok)
    # --target-classes through build: the λ choose_lambda picks for that target, recorded in tree_report.json
    rt = build(d, f"{d}/tree_target", target_classes=10)
    assert rt["lam"] == TR.choose_lambda(rt["lambda_rows"], target_classes=10), rt["lam"]
    assert json.load(open(rt["report"]))["settings"]["target_classes"] == 10
    try:
        build(d, f"{d}/tree_bad", lam=float(LAMS[5]), target_classes=10)
        raise AssertionError("target_classes with a fixed λ must refuse")
    except ValueError as e:
        assert "needs lam='auto'" in str(e), e
    lp = [l.rstrip("\n").split("\t") for l in open(f"{d}/tree/lambda_path.tsv")]
    assert lp[0] == list(TR.LAMBDA_COLS) and lp[0][:6] == ["lam", "regions", "kept_regions", "cut", "classes", "status"]
    assert len(lp) == len(LAMS) + 1 and all(len(l) == len(TR.LAMBDA_COLS) for l in lp)
    ch = [l for l in lp[1:] if np.isclose(float(l[0]), r["lam"], rtol=1e-5)][0]
    assert ch[6] in ("own-section", "cross-section") and rep["cut_rule"]["rule"] == ch[6], (ch, rep["cut_rule"])
    # region files: every hex row in file order, the peel format
    z = np.load(r["rows"])
    assert set(z.files) == {"x", "y", "bed", "intissue", "round"} and len(z["bed"]) == n
    assert np.allclose(z["x"], S["x"] + 0.3 * PITCH, atol=1e-2) and z["bed"].dtype == np.int32
    assert (z["round"] == 0).all() and z["intissue"].mean() > 0.95
    beds = [l.rstrip("\n").split("\t") for l in open(r["beds"])]
    assert beds[0] == ["bed", "stable", "n_hex", "n_rows", "n_sections", "top_factors", "top_genes"]
    ids = [int(b[0]) for b in beds[1:]]
    assert ids == sorted(np.unique(z["bed"][z["bed"] >= 0]).tolist()) and all(b[1] == "1" and int(b[2]) > 0 for b in beds[1:])
    # 24 classes, one per tissue, each spanning both copies
    assert r["classes"] == NT and len(ids) == NT, (r["classes"], len(ids))
    bed = z["bed"]
    for b in ids:
        m = bed == b
        t = np.bincount(S["tis"][m]).argmax()
        assert (S["tis"][m] == t).mean() > 0.95, (b, (S["tis"][m] == t).mean())
        assert set(np.unique(S["copy"][m]).tolist()) == {0, 1}, f"class {b} in one copy only"
    assert len({np.bincount(S["tis"][bed == b]).argmax() for b in ids}) == NT
    assert (bed >= 0).mean() > 0.9, (bed >= 0).mean()
    # top genes include the tissue's markers
    for b in beds[1:]:
        m = bed == int(b[0])
        t = np.bincount(S["tis"][m]).argmax()
        top = b[6].split(", ")
        mk = {S["feats"][j] for j in S["markers"][t]}
        assert len(top) == 6 and len(mk & set(top)) >= 5, (top, mk)
        assert int(b[4]) == 2 and b[5].startswith("F")
    cl = [l.rstrip("\n").split("\t") for l in open(r["classes_tsv"])]
    assert cl[0] == ["class", "n_hex", "n_regions", "n_sections", "sections", "top_factors", "top_genes"] and len(cl) == NT + 1
    assert all(c[4] == "0,1" for c in cl[1:])
    for j in rep["neighbour_lams"]:
        assert os.path.exists(f"{d}/tree/tree_{TR.lam_tag(j)}_rows.npz") and os.path.exists(f"{d}/tree/classes_{TR.lam_tag(j)}.tsv")
    # the technical factor: found on two sections, nothing on one; a gene list without enough hits finds nothing
    from cartoagent_lite.punkst_io import read_hex_index
    _, hx, hy, _ = read_hex_index(f"{d}/hex.txt")
    P, M, genes = TR.load_seeds([f"{d}/s{s}.results.tsv" for s in (1, 2, 3)], [f"{d}/s{s}.model.tsv" for s in (1, 2, 3)],
                                hx, hy, TR.RESULTS_JOIN * PITCH, k=KF, missing_max=PS["missing_max"])
    C, _ = TR.consensus(P, M)
    assert genes == S["feats"]
    assert TR.technical_factors(C, S["copy"], genes, M[0], **TECHS) == [NT]
    assert TR.technical_factors(C, np.zeros(n, int), genes, M[0], **TECHS) == []
    assert TR.technical_factors(C, S["copy"], genes, M[0], **dict(TECHS, regex=r"^mt-", extra=())) == []
    # used evenly by both sections: the larger usage share is ~0.5 (>= max_share on two sections), but not enriched -> kept
    Ce = C.copy()
    Ce[:, NT] = C[S["copy"] == 1, NT].mean()
    ids, info = TR.technical_factors(Ce, S["copy"], genes, M[0], detail=True, **TECHS)
    assert ids == [] and not info[NT]["excluded"] and info[NT]["usage_shares"][0] >= 0.49, info
    assert abs(info[NT]["enrichment"] - 1) < 0.05 and info[NT]["hits"] >= TECHS["min_hits"], info[NT]
    # confined to a section holding ~80 % of the rows (enrichment <= 1.25): excluded through the depletion outside it
    big = np.r_[np.flatnonzero(S["copy"] == 1), np.flatnonzero(S["copy"] == 0)[::4]]
    ids, info = TR.technical_factors(C[big], S["copy"][big], genes, M[0], detail=True, **TECHS)
    assert ids == [NT] and info[NT]["row_shares"][1] > 0.75 and info[NT]["enrichment"] < TECHS["min_enrich"], info[NT]
    assert rep["technical_candidates"][str(NT)]["excluded"] and rep["technical_candidates"][str(NT)]["section"] == 1
    # seed alignment: recorded per matched factor; a seed whose model is another seed's refuses (misordered --models)
    sa = rep["seed_alignment"]["seed2"]
    assert len(sa["perm"]) == len(sa["cos"]) == len(sa["r"]) == KF and min(sa["cos"]) > 0.9 and sa["below"] == [], sa
    _, perms = TR.consensus(P, M)
    try:
        TR.seed_agreement([P[0], P[1]], [M[0], M[2]], [perms[0], perms[2]],     # seed 2's results with seed 3's model
                          floor=PS["align_min"], refuse=PS["align_refuse"])
    except ValueError as e:
        assert "seed 2" in str(e) and "order of --results" in str(e), e
    else:
        raise AssertionError("a seed aligned with another seed's model must refuse")
    D = TR.drop_factors(C, [NT])
    assert (D[:, NT] == 0).all() and np.allclose(D.sum(1)[C.sum(1) > 0], 1)
    # the CLI at a numeric λ on the grid: same classes; a λ off the grid refuses
    import contextlib
    import io
    fine = TR.lam_tag(LAMS[np.flatnonzero(np.isclose(LAMS, r["lam"]))[0] - 1])
    argv = ["build", "--hex", f"{d}/hex.txt", "--features", f"{d}/feat.tsv", "--results"] + \
        [f"{d}/s{s}.results.tsv" for s in (1, 2, 3)] + ["--models"] + [f"{d}/s{s}.model.tsv" for s in (1, 2, 3)] + \
        ["--lattice-um", "18", "--sections", f"{d}/sections.npz", "--out", f"{d}/tree_cli", "--k", str(KF), "--lam", fine,
         "--profile", "pup_xenium5k"]
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        TR.main(argv)
    assert buf.getvalue().rstrip().endswith(f"TREE_REGIONS_DONE lam={fine} classes={NT}"), buf.getvalue()[-200:]
    zc = np.load(f"{d}/tree_cli/tree_{fine}_rows.npz")
    assert kit.adjusted_rand(zc["bed"], z["bed"]) > 0.99
    try:
        build(d, f"{d}/tree_bad", lam=1234.0)
    except ValueError as e:
        assert "not on the grid" in str(e), e
    else:
        raise AssertionError("a λ off the grid must refuse")
    return r


def test_load_seeds_missing(tmp):
    d = f"{tmp}/miss"
    os.makedirs(d)
    write_slide(d, seed=1, copies=1, drop_seed3=0.03)
    from cartoagent_lite.punkst_io import read_hex_index
    _, hx, hy, _ = read_hex_index(f"{d}/hex.txt")
    MM = PS["missing_max"]
    P, M, genes = TR.load_seeds([f"{d}/s{s}.results.tsv" for s in (1, 2)], [f"{d}/s{s}.model.tsv" for s in (1, 2)], hx, hy,
                                TR.RESULTS_JOIN * PITCH, k=KF, missing_max=MM)
    assert len(P) == 2 and P[0].shape == (len(hx), KF) and M[0].shape == (KF, len(genes))
    assert (P[0].sum(1) == 0).sum() == (np.arange(len(hx)) % 199 == 5).sum()
    try:
        TR.load_seeds([f"{d}/s{s}.results.tsv" for s in (1, 3)], [f"{d}/s{s}.model.tsv" for s in (1, 3)], hx, hy,
                      TR.RESULTS_JOIN * PITCH, k=KF, missing_max=MM)
    except ValueError as e:
        assert "have no result row" in str(e), e
    else:
        raise AssertionError("> 1 % of hex rows without a result must refuse")
    try:
        TR.load_seeds([f"{d}/s1.results.tsv"], [f"{d}/s1.model.tsv"], hx, hy, TR.RESULTS_JOIN * PITCH, k=24, missing_max=MM)
    except ValueError as e:
        assert "not a K=24 fit" in str(e), e
    else:
        raise AssertionError("a K mismatch must refuse")
    rl = open(f"{d}/s1.results.tsv").read().splitlines()           # one result row twice: two rows on one hex row
    with open(f"{d}/dup.results.tsv", "w") as fh:
        fh.write("\n".join(rl + rl[1:2]) + "\n")
    try:
        TR.load_seeds([f"{d}/dup.results.tsv"], [f"{d}/s1.model.tsv"], hx, hy, TR.RESULTS_JOIN * PITCH, k=KF, missing_max=MM)
    except ValueError as e:
        assert "dup.results.tsv" in str(e) and "one hex row" in str(e), e
    else:
        raise AssertionError("two result rows on one hex row must refuse with a ValueError naming the file")
    lines = open(f"{d}/s1.model.tsv").read().splitlines()          # a model with one factor too many (K + 1 columns)
    with open(f"{d}/wide.model.tsv", "w") as fh:
        fh.write(lines[0] + f"\t{KF}\n" + "".join(l + "\t0.5\n" for l in lines[1:]))
    try:
        TR.load_seeds([f"{d}/s1.results.tsv"], [f"{d}/wide.model.tsv"], hx, hy, TR.RESULTS_JOIN * PITCH, k=KF,
                      missing_max=MM)
    except ValueError as e:
        assert f"not a K={KF} model" in str(e), e
    else:
        raise AssertionError("a model with another K must refuse (read_beta would take its first K columns)")


def test_no_profile(tmp):
    """No profile: build refuses (ProfileRequired naming tree_regions.<key>) before writing anything; a profile with every
    required key but no technical gene names runs and says UNMEASURED (excluded_factors [] is not 'none found'); the CLI
    without --profile refuses the same way. The MOSTA profile declares the pup's values (inherited, not validated)."""
    d = f"{tmp}/slide"
    for prof in (None, "none", profiles.Profile.none()):
        try:
            build(d, f"{d}/tree_noprof", profile=prof)
        except profiles.ProfileRequired as e:
            assert "tree_regions." in str(e) and "--profile" in str(e), e
        else:
            raise AssertionError(f"build with profile {prof!r} must refuse")
    assert not os.path.exists(f"{d}/tree_noprof"), "a refused build wrote its output directory"
    argv = ["build", "--hex", f"{d}/hex.txt", "--features", f"{d}/feat.tsv", "--results", f"{d}/s1.results.tsv",
            "--models", f"{d}/s1.model.tsv", "--lattice-um", "18", "--out", f"{d}/tree_cli_noprof", "--k", str(KF)]
    try:
        TR.main(argv)
    except profiles.ProfileRequired as e:
        assert "tree_regions." in str(e), e
    else:
        raise AssertionError("the CLI without --profile must refuse")
    # every required key, no tech_* keys: the detector is UNMEASURED and nothing is excluded
    pd_ = f"{tmp}/prof_notech"
    os.makedirs(pd_)
    frag = {k: v for k, v in PUP.to_dict()["tree_regions"].items() if not k.startswith("tech_")}
    json.dump(frag, open(f"{pd_}/tree_regions.json", "w"))
    for mod in ("peel", "kit", "thin_tier"):     # the pup's in-tissue cut, gap rule and units_per_um, which the build also reads
        json.dump(PUP.to_dict()[mod], open(f"{pd_}/{mod}.json", "w"))
    r = build(d, f"{d}/tree_notech", profile=pd_)
    rep = json.load(open(r["report"]))
    assert r["excluded_factors"] == [] and rep["excluded_factors"] == [], rep["excluded_factors"]
    assert rep["technical_status"].startswith("UNMEASURED"), rep.get("technical_status")
    assert rep["settings"]["tech_regex"] == "UNMEASURED" and rep["settings"]["tech_extra"] == "UNMEASURED", rep["settings"]
    assert profiles.is_unmeasured(TR.tech_settings(pd_))
    assert profiles.is_unmeasured(TR.tech_settings(pd_, extra=[])), "an empty gene list is UNMEASURED, not 'none found'"
    assert profiles.is_unmeasured(TR.tech_settings(None, extra=[]))
    try:
        TR.tech_settings(PUP, extra="Gm42418")
    except ValueError as e:
        assert "list of gene names" in str(e), e
    else:
        raise AssertionError("a string tech_extra must refuse (tuple() would split it into letters)")
    # an explicitly given gene list runs the detector; its numeric settings are then required from the profile
    try:
        TR.tech_settings(pd_, extra=["Rpl1"])
    except profiles.ProfileRequired as e:
        assert "tree_regions.tech_top" in str(e), e
    else:
        raise AssertionError("a detector with gene names but no tech_top must refuse")
    # the pup report under the pup profile carries no technical_status key (its keys are unchanged)
    assert "technical_status" not in json.load(open(f"{d}/tree/tree_report.json"))
    # fix round 1 item 7: an explicit tech_extra=None means no extra genes (the pre-profile meaning); not given = the profile's
    assert TR.tech_settings(PUP, extra=None)["extra"] == () and TR.tech_settings(PUP)["extra"] == TECHS["extra"] != ()
    assert TR.tech_settings(PUP, extra=None)["regex"] == TECHS["regex"]
    # fix round 1 item 8: declared technical names that match no gene of the model -> UNMEASURED, not "none"
    r8 = build(d, f"{d}/tree_nomatch", tech_regex="^ZZZ_no_such_gene", tech_extra=["no_such_gene"])
    rep8 = json.load(open(r8["report"]))
    assert r8["excluded_factors"] == [] and rep8["technical_status"].startswith("UNMEASURED"), rep8.get("technical_status")
    assert "match none of the model" in rep8["technical_status"], rep8["technical_status"]
    assert rep8["settings"]["tech_regex"] == "^ZZZ_no_such_gene" and rep8["settings"]["tech_extra"] == ["no_such_gene"]
    # fix round 2 item 1: UNMEASURED still renormalises the consensus rows (a row seed 3 lacks has 2/3 of the mass otherwise)
    d1 = f"{tmp}/slide_miss3"
    os.makedirs(d1)
    write_slide(d1, seed=2, copies=1, drop_seed3=0.003)
    seen, orig = [], TR.section_trees
    TR.section_trees = lambda C, *a, **k: (seen.append(np.asarray(C)), orig(C, *a, **k))[1]
    try:
        build(d1, f"{d1}/tree_nomatch", tech_regex="^ZZZ_no_such_gene", tech_extra=["no_such_gene"])
    finally:
        TR.section_trees = orig
    s = seen[0].sum(1)
    bad = (s > 0) & (np.abs(s - 1) > 1e-3)                  # the inputs carry 5 decimals: 1 +- 1e-5 is normalised
    assert not bad.any(), f"{int(bad.sum())} unnormalised consensus rows, e.g. {s[bad][:3]}"
    assert (np.abs(s - 1) <= 1e-3).sum() > 0.98 * len(s)
    _, MS = TR.settings("mosta_stereoseq")
    assert all(np.array_equal(MS[k], PS[k]) if k == "lams" else MS[k] == PS[k] for k in PS), (MS, PS)
    assert TR.tech_settings("mosta_stereoseq") == TECHS


def main():
    t0 = time.time()
    test_ward_matches_scipy()
    test_ward_connectivity()
    test_prune_path()
    test_section_trees_skip()
    test_sym_match_rand()
    P, T, U = test_class_cut_serial_collapse()
    test_class_cut_single_section_unchanged(P, T, U)
    test_consensus_alignment()
    test_harmonize_status()
    test_choose_lambda_refuses()
    t1 = time.time()
    tmp = tempfile.mkdtemp()
    try:
        r = test_build_two_sections(tmp)
        t2 = time.time()
        test_load_seeds_missing(tmp)
        test_no_profile(tmp)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_tree_regions: Ward = scipy's heights, contiguous merges; pruning covers, nests and finds the two tissues; "
          f"sym_match / Rand; class_cut keeps serial near-copies apart; consensus alignment; harmonize statuses; build on two "
          f"copies -> λ {TR.lam_tag(r['lam'])}, {r['classes']} classes spanning both copies, technical factor excluded; refusals; "
          f"no profile refuses, no technical gene names -> UNMEASURED "
          f"(units {t1 - t0:.1f}s, build {t2 - t1:.1f}s, total {time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
