#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-16 with cartoagent_lite/qc_checks.py. OFFLINE: synthetic hexagon lattices and rasters
#   generated in code (fixed seeds). SKIPS (exit 0) when numpy/scipy/pandas are absent.
"""cartoagent_lite.qc_checks on synthetic data.

  - mask: one hexagon dilates to 7 rows at 1 hop and 19 at 2; a missing lattice row is never added; largest_piece drops a
    3-hexagon speck; tissue_mask on a disk of high counts + a low-count lawn + specks keeps the disk plus 2 rings; no floor refuses
  - artefact: the reference artefact gene sits on a patchy field. A tracks the field (artefact r / rho / loc high, lawn ratio > 1,
    candidate); B tracks the proliferation set (prolif > artefact, not a candidate); F tracks both (rejected by the margin
    only); controls raise the floor; a slide with no off-mask rows is not assessable; a constant proliferation share refuses; C follows the reference's class means only
    (r high, wc ~ 0); D shares only the reference's regional gradient (r high, loc ~ 0); E is lawn-heavy but tracks nothing (both r ~ 0: not a
    candidate; flagged only with the floors switched off); an absent query gene is present False;
    an absent reference refuses; lawn_ratios lists the lawn-heavy genes first
  - nuclear: disks on a dark raster, anchor reads on nuclei offset by (6, -9) um -> the shift (-6, +9) is recovered within one
    step; a nuclear gene enriches > 1, a cytoplasmic one < 1; y-up frame gives the same answer
  - programs: three seeds are permuted noisy copies of one model; a program kept in every seed -> 3, one whose partner is not
    kept in seed 2 -> 2, a replaced column -> 1; partial gene overlap gives n_shared = the overlap, disjoint genes 0
  - compare_kept by id and through pairs; kept_programs from home_verdicts.tsv (missing file refuses); filter_features with a
    regex and a drop list (unknown drop refuses); apply_mask row count and meta

Run: python3 tests/test_qc_checks.py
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
    import pandas as pd
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_qc_checks: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

import functools

from cartoagent_lite import qc_checks as Q
from cartoagent_lite import profiles

P = 18.0                                                     # pitch, raw units (1 unit per um)
# Profiles (docs/profiles.md): every expected value below was written against the former module defaults, which the pup and
# MOSTA profiles now declare verbatim. The artefact check (a bare-chip lawn, the Gm42418 reference, bars set on MOSTA
# E16.5_E1S3) runs under mosta_stereoseq; the mask, nuclear (DAPI) and program checks under pup_xenium5k.
PUP, MOSTA = profiles.load("pup_xenium5k"), profiles.load("mosta_stereoseq")
# units_per_um=1.0 stated: the synthetic slide is in micrometres (P above), not MOSTA's 0.5 um units (fix round 1 item 2: an
# omitted units_per_um is now the profile's thin_tier.units_per_um, 2.0 on MOSTA, no longer a silent 1.0)
ART = functools.partial(Q.artefact_check, profile=MOSTA, units_per_um=1.0)
NUC = functools.partial(Q.nuclear_pileup, profile=PUP)
PM = functools.partial(Q.program_match, profile=PUP)
SS = functools.partial(Q.seed_stability, profile=PUP)
CK = functools.partial(Q.compare_kept, profile=PUP)
R_ART_MIN, R_MARGIN = MOSTA.get("qc_checks", "artefact_r_art_min"), MOSTA.get("qc_checks", "artefact_r_margin")
NUC_STEP_UM = PUP.get("qc_checks", "nuclear_step_um")


def lattice(nx, ny, p=P):
    """Hex lattice rows (x = (i + 0.5 (j % 2)) p, y = j p sqrt(3)/2), row-major."""
    j, i = np.divmod(np.arange(nx * ny), nx)
    return np.column_stack([(i + 0.5 * (j % 2)) * p, j * p * np.sqrt(3) / 2])


def write_hex(path, xy, counts):
    """punkst hex file: key x y n_features n_molecules then "g c" tokens (non-zero genes)."""
    with open(path, "w") as fh:
        for r, ((x, y), c) in enumerate(zip(xy, counts)):
            nz = np.flatnonzero(c)
            fh.write(f"k{r}\t{x:.3f}\t{y:.3f}\t{len(nz)}\t{int(c.sum())}\t" + "\t".join(f"{g} {int(c[g])}" for g in nz) + "\n")


def write_features(path, names, counts=None):
    with open(path, "w") as fh:
        fh.write("#feature\tcount\n")
        for g, n in enumerate(names):
            fh.write(f"{n}\t{0 if counts is None else int(counts[:, g].sum())}\n")


# ------------------------------------------------------------------ 1 mask ------------------------------------------
def test_dilate_largest_piece(tmp):
    xy = lattice(21, 21)
    adj = Q.hex_graph(xy, P)
    c = 10 * 21 + 10                                         # centre row
    one = np.zeros(len(xy), bool); one[c] = True
    assert Q.dilate(one, adj, 1).sum() == 7, Q.dilate(one, adj, 1).sum()
    assert Q.dilate(one, adj, 2).sum() == 19, Q.dilate(one, adj, 2).sum()
    assert (Q.dilate(one, adj, 0) == one).all()
    # a lattice with one neighbour of the centre missing: dilation never adds it (6 rows at 1 hop, not 7)
    d = np.hypot(*(xy - xy[c]).T)
    gone = int(np.flatnonzero((d > 0.5 * P) & (d < 1.1 * P))[0])
    sub = np.delete(np.arange(len(xy)), gone)
    xy2 = xy[sub]; adj2 = Q.hex_graph(xy2, P)
    one2 = sub == c
    w = Q.dilate(one2, adj2, 1)
    assert len(w) == len(xy2) and w.sum() == 6, w.sum()
    # largest_piece drops a 3-hexagon speck
    blob = Q.dilate(one, adj, 2)
    speck = np.zeros(len(xy), bool); speck[[0, 1, 2]] = True
    lp, sizes = Q.largest_piece(blob | speck, adj)
    assert (lp == blob).all() and sizes == [19, 3], sizes
    # tie: two equal pieces -> the one holding the lowest row
    a = np.zeros(len(xy), bool); a[[0, 1]] = True
    b = np.zeros(len(xy), bool); b[[440 - 1, 440 - 2]] = True
    assert (Q.largest_piece(a | b, adj)[0] == a).all()
    # tissue_mask: disk of high counts + lawn + specks -> the disk plus 2 rings
    xy = lattice(60, 60); rng = np.random.default_rng(0)
    ctr = xy[30 * 60 + 30]
    disk = np.hypot(*(xy - ctr).T) <= 8 * P
    tot = rng.poisson(5, len(xy)).astype(float)
    tot[disk] = 500
    sp = np.flatnonzero(np.hypot(*(xy - xy[3 * 60 + 3]).T) < 1.1 * P)[:3]
    tot[sp] = 500
    keep, rep = Q.tissue_mask(tot, 100, xy, P, hops=2, profile=PUP)
    from scipy.spatial import cKDTree
    near = cKDTree(xy[disk]).query(xy)[0] <= 2 * P + 1e-6       # hop <= 2 <=> within 2 p on a hex lattice (hop 3 >= 2.65 p)
    assert (keep == near).all(), (keep.sum(), near.sum())
    assert rep["hex_kept"] == near.sum() and rep["ring_hex"] == near.sum() - disk.sum() and rep["pieces"] == 2, rep
    assert rep["ring_median_count"] < 20 and 0 < rep["largest_share"] < 1, rep
    try:
        Q.tissue_mask(tot, None, xy, P)
        raise RuntimeError("floor None must refuse")
    except ValueError as e:
        assert "one count group" in str(e) and "no floor" in str(e), e
    p = Q.write_mask(f"{tmp}/mask.npz", xy[:, 0], xy[:, 1], keep)
    assert (Q.read_mask(p, len(xy)) == keep).all()
    try:
        Q.read_mask(p, len(xy) - 1)
        raise RuntimeError("a mask of another length must refuse")
    except AssertionError as e:
        assert "mask rows" in str(e), e
    return int(keep.sum())


# ------------------------------------------------------------------ 2 artefact --------------------------------------
NAMES = ["Gm42418", "Mki67", "Top2a", "Cenpf", "geneA", "geneB", "geneC", "geneD", "bulk", "geneE", "geneF", "geneZero"]


def artefact_slide(tmp):
    """A 40 x 46 tissue block (classes: lower / upper half) inside a lawn ring of 4 rows. Per on-tissue hexagon: a patchy field f
    (iid lognormal), an independent proliferation field q, the class step and an x gradient. Expected shares (of ~20,000
    molecules + bulk): reference = class x f x gradient; A = f (+ class x gradient, so it tracks the reference everywhere);
    prolif genes = q; B = q; C = class step with noise; D = gradient with noise. Off tissue (the lawn): reference and A heavy, B
    light."""
    rng = np.random.default_rng(1)
    nx, ny, ring = 48, 54, 4
    xy = lattice(nx, ny)
    j, i = np.divmod(np.arange(nx * ny), nx)
    on = (i >= ring) & (i < nx - ring) & (j >= ring) & (j < ny - ring)
    cls = np.where(on, (j >= ny // 2).astype(int), -1)
    f = rng.lognormal(0, 0.5, len(xy)); q = rng.lognormal(0, 0.5, len(xy))
    grad = 1 + 6 * (xy[:, 0] - xy[:, 0].min()) / np.ptp(xy[:, 0])
    step = np.where(cls == 1, 3.0, 1.0)
    M = 20000.0                                              # bulk: the tested genes are a small share (no closure)
    mu = np.zeros((len(xy), len(NAMES)))
    mu[:, 0] = 40 * step * grad * f
    mu[:, 1:4] = 30 * q[:, None]
    mu[:, 4] = 40 * step * grad * f
    mu[:, 5] = 30 * q
    mu[:, 6] = 40 * step * rng.lognormal(0, 0.3, len(xy))
    mu[:, 7] = 40 * grad * rng.lognormal(0, 0.1, len(xy))
    mu[:, 8] = M
    off = ~on
    mu[off] = 0
    mu[off, 0] = 8; mu[off, 4] = 8; mu[off, 5] = 0.05; mu[off, 8] = 200
    cnt = rng.poisson(mu[:, :9])
    # genes added 2026-10-24 draw from their own stream, so the original nine columns keep their exact counts
    rng2 = np.random.default_rng(2)
    mu[:, 9] = 40 * rng2.lognormal(0, 0.5, len(xy))           # E: independent of both fields; lawn ratio ~1.4 (above 1, below A)
    mu[:, 10] = 6 * step * grad * f + 80 * q                  # F: tracks the reference AND proliferation (only the margin rejects it)
    mu[off, 9] = 0.7; mu[off, 10] = 2                         # geneZero (column 11) stays 0 everywhere
    cnt = np.hstack([cnt, rng2.poisson(mu[:, 9:])])
    cnt[on, 8] += 1                                          # every on-tissue row has molecules
    write_hex(f"{tmp}/art_hex.txt", xy, cnt)
    write_features(f"{tmp}/art_features.tsv", NAMES, cnt)
    return xy, on, cls, cnt


def test_artefact_versions(tmp, slide):
    xy, on, cls, cnt = slide
    t0 = time.time()
    T, tot_on, tot_off, names = ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P,
                                                 ["geneA", "geneB", "geneC", "geneD", "geneE", "geneF", "absentGene"], classes=cls,
                                                 min_class_hex=50, return_totals=True, log=lambda m: None)
    T = T.set_index("gene")
    assert list(T.columns) == Q.ARTEFACT_COLS[1:], list(T.columns)
    A, B, C, D = (T.loc[g] for g in ("geneA", "geneB", "geneC", "geneD"))
    assert A.r_artefact > 0.8 and A.rho_artefact > 0.8 and A.loc_artefact > 0.6 and A.wc_artefact > 0.6, A
    assert A.lawn_ratio > 1 and A.candidate, A
    assert A.counts_on == cnt[on, 4].sum() and A.counts_off == cnt[~on, 4].sum()
    assert B.r_prolif > 0.8 and B.r_prolif > B.r_artefact and abs(B.r_artefact) < 0.2, B
    assert B.lawn_ratio < 1 and not B.candidate, B
    assert C.r_artefact > 0.4 and abs(C.wc_artefact) < 0.1, C
    assert D.r_artefact > 0.2 and abs(D.loc_artefact) < 0.1, D
    assert not T.loc["absentGene"].present and not T.loc["absentGene"].candidate
    E = T.loc["geneE"]                                       # lawn-heavy but tracks nothing: never a candidate (2026-10-24 fix)
    assert E.lawn_ratio > 1 and abs(E.r_artefact) < 0.2 and abs(E.r_prolif) < 0.2 and not E.candidate, E
    loose = ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneE"], log=lambda m: None,
                             r_art_min=-1, r_margin=-1).set_index("gene").loc["geneE"]
    assert loose.candidate, "with the floors off only the lawn condition remains, and the lawn-heavy gene is flagged"
    assert E.assessable and E.lawn_only and not A.lawn_only, (E, A)
    Fg = T.loc["geneF"]                                      # the margin alone rejects F
    assert Fg.r_artefact >= R_ART_MIN and Fg.r_artefact - Fg.r_prolif < R_MARGIN and Fg.lawn_ratio > 1, Fg
    assert not Fg.candidate, Fg
    nm = ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneF"], log=lambda m: None,
                          r_margin=-1).set_index("gene").loc["geneF"]
    assert nm.candidate, "with no margin F is flagged: the margin branch is what rejects it"
    # controls raise the floor above the strongest control
    Tc = ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneA", "geneC"], controls=["geneD"],
                          log=lambda m: None).set_index("gene")
    want = max(R_ART_MIN, abs(D.r_artefact) + R_MARGIN)
    assert np.isclose(Tc.r_floor.iloc[0], want) and want > R_ART_MIN, (Tc.r_floor.iloc[0], want)
    assert Tc.loc["geneA"].candidate, Tc
    # an anti-correlated control does not raise the floor (positive only, 2026-10-24)
    neg = ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneA"], controls=["geneB"],
                           log=lambda m: None)
    assert B.r_artefact < 0 and np.isclose(neg.r_floor.iloc[0], R_ART_MIN), (B.r_artefact, neg.r_floor.iloc[0])
    # no off-mask rows: lawn undefined -> not assessable (candidate False must not read as cleared)
    Tn = ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", np.ones(len(xy), bool), xy, P, ["geneA"],
                          log=lambda m: None).set_index("gene").loc["geneA"]
    assert not Tn.assessable and not Tn.candidate and not Tn.lawn_only and np.isnan(Tn.lawn_ratio), Tn
    # a constant proliferation share refuses; a threshold that is not a finite correlation refuses
    for kw, msg in ((dict(proliferation=("geneZero",)), "constant"), (dict(r_art_min=float("nan")), "finite")):
        try:
            ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneA"], log=lambda m: None, **kw)
            raise RuntimeError(f"{kw} must refuse")
        except ValueError as e:
            assert msg in str(e), e
    # no classes -> wc_ NaN
    T2 = ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneA"], log=lambda m: None)
    assert np.isnan(T2.wc_artefact[0]) and np.isclose(T2.r_artefact[0], A.r_artefact)
    # an absent reference refuses; no proliferation gene refuses
    for kw, msg in ((dict(reference=("notAGene",)), "reference"), (dict(proliferation=("nope",)), "proliferation")):
        try:
            ART(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneA"], **kw)
            raise RuntimeError(f"{kw} must refuse")
        except ValueError as e:
            assert msg in str(e), e
    L = Q.lawn_ratios(tot_on, tot_off, names, min_counts=100)
    assert set(L.gene[:2]) == {"Gm42418", "geneA"} and L.lawn_ratio.is_monotonic_decreasing, L
    assert "geneB" in set(L.gene) and L.set_index("gene").lawn_ratio["geneB"] < 1
    dt = time.time() - t0
    assert dt < 10, dt
    return {g: round(float(T.loc[g].r_artefact), 2) for g in ("geneA", "geneB", "geneC", "geneD")}


# ------------------------------------------------------------------ 3 nuclear ---------------------------------------
def test_nuclear_pileup():
    rng = np.random.default_rng(2)
    um_px, H, W = 0.5, 400, 400                              # 200 x 200 um
    D = np.full((H, W), 20.0)                                # dim tissue everywhere
    rr, cc = np.mgrid[0:H, 0:W]
    cent = []
    while len(cent) < 60:
        c = rng.uniform(10, 390, 2)
        if all(np.hypot(*(c - d)) > 22 for d in cent):
            cent.append(c)
    cent = np.array(cent)                                    # (row, col) px
    for r0, c0 in cent:
        D[(rr - r0) ** 2 + (cc - c0) ** 2 <= 8 ** 2] = 200.0  # nuclei: radius 4 um
    nucmask = D > 100
    off_true = np.array([6.0, -9.0])                         # reads are displaced by +(6, -9) um from where they belong

    def reads_on(mask, n, gene):
        pix = np.argwhere(mask)
        pick = pix[rng.integers(0, len(pix), n)] + rng.uniform(0, 1, (n, 2))
        x = pick[:, 1] * um_px; y = pick[:, 0] * um_px       # y_down frame, origin (0, 0)
        return x + off_true[0], y + off_true[1], np.full(n, gene, object)

    parts = [reads_on(nucmask, 1500, "Malat1"), reads_on(nucmask, 600, "nucGene"), reads_on(~nucmask, 1500, "Actb"),
             reads_on(np.ones_like(nucmask), 3000, "bulk")]
    rx = np.concatenate([p[0] for p in parts]); ry = np.concatenate([p[1] for p in parts])
    rg = np.concatenate([p[2] for p in parts]); rn = np.ones(len(rx))
    t0 = time.time()
    T, sh = NUC(rx, ry, rg, rn, D, um_px, (0.0, 0.0), ["Malat1", "nucGene", "Actb", "absent"])
    assert abs(sh["dx"] + 6) <= NUC_STEP_UM and abs(sh["dy"] - 9) <= NUC_STEP_UM, sh
    T = T.set_index("gene")
    assert T.enrichment["nucGene"] > 1.5 and T.enrichment["Actb"] < 0.5 and sh["contrast_enrichment"] < 0.5, T
    assert sh["anchor_enrichment"] > sh["anchor_unshifted"], sh
    assert T.mids["absent"] == 0 and np.isnan(T.enrichment["absent"])
    # the y-up frame: flip the raster, origin at the top edge -> the same shift
    T2, sh2 = NUC(rx, ry, rg, rn, D[::-1], um_px, (0.0, H * um_px), ["nucGene"], y_down=False)
    assert (sh2["dx"], sh2["dy"]) == (sh["dx"], sh["dy"]), (sh, sh2)
    for bad, msg in ((dict(dapi=np.zeros((50, 50))), "no tissue"), (dict(anchor="Neat1"), "anchor")):
        kw = dict(dapi=D); kw.update(bad)
        try:
            NUC(rx, ry, rg, rn, kw.pop("dapi"), um_px, (0.0, 0.0), ["Actb"], **kw)
            raise RuntimeError(f"{bad} must refuse")
        except ValueError as e:
            assert msg in str(e), e
    assert time.time() - t0 < 10
    return sh


# ------------------------------------------------------------------ 4 programs --------------------------------------
def test_program_match_seed_stability():
    rng = np.random.default_rng(3)
    G, K = 200, 10
    genes = [f"g{i}" for i in range(G)]
    B1 = rng.gamma(0.3, 1.0, (G, K))
    perms, seeds = [], [(genes, B1)]
    for s in range(2):
        pm = rng.permutation(K)
        Bs = B1[:, pm] * rng.lognormal(0, 0.05, (G, K))
        Bs[:, np.flatnonzero(pm == 2)[0]] = rng.gamma(0.3, 1.0, G)   # program 2 replaced in seeds 2 and 3
        perms.append(pm); seeds.append((genes, Bs))
    inv = [np.argsort(pm) for pm in perms]                    # seed-1 program a -> its column in seed s
    m = PM(genes, B1, *seeds[1])
    assert m["n_shared"] == G and m["cos"].shape == (K, K)
    for a, b, c in m["pairs"]:
        if a != 2:
            assert b == inv[0][a] and c > 0.95, (a, b, c)
    assert m["matched"] == K - 1, m["matched"]
    kept = [{0, 1, 2, 3}, set(range(K)) - {int(inv[0][1])}, set(range(K))]
    S = SS(seeds, kept).set_index("program")
    assert S.n_seeds.to_dict() == {0: 3, 1: 2, 2: 1, 3: 3}, S
    assert S.stable.to_dict() == {0: True, 1: True, 2: False, 3: True}
    assert S.partner_2[1] == inv[0][1] and not S.kept_2[1] and S.kept_3[1]
    # partial gene overlap: 150 shared genes; disjoint genes: not comparable
    gb = genes[50:] + [f"x{i}" for i in range(30)]
    Bb = np.vstack([B1[50:], rng.gamma(0.3, 1.0, (30, K))])
    mp = PM(genes, B1, gb, Bb)
    assert mp["n_shared"] == 150 and mp["matched"] >= K - 1, (mp["n_shared"], mp["matched"])
    md = PM(genes, B1, [f"y{i}" for i in range(G)], B1)
    # fix round 2 item 3: no shared gene -> matched UNMEASURED even with a bar (was 0: nothing was compared)
    assert md == {"n_shared": 0, "pairs": [], "matched": Q.UNMEASURED, "cos": None}, md
    Sd = SS([(genes, B1), ([f"y{i}" for i in range(G)], B1)], [{0}, {0}])
    assert Sd.partner_2[0] == -1 and np.isnan(Sd.cos_2[0]) and Sd.n_seeds[0] == 1
    return S.n_seeds.to_dict()


# ------------------------------------------------------------------ 5 compare / filters -----------------------------
def test_compare_kept_and_filters(tmp):
    ka = {"fine": {1, 2, 3}, "coarse": {4}}
    kb = {"fine": {2, 3, 5}, "coarse": set()}
    C = CK(ka, kb).set_index("tier")
    assert C.loc["fine"][["both", "a_only", "b_only"]].tolist() == [2, 1, 1], C
    assert C.loc["coarse"][["both", "a_only", "b_only"]].tolist() == [0, 1, 0], C
    assert C.loc["any"][["n_a", "n_b", "both", "a_only", "b_only"]].tolist() == [4, 3, 2, 2, 1], C
    Cp = CK(ka, kb, pairs=[(1, 5, 0.9), (2, 2, 0.95), (3, 3, 0.5), (4, 9, 0.99)]).set_index("tier")
    assert Cp.loc["fine"][["both", "a_only", "b_only"]].tolist() == [2, 1, 1], Cp
    assert Cp.loc["any"][["both", "a_only", "b_only"]].tolist() == [2, 2, 1], Cp
    # kept_programs from home_verdicts.tsv
    from cartoagent_lite.home_check import HOME_COLS
    os.makedirs(f"{tmp}/run_a", exist_ok=True)
    rows = [dict(ds="syn", factor=f, bed=f"T{f}", mass=1.0, enrichment=2.0, verdict="GENUINE" if k else "INCONCLUSIVE",
                 tier=t, kept=k, hex=10) for f, t, k in ((1, "fine", True), (2, "fine", False), (3, "coarse", True),
                                                         (4, "coarse", False))]
    pd.DataFrame(rows, columns=HOME_COLS).to_csv(f"{tmp}/run_a/home_verdicts.tsv", sep="\t", index=False)
    assert Q.kept_programs(f"{tmp}/run_a") == {"fine": {1}, "coarse": {3}}
    try:
        Q.kept_programs(f"{tmp}/run_missing")
        raise RuntimeError("a missing home_verdicts.tsv must refuse")
    except FileNotFoundError as e:
        assert "home_verdicts" in str(e), e
    # filter_features
    names = ["Rpl3", "mt-Co1", "Gm42418", "Actb", "g5"]
    write_features(f"{tmp}/feat.tsv", names)
    kept, dropped = Q.filter_features(f"{tmp}/feat.tsv", f"{tmp}/feat_train.tsv", regex=r"^(Rp[ls]|mt-)", drop=("Gm42418",))
    assert kept == ["Actb", "g5"] and dropped == ["Rpl3", "mt-Co1", "Gm42418"], (kept, dropped)
    lines = open(f"{tmp}/feat_train.tsv").read().splitlines()
    assert lines[0].startswith("#") and [l.split("\t")[0] for l in lines[1:]] == kept
    try:
        Q.filter_features(f"{tmp}/feat.tsv", f"{tmp}/x.tsv", drop=("Gm4241",))
        raise RuntimeError("an unknown drop name must refuse")
    except ValueError as e:
        assert "Gm4241" in str(e), e
    # apply_mask
    xy = lattice(5, 2); cnt = np.ones((10, 3), int)
    write_hex(f"{tmp}/m_hex.txt", xy, cnt)
    json.dump(dict(n_units=10, n_features=3, dictionary={"a": 0, "b": 1, "c": 2}), open(f"{tmp}/m_hex.json", "w"))
    keep = np.zeros(10, bool); keep[[0, 3, 4, 9]] = True
    n = Q.apply_mask(f"{tmp}/m_hex.txt", f"{tmp}/m_hex.json", keep, f"{tmp}/m_out.txt", f"{tmp}/m_out.json")
    out = open(f"{tmp}/m_out.txt").read().splitlines()
    assert n == 4 and [l.split("\t")[0] for l in out] == ["k0", "k3", "k4", "k9"]
    meta = json.load(open(f"{tmp}/m_out.json"))
    assert meta["n_units"] == 4 and meta["n_features"] == 3 and meta["dictionary"]["b"] == 1
    try:
        Q.apply_mask(f"{tmp}/m_hex.txt", f"{tmp}/m_hex.json", keep[:9], f"{tmp}/m2.txt", f"{tmp}/m2.json")
        raise RuntimeError("a mask of another length must refuse")
    except AssertionError as e:
        assert "n_units" in str(e), e


# ------------------------------------------------------------------ CLI ---------------------------------------------
def test_cli(tmp, slide):
    xy, on, cls, cnt = slide
    tot = cnt.sum(1)
    floor = 0.5 * (np.median(tot[on]) + np.median(tot[~on]))
    import contextlib, io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        Q.main(["mask", "--hex", f"{tmp}/art_hex.txt", "--pitch-um", "18", "--floor", str(floor), "--hops", "0",
                "--out", f"{tmp}/cli_mask.npz", "--profile", "pup_xenium5k"])
        Q.main(["artefact", "--hex", f"{tmp}/art_hex.txt", "--features", f"{tmp}/art_features.tsv", "--mask",
                f"{tmp}/cli_mask.npz", "--pitch-um", "18", "--query", "geneA", "geneB", "--out", f"{tmp}/cli_art.tsv",
                "--profile", "mosta_stereoseq", "--units-per-um", "1"])
    out = buf.getvalue()
    assert "MASK_DONE" in out and "ARTEFACT_DONE genes=2 present=2 assessable=2 candidates=1" in out, out
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):                    # the threshold flags reach the function
        Q.main(["artefact", "--hex", f"{tmp}/art_hex.txt", "--features", f"{tmp}/art_features.tsv", "--mask",
                f"{tmp}/cli_mask.npz", "--pitch-um", "18", "--query", "geneE", "geneF", "--r-art-min", "-1", "--r-margin", "-1",
                "--out", f"{tmp}/cli_art2.tsv", "--profile", "mosta_stereoseq", "--units-per-um", "1"])
    assert "candidates=2" in buf.getvalue() and "r_floor=-1.000" in buf.getvalue(), buf.getvalue()
    assert (Q.read_mask(f"{tmp}/cli_mask.npz", len(xy)) == on).all()
    assert os.path.exists(f"{tmp}/cli_art_lawn.tsv")


def test_no_profile(tmp, slide):
    """No profile: the artefact check reports UNMEASURED (never candidate False) and still measures counts and lawn ratios; the
    steps that need a value refuse with ProfileRequired naming qc_checks.<key>."""
    xy, on, cls, cnt = slide
    msgs = []
    T = Q.artefact_check(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneA", "absentGene"],
                         log=msgs.append).set_index("gene")
    A = T.loc["geneA"]
    assert profiles.is_unmeasured(A.candidate) and profiles.is_unmeasured(A.r_artefact) and profiles.is_unmeasured(A.r_floor)
    assert profiles.is_unmeasured(A.lawn_only) and not A.assessable and A.present, A
    assert A.counts_on == cnt[on, 4].sum() and A.counts_off == cnt[~on, 4].sum() and A.lawn_ratio > 1, A
    assert profiles.is_unmeasured(T.loc["absentGene"].candidate) and not T.loc["absentGene"].present
    assert any("UNMEASURED" in m and "qc_checks.artefact_reference_genes" in m for m in msgs), msgs
    T.reset_index().to_csv(f"{tmp}/unm.tsv", sep="\t", index=False)
    assert "UNMEASURED" in open(f"{tmp}/unm.tsv").read()
    import contextlib, io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):                    # CLI with no profile: lawn floor given, the check UNMEASURED
        Q.main(["artefact", "--hex", f"{tmp}/art_hex.txt", "--features", f"{tmp}/art_features.tsv", "--mask",
                f"{tmp}/cli_mask.npz", "--pitch-um", "18", "--query", "geneA", "--lawn-min-counts", "100",
                "--out", f"{tmp}/cli_unm.tsv"])
    assert "candidates=UNMEASURED" in buf.getvalue(), buf.getvalue()
    gm = PM([f"g{i}" for i in range(5)], np.eye(5), [f"g{i}" for i in range(5)], np.eye(5), profile=None)
    assert profiles.is_unmeasured(gm["matched"]) and len(gm["pairs"]) == 5        # pairs need no bar; matched does
    # fix round 1 item 5: no shared gene and no bar -> matched UNMEASURED (it was 0: nothing was compared)
    gd = PM([f"g{i}" for i in range(5)], np.eye(5), [f"y{i}" for i in range(5)], np.eye(5), profile=None)
    assert gd["n_shared"] == 0 and profiles.is_unmeasured(gd["matched"]) and gd["pairs"] == [], gd
    refusals = (
        ("mask_largest_piece", lambda: Q.tissue_mask(cnt.sum(1), 100, xy, P, hops=2)),
        ("mask_dilate_hex", lambda: Q.tissue_mask(cnt.sum(1), 100, xy, P, largest=True)),
        ("artefact_lawn_min_counts", lambda: Q.lawn_ratios([1.0], [1.0], ["g"])),
        ("artefact_smooth_um", lambda: Q.artefact_check(f"{tmp}/art_hex.txt", f"{tmp}/art_features.tsv", on, xy, P, ["geneA"],
                                                        reference=["Gm42418"], proliferation=["Mki67"], log=lambda m: None)),
        ("nuclear_anchor", lambda: Q.nuclear_pileup([1.0], [1.0], ["Malat1"], [1.0], np.ones((5, 5)), 1.0, (0.0, 0.0), ["Actb"])),
        ("program_cos_min", lambda: Q.seed_stability([(["g"], np.ones((1, 1)))], [{0}])),
        ("program_cos_min", lambda: Q.compare_kept({"fine": {1}}, {"fine": {1}}, pairs=[(1, 1, 0.9)])),
        ("mask_largest_piece", lambda: Q.main(["mask", "--hex", f"{tmp}/art_hex.txt", "--pitch-um", "18", "--floor", "5",
                                                "--out", f"{tmp}/never.npz"])),
    )
    for key, call in refusals:
        try:
            call()
        except profiles.ProfileRequired as e:
            assert f"qc_checks.{key}" in str(e) and "--profile" in str(e), (key, str(e))
        else:
            raise AssertionError(f"no profile: {key} must refuse")
    assert not os.path.exists(f"{tmp}/never.npz")
    _, sh = NUC([1.0, 2.0], [1.0, 2.0], ["Malat1", "x"], [1.0, 1.0], np.pad(np.ones((60, 60)), 30), 1.0, (-40.0, -40.0),
                ["x"], contrast=None, profile=profiles.load_dir(_strip(tmp, "nuclear_contrast")))
    assert profiles.is_unmeasured(sh["contrast"]) and profiles.is_unmeasured(sh["contrast_enrichment"]), sh


def _strip(tmp, *drop):
    """A copy of the pup profile without the named qc_checks keys (a dataset that declares the rest)."""
    d = f"{tmp}/prof_strip"
    os.makedirs(d, exist_ok=True)
    frag = json.load(open(os.path.join(PUP.path, "qc_checks.json")))
    json.dump({k: v for k, v in frag.items() if k not in drop}, open(f"{d}/qc_checks.json", "w"))
    return d


def main():
    t0 = time.time()
    tmp = tempfile.mkdtemp()
    try:
        nk = test_dilate_largest_piece(tmp)
        slide = artefact_slide(tmp)
        r = test_artefact_versions(tmp, slide)
        sh = test_nuclear_pileup()
        ns = test_program_match_seed_stability()
        test_compare_kept_and_filters(tmp)
        test_cli(tmp, slide)
        test_no_profile(tmp, slide)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_qc_checks ({time.time() - t0:.1f} s): one hexagon -> 7 / 19 rows; disk + 2 rings kept ({nk} rows), "
          f"specks dropped, no floor refuses; artefact r {r}; candidate A only; wc_ removes the class step, loc_ the gradient; "
          f"nuclear shift ({sh['dx']:+.0f}, {sh['dy']:+.0f}) um recovered; seed n_seeds {ns}; compare_kept by id and through "
          f"pairs; filter_features / apply_mask / kept_programs; CLI mask + artefact")


if __name__ == "__main__":
    main()
