#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 (port of the home check of earlier analysis code by the same author (not distributed)). OFFLINE, synthetic.
"""cartoagent_lite.home_check through CI, on a synthetic slide written as punkst files (hex token file, results, model,
features) plus thin-tier and peel outputs, run through the CLI (beds -> census -> verdicts):

  T1  program 1 concentrated with its own genes           -> GENUINE (and under Amendment 23: 6 specific genes)
  T2  results say program 2, molecules are background's   -> NOTPROG-BORROWED (rung 2 FAIL on its owned genes, rung 1 FAIL)
  T3  "F97-like": its only testable core gene is a shared, abundant gene it owns (60 rarer genes outrank it by fold
      change); its specific genes are too rare to test (NOT_MEASURED)                         -> GENUINE; INCONCLUSIVE under Amendment 23
  T4  four hexagons                                       -> INCONCLUSIVE (no testable core gene)
  program 0 declared                                      -> AMBIENT-DECLARED
  T6  (synth(rare=True), program 6) "F48-like": its only testable core gene is a shared abundant gene (not specific); its four
      specific genes are too rare for rung 2 (NOT_MEASURED) yet hold ~30 molecules each in the bed at ~144x the section rate
                                                          -> GENUINE (A21); INCONCLUSIVE under A23 item 1 alone; GENUINE
                                                             under Amendment 24a (specific_poisson); T3 stays INCONCLUSIVE
plus: the claim rule (thin_beds demo), the home table (home_table demo), attribution sliced to nominated columns equals
the full attribution, one section == no sections, per-section references (a second section of background alone leaves
a bed's enrichment unchanged, the slide-wide reference would not), and the theta co-ordering checks.

Run: python3 tests/test_home_check.py
"""

import contextlib
import io
import json
import os
import re
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_home_check: numpy/scipy not available in this interpreter")
    sys.exit(0)

import pandas as pd  # noqa: E402

from cartoagent_lite import home_check as hc  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402

PITCH = 18.0
# Generalizable-gates sweep (2026-10-27): every home_check value comes from a declared dataset profile. These tests were written
# for the pup's values, so they name the pup's profile; no expected value changed.
PROFILE = "pup_xenium5k"
PUP = profiles.load(PROFILE)


def pv(key):
    """The pup profile's home_check value (formerly the module constant)."""
    return PUP.get("home_check", key)


def synth(d, K=6, n=60, seed=7, extra_section=False, rare=False):
    """Writes hex.txt, theta.tsv, model.tsv, features.tsv, peel_rows.npz, peel_beds.tsv, thin_units.tsv,
    thin_assignments.tsv, coarse_family.tsv into d. Returns dict of paths and region masks. rare: a seventh program (K = 7)
    in bed T6 for Amendment 24a (shared gene hk2 owned by it, 60 rare genes q outranking hk2 by fold change, four specific
    genes s too rare for rung 2 but enriched); the default slide is unchanged."""
    rng = np.random.default_rng(seed)
    genes = ([f"bg{i}" for i in range(10)] + [f"a{i}" for i in range(6)] + [f"b{i}" for i in range(6)] + ["hk"]
             + [f"r{i}" for i in range(60)] + [f"c{i}" for i in range(4)] + [f"f{i}" for i in range(10)])
    if rare:
        K = 7
        genes += ["hk2"] + [f"q{i}" for i in range(60)] + [f"s{i}" for i in range(4)]
    gi = {g: i for i, g in enumerate(genes)}
    G = len(genes)
    B = np.full((G, K), 1e-3)
    for g in genes:
        if g.startswith("bg"):
            B[gi[g], 0] = 1000.0; B[gi[g], 2] = 20.0
        elif g.startswith("a"):
            B[gi[g], 1] = 100.0
        elif g.startswith("b"):
            B[gi[g], 2] = 100.0; B[gi[g], 0] = 50.0
        elif g.startswith("r"):
            B[gi[g], 3] = 2.0
        elif g.startswith("c"):
            B[gi[g], 4] = 100.0
        elif g.startswith("f"):
            B[gi[g], 5:] = rng.uniform(10, 50, K - 5)
    B[gi["hk"], 0], B[gi["hk"], 3] = 300.0, 500.0
    if rare:
        B[[gi[f"f{i}"] for i in range(10)], 6] = 1e-3
        B[gi["hk2"], 0], B[gi["hk2"], 6] = 300.0, 500.0
        B[[gi[f"q{i}"] for i in range(60)], 6] = 2.0
        B[[gi[f"s{i}"] for i in range(4)], 6] = 30.0
    Bn = B / B.sum(0)
    # lattice and regions
    yy, xx = np.mgrid[0:n, 0:n]
    xy = np.column_stack([xx.ravel() * PITCH + (yy.ravel() % 2) * PITCH / 2, yy.ravel() * PITCH * np.sqrt(3) / 2])
    i_, j_ = xx.ravel(), yy.ravel()
    reg = {"T1": (i_ >= 5) & (i_ < 25) & (j_ >= 5) & (j_ < 15), "T2": (i_ >= 30) & (i_ < 50) & (j_ >= 5) & (j_ < 15),
           "T3": (i_ >= 5) & (i_ < 10) & (j_ >= 40) & (j_ < 45), "T4": (i_ >= 40) & (i_ < 42) & (j_ >= 40) & (j_ < 42)}
    if rare:
        reg["T6"] = (i_ >= 15) & (i_ < 20) & (j_ >= 40) & (j_ < 45)
    N = len(xy)
    gen = np.zeros((N, K)); gen[:, 0] = 1.0                      # composition the molecules are drawn from
    rep = gen.copy()                                              # composition the results file reports
    for name, k, share in (("T1", 1, 0.5), ("T3", 3, 0.8), ("T4", 4, 0.8)) + ((("T6", 6, 0.8),) if rare else ()):
        gen[reg[name]] = 0; gen[reg[name], 0] = 1 - share; gen[reg[name], k] = share
    rep[:] = gen
    rep[reg["T2"]] = 0; rep[reg["T2"], 0] = 0.3; rep[reg["T2"], 2] = 0.7
    if extra_section:                                            # a second section of background alone, 5 mm away
        xy = np.vstack([xy, xy + [n * PITCH + 5000.0, 0]])
        gen = np.vstack([gen, np.eye(K)[np.zeros(N, int)]]); rep = np.vstack([rep, np.eye(K)[np.zeros(N, int)]])
        reg = {k: np.r_[v, np.zeros(N, bool)] for k, v in reg.items()}
        N = 2 * N
    fo = rng.permutation(G)                                       # feature order differs from the model's
    with open(f"{d}/features.tsv", "w") as fh:
        fh.write("".join(f"{genes[g]}\t1\n" for g in fo))
    pos = {g: p for p, g in enumerate(fo)}
    with open(f"{d}/hex.txt", "w") as hx, open(f"{d}/theta.tsv", "w") as th:
        th.write("unit\tx\ty\t" + "\t".join(str(k) for k in range(K)) + "\n")
        for h in range(N):
            cnt = rng.multinomial(rng.poisson(40), gen[h] @ Bn.T)
            nz = np.flatnonzero(cnt)
            toks = " ".join(f"{pos[g]} {cnt[g]}" for g in sorted(nz, key=lambda g: pos[g]))
            hx.write(f"{rng.integers(1e9)}\t{xy[h, 0]:.2f}\t{xy[h, 1]:.2f}\t{len(nz)}\t{cnt.sum()}\t{toks}\n")
            if h != 17:                                           # the results file drops one unit
                th.write(f"u{h}\t{xy[h, 0]:.2f}\t{xy[h, 1]:.2f}\t" + "\t".join(f"{v:.4g}" for v in rep[h]) + "\n")
    order = rng.permutation(G)
    pd.DataFrame(B[order], index=[genes[g] for g in order], columns=[str(k) for k in range(K)]).rename_axis("Feature") \
        .to_csv(f"{d}/model.tsv", sep="\t")
    # peel rows = the hex rows (float32), two stable halves + one unstable strip
    pbed = np.where(xy[:, 0] < n * PITCH / 2, 0, 1)
    pbed[(xy[:, 1] > 50 * PITCH)] = 2
    np.savez_compressed(f"{d}/peel_rows.npz", x=xy[:, 0].astype(np.float32), y=xy[:, 1].astype(np.float32), bed=pbed)
    pd.DataFrame(dict(bed=[0, 1, 2, -1], stable=[1, 1, 0, 0], n_hex=[int((pbed == b).sum()) for b in (0, 1, 2)] + [0])) \
        .to_csv(f"{d}/peel_beds.tsv", sep="\t", index=False)
    units, rows = [], []
    for u, (name, k) in enumerate((("T1", 1), ("T2", 2), ("T3", 3), ("T4", 4)) + ((("T6", 6),) if rare else ())):
        units.append(dict(unit=u, program=k, size=int(reg[name].sum()), kind="thin"))
        rows += [dict(x=x, y=y, unit=u) for x, y in xy[reg[name]]]
    sat = (i_ >= 52) & (i_ < 55) & (j_ >= 20) & (j_ < 30)
    sat = np.r_[sat, np.zeros(N - len(sat), bool)]
    units.append(dict(unit=9, program=5, size=int(sat.sum()), kind="satellite"))
    rows += [dict(x=x, y=y, unit=9) for x, y in xy[sat]]
    pd.DataFrame(units).to_csv(f"{d}/thin_units.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(f"{d}/thin_assignments.tsv", sep="\t", index=False)
    fam = reg["T1"] | (xy[:, 1] < 3 * PITCH)
    pd.DataFrame(dict(x=xy[fam, 0], y=xy[fam, 1], program=1)).to_csv(f"{d}/coarse_family.tsv", sep="\t", index=False)
    return dict(xy=xy, reg=reg, N=N)


def run_cli(d, out, *extra, specific=False, sections="none", census=True, pitch="18", rule="3x"):
    """rule "3x" (the default HERE, given explicitly): the pre-v1 record, as every test before presence rule v1 ran it (census
    --attribution nominated, verdicts --presence-rule 3x); rule "v1": census --attribution all, verdicts --presence-rule v1."""
    q = io.StringIO()
    with contextlib.redirect_stdout(q):
        hc.main(["beds", "--units", f"{d}/thin_units.tsv", "--assignments", f"{d}/thin_assignments.tsv",
                 "--rows", f"{d}/peel_rows.npz", "--families", f"{d}/coarse_family.tsv", "--pitch-um", "18",
                 "--out", f"{d}/thin_beds.npz", "--profile", PROFILE])
        if census:
            hc.main(["census", "--hex", f"{d}/hex.txt", "--theta", f"{d}/theta.tsv", "--beta", f"{d}/model.tsv",
                     "--features", f"{d}/features.tsv", "--thin-beds", f"{d}/thin_beds.npz", "--peel-rows",
                     f"{d}/peel_rows.npz", "--peel-beds", f"{d}/peel_beds.tsv", "--pitch-um", "18", "--sections", sections,
                     "--chunk", "97", "--attribution", "nominated" if rule == "3x" else "all", "--out", f"{d}/census",
                     "--profile", PROFILE])
        hc.main(["verdicts", "--npz", f"{d}/census/census.npz", "--theta-mass", f"{d}/census/theta_mass_beds.tsv",
                 "--beta", f"{d}/model.tsv", "--pitch-um", pitch, "--declared", f"{d}/declared.tsv", "--known-noise",
                 f"{d}/noise.tsv", "--units", f"{d}/thin_units.tsv", "--families", f"{d}/coarse_family.tsv", "--out", out,
                 "--presence-rule", rule, "--profile", PROFILE]
                + (["--a23-specific"] if specific else []) + list(extra))
    return pd.read_csv(f"{out}/pair_verdicts.tsv", sep="\t"), pd.read_csv(f"{out}/home_verdicts.tsv", sep="\t"), q.getvalue()


def test_claim_and_home_table():
    pxy = np.array([[0, 0], [18, 0], [36, 0], [54, 0]], float)
    uxy = np.array([[1, 0], [17, 0], [19, 0], [36, 10]], float)     # row 1 claimed twice by program 5; (36, 10) is off-lattice
    prog, share, n = hc.claim(uxy, np.array([7, 5, 5, 9]), pxy, 18.0)
    assert prog.tolist() == [7, 5, -1, -1] and share == 0.75 and n == 2, (prog, share, n)
    prog, _, _ = hc.claim(np.array([[0, 0], [1, 0], [2, 0]], float), np.array([8, 3, 8]), pxy, 18.0)
    assert prog[0] == 8                                               # majority wins
    prog, _, _ = hc.claim(np.array([[0, 0], [1, 0]], float), np.array([8, 3]), pxy, 18.0)
    assert prog[0] == 3                                               # tie: lower id
    v = pd.DataFrame(dict(factor=[1, 1, 97, 2], bed=["T1", "CF2", "T97", "CF2"], mass=[1.0] * 4, enrichment=[9.0, 2.0, 50.0, 7.0],
                          verdict=["GENUINE", "GENUINE", "GENUINE", "MIDDLE"]))
    u = pd.DataFrame(dict(program=[1, 1, 97], size=[10, 5, 3], kind=["thin", "satellite", "thin"]))
    f = pd.DataFrame(dict(x=[0, 1], y=[0, 1], program=[2, 2]))
    t = hc.home_table(v, u, f, known_noise={97}, ds="pup")
    assert t[["bed", "kept", "hex"]].values.tolist() == [["T1", True, 10], ["T97", False, 3], ["CF2", False, 2]], t


def test_pipeline():
    d = tempfile.mkdtemp()
    S = synth(d)
    pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
    pd.DataFrame(dict(factor=[3])).to_csv(f"{d}/noise.tsv", sep="\t", index=False)
    vd, home, log = run_cli(d, f"{d}/v_off")
    V = {(int(r.factor), r.bed): r for r in vd.itertuples()}
    assert set(b for _, b in V) >= {"P0", "P1", "T1", "T2", "T3", "T4", "CF1"} and "T5" not in set(vd.bed), sorted(set(vd.bed))
    assert "P2" not in set(vd.bed), "an unstable peel bed is not a bed"
    assert V[(1, "T1")].verdict == "GENUINE", V[(1, "T1")]
    assert V[(2, "T2")].verdict == "NOTPROG-BORROWED" and V[(2, "T2")].rung2_verdict == "FAIL", V[(2, "T2")]
    assert V[(2, "T2")].payload.startswith("not the program: borrowed carriers"), V[(2, "T2")].payload
    rb = re.findall(r"(?:^|;)r\d+:([A-Za-z_-]+)", V[(3, "T3")].rung2_genes)
    assert V[(3, "T3")].verdict == "GENUINE" and "hk:pass" in V[(3, "T3")].rung2_genes \
        and len(rb) == 19 and set(rb) == {"NOT_MEASURED"}, V[(3, "T3")].rung2_genes
    assert V[(4, "T4")].verdict == "INCONCLUSIVE" and V[(4, "T4")].payload == "no testable core gene", V[(4, "T4")]
    assert all(r.verdict == "AMBIENT-DECLARED" for (k, _), r in V.items() if k == 0)
    assert V[(4, "T4")].nominated_by == "residency+enrichment" and V[(2, "T2")].nominated_by == "residency+enrichment"
    assert "MISCALIBRATED" in log, "a known-noise factor GENUINE is a calibration violation"
    h = {r.bed: r for r in home.itertuples()}
    assert h["T1"].kept and not h["T3"].kept and not h["T2"].kept and h["CF1"].tier == "coarse", home
    assert h["T1"].hex == int(S["reg"]["T1"].sum())
    # Amendment 23 item 1: off == the registered table; on demotes exactly the GENUINE rows resting on no specific gene
    vd_on, _, _ = run_cli(d, f"{d}/v_on", specific=True, census=False)
    vd2, _, _ = run_cli(d, f"{d}/v_off2", census=False)
    assert open(f"{d}/v_off/pair_verdicts.tsv").read() == open(f"{d}/v_off2/pair_verdicts.tsv").read()
    assert "specific_testable" not in vd.columns
    W = {(int(r.factor), r.bed): r for r in vd_on.itertuples()}
    assert W[(3, "T3")].verdict == "INCONCLUSIVE" and W[(3, "T3")].payload.startswith("insufficient specific support (0 "), W[(3, "T3")]
    assert not isinstance(W[(3, "T3")].specific_pass, str), "T3 rests on hk alone: no specific passing core gene"
    assert W[(1, "T1")].verdict == "GENUINE" and len(W[(1, "T1")].specific_testable.split(",")) == 6
    assert W[(1, "T1")].specific_pass == W[(1, "T1")].specific_testable, W[(1, "T1")]
    for r in vd_on.itertuples():                                  # GENUINE rests on >= SPEC_MIN specific PASSING core genes
        sp_ = [] if not isinstance(r.specific_pass, str) else r.specific_pass.split(",")
        assert r.verdict != "GENUINE" or len(sp_) >= pv("spec_min"), r
    # SPEC_MIN boundary (1, pinned at the freeze): T1's core cut to 1 / 2 specific passing genes stays GENUINE (the draft's 2
    # demoted the first); T3, with 0, is the INCONCLUSIVE side of the boundary
    for nd, want in ((5, "GENUINE"), (4, "GENUINE")):
        pd.DataFrame(dict(gene=[f"a{i}" for i in range(1, 1 + nd)])).to_csv(f"{d}/drop.tsv", sep="\t", index=False)
        vo, _, _ = run_cli(d, f"{d}/v_drop{nd}", "--drop-genes", f"{d}/drop.tsv", census=False)
        vs, _, _ = run_cli(d, f"{d}/v_drop{nd}s", "--drop-genes", f"{d}/drop.tsv", specific=True, census=False)
        ro, rs = vo.set_index(["factor", "bed"]).loc[(1, "T1")], vs.set_index(["factor", "bed"]).loc[(1, "T1")]
        assert ro.verdict == "GENUINE" and rs.verdict == want and len(rs.specific_pass.split(",")) == 6 - nd, (nd, ro.verdict, rs)
    beta = pd.read_csv(f"{d}/model.tsv", sep="\t", index_col=0)
    gix = {g: i for i, g in enumerate(beta.index)}
    Bm = beta.to_numpy(np.float64)
    assert hc.specificity(Bm, profile=PROFILE).sum(0).tolist() == [pv("spec_rank")] * 6     # exactly the top spec_rank per program
    assert not hc.specificity(Bm, profile=PROFILE)[gix["hk"], 3] and hc.specificity(Bm, 61)[gix["hk"], 3] and not hc.specificity(Bm, 60)[gix["hk"], 3]
    assert all(hc.specificity(Bm, 6)[gix[f"a{i}"], 1] for i in range(6))           # 60 rarer genes outrank hk in program 3
    changed = [p for p in V if V[p].verdict != W[p].verdict]
    assert (3, "T3") in changed and all(V[p].verdict == "GENUINE" and W[p].verdict == "INCONCLUSIVE" for p in changed), changed
    # the floor, the ds column, the theta / beta integrity check
    st = json.load(open(f"{d}/v_off/STATUS.json"))
    assert st["floor_mol_per_hex"] == 0.05 and st["rho_min"] == 0.9 and st["spearman_theta_beta"] >= 0.9, st
    _, hd, _ = run_cli(d, f"{d}/v_ds", "--ds", "syn", census=False)
    assert set(hd.ds) == {"syn"} and home.ds.isna().all(), (set(hd.ds), set(home.ds))
    beta = pd.read_csv(f"{d}/model.tsv", sep="\t", index_col=0)
    beta[beta.columns[::-1]].set_axis(beta.columns, axis=1).to_csv(f"{d}/model_rev.tsv", sep="\t")     # programs relabelled
    args = dict(npz=f"{d}/census/census.npz", theta_mass=f"{d}/census/theta_mass_beds.tsv", beta=f"{d}/model_rev.tsv", pitch_um=18.0,
                presence_rule="3x", profile=PROFILE)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            hc.run_verdicts(out=f"{d}/v_rev", **args)
        raise AssertionError("theta and beta from different fits must stop")
    except SystemExit as e:
        assert "different" in str(e), e
    with contextlib.redirect_stdout(io.StringIO()):
        assert hc.run_verdicts(out=f"{d}/v_rev", rho_min=None, **args)["spearman_theta_beta"] < 0.9
    # the census: one section == no sections, byte for byte
    d1 = f"{d}/census"
    tm_none = open(f"{d1}/theta_mass_beds.tsv").read()
    z_none = dict(np.load(f"{d1}/census.npz"))
    run_cli(d, f"{d}/v_sec", sections="auto")
    assert open(f"{d1}/theta_mass_beds.tsv").read() == tm_none, "one detected section must reproduce sections=none"
    z_auto = np.load(f"{d1}/census.npz")
    assert all(np.array_equal(z_none[k], z_auto[k]) for k in z_none), [k for k in z_none if not np.array_equal(z_none[k], z_auto[k])]
    # attribution sliced to nominated columns == the full attribution
    xy = hc.hex_xy(f"{d}/hex.txt")
    tz = np.load(f"{d}/thin_beds.npz")
    beds = hc.bed_masks(len(xy), np.arange(len(xy)), np.ones(len(xy), bool), None, (), None, tz["prog"], tz["cfam"])
    K = 6
    with contextlib.redirect_stdout(io.StringIO()):
        full = hc.census_attribution(f"{d}/hex.txt", f"{d}/theta.tsv", f"{d}/model.tsv", f"{d}/features.tsv", beds,
                                     [(k, n) for k in range(K) for n, _ in beds], chunk=97)
        some = hc.census_attribution(f"{d}/hex.txt", f"{d}/theta.tsv", f"{d}/model.tsv", f"{d}/features.tsv", beds,
                                     [(1, "T1"), (3, "T1"), (2, "T2")], chunk=97)
    assert set(some) == {(0, 1), (0, 3), (1, 2)} and all(np.array_equal(some[p], full[p]) for p in some)
    assert full[(0, 1)].dtype == np.float32
    tot = np.array([int(l.split("\t", 5)[4]) for l in open(f"{d}/hex.txt")], float)   # every molecule is split over the K programs
    tot[17] = 0                                                       # ... except on the unit the results file dropped
    for b, (name, m) in enumerate(beds):
        got = sum(float(full[(b, k)].astype(np.float64).sum()) for k in range(K))
        assert abs(got / tot[m].sum() - 1) < 1e-5, (name, got, tot[m].sum())
    # theta co-ordering: a results row that matches no hex row is refused
    lines = open(f"{d}/theta.tsv").read().splitlines()
    open(f"{d}/theta_bad.tsv", "w").write("\n".join(lines + ["u999\t-500.00\t-500.00\t" + "\t".join(["0.2"] * K)]) + "\n")
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            hc.census_mass(f"{d}/hex.txt", f"{d}/theta_bad.tsv", f"{d}/model.tsv", f"{d}/features.tsv", beds, profile=PROFILE)
        raise SystemExit("left-over theta rows were accepted")
    except ValueError as e:                     # punkst_io.co_ordered refuses with a ValueError
        assert "co-ordered" in str(e), e


def test_constants_and_boundaries():
    """The registered verdict constants (changing one is a preregistration amendment) and each rule right at its boundary."""
    assert tuple(pv(k) for k in ("lam", "near_tie", "res_bar", "enr_bar", "floor_mol_per_hex", "spec_rank", "spec_min",
                                 "rho_min")) == (0.6, 1.5, 0.01, 2.0, 0.05, 50, 1, 0.90)
    assert (hc.EXACT_BANDS, pv("exact_nmin"), pv("exact_fold"), pv("exact_alpha")) == (("NOT_MEASURED",), 10, 4.0, 1e-6)   # Amendment 24a
    # triage bars (nominated_by column; the pre-v1 record's gate): residency >= 0.01 or enrichment >= 2, nothing else (a
    # program's own T / CF bed is home). Pinned as the record identity; rule v1 scores every pair with factor mass
    tm = pd.DataFrame(dict(factor=[1, 2, 3, 4, 5], bed=["P0"] * 4 + ["T5"], mass=[1.0] * 5,
                           residency=[0.0099, 0.01, 0.001, 0.001, 0.0], enrichment=[1.99, 1.0, 2.0, 1.999, 0.5]))
    pairs, _, _ = hc.nominate(tm, ["P0", "T5"], profile=PROFILE)
    assert pairs == {(2, "P0"): "residency", (3, "P0"): "enrichment", (5, "T5"): "home"}, pairs
    # near tie: owner share < 1.5 x the rank-2 share (gene 0: 1.3x -> tie; gene 1: 2x -> no tie)
    Bm = np.array([[13.0, 10.0, 1e-3], [20.0, 10.0, 1e-3], [1e-3, 1e-3, 5.0]])
    A = hc.artifact_a(Bm, ["g0", "g1", "g2"], profile=PROFILE)
    assert A["near_tie"].tolist() == [True, False, False], A["near_tie"]
    # relevance: LAM log P(g|k) + (1 - LAM) log lift, re-derived here (the 0.3 ranking differs, so the test can tell)
    rng = np.random.default_rng(3)
    Bm = np.exp(rng.normal(0, 2, (40, 3)))
    A = hc.artifact_a(Bm, [f"g{i}" for i in range(40)], profile=PROFILE)
    Bnm = Bm / Bm.sum(0); Pg = Bm.sum(1) / Bm.sum()
    rel = lambda lam: [list(np.argsort(lam * np.log(Bnm[:, k]) + (1 - lam) * np.log(Bnm[:, k] / Pg))[::-1][:20]) for k in range(3)]
    assert [A["rel20"][k] for k in range(3)] == rel(0.6) != rel(0.3)


def _poisson_upper_ref(n, mu):
    """P(X >= n | Poisson(mu)) in 60-digit decimal arithmetic: e^-mu x sum_{k >= n} mu^k / k!, summed until a term is
    1e-70 of the sum (an independent check of the scipy-based tail)."""
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 60
        m = Decimal(repr(float(mu)))
        t = Decimal(1)
        for k in range(1, n + 1):
            t = t * m / k
        tot, k = Decimal(0), n
        while True:
            tot += t
            k += 1
            t = t * m / k
            if t < tot * Decimal("1e-70"):
                break
        return float(tot / m.exp())


def test_poisson_tail():
    """Amendment 24a's one-sided exact Poisson test: P(X >= n) against an exact decimal sum and published values, accurate to
    1e-12 relative (and far better absolute) over the range the rule needs (n 1..200, mu up to 150, p down to 1e-74)."""
    known = {(10, 1.0): 1.1142547833872071e-07,     # 1 - e^-1 sum_{k<10} 1/k!
             (1, 0.5): 1 - np.exp(-0.5), (5, 5.0): 0.5595067149347875, (3, 10.0): 0.9972306042844884}
    for (n, mu), want in known.items():
        assert abs(hc.poisson_upper(n, mu) / want - 1) < 1e-12, (n, mu, hc.poisson_upper(n, mu), want)
    for n, mu in [(10, 0.5), (12, 0.27), (20, 3.0), (67, 2.16), (100, 40.0), (50, 49.5), (200, 150.0), (10, 1e-3), (1, 1e-9)]:
        got, ref = hc.poisson_upper(n, mu), _poisson_upper_ref(n, mu)
        assert abs(got / ref - 1) < 1e-12, (n, mu, got, ref)
    assert hc.poisson_upper(0, 3.0) == 1.0 and hc.poisson_upper(-2, 3.0) == 1.0 and hc.poisson_upper(4, 0.0) == 0.0
    # exact_rare at each boundary: count >= 10, raw >= 4 (inclusive), p < 1e-6 (strict); st = (count, mph, comp, raw, exp, sc)
    # the expectation is count / raw (the section rate); the share-based `exp` slot is ignored
    ok = lambda cnt, raw, exp=np.nan: hc.exact_rare((cnt, 0.0, np.nan, raw, exp, 15.0), profile=PROFILE)[0]
    assert ok(30, 4.0) and not ok(9, 100.0) and not ok(30, 3.999) and not ok(10, np.nan)    # 30 at fold 4: mu 7.5, p 4.9e-10
    assert not ok(10, 4.0)                               # 10 at fold 4: mu 2.5, p 2.8e-4
    assert not hc.exact_rare(None, profile=PROFILE)[0]
    lo, hi = 0.01, 5.0                                   # mu* with P(X >= 10 | mu*) = 1e-6, by bisection
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if hc.poisson_upper(10, mid) < 1e-6 else (lo, mid)
    assert ok(10, 10 / (lo * (1 - 1e-6))) and not ok(10, 10 / (hi * (1 + 1e-6))), (lo, hi)
    # the expectation is the section rate (count / raw fold), not rung 2's share-based expected count: count / raw = 2.67
    # gives p 2.3e-5 (no) even with a share expectation of 0.3; count / raw = 0.12 gives p < 1e-6 (yes) even with a share
    # expectation of 50
    assert hc.poisson_upper(12, 12 / 4.5) > 1e-6 and not ok(12, 4.5, 0.3) and ok(12, 100.0, 50.0)


def test_a24_exact():
    """Amendment 24a on a fixture bed (T6, program 6) whose specific genes are all NOT_MEASURED but rare and strongly enriched:
    GENUINE under A21 (its shared gene passes), INCONCLUSIVE under A23 item 1 alone (no specific passing gene), GENUINE again
    with 24a (four specific genes by the exact test). T3 (specific genes ~3 molecules each) stays INCONCLUSIVE either way."""
    d = tempfile.mkdtemp()
    synth(d, rare=True)
    pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
    pd.DataFrame(dict(factor=[3])).to_csv(f"{d}/noise.tsv", sep="\t", index=False)
    nr = "--no-rho-check"                    # seven programs, one of them in 25 hexagons: the rank check has too few masses to judge
    v21, _, _ = run_cli(d, f"{d}/v21", nr)
    v24, h24, _ = run_cli(d, f"{d}/v24", nr, specific=True, census=False)           # 24a on by default with item 1
    v23, h23, _ = run_cli(d, f"{d}/v23", nr, "--no-a24-exact", specific=True, census=False)
    A, B, C = (v.set_index(["factor", "bed"]) for v in (v21, v23, v24))
    r = C.loc[(6, "T6")]
    sgenes = {f"s{i}" for i in range(4)}
    bands = dict(x.split("(")[0].split(":") for x in r.rung2_genes.split(";"))
    assert {g for g, b in bands.items() if b == "NOT_MEASURED"} >= sgenes and bands["hk2"] == "pass", bands
    assert A.loc[(6, "T6"), "verdict"] == "GENUINE" and B.loc[(6, "T6"), "verdict"] == "INCONCLUSIVE", (A.loc[(6, "T6")], B.loc[(6, "T6")])
    assert B.loc[(6, "T6"), "payload"] == "insufficient specific support (0 specific passing core gene(s))", B.loc[(6, "T6"), "payload"]
    assert r.verdict == "GENUINE" and not isinstance(r.specific_pass, str) and set(r.specific_poisson.split(",")) == sgenes, r
    ps = [float(x) for x in r.specific_poisson_p.split(",")]
    assert len(ps) == 4 and max(ps) < pv("exact_alpha"), ps
    assert "hk2" not in str(r.specific_testable) and r.architecture in ("owned-carrier", "re-mixed-carriers")
    for t in ((3, "T3"),):                                                     # rare specific genes under 10 molecules: no rescue
        assert B.loc[t, "verdict"] == C.loc[t, "verdict"] == "INCONCLUSIVE" and not isinstance(C.loc[t, "specific_poisson"], str)
        assert C.loc[t, "payload"] == "insufficient specific support (0 specific passing core gene(s), 0 by the exact test)"
    # 24a off == the A23 verdicts: no specific_poisson column; 24a on changes only INCONCLUSIVE -> GENUINE rows that rest on
    # exact-test genes alone, and never the rung-2 verdict
    assert "specific_poisson" not in v23.columns and "specific_poisson" in v24.columns
    assert (B.rung2_verdict.fillna("-") == C.rung2_verdict.fillna("-")).all()
    ch = C.index[B.verdict != C.verdict]
    assert (6, "T6") in ch and all(B.loc[p, "verdict"] == "INCONCLUSIVE" and C.loc[p, "verdict"] == "GENUINE"
                                   and isinstance(C.loc[p, "specific_poisson"], str) and A.loc[p, "verdict"] == "GENUINE" for p in ch), ch
    for p in C.index:                                                           # GENUINE rests on >= SPEC_MIN specific genes
        n = sum(len(str(C.loc[p, c]).split(",")) for c in ("specific_pass", "specific_poisson") if isinstance(C.loc[p, c], str))
        assert C.loc[p, "verdict"] != "GENUINE" or n >= pv("spec_min"), p
    st23, st24 = (json.load(open(f"{d}/{o}/STATUS.json")) for o in ("v23", "v24"))
    assert st24["a24_exact"] is True and st24["exact_alpha"] == 1e-6 and st23["a24_exact"] is False and st23["exact_alpha"] is None
    h = {x.bed: x for x in h24.itertuples()}
    assert h["T6"].kept and not {x.bed: x for x in h23.itertuples()}["T6"].kept
    # item 1 off: 24a has nothing to act on (A21 verdicts, no specific columns)
    assert "specific_poisson" not in v21.columns and json.load(open(f"{d}/v21/STATUS.json"))["a24_exact"] is False
    # the exact test does not depend on the floor: the floor-0.05 sensitivity (pitch 12 um) keeps T6 GENUINE with 24a
    vs, _, _ = run_cli(d, f"{d}/v24_p12", nr, specific=True, census=False, pitch="12")
    assert vs.set_index(["factor", "bed"]).loc[(6, "T6"), "verdict_floor005"] == "GENUINE"


def test_remainder_reference_never_certain():
    """reference "remainder" on the rare-gene slide: a gene with no molecule left outside the bed is an UNKNOWN reference, not a
    zero rate. No pair may carry an infinite fold (review 2026-10-09: inf fold -> mu 0 -> exact-test p 0 -> GENUINE; a tiny p that
    underflows to 0 against a NONZERO reference is legitimate)."""
    d = tempfile.mkdtemp()
    synth(d, rare=True)
    pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
    pd.DataFrame(dict(factor=[3])).to_csv(f"{d}/noise.tsv", sep="\t", index=False)
    run_cli(d, f"{d}/v", "--no-rho-check", specific=True)
    q = io.StringIO()
    with contextlib.redirect_stdout(q):
        hc.run_verdicts(f"{d}/census/census.npz", f"{d}/census/theta_mass_beds.tsv", f"{d}/model.tsv", f"{d}/rem", 18.0,
                        declared=f"{d}/declared.tsv", known_noise=f"{d}/noise.tsv", specific=True, rho_min=None,
                        units=f"{d}/thin_units.tsv", families=f"{d}/coarse_family.tsv", reference="remainder", presence_rule="3x",
                        profile=PROFILE)
    with contextlib.redirect_stdout(q):                    # the mass-floored remainder runs on the same census
        hc.run_verdicts(f"{d}/census/census.npz", f"{d}/census/theta_mass_beds.tsv", f"{d}/model.tsv", f"{d}/remf", 18.0,
                        declared=f"{d}/declared.tsv", known_noise=f"{d}/noise.tsv", specific=True, rho_min=None,
                        units=f"{d}/thin_units.tsv", families=f"{d}/coarse_family.tsv", reference="remainder_floor",
                        presence_rule="3x", profile=PROFILE)
    v = pd.read_csv(f"{d}/rem/pair_verdicts.tsv", sep="\t")
    assert not v.rung2_genes.astype(str).str.contains("infx").any(), v.rung2_genes[v.rung2_genes.astype(str).str.contains("infx")]
    print("PASS test_remainder_reference_never_certain")


def test_sections_reference():
    """A second section holding background alone: per-section references leave T1's enrichment and verdicts as on the
    one-section slide; a slide-wide reference (sections=none) would dilute program 1 and inflate the enrichment."""
    d1, d2 = tempfile.mkdtemp(), tempfile.mkdtemp()
    for d in (d1, d2):
        pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
        pd.DataFrame(dict(factor=[3])).to_csv(f"{d}/noise.tsv", sep="\t", index=False)
    synth(d1)
    synth(d2, extra_section=True)
    a, _, _ = run_cli(d1, f"{d1}/v")
    b, _, _ = run_cli(d2, f"{d2}/v", sections="auto")
    sec = hc._sections("auto", hc.hex_xy(f"{d2}/hex.txt"), 18.0, 1.0, PROFILE)
    assert sec.max() == 1, "two sections expected"
    c, _, _ = run_cli(d2, f"{d2}/v_none", sections="none")
    A = a.set_index(["factor", "bed"]); Bv = b.set_index(["factor", "bed"]); C = c.set_index(["factor", "bed"])
    e1, e2, e3 = A.loc[(1, "T1"), "enrichment"], Bv.loc[(1, "T1"), "enrichment"], C.loc[(1, "T1"), "enrichment"]
    assert abs(e2 / e1 - 1) < 0.02 and e3 > 1.5 * e1, (e1, e2, e3)
    for p in [(1, "T1"), (2, "T2"), (4, "T4")]:
        assert A.loc[p, "verdict"] == Bv.loc[p, "verdict"], (p, A.loc[p, "verdict"], Bv.loc[p, "verdict"])


def _raises(exc, fn, *a, match=""):
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            fn(*a)
    except exc as e:
        assert match in str(e), e
        return
    raise AssertionError(f"{getattr(fn, '__name__', fn)} did not raise {exc.__name__}")


def test_factor_alignment():
    """Review of PR #36, finding 6: theta's topic columns, the model's program columns and the census must carry the same factor ids
    in the same order when the files are CONSUMED (it was checked only by tissue_domains' dry run): a relabelled, truncated or extra
    column would move mass between factors silently (the census indexes programs by position and reports the position as the id)."""
    import functools
    d = tempfile.mkdtemp()
    synth(d)
    xy = hc.hex_xy(f"{d}/hex.txt")
    beds = [("all", np.ones(len(xy), bool))]
    args = (f"{d}/hex.txt", f"{d}/theta.tsv", f"{d}/model.tsv", f"{d}/features.tsv", beds)
    census_mass = functools.partial(hc.census_mass, profile=PROFILE)
    with contextlib.redirect_stdout(io.StringIO()):
        census_mass(*args)                                                        # aligned: runs
    lines = open(f"{d}/theta.tsv").read().splitlines()
    h = lines[0].split("\t")
    variants = {"swap": "\t".join(h[:3] + [h[4], h[3]] + h[5:]),                 # columns 0 and 1 relabelled
                "extra": "\t".join(h + ["6"]),                                   # one topic more than the model
                "short": "\t".join(h[:-1])}                                      # one topic fewer
    for name, hdr in variants.items():
        body = lines[1:] if name != "extra" else [l + "\t0.0" for l in lines[1:]]
        open(f"{d}/theta_{name}.tsv", "w").write("\n".join([hdr] + body) + "\n")
        _raises(ValueError, census_mass, args[0], f"{d}/theta_{name}.tsv", *args[2:], match="different fits")
        _raises(ValueError, hc.census_attribution, args[0], f"{d}/theta_{name}.tsv", *args[2:], [(1, "all")], match="different fits")
    beta = pd.read_csv(f"{d}/model.tsv", sep="\t", index_col=0)
    beta.set_axis([beta.columns[1], beta.columns[0]] + list(beta.columns[2:]), axis=1).to_csv(f"{d}/model_swap.tsv", sep="\t")
    _raises(ValueError, census_mass, args[0], args[1], f"{d}/model_swap.tsv", *args[3:], match="factor ids 0..K-1")
    # the verdict step: the model must hold the census's programs
    pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
    pd.DataFrame(dict(factor=[3])).to_csv(f"{d}/noise.tsv", sep="\t", index=False)
    run_cli(d, f"{d}/v")
    beta.iloc[:, :-1].to_csv(f"{d}/model_short.tsv", sep="\t")
    _raises(ValueError, functools.partial(hc.run_verdicts, profile=PROFILE), f"{d}/census/census.npz",
            f"{d}/census/theta_mass_beds.tsv", f"{d}/model_short.tsv", f"{d}/v_short", 18.0, match="census holds 6 programs, the model 5")


HOME_COLS = ["ds", "factor", "bed", "mass", "enrichment", "verdict", "tier", "kept", "hex"]


def test_empty_home():
    """Review of PR #36, finding 9: every fine unit a satellite / background and no coarse family -> no T / CF bed; the home table is
    empty WITH its columns and STATUS.json reports zero kept homes (pandas had built a column-less frame and `h.tier` crashed)."""
    t = hc.home_table(pd.DataFrame(dict(factor=[1], bed=["P0"], mass=[1.0], enrichment=[3.0], verdict=["GENUINE"])),
                      pd.DataFrame(dict(program=[1], size=[10], kind=["satellite"])))
    assert list(t.columns) == HOME_COLS == hc.HOME_COLS and len(t) == 0 and int(t[t.tier == "fine"].kept.sum()) == 0
    d = tempfile.mkdtemp()
    synth(d)
    u = pd.read_csv(f"{d}/thin_units.tsv", sep="\t")
    u.assign(kind=["satellite", "background"] * (len(u) // 2) + ["satellite"] * (len(u) % 2)).to_csv(f"{d}/thin_units.tsv", sep="\t", index=False)
    pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
    with contextlib.redirect_stdout(io.StringIO()):
        hc.main(["beds", "--units", f"{d}/thin_units.tsv", "--assignments", f"{d}/thin_assignments.tsv", "--rows", f"{d}/peel_rows.npz",
                 "--pitch-um", "18", "--out", f"{d}/thin_beds.npz", "--profile", PROFILE])
        hc.main(["census", "--hex", f"{d}/hex.txt", "--theta", f"{d}/theta.tsv", "--beta", f"{d}/model.tsv", "--features",
                 f"{d}/features.tsv", "--thin-beds", f"{d}/thin_beds.npz", "--peel-rows", f"{d}/peel_rows.npz", "--peel-beds",
                 f"{d}/peel_beds.tsv", "--pitch-um", "18", "--sections", "none", "--attribution", "nominated", "--out", f"{d}/census",
                 "--profile", PROFILE])
        hc.main(["verdicts", "--npz", f"{d}/census/census.npz", "--theta-mass", f"{d}/census/theta_mass_beds.tsv", "--beta",
                 f"{d}/model.tsv", "--pitch-um", "18", "--declared", f"{d}/declared.tsv", "--units", f"{d}/thin_units.tsv", "--out", f"{d}/v",
                 "--presence-rule", "3x", "--profile", PROFILE])
    pv = pd.read_csv(f"{d}/v/pair_verdicts.tsv", sep="\t")
    assert not any(str(b).startswith(("T", "CF")) for b in pv.bed), sorted(set(pv.bed))
    hv = open(f"{d}/v/home_verdicts.tsv").read().splitlines()
    assert hv == ["\t".join(HOME_COLS)], hv
    assert json.load(open(f"{d}/v/STATUS.json"))["home_kept"] == {"fine": 0, "coarse": 0}


BLAS_CHILD = r"""
import importlib.util, io, contextlib, sys
spec = importlib.util.spec_from_file_location("equiv_home_check", sys.argv[1])
if sys.argv[4] == "pin":
    eq = importlib.util.module_from_spec(spec); spec.loader.exec_module(eq)    # pins every BLAS before numpy loads
import numpy as np
sys.path.insert(0, sys.argv[2])
from cartoagent_lite import home_check as hc
d = sys.argv[3]
M = np.load(f"{d}/memb.npy")
with contextlib.redirect_stdout(io.StringIO()):
    c = hc.census_mass(f"{d}/hex.txt", f"{d}/theta.tsv", f"{d}/model.tsv", f"{d}/features.tsv",
                       [(f"B{b}", M[:, b]) for b in range(M.shape[1])], None, 1000, profile="pup_xenium5k")
np.save(sys.argv[5], c["bed_mass"])
try:
    import threadpoolctl
    print(sorted({i["num_threads"] for i in threadpoolctl.threadpool_info() if i.get("user_api") == "blas"}))
except ImportError:
    print("[]")
"""


def test_census_blas_threads():
    """The 2026-10-06 pup census gate failed on bed_mass alone (055d7a6 passed, b55367f failed; no census code between them
    changes a value). bed_mass is the one census array made by a BLAS product (mbf.T @ THm, verbatim from the original), and a
    multithreaded BLAS sums in an order set by its thread count: on a K=192 slide with 60 beds, 1 vs 2 OpenBLAS threads moved
    ~10 % of the cells by one ulp. The identity harness now pins every BLAS to one thread before numpy loads: the same census
    under ambient 1, 2 and 4 threads is then bitwise equal (unpinned it need not be: printed). And its bed_mass check: bitwise
    when the original ran in the job; a stored original's last-bit differences = OK~; anything larger, or any difference after a
    rerun, fails."""
    import subprocess
    d = tempfile.mkdtemp()
    rng = np.random.default_rng(3)
    N, K, G, NB = 3000, 192, 40, 60
    with open(f"{d}/features.tsv", "w") as fh:
        fh.write("".join(f"g{g}\t1\n" for g in range(G)))
    pd.DataFrame(rng.gamma(0.5, 1, (G, K)), index=[f"g{g}" for g in range(G)], columns=[str(k) for k in range(K)]) \
        .rename_axis("Feature").to_csv(f"{d}/model.tsv", sep="\t")
    with open(f"{d}/hex.txt", "w") as hx, open(f"{d}/theta.tsv", "w") as th:
        th.write("unit\tx\ty\t" + "\t".join(map(str, range(K))) + "\n")
        for h in range(N):
            x, y = PITCH * (h % 60), PITCH * (h // 60)
            cnt = rng.poisson(rng.gamma(0.3, 3, G)); nz = np.flatnonzero(cnt)
            hx.write(f"{h}\t{x:.2f}\t{y:.2f}\t{len(nz)}\t{cnt.sum()}\t" + " ".join(f"{g} {cnt[g]}" for g in nz) + "\n")
            th.write(f"u{h}\t{x:.2f}\t{y:.2f}\t" + "\t".join(f"{v:.4g}" for v in rng.dirichlet(np.full(K, 0.05))) + "\n")
    np.save(f"{d}/memb.npy", rng.random((N, NB)) < 0.15)
    harness = os.path.join(REPO_ROOT, "scripts", "equiv_home_check.py")

    def run(threads, mode):
        env = dict(os.environ, **{v: str(threads) for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                                              "VECLIB_MAXIMUM_THREADS")})
        out = f"{d}/bm_{mode}_{threads}.npy"
        r = subprocess.run([sys.executable, "-c", BLAS_CHILD, harness, REPO_ROOT, d, mode, out], env=env, capture_output=True,
                           text=True)
        assert r.returncode == 0, r.stderr
        return np.load(out), r.stdout.strip()

    pinned = [run(t, "pin") for t in (1, 2, 4)]
    for bm, info in pinned:
        assert info in ("[]", "[1]"), f"BLAS not pinned to one thread: {info}"
        assert np.array_equal(bm, pinned[0][0]), f"{int((bm != pinned[0][0]).sum())} bed_mass cells move with the ambient threads"
    free = [run(t, "free")[0] for t in (1, 2)]
    print(f"  unpinned census bed_mass, 1 vs 2 BLAS threads: {int((free[0] != free[1]).sum())} of {free[0].size} cells differ")

    import importlib.util
    spec = importlib.util.spec_from_file_location("equiv_home_check_t", harness)
    eq = importlib.util.module_from_spec(spec); spec.loader.exec_module(eq)
    a = pinned[0][0]
    b = a.copy(); b.flat[[3, 77]] = np.nextafter(b.flat[[3, 77]], np.inf)        # last-bit (summation order) differences
    q = io.StringIO()
    with contextlib.redirect_stdout(q):
        assert eq.check_mass("m", a, a.copy(), rerun=True) is None and not eq.BAD
        assert eq.check_mass("m", a, b, rerun=False) is True and not eq.BAD       # stored original: OK~
        eq.check_mass("m", a, b, rerun=True)                                         # rerun in this job: must be bitwise
        eq.check_mass("m", a, a * (1 + 1e-9), rerun=False)                          # beyond summation order
        eq.check_mass("m", a, a[:-1], rerun=False)
    assert eq.BAD == ["m", "m", "m"], (eq.BAD, q.getvalue())
    assert "OK~ m  2 of" in q.getvalue(), q.getvalue()


def test_background_flags_and_pool_labels():
    rng = np.random.default_rng(0)
    G, K = 200, 10
    Bm = rng.uniform(50, 100, (G, K))                     # every gene common and shared
    Bm[:20] = 0.01; Bm[:20, 3] = 1.0                      # factor 3 owns all 20 rarest genes: the catch-all
    Bm[18:20, 5] = 5.0                                    # factor 5 owns two rare genes: a real scarce program, under the bar
    t, bar = hc.background_flags(Bm, list(range(K)), profile=PROFILE)
    assert bar == max(pv("bg_min"), pv("bg_fold") * 20 / K) == 8.0
    assert t.set_index("factor").rare_genes_owned[3] == 18 and t.set_index("factor").rare_genes_owned[5] == 2
    assert list(t.factor[t.background_flag]) == [3]
    pools = pd.DataFrame(dict(program=[1, 2, 3, 4], hex=[400, 400, 25, 400], null_max_over_observed=[0.05, 0.12, 0.01, 0.31]))
    home = pd.DataFrame(dict(factor=[1, 2], kept=[True, False]))
    lab = hc.pool_labels(pools, home, t, 0.20, 20, profile=PROFILE).set_index("program")
    assert list(lab.kind) == ["structure_fragments", "dispersed", "dispersed", "dispersed"]
    assert list(lab.borderline) == [False, True, True, False]   # 0.12 in [0.10, 0.30); 25 hexagons < 30; 0.31 is out
    assert list(lab.background_flag) == [False, False, True, False]


def test_region_composition():
    tm = pd.DataFrame(dict(factor=[0, 1, 2, 0, 1, 2, 1], bed=["P0"] * 3 + ["P1"] * 3 + ["T1"],
                           mass=[50., 30., 20., 10., 10., 80., 5.], residency=0.0, enrichment=[1.0, 3.0, 2.5, 1.0, 0.5, 4.0, 9.0]))
    r = hc.region_composition(tm, profile=PROFILE).set_index("region")
    assert list(r.index) == ["P0", "P1"]                         # peel regions only
    assert r.suggested["P0"] == "1:0.30 2:0.20"                  # F0 leads by share but is not enriched
    assert r.suggested["P1"] == "2:0.80" and abs(r.top_share["P1"] - 0.8) < 1e-12


# ---------------------------------------------------------------------------------------------- presence rule v1
def _v1_world(NB=3, F=200, seed=0):
    """Arrays for presence_v1: every gene ~1x in every bed (so random cores fail), ten rare probes (the background) at ~1x,
    20 abundance bins of 10 features, 100 molecules of every gene in every bed, above the floor everywhere."""
    rng = np.random.default_rng(seed)
    comp = np.exp(rng.normal(0, 0.1, (NB, F)))
    w = dict(comp=comp, mph=np.ones((NB, F)), raw=comp.copy(), nm=np.zeros((NB, F), bool), dens=np.ones((NB, F)),
             bedgene=np.full((NB, F), 100.0), total=np.arange(F, dtype=float) + 1)
    w["dens"][:, -10:] = 0.001                                    # rare: under 0.005 mol / hex at the pup floor
    return w


def _v1_run(w, cores, share, line="capped", mass=None):
    """presence_v1 on _v1_world arrays; share[b] = the factor's attributed share of every gene's molecules in bed b."""
    NB, F = w["comp"].shape
    K = max(cores) + 1
    bm = np.ones((NB, K)) if mass is None else mass
    core = {k: (np.array(ix), np.array(ix), np.full(len(ix), 1.0 / len(ix)), [f"g{i}" for i in ix]) for k, ix in cores.items()}
    acc = lambda b, k: np.full(F, 100.0 * share[b], np.float32)
    return hc.presence_v1(w["comp"], w["mph"], w["raw"], w["nm"], w["dens"], w["bedgene"], bm, core, w["total"], 0.05, acc, line,
                          profile=PROFILE)


def test_v1_region_line():
    """The capped line: per bed and abundance bin, min(3, max(1.5, q95 fold of the bin's measurable genes)); a bin with no measurable
    gene in a bed has no region line (3x). Bins are 20 equal-count bins by slide-wide molecules (rank 'first')."""
    gbin, members = hc.abundance_bins(np.arange(200, dtype=float)[::-1], profile=PROFILE)
    assert len(members) == 20 and all(len(m) == 10 for m in members) and gbin[0] == 19 and gbin[199] == 0
    comp = np.ones((4, 200)); nm = np.zeros((4, 200), bool)
    comp[0, gbin == 3] = np.linspace(1.0, 2.0, 10)               # q95 1.955 -> line 1.955
    comp[1, gbin == 3] = 1.2                                      # q95 1.2 -> floored at 1.5
    comp[2, gbin == 3] = 9.0                                      # q95 9 -> capped at 3
    nm[3, gbin == 3] = True                                       # nothing measurable -> 3x
    L = hc.region_line(comp, nm, gbin, profile=PROFILE)
    want = np.quantile(np.linspace(1.0, 2.0, 10), 0.95)
    assert np.allclose(L[0, gbin == 3], want) and np.allclose(L[1, gbin == 3], 1.5) and np.allclose(L[2, gbin == 3], 3.0) \
        and np.allclose(L[3, gbin == 3], 3.0), L[:, gbin == 3][:, 0]
    assert np.allclose(L[:, gbin == 4], 1.5)                      # a flat bin at 1x: the 1.5x floor
    # a core gene at 2.5x where its bin's q95 is ~2: passes the capped line, middle at the record's 3x
    w = _v1_world(NB=1)
    gb, _ = hc.abundance_bins(w["total"], profile=PROFILE)
    idx = [int(np.flatnonzero(gb == j)[0]) for j in (2, 6, 10, 14)]
    for i in idx:
        w["comp"][0, gb == gb[i]] = np.linspace(1.0, 2.0, 10)
        w["comp"][0, i] = 2.5
    w["raw"] = w["comp"].copy()
    capped = _v1_run(w, {0: idx}, [0.8])[0][(0, 0)]
    rec = _v1_run(w, {0: idx}, [0.8], line="3x")[0][(0, 0)]
    assert set(t.split(":")[1].split("@")[0] for t in capped["v1_genes"].split(";")) == {"pass"} and capped["v1_vote"], capped
    assert set(t.split(":")[1].split("@")[0] for t in rec["v1_genes"].split(";")) == {"middle"} and not rec["v1_vote"], rec
    assert all(float(t.split("@")[1]) < 3 for t in capped["v1_genes"].split(";")), "the per-gene line is written beside the band"


def test_v1_vote_null_credit():
    """Bed 0: core genes 10x, credited 80 % -> program supported. Bed 1: core ~1x -> no qualifying core evidence. Bed 2: core 10x but
    credited 20 % -> genes only, the passing genes named. Bed 3: EVERY gene 10x except the rare probes -> the vote passes but
    random cores pass too (null p ~ 1) -> genes only, never supported (a known-noise-like pair)."""
    w = _v1_world(NB=4)
    core = [5, 25, 45, 65]
    w["comp"][0, core] = 10; w["comp"][2, core] = 10; w["comp"][3, :-10] = 10
    w["raw"] = w["comp"].copy()
    out, summ = _v1_run(w, {0: core}, [0.8, 0.8, 0.2, 0.8])
    lab = {b: out[(0, b)]["presence_v1"] for b in range(4)}
    assert lab == {0: "program supported", 1: "no qualifying core evidence", 2: "genes only", 3: "genes only"}, lab
    assert out[(0, 0)]["v1_null_q"] < pv("v1_alpha") and out[(0, 0)]["v1_ndraw"] == hc.V1_N2, out[(0, 0)]   # floor hit -> redrawn
    assert out[(0, 3)]["v1_vote"] and out[(0, 3)]["v1_null_p"] > 0.5 and out[(0, 3)]["v1_bg_pass"], out[(0, 3)]
    assert out[(0, 2)]["evidence_genes"] == "g5,g25,g45,g65" and abs(out[(0, 2)]["v1_credit"] - 0.2) < 1e-6
    assert out[(0, 1)]["evidence_genes"] == "" and np.isnan(out[(0, 1)]["v1_credit"])                   # credit read only on a vote
    # no factor mass in a bed -> not scored (the caller labels it unassessable) and outside BH (test_v1_bh_positive_mass_universe)
    m = np.ones((4, 1)); m[1, 0] = 0
    out2, _ = _v1_run(w, {0: core}, [0.8, 0.8, 0.2, 0.8], mass=m)
    assert (0, 1) not in out2 and out2[(0, 0)]["presence_v1"] == "program supported"
    p = np.array([0.001, 0.01, 0.03, 0.5, 1.0])
    assert np.allclose(hc.bh(p), [0.005, 0.025, 0.05, 0.625, 1.0])
    # a core filling its whole abundance bin has no null to draw: that pair fails the null (p nan, counted), and the run's BH
    # (every other q) is untouched -- one nan p must never turn every q nan
    full = list(range(30, 40))                                    # bin 3 of the 200-feature world, all of it
    w["comp"][0, full] = 10
    w["raw"] = w["comp"].copy()
    out3, summ3 = _v1_run(w, {0: core, 1: full}, [0.8, 0.8, 0.2, 0.8])
    assert summ3["null_undrawable"] == 2 and np.isnan(out3[(1, 0)]["v1_null_p"]) and out3[(1, 0)]["v1_vote"], summ3   # beds 0, 3
    assert out3[(1, 0)]["presence_v1"] == "genes only" and out3[(1, 0)]["v1_null_q"] == 1.0, out3[(1, 0)]
    assert out3[(0, 0)]["presence_v1"] == "program supported" and out3[(0, 0)]["v1_null_q"] < pv("v1_alpha"), out3[(0, 0)]
    try:
        hc.bh(np.array([0.001, 0.5, np.nan]))
        raise AssertionError("bh accepted a nan p")
    except AssertionError as e:
        assert "nan p" in str(e), e
    # every core gene unmeasurable -> unassessable
    w["nm"][:, core] = True
    assert _v1_run(w, {0: core}, [0.8] * 4)[0][(0, 0)]["presence_v1"] == "unassessable"


def test_v1_bh_positive_mass_universe():
    """Amendment 3: BH runs over the (core factor, bed) pairs with factor mass in the bed only. A zero-mass bed is not
    scored and must not enter the BH denominator: the q of the same p shrinks by n_pos / n_all when one bed loses its mass."""
    w = _v1_world(NB=4)
    core = [5, 25, 45, 65]
    w["comp"][0, core] = 10; w["comp"][2, core] = 10
    w["raw"] = w["comp"].copy()
    share = [0.8, 0.8, 0.2, 0.8]
    full, _ = _v1_run(w, {0: core}, share)
    m = np.ones((4, 1)); m[1, 0] = 0                              # bed 1: no factor mass (its vote fails anyway, p = 1)
    part, _ = _v1_run(w, {0: core}, share, mass=m)
    assert (0, 1) not in part
    P = lambda out, beds: np.array([out[(0, b)]["v1_null_p"] if out[(0, b)]["v1_vote"] else 1.0 for b in beds])
    assert np.allclose(P(full, [0, 2, 3]), P(part, [0, 2, 3]))   # same seed, same draws: only the universe differs
    q_all = hc.bh(P(full, range(4))); q_pos = hc.bh(P(part, [0, 2, 3]))
    assert np.allclose([full[(0, b)]["v1_null_q"] for b in range(4)], q_all)
    assert np.allclose([part[(0, b)]["v1_null_q"] for b in (0, 2, 3)], q_pos)        # 3 cells, not 4
    assert part[(0, 0)]["v1_null_q"] < full[(0, 0)]["v1_null_q"]
    assert np.isclose(part[(0, 0)]["v1_null_q"] / full[(0, 0)]["v1_null_q"], 3 / 4), (part[(0, 0)], full[(0, 0)])
    # two factors: factor 1 has mass in bed 0 only -> universe = 4 + 1 cells, never the 8 of the full grid
    m2 = np.ones((4, 2)); m2[1:, 1] = 0
    two, _ = _v1_run(w, {0: core, 1: [7, 27, 47, 67]}, share, mass=m2)
    p_all = np.r_[P(two, range(4)), [two[(1, 0)]["v1_null_p"] if two[(1, 0)]["v1_vote"] else 1.0]]
    assert np.allclose([two[(0, b)]["v1_null_q"] for b in range(4)] + [two[(1, 0)]["v1_null_q"]], hc.bh(p_all))


def test_v1_background():
    """The rare-probe background: the bed's median fold of rare probes (reference rate < 0.005 mol / hex at the pup floor), never
    below 1; folds are divided by it and re-banded at the same line. Rare probes at 8x and core genes at 10x -> 1.25x: the vote
    passes, the background check fails, nothing passes after correction -> no qualifying core evidence."""
    w = _v1_world(NB=2)
    core = [5, 25, 45, 65]
    w["comp"][:, core] = 10; w["comp"][1, -10:] = 8
    w["raw"] = w["comp"].copy()
    bfl = hc.background_floor(w["comp"], w["dens"], 0.05, profile=PROFILE)
    assert bfl[0] == 1.0 and abs(bfl[1] - 8) < 1e-12, bfl
    out, _ = _v1_run(w, {0: core}, [0.8, 0.8])
    assert out[(0, 0)]["presence_v1"] == "program supported" and out[(0, 0)]["v1_bg_pass"]
    r = out[(0, 1)]
    assert r["v1_vote"] and not r["v1_bg_pass"] and r["presence_v1"] == "no qualifying core evidence" and r["evidence_genes"] == "", r
    # the rare-probe set scales with the floor (VHD 0.022): at floor 0.5 the probes at 0.01 are rare too
    w["dens"][:, :5] = 0.01
    assert np.isnan(hc.background_floor(np.full((1, 200), np.nan), w["dens"][:1], 0.05, profile=PROFILE)[0])   # no rare probe: nan
    assert (w["dens"][0] < pv("v1_rare_rate") * 0.5 / pv("floor_mol_per_hex")).sum() == 15


def test_v1_small_core():
    """Small cores (1-2 measurable genes) skip the null: both genes must pass (one-gene pairs never qualify); the exception is kept
    only while the admitted pairs' expected chance share is <= 5 % and withdrawn for the whole run otherwise."""
    w = _v1_world(NB=2)
    two, one = [7, 27, 47], [9, 29]
    w["nm"][:, [47, 29]] = True                                   # factor 0: 2 measurable genes; factor 1: 1
    w["comp"][0, [7, 27, 9]] = 10
    w["raw"] = w["comp"].copy()
    out, summ = _v1_run(w, {0: two, 1: one}, [0.8, 0.8])
    assert out[(0, 0)]["presence_v1"] == "program supported" and out[(0, 0)]["small_core"] == 1, out[(0, 0)]
    assert out[(0, 0)]["v1_p_chance"] == 0.0 and summ["small_core_exception"] == "kept" and summ["small_core_admitted"] == 1
    assert out[(1, 0)]["v1_vote"] and out[(1, 0)]["presence_v1"] == "genes only" and out[(1, 0)]["small_core"] == 0
    # bed 1: every gene 10x but the rare probes -> random genes pass as often as the pair: chance ~1 -> withdrawn for the run
    w["comp"][1, :-10] = 10
    w["raw"] = w["comp"].copy()
    out, summ = _v1_run(w, {0: two, 1: one}, [0.8, 0.8])
    assert summ["small_core_exception"] == "withdrawn" and summ["small_core_admitted"] == 2, summ
    assert out[(0, 0)]["presence_v1"] == "genes only" and out[(0, 1)]["presence_v1"] == "genes only", (out[(0, 0)], out[(0, 1)])


V1_RECORD = {(1, "T1"): "GENUINE", (2, "T2"): "NOTPROG-BORROWED", (3, "T3"): "GENUINE", (4, "T4"): "INCONCLUSIVE",
             (1, "P0"): "MIDDLE", (1, "CF1"): "GENUINE", (2, "P1"): "NOTPROG-BORROWED", (3, "P0"): "NOTPROG-UNLOCALIZED",
             (4, "P1"): "MIDDLE"}   # the fixture's record verdicts (pre-v1 code, 2026-10-23), excluding the declared program 0


def test_v1_pipeline_and_legacy():
    """--presence-rule 3x reproduces the record verdicts on the fixture (frozen above) with no presence column and kept = GENUINE;
    v1 (the default) keeps every record code beside presence_v1, scores all pairs with factor mass, refuses a nominated-only census,
    keeps T1 (program supported), not T3 (GENUINE at 3x on its one testable gene: a one-gene core never qualifies), and the
    known-noise program 3 is no longer a calibration violation."""
    d = tempfile.mkdtemp()
    synth(d)
    pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
    pd.DataFrame(dict(factor=[3])).to_csv(f"{d}/noise.tsv", sep="\t", index=False)
    v3, h3, log3 = run_cli(d, f"{d}/v3", rule="3x")
    R = {(int(r.factor), r.bed): r.verdict for r in v3.itertuples() if r.factor != 0}
    assert R == V1_RECORD, R
    assert "presence_v1" not in v3.columns and "presence" not in h3.columns and "MISCALIBRATED" in log3
    assert {r.bed: bool(r.kept) for r in h3.itertuples()} == {"T1": True, "T2": False, "T3": False, "T4": False, "CF1": True}  # T3: known noise
    try:                                                           # v1 on the nominated-only census: refused, never half-scored
        with contextlib.redirect_stdout(io.StringIO()):
            hc.run_verdicts(f"{d}/census/census.npz", f"{d}/census/theta_mass_beds.tsv", f"{d}/model.tsv", f"{d}/vx", 18.0,
                            declared=f"{d}/declared.tsv", profile=PROFILE)
        raise AssertionError("v1 accepted a census without the attribution of every scored pair")
    except SystemExit as e:
        assert "--attribution all" in str(e) and "--presence-rule 3x" in str(e), e
    v1, h1, log1 = run_cli(d, f"{d}/v1", rule="v1")
    V = v1.set_index(["factor", "bed"])
    assert {p: V.loc[p, "verdict"] for p in V1_RECORD} == V1_RECORD, "the record code is written beside presence_v1, unchanged"
    for p in V1_RECORD:                                           # the rung-2 record (3x line) is unchanged too
        assert V.loc[p, "rung2_verdict"] == v3.set_index(["factor", "bed"]).loc[p, "rung2_verdict"], p
    assert set(v1.presence_v1) <= set(hc.PRESENCE) | {"AMBIENT-DECLARED"}
    assert (V.xs(0, level="factor").presence_v1 == "AMBIENT-DECLARED").all()
    assert len(v1) > len(v3) and (v1.nominated_by.fillna("") == "").any(), "v1 scores pairs the nomination bars would drop"
    assert V.loc[(1, "T1"), "presence_v1"] == "program supported" and V.loc[(4, "T4"), "presence_v1"] == "unassessable"
    assert V.loc[(3, "T3"), "verdict"] == "GENUINE" and V.loc[(3, "T3"), "presence_v1"] != "program supported"
    assert not V.loc[(2, "T2"), "payload"].startswith("not the program"), "v1 payloads are descriptive fail types"
    assert "borrowed carriers" in V.loc[(2, "T2"), "payload"]      # echo_view.carriers keys on it
    h = {r.bed: r for r in h1.itertuples()}
    assert h["T1"].kept and not h["T3"].kept and h["T1"].presence == "program supported" and list(h1.columns) == hc.HOME_COLS + ["presence"]
    assert "MISCALIBRATED" not in log1 and "program supported" in log1
    st = json.load(open(f"{d}/v1/STATUS.json"))
    assert st["presence_rule"] == "v1" and st["v1"]["line"] == "capped" and st["n_nominated"] == len(v3), st
    assert "presence_rule" not in json.load(open(f"{d}/v3/STATUS.json")), "the 3x replay's STATUS is the record's"


def test_figure_helpers():
    from cartoagent_lite import td_figures as F
    x = np.array([0., 18., 9., 27.]); y = np.array([0., 0., 18 * np.sqrt(3) / 2, 18 * np.sqrt(3) / 2])
    (g,), w, h = F.hex_raster(x, y, [np.array([1., 2., 3., 4.])], 18, 1.0, [])
    assert g.shape == (2, 5) and g[0, 0] == g[0, 1] == 1 and g[1, 1] == g[1, 2] == 3 and abs(h / w - np.sqrt(3)) < 1e-12
    (g2,), w2, h2 = F.hex_raster(x, y, [np.array([1., 2., 3., 4.])], 18, 1.0, ["rot90cw"])
    assert g2.shape == (5, 2) and (w2, h2) == (h, w)              # a quarter turn swaps the pixel size
    GD = np.full((60, 60), -1.); GF = np.full((60, 60), -1.)
    for k in range(6):                                            # six programs packed in one corner, one alone elsewhere
        GF[2 + 3 * k:5 + 3 * k, 2:12] = k
    GD[45:55, 45:55] = 9
    z = F.pick_zooms(GD, GF, (20, 20), 4, 5, min_px=4)
    assert len(z) == 1 and z[0][2] == 6 and z[0][0] <= 2 and z[0][1] <= 2, z   # the busy corner only; the lone domain is under 5


def test_large_domains():
    xy = np.array([[0., 0.], [18., 0.], [36., 0.], [54., 0.], [72., 0.], [90., 0.]])
    dom = np.array([0, 0, 1, 1, 2, -1]); lab = np.array([1, -1, -1])          # domain 0 labelled column 1; 1 and 2 unlabelled
    fids = np.array([10, 20])
    fam = pd.DataFrame(dict(x=[36.001, 54.0], y=[0., 0.], program=[30, 30]))   # domain 1 rescued as program 30
    t = hc.large_domains(xy, dom, lab, fids, fam, 18)
    g = t.groupby("domain").agg(program=("program", "first"), rescued=("rescued", "first"), n=("x", "size"))
    assert g.to_dict("index") == {0: {"program": 20, "rescued": 0, "n": 2}, 1: {"program": 30, "rescued": 1, "n": 2}}, g
    v = pd.DataFrame(dict(factor=[20, 30], bed=["L20", "L30"], mass=[1., 1.], enrichment=[5., 3.], verdict=["GENUINE", "ECHO-1"]))
    units = pd.DataFrame(columns=["unit", "program", "size", "kind"])
    h = hc.home_table(v, units, large=t)
    assert list(h.tier) == ["large", "large"] and list(h.kept) == [True, False] and list(h.hex) == [2, 2], h


def test_region_colours_and_outline():
    from cartoagent_lite import td_figures as F
    GR = np.array([[0, 0, 1, 1], [0, 0, 1, 1], [2, 2, 3, 3], [2, 2, 3, 3]], float)
    col = F.region_colours(GR)
    for a, b in ((0, 1), (0, 2), (1, 3), (2, 3)):                              # the pairs that share a side
        assert col[a] != col[b], (a, b, col)
    m = np.zeros((4, 4), bool); m[:, :2] = True                                # a block cut by the raster edge on three sides
    o = F.outline(m)
    assert o[:, 1].all() and not o[:, 0].any(), o                              # outlined only where it meets non-mask pixels
    assert F.ids_by_area(np.array([5, 5, 5, 7, -1, 7, 7, 7]), "R") == {7: "R1", 5: "R2"}


def test_profile_required():
    """Generalizable-gates sweep (2026-10-27): with no profile every step refuses before any work, naming the missing
    home_check key (no pup default); --units-per-um wins over the profile; the MOSTA profile declares its own coordinate units
    and the pup's thresholds as inherited; the verdict step writes gates_used.json (values, provenance class, removals) beside an
    unchanged STATUS.json."""
    d = tempfile.mkdtemp()
    synth(d)
    pd.DataFrame(dict(factor=[0], reason=["stage0"])).to_csv(f"{d}/declared.tsv", sep="\t", index=False)
    pd.DataFrame(dict(factor=[3])).to_csv(f"{d}/noise.tsv", sep="\t", index=False)
    beds = ["beds", "--units", f"{d}/thin_units.tsv", "--assignments", f"{d}/thin_assignments.tsv", "--rows",
            f"{d}/peel_rows.npz", "--pitch-um", "18", "--out", f"{d}/thin_beds.npz"]
    _raises(profiles.ProfileRequired, hc.main, beds, match="home_check.units_per_um")      # no flag, no profile
    with contextlib.redirect_stdout(io.StringIO()):
        hc.main(beds + ["--units-per-um", "1"])                                            # the flag needs no profile
    census = ["census", "--hex", f"{d}/hex.txt", "--theta", f"{d}/theta.tsv", "--beta", f"{d}/model.tsv", "--features",
              f"{d}/features.tsv", "--thin-beds", f"{d}/thin_beds.npz", "--pitch-um", "18", "--units-per-um", "1",
              "--sections", "none", "--out", f"{d}/census"]
    _raises(profiles.ProfileRequired, hc.main, census, match="home_check.res_bar")
    assert not os.path.exists(f"{d}/census"), "a refused census must write nothing"
    vd, _, _ = run_cli(d, f"{d}/v")                                                         # under the pup profile
    verd = ["verdicts", "--npz", f"{d}/census/census.npz", "--theta-mass", f"{d}/census/theta_mass_beds.tsv", "--beta",
            f"{d}/model.tsv", "--pitch-um", "18", "--presence-rule", "3x", "--out", f"{d}/vnone"]
    _raises(profiles.ProfileRequired, hc.main, verd, match="'none'")
    assert not os.path.exists(f"{d}/vnone"), "a refused verdict step must write nothing"
    for fn, a in ((hc.nominate, (pd.DataFrame(columns=["factor", "bed", "residency", "enrichment"]), [])),
                  (hc.artifact_a, (np.ones((3, 2)), ["a", "b", "c"])), (hc.specificity, (np.ones((3, 2)),)),
                  (hc.background_flags, (np.ones((3, 2)), [0, 1])), (hc.exact_rare, (None,)),
                  (hc.region_composition, (pd.DataFrame(columns=["factor", "bed", "mass", "enrichment"]),))):
        _raises(profiles.ProfileRequired, fn, *a, match="home_check.")
    _raises(ValueError, functools_partial(hc.verdicts, rho_min=0.9), None, None, None, 18.0, match="rho_min")
    # the scripts: accept_presence_v1 needs --profile (argparse) and refuses the empty profile before reading any input;
    # equiv_home_check's coordinate units come from the profile unless --units-per-um is given
    import importlib.util
    import argparse as _ap
    spec = importlib.util.spec_from_file_location("accept_presence_v1_t", os.path.join(REPO_ROOT, "scripts", "accept_presence_v1.py"))
    acc = importlib.util.module_from_spec(spec); spec.loader.exec_module(acc)
    base = ["--npz", f"{d}/absent.npz", "--theta-mass", f"{d}/absent.tsv", "--beta", f"{d}/model.tsv", "--reference", f"{d}/absent.tsv"]
    with contextlib.redirect_stderr(io.StringIO()):
        _raises(SystemExit, acc.main, base)
    _raises(profiles.ProfileRequired, acc.main, base + ["--profile", "none"], match="home_check.")
    spec = importlib.util.spec_from_file_location("equiv_home_check_p", os.path.join(REPO_ROOT, "scripts", "equiv_home_check.py"))
    eq = importlib.util.module_from_spec(spec); spec.loader.exec_module(eq)
    _raises(profiles.ProfileRequired, eq.units_per_um, _ap.Namespace(units_per_um=None, profile=None), match="units_per_um")
    with contextlib.redirect_stderr(io.StringIO()):
        assert eq.units_per_um(_ap.Namespace(units_per_um=None, profile="mosta_stereoseq")) == 2.0
    assert eq.units_per_um(_ap.Namespace(units_per_um=1.0, profile=None)) == 1.0
    _raises(SystemExit, eq.cmd_home, _ap.Namespace(known_noise=f"{d}/noise.tsv", noise_ds=None, ref=None, ds=[]), match="--noise-ds")
    # gates_used.json: every value with its provenance class; STATUS.json keeps its pre-sweep keys only
    gu = json.load(open(f"{d}/v/gates_used.json"))
    assert gu["profile"] == PROFILE and gu["values"]["res_bar"] == dict(value=0.01, provenance="INHERITED",
                                                                       source=PUP.source("home_check", "res_bar")), gu["values"]["res_bar"]
    assert set(gu["values"]) == set(hc.GATES_VERDICTS) and "res_bar+enr_bar" in gu["removed"], sorted(gu["removed"])
    assert "_gates" not in json.load(open(f"{d}/v/STATUS.json"))
    # MOSTA: its own coordinate units, every threshold the pup's value, declared as inherited and not validated
    mo = profiles.load("mosta_stereoseq")
    assert mo.get("home_check", "units_per_um") == 2.0 and profiles.provenance_class(mo.provenance("home_check", "units_per_um")) == "DECLARED"
    for k in hc.GATES_ALL:
        if k != "units_per_um":
            assert mo.get("home_check", k) == pv(k), k
            assert "not validated on MOSTA" in mo.provenance("home_check", k), k
    assert len(vd) > 0


def functools_partial(fn, **kw):
    import functools
    return functools.partial(fn, **kw)


def test_verdicts_gate_current_spelling():
    """2026-10-28: the pup verdicts identity gate FAILed on the 10-22 code rename alone (stored 10-04 original ECHO-1, port
    NOTPROG-BORROWED); mapped, 0 of 4,619 rows differ. Both sides now pass through current_spelling: a renamed twin compares
    equal, and a real difference still shows."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("equiv_home_check_s", os.path.join(REPO_ROOT, "scripts", "equiv_home_check.py"))
    eq = importlib.util.module_from_spec(spec); spec.loader.exec_module(eq)
    d = tempfile.mkdtemp()
    old = pd.DataFrame({"factor": [97, 5, 8], "bed": ["P1", "P2", "P9"], "verdict": ["ECHO-1", "ECHO-3", "GENUINE"],
                        "mechanical_verdict": ["ECHO-1", "ECHO-3", "GENUINE"],
                        "payload": ["echo-of: borrowed carriers Col1a1(owner F3 0.81)", "", "core 4/5"]})
    new = old.replace({"ECHO-1": "NOTPROG-BORROWED", "ECHO-3": "NOTPROG-UNLOCALIZED"})
    new["payload"] = new.payload.str.replace("echo-of: ", "not the program: ")
    moved = new.copy(); moved.loc[2, "verdict"] = "MIDDLE"
    for name, t in (("old", old), ("new", new), ("moved", moved)):
        t.to_csv(f"{d}/{name}.tsv", sep="\t", index=False)
    text = lambda n: open(eq.current_spelling(f"{d}/{n}.tsv")).read()
    assert text("old") == text("new")
    assert text("old") != text("moved")
    assert "ECHO" not in text("old") and "echo-of" not in text("old")


if __name__ == "__main__":                       # moved to the end (2026-10-23) so script mode runs every test, as pytest does
    for _name, _fn in list(globals().items()):
        if _name.startswith("test_") and callable(_fn):
            _fn()
    print("PASS test_home_check")
