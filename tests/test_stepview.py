#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-16 with cartoagent_lite/stepview.py (tree-regions port plan, owner D). OFFLINE: fake run
#   directories written in code (STAGE.json markers, kit report, two peel draws, a tree directory, home verdicts, STATUS.json),
#   a synthetic two-section hex lattice, fixed seeds. SKIPS (exit 0) when numpy/scipy/pandas are absent.
"""cartoagent_lite.stepview on fake runs of two datasets, synA (both arms finished, fine-model seeds) and synB (the pr36 arm stopped at
a kit without a cut, its peel unfinished, its home step held elsewhere; no tree arm):

  - step matrix: all five statuses where the fixture puts them, each present step with its number, unit and source file
  - arm vs arm: identical partitions (ids permuted) -> ARI 1, sym match 1, coverage 1; noise floors from draw1 vs draw2 and
    from the finer lambda; the contingency sums to the hexagons both arms assign; kept programs compared by factor id; the
    UNDERPOWERED flag from one arm's STATUS.json; class popups with the class's marker genes
  - cross-dataset: permuted programs on shared genes -> every program matched; the seed-stable filter drops the programs not
    kept in >= 2 seeds; disjoint genes or another species -> "not comparable"
  - build: one data/<id>.js per dataset plus data/cross.js; index.html holds no dataset value, no network address and no
    fetch; the slider starts at 0.8; manifest errors are listed together

Run: python3 tests/test_stepview.py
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
    print("SKIP test_stepview: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

N_SIDE, PITCH, G, K = 16, 18.0, 20, 6
OFF = N_SIDE * PITCH + 600.0                     # second section's x offset (raw units = um)


from cartoagent_lite import stepview as SV  # noqa: E402
from cartoagent_lite import qc_checks, tree_regions  # noqa: E402,F401  (stepview imports them lazily: fail here, not mid-test)
from cartoagent_lite.home_check import HOME_COLS  # noqa: E402


# ---------------------------------------------------------------------------------------------------- fixture -----------
def lattice():
    """Two sections of N_SIDE x N_SIDE hexagons; tissue = quadrant (0..3), the same four tissues in both sections."""
    ii, jj = (a.ravel() for a in np.meshgrid(np.arange(N_SIDE), np.arange(N_SIDE)))
    x0, y0 = (ii + 0.5 * (jj % 2)) * PITCH, jj * 15.588
    q0 = (ii >= N_SIDE // 2).astype(int) + 2 * (jj >= N_SIDE // 2)
    half0 = (ii % (N_SIDE // 2) >= N_SIDE // 4).astype(int)
    return (np.r_[x0, x0 + OFF], np.r_[y0, y0], np.r_[q0, q0], np.r_[half0, half0], np.repeat([0, 1], len(x0)))


def marker(q):
    return [f"g{5 * q + j}" for j in range(5)]


def write_hex(d, q, rng):
    x, y = LAT[0], LAT[1]
    lam = np.full((len(x), G), 0.3)
    for t in range(4):
        lam[q == t, 5 * t:5 * t + 5] = 6.0
    cnt = rng.poisson(lam)
    with open(f"{d}/hex.txt", "w") as fh:
        for i in range(len(x)):
            nz = np.flatnonzero(cnt[i])
            fh.write(f"{i:08x}\t{x[i]:.4f}\t{y[i]:.4f}\t{len(nz)}\t{cnt[i].sum()}\t" + "\t".join(f"{g} {cnt[i, g]}" for g in nz) + "\n")
    with open(f"{d}/features.tsv", "w") as fh:
        fh.write("#feature\tcount\n" + "".join(f"g{g}\t{cnt[:, g].sum()}\n" for g in range(G)))


def write_model(path, B, genes):
    with open(path, "w") as fh:
        fh.write("Feature\t" + "\t".join(map(str, range(B.shape[1]))) + "\n")
        for g, row in zip(genes, B):
            fh.write(g + "\t" + "\t".join(f"{v:.6f}" for v in row) + "\n")


def marker_json(d, info, stage):
    os.makedirs(d, exist_ok=True)
    json.dump(dict(stage=stage, key="k", finished="2026-01-01 00:00:00", info=info, build="b", manifest={}),
              open(f"{d}/STAGE.json", "w"))


def write_rows(path, lab, intissue=None):
    x, y = LAT[0], LAT[1]
    it = np.ones(len(x), bool) if intissue is None else intissue
    np.savez_compressed(path, x=x.astype(np.float32), y=y.astype(np.float32), bed=lab.astype(np.int32), intissue=it,
                        round=np.zeros(len(x), np.int8))


def write_beds(path, ids, lab, residue=None):
    with open(path, "w") as fh:
        fh.write("bed\tstable\tn_hex\tn_rows\tn_sections\ttop_factors\ttop_genes\n")
        for b in ids:
            fh.write(f"{b}\t1\t{int((lab == b).sum())}\t{int((lab == b).sum())}\t2\t-\t-\n")
        if residue is not None:
            fh.write(f"{residue}\t0\t0\t0\t0\t-\tRESIDUE\n")


def write_home(d, kept, calibration):
    marker_json(d, dict(home_kept=len(kept)), "home")
    rows = [dict(ds="syn", factor=f, bed=f"T{f}", mass=1.0, enrichment=3.0, verdict="GENUINE" if k else "INCONCLUSIVE", tier=t,
                 kept=k, hex=10) for f, t, k in kept]
    pd.DataFrame(rows, columns=HOME_COLS).to_csv(f"{d}/home_verdicts.tsv", sep="\t", index=False)
    json.dump(dict(calibration=calibration), open(f"{d}/STATUS.json", "w"))
    pd.DataFrame([dict(region=f"P{b}", suggested=f"{b}:0.50 {b + 1}:0.20", top_share=0.7) for b in range(4)]).to_csv(
        f"{d}/region_composition.tsv", sep="\t", index=False)


def write_sections(out):
    marker_json(f"{out}/sections", dict(n_sections=2, n_hex=len(LAT[0]), source="auto"), "sections")
    np.savez_compressed(f"{out}/sections/sections.npz", x=LAT[0], y=LAT[1], section=LAT[4])


def fixture(root):
    """Write both datasets and their manifest; return (manifest path, facts)."""
    rng = np.random.default_rng(0)
    x, y, q, half, sec = LAT
    n = len(x)
    genes = [f"g{g}" for g in range(G)]
    # ---- synA: pr36 arm
    a = f"{root}/synA"
    os.makedirs(a)
    write_hex(a, q, rng)
    B = rng.gamma(0.5, 1.0, (G, K)) + 1e-3
    write_model(f"{a}/fine.model.tsv", B, genes)
    open(f"{a}/fine.results.tsv", "w").write("#random_key\tx\ty\t0\n")
    cfg = dict(name="syn", out="runA", hex="hex.txt", meta="hex.json", features="features.tsv", seeds=["s1", "s2", "s3"],
               fine={"results": "fine.results.tsv", "model": "fine.model.tsv"}, lattice_um=PITCH)
    json.dump(cfg, open(f"{a}/armA.json", "w"))
    json.dump(dict(cfg, out="runA_tree"), open(f"{a}/armA_tree.json", "w"))
    o = f"{a}/runA"
    write_sections(o)
    marker_json(f"{o}/kit", dict(cut=0.95, floor=20, n_domains=8, n_hex=n), "kit")
    pd.DataFrame(dict(**{"class": [1, 2, 3, 4]}, n_domains=2, n_hex=n // 4, top_genes="-")).to_csv(f"{o}/kit/classes.tsv",
                                                                                                   sep="\t", index=False)
    marker_json(f"{o}/peel", dict(record_draw="draw1", stable_share=[0.9, 0.85], draw_dependent_share=0.0, beds_of_record=4), "peel")
    for dn, lab in ((1, q), (2, np.where(rng.random(n) < 0.05, (q + 1) % 4, q))):
        dd = f"{o}/peel/draw{dn}"
        marker_json(dd, dict(rounds=1), f"peel draw{dn}")
        write_rows(f"{dd}/peel_syn_rows.npz", lab)
        write_beds(f"{dd}/peel_syn_beds.tsv", range(4), lab, residue=4)
    marker_json(f"{o}/coarse", dict(coarse_domains=8), "coarse")
    marker_json(f"{o}/thin", dict(admitted=5), "thin")
    write_home(f"{o}/home", [(0, "fine", True), (1, "fine", True), (2, "fine", True), (3, "fine", False), (1, "coarse", True)],
               "UNDERPOWERED (0 positive controls GENUINE, 3 needed) -> DESCRIPTIVE")
    # ---- synA: tree arm (classes = the same quadrants, ids permuted)
    t = f"{a}/runA_tree"
    write_sections(t)
    td = f"{t}/tree"
    marker_json(td, dict(chosen_lam=10 ** (10 / 3)), "tree")
    lams = {10 ** (2 + 2 / 3): q * 2 + half, 10 ** 3.0 * 10 ** (1 / 3): (q + 1) % 4, 10 ** (3 + 2 / 3): (q // 2)}   # grid lambdas (the chosen one round-trips
    # through lambda_path.tsv's 6 significant digits with a relative error > 1e-6); file names carry lam_tag
    rows = []
    for lam, lab in lams.items():
        tag = f"{lam:.0f}"
        write_rows(f"{td}/tree_{tag}_rows.npz", lab)
        ids = sorted(set(lab.tolist()))
        write_beds(f"{td}/tree_{tag}_beds.tsv", ids, lab)
        pd.DataFrame({"class": ids, "n_hex": [int((lab == c).sum()) for c in ids], "n_regions": 2, "n_sections": 2,
                      "sections": "0,1", "top_factors": [f"F{c} 60%" for c in ids], "top_genes": "-"}).to_csv(
            f"{td}/classes_{tag}.tsv", sep="\t", index=False)
        rows.append(dict(lam=float(f"{lam:.6g}"), regions=2 * len(ids), kept_regions=2 * len(ids), cut=0.9, classes=len(ids),
                         status=f"cut 0.900, {len(ids)} classes"))
    pd.DataFrame(rows).to_csv(f"{td}/lambda_path.tsv", sep="\t", index=False)
    json.dump(dict(chosen_lam=10 ** 3.0 * 10 ** (1 / 3), neighbour_lams=[10 ** (2 + 2 / 3), 10 ** (3 + 2 / 3)], excluded_factors=[]), open(f"{td}/tree_report.json", "w"))
    marker_json(f"{t}/coarse", dict(coarse_domains=8), "coarse")
    marker_json(f"{t}/thin", dict(admitted=6), "thin")
    write_home(f"{t}/home", [(0, "fine", True), (1, "fine", True), (4, "fine", True)], "controls behave (3/3 positive GENUINE)")
    # ---- synA: fine-model seeds (seed 2, 3 = permuted noisy copies; program 5 unkept in seed 2 and replaced in seed 3)
    p2, p3 = rng.permutation(K), rng.permutation(K)
    B2 = B[:, p2] * np.exp(rng.normal(0, 0.05, B.shape))
    B3 = B[:, p3] * np.exp(rng.normal(0, 0.05, B.shape))
    B3[:, int(np.flatnonzero(p3 == 5)[0])] = rng.gamma(0.5, 1.0, G) + 1e-3
    inv2 = {int(old): j for j, old in enumerate(p2)}
    inv3 = {int(old): j for j, old in enumerate(p3)}
    seeds = [dict(model="fine.model.tsv", home="runA/home")]
    kept1 = [0, 1, 2, 5]
    write_home(f"{a}/seed1_home", [(f, "fine", True) for f in kept1], "x")
    seeds[0]["home"] = "seed1_home"
    for s, (Bs, inv, keep) in enumerate(((B2, inv2, [0, 1, 2]), (B3, inv3, [0, 1, 2, 5])), start=2):
        write_model(f"{a}/fine_s{s}.model.tsv", Bs, genes)
        write_home(f"{a}/seed{s}_home", [(inv[f], "fine", True) for f in keep], "x")
        seeds.append(dict(model=f"fine_s{s}.model.tsv", home=f"seed{s}_home"))
    # ---- synB: pr36 arm only, stopped at the kit
    b = f"{root}/synB"
    os.makedirs(b)
    pb = rng.permutation(K)
    write_model(f"{b}/fine.model.tsv", B[:, pb] * np.exp(rng.normal(0, 0.05, B.shape)), genes)
    write_model(f"{b}/other.model.tsv", B, [f"h{g}" for g in range(G)])
    open(f"{b}/fine.results.tsv", "w").write("#random_key\tx\ty\t0\n")
    json.dump(dict(cfg, out="runB"), open(f"{b}/armB.json", "w"))
    write_sections(f"{b}/runB")
    marker_json(f"{b}/runB/kit", dict(cut=None, floor=20, n_domains=3, n_hex=n), "kit")
    os.makedirs(f"{b}/runB/peel/draw1")
    json.dump(dict(key="k"), open(f"{b}/runB/peel/draw1/.BUILDING.json", "w"))
    fm = dict(results="fine.results.tsv", model="fine.model.tsv", label="fine K=6 test model")
    man = dict(title="Synthetic step view", profile="pup_xenium5k", options=dict(cos_min=0.8, max_points=200000), datasets=[
        dict(id="synA", label="Synthetic A", species="testus", platform="lattice", lattice_um=PITCH, units_per_um=1.0,
             fine_model={k: f"synA/{v}" if k != "label" else v for k, v in fm.items()},
             fine_seeds=[{k: f"synA/{v}" for k, v in s.items()} for s in seeds],
             arms={"pr36": {"config": "synA/armA.json"}, "tree": {"config": "synA/armA_tree.json"}}),
        dict(id="synB", label="Synthetic B", species="testus", platform="lattice", lattice_um=PITCH,
             fine_model={k: f"synB/{v}" if k != "label" else v for k, v in fm.items()},
             arms={"pr36": {"config": "synB/armB.json"}}, external={"pr36.home": "held in an archive copy"})])
    mp = f"{root}/stepview.json"
    json.dump(man, open(mp, "w"), indent=1)
    return mp, dict(n=n, stable_seed1={0, 1, 2})


# ---------------------------------------------------------------------------------------------------- tests -------------
def test_step_matrix_statuses(man):
    rows = SV.step_matrix(man)
    cell = {(r["arm"], r["step"]): r["cells"] for r in rows}
    seen = {c["status"] for r in rows for c in r["cells"].values()}
    assert seen == set(SV.STATUSES), seen
    assert len(rows) == len(SV.STEPS["pr36"]) + len(SV.STEPS["tree"])
    assert [r["step"] for r in rows if r["meet"]] == ["region map", "region map"]
    A = {k: v["synA"] for k, v in cell.items()}
    for k, c in A.items():
        assert c["status"] == "present" and c["value"] is not None and c["unit"] and os.path.exists(c["source"]), (k, c)
    assert A[("pr36", "sections")]["value"] == 2
    assert A[("pr36", "kit")]["value"] == 0.95 and "4 classes" in A[("pr36", "kit")]["unit"]
    assert A[("pr36", "peel")]["value"] == 90.0 and "%" in A[("pr36", "peel")]["unit"]
    assert A[("pr36", "region map")]["value"] == 4 and A[("pr36", "region map")]["source"].endswith("draw1/peel_syn_beds.tsv")
    assert abs(A[("tree", "tree lambda")]["value"] - 10 ** (10 / 3)) < 1e-6 and "regions" in A[("tree", "tree lambda")]["unit"]
    assert A[("tree", "harmonize")]["value"] == 4 and "cut 0.900" in A[("tree", "harmonize")]["unit"]
    assert A[("tree", "region map")]["value"] == 4
    assert A[("pr36", "coarse")]["value"] == 8 and A[("tree", "thin")]["value"] == 6
    assert A[("pr36", "home")]["value"] == 3 and A[("tree", "home")]["value"] == 3, (A[("pr36", "home")], A[("tree", "home")])
    Bc = {k: v["synB"] for k, v in cell.items()}
    assert Bc[("pr36", "sections")]["status"] == "present"
    assert Bc[("pr36", "kit")]["status"] == "failed" and Bc[("pr36", "kit")]["unit"] == "NO-CLEAN-CUT"
    assert Bc[("pr36", "peel")]["status"] == "failed" and Bc[("pr36", "peel")]["source"].endswith(".BUILDING.json")
    assert Bc[("pr36", "coarse")]["status"] == "not run"
    assert Bc[("pr36", "home")]["status"] == "external-only" and Bc[("pr36", "home")]["source"] == "held in an archive copy"
    assert all(Bc[("tree", s)]["status"] == "not applicable" for s in SV.STEPS["tree"])
    st = SV.step_status(f"{man['base']}/synA/runA", "harmonize", "pr36")
    assert st[0] == "not applicable", st                       # a step not in that arm
    # a harmonize status other than "cut ..." fails the step
    t = f"{man['base']}/synA/runA_tree/tree/lambda_path.tsv"
    keep = open(t).read()
    lp = pd.read_csv(t, sep="\t"); lp["status"] = "no clean cut"; lp.to_csv(t, sep="\t", index=False)
    try:
        st = SV.step_status(f"{man['base']}/synA/runA_tree", "harmonize", "tree")
        assert st[0] == "failed" and st[2] == "no clean cut", st
    finally:
        open(t, "w").write(keep)


def test_arm_compare(man, facts):
    A = man["datasets"][0]
    c = SV.arm_compare(A)
    assert c["arms"] == ["pr36", "tree"] and c["reason"] is None
    N = c["numbers"]
    assert abs(N["ari"] - 1) < 1e-12 and abs(N["rand"] - 1) < 1e-12, N
    assert abs(N["sym_match"] - 1) < 1e-12 and abs(N["coverage"] - 1) < 1e-12 and N["n_both"] == facts["n"], N
    fp, ft = c["floors"]["pr36"], c["floors"]["tree"]
    assert "draw1 vs draw2" in fp["what"] and 0 < fp["ari"] < 1, fp
    assert "finer neighbour 464" in ft["what"] and ft["ari"] < 1 and ft["n_both"] == facts["n"], ft
    T = c["contingency"]
    assert sum(map(sum, T["counts"])) == N["n_both"] and len(T["rows"]) == 4 and len(T["cols"]) == 4
    assert c["kept"]["by"].startswith("factor id"), c["kept"]
    kt = {r["tier"]: r for r in c["kept"]["table"]}
    assert (kt["fine"]["both"], kt["fine"]["a_only"], kt["fine"]["b_only"]) == (2, 1, 1), kt
    assert c["underpowered"] and c["calibration"]["pr36"].startswith("UNDERPOWERED") and not c["calibration"]["tree"].startswith("UNDER")
    for a in ("pr36", "tree"):
        m = c["maps"][a]
        assert m["n"] == m["shown"] == facts["n"] and not m["subsampled"]
        lab = np.frombuffer(__import__("base64").b64decode(m["lab"]), "<i4")
        assert len(lab) == facts["n"] and lab.min() >= 0
    small = SV.arm_compare(A, max_points=100)
    assert small["maps"]["pr36"]["shown"] == 100 and small["maps"]["pr36"]["subsampled"] and small["maps"]["pr36"]["seed"] == 0
    Bc = SV.arm_compare(man["datasets"][1])
    assert Bc["numbers"] is None and Bc["arms"] == [] and Bc["reason"] and not Bc["underpowered"]
    # agreement: unassigned (-1) rows are masked; one class on a side, or < 2 shared rows, gives no ARI / Rand (not 1.0)
    a = np.array([0, 0, 1, 1, -1, 2, 2, -1])
    b = np.array([5, 5, 6, 6, 7, -1, -1, 7])
    g = SV.agreement(a, b)
    assert g["n_both"] == 4 and abs(g["ari"] - 1) < 1e-12 and g["reason"] is None and 0 < g["coverage"] < 1, g
    g = SV.agreement(a, np.where(a >= 0, 3, -1))                     # the rows both assign hold one class on the b side
    assert g["ari"] is None and g["rand"] is None and "one class" in g["reason"], g
    g = SV.agreement(np.array([0, -1, 1]), np.array([4, 5, -1]))
    assert g["n_both"] == 1 and g["ari"] is None and "1 hexagon" in g["reason"], g
    g = SV.agreement(np.full(4, -1), np.zeros(4, int))
    assert g["sym_match"] is None and g["ari"] is None and "assigns no hexagon" in g["reason"], g
    # a finer neighbour without a clean cut is no noise floor, and the floor says why
    t = f"{man['base']}/synA/runA_tree/tree/lambda_path.tsv"
    keep = open(t).read()
    lp = pd.read_csv(t, sep="\t")
    lp.loc[lp.lam.astype(float) < 500, "status"] = "no clean cut"
    lp.to_csv(t, sep="\t", index=False)
    try:
        ft2 = SV.arm_compare(A)["floors"]["tree"]
        assert "has no classes (no clean cut)" in ft2["what"] and ft2.get("ari") is None, ft2
    finally:
        open(t, "w").write(keep)
    pops = SV.class_popups(A)
    q0 = pops["pr36"]["0"]                       # pr36 bed 0 = quadrant 0: its marker genes g0..g4
    assert q0["n_hex"] == facts["n"] // 4 and set(q0["top_genes"][:5]) == {f"g{j}" for j in range(5)}, q0
    assert q0["fine_factors"] == [[0, 0.5], [1, 0.2]] and q0["fine_model"] == "fine K=6 test model"
    t1 = pops["tree"]["1"]                       # tree class 1 = quadrant 0
    assert t1["consensus_factors"] == "F1 60%" and set(t1["top_genes"][:5]) == {f"g{j}" for j in range(5)}, t1
    assert SV.class_popups(man["datasets"][1]) == {}


def test_cross_dataset(man, facts):
    cr = SV.cross_dataset(man)
    (p,) = cr["pairs"]
    assert p["status"] == "match" and p["n_shared"] == G, p
    assert p["stable_filter"] == {"synA": True, "synB": False}
    assert {q[0] for q in p["pairs"]} == facts["stable_seed1"] and p["matched"] == len(facts["stable_seed1"]), p["pairs"]
    assert p["regions"] == {"reason": "a dataset has no region map"}
    m2 = json.loads(json.dumps(man))
    m2["datasets"][0]["fine_seeds"] = None
    p2 = SV.cross_dataset(m2)["pairs"][0]
    assert len(p2["pairs"]) == K and p2["matched"] == K, p2          # no seeds: every program, all matched
    m2["options"]["cos_min"] = 1.0
    assert SV.cross_dataset(m2)["pairs"][0]["status"] == "no match"
    m3 = json.loads(json.dumps(man))
    m3["datasets"][1]["fine_model"]["model"] = m3["datasets"][1]["fine_model"]["model"].replace("fine.model", "other.model")
    p3 = SV.cross_dataset(m3)["pairs"][0]
    assert p3["status"] == "not comparable" and p3["reason"] == "no shared gene" and p3["n_shared"] == 0, p3
    assert p3["matched"] is None, p3                                 # not compared: no count, not 0
    m4 = json.loads(json.dumps(man))
    m4["datasets"][1]["species"] = "otherus"
    p4 = SV.cross_dataset(m4)["pairs"][0]
    assert p4["status"] == "not comparable" and "species" in p4["reason"], p4
    m5 = json.loads(json.dumps(man))                 # two datasets with region maps: the class alignment table
    m5["datasets"][1] = dict(m5["datasets"][0], id="synA2", fine_seeds=None)
    r = SV.cross_dataset(m5)["pairs"][0]["regions"]
    assert r["n_shared"] == G and len(r["partners"]) == 4 and all(abs(c - 1) < 1e-9 for _, _, c in r["partners"]), r
    assert sorted((a, b) for a, b, _ in r["partners"]) == [(0, 0), (1, 1), (2, 2), (3, 3)], r


def test_build_files(mp, root):
    out = f"{root}/page"
    paths = SV.build(mp, out, log=lambda m: None)
    assert sorted(os.listdir(f"{out}/data")) == ["cross.js", "synA.js", "synB.js"], os.listdir(f"{out}/data")
    assert paths[0] == f"{out}/index.html"
    html = open(f"{out}/index.html").read()
    for bad in ("synA", "synB", "Synthetic", "testus", "http", "fetch(", "g0", "UNDERPOWERED ("):
        assert bad not in html, bad
    assert 'id="cos" min="0" max="1" step="0.01" value="0.8"' in html
    assert '<script src="data/cross.js"></script>' in html and 's.src="data/"' in html
    cj = open(f"{out}/data/cross.js").read()
    assert cj.startswith("window.STEPVIEW_INDEX=") and '"cos_min":0.8' in cj
    idx = json.loads(cj[len("window.STEPVIEW_INDEX="):].rstrip().rstrip(";"))
    assert [d["id"] for d in idx["datasets"]] == ["synA", "synB"] and len(idx["matrix"]) == 14
    aj = open(f"{out}/data/synA.js").read()
    assert aj.startswith('window.STEPVIEW=window.STEPVIEW||{};window.STEPVIEW["synA"]=')
    doc = json.loads(aj.split("=", 2)[2].rstrip().rstrip(";"))
    assert doc["compare"]["numbers"]["ari"] == 1.0 and doc["popups"]["tree"]["1"]["consensus_factors"] == "F1 60%"
    old = SV.MAX_JS_BYTES
    SV.MAX_JS_BYTES = 1000
    try:
        SV.build(mp, f"{root}/page_small", log=lambda m: None)
        raise RuntimeError("a data file over the size limit must refuse")
    except ValueError as e:
        assert "synA.js" in str(e), e
    finally:
        SV.MAX_JS_BYTES = old
    bad = json.load(open(mp))
    bad["colour"] = "x"
    bad["options"]["cos_min"] = 2
    del bad["datasets"][1]["label"]
    bad["datasets"][1]["external"] = {"pr36.tree lambda": "x"}
    bad["datasets"][0]["arms"]["pr36"]["config"] = "synA/nope.json"
    json.dump(bad, open(f"{root}/bad.json", "w"))
    try:
        SV.load_manifest(f"{root}/bad.json")
        raise RuntimeError("a bad manifest must refuse")
    except ValueError as e:
        msg = str(e)
        for part in ("unknown keys ['colour']", "options.cos_min", "missing required key 'label'", "pr36.tree lambda", "nope.json"):
            assert part in msg, (part, msg)


def test_no_profile(mp, root):
    """Generalizable-gates sweep (2026-10-27): a manifest with no profile refuses a value it does not state (synB has no
    units_per_um, no options.cos_min), naming the missing key; --profile supplies it; a dataset with no profile cannot
    compute seed stability (qc_checks.seeds_min); the MOSTA profile declares its own coordinate units."""
    from cartoagent_lite import profiles
    raw = json.load(open(mp))
    del raw["profile"]
    p = f"{root}/noprofile.json"
    json.dump(raw, open(p, "w"))
    for want, edit in (("stepview.units_per_um", lambda r: r), ("qc_checks.program_cos_min", lambda r: r["options"].pop("cos_min"))):
        r = json.loads(json.dumps(raw))
        edit(r)
        json.dump(r, open(p, "w"))
        try:
            SV.load_manifest(p)
            raise AssertionError(f"a manifest without a profile ran without {want}")
        except profiles.ProfileRequired as e:
            assert want in str(e) and "--profile" in str(e), e
    m = SV.load_manifest(p, "pup_xenium5k")                           # the CLI's --profile replaces the manifest's
    assert m["options"]["cos_min"] == 0.8 and m["datasets"][1]["units_per_um"] == 1.0, m["options"]
    A = dict(m["datasets"][0], profile=None)
    try:
        SV.stable_programs(A, 0.8)
        raise AssertionError("seed stability ran with no seeds_min")
    except profiles.ProfileRequired as e:
        assert "qc_checks.seeds_min" in str(e), e
    raw["profile"] = "mosta_stereoseq"
    json.dump(raw, open(p, "w"))
    assert SV.load_manifest(p)["datasets"][1]["units_per_um"] == 2.0
    # fix round 1 item 3: an arm config's own "profile" is read before the dataset profile passed in
    cfg = f"{root}/arm_own_profile.json"
    json.dump(dict(name="arm", out="arm_out", profile="mosta_stereoseq"), open(cfg, "w"))
    assert SV.arm_settings(cfg, "pup_xenium5k")["units_per_um"] == 2.0
    assert SV.arm_settings(cfg, None)["units_per_um"] == 2.0
    json.dump(dict(name="arm", out="arm_out"), open(cfg, "w"))         # no "profile" in the config: the argument's
    assert SV.arm_settings(cfg, "pup_xenium5k")["units_per_um"] == 1.0


LAT = lattice()


def main():
    t0 = time.time()
    root = tempfile.mkdtemp()
    try:
        mp, facts = fixture(root)
        man = SV.load_manifest(mp)
        times = {}
        for name, fn in (("step_matrix", lambda: test_step_matrix_statuses(man)), ("arm_compare", lambda: test_arm_compare(man, facts)),
                         ("cross_dataset", lambda: test_cross_dataset(man, facts)), ("build_files", lambda: test_build_files(mp, root)),
                         ("no_profile", lambda: test_no_profile(mp, root))):
            t = time.time(); fn(); times[name] = round(time.time() - t, 2)
            assert times[name] < 10, (name, times[name])
    finally:
        shutil.rmtree(root)
    print(f"PASS test_stepview: 4 tests ({times}, total {time.time() - t0:.1f}s): five statuses with numbers, units and "
          f"sources; identical arms ARI 1 / sym 1 / coverage 1 with noise floors, contingency, kept programs by id, "
          f"UNDERPOWERED; seed-stable cross-dataset match, not comparable vs no match; built files carry no dataset value in "
          f"index.html")


if __name__ == "__main__":
    main()
