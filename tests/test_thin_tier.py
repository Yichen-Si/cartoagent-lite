#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 (review of tissue-domains/consolidate). OFFLINE — the
#   module's own synthetic-lattice selftest, plus the results-table entry and Amendment 23 (port/thin-a23). SKIPS (exit 0) when
#   numpy/scipy are absent so the stdlib-only test loop stays green.
"""cartoagent_lite.thin_tier through CI: runs `_selftest()` (interface ribbon, sibling sliver, mixture ribbon,
compact bodies, both nulls, sections="auto" == None on one section, the fragment pool). thin_tier calls
cartoagent_lite.sections.hexagon_sections for its sections, so a change to identify / assign_points / DetectParams
or a units slip at the call site fails here, not only on a cluster run.

Then the port of the original thin-tier driver and Amendment 23, on a synthetic punkst fit written to disk
(results.tsv, model.tsv, hex file, domain kit, peel beds — write_fixture):
  - results entry: readers + kit join (the filter drops rows absent from the kit map; --no-kit-filter keeps them unassigned), the
    hex-file molecule join across rows the results dropped, kit and peel modes (peel: coarse_family.tsv.gz), the CLI, and the run
    equal to run_arrays called on the same arrays;
  - sections: a file of zeros == 'none' == 'auto' on one section; SPLIT (four quadrants 3 mm apart) gives four sections;
  - Amendment 23 item 2 (enrichment_remainder): off == the default byte for byte; on, a zone-pass ribbon in a small section (whole-
    section enrichment ~19x, under the zone pass's 50x) is admitted at ~240x, and summary.json records the reference; the membership
    field still uses the whole section (a program over 25 % of its section forms no candidate either way — open for the freeze);
  - item 3 (report-only): molecules leave every existing file byte-identical; with uniform molecules the molecule-weighted enrichment
    equals the area one and molecules per hexagon are 1.0 of the section; a stripe of sparse hexagons cutting a ribbon breaks its sparse
    core; fragment_pools_extra.tsv on the chopped ribbon: clustered fragments (NN ratio < 1), ring contrast > 1, rank 1 on hexagons;
    with two sections one row per (pool, section).

Run: python3 tests/test_thin_tier.py
"""

import contextlib
import csv
import gzip
import io
import json
import os
import shutil
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, os.path.join(REPO_ROOT, "scripts"))

try:
    import numpy as np
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_thin_tier: numpy/scipy not available in this interpreter")
    sys.exit(0)

import functools  # noqa: E402

from cartoagent_lite import profiles, thin_tier  # noqa: E402
from cartoagent_lite.thin_tier import lattice, results_inputs, read_model_cos  # noqa: E402
from cartoagent_lite.domains import smooth_majority, connected_domains  # noqa: E402
from equiv_thin_tier import split4  # noqa: E402

QUIET = contextlib.redirect_stdout
# Every expectation below was written for the pup's registered constants: the runs name the pup profile explicitly
# (generalizable-gates sweep, docs/profiles.md); no expected value changed.
PUP = "pup_xenium5k"
run_results = functools.partial(thin_tier.run_results, profile=PUP)
run_arrays = functools.partial(thin_tier.run_arrays, profile=PUP)
PHYS_MIN_AREA_UM2 = profiles.load(PUP).get("thin_tier", "phys_min_area_um2")


def toy():
    """The selftest's field: A | B, the C ribbon (program 2) at the interface, the A2 sibling, speckle, a compact block (5), a zone (7)."""
    rng = np.random.default_rng(1); n = 120
    xy = np.array([(i + 0.5 * (j % 2), j * np.sqrt(3) / 2) for j in range(n) for i in range(n)]) * 18.0; N = len(xy)
    lab = np.where(xy[:, 0] < 60 * 18, 0, 1); rib = (xy[:, 0] >= 59 * 18) & (xy[:, 0] < 61 * 18); lab[rib] = 2
    lab[(xy[:, 0] >= 20 * 18) & (xy[:, 0] < 22 * 18) & (xy[:, 1] > 10 * 18)] = 3
    spk = rng.random(N) < 0.02; lab[spk] = rng.integers(4, 8, spk.sum())
    F = 8; P = np.full((N, F), 0.03, np.float32); P[np.arange(N), lab] = 0.79
    blk = (xy[:, 0] >= 30 * 18) & (xy[:, 0] < 42 * 18) & (xy[:, 1] >= 30 * 18 * np.sqrt(3) / 2) & (xy[:, 1] < 42 * 18 * np.sqrt(3) / 2)
    P[blk] = 0.02; P[blk, 5] = 0.8
    bnd = (xy[:, 0] >= 57 * 18) & (xy[:, 0] < 63 * 18) & (xy[:, 1] >= 60 * 18 * np.sqrt(3) / 2) & (xy[:, 1] < 100 * 18 * np.sqrt(3) / 2)
    P[:, 7] = 0.0005; P[bnd] = 0.02; P[bnd, 7] = 0.2
    P /= P.sum(1, keepdims=True)
    tree, nbr, pitch = lattice(xy); lab10 = smooth_majority(lab, nbr, 10, nlab=F)
    dom, n_dom = connected_domains(lab10, xy, tree, 200, 1.6, pitch)
    B = 0.02 * rng.random((320, F))
    for f in range(F): B[f * 40:(f + 1) * 40, f] += rng.random(40)
    B[:, 3] = B[:, 0] + 0.1 * rng.random(320)
    return dict(xy=xy, P=P, F=F, dom=dom, lab10=lab10, B=B, rib=rib)


def cl_toy(t):
    return np.array([np.bincount(t["lab10"][t["dom"] == d]).argmax() for d in range(int(t["dom"].max()) + 1)])


def cos_toy(t):
    B = t["B"] / np.linalg.norm(t["B"], axis=0, keepdims=True)
    return B.T @ B


def write_fixture(root, t, scale=1.0):
    """A punkst-shaped fit under `root`, in the original driver's ALT_ROOT layout: fits/whole_s1/whole_s1.{results,model}.tsv,
    domain_kit/{kit_report.txt, domain_map.npz}, peel/a9/peel_vhd_{rows.npz, beds.tsv}, prep/hex.txt. The results carry 12 near-duplicate
    rows (the pitch / 3 dedup) and 40 rows absent from the kit map; the hex file carries 30 rows the results dropped. scale: coordinates
    in units of `scale` raw units per toy unit (1e-3 = the same slide in millimetre-like units; files keep 2 + log10(1/scale) decimals)."""
    xy, P, F = t["xy"] * scale, t["P"], t["F"]; rng = np.random.default_rng(7); N = len(xy)
    dec = 2 + max(0, int(round(-np.log10(scale))))
    dup = rng.choice(N, 12, replace=False); xr = np.r_[xy, xy[dup] + 2.0 * scale]; Pr = np.r_[P, P[dup]]
    order = np.argsort(np.r_[np.arange(N), dup + 0.5], kind="stable"); xr, Pr = xr[order], Pr[order]      # each duplicate right after its row
    src = np.r_[np.arange(N), dup][order]                                                                  # the lattice row of each results row
    for sub in ("fits/whole_s1", "domain_kit", "peel/a9", "prep"): os.makedirs(os.path.join(root, sub))
    res, mod = f"{root}/fits/whole_s1/whole_s1.results.tsv", f"{root}/fits/whole_s1/whole_s1.model.tsv"
    with open(res, "w") as fh:
        fh.write("#random_key\tx\ty\t" + "\t".join(str(f) for f in range(F)) + "\n")
        for i, ((x, y), p) in enumerate(zip(xr, Pr)): fh.write(f"k{i}\t{x:.{dec}f}\t{y:.{dec}f}\t" + "\t".join(f"{v:.5f}" for v in p) + "\n")
    with open(mod, "w") as fh:
        fh.write("Feature\t" + "\t".join(str(f) for f in range(F)) + "\n")
        for g, b in enumerate(t["B"]): fh.write(f"g{g}\t" + "\t".join(f"{v:.6f}" for v in b) + "\n")
    off = rng.choice(np.setdiff1d(np.arange(N), dup), 40, replace=False); keep = ~np.isin(src, off)       # the kit maps every results row but 40
    np.savez(f"{root}/domain_kit/domain_map.npz", x=np.round(xr[keep, 0], dec), y=np.round(xr[keep, 1], dec), dom=t["dom"][src[keep]])
    with open(f"{root}/domain_kit/kit_report.txt", "w") as fh:
        fh.write(f"floor\t200\nlattice_um\t18\nn_hex\t{int(keep.sum())}\n")
    bed = np.where(t["lab10"] == 0, 0, np.where(t["lab10"] == 1, 1, -1))
    np.savez(f"{root}/peel/a9/peel_vhd_rows.npz", x=xy[:, 0].astype(np.float32), y=xy[:, 1].astype(np.float32), bed=bed)
    with open(f"{root}/peel/a9/peel_vhd_beds.tsv", "w") as fh:
        fh.write("bed\tstable\tn_hex\n0\t1\t%d\n1\t1\t%d\n2\t0\t5\n" % ((bed == 0).sum(), (bed == 1).sum()))
    mol = rng.integers(5, 60, len(xr))
    extra = set(rng.choice(len(xr), 30, replace=False).tolist())
    with open(f"{root}/prep/hex.txt", "w") as fh:            # co-ordered with the results, plus rows the results dropped
        for i, (x, y) in enumerate(np.round(xr, dec)):
            if i in extra: fh.write(f"d{i}\t{x + 18.0 * scale:.{dec}f}\t{y:.{dec}f}\t1\t1\t0 1\n")   # a dropped hexagon, one pitch off
            fh.write(f"k{i}\t{x:.{dec}f}\t{y:.{dec}f}\t3\t{mol[i]}\t0 {mol[i]}\n")
    return dict(results=res, model=mod, kit=f"{root}/domain_kit", peel_rows=f"{root}/peel/a9/peel_vhd_rows.npz",
                peel_beds=f"{root}/peel/a9/peel_vhd_beds.tsv", hex=f"{root}/prep/hex.txt", mol=mol, n_rows=len(xr))


def files(d, skip=()):
    return {f: (gzip.open(os.path.join(d, f)).read() if f.endswith(".gz") else open(os.path.join(d, f), "rb").read())
            for f in sorted(os.listdir(d)) if f not in skip}


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_results_entry(tmp, t):
    fx = write_fixture(f"{tmp}/fit", t)
    with QUIET(io.StringIO()):
        d = results_inputs(fx["results"], fx["kit"], hex_file=fx["hex"])
    assert d["dropped"] == 40 and len(d["xy"]) == len(t["xy"]) - 40, (d["dropped"], len(d["xy"]))   # 12 duplicates deduped, 40 kit-absent rows dropped
    key = {(round(x, 2), round(y, 2)): i for i, (x, y) in enumerate(np.round(t["xy"], 2))}
    src = np.array([key[(round(x, 2), round(y, 2))] for x, y in d["xy"]])
    assert (d["coarse_dom"] == t["dom"][src]).all(), "kit join"
    assert d["P"].dtype == np.float32 and np.allclose(d["P"], t["P"][src], atol=1e-5)
    rows = [l.split("\t") for l in open(fx["results"]).read().splitlines()[1:]]
    first = {(float(r[1]), float(r[2])): i for i, r in reversed(list(enumerate(rows)))}       # the kept (first) row of each duplicate pair
    assert (d["mol"] == fx["mol"][[first[(x, y)] for x, y in d["xy"]]]).all(), "hex-file molecules must follow the results rows"
    assert d["label_rule"] == "mean-posterior" and len(d["coarse_lab"]) == int(d["coarse_dom"].max()) + 1
    with QUIET(io.StringIO()):
        d_nf = results_inputs(fx["results"], fx["kit"], kit_filter=False)
    assert len(d_nf["xy"]) == len(t["xy"]) and (d_nf["coarse_dom"] == -1).sum() == (d["coarse_dom"] == -1).sum() + 40, "--no-kit-filter keeps them, unassigned"
    try:
        with QUIET(io.StringIO()):
            results_inputs(fx["results"], fx["kit"], hex_file=fx["results"])
        raise AssertionError("a hex file not co-ordered with the results was accepted")
    except (SystemExit, ValueError, IndexError):
        pass
    # the run equals run_arrays on the same arrays (kit mode; molecules in, report-only)
    with QUIET(io.StringIO()):
        s1 = run_results(d, fx["model"], f"{tmp}/r1", 18, n_null=1)
        run_arrays(d["xy"], d["P"], d["factor_ids"], d["lab0"], d["coarse_dom"], d["coarse_lab"], read_model_cos(fx["model"], 8), 200, f"{tmp}/r2", None, 1, 0, "",
                   coarse_label_rule="mean-posterior", lattice_um=18.0, min_area_um2=PHYS_MIN_AREA_UM2, c3_width_um=72.0, c3_extent_um=252.0)
    f1, f2 = files(f"{tmp}/r1", ("summary.json",)), files(f"{tmp}/r2", ("summary.json",))
    assert set(f1) - set(f2) == {"thin_units_extra.tsv"} and all(f1[k] == f2[k] for k in f2), "run_results == run_arrays on its arrays"
    assert s1["dataset"] == "" and s1["kit_floor"] == 200 and s1["dropped_results_rows"] == 40 and s1["admitted"] > 0, s1
    try:
        with QUIET(io.StringIO()):
            run_results(d, fx["model"], f"{tmp}/r3", 12, n_null=0)
        raise AssertionError("a wrong lattice_um was accepted")
    except ValueError:
        pass
    # peel mode through the CLI: peel-majority labels and coarse families
    with QUIET(io.StringIO()):
        thin_tier.main(["results", "--profile", PUP, "--results", fx["results"], "--model", fx["model"], "--kit", fx["kit"], "--lattice-um", "18", "--out-dir", f"{tmp}/pe",
                        "--peel-rows", fx["peel_rows"], "--peel-beds", fx["peel_beds"], "--null", "0", "--sections", "none", "--dataset", "toy"])
    sp = json.load(open(f"{tmp}/pe/summary.json"))
    assert sp["coarse_label_rule"] == "peel-majority" and sp["dataset"] == "toy" and "coarse_family_domains_without_bed" in sp, sp
    assert os.path.exists(f"{tmp}/pe/coarse_family.tsv.gz") and not os.path.exists(f"{tmp}/pe/thin_units_extra.tsv")
    # sections: a file of zeros == 'none' == 'auto' on one section
    np.savetxt(f"{tmp}/zeros.txt", np.zeros(fx["n_rows"], int), fmt="%d")
    outs = []
    for k, sec in enumerate(("auto", "none", f"{tmp}/zeros.txt")):
        with QUIET(io.StringIO()):
            thin_tier.main(["results", "--profile", PUP, "--results", fx["results"], "--model", fx["model"], "--kit", fx["kit"], "--lattice-um", "18",
                            "--out-dir", f"{tmp}/s{k}", "--null", "1", "--sections", sec])
        outs.append(files(f"{tmp}/s{k}"))
    assert outs[0] == outs[1] == outs[2], "one section: auto == none == a file of zeros"
    # the SPLIT fixture: four sections
    with QUIET(io.StringIO()):
        s4 = run_results(split4(results_inputs(fx["results"], fx["kit"]), 1.0), fx["model"], f"{tmp}/sp", 18, n_null=0)
    assert s4["n_sections"] == 4, s4["n_sections"]


def test_remainder(tmp, t):
    """Item 2. (a) A zone-pass ribbon: program 6 at 0.12 (under the main pass's 0.15) in a 2 x 42 ribbon of a small section, 0.0005
    elsewhere: whole-section enrichment ~19x (under the zone pass's 50x), against the rest of the section ~240x, so it is admitted only
    with the switch. (b) The membership cap: program 6 at 0.79 over 29 % of a section (section mean ~0.25) in ONE block forms no
    candidate by default (a hexagon joins the field only at >= 4x the whole-section mean) and a candidate with the switch (4x the rest
    of the section); split into six separate ribbons it forms none either way, because each ribbon's rest holds the other five."""
    n = 42; xy = np.array([(i + 0.5 * (j % 2), j * np.sqrt(3) / 2) for j in range(n) for i in range(n)]) * 18.0; N = len(xy)
    jj = np.rint(xy[:, 1] / (18 * np.sqrt(3) / 2)).astype(int); ii = np.rint(xy[:, 0] / 18 - 0.5 * (jj % 2)).astype(int)
    F = 8; cos = np.eye(F); dom = -np.ones(N, int); cl = np.zeros(0, int)
    P = np.full((N, F), 0.03, np.float32); P[:, 0] = 0.79; P[:, 6] = 0.0005; rib = (ii >= 20) & (ii < 22); P[rib, 6] = 0.12
    with QUIET(io.StringIO()):
        s_def = run_arrays(xy, P, np.arange(F), P.argmax(1), dom, cl, cos, 200, f"{tmp}/rd", mode="soft")
        run_arrays(xy, P, np.arange(F), P.argmax(1), dom, cl, cos, 200, f"{tmp}/ro", mode="soft", enrichment_remainder=False)
        s_on = run_arrays(xy, P, np.arange(F), P.argmax(1), dom, cl, cos, 200, f"{tmp}/rn", mode="soft", enrichment_remainder=True)
    assert files(f"{tmp}/rd") == files(f"{tmp}/ro"), "enrichment_remainder=False must be the default byte for byte"
    c_def = [r for r in tsv(f"{tmp}/rd/candidates.tsv") if r["program"] == "6"]; c_on = [r for r in tsv(f"{tmp}/rn/candidates.tsv") if r["program"] == "6"]
    assert len(c_def) == 1 and c_def[0]["pass"] == "zone" and c_def[0]["C1"] == "0" and 15 < float(c_def[0]["enrichment"]) < 50, c_def
    assert len(c_on) == 1 and c_on[0]["admitted"] == "1" and c_on[0]["kind"] == "thin" and float(c_on[0]["enrichment"]) > 200, c_on
    assert "enrichment_reference" not in s_def and s_on["enrichment_reference"] == "section-remainder" and s_on["admitted"] == s_def["admitted"] + 1, s_on
    P2 = np.full((N, F), 0.03, np.float32); lab = np.where((ii % 7) < 2, 6, 0); P2[np.arange(N), lab] = 0.79
    for sw in (False, True):
        with QUIET(io.StringIO()):
            run_arrays(xy, P2, np.arange(F), lab, dom, cl, cos, 200, f"{tmp}/cap{int(sw)}", mode="soft", enrichment_remainder=sw)
        assert not [r for r in tsv(f"{tmp}/cap{int(sw)}/candidates.tsv") if r["program"] == "6"], "separate pieces count each other"
    P3 = np.full((N, F), 0.03, np.float32); lab3 = np.where(ii < 12, 6, 0); P3[np.arange(N), lab3] = 0.79
    for sw in (False, True):
        with QUIET(io.StringIO()):
            run_arrays(xy, P3, np.arange(F), lab3, dom, cl, cos, 200, f"{tmp}/blk{int(sw)}", mode="soft", enrichment_remainder=sw)
        c6 = [r for r in tsv(f"{tmp}/blk{int(sw)}/candidates.tsv") if r["program"] == "6"]
        if not sw:
            assert not c6, "one block over 29 %: capped against the whole section"
        else:
            assert c6 and all(r["C1"] == "1" and float(r["enrichment"]) > 20 for r in c6 if r["pass"] == "main"), c6
    # on the toy (a 1.5 % ribbon in a big section) the remainder barely moves anything: the same units, enrichments never lower
    with QUIET(io.StringIO()):
        run_arrays(t["xy"], t["P"], np.arange(8), t["P"].argmax(1), t["dom"], cl_toy(t), cos_toy(t), 200, f"{tmp}/ta", mode="soft")
        run_arrays(t["xy"], t["P"], np.arange(8), t["P"].argmax(1), t["dom"], cl_toy(t), cos_toy(t), 200, f"{tmp}/tb", mode="soft", enrichment_remainder=True)
    ua, ub = tsv(f"{tmp}/ta/thin_units.tsv"), tsv(f"{tmp}/tb/thin_units.tsv")
    assert [(r["program"], r["size"]) for r in ua] == [(r["program"], r["size"]) for r in ub], (ua, ub)
    assert all(float(b["enrichment"]) >= float(a["enrichment"]) for a, b in zip(ua, ub))


def test_report_only(tmp, t):
    """Item 3: molecules change no existing file; the report columns behave on known fields."""
    xy, P, dom, cl, cos = t["xy"], t["P"], t["dom"], cl_toy(t), cos_toy(t); N = len(xy)
    ch = (xy[:, 1] % 126.0) < 90.0          # 36-um glass lines every 126 um: the C ribbon falls into pieces under the unit minimum
    args = lambda m: (xy[m], P[m], np.arange(8), P[m].argmax(1), dom[m], cl, cos, 200)
    with QUIET(io.StringIO()):
        run_arrays(*args(ch), f"{tmp}/m0", mode="soft", n_null=2)
        run_arrays(*args(ch), f"{tmp}/m1", mode="soft", n_null=2, molecules=np.full(int(ch.sum()), 40.0))
    f0, f1 = files(f"{tmp}/m0"), files(f"{tmp}/m1")
    assert set(f1) - set(f0) == {"thin_units_extra.tsv"}, set(f1) ^ set(f0)
    assert all(f0[k] == f1[k] for k in f0 if k != "fragment_pools_extra.tsv"), [k for k in f0 if f0[k] != f1[k]]
    ue, un = tsv(f"{tmp}/m1/thin_units_extra.tsv"), tsv(f"{tmp}/m1/thin_units.tsv")
    assert ue and [r["unit"] for r in ue] == [r["unit"] for r in un] and all(a["enrichment"] == b["enrichment"] for a, b in zip(ue, un))
    near = lambda a, b: abs(float(a) - float(b)) <= 1e-3 * float(b) + 0.011      # float32 means (area) vs float64 sums (weighted), 2 decimals
    assert all(near(r["enrichment_mol"], r["enrichment"]) and float(r["mol_per_hex_rel"]) == 1.0 and r["sparse_core"] == "1" for r in ue), ue
    pe0, pe1 = tsv(f"{tmp}/m0/fragment_pools_extra.tsv"), tsv(f"{tmp}/m1/fragment_pools_extra.tsv")
    p2 = next(r for r in pe1 if r["program"] == "2")
    assert near(p2["enrichment_mol"], p2["enrichment"]) and float(p2["mol_per_hex_rel"]) == 1.0 and p2["sparse_core_fragments"] == p2["fragments"], p2
    assert all(r["enrichment_mol"] == "" and r["molecules"] == "" for r in pe0), "no molecules: empty molecule columns"
    keyed = lambda pe: [(r["program"], r["nn_ratio"], r["nn_p"], r["ring_contrast"], r["rank_hex"]) for r in pe]
    assert keyed(pe0) == keyed(pe1), "the molecule-free columns do not depend on molecules"
    assert float(p2["nn_ratio"]) < 0.6 and float(p2["nn_p"]) < 0.05 and float(p2["ring_contrast"]) > 5, p2     # a chopped ribbon: clustered, sharp
    assert p2["sections_with"] == p2["sections_present"] == "1" and float(p2["largest_section_share"]) == 1.0 and p2["rank_hex"] == "1", p2
    for k in ("rank_hex", "rank_fragments", "rank_enrichment", "rank_ring_contrast"):
        v = [int(r[k]) for r in pe1]; assert min(v) == 1 and max(v) <= len(pe1), (k, v)
    # a sparse stripe (3 molecules) on every other row of the C ribbon: its sparse core falls apart, its molecules per hexagon drop
    mol = np.full(N, 40.0); jj = np.rint(xy[:, 1] / (18 * np.sqrt(3) / 2)).astype(int); mol[t["rib"] & (jj % 2 == 0)] = 3.0
    with QUIET(io.StringIO()):
        run_arrays(xy, P, np.arange(8), P.argmax(1), dom, cl, cos, 200, f"{tmp}/sp", mode="soft", molecules=mol)
    c = next(r for r in tsv(f"{tmp}/sp/thin_units_extra.tsv") if r["program"] == "2")
    assert c["sparse_core"] == "0" and int(c["sparse_core_hex"]) < 20 and float(c["mol_per_hex_rel"]) < 0.7, c
    # two sections: one row per (pool, section); the rows add up to the pools
    two = xy + np.c_[np.where(xy[:, 0] < 60 * 18, 0.0, 2000.0), np.zeros(N)]
    with QUIET(io.StringIO()):
        s2 = run_arrays(two[ch], P[ch], np.arange(8), P[ch].argmax(1), dom[ch], cl, cos, 200, f"{tmp}/t2", mode="soft")
    pe, pools = tsv(f"{tmp}/t2/fragment_pools_extra.tsv"), tsv(f"{tmp}/t2/fragment_pools.tsv")
    assert s2["n_sections"] == 2 and sum(int(r["hex"]) for r in pe) == sum(int(r["hex"]) for r in pools), (pe, pools)
    for r in pe:
        assert int(r["sections_with"]) == len({q["section"] for q in pe if q["program"] == r["program"]})
        assert 1 <= int(r["rank_hex"]) <= sum(q["section"] == r["section"] for q in pe)


def _xy_rows(path):
    rows = [l.split("\t") for l in gzip.open(path, "rt").read().splitlines()[1:]]
    return np.array([[float(r[0]), float(r[1])] for r in rows]).reshape(-1, 2), [r[2:] for r in rows]


def test_small_units(tmp, t):
    """Review of PR #36, findings 4-5: the same slide in units 10^4 times smaller (pitch 0.0018 raw units, units_per_um 1e-4). The kit
    key join, the hex-file molecule walk and every coordinate writer must follow the lattice: same kit domains, molecules, units, and
    thin_assignments / coarse_family coordinates that still resolve the lattice (at 2 / 3 fixed decimals they collapse to 0.01 / 0.001
    raw units = 100 / 10 pitches)."""
    sc = 1e-4
    fx1, fxs = write_fixture(f"{tmp}/f1", t), write_fixture(f"{tmp}/fs", t, scale=sc)
    with QUIET(io.StringIO()):
        d1 = results_inputs(fx1["results"], fx1["kit"], hex_file=fx1["hex"])
        ds = results_inputs(fxs["results"], fxs["kit"], hex_file=fxs["hex"])
    assert len(ds["xy"]) == len(d1["xy"]) and ds["dropped"] == d1["dropped"] == 40, (len(ds["xy"]), ds["dropped"])
    assert (ds["coarse_dom"] == d1["coarse_dom"]).all(), "kit key join at 2 decimals merges kit rows on a fine lattice"
    assert (ds["mol"] == d1["mol"]).all(), "hex-file molecule walk"
    for d, s_ in ((d1, 1.0), (ds, sc)):              # a coarse family: the compact block (program 5) as a domain of one all-slide bed
        u = d["xy"] / s_
        blk = (u[:, 0] >= 30 * 18) & (u[:, 0] < 42 * 18) & (u[:, 1] >= 30 * 18 * np.sqrt(3) / 2) & (u[:, 1] < 42 * 18 * np.sqrt(3) / 2)
        d.update(hb=np.zeros(len(u), np.int64), coarse_dom=np.where(blk, 0, -1), coarse_lab=np.array([5]), label_rule="peel-majority")
    with QUIET(io.StringIO()):
        run_results(d1, fx1["model"], f"{tmp}/o1", 18, units_per_um=1.0, n_null=0)
        run_results(ds, fxs["model"], f"{tmp}/os", 18, units_per_um=sc, n_null=0)
    assert open(f"{tmp}/o1/thin_units.tsv").read() == open(f"{tmp}/os/thin_units.tsv").read(), "same units at either scale"
    for f, atol in (("thin_assignments.tsv.gz", 0.2), ("coarse_family.tsv.gz", 0.2)):   # toy units; pitch 18
        a, ra = _xy_rows(f"{tmp}/o1/{f}"); b, rb = _xy_rows(f"{tmp}/os/{f}")
        assert len(a) > 0 and len(a) == len(b) and ra == rb, (f, len(a), len(b))
        assert np.abs(b / sc - a).max() <= atol, (f, np.abs(b / sc - a).max())
        assert len({tuple(r) for r in b}) == len(b), f"{f}: coordinates collapsed"


def test_noncontiguous_sections(tmp, t):
    """Review of PR #36, finding 8: section ids a filter left non-contiguous ({3, 7}) run as {0, 1} and keep their own ids in the
    outputs (the run used to refuse: 'ids must be 0..S-1')."""
    lab0 = t["P"].argmax(1); right = t["xy"][:, 0] >= 60 * 18
    outs = {}
    for name, ids in (("c", (0, 1)), ("n", (3, 7))):
        with QUIET(io.StringIO()):
            outs[name] = run_arrays(t["xy"], t["P"], np.arange(t["F"]), lab0, t["dom"], cl_toy(t), cos_toy(t), 200, f"{tmp}/{name}", None, 1, 0, "",
                                    sections=np.where(right, ids[1], ids[0]), lattice_um=18.0, molecules=np.full(len(lab0), 10.0))
    sc_, sn = outs["c"], outs["n"]
    assert sn["section_ids"] == [3, 7] and "section_ids" not in sc_ and sn["n_sections"] == sc_["n_sections"] == 2
    assert sn["section_hex"] == sc_["section_hex"] and sn["admitted"] == sc_["admitted"] > 0
    assert sn["sections_under_50_floors"] == [{0: 3, 1: 7}[s] for s in sc_["sections_under_50_floors"]]
    fc, fn = files(f"{tmp}/c"), files(f"{tmp}/n")
    sec_files = {"summary.json", "fragment_assignments.tsv.gz", "fragment_pools_extra.tsv", "thin_units_extra.tsv"}
    assert set(fc) == set(fn) and all(fc[k] == fn[k] for k in set(fc) - sec_files), [k for k in fc if fc[k] != fn[k]]
    for f in sec_files - {"summary.json"}:
        rc = list(csv.reader(io.StringIO(fc[f].decode()), delimiter="\t")); rn = list(csv.reader(io.StringIO(fn[f].decode()), delimiter="\t"))
        j = rc[0].index("section")
        assert len(rc) == len(rn) and all(a[:j] + a[j + 1:] == b[:j] + b[j + 1:] for a, b in zip(rc, rn)), f
        assert [{"0": "3", "1": "7"}[a[j]] for a in rc[1:]] == [b[j] for b in rn[1:]], f
    # the same on a field that makes fragment pools (test_report_only's chopped ribbon), where the per-section ranks are computed:
    # the ranking loop used to compare original ids with compacted indices, so a pool in a section with id >= S had no rank_* key
    xy, P, dom = t["xy"], t["P"], t["dom"]; ch = (xy[:, 1] % 126.0) < 90.0; left = xy[ch, 0] < 60 * 18
    pools = {}
    for name, ids in (("p01", (0, 1)), ("p37", (3, 7)), ("p0", (0, 0)), ("p1", (1, 1))):
        with QUIET(io.StringIO()):
            sm = run_arrays(xy[ch], P[ch], np.arange(8), P[ch].argmax(1), dom[ch], cl_toy(t), cos_toy(t), 200, f"{tmp}/{name}", mode="soft",
                            n_null=2, sections=np.where(left, ids[0], ids[1]), lattice_um=18.0)
        assert sm["fragment_pools"]["reported"] > 0, sm["fragment_pools"]
        pools[name] = list(csv.reader(open(f"{tmp}/{name}/fragment_pools_extra.tsv"), delimiter="\t"))
    for ref, other, idmap in (("p01", "p37", {"0": "3", "1": "7"}), ("p0", "p1", {"0": "1"})):
        rc, rn = pools[ref], pools[other]; j = rc[0].index("section")
        assert len(rc) == len(rn) > 1 and all(a[:j] + a[j + 1:] == b[:j] + b[j + 1:] for a, b in zip(rc, rn)), (ref, other)
        assert [idmap[a[j]] for a in rc[1:]] == [b[j] for b in rn[1:]], (ref, other)
        assert all(v != "" for a in rn[1:] for c, v in zip(rn[0], a) if c == "rank_hex"), other


def test_profile(tmp, t):
    """Generalizable-gates sweep: (a) with no profile every entry refuses before any work, naming the missing key; (b) the moved module
    constants fail loudly on import; (c) the MOSTA profile declares the same thin-tier values as the pup's except units_per_um (2.0),
    so the toy field in half-micrometre units under MOSTA (units from the profile) equals the pup profile with --units-per-um 2."""
    xy, P, dom, cl, cos = t["xy"], t["P"], t["dom"], cl_toy(t), cos_toy(t)
    def refuses(fn, key):
        try:
            with QUIET(io.StringIO()):
                fn()
        except profiles.ProfileRequired as e:
            assert f"thin_tier.{key}" in str(e) and "no profile was given" in str(e), str(e)
            return
        raise AssertionError(f"ran without a profile (expected ProfileRequired thin_tier.{key})")
    refuses(lambda: thin_tier.run_arrays(xy, P, np.arange(8), P.argmax(1), dom, cl, cos, 200, f"{tmp}/none", mode="soft"), "c1_abs")
    tree, nbr, pitch = lattice(xy)
    refuses(lambda: thin_tier.score(xy, P, P.argmax(1), dom, cl, nbr, tree, pitch, 200, cos), "c1_abs")
    refuses(lambda: thin_tier.main(["results", "--results", "/nonexistent/r.tsv", "--model", "/nonexistent/m.tsv", "--kit", "/nonexistent",
                                    "--lattice-um", "18", "--out-dir", f"{tmp}/none_cli"]), "c1_abs")
    refuses(lambda: thin_tier.main(["--hex-tsv", "/nonexistent/hex_t18.tsv", "--assignments", "/nonexistent/a.tsv", "--model-tsv", "/nonexistent/m.tsv",
                                    "--out-dir", f"{tmp}/none_legacy"]), "c1_abs")
    refuses(lambda: thin_tier.read_model_cos("/nonexistent/m.tsv", 8, specific_rank=15), "c1_abs")
    assert not os.path.exists(f"{tmp}/none") and not os.path.exists(f"{tmp}/none_cli"), "a refused run must write nothing"
    try:                                            # attribute access carries the message (`from ... import` raises a bare ImportError)
        thin_tier.MIN_SIZE
        raise AssertionError("a moved module constant still resolves")
    except AttributeError as e:
        assert "min_size" in str(e) and "profile" in str(e), str(e)
    try:
        from cartoagent_lite.thin_tier import C5_NULL  # noqa: F401
        raise AssertionError("a moved module constant still imports")
    except ImportError:
        pass
    leg = thin_tier.legacy_constants(PUP)            # the equiv harnesses put these back for pre-sweep drivers (all 31 = 04aa0bd's values)
    assert set(leg) == set(thin_tier._MOVED) and leg["C1_ABS"] == 0.15 and leg["MIN_SIZE"] == 20 and isinstance(leg["SHIFT_UM"], tuple), leg
    assert leg["SECTION_GAP_UM"] == 100.0 and not hasattr(thin_tier, "C1_ABS"), "legacy_constants must not set the module"
    lean = f"{tmp}/lean_profile"; shutil.copytree(os.path.join(os.path.dirname(profiles.__file__), "..", "data", "profiles", PUP), lean)
    tj = json.load(open(f"{lean}/thin_tier.json")); assert "c4_specific_min_fc" in json.dumps(tj)   # a setting none of the 31 needs
    json.dump(json.loads(json.dumps(tj).replace('"c4_specific_min_fc"', '"_dropped"')), open(f"{lean}/thin_tier.json", "w"))
    assert thin_tier.legacy_constants(lean) == leg, "a profile lacking an unrelated setting must still give the 31 (Codex P2 on 6f3600b)"
    pup, mosta =thin_tier.thin_params(PUP, *thin_tier.GROUP_KEYS), thin_tier.thin_params("mosta_stereoseq", *thin_tier.GROUP_KEYS)
    diff = {k for k in pup if not k.startswith("_") and pup[k] != mosta[k]}
    assert diff == {"units_per_um"} and mosta["units_per_um"] == 2.0 and pup["units_per_um"] == 1.0, diff
    assert all(isinstance(pup[k], type(mosta[k])) for k in pup if not k.startswith("_"))
    with QUIET(io.StringIO()):
        thin_tier.run_arrays(xy * 2.0, P, np.arange(8), P.argmax(1), dom, cl, cos, 200, f"{tmp}/mo", mode="soft", n_null=1, profile="mosta_stereoseq")
        run_arrays(xy * 2.0, P, np.arange(8), P.argmax(1), dom, cl, cos, 200, f"{tmp}/pu", mode="soft", n_null=1, units_per_um=2.0)
    fm, fp = files(f"{tmp}/mo"), files(f"{tmp}/pu")
    sm, sp = json.loads(fm["summary.json"]), json.loads(fp["summary.json"])
    assert fm == fp, ("MOSTA profile (units from the profile) == pup profile at units_per_um 2",
                      [k for k in sorted(set(fm) | set(fp)) if fm.get(k) != fp.get(k)], {k: (sm.get(k), sp.get(k)) for k in set(sm) | set(sp) if sm.get(k) != sp.get(k)})


if __name__ == "__main__":
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):                  # the selftest prints each run's summary.json
        thin_tier._selftest()
    ok = [ln for ln in buf.getvalue().splitlines() if ln.startswith("thin_tier selftest OK")]
    assert ok, buf.getvalue()[-2000:]
    print(ok[-1][:200])
    t = toy(); tmp = tempfile.mkdtemp(prefix="thin_tier_test_")
    try:
        test_results_entry(f"{tmp}/a", t); print("ok: results entry (readers, kit filter, molecule join, kit / peel, CLI, sections, split)")
        test_remainder(f"{tmp}/b", t); print("ok: Amendment 23 item 2 (enrichment against the rest of the section)")
        test_report_only(f"{tmp}/c", t); print("ok: Amendment 23 item 3 (report-only columns)")
        test_small_units(f"{tmp}/d", t); print("ok: a lattice in small units (kit join, molecule walk, coordinate decimals)")
        test_noncontiguous_sections(f"{tmp}/e", t); print("ok: non-contiguous section ids compacted inside, kept in the outputs")
        test_profile(f"{tmp}/f", t); print("ok: no profile refuses (ProfileRequired, nothing written); moved constants fail on import; MOSTA = pup + units")
        for bad in ("0", "-2", "nan", "inf"):                  # Codex review on PR #29: refuse, never divide by it
            try:
                thin_tier.positive_float(bad)
            except Exception:
                continue
            raise AssertionError(f"--units-per-um {bad} accepted")
        assert thin_tier.positive_float("2") == 2.0
        print("ok: --units-per-um refuses 0, negative and non-finite values")
        # fix round 1 item 11: the equivalence harness writes the original driver's source string verbatim (K=192 always)
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "equiv_thin_tier", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "equiv_thin_tier.py"))
        eq = importlib.util.module_from_spec(spec); spec.loader.exec_module(eq)
        assert eq.source_string("vhd", "a9rep", 113, "A22") == ("vhd lattice, coarse = A9 peel beds (a9rep) (K=24, floor 113), "
                                                               "fine = K=192 seed 1; PREREGISTRATION_thin_tier A22")
        assert eq.source_string("e185", "", 200, "A15").startswith("e185 lattice, coarse = embryo domain kit (K=24, floor 200)")
        print("ok: equiv_thin_tier source string verbatim (fine = K=192)")
    finally:
        shutil.rmtree(tmp)
    print("PASS test_thin_tier")
