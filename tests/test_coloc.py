#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (coloc.py). Transform: author. Offline: made-up tokens, a
#   made-up molecule table and a stand-in for punkst (tests/regions_toy.py). The long tests of the counting, the
#   nulls and the calls are in seqscope/cartoagent (tests/test_coloc.py, tests/test_coloc_self.py), which runs them
#   on this file.
"""cartoagent_lite.coloc: the counting against every pair of pixels, the null, the area of a region in a window,
the panel of several regions, the calls, and the script.

  - grid_counts: disks against a count over every pair of pixels; the same pixel never counts
  - expected_qi: every label keeps its number of neighbours
  - clip_area: a box, a polygon that is not convex, a hole, two polygons
  - a planted pair of labels that sit together gets a fold above 1, soft and hard; a pair kept apart below 1
  - panel_table: one region gives the table's fold, two regions the fold of the sums, the same both ways
  - make_calls on the two tables; the script on a toy Dataset: files, figure without caption text, settings, stops
  - no scipy is imported on the way

Run: python3 tests/test_coloc.py   (needs numpy, pandas and matplotlib; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)
os.environ["CARTOAGENT_LITE_INDEX"] = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")

if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas", "matplotlib")):
    print("SKIP tests/test_coloc.py (numpy, pandas or matplotlib not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import coloc as CX  # noqa: E402

TMP = tempfile.mkdtemp(prefix="coloc-test-")


def check_counts():
    rng = np.random.default_rng(3)
    n, L = 300, 4
    ix, iy = rng.integers(0, 40, n), rng.integers(0, 40, n)
    li, mass = rng.integers(0, L, n), rng.random(n)
    radii = [5.0, 11.0]
    O, tot, S = CX.grid_counts(ix, iy, li, mass, L, radii, pixel_um=2.0)
    M = np.zeros((L, 40, 40))
    np.add.at(M, (li, ix, iy), mass)
    px = np.argwhere(M.sum(0) > 0)
    d = np.sqrt(((px[:, None] - px[None]) ** 2).sum(2)) * 2.0
    V = M[:, px[:, 0], px[:, 1]]
    for r_i, r in enumerate(radii):
        near = (d < r) & (d > 0)
        assert np.allclose(O[r_i], V @ near @ V.T, atol=1e-6), "disk counts against every pair of pixels"
    assert np.allclose(tot, V.sum(1)) and np.allclose(S, V @ V.T)
    one = CX.grid_counts([3, 3], [4, 4], [0, 1], [1.0, 1.0], 2, [7.0])[0]
    assert not one.any(), "two labels in one pixel are not a pair"


def check_null():
    rng = np.random.default_rng(5)
    L = 5
    O = rng.random((L, L)) * 50
    O = O + O.T
    np.fill_diagonal(O, 7.0)
    n = rng.random(L) * 40 + 20
    S = np.diag(rng.random(L))
    E, ok = CX.expected_qi(O[None], n, S)
    off = ~np.eye(L, dtype=bool)
    assert ok.all() and np.allclose((E[0] * off).sum(1), (O * off).sum(1), rtol=1e-6), "row totals are kept"
    assert np.allclose(np.diag(E[0]), 0.0)


def check_area():
    sq = [[[0, 0], [10, 0], [10, 10], [0, 10], [0, 0]]]
    assert np.isclose(CX.clip_area([sq], 5, 5, 20, 20), 25.0) and CX.clip_area([sq], 11, 0, 20, 5) == 0.0
    ell = [[[0, 0], [10, 0], [10, 4], [4, 4], [4, 10], [0, 10], [0, 0]]]          # an L, not convex
    assert np.isclose(CX.clip_area([ell], 0, 0, 10, 10), 64.0)
    assert np.isclose(CX.clip_area([ell], 2, 2, 8, 8), 4 * 2 + 2 * 6)
    assert np.isclose(CX.clip_area([ell], 5, 5, 9, 9), 0.0)
    holed = [sq[0], [[2, 2], [4, 2], [4, 4], [2, 4], [2, 2]]]
    assert np.isclose(CX.clip_area([holed], 0, 0, 3, 3), 9.0 - 1.0)
    far = [[[20, 20], [30, 20], [30, 30], [20, 30]]]
    assert np.isclose(CX.clip_area([sq, far], 5, 5, 25, 25), 25.0 + 25.0)
    feat = {"type": "Feature", "geometry": {"type": "MultiPolygon", "coordinates": [holed, far]}}
    assert np.isclose(CX.area_fn_of([("t", feat)])(0, 0, 40, 40), 100.0 - 4.0 + 100.0)
    try:
        CX.polygons_of([{"geometry": {"type": "Point", "coordinates": [0, 0]}}])
    except CX.ColocInputError as e:
        assert "polygon" in str(e)
    else:
        raise AssertionError("a point is not a region")


def molecules(seed, x0=0.0, size=500.0, n=9000):
    """A made-up region: labels 0 and 1 planted side by side in spots, labels 2 and 3 in other spots far from
    those, label 4 everywhere. Columns of composition.molecule_table for the layer `m`."""
    rng = np.random.default_rng(seed)
    cx = rng.uniform(20, size - 20, (60, 2))
    xs, ys, ks = [], [], []
    for i, (a, b) in enumerate(cx):
        pair = (0, 1) if i % 2 == 0 else (2, 3)
        for k, dx in zip(pair, (-3.0, 3.0)):
            m = 40
            xs.append(a + dx + rng.normal(0, 2.0, m))
            ys.append(b + rng.normal(0, 2.0, m))
            ks.append(np.full(m, k))
    xs.append(rng.uniform(0, size, n))
    ys.append(rng.uniform(0, size, n))
    ks.append(np.full(n, 4))
    x, y, k = np.concatenate(xs) + x0, np.concatenate(ys), np.concatenate(ks)
    keep = (x >= x0) & (x < x0 + size) & (y >= 0) & (y < size)
    x, y, k = x[keep], y[keep], k[keep]
    return pd.DataFrame({"x": x, "y": y, "gene": "G", "count": 1, "m_K1": k, "m_P1": 0.8,
                         "m_K2": (k + 1) % 5, "m_P2": 0.2, "m_K3": -1, "m_P3": 0.0})


def box_region(name, x0, y0, x1, y1):
    ring = [[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]
    return name, [(name, {"type": "Feature", "properties": {"title": name},
                          "geometry": {"type": "MultiPolygon", "coordinates": [[ring]]}})]


def check_regions():
    parts = [molecules(1).assign(roi="r1"), molecules(2, x0=1000.0).assign(roi="r2"),
             molecules(3, x0=2000.0).assign(roi="r3")]
    table = pd.concat(parts, ignore_index=True)
    regions = [box_region("r1", 0, 0, 500, 500), box_region("r2", 1000, 0, 1500, 500),
               box_region("r3", 2000, 0, 2500, 500), box_region("none", 9000, 0, 9500, 500)]
    out = {}
    for soft in (True, False):
        pt, ct, infos, skipped = CX.run_regions(table, "m", regions, soft=soft, radii=[7.0, 15.0, 30.0], n_boot=200)
        assert [i["roi"] for i in infos] == ["r1", "r2", "r3"] and not skipped
        assert "null" not in pt.columns and (pt["a"] != pt["b"]).all(), "self rows only when asked for"
        assert (ct["a"] == ct["b"]).any() and "null" in ct.columns
        f = pt[pt["radius"] == "15"].set_index(["roi", "a", "b"])["fold"]
        for r in ("r1", "r2", "r3"):
            assert f[(r, "0", "1")] > 1.5 and f[(r, "2", "3")] > 1.5, "planted neighbours"
            assert f[(r, "0", "2")] < 0.8 and f[(r, "1", "3")] < 0.8, "labels kept apart"
        out[soft] = (pt, ct)
    pt_self = CX.run_regions(table, "m", regions, soft=True, radii=[15.0], n_boot=50, self_pairs=True)[0]
    assert (pt_self["a"] == pt_self["b"]).sum() == 3 * 5 and set(pt_self["null"]) == {"qi", "labelling"}
    try:
        CX.run_regions(table[table["roi"] == "r1"].assign(m_K1=0, m_K2=1), "m", regions[:1], radii=[15.0])
    except CX.ColocInputError as e:
        assert str(e).startswith("Region r1:") and "\n" not in str(e)
    else:
        raise AssertionError("two labels are too few for the null")
    return out


def check_panel(ct):
    one = CX.panel_table(ct, "15", ["r1"])
    row = ct[(ct["roi"] == "r1") & (ct["radius"] == "15") & (ct["a"] == "0") & (ct["b"] == "1")].iloc[0]
    got = one[(one["a"] == "0") & (one["b"] == "1")].iloc[0]
    assert np.isclose(got["fold"], row["fold"]) and np.isclose(got["share"], row["obs"] / row["row_total"])
    three = CX.panel_table(ct, "15", ["r1", "r2", "r3"])
    s = ct[(ct["radius"] == "15") & ct["a"].isin(["0", "1"]) & ct["b"].isin(["0", "1"]) & (ct["a"] != ct["b"])]
    ab = three[(three["a"] == "0") & (three["b"] == "1")].iloc[0]
    ba = three[(three["a"] == "1") & (three["b"] == "0")].iloc[0]
    assert np.isclose(ab["fold"], s["obs"].sum() / s["exp"].sum()) and np.isclose(ab["fold"], ba["fold"])
    assert ab["n_regions"] == 3 and np.isnan(ab["ci_lo"])
    sh = CX.region_shares(ct, ["r1", "r2", "r3"])
    assert np.isclose(sum(v for k, v in sh.items()), 1.0, atol=1e-6)
    labels, S, F, _cells, left = CX.neighbours_matrix(ct, "15", min_share=0.01)
    assert labels == ["0", "1", "2", "3", "4"] and not left and S.shape == (5, 5) and F[0, 1] > 0.5 > F[0, 2]
    try:
        CX.neighbours_matrix(ct, "99")
    except CX.ColocInputError as e:
        assert "no rows for the band 99" in str(e)
    else:
        raise AssertionError("a band the table lacks must stop")


def check_calls(soft, hard):
    calls, rep = CX.make_calls(soft, hard, "0", "15", "ring:15-30", min_windows=3)
    r = rep.set_index("partner")
    assert r.loc["1", "replicated"] and r.loc["1", "direction"] == "up", r.loc["1"].to_dict()
    assert r.loc["2", "direction"] == "down" and len(calls) == 4 * 3
    none = CX.make_calls(soft, None, "0", "15", None, min_windows=3)[0]
    assert not none["testable"].any(), "no hard table: nothing is testable"


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = CX.main(argv)
    return code, out.getvalue(), err.getvalue()


def stops(argv, words):
    code, _out, err = run(argv)
    lines = [ln for ln in err.splitlines() if ln.startswith("error: ")]
    assert code == 2 and len(lines) == 1 and words in lines[0], (code, err)


def check_script():
    punkst = toy.stand_in(TMP)
    os.environ["FAKE_PUNKST_SOURCE"] = toy.write_molecules(os.path.join(TMP, "molecules.tsv"))
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    common = ["--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--model", "toyR", "--work", work, "--punkst", punkst,
              "--window-um", "100", "--boot", "100"]
    code, out, err = run(common + ["--box", "all=0,0,400,300", "--box", "empty=5000,5000,5200,5200", "--focus", "1",
                                   "--out-dir", out_dir])
    assert code == 0, err
    stem = "toyR"
    want = [f"{stem}.{m}.{t}.tsv" for m in ("soft", "hard") for t in ("pairs", "contacts")] + \
           [f"{stem}.neighbours.{e}" for e in ("png", "pdf", "caption.md")] + \
           [f"{stem}.calls.tsv", f"{stem}.replication.tsv", f"{stem}.coloc.settings.txt"]
    assert sorted(os.listdir(out_dir)) == sorted(want), os.listdir(out_dir)
    assert "region empty holds no molecule" in err
    pairs = pd.read_csv(os.path.join(out_dir, f"{stem}.soft.pairs.tsv"), sep="\t")
    assert set(pairs["roi"]) == {"all"} and {"name_a", "name_b", "layer"} <= set(pairs.columns)
    assert set(pairs["radius"].astype(str)) == {"7", "15", "30", "ring:7-15", "ring:15-30"}
    assert pairs["mode"].eq("soft").all() and (pairs["name_a"] != pairs["a"].astype(str)).any()
    settings = open(os.path.join(out_dir, f"{stem}.coloc.settings.txt")).read()
    for words in ("window: 100 µm", "min_o 20", "region empty", "no molecule inside", "calls: focus 1",
                  "replication_share 2/3", "figure: band 15"):
        assert words in settings, words
    cap = open(os.path.join(out_dir, f"{stem}.neighbours.caption.md")).read()
    assert "soft labels" in cap and "within 15 µm" in cap and "draft names" in cap
    pdf = open(os.path.join(out_dir, f"{stem}.neighbours.pdf"), "rb").read()
    assert b"Dot size" not in pdf and b"draft" not in pdf, "no caption text inside the figure"
    calls = pd.read_csv(os.path.join(out_dir, f"{stem}.calls.tsv"), sep="\t")
    assert set(calls["focus"].astype(str)) == {"1"} and "partner_name" in calls.columns
    assert f"{stem}.replication.tsv" in out and "calls for label 1" in out
    # a ring as the band of the figure, no figure, and the stops
    code, out, err = run(common + ["--box", "all=0,0,400,300", "--band", "ring:15-30", "--name", "ring", "--self",
                                   "--out-dir", out_dir])
    assert code == 0 and "between 15 and 30 µm" in open(os.path.join(out_dir, "ring.neighbours.caption.md")).read()
    sp = pd.read_csv(os.path.join(out_dir, "ring.soft.pairs.tsv"), sep="\t")
    assert (sp["a"] == sp["b"]).any() and "null" in sp.columns
    stops(common + ["--out-dir", out_dir], "Give at least one region")
    stops(common + ["--box", "all=0,0,400,300", "--radius", "20", "--out-dir", out_dir], "not among the radii")
    stops(common + ["--box", "all=0,0,400,300", "--labels", "9", "--out-dir", out_dir], "outside 0 to 3")
    stops(common + ["--box", "all=0,0,400,300", "--radii", "x", "--out-dir", out_dir], "not a number")
    stops(common + ["--box", "empty=5000,5000,5200,5200", "--out-dir", out_dir], "no molecule inside the regions")


def main():
    try:
        for fn in (check_counts, check_null, check_area):
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
        tabs = check_regions()
        print("  ok: regions")
        check_panel(tabs[True][1])
        print("  ok: panel")
        check_calls(tabs[True][0], tabs[False][0])
        print("  ok: calls")
        check_script()
        print("  ok: script")
        assert "scipy" not in sys.modules, "coloc must run without scipy"
        print("  ok: no scipy")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_coloc.py (8 checks)")


if __name__ == "__main__":
    main()
