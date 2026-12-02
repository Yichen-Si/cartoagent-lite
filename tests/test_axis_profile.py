#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (axis_profile.py). Transform: author. Offline: a made-up
#   molecule table and a stand-in for punkst (tests/regions_toy.py). The long tests of the profile tables are in
#   seqscope/cartoagent (tests/test_profile.py), which runs them on this file.
"""cartoagent_lite.axis_profile: the projection, the outlines, the sums, the zones, the table helpers and the script.

  - project: s and d on a known axis, the sign (d > 0 left of the travel direction), the flat ends
  - band_rings: the outline holds exactly the points the projection keeps (straight, bent, one-sided, a zone that
    starts on a bent vertex, a zone that ends just before an inner bend)
  - profile_table / summary_table / genes_table: the sums against a count by hand
  - aggregate_profile: label groups summed, fractions taken again
  - the script on a toy Dataset: files, a figure without caption text, settings, zone files, stops
  - no scipy is imported on the way

Run: python3 tests/test_axis_profile.py   (needs numpy, pandas and matplotlib; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import json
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
    print("SKIP tests/test_axis_profile.py (numpy, pandas or matplotlib not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import axis_profile as AP  # noqa: E402
from cartoagent_lite import composition as C  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = tempfile.mkdtemp(prefix="axis-profile-test-")


def check_project():
    ax = AP.Axis([[0, 0], [100, 0]])
    s, d, ok = ax.project([50, 50, -5, 120], [10, -10, 0, 0])
    assert np.allclose(s[:2], 50) and d[0] == 10 and d[1] == -10, (s, d)
    assert ok.tolist() == [True, True, False, False], "beyond an end: dropped (flat ends)"
    bent = AP.Axis([[0, 0], [100, 0], [100, 100]])
    s, d, ok = bent.project([110, 90], [-10, 10])      # outside the corner (round), inside it (nearer segment)
    assert np.isclose(s[0], 100) and np.isclose(d[0], -np.hypot(10, 10)) and ok.all()
    assert np.isclose(d[1], 10) and np.isclose(s[1], 90)
    try:
        AP.Axis([[1, 1], [1, 1]])
        raise AssertionError("an axis with no length must stop")
    except AP.AxisProfileError as e:
        assert "no length" in str(e)


def _agree(ax, dmin, dmax, s0, s1, n=40000):
    rings = ax.band_rings(dmin, dmax, s0, s1)
    x0, y0, x1, y1 = R.rings_bounds(rings)
    rng = np.random.default_rng(3)
    x, y = rng.uniform(x0 - 20, x1 + 20, n), rng.uniform(y0 - 20, y1 + 20, n)
    s, d, ok = ax.project(x, y)
    want = ok & (s >= s0) & ((s < s1) | (s1 >= ax.length)) & (d >= dmin) & (d <= dmax)
    got = R.inside_rings(rings, x, y)
    return (want != got).sum() / max(want.sum(), 1)


def check_rings():
    zig = AP.Axis([[0, 0], [100, 0], [150, 80], [300, 60], [320, 200]])
    cases = [(-50, 50, 0, zig.length), (-30, 80, 0, zig.length / 3), (-30, 80, zig.cum[1], zig.length),
             (10, 60, zig.cum[2], zig.cum[3]), (-60, -5, 50, 200), (-50, 50, zig.cum[2] - 5, zig.cum[3] + 3),
             (-30, 80, zig.length / 3, 2 * zig.length / 3)]
    for dmin, dmax, s0, s1 in cases:
        share = _agree(zig, dmin, dmax, s0, s1)
        assert share < 0.004, (dmin, dmax, s0, s1, share)      # only the polygon steps of the round corners
    right = AP.Axis([[0, 0], [200, 0], [200, 200]])
    assert _agree(right, -30, 80, 400 / 3, 800 / 3) < 0.004    # both ends cut by the bisector of the bend
    straight = AP.Axis([[0, 0], [100, 0]]).band_rings(-10, 25, 20, 70)[0]
    assert len(straight) == 5 and np.isclose(R.rings_area([straight]), 50 * 35), straight


def _toy_table():
    rng = np.random.default_rng(5)
    n = 4000
    x, y = rng.uniform(0, 100, n), rng.uniform(-30, 30, n)
    k1 = np.where(x < 50, 0, 1)
    return pd.DataFrame({"x": x, "y": y, "gene": np.where(k1 == 0, "A", "B"), "count": 1,
                         "m_K1": k1, "m_P1": 0.75, "m_K2": 1 - k1, "m_P2": 0.25, "m_K3": -1, "m_P3": 0.0})


def check_sums():
    df = _toy_table()
    ax = AP.Axis([[0, 0], [100, 0]])
    g, counts = AP.select(df, ax, -20, 20, masks=[("m", {0, 1})])
    assert counts["in_band"] == int((np.abs(df.y) <= 20).sum()) and len(g) == counts["in_band"]
    lay = C.Layer("m", 2, {0: "left", 1: "right"}, {0: "#ff0000", 1: "#0000ff"})
    edges = AP.bin_edges(ax.length, 25)
    prof = AP.profile_table(g, [lay], edges, identity={"sample": "s", "dataset": "d"})
    assert list(prof.columns) == AP.PROFILE_COLS + AP.PROFILE_EXTRA and len(prof) == 4 * 2
    b0 = prof[(prof.bin == 0) & (prof.K == 0)].iloc[0]
    assert np.isclose(b0.fraction, 0.75) and b0["name"] == "left" and b0.n_molecules == b0.bin_molecules
    hard = AP.profile_table(g, [lay], edges, hard=True)
    assert np.isclose(hard[(hard.bin == 3) & (hard.K == 1)].fraction.iloc[0], 1.0)
    summ = AP.summary_table(g, ["m"], prof, peak_min_count=1)
    r1 = summ[summ.K == 1].iloc[0]
    assert 50 <= r1.s_q50 <= 100 and r1.peak_fraction_s > 50 and np.isclose(summ.share.sum(), 1.0)
    genes = AP.genes_table(g, ["A"], edges)
    assert np.allclose(genes.per1k.iloc[:2], 1000) and np.allclose(genes.per1k.iloc[2:], 0)
    assert AP.weighted_quantiles([1, 2, 3, 4], [1, 1, 1, 1], (0.1, 0.5, 0.9)) == [1, 2, 4]
    rows = AP.zone_rows([("zone01", 0, 50, 2000.0)], g, -20, 20)
    assert rows[0]["n_molecules"] == int((g.s < 50).sum()) and rows[0]["area_um2"] == 2000.0
    two = AP.profile2d_table(g, [lay], edges, AP.depth_edges(-20, 20, 10))
    assert set(two.dbin) == {0, 1, 2, 3} and np.isclose(two.groupby(["bin", "dbin"]).fraction.sum(), 1).all()
    v = AP.display_values([1, 2, 3, 4], np.array([True, True, False, True]), 3)
    assert np.isnan(v[2]) and np.isclose(v[0], 1.5)
    assert AP.breaks_shown([0, 50, 100], 100) == [50]
    from cartoagent_lite import groups as G
    gfile = os.path.join(TMP, "groups.tsv")
    with open(gfile, "w") as fh:
        fh.write("group\tcolor\nboth\t#00aa00\n\nlayer\tlabel\tgroup\nm\t*\tboth\n")
    agg = AP.aggregate_profile(prof, G.load_groups(gfile))
    assert set(agg["name"]) == {"both"} and np.allclose(agg.fraction, 1.0) and set(agg.members) == {"0,1"}
    try:
        AP.aggregate_profile(agg, G.load_groups(gfile))
        raise AssertionError("a grouped table cannot be grouped again")
    except AP.AxisProfileError as e:
        assert "already grouped" in str(e)


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = AP.main(argv)
        except SystemExit as e:
            code = e.code
    return code, out.getvalue(), err.getvalue()


def stops(argv, words):
    code, _, err = run(argv)
    lines = [ln for ln in err.splitlines() if ln.startswith("error: ")]
    assert code == 2 and len(lines) == 1 and words in lines[0], (code, err)


def check_script():
    punkst = toy.stand_in(TMP)
    os.environ["FAKE_PUNKST_SOURCE"] = toy.write_molecules(os.path.join(TMP, "molecules.tsv"))
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    common = ["--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--models", "toyR", "--work", work, "--punkst", punkst]
    axis = os.path.join(TMP, "axis.geojson")
    with open(axis, "w") as fh:
        json.dump({"type": "Feature", "properties": {},
                   "geometry": {"type": "LineString", "coordinates": [[20, 110], [200, 110], [300, 200]]}}, fh)
    code, out, err = run(common + ["--axis-file", axis, "--band", "40", "--bin", "20", "--depth-bin", "20",
                                   "--genes", "G1a,G3a", "--zones", "0,100,end", "--smooth", "2", "--out-dir",
                                   out_dir])
    assert code == 0, err
    want = [f"axis.{e}" for e in ("profile.tsv", "profile.summary.tsv", "profile2d.tsv", "profile.genes.tsv",
                                  "profile.axis.geojson", "profile.band.geojson", "zones.rois.geojson",
                                  "zone01.geojson", "zone02.geojson", "zones.tsv", "profile.png", "profile.pdf",
                                  "profile.caption.md", "profile.genes.png", "profile.genes.pdf",
                                  "profile.genes.caption.md", "profile.settings.txt")]
    assert sorted(os.listdir(out_dir)) == sorted(want), os.listdir(out_dir)
    prof = pd.read_csv(os.path.join(out_dir, "axis.profile.tsv"), sep="\t")
    k1 = prof[(prof.K == 1) & (prof.s_mid < 100)]
    assert k1.fraction.max() > 0.5, "the patch of label 1 near the axis start shows up"
    zones = pd.read_csv(os.path.join(out_dir, "axis.zones.tsv"), sep="\t")
    assert zones.n_molecules.sum() == int(prof[prof.K == 0].bin_molecules.sum())
    z1 = json.load(open(os.path.join(out_dir, "axis.zone01.geojson")))
    assert z1["catalogId"] == "toy-regions" and z1["geometry"]["properties"]["s_end"] == 100
    settings = open(os.path.join(out_dir, "axis.profile.settings.txt")).read()
    for words in ("band: d from -40 to 40", "bin: 20 µm; depth bin: 20 µm", "zones: 0,100,", "figure: value "
                  "fraction; smooth 2 bins"):
        assert words in settings, words
    cap = open(os.path.join(out_dir, "axis.profile.caption.md")).read()
    assert "rolling mean over 2 bins" in cap and "one observation" in cap and "draft names" in cap
    pdf = open(os.path.join(out_dir, "axis.profile.pdf"), "rb").read()
    assert b"rolling mean" not in pdf and b"draft" not in pdf, "no caption text inside the figure"
    # a mask, top labels, no figure; the stops
    code, out, err = run(common + ["--axis", "20,110,380,110", "--mask", "toyR:0,1", "--hard", "--no-plot",
                                   "--name", "masked", "--out-dir", out_dir])
    assert code == 0 and "mask toyR:0,1" in out, err
    stops(common + ["--axis", "20,110", "--out-dir", out_dir], "--axis needs X0,Y0,X1,Y1")
    stops(common + ["--axis", "20,110,380,110", "--depth-range", "5,-5", "--out-dir", out_dir], "DMIN must be < DMAX")
    stops(common + ["--axis", "20,110,380,110", "--zones", "0,900", "--out-dir", out_dir], "the axis length")
    stops(common + ["--axis", "5000,5000,5200,5000", "--out-dir", out_dir], "no molecule inside the regions")
    stops(common + ["--axis-file", os.path.join(TMP, "nothing.geojson"), "--out-dir", out_dir], "axis file not found")


def main():
    try:
        for fn in (check_project, check_rings, check_sums, check_script):
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
        assert "scipy" not in sys.modules, "axis_profile must run without scipy"
        print("  ok: no scipy")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_axis_profile.py (5 checks)")


if __name__ == "__main__":
    main()
