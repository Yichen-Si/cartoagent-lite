#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). Transform: author. Offline: a made-up
#   molecule table and a stand-in for punkst (tests/regions_toy.py).
"""cartoagent_lite.regions: the numpy smoothing and labelling against scipy (when scipy is there; against a direct
computation always), two regions found on a made-up table and numbered by score, what each filter drops, the numpy
outline as a simple closed ring that punkst's ring check accepts after the nudge, the written files read back by
bookmark_file, the module imported with scipy and shapely blocked, and the script end to end with its Bookmark
settings and its stops.

Run: python3 tests/test_regions.py   (needs numpy, pandas and matplotlib)
"""

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import bookmark_file as bf  # noqa: E402
from cartoagent_lite import region_counts as rc  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = tempfile.mkdtemp(prefix="regions-test-")
SCRIPT = os.path.join(REPO_ROOT, "cartoagent_lite", "regions.py")
MOL = toy.write_molecules(os.path.join(TMP, "molecules.tsv"))
PUNKST = toy.stand_in(TMP)
HAVE_SCIPY = importlib.util.find_spec("scipy") is not None


def table():
    cols = ["x", "y", "count"] + [f"{toy.DECODE}_{c}{i}" for c in "KP" for i in (1, 2, 3)]
    return rc.read_export(MOL, cols)


DF = table()
BOUNDS = (0.0, 0.0, 400.0, 300.0)


INDEX = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")   # a made-up CartoStore index


def run(argv, env=None):
    e = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", FAKE_PUNKST_SOURCE=MOL, CARTOAGENT_LITE_INDEX=INDEX)
    e.update(env or {})
    return subprocess.run([sys.executable, SCRIPT] + argv, capture_output=True, text=True, env=e)


def detect_args(out, *extra):
    return ["detect", "--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--model", "toyR", "--out-dir", out,
            "--work", os.path.join(out, "work"), "--punkst", PUNKST, "--name", "hot", *extra]


# ---------------------------------------------------------------- 1. smoothing and labelling

def brute_gaussian(a, sigma, truncate=4.0):
    r = int(truncate * sigma + 0.5)
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma) ** 2)
    k /= k.sum()
    k2 = np.outer(k, k)
    p = np.pad(a, r)
    out = np.zeros_like(a, dtype=float)
    for dj in range(2 * r + 1):
        for di in range(2 * r + 1):
            out += k2[dj, di] * p[dj:dj + a.shape[0], di:di + a.shape[1]]
    return out


def check_smoothing():
    rng = np.random.default_rng(3)
    for shape, s in (((40, 30), 3.0), ((7, 50), 2.5), ((5, 4), 3.0)):    # arrays shorter than the kernel too
        a = rng.poisson(2.0, shape).astype(float)
        mine = R._gaussian(a, s)
        assert mine.shape == a.shape
        assert np.abs(mine - brute_gaussian(a, s)).max() < 1e-9
        if HAVE_SCIPY:
            from scipy import ndimage
            assert np.abs(mine - ndimage.gaussian_filter(a, s, mode="constant")).max() < 1e-9


def check_labelling():
    m = np.zeros((9, 12), dtype=bool)
    m[1:3, 1:3] = True
    m[3, 3] = True             # diagonal neighbour: same component (8-connected)
    m[6:8, 8:11] = True
    m[0, 11] = True
    lab, n = R._label8(m)
    assert n == 3 and lab[0, 11] == 1 and lab[1, 1] == lab[3, 3] == 2 and lab[6, 8] == 3, (n, lab)   # raster order
    rng = np.random.default_rng(5)
    for _ in range(5):
        r = rng.uniform(size=(30, 25)) < 0.35
        lab, n = R._label8(r)
        if HAVE_SCIPY:
            from scipy import ndimage
            ref, nr = ndimage.label(r, structure=np.ones((3, 3), dtype=int))
            assert n == nr and np.array_equal(lab, ref)
        else:
            assert set(np.unique(lab[r])) == set(range(1, n + 1)) and not lab[~r].any()


# ---------------------------------------------------------------- 2. detection and its filters

def detect(**kw):
    kw = dict(dict(shape="blob", bounds=BOUNDS, prefix="hot"), **kw)
    return R.detect(DF, toy.DECODE, [1, 3], **kw)


def check_two_regions():
    tab, rois, maps, g, par = detect()
    assert len(rois) == 2, tab
    assert list(tab["roi_id"]) == ["hot_01", "hot_02"] and tab["score"].is_monotonic_decreasing
    centres = sorted((round(cx), round(cy)) for cx, cy in zip(tab["cx"], tab["cy"]))
    assert abs(centres[0][0] - 110) < 6 and abs(centres[0][1] - 110) < 6, centres
    assert abs(centres[1][0] - 290) < 6 and abs(centres[1][1] - 200) < 6, centres
    big = tab.loc[tab["cx"] < 200].iloc[0]
    assert 40 < big["radius"] < 65, big["radius"]      # the patch (r 40) widened by the smoothing (sigma 12)
    assert list(tab.columns) == R.TABLE_COLS
    assert par["n_components"] == 2 and par["dropped"] == {"radius": 0, "mass": 0, "centre": 0}
    assert set(tab["factors"]) == {"1,3"}
    # circles find the same two
    tc, rc_, *_ = detect(shape="circle", min_radius=20)
    assert len(rc_) == 2 and set(tc["kind"]) == {"circle"}


def check_filters():
    tab, rois, *_ = detect()
    small = tab.loc[tab["cx"] > 200].iloc[0]
    _, r, _, _, par = detect(min_mass=small["target_mass"] + 1)
    assert len(r) == 1 and par["dropped"]["mass"] == 1
    _, r, _, _, par = detect(min_radius=small["radius"] + 1)
    assert len(r) == 1 and par["dropped"]["radius"] == 1
    _, r, _, _, par = detect(max_radius=small["radius"] + 1)
    assert len(r) == 1 and par["dropped"]["radius"] == 1
    _, r, _, _, par = detect(centre_box=(0, 0, 200, 300))
    assert len(r) == 1 and par["dropped"]["centre"] == 1
    _, r, *_ = detect(min_frac=0.99)
    assert len(r) == 0
    _, r, _, _, par = detect(pad=8.0)
    padded = sorted(r, key=lambda x: R.rings_area(x.geom))
    _, r0, *_ = detect()
    plain = sorted(r0, key=lambda x: R.rings_area(x.geom))
    assert R.rings_area(padded[-1].geom) > R.rings_area(plain[-1].geom)
    # values not given take the starting values of the shape
    assert par["sigma"] == R.SHAPE_DEFAULTS["blob"]["sigma"] and par["pad"] == 8.0
    try:
        detect(shape="star")
    except R.RegionsError as e:
        assert "unknown ROI shape" in str(e)
    else:
        raise AssertionError("an unknown shape must stop")


def check_outline_and_ring_check():
    _, rois, *_ = detect()
    for r in rois:
        (ring,) = R.rings_of(r.geom)
        assert np.array_equal(ring[0], ring[-1]) and len(ring) >= 8
        assert R.ring_simple(ring)
        safe = R.tool_rings(r.geom, r.name)
        assert R.punkst_ok_rings(safe)
        assert np.abs(np.round(safe[0], 4) - safe[0]).max() == 0
        moved = np.abs(safe[0][:-1] - np.round(ring[:-1], 4)).max()
        assert moved <= 0.2 * 60 + 1e-9
    # a ring traced on a grid with a vertex punkst refuses (a start on another edge's line) is nudged
    grid_ring = np.array([[0, 0], [4, 0], [4, 4], [8, 4], [8, 8], [0, 8], [0, 0]], float)
    bad = np.array([[0, 0], [10, 0], [10, 10], [5, 0.0], [0, 10], [0, 0]], float)   # touches its own edge
    assert R.ring_simple(grid_ring) and not R.ring_simple(bad)
    assert R.punkst_ok_rings([grid_ring]) or R.punkst_ok_rings(R.punkst_safe_rings([grid_ring]))


def check_written_files():
    tab, rois, *_ = detect()
    out = os.path.join(TMP, "written", "hot")
    paths = R.write_detect_outputs(out, tab, rois, "#FF8800", "toy-regions", 18)
    assert [os.path.basename(p) for p in paths] == ["hot.rois.tsv", "hot.rois.geojson", "hot.hot_01.geojson",
                                                    "hot.hot_02.geojson"]
    back = bf.read_rois(["hot.rois.geojson"], os.path.dirname(out))
    assert [r.title for r in back] == ["hot_01", "hot_02"] and all(r.color == "#FF8800" for r in back)
    one = bf.read_rois(["hot.hot_01.geojson"], os.path.dirname(out))[0]
    doc = json.load(open(f"{out}.hot_01.geojson"))
    assert doc["catalogId"] == "toy-regions" and doc["zoomLevel"] == 18 and doc["title"] == "hot_01"
    assert doc["geometry"]["properties"]["factors"] == "1,3"
    assert one.coordinates == back[0].coordinates
    for r, b in zip(rois, back):
        assert np.allclose(np.asarray(b.coordinates[0][0]), R.rings_of(r.geom)[0])
    t = pd.read_csv(f"{out}.rois.tsv", sep="\t")
    assert list(t.columns) == R.TABLE_COLS and len(t) == 2
    # the same inputs give the same bytes
    out2 = os.path.join(TMP, "written2", "hot")
    tab2, rois2, *_ = detect()
    R.write_detect_outputs(out2, tab2, rois2, "#FF8800", "toy-regions", 18)
    for name in ("hot.rois.geojson", "hot.hot_02.geojson", "hot.rois.tsv"):
        assert open(os.path.join(os.path.dirname(out), name), "rb").read() == \
            open(os.path.join(os.path.dirname(out2), name), "rb").read(), name


def check_rings_of_shapes():
    gj = {"type": "MultiPolygon", "coordinates": [[[[0, 0], [1, 0], [1, 1], [0, 0]], [[0.2, 0.1], [0.3, 0.1],
                                                                                    [0.3, 0.2], [0.2, 0.1]]]]}
    (ring,) = R.rings_of(gj)
    assert ring.shape == (4, 2)

    class Geo:
        __geo_interface__ = {"type": "Polygon", "coordinates": [[(0, 0), (2, 0), (2, 2)]]}
    (ring,) = R.rings_of(Geo())
    assert ring.shape == (4, 2) and np.array_equal(ring[0], ring[-1])
    assert R.catalog_zoom({"assets": {"sge": {"zoomLevel": 17}}}) == 17
    assert R.roi_zoom({"assets": {}}) == 18 and R.roi_zoom(None, zoom=15) == 15


def check_bookmark_settings():
    cat = bf.load_catalog(toy.ADDR, bf.folder_fetcher(toy.TOY, bf.parse_address(toy.ADDR).https_folder))
    text = R.bookmark_settings(toy.ADDR, "toyR", "hot.rois.geojson", "Toy hot spots", "Two regions: detected.", cat)
    st = bf.normalize_settings(__import__("cartoagent_lite.miniyaml", fromlist=["load"]).load(text))
    kinds = [(x["kind"], x["id"]) for x in st["layers"]]
    assert kinds == [("background", "sge"), ("factor", "toyR")], kinds
    assert "variant: dark" in text and "mode: raster" in text and "fit: rois" in text


def check_no_scipy_no_shapely():
    code = (
        "import sys, importlib.abc\n"
        "class Block(importlib.abc.MetaPathFinder):\n"
        "    def find_spec(self, name, path=None, target=None):\n"
        "        if name.split('.')[0] in ('scipy', 'shapely'):\n"
        "            raise ImportError('blocked: ' + name)\n"
        "sys.meta_path.insert(0, Block())\n"
        f"sys.path.insert(0, {REPO_ROOT!r}); sys.path.insert(0, {TESTS_DIR!r})\n"
        "from cartoagent_lite import regions as R, region_counts as rc, punkst_run, dotplot\n"
        "import regions_toy as toy\n"
        f"df = rc.read_export({MOL!r}, ['x', 'y', 'count'] + [f'toyR-pixel_{{c}}{{i}}' for c in 'KP' for i in (1, 2, 3)])\n"
        "tab, rois, *_ = R.detect(df, 'toyR-pixel', [1, 3], shape='blob', bounds=(0, 0, 400, 300))\n"
        "R.write_detect_outputs(sys.argv[1], tab, rois)\n"
        "img = R.compose_highlight(__import__('numpy').zeros((30, 40, 3), 'uint8'), __import__('numpy').zeros((30, 40, 3), 'uint8'))\n"
        "R.render_overview(img, (0, 0, 400, 300), 10, rois, sys.argv[1] + '.png', 'toy')\n"
        "assert not any(m.split('.')[0] in ('scipy', 'shapely') for m in sys.modules)\n"
        "print(len(rois))\n")
    r = subprocess.run([sys.executable, "-c", code, os.path.join(TMP, "blocked", "hot")], capture_output=True,
                       text=True)
    assert r.returncode == 0 and r.stdout.strip() == "2", r.stderr[-2000:]


# ---------------------------------------------------------------- 3. the script

def check_script():
    out = os.path.join(TMP, "script")
    log = os.path.join(TMP, "punkst.log")
    r = run(detect_args(out, "--factors", "1,3", "--bookmark"), env={"FAKE_PUNKST_LOG": log})
    assert r.returncode == 0, r.stderr[-3000:]
    for words in ("factors: 1 TCell, 3 BCell (draft names", "values: shape blob, grid 4.0, sigma 12.0, min-frac 0.3",
                  "starting values of the blob shape (not given): sigma, min-frac", "hot_01  blob",
                  "2 ROI(s) on toy-regions toyR"):
        assert words in r.stdout, (words, r.stdout)
    for f in ("hot.rois.geojson", "hot.hot_01.geojson", "hot.hot_02.geojson", "hot.rois.tsv", "hot.overview.png",
              "hot.detect.txt", "hot.bookmark.yaml"):
        assert os.path.isfile(os.path.join(out, f)), f
    words = open(os.path.join(out, "hot.detect.txt")).read()
    assert "not a value tuned on this Dataset" in words and "dropped: 0 by radius" in words
    assert "detected from the factor map, not drawn by hand" in words
    calls = open(log).read().splitlines()
    assert calls[0].startswith("export-pmtiles --in https://example-bucket.s3.amazonaws.com/toy-regions/"
                               "genes_all.pmtiles --tile-size 500 --out "), calls[0]
    assert sum(c.startswith("draw-pixel-factors") for c in calls) == 2
    assert "--result-set 0" in calls[1]
    # the molecule table is deleted, the grid kept
    w = os.path.join(out, "work")
    assert os.path.isfile(os.path.join(w, "hot.grid.npz"))
    assert not [f for f in os.listdir(os.path.join(w, "molecules", "toy-regions", "all")) if f.endswith(".tsv")]
    # the Bookmark settings write a Bookmark file that matches its settings
    bm = os.path.join(out, "hot.bookmark.yaml")
    rw = subprocess.run([sys.executable, os.path.join(REPO_ROOT, "cartoagent_lite", "bookmark_file.py"), "write", bm,
                         "--catalog-dir", toy.TOY], capture_output=True, text=True)
    assert rw.returncode == 0, rw.stderr
    rcheck = subprocess.run([sys.executable, os.path.join(REPO_ROOT, "cartoagent_lite", "bookmark_file.py"), "check",
                             bm.replace(".yaml", ".json"), "--settings", bm, "--catalog-dir", toy.TOY],
                            capture_output=True, text=True)
    assert rcheck.returncode == 0 and "The Bookmark matches the analysis." in rcheck.stdout, rcheck.stdout
    # --box: the asked box plus a margin is read, regions whose centre is outside are dropped
    out2 = os.path.join(TMP, "script-box")
    r = run(detect_args(out2, "--factors", "1,3", "--box", "0,0,200,300", "--keep-molecules"))
    assert r.returncode == 0 and "1 ROI(s)" in r.stdout and "with centre outside the bbox" in r.stdout, r.stdout
    assert [f for f in os.listdir(os.path.join(out2, "work", "molecules", "toy-regions")) if f.startswith("box_")]
    # --marker-genes picks the factors from the model table
    out3 = os.path.join(TMP, "script-genes")
    r = run(detect_args(out3, "--marker-genes", "G1a,G3a"))
    assert r.returncode == 0, r.stderr
    assert "factors picked by the marker genes G1a, G3a" in r.stdout and os.path.isfile(
        os.path.join(out3, "hot.factors.tsv"))
    # a run with fewer regions removes the one-region files an earlier run of the same name left
    old_file = os.path.join(out3, "hot.hot_07.geojson")
    other = os.path.join(out3, "mine.hot_07.geojson")
    for f in (old_file, other):
        with open(f, "w") as fh:
            fh.write("{}")
    r = run(detect_args(out3, "--factors", "1,3"))
    assert r.returncode == 0 and "removed 1 one-region file(s) of an earlier run" in r.stdout, r.stdout
    assert not os.path.exists(old_file) and os.path.isfile(other) and os.path.isfile(
        os.path.join(out3, "hot.hot_01.geojson"))


def check_factors_list_and_stops():
    r = run(detect_args(os.path.join(TMP, "list"), "--factors-list"))
    assert r.returncode == 0 and "1\tTCell\tG1a, G1b" in r.stdout and "draft names" in r.stdout, r.stdout
    r = run(detect_args(os.path.join(TMP, "stop1")))
    assert r.returncode == 2 and "Give the factors that make up the regions with --factors" in r.stderr, r.stderr
    r = run(detect_args(os.path.join(TMP, "stop2"), "--factors", "1,9"))
    assert r.returncode == 2 and "are not labels of this model" in r.stderr, r.stderr
    r = run(detect_args(os.path.join(TMP, "stop3"), "--factors", "1", "--box", "5,5,1,1"))
    assert r.returncode == 2 and "min < max" in r.stderr, r.stderr
    r = run(["detect", "--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--model", "nope", "--factors", "1"])
    assert r.returncode == 2 and "has no factor layer 'nope'" in r.stderr, r.stderr
    # a CartoStore id in place of the address: one line says what it became; an unknown id is one sentence
    by_id = detect_args(os.path.join(TMP, "list-id"), "--factors-list")
    by_id[by_id.index(toy.ADDR)] = "toy-regions"
    r = run(by_id)
    assert r.returncode == 0 and r.stdout.startswith(f"dataset toy-regions = {toy.ADDR}\n"), r.stdout + r.stderr
    assert "1\tTCell\tG1a, G1b" in r.stdout
    by_id[by_id.index("toy-regions")] = "toy-region"
    r = run(by_id)
    assert r.returncode == 2 and r.stderr.startswith(
        "error: 'toy-region' is not a Catalog address, a name in data/catalogs.json or a CartoStore id (close: "
        "toy-regions") and r.stderr.count("\n") == 1, r.stderr
    argv = detect_args(os.path.join(TMP, "stop4"), "--factors", "1")
    argv[argv.index(PUNKST)] = os.path.join(TMP, "no-such-punkst")
    r = run(argv)
    assert r.returncode == 2 and "is not an executable file" in r.stderr, r.stderr
    # a label column punkst left empty is a stop
    empty = os.path.join(TMP, "unlabelled.tsv")
    with open(MOL) as src, open(empty, "w") as dst:
        for i, line in enumerate(src):
            parts = line.rstrip("\n").split("\t")
            dst.write("\t".join(parts if i == 0 else parts[:5] + [""] * 6) + "\n")
    r = run(detect_args(os.path.join(TMP, "stop5"), "--factors", "1"), env={"FAKE_PUNKST_SOURCE": empty})
    assert r.returncode == 2 and "have no label of the model" in r.stderr, r.stderr


CHECKS = [check_smoothing, check_labelling, check_two_regions, check_filters, check_outline_and_ring_check,
          check_written_files, check_rings_of_shapes, check_bookmark_settings, check_no_scipy_no_shapely,
          check_script, check_factors_list_and_stops]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_regions.py ({len(CHECKS)} checks; scipy {'compared' if HAVE_SCIPY else 'absent'})")


if __name__ == "__main__":
    main()
