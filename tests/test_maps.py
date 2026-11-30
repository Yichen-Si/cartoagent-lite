#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (map drawing in lite, stage 1). Transform: author. Offline:
#   the toy Catalog folder and the stand-in for punkst of tests/regions_toy.py; no network.
"""cartoagent_lite.maps: the pixel grid (a box widened outward to the scale grid, the box as given kept), the
default scale from a molecule density, both punkst argument lists against fixed lists, fit_image, the scale-bar
length and the default round length, the outline pixels, the legend rows, the sidecar keys, and the script run on
the toy Catalog with a stand-in for punkst: a factor map of a box, one map per region of an ROI file, chosen factors
with the others in one colour, a gene map, the files written, the shared molecule table, and the refusals (no
region, a whole Sample, too many genes, a gene not on the panel, a punkst that is too old).

Run: python3 tests/test_maps.py
"""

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
from PIL import Image  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import maps as mp  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = tempfile.mkdtemp(prefix="maps-test-")
SCRIPT = os.path.join(REPO_ROOT, "cartoagent_lite", "maps.py")
MOL = toy.write_molecules(os.path.join(TMP, "molecules.tsv"))
PUNKST = toy.stand_in(TMP)
LOG = os.path.join(TMP, "punkst.log")


def catalog_folder():
    """The toy Catalog folder with a gene count table added (a gene map checks the genes against it) and a
    molecule count in metainfo.yaml (the default scale reads it)."""
    d = os.path.join(TMP, "catalog")
    shutil.copytree(toy.TOY, d)
    with open(os.path.join(d, "catalog.yaml")) as fh:
        text = fh.read()
    assert "    all: genes_all.pmtiles\n" in text
    with open(os.path.join(d, "catalog.yaml"), "w") as fh:
        fh.write(text.replace("    all: genes_all.pmtiles\n",
                              "    all: genes_all.pmtiles\n    counts: genes_bin_counts.json\n"))
    with open(os.path.join(d, "genes_bin_counts.json"), "w") as fh:
        json.dump([{"gene": g, "bin": 1, "count": 10} for g in ("G0a", "G0b", "G1a", "G1b", "G2a", "G3a", "GX")], fh)
    with open(os.path.join(d, "metainfo.yaml"), "a") as fh:
        fh.write("N:\n  n_genes: 7\n  n_count: 30000.0\n")       # 30000 / (400 x 300) = 0.25 per µm²: 1 µm/px
    return d


CATALOG = catalog_folder()


def run(argv, env=None):
    e = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", FAKE_PUNKST_SOURCE=MOL, FAKE_PUNKST_LOG=LOG)
    e.update(env or {})
    return subprocess.run([sys.executable, SCRIPT] + argv, capture_output=True, text=True, env=e)


def base(out, *extra):
    return ["--dataset", toy.ADDR, "--catalog-dir", CATALOG, "--out-dir", out, "--work", os.path.join(TMP, "work"),
            "--punkst", PUNKST, *extra]


def raises(fn, words):
    try:
        fn()
    except mp.MapsError as e:
        assert words in str(e), (words, str(e))
        return str(e)
    raise AssertionError(f"no MapsError ({words})")


def stops(r, words):
    assert r.returncode == 2, (r.returncode, r.stdout, r.stderr)
    err = [ln for ln in r.stderr.splitlines() if ln.startswith("error: ")]
    assert len(err) == 1 and words in err[0], (words, r.stderr)
    assert "Traceback" not in r.stderr, r.stderr
    return err[0]


# ---------------------------------------------------------------- 1. the pixel grid

def check_frame():
    f = mp.make_frame((1261.79, 1433.76, 1431.83, 1596.60), pad=30)
    assert f.bounds == (1231.5, 1403.5, 1462.0, 1627.0) and f.size == (461, 447) and f.scale == 0.5, f
    f = mp.make_frame((0.2, 0.2, 10.1, 5.0), scale=2)
    assert f.bounds == (0.0, 0.0, 12.0, 6.0) and f.size == (6, 3), f
    assert mp.make_frame((4.7, 6.3, 1835.1, 7951.8)).scale == 1.0, "a whole Sample: at most 16 Mpx"
    assert mp.make_frame((0, 0, 100, 100), scale=0.25).size == (400, 400)
    raises(lambda: mp.make_frame((0, 0, 0.4, 10), scale=0.5), "image would be 1x20 px; check --box/--scale")
    raises(lambda: mp.make_frame((0, 0, 10, 10), scale=0), "--scale must be > 0")
    raises(lambda: mp.make_frame((5, 0, 5, 10)), "empty box")
    # a box on the grid is drawn exactly; one off the grid is widened, keeps the box given and says so
    said = []
    on = mp.box_frame((900, 4000, 1100, 4200), scale=1, note=lambda fmt, *a: said.append(fmt % a))
    assert on.given is None and not said and "bbox_given" not in on.describe()
    off = mp.box_frame((900.3, 4000.2, 1100.7, 4200.1), scale=2, note=lambda fmt, *a: said.append(fmt % a))
    assert off.bounds == (900.0, 4000.0, 1102.0, 4202.0) and off.size == (101, 101), off
    assert off.describe() == {"bounds": [900.0, 4000.0, 1102.0, 4202.0], "scale": 2.0, "size": [101, 101],
                              "bbox_given": [900.3, 4000.2, 1100.7, 4200.1], "bbox_snapped": True}
    assert len(said) == 1 and "was widened to the --scale 2 grid" in said[0], said
    assert mp.box_frame((10, 10, 20, 20), scale=1, pad=5).bounds == (5.0, 5.0, 25.0, 25.0)
    assert f.punkst_args() == ["--xmin", "0.000000", "--xmax", "12.000000", "--ymin", "0.000000", "--ymax",
                               "6.000000", "--scale", "2"]
    x, y = f.to_px([0, 12], [0, 6])
    assert x.tolist() == [0.0, 6.0] and y.tolist() == [0.0, 3.0]
    # a class given by the caller is the one made (cartoagent's Frame adds to this one)

    class Mine(mp.Frame):
        BOX_OPTION = "--bbox"
    assert type(mp.make_frame((0, 0, 10, 10), scale=1, frame=Mine)) is Mine
    raises(lambda: mp.box_frame((0, 0, 0.4, 10), scale=0.5, frame=Mine), "check --bbox/--scale")


def check_scale():
    assert mp.density_scale(0.225) == 1.0 and mp.density_scale(None) == 0.5 and mp.density_scale(0) == 0.5
    assert mp.density_scale(1.0) == 0.5 and mp.density_scale(0.06) == 2.0 and mp.density_scale(1e-6) == 2.0
    assert mp.metainfo_count("size:\n  xmin: '0'\nN:\n  n_genes: 377\n  n_count: 3266118.0\nfactors:\n") == 3266118.0
    assert mp.metainfo_count("size:\n  xmin: '0'\n") is None
    assert mp.metainfo_count("N:\n  n_genes: 3\nother:\n  n_count: 5\n") is None, "only the N block is read"
    fr = mp.make_frame((0, 0, 200, 200), scale=1)
    assert mp.nice_scalebar(fr) == 50.0
    assert mp.nice_scalebar(mp.make_frame((0, 0, 270, 265), scale=1)) == 50.0
    assert mp.nice_scalebar(mp.make_frame((0, 0, 2000, 900), scale=2)) == 500.0
    assert mp.nice_scalebar(mp.make_frame((0, 0, 90, 90), scale=0.5)) == 20.0
    assert mp.parse_box("900,4000,1100,4200") == (900.0, 4000.0, 1100.0, 4200.0)
    assert mp.parse_box("900 4000 1100 4200") == (900.0, 4000.0, 1100.0, 4200.0)
    for bad in ("1,2,3", "5,0,1,9", "a,b,c,d"):
        raises(lambda: mp.parse_box(bad), "--box must be XMIN,YMIN,XMAX,YMAX")


# ---------------------------------------------------------------- 2. the punkst argument lists

def check_argument_lists():
    fr = mp.make_frame((865, 3965, 1135, 4230), scale=1)
    box = ["--xmin", "865.000000", "--xmax", "1135.000000", "--ymin", "3965.000000", "--ymax", "4230.000000",
           "--scale", "1"]
    assert mp.draw_factors_args(fr, "o.png", prefix="w/genes_all", result_set=2, in_color="c.tsv") == [
        "draw-pixel-factors", "--in", "w/genes_all", "--filter", "--result-set", 2, "--suppress-kp-warnings",
        "--in-color", "c.tsv", *box, "--out", "o.png"]
    assert mp.draw_factors_args(fr, "o.png", prefix="w/genes_all", result_set=0, channels=([13, 5], ["#ff0000",
                                "00ff00"]), top_only=True) == [
        "draw-pixel-factors", "--in", "w/genes_all", "--filter", "--result-set", 0, "--suppress-kp-warnings",
        "--channel-list", 13, 5, "--color-list", "ff0000", "00ff00", "--top-only", *box, "--out", "o.png"]
    assert mp.draw_factors_args(fr, "o.png", prefix="run/s.m_pixel", binary=True, in_color="c.tsv", top_only=True,
                                island_smooth=2, fill_empty_islands=True, min_prob=0.3) == [
        "draw-pixel-factors", "--in", "run/s.m_pixel", "--binary", "--filter", "--in-color", "c.tsv", "--top-only",
        "--island-smooth", 2, "--fill-empty-islands", "--min-prob", 0.3, *box, "--out", "o.png"]
    assert mp.draw_factors_args(fr, "o.png", in_data="kp.tsv", in_color="c.tsv") == [
        "draw-pixel-factors", "--in-data", "kp.tsv", "--suppress-kp-warnings", "--in-color", "c.tsv", *box, "--out",
        "o.png"]
    assert mp.draw_genes_args(fr, "g.png", "w/genes_all.tsv", "w/genes_all.index", (0, 1, 2, 3), ["PTPRC", "CD3E"],
                              ["#E69F00", "#56B4E9"]) == [
        "draw-pixel-features", "--in-tsv", "w/genes_all.tsv", "--in-index", "w/genes_all.index", "--icol-x", 0,
        "--icol-y", 1, "--icol-feature", 2, "--icol-val", 3, "--feature-list", "PTPRC", "CD3E", "--color-list",
        "E69F00", "56B4E9", *box, "--threads", 8, "--out", "g.png"]
    assert mp.draw_genes_args(fr, "g.png", "t.tsv", "t.index", (0, 1, 2, 3), ["A"], ["#010203"], threads=2,
                              density_background=True, background_max=0.25, density_quantile=0.99)[14:] == [
        "A", "--color-list", "010203", "--density-background", "--background-max", 0.25,
        "--density-adjust-quantile", 0.99, *box, "--threads", 2, "--out", "g.png"]


# ---------------------------------------------------------------- 3. images

def check_fit_image():
    f = mp.Frame(0, 0, 10, 5, 1)
    p = os.path.join(TMP, "fit.png")
    arr = np.zeros((4, 12, 3), dtype=np.uint8)
    arr[..., 0] = 200
    Image.fromarray(arr).save(p)
    said = []
    assert mp.fit_image(p, f, note=lambda fmt, *a: said.append(fmt % a)) == (12, 4)
    got = np.asarray(Image.open(p))
    assert got.shape == (5, 10, 3) and (got[:4, :, 0] == 200).all() and (got[4] == 0).all(), got.shape
    assert said == ["fit.png: 12x4 -> 10x5"], said
    assert mp.fit_image(p, f) == (10, 5)


def check_overlays():
    fr = mp.make_frame((0, 0, 100, 60), scale=0.5)
    p = os.path.join(TMP, "overlay.png")
    Image.new("RGB", fr.size, (0, 0, 0)).save(p)
    ring = np.array([[20, 10], [80, 10], [80, 50], [20, 50], [20, 10]], float)
    mp.add_outline(p, [("#ff0000", [ring])], fr, width=2)
    a = np.asarray(Image.open(p))
    assert tuple(a[20, 100]) == (255, 0, 0) and tuple(a[60, 40]) == (255, 0, 0), "on the outline"
    assert tuple(a[60, 100]) == (0, 0, 0) and tuple(a[5, 5]) == (0, 0, 0), "inside and outside stay as they were"
    mp.add_outline(p, [((0, 255, 0), [ring[:-1]])], fr, width=1)      # an (r, g, b) colour; an open ring is closed
    a = np.asarray(Image.open(p))
    assert tuple(a[60, 40]) == (0, 255, 0) and tuple(a[20, 100]) == (0, 255, 0)
    # the scale bar: exactly um / scale pixels wide, at the bottom right
    Image.new("RGB", fr.size, (0, 0, 0)).save(p)
    assert mp.add_scalebar(p, fr, 25, label=False) == 50.0
    a = np.asarray(Image.open(p))
    white = (a == 255).all(axis=2)
    rows = np.flatnonzero(white.any(axis=1))
    assert white[rows[0]].sum() == 50 and white.sum() == 50 * len(rows), (white.sum(), len(rows))
    assert rows[-1] == 120 - max(4, round(120 * 0.04)), rows
    assert mp.scalebar_units(200, 3) == 600 and mp.scalebar_units(200) == 200
    assert mp.expansion_note(3) == "expansion-corrected (3x)" and mp.expansion_note(1) == ""
    assert mp.scalebar_label_px((2000, 2000)) == round(2000 / 22) and mp.scalebar_label_px((100, 60)) == 10
    assert abs(mp.scalebar_label_pt(mp.scalebar_label_px((2000, 1200), 7, 35), 2000, 35) - 7) < 0.001
    raises(lambda: mp.scalebar_label_px((100, 100), 7, None), "needs both")
    said = []
    mp.add_scalebar(p, fr, 95, label=True, note=lambda fmt, *a: said.append(fmt % a))
    assert len(said) == 1 and "wider than the image" in said[0], said
    raises(lambda: mp.add_outline(p, [("#12", [ring])], fr), "not a hex color")


def check_legend_and_sidecar():
    rows = mp.legend_rows("out/x.model.png", "model", [0, 3], ["Tubule", "BCell"], ["#666666", "#ff00ff"])
    assert rows == [{"image": "x.model.png", "layer": "model", "K": 0, "name": "Tubule", "color": "#666666"},
                    {"image": "x.model.png", "layer": "model", "K": 3, "name": "BCell", "color": "#ff00ff"}]
    fr = mp.make_frame((865, 3965, 1135, 4230), scale=1)
    p = os.path.join(TMP, "side.png")
    Image.new("RGB", fr.size).save(p)
    path = mp.write_sidecar(p, fr, {"kind": "factors", "layer": "model", "pixel_mode": "blend",
                                    "scalebar": {"tissue_um": 100.0, "units": 100.0}})
    assert path == p + ".json"
    text = open(path).read()
    d = json.loads(text)
    assert list(d) == ["image", "um_per_px", "bounds", "size", "orient", "kind", "layer", "pixel_mode", "scalebar"]
    assert list(d["orient"]) == ["spec", "name", "flip_y", "rotate_cw_deg", "exact", "rotate_smooth", "bounds",
                                 "um_per_px", "raw_size", "size", "axes", "um_to_px", "px_to_um", "pixel_convention"]
    assert d["image"] == "side.png" and d["um_per_px"] == 1.0 and d["size"] == [270, 265]
    assert d["bounds"] == [865.0, 3965.0, 1135.0, 4230.0] == d["orient"]["bounds"]
    assert d["orient"]["um_to_px"] == [[1.0, 0.0, -865.0], [0.0, 1.0, -3965.0]]
    assert d["orient"]["px_to_um"] == [[1.0, 0.0, 865.0], [0.0, 1.0, 3965.0]]
    assert d["orient"]["axes"] == {"right": "+x", "down": "+y"} and d["orient"]["spec"] == "raw"
    assert text.startswith('{\n "image": "side.png",\n "um_per_px": 1.0,\n') and text.endswith("}\n")
    half = mp.placement(mp.make_frame((10, 20, 30, 40), scale=0.5))
    assert half["um_to_px"] == [[2.0, 0.0, -20.0], [0.0, 2.0, -40.0]], half
    assert half["px_to_um"] == [[0.5, 0.0, 10.0], [0.0, 0.5, 20.0]] and half["raw_size"] == [40, 40], half


# ---------------------------------------------------------------- 4. the script

def roi_file(name, boxes):
    rois = [R.Roi(title, [np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]], float)],
                  {"color": "#ffcc00"}) for title, (x0, y0, x1, y1) in boxes]
    path = os.path.join(TMP, name)
    R.write_roi_collection(path, rois)
    return path


def punkst_lines():
    with open(LOG) as fh:
        return fh.read().splitlines()


def check_factor_map_of_a_box():
    out = os.path.join(TMP, "out1")
    open(LOG, "w").close()
    r = run(["factors", *base(out, "--model", "toyR", "--box", "60,60,160,160", "--name", "box")])
    assert r.returncode == 0, r.stderr
    files = sorted(os.listdir(out))
    assert files == ["box.factors.legend.tsv", "box.toyR.figure.png", "box.toyR.png", "box.toyR.png.json"], files
    assert "scale: 1 µm per pixel" in r.stdout and "frame: x 60..160, y 60..160 µm, 100 x 100 px" in r.stdout
    assert "draft names" in r.stdout, r.stdout
    assert Image.open(os.path.join(out, "box.toyR.png")).size == (100, 100)
    d = json.load(open(os.path.join(out, "box.toyR.png.json")))
    assert d["bounds"] == [60.0, 60.0, 160.0, 160.0] and d["kind"] == "factors" and d["layer"] == "toyR"
    assert d["pixel_mode"] == "blend" and d["scalebar"] == {"tissue_um": 20.0, "units": 20.0}, d
    legend = open(os.path.join(out, "box.factors.legend.tsv")).read().splitlines()
    assert legend[0] == "image\tlayer\tK\tname\tcolor" and len(legend) == 5, legend
    assert legend[2] == "box.toyR.png\ttoyR\t1\tTCell\t#ffff00", legend
    lines = punkst_lines()
    work = os.path.join(TMP, "work")
    mol = os.path.join(work, "molecules", "toy-regions", "box_60_60_160_160", "genes_all")
    assert lines[0].startswith("export-pmtiles --in https://example-bucket.s3.amazonaws.com/toy-regions/"
                               "genes_all.pmtiles --tile-size 500 --out " + mol + " --xmin 60.0"), lines[0]
    assert lines[1] == ("draw-pixel-factors --in " + mol + " --filter --result-set 0 --suppress-kp-warnings "
                        "--in-color " + os.path.join(work, "maps", "box.toyR.colors.tsv") + " --xmin 60.000000 "
                        "--xmax 160.000000 --ymin 60.000000 --ymax 160.000000 --scale 1 --out "
                        + os.path.join(out, "box.toyR.png")), lines[1]
    assert len(lines) == 2
    assert open(os.path.join(work, "maps", "box.toyR.colors.tsv")).read().splitlines()[1] == "102\t102\t102\t#666666\t0"
    # the scale bar is drawn (white pixels on the stand-in's grey map); --no-scalebar leaves the map as punkst drew it
    a = np.asarray(Image.open(os.path.join(out, "box.toyR.png")))
    assert (a == 255).all(axis=2).sum() >= 20 * 2
    # a second map of the same box does not read the molecules again
    open(LOG, "w").close()
    r = run(["factors", *base(out, "--model", "toyR", "--box", "60,60,160,160", "--name", "f1", "--factors", "1",
                             "--others", "#404040", "--top-only", "--no-scalebar")])
    assert r.returncode == 0, r.stderr
    assert "(read earlier)" in r.stdout
    lines = punkst_lines()
    assert len(lines) == 1 and lines[0].startswith("draw-pixel-factors") and " --top-only " in lines[0], lines
    cmap = open(os.path.join(work, "maps", "f1.toyR.colors.tsv")).read().splitlines()
    assert cmap[1:] == ["64\t64\t64\t#404040\t0", "255\t255\t0\t#ffff00\t1", "64\t64\t64\t#404040\t2",
                        "64\t64\t64\t#404040\t3"], cmap
    d = json.load(open(os.path.join(out, "f1.toyR.png.json")))
    assert d["pixel_mode"] == "top" and "scalebar" not in d, d
    a = np.asarray(Image.open(os.path.join(out, "f1.toyR.png")))
    assert set(map(tuple, a.reshape(-1, 3).tolist())) == {(90, 90, 90)}, "no overlay without a region and a bar"
    assert open(os.path.join(out, "f1.factors.legend.tsv")).read().splitlines()[1:] == [
        "f1.toyR.png\ttoyR\t1\tTCell\t#ffff00"]
    # chosen factors alone: only they are drawn, in the colours given
    open(LOG, "w").close()
    r = run(["factors", *base(out, "--model", "toyR", "--box", "60,60,160,160", "--name", "f2", "--factors", "3,1",
                             "--colors", "#ff0000,#00ff00")])
    assert r.returncode == 0, r.stderr
    assert " --channel-list 3 1 --color-list ff0000 00ff00 " in punkst_lines()[0], punkst_lines()
    assert open(os.path.join(out, "f2.factors.legend.tsv")).read().splitlines()[1:] == [
        "f2.toyR.png\ttoyR\t3\tBCell\t#ff0000", "f2.toyR.png\ttoyR\t1\tTCell\t#00ff00"]


def check_regions_and_genes():
    out = os.path.join(TMP, "out2")
    two = roi_file("two.geojson", [("hot 1", (60, 60, 160, 160)), ("hot/2", (250, 160, 330, 240))])
    r = run(["factors", *base(out, "--model", "toyR", "--roi", two, "--name", "r", "--pad", "10", "--outline",
                             "roi")])
    assert r.returncode == 0, r.stderr
    files = sorted(os.listdir(out))
    assert files == ["r.factors.legend.tsv", "r.hot_1.toyR.figure.png", "r.hot_1.toyR.png", "r.hot_1.toyR.png.json",
                     "r.hot_2.toyR.figure.png", "r.hot_2.toyR.png", "r.hot_2.toyR.png.json"], files
    d = json.load(open(os.path.join(out, "r.hot_2.toyR.png.json")))
    assert d["bounds"] == [240.0, 150.0, 340.0, 250.0] and d["size"] == [100, 100], d
    a = np.asarray(Image.open(os.path.join(out, "r.hot_2.toyR.png")))
    assert tuple(a[10, 50]) == (255, 204, 0) and tuple(a[50, 10]) == (255, 204, 0), "the outline, the ROI's colour"
    assert tuple(a[50, 50]) == (90, 90, 90)
    assert len(open(os.path.join(out, "r.factors.legend.tsv")).read().splitlines()) == 1 + 2 * 4
    # one region, with the default padding of 40 µm and a white outline
    one = roi_file("one.geojson", [("hot 1", (60, 60, 160, 160))])
    r = run(["factors", *base(out, "--model", "toyR", "--roi", one, "--name", "one")])
    assert r.returncode == 0, r.stderr
    d = json.load(open(os.path.join(out, "one.toyR.png.json")))
    assert d["bounds"] == [20.0, 20.0, 200.0, 200.0], d
    a = np.asarray(Image.open(os.path.join(out, "one.toyR.png")))
    assert tuple(a[40, 100]) == (255, 255, 255)
    # a box with an ROI file: one map of the box, the regions only outlined
    r = run(["factors", *base(out, "--model", "toyR", "--box", "0,0,400,300", "--roi", two, "--name", "both",
                             "--scale", "2", "--no-outline", "--scalebar", "100")])
    assert r.returncode == 0, r.stderr
    d = json.load(open(os.path.join(out, "both.toyR.png.json")))
    assert d["size"] == [200, 150] and d["um_per_px"] == 2.0 and d["scalebar"]["tissue_um"] == 100.0, d
    # genes
    open(LOG, "w").close()
    r = run(["genes", *base(out, "--genes", "G1a,G3a", "--box", "60,60,160,160", "--density-background", "--name",
                           "g")])
    assert r.returncode == 0, r.stderr
    line = punkst_lines()[-1]
    mol = os.path.join(TMP, "work", "molecules", "toy-regions", "box_60_60_160_160", "genes_all")
    assert line == (f"draw-pixel-features --in-tsv {mol}.tsv --in-index {mol}.index --icol-x 0 --icol-y 1 "
                    "--icol-feature 2 --icol-val 3 --feature-list G1a G3a --color-list E69F00 56B4E9 "
                    "--density-background --xmin 60.000000 --xmax 160.000000 --ymin 60.000000 --ymax 160.000000 "
                    "--scale 1 --threads 8 --out " + os.path.join(out, "g.genes.png")), line
    assert open(os.path.join(out, "g.genes.legend.tsv")).read().splitlines() == [
        "image\tlayer\tK\tname\tcolor", "g.genes.png\tgenes\t0\tG1a\t#E69F00", "g.genes.png\tgenes\t1\tG3a\t#56B4E9"]
    d = json.load(open(os.path.join(out, "g.genes.png.json")))
    assert d["kind"] == "genes" and d["layer"] is None and "pixel_mode" not in d, d
    assert os.path.getsize(os.path.join(out, "g.genes.figure.png")) > 1000
    assert not [f for f in os.listdir(out) if f.endswith((".colors.tsv", ".index"))], "working files stay in --work"


def check_refusals():
    out = os.path.join(TMP, "out3")
    stops(run(["factors", *base(out, "--model", "toyR")]), "This script does not draw a whole Sample.")
    stops(run(["genes", *base(out, "--genes", "G1a,G1b,G2a,G3a,G0a", "--box", "0,0,50,50")]),
          "a gene map shows at most 4")
    stops(run(["genes", *base(out, "--genes", "G1a,G9z", "--box", "0,0,50,50")]),
          "Gene G9z is not on the panel of this Dataset")
    stops(run(["factors", *base(out, "--model", "toyR", "--box", "0,0,50")]), "--box must be XMIN,YMIN,XMAX,YMAX")
    stops(run(["factors", *base(out, "--model", "toyR", "--box", "0,0,50,50", "--factors", "9")]),
          "are not labels of this model")
    stops(run(["factors", *base(out, "--model", "toyR", "--box", "0,0,50,50", "--others", "#404040")]),
          "go with --factors")
    stops(run(["factors", *base(out, "--model", "toyR", "--box", "0,0,50,50", "--scale", "0")]), "--scale must be > 0")
    stops(run(["factors", *base(out, "--model", "toyR", "--roi", os.path.join(TMP, "none.geojson"))]),
          "was not found")
    msg = stops(run(["genes", *base(out, "--genes", "G1a", "--box", "0,0,50,50")],
                    env={"FAKE_PUNKST_LACKS": "draw-pixel-features"}), "is too old: it has no draw-pixel-features")
    assert "Set CARTOAGENT_PUNKST to a newer one." in msg, msg
    assert not os.path.exists(out) or not os.listdir(out), "a refused run writes no result"
    r = subprocess.run([sys.executable, SCRIPT, "genes", "--help"], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert r.returncode == 0 and "--density-background" in r.stdout and "CARTOAGENT_PUNKST" in r.stdout


CHECKS = [check_frame, check_scale, check_argument_lists, check_fit_image, check_overlays,
          check_legend_and_sidecar, check_factor_map_of_a_box, check_regions_and_genes, check_refusals]


def main():
    try:
        for fn in CHECKS:
            said = fn()
            print(said or f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_maps.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
