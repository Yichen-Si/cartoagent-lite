#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (several layers in one picture). Transform: author. Offline:
#   the toy Catalog folder and the stand-in for punkst of tests/regions_toy.py, image and cell tiles written by
#   tests/pmtiles_toy.py; no network and no punkst.
"""cartoagent_lite.overlay: the layer texts and their stops, the auto rules (scale, factor pixel, brightness,
opacity, line and dot styles, gene colours, a factor colour moved away from a stain), the pixel functions on small
made-up arrays (over, stamp, enlarge, see_through, adjust, nearest_labels), hexagons filled with their top factor
and cells filled with their cluster (no punkst), the view of a Bookmark settings file and of a Bookmark file
(--from), and the script on the toy Catalog with a
stand-in for punkst: an image with cell boundaries (no punkst at all), an image under factors and under named
factors (the punkst argument lists and colour tables), genes, the ready-made factor picture, a solid picture, an
ROI outline, auto off, the five files written, and the stops.

Run: python3 tests/test_overlay.py
"""

import io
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

import pmtiles_toy as tiles  # noqa: E402
import regions_toy as toy  # noqa: E402
from cartoagent_lite import maps as mp  # noqa: E402
from cartoagent_lite import overlay as ov  # noqa: E402

TMP = tempfile.mkdtemp(prefix="overlay-test-")
SCRIPT = os.path.join(REPO_ROOT, "cartoagent_lite", "overlay.py")
MOL = toy.write_molecules(os.path.join(TMP, "molecules.tsv"))
PUNKST = toy.stand_in(TMP)
LOG = os.path.join(TMP, "punkst.log")
Z, TX, TY = 18, 131072, 131071       # the tile that covers x 0..152.9 µm, y 0..152.9 µm
BLUE = (15, 115, 230)


def png(a):
    buf = io.BytesIO()
    Image.fromarray(a).save(buf, format="PNG")
    return buf.getvalue()


def catalog_folder():
    """The toy Catalog folder with a stain (dapi, tiles with transparency), a solid picture (hne), a ready-made
    factor picture, cell boundaries, a gene table and a molecule count."""
    d = os.path.join(TMP, "catalog")
    shutil.copytree(toy.TOY, d)
    with open(os.path.join(d, "catalog.yaml")) as fh:
        text = fh.read()
    for old, new in (("    all: genes_all.pmtiles\n", "    all: genes_all.pmtiles\n    counts: genes_bin_counts.json\n"),
                     ("      raster: toyR-pixel-raster.pmtiles\n",
                      "      raster: toyR-pixel-raster.pmtiles\n      boundaries: toy-boundaries.pmtiles\n"),
                     ("  basemap:\n", "  basemap:\n    dapi: dapi.pmtiles\n    hne: hne.pmtiles\n")):
        assert old in text, old
        text = text.replace(old, new)
    with open(os.path.join(d, "catalog.yaml"), "w") as fh:
        fh.write(text)
    with open(os.path.join(d, "genes_bin_counts.json"), "w") as fh:
        json.dump([{"gene": g, "bin": 1, "count": 10} for g in ("G0a", "G0b", "G1a", "G1b", "G2a", "G3a", "GX")], fh)
    with open(os.path.join(d, "metainfo.yaml"), "a") as fh:
        fh.write("N:\n  n_genes: 7\n  n_count: 30000.0\n")       # 0.25 molecules per µm²: punkst draws at 1 µm
    stain = np.zeros((256, 256, 4), np.uint8)                    # a blue nucleus in the north-west of the tile
    stain[20:120, 20:120] = BLUE + (255,)
    tiles.write_archive(os.path.join(d, "dapi.pmtiles"), {(Z, TX, TY): png(stain)}, tile_type=2, metadata={})
    solid = np.full((256, 256, 3), (230, 120, 180), np.uint8)    # pink tissue, no transparency
    tiles.write_archive(os.path.join(d, "hne.pmtiles"), {(Z, TX, TY): png(solid)}, tile_type=2, metadata={})
    ready = np.zeros((256, 256, 3), np.uint8)
    ready[:, :128], ready[:, 128:] = (255, 255, 0), (0, 128, 255)     # factor 1 west, factor 2 east
    tiles.write_archive(os.path.join(d, "toyR-pixel-raster.pmtiles"), {(Z, TX, TY): png(ready)}, tile_type=2,
                        metadata={})
    cells = tiles.vector_tile([{"name": "cells", "features": [
        {"id": i, "attrs": {"cell_id": f"c{i}", "topK": k},
         "rings": [[(u, v), (u + 600, v), (u + 600, v + 600), (u, v + 600)]]}
        for i, (u, v, k) in enumerate([(700, 1000, "1"), (1500, 1000, "1"), (700, 1800, "3")])]}])
    tiles.write_archive(os.path.join(d, "toy-boundaries.pmtiles"), {(Z, TX, TY): cells},
                        metadata={"vector_layers": [{"id": "cells", "fields": {"cell_id": "String", "topK": "String"}}]})
    # two hexagons (squares here): top factor 1 in the west, top factor 2 in the east, stored as two pieces
    hexes = tiles.vector_tile([{"name": "hex", "features": [
        {"id": i, "attrs": {"lon": 30.0 + i, "lat": 100.0, "topK": k, "topP": 0.9, str(k): 0.9},
         "rings": [[(u, 1000), (u + w, 1000), (u + w, 1600), (u, 1600)]]}
        for i, u, w, k in [(1, 700, 600, 1), (2, 1500, 300, 2), (2, 1800, 300, 2)]]}])
    tiles.write_archive(os.path.join(d, "toyR.pmtiles"), {(Z, TX, TY): hexes},
                        metadata={"vector_layers": [{"id": "hex", "fields": {k: "Number" for k in
                                                                              ("lon", "lat", "topK", "topP", "1", "2")}}]})
    return d


CATALOG = catalog_folder()
BOX = "20,20,120,120"


def run(argv, env=None):
    e = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", FAKE_PUNKST_SOURCE=MOL, FAKE_PUNKST_LOG=LOG)
    e.update(env or {})
    return subprocess.run([sys.executable, SCRIPT] + argv, capture_output=True, text=True, env=e)


def stack(out, name, *layers, extra=()):
    argv = ["--dataset", toy.ADDR, "--catalog-dir", CATALOG, "--out-dir", out, "--work", os.path.join(TMP, "work"),
            "--punkst", PUNKST, "--name", name, *extra]
    if "--roi" not in extra and "--box" not in extra:
        argv += ["--box", BOX]
    for layer in layers:
        argv += ["--layer", layer]
    open(LOG, "w").close()
    return run(argv)


def punkst_lines():
    with open(LOG) as fh:
        return [ln.rstrip("\n") for ln in fh if ln.strip()]


def raises(fn, words):
    try:
        fn()
    except ov.OverlayError as e:
        assert words in str(e) and "\n" not in str(e), (words, str(e))
        return str(e)
    raise AssertionError(f"no OverlayError ({words})")


def stops(r, words):
    assert r.returncode == 2, (r.returncode, r.stdout, r.stderr)
    err = [ln for ln in r.stderr.splitlines() if ln.startswith("error: ")]
    assert len(err) == 1 and words in err[0], (words, r.stderr)
    assert "Traceback" not in r.stderr, r.stderr
    return err[0]


def files(out, name):
    return {k: os.path.join(out, f"{name}.overlay.{k}") for k in ("png", "png.json", "figure.png", "legend.tsv",
                                                                   "caption.md")}


# ---------------------------------------------------------------- 1. layer texts

def check_layer_texts():
    s = ov.parse_layer("dapi")
    assert s == {"text": "dapi", "kind": "image", "what": "dapi", "set": {}}, s
    assert ov.parse_layer("H&E,opacity=0.5")["what"] == "hne"
    s = ov.parse_layer("dapi,brightness=2,contrast=1.2,hue=-30,opacity=0.7")
    assert s["set"] == {"brightness": 2.0, "contrast": 1.2, "hue": -30.0, "opacity": 0.7}, s
    s = ov.parse_layer("factors:t12-f48,only=13+17+13,colors=red+00ff00,mute=#333,pixel=0.5,source=ready")
    assert s["kind"] == "factors" and s["what"] == "t12-f48", s
    assert s["set"] == {"only": [13, 17], "colors": ["#ff0000", "#00ff00"], "mute": "#333333", "pixel": 0.5,
                        "source": "ready"}, s
    s = ov.parse_layer("genes:PTPRC+CD3E+PTPRC,size=3,colors=yellow")
    assert s["what"] == ["PTPRC", "CD3E"] and s["set"] == {"size": 3.0, "colors": ["#ffff00"]}, s
    assert len(ov.parse_layer("genes:" + "+".join(f"G{i}" for i in range(30)))["what"]) == 30, "any number of genes"
    assert ov.parse_layer("cells,color=black,width=2")["set"] == {"color": "#000000", "width": 2.0}
    assert ov.parse_layer("cells:xeniumranger")["what"] == "xeniumranger"
    assert ov.parse_layer("roi:a.geojson,color=white") == {"text": "roi:a.geojson,color=white", "kind": "roi",
                                                            "what": "a.geojson", "set": {"color": "#ffffff"}}
    raises(lambda: ov.parse_layer("factors"), "A factor layer names its model")
    raises(lambda: ov.parse_layer("genes:"), "A gene layer names its genes")
    raises(lambda: ov.parse_layer("dapi,size=2"), "'size=2' is not a setting of the layer 'dapi'; its settings are "
           "opacity=, brightness=, contrast=, hue=, variant=.")
    raises(lambda: ov.parse_layer("cells,opacity=2"), "opacity=2 of a --layer must be a number from 0 to 1.")
    raises(lambda: ov.parse_layer("cells,color=nocolour"), "'nocolour' is not a colour")
    raises(lambda: ov.parse_layer("factors:m,only=a+b"), "must be factor numbers joined by +")
    raises(lambda: ov.parse_layer("factors:m,source=file"), "source= is punkst")
    raises(lambda: ov.parse_layer(""), "A --layer is empty")


# ---------------------------------------------------------------- 2. the auto rules

def check_auto_rules():
    assert ov.choose_scale(200) == 0.25 and ov.choose_scale(400) == 0.25 and ov.choose_scale(800) == 0.5
    assert ov.choose_scale(1000) == 1.0 and ov.choose_scale(5000) == 4.0
    assert ov.choose_scale(200, finest=1.0) == 1.0, "factors alone: no finer than punkst draws"
    # a factor pixel: the density scale, finer for a small region, never finer than the grid
    assert ov.factor_pixel(0.25, 200, 1.0) == 4 and ov.factor_pixel(0.25, 100, 1.0) == 2
    assert ov.factor_pixel(0.25, 40, 1.0) == 1 and ov.factor_pixel(1.0, 1000, 1.0) == 1
    assert ov.factor_pixel(0.25, 300, 0.5) == 2
    # brightness: only a dim stain with enough signal is raised
    assert ov.auto_brightness(np.full(100, 0.8), 0.3)[0] == 1.0
    g, why = ov.auto_brightness(np.full(100, 0.3), 0.3)
    assert g == 3.0 and "dim" in why, (g, why)
    assert ov.auto_brightness(np.full(100, 0.01), 0.3)[0] == 4.0, "never more than 4 times"
    assert ov.auto_brightness(np.full(100, 0.3), 0.01)[0] == 1.0, "too little signal: left alone"
    assert ov.auto_brightness([], 0.5)[0] == 1.0
    # opacity
    assert ov.auto_opacity("factors", None) == 1.0 and ov.auto_opacity("factors", "stain") == 0.6
    assert ov.auto_opacity("factors", "solid") == 0.5 and ov.auto_opacity("factors", "stain", named=True) == 0.85
    assert ov.auto_opacity("genes", "stain") == 1.0 and ov.auto_opacity("cells", "solid") == 0.9
    a = ov.see_through(np.array([1.0, 1.0, 0.0]), 0.6, np.array([1.0, 0.0, 1.0]))
    assert np.allclose(a, [0.6, 1.0, 0.0]), a
    # lines and dots
    assert ov.line_style(np.full(10, 0.02), 60) == ("#ffffff", 2.0)
    assert ov.line_style(np.full(10, 0.5), 20) == ("#000000", 1.0) and ov.line_style(np.full(9, 0.2), 20)[0] == "#ffffff"
    assert ov.line_style(np.full(10, 0.2), 20, light_ground=True)[0] == "#000000"
    assert ov.line_style(np.zeros(0), 0) == ("#ffffff", 1.0)
    assert ov.dot_radius(60, 800, 800, 0.25) == 4.0 and ov.dot_radius(60, 400, 400, 1.0) == 1.5
    assert ov.dot_radius(20000, 800, 800, 0.25) == 1.0, "a crowded gene gets small dots"
    # colours
    assert ov.distance("#0f73e6", "#0f73e6") == 0 and ov.distance("#000000", "#ffffff") > 99
    assert ov.pick_colours(2, [], ov.GENES_DARK) == ["#ffff00", "#ff00ff"]
    assert ov.pick_colours(2, ["#ffff00"], ov.GENES_DARK) == ["#ff00ff", "#00ff00"], "yellow is taken"
    many = ov.pick_colours(30, [], ov.GENES_DARK)
    assert len(many) == 30 and many[12] == many[0], "any number of genes: the list is gone through again"
    stain = [("dapi", "#0f73e6")]
    assert ov.clashes({2: "#0080ff", 1: "#ffff00"}, stain) == [(2, "dapi", round(ov.distance("#0080ff", "#0f73e6")))]
    new, changes = ov.fix_clashes({0: "#666666", 1: "#ffff00", 2: "#0080ff"}, [1, 2], stain)
    assert new[1] == "#ffff00" and new[0] == "#666666" and new[2] != "#0080ff", new
    assert ov.distance(new[2], "#0f73e6") >= ov.CLASH and changes == [(2, "#0080ff", new[2], "dapi")], changes
    new, changes = ov.fix_clashes({2: "#0080ff"}, [], stain)
    assert new == {2: "#0080ff"} and not changes, "a factor that is not checked keeps its colour"
    new, changes = ov.fix_clashes({5: "#808080"}, [5], [("grey stain", "#7a7a7a")])
    assert new[5] == "#808080" and changes[0][1] == changes[0][2], "a grey cannot be saved by its hue: said, not changed"


# ---------------------------------------------------------------- 3. pixels

def check_pixels():
    under = np.zeros((1, 2, 3), np.float32)
    layer = np.array([[[1, 0, 0, 1], [0, 1, 0, 0.5]]], np.float32)
    assert np.allclose(ov.over(under, layer), [[[1, 0, 0], [0, 0.5, 0]]])
    assert np.allclose(ov.over(under + 1, layer, 0.5), [[[1, 0.5, 0.5], [0.75, 1, 0.75]]])
    m = np.zeros((7, 7), bool)
    m[3, 3] = m[0, 0] = True
    assert ov.stamp(m, 1).sum() == 5 + 3 and ov.stamp(m, 1.5)[2:5, 2:5].all() and ov.stamp(m, 1.5).sum() == 9 + 4
    assert ov.stamp(m, 2)[3, 1] and not ov.stamp(m, 2)[1, 5]
    fr = mp.Frame(0, 0, 5, 3, 1)
    a = np.arange(6, dtype=np.uint8).reshape(2, 3, 1)
    e = ov.enlarge(a, 2, fr)
    assert e.shape == (3, 5, 1) and e[:, :, 0].tolist() == [[0, 0, 1, 1, 2], [0, 0, 1, 1, 2], [3, 3, 4, 4, 5]], e
    rgb = np.array([[[250, 250, 10], [0, 120, 250], [5, 5, 5]]], np.uint8)
    assert ov.nearest_labels(rgb, {0: "#666666", 1: "#ffff00", 2: "#0080ff"}).tolist() == [[1, 2, -1]]
    # a stain's strength is its alpha; a solid picture's is its colours
    st = np.array([[[0.1, 0.4, 0.9, 0.4]]], np.float32)
    assert np.allclose(ov.adjust(st, True, brightness=2), [[[0.1, 0.4, 0.9, 0.8]]])
    assert np.allclose(ov.adjust(st, False, brightness=2), [[[0.2, 0.8, 1.0, 0.4]]])
    assert np.allclose(ov.adjust(st, False, contrast=2), [[[0.0, 0.3, 1.0, 0.4]]])
    red = np.array([[[1.0, 0.0, 0.0, 1.0]]], np.float32)
    assert np.allclose(ov.adjust(red, True, hue=120), [[[0, 1, 0, 1]]], atol=1e-6)
    assert ov.stain_colour(np.array([[[0.06, 0.45, 0.9, 1.0], [0, 0, 0, 0]]], np.float32), True) == "#0f73e6"
    assert ov.stain_colour(np.array([[[1, 1, 1, 1], [0.9, 0.5, 0.7, 1]]], np.float32), False) == "#e680b2"
    # outlines: a square ring on a small grid
    fr = mp.Frame(0, 0, 20, 20, 1)
    a = ov.draw_lines(fr, [np.array([[5, 5], [15, 5], [15, 15], [5, 15]])], 1)
    assert a.shape == (20, 20) and a[5, 10] > 0.3 and a[10, 5] > 0.3 and a[10, 10] == 0 and a[1, 1] == 0


# ---------------------------------------------------------------- 4. an image with cell boundaries: no punkst

def check_image_and_cells():
    out = os.path.join(TMP, "out1")
    r = stack(out, "ic", "dapi", "cells")
    assert r.returncode == 0, r.stderr
    assert punkst_lines() == [], "an image and cell boundaries need no punkst"
    f = files(out, "ic")
    assert sorted(os.listdir(out)) == sorted(os.path.basename(p) for p in f.values()), os.listdir(out)
    assert "frame: x 20..120, y 20..120 µm, 400 x 400 px at 0.25 µm per pixel" in r.stdout, r.stdout
    a = np.asarray(Image.open(f["png"]))
    assert a.shape == (400, 400, 3)
    # the nucleus lies north-west in the tile: x 11.9..71.7, y 81.2..140.9 µm; row 0 of the picture is y = 20
    assert tuple(a[300, 100]) == BLUE and tuple(a[100, 100]) == (0, 0, 0) and tuple(a[300, 300]) == (0, 0, 0)
    d = json.load(open(f["png.json"]))
    assert d["kind"] == "overlay" and d["auto"] is True and d["um_per_px"] == 0.25 and d["stack"] == ["dapi", "cells"]
    assert d["bounds"] == [20.0, 20.0, 120.0, 120.0] and d["caption"] == "ic.overlay.caption.md"
    im, ce = d["layers"]
    assert im["form"] == "see-through stain" and im["colour_seen"] == "#0f73e6" and im["opacity"] == 1.0
    assert im["brightness"] == 1.0 and im["tiles"] == {"zoom": 18, "tiles": 1, "tile_px": 256}
    assert ce["cells"] == 3 and ce["entry"] == "toyR" and ce["color"] == "#ffffff" and ce["opacity"] == 0.9
    assert ce["width_px"] == 2.0, "cells 90 px wide: 2 px lines"
    # a cell boundary: unit 700..1300 of 4096 is x 26.1..48.5 µm; its west edge is column (26.1 - 20) / 0.25 = 24
    assert a[:, 24].max() > 200 and (a[:, 24] > 200).all(axis=1).sum() > 60, "a white vertical line"
    legend = open(f["legend.tsv"]).read().splitlines()
    assert legend == ["image\tlayer\tmark\tkey\tname\tcolor", "ic.overlay.png\tdapi\tswatch\t\tdapi (image)\t#0f73e6",
                      "ic.overlay.png\tcells\tline\t\tcell boundaries (3)\t#ffffff"], legend
    cap = open(f["caption.md"], encoding="utf-8").read()
    assert "Layers, bottom to top:" in cap and "1. `dapi`: the dapi image, a see-through stain" in cap
    assert "2. `cells`: 3 cell boundaries (toyR), #ffffff lines 2 px wide; opacity 0.9." in cap
    assert "0.25 µm per pixel" in cap and "The scale bar is 20 µm long." in cap and "auto mode" in cap, cap
    fig = Image.open(f["figure.png"])
    assert fig.height == 1200 and fig.width > 1200, "the picture enlarged 3 times, the legend beside it"
    # the stack itself carries no marks: the pixel under the figure's scale bar is as the layers left it
    assert tuple(a[380, 380]) == (0, 0, 0)
    # a solid picture: black lines, a white canvas, and only as the first layer
    r = stack(out, "hc", "hne", "cells")
    assert r.returncode == 0, r.stderr
    d = json.load(open(files(out, "hc")["png.json"]))
    assert d["canvas"] == "white" and d["layers"][0]["form"] == "solid picture" and d["layers"][1]["color"] == "#000000"
    assert tuple(np.asarray(Image.open(files(out, "hc")["png"]))[200, 200]) == (230, 120, 180)
    stops(stack(out, "x", "cells", "hne"), "hne is a solid picture (its tiles have no transparency), so it can only "
          "be the first --layer.")
    stops(stack(out, "x", "nuclei"), "This Dataset has no image 'nuclei'; its images are: dapi, hne, sge.")
    stops(stack(out, "x", "cells:other"), "The Catalog has no cell boundaries named 'other'; it has: toyR.")
    stops(stack(out, "x", "dapi", extra=["--box", "300,200,350,250"]), "No tile of dapi.pmtiles covers this box.")
    # auto off: fixed values, and the user's settings always win
    r = stack(out, "off", "dapi,brightness=0.5,opacity=0.9", "cells,color=red,width=3", extra=["--auto", "off"])
    assert r.returncode == 0, r.stderr
    d = json.load(open(files(out, "off")["png.json"]))
    assert d["auto"] is False and d["layers"][0]["brightness"] == 0.5 and d["layers"][0]["opacity"] == 0.9
    assert d["layers"][1]["color"] == "#ff0000" and d["layers"][1]["width_px"] == 3.0
    assert d["layers"][1]["opacity"] == 0.8 and "fixed defaults (auto off)" in open(files(out, "off")["caption.md"]).read()


# ---------------------------------------------------------------- 5. factors and genes through punkst

def check_factors_and_genes():
    out = os.path.join(TMP, "out2")
    work = os.path.join(TMP, "work")
    mol = os.path.join(work, "molecules", "toy-regions", "box_20_20_120_120", "genes_all")
    r = stack(out, "df", "dapi", "factors:toyR")
    assert r.returncode == 0, r.stderr
    lines = punkst_lines()
    assert len(lines) == 2 and lines[0].startswith("export-pmtiles --in https://example-bucket.s3.amazonaws.com/"
                                                  "toy-regions/genes_all.pmtiles"), lines
    d = json.load(open(files(out, "df")["png.json"]))
    fa = d["layers"][1]
    # 100 µm across: a factor pixel of 0.5 µm, two grid pixels
    assert fa["factor_pixel_um"] == 0.5 and fa["source"] == "punkst draw-pixel-factors" and fa["opacity"] == 0.6
    part = lines[1].split(" --in-color ")
    assert part[0] == "draw-pixel-factors --in " + mol + " --filter --result-set 0 --suppress-kp-warnings", lines[1]
    cmap, rest = part[1].split(" ", 1)
    assert rest.startswith("--xmin 20.000000 --xmax 120.000000 --ymin 20.000000 --ymax 120.000000 --scale 0.5 --out "
                           + os.path.join(work, "overlay", "toy-regions", "box_20_20_120_120_s0.25", "factors_toyR_"))
    # factor 2 (#0080ff) is close to the blue stain: auto draws it in another colour and says so
    table = open(cmap).read().splitlines()
    assert table[2] == "255\t255\t0\t#ffff00\t1" and not table[3].endswith("#0080ff\t2"), table
    assert fa["colours_changed"][0]["factor"] == 2 and fa["colours_changed"][0]["catalog"] == "#0080ff"
    cap = open(files(out, "df")["caption.md"], encoding="utf-8").read()
    assert "is drawn in " + fa["colours_changed"][0]["drawn"] + " instead of #0080ff, which is close to the colour "\
        "of dapi" in cap, cap
    assert "shows a mix of their colours" in cap and "draft names" in cap
    legend = open(files(out, "df")["legend.tsv"]).read()
    assert fa["colours_changed"][0]["drawn"] in legend and "#0080ff" not in legend, "the legend shows the colour used"
    # the stand-in draws grey everywhere: over the nucleus the factors are see-through, elsewhere solid
    a = np.asarray(Image.open(files(out, "df")["png"])).astype(int)
    assert tuple(a[100, 100]) == (90, 90, 90), a[100, 100]
    assert tuple(a[300, 100]) == tuple(round(0.6 * 90 + 0.4 * c) for c in BLUE), a[300, 100]
    # auto off: the Catalog's colour stays and the caption warns; a constant opacity
    r = stack(out, "dfo", "dapi", "factors:toyR", extra=["--auto", "off"])
    assert r.returncode == 0, r.stderr
    assert open(punkst_lines()[0].split(" --in-color ")[1].split(" ")[0]).read().splitlines()[3].endswith("#0080ff\t2")
    assert "Warning: the colour of factor 2" in open(files(out, "dfo")["caption.md"]).read()
    a = np.asarray(Image.open(files(out, "dfo")["png"])).astype(int)
    assert tuple(a[100, 100]) == (72, 72, 72), "0.8 of the grey over black"
    # named factors keep their colours, all others get the one muted colour
    r = stack(out, "only", "dapi", "factors:toyR,only=1+3,colors=#00ff00,mute=#303030,pixel=1")
    assert r.returncode == 0, r.stderr
    line = punkst_lines()[0]
    assert " --scale 1 " in line, line
    table = open(line.split(" --in-color ")[1].split(" ")[0]).read().splitlines()[1:]
    assert [t.split("\t")[3] for t in table] == ["#303030", "#00ff00", "#303030", "#ff00ff"], table
    legend = open(files(out, "only")["legend.tsv"]).read().splitlines()[2:]
    legend = [ln.split("\t", 3)[3] for ln in legend]
    assert [ln.split("\t") for ln in legend] == [["1", "1: TCell", "#00ff00"], ["3", "3: BCell", "#ff00ff"],
                                                     ["", "all other factors", "#303030"]], legend
    assert "Grey is every factor that was not named" in open(files(out, "only")["caption.md"]).read()
    stops(stack(out, "x", "factors:toyR,only=9"), "Model toyR has no factor 9; its factors are 0 to 3.")
    stops(stack(out, "x", "factors:nomodel"), "The Catalog has no factor layer 'nomodel'")
    # the ready-made picture: no punkst drawing; factor 1 west (yellow), factor 2 east
    r = stack(out, "ready", "factors:toyR,source=ready")
    assert r.returncode == 0, r.stderr
    assert punkst_lines() == [], "the ready-made picture is read from its tiles"
    a = np.asarray(Image.open(files(out, "ready")["png"]))
    assert a.shape[:2] == (100, 100), "factors alone: the grid punkst draws on, 1 µm per pixel here"
    assert tuple(a[50, 25]) == (255, 255, 0) and tuple(a[50, 75]) == (0, 128, 255)
    assert "ready-made factor picture is used (source=ready)" in open(files(out, "ready")["caption.md"]).read()
    # genes: one punkst run per gene, dots in colours that are not the stain's, the rarer gene on top
    r = stack(out, "g", "dapi", "cells", "genes:G1a+G3a")
    assert r.returncode == 0, r.stderr
    lines = punkst_lines()
    assert len(lines) == 2 and all(ln.startswith("draw-pixel-features --in-tsv " + mol + ".tsv --in-index " + mol
                                                 + ".index --icol-x 0 --icol-y 1 --icol-feature 2 --icol-val 3 "
                                                 "--feature-list ") for ln in lines), lines
    assert " --feature-list G1a --color-list ffffff --xmin 20.000000 " in lines[0] and " --scale 0.25 " in lines[0]
    assert " --feature-list G3a " in lines[1]
    d = json.load(open(files(out, "g")["png.json"]))
    assert d["layers"][2]["colours"] == {"G1a": "#ffff00", "G3a": "#ff00ff"} and d["layers"][2]["opacity"] == 1.0
    assert d["layers"][2]["dot_radius_px"] == 1.0, "the stand-in draws a block of 10,000 pixels: small dots"
    # any number of named genes is drawn
    r = stack(out, "g7", "genes:G0a+G0b+G1a+G1b+G2a+G3a+GX,size=1")
    assert r.returncode == 0 and len(punkst_lines()) == 7, r.stderr
    assert "7 genes are drawn" in open(files(out, "g7")["caption.md"]).read()
    stops(stack(out, "x", "genes:G1a+G9"), "Gene G9 is not on the panel of this Dataset")


# ---------------------------------------------------------------- 6. regions, and the stops of the script

def check_regions_and_stops():
    out = os.path.join(TMP, "out3")
    roi = os.path.join(TMP, "roi.geojson")
    with open(roi, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {"title": "patch", "color": "#00ff00"},
             "geometry": {"type": "Polygon", "coordinates": [[[40, 40], [100, 40], [100, 100], [40, 100], [40, 40]]]}}]},
            fh)
    r = stack(out, "r", "dapi", extra=["--roi", roi, "--pad", "20"])
    assert r.returncode == 0, r.stderr
    d = json.load(open(files(out, "r")["png.json"]))
    assert d["bounds"] == [20.0, 20.0, 120.0, 120.0] and d["stack"] == ["dapi", "roi"], d["stack"]
    assert d["layers"][1]["regions"] == ["patch"] and d["layers"][1]["colors"] == ["#00ff00"]
    a = np.asarray(Image.open(files(out, "r")["png"]))
    assert tuple(a[80, 200]) == (0, 255, 0), "the outline: y = 40 is row 80"
    stops(stack(out, "x", "dapi", "roi"), "The layer roi draws the regions of --roi FILE.geojson, and none was given")
    stops(run(["--dataset", toy.ADDR, "--catalog-dir", CATALOG, "--box", BOX]), "Give at least one --layer")
    stops(run(["--dataset", toy.ADDR, "--catalog-dir", CATALOG, "--layer", "dapi"]), "Give the region to draw")
    stops(stack(out, "x", "dapi,shine=2"), "'shine=2' is not a setting of the layer 'dapi'")
    assert not any(n.startswith("x.") for n in os.listdir(out)), "a refused run writes no result"
    r = subprocess.run([sys.executable, SCRIPT, "--help"], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert r.returncode == 0 and "--layer" in r.stdout and "--auto" in r.stdout and "CARTOAGENT_PUNKST" in r.stdout


# ---------------------------------------------------------------- 7. hexagons and filled cells: no punkst

def check_hexagons_and_filled_cells():
    out = os.path.join(TMP, "out4")
    s = ov.parse_layer("hexagons:m,only=1+2,edge=on,hide=3")
    assert s["kind"] == "hexagons" and s["set"] == {"only": [1, 2], "edge": "on", "hide": [3]}, s
    s = ov.parse_layer("cells:seg,fill=cluster,only=3,outline=white")
    assert s["what"] == "seg" and s["set"] == {"fill": "cluster", "only": [3], "outline": "#ffffff"}, s
    raises(lambda: ov.parse_layer("hexagons"), "A hexagon layer names its model")
    raises(lambda: ov.parse_layer("cells,only=3"), "only= of the layer cells needs fill=cluster.")
    raises(lambda: ov.parse_layer("cells,fill=gene"), "fill= is cluster")
    # the west hexagon is x 26.1..48.5, y 93.2..115.5 µm: rows 293..382, columns 24..114 of the picture
    r = stack(out, "h", "hexagons:toyR")
    assert r.returncode == 0, r.stderr
    assert punkst_lines() == [], "hexagons are read in Python"
    a = np.asarray(Image.open(files(out, "h")["png"]))
    assert tuple(a[330, 60]) == (255, 255, 0) and tuple(a[330, 180]) == (0, 128, 255), (a[330, 60], a[330, 180])
    assert tuple(a[330, 175]) == tuple(a[330, 200]) == (0, 128, 255), "both pieces of the east hexagon are filled"
    assert tuple(a[100, 100]) == (0, 0, 0)
    d = json.load(open(files(out, "h")["png.json"]))
    assert d["layers"][0]["hexagons"] == 2 and d["layers"][0]["file"] == "toyR.pmtiles", d["layers"][0]
    legend = [ln.split("\t")[3:] for ln in open(files(out, "h")["legend.tsv"]).read().splitlines()[1:]]
    assert sorted(legend) == [["1", "1: TCell", "#ffff00"], ["2", "2: Vessel", "#0080ff"]], legend
    assert "A hexagon shows its top factor only" in open(files(out, "h")["caption.md"], encoding="utf-8").read()
    r = stack(out, "ho", "hexagons:toyR,only=1,mute=#303030,edge=red")
    assert r.returncode == 0, r.stderr
    a = np.asarray(Image.open(files(out, "ho")["png"]))
    assert tuple(a[330, 60]) == (255, 255, 0) and tuple(a[330, 180]) == (48, 48, 48)
    assert (a[300:370, 20:30] == (255, 0, 0)).all(axis=2).any(), "an edge in the colour given"
    r = stack(out, "hh", "hexagons:toyR,hide=2")
    a = np.asarray(Image.open(files(out, "hh")["png"]))
    assert r.returncode == 0 and tuple(a[330, 180]) == (0, 0, 0) and tuple(a[330, 60]) == (255, 255, 0)
    stops(stack(out, "x", "hexagons:toyR,only=9"), "Model toyR has no factor 9")
    # cells filled by cluster: the first cell lies where the west hexagon does (cluster 1); the third (cluster 3)
    # is x 26.1..48.5, y 63.3..85.7 µm: rows 173..263
    r = stack(out, "c", "cells,fill=cluster")
    assert r.returncode == 0, r.stderr
    assert punkst_lines() == []
    a = np.asarray(Image.open(files(out, "c")["png"]))
    assert tuple(a[330, 60]) == (255, 255, 0) and tuple(a[220, 60]) == (255, 0, 255) and tuple(a[100, 300]) == (0, 0, 0)
    legend = [ln.split("\t")[3:] for ln in open(files(out, "c")["legend.tsv"]).read().splitlines()[1:]]
    assert legend == [["1", "1: TCell (2)", "#ffff00"], ["3", "3: BCell (1)", "#ff00ff"]], legend
    r = stack(out, "co", "cells,fill=cluster,only=3,mute=#303030,outline=white")
    assert r.returncode == 0, r.stderr
    a = np.asarray(Image.open(files(out, "co")["png"]))
    assert tuple(a[330, 60]) == (48, 48, 48) and tuple(a[220, 60]) == (255, 0, 255)
    assert a[300:370, 24].min() > 200, "the boundary on top, white"
    d = json.load(open(files(out, "co")["png.json"]))
    assert d["layers"][0]["fill"] == "cluster" and d["layers"][0]["outline"] == "#ffffff"
    assert "all other clusters" in open(files(out, "co")["legend.tsv"]).read()
    stops(stack(out, "x", "cells,fill=cluster,only=9"), "The cells of toyR have no cluster 9")


# ---------------------------------------------------------------- 8. the view of a Bookmark

def check_bookmark_view():
    from cartoagent_lite import bookmark_file as bf
    out = os.path.join(TMP, "out5")
    bdir = os.path.join(TMP, "bookmark")
    os.makedirs(bdir)
    with open(os.path.join(bdir, "roi.geojson"), "w") as fh:
        json.dump({"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {"title": "patch", "color": "#00ff00"},
             "geometry": {"type": "Polygon", "coordinates": [[[40, 40], [100, 40], [100, 100], [40, 100], [40, 40]]]}}]},
            fh)
    with open(os.path.join(bdir, "colors.tsv"), "w") as fh:
        fh.write("K\thex\n1\t#00ff00\n")
    with open(os.path.join(bdir, "names.tsv"), "w") as fh:
        fh.write("K\tname\n1\tT cells\n")
    settings = os.path.join(bdir, "toy.bookmark.yaml")
    with open(settings, "w") as fh:
        fh.write(f"title: toy view\ndataset: {toy.ADDR}\nlayers:\n  - kind: background\n    id: dapi\n"
                 "  - kind: factor\n    id: toyR\n    mode: hex\n    colors: colors.tsv\n    names: names.tsv\n"
                 "rois:\n  - file: roi.geojson\n    color: \"#FF0000\"\n"
                 "view:\n  box: [20, 20, 120, 120]\n  canvas: [400, 400]\n  margin: 0\n")
    assert abs(ov.screen_pixel_um(0) - 2 * np.pi * 6378137 / 512) < 1e-6 and ov.window_of(800, 600) == (800, 600) and ov.window_of() is None and ov.window_of(800) == (800, 1000)
    raises(lambda: ov.window_of(1, 600), "must each be at least 2 screen pixels")
    wide = lambda: {"specs": [ov.parse_layer("dapi"), dict(ov.parse_layer("genes:G1a"), wide_view="left out")],   # noqa: E731
                    "regions": [], "notes": [], "area_um": [0, 0, 9, 9], "area_from": "view"}
    v = wide()
    assert len(ov.apply_view(v, [], [], None)[0]) == 1 and v["notes"] == ["left out"], "a gene of a wide view"
    v = wide()
    assert len(ov.apply_view(v, [], [], (0, 0, 5, 5))[0]) == 2 and v["notes"] == [], "drawn when a --box is given"
    base = ["--catalog-dir", CATALOG, "--out-dir", out, "--work", os.path.join(TMP, "work"), "--punkst", PUNKST]
    open(LOG, "w").close()
    r = run(base + ["--from", settings, "--name", "s"])
    assert r.returncode == 0, r.stderr
    assert punkst_lines() == [], "a background, hexagons and ROIs need no punkst"
    f = files(out, "s")
    d = json.load(open(f["png.json"]))
    assert d["stack"] == ["dapi,opacity=0.8", "hexagons:toyR,opacity=0.8", "roi"], d["stack"]
    assert d["bookmark"]["window_px"] == [400, 400] and d["bookmark"]["form"] == "Bookmark settings file"
    assert abs(d["bookmark"]["um_per_screen_px"] - 0.25) < 1e-5 and d["um_per_px"] == 0.25
    assert all(abs(u - v) < 0.3 for u, v in zip(d["bounds"], [20, 20, 120, 120])), d["bounds"]
    o = d["orient"]
    assert o["flip_y"] is True and o["axes"] == {"right": "+x", "down": "-y"}, "y up, as CartoScope shows it"
    a = np.asarray(Image.open(f["png"])).astype(int)

    def at(x, y):
        (m0, m1) = o["um_to_px"]
        return a[int(m1[1] * y + m1[2]), int(m0[0] * x + m0[2])]
    under = [0.8 * c for c in BLUE]                               # the nucleus at opacity 0.8 over black
    want = [0.8 * c + 0.2 * u for c, u in zip((0, 255, 0), under)]
    assert all(abs(g - w) <= 1.5 for g, w in zip(at(35, 104), want)), (at(35, 104), want)   # the colour given
    assert all(abs(g - w) <= 1.5 for g, w in zip(at(110, 110), (0, 0, 0)))
    assert tuple(at(70, 40.2)) == (255, 0, 0) or tuple(at(70, 39.9)) == (255, 0, 0), "the ROI in the colour given"
    assert a[:a.shape[0] // 2].sum() > a[a.shape[0] // 2:].sum(), "the nucleus (y 81..141) is in the upper half"
    legend = open(f["legend.tsv"]).read()
    assert "1: T cells\t#00ff00" in legend and "patch\t#ff0000" in legend.lower(), legend
    cap = open(f["caption.md"], encoding="utf-8").read()
    assert "# toy view (the view of a Bookmark)" in cap and "Drawn from the Bookmark settings file toy.bookmark.yaml" in cap
    assert "2π·6378137 / (512·2^zoom)" in cap and "a window of 400 x 400 pixels was taken (the canvas of the "\
        "settings file)" in cap, cap
    assert "y runs up the picture, as CartoScope shows it." in cap
    assert "- Nothing: every layer and ROI the Bookmark shows was drawn." in cap, cap
    # the Bookmark file written from the same settings, then changed as CartoScope could have saved it: a rotation,
    # a hidden factor, a gene group and a layer switched off
    addr = bf.parse_address(toy.ADDR)
    book = os.path.join(bdir, "toy.bookmark.json")
    bf.write(settings, book, fetcher=bf.folder_fetcher(CATALOG, addr.https_folder))
    bm = json.load(open(book))
    for asset in bm["assets"]:
        if asset["assetType"] == "factor":
            asset["options"]["factorToggleStates"][2] = False
        if asset["assetType"] == "orientation":
            asset["options"]["bearing"] = 90
    bm["assets"].insert(2, {"title": "pair", "assetType": "gene", "options": {"G1a": 1, "G1b": 1},
                            "toggledOptions": {"G1a": True, "G1b": True}, "assetUrls": {},
                            "styles": {"color": "#FF00FF", "radius": 2.2, "opacity": 0.8, "visibility": True}})
    bm["assets"].insert(3, {"title": "G3a", "assetType": "gene", "options": {"G3a": 1}, "toggledOptions": {"G3a": True},
                            "assetUrls": {}, "styles": {"color": "#FF00FF", "radius": 2.2, "opacity": 0.8,
                                                        "visibility": False}})
    with open(book, "w") as fh:
        json.dump(bm, fh)
    r = run(base + ["--from", book, "--width", "400", "--height", "400", "--layer", "cells", "--name", "j"])
    assert r.returncode == 0, r.stderr
    f = files(out, "j")
    d = json.load(open(f["png.json"]))
    assert d["stack"] == ["dapi,opacity=0.8", "hexagons:toyR,opacity=0.8,hide=2", "roi", "cells"], d["stack"]
    assert d["bookmark"]["form"] == "Bookmark file" and d["layers"][1]["hidden"] == [2]
    cap = open(f["caption.md"], encoding="utf-8").read()
    assert "a window of 400 x 400 pixels was taken (given)" in cap and "Not drawn as the Bookmark has it:" in cap
    assert "rotation; the picture is drawn without it" in cap and "'pair' is a gene group (G1a, G1b)" in cap, cap
    assert "'G3a' is switched off in the Bookmark and is not drawn." in cap and "Hidden and not drawn: factor 2." in cap
    # --box gives another area; the default window is said
    r = run(base + ["--from", book, "--box", "20,20,70,70", "--name", "b"])
    assert r.returncode == 0, r.stderr
    d = json.load(open(files(out, "b")["png.json"]))
    assert d["bounds"] == [20.0, 20.0, 70.0, 70.0] and d["bookmark"]["window_px"] == [1600, 1000]
    assert "The area is the --box that was given" in open(files(out, "b")["caption.md"], encoding="utf-8").read()
    stops(run(base + ["--from", os.path.join(bdir, "none.json")]), "was not found")
    stops(run(["--layer", "dapi", "--box", BOX]), "Give the Dataset: --dataset ADDRESS, or a Bookmark with --from.")


CHECKS = [check_layer_texts, check_auto_rules, check_pixels, check_image_and_cells, check_factors_and_genes,
          check_regions_and_stops, check_hexagons_and_filled_cells, check_bookmark_view]


def main():
    try:
        for fn in CHECKS:
            said = fn()
            print(said or f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_overlay.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
