#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (Bookmark files). Transform: author. Stdlib only, offline.
"""cartoagent_lite.bookmark_file: write, check, read and the browser scripts, on cuts of two public CartoStore
Datasets read through folder_fetcher (no network).

Run: python3 tests/test_bookmark_file.py
"""

import contextlib
import copy
import io
import json
import math
import os
import shutil
import sys
import tempfile
import urllib.error

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

from cartoagent_lite import bookmark_file as bf  # noqa: E402
from cartoagent_lite import miniyaml  # noqa: E402

FIX = os.path.join(TESTS_DIR, "fixtures", "bookmark")
SET = os.path.join(FIX, "settings")
IGAN = ("s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/"
        "xenium-human-kidney-igan-bull2024-20260615-sc")
PUP = "s3://cartostore/data/batch=2025_12/mouse-embryo-pup-collection/xenium-prime-mouse-pup-ffpe-v2-20251221"
OTHER = "s3://cartostore/data/batch=2025_12/mouse-embryo-pup-collection/xenium-v1-mouse-pup-20251227"
IGAN_HTTPS = bf.parse_address(IGAN).https_folder
# a made-up CartoStore index: a Dataset given by its id is looked up here, never on the network
os.environ["CARTOAGENT_LITE_INDEX"] = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")


def fetcher(name, folder=None):
    return bf.folder_fetcher(folder or os.path.join(FIX, name), bf.parse_address(IGAN if name == "igan" else PUP)
                             .https_folder)


def load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def save_json(path, obj):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False)


def put_settings(d, obj, name="s.yaml"):
    p = os.path.join(d, name)
    with open(p, "w", encoding="utf-8") as f:
        f.write(miniyaml.dump(obj))
    return p


def igan_copy(d):
    """The IgAN test settings and their ROI file in folder d; returns the settings path."""
    for f in ("igan.yaml", "infiltrates.geojson", "names3.tsv", "colors3.tsv", "control.roi.geojson"):
        shutil.copyfile(os.path.join(SET, f), os.path.join(d, f))
    return os.path.join(d, "igan.yaml")


def raises(fn, words):
    try:
        fn()
    except bf.BookmarkFileError as e:
        assert words in str(e), f"expected {words!r} in: {e}"
        return str(e)
    raise AssertionError(f"no BookmarkFileError (expected {words!r})")


def run_main(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = bf.main(argv)
    return code, out.getvalue(), err.getvalue()


def asset(bm, t, title=None):
    for a in bm["assets"]:
        if a["assetType"] == t and (title is None or a["title"] == title):
            return a
    raise AssertionError(f"no {t} asset {title or ''}")


# ---------------------------------------------------------------- 1, 2

def check_address():
    forms = [IGAN, IGAN + "/", IGAN + "/catalog.yaml", IGAN_HTTPS, IGAN_HTTPS + "/catalog.yaml/",
             IGAN_HTTPS.replace(".s3.", ".s3.us-east-1.") + "/catalog.yaml"]
    got = {bf.parse_address(f) for f in forms}
    assert len(got) == 1, got
    a = got.pop()
    assert a.uri == IGAN and a.bucket == "cartostore" and a.yaml == "catalog.yaml"
    assert a.catalog_id == "xenium-human-kidney-igan-bull2024-20260615-sc"
    assert a.https_folder == "https://cartostore.s3.amazonaws.com/" + IGAN[len("s3://cartostore/"):]
    assert a.address == IGAN + "/catalog.yaml"
    raises(lambda: bf.parse_address("gs://x/y"), "is not an s3:// address")
    raises(lambda: bf.parse_address("s3://bucket"), "is not an s3:// address")
    cat = bf.load_catalog(PUP, fetcher("pup"))
    assert cat.data["id"] == "xenium-prime-mouse-pup-ffpe-v2"          # catalog.yaml says another id
    assert cat.address.catalog_id == "xenium-prime-mouse-pup-ffpe-v2-20251221"
    # site: the one setting
    old = os.environ.pop(bf.SITE_ENV, None)
    try:
        assert bf.site() == "https://test.cartoscope.app"
        os.environ[bf.SITE_ENV] = "https://main.cartoscope.app/"
        assert bf.site() == "https://main.cartoscope.app"
        assert bf.site("https://example.org") == "https://example.org"
        raises(lambda: bf.site("test.cartoscope.app/x"), "is not of the form")
    finally:
        os.environ.pop(bf.SITE_ENV, None)
        if old is not None:
            os.environ[bf.SITE_ENV] = old


def check_view_formulas():
    lng, lat = 0.051459799999975075, 0.10696343630067418          # a.json, CartoScope's own first view
    x, y = bf.um(lng, lat)
    assert abs(x - 5728.479) < 0.01 and abs(y - 11907.122) < 0.01, (x, y)
    l2, a2 = bf.lnglat(x, y)
    assert abs(l2 - lng) < 1e-12 and abs(a2 - lat) < 1e-12
    z = bf.fit_zoom(11449.43, 23808.34, (1200, 889), 0)
    assert round(z, 6) == 11.51306, z                                # a.json: 11.513059712008996
    assert bf.fit_zoom(1, 1, (1200, 800), 0.1) == 22.0
    assert bf.fit_zoom(0, 0) == 22.0


def check_fetchers():
    class Resp:
        def __init__(self, data, status):
            self.data, self.status = data, status

        def read(self):
            return self.data

        def close(self):
            pass

    body = bytes(range(200))
    f = bf.http_fetcher(urlopen=lambda req, timeout: Resp(body, 200))
    assert f("https://x/y") == body and f("https://x/y", 10, 5) == body[10:15]
    seen = {}

    def ranged(req, timeout):
        seen["range"] = req.get_header("Range")
        seen["ua"] = req.get_header("User-agent")
        return Resp(body[10:15], 206)

    assert bf.http_fetcher(urlopen=ranged)("https://x/y", 10, 5) == body[10:15]
    assert seen == {"range": "bytes=10-14", "ua": "cartoagent-lite"}

    def missing(req, timeout):
        raise urllib.error.HTTPError(req.full_url, 404, "Not Found", {}, None)

    try:
        bf.http_fetcher(urlopen=missing)("https://x/y")
    except bf.FetchError as e:
        assert e.status == 404 and e.url == "https://x/y"
    else:
        raise AssertionError("no FetchError")
    ff = fetcher("igan")
    assert ff(IGAN_HTTPS + "/genes_all.pmtiles", 0, 7) == b"PMTiles"
    for url in (IGAN_HTTPS + "/nothing.tsv", IGAN_HTTPS + "/../x", "https://elsewhere/x"):
        try:
            ff(url)
        except bf.FetchError as e:
            assert e.status == 404
        else:
            raise AssertionError(f"served {url}")


# ---------------------------------------------------------------- 3, 4, 5: what is written

def check_v6b():
    """Settings equal in meaning to the hand-written file that restored correctly (v6b) give its content."""
    v6b = load_json(os.path.join(FIX, "pup", "v6b_scratch_full_dataset.json"))
    with tempfile.TemporaryDirectory() as d:
        roi = asset(v6b, "roi")
        save_json(os.path.join(d, "scratch.geojson"), {"type": "Feature", "properties": {"title": "scratch roi"},
                                                       "geometry": roi["options"]["geometry"]["geometry"]})
        x, y = bf.um(v6b["viewState"]["lng"], v6b["viewState"]["lat"])
        s = put_settings(d, {"title": v6b["title"], "description": v6b["description"], "dataset": PUP,
                             "layers": [{"kind": "background", "id": "sge"},
                                        {"kind": "factor", "id": "t18-f48", "mode": "raster"},
                                        {"kind": "gene", "id": "Myh8", "color": "#00FFFF", "opacity": 0.5, "radius": 3}],
                             "rois": [{"file": "scratch.geojson", "color": "#FFFF00"}],
                             "view": {"center": [x, y], "zoom": 13}})
        r = bf.write(s, fetcher=fetcher("pup"))
        bm = load_json(r["out"])
    assert bm["dataset"] == v6b["dataset"], bm["dataset"]
    for k in ("lng", "lat", "zoom"):
        assert abs(bm["viewState"][k] - v6b["viewState"][k]) < 1e-9, k
    for t in ("bg", "factor", "gene"):
        a, b = asset(bm, t), asset(v6b, t)
        for k, v in b["options"].items():
            assert a["options"][k] == v, (t, k)
        assert a["toggledOptions"] == b["toggledOptions"], t
        for k, v in b["assetUrls"].items():
            assert a["assetUrls"][k] == v, (t, k)
    g = asset(bm, "gene")["styles"]
    assert (g["color"], g["opacity"], g["radius"]) == ("#00FFFF", 0.5, 3)
    a, b = asset(bm, "roi"), asset(v6b, "roi")
    assert a["options"]["geometry"] == b["options"]["geometry"] and a["options"]["color"] == "#FFFF00"
    assert a["title"] == a["options"]["customTitle"] == "scratch roi"


def d_settings(d):
    dj = load_json(os.path.join(FIX, "pup", "downloaded_d.json"))
    x, y = bf.um(dj["viewState"]["lng"], dj["viewState"]["lat"])
    return dj, put_settings(d, {
        "title": dj["title"], "description": dj["description"], "dataset": PUP,
        "layers": [{"kind": "background", "id": "sge"}, {"kind": "factor", "id": "t18-f48", "mode": "raster"},
                   {"kind": "gene", "id": "Myh8", "color": "#9A3467"}],
        "rois": [os.path.join(FIX, "pup", "roi1.geojson"), os.path.join(FIX, "pup", "roi2_renamed.geojson")],
        "view": {"center": [x, y], "zoom": dj["viewState"]["zoom"]}})


def check_against_download():
    """Settings for the state CartoScope saved (downloaded_d.json): every link, mode id, bin, colour, topN, weight
    and title equal; only tab state, ids, time and the rotation differ."""
    ids = {"id", "roiId", "status"}
    with tempfile.TemporaryDirectory() as d:
        dj, s = d_settings(d)
        bm = load_json(bf.write(s, fetcher=fetcher("pup"))["out"])
    assert [a["assetType"] for a in bm["assets"]] == [a["assetType"] for a in dj["assets"]]
    for a, b in zip(bm["assets"], dj["assets"]):
        if a["assetType"] in bf.BOOK_TYPES:
            continue
        assert a["title"] == b["title"], a["title"]
        assert a.get("factorId") == b.get("factorId")
        assert {k: v for k, v in a["options"].items()} == {k: v for k, v in b["options"].items() if k not in ids}, \
            a["title"]
        for k in ("toggledOptions", "assetUrls", "properties", "styles", "interactionMode", "alias_source", "hasK2"):
            assert a.get(k) == b.get(k), (a["title"], k)
    wa = asset(bm, "bookmark_metadata")["options"]["factorWeights"]
    wb = asset(dj, "bookmark_metadata")["options"]["factorWeights"]
    assert wa == wb
    assert bm["dataset"] == {k: v for k, v in dj["dataset"].items() if k != "info"}
    for k in ("lng", "lat"):
        assert abs(bm["viewState"][k] - dj["viewState"][k]) < 1e-11
    assert abs(bm["viewState"]["zoom"] - dj["viewState"]["zoom"]) < 1e-6
    assert asset(bm, "orientation")["options"]["bearing"] == 0 and asset(dj, "orientation")["options"]["bearing"] == -90


def check_igan():
    with tempfile.TemporaryDirectory() as d:
        s = igan_copy(d)
        r = bf.write(s, fetcher=fetcher("igan"))
        bm = load_json(r["out"])
        assert r["out"] == os.path.join(d, "igan.bookmark.json")
        f = asset(bm, "factor")
        assert list(f["toggledOptions"]) == ["HEX", "RASTER", "RAW_PIXEL"] and f["toggledOptions"]["RASTER"]
        assert f["options"]["RASTER"] == f["options"]["RAW_PIXEL"] == "t12-f48-pixel" and f["hasK2"] is True
        assert f["assetUrls"]["RAW_PIXEL"] == IGAN_HTTPS + "/genes_all.pmtiles"
        assert f["assetUrls"]["ALIAS_AI"] == IGAN_HTTPS + "/t12-f48-alias-ai.tsv"
        assert len(f["properties"]) == 48 and f["properties"][0]["topN"][0] == "UMOD"
        assert f["alias_source"] == "yaml" and all(p["alias"] == "" for p in f["properties"])
        g = asset(bm, "gene")
        assert g["options"]["PTPRC"] == 21 and g["assetUrls"]["PTPRC"] == IGAN_HTTPS + "/genes_bin21.pmtiles"
        rois = [a for a in bm["assets"] if a["assetType"] == "roi"]
        assert [a["title"] for a in rois] == ["infiltrate 1", "infiltrate 2"]
        assert all(a["options"]["color"] == a["styles"]["color"] == "#FFD400" for a in rois)
        assert [a["assetType"] for a in bm["assets"]][-2:] == ["orientation", "bookmark_metadata"]
        assert list(bm) == ["format", "version", "description", "viewState", "assets", "kind", "title", "dataset",
                            "extras", "made_with"]
        assert bm["extras"] == {"openLayerDrawer": False}
        x, y = bf.um(bm["viewState"]["lng"], bm["viewState"]["lat"])
        assert abs(x - 950) < 1e-3 and abs(y - 4200) < 1e-3
        assert r["notes"] == [], r["notes"]
        # a one-file background, the HEX mode, names and colours, a box view, a fit to the Dataset
        st = miniyaml.loads_file(s)
        st["layers"][0] = {"kind": "background", "id": "dapi"}
        st["layers"][1].update(mode="HEX", names="names3.tsv", colors="colors3.tsv")
        st["view"] = {"fit": "dataset"}
        s2 = put_settings(d, st, "igan2.yaml")
        r2 = bf.write(s2, fetcher=fetcher("igan"))
        bm2 = load_json(r2["out"])
        bg = asset(bm2, "bg")
        assert bg["options"] == {"dapi": "dapi", "catalogId": bf.parse_address(IGAN).catalog_id, "basemapKey": "dapi"}
        assert bg["assetUrls"] == {"dapi": IGAN_HTTPS + "/dapi.pmtiles"} and bg["title"] == "DAPI nuclear staining"
        f2 = asset(bm2, "factor")
        assert f2["toggledOptions"]["HEX"] and f2["options"]["HEX"] == "t12-f48"
        assert f2["alias_source"] == bf.GIVEN_ALIAS_SOURCE
        p = {q["id"]: q for q in f2["properties"]}
        assert p["13"]["alias"] == "T cells" and p["40"]["alias"] == "" and p["0"]["alias"] == ""
        assert p["13"]["color"] == {"r": 255, "g": 0, "b": 0, "a": 1}
        assert p["0"]["color"] == f["properties"][0]["color"]
        assert r2["notes"] == [], r2["notes"]          # these forms were seen restored on the site: no note
        assert [t["what"] for t in bm2["made_with"]["tables"]] == ["names", "colors"]
        x, y = bf.um(bm2["viewState"]["lng"], bm2["viewState"]["lat"])
        assert abs(x - (4.708814 + 1835.124070) / 2) < 0.01 and abs(y - (6.311815 + 7951.809322) / 2) < 0.01
        # names given by the caller win over the settings' table
        r3 = bf.write(s2, out=os.path.join(d, "o3.json"), fetcher=fetcher("igan"), names={"t12-f48": {"5": "x"}})
        p3 = {q["id"]: q for q in asset(load_json(r3["out"]), "factor")["properties"]}
        assert p3["5"]["alias"] == "x" and p3["13"]["alias"] == ""
        assert load_json(r3["out"])["made_with"]["given"][0]["count"] == 1
        # the pixel table cannot be read: RAW_PIXEL taken as offered, a note; a fit to the Dataset is refused
        cut = os.path.join(d, "cut")
        shutil.copytree(os.path.join(FIX, "igan"), cut)
        os.remove(os.path.join(cut, "genes_all.pmtiles"))
        r4 = bf.write(s, out=os.path.join(d, "o4.json"), fetcher=fetcher("igan", cut))
        assert "RAW_PIXEL" in asset(load_json(r4["out"]), "factor")["toggledOptions"]
        assert any("could not be read" in n for n in r4["notes"]), r4["notes"]
        raises(lambda: bf.write(s2, out=os.path.join(d, "o5.json"), fetcher=fetcher("igan", cut)),
               "The extent of this Dataset could not be read")


def check_bytes():
    outs = []
    with tempfile.TemporaryDirectory() as d1, tempfile.TemporaryDirectory() as d2:
        for d in (d1, d2):
            outs.append(open(bf.write(igan_copy(d), fetcher=fetcher("igan"))["out"], "rb").read())
        assert outs[0] == outs[1]
        text = outs[0].decode("utf-8")
        assert text.endswith("}\n") and text.count("\n") == 1
        bm = json.loads(text)
        assert "savedAt" not in text and "roiId" not in text
        for a in bm["assets"]:
            assert "id" not in a["options"], a["title"]
        mw = json.dumps(bm["made_with"])
        assert d1 not in mw and d2 not in mw and tempfile.gettempdir() not in mw
        walk = [bm["made_with"]]
        while walk:
            v = walk.pop()
            if isinstance(v, dict):
                walk += list(v.values())
            elif isinstance(v, list):
                walk += v
            elif isinstance(v, str):
                assert not v.startswith("/") and ":\\" not in v, v
        assert bm["made_with"]["writer"] == bf.WRITER and bm["made_with"]["site"] == bf.SITE_DEFAULT


# ---------------------------------------------------------------- 7 refusals

def check_refusals():
    base = miniyaml.loads_file(os.path.join(SET, "igan.yaml"))
    cases = [
        (lambda s: s["layers"][2].update(colour="#FF0000"),
         "The settings file has a key 'colour' that is not read here; the keys of a gene layer are kind, id, color, "
         "opacity, radius, visible."),
        (lambda s: s.pop("title"), "The settings file needs a title."),
        (lambda s: s["layers"][2].pop("color"), "Gene layer PTPRC needs a color (#RRGGBB"),
        (lambda s: (s.pop("layers"), s.pop("rois"), s.pop("view")),
         "The settings file lists no layer and no ROI, and CartoScope cannot open an empty Bookmark."),
        (lambda s: s.update(dataset="https://example.org/x/catalog.yaml"),
         "The Dataset address 'https://example.org/x/catalog.yaml' is not an s3:// address"),
        (lambda s: s["layers"][1].update(id="t12-f49"),
         "The Catalog has no factor layer 't12-f49'; it has: t12-f48."),
        (lambda s: s["layers"][0].update(id="hne"), "The Catalog has no background 'hne'; it has: sge, dapi."),
        (lambda s: s["layers"][1].update(mode="cells"),
         "Factor layer t12-f48 has no mode 'cells' in this Catalog; it has: hex, raster, raw_pixel."),
        (lambda s: s["layers"][2].update(id="XYZ"), "Gene XYZ is not on the panel of this Dataset."),
        (lambda s: s["layers"].append({"kind": "factor", "id": "t12-f48"}),
         "The settings list the factor layer t12-f48 twice."),
        (lambda s: s["layers"].__setitem__(0, {"kind": "background", "id": "dapi", "variant": "dark"}),
         "Background dapi has one file, so it takes no variant."),
        (lambda s: s["layers"][1].update(hide=[3]), "Hiding factors is not written to a Bookmark file yet."),
        (lambda s: s["layers"][2].update(genes=["CD3E"]), "A gene group is not written to a Bookmark file yet"),
        (lambda s: s["rois"][0].update(file="nothing.geojson"),
         "ROI file nothing.geojson was not found (looked beside the settings file)."),
        (lambda s: s["rois"][0].update(file="names3.tsv"), "ROI file names3.tsv is not an ROI file: it is not JSON."),
        (lambda s: s["rois"][0].update(titles=["infiltrate 3"]),
         "ROI file infiltrates.geojson has no ROI titled 'infiltrate 3'; it has: infiltrate 1, infiltrate 2."),
        (lambda s: s["rois"].append({"file": "infiltrates.geojson", "titles": ["infiltrate 1"]}),
         "Two ROIs are titled 'infiltrate 1' (infiltrates.geojson, infiltrates.geojson)"),
        (lambda s: s.update(view={"box": [0, 0, 1, 1], "center": [0, 0], "zoom": 3}),
         "The view gives both a box and a centre; give one."),
        (lambda s: s.update(view={"box": [5, 0, 1, 1]}), "The view box needs xmin < xmax and ymin < ymax."),
        (lambda s: (s.pop("rois"), s.update(view={"fit": "rois"})),
         "The view asks to fit the ROIs, but the settings list no ROI."),
        (lambda s: s["layers"][1].update(names="bad_names.tsv"),
         "Names table bad_names.tsv has a row for factor 52, but layer t12-f48 has factors 0 to 47."),
        (lambda s: s["layers"][1].update(colors="bad_colors.tsv"),
         "Colours table bad_colors.tsv: 'red' is not a colour of the form #RRGGBB."),
        (lambda s: s["layers"][2].update(color="#FF00F"), "Gene layer PTPRC: '#FF00F' is not a colour"),
        (lambda s: s["layers"][1].update(mode="cell&bound"), "write cells_boundaries"),
    ]
    with tempfile.TemporaryDirectory() as d:
        igan_copy(d)
        with open(os.path.join(d, "bad_names.tsv"), "w") as f:
            f.write("K\tname\n52\tx\n")
        with open(os.path.join(d, "bad_colors.tsv"), "w") as f:
            f.write("K\thex\n3\tred\n")
        with open(os.path.join(d, "untitled.geojson"), "w") as f:
            json.dump({"type": "FeatureCollection", "features": [
                {"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [1, 0], [0, 1]]]}},
                {"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [[[5, 5], [6, 5], [5, 6]]]}}]}, f)
        cases.append((lambda s: s["rois"].__setitem__(0, "untitled.geojson"),
                      "An ROI of untitled.geojson has no title; give one with title: in the settings."))
        for i, (change, words) in enumerate(cases):
            s = copy.deepcopy(base)
            change(s)
            p = put_settings(d, s, f"case{i}.yaml")
            raises(lambda: bf.write(p, out=os.path.join(d, f"case{i}.json"), fetcher=fetcher("igan")), words)
            assert not os.path.exists(os.path.join(d, f"case{i}.json")), "a refused write left a file"
        # size limits
        many = [{"type": "Feature", "properties": {"title": f"r{i}"},
                 "geometry": {"type": "Polygon", "coordinates": [[[i, 0], [i + 1, 0], [i, 1]]]}} for i in range(1001)]
        save_json(os.path.join(d, "many.geojson"), {"type": "FeatureCollection", "features": many})
        s = copy.deepcopy(base)
        s["rois"] = ["many.geojson"]
        p = put_settings(d, s, "many.yaml")
        raises(lambda: bf.write(p, out=os.path.join(d, "many.json"), fetcher=fetcher("igan")),
               "layers and ROIs; CartoScope opens up to 1000.")
        old = bf.MAX_BYTES
        bf.MAX_BYTES = 1000
        try:
            raises(lambda: bf.write(os.path.join(d, "igan.yaml"), out=os.path.join(d, "big.json"),
                                    fetcher=fetcher("igan")), "CartoScope opens files up to 50 MB")
        finally:
            bf.MAX_BYTES = old
        # A Sample Catalog can carry a model trained on several samples.
        sample = os.path.join(d, "multi-model-single-sample")
        shutil.copytree(os.path.join(FIX, "igan"), sample)
        catalog = os.path.join(sample, "catalog.yaml")
        with open(catalog, encoding="utf-8") as f:
            data = f.read()
        with open(catalog, "w", encoding="utf-8") as f:
            f.write(data.replace("    decode_id: t12-f48-pixel",
                                 "    decode_id: t12-f48-pixel\n    analysis_type: multi-sample", 1))
        assert bf.load_catalog(IGAN, fetcher("igan", sample)).factor("t12-f48")["analysis_type"] == "multi-sample"

        # multi-sample Catalogs are refused
        cut = os.path.join(d, "multi")
        shutil.copytree(os.path.join(FIX, "igan"), cut)
        with open(os.path.join(cut, "catalog.yaml"), "a") as f:
            f.write("n_samples: 2\n")
        raises(lambda: bf.load_catalog(IGAN, fetcher("igan", cut)), "This Catalog holds several Samples")


# ---------------------------------------------------------------- 8 check

def _written(d):
    s = igan_copy(d)
    out = bf.write(s, fetcher=fetcher("igan"))["out"]
    return s, out, load_json(out)


def _check(d, bm, s, name):
    p = os.path.join(d, name + ".json")
    save_json(p, bm)
    return bf.check(p, settings_path=s, fetcher=fetcher("igan")), p


def _only(res, sentence, severity="differs"):
    rows = [r for r in res["rows"] if r["severity"] != "note"]
    assert len(rows) == 1 and rows[0]["severity"] == severity and rows[0]["sentence"].startswith(sentence), \
        [r["sentence"] for r in res["rows"]]
    assert not res["ok"]


def check_check():
    with tempfile.TemporaryDirectory() as d:
        s, out, bm = _written(d)
        res = bf.check(out, settings_path=s, fetcher=fetcher("igan"), report=os.path.join(d, "clean"))
        assert res["ok"] and res["rows"] == [], res["rows"]
        with open(os.path.join(d, "clean.check.tsv")) as f:
            assert f.read() == "severity\tcheck\tlayer\titem\tbookmark\tanalysis\tsentence\n"
        code, so, _ = run_main(["check", out, "--settings", s, "--catalog-dir", os.path.join(FIX, "igan")])
        assert code == 0 and "The Bookmark matches the analysis." in so and "dataset " not in so

        # a CartoStore id in place of the address, in the settings and for --catalog: the same Bookmark
        st = miniyaml.loads_file(s)
        st["dataset"] = "toy-bookmark"
        s_id = put_settings(d, st, "by-id.yaml")
        out_id = os.path.join(d, "by-id.bookmark.json")
        code, so, err = run_main(["write", s_id, "-o", out_id, "--catalog-dir", os.path.join(FIX, "igan")])
        assert code == 0 and so.startswith(f"dataset toy-bookmark = {IGAN}/catalog.yaml\n"), so + err
        assert load_json(out_id)["assets"] == bm["assets"]
        code, so, err = run_main(["check", out_id, "--settings", s_id, "--catalog-dir", os.path.join(FIX, "igan")])
        assert code == 0 and "The Bookmark matches the analysis." in so, so + err
        code, so, err = run_main(["check", out, "--catalog", "toy-bookmark", "--catalog-dir",
                                  os.path.join(FIX, "igan")])
        assert code in (0, 1) and f"dataset toy-bookmark = {IGAN}/catalog.yaml" in so, so + err
        code, so, err = run_main(["check", out, "--catalog", "toy-bookmarks", "--catalog-dir",
                                  os.path.join(FIX, "igan")])
        assert code == 2 and err == ("error: 'toy-bookmarks' is not a Catalog address, a name in data/catalogs.json "
                                     "or a CartoStore id (close: toy-bookmark).\n"), err

        def roi(b, title):
            return next(a for a in b["assets"] if a["assetType"] == "roi" and a["title"] == title)

        def coords(b, title):
            return roi(b, title)["options"]["geometry"]["geometry"]["coordinates"]

        b = copy.deepcopy(bm)
        coords(b, "infiltrate 1")[0][0][1] = [1105, 3800]
        res, p = _check(d, b, s, "moved")
        _only(res, "ROI 'infiltrate 1' has the title of an ROI of infiltrates.geojson but another shape (120750 µm² "
                   "against 120000 µm², 4 points against 4).")
        code, so, _ = run_main(["check", p, "--settings", s, "--catalog-dir", os.path.join(FIX, "igan")])
        assert code == 1 and "The Bookmark differs from the analysis in 1 place(s)." in so, so

        b = copy.deepcopy(bm)
        ring = coords(b, "infiltrate 1")[0][0]
        for pt in ring:
            pt[0] += 0.0005
        res, _ = _check(d, b, s, "nudged")
        assert res["ok"] and res["rows"] == [], res["rows"]

        b = copy.deepcopy(bm)
        ring = coords(b, "infiltrate 2")[0][0][:-1]
        ring = ring[2:] + ring[:2]
        ring = ring[::-1]
        coords(b, "infiltrate 2")[0][0] = ring + [ring[0]]
        res, _ = _check(d, b, s, "restarted")
        assert res["ok"] and res["rows"] == [], res["rows"]

        b = copy.deepcopy(bm)
        asset(b, "factor")["assetUrls"]["RASTER"] = IGAN_HTTPS + "/t12-f24-pixel-pixel-raster.pmtiles"
        res, _ = _check(d, b, s, "link")
        _only(res, "Factor layer 't12-f48', mode RASTER, links to " + IGAN_HTTPS + "/t12-f24-pixel-pixel-raster.pmtiles"
                   "; the Catalog gives " + IGAN_HTTPS + "/t12-f48-pixel-pixel-raster.pmtiles.")

        b = copy.deepcopy(bm)
        b["dataset"]["uri"] = OTHER
        b["dataset"]["catalogId"] = OTHER.rsplit("/", 1)[1]
        res, _ = _check(d, b, s, "dataset")
        sent = [r["sentence"] for r in res["rows"]]
        assert any(x.startswith(f"The Bookmark opens {OTHER}/catalog.yaml, but the analysis uses {IGAN}") for x in sent)
        assert any("was saved from Dataset 'xenium-human-kidney-igan-bull2024-20260615-sc', not from "
                   "'xenium-v1-mouse-pup-20251227'; CartoScope does not check this" in x for x in sent), sent
        assert all(r["check"] == "dataset" for r in res["rows"]) and not res["ok"]
        assert sum(1 for x in sent if "was saved from Dataset" in x) == 5          # 3 layers, 2 ROIs
        b["assets"] = [dict(a, options={k: v for k, v in a["options"].items() if k != "catalogId"})
                       for a in b["assets"]]
        res, _ = _check(d, b, s, "dataset2")
        assert any("links to a file outside the folder of Dataset 'xenium-v1-mouse-pup-20251227'" in r["sentence"]
                   for r in res["rows"])

        b = copy.deepcopy(bm)
        asset(b, "factor")["properties"][3]["alias"] = "renamed"
        res, _ = _check(d, b, s, "renamed")
        _only(res, "Factor 3 of 't12-f48' is named 'renamed' in the Bookmark; the analysis gives it no name.")

        b = copy.deepcopy(bm)
        want = bf._hex(*(asset(bm, "factor")["properties"][3]["color"][c] for c in "rgb"))
        asset(b, "factor")["properties"][3]["color"] = {"r": 1, "g": 2, "b": 3, "a": 1}
        res, _ = _check(d, b, s, "colour")
        _only(res, f"Factor 3 of 't12-f48' is #010203 in the Bookmark and {want} in the analysis.")

        b = copy.deepcopy(bm)
        asset(b, "gene")["options"]["PTPRC"] = 20
        res, _ = _check(d, b, s, "bin")
        _only(res, "Gene layer 'PTPRC' reads bin 20; the Catalog puts PTPRC in bin 21.")

        b = copy.deepcopy(bm)
        b["assets"].remove(roi(b, "infiltrate 2"))
        res, _ = _check(d, b, s, "removed")
        _only(res, "ROI 'infiltrate 2' of infiltrates.geojson is not in the Bookmark.")

        b = copy.deepcopy(bm)
        r2 = roi(b, "infiltrate 2")
        r2["title"] = r2["options"]["customTitle"] = "infiltrate B"
        res, _ = _check(d, b, s, "retitled")
        _only(res, "ROI 'infiltrate B' of the Bookmark has the shape of 'infiltrate 2' in infiltrates.geojson but "
                   "another title.")

        b = copy.deepcopy(bm)
        roi(b, "infiltrate 1")["options"]["color"] = roi(b, "infiltrate 1")["styles"]["color"] = "#FF0000"
        res, _ = _check(d, b, s, "roicolour")
        _only(res, "ROI 'infiltrate 1' is #FF0000 in the Bookmark and #FFD400 in its file.")

        b = copy.deepcopy(bm)
        asset(b, "orientation")["options"]["bearing"] = -90
        res, p = _check(d, b, s, "rotated")
        assert res["ok"] and [r["sentence"] for r in res["rows"]] == [
            "The Bookmark asks for a 90° rotation; CartoScope does not restore rotation or flip from a file on this "
            "build."]
        code, _, _ = run_main(["check", p, "--settings", s, "--catalog-dir", os.path.join(FIX, "igan")])
        assert code == 0

        # two layers swapped: another layer is on top
        b = copy.deepcopy(bm)
        b["assets"][1], b["assets"][2] = b["assets"][2], b["assets"][1]
        res, _ = _check(d, b, s, "swapped")
        _only(res, "The layers are stacked in another order in the Bookmark (bottom first: sge, PTPRC, t12-f48) than "
                   "in the settings (sge, t12-f48, PTPRC), so another layer is on top.")

        # a factor switched off: the settings show every factor
        b = copy.deepcopy(bm)
        asset(b, "factor")["options"]["factorToggleStates"][2] = False
        res, p = _check(d, b, s, "hidden")
        _only(res, "Factor 2 of 't12-f48' is hidden in the Bookmark; the settings show every factor")
        res = bf.check(p, dataset=IGAN, fetcher=fetcher("igan"))
        assert res["ok"] and "Factor 2 of 't12-f48' is hidden in the Bookmark." in [r["sentence"] for r in res["rows"]]

        # an ROI with two colours, and one with two titles
        b = copy.deepcopy(bm)
        roi(b, "infiltrate 1")["styles"]["color"] = "#FF0000"
        res, _ = _check(d, b, s, "twocolours")
        _only(res, "ROI 'infiltrate 1' carries two colours, #FFD400 for the shape and #FF0000 for its mark")
        b = copy.deepcopy(bm)
        roi(b, "infiltrate 1")["title"] = "x"
        res, _ = _check(d, b, s, "twotitles")
        _only(res, "An ROI of the Bookmark carries two titles, 'x' and 'infiltrate 1'")

        # a changed factor weight: a note
        b = copy.deepcopy(bm)
        b["assets"][-1]["options"]["factorWeights"]["t12-f48"]["0"] = 0.9
        res, _ = _check(d, b, s, "weights")
        assert res["ok"] and [r["sentence"] for r in res["rows"]] == [
            "The weights of factor 0 of 't12-f48' differ from the Catalog's table; CartoScope orders the factors by "
            "them."]

        # a settings file together with a Dataset address: the address wins (the settings may name it another way)
        res = bf.check(out, settings_path=s, dataset=IGAN_HTTPS, fetcher=fetcher("igan"))
        assert res["ok"] and res["rows"] == [], res["rows"]

        b = copy.deepcopy(bm)
        del b["made_with"]
        res, _ = _check(d, b, s, "nomade")
        assert res["ok"] and [r["sentence"] for r in res["rows"]] == [bf.NO_MADE_WITH]

        b = copy.deepcopy(bm)
        b["viewState"]["zoom"] += 1
        res, _ = _check(d, b, s, "view")
        _only(res, "The Bookmark opens at (950, 4200) µm, zoom 16.93; the settings ask for (950, 4200) µm, zoom 15.93.")

        b = copy.deepcopy(bm)
        asset(b, "gene")["styles"]["color"] = "#9A3467"
        asset(b, "factor")["toggledOptions"] = {"HEX": True, "RASTER": False, "RAW_PIXEL": False}
        res, _ = _check(d, b, s, "style")
        assert sorted(r["sentence"] for r in res["rows"]) == [
            "Factor layer 't12-f48' shows HEX; the settings ask for RASTER.",
            "Gene layer 'PTPRC' is #9A3467; the settings give #FF00FF."], res["rows"]

        b = copy.deepcopy(bm)
        b["assets"].insert(1, {**copy.deepcopy(asset(bm, "gene")), "title": "CD3E", "options": {"CD3E": 43},
                               "toggledOptions": {"CD3E": True}, "assetUrls": {"CD3E": IGAN_HTTPS + "/genes_bin43.pmtiles"}})
        res, _ = _check(d, b, s, "extra")
        assert [r["sentence"] for r in res["rows"] if r["severity"] != "note"] == [
            "Layer 'CD3E' is in the Bookmark but not in the settings."], res["rows"]

        b = copy.deepcopy(bm)
        asset(b, "gene")["styles"]["opacity"] = "0.8"
        res, _ = _check(d, b, s, "damaged")
        assert any(r["severity"] == "refused" and "has opacity '0.8' as text, not a number" in r["sentence"]
                   for r in res["rows"])

        # text-valued options (an online record) are read; with no format key the file is refused for upload
        b = copy.deepcopy(bm)
        for a in b["assets"]:
            for k in ("options", "toggledOptions", "assetUrls"):
                a[k] = json.dumps(a[k])
        res, _ = _check(d, b, s, "text")
        assert res["ok"] and res["rows"] == [], res["rows"]
        del b["format"]
        res, _ = _check(d, b, s, "online")
        _only(res, "This is an online Bookmark record, not a Bookmark file", "refused")

        b = dict(bm, kind="multi")
        res, _ = _check(d, b, s, "multi")
        assert [r["sentence"] for r in res["rows"]] == [
            "This file is a multi-sample Bookmark; this check covers one Dataset only."]

        # a changed ROI file is named in a note
        with open(os.path.join(d, "infiltrates.geojson"), "a") as f:
            f.write("\n")
        res = bf.check(out, settings_path=s, fetcher=fetcher("igan"))
        assert res["ok"] and [r["sentence"] for r in res["rows"]] == [
            "ROI file infiltrates.geojson changed after the Bookmark was written."]

        # names given for the check: the file has none, so each named factor differs
        res = bf.check(out, settings_path=s, fetcher=fetcher("igan"), names={"t12-f48": {"13": "T cells"}})
        assert [r["sentence"] for r in res["rows"] if r["check"] != "made_with"] == [
            "Factor 13 of 't12-f48' has no name in the Bookmark; the analysis names it 'T cells'.",
            "The names of 't12-f48' are stored with alias_source 'yaml', so CartoScope may show the Catalog's names "
            "instead."], res["rows"]

        # not JSON, another format: usage errors (exit 2)
        bad = os.path.join(d, "bad.json")
        with open(bad, "w") as f:
            f.write("not json")
        raises(lambda: bf.check(bad, settings_path=s, fetcher=fetcher("igan")),
               "bad.json is not a CartoScope Bookmark file.")
        code, _, err = run_main(["check", bad, "--settings", s])
        assert code == 2 and err.startswith("error: bad.json is not a CartoScope Bookmark file."), err

    # CartoScope's own download against the Catalog and its two ROI files
    res = bf.check(os.path.join(FIX, "pup", "downloaded_d.json"), dataset=PUP, fetcher=fetcher("pup"),
                   rois=[os.path.join(FIX, "pup", "roi1.geojson"), os.path.join(FIX, "pup", "roi2_renamed.geojson")])
    assert res["ok"], res["rows"]
    assert sorted(r["sentence"] for r in res["rows"]) == sorted([
        "The Bookmark asks for a 90° rotation; " + bf.ORIENT_LIMIT, bf.NO_MADE_WITH]), res["rows"]
    assert res["skipped"] and "were not compared" in res["skipped"][0]
    res = bf.check(os.path.join(FIX, "pup", "downloaded_d.json"), dataset=PUP, fetcher=fetcher("pup"))
    assert any("ROIs were not compared" in x for x in res["skipped"])
    # the hand-written v6b against the Catalog: no factor properties is a note only
    res = bf.check(os.path.join(FIX, "pup", "v6b_scratch_full_dataset.json"), dataset=PUP, fetcher=fetcher("pup"))
    assert res["ok"], res["rows"]
    s6 = [r["sentence"] for r in res["rows"]]
    assert "Factor layer 't18-f48' carries no colours or names, so CartoScope shows the Catalog's." in s6
    assert "The Bookmark asks for a horizontal flip; " + bf.ORIENT_LIMIT in s6


# ---------------------------------------------------------------- 9 read then write

def check_read_write():
    with tempfile.TemporaryDirectory() as d:
        src = os.path.join(FIX, "pup", "downloaded_d.json")
        r = bf.read(src, os.path.join(d, "d"))
        assert r["settings"] == os.path.join(d, "d.settings.yaml") and len(r["roi_files"]) == 2
        assert r["names"] == {} and list(r["colors"]) == ["t18-f48"]
        with open(r["note"]) as f:
            note = f.read()
        assert "90° rotation" in note and "drawer state" in note
        extra = load_json(r["extra"])
        assert any(a["assetType"] == "orientation" and a["options"]["bearing"] == -90 for a in extra["assets"])
        assert extra["extras"] == {"openLayerDrawer": True, "uniqueDrawer": "roi"} and "savedAt" in extra
        assert any(a["assetType"] == "bookmark_metadata" and "roiDrawer" in a["options"] for a in extra["assets"])
        wrapper = load_json(r["roi_files"][1])
        assert wrapper["title"] == "test roi renamed" and wrapper["catalogId"] == "xenium-prime-mouse-pup-ffpe-v2-20251221"
        assert bf.read_colors(r["colors"]["t18-f48"])["0"] == "#FF6565"
        w = bf.write(r["settings"], fetcher=fetcher("pup"))
        res = bf.check(w["out"], settings_path=r["settings"], fetcher=fetcher("pup"))
        assert res["ok"] and res["rows"] == [], res["rows"]
        old, new = load_json(src), load_json(w["out"])
        ox, oy = bf.um(old["viewState"]["lng"], old["viewState"]["lat"])
        nx, ny = bf.um(new["viewState"]["lng"], new["viewState"]["lat"])
        assert math.hypot(ox - nx, oy - ny) < 1 and abs(old["viewState"]["zoom"] - new["viewState"]["zoom"]) < 0.01
        lay = lambda b: [(a["assetType"], a["title"], json.dumps(a["toggledOptions"]), json.dumps(a["assetUrls"]))  # noqa
                         for a in b["assets"] if a["assetType"] in ("bg", "factor", "gene")]
        assert lay(old) == lay(new)
        rr = lambda b: [(a["title"], a["options"]["color"], a["options"]["geometry"]) for a in b["assets"]  # noqa
                        if a["assetType"] == "roi"]
        assert rr(old) == rr(new)
        assert asset(old, "factor")["properties"] == asset(new, "factor")["properties"]
        # the old file against the new file's settings: the same meaning, so notes only
        res = bf.check(src, settings_path=r["settings"], fetcher=fetcher("pup"))
        assert res["ok"], res["rows"]
        # a file with given names keeps them through read and write
        s = igan_copy(d)
        st = miniyaml.loads_file(s)
        st["layers"][1]["names"] = "names3.tsv"
        s = put_settings(d, st, "named.yaml")
        first = load_json(bf.write(s, fetcher=fetcher("igan"))["out"])
        r2 = bf.read(os.path.join(d, "named.bookmark.json"), os.path.join(d, "back", "n"))
        assert list(r2["names"]) == ["t12-f48"]
        w2 = bf.write(r2["settings"], fetcher=fetcher("igan"))
        second = load_json(w2["out"])
        assert asset(first, "factor")["properties"] == asset(second, "factor")["properties"]
        assert asset(second, "factor")["alias_source"] == bf.GIVEN_ALIAS_SOURCE
        assert bf.check(w2["out"], settings_path=r2["settings"], fetcher=fetcher("igan"))["ok"]
        # an ROI with no geometry: nothing is written
        b = copy.deepcopy(first)
        next(a for a in b["assets"] if a["assetType"] == "roi")["options"].pop("geometry")
        save_json(os.path.join(d, "nogeom.json"), b)
        raises(lambda: bf.read(os.path.join(d, "nogeom.json"), os.path.join(d, "ng", "x")), "has no geometry")
        assert not os.path.exists(os.path.join(d, "ng"))
        code, so, _ = run_main(["read", src, "-o", os.path.join(d, "cli", "d")])
        assert code == 0 and "wrote " in so and "note: The Bookmark asks for a 90° rotation" in so


# ---------------------------------------------------------------- 10 scripts

def check_scripts():
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, ".playwright-mcp", "bookmark")
        r = bf.script("upload", out, bookmark=os.path.join(FIX, "pup", "downloaded_d.json"))
        with open(r["script"]) as f:
            text = f.read()
        assert "__CFG__" not in text and os.path.isfile(r["bookmark"])
        assert os.path.dirname(r["bookmark"]) == os.path.realpath(out)
        start = text.index("const CFG = ") + len("const CFG = ")
        cfg, _ = json.JSONDecoder().raw_decode(text[start:])
        assert cfg["site"] == bf.SITE_DEFAULT and cfg["catalogId"] == "xenium-prime-mouse-pup-ffpe-v2-20251221"
        assert cfg["expect"]["rois"] == 2 and cfg["expect"]["roiTitles"] == ["test roi 1", "test roi renamed"]
        assert cfg["expect"]["layers"] == 3 and cfg["expect"]["view"]["zoom"] == 13.513059712008996
        assert os.path.isfile(cfg["uiJs"]) and os.path.isfile(cfg["fiberJs"]) and cfg["file"] == r["bookmark"]
        for sel in ("CFG.site + '/datasets'", "name: 'Upload an offline bookmark file'",
                    "input[type=file][aria-label=\"Offline bookmark file\"]", "name: 'Preview', exact: true",
                    "name: 'Open bookmark'", "waitFullyLoaded", "findShapeArray", "newPage()"):
            assert sel in text, sel
        r = bf.script("download", out, save_as="session.json", title="IgAN check", site="https://main.cartoscope.app")
        with open(r["script"]) as f:
            dtext = f.read()
        assert "__CFG__" not in dtext and r["save_as"] == os.path.realpath(os.path.join(out, "session.json"))
        start = dtext.index("const CFG = ") + len("const CFG = ")
        cfg, _ = json.JSONDecoder().raw_decode(dtext[start:])
        assert cfg == {"site": "https://main.cartoscope.app", "title": "IgAN check", "description": "IgAN check",
                       "saveAs": r["save_as"]}, cfg
        for sel in ("[aria-label^=\"Save and share current work\"] button", "getByPlaceholder('Enter a bookmark title')",
                    "name: 'Download'", "waitForEvent('download'", "Enter a description for this bookmark", "saveAs(CFG.saveAs)", "No layers available"):
            assert sel in dtext, sel
        for t in (text, dtext):
            low = t.lower()
            assert "password" not in low and "name: 'create'" not in low and "name: 'sign in'" not in low
            assert "name: 'log in'" not in low and "save online'" not in low
        code, so, _ = run_main(["script", "download", "--out-dir", out, "--save-as", "x.json", "--title", "T"])
        assert code == 0 and "browser_run_code_unsafe" in so
        raises(lambda: bf.script("download", out), "needs a title")


def check_example():
    """The example settings in data/examples write and check cleanly (the Catalog read from the fixture cut)."""
    ex = os.path.join(os.path.dirname(TESTS_DIR), "data", "examples", "igan_infiltrates.bookmark.yaml")
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "igan.bookmark.json")
        r = bf.write(ex, out=out, fetcher=fetcher("igan"))
        assert [x["title"] for x in r["rois"]] == ["infiltrate 1", "infiltrate 2"] and r["notes"] == []
        f = asset(load_json(out), "factor")
        p = {q["id"]: q for q in f["properties"]}
        assert (p["13"]["alias"], p["17"]["alias"], p["23"]["alias"]) == ("T cells", "B cells", "plasma cells")
        assert f["alias_source"] == bf.GIVEN_ALIAS_SOURCE and p["13"]["color"]["r"] == 255
        res = bf.check(out, settings_path=ex, fetcher=fetcher("igan"))
        assert res["ok"] and res["rows"] == [], res["rows"]


CHECKS = [check_address, check_view_formulas, check_fetchers, check_v6b, check_against_download, check_igan,
          check_bytes, check_refusals, check_check, check_read_write, check_scripts, check_example]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_bookmark_file.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
