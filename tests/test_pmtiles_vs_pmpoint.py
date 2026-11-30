#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (the Python reader of polygon PMTiles). Transform: author.
"""The Python reader against the pmpoint program itself: `pmtiles_read.polygon_table` must write the bytes that
`pmpoint export-polygon` writes. It runs where a pmpoint is found (`--pmpoint PATH`, else `pmpoint` on PATH)
and otherwise says so and passes; tests/test_pmtiles_read.py compares with tables pmpoint wrote earlier, everywhere.

Compared: the two-tile fixtures (whole, with a region file, with and without vertices) and a made-up archive with
a hole, a polygon in two parts, every attribute type and regions that cut it.

    python3 tests/test_pmtiles_vs_pmpoint.py            # offline
    python3 tests/test_pmtiles_vs_pmpoint.py --online   # also a 500 µm box of the public IgAN kidney Dataset
    python3 tests/test_pmtiles_vs_pmpoint.py --pmpoint /path/to/pmpoint
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))
sys.path.insert(0, TESTS_DIR)

import pmtiles_toy as toy  # noqa: E402
from cartoagent_lite import pmtiles_read as T  # noqa: E402

FIX = os.path.join(TESTS_DIR, "fixtures", "tiles")
PUBLIC = ("https://cartostore.s3.amazonaws.com/data/batch=2026_05/xenium-geo-public-dataset-collection/"
          "xenium-human-kidney-igan-bull2024-20260615-sc")
Z, X0, Y0 = 18, 131080, 131060


def find_pmpoint():
    named = sys.argv[sys.argv.index("--pmpoint") + 1] if "--pmpoint" in sys.argv[1:-1] else None
    if named:
        return named if os.path.isfile(named) and os.access(named, os.X_OK) else None
    return shutil.which("pmpoint")


def read(path):
    with open(path, "rb") as fh:
        return fh.read()


def pmpoint_table(pmpoint, source, out, roi=None, vertices=True):
    cmd = [pmpoint, "export-polygon", "--in", source, "--out-tsv", out]
    if roi:
        cmd += ["--polygon", roi]
    if vertices:
        cmd.append("--write-vertices")
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, f"pmpoint failed: {r.stderr[-400:]}"


def compare(pmpoint, tmp, label, source, roi=None, vertices=True):
    theirs, ours = os.path.join(tmp, "pmpoint.tsv"), os.path.join(tmp, "reader.tsv")
    pmpoint_table(pmpoint, source, theirs, roi, vertices)
    res = T.polygon_table(source, ours, roi_file=roi, vertices=vertices)
    a, b = read(theirs), read(ours)
    assert a == b, f"{label}: the reader wrote {len(b)} bytes, pmpoint {len(a)}; they differ"
    print(f"  ok {label}: {res['rows']} rows, {len(a)} bytes, the same")
    return a


def square(u, v, side=100):
    return [(u, v), (u + side, v), (u + side, v + side), (u, v + side)]


def made_up(tmp):
    west = toy.vector_tile([{"name": "toy", "features": [
        {"id": 1, "attrs": {"name": "a1", "n": 3, "share": ("float", 0.25), "lon": 1.0, "lat": 2.0, "flag": True},
         "rings": [square(4000, 100, 200)]},
        {"id": 2, "attrs": {"name": "hole", "n": ("sint", -4)},
         "rings": [square(100, 100, 400), [(200, 200), (200, 300), (300, 300)]]},
        {"id": 3, "attrs": {"name": "a3", "n": ("uint", 7), "share": 1 / 3, "note": ""},
         "rings": [[(1000, 1000), (1400, 1000), (1200, 1300)]]}]}])
    east = toy.vector_tile([{"name": "toy", "features": [
        {"id": 1, "attrs": {"name": "a1", "n": 3, "share": ("float", 0.25), "lon": 1.0, "lat": 2.0, "flag": True},
         "rings": [square(-96, 100, 200)]},
        {"id": 4, "attrs": {"name": "two parts", "n": -1}, "rings": [square(500, 500), square(900, 900)]},
        {"id": 5, "attrs": {"name": "a5", "n": ("int", -9), "flag": False, "note": "x", "share": 12345.678912345},
         "rings": [square(2000, 2000, 50)]}]}])
    south = toy.vector_tile([{"name": "toy", "features": [
        {"id": 6, "attrs": {"name": "a6"}, "rings": [square(10, 10, 20)]}]}])
    fields = {k: "String" for k in ("name", "n", "share", "lon", "lat", "flag", "note")}
    path = os.path.join(tmp, "made-up.pmtiles")
    toy.write_archive(path, {(Z, X0, Y0): west, (Z, X0 + 1, Y0): east, (Z, X0 - 1, Y0 + 1): south},
                      metadata={"vector_layers": [{"id": "toy", "fields": fields}]})
    ox, oy, size = T.tile_origin(Z, X0, Y0)
    s = size / 4096

    def box(u0, v0, u1, v1):
        return [[ox + u0 * s, oy - v1 * s], [ox + u1 * s, oy - v1 * s], [ox + u1 * s, oy - v0 * s],
                [ox + u0 * s, oy - v0 * s], [ox + u0 * s, oy - v1 * s]]

    rois = {"a corner": [box(1150, 1250, 1250, 1400)], "inside, no vertex": [box(1150, 1050, 1250, 1100)],
            "across the tile edge": [box(3950, 50, 4250, 350)],
            "two regions": [box(1150, 1250, 1250, 1400), box(6000, 1900, 6300, 2200)],
            "all": [box(-5000, -100, 9000, 5000)]}
    files = {}
    for label, rings in rois.items():
        files[label] = os.path.join(tmp, label.replace(" ", "_").replace(",", "") + ".geojson")
        with open(files[label], "w") as fh:
            json.dump({"type": "FeatureCollection", "features": [
                {"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [r]}}
                for r in rings]}, fh)
    return path, files


def main():
    pmpoint = find_pmpoint()
    if not pmpoint:
        print("  not run: the comparison with pmpoint (no pmpoint program here; give --pmpoint PATH or put "
              "pmpoint on PATH)")
        print("test_pmtiles_vs_pmpoint: nothing to compare")
        return
    tmp = tempfile.mkdtemp(prefix="pmtiles_vs_pmpoint_")
    try:
        roi = os.path.join(FIX, "roi.geojson")
        for name, table, kw in (("cells", "cells.pmpoint.vertices.tsv", {}),
                                ("cells", "cells.pmpoint.roi.vertices.tsv", {"roi": roi}),
                                ("hexagons", "hexagons.pmpoint.tsv", {"vertices": False}),
                                ("hexagons", "hexagons.pmpoint.roi.vertices.tsv", {"roi": roi}),
                                ("cells", None, {"roi": roi, "vertices": False}),
                                ("hexagons", None, {})):
            got = compare(pmpoint, tmp, f"fixture {name}, {'a region file' if 'roi' in kw else 'whole'}"
                          f"{'' if kw.get('vertices', True) else ', no vertices'}", os.path.join(FIX, name + ".pmtiles"), **kw)
            if table:
                assert got == read(os.path.join(FIX, table)), f"{table} is not what this pmpoint writes"
        path, rois = made_up(tmp)
        whole = compare(pmpoint, tmp, "made-up archive, whole", path)
        assert whole.count(b"\n") == 6, "five rows: no row for the hole or the polygon in two parts"
        compare(pmpoint, tmp, "made-up archive, no vertices", path, vertices=False)
        for label, f in rois.items():
            compare(pmpoint, tmp, f"made-up archive, region '{label}'", path, roi=f)
        if "--online" in sys.argv[1:]:
            box = os.path.join(tmp, "box500.geojson")
            with open(box, "w") as fh:
                json.dump({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {}, "geometry": {
                    "type": "Polygon", "coordinates": [[[700, 3700], [1200, 3700], [1200, 4200], [700, 4200],
                                                        [700, 3700]]]}}]}, fh)
            for name in ("xeniumranger-boundaries", "t12-f48"):
                compare(pmpoint, tmp, f"public {name}, 500 µm box", f"{PUBLIC}/{name}.pmtiles", roi=box)
                compare(pmpoint, tmp, f"public {name}, 500 µm box, no vertices", f"{PUBLIC}/{name}.pmtiles",
                        roi=box, vertices=False)
        else:
            print("  not run: the 500 µm box of the public Dataset (needs the network; pass --online)")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("test_pmtiles_vs_pmpoint: all checks passed")


if __name__ == "__main__":
    main()
