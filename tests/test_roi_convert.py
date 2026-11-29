#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Phase-1 (DESIGN.md §8B). Import date: 2026-08-10.
#   Transform: author. Pins the CartoScope-native ROI JSON emitted by
#   cartoagent_lite/roi_convert.py (format identical to the original converter in
#   earlier analysis code by the same author (not distributed)).
"""Gate B: polygon TSV -> CartoScope-native ROI JSON round-trip — field set,
MultiPolygon nesting depth, coordinate passthrough precision; ring closure,
short-vertex skip (<3 vertices) and duplicate-id dedup-by-largest (parity with
the sibling reader xr_boundaries.parse_boundaries_tsv); CLI wiring (explicit
--catalog-id and registry-driven --dataset modes).

Run: python3 tests/test_roi_convert.py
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
FIXTURES = os.path.join(TESTS_DIR, "fixtures")

from cartoagent_lite import roi_convert as rc  # noqa: E402

POLY_TSV = os.path.join(FIXTURES, "polygons.tsv")

EXPECTED_FIELDS = {
    "catalogId", "expectedLoadingOption", "zoomLevel", "title", "color", "geometry",
}


def fixture_vertices(cell_id):
    """Expected vertices parsed straight from the fixture TSV (no duplication)."""
    with open(POLY_TSV) as f:
        header = f.readline().rstrip().split("\t")
        for line in f:
            toks = line.rstrip().split("\t")
            if toks[header.index("cell_id")] == cell_id:
                return json.loads(toks[header.index("Vertices")])
    raise AssertionError(f"fixture row {cell_id} not found")


def check_convert_roundtrip(tmpdir):
    outdir = os.path.join(tmpdir, "rois_direct")
    n = rc.convert(POLY_TSV, outdir, "test-catalog", prefix="roi_", zoom=5)
    assert n == 2, f"expected 2 files written, got {n}"
    files = sorted(os.listdir(outdir))
    assert files == ["roi_cellA.geojson", "roi_cellB.geojson"], f"files: {files}"

    with open(os.path.join(outdir, "roi_cellA.geojson")) as f:
        roi = json.load(f)

    # field set
    assert set(roi) == EXPECTED_FIELDS, f"field set: {sorted(roi)}"
    assert roi["catalogId"] == "test-catalog"
    assert roi["expectedLoadingOption"] == "all"
    assert roi["zoomLevel"] == 5
    assert roi["title"] == "roi_cellA"
    assert roi["color"] == "#BBBBBB"

    # MultiPolygon nesting depth: Feature -> MultiPolygon -> [[vertices]]
    geom = roi["geometry"]
    assert geom["type"] == "Feature"
    assert geom["properties"] == {}
    assert geom["geometry"]["type"] == "MultiPolygon"
    coords = geom["geometry"]["coordinates"]
    assert len(coords) == 1 and len(coords[0]) == 1, \
        f"nesting depth wrong: outer {len(coords)}, inner {len(coords[0])}"

    # coordinate passthrough precision (exact float equality after round-trip)
    expected = fixture_vertices("cellA")
    assert coords[0][0] == expected, "coordinate values not passed through exactly"
    assert coords[0][0][0][0] == -8238310.123456789, "float precision lost"


def check_build_roi_json():
    verts = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 0.0]]
    roi = rc.build_roi_json("cid", "title1", verts, "#FF0000", 3)
    assert set(roi) == EXPECTED_FIELDS
    assert roi["zoomLevel"] == 3
    assert roi["geometry"]["geometry"]["coordinates"] == [[verts]]


def roi_vertices(path):
    """The single ring of a written ROI file: Feature -> MultiPolygon [[ring]]."""
    with open(path) as f:
        return json.load(f)["geometry"]["geometry"]["coordinates"][0][0]


def check_edge_cases(tmpdir):
    """Ring closure, short-vertex skip, dedup-by-largest, written-file count.

    The sibling reader of the same producer (xr_boundaries.parse_boundaries_tsv)
    has always had these guards; convert() shipped without them. Rows with 1-2
    vertices are skipped alongside the empty ones: they cannot form a
    LinearRing, and a 1-vertex row even "closes" against itself. The floor
    counts DISTINCT positions, so a row already written closed ([A, B, A])
    is skipped too instead of shipping a 3-position ring.
    """
    outdir = os.path.join(tmpdir, "rois_edge")
    n = rc.convert(os.path.join(FIXTURES, "polygons_edge.tsv"), outdir, "test-catalog")
    files = sorted(os.listdir(outdir))
    assert files == ["roi_dupC.geojson", "roi_openA.geojson"], \
        f"empty- and short-vertex rows must be skipped and dupC written once: {files}"
    assert "roi_shortD.geojson" not in files, \
        "2-vertex row was written as an invalid LinearRing"
    assert "roi_closedE.geojson" not in files, \
        "closed [A,B,A] row (2 distinct positions) was written as an " \
        "invalid 3-position LinearRing"
    assert n == 2, f"return must count files written, not input rows: got {n}"

    open_ring = roi_vertices(os.path.join(outdir, "roi_openA.geojson"))
    assert len(open_ring) == 5 and open_ring[0] == open_ring[-1] == [0.0, 0.0], \
        f"open ring not closed: {open_ring}"

    dup = roi_vertices(os.path.join(outdir, "roi_dupC.geojson"))
    assert dup[0] == [40.0, 40.0], f"dedup kept the smaller fragment: {dup}"


def check_invalid_vertices_json(tmpdir):
    outdir = os.path.join(tmpdir, "rois_bad")
    try:
        rc.convert(os.path.join(FIXTURES, "polygons_bad.tsv"), outdir, "test-catalog")
    except ValueError as e:
        assert "line 2" in str(e), f"error message lacks line number: {e}"
    else:
        raise AssertionError("invalid Vertices JSON did not raise ValueError")


def check_malformed_vertex_shape(tmpdir):
    # valid JSON, wrong SHAPE: [1, 2, 3] is not a list of [x, y] pairs — the
    # distinct-position floor must raise a contextual ValueError (column +
    # line), never an uncontextualized TypeError
    bad = os.path.join(tmpdir, "polygons_shape.tsv")
    with open(bad, "w") as f:
        f.write("cell_id\tVertices\ncellX\t[1, 2, 3]\n")
    try:
        rc.convert(bad, os.path.join(tmpdir, "rois_shape"), "test-catalog")
    except ValueError as e:
        assert "line 2" in str(e), f"error message lacks line number: {e}"
    else:
        raise AssertionError("malformed vertex shape did not raise ValueError")


def _run_cli(extra_args):
    env = {k: v for k, v in os.environ.items() if k != "CARTOAGENT_LITE_CATALOGS"}
    return subprocess.run(
        [sys.executable, "-m", "cartoagent_lite.roi_convert"] + extra_args,
        cwd=REPO_ROOT, env=env, capture_output=True, text=True,
    )


def check_cli_explicit_catalog_id(tmpdir):
    outdir = os.path.join(tmpdir, "rois_cli")
    p = _run_cli(["--tsv", POLY_TSV, "--outdir", outdir, "--catalog-id", "cli-cat"])
    assert p.returncode == 0, f"CLI failed: {p.stderr}"
    with open(os.path.join(outdir, "roi_cellB.geojson")) as f:
        roi = json.load(f)
    assert roi["catalogId"] == "cli-cat"
    assert roi["zoomLevel"] == 18, "explicit --catalog-id mode must keep the zoom-18 fallback"


def check_cli_registry_mode(tmpdir):
    outdir = os.path.join(tmpdir, "rois_cli_registry")
    p = _run_cli([
        "--tsv", POLY_TSV, "--outdir", outdir,
        "--dataset", "alpha",
        "--catalogs", os.path.join(FIXTURES, "catalogs_alpha.json"),
    ])
    assert p.returncode == 0, f"CLI failed: {p.stderr}"
    with open(os.path.join(outdir, "roi_cellA.geojson")) as f:
        roi = json.load(f)
    assert roi["catalogId"] == "cat-alpha", "catalog_id not taken from registry"
    assert roi["zoomLevel"] == 7, "zoom not taken from registry"


def check_cli_requires_catalog_source(tmpdir):
    p = _run_cli(["--tsv", POLY_TSV, "--outdir", os.path.join(tmpdir, "x")])
    assert p.returncode != 0, "CLI must fail without --catalog-id or --dataset"


def main():
    tmpdir = tempfile.mkdtemp(prefix="cartoagent_lite_roiconv_test_")
    try:
        check_convert_roundtrip(tmpdir)
        print("  ok: convert_roundtrip_fields_nesting_precision")
        check_build_roi_json()
        print("  ok: build_roi_json_shape")
        check_edge_cases(tmpdir)
        print("  ok: ring_closure_short_skip_dedup_filecount")
        check_invalid_vertices_json(tmpdir)
        print("  ok: invalid_vertices_json_valueerror")
        check_malformed_vertex_shape(tmpdir)
        print("  ok: malformed_vertex_shape_valueerror")
        check_cli_explicit_catalog_id(tmpdir)
        print("  ok: cli_explicit_catalog_id_zoom18_fallback")
        check_cli_registry_mode(tmpdir)
        print("  ok: cli_registry_mode")
        check_cli_requires_catalog_source(tmpdir)
        print("  ok: cli_requires_catalog_source")
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    print("PASS tests/test_roi_convert.py (8 checks)")


if __name__ == "__main__":
    main()
