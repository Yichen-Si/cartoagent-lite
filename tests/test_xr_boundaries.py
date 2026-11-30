#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Phase-1 (DESIGN.md §8B). Import date: 2026-08-10.
#   Transform: author. Pins the exact behaviors fixed in the original
#   (earlier analysis code by the same author (not distributed)): ring auto-closure,
#   duplicate-cell_id dedup-by-largest, empty-geometry handling, and the
#   --within-roi / --exclude-rois filters.
"""Gate B: XR boundary parsing and spatial filtering — ring auto-closure,
dedup-by-largest, empty-geometry handling, within-ROI filter (Feature /
FeatureCollection / MultiPolygon / unsupported type / holes), exclude-ROIs filter
(default and custom thresholds), GeoJSON output shapes.

Run: python3 tests/test_xr_boundaries.py
"""

import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
FIXTURES = os.path.join(TESTS_DIR, "fixtures")

from cartoagent_lite import xr_boundaries as xr  # noqa: E402

XR_TSV = os.path.join(FIXTURES, "xr_boundaries.tsv")


def parse_cells():
    return xr.parse_boundaries_tsv(XR_TSV)


def check_ring_auto_closure(cells):
    by_id = {c["cell_id"]: c for c in cells}
    open_ring = by_id["open_ring"]
    assert len(open_ring["vertices"]) == 5, \
        f"open ring not auto-closed: {open_ring['vertices']}"
    assert open_ring["vertices"][0] == open_ring["vertices"][-1] == [0.0, 0.0]
    closed = by_id["closed_ring"]
    assert len(closed["vertices"]) == 5, "already-closed ring must be untouched"
    assert closed["vertices"][0] == closed["vertices"][-1]


def check_dedup_by_largest(cells):
    by_id = {c["cell_id"]: c for c in cells}
    assert len(cells) == 4, \
        f"expected 4 cells (7 rows − 1 dup − 1 empty − 1 closed-degenerate), got {len(cells)}"
    dup = by_id["dupcell"]
    assert dup["area"] == 400.0, f"dedup kept the smaller fragment (area {dup['area']})"
    assert dup["vertices"][0] == [40.0, 40.0], "dedup kept the wrong fragment"


def check_empty_geometry(cells):
    # Empty boundaries are SKIPPED at parse time (2026-08-10 review fix):
    # retaining them serialized as Polygon [[]] — invalid GeoJSON that can
    # fail a whole CartoScope upload batch.
    by_id = {c["cell_id"]: c for c in cells}
    assert "empty_geom" not in by_id, "empty-boundary cell must be skipped, not retained"
    assert "closed_degen" not in by_id, \
        "closed [A,B,A] ring (2 distinct positions) must be skipped, not retained"


def check_topk_parsing(cells):
    by_id = {c["cell_id"]: c for c in cells}
    assert by_id["open_ring"]["topK"] == 3
    assert by_id["closed_ring"]["topK"] is None, "topK 'NA' must parse to None"


def check_within_roi_feature_polygon(cells):
    kept = xr.filter_cells_within_roi(cells, os.path.join(FIXTURES, "parent_roi.geojson"))
    kept_ids = {c["cell_id"] for c in kept}
    assert kept_ids == {"open_ring", "closed_ring", "near_cell"}, f"kept: {kept_ids}"


def check_within_roi_fc_multipolygon(cells):
    kept = xr.filter_cells_within_roi(
        cells, os.path.join(FIXTURES, "parent_roi_multi.geojson"),
    )
    kept_ids = {c["cell_id"] for c in kept}
    assert kept_ids == {"open_ring", "closed_ring", "near_cell", "dupcell"}, \
        f"MultiPolygon second ring not honored: {kept_ids}"


def check_within_roi_unsupported_type(cells):
    # Returning every cell was a silent no-op of the requested filter; the
    # unsupported type must raise instead.
    try:
        xr.filter_cells_within_roi(cells, os.path.join(FIXTURES, "parent_point.geojson"))
    except ValueError as e:
        assert "Point" in str(e), f"error message must name the geometry type: {e}"
    else:
        raise AssertionError("unsupported geometry type must raise ValueError")


def check_within_roi_hole_refused(cells):
    # Holes were dropped by taking ring[0]: cells inside a hole are outside the
    # parent ROI, yet were kept as "within".
    try:
        xr.filter_cells_within_roi(cells, os.path.join(FIXTURES, "parent_roi_hole.geojson"))
    except ValueError as e:
        assert "hole" in str(e), f"error message must name the hole semantics: {e}"
    else:
        raise AssertionError("polygon with an interior ring must raise ValueError")


def check_exclude_rois_default_threshold(cells):
    # existing ROI centroid is (4,4): open_ring/closed_ring (5,5) and
    # near_cell (7,7) fall inside 15 units; dupcell (50,50) does not.
    kept = xr.filter_cells_exclude_existing(
        cells, os.path.join(FIXTURES, "existing_rois.geojson"), profile="pup_xenium5k",
    )
    kept_ids = {c["cell_id"] for c in kept}
    assert kept_ids == {"dupcell"}, f"default threshold 15: kept {kept_ids}"


def check_exclude_rois_no_profile(cells):
    # generalizable-gates sweep (2026-10-27): no distance and no profile refuses, naming the key (no pup default)
    from cartoagent_lite import profiles
    try:
        xr.filter_cells_exclude_existing(cells, os.path.join(FIXTURES, "existing_rois.geojson"))
    except profiles.ProfileRequired as e:
        assert "xr_boundaries.exclude_distance" in str(e), e
    else:
        raise AssertionError("the overlap filter ran with no distance and no profile")
    assert xr.exclude_distance("mosta_stereoseq") == xr.exclude_distance("pup_xenium5k") == 15.0
    try:
        xr.cell_to_cartoscope_roi(cells[0], "cat-x")
    except TypeError as e:
        assert "zoom" in str(e), e
    else:
        raise AssertionError("an ROI was built with no zoom (the pup catalog's 18 was the old default)")


def check_exclude_rois_custom_threshold(cells):
    # threshold 2: only (5,5) cells (dist ~1.41 from (4,4)) are excluded;
    # near_cell at (7,7) (dist ~4.24) survives.
    kept = xr.filter_cells_exclude_existing(
        cells, os.path.join(FIXTURES, "existing_rois.geojson"), distance_threshold=2.0,
    )
    kept_ids = {c["cell_id"] for c in kept}
    assert kept_ids == {"dupcell", "near_cell"}, f"threshold 2: kept {kept_ids}"


def check_feature_collection_output(cells):
    fc = xr.cells_to_feature_collection(cells)
    assert fc["type"] == "FeatureCollection"
    assert len(fc["features"]) == 4
    by_id = {f["properties"]["cell_id"]: f for f in fc["features"]}
    open_feat = by_id["open_ring"]
    open_cell = next(c for c in cells if c["cell_id"] == "open_ring")
    assert open_feat["properties"]["topK"] == 3
    assert open_feat["geometry"]["type"] == "Polygon"
    assert open_feat["geometry"]["coordinates"] == [open_cell["vertices"]]
    assert "topK" not in by_id["closed_ring"]["properties"], \
        "topK None must be omitted from properties"


def check_cartoscope_roi_output(cells):
    cell = next(c for c in cells if c["cell_id"] == "open_ring")
    roi = xr.cell_to_cartoscope_roi(cell, "cat-x", prefix="XR_", color="#123456", zoom=9)
    assert roi["catalogId"] == "cat-x"
    assert roi["expectedLoadingOption"] == "all"
    assert roi["zoomLevel"] == 9, "zoom must be passed through, not pinned"
    assert roi["title"] == "XR_open_ring"
    assert roi["color"] == "#123456"
    assert roi["geometry"]["geometry"]["type"] == "MultiPolygon"
    assert roi["geometry"]["geometry"]["coordinates"] == [[cell["vertices"]]]


def check_write_empty_result(cells):
    """A zero-cell run must leave a readable artifact — an empty
    FeatureCollection or an (empty) output dir — so downstream can tell 'ran,
    found nothing' from 'never ran' (codex review PR#1: exit 0 with no file)."""
    import json
    import shutil
    import tempfile
    tmpdir = tempfile.mkdtemp(prefix="xr_empty_test_")
    try:
        out = os.path.join(tmpdir, "empty.geojson")
        xr.write_empty_result(out, None)
        fc = json.load(open(out))
        assert fc == {"type": "FeatureCollection", "features": []}, fc
        outdir = os.path.join(tmpdir, "rois")
        xr.write_empty_result(None, outdir)
        assert os.path.isdir(outdir) and not os.listdir(outdir)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def check_malformed_vertices_raise(cells):
    # valid JSON, wrong SHAPE: the distinct-position floor must raise a
    # ValueError naming the cell, never an uncontextualized TypeError
    import tempfile
    fd, path = tempfile.mkstemp(suffix=".tsv")
    os.close(fd)
    try:
        with open(path, "w") as f:
            f.write("X\tY\tcell_id\tVertices\ttopK\n")
            f.write("1.0\t1.0\tbadcell\t[1, 2, 3]\tNA\n")
        try:
            xr.parse_boundaries_tsv(path)
        except ValueError as e:
            assert "badcell" in str(e), f"error lacks the cell id: {e}"
        else:
            raise AssertionError("malformed Vertices did not raise ValueError")
    finally:
        os.unlink(path)


def check_export_from_tiles(cells):
    """export_boundaries reads the cell file in Python and writes the bytes pmpoint wrote for the same region of two
    stored tiles of the public IgAN kidney Dataset (tests/fixtures/tiles); main() runs end to end on them with no
    pmpoint, notes an ignored --pmpoint-bin, and an empty region gives an empty FeatureCollection."""
    import contextlib
    import io
    import json
    import shutil
    import tempfile
    tiles = os.path.join(FIXTURES, "tiles")
    roi = os.path.join(tiles, "roi.geojson")
    tmp = tempfile.mkdtemp(prefix="xr_tiles_test_")
    saved_argv = sys.argv
    try:
        shutil.copyfile(os.path.join(tiles, "cells.pmtiles"), os.path.join(tmp, xr.BOUNDARIES_FILE))
        out = os.path.join(tmp, "cells.tsv")
        with contextlib.redirect_stderr(io.StringIO()):
            res = xr.export_boundaries(tmp, roi, out, 18)
        with open(out, "rb") as a, open(os.path.join(tiles, "cells.pmpoint.roi.vertices.tsv"), "rb") as b:
            assert a.read() == b.read(), "cell table differs from pmpoint's"
        with contextlib.redirect_stderr(io.StringIO()):
            parsed = xr.parse_boundaries_tsv(out)
        assert res["rows"] > len(parsed) > 0, (res, len(parsed))   # cells in both tiles: one row per tile
        assert all(c["vertices"][0] == c["vertices"][-1] for c in parsed)

        catalogs = os.path.join(tmp, "catalogs.json")
        with open(catalogs, "w") as fh:
            json.dump({"tiles": {"catalog_id": "cat-tiles", "s3_base": tmp, "zoom": 18,
                                 "coordinate_frame": "test", "decode_ids": {}}}, fh)
        fc_path = os.path.join(tmp, "out.geojson")
        err = io.StringIO()
        sys.argv = ["xr_boundaries.py", "--region-geojson", roi, "--dataset", "tiles", "--catalogs", catalogs,
                    "--output", fc_path, "--pmpoint-bin", "/no/such/pmpoint"]
        with contextlib.redirect_stderr(err):
            xr.main()
        assert "--pmpoint-bin is no longer used" in err.getvalue(), err.getvalue()
        fc = json.load(open(fc_path))
        assert sorted(f["properties"]["cell_id"] for f in fc["features"]) == sorted(c["cell_id"] for c in parsed)
        assert not [n for n in os.listdir(tmp) if ".part" in n], os.listdir(tmp)

        # a box with no cell: the table is empty (no header) and the result an empty FeatureCollection
        empty = os.path.join(tmp, "empty.geojson")
        sys.argv = ["xr_boundaries.py", "--bbox", "100,100,120,120", "--dataset", "tiles", "--catalogs", catalogs,
                    "--output", empty]
        with contextlib.redirect_stderr(io.StringIO()):
            xr.main()
        assert json.load(open(empty)) == {"type": "FeatureCollection", "features": []}

        # a Dataset without the cell file: one sentence, no traceback
        os.unlink(os.path.join(tmp, xr.BOUNDARIES_FILE))
        sys.argv[sys.argv.index("--bbox") + 1] = "1400,450,1700,600"
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                xr.main()
            raise AssertionError("a missing cell file did not stop")
        except SystemExit as e:
            assert str(e).startswith("error: ") and xr.BOUNDARIES_FILE in str(e), e
    finally:
        sys.argv = saved_argv
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    cells = parse_cells()
    checks = [
        check_ring_auto_closure,
        check_dedup_by_largest,
        check_empty_geometry,
        check_malformed_vertices_raise,
        check_topk_parsing,
        check_within_roi_feature_polygon,
        check_within_roi_fc_multipolygon,
        check_within_roi_unsupported_type,
        check_within_roi_hole_refused,
        check_exclude_rois_default_threshold,
        check_exclude_rois_custom_threshold,
        check_exclude_rois_no_profile,
        check_feature_collection_output,
        check_cartoscope_roi_output,
        check_write_empty_result,
        check_export_from_tiles,
    ]
    for fn in checks:
        fn(cells)
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_xr_boundaries.py ({len(checks)} checks)")


if __name__ == "__main__":
    main()
