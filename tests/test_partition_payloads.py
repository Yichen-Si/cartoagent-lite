#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A (domain partition, upload step).
#   Import date: 2026-08-16. Transform: author. OFFLINE — synthetic rings only,
#   no browser, no network. Stdlib-only (so is the script under test).
"""Gate B: scripts/partition_payloads.py — Douglas-Peucker floor, budget-loop
exhaustion, and the written-artifact guards.

Covers: a ring that reduces to a valid triangle survives (a 3-unique-vertex
floor, not 4); a genuinely degenerate ring is still rejected; an unmeetable
--target-kb aborts instead of writing an oversized payload; the reported
tolerance is the one that produced the file; features silently lost to
simplification and duplicate titles both abort; a GeoJSON with no class/domain
feature is refused (a file whose rings all degenerate still gets the geometry-loss diagnosis).

Run: python3 tests/test_partition_payloads.py
"""

import io
import json
import math
import os
import shutil
import sys
import tempfile
import contextlib

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, os.path.join(REPO_ROOT, "scripts"))

import partition_payloads as pp  # noqa: E402

SQUARE = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0], [0.0, 0.0]]
# 5 collinear points: zero area, no valid polygon at any tolerance
COLLINEAR = [[0.0, 0.0], [25.0, 0.0], [50.0, 0.0], [75.0, 0.0], [100.0, 0.0],
             [0.0, 0.0]]
# 4 distinct collinear vertices: short enough to hit the early return
COLLINEAR4 = [[0.0, 0.0], [10.0, 0.0], [20.0, 0.0], [30.0, 0.0], [0.0, 0.0]]
# a triangle carrying 3 redundant collinear points along its base
FAT_TRIANGLE = [[0.0, 0.0], [25.0, 0.0], [50.0, 0.0], [75.0, 0.0], [100.0, 0.0],
                [50.0, 60.0], [0.0, 0.0]]


def wiggly_ring(n=400, r=1000.0, wig=8.0):
    """A ring big enough that the budget loop must escalate tolerance."""
    pts = []
    for i in range(n):
        a = 2 * math.pi * i / n
        rad = r + wig * math.sin(12 * a)
        pts.append([round(rad * math.cos(a), 2), round(rad * math.sin(a), 2)])
    return pts + [pts[0]]


def feature(title, level, token, *rings):
    return {"type": "Feature",
            "geometry": {"type": "MultiPolygon", "coordinates": [[r] for r in rings]},
            "properties": {"title": title, "level": level, "class_token": token}}


def write_geojson(path, feats):
    with open(path, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": feats}, fh)
    return path


def run_main(argv):
    """pp.main with stdout captured -> (stdout, SystemExit or None)."""
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out):
            pp.main(argv)
    except SystemExit as e:
        return out.getvalue(), e
    return out.getvalue(), None


def expect_exit(argv, needle, out_path, label):
    text, exc = run_main(argv)
    assert exc is not None, f"{label}: expected SystemExit, got {text!r}"
    assert needle in str(exc), f"{label}: message lacks {needle!r}: {exc}"
    assert not os.path.exists(out_path), f"{label}: wrote {out_path} anyway"


def check_dp_triangle_floor():
    ring = pp.dp_simplify(FAT_TRIANGLE, 20.0)
    assert ring is not None, "triangle rejected — the floor is still 4 vertices"
    assert ring[0] == ring[-1], "closure lost"
    assert len(set(map(tuple, ring[:-1]))) == 3, ring
    assert pp.dp_simplify(COLLINEAR, 20.0) is None, "zero-area ring accepted"
    # <= 4 vertices used to short-circuit past BOTH the simplification and the
    # floor, so a degenerate short ring was emitted unchecked
    assert pp.dp_simplify(COLLINEAR4, 20.0) is None, \
        "4-vertex collinear ring accepted — the early return still skips the floor"
    assert pp.dp_simplify(SQUARE, 20.0) == SQUARE, "short valid ring must survive"


def check_budget_exhaustion_aborts(tmp):
    gj = write_geojson(os.path.join(tmp, "big.geojson"), [
        feature("DOM.C01/D001", "domain", "C01", wiggly_ring()),
        feature("DOM.C01", "class", "C01", wiggly_ring()),
    ])
    out = os.path.join(tmp, "unmeetable.js")
    # the needle pins the CAP RUNG: 5.0 * 1.6**k lands on 134.2 then 214.7, so a
    # bare `tol *= 1.6` ladder gives up without ever testing the 200 um cap
    expect_exit(["--geojson", gj, "--catalog-id", "cat-x", "--out", out,
                 "--target-kb", "0.05"], "at the 200.0 um tolerance ceiling",
                out, "unmeetable budget")


def check_reported_tolerance_is_the_one_used(tmp):
    gj = write_geojson(os.path.join(tmp, "wiggly.geojson"), [
        feature("DOM.C01/D001", "domain", "C01", wiggly_ring()),
        feature("DOM.C01", "class", "C01", wiggly_ring()),
    ])
    out = os.path.join(tmp, "fits.js")
    text, exc = run_main(["--geojson", gj, "--catalog-id", "cat-x", "--out", out,
                          "--target-kb", "1.5"])
    assert exc is None, exc
    tol = float(text.split("at tolerance ")[1].split(" um")[0])
    assert tol > 5.0, f"expected the loop to escalate past the 5 um start: {text}"
    body = open(out).read()[len("window._up = "):-1]
    again, _ = pp.build(gj, "cat-x", 18, tol)
    assert body == json.dumps(again, separators=(",", ":")), \
        f"printed tolerance {tol} does not reproduce the written payload"


def check_dropped_feature_aborts(tmp):
    gj = write_geojson(os.path.join(tmp, "degenerate.geojson"), [
        feature("DOM.C01/D001", "domain", "C01", COLLINEAR),
        feature("DOM.C01", "class", "C01", SQUARE),
    ])
    out = os.path.join(tmp, "dropped.js")
    expect_exit(["--geojson", gj, "--catalog-id", "cat-x", "--out", out],
                "DOM.C01/D001", out, "silently dropped feature")


def check_partial_part_loss_aborts(tmp):
    """A MultiPolygon that loses SOME parts must abort too — the loss shrinks
    the payload, which used to help the budget loop 'succeed'."""
    gj = write_geojson(os.path.join(tmp, "partial.geojson"), [
        feature("DOM.C01/D001", "domain", "C01", SQUARE, COLLINEAR),
        feature("DOM.C01", "class", "C01", SQUARE),
    ])
    out = os.path.join(tmp, "partial.js")
    expect_exit(["--geojson", gj, "--catalog-id", "cat-x", "--out", out],
                "DOM.C01/D001 (1/2 parts)", out, "partial part loss")


def check_target_kb_at_item_limit_refused(tmp):
    gj = write_geojson(os.path.join(tmp, "ok.geojson"), [
        feature("DOM.C01/D001", "domain", "C01", SQUARE),
        feature("DOM.C01", "class", "C01", SQUARE),
    ])
    out = os.path.join(tmp, "over_limit.js")
    expect_exit(["--geojson", gj, "--catalog-id", "cat-x", "--out", out,
                 "--target-kb", "400"], "400 KB item limit", out, "--target-kb 400")


def check_duplicate_titles_abort(tmp):
    gj = write_geojson(os.path.join(tmp, "dups.geojson"), [
        feature("DOM.C01/D001", "domain", "C01", SQUARE),
        feature("DOM.C01/D001", "domain", "C01", SQUARE),
        feature("DOM.C01", "class", "C01", SQUARE),
    ])
    out = os.path.join(tmp, "dups.js")
    expect_exit(["--geojson", gj, "--catalog-id", "cat-x", "--out", out],
                "duplicate payload titles", out, "duplicate titles")


def check_zero_payload_refused(tmp):
    """A GeoJSON with no class/domain feature (a thin-tier GeoJSON: level thin) converts to
    zero payloads; the converter must refuse, name the levels present, and write nothing —
    it used to print 'WROTE ...: 0 payloads' (deep review 2026-09-13)."""
    gj = os.path.join(tmp, "thin.geojson")
    out = os.path.join(tmp, "thin.js")
    write_geojson(gj, [feature("THIN.F1/T001", "thin", "F1", SQUARE)])
    try:
        pp.main(["--geojson", gj, "--catalog-id", "cat", "--out", out])
        raise AssertionError("zero payloads were written")
    except SystemExit as e:
        assert "no payload" in str(e) and "'thin'" in str(e), e
    assert not os.path.exists(out), "nothing may be written on refusal"
    # an eligible feature whose only ring is degenerate must still get the geometry-loss diagnosis, not "no payload" (Codex on PR #29)
    gj2 = os.path.join(tmp, "degenerate_only.geojson")
    write_geojson(gj2, [feature("DOM.A", "class", "A", COLLINEAR)])
    try:
        pp.main(["--geojson", gj2, "--catalog-id", "cat", "--out", out])
        raise AssertionError("a degenerate-only partition was written")
    except SystemExit as e:
        assert "lost polygon parts" in str(e) and "no payload" not in str(e), e
    assert not os.path.exists(out)


def main():
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_payloads_test_")
    try:
        check_dp_triangle_floor()
        print("  ok: dp_triangle_floor")
        check_budget_exhaustion_aborts(tmp)
        print("  ok: budget_exhaustion_aborts")
        check_reported_tolerance_is_the_one_used(tmp)
        print("  ok: reported_tolerance_is_the_one_used")
        check_dropped_feature_aborts(tmp)
        print("  ok: dropped_feature_aborts")
        check_partial_part_loss_aborts(tmp)
        print("  ok: partial_part_loss_aborts")
        check_target_kb_at_item_limit_refused(tmp)
        print("  ok: target_kb_at_item_limit_refused")
        check_duplicate_titles_abort(tmp)
        print("  ok: duplicate_titles_abort")
        check_zero_payload_refused(tmp)
        print("  ok: zero_payload_refused")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("PASS tests/test_partition_payloads.py (8 checks)")


if __name__ == "__main__":
    main()
