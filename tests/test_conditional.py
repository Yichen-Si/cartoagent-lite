#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Phase-2 (DESIGN.md §8B + §9 Phase-2 gate).
#   Import date: 2026-08-10. Transform: author. OFFLINE — synthetic fixtures only,
#   no outside program, no network. The live browser-parity evidence for the
#   attribution rule lives in docs/conditional_parity.md.
"""Gate B: cartoagent_lite.conditional attribution behaviour on a synthetic fixture.

Covers: per-(ROI, factor, gene) grouping; the factor-absent empty result;
ROI-boundary membership (shared edge + overlapping ROIs counted independently);
the multi-factor path; decode-layer column selection and NA handling; gzip input;
row ordering and TSV output.

Run: python3 tests/test_conditional.py
"""

import gzip
import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import conditional as cond  # noqa: E402
from cartoagent_lite.roi_annotate import load_roi_geojson  # noqa: E402

ROIS_GEOJSON = os.path.join(TESTS_DIR, "fixtures", "conditional_rois.geojson")
TRANSCRIPTS = os.path.join(TESTS_DIR, "fixtures", "conditional_transcripts.tsv")
DECODE = "demo-f8-p18-a6"

# Fixture layout (see fixtures/conditional_{rois.geojson,transcripts.tsv}):
#   ROI A = [0,10]x[0,10], ROI B = [8,18]x[0,10]  -> overlap strip 8 <= x <= 10
#   ROI C = [100,110]x[100,110]                   -> holds nothing
#   demo-f8 factor 3: Gapdh(2,2) Gapdh(3,3) Actb(4,4) [A]; Sox9(9,5) [A+B];
#                     Mmp13(15,5) [B]; Ihh(50,50) [outside]
#   demo-f8 factor 7: Col2a1(5,5) [A]; Spp1(10,5) [exactly on A's right edge]
#   demo-f8 NA:       Runx2(2,6) [A, unassigned]


def load_rois():
    return load_roi_geojson(ROIS_GEOJSON)


def check_grouping():
    """Counts group by (ROI, factor, gene); repeats of a gene accumulate."""
    rois = load_rois()
    counts, posteriors, stats = cond.attribute_conditional(TRANSCRIPTS, rois, DECODE)

    assert counts["A"][3] == {"Gapdh": 2, "Actb": 1, "Sox9": 1}, counts["A"][3]
    assert counts["A"][7] == {"Col2a1": 1}, counts["A"][7]
    assert counts["B"][3] == {"Sox9": 1, "Mmp13": 1}, counts["B"][3]

    # posterior_sum accumulates P1 over exactly the transcripts that were counted
    assert abs(posteriors["A"][3]["Gapdh"] - 1.4) < 1e-9, posteriors["A"][3]
    assert abs(posteriors["A"][3]["Actb"] - 0.7) < 1e-9, posteriors["A"][3]

    # Ihh at (50,50) is outside every ROI and must not appear anywhere.
    for roi in counts:
        for fid in counts[roi]:
            assert "Ihh" not in counts[roi][fid], (roi, fid, counts[roi][fid])

    # 9 fixture rows; 7 fall inside >= 1 ROI (Ihh outside, Spp1 in B only -> inside);
    # Runx2 is inside A but has NA assignment.
    assert stats["n_rows"] == 9, stats
    assert stats["n_in_roi"] == 8, stats
    assert stats["n_unassigned"] == 1, stats
    assert "Runx2" not in counts["A"].get(3, {}), counts["A"]


def check_factor_absent_is_empty_not_missing():
    """A requested factor with nothing attributed is an explicit empty dict."""
    rois = load_rois()
    counts, posteriors, _ = cond.attribute_conditional(
        TRANSCRIPTS, rois, DECODE, factor_ids=[3, 99],
    )
    for roi in ("A", "B", "C"):
        assert 99 in counts[roi], f"requested factor 99 dropped from {roi}: {counts[roi]}"
        assert counts[roi][99] == {}, counts[roi][99]
        assert posteriors[roi][99] == {}, posteriors[roi][99]
    # ROI C contains no transcripts at all -> every requested factor empty.
    assert counts["C"][3] == {}, counts["C"][3]
    # ...and a factor that was NOT requested must not appear at all.
    assert 7 not in counts["A"], counts["A"]

    # min_count=0 surfaces the empty pairs as blank-gene rows; the default hides them.
    rows = list(cond.conditional_rows(counts, posteriors, min_count=0))
    assert ("C", 99, "", 0, 0.0) in rows, rows
    assert ("A", 99, "", 0, 0.0) in rows, rows
    kept = list(cond.conditional_rows(counts, posteriors))
    assert all(r[2] != "" for r in kept), kept


def check_boundary_membership():
    """Shared-edge and overlap semantics are explicit, not incidental."""
    rois = load_rois()
    counts, _, _ = cond.attribute_conditional(TRANSCRIPTS, rois, DECODE)

    # Sox9 at (9,5) is in the A/B overlap: counted independently by BOTH ROIs
    # (no first-match break -- the browser computes each ROI's grid on its own).
    assert counts["A"][3]["Sox9"] == 1, counts["A"][3]
    assert counts["B"][3]["Sox9"] == 1, counts["B"][3]

    # Spp1 at (10,5) sits exactly on A's right edge x=10, which is interior to B.
    # Ray casting (cartoagent_lite.roi_annotate.point_in_polygon) excludes the on-edge point
    # from A and includes it in B. Pinned so a membership-rule change is loud.
    assert "Spp1" not in counts["A"].get(7, {}), counts["A"].get(7)
    assert counts["B"][7] == {"Spp1": 1}, counts["B"].get(7)


def check_multi_factor_path():
    """Multiple requested factors are returned together and never mix."""
    rois = load_rois()
    multi, _, _ = cond.attribute_conditional(
        TRANSCRIPTS, rois, DECODE, factor_ids=[3, 7],
    )
    assert set(multi["A"]) == {3, 7}, multi["A"]
    assert multi["A"][3] == {"Gapdh": 2, "Actb": 1, "Sox9": 1}, multi["A"][3]
    assert multi["A"][7] == {"Col2a1": 1}, multi["A"][7]

    # Requesting one factor at a time must give the same per-factor answer.
    for fid in (3, 7):
        single, _, _ = cond.attribute_conditional(
            TRANSCRIPTS, rois, DECODE, factor_ids=[fid],
        )
        assert single["A"][fid] == multi["A"][fid], (fid, single["A"], multi["A"])
        assert single["B"].get(fid, {}) == multi["B"].get(fid, {}), fid


def check_decode_layer_selection():
    """The decode layer is chosen by column name, not position; a bad id is loud."""
    rois = load_rois()
    other, _, _ = cond.attribute_conditional(TRANSCRIPTS, rois, "other-f4-p18-a6")
    # The other layer assigns Gapdh/Gapdh -> 1, Actb/Col2a1 -> 2, Sox9 -> 3 ...
    assert other["A"][1] == {"Gapdh": 2, "Runx2": 1}, other["A"].get(1)
    assert other["A"][2] == {"Actb": 1, "Col2a1": 1}, other["A"].get(2)
    assert other["A"][3] == {"Sox9": 1}, other["A"].get(3)

    try:
        cond.attribute_conditional(TRANSCRIPTS, rois, "no-such-layer")
    except ValueError as exc:
        assert "no-such-layer_K1" in str(exc), str(exc)
        assert DECODE + "_K1" in str(exc), str(exc)  # names the layers present
    else:
        raise AssertionError("missing decode layer did not raise")


def check_gzip_input(tmpdir):
    """A .gz export gives byte-identical attribution to the plain one."""
    gz_path = os.path.join(tmpdir, "transcripts.tsv.gz")
    with open(TRANSCRIPTS, "rb") as src, gzip.open(gz_path, "wb") as dst:
        shutil.copyfileobj(src, dst)
    rois = load_rois()
    plain, _, _ = cond.attribute_conditional(TRANSCRIPTS, rois, DECODE)
    gz, _, _ = cond.attribute_conditional(gz_path, rois, DECODE)
    assert plain == gz, (plain, gz)


def check_rows_and_tsv(tmpdir):
    """Row order (count desc, gene asc) and the output TSV schema."""
    rois = load_rois()
    counts, posteriors, _ = cond.attribute_conditional(
        TRANSCRIPTS, rois, DECODE, factor_ids=[3],
    )
    rows = [r for r in cond.conditional_rows(counts, posteriors) if r[0] == "A"]
    assert [(r[2], r[3]) for r in rows] == [("Gapdh", 2), ("Actb", 1), ("Sox9", 1)], rows

    out = os.path.join(tmpdir, "conditional.tsv")
    n = cond.write_conditional_tsv(out, cond.conditional_rows(counts, posteriors))
    with open(out) as f:
        lines = f.read().strip().split("\n")
    assert lines[0] == "roi\tfactor_id\tgene\tcount\tposterior_sum", lines[0]
    assert n == len(lines) - 1, (n, len(lines))
    assert lines[1].split("\t")[:4] == ["A", "3", "Gapdh", "2"], lines[1]
    assert abs(float(lines[1].split("\t")[4]) - 1.4) < 1e-6, lines[1]


def check_filter_geojson():
    """The region that is read = one small bbox per ROI, margin applied."""
    rois = load_rois()
    fc = cond.roi_filter_geojson(rois, margin=2.0)
    assert fc["type"] == "FeatureCollection"
    assert len(fc["features"]) == 3, fc
    names = [f["properties"]["name"] for f in fc["features"]]
    assert names == ["A", "B", "C"], names
    ring = fc["features"][0]["geometry"]["coordinates"][0]
    assert ring[0] == ring[-1], ring                      # closed
    assert len(ring) == 5, ring                            # axis-aligned box
    xs = [p[0] for p in ring]
    ys = [p[1] for p in ring]
    assert (min(xs), max(xs), min(ys), max(ys)) == (-2.0, 12.0, -2.0, 12.0), ring
    # C is far away: it stays its own small box, never merged into one huge bbox.
    cxs = [p[0] for p in fc["features"][2]["geometry"]["coordinates"][0]]
    assert (min(cxs), max(cxs)) == (98.0, 112.0), fc["features"][2]
    json.dumps(fc)  # must be JSON-serialisable: its hash binds a kept table to the request

    try:
        cond.roi_filter_geojson([])
    except ValueError:
        pass
    else:
        raise AssertionError("empty ROI list did not raise")


def check_cache_meta(tmpdir):
    """The transcript-cache request binding: a matching sidecar passes, a
    mismatched one is refused naming the differing key, and a cache with no
    sidecar is refused as unverifiable (codex review PR#2: reusing a cache
    exported for different ROIs silently returned partial counts)."""
    cache = os.path.join(tmpdir, "cache.tsv.gz")
    open(cache, "w").write("x")
    meta = {"catalog_id": "cat", "zoom": 18, "margin": 2.0, "region_sha256": "aa"}
    json.dump(meta, open(cache + ".meta.json", "w"))
    cond.check_cache_meta(cache, dict(meta))  # exact match passes

    try:
        cond.check_cache_meta(cache, dict(meta, zoom=19))
    except SystemExit as e:
        assert "zoom" in str(e) and "DIFFERENT" in str(e), e
    else:
        raise AssertionError("mismatched zoom did not raise")

    os.unlink(cache + ".meta.json")
    try:
        cond.check_cache_meta(cache, dict(meta))
    except SystemExit as e:
        assert "sidecar" in str(e), e
    else:
        raise AssertionError("missing sidecar did not raise")


def main():
    tmpdir = tempfile.mkdtemp(prefix="cartoagent_lite_conditional_test_")
    try:
        check_grouping()
        print("  ok: attribution_grouping")
        check_factor_absent_is_empty_not_missing()
        print("  ok: factor_absent_empty_result")
        check_boundary_membership()
        print("  ok: roi_boundary_membership")
        check_multi_factor_path()
        print("  ok: multi_factor_path")
        check_decode_layer_selection()
        print("  ok: decode_layer_selection")
        check_gzip_input(tmpdir)
        print("  ok: gzip_input")
        check_rows_and_tsv(tmpdir)
        print("  ok: rows_and_tsv_output")
        check_filter_geojson()
        print("  ok: roi_filter_geojson")
        check_cache_meta(tmpdir)
        print("  ok: cache_meta_binding")
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    print("PASS tests/test_conditional.py (9 checks)")


if __name__ == "__main__":
    main()
