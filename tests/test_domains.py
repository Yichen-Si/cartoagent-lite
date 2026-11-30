#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A (domain partition).
#   Import date: 2026-08-11. Transform: author. OFFLINE — synthetic lattices and two stored tiles,
#   no outside program, no network. SKIPS (exit 0) when numpy/scipy are absent so
#   the stdlib-only test loop stays green; run inside an env with numpy and scipy
#   to exercise it.
"""cartoagent_lite.domains on synthetic lattices: header validation, majority smoothing,
connected components + min-size, alpha-shape ring closure + concavity, UPGMA
classes, and the two-level DOM.LABEL/D### GeoJSON contract.

Run: python3 tests/test_domains.py
"""

import contextlib
import io
import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
FIXTURES = os.path.join(TESTS_DIR, "fixtures")
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import domains as dm  # noqa: E402

if not dm.HAVE_DEPS:
    print("SKIP test_domains: numpy/scipy not available in this interpreter")
    sys.exit(0)

import numpy as np  # noqa: E402
from cartoagent_lite.roi_annotate import point_in_polygon  # noqa: E402


def grid(nx, ny, pitch=18.0):
    xs, ys = np.meshgrid(np.arange(nx) * pitch, np.arange(ny) * pitch)
    return np.column_stack([xs.ravel(), ys.ravel()]).astype(np.float64)


def test_load_hex_table():
    rows = [
        "X\tY\t0\t1\t10\ttopK\ttopP",
        "5.0\t6.0\t0.1\t0.7\t0.2\t1\t0.7",
        "6.0\t7.0\t0.2\t0.1\t0.7\t10\t0.7",
    ]
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
        fh.write("\n".join(rows) + "\n")
        path = fh.name
    try:
        xy, P, fids, lab = dm.load_hex_table(path)
        assert xy.shape == (2, 2) and P.shape == (2, 3)
        assert list(fids) == [0, 1, 10]
        assert fids[lab].tolist() == [1, 10]
    finally:
        os.unlink(path)
    # rounding tie: topK wins over lexical argmax, no guard trip
    tie = [rows[0], "5.0\t6.0\t0.1\t0.7\t0.7\t10\t0.7"]
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
        fh.write("\n".join(tie) + "\n")
        path = fh.name
    try:
        _, _, fids2, lab2 = dm.load_hex_table(path)
        assert fids2[lab2].tolist() == [10], "tie must resolve to topK, not first column"
    finally:
        os.unlink(path)
    # misparse guard: topK inconsistent with posteriors must die loudly
    bad = rows[:2] + ["6.0\t7.0\t0.2\t0.1\t0.7\t1\t0.7"]
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
        fh.write("\n".join(bad) + "\n")
        path = fh.name
    try:
        try:
            dm.load_hex_table(path)
            raise AssertionError("misparsed table accepted")
        except SystemExit:
            pass
    finally:
        os.unlink(path)


def test_smooth_and_domains():
    xy = grid(40, 20)
    lab = np.where(xy[:, 0] < 20 * 18.0, 0, 1).astype(np.int32)
    rng = np.random.default_rng(7)
    noise = rng.choice(len(lab), 30, replace=False)
    lab_noisy = lab.copy()
    lab_noisy[noise] = 1 - lab_noisy[noise]
    tree, nbr = dm.knn(xy)
    assert abs(dm.median_pitch(xy, tree) - 18.0) < 1e-6
    sm = dm.smooth_majority(lab_noisy, nbr, 3, nlab=2)
    assert (sm != lab).mean() < 0.02, "salt-and-pepper survived smoothing"
    dom, n = dm.connected_domains(sm, xy, tree, min_size=50, profile="pup_xenium5k")
    assert n == 2, f"expected 2 domains, got {n}"
    assert (dom >= 0).mean() > 0.98
    # a 5-hex fleck below min_size is dropped, not a domain
    lab_fleck = lab.copy()
    lab_fleck[:5] = 9
    dom2, n2 = dm.connected_domains(lab_fleck, xy, tree, min_size=50, profile="pup_xenium5k")
    assert n2 == 2 and (dom2[:5] == -1).all()
    met = dm.partition_metrics(sm, dom, nbr)
    assert met["n_domains"] == 2 and 0 < met["boundary_density"] < 0.1


def test_alpha_shape_concave():
    xy = grid(30, 30)
    # C-shape: full square minus a mouth cut into the right side
    mouth = (xy[:, 0] > 15 * 18) & (xy[:, 1] > 10 * 18) & (xy[:, 1] < 20 * 18)
    pts = xy[~mouth]
    rings = dm.alpha_shape_polys(pts, alpha=90.0)
    assert rings, "no rings returned"
    for r in rings:
        assert r[0] == r[-1], "ring not closed"
    outer = max(rings, key=len)
    inside_c = (5 * 18, 15 * 18)       # solid part of the C
    in_mouth = (25 * 18, 15 * 18)      # inside the cut — must be OUTSIDE the hull
    assert point_in_polygon(inside_c[0], inside_c[1], outer)
    assert not point_in_polygon(in_mouth[0], in_mouth[1], outer), \
        "concavity lost — alpha shape degenerated to convex hull"


def test_upgma_and_geojson():
    xy = grid(40, 10)
    third = 40 * 18 / 3
    lab = np.where(xy[:, 0] < third, 0, np.where(xy[:, 0] < 2 * third, 1, 2)).astype(np.int32)
    tree, _ = dm.knn(xy)
    dom, n = dm.connected_domains(lab, xy, tree, min_size=20, profile="pup_xenium5k")
    assert n == 3
    # factor posteriors: domains 0 and 1 share a profile, domain 2 differs
    P = np.zeros((len(xy), 4), np.float32)
    P[lab < 2, 0] = 0.9
    P[lab < 2, 1] = 0.1
    P[lab == 2, 2] = 0.8
    P[lab == 2, 3] = 0.2
    R = dm.domain_profiles(P, dom, n)
    cls_of = dm.upgma_classes(R, cos_cut=0.90)
    assert len(set(cls_of.tolist())) == 2, f"expected 2 classes, got {set(cls_of.tolist())}"
    fids = np.array([0, 1, 2, 3])
    gj = dm.build_partition_geojson(xy, P, fids, dom, cls_of, n, alpha=90.0,
                                    alias_map={0: "MUS.core"}, source_note="test")
    levels = [f["properties"]["level"] for f in gj["features"]]
    assert levels.count("domain") == 3 and levels.count("class") == 2
    titles = [f["properties"]["title"] for f in gj["features"]]
    doms = [t for t in titles if "/" in t]
    assert all(t.startswith("DOM.C") and "/D" in t for t in doms), titles
    assert len(set(titles)) == len(titles), "duplicate titles (deleteRois refuses them)"
    big_class = next(f for f in gj["features"]
                     if f["properties"]["level"] == "class" and f["properties"]["n_domains"] == 2)
    assert len(big_class["geometry"]["coordinates"]) >= 2, "class must union member rings"
    d1 = next(f for f in gj["features"] if f["properties"]["title"].endswith("/D001"))
    assert "MUS.core" in d1["properties"]["top_factors"], "alias not woven into evidence"
    # labeling-loop re-entry: class token -> human label
    gj2 = dm.build_partition_geojson(xy, P, fids, dom, cls_of, n, alpha=90.0,
                                     labels={"C01": "MUSCLE"}, source_note="test")
    titles2 = [f["properties"]["title"] for f in gj2["features"]]
    assert "DOM.MUSCLE" in titles2 and any(t.startswith("DOM.MUSCLE/D") for t in titles2)
    # merge: two tokens -> one label must emit ONE class feature (no dup titles)
    gj3 = dm.build_partition_geojson(xy, P, fids, dom, cls_of, n, alpha=90.0,
                                     labels={"C01": "ALL", "C02": "ALL"}, source_note="test")
    titles3 = [f["properties"]["title"] for f in gj3["features"]]
    assert len(set(titles3)) == len(titles3), "duplicate titles after merge"
    merged = [f for f in gj3["features"]
              if f["properties"]["level"] == "class" and f["properties"]["title"] == "DOM.ALL"]
    assert len(merged) == 1 and merged[0]["properties"]["n_domains"] == 3, \
        [f["properties"] for f in gj3["features"] if f["properties"]["level"] == "class"]


def test_upgma_merges_replay():
    # classes_at on the full merge log must reproduce upgma_classes at ANY cut
    # (the A2 tree contract: every level is a prefix replay of one log).
    rng = np.random.default_rng(7)
    R = rng.random((40, 6))
    R /= np.linalg.norm(R, axis=1, keepdims=True)
    merges = dm.upgma_merges(R)
    assert len(merges) == 39 and merges[0][2] >= merges[-1][2] - 1e-9
    for cut in (0.999, 0.99, 0.95, 0.90, 0.80, 0.60, 0.0):
        direct = dm.upgma_classes(R, cut)
        replay = dm.classes_at(len(R), merges, cut)
        assert np.array_equal(direct, replay), f"replay diverges at cut {cut}"
    # return types the callers rely on: array indexing/.max() vs JSON replay
    assert isinstance(direct, np.ndarray) and direct.dtype == np.int32, direct.dtype
    assert isinstance(replay, list) and all(type(c) is int for c in replay)


def test_union_cohesion():
    # two tight pairs that only join at the root: the honest cohesion of the
    # 4-domain union is the LOW root sim, not the .98 each pair holds inside.
    R = np.array([[1., .1, 0., 0.], [1., -.1, 0., 0.],
                  [0., 0., 1., .1], [0., 0., 1., -.1]])
    R /= np.linalg.norm(R, axis=1, keepdims=True)
    merges = dm.upgma_merges(R)
    assert dm.union_cohesion(4, merges, [0, 1]) > 0.97
    assert dm.union_cohesion(4, merges, [0, 1, 2, 3]) == merges[-1][2] < 0.1
    assert dm.union_cohesion(4, merges, [2]) == 1.0
    assert dm.union_cohesion(4, merges[:1], [0, 1, 2, 3]) is None, \
        "unjoined union must report None, not a high pair sim"
def write_hex_tsv(path, xy, left):
    """Two-factor synthetic hex table: factor 0 dominant left, factor 1 right."""
    with open(path, "w") as fh:
        fh.write("X\tY\t0\t1\ttopK\ttopP\n")
        for (x, y), lf in zip(xy, left):
            p0, p1 = (0.8, 0.2) if lf else (0.3, 0.7)
            fh.write(f"{x}\t{y}\t{p0}\t{p1}\t{0 if lf else 1}\t{max(p0, p1)}\n")


def test_main_catalog_branch():
    """main()'s --catalog branch end to end on a staged hex table.

    Pins the traps that made this path unrunnable without ever failing a test:
    the catalogs loader's real export name, fetch_alias_ai returning a PATH that
    must be loaded before anything calls .get() on it, the reuse notice for a
    cache that is not catalog-stamped, and the everything-filtered partition
    (empty class table must not IndexError in the render).
    """
    from cartoagent_lite import catalogs as cat
    from cartoagent_lite import roi_annotate as pm
    saved_env = os.environ.get(cat.ENV_VAR)
    saved_fetch, saved_export = pm.fetch_alias_ai, dm.run_export_hex
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_domains_main_")
    try:
        os.environ[cat.ENV_VAR] = os.path.join(FIXTURES, "catalogs_alpha.json")
        alias = os.path.join(tmp, "alpha-f2-alias-ai.tsv")
        with open(alias, "w") as fh:
            fh.write("index\talias\n0\tMUS.core\n1\tLIV.core\n")
        pm.fetch_alias_ai = lambda cfg, model, cache_dir=None: alias

        def refuse_export(*a, **kw):
            raise AssertionError("re-exported the hex layer despite a staged TSV")

        dm.run_export_hex = refuse_export

        xy = grid(30, 14)
        left = xy[:, 0] < 15 * 18.0
        write_hex_tsv(os.path.join(tmp, "hex_alpha-f2.tsv"), xy, left)

        argv = ["--catalog", "alpha", "--model", "alpha-f2", "--workdir", tmp,
                "--smooth", "1", "--min-hex", "20", "--profile", "pup_xenium5k", "--no-render"]
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            dm.main(argv)
        assert "not catalog-stamped" in err.getvalue(), err.getvalue()

        stem = "partition_alpha-f2_s1_m20"
        gj = json.load(open(os.path.join(tmp, stem + ".geojson")))
        levels = [f["properties"]["level"] for f in gj["features"]]
        assert levels.count("domain") == 2, levels
        assert any("MUS.core" in f["properties"].get("top_factors", "")
                   for f in gj["features"]), "alias map never loaded (a PATH leaked in?)"
        assert os.path.exists(os.path.join(tmp, stem + "_assignments.tsv.gz"))

        # every domain filtered out: empty GeoJSON, render skipped, no IndexError
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            dm.main(argv[:-1] + ["--min-hex", "10000"])
        empty = json.load(open(os.path.join(tmp, "partition_alpha-f2_s1_m10000.geojson")))
        assert empty["features"] == [], empty
        assert "skipping render" in err.getvalue(), err.getvalue()

        # a model the catalog does not carry dies before any export/IO
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                dm.main(["--catalog", "alpha", "--model", "alpha-f99",
                         "--workdir", tmp, "--profile", "pup_xenium5k", "--no-render"])
            raise AssertionError("unknown model accepted")
        except SystemExit as e:
            assert "alpha-f2" in str(e), e

        # a cache stamped with another catalog_id is another dataset's lattice
        with open(os.path.join(tmp, "hex_alpha-f2.tsv.source"), "w") as fh:
            fh.write("cat-OTHER\n")
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                dm.main(argv)
            raise AssertionError("mismatched catalog stamp accepted")
        except SystemExit as e:
            assert "cat-OTHER" in str(e) and "cat-alpha" in str(e), e
    finally:
        pm.fetch_alias_ai, dm.run_export_hex = saved_fetch, saved_export
        if saved_env is None:
            os.environ.pop(cat.ENV_VAR, None)
        else:
            os.environ[cat.ENV_VAR] = saved_env
        shutil.rmtree(tmp, ignore_errors=True)


def test_export_branch_atomic_stamp():
    """main()'s --catalog branch when the hex table must be EXPORTED.

    Pins the atomic-export contract the reuse-branch test cannot see (it
    refuses the export): run_export_hex is handed a temp path, the final
    table + two-line stamp (catalog_id, export zoom) exist only after
    success, and no *.tmp litter survives."""
    from cartoagent_lite import catalogs as cat
    from cartoagent_lite import roi_annotate as pm
    saved_env = os.environ.get(cat.ENV_VAR)
    saved_fetch, saved_export = pm.fetch_alias_ai, dm.run_export_hex
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_domains_export_")
    try:
        os.environ[cat.ENV_VAR] = os.path.join(FIXTURES, "catalogs_alpha.json")
        alias = os.path.join(tmp, "alpha-f2-alias-ai.tsv")
        with open(alias, "w") as fh:
            fh.write("index\talias\n0\tMUS.core\n1\tLIV.core\n")
        pm.fetch_alias_ai = lambda cfg, model, cache_dir=None: alias

        xy = grid(30, 14)
        left = xy[:, 0] < 15 * 18.0

        def fake_export(base, model_id, out_path, zoom):
            assert out_path.endswith(".tmp"), \
                f"export must be handed a temp path, got {out_path}"
            write_hex_tsv(out_path, xy, left)
            return out_path

        dm.run_export_hex = fake_export

        argv = ["--catalog", "alpha", "--model", "alpha-f2", "--workdir", tmp,
                "--smooth", "1", "--min-hex", "20", "--profile", "pup_xenium5k", "--no-render"]
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            dm.main(argv)

        hex_tsv = os.path.join(tmp, "hex_alpha-f2.tsv")
        assert os.path.exists(hex_tsv), "final hex table missing after export"
        lines = open(hex_tsv + ".source").read().splitlines()
        assert [ln.strip() for ln in lines] == ["cat-alpha", "7"], lines
        litter = [n for n in os.listdir(tmp) if n.endswith(".tmp")]
        assert not litter, f"temp litter left behind: {litter}"
    finally:
        pm.fetch_alias_ai, dm.run_export_hex = saved_fetch, saved_export
        if saved_env is None:
            os.environ.pop(cat.ENV_VAR, None)
        else:
            os.environ[cat.ENV_VAR] = saved_env
        shutil.rmtree(tmp)


def test_export_from_tiles():
    """run_export_hex reads the hexagon file in Python and writes the bytes pmpoint wrote for the same two tiles of the
    public IgAN kidney Dataset (tests/fixtures/tiles); load_hex_table reads its NA cells (posteriors the file leaves
    out) as 0, and the label is topK."""
    tiles = os.path.join(FIXTURES, "tiles")
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_domains_tiles_")
    try:
        shutil.copyfile(os.path.join(tiles, "hexagons.pmtiles"), os.path.join(tmp, "m1.pmtiles"))
        # an older Catalog: hex_coarse (hexagons that do not overlap) is read, hex_fine (they overlap) never
        with open(os.path.join(tmp, "catalog.yaml"), "w") as fh:
            fh.write("assets:\n  factors:\n"
                     "  - id: m1\n    pmtiles:\n      hex_fine: m1-fine.pmtiles\n      hex_coarse: m1.pmtiles\n"
                     "  - id: m2\n    pmtiles:\n      hex_fine: m2-fine.pmtiles\n")
        out = os.path.join(tmp, "hex.tsv")
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            assert dm.run_export_hex(tmp, "m1", out, 18) == out
        assert err.getvalue().count("'hex_coarse' file is used") == 1, err.getvalue()
        assert dm.hexagon_source(tmp, "m1") == ("hex_coarse", f"{tmp}/m1.pmtiles")
        with open(out, "rb") as a, open(os.path.join(tiles, "hexagons.pmpoint.tsv"), "rb") as b:
            assert a.read() == b.read(), "hexagon table differs from pmpoint's"
        with open(out) as fh:
            assert "\tNA" in fh.read(), "the fixture no longer has NA cells"
        xy, P, fids, lab = dm.load_hex_table(out)
        rows = [ln.rstrip("\n").split("\t") for ln in open(out)][1:]
        assert xy.shape == (len(rows), 2) and P.shape == (len(rows), 48)
        assert not np.isnan(P).any() and (P >= 0).all()
        assert fids[lab].tolist() == [int(r[-2]) for r in rows]
        na = np.array([[v == "NA" for v in r[2:-2]] for r in rows])
        assert na.any() and (P[na] == 0).all()
        # an archive that is not there stops with one sentence, and leaves no file
        bad = os.path.join(tmp, "bad.tsv")
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                dm.run_export_hex(tmp, "no-such-model", bad, 18)
            raise AssertionError("a missing hexagon file did not stop")
        except SystemExit as e:
            assert str(e) == f"error: model no-such-model is not in the Catalog {tmp}/catalog.yaml.", e
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                dm.run_export_hex(tmp, "m2", bad, 18)
            raise AssertionError("a file of overlapping hexagons was read")
        except SystemExit as e:
            assert str(e) == ("error: The only hexagon file of model m2 in the Catalog (hex_fine) has hexagons that "
                              "overlap, so it is not used."), e
        # a Catalog that lists 'hex': that file, and nothing said about hex_coarse
        with open(os.path.join(tmp, "catalog.yaml"), "w") as fh:
            fh.write("assets:\n  factors:\n  - id: m1\n    pmtiles:\n      hex: m1.pmtiles\n"
                     "      hex_coarse: other.pmtiles\n")
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            dm.run_export_hex(tmp, "m1", bad, 18)
        assert "hex_coarse" not in err.getvalue() and open(bad, "rb").read() == open(out, "rb").read()
        os.unlink(bad)
        # a zoom the file does not hold
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                dm.run_export_hex(tmp, "m1", bad, 19)
            raise AssertionError("zoom 19 accepted")
        except SystemExit as e:
            assert "zoom 19" in str(e), e
        assert not os.path.exists(bad), "a stopped export left a file"
        # no Catalog in the folder: one sentence
        os.unlink(os.path.join(tmp, "catalog.yaml"))
        try:
            dm.hexagon_source(tmp, "m1")
            raise AssertionError("a folder without catalog.yaml was read")
        except SystemExit as e:
            assert str(e).startswith(f"error: the Catalog {tmp}/catalog.yaml could not be read ("), e
        # an s3:// base (a Dataset with s3_base only): the Catalog and the file are read over https
        from cartoagent_lite import bookmark_file as bf
        asked, saved = [], bf.http_fetcher
        bf.http_fetcher = lambda: lambda url: (asked.append(url),
                                               b"assets:\n  factors:\n  - id: m1\n    pmtiles:\n"
                                               b"      hex_coarse: m1.pmtiles\n")[1]
        try:
            assert dm.hexagon_source("s3://toy-bucket/data/toy", "m1") == \
                ("hex_coarse", "https://toy-bucket.s3.amazonaws.com/data/toy/m1.pmtiles")
            assert asked == ["https://toy-bucket.s3.amazonaws.com/data/toy/catalog.yaml"], asked
        finally:
            bf.http_fetcher = saved
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_geojson_drops_are_fatal():
    """A domain whose alpha shape yields no rings must abort, not silently
    desync the GeoJSON from the assignments table."""
    xy = grid(40, 10)
    third = 40 * 18 / 3
    lab = np.where(xy[:, 0] < third, 0, np.where(xy[:, 0] < 2 * third, 1, 2)).astype(np.int32)
    tree, _ = dm.knn(xy)
    dom, n = dm.connected_domains(lab, xy, tree, min_size=20, profile="pup_xenium5k")
    P = np.zeros((len(xy), 2), np.float32)
    P[:, 0] = 1.0
    cls_of = dm.upgma_classes(dm.domain_profiles(P, dom, n), cos_cut=0.90)
    try:
        dm.build_partition_geojson(xy, P, np.array([0, 1]), dom, cls_of, n, alpha=1.0)
        raise AssertionError("ringless domains accepted")
    except SystemExit as e:
        assert "--alpha" in str(e), e


def test_coarse_families():
    """A 2-row domain at share 0.5 of program 0 in a 12-row bed (bed share 0.083) is a family of 0; in a 6-row bed (0.167) it is
    not; unmapped rows of a mapped domain do not move it, whatever their order; a domain spanning two beds is refused; a domain in
    no bed has no family."""
    P = np.zeros((12, 2)); P[:2, 0] = 0.5; P[:, 1] = 0.6; cd = np.array([0, 0] + [1] * 10)
    fam, nb = dm.coarse_families(P, cd, np.zeros(12, int), 0.15)
    assert fam.tolist() == [0, 0] + [-1] * 10 and nb == 0, fam
    fam, _ = dm.coarse_families(P[:6], cd[:6], np.zeros(6, int), 0.15)
    assert fam.tolist() == [-1] * 6, fam
    for unmapped in (2, 11):                                   # the first or the last row of domain 1 unmapped: same answer
        b = np.zeros(12, int); b[unmapped] = -1
        assert dm.coarse_families(P, cd, b, 0.15)[0].tolist() == [0, 0] + [-1] * 10, unmapped
    b = np.zeros(12, int); b[11] = 7
    try:
        dm.coarse_families(P, cd, b, 0.15); raise AssertionError("a domain spanning two beds was accepted")
    except ValueError:
        pass
    fam, nb = dm.coarse_families(P, cd, np.full(12, -1), 0.15)
    assert (fam == -1).all() and nb == 2, (fam, nb)
    S = dm.domain_mean_share(P, cd, 2)
    assert np.allclose(S[0], [0.5, 0.6]) and np.allclose(S[1], [0.0, 0.6]), S


def test_no_profile_refuses():
    """No declared dataset profile: connected_domains without min_size / link_factor and the CLI without the five values refuse
    with profiles.ProfileRequired naming domains.<key> (never the pup's 200 / 1.6 / 10 / 90 / 0.90 by default); every value given
    explicitly needs no profile; the pup profile declares the old defaults."""
    from cartoagent_lite import profiles
    xy = grid(20, 10)
    lab = np.where(xy[:, 0] < 10 * 18.0, 0, 1).astype(np.int32)
    tree, _ = dm.knn(xy)
    for kw in (dict(), dict(min_size=20)):
        try:
            dm.connected_domains(lab, xy, tree, **kw)
            raise AssertionError(f"no profile accepted ({kw})")
        except profiles.ProfileRequired as e:
            assert "domains." in str(e) and "--profile" in str(e), e
    assert dm.connected_domains(lab, xy, tree, 20, 1.6)[1] == 2
    try:
        dm.main(["--model", "m", "--hex-tsv", "/nonexistent.tsv", "--no-render"])
        raise AssertionError("CLI without a profile accepted")
    except profiles.ProfileRequired as e:
        assert "domains.smooth" in str(e), e
    s = dm.domain_settings("pup_xenium5k")
    assert s == dict(smooth=10, min_hex=200, alpha=90.0, link_factor=1.6, cos_cut=0.90), s


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS test_domains")
