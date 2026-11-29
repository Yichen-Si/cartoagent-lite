#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A2 (round-1 review fixes).
#   Import date: 2026-08-17. Transform: author. OFFLINE — synthetic tree,
#   hex table and GeoJSON only; no browser, no network. The a2_compose checks
#   are stdlib-only (so is the script); the a2_tree checks SKIP when
#   numpy/scipy/matplotlib are absent.
"""Gate: scripts/a2_compose.py + scripts/a2_tree.py written-artifact guards.

Covers: a composed ROI that loses every ring — or only some of them — aborts
instead of shipping a silently smaller frontier; --target-kb at the DynamoDB
item limit is refused; --verify mismatch aborts (it was a bare assert); the
anchor refuses a GeoJSON with duplicate or missing domain_ids instead of
"proving" a partial match; a NaN coordinate fails the alignment guard; and a
supergroup that pulled in a straddling class reports the height its components
actually join, not the flattering per-component min.

Run: python3 tests/test_a2.py
"""

import contextlib
import gzip
import io
import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path[:0] = [REPO_ROOT, os.path.join(REPO_ROOT, "scripts")]

import a2_compose as ac  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402

# The A2 checks were written for the pup defaults (the shipped class level 0.90, the 5.0 / x1.6 / 200 tolerance
# ladder): every run names that profile explicitly.
PUP = ["--profile", "pup_xenium5k"]

SQUARE = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0], [0.0, 0.0]]
FAR_SQUARE = [[500.0, 500.0], [600.0, 500.0], [600.0, 600.0], [500.0, 600.0],
              [500.0, 500.0]]
# zero area at any tolerance: dp_simplify returns None for every ring like this
COLLINEAR = [[0.0, 0.0], [25.0, 0.0], [50.0, 0.0], [75.0, 0.0], [100.0, 0.0],
             [0.0, 0.0]]


def dom_feature(did, label, *rings):
    return {"type": "Feature",
            "geometry": {"type": "MultiPolygon", "coordinates": [[r] for r in rings]},
            "properties": {"title": f"DOM.{label}/D{did:03d}", "level": "domain",
                           "domain_id": did, "class_token": label, "n_hex": 9,
                           "top_factors": "0:0.990|1:0.010", "source": "synthetic"}}


def write_json(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh)
    return path


def stage_compose(tmp, name, feats):
    """(tree_path, out_path) for a GeoJSON of domain features, one label each."""
    gj = write_json(os.path.join(tmp, name + ".geojson"),
                    {"type": "FeatureCollection", "features": feats})
    labels = [f["properties"]["class_token"] for f in feats]
    tree = {"source": {"geojson": gj}, "n_domains": len(feats),
            "t0_cut": 0.9, "t1_cut": 0.9,
            "merges": [[0, i, 0.5] for i in range(1, len(feats))],
            "domains": [{"id": f["properties"]["domain_id"], "label": L, "n_hex": 9}
                        for f, L in zip(feats, labels)]}
    return (write_json(os.path.join(tmp, name + "_tree.json"), tree),
            os.path.join(tmp, name + "_out.js"))


def expect_exit(fn, argv, needle, out_path, label):
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            fn(argv)
    except SystemExit as e:
        assert needle in str(e), f"{label}: message lacks {needle!r}: {e}"
        assert out_path is None or not os.path.exists(out_path), \
            f"{label}: wrote {out_path} anyway"
        return
    raise AssertionError(f"{label}: expected SystemExit, got {out.getvalue()!r}")


def check_compose_full_drop_aborts(tmp):
    tree, out = stage_compose(tmp, "full", [
        dom_feature(1, "AAA", SQUARE),
        dom_feature(2, "BBB", COLLINEAR),
    ])
    expect_exit(ac.main, ["--tree", tree, "--catalog-id", "cat-x", "--out", out] + PUP,
                "DOM.BBB (1/1 parts)", out, "whole ROI lost")


def check_compose_partial_drop_aborts(tmp):
    tree, out = stage_compose(tmp, "partial", [
        dom_feature(1, "AAA", SQUARE, COLLINEAR),
        dom_feature(2, "BBB", FAR_SQUARE),
    ])
    expect_exit(ac.main, ["--tree", tree, "--catalog-id", "cat-x", "--out", out] + PUP,
                "DOM.AAA (1/2 parts)", out, "partial ROI loss")


def check_compose_target_kb_refused(tmp):
    tree, out = stage_compose(tmp, "budget", [dom_feature(1, "AAA", SQUARE)])
    expect_exit(ac.main, ["--tree", tree, "--catalog-id", "cat-x", "--out", out,
                          "--target-kb", "400"] + PUP,
                "400 KB item limit", out, "--target-kb 400")


def check_compose_verify_mismatch_aborts(tmp):
    """The --verify set equality was a bare assert — it guards a written
    artifact and vanishes under python -O."""
    tree, out = stage_compose(tmp, "verify", [dom_feature(1, "AAA", SQUARE)])
    shipped = write_json(os.path.join(tmp, "shipped.json"), [{"title": "DOM.ZZZ"}])
    expect_exit(ac.main, ["--tree", tree, "--catalog-id", "cat-x", "--out", out,
                          "--verify", shipped] + PUP,
                "verify FAIL", out, "verify mismatch")


def expect_profile_required(fn, argv, key, out_path, label):
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            fn(argv)
    except profiles.ProfileRequired as e:
        assert key in str(e) and "--profile" in str(e), f"{label}: {e}"
        assert out_path is None or not os.path.exists(out_path), f"{label}: wrote {out_path} anyway"
        return
    raise AssertionError(f"{label}: expected ProfileRequired naming {key}")


def check_compose_no_profile_refuses(tmp):
    """No profile: the tolerance ladder (GeoJSON coordinate units) is a dataset value -> refuse, write nothing."""
    tree, out = stage_compose(tmp, "noprof", [dom_feature(1, "AAA", SQUARE)])
    expect_profile_required(ac.main, ["--tree", tree, "--catalog-id", "cat-x", "--out", out],
                            "a2_compose.simplify_tol_start", out, "compose without --profile")


# ── a2_tree: a synthetic straddle (two tight pairs joining only at the root) ──

PROFILES = [(0.99, 0.01, 0.0, 0.0), (0.91, 0.09, 0.0, 0.0),
            (0.0, 0.0, 0.99, 0.01), (0.0, 0.0, 0.91, 0.09)]


def stage_tree(tmp, xnan=False, geojson_feats=None):
    """hex TSV + assignments + GeoJSON + labels for 4 domains whose profiles are
    two cos≈0.98 pairs with zero similarity across the pairs (the round-0
    union_cohesion R, made non-negative so sqrt(P) is defined). One LABEL over
    both pairs therefore straddles the two tier-0 groups."""
    hexp = os.path.join(tmp, "hex_synth-f4.tsv")
    asgp = os.path.join(tmp, "asg.tsv.gz")
    with open(hexp, "w") as fh, gzip.open(asgp, "wt") as af:
        fh.write("X\tY\t0\t1\t2\t3\ttopK\ttopP\n")
        af.write("x\ty\tfactor\tdomain\tclass\n")
        for d, p in enumerate(PROFILES):
            top = max(range(4), key=lambda k: p[k])
            for i in range(9):
                x = (d % 2) * 200.0 + (i % 3) * 18.0
                y = (d // 2) * 200.0 + (i // 3) * 18.0
                fh.write(f"{x:.2f}\t{y:.2f}\t" + "\t".join(f"{v:.4f}" for v in p)
                         + f"\t{top}\t{max(p):.4f}\n")
                ax = "nan" if (xnan and d == 0 and i == 0) else f"{x:.2f}"
                af.write(f"{ax}\t{y:.2f}\t{top}\t{d + 1}\tC01\n")
    feats = geojson_feats if geojson_feats is not None else \
        [dom_feature(d + 1, "STRADDLE", SQUARE) for d in range(4)]
    gj = write_json(os.path.join(tmp, "part.geojson"),
                    {"type": "FeatureCollection", "features": feats})
    labp = os.path.join(tmp, "labels.tsv")
    with open(labp, "w") as fh:
        # a one-column line must be skipped and counted, not unpack-crash
        fh.write("C01\tSTRADDLE\nC02\tSTRADDLE\nC03\n")
    alias = os.path.join(tmp, "synth-f4-alias.tsv")
    with open(alias, "w") as fh:
        fh.write("index\talias\n0\tMUS.core\n1\tMUS.edge\n2\tLIV.core\n3\tLIV.edge\n")
    wd = os.path.join(tmp, "a2_" + ("nan" if xnan else "ok"))
    return ["--hex-tsv", hexp, "--assignments", asgp, "--geojson", gj,
            "--labels", labp, "--alias", alias, "--workdir", wd] + PUP, wd


def check_tree_anchor_and_cohesion(tmp):
    import a2_tree as at
    base = [dom_feature(d + 1, "STRADDLE", SQUARE) for d in range(4)]

    # no profile: every input given, but the shipped class level is a dataset value -> refuse before any work
    argv, wd = stage_tree(tmp)
    expect_profile_required(at.main, argv[:-2], "a2_tree.t1_cut", wd, "a2_tree without --profile")

    # duplicate domain_id: the dict comprehension used to collapse it silently
    argv, _ = stage_tree(tmp, geojson_feats=base + [dom_feature(1, "STRADDLE", SQUARE)])
    expect_exit(at.main, argv, "distinct domain_ids", None, "duplicate domain_id")

    # a missing id was simply never compared, and the anchor still said OK
    argv, _ = stage_tree(tmp, geojson_feats=base[:3])
    expect_exit(at.main, argv, "ANCHOR INCOMPLETE", None, "missing domain_id")

    # NaN made `dev > 0.02` False, waving a mismatched table through
    argv, _ = stage_tree(tmp, xnan=True)
    expect_exit(at.main, argv, "do not align", None, "NaN coordinate")

    # the real run: one supergroup holding a label that straddles both tier-0
    # groups. min(coh0) says 0.98; the union of its components joins at 0.00.
    argv, wd = stage_tree(tmp)
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        at.main(argv)
    assert "straddles 2 supergroups" in err.getvalue(), err.getvalue()
    assert "skipped 1 line(s)" in err.getvalue(), err.getvalue()
    doc = open(os.path.join(wd, "tree.html")).read()
    sup = doc.split('class="sup"', 1)[1].split("</summary>", 1)[0]
    assert "coh 0.00 (components join below cut)" in sup, sup
    assert "coh 0.98" not in doc, "supergroup still reports the per-component min"
    assert "1 straddling class" in sup, sup


def main():
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_a2_test_")
    n = 0
    try:
        for fn in (check_compose_full_drop_aborts, check_compose_partial_drop_aborts,
                   check_compose_target_kb_refused, check_compose_verify_mismatch_aborts,
                   check_compose_no_profile_refuses):
            fn(tmp)
            n += 1
            print(f"  ok: {fn.__name__[6:]}")
        try:
            from cartoagent_lite import domains as dm
            import matplotlib  # noqa: F401
            have = dm.HAVE_DEPS
        except ImportError:
            have = False
        if have:
            check_tree_anchor_and_cohesion(tmp)
            n += 1
            print("  ok: tree_anchor_and_cohesion")
        else:
            print("  SKIP tree checks: numpy/scipy/matplotlib not in this interpreter")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"PASS tests/test_a2.py ({n} checks)")


if __name__ == "__main__":
    main()
