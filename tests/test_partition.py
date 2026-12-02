#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 with cartoagent_lite/partition.py (the quick tissue-domain
#   partition shared with cartoagent). Transform: author. OFFLINE: a synthetic hexagon lattice, no Dataset, no punkst.
"""partition.py: the steps on a lattice with three planted tissues, the floor as hexagons and as an area, stable
domain numbers on size ties, the assignments table read back, the table of groups under the floor, the class table,
the labels file, the vectorised alpha shape against a loop over the triangles, and the script's stops.

Run: python3 tests/test_partition.py
"""

import io
import math
import os
import sys
import tempfile
from contextlib import redirect_stderr, redirect_stdout

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import pandas as pd  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_partition (needs numpy, pandas and scipy)")
    sys.exit(0)

from cartoagent_lite import domains as D  # noqa: E402
from cartoagent_lite import partition as PT  # noqa: E402

PITCH = 12.0


def lattice(nx=40, ny=30):
    """A hexagonal lattice with three tissues (left half factor 0, right half factor 1, a 3 x 3 island of factor 2
    inside the left half) and two equal islands of factor 3 (a size tie)."""
    xs, ys, lab = [], [], []
    for j in range(ny):
        for i in range(nx):
            xs.append(i * PITCH + (PITCH / 2 if j % 2 else 0.0))
            ys.append(j * PITCH * math.sqrt(3) / 2)
            k = 0 if i < nx // 2 else 1
            if 5 <= i < 8 and 5 <= j < 8:
                k = 2
            if (30 <= i < 32 and 5 <= j < 7) or (30 <= i < 32 and 20 <= j < 22):
                k = 3
            lab.append(k)
    xy = np.column_stack([xs, ys])
    lab = np.array(lab, np.int32)
    P = np.full((len(lab), 4), 0.05, np.float32)
    P[np.arange(len(lab)), lab] = 0.85
    return xy, P, lab


def test_partition_steps():
    xy, P, lab = lattice()
    res = PT.partition(xy, P, lab, smooth=0, link_factor=1.6, cos_cut=0.9, min_hex=9)
    assert abs(res["pitch"] - PITCH) < 1e-6 and res["min_hex"] == 9
    assert res["n_domains"] == 3, res["n_domains"]                 # two halves and the 9-hexagon island
    sizes = np.bincount(res["dom"][res["dom"] >= 0])
    assert sizes.tolist() == sorted(sizes.tolist(), reverse=True) and sizes[-1] == 9
    assert int((res["dom"] < 0).sum()) == 8                         # the two 4-hexagon islands are under the floor
    assert len(set(res["cls_of"].tolist())) == 3                    # three unlike profiles, three classes
    assert res["metrics"]["n_domains"] == 3 and res["metrics"]["n_hex"] == len(xy)
    # the floor as an area gives the same floor in hexagons
    area = 9 * math.sqrt(3) / 2 * PITCH ** 2
    assert PT.min_hex_from_area(area, PITCH) == 9 and PT.min_hex_from_area(area + 1, PITCH) == 10
    res2 = PT.partition(xy, P, lab, smooth=0, link_factor=1.6, cos_cut=0.9, min_area_um2=area)
    assert np.array_equal(res2["dom"], res["dom"])
    # smoothing removes the small islands
    res3 = PT.partition(xy, P, lab, smooth=3, link_factor=1.6, cos_cut=0.9, min_hex=9)
    assert res3["n_domains"] == 2
    for bad in (dict(min_hex=None), dict(min_hex=5, min_area_um2=10.0)):
        try:
            PT.partition(xy, P, lab, smooth=0, link_factor=1.6, cos_cut=0.9, **bad)
            raise AssertionError("one floor, not none or two")
        except PT.PartitionError:
            pass
    try:
        PT.partition(xy[:5], P[:5], lab[:5], smooth=0, link_factor=1.6, cos_cut=0.9, min_hex=1)
        raise AssertionError("too few hexagons")
    except PT.PartitionError as e:
        assert "more than 6" in str(e)
    print("ok test_partition_steps")


def test_stable_ties():
    xy, P, lab = lattice()
    tree, _nbr = D.knn(xy)
    comp, sizes = D.components(lab, xy, tree, 1.6)
    assert sizes.tolist() == sorted(sizes.tolist(), reverse=True)
    tie = [c for c in range(len(sizes)) if sizes[c] == 4]
    assert len(tie) == 2
    first = [int(np.flatnonzero(comp == c)[0]) for c in tie]
    assert first == sorted(first), "components of one size keep the order of their first hexagon"
    perm = np.random.default_rng(0).permutation(len(xy))             # the same lattice in another row order
    tree2, _ = D.knn(xy[perm])
    comp2, sizes2 = D.components(lab[perm], xy[perm], tree2, 1.6)
    assert sizes2.tolist() == sizes.tolist()
    dom, n = D.connected_domains(lab, xy, tree, 4, 1.6, stable=True)
    assert n == 5 and np.array_equal(dom, np.where(comp < 5, comp, -1))
    dom0, n0 = D.connected_domains(lab, xy, tree, 4, 1.6)            # the default: same sizes, ties in any order
    assert n0 == 5 and np.bincount(dom0[dom0 >= 0]).tolist() == np.bincount(dom[dom >= 0]).tolist()
    print("ok test_stable_ties")


def _alpha_loop(pts, alpha):
    """The triangle test and edge count as a plain loop (the earlier form of domains.alpha_shape_polys)."""
    from scipy.spatial import Delaunay
    tri = Delaunay(pts)
    edges = {}
    for s in tri.simplices:
        a, b, c = pts[s[0]], pts[s[1]], pts[s[2]]
        la, lb, lc = np.linalg.norm(b - c), np.linalg.norm(a - c), np.linalg.norm(a - b)
        sp = (la + lb + lc) / 2
        ar = max(sp * (sp - la) * (sp - lb) * (sp - lc), 1e-12) ** 0.5
        if la * lb * lc / (4 * ar) < alpha:
            for i, j in ((s[0], s[1]), (s[1], s[2]), (s[2], s[0])):
                e = (min(i, j), max(i, j))
                edges[e] = edges.get(e, 0) + 1
    return {e for e, n in edges.items() if n == 1}


def test_alpha_shape():
    xy, _P, lab = lattice()
    for k, alpha in ((0, 30.0), (1, 30.0), (2, 30.0), (0, 9.0)):
        pts = xy[lab == k]
        rings = D.alpha_shape_polys(pts, alpha)
        want = _alpha_loop(pts, alpha)
        idx = {(round(float(x), 6), round(float(y), 6)): i for i, (x, y) in enumerate(pts)}
        got = set()
        for r in rings:
            assert r[0] == r[-1] and len(r) >= 5
            ids = [idx[(round(x, 6), round(y, 6))] for x, y in r]
            got |= {(min(a, b), max(a, b)) for a, b in zip(ids[:-1], ids[1:])}
        assert got <= want, "every ring edge is a boundary edge of the kept triangles"
        assert bool(rings) == bool(want)
    assert D.alpha_shape_polys(xy[:3], 30.0) == []
    print("ok test_alpha_shape")


def test_files_and_tables():
    xy, P, lab = lattice()
    fids = np.arange(4)
    res = PT.partition(xy, P, lab, smooth=0, link_factor=1.6, cos_cut=0.9, min_hex=9)
    dom, cls_of, n = res["dom"], res["cls_of"], res["n_domains"]
    names = {0: "Left", 1: "Right", 2: "Island"}
    gj = D.build_partition_geojson(xy, P, fids, dom, cls_of, n, 30.0, None, names, "test")
    final, cls_label = PT.final_labels(dom, cls_of, n)
    assert sorted(final.values()) == ["C01", "C02", "C03"] and (cls_label == "-").sum() == 8
    T = PT.class_table(gj, P, fids, dom, n, res["merges"], res["pitch"], names)
    assert list(T.columns) == PT.CLASS_COLS and len(T) == 3 and int(T["n_hex"].sum()) == int((dom >= 0).sum())
    assert T["top_factors"].iloc[0].split("|")[0].split(":")[1] in ("Left", "Right")
    assert abs(T["area_um2"].iloc[-1] - 9 * math.sqrt(3) / 2 * PITCH ** 2) < 0.1
    assert (T["label_status"] == "unlabelled").all() and (T["cohesion"] == 1.0).all()
    with tempfile.TemporaryDirectory() as tmp:
        path = PT.write_assignments(os.path.join(tmp, "a.tsv.gz"), xy, fids[lab], fids[res["lab"]], dom, res["comp"],
                                    cls_label, P, fids)
        df, P2, f2 = PT.read_assignments(path)
        assert list(df.columns[:7]) == PT.ASSIGN_COLS and f2.tolist() == [0, 1, 2, 3]
        assert np.allclose(P2, P, atol=1e-5) and int((df["domain"] == 0).sum()) == 8
        assert np.allclose(df[["x", "y"]].to_numpy(), xy, atol=1e-3)
        sub, census, zero = PT.subfloor_table(df, P2, f2, want=[3, 0])
        assert len(sub) == 2 and sub["n_hex"].tolist() == [4, 4] and sub["top_factor"].tolist() == [3, 3]
        assert sub["component"].tolist() == sorted(sub["component"].tolist()) and zero == 0
        assert census[0]["factor"] == 3 and abs(census[0]["share"] - 1.0) < 1e-9
        assert abs(sub["f3_mass"].iloc[0] - 4 * 0.85) < 1e-4 and abs(sub["f0_mass"].iloc[0] - 4 * 0.05) < 1e-4
        try:
            PT.subfloor_table(df, P2, f2, want=[9])
            raise AssertionError("factor 9 is not in the model")
        except PT.PartitionError:
            pass
        lab_path = os.path.join(tmp, "labels.tsv")
        with open(lab_path, "w") as fh:
            fh.write("# labels\nC01\tLEFT\nC02\tLEFT\nstray\n")
        notes = []
        labels, bad = PT.read_labels(lab_path, note=notes.append)
        assert labels == {"C01": "LEFT", "C02": "LEFT"} and bad == 1 and len(notes) == 1
        gj2 = D.build_partition_geojson(xy, P, fids, dom, cls_of, n, 30.0, labels, names, "test")
        T2 = PT.class_table(gj2, P, fids, dom, n, res["merges"], res["pitch"], names, labels)
        assert T2["class"].tolist() == ["LEFT", "C03"] and T2["raw_tokens"].iloc[0] == "C01,C02"
        assert (T2["label_status"] == "draft").all() and T2["cohesion"].iloc[0] < 0.9
        try:
            PT.read_labels(os.path.join(tmp, "none.tsv"))
            raise AssertionError("a missing labels file stops")
        except PT.PartitionError:
            pass
        png = PT.draw_map(xy, dom, cls_label, ["C01", "C02", "C03"], os.path.join(tmp, "m.png"), dpi=60)
        assert png and os.path.getsize(png) > 1000
    assert PT.cohesion_at(3, [(0, 1, 0.95), (0, 2, 0.5)], 0.9) == [0.95, 0.95, 1.0]
    s = dict(PT.DEFAULTS, smooth=0, cos_cut=0.9)
    text = PT.settings_text("a Dataset", "a model", "file", res, s, floor_as="hex")
    assert "size floor: 9 hexagons" in text and "cos cut" in text and "starting values" in text
    cap = PT.caption("a Dataset", "a model", res, s, 3, None)
    assert "not tested for stability" in cap and "3 classes" in cap
    print("ok test_files_and_tables")


def test_script_stops():
    floor = ["--min-hex", "9"]
    for argv, words in ((["--dataset", "x", "--model", "m"], "Give the size floor of a domain with --min-hex"),
                        (["--dataset", "x", "--model", "m", "--box", "1,2"] + floor, "--box must be"),
                        (["--dataset", "x", "--model", "m", "--smooth", "-1"] + floor, "--smooth must be 0 or more"),
                        (["--dataset", "x", "--model", "m", "--factors", "a"] + floor, "--factors takes")):
        err, out = io.StringIO(), io.StringIO()
        with redirect_stderr(err), redirect_stdout(out):
            code = PT.main(argv)
        assert code == 2 and words in err.getvalue(), err.getvalue()
        assert err.getvalue().count("\n") == 1 and err.getvalue().startswith("error: ")
    print("ok test_script_stops")


def main():
    test_partition_steps()
    test_stable_ties()
    test_alpha_shape()
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print("SKIP test_files_and_tables (needs matplotlib)")
        return
    test_files_and_tables()
    test_script_stops()
    print("PASS test_partition")


if __name__ == "__main__":
    main()
