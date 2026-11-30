#!/usr/bin/env python3
"""cartoagent_lite.axis_options on synthetic point sets. Run: python3 tests/test_axis_options.py"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite import axis_options as ao

if not ao.HAVE_DEPS:
    print("SKIP test_axis_options: numpy/scipy not available in this interpreter")
    sys.exit(0)
import numpy as np  # noqa: E402
from cartoagent_lite.axis_options import chains  # noqa: E402

PUP = "pup_xenium5k"     # the profile these expectations were written under (1 unit = 1 um, the former defaults)


def test_separate_columns_are_separate_options_and_link_joins_them():
    # two straight "columns" of blobs 10 um apart inside, 300 um gap between the columns' ends
    col1 = np.c_[np.zeros(100), np.arange(100) * 10.0]            # 0..990 um
    col2 = np.c_[np.zeros(50), 1290 + np.arange(50) * 10.0]        # 1290..1780 um
    xy = np.r_[col1, col2]
    cs = chains(xy, 50, min_points=10, profile=PUP)
    assert len(cs) == 2                                            # piecemeal: both kept, longest first
    assert abs(cs[0]["length_um"] - 990) < 1 and abs(cs[1]["length_um"] - 490) < 1
    one = chains(xy, 400, min_points=10, profile=PUP)
    assert len(one) == 1 and abs(one[0]["length_um"] - 1780) < 400 / 16  # bridges the gap (ends move < one cell)
    P = one[0]["path"]
    assert np.all(np.hypot(*np.diff(P, axis=0).T) <= 20.0 + 1e-9)  # densified to the step
    assert len(chains(xy, 50, min_points=60, profile=PUP)) == 1    # small pieces below min_points are not options


def test_um_per_unit():
    xy = np.c_[np.zeros(100), np.arange(100) * 20.0]              # coordinate unit = 0.5 um -> 990 um long
    cs = chains(xy, 50, um_per_unit=0.5, min_points=10, profile=PUP)
    assert len(cs) == 1 and abs(cs[0]["length_um"] - 990) < 1
    # fix round 1 item 9: 1.0 on these 0.5 um coordinates DOUBLES the length (length_um = raw x um_per_unit); the profile
    # notes must say so, not "halved"
    c1 = chains(xy, 100, um_per_unit=1.0, min_points=10, profile=PUP)
    assert len(c1) == 1 and abs(c1[0]["length_um"] - 2 * 990) < 1, c1[0]["length_um"]
    import json
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for name in ("mosta_stereoseq", "pup_xenium5k"):
        note = json.load(open(os.path.join(root, "data", "profiles", name, "axis_options.json")))["um_per_unit"]["note"]
        assert "doubled" in note and "halved every distance" not in note and "every mm halved" not in note, (name, note)


def test_cycle_and_row_order():
    # a ring (cycle) with a long tail: the diameter runs from the far side of the ring to the tail end, whatever the
    # row order (a single sweep from row 0 can stop short on cyclic graphs)
    t = np.linspace(0, 2 * np.pi, 120, endpoint=False)
    ring = np.c_[200 * np.cos(t), 200 * np.sin(t)]
    tail = np.c_[200 + np.arange(1, 101) * 10.0, np.zeros(100)]
    xy = np.r_[ring, tail]
    L = [chains(xy[np.random.default_rng(s).permutation(len(xy))], 15, min_points=10, profile=PUP)[0]["length_um"] for s in range(5)]
    assert max(L) - min(L) < 1e-6, L                               # row order does not change the answer
    assert L[0] > 1000 + 400 * 0.95, L                             # tail 1000 + ~half the ring (pi * 200 = 628)


def test_cli_uppercase_columns_and_empty_schema():
    import tempfile
    d = tempfile.mkdtemp(); pts = os.path.join(d, "p.tsv")
    with open(pts, "w") as f:
        f.write("X\tY\n" + "".join(f"0\t{i * 10}\n" for i in range(20)))
    ao.main(["show", pts, os.path.join(d, "o"), "--links", "50", "--min-points", "100", "--profile", PUP])   # no chain qualifies
    assert open(os.path.join(d, "o_options.tsv")).readline().rstrip("\n").split("\t") == ao.FIELDS
    empty = os.path.join(d, "e.tsv"); open(empty, "w").write("X\tY\n")                    # header-only input
    ao.main(["show", empty, os.path.join(d, "e"), "--links", "50", "--profile", PUP])
    assert open(os.path.join(d, "e_options.tsv")).read().count("\n") == 1


def test_pieces_decided_on_raw_points():
    # two columns whose closest raw points are 395 um apart: joined at link 400, separate at link 390, whatever the
    # cell snap does to their centroids
    col1 = np.c_[np.zeros(100), np.arange(100) * 10.0]            # ends at y 990
    col2 = np.c_[np.full(100, 7.0), 990 + 395 + np.arange(100) * 10.0]  # first point 395.06 um from (0, 990)
    xy = np.r_[col1, col2]
    assert len(chains(xy, 400, min_points=10, profile=PUP)) == 1
    assert len(chains(xy, 390, min_points=10, profile=PUP)) == 2


def test_sections_npz_traces_each_section_alone():
    import tempfile
    d = tempfile.mkdtemp()
    # two sections side by side, each a 1 mm column; at link 3000 um they would join if traced as one slide
    a1 = np.c_[np.zeros(101), np.arange(101) * 10.0]; a2 = np.c_[np.full(101, 2000.0), np.arange(101) * 10.0]
    xy = np.r_[a1, a2]; np.savez(os.path.join(d, "sections.npz"), x=xy[:, 0], y=xy[:, 1], section=np.r_[[0] * 101, [1] * 101])
    pts = os.path.join(d, "p.tsv")
    with open(pts, "w") as f:
        f.write("X\tY\n" + "".join(f"{x}\t{y}\n" for x, y in xy))
    ao.main(["show", pts, os.path.join(d, "o"), "--links", "3000", "--min-points", "10",
             "--sections", os.path.join(d, "sections.npz"), "--profile", PUP])
    import csv
    rows = list(csv.DictReader(open(os.path.join(d, "o_options.tsv")), delimiter="\t"))
    assert [(r["section"], r["chain"]) for r in rows] == [("0", "1"), ("1", "1")] and all(1000 - 2 * 3000 / 16 <= float(r["length_um"]) <= 1000 for r in rows), rows  # ends move < 2 cells
    ao.main(["pick", pts, os.path.join(d, "o"), "--link", "3000", "--min-points", "10", "--chains", "1",
             "--sections", os.path.join(d, "sections.npz"), "--section", "1", "--profile", PUP])
    z = np.load(os.path.join(d, "o_axis.npz"))
    assert int(z["section"]) == 1 and np.allclose(z["x"], 2000.0)
    one = chains(xy, 3000, min_points=10, profile=PUP)                          # without sections: one chain across both
    assert len(one) == 1 and one[0]["length_um"] > 2000


def test_small_and_duplicate_inputs():
    from cartoagent_lite.axis_options import _raw_pieces
    c, _ = _raw_pieces(np.array([[0, 0], [0, 0], [0, 0], [100, 100], [100, 100], [100, 100], [100, 100]], float), 200)
    assert len(set(c)) == 1, c                                     # duplicates kept in the one piece
    c, _ = _raw_pieces(np.array([[0, 0], [10, 0], [500, 0]], float), 50)
    assert c[0] == c[1] != c[2], c                                 # three points: no Qhull, exact
    assert chains(np.array([[0, 0], [10, 0], [20, 0]], float), 50, min_points=30, profile=PUP) == []
    # no link at all (a lone point, points farther apart than the link): one chain of one vertex per point
    for pts in ([[5.0, 5.0]], [[0.0, 0.0], [1000.0, 0.0]], [[0, 0], [1000, 0], [0, 1000], [1000, 1000], [3000, 3000]]):
        cs = chains(np.array(pts, float), 50, um_per_unit=1.0, min_points=1)
        assert len(cs) == len(pts) and all(c["length_um"] == 0.0 and len(c["path"]) == 1 for c in cs), cs
    assert _raw_pieces(np.array([[5.0, 5.0]]), 50)[1].shape == (0, 2)
    try:
        chains(np.array([[0, 0], [10, 0]], float), 0, um_per_unit=1.0, min_points=1)
    except ValueError as e:
        assert "link distance must be > 0" in str(e), e
    else:
        raise AssertionError("a link distance of 0 was accepted")


def test_sections_auto_and_detect_fixture():
    import tempfile
    d = tempfile.mkdtemp()
    # two tissue blocks (hexagon lattices) 1 mm apart; the mask is a column inside each
    g = np.arange(0, 1500, 18.0); blk = np.array(np.meshgrid(g, g)).reshape(2, -1).T
    bg = np.r_[blk, blk + [2500, 0]]
    col = np.c_[np.full(80, 720.0), np.arange(80) * 18.0]; xy = np.r_[col, col + [2500, 0]]
    ids = ao.section_ids(xy, bg, "auto", lattice_um=18, profile=PUP)
    assert len(set(ids[:80])) == 1 and len(set(ids[80:])) == 1 and ids[0] != ids[80], set(ids)
    ras = np.zeros((10, 20), int); ras[:, :8] = 1; ras[:, 12:] = 2                # a detect fixture at 250 um/bin
    np.savez(os.path.join(d, "s.npz"), sections=ras, um_per_bin=250.0)
    got = ao.section_ids(np.array([[100.0, 100.0], [4000.0, 100.0]]), None, os.path.join(d, "s.npz"), profile=PUP)
    assert got.tolist() == [0, 1], got
    # two small blocks, neither reaching min_mm2: the small-slide share keeps them apart
    small = np.r_[blk[:200], blk[:200] + [2500, 0]]; pts = np.r_[blk[:5], blk[:5] + [2500, 0]]
    got = ao.section_ids(pts, small, "auto", um_per_unit=1.0, lattice_um=18, gap_um=100.0, min_mm2=50.0,
                         small_slide_share=0.2)
    assert got.tolist() == [0] * 5 + [1] * 5, got
    try:
        ao.section_ids(pts, None, os.path.join(d, "missing.npz"), um_per_unit=1.0, lattice_um=18)
    except ValueError as e:
        assert "not a readable npz" in str(e), e
    else:
        raise AssertionError("a missing npz was accepted")


def test_no_profile():
    """No profile: tracing, --sections auto and the CLI refuse (ProfileRequired naming the key); 'none' sections and explicit
    values need nothing; the pieces min_points drops are logged; MOSTA declares 0.5 um units."""
    import io, contextlib, tempfile
    from cartoagent_lite import profiles
    xy = np.c_[np.zeros(40), np.arange(40) * 10.0]
    for fn, key in ((lambda: chains(xy, 50), "axis_options.um_per_unit"),
                    (lambda: chains(xy, 50, um_per_unit=1.0), "axis_options.min_points"),
                    (lambda: ao.section_ids(xy, xy, "auto"), "axis_options.um_per_unit"),
                    (lambda: ao.section_ids(xy, xy, "auto", um_per_unit=1.0), "_meta.lattice_um"),
                    (lambda: ao.section_ids(xy, xy, "auto", um_per_unit=1.0, lattice_um=18), "sections.hexagon_gap_um")):
        try:
            fn()
        except profiles.ProfileRequired as e:
            assert key in str(e), (key, e)
        else:
            raise AssertionError(f"must refuse naming {key}")
    assert ao.section_ids(xy, None, "none").tolist() == [0] * 40
    logs = []
    tail = np.r_[xy, [[500.0, 0.0], [510.0, 0.0]]]                    # a 2-point piece below min_points
    assert len(chains(tail, 50, um_per_unit=1.0, min_points=10, log=logs.append)) == 1
    assert logs == ["GATE axis_options.min_points=10 at link 50 um: dropped 1 of 2 pieces (2 of 42 points)"], logs
    d = tempfile.mkdtemp(); pts = os.path.join(d, "p.tsv")
    with open(pts, "w") as f:
        f.write("X\tY\n" + "".join(f"0\t{i * 10}\n" for i in range(20)))
    with contextlib.redirect_stderr(io.StringIO()):
        try:
            ao.main(["show", pts, os.path.join(d, "o")])
        except profiles.ProfileRequired as e:
            assert "pass --profile" in str(e), e
        else:
            raise AssertionError("the CLI must refuse without a profile")
    assert not os.path.exists(os.path.join(d, "o_options.tsv"))
    assert profiles.load("mosta_stereoseq").get("axis_options", "um_per_unit") == 0.5


def test_dense_blob_is_bounded():
    # 40,000 points at 18 um spacing (a 3.6 mm square) at an 800 um link: the cell snap keeps the graph small
    g = np.arange(200) * 18.0; xy = np.array(np.meshgrid(g, g)).reshape(2, -1).T
    cs = chains(xy, 800, min_points=10, profile=PUP)
    assert len(cs) == 1 and cs[0]["n_points"] == 40000 and cs[0]["length_um"] > 3582 * 1.3, cs[0]["length_um"]


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS test_axis_options")
