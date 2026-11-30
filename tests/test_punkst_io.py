#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 (port of the punkst readers scattered over the drivers of
#   earlier analysis code by the same author (not distributed)). OFFLINE, synthetic.
#   SKIPS (exit 0) when numpy/scipy are absent so the stdlib-only test loop stays green.
"""cartoagent_lite.punkst_io on tiny punkst-format files: the results / model / hex readers, the co-ordered hex+results stream
(a dropped row, a leftover row), and the three joins (subsequence walk, rounded key, k-d tree within a tolerance).

Run: python3 tests/test_punkst_io.py
"""
import os
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_punkst_io: numpy/scipy not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import punkst_io as pio  # noqa: E402

RES = ("#random_key\tx\ty\t0\t1\t2\n"
       "k0\t0.0000\t0.0000\t0.100\t0.700\t0.200\n"
       "k1\t18.0000\t0.0000\t0.600\t0.300\t0.100\n"
       "k3\t54.0000\t0.0000\t0.2\t0.2\t0.6\n")
HEX = ("k0\t0.0000\t0.0000\t2\t5\t3 4\t7 1\n"
       "k1\t18.0000\t0.0000\t1\t2\t3 2\n"
       "k2\t36.0000\t0.0000\t1\t1\t9 1\n"                  # dropped by the fit
       "k3\t54.0000\t0.0000\t2\t6\t0 5\t3 1\n")


def files(d):
    open(f"{d}/r.tsv", "w").write(RES)
    open(f"{d}/h.txt", "w").write(HEX)
    return f"{d}/r.tsv", f"{d}/h.txt"


def raises(exc, fn, *a, match=None):
    try:
        fn(*a)
    except exc as e:
        assert match is None or match in str(e), (match, str(e))
        return True
    raise AssertionError(f"{fn.__name__} did not raise {exc.__name__}")


def test_readers():
    with tempfile.TemporaryDirectory() as d:
        r, h = files(d)
        xy, P, fid = pio.read_results(r)
        assert xy.dtype == np.float64 and P.dtype == np.float32 and xy.shape == (3, 2) and P.shape == (3, 3)
        assert xy[:, 0].tolist() == [0.0, 18.0, 54.0] and fid.tolist() == [0, 1, 2]
        assert np.array_equal(P[0], np.array(["0.100", "0.700", "0.200"], dtype=np.float32))
        ks, x, y, lab = pio.read_labels(r, 3)
        assert ks == ["k0", "k1", "k3"] and lab.dtype == np.int16 and lab.tolist() == [1, 0, 2]
        ks, x, y, lab = pio.read_labels(r, 3, box=(10, 60, -1, 1))
        assert ks == ["k1", "k3"] and x.tolist() == [18.0, 54.0]
        raises(ValueError, pio.read_labels, r, 24, match="not a K=24 model")
        open(f"{d}/bad.tsv", "w").write(RES.replace("\t0\t1\t2\n", "\t1\t2\t3\n", 1))
        raises(ValueError, pio.read_labels, f"{d}/bad.tsv", 3)      # topics not named 0..K-1
        ks, x, y, tot = pio.read_hex_index(h)
        assert ks == ["k0", "k1", "k2", "k3"] and tot.dtype == np.int64 and tot.tolist() == [5, 2, 1, 6]
        open(f"{d}/m.tsv", "w").write("Feature\t0\t1\nGapdh\t1.5\t2.25\nActb\t0.25\t4\n")
        genes, B = pio.read_beta(f"{d}/m.tsv", 2)
        assert genes == ["Gapdh", "Actb"] and B.dtype == np.float64 and B.tolist() == [[1.5, 2.25], [0.25, 4.0]]
        open(f"{d}/m2.tsv", "w").write("Feature\tA\tB\tC\nGapdh\t1\t2\t3\n")
        assert pio.read_beta(f"{d}/m2.tsv", 2)[1].tolist() == [[1.0, 2.0]]   # unnamed topics: columns 1..K


def test_co_ordered():
    with tempfile.TemporaryDirectory() as d:
        r, h = files(d)
        rows = list(pio.co_ordered(h, r))
        assert [i for i, _, _ in rows] == [0, 1, 2, 3]
        assert rows[0][1].tolist() == [[3, 4], [7, 1]] and rows[3][1].tolist() == [[0, 5], [3, 1]]
        assert rows[0][2] == ["0.100", "0.700", "0.200"] and rows[2][2] is None and rows[3][2] == ["0.2", "0.2", "0.6"]
        assert sum(int(t[:, 1].sum()) for _, t, _ in rows) == 14
        assert len(list(pio.co_ordered(h, r, max_rows=2))) == 2
        open(f"{d}/r2.tsv", "w").write(RES + "k9\t99.0\t0.0\t1\t0\t0\n")   # a results row past the hex file's end
        raises(ValueError, lambda: list(pio.co_ordered(h, f"{d}/r2.tsv")), match="left over")
        open(f"{d}/h0.txt", "w").write("k0\t0.0\t0.0\t0\t0\n")           # a row with no tokens
        assert next(pio.co_ordered(f"{d}/h0.txt", r, 1))[1].shape == (0, 2)
        open(f"{d}/hx.txt", "w").write("k0\t0.0\t0.0\t1\t4\t3 x\n")       # a token that is not a number
        raises(ValueError, lambda: list(pio.co_ordered(f"{d}/hx.txt", r, 1)))


def test_joins():
    mx = np.array([0.0, 1.0, 2.0, 3.0, 4.0]); my = np.zeros(5)
    idx = pio.to_master(None, np.array([1.004, 3.0]), np.array([0.0, 0.0]), None, mx, my)
    assert idx.tolist() == [1, 3]
    idx = pio.to_master(["b", "e"], np.array([1.0, 4.0]), np.zeros(2), list("abcde"), mx, my)
    assert idx.tolist() == [1, 4]
    raises(ValueError, pio.to_master, None, np.array([3.0, 1.0]), np.zeros(2), None, mx, my)   # out of order
    raises(ValueError, pio.to_master, None, np.array([1.02]), np.zeros(1), None, mx, my)       # beyond 0.01
    assert pio.on_master(5, np.array([1, 3]), np.array([7, 8])).tolist() == [-1, 7, -1, 8, -1]
    xy = np.array([[1.004, 2.0], [5.0, 5.0], [1.0, 2.006]])
    d = pio.kit_key_join(xy, np.array([1.0, 1.0]), np.array([2.0, 2.01]), np.array([3, 4]))
    assert d.tolist() == [3, -2, 4]                        # 1.004 -> 1.0; 2.006 -> 2.01
    hx, hy = np.array([0.0, 18.0, 36.0]), np.zeros(3)
    ii, ok, dd = pio.kdtree_join(hx, hy, np.array([18.3, 36.0, 50.0]), np.zeros(3, np.float32), 4.5)
    assert ii[ok].tolist() == [1, 2] and ok.tolist() == [True, True, False]
    raises(ValueError, pio.kdtree_join, hx, hy, np.array([18.0, 19.0]), np.zeros(2), 4.5, match="claim one hexagon")
    assert pio.kit_key_join(xy, np.array([1.0, 1.0]), np.array([2.0, 2.01]), np.array([3, 4])).dtype == np.int64


def test_pitch_relative():
    """Review of PR #36, findings 4-5: tolerance and decimals follow the raw pitch, and are the values of record (0.01, 2 / 3
    decimals) on the three test lattices (pup 18 x 1, VisiumHD 12 x 1, E18.5 18 x 2 raw units)."""
    for p in (12.0, 18.0, 36.0, 10.0, 1e4):
        assert pio.join_tol(p) == 0.01 and pio.coord_decimals(p) == 2 and pio.coord_decimals(p, 3) == 3, p
    assert pio.coord_decimals(1.0) == 2 and pio.coord_decimals(0.5) == 3 and pio.coord_decimals(0.1) == 3
    assert pio.coord_decimals(0.012) == 4 and pio.coord_decimals(1.8e-5) == 7 and pio.coord_decimals(1.8e-5, 3) == 8
    assert abs(pio.join_tol(1.8e-5) - 1.8e-8) < 1e-20 and pio.join_tol(1.2) == 1.2e-3
    for bad in (0.0, -1.0, float("nan"), float("inf")):
        raises(ValueError, pio.join_tol, bad); raises(ValueError, pio.coord_decimals, bad)
    xy = np.array([(i + 0.5 * (j % 2), j * np.sqrt(3) / 2) for j in range(20) for i in range(20)]) * 18.0
    assert abs(pio.sample_pitch(np.r_[xy, xy[:5]]) - 18.0) < 1e-9 and abs(pio.sample_pitch(xy * 1e-6) - 1.8e-5) < 1e-15


def test_metre_lattice():
    """Review of PR #36, finding 4: an 18 um lattice stored in metres (pitch 1.8e-5). At the fixed 0.01 every row lies within
    tolerance of hundreds of others: the joins of record would take the first candidate, silently. Now: refused at 0.01 (ambiguous),
    exact at join_tol(pitch)."""
    p = 1.8e-5; n = 30
    mx = np.arange(n) * p; my = np.zeros(n)
    keep = np.r_[0:7, 8:n]                                     # the fit dropped row 7
    raises(ValueError, pio.to_master, None, mx[keep], my[keep], None, mx, my)          # 0.01: ambiguous (was: rows 0..28, silently)
    tol = pio.join_tol(p)
    assert pio.to_master(None, mx[keep], my[keep], None, mx, my, tol).tolist() == keep.tolist()
    raises(ValueError, pio.to_master, None, mx[[8]] + 0.4 * p, my[[8]], None, mx, my, tol)   # 0.4 pitch off: no master row
    ks = [f"k{i}" for i in range(n)]                           # keyed walks disambiguate on keys (unchanged)
    assert pio.to_master([ks[i] for i in keep], mx[keep], my[keep], ks, mx, my, tol).tolist() == keep.tolist()
    with tempfile.TemporaryDirectory() as d:
        with open(f"{d}/h.txt", "w") as fh:
            fh.write("".join(f"k{i}\t{mx[i]:.9f}\t0.000000000\t1\t{i + 1}\t0 {i + 1}\n" for i in range(n)))
        with open(f"{d}/r.tsv", "w") as fh:
            fh.write("#random_key\tx\ty\t0\t1\n" + "".join(f"k{i}\t{mx[i]:.9f}\t0.000000000\t0.5\t0.5\n" for i in keep))
        raises(ValueError, lambda: list(pio.co_ordered(f"{d}/h.txt", f"{d}/r.tsv")))   # 0.01: results row 6 also fits hex row 7
        got = [th is not None for _, _, th in pio.co_ordered(f"{d}/h.txt", f"{d}/r.tsv", tol=tol)]
        assert got == [i != 7 for i in range(n)], got
    # rounded-key join: two kit rows on one 2-decimal key with different domains is refused; enough decimals separate them
    kx = mx.copy(); ky = np.zeros(n); kd = np.arange(n) % 3                # every row rounds to (0.0, 0.0) at 2 decimals
    raises(ValueError, pio.kit_key_join, np.column_stack([kx, ky]), kx, ky, kd)    # (was: every row -> the last kit row's domain)
    dec = pio.coord_decimals(pio.sample_pitch(np.column_stack([kx, ky])))
    assert dec == 7 and pio.kit_key_join(np.column_stack([kx, ky]), kx, ky, kd, decimals=dec).tolist() == kd.tolist()
    same = pio.kit_key_join(np.array([[1.0, 2.0]]), np.array([1.001, 1.004]), np.array([2.0, 2.0]), np.array([5, 5]))
    assert same.tolist() == [5]                                # one key, one domain: not ambiguous (the kit of record may repeat)


if __name__ == "__main__":
    test_readers()
    test_co_ordered()
    test_joins()
    test_pitch_relative()
    test_metre_lattice()
    print("PASS test_punkst_io")
