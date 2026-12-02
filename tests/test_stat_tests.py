#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (the tests both packages need, in one file). Transform:
#   author. The expected values of perm_ranksum and icc_oneway were taken from cartoagent/stats.py before the
#   functions moved here (seqscope/cartoagent at 5aa9141), so a change of a draw or a formula shows. Offline.
"""cartoagent_lite.stat_tests: Benjamini-Hochberg q values (from p and from -log10 p), the rank-sum permutation
test of two groups of Samples and the one-way ICC by unit. Checked against the definitions written out here,
against fixed values from before the move, and against the copy the home check calls.

Run: python3 tests/test_stat_tests.py   (needs numpy)
"""

import math
import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

import numpy as np  # noqa: E402

from cartoagent_lite import stat_tests as T  # noqa: E402


def raises(fn, *a, **k):
    try:
        fn(*a, **k)
    except ValueError as e:
        return str(e)
    raise AssertionError(f"{fn.__name__} did not stop")


def check_bh():
    p = np.array([0.001, 0.01, 0.03, 0.5, 1.0])
    assert np.allclose(T.bh(p), [0.005, 0.025, 0.05, 0.625, 1.0])
    assert np.allclose(T.bh(p[::-1]), [1.0, 0.625, 0.05, 0.025, 0.005]), "the order of the input is kept"
    assert T.bh(p.reshape(5, 1)).shape == (5, 1) and T.bh(np.zeros(0)).shape == (0,)
    assert np.allclose(T.bh([0.04, 0.04, 0.04]), 0.04), "tied p values share a q"
    assert "NaN p value" in raises(T.bh, [0.1, np.nan])
    # the same correction from -log10 p
    lp = -np.log10(p)
    assert np.allclose(T.bh_from_log10p(lp), T.bh(p))
    q = T.bh_from_log10p([np.inf, 400.0, 2.0, np.nan, -np.inf, 0.0])
    assert q[0] == 0.0 and q[1] == 0.0, "a p too small to store still ranks first"
    assert np.isnan(q[3]) and np.isnan(q[4]) and q[5] == 1.0
    assert np.isclose(q[2], 0.01 * 4 / 3), "four values are present: missing ones do not count"
    assert T.bh_from_log10p([]).shape == (0,) and np.isnan(T.bh_from_log10p([np.nan])).all()


def check_home_check_copy():
    """The home check's bh is this file's (one copy); it keeps its own way of refusing a NaN."""
    try:
        from cartoagent_lite import home_check as hc
    except ImportError:          # the home check needs scipy and pandas; this file does not
        return False
    p = np.array([0.2, 0.001, 0.04, 0.9])
    assert np.array_equal(hc.bh(p), T.bh(p))
    try:
        hc.bh([0.1, np.nan])
    except AssertionError:
        return True
    raise AssertionError("the home check's bh took a NaN")


def check_ranksum():
    a, b = [1.0, 2.0, 3.0, 4.0], [10.0, 11.0, 12.0, 13.0, 14.0]
    vals, labs = np.array(a + b), np.array(["A"] * 4 + ["B"] * 5)
    p = T.perm_ranksum(vals, labs, n_perm=20000, seed=0)
    exact = 2 / math.comb(9, 4)                       # complete separation: the smallest p of a 4 vs 5 design
    assert abs(p - exact) < 0.004, (p, exact)
    assert p == T.perm_ranksum(vals, labs, n_perm=20000, seed=0), "the same seed gives the same p"
    rev = T.perm_ranksum(vals[::-1], labs[::-1], n_perm=20000, seed=0, order=("A", "B"))
    assert abs(rev - exact) < 0.004, "`order` says which group is A, whatever comes first"
    assert T.perm_ranksum([1.0, 2.0], ["x", "y"], n_perm=200) == 1.0, "one against one is always 1"
    assert T.perm_ranksum([5.0] * 6, ["x"] * 3 + ["y"] * 3, n_perm=200) == 1.0, "all tied"
    assert np.isclose(p, 0.015499225038748062), "the value before the move"
    assert np.isclose(T.perm_ranksum(vals, labs, n_perm=99, seed=1), 0.01)
    mixed = T.perm_ranksum([1, 5, 2, 6, 3, 7.5, 4, 8], ["a", "b"] * 4, n_perm=5000, seed=3)
    assert np.isclose(mixed, 0.029194161167766446), mixed
    assert "exactly two groups" in raises(T.perm_ranksum, [1, 2, 3], ["a", "b", "c"])
    assert "has no values" in raises(T.perm_ranksum, [1, 2], ["a", "a"], order=("a", "b"))
    assert "2 values, 3 group labels" in raises(T.perm_ranksum, [1, 2], ["a", "b", "b"])
    r = T._avg_ranks(np.array([3.0, 1.0, 3.0, 2.0]))
    assert r.tolist() == [3.5, 1.0, 3.5, 2.0]


def check_icc():
    rng = np.random.default_rng(5)
    units = np.repeat(["d1", "d2", "d3", "d4"], 3)
    y = np.repeat([0.0, 1.0, 2.0, 3.0], 3) + rng.normal(0, 0.05, 12)
    res = T.icc_oneway(y, units, n_perm=2000, seed=0)
    assert res.icc > 0.99 and res.p < 0.01 and np.isnan(res.r_covariate)
    assert np.isclose(res.icc, 0.9987889455453892) and np.isclose(res.p, 0.0004997501249375312), res
    noise = T.icc_oneway(rng.normal(0, 1, 12), units, n_perm=2000, seed=0)
    assert noise.icc < 0.5 and noise.p > 0.05
    # by hand: two units of two values
    v = np.array([1.0, 2.0, 5.0, 6.0])
    msb, msw = 2 * ((1.5 - 3.5) ** 2 + (5.5 - 3.5) ** 2) / 1, (4 * 0.25) / 2
    assert np.isclose(T.icc_oneway(v, ["a", "a", "b", "b"], n_perm=10).icc, (msb - msw) / (msb + msw))
    # a covariate that explains the units leaves no unit effect
    cov = np.repeat([0.0, 1.0, 2.0, 3.0], 3)
    adj = T.icc_oneway(y, units, n_perm=500, seed=0, covariate=cov)
    assert adj.r_covariate > 0.99 and adj.icc < res.icc
    assert np.isnan(T.icc_oneway([1.0, 2.0, 3.0], ["a", "b", "c"]).icc), "no replicate"
    assert np.isnan(T.icc_oneway([1.0, 2.0, 3.0], ["a", "a", "a"]).icc), "one unit"
    assert "unit labels" in raises(T.icc_oneway, [1.0, 2.0], ["a"])
    assert "covariate values" in raises(T.icc_oneway, [1.0, 2.0], ["a", "b"], covariate=[1.0])


def main():
    check_bh()
    print("  ok: bh")
    both = check_home_check_copy()
    print("  ok: home_check_copy" + ("" if both else " (the home check's packages are not here: not compared)"))
    check_ranksum()
    print("  ok: ranksum")
    check_icc()
    print("  ok: icc")
    print("PASS tests/test_stat_tests.py (4 checks)")


if __name__ == "__main__":
    main()
