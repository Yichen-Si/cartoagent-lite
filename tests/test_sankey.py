#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (Sankey flows of a crosstab table); the checks of the layout
#   follow cartoagent's tests/test_plotting.py (seqscope/cartoagent, MIT). Transform: author. Offline: made-up tables.
"""cartoagent_lite.sankey: the lumping and order of the nodes, the layout of nodes and bands, the Sankey of one
region's crosstab rows (with the rows of molecules in no cell as nodes of their own, both columns on one scale), its
tables, the figure with no caption text in it, the caption and the script.

Run: python3 tests/test_sankey.py   (needs numpy, pandas and matplotlib)
"""

import contextlib
import io
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cartoagent_lite import sankey as S  # noqa: E402

TMP = tempfile.mkdtemp(prefix="sankey-test-")


def crosstab():
    """Rows of two regions as crosstab.py writes them: cells (A) against factors (B); in r1 also molecules in no
    cell (K_a -1) and in a cell without a cluster (K_a -2)."""
    rows = [("r1", 0, "cellA", 0, "fac0", 50.0), ("r1", 0, "cellA", 1, "fac1", 10.0),
            ("r1", 1, "cellB", 1, "fac1", 30.0), ("r1", 1, "cellB", 2, "fac2", 0.5),
            ("r1", 2, "cellC", 0, "fac0", 0.4), ("r1", 2, "cellC", 2, "fac2", 0.0),
            ("r1", -1, "no cell", 0, "fac0", 5.0), ("r1", -2, "cell without a cluster", 1, "fac1", 4.0),
            ("r2", 0, "cellA", 0, "fac0", 20.0), ("r2", 1, "cellB", 1, "fac1", 20.0)]
    t = pd.DataFrame(rows, columns=["roi", "K_a", "name_a", "K_b", "name_b", "joint"])
    t.insert(1, "layer_a", "cells-cell")
    t.insert(4, "layer_b", "fac")
    t["both_coverage"] = np.where(t.roi == "r1", 0.9, 1.0)
    t["color_a"] = t["K_a"].map({0: "#ff0000", 1: "#00ff00", 2: "#0000ff", -1: "#bdbdbd", -2: "#dedede"})
    t["color_b"] = t["K_b"].map({0: "#111111", 1: "#222222", 2: "#333333"})
    return t


def check_nodes():
    assert S.lump_small({0: 98.0, 1: 1.5, -1: 0.5}, 0.01) == {0: 0, 1: 1, -1: -1}
    assert S.lump_small({0: 99.5, 1: 0.5}, 0.01) == {0: 0, 1: S.OTHER_K}
    assert S.lump_small({0: 99.5, 1: 0.5, -2: 0.1}, 0.01, keep=(-2,), other=-3) == {0: 0, 1: -3, -2: -2}
    res = {"nodes": [{0: 5.0, 1: 3.0, -1: 1.0}, {0: 2.0, 1: 6.0}],
           "flows": [{(0, 1): 5.0, (1, 0): 2.0, (1, 1): 1.0, (-1, 1): 0.0}]}
    assert S.order_nodes(res, "mass") == [[0, 1, -1], [1, 0]]
    assert S.order_nodes(res, "barycenter") == [[0, 1, -1], [1, 0]]        # 1 draws from the first node
    assert S.order_nodes(res, "mass", tail=(-1,)) == [[0, 1, -1], [1, 0]]
    assert S.order_nodes(res, "mass", tail=()) == [[0, 1], [1, 0]]


def check_layout():
    ys = S.spread_positions([0, 0.1, 0.2], 1.0, lo=0)
    assert np.allclose(np.diff(ys), 1.0) and ys[0] >= 0
    cols = [{"nodes": [{"key": 0, "mass": 3.0}, {"key": 1, "mass": 1.0}]}, {"nodes": [{"key": 0, "mass": 4.0}]}]
    nodes, bands = S.alluvial_layout(cols, [(0, 0, 0, 3.0), (0, 1, 0, 1.0)], 42.0, 2.0)
    h0, h1 = (nodes[(0, k)][1] - nodes[(0, k)][0] for k in (0, 1))
    assert np.isclose(h0, 3 * h1) and np.isclose(nodes[(1, 0)][1] - nodes[(1, 0)][0], h0 + h1)
    assert len(bands) == 2 and np.isclose(bands[0][5] - bands[0][4], h0)


def check_from_crosstab():
    t = crosstab()
    d = t[t.roi == "r1"]
    res = S.from_crosstab(d, min_node=0.01)
    assert np.isclose(res["total"], 99.9)
    left, right = res["nodes"]
    assert np.isclose(sum(left.values()), sum(right.values()))                       # one scale for both columns
    assert left[-1] == 5.0 and left[-2] == 4.0 and S.LUMPED_K in left and 2 not in left   # cellC (0.4) lumped
    assert right[S.LUMPED_K] == 0.5 and 2 not in right and np.isclose(right[0], 55.4)   # fac2: 0.5 % of 99.9
    order = S.order_nodes(res, "barycenter", tail=(S.LUMPED_K, S.NO_CELL_K, S.NO_CLUSTER_K))
    assert order[0] == [0, 1, S.LUMPED_K, -1, -2], order
    flows, nodes = S.tables(d, res, order, "K:name")
    assert list(flows.columns) == S.FLOW_COLS and list(nodes.columns) == S.NODE_COLS
    n0 = nodes[nodes.column == 0].set_index("K")
    assert n0.at[-1, "label"] == "no cell" and n0.at[-2, "color"] == "#dedede" and n0.at[0, "label"] == "0:cellA"
    assert n0.at[S.LUMPED_K, "label"] == S.LUMPED and n0.at[S.LUMPED_K, "members"] == "2"
    assert np.isclose(nodes.groupby("column")["pct"].sum(), 1.0).all()
    f = flows.set_index(["K_from", "K_to"])
    assert np.isclose(f.at[(0, 1), "frac_of_from"], 10 / 60) and np.isclose(f.at[(-1, 0), "mass"], 5.0)
    assert flows.groupby("K_from")["frac_of_from"].sum().round(9).eq(1.0).all()
    cap = S.caption(d, res, nodes, "weighted (count x P_a x P_b)")
    for words in ("cells-cell (left)", "fac (right)", "100 molecules that have a label of fac", "'no cell'",
                  "'cell without a cluster'", "1 of cells-cell", "not tests", "weighted (count x P_a x P_b)"):
        assert words in cap, (words, cap)
    r2 = S.from_crosstab(t[t.roi == "r2"])
    assert "labelled in both layers (100.0 %" in S.caption(t[t.roi == "r2"], r2, S.tables(
        t[t.roi == "r2"], r2, S.order_nodes(r2, "mass"))[1])


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = S.main(argv)
    return code, out.getvalue(), err.getvalue()


def check_script():
    tab = os.path.join(TMP, "cells_x_fac.crosstab.tsv")
    crosstab().to_csv(tab, sep="\t", index=False)
    with open(os.path.join(TMP, "cells_x_fac.crosstab.settings.txt"), "w") as fh:
        fh.write("dataset: x\nweights: hard (count, for the most probable label K1 of each layer)\n")
    out_dir = os.path.join(TMP, "results")
    code, out, err = run([tab, "--out-dir", out_dir, "--titles", "Cells,Factors"])
    assert code == 0, err
    names = sorted(os.listdir(out_dir))
    want = ["cells_x_fac.sankey.tsv", "cells_x_fac.sankey.nodes.tsv", "cells_x_fac.sankey.settings.txt"] + [
        f"cells_x_fac.{r}.sankey.{e}" for r in ("r1", "r2") for e in ("png", "pdf", "caption.md")]
    assert names == sorted(want), names
    nodes = pd.read_csv(os.path.join(out_dir, "cells_x_fac.sankey.nodes.tsv"), sep="\t")
    assert set(nodes.roi) == {"r1", "r2"} and (nodes.groupby(["roi", "column"])["pct"].sum().round(4) == 1).all()
    cap = open(os.path.join(out_dir, "cells_x_fac.r1.sankey.caption.md")).read()
    assert "(hard (count, for the most probable label K1 of each layer))" in cap and "Cells" not in cap
    assert "r1: 100 molecules in the flows" in out, out
    assert "weights: hard" in open(os.path.join(out_dir, "cells_x_fac.sankey.settings.txt")).read()
    code, out, err = run([tab, "--roi", "r2", "--out-dir", out_dir, "--name", "one", "--order", "mass"])
    assert code == 0 and sorted(n for n in os.listdir(out_dir) if n.startswith("one.")) == sorted(
        ["one.sankey.tsv", "one.sankey.nodes.tsv", "one.sankey.settings.txt", "one.r2.sankey.png",
         "one.r2.sankey.pdf", "one.r2.sankey.caption.md"]), err
    for argv, words in (([tab, "--roi", "r9"], "no region r9"),
                        ([os.path.join(TMP, "none.tsv")], "was not found"),
                        ([tab, "--titles", "A"], "two titles"),
                        ([tab, "--min-node", "2"], "--min-node")):
        code, out, err = run(argv + ["--out-dir", out_dir])
        assert code == 2 and err.startswith("error: ") and words in err and err.count("\n") == 1, err
    bad = os.path.join(TMP, "bad.tsv")
    pd.DataFrame({"roi": ["r"], "joint": [1.0]}).to_csv(bad, sep="\t", index=False)
    code, out, err = run([bad, "--out-dir", out_dir])
    assert code == 2 and "is not a crosstab table" in err, err


CHECKS = [check_nodes, check_layout, check_from_crosstab, check_script]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_sankey.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
