#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (compare_models.py and match_colors.py). Transform: author.
#   Offline: two made-up Datasets in tests/fixtures/compare_models read through folder_fetcher.
"""cartoagent_lite.compare_models and match_colors: the numpy one-to-one matching against every assignment, the row
order, the script on made-up model tables of one Dataset and of two, the gene panel, the stops with their sentence,
colouring one model like another, and the colour table that maps.py reads.

Run: python3 tests/test_compare_models.py   (needs numpy, pandas and matplotlib; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import itertools
import os
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
FIX = os.path.join(TESTS_DIR, "fixtures", "compare_models")
TOY, OTHER = os.path.join(FIX, "toy"), os.path.join(FIX, "other")
A_ADDR, B_ADDR = "s3://example-bucket/toy/catalog.yaml", "s3://example-bucket/other/catalog.yaml"
os.environ["CARTOAGENT_LITE_INDEX"] = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")

if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas", "matplotlib")):
    print("SKIP tests/test_compare_models.py (numpy, pandas or matplotlib not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cartoagent_lite import compare_models as cm  # noqa: E402
from cartoagent_lite import maps  # noqa: E402
from cartoagent_lite import match_colors as mc  # noqa: E402

TMP = tempfile.mkdtemp(prefix="compare-models-test-")


def run(main, argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main(argv)
    return code, out.getvalue(), err.getvalue()


def compare(a, b, *extra, cdir_a=TOY, cdir_b=TOY):
    out = tempfile.mkdtemp(dir=TMP)
    code, so, se = run(cm.main, ["--a", a, "--b", b, "--catalog-dir-a", cdir_a, "--catalog-dir-b", cdir_b,
                                 "--out-dir", out, *extra])
    return code, so, se, out


def best_total(s):
    """The largest summed similarity of any one-to-one assignment (every assignment tried)."""
    n, m = s.shape
    if n <= m:
        return max(sum(s[i, c] for i, c in enumerate(p)) for p in itertools.permutations(range(m), n))
    return best_total(s.T)


def check_one_to_one():
    rng = np.random.default_rng(3)
    for _ in range(150):
        n, m = (int(x) for x in rng.integers(1, 7, 2))
        s = rng.random((n, m))
        pairs = cm.one_to_one(s)
        assert len(pairs) == min(n, m)
        assert len({i for i, _ in pairs}) == len(pairs) == len({j for _, j in pairs})
        assert abs(sum(s[i, j] for i, j in pairs) - best_total(s)) < 1e-9
    s = np.array([[0.1, np.nan], [0.8, 0.2]])           # NaN counts as -1
    assert sorted(cm.one_to_one(s)) == [(0, 0), (1, 1)] or sorted(cm.one_to_one(s)) == [(0, 1), (1, 0)]
    assert sorted(cm.one_to_one(np.array([[0.1, 0.9], [0.8, 0.2]]))) == [(0, 1), (1, 0)]
    assert cm.one_to_one(np.zeros((0, 3))) == []
    if importlib.util.find_spec("scipy") is not None:   # where scipy is there, the pairs are scipy's
        from scipy.optimize import linear_sum_assignment
        for _ in range(100):
            n, m = (int(x) for x in rng.integers(1, 12, 2))
            s = rng.random((n, m))
            r, c = linear_sum_assignment(-s)
            assert sorted(cm.one_to_one(s)) == sorted(zip(r.tolist(), c.tolist()))


def check_order():
    rng = np.random.default_rng(5)
    for _ in range(40):
        n = int(rng.integers(1, 25))
        x = rng.random((n, 3))
        o = list(cm.cluster_order(x))
        assert sorted(o) == list(range(n))
    # three groups of rows: each group comes out in one piece
    centres = np.array([[0, 0], [10, 0], [0, 10]], dtype=float)
    lab = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2])
    x = centres[lab] + rng.random((9, 2)) * 0.1
    o = list(cm.cluster_order(x))
    runs = [lab[o[i]] for i in range(9) if i == 0 or lab[o[i]] != lab[o[i - 1]]]
    assert len(runs) == 3, [lab[i] for i in o]
    # matched pairs land on the diagonal
    sim = np.array([[0.1, 0.9, 0.2], [0.8, 0.1, 0.3]])
    rows, cols = cm.heatmap_order(sim, [(0, 1), (1, 0)])
    assert [dict([(0, 1), (1, 0)])[r] for r in rows] == cols[:2]


def check_script_one_dataset():
    code, so, se, out = compare(f"{A_ADDR}:m4", f"{A_ADDR}:m6")
    assert code == 0, se
    name = "m4_vs_m6"
    for suffix in (".compare-models.tsv", ".compare-models.matched.tsv", ".similarity.png", ".similarity.pdf",
                   ".similarity.caption.md", ".settings.txt"):
        assert os.path.isfile(os.path.join(out, name + suffix)), suffix
    pairs = pd.read_csv(os.path.join(out, f"{name}.compare-models.tsv"), sep="\t")
    assert len(pairs) == 4 * 6
    assert list(pairs.columns[:8]) == cm.PAIR_COLS
    assert set(pairs.model_a) == {"toy:m4"} and set(pairs.layer_b) == {"m6"}
    m = pd.read_csv(os.path.join(out, f"{name}.compare-models.matched.tsv"), sep="\t")
    got = {int(r.K_a): int(r.K_b) for r in m[m.status == "matched"].itertuples()}
    assert got == {0: 1, 1: 4, 2: 0, 3: 3}, got           # each block finds its block
    left = m[m.status == "unmatched_b"]
    assert sorted(left.K_b) == [2, 5]
    assert int(left[left.K_b == 5].K_a.iloc[0]) in (0, 1)   # the mix of blocks 0 and 1 is nearest to one of them
    assert m[m.status == "matched"].name_a.tolist()[0] in ("Alpha", "Beta", "Gamma", "Delta")
    assert all(m[m.status == "matched"].mutual_best)
    st = open(os.path.join(out, f"{name}.settings.txt")).read()
    for words in ("metric: cosine", "transform: none", "min similarity (below it a one-to-one pair is weak): 0.5",
                  "genes: shared (30 used", "one kidney study", "not tests"):
        assert words in st, words
    cap = open(os.path.join(out, f"{name}.similarity.caption.md")).read()
    assert "toy:m4 (rows)" in cap and "draft names" in cap and "30 genes" in cap
    assert "m4_vs_m6.compare-models.matched.tsv" in so
    # a model of segmented cells is read from its `post` table; settings given are stated
    code, so, se, out = compare(f"{A_ADDR}:m4", f"{A_ADDR}:cells", "--metric", "pearson", "--transform", "sqrt",
                                "--min-similarity", "0.7", "--name", "cells")
    assert code == 0, se
    st = open(os.path.join(out, "cells.settings.txt")).read()
    assert "metric: pearson" in st and "transform: sqrt" in st and ": 0.7" in st
    m = pd.read_csv(os.path.join(out, "cells.compare-models.matched.tsv"), sep="\t")
    assert {int(r.K_b): int(r.K_a) for r in m[m.status == "matched"].itertuples()} == {0: 1, 1: 3, 2: 0}


def check_script_two_datasets_and_panel():
    code, so, se, out = compare(f"{A_ADDR}:m4", f"{B_ADDR}:o3", "--no-plot", cdir_b=OTHER)
    assert code == 0, se
    assert not os.path.exists(os.path.join(out, "m4_vs_o3.similarity.png"))
    m = pd.read_csv(os.path.join(out, "m4_vs_o3.compare-models.matched.tsv"), sep="\t")
    assert set(m.model_b) == {"other:o3"}
    assert {int(r.K_a): int(r.K_b) for r in m[m.status == "matched"].itertuples()} == {3: 0, 0: 1, 1: 2}
    # panel: the toy Dataset's panel has 24 of the 30 genes
    code, so, se, out = compare(f"{A_ADDR}:m4", f"{B_ADDR}:o3", "--genes", "panel", "--no-plot", cdir_b=OTHER)
    assert code == 0, se
    pairs = pd.read_csv(os.path.join(out, "m4_vs_o3.compare-models.tsv"), sep="\t")
    assert set(pairs.n_genes) == {24}
    # a gene file
    gf = os.path.join(TMP, "genes.txt")
    with open(gf, "w") as f:
        f.write("gene\n" + "\n".join(f"G{i:02d}" for i in range(1, 13)) + "\nNOPE\n")
    code, so, se, out = compare(f"{A_ADDR}:m4", f"{A_ADDR}:m6", "--genes", gf, "--no-plot")
    assert code == 0, se
    assert "1 of 13 genes" in se
    assert set(pd.read_csv(os.path.join(out, "m4_vs_m6.compare-models.tsv"), sep="\t").n_genes) == {12}


def check_stops():
    code, so, se, out = compare("m4", f"{A_ADDR}:m6")
    assert code == 2 and se.startswith("error: 'm4' does not name a model"), se
    code, so, se, out = compare(f"{A_ADDR}:empty", f"{A_ADDR}:m6")
    assert code == 2 and "publishes no gene-by-factor table" in se, se
    gf = os.path.join(TMP, "few.txt")
    with open(gf, "w") as f:
        f.write("G01\nG02\nG03\n")
    code, so, se, out = compare(f"{A_ADDR}:m4", f"{A_ADDR}:m6", "--genes", gf)
    assert code == 2 and "only 3 genes" in se, se
    assert len(se.strip().splitlines()) == 1, se


def check_match_colors():
    code, so, se, out = compare(f"{A_ADDR}:m4", f"{A_ADDR}:m6", "--no-plot")
    assert code == 0, se
    table = os.path.join(out, "m4_vs_m6.compare-models.tsv")
    code, so, se = run(mc.main, [table, "--out-dir", out])
    assert code == 0, se
    t = pd.read_csv(os.path.join(out, "m6_like_m4.colors.tsv"), sep="\t")
    assert list(t.columns) == mc.TABLE_COLS and set(t.layer) == {"m6"}
    ref = {0: "#e69f00", 1: "#56b4e9", 2: "#009e73", 3: "#f0e442"}
    matched = t[t.how == "matched"]
    assert {int(r.K): r.hex for r in matched.itertuples()} == {1: ref[0], 4: ref[1], 0: ref[2], 3: ref[3]}
    other = t[t.how != "matched"]
    assert not set(other.hex) & set(ref.values())
    st = open(os.path.join(out, "m6_like_m4.colors.settings.txt")).read()
    assert "min score: 0.3" in st and "one kidney study" in st
    # the colour table maps.py reads: the m6 rows only, as K -> hex
    assert maps.read_color_table(os.path.join(out, "m6_like_m4.colors.tsv"), "m6")[1] == ref[0]
    # both models in one file, and the other way round
    code, so, se = run(mc.main, [table, "--include-ref", "--name", "both", "--out-dir", out])
    assert code == 0, se
    both = os.path.join(out, "both.colors.tsv")
    assert maps.read_color_table(both, "m4") == ref
    assert maps.read_color_table(both, "m6")[4] == ref[1]
    code, so, se = run(mc.main, [table, "--reverse", "--out-dir", out])
    assert code == 0, se
    r = pd.read_csv(os.path.join(out, "m4_like_m6.colors.tsv"), sep="\t")
    assert set(r.layer) == {"m4"} and (r.how == "matched").all()
    code, so, se = run(mc.main, [table, "--min-score", "2", "--name", "none", "--out-dir", out])
    assert code == 0 and (pd.read_csv(os.path.join(out, "none.colors.tsv"), sep="\t").how == "new").all()
    code, so, se = run(mc.main, [os.path.join(out, "nope.tsv"), "--out-dir", out])
    assert code == 2 and se.startswith("error: The table") and len(se.strip().splitlines()) == 1, se
    # the palette and shades cartoagent takes from here
    assert mc.palette(3) == mc.OKABE_ITO[:3] and len(set(mc.palette(60))) == 60
    assert mc.shade("#ff0000", 1) != "#ff0000" and round(mc.distance("#000000", "#ffffff")) == 442


def main():
    for name, fn in sorted((k, v) for k, v in globals().items() if k.startswith("check_")):
        fn()
        print(f"ok {name}")
    print("all compare_models tests passed")


if __name__ == "__main__":
    main()
