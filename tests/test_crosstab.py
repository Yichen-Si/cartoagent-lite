#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (two layers on the same molecules). Transform: author. Offline:
#   made-up molecule tables with cell ids, a made-up table of cells and a stand-in for punkst (tests/regions_toy.py).
"""cartoagent_lite.crosstab and the cell-label join of cartoagent_lite.composition: the joint mass of two layers
(weighted and hard), the crosstab table, the agreement of the two layers (NMI, ARI), the join of each cell's cluster
to its molecules, the rows for molecules in no cell and in a cell without a cluster, the choice and order of the
heatmap's rows and columns, the figure with no caption text in it, the scripts from the regions to the result files
(a cell layer against a pixel model, composition with a cell layer) and the agreement in space of two models
(compare_models --spatial).

Run: python3 tests/test_crosstab.py   (needs numpy, pandas and matplotlib)
"""

import contextlib
import io
import itertools
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import compare_models as M  # noqa: E402
from cartoagent_lite import composition as C  # noqa: E402
from cartoagent_lite import crosstab as X  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = tempfile.mkdtemp(prefix="crosstab-test-")
ADDR = "s3://example-bucket/toy-layers/catalog.yaml"


def table():
    """Six molecules in one region: layer m (three slots) and layer c (cells: one slot), with cell ids."""
    return pd.DataFrame({
        "x": [1.0, 2, 3, 4, 5, 6], "y": [1.0] * 6, "gene": list("AABBCA"), "count": [1, 2, 1, 1, 1, 3],
        "cell_id": ["c1", "c1", "c2", "UNASSIGNED", "c9", "c2"], "roi": ["r1"] * 6,
        "m_K1": [0, 0, 1, 1, 2, -1], "m_P1": [0.5, 1.0, 0.6, 1.0, 1.0, 0.0],
        "m_K2": [1, 1, 0, -1, 0, -1], "m_P2": [0.5, 0.0, 0.4, 0.0, 0.0, 0.0],
        "m_K3": [-1] * 6, "m_P3": [0.0] * 6,
        "c_K1": [0, 0, 1, -1, -1, 1], "c_P1": [1.0, 1.0, 1.0, 0.0, 0.0, 1.0]})


LM = C.Layer("m", 3, {0: "zero", 1: "one"}, {0: "#ff0000", 2: "#0000ff"})
LC = C.Layer("c", 2, {0: "cellA", 1: "cellB"}, {0: "#00ff00"})


def check_joint():
    t = table()
    J = X.joint_matrix(t, "c", "m", 2, 3)
    # c0: molecules 1 (0.5 to m0, 0.5 to m1) and 2 (count 2, all m0); c1: molecule 3 (0.6 m1, 0.4 m0); the others
    # have no label in one layer
    assert np.allclose(J, [[2.5, 0.5, 0.0], [0.4, 0.6, 0.0]]), J
    H = X.joint_matrix(t, "c", "m", 2, 3, hard=True)
    assert np.allclose(H, [[3.0, 0.0, 0.0], [0.0, 1.0, 0.0]]), H
    assert np.allclose(X.joint_matrix(t, "m", "c", 3, 2), J.T), "the joint of B x A is the transpose"


def check_table():
    ct = X.crosstab(table(), LC, LM)
    assert list(ct.columns) == X.CROSSTAB_COLS + ["total", "both_coverage"]
    assert len(ct) == 4 and list(ct["K_b"].unique()) == [0, 1], "labels with no mass have no row"
    r = ct[(ct.K_a == 0) & (ct.K_b == 0)].iloc[0]
    assert np.isclose(r.joint, 2.5) and np.isclose(r.total, 4.0) and np.isclose(r.expected, 3.0 * 2.9 / 4.0)
    assert np.isclose(r.log2oe, np.log2(3.0 / (2.175 + 0.5))) and np.isclose(r.frac_of_a, 2.5 / 3)
    assert np.isclose(r.frac_of_b, 2.5 / 2.9) and np.isnan(r.log10p), "the test is punkst's: the column stays empty"
    assert np.isclose(r.both_coverage, 4 / 9) and (r.name_a, r.name_b) == ("cellA", "zero")
    assert np.isclose(ct["joint"].sum(), r.total)
    ident = X.crosstab(table(), LC, LM, identity={"sample": "s", "dataset": "d"})
    assert list(ident.columns)[-2:] == ["sample", "dataset"] and set(ident["dataset"]) == {"d"}
    col = X.add_colors(ct.copy(), LC.colors, LM.colors)
    assert list(col["color_a"].unique()) == ["#00ff00", X.MISSING_HEX] and col["color_b"].iloc[0] == "#ff0000"
    for bad, words in (((LC, LC), "must be different layers"), ((LC, C.Layer("zz", 2)), "no columns for layer 'zz'")):
        try:
            X.crosstab(table(), *bad)
        except X.CrosstabError as e:
            assert words in str(e)
        else:
            raise AssertionError(words)
    assert list(X.crosstab(table().iloc[:0], LC, LM).columns) == X.CROSSTAB_COLS


def _ari(a, b):
    """The adjusted Rand index of two label vectors by counting pairs."""
    same = [(a[i] == a[j], b[i] == b[j]) for i, j in itertools.combinations(range(len(a)), 2)]
    n = len(same)
    both = sum(1 for x, y in same if x and y)
    sa, sb = sum(1 for x, _ in same if x), sum(1 for _, y in same if y)
    exp = sa * sb / n
    return (both - exp) / ((sa + sb) / 2 - exp)


def check_agreement():
    same = X.agreement(np.diag([5.0, 3.0, 2.0]))
    assert np.isclose(same["nmi"], 1.0) and np.isclose(same["ari"], 1.0) and same["n"] == 10.0
    indep = X.agreement(np.outer([10, 30], [20, 20]))
    assert abs(indep["nmi"]) < 1e-12 and abs(indep["ari"]) < 0.02
    rng = np.random.default_rng(3)
    a, b = rng.integers(0, 3, 60), rng.integers(0, 4, 60)
    b = np.where(rng.uniform(size=60) < 0.6, a, b)
    T = np.zeros((3, 4))
    np.add.at(T, (a, b), 1)
    assert np.isclose(X.agreement(T)["ari"], _ari(list(a), list(b))), "ARI of a table of counts is the usual one"
    padded = np.zeros((5, 6))
    padded[:3, :4] = T
    assert np.isclose(X.agreement(padded)["nmi"], X.agreement(T)["nmi"]), "empty rows and columns do not count"
    for t in (np.zeros((2, 2)), np.array([[4.0, 2.0]]), np.zeros((0, 0))):
        g = X.agreement(t)
        assert np.isnan(g["nmi"]) and np.isnan(g["ari"])


def check_cells():
    t = table().drop(columns=["c_K1", "c_P1"])
    lab = pd.DataFrame({"cell_id": ["c1", "c2", "c2", "c9", "c7"], "K": [0.0, 1.0, 0.0, np.nan, 1.0]})
    st = C.attach_cells(t, "c", lab)
    assert list(t["c_K1"]) == [0, 0, 1, -1, -1, 1] and list(t["c_P1"]) == [1, 1, 1, 0, 0, 1]
    assert st == {"n_molecules": 6, "in_cell": 5, "labeled": 4, "unresolved_cells": 1}, st
    assert list(C.in_cell(t)) == [True, True, True, False, True, True]
    assert not C.in_cell(t.drop(columns="cell_id")).any()
    assert C.region_box([("a", {"geometry": {"type": "Polygon", "coordinates": [[[0, 1], [4, 1], [4, 6], [0, 1]]]}})],
                        60) == (-60.0, -59.0, 64.0, 66.0)
    # composition takes the cell layer like any other: its coverage is the share of molecules with a cluster
    comp = C.composition(t, [LC])
    assert list(comp["mass"]) == [3.0, 4.0] and np.allclose(comp["coverage"], 7 / 9)


def check_outside():
    ct, summ = X.with_outside(table(), LC, LM, ("a",))
    block = ct[ct.K_a >= 0]
    assert np.isclose(block["joint"].sum(), 4.0) and len(block) == 4
    no = ct[ct.K_a == X.NO_CELL_K].set_index("K_b")
    assert list(no.index) == [1] and no.loc[1, "name_a"] == "no cell" and np.isclose(no.loc[1, "joint"], 1.0)
    # m1 holds 0.5 + 0.6 + 1.0 in the whole region: 1.0 of it lies in no cell
    assert np.isclose(no.loc[1, "frac_of_b"], 1.0 / 2.1) and np.isclose(no.loc[1, "frac_of_a"], 1.0)
    assert np.isnan(no.loc[1, "expected"]) and np.isnan(no.loc[1, "log2oe"])
    nc = ct[ct.K_a == X.NO_CLUSTER_K].set_index("K_b")
    assert list(nc.index) == [2] and nc.loc[2, "name_a"] == "cell without a cluster"
    assert np.isclose(nc.loc[2, "frac_of_b"], 1.0), "all of m2 lies in a cell that has no cluster"
    s = summ.iloc[0]
    assert list(summ.columns) == X.SUMMARY_COLS and s.molecules == 9.0 and np.isclose(s.labelled_in_both, 4 / 9)
    assert np.isclose(s.no_cell, 1 / 9) and np.isclose(s.cell_without_cluster, 1 / 9)
    agree = X.agreement([[2.5, 0.5], [0.4, 0.6]])
    assert np.isclose(s.nmi, agree["nmi"]) and np.isclose(s.ari, agree["ari"]), "the extra rows are not in it"
    # the cell layer as columns; hard counts; and two pixel layers have no extra rows
    cb, sb = X.with_outside(table(), LM, LC, ("b",), hard=True)
    assert set(cb.loc[cb.K_b < 0, "K_b"]) == {-1, -2} and np.isclose(sb.iloc[0].no_cell, 1 / 9)
    assert np.isclose(cb[(cb.K_b == -1) & (cb.K_a == 1)].iloc[0].frac_of_a, 0.5), "hard: 1 of the 2 molecules of m1"
    plain, sp = X.with_outside(table(), LM, LC)
    assert (plain.K_b >= 0).all() and np.isnan(sp.iloc[0].no_cell)
    col = X.add_colors(ct, LC.colors, LM.colors)
    assert col.loc[col.K_a == -1, "color_a"].iloc[0] == X.OUTSIDE[-1][1]


def big():
    """A crosstab of 3 x 4 labels with one light row and one light column."""
    J = np.array([[50.0, 5, 0, 0.2], [4, 80, 6, 0.1], [0.2, 0.1, 0.3, 0.0]])
    rows = []
    rs, cs, tot = J.sum(1), J.sum(0), J.sum()
    for i in range(3):
        for j in range(4):
            e = rs[i] * cs[j] / tot
            rows.append({"roi": "r", "layer_a": "A", "K_a": i, "name_a": f"a{i}", "layer_b": "B", "K_b": j,
                         "name_b": f"b{j}", "joint": J[i, j], "expected": e,
                         "log2oe": np.log2((J[i, j] + 0.5) / (e + 0.5)), "frac_of_a": J[i, j] / rs[i],
                         "frac_of_b": J[i, j] / cs[j], "log10p": np.nan, "total": tot, "both_coverage": 0.9})
    return pd.DataFrame(rows)


def check_select():
    d = big()
    joint, rows, cols, dropped = X.select(d)
    assert list(rows.index) == [1, 0] and list(cols.index) == [1, 0, 2], "heaviest first, light labels left out"
    assert dropped["rows"] == [2] and dropped["cols"] == [3] and 0 < dropped["row_mass_share"] < 0.01
    _, r2, c2, _ = X.select(d, top_rows=1, cols_k=[3, 0, 9])
    assert list(r2.index) == [1] and list(c2.index) == [3, 0], "a given list replaces the rule, in its order"
    val, j, _ = X.matrix(d, "frac_of_a")
    assert val.shape == (2, 3) and np.isclose(val.loc[1, 1], 80 / 90.1)
    l2, _, _ = X.matrix(d, "log2oe", min_share=0.0, min_cell=5.0)
    assert np.isnan(l2.loc[2, 3]) and np.isfinite(l2.loc[0, 0]), "log2oe is drawn only where there is mass"
    ro, co = X.diagonal_order(j.to_numpy())
    assert ro == [0, 1] and [int(j.columns[c]) for c in co] == [1, 2, 0], "each column under its heaviest row"


def check_figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ct, summ = X.with_outside(table(), LC, LM, ("a",))
    ct = X.add_colors(ct, LC.colors, LM.colors)
    seen = {}
    real = plt.close
    for value in X.VALUES:
        plt.close = lambda fig, v=value: seen.setdefault(v, [t.get_text() for ax in fig.axes for t in ax.texts]
                                                         + [ax.get_title() for ax in fig.axes]
                                                         + [t.get_text() for t in fig.texts])
        try:
            paths, info = X.draw_heatmap(ct, os.path.join(TMP, f"fig-{value}"), value=value, min_share=0.0)
        finally:
            plt.close = real
        assert [os.path.basename(p) for p in paths] == [f"fig-{value}.png", f"fig-{value}.pdf"]
        assert all(os.path.getsize(p) > 1000 for p in paths)
        assert info["rows"] == [0, 1] and info["outside_rows"] == [-1, -2] and info["outside_cols"] == []
        texts = [t for t in seen[value] if t]
        assert all(len(t) < 25 for t in texts), f"no caption text in the figure: {texts}"
    assert "83" in seen["frac_of_a"], "a share is printed x 100"
    cap = X.caption(ct, summ, info, False, 0.0, "DATASET")
    for words in ("c (rows) against m (columns)", "of DATASET", "in no cell (11.1 %", "cell that has no cluster",
                  "NMI", "none is a test", "44.4 % of its 9 molecules"):
        assert words in cap, (words, cap)
    try:
        X.draw_heatmap(ct, os.path.join(TMP, "x"), value="joint")
    except X.CrosstabError as e:
        assert "not joint" in str(e)
    else:
        raise AssertionError("an unknown value must stop")
    try:
        X.draw_heatmap(ct[ct.K_a < 0], os.path.join(TMP, "x"))
    except X.CrosstabError as e:
        assert "nothing to draw" in str(e)
    else:
        raise AssertionError("no molecule labelled in both must stop")


# ---------------------------------------------------------------- a toy Dataset with two pixel models and cells

def toy_dataset():
    """(catalog folder, molecule table, cells table): the toy Catalog of the region tests with a second pixel model
    toyB (one label per molecule) and a cell model toyC. Cells are 50 µm squares; a fifth of the molecules lie in
    no cell; the cells of the first column (x < 50) have no cluster."""
    folder = os.path.join(TMP, "toy-layers")
    shutil.copytree(toy.TOY, folder)
    cat = open(os.path.join(folder, "catalog.yaml")).read().replace("id: toy-regions", "id: toy-layers", 1)
    # gene tables of 12 genes (the comparison of two models wants at least 10): toyB's two factors are toyR's
    # factors 0 + 1 and 2 + 3
    rows = [ln.split("\t") for ln in open(os.path.join(folder, "toyR-model.tsv")).read().splitlines()[1:]]
    rows += [[f"{r[0]}x"] + [f"{float(v) / 2:.1f}" for v in r[1:]] for r in rows]
    with open(os.path.join(folder, "toyR-model.tsv"), "w") as fh:
        fh.write("Feature\t0\t1\t2\t3\n" + "".join("\t".join(r) + "\n" for r in rows))
    with open(os.path.join(folder, "toyB-model.tsv"), "w") as fh:
        fh.write("Feature\t0\t1\n" + "".join(f"{r[0]}\t{float(r[1]) + float(r[2])}\t{float(r[3]) + float(r[4])}\n"
                                              for r in rows))
    extra = ("  - id: toyB\n    name: toyB\n    model_id: toyB\n    decode_id: toyB-pixel\n    model: toyB-model.tsv\n"
             "    rgb: toyR-rgb.tsv\n"
             "  - id: toyC\n    name: toyC\n    model_id: toyC\n    cells_id: toyC\n    rgb: toyR-rgb.tsv\n"
             "    alias_ai: toyR-alias-ai.tsv\n    pmtiles:\n      cells: toyC-cells.pmtiles\n"
             "  - id: toyD\n    name: toyD\n    model_id: toyD\n    cells_id: toyD\n    rgb: toyR-rgb.tsv\n")
    assert "  basemap:" in cat
    with open(os.path.join(folder, "catalog.yaml"), "w") as fh:
        fh.write(cat.replace("  basemap:", extra + "  basemap:", 1))
    mol = os.path.join(TMP, "molecules2.tsv")
    cells = {}
    with open(mol, "w") as fh:
        fh.write("\t".join(toy.HEADER + ["toyB-pixel_K1", "toyB-pixel_P1"]) + "\n")
        for n, r in enumerate(toy.molecules()):
            x, y = float(r[0]), float(r[1])
            i, j = int(x // 50), int(y // 50)
            if n % 5:
                r[4] = f"c{i}_{j}"
                cells[r[4]] = (i, j)
            kb = "" if r[5] == "" else str(int(r[5]) // 2)
            fh.write("\t".join(r + [kb, "1.0000" if kb else ""]) + "\n")
    ctab = os.path.join(TMP, "cells.tsv")
    with open(ctab, "w") as fh:
        fh.write("#x\ty\tcell_id\ttopK\n")
        for cid, (i, j) in sorted(cells.items()):
            fh.write(f"{50 * i + 25:.2f}\t{50 * j + 25:.2f}\t{cid}\t{'' if i == 0 else (i + j) % 3}\n")
    return folder, mol, ctab


def run(main, argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main(argv)
    return code, out.getvalue(), err.getvalue()


def check_script():
    folder, mol, ctab = toy_dataset()
    punkst = toy.stand_in(TMP)
    os.environ["FAKE_PUNKST_SOURCE"], os.environ["FAKE_PUNKST_CELLS"] = mol, ctab
    roi = R.write_roi(os.path.join(TMP, "patch.geojson"),
                      [np.array([[10, 60], [160, 60], [160, 160], [10, 160], [10, 60]], float)], "patch",
                      catalog_id="toy-layers")
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    common = ["--dataset", ADDR, "--catalog-dir", folder, "--rois", str(roi), "--box", "control=200,20,300,120",
              "--out-dir", out_dir, "--work", work, "--punkst", punkst]
    code, out, err = run(X.main, ["--a", "toyC-cell", "--b", "toyR"] + common)
    assert code == 0, err
    names = sorted(os.listdir(out_dir))
    stem = "toyC-cell_x_toyR"
    assert names == sorted([f"{stem}.crosstab.tsv", f"{stem}.crosstab.summary.tsv", f"{stem}.crosstab.settings.txt"]
                           + [f"{stem}.{r}.crosstab.{e}" for r in ("patch", "control")
                              for e in ("png", "pdf", "caption.md")]), names
    assert "reading the cells of toyC around patch with punkst" in out and "came back from punkst without a cluster" \
        in err
    ct = pd.read_csv(os.path.join(out_dir, f"{stem}.crosstab.tsv"), sep="\t")
    assert list(ct.columns) == X.CROSSTAB_COLS + ["total", "both_coverage", "color_a", "color_b"]
    # the same numbers from the made-up tables themselves (hard counts are easy to count by hand: see below)
    df = pd.read_csv(os.path.join(work, "regions", "toy-layers", "patch.tsv"), sep="\t", keep_default_na=False,
                     dtype=str).rename(columns={"#x": "x"})          # the molecules the stand-in put in the region
    whole = pd.read_csv(mol, sep="\t")
    assert abs(len(df) - int(((whole["#x"] > 10) & (whole["#x"] < 160) & (whole.y > 60) & (whole.y < 160)).sum())) < 3
    cl = pd.read_csv(ctab, sep="\t", dtype=str, keep_default_na=False).set_index("cell_id")["topK"]
    kc = df["cell_id"].map(cl).fillna("")
    summ = pd.read_csv(os.path.join(out_dir, f"{stem}.crosstab.summary.tsv"), sep="\t").set_index("roi")
    p = summ.loc["patch"]
    assert p.molecules == len(df) and np.isclose(p.no_cell, (df["cell_id"] == "UNASSIGNED").mean())
    assert np.isclose(p.cell_without_cluster, ((df["cell_id"] != "UNASSIGNED") & (kc == "")).mean())
    lab = (kc != "") & (df["toyR-pixel_K1"] != "")
    assert np.isclose(p.labelled_in_both, lab.mean()) and 0 < p.nmi < 1
    blk = ct[(ct.roi == "patch") & (ct.K_a >= 0)]
    assert np.isclose(blk["total"].iloc[0], lab.sum(), rtol=1e-3), "weights of one molecule add up to about 1"
    assert set(ct.loc[ct.roi == "patch", "K_a"]) >= {-1, -2} and (ct.loc[ct.K_a == -1, "name_a"] == "no cell").all()
    assert -2 not in set(ct.loc[ct.roi == "control", "K_a"]), "the control box holds no cell without a cluster"
    settings = open(os.path.join(out_dir, f"{stem}.crosstab.settings.txt")).read()
    for words in ("weights: weighted", "column topK", "joined on cell_id", "in no cell", "NMI", "log10p: not computed",
                  "one kidney study", "--min-share"):
        assert words in settings, words
    cap = open(os.path.join(out_dir, f"{stem}.patch.crosstab.caption.md")).read()
    assert "draft names" in cap and "in no cell" in cap
    # hard counts, the cell layer as columns: the table is the count of molecules
    code, out, err = run(X.main, ["--a", "toyR", "--b", "toyC-cell", "--hard", "--name", "hard", "--no-plot"]
                         + common)
    assert code == 0 and "(read earlier)" in out, err
    assert "reading the cells" in out and err.count("without a cluster") == 1
    hard = pd.read_csv(os.path.join(out_dir, "hard.crosstab.tsv"), sep="\t")
    hp = hard[hard.roi == "patch"]
    for (ka, kb), n in df[lab].groupby([df["toyR-pixel_K1"][lab].astype(int), kc[lab].astype(int)]).size().items():
        assert hp[(hp.K_a == ka) & (hp.K_b == kb)]["joint"].iloc[0] == n
    out_mask = (df["cell_id"] == "UNASSIGNED") & (df["toyR-pixel_K1"] != "")
    assert hp[hp.K_b == -1]["joint"].sum() == out_mask.sum()
    assert not [n for n in os.listdir(out_dir) if n.startswith("hard.") and n.endswith(".png")]
    # --fill-cell-labels reads the missing clusters in Python (here: a stand-in for the reader)
    from cartoagent_lite import pmtiles_read as pt
    real = pt.molecule_table

    def fake(src, out_tsv, boxes=None, zoom=None):
        with open(out_tsv, "w") as fh:
            fh.write("x\ty\tcell_id\ttopK\n")
            for cid in cl.index:
                fh.write(f"0\t0\t{cid}\t2\n")
    pt.molecule_table = fake
    try:
        code, out, err = run(X.main, ["--a", "toyC-cell", "--b", "toyR", "--fill-cell-labels", "--name", "filled",
                                      "--no-plot"] + common)
    finally:
        pt.molecule_table = real
    assert code == 0 and "were read in Python" in err, err
    fs = pd.read_csv(os.path.join(out_dir, "filled.crosstab.summary.tsv"), sep="\t").set_index("roi")
    assert fs.loc["patch", "cell_without_cluster"] == 0 and fs.loc["patch", "labelled_in_both"] > p.labelled_in_both
    # two pixel models: no extra rows
    code, out, err = run(X.main, ["--a", "toyR", "--b", "toyB", "--name", "pix", "--value", "log2oe"] + common)
    assert code == 0, err
    pix = pd.read_csv(os.path.join(out_dir, "pix.crosstab.tsv"), sep="\t")
    assert (pix.K_a >= 0).all() and (pix.K_b >= 0).all() and set(pix.K_b) <= {0, 1}
    assert pd.read_csv(os.path.join(out_dir, "pix.crosstab.summary.tsv"), sep="\t")["no_cell"].isna().all()
    # composition takes the cell layer too
    code, out, err = run(C.main, ["--models", "toyR,toyC-cell", "--name", "comp"] + common)
    assert code == 0, err
    comp = pd.read_csv(os.path.join(out_dir, "comp.composition.tsv"), sep="\t")
    cc = comp[(comp.roi == "patch") & (comp.layer == "toyC-cell")]
    assert np.isclose(cc["coverage"].iloc[0], (kc != "").mean()) and np.isclose(cc["mass"].sum(), (kc != "").sum())
    assert "toyC-cell: cell clusters read with punkst" in open(os.path.join(out_dir,
                                                                             "comp.composition.settings.txt")).read()
    # stops are one sentence
    for argv, words in ((["--a", "toyR", "--b", "toyR"] + common, "two different layers"),
                        (["--a", "toyD-cell", "--b", "toyR"] + common, "names no file of cells for model toyD"),
                        (["--a", "toyC", "--b", "toyR"] + common, "no per-pixel labels"),
                        (["--a", "nope-cell", "--b", "toyR"] + common, "no factor layer 'nope'"),
                        (["--a", "toyC-cell", "--b", "toyR", "--min-share", "2"] + common, "--min-share must be")):
        code, out, err = run(X.main, argv)
        assert code == 2 and err.startswith("error: ") and words in err and err.count("\n") == 1, err
    assert not os.path.exists(os.path.join(REPO_ROOT, "work")), "nothing is written into the package folder"
    return folder, common


class Side:
    def __init__(self, label, ks, names=None):
        self.label, self.ks, self.names, self.sample, self.dataset = label, ks, names or {}, "s", "d"


def check_spatial():
    t = table().rename(columns={c: c.replace("m_", "a_").replace("c_", "b_") for c in table().columns})
    a, b = Side("D:m", [0, 1, 2], {0: "zero"}), Side("D:c", [0, 1])
    ct = M.spatial_crosstab(a, b, t, coverage=1.0)
    assert list(ct.columns) == X.CROSSTAB_COLS + ["total", "both_coverage", "sample", "dataset"]
    assert set(ct["layer_a"]) == {"D:m"} and set(ct["sample"]) == {"s|s"} and set(ct["both_coverage"]) == {1.0}
    assert np.isclose(ct[(ct.K_a == 0) & (ct.K_b == 0)]["joint"].iloc[0], 2.5) and ct["name_a"].iloc[0] == "zero"
    tested = M.spatial_crosstab(a, b, t, pvalue=lambda g, ca, cb: pd.DataFrame({"K_a": [0], "K_b": [0],
                                                                                 "log10p": [7.0]}))
    assert tested["log10p"].iloc[0] == 7.0 and tested["log10p"].isna().sum() == len(tested) - 1
    pairs = pd.DataFrame({"K_a": [0, 0, 1, 1, 2, 2], "K_b": [0, 1] * 3, "similarity": [0.9, 0.1, 0.2, 0.8, 0.3, 0.2]})
    matched = pd.DataFrame({"status": ["matched", "matched", "unmatched_a"], "K_a": [0, 1, 2], "K_b": [0, 1, 0],
                            "similarity": [0.9, 0.8, 0.3]})
    p2, m2 = M.add_spatial(pairs, matched, ct)
    r = p2[(p2.K_a == 0) & (p2.K_b == 0)].iloc[0]
    assert np.isclose(r.spatial_joint, 2.5) and np.isclose(r.spatial_frac_of_a, 2.5 / 2.9)
    assert np.isclose(r.spatial_mass_a, 2.9) and np.isclose(r.spatial_mass_b, 3.0)
    assert p2[p2.K_a == 2]["spatial_joint"].eq(0).all(), "a factor with no mass here shares 0, not an empty cell"
    assert list(m2["spatial_best_b"].iloc[:2]) == [0, 1] and list(m2["spatial_agrees"]) == [True, True, False]
    assert list(m2["empty_factor"]) == [False, False, True]
    agr = M.spatial_agreement(m2)
    assert agr == {"n_matched": 2, "n_agree": 2, "mass_share_agree": 1.0}, agr


def check_spatial_script(folder, common):
    out_dir = common[common.index("--out-dir") + 1]
    argv = ["--a", f"{ADDR}:toyR", "--b", f"{ADDR}:toyB", "--catalog-dir-a", folder, "--catalog-dir-b", folder,
            "--spatial"] + [x for i, x in enumerate(common) if common[i - 1] not in ("--dataset", "--catalog-dir")
                            and x not in ("--dataset", "--catalog-dir")]
    code, out, err = run(M.main, argv)
    assert code == 0, err
    stem = "toyR_vs_toyB"
    for n in (f"{stem}.spatial.crosstab.tsv", f"{stem}.spatial.png", f"{stem}.spatial.pdf",
              f"{stem}.spatial.caption.md", f"{stem}.compare-models.tsv", f"{stem}.settings.txt"):
        assert os.path.getsize(os.path.join(out_dir, n)) > 0, n
    pairs = pd.read_csv(os.path.join(out_dir, f"{stem}.compare-models.tsv"), sep="\t")
    assert {"spatial_joint", "spatial_frac_of_a", "spatial_frac_of_b", "spatial_log2oe"} <= set(pairs.columns)
    # toyB's label is toyR's most probable label halved: factor 1 of toyR lies on factor 0 of toyB
    r = pairs[(pairs.K_a == 1) & (pairs.K_b == 0)].iloc[0]
    assert r.spatial_frac_of_a > 0.8, r.spatial_frac_of_a
    xt = pd.read_csv(os.path.join(out_dir, f"{stem}.spatial.crosstab.tsv"), sep="\t")
    assert list(dict.fromkeys(xt["roi"])) == ["patch", "control"] and np.isclose(
        pairs["spatial_joint"].sum(), xt["joint"].sum() / (len(pairs) / len(pairs.drop_duplicates(["K_a", "K_b"]))))
    settings = open(os.path.join(out_dir, f"{stem}.settings.txt")).read()
    assert "agreement in space: regions patch, control" in settings and "read with punkst" in settings
    assert "agreement in space:" in out and "lie on the same molecules" in open(
        os.path.join(out_dir, f"{stem}.spatial.caption.md")).read()
    for bad, words in ((argv[:8] + ["--out-dir", out_dir, "--rois", "x.geojson"], "are for --spatial"),
                       (argv[:9] + ["--out-dir", out_dir], "Give at least one region"),
                       (["--a", f"{ADDR}:toyR", "--b", f"{ADDR}:toyR", "--catalog-dir-a", folder, "--catalog-dir-b",
                         folder, "--spatial", "--box", "1,2,3,4"], "two different models")):
        code, out, err = run(M.main, bad)
        assert code == 2 and err.startswith("error: ") and words in err and err.count("\n") == 1, err


CHECKS = [check_joint, check_table, check_agreement, check_cells, check_outside, check_select, check_figure,
          check_spatial]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
        folder, common = check_script()
        print("  ok: script")
        check_spatial_script(folder, common)
        print("  ok: spatial_script")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_crosstab.py ({len(CHECKS) + 2} checks)")


if __name__ == "__main__":
    main()
