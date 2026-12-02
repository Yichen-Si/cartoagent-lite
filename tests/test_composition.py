#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (composition of regions). Transform: author. Offline: made-up
#   molecule tables and a stand-in for punkst (tests/regions_toy.py).
"""cartoagent_lite.composition: the weights of a molecule (weighted over its three factors, or hard), the
composition table with the counts each share rests on, its summary, the bar segments, the several-model molecule
table read from a punkst table, the boxes, the figure with no caption text in it, and the script from the regions
to the result files.

Run: python3 tests/test_composition.py   (needs numpy, pandas and matplotlib)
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
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import composition as C  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = tempfile.mkdtemp(prefix="composition-test-")


def table():
    """Six molecules in two regions, two models: m (three slots) and h (one slot)."""
    return pd.DataFrame({
        "gene": ["A", "A", "B", "B", "C", "A"], "count": [1, 2, 1, 1, 1, 3],
        "roi": ["r1", "r1", "r1", "r1", "r2", "r2"],
        "m_K1": [0, 0, 1, -1, 2, 2], "m_P1": [0.5, 1.0, 0.6, 0.0, 1.0, 0.5],
        "m_K2": [1, 1, 0, -1, 0, 0], "m_P2": [0.3, 0.0, 0.4, 0.0, 0.0, 0.5],
        "m_K3": [2, 2, 2, -1, 1, 1], "m_P3": [0.2, 0.0, 0.0, 0.0, 0.0, 0.0],
        "h_K1": [1, 1, 0, 0, -1, 1], "h_P1": [1.0, 1.0, 1.0, 1.0, 0.0, 1.0]})


LAYERS = [C.Layer("m", 3, {0: "zero", 1: "one"}, {0: "#ff0000", 2: "#0000ff"}), C.Layer("h", 2)]


def check_slots():
    t = table()
    soft = C.slots(t, "m")
    assert len(soft) == 3 and list(soft[0][1]) == [0.5, 2.0, 0.6, 0.0, 1.0, 1.5]
    assert list(soft[1][0]) == [1, -1, 0, -1, -1, 0], "a slot with probability 0 counts nowhere"
    hard = C.slots(t, "m", hard=True)
    assert len(hard) == 1 and list(hard[0][1]) == [1, 2, 1, 0, 1, 3] and list(hard[0][0]) == [0, 0, 1, -1, 2, 2]
    assert len(C.slots(t, "h")) == 1, "a model with one label per molecule has one slot"
    try:
        C.slots(t, "nope")
    except C.CompositionError as e:
        assert "no columns for layer 'nope'" in str(e)
    else:
        raise AssertionError("an unknown layer must stop")


def check_composition():
    comp = C.composition(table(), LAYERS)
    assert list(comp.columns) == C.COMPOSITION_COLS + ["total_count", "labeled_mass"]
    assert len(comp) == 2 * (3 + 2), "every factor is a row in every region, zero rows included"
    m1 = comp[(comp.roi == "r1") & (comp.layer == "m")].set_index("K")
    # r1, weighted: K0 = 0.5 + 2 + 0.4, K1 = 0.3 + 0.6, K2 = 0.2; 5 molecules, 4 labelled
    assert np.allclose(m1["mass"], [2.9, 0.9, 0.2]) and list(m1["n_molecules"]) == [2, 1, 0]
    assert np.allclose(m1["fraction"], np.array([2.9, 0.9, 0.2]) / 4.0) and np.isclose(m1["fraction"].sum(), 1)
    assert set(m1["total_count"]) == {5.0} and np.allclose(m1["labeled_mass"], 4.0)
    assert np.allclose(m1["coverage"], 0.8)
    assert list(m1["name"]) == ["zero", "one", "2"] and list(m1["color"]) == ["#ff0000", C.MISSING_HEX, "#0000ff"]
    hard = C.composition(table(), LAYERS, hard=True)
    h1 = hard[(hard.roi == "r1") & (hard.layer == "m")].set_index("K")
    assert list(h1["mass"]) == [3.0, 1.0, 0.0], "hard: each molecule once, for its most probable factor"
    h2 = comp[(comp.roi == "r2") & (comp.layer == "h")].set_index("K")
    assert list(h2["mass"]) == [0.0, 3.0] and np.allclose(h2["coverage"], 0.75)
    # identity columns, the widening note, and a table with no rows
    ident = C.composition(table(), LAYERS[:1], identity={"sample": "s", "dataset": "d"})
    assert list(ident.columns)[-2:] == ["sample", "dataset"] and set(ident["sample"]) == {"s"}
    notes = []
    wide = C.composition(table(), [C.Layer("m", 2)], note=lambda f, *a: notes.append(f % a))
    assert len(wide) == 6 and "widening" in notes[0]
    assert list(C.composition(table().iloc[:0], LAYERS).columns) == C.COMPOSITION_COLS


def check_summary():
    comp = C.composition(table(), LAYERS)
    s = C.summary(comp, table(), top=2)
    assert list(s.columns) == C.SUMMARY_COLS and len(s) == 4
    r = s[(s.roi == "r1") & (s.layer == "m")].iloc[0]
    assert r.top_factors == "0:zero=72.5% | 1:one=22.5%" and np.isclose(r.classified_pct, 80.0)
    assert np.isclose(r.unassigned_pct, 20.0) and r.total_count == 5.0 and r.n_genes == 2
    g = C.summary(comp, None, top=1, genes={"m": {0: ["G1", "G2", "G3"]}}, n_genes=2, roi_genes={"r1": 7})
    assert g.columns[-1] == "top_genes" and g.iloc[0].top_genes == "0: G1,G2" and g.iloc[0].n_genes == 7


def check_bars():
    comp = C.composition(table(), LAYERS)
    b, kept, lumped = C.bars(comp, ["m"], ["r1", "r2"], top=2, min_fraction=0.01)
    assert kept == {"m": [0, 2]} and list(lumped["m"]) == [1], (kept, lumped)
    roi, lay, cov, segs = b[0]
    assert (roi, lay) == ("r1", "m") and np.isclose(cov, 0.8)
    assert [k for k, _ in segs] == [0, 2, "other"] and np.isclose(sum(w for _, w in segs), 1.0)
    b2, kept2, _ = C.bars(comp, ["m"], ["r1"], top=0, min_fraction=0.0, missing=True)
    assert kept2 == {"m": [0, 2, 1]} and b2[0][3][-1][0] == "missing" and np.isclose(b2[0][3][-1][1], 0.2)
    assert np.isclose(sum(w for _, w in b2[0][3]), 1.0), "with missing the widths are shares of all molecules"
    notes = []
    _, kept3, _ = C.bars(comp, ["m"], ["r1"], top=1, min_fraction=0.0, keep={"m": [1, 9]}, order="given",
                         note=lambda f, *a: notes.append(f % a))
    assert kept3 == {"m": [0, 1]} and "[9] not in the table" in notes[0]


def check_read_layers():
    path = os.path.join(TMP, "two.tsv")
    with open(path, "w") as fh:
        fh.write("#x\ty\tgene\tcount\tcell_id\ta-pixel_K1\ta-pixel_P1\ta-pixel_K2\ta-pixel_P2\ta-pixel_K3\t"
                 "a-pixel_P3\tb_K1\tb_P1\n")
        fh.write("1.0\t2.0\tG1\t1\tc1\t3\t0.7\t1\t0.2\t0\t0.1\t5\t1.0\n")
        fh.write("2.0\t3.0\tG2\t2\tc1\t\t\t\t\t\t\t4\t1.0\n")
    df = C.read_layers(path, {"A": "a-pixel", "B": "b"})
    assert list(df.columns) == C.BASE_COLS + [f"{m}_{s}" for m in "AB" for s in C.SLOTS]
    assert list(df["A_K1"]) == [3, -1] and list(df["B_K1"]) == [5, 4]
    assert list(df["B_K2"]) == [-1, -1] and list(df["B_P3"]) == [0.0, 0.0], "one stored label: the other slots empty"
    assert np.isclose(df["A_P2"].iloc[0], 0.2) and list(df["count"]) == [1, 2]
    try:
        C.read_layers(path, {"A": "a-pixel", "Z": "z-pixel"})
    except C.CompositionError as e:
        assert str(e) == "The molecule file has no labels of Z; it has a-pixel, b."
    else:
        raise AssertionError("a model with no columns must stop")


def check_boxes_and_plan():
    assert C.parse_box("control=10,20,30,40.5") == ("control", (10.0, 20.0, 30.0, 40.5))
    assert C.parse_box("1,2,3,4") == ("box", (1.0, 2.0, 3.0, 4.0))
    for bad in ("1,2,3", "a=4,2,3,9", "x=1,2,z,4"):
        try:
            C.parse_box(bad)
        except C.CompositionError as e:
            assert "--box must be NAME=xmin,ymin,xmax,ymax" in str(e)
        else:
            raise AssertionError(bad)
    roi = R.write_roi(os.path.join(TMP, "a.geojson"), [np.array([[0, 0], [5, 0], [5, 5], [0, 5], [0, 0]], float)],
                      "A", catalog_id="toy-regions")
    p = C.plan([roi], [("ctrl", (10, 10, 20, 20))])
    assert [n for n, _ in p] == ["A", "ctrl"] and p[1][1][0][1]["geometry"]["type"] == "MultiPolygon"
    for files, boxes, words in (([roi], [("A", (1, 1, 2, 2))], "Two regions are named A"),
                                ([], [], "Give at least one region")):
        try:
            C.plan(files, boxes)
        except C.CompositionError as e:
            assert words in str(e)
        else:
            raise AssertionError(words)


def check_figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    comp = C.composition(table(), LAYERS)
    seen = {}
    real = plt.close
    for kind in C.BAR_KINDS:
        plt.close = lambda fig, k=kind: seen.setdefault(k, [t.get_text() for ax in fig.axes for t in ax.texts]
                                                        + [ax.get_title() for ax in fig.axes]
                                                        + [t.get_text() for t in fig.texts])
        try:
            paths, info = C.draw_bars(comp, os.path.join(TMP, f"fig-{kind}"), kind=kind, top=2)
        finally:
            plt.close = real
        assert [os.path.basename(p) for p in paths] == [f"fig-{kind}.png", f"fig-{kind}.pdf"]
        assert all(os.path.getsize(p) > 1000 for p in paths)
        assert info["rois"] == ["r1", "r2"] and info["layers"] == ["m", "h"] and info["kept"]["m"] == [0, 2]
        texts = [t for t in seen[kind] if t]
        assert all(len(t) < 20 for t in texts), f"no caption text in the figure: {texts}"
    assert "n = 5" in seen["stacked"], "a stacked bar carries its molecule count"
    cap = C.caption(comp, info, "stacked", False, 2, 0.01, "DATASET")
    assert "r1: 5 molecules; r2: 4 molecules" in cap and "they are not tests" in cap and "of DATASET" in cap
    assert "three most probable factors" in cap and "most probable factor" in C.caption(comp, info, "grouped", True,
                                                                                       0, 0.0)
    try:
        C.draw_bars(comp, os.path.join(TMP, "x"), kind="pie")
    except C.CompositionError as e:
        assert "stacked or grouped" in str(e)
    else:
        raise AssertionError("an unknown kind of bars must stop")


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = C.main(argv)
    return code, out.getvalue(), err.getvalue()


def check_script():
    mol = toy.write_molecules(os.path.join(TMP, "molecules.tsv"))
    punkst = toy.stand_in(TMP)
    os.environ["FAKE_PUNKST_SOURCE"] = mol
    a = R.write_roi(os.path.join(TMP, "patch.geojson"),
                    [np.array([[60, 60], [160, 60], [160, 160], [60, 160], [60, 60]], float)], "patch",
                    catalog_id="toy-regions")
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    base = ["--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--models", "toyR", "--rois", str(a),
            "--box", "control=200,20,300,120", "--out-dir", out_dir, "--work", work, "--punkst", punkst]
    code, out, err = run(base)
    assert code == 0, err
    names = sorted(os.listdir(out_dir))
    assert names == ["toyR.composition.caption.md", "toyR.composition.pdf", "toyR.composition.png",
                     "toyR.composition.settings.txt", "toyR.composition.summary.tsv", "toyR.composition.tsv"], names
    comp = pd.read_csv(os.path.join(out_dir, "toyR.composition.tsv"), sep="\t")
    assert list(comp.columns) == C.COMPOSITION_COLS + ["total_count", "labeled_mass"]
    assert list(dict.fromkeys(comp["roi"])) == ["patch", "control"] and len(comp) == 2 * 4
    p = comp[comp.roi == "patch"].set_index("K")
    c = comp[comp.roi == "control"].set_index("K")
    assert p["fraction"].idxmax() == 1 and p.loc[1, "fraction"] > 0.5, "the patch of label 1 is inside the ROI"
    assert c["fraction"].idxmax() == 0 and c.loc[1, "fraction"] < 0.2
    assert np.isclose(p["fraction"].sum(), 1.0) and (c["total_count"] > c["labeled_mass"]).all()
    # the same numbers from the molecules themselves
    df = pd.read_csv(mol, sep="\t").rename(columns={"#x": "x"})
    inside = df[(df.x > 60) & (df.x < 160) & (df.y > 60) & (df.y < 160)]
    assert p["total_count"].iloc[0] == len(inside)
    assert list(p["n_molecules"]) == [int((inside["toyR-pixel_K1"] == k).sum()) for k in range(4)]
    settings = open(os.path.join(out_dir, "toyR.composition.settings.txt")).read()
    assert "weights: weighted (count x P" in settings and "region control: 1 outline(s)" in settings
    assert "at most 10" in settings and "0.01" in settings, "the values used are stated"
    assert "draft names" in open(os.path.join(out_dir, "toyR.composition.caption.md")).read()
    assert "reading the molecules of patch with punkst" in out
    # a second run reads no molecules again; --hard and grouped bars under another name
    code, out, err = run(base + ["--hard", "--bars", "grouped", "--name", "hard"])
    assert code == 0 and "molecules of patch:" in out and "(read earlier)" in out, err
    hard = pd.read_csv(os.path.join(out_dir, "hard.composition.tsv"), sep="\t")
    hp = hard[hard.roi == "patch"].set_index("K")
    assert list(hp["mass"]) == list(hp["n_molecules"]), "hard: the mass of a factor is its molecule count"
    assert "weights: hard" in open(os.path.join(out_dir, "hard.composition.settings.txt")).read()
    # stops are one sentence
    for argv, words in ((base[:6] + ["--out-dir", out_dir, "--work", work, "--punkst", punkst],
                         "Give at least one region"),
                        (base + ["--top", "-1"], "--top must be 0 or more"),
                        (base + ["--box", "far=5000,5000,5100,5100", "--name", "far"], None)):
        code, out, err = run(argv)
        if words is None:
            assert code == 0 and "region far holds no molecule" in err, err
        else:
            assert code == 2 and err.startswith("error: ") and words in err and err.count("\n") == 1, err
    assert not os.path.exists(os.path.join(REPO_ROOT, "work")), "nothing is written into the package folder"


CHECKS = [check_slots, check_composition, check_summary, check_bars, check_read_layers, check_boxes_and_plan,
          check_figure, check_script]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_composition.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
