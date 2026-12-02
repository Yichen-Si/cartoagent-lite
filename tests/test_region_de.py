#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (genes that differ between two regions). Transform: author.
#   Offline: made-up punkst tables and a stand-in for punkst (tests/regions_toy.py).
"""cartoagent_lite.region_de: punkst's argument lists for the test of two regions within each factor and for the
quick screen, the tidy tables from made-up punkst tables (direction, counts, absent genes, low_n, the false
discovery rate), what the volcano figure shows (significant rows, genes named, factors chosen, the top of the axis,
where the names go), the figure with no caption text in it, the two sides of a comparison (ROIs, titles, boxes),
and the script from the regions to the result files, for the test and for the screen.

Run: python3 tests/test_region_de.py   (needs numpy, pandas and matplotlib)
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
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import punkst_run as pr  # noqa: E402
from cartoagent_lite import region_de as D  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = tempfile.mkdtemp(prefix="region-de-test-")
ADDR = "s3://example-bucket/toy-de/catalog.yaml"
NAMES = {0: "zero", 1: "one"}


def check_args():
    src = pr.pixel_source_args("https://x/genes_all.pmtiles", "m-pixel", 12, "f.txt")
    assert src == ["--pmtiles", "https://x/genes_all.pmtiles", "--pmtiles-factor-prefix", "m-pixel",
                   "--K", 12, "--features", "f.txt"]
    explicit = pr.pixel_source_args("https://x/genes_all.pmtiles", "m-pixel", 12, "f.txt",
                                    fields={"feature_field": "symbol", "count_field": "ct"})
    assert explicit[2:6] == ["--pmtiles-feature-field", "symbol", "--pmtiles-count-field", "ct"]
    a = pr.conditional_de_region_args(src, "a.geojson", "b.geojson", "A", "B", "out/p", threads=3)
    assert a[0] == "conditional-de-region-pixel" and a[1:1 + len(src)] == src
    assert a[1 + len(src):] == ["--region-neg", "a.geojson", "--region-pos", "b.geojson", "--region-label-neg", "A",
                      "--region-label-pos", "B", "--grid-size", 20, "--min-count", 10, "--min-count-per-feature", 30,
                      "--threads", 3, "--out", "out/p"]
    assert "--max-pval" not in a, "punkst must not drop rows before the false discovery rate"
    b = pr.conditional_de_region_args(src, "a", "b", "A", "B", "p", min_prob=0.05, perm=20, seed=3)
    assert b[-8:] == ["--min-prob", 0.05, "--perm", 20, "--seed", 3, "--out", "p"]
    assert pr.CDE_REGION == dict(grid_size=20, min_count=10, min_gene_total=30)
    c = pr.de_chisq_pair_args("a.tsv", "b.tsv", "o.tsv", min_gene_total=20)
    assert c == ["de-chisq", "--input", "a.tsv", "b.tsv", "--out", "o.tsv", "--min-fc", 1.5, "--max-pval", 1e-3,
                 "--min-count", 10, "--min-count-per-feature", 20]
    assert "--neighbor-k" in pr.de_chisq_args("a.tsv", "o.tsv") and "--neighbor-k" not in c


def raw_tables(prefix, deconv=False):
    """Made-up tables of conditional-de-region-pixel for the contrast A_vs_B."""
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    rows = [(0, "G1", 1.5, 12.0), (0, "G2", -0.8, 3.0), (0, "G3", 0.0, 0.1), (1, "G1", -2.0, 30.0),
            (1, "G4", 0.4, float("inf"))]
    with open(f"{prefix}.A_vs_B.tsv", "w") as fh:
        fh.write("Slice\tFeature\tBeta\tlog10p\tPi0\tPi1\tTotalCount" +
                 ("\tBeta_deconv\tFC_deconv\tlog10p_deconv" if deconv else "") + "\n")
        for k, g, b, lp in rows:
            fh.write(f"{k}\t{g}\t{b}\t{lp}\t0.1\t0.2\t50" + ("\t0.5\t1.6\t-1.0" if deconv else "") + "\n")
    with open(f"{prefix}.A_vs_B.da.tsv", "w") as fh:
        fh.write("Slice\tCount0\tCount1\tFC\tChi2\tlog10p\n0\t100\t300\t2.5\t9\t4\n1\t80\t20\t0.4\t7\t3\n")
    with open(f"{prefix}.nobs.tsv", "w") as fh:
        fh.write("Slice\tData\tnUnits\tTotalCount\n0\tA\t30\t100\n0\tB\t40\t300\n1\tA\t20\t80\n1\tB\t4\t20\n")
    with open(f"{prefix}.sums.tsv", "w") as fh:
        fh.write("Slice\tData\tFeature\tTotalCount\n0\tA\tG1\t0.4\n0\tB\tG1\t25\n0\tA\tG2\t20\n0\tB\tG2\t9\n"
                 "1\tA\tG1\t40\n1\tB\tG1\t0\n1\tA\tG4\t5\n1\tB\tG4\t6\n")
    return prefix


def check_tidy():
    pre = raw_tables(os.path.join(TMP, "raw", "t"), deconv=True)
    t = D.tidy_pixel(pre, "A", "B", NAMES, min_units=10)
    assert list(t.columns)[:11] == D.TIDY_COLS
    assert list(zip(t.K, t.gene)) == [(0, "G1"), (0, "G2"), (0, "G3"), (1, "G4"), (1, "G1")], "by K, then p"
    r = t.set_index(["K", "gene"])
    assert r.loc[(0, "G1"), "direction"] == "B" and r.loc[(0, "G2"), "direction"] == "A"
    assert r.loc[(0, "G3"), "direction"] == "none"
    assert r.loc[(0, "G1"), "count_a"] == 0.4 and r.loc[(0, "G1"), "count_b"] == 25
    assert r.loc[(0, "G1"), "absent_in"] == "A" and r.loc[(1, "G1"), "absent_in"] == "B"
    assert r.loc[(0, "G3"), "count_a"] == 0 and r.loc[(0, "G2"), "absent_in"] == ""
    assert r.loc[(0, "G1"), "n_units_a"] == 30 and r.loc[(0, "G1"), "factor_count_b"] == 300
    assert not r.loc[(0, "G1"), "low_n"] and r.loc[(1, "G1"), "low_n"], "factor 1 has 4 units in B"
    assert r.loc[(0, "G1"), "name"] == "zero" and t["se"].isna().all()
    assert t["beta_deconv"].isna().all(), "log10p_deconv < 0 means punkst did not run it"
    # the false discovery rate: Benjamini-Hochberg over all five rows; an infinite log10p is the smallest p
    p = np.array([1e-12, 1e-3, 10 ** -0.1, 0.0, 1e-30])
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * 5 / np.arange(1, 6))[::-1])[::-1]
    want = dict(zip(np.array(["0G1", "0G2", "0G3", "1G4", "1G1"])[order], q))
    for (k, g), row in r.iterrows():
        assert np.isclose(row.fdr, want[f"{k}{g}"]), (k, g, row.fdr)
    assert np.isnan(D.fdr_from_log10p([np.nan, 2.0]))[0] and D.fdr_from_log10p([]).shape == (0,)
    # the caller's own function is used when given
    t2 = D.tidy_pixel(pre, "A", "B", NAMES, fdr=lambda lp: np.full(len(lp), 0.5))
    assert set(t2["fdr"]) == {0.5}
    # rows above a p value are dropped after the false discovery rate
    kept, dropped = D.filter_max_pval(t, 0.01)
    assert dropped == 1 and "G3" not in set(kept.gene) and np.isclose(
        kept.set_index(["K", "gene"]).loc[(0, "G2"), "fdr"], r.loc[(0, "G2"), "fdr"])
    assert D.filter_max_pval(t, None)[1] == 0
    da = D.tidy_da(pre, "A", "B", NAMES, min_units=10)
    assert list(da.columns) == ["contrast", "K", "name", "count_a", "count_b", "fc", "log10p", "n_units_a",
                                "n_units_b", "low_n", "direction"]
    assert da.direction.tolist() == ["B", "A"] and da.low_n.tolist() == [False, True]
    s = D.summarize(t, da, "A", "B", len(t), 0)
    assert s["rows"] == 5 and s["rows_low_n"] == 2 and s["rows_fdr05_not_low_n"] == 2
    assert s["rows_fdr05_not_low_n_absent_in_one"] == 1 and s["top"][0]["gene"] == "G1"
    assert s["factors_not_low_n"] == [0] and s["abundance"][0]["K"] == 0
    json.dumps(s)
    try:
        D.tidy_pixel(os.path.join(TMP, "raw", "none"), "A", "B", NAMES)
    except D.RegionDeError as e:
        assert "punkst wrote no none.A_vs_B.tsv" in str(e)
    else:
        raise AssertionError("a missing punkst table must stop")
    return t


def check_volcano_choice(t):
    sig = D.de_significant(t, 0.05)
    assert sig.tolist() == [True, True, False, False, False], "low_n rows are never significant"
    assert D.de_significant(t, 0.05, keep_low_n=True).sum() == 4
    assert D.de_sides(t) == ("A", "B")
    assert D.de_top_genes(t, sig, 1) == {0: ["G1", "G2"], 1: []}
    assert D.de_top_genes(t, sig, 1, force=["G4", "G9"])[1] == ["G4"]
    assert D.factor_order(t, sig, 5) == ([0], []) and D.factor_order(t, sig & False, 5) == ([], [])
    assert D.factors_by_molecules(t, 4) == [0], "factor 1 is low_n"
    assert D.factors_by_molecules(t, 4, keep_low_n=True) == [0, 1], "most molecules first"
    sel = t["K"].isin([0, 1])
    assert D.volcano_ymax(t, sel, sig, 7.0) == 7.0
    p99 = float(np.percentile([12.0, 3.0], 99)) * 1.1
    assert np.isclose(D.volcano_ymax(t, sel, sig), p99), "one far point (30) does not set the axis"
    near = t.assign(log10p=[12.0, 3.0, 0.1, 14.0, 2.0])
    assert D.volcano_ymax(near, sel, sig) == 14.0, "a largest value near the 99th percentile does"
    # names: the right side first, top down, never overlapping, never above the top
    x, y = np.array([1.0, 1.1, -0.2, 2.9]), np.array([10.0, 9.9, 5.0, 2.0])
    pos = D.label_positions(x, y, ["a", "b", "c", "d"], np.array([True] * 4), {"a", "b", "c", "d"}, 3.0, 1.0, 10.0)
    assert [p[0] for p in pos] == ["a", "b", "d", "c"]
    assert pos[0][4] == 10.0 and pos[1][4] == 9.0, "the second name is pushed down by one step"
    assert pos[0][5] == "left" and pos[3][5] == "right"
    assert pos[2][5] == "right" and pos[2][3] < 2.9, "a point in the outer half is named inward"


def check_figure(t):
    from PIL import Image
    paths, info = D.draw_volcano(t, os.path.join(TMP, "fig", "v"), [0, 1], label_top=2)
    assert [os.path.basename(p) for p in paths] == ["v.png", "v.pdf"]
    assert info["counts"] == {0: (1, 1, 3), 1: (0, 0, 2)} and info["label_a"] == "A"
    assert info["n_capped"] == 2, "factor 1 has a point above the axis and an infinite one: triangles at the top"
    assert info["labeled"][0] == ["G1", "G2"]
    w, h = Image.open(paths[0]).size
    assert w > 2 * h * 0.9, "two panels side by side"
    # no caption text in the figure: every text is a tick, an axis label, a gene, a panel title or the key
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from cartoagent_lite import figstyle as fs
    seen = []
    keep = fs.save_figure

    def spy(fig, prefix, **kw):
        seen.extend(tx.get_text() for tx in fig.findobj(matplotlib.text.Text) if tx.get_text().strip())
        return keep(fig, prefix, **kw)
    fs.save_figure = spy
    try:
        D.draw_volcano(t, os.path.join(TMP, "fig", "w"), [0], label_top=1, keep_low_n=True)
    finally:
        fs.save_figure = keep
    plt.close("all")
    assert "0:zero" in seen and "beta" in seen and "-log10 p" in seen and "higher in B" in seen and "G1" in seen
    assert all(len(s) < 40 for s in seen), [s for s in seen if len(s) >= 40]
    cap = D.caption(info, 0.05, False, 10, 2, "the factors asked for", dataset="toy", model="m")
    for words in ("between A and B", "beta > 0: higher in B", "false discovery rate below 0.05", "at least 10 grid "
                  "units", "factor 0: 1 higher in A, 1 higher in B, of 3 genes tested", "not why", "a bound"):
        assert words in cap, words
    try:
        D.draw_volcano(t, os.path.join(TMP, "fig", "x"), [7])
    except D.RegionDeError as e:
        assert "Factor 7 has no row" in str(e)
    else:
        raise AssertionError("a factor without rows must stop")


def check_screen_tidy():
    raw = os.path.join(TMP, "raw", "chisq.tsv")
    with open(raw, "w") as fh:
        fh.write("gene\tfactor\tChi2\tpval\tFoldChange\tgene_total\tlog10pval\tCount1\tCount2\n"
                 "G1\t0\t50\t\t3.0\t40\t11\t30\t10\nG2\t0\t20\t\t0.2\t60\t5\t10\t50\nG3\t0\t30\t\t0.5\t30\t7\t10\t20\n"
                 "G1\t1\t9\t\t2.0\t12\t4\t8\t4\n")
    pa = pd.DataFrame({0: [30.0, 10, 10], 1: [8.0, 0, 0]}, index=["G1", "G2", "G3"])
    pb = pd.DataFrame({0: [10.0, 50, 20], 1: [0.0, 0, 0]}, index=["G1", "G2", "G3"])
    notes = []
    t = D.tidy_compare(raw, pa, pb, "A", "B", "m", NAMES, top=1, min_factor_total=60,
                       note=lambda f, *a: notes.append(f % a))
    assert list(t.columns) == D.MARKER_COLS + ["frac_in_K"] + D.COMPARE_COLS
    assert list(zip(t.K, t.direction, t.gene, t["rank"])) == [(0, "A", "G1", 1), (0, "B", "G3", 1),
                                                              (1, "absent:B", "G1", 1)]
    assert notes == ["kept the top 1 genes per label: 3 of 4 rows"]
    assert t.factor_total_a.tolist() == [50.0, 50.0, 8.0] and t.low_n.tolist() == [True, True, True]
    fc = D.tidy_compare(raw, pa, pb, "A", "B", "m", NAMES, rank_by="fc", top=0, factors=[0])
    assert fc[fc.direction == "B"].gene.tolist() == ["G2", "G3"], "the B side: the smallest fold change first"
    open(raw, "w").close()
    assert len(D.tidy_compare(raw, pa, pb, "A", "B", "m", NAMES)) == 0, "an empty punkst table is an empty table"
    # weighted and hard counts of a molecule table
    mol = pd.DataFrame({"gene": ["b", "a", "a"], "count": [1, 2, 1], "m_K1": [0, 1, -1], "m_P1": [0.75, 1.0, 0.0],
                        "m_K2": [1, -1, -1], "m_P2": [0.25, 0.0, 0.0]})
    w = D.gene_counts(mol, "m", 2)
    assert w.gene.tolist() == ["a", "b"] and np.allclose(w[["0", "1"]].to_numpy(), [[0, 2], [0.75, 0.25]])
    assert np.allclose(D.gene_counts(mol, "m", 2, hard=True)[["0", "1"]].to_numpy(), [[0, 2], [1, 0]])
    path = D.write_counts(w, os.path.join(TMP, "raw", "counts.tsv"))
    assert open(path).read().splitlines()[1] == "a\t0.0000\t2.0000"
    back = D.read_counts(path)
    assert list(back.columns) == [0, 1] and back.loc["b", 0] == 0.75


def check_regions():
    one = R.write_roi(os.path.join(TMP, "one.geojson"),
                      [np.array([[10, 60], [160, 60], [160, 160], [10, 160], [10, 60]], float)], "patch one")
    two = os.path.join(TMP, "two.geojson")
    from types import SimpleNamespace as NS
    R.write_roi_collection(two, [
        NS(name="left", props={}, geom=[np.array([[0, 0], [50, 0], [50, 50], [0, 50], [0, 0]], float)]),
        NS(name="right", props={}, geom=[np.array([[300, 0], [350, 0], [350, 50], [300, 50], [300, 0]], float)])])
    a = D.region_set([str(one)], side="A")
    assert [t for t, _ in a] == ["patch one"] and D.set_name(a, None, "A") == "patch_one"
    b = D.region_set([two], ["200,20,300,120"], side="B")
    assert [t for t, _ in b] == ["left", "right", "box 1"] and D.set_name(b, None, "B") == "B"
    assert D.set_name(b, "far side", "B") == "far_side"
    assert [t for t, _ in D.region_set([two], titles=["right"], side="B")] == ["right"]
    for kw, words in ((dict(roi_files=[two], titles=["up"]), "No ROI of region A is titled up"),
                      (dict(), "Give region A")):
        try:
            D.region_set(side="A", **kw)
        except D.RegionDeError as e:
            assert words in str(e), e
        else:
            raise AssertionError(words)
    f = D.region_file(b, os.path.join(TMP, "sets", "B.geojson"))
    doc = json.load(open(f))
    assert len(doc["features"]) == 1 and doc["features"][0]["geometry"]["type"] == "MultiPolygon"
    assert len(doc["features"][0]["geometry"]["coordinates"]) == 3, "one feature holds every outline of the side"
    return str(one)


def toy_dataset():
    folder = os.path.join(TMP, "toy-de")
    shutil.copytree(toy.TOY, folder)
    cat = open(os.path.join(folder, "catalog.yaml")).read().replace("id: toy-regions", "id: toy-de", 1)
    assert "    all: genes_all.pmtiles\n" in cat
    with open(os.path.join(folder, "catalog.yaml"), "w") as fh:
        fh.write(cat.replace("    all: genes_all.pmtiles\n", "    all: genes_all.pmtiles\n    counts: "
                                                               "genes_bin_counts.json\n", 1))
    genes = ["G3a", "G0a", "G0b", "G1a", "G1b", "G2a", "GX"]
    with open(os.path.join(folder, "genes_bin_counts.json"), "w") as fh:
        json.dump([{"gene": g, "count": 10, "bin": 1} for g in genes], fh)
    mol = toy.write_molecules(os.path.join(TMP, "molecules.tsv"))
    return folder, mol, sorted(genes)


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = D.main(argv)
    return code, out.getvalue(), err.getvalue()


def check_script(roi):
    folder, mol, genes = toy_dataset()
    punkst = toy.stand_in(TMP)
    log = os.path.join(TMP, "punkst.log")
    os.environ["FAKE_PUNKST_SOURCE"], os.environ["FAKE_PUNKST_LOG"] = mol, log
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    common = ["--dataset", ADDR, "--catalog-dir", folder, "--model", "toyR", "--a", roi, "--b-box",
              "control=200,20,300,120", "--out-dir", out_dir, "--work", work, "--punkst", punkst]
    code, out, err = run(common + ["--threads", "2"])
    assert code == 0, err
    stem = "toyR.patch_one_vs_control.region-de"
    assert sorted(os.listdir(out_dir)) == sorted(f"{stem}.{e}" for e in (
        "tsv", "abundance.tsv", "volcano.png", "volcano.pdf", "volcano.caption.md", "settings.txt")), os.listdir(out_dir)
    call = open(log).read().splitlines()[-1].split(" ")
    pre = os.path.join(work, "region-de", "toy-de", "toyR.patch_one_vs_control")
    assert call[0] == "conditional-de-region-pixel" and call[call.index("--pmtiles-factor-prefix") + 1] == "toyR-pixel"
    assert call[call.index("--K") + 1] == "4" and call[call.index("--threads") + 1] == "2"
    assert call[call.index("--region-label-neg") + 1] == "patch_one" and call[-1] == pre
    assert call[call.index("--pmtiles") + 1].endswith("/toy-de/genes_all.pmtiles")
    assert open(f"{pre}.features.txt").read().split() == genes, "the panel's genes, sorted"
    t = pd.read_csv(os.path.join(out_dir, f"{stem}.tsv"), sep="\t", keep_default_na=False)
    assert len(t) == 2 * len(genes) and set(t.contrast) == {"patch_one_vs_control"}
    assert set(t[t.K == 1].low_n.astype(str)) == {"True"} and set(t[t.K == 0].low_n.astype(str)) == {"False"}
    assert t[(t.K == 0) & (t.gene == genes[0])].absent_in.iloc[0] == "patch_one"
    assert t[t.K == 0].name.iloc[0] != "0", "factor names come from the Catalog"
    settings = open(os.path.join(out_dir, f"{stem}.settings.txt")).read()
    for words in ("grid unit: 20 µm", "in a grid unit: 10", "both regions together: 30", "fewer than 10 grid units",
                  "Benjamini-Hochberg", "punkst's own value, 0.01", "p value cut of the table: none",
                  "fold change cut: none", "figure: factors 0 (the 1 with most molecules", "rate of 0.05",
                  "conditional-de-region-pixel", "region A (patch_one): 1 outline(s): patch one",
                  "one observation each"):
        assert words in settings, words
    cap = open(os.path.join(out_dir, f"{stem}.volcano.caption.md")).read()
    assert "between patch_one and control" in cap and "draft names" in cap and cap.count("\n") == 1
    assert "beta > 0 = higher in control" in out and out.strip().endswith("settings.txt")
    # chosen factors, a p value cut, other thresholds
    code, out, err = run(common + ["--factors", "1,0", "--max-pval", "0.01", "--min-gene-total", "50", "--min-units",
                                   "2", "--grid-size", "30", "--min-prob", "0.1", "--name", "opt", "--genes", "GX"])
    assert code == 0, err
    call = open(log).read().splitlines()[-1].split(" ")
    assert call[call.index("--min-count-per-feature") + 1] == "50.0" and call[call.index("--grid-size") + 1] == "30.0"
    assert call[call.index("--min-prob") + 1] == "0.1" and "--max-pval" not in call
    opt = pd.read_csv(os.path.join(out_dir, "opt.region-de.tsv"), sep="\t")
    assert 0 < len(opt) < len(t) and (opt.log10p >= 2).all() and not opt.low_n.any()
    s2 = open(os.path.join(out_dir, "opt.region-de.settings.txt")).read()
    assert "figure: factors 1, 0 (the factors asked for)" in s2 and "rows with p above 0.01 dropped after" in s2
    assert "0.1 (--min-prob)" in s2 and "grid unit: 30 µm" in s2
    # the quick screen
    code, out, err = run(common + ["--screen"])
    assert code == 0, err
    sstem = "toyR.patch_one_vs_control"
    for e in ("screen.tsv", "screen.settings.txt", "patch_one.counts.tsv", "control.counts.tsv"):
        assert os.path.isfile(os.path.join(out_dir, f"{sstem}.{e}")), e
    assert not os.path.exists(os.path.join(out_dir, f"{sstem}.screen.png")), "the screen draws nothing"
    call = open(log).read().splitlines()[-1].split(" ")
    assert call[0] == "de-chisq" and call[2].endswith("patch_one.counts.tsv") and call[3].endswith("control.counts.tsv")
    assert call[call.index("--min-count-per-feature") + 1] == "20" and "--neighbor-k" not in call
    ca = pd.read_csv(os.path.join(out_dir, f"{sstem}.patch_one.counts.tsv"), sep="\t")
    cb = pd.read_csv(os.path.join(out_dir, f"{sstem}.control.counts.tsv"), sep="\t")
    assert ca.gene.tolist() == cb.gene.tolist() and list(ca.columns) == ["gene", "0", "1", "2", "3"]
    whole = pd.read_csv(mol, sep="\t")
    inside = whole[(whole["#x"] > 10) & (whole["#x"] < 160) & (whole.y > 60) & (whole.y < 160)]
    lab = inside[inside["toyR-pixel_K1"].notna()]
    assert abs(ca[["0", "1", "2", "3"]].to_numpy().sum() - len(lab)) < 3, "the weights of a molecule add up to 1"
    s = pd.read_csv(os.path.join(out_dir, f"{sstem}.screen.tsv"), sep="\t")
    assert len(s) and set(s.label_a) == {"patch_one"} and set(s.direction) <= {"patch_one", "control"}
    assert "G1a" in set(s[(s.K == 1) & (s.direction == "patch_one")].gene), "the patch gene is higher in the patch"
    r = s.iloc[0]
    assert np.isclose(r.factor_total_a, ca[str(r.K)].sum(), atol=1e-3)
    st = open(os.path.join(out_dir, f"{sstem}.screen.settings.txt")).read()
    for words in ("fold change: at least 1.5", "p value: at most 0.001", "in a factor: 10", "over all factors: 20",
                  "total below 100", "counts: weighted", "candidates", "labelled share"):
        assert words in st, words
    assert "candidates" in err and "fold_change > 1 = higher in patch_one" in out
    code, out, err = run(common + ["--screen", "--hard", "--name", "hard", "--top", "0", "--factors", "1"])
    assert code == 0 and "(read earlier)" in out, err
    h = pd.read_csv(os.path.join(out_dir, "hard.patch_one.counts.tsv"), sep="\t")
    assert np.allclose(h[["0", "1", "2", "3"]].to_numpy() % 1, 0), "hard counts are whole molecules"
    assert set(pd.read_csv(os.path.join(out_dir, "hard.screen.tsv"), sep="\t").K) <= {1}
    assert "counts: hard" in open(os.path.join(out_dir, "hard.screen.settings.txt")).read()
    # stops: one sentence each
    os.environ["FAKE_PUNKST_LACKS"] = "conditional-de-region-pixel"
    pr._REQUIRED.clear()
    code, out, err = run(common)
    os.environ.pop("FAKE_PUNKST_LACKS")
    pr._REQUIRED.clear()
    assert code == 2 and "is too old: it has no conditional-de-region-pixel" in err, err
    for bad, words in ((common[:6] + ["--a", roi, "--b", roi] + common[10:], "Both regions are named patch_one"),
                       (common[:8] + common[10:], "Give region B"),
                       (common + ["--fdr", "0"], "--fdr between 0 and 1"),
                       (common + ["--factors", "a"], "--factors must be factor numbers"),
                       (common + ["--factors", "9"], "Factor 9 has no row"),
                       (common[:5] + ["nope"] + common[6:], "nope")):
        code, out, err = run(bad)
        assert code == 2 and err.startswith("error: ") and words in err and err.count("\n") == 1, (words, err)


def main():
    try:
        check_args()
        print("  ok: args")
        t = check_tidy()
        print("  ok: tidy")
        check_volcano_choice(t)
        print("  ok: volcano_choice")
        check_figure(t)
        print("  ok: figure")
        check_screen_tidy()
        print("  ok: screen_tidy")
        roi = check_regions()
        print("  ok: regions")
        check_script(roi)
        print("  ok: script")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_region_de.py (7 checks)")


if __name__ == "__main__":
    main()
