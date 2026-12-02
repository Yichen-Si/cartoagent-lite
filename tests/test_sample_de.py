#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (two groups of Samples compared within factors). Transform:
#   author. Offline: a toy Multi-sample dataset and a stand-in for punkst (tests/regions_toy.py).
"""cartoagent_lite.sample_de: punkst's argument list for the test across inputs, the contrast file (written, and
read back as punkst reads it), one region per Sample, and the script from a Sample sheet and regions to the result
files, with a stand-in for punkst.

Run: python3 tests/test_sample_de.py   (needs numpy, pandas and matplotlib)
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
from cartoagent_lite import punkst_run as pr  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402
from cartoagent_lite import sample_de as SD  # noqa: E402

TMP = tempfile.mkdtemp(prefix="sample-de-test-")


def check_args():
    flags = pr.pixel_source_args("", "m-pixel", 12, "f.txt")[2:]
    a = pr.multi_conditional_de_args(["--contrast", "c.tsv"], flags, "out/p", threads=3)
    assert a == ["multi-conditional-de-pixel", "--contrast", "c.tsv", "--pmtiles-feature-field", "gene",
                 "--pmtiles-count-field", "count", "--pmtiles-factor-prefix", "m-pixel", "--K", 12, "--features",
                 "f.txt", "--grid-size", 20, "--min-count", 10, "--min-count-per-feature", 30, "--threads", 3,
                 "--out", "out/p"]
    assert "--max-pval" not in a, "punkst must not drop rows before the false discovery rate"
    b = pr.multi_conditional_de_args(["--pmtiles", "x", "y", "--labels", "a", "b"], flags, "p", min_gene_total=100,
                                     min_prob=0.05, perm=20, seed=3)
    assert b[1:7] == ["--pmtiles", "x", "y", "--labels", "a", "b"]
    assert b[-8:] == ["--min-prob", 0.05, "--perm", 20, "--seed", 3, "--out", "p"]
    assert b[b.index("--min-count-per-feature") + 1] == 100


def check_contrast_file():
    pairs, names = SD.pair_contrasts(["a", "b", "c"])
    assert pairs == [(0, 1), (0, 2), (1, 2)] and names == ["a_vs_b", "a_vs_c", "b_vs_c"]
    signs = SD.pair_signs(3, pairs)
    assert signs == [[-1, -1, 0], [1, 0, -1], [0, 1, 1]]
    text = SD.contrast_text([("u1",), ("u2",), ("u3",)], ["r1", "r2", "r3"], ["a", "b", "c"], names, signs)
    assert text.splitlines()[0] == "pmtiles\tregion\tlabel\ta_vs_b\ta_vs_c\tb_vs_c"
    assert text.splitlines()[2] == "u2\tr2\tb\t1\t0\t-1" and text.endswith("\n")
    p = os.path.join(TMP, "c.tsv")
    with open(p, "w") as fh:
        fh.write(text)
    d = SD.read_contrast_file(p)
    assert d["has_region"] and d["labels"] == ["a", "b", "c"] and d["inputs"] == ["pmtiles"] * 3
    assert d["contrasts"] == {"a_vs_b": (["a"], ["b"]), "a_vs_c": (["a"], ["c"]), "b_vs_c": (["b"], ["c"])}
    assert d["excluded"]["a_vs_b"] == ["c"]
    # groups of several rows, as the script writes them; the other route's columns
    g = SD.contrast_text([("x1", "t1"), ("x2", "t2"), ("x3", "")], ["r1", "r2", "r3"], ["s1", "s2", "s3"],
                         ["ctl_vs_dis"], [[-1], [-1], [1]], columns=("anno", "pts"))
    assert g.splitlines()[0] == "anno\tpts\tregion\tlabel\tctl_vs_dis" and g.splitlines()[3] == "x3\t\tr3\ts3\t1"
    with open(p, "w") as fh:
        fh.write(g)
    d = SD.read_contrast_file(p)
    assert d["contrasts"] == {"ctl_vs_dis": (["s1", "s2"], ["s3"])} and d["inputs"] == ["anno"] * 3
    assert SD.group_label(["s1", "s2", "s1"]) == "s1+s2"
    for text, words in (("", "the file is empty"), ("pmtiles\tregion\tlabel\n", "no contrast column"),
                        ("pmtiles\tregion\tlabel\tc\nu\tr\ta\t-1\n", "at least one -1 row (A) and one +1 row (B)"),
                        ("pmtiles\tregion\tlabel\tc\nu\tr\ta\tx\n", "must be -1, 0 or 1"),
                        ("pmtiles\tregion\tlabel\tc\nu\tr\ta\n", "a row has 3 columns, the header 4"),
                        ("pmtiles\tregion\tlabel\tc\n", "a header but no rows")):
        with open(p, "w") as fh:
            fh.write(text)
        try:
            SD.read_contrast_file(p)
        except SD.SampleDeError as e:
            assert words in str(e), str(e)
        else:
            raise AssertionError(words)
    try:
        SD.read_contrast_file(os.path.join(TMP, "none.tsv"))
    except SD.SampleDeError as e:
        assert "no such file" in str(e)


def check_regions():
    roi = R.write_roi(os.path.join(TMP, "one.geojson"),
                      [np.array([[10, 60], [160, 60], [160, 160], [10, 160], [10, 60]], float)], "patch one")
    lut = {"c1": "c1", "toy-multi-c1": "c1", "d1": "d1"}
    reg = SD.sample_regions([f"toy-multi-c1={roi}"], ["d1=200,20,300,120"], lut)
    assert list(reg) == ["c1", "d1"] and reg["c1"][0][0] == "patch one" and reg["d1"][0][0].startswith("box ")
    for rois, boxes, words in (([roi], [], "Give each region as SAMPLE=FILE"),
                               ([], ["d1"], "SAMPLE=xmin,ymin,xmax,ymax"),
                               ([f"zz={roi}"], [], "zz is not a Sample"),
                               ([f"c1={roi}"], ["c1=0,0,5,5"], "has two regions")):
        try:
            SD.sample_regions(rois, boxes, lut)
        except SD.SampleDeError as e:
            assert words in str(e), str(e)
        else:
            raise AssertionError(words)
    return roi


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = SD.main(argv)
    return code, out.getvalue(), err.getvalue()


def check_script(roi):
    folder = os.path.join(TMP, "toy-multi")
    keys = toy.toy_multi(folder)
    sheet = os.path.join(TMP, "sheet.tsv")
    with open(sheet, "w") as fh:
        fh.write("sample\tcondition\n" + "".join(
            f"{k}\t{'control' if k.startswith('c') else 'disease'}\n" for k in keys))
    punkst = toy.stand_in(TMP)
    log = os.path.join(TMP, "punkst.log")
    os.environ["FAKE_PUNKST_LOG"] = log
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    common = ["--dataset", toy.MULTI_ADDR, "--catalog-dir", folder, "--model", "toyR", "--sheet", sheet,
              "--a", "control", "--b", "disease", "--out-dir", out_dir, "--work", work, "--punkst", punkst]
    regions = ["--roi", f"c1={roi}", f"toy-multi-d1={roi}", "--box", "c2=200,20,300,120", "d3=0,0,100,100"]
    code, out, err = run(common + regions + ["--threads", "2"])
    assert code == 0, err
    stem = "toyR.control_vs_disease.sample-de"
    assert sorted(os.listdir(out_dir)) == sorted(f"{stem}.{e}" for e in (
        "tsv", "abundance.tsv", "contrast.tsv", "volcano.png", "volcano.pdf", "volcano.caption.md",
        "settings.txt")), os.listdir(out_dir)
    call = open(log).read().splitlines()[-1].split(" ")
    pre = os.path.join(work, "sample-de", "toy-multi", "toyR.control_vs_disease")
    assert call[0] == "multi-conditional-de-pixel" and call[1:3] == ["--contrast", f"{pre}.contrast.tsv"]
    assert call[call.index("--pmtiles-factor-prefix") + 1] == "toyR-pixel" and call[call.index("--K") + 1] == "4"
    assert call[call.index("--threads") + 1] == "2" and call[-1] == pre and "--max-pval" not in call
    design = [line.split("\t") for line in open(os.path.join(out_dir, f"{stem}.contrast.tsv")).read().splitlines()]
    assert design[0] == ["pmtiles", "region", "label", "control_vs_disease"]
    assert [r[2:] for r in design[1:]] == [["c1", "-1"], ["c2", "-1"], ["d1", "1"], ["d3", "1"]], "A rows first"
    assert design[1][0].endswith("/toy-multi/toy-multi-c1/genes_all.pmtiles")
    assert all(os.path.isfile(r[1]) for r in design[1:]), "one region file per Sample"
    assert open(f"{pre}.features.txt").read().split() == sorted(toy.MULTI_GENES), "the Samples' panels, sorted"
    t = pd.read_csv(os.path.join(out_dir, f"{stem}.tsv"), sep="\t", keep_default_na=False)
    n = len(toy.MULTI_GENES)
    assert len(t) == 2 * n and set(t.contrast) == {"control_vs_disease"}
    k0, k1 = t[t.K == 0], t[t.K == 1]
    assert set(k0.n_units_a) == {40} and set(k0.n_units_b) == {40}, "the units of a group's Samples are added"
    assert set(k1.n_units_a) == {12} and set(k1.n_units_b) == {4}
    assert set(k1.low_n.astype(str)) == {"True"} and set(k0.low_n.astype(str)) == {"False"}
    first = sorted(toy.MULTI_GENES)[0]
    assert k0[k0.gene == first].absent_in.iloc[0] == "control" and k0[k0.gene == first].count_b.iloc[0] == 60.0
    assert set(t.direction) <= {"control", "disease", "none"} and k0.name.iloc[0] == "Tubule"
    settings = open(os.path.join(out_dir, f"{stem}.settings.txt")).read()
    for words in ("group A (control): c1, c2", "group B (disease): d1, d3", "left out (no region given): c3, d2",
                  "multi-conditional-de-pixel", "grid unit: 20 µm", "all regions together: 30",
                  "fewer than 10 grid units in one group", "Benjamini-Hochberg", "c2: region ", "26 grid units",
                  "not Samples", "groups from column condition"):
        assert words in settings, words
    cap = open(os.path.join(out_dir, f"{stem}.volcano.caption.md")).read()
    assert "control (2 Samples: c1, c2) and disease (2: d1, d3)" in cap and "one region per Sample" in cap
    assert "not Samples" in cap and "draft names" in cap and cap.count("\n") == 1
    assert "beta > 0 = higher in disease" in out and out.strip().endswith("settings.txt")
    assert "no region for 2 Samples of the two groups" in err and "not Samples" in err
    # one Sample against one, thresholds, no figure
    code, out, err = run(common + ["--box", "c3=0,0,50,50", "d2=0,0,50,50", "--min-gene-total", "50", "--grid-size",
                                   "30", "--min-prob", "0.1", "--max-pval", "0.01", "--no-plot", "--name", "pair"])
    assert code == 0, err
    call = open(log).read().splitlines()[-1].split(" ")
    assert call[call.index("--min-count-per-feature") + 1] == "50.0" and call[call.index("--min-prob") + 1] == "0.1"
    opt = pd.read_csv(os.path.join(out_dir, "pair.sample-de.tsv"), sep="\t")
    assert 0 < len(opt) < len(t) and (opt.log10p >= 2).all()
    assert not os.path.exists(os.path.join(out_dir, "pair.sample-de.volcano.png"))
    s2 = open(os.path.join(out_dir, "pair.sample-de.settings.txt")).read()
    assert "rows with p above 0.01 dropped after" in s2 and "group A (control): c3" in s2
    # stops: one sentence each
    for argv, words in ((common, "Give a region"),
                        (common + ["--box", "c1=0,0,5,5"], "at least one Sample of control and one of disease"),
                        (common[:8] + ["--a", "control", "--b", "healthy"] + common[12:] + regions,
                         "no Sample with condition healthy"),
                        (common[:4] + ["--model", "solo"] + common[6:] + regions, "fitted on each Sample alone"),
                        (common + regions + ["--group-by", "stage"], "no Sample with stage control"),
                        (common[:8] + ["--a", "control", "--b", "control"] + common[12:] + regions, "same group")):
        code, out, err = run(argv)
        last = err.strip().splitlines()[-1]
        assert code == 2 and words in last and last.startswith("error: "), (words, err)
    os.environ["FAKE_PUNKST_LACKS"] = "multi-conditional-de-pixel"
    pr._REQUIRED.clear()
    try:
        code, out, err = run(common + regions)
    finally:
        del os.environ["FAKE_PUNKST_LACKS"]
        pr._REQUIRED.clear()
    assert code == 2 and "it has no multi-conditional-de-pixel" in err.strip().splitlines()[-1], err


def main():
    try:
        check_args()
        print("  ok: args")
        check_contrast_file()
        print("  ok: contrast_file")
        roi = check_regions()
        print("  ok: regions")
        check_script(roi)
        print("  ok: script")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_sample_de.py (4 checks)")


if __name__ == "__main__":
    main()
