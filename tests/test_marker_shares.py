#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (marker shares); the hand-made table and its checks follow
#   cartoagent's tests/test_marker_shares.py (seqscope/cartoagent, MIT). Transform: author. Offline: made-up tables,
#   and the toy Dataset with a stand-in for punkst of tests/test_crosstab.py.
"""cartoagent_lite.marker_shares: the gene sets (file, command line, match), the shares table (hard and soft, per
region and per gene, the No call row, fractions that add up to 1), the share in the matching labels, the matching
recomputed from another file, the figure with no caption text in it, and the script from the regions to the result
files (with and without label groups).

Run: python3 tests/test_marker_shares.py   (needs numpy, pandas and matplotlib)
"""

import os
import shutil
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import test_crosstab as XT  # noqa: E402  (the toy Dataset with cells; its TMP folder is used and removed here)
from cartoagent_lite import composition as C  # noqa: E402
from cartoagent_lite import marker_shares as MS  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = XT.TMP
LAY = C.Layer("a", 3, {0: "L0", 1: "L1", 2: "L2"}, {0: "#ff0000", 1: "#00ff00", 2: "#0000ff"})


def table():
    """Hand-made molecules: layer 'a' (hard, K1 only), two regions, two genes of one set."""
    rows = [  # gene, count, roi, a_K1
        ("PECAM1", 4, "r1", 0), ("PECAM1", 2, "r1", 1), ("PECAM1", 1, "r1", -1),
        ("CD34", 3, "r2", 0), ("CD34", 2, "r2", 2), ("PDGFRB", 5, "r1", 1)]
    df = pd.DataFrame(rows, columns=["gene", "count", "roi", "a_K1"])
    df["a_P1"] = np.where(df["a_K1"] >= 0, 1.0, 0.0)
    return df


def sets(match_endo="a:0", match_mes="a:L1"):
    return [MS.GeneSet("Endothelial", ["PECAM1", "CD34"], MS.parse_match(match_endo), match_endo),
            MS.GeneSet("Mesangial", ["PDGFRB"], MS.parse_match(match_mes), match_mes)]


def stops(fn, *args, words=""):
    try:
        fn(*args)
    except MS.MarkerSharesError as e:
        assert words in str(e) and "\n" not in str(e), e
        return
    raise AssertionError(f"{fn.__name__} must stop")


def check_shares():
    tab = MS.shares(table(), [LAY], sets(), hard=True, per="roi")
    assert list(tab.columns[:10]) == MS.columns("roi")
    assert np.allclose(tab.groupby(["set", "layer", "roi"])["fraction"].sum(), 1.0)
    pooled = tab[(tab["set"] == "Endothelial") & (tab["roi"] == MS.POOLED)].set_index("K")
    assert pooled.loc[0, "mass"] == 7 and pooled.loc[1, "mass"] == 2 and pooled.loc[MS.NO_CALL_K, "mass"] == 1
    assert pooled.loc[MS.NO_CALL_K, "name"] == MS.NO_CALL and pooled.loc[0, "n_molecules"] == 2
    r1 = tab[(tab["set"] == "Endothelial") & (tab["roi"] == "r1")].set_index("K")
    assert np.isclose(r1.loc[0, "fraction"], 4 / 7) and np.isclose(r1.loc[MS.NO_CALL_K, "fraction"], 1 / 7)
    s = MS.match_summary(tab).set_index(["set", "roi"])
    e = s.loc[("Endothelial", MS.POOLED)]
    assert np.isclose(e.match_share, 7 / 12) and np.isclose(e.coverage, 11 / 12)
    assert np.isclose(e.match_share_of_labelled, 7 / 11) and e.matching_labels == "0:L0"
    assert np.isclose(s.loc[("Mesangial", MS.POOLED), "match_share"], 1.0)        # matched by the name 'L1'
    nomatch = MS.shares(table(), [LAY], sets("", ""), hard=True)
    assert MS.match_summary(nomatch)["match_share"].isna().all()


def check_soft_and_genes():
    df = table()
    df["a_K2"], df["a_P2"] = [1, 0, -1, 2, 0, 0], [0.0, 0.0, 0.0, 0.5, 0.0, 0.0]
    df.loc[3, "a_P1"] = 0.5
    hard = MS.shares(df, [LAY], sets(), hard=True, per="gene")
    soft = MS.shares(df, [LAY], sets(), hard=False, per="gene")
    assert set(hard.loc[hard["set"] == "Endothelial", "gene"]) == {MS.POOLED, "PECAM1", "CD34"}
    cd = soft[(soft["set"] == "Endothelial") & (soft["gene"] == "CD34")].set_index("K")
    assert np.isclose(cd.loc[0, "mass"], 1.5) and np.isclose(cd.loc[2, "mass"], 2 + 1.5)
    assert np.allclose(soft.groupby(["set", "layer", "gene"])["fraction"].sum(), 1.0)
    stops(MS.shares, df, [LAY], sets(), True, "cell", words="--per")


def check_sets(path=None):
    p = os.path.join(TMP, "sets.tsv")
    with open(p, "w") as fh:
        fh.write("# markers\nset\tgene\tmatch\nEndo\tPECAM1\ta:0\nEndo\tCD34,EGFL7\t\n\nMes\tPDGFRB\ta:1;b:2\n")
    got = MS.read_gene_sets(p)
    assert [s.name for s in got] == ["Endo", "Mes"] and got[0].genes == ["PECAM1", "CD34", "EGFL7"]
    assert got[1].match == [("a", ["1"]), ("b", ["2"])]
    assert [s.name for s in MS.parse_gene_set_args(["B=MS4A1,CD79A"])] == ["B"]
    stops(MS.combine, got, MS.parse_gene_set_args(["Endo=X"]), words="given twice")
    stops(MS.parse_gene_set_args, ["B"], words="NAME=G1,G2")
    stops(MS.read_gene_sets, os.path.join(TMP, "none.tsv"), words="was not found")
    m = MS.parse_match("xr:3;t12-f48:7,12;Mix")
    assert m == [("xr", ["3"]), ("t12-f48", ["7", "12"]), (None, ["Mix"])]
    assert MS.items_for(m, "xr-cell") == ["3"] and MS.items_for(m, "topact") == ["Mix"]
    gs = MS.GeneSet("x", ["G"], m, "")
    stops(MS.matching_ks, gs, "xr", {0: "a", 1: "b"}, words="is not a label")       # an item naming the layer
    assert MS.matching_ks(gs, "topact", {0: "Mix", 1: "b"}) == {0}
    # the match recomputed from another file, also on a table whose match column is empty (read back from a file)
    tab = MS.shares(table(), [LAY], sets("", ""), hard=True)
    tsv = os.path.join(TMP, "shares.tsv")
    tab.to_csv(tsv, sep="\t", index=False)
    back = pd.read_csv(tsv, sep="\t")
    assert back["match"].isna().all()
    re = MS.recompute_matching(back, sets())
    assert np.isclose(MS.match_summary(re).set_index(["set", "roi"]).loc[("Endothelial", MS.POOLED),
                                                                         "match_share"], 7 / 12)


def check_figure():
    tab = MS.shares(table(), [LAY], sets(), hard=True)
    paths, info = MS.draw_shares(tab, os.path.join(TMP, "fig", "t.marker-shares"))
    assert [os.path.basename(p) for p in paths] == ["t.marker-shares.png", "t.marker-shares.pdf"]
    assert sorted(info["kept"]["a"]) == [0, 1, 2] and info["per"] == "roi" and os.path.getsize(paths[0]) > 2000
    cap = MS.caption(tab, info, sets(), True, 8, 0.05, ["r1", "r2"])
    assert "no call" in cap and "not tests" in cap and "Endothelial: PECAM1, CD34" in cap


def check_script():
    folder, mol, ctab = XT.toy_dataset()
    punkst = XT.toy.stand_in(TMP)
    os.environ["FAKE_PUNKST_SOURCE"], os.environ["FAKE_PUNKST_CELLS"] = mol, ctab
    roi = R.write_roi(os.path.join(TMP, "patch.geojson"),
                      [np.array([[10, 60], [160, 60], [160, 160], [10, 160], [10, 60]], float)], "patch",
                      catalog_id="toy-layers")
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    sets_file = os.path.join(TMP, "toy.sets.tsv")
    with open(sets_file, "w") as fh:
        fh.write("set\tgene\tmatch\nT\tG1a,G1b\ttoyR:1;toyC-cell:TCell\nB\tG3a\ttoyR:BCell\n")
    common = ["--dataset", XT.ADDR, "--catalog-dir", folder, "--rois", str(roi), "--box", "control=200,20,300,120",
              "--out-dir", out_dir, "--work", work, "--punkst", punkst, "--models", "toyR,toyC-cell"]
    code, out, err = XT.run(MS.main, ["--gene-sets", sets_file, "--gene-set", "X=GX,NOPE"] + common)
    assert code == 0, err
    assert "no molecule of G3a, NOPE in the regions" in err, err     # G3a lies in the other patch only
    stem = "toyR_toyC-cell.marker-shares"
    names = sorted(os.listdir(out_dir))
    assert names == sorted(f"{stem}.{e}" for e in ("tsv", "summary.tsv", "png", "pdf", "caption.md",
                                                   "settings.txt")), names
    tab = pd.read_csv(os.path.join(out_dir, f"{stem}.tsv"), sep="\t", keep_default_na=False)
    assert list(tab.columns) == MS.columns("roi") + ["color", "total_mass", "labeled_mass", "genes", "match"]
    # the shares from the made-up molecules of the region: hard, the most probable factor
    df = pd.read_csv(os.path.join(work, "regions", "toy-layers", "patch.tsv"), sep="\t", keep_default_na=False,
                     dtype=str)
    t = df[df.gene.isin(["G1a", "G1b"])]
    k1 = t["toyR-pixel_K1"]
    got = tab[(tab.set == "T") & (tab.layer == "toyR") & (tab.roi == "patch")].set_index("K")
    assert got.loc[1, "mass"] == (k1 == "1").sum() and got.loc[-1, "mass"] == (k1 == "").sum()
    assert np.isclose(got["fraction"].astype(float).sum(), 1.0) and str(got.loc[1, "matching"]) == "True"
    summ = pd.read_csv(os.path.join(out_dir, f"{stem}.summary.tsv"), sep="\t")
    s = summ[(summ.set == "T") & (summ.layer == "toyC-cell") & (summ.roi == "pooled")].iloc[0]
    assert 0 < s.coverage < 1 and np.isclose(s.match_share_of_labelled, s.match_share / s.coverage)
    assert summ[(summ.set == "X")]["match_share"].isna().all()
    settings = open(os.path.join(out_dir, f"{stem}.settings.txt")).read()
    for words in ("weights: hard", "gene set T: G1a, G1b; match: toyR:1;toyC-cell:TCell", "NOPE", "--min-fraction",
                  "cell clusters read with punkst"):
        assert words in settings, words
    cap = open(os.path.join(out_dir, f"{stem}.caption.md")).read()
    assert "draft names" in cap and "no call" in cap
    # soft, per gene, with label groups whose names the match uses
    gf = os.path.join(TMP, "g.tsv")
    with open(gf, "w") as fh:
        fh.write("layer\tlabel\tgroup\ntoyR\t1\tlymph\ntoyR\t3\tlymph\n*\t*\trest\n")
    with open(sets_file, "w") as fh:
        fh.write("set\tgene\tmatch\nT\tG1a,G1b,G3a\tlymph\n")
    code, out, err = XT.run(MS.main, ["--gene-sets", sets_file, "--groups", gf, "--soft", "--per", "gene",
                                      "--no-plot", "--name", "grp"] + common)
    assert code == 0, err
    g = pd.read_csv(os.path.join(out_dir, "grp.marker-shares.tsv"), sep="\t", keep_default_na=False)
    assert set(g["gene"]) == {"pooled", "G1a", "G1b", "G3a"} and {"groups", "members"} <= set(g.columns)
    gp = g[(g.layer == "toyR") & (g.gene == "pooled")].set_index("name")
    assert str(gp.at["lymph", "matching"]) == "True" and gp.at["lymph", "members"] == "1,3"
    assert np.isclose(gp["fraction"].astype(float).sum(), 1.0)
    for argv, words in ((common, "Give the marker genes"),
                        (["--gene-set", "X=G1a", "--top", "-1"] + common, "--top must be"),
                        (["--gene-sets", os.path.join(TMP, "none.tsv")] + common, "was not found")):
        code, out, err = XT.run(MS.main, argv)
        assert code == 2 and err.startswith("error: ") and words in err and err.count("\n") == 1, err


CHECKS = [check_shares, check_soft_and_genes, check_sets, check_figure, check_script]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_marker_shares.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
