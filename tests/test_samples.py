#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (the Samples of a Multi-sample dataset in lite). Transform:
#   author. Offline: a toy Multi-sample dataset written by tests/regions_toy.py; no punkst.
"""cartoagent_lite.samples: the Sample-level tables (shares, contrasts, the test between groups of Samples, the
patterns, pairs, replicates, profiles, similarity, the sex tables), what the strip figure shows and that it holds
no caption text, the Sample sheet file, the opening of a Multi-sample dataset and of its Samples, and the script
(sheet, abundance, profile) from a toy Multi-sample dataset to the result files.

Run: python3 tests/test_samples.py   (needs numpy, pandas and matplotlib)
"""

import contextlib
import io
import math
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
from cartoagent_lite import bookmark_file as bf  # noqa: E402
from cartoagent_lite import datasets as D  # noqa: E402
from cartoagent_lite import samples as S  # noqa: E402
from cartoagent_lite import stat_tests as T  # noqa: E402

TMP = tempfile.mkdtemp(prefix="samples-test-")
KEYS = [f"s{i}" for i in range(1, 9)]
GROUPS = ["ctl"] * 4 + ["dis"] * 4


def toy_shares():
    """8 Samples x 3 factors: factor 0 falls in disease, factor 1 rises, factor 2 does not move."""
    f1 = np.array([0.05, 0.06, 0.04, 0.05, 0.30, 0.34, 0.28, 0.31])
    f2 = np.array([0.20, 0.22, 0.19, 0.21, 0.21, 0.20, 0.22, 0.19])
    return pd.DataFrame({0: 1 - f1 - f2, 1: f1, 2: f2}, index=KEYS)


def check_shares():
    mats = {"a": pd.DataFrame({"0": [3.0, 1.0], "1": [1.0, 3.0]}, index=["g1", "g2"]),
            "b": pd.DataFrame({"0": [8.0, 0.0]}, index=["g1", "g2"])}
    W, tot = S.share_matrix(mats, 3)
    assert list(W.columns) == [0, 1, 2] and W.loc["a"].tolist() == [0.5, 0.5, 0.0]
    assert W.loc["b"].tolist() == [1.0, 0.0, 0.0] and tot.to_dict() == {"a": 8.0, "b": 8.0}
    assert S.contrasts(["a", "b"]) == [("a", "b")]
    assert S.contrasts(["a", "b", "c"])[3:] == [("rest", "a"), ("rest", "b"), ("rest", "c")]
    assert S.min_design_p(1, 1) == 1.0 and np.isclose(S.min_design_p(4, 4), 2 / 70)
    assert S.unreplicated(["a", "b"], {"a": 1, "b": 1}) == [("a", "b")]
    assert S.unreplicated(["a", "b"], {"a": 2, "b": 1}) == []
    assert np.isclose(S.log2_fold(0.1, 0.2), math.log2((0.2 + 1e-5) / (0.1 + 1e-5)))


def check_abundance():
    W = toy_shares()
    tab = S.abundance_shift(W, GROUPS, ["ctl", "dis"], {0: "zero", 1: "one"}, n_perm=2000, seed=0)
    assert list(tab.columns) == ["K", "name", "contrast", "group_a", "group_b", "n_a", "n_b", "mean_pct_a",
                                 "mean_pct_b", "median_pct_a", "median_pct_b", "log2fc", "min_p_design", "p", "q",
                                 "test", "pattern"], list(tab.columns)
    r = tab.set_index("K")
    assert set(tab.contrast) == {"ctl_vs_dis"} and (tab.n_a == 4).all() and (tab.n_b == 4).all()
    assert r.loc[1, "log2fc"] > 2 and r.loc[0, "log2fc"] < 0 and abs(r.loc[2, "log2fc"]) < 0.1
    assert np.isclose(r.loc[1, "median_pct_a"], 5.0) and np.isclose(r.loc[1, "median_pct_b"], 30.5)
    assert r.loc[1, "p"] < 0.05 and r.loc[2, "p"] > 0.3 and np.isclose(r.loc[1, "min_p_design"], 2 / 70)
    assert np.allclose(tab["q"], T.bh(tab["p"].to_numpy())), "q is Benjamini-Hochberg over the factors"
    assert r.loc[1, "p"] == T.perm_ranksum(W[1].to_numpy(), np.array(["A"] * 4 + ["B"] * 4), n_perm=2000, seed=0)
    assert r.loc[1, "pattern"] == "up" and r.loc[2, "pattern"] == "flat" and r.loc[1, "name"] == "one"
    assert r.loc[0, "pattern"] == "flat", "factor 0 falls by less than two-fold"
    assert set(tab.test) == {"samples"}
    # no test: fold changes and flags
    d = S.abundance_shift(W, GROUPS, ["ctl", "dis"], descriptive=True).set_index("K")
    assert d["p"].isna().all() and d["q"].isna().all() and set(d.pattern) == {"not tested"}
    assert bool(d.loc[1, "flagged"]) and not bool(d.loc[2, "flagged"]) and "min_p_design" not in d.columns
    # three groups: every pair, each group against the rest, and a graded pattern
    g3 = ["a", "a", "a", "b", "b", "c", "c", "c"]
    W3 = W.copy()
    W3[1] = [0.02, 0.02, 0.03, 0.10, 0.11, 0.40, 0.42, 0.41]
    t3 = S.abundance_shift(W3, g3, ["a", "b", "c"], n_perm=3000, seed=0, q_max=0.5)
    assert list(dict.fromkeys(t3.contrast)) == ["a_vs_b", "a_vs_c", "b_vs_c", "rest_vs_a", "rest_vs_b", "rest_vs_c"]
    assert t3[t3.K == 1].pattern.iloc[0] == "up-graded"
    s = S.summarize(tab, None, ["ctl", "dis"], {"ctl": 4, "dis": 4})
    assert s["n_per_group"] == {"ctl": 4, "dis": 4} and s["contrasts"]["ctl_vs_dis"]["up"] == 1
    assert s["contrasts"]["ctl_vs_dis"]["down"] == 0 and s["patterns"] == {"flat": 2, "up": 1}
    return W, tab


def check_pairs_and_replicates(W):
    pairs = S.find_pairs(KEYS, GROUPS, ["p1", "p2", "", "unknown-3", "p1", "p2", "p9", None], ["ctl", "dis"])
    assert pairs == {"p1": ("s1", "s5"), "p2": ("s2", "s6")}
    gmap = dict(zip(KEYS, GROUPS))
    pt = S.paired_folds(W, gmap, pairs, {1: "one"})
    assert len(pt) == 6 and np.isclose(pt[(pt.K == 1) & (pt.pair == "p1")].log2fc.iloc[0],
                                       S.log2_fold(0.05, 0.30))
    tab = S.add_pair_summary(S.abundance_shift(W, GROUPS, ["ctl", "dis"], n_perm=200), pt)
    assert (tab.n_pairs == 2).all() and tab.pair_log2fc_median.notna().all()
    long = S.shares_long(W, KEYS, gmap, ["ctl", "dis"], {1: "one"}, pd.Series(1000.0, index=KEYS),
                         units=dict(zip(KEYS, "aabbccdd")), pairs={"s1": "p1"})
    assert list(long.columns) == ["sample", "group", "group_rank", "K", "name", "share_pct", "total", "unit", "pair"]
    assert len(long) == 24 and long[long["sample"] == "s5"].group_rank.iloc[0] == 1
    assert long[long["sample"] == "s2"].pair.iloc[0] == "" and np.isclose(long.share_pct.iloc[1], 5.0)
    # replicates: the share of factor 1 follows the unit, factor 2 does not
    units = ["d1", "d1", "d2", "d2", "d3", "d3", "d4", "d4"]
    Wr = W.copy()
    Wr[1] = [0.05, 0.051, 0.10, 0.102, 0.20, 0.204, 0.40, 0.41]
    Wr[2] = [0.0002] * 8
    rep = S.replicate_table(Wr, units, n_perm=500, seed=0).set_index("K")
    assert rep.loc[1, "replicate_pattern"] == "unit-consistent" and rep.loc[1, "icc_unit"] > 0.95
    assert rep.loc[2, "replicate_pattern"] == "too rare" and np.isnan(rep.loc[2, "icc_unit"])
    assert rep.loc[1, "top_sample"] == "s8" and "pct_s1" in rep.columns
    cov = S.covariate_logit(Wr, [1])
    assert np.isclose(cov[0], math.log(0.05 / 0.95))


def check_profiles():
    C = S.bulk_matrix({"x": pd.Series({"A": 90.0, "B": 10.0}), "y": pd.Series({"A": 10.0, "C": 90.0}),
                       "z": pd.Series({"A": 50.0, "B": 25.0, "C": 25.0})})
    assert list(C.columns) == ["A", "B", "C"] and C.loc["x", "C"] == 0.0
    assert np.isclose(S.per10k(C).loc["x", "A"], 9000.0)
    assert S.match_genes(["Epcam", "Xist"], ["EPCAM", "nope", "xist"]) == (["Epcam", "Xist"], ["nope"])
    mk = S.markers_table(C, ["A"])
    assert mk.gene.tolist() == ["total_M", "A"] and np.isclose(mk.loc[0, "x"], 1e-4)
    enr = S.enriched_table(C, top=1, min_per10k=2.0)
    assert enr.gene.tolist() == ["A", "C", "B"] and enr["rank"].tolist() == [1, 1, 1]
    sim, centred = S.similarity(C)
    assert centred and np.allclose(np.diag(sim), 1.0) and np.allclose(sim, sim.T) and sim.loc["x", "y"] < 0
    assert not S.similarity(C.loc[["x", "y"]])[1], "two Samples: the plain profiles are compared"
    raw = {"m": {"XIST": 1.0, "RPS4Y1": 50.0, "G": 1e6}, "f": {"XIST": 80.0, "RPS4Y1": 0.0, "G": 1e6},
           "q": {"XIST": 5.0, "RPS4Y1": 2.0, "G": 1e6}}
    sex = S.sex_table_raw(raw).set_index("sample")
    assert sex.sex_call.to_dict() == {"m": "male", "f": "female", "q": "ambiguous (low Y)"}
    assert S.sex_table_raw({"a": {"G": 5.0}}).sex_call.iloc[0] == "unknown (no Y gene in panel)"
    assert S.pooled_raw({"a": {"G": 1.0}, "b": {"G": 1.0}}) and not S.pooled_raw(raw)
    Cp = pd.DataFrame({"RPS4Y1": [50.0, 1.0], "G": [1e6, 1e6]}, index=["m", "f"])
    assert S.sex_table_pseudobulk(Cp).sex_call.str.startswith("not called").all()
    assert S.sex_table_pseudobulk(Cp, y_relative=0.3).sex_call.tolist() == ["male", "female"]
    W = pd.DataFrame({0: [0.7, 0.1, 0.5], 1: [0.3, 0.9, 0.5]}, index=["x", "y", "z"])
    ov = S.sample_overview(W, pd.Series({"x": 2e6, "y": 1e6, "z": 3e6}), sim, {0: "zero"}, top=1)
    assert ov.top_factors.tolist() == ["0 zero (70.0%)", "1 (90.0%)", "0 zero (50.0%)"]
    assert ov.total_M.tolist() == [2.0, 1.0, 3.0] and set(ov.most_similar) <= {"x", "y", "z"}
    assert (ov.most_similar != ov["sample"]).all()


def check_figure(W, tab):
    import matplotlib
    matplotlib.use("Agg")
    from cartoagent_lite import figstyle as fs
    gmap = dict(zip(KEYS, GROUPS))
    shares = S.shares_long(W, KEYS, gmap, ["ctl", "dis"], {1: "one"}, pd.Series(1.0, index=KEYS))
    assert S.group_order(shares) == ["ctl", "dis"]
    assert S.pick_contrast(tab, ["ctl", "dis"]) == "ctl_vs_dis" and S.pick_contrast(None, ["a"]) is None
    try:
        S.pick_contrast(tab, ["ctl", "dis"], "x_vs_y")
    except ValueError as e:
        assert "contrast x_vs_y not in the table" in str(e)
    else:
        raise AssertionError("an unknown contrast must stop")
    assert S.pick_factors(tab, shares, "ctl_vs_dis", top=2)[0] == 1, "the smallest q first"
    assert S.pick_factors(tab, shares, "ctl_vs_dis", [2, 0]) == [2, 0]
    assert S.pick_factors(None, shares, None, top=2) == [0, 1]
    assert S.stat_text(tab, "ctl_vs_dis", 1).startswith("log2FC +2.") and ", q " in S.stat_text(tab, "ctl_vs_dis", 1)
    d = S.abundance_shift(W, GROUPS, ["ctl", "dis"], descriptive=True)
    assert S.stat_text(d, "ctl_vs_dis", 1).endswith("(flagged), no test")
    assert S.pick_factors(d, shares, "ctl_vs_dis", top=1) == [1], "with no test: the flagged factors first"
    fs.style(6.5)
    fig = S.draw_strips(shares, [1, 2], ["ctl", "dis"], {1: "1:one", 2: "2"})
    texts = [t.get_text() for ax in fig.axes for t in ax.texts] + [t.get_text() for t in fig.texts]
    assert texts == [], f"no caption and no statistics in the plain figure: {texts}"
    assert len(fig.axes) == 2 and fig.axes[0].get_title(loc="left") == "1:one"
    assert [t.get_text() for t in fig.axes[0].get_xticklabels()] == ["ctl\n(n=4)", "dis\n(n=4)"]
    assert sum(len(c.get_offsets()) for c in fig.axes[0].collections) == 8, "one dot per Sample"
    paths = fs.save_figure(fig, os.path.join(TMP, "strips"))
    assert all(os.path.getsize(p) > 1000 for p in paths)
    fig2 = S.draw_strips(shares, [1], ["ctl", "dis"], {1: "1"}, {1: "log2FC +2.61, q 0.03"}, log_y=True)
    assert [t.get_text() for t in fig2.axes[0].texts] == ["log2FC +2.61, q 0.03"]
    fs.save_figure(fig2, os.path.join(TMP, "strips2"))
    cap = S.strip_caption(["ctl", "dis"], "ctl_vs_dis", tab, shares, [1, 2], "samples", "condition")
    assert "one dot per Sample" in cap and "ctl (n = 4), dis (n = 4)" in cap and "by condition" in cap
    assert "dis over ctl" in cap and "Factors shown: 1, 2." in cap


def check_sheet():
    samples = [{"key": "a", "id": "toy-a"}, {"key": "b", "id": "toy-b"}, {"key": "c", "id": "toy-c"}]
    p = os.path.join(TMP, "sheet.tsv")
    with open(p, "w") as fh:
        fh.write("sample\tcondition\tdonor\tbasis\ntoy-b\tdis\tTODO\tread from the title\na\tctl\td1\t\n"
                 "m-c\t?\td2\t\n")
    sh = S.read_sheet(p, samples, "m")
    assert list(sh) == ["a", "b", "c"], "in the order of the Dataset, whatever the file's order"
    assert sh["b"] == {"condition": "dis", "basis": "read from the title"} and sh["a"]["donor"] == "d1"
    assert sh["c"] == {"donor": "d2"}, "'?' and TODO count as not given"
    notes = []
    gmap, order, used = S.sheet_groups(sh, "condition", ["a", "b", "c"], note=lambda f, *a: notes.append(f % a))
    assert gmap == {"a": "ctl", "b": "dis"} and order == ["ctl", "dis"] and used == ["a", "b"]
    assert notes == ["no condition in the Sample sheet for c: left out"]
    assert S.sheet_groups(sh, "condition", ["a", "b", "c"], ["dis"])[2] == ["b"]
    for text, words in (("name\tcondition\nx\ty\n", "needs a column named sample"),
                        ("sample\tcondition\nzz\ty\n", "zz, which is not a Sample"),
                        ("sample\tcondition\na\tx\ntoy-a\ty\n", "Sample a more than once")):
        with open(p, "w") as fh:
            fh.write(text)
        try:
            S.read_sheet(p, samples, "m")
        except S.SamplesError as e:
            assert words in str(e), str(e)
        else:
            raise AssertionError(words)
    for field, order_, words in (("donor2", None, "no column donor2"), ("condition", ["ctl", "x"], "--order names x"),
                                 ("condition", ["ctl", "ctl"], "a group twice")):
        try:
            S.sheet_groups(sh, field, ["a", "b", "c"], order_)
        except S.SamplesError as e:
            assert words in str(e), str(e)
        else:
            raise AssertionError(words)


def toy_folder():
    folder = os.path.join(TMP, "toy-multi")
    keys = toy.toy_multi(folder)
    sheet = os.path.join(TMP, "toy-sheet.tsv")
    with open(sheet, "w") as fh:
        fh.write("sample\tcondition\tdonor\tbasis\n")
        for i, k in enumerate(keys):
            fh.write(f"{k}\t{'control' if k.startswith('c') else 'disease'}\tp{i % 3 + 1}\tmade up\n")
    return folder, keys, sheet


def check_open(folder, keys):
    multi = S.open_multi(toy.MULTI_ADDR, folder)
    assert multi.id == "toy-multi" and multi.keys == keys and multi.joint_models() == ["toyR"]
    assert multi.samples[0] == {"key": "c1", "id": "toy-multi-c1",
                                "address": "s3://example-bucket/toy-multi/toy-multi-c1/catalog.yaml"}
    cat = multi.catalog("d2")
    assert cat.address.catalog_id == "toy-multi-d2" and multi.catalog("d2") is cat, "read once"
    assert S.check_joint(multi, "toyR") == "toyR" and S.model_id("toyR-cell") == "toyR"
    counts, link = S.sample_counts(cat, "toyR")
    assert list(counts.columns) == [0, 1, 2, 3] and link.endswith("toy-multi-d2/toyR-pixel-pseudobulk.tsv")
    n, names, nkey, colours = S.model_names(multi, "toyR")
    assert n == 4 and names[0] == "Tubule" and nkey == "alias_ai" and colours[1] == "#ffff00"
    raw = S.raw_panels(multi, keys[:2])
    assert raw["c1"]["RPS4Y1"] == 0.0 and raw["c2"]["RPS4Y1"] == 40.0
    for model, words in (("solo", "fitted on each Sample alone"), ("nope", "has no model nope")):
        try:
            S.check_joint(multi, model)
        except S.SamplesError as e:
            assert words in str(e) and "toyR" in str(e), str(e)
        else:
            raise AssertionError(words)
    # one Sample's own Catalog is refused by the plain loader, and taken when asked for as a Sample
    fetch = bf.folder_fetcher(folder, multi.address.https_folder)
    try:
        bf.load_catalog(multi.samples[0]["address"], fetch)
    except bf.SeveralSamples:
        pass
    else:
        raise AssertionError("a Catalog with models fitted on several Samples must be refused by default")
    assert bf.load_catalog(multi.samples[0]["address"], fetch, sample_of_multi=True).factor_ids() == ["toyR", "solo"]
    # an address given in full, and a single Sample given for the whole Dataset
    full = D.sample_addresses(multi.address, {"samples": {"x": "s3://other/place/x/catalog.yaml", "y": "y-folder"}})
    assert [s["address"] for s in full] == ["s3://other/place/x/catalog.yaml",
                                            "s3://example-bucket/toy-multi/y-folder/catalog.yaml"]
    try:
        S.open_multi("s3://example-bucket/toy-multi/toy-multi-c1/catalog.yaml",
                     os.path.join(folder, "toy-multi-c1"))
    except S.SamplesError as e:
        assert "holds one Sample" in str(e)
    else:
        raise AssertionError("one Sample is not a Multi-sample dataset")


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = S.main(argv)
    return code, out.getvalue(), err.getvalue()


def check_script(folder, keys, sheet):
    out_dir = os.path.join(TMP, "results")
    common = ["--dataset", toy.MULTI_ADDR, "--catalog-dir", folder]
    # a first Sample sheet (no index here: the condition is left empty)
    draft = os.path.join(TMP, "draft.tsv")
    code, out, err = run(["sheet"] + common + ["--out", draft])
    assert code == 0, err
    d = pd.read_csv(draft, sep="\t", keep_default_na=False)
    assert d["sample"].tolist() == keys and set(d.condition) == {""} and "draft" in err
    assert list(d.columns) == ["sample", "condition", "name", "dataset_id", "basis"]
    # abundance
    code, out, err = run(["abundance"] + common + ["--model", "toyR", "--sheet", sheet, "--out-dir", out_dir,
                                                    "--n-perm", "2000"])
    assert code == 0, err
    stem = "toyR.abundance"
    assert sorted(os.listdir(out_dir)) == sorted(f"{stem}.{e}" for e in (
        "tsv", "shares.tsv", "png", "pdf", "caption.md", "settings.txt")), os.listdir(out_dir)
    tab = pd.read_csv(os.path.join(out_dir, f"{stem}.tsv"), sep="\t")
    sh = pd.read_csv(os.path.join(out_dir, f"{stem}.shares.tsv"), sep="\t")
    assert len(tab) == 4 and set(tab.contrast) == {"control_vs_disease"} and len(sh) == 24
    post = pd.read_csv(os.path.join(folder, "toy-multi-d1", "toyR-pixel-pseudobulk.tsv"), sep="\t", index_col=0)
    want = 100 * post["1"].sum() / post.to_numpy().sum()
    assert np.isclose(sh[(sh["sample"] == "d1") & (sh.K == 1)].share_pct.iloc[0], want), "shares from the files"
    r = tab.set_index("K")
    assert r.loc[1, "log2fc"] > 1 and np.isclose(r.loc[1, "min_p_design"], 0.1)
    assert r.loc[1, "pattern"] == "flat", "3 against 3 cannot reach q < 0.05, however large the fold"
    assert r.loc[1, "name"] == "TCell" and abs(r.loc[1, "p"] - 0.1) < 0.03
    settings = open(os.path.join(out_dir, f"{stem}.settings.txt")).read()
    for words in ("groups: column condition; control (n = 3), disease (n = 3)", "2000 shuffles", "seed 0",
                  "Benjamini-Hochberg", "q below 0.05", "at least 1 (--min-log2fc", "the smallest p this design "
                  "can give is 0.1", "draft names", "toy-multi-d3/toyR-pixel-pseudobulk.tsv",
                  "One Sample is one observation", "Samples left out: none"):
        assert words in settings, words
    cap = open(os.path.join(out_dir, f"{stem}.caption.md")).read()
    assert "one dot per Sample" in cap and "are in the table toyR.abundance.tsv" in cap and "draft names" in cap
    assert "this design cannot reach p < 0.05" in out and out.strip().endswith("settings.txt")
    # options: an order, pairs, replicates, statistics in the figure, chosen factors
    code, out, err = run(["abundance"] + common + ["--model", "toyR", "--sheet", sheet, "--out-dir", out_dir,
                                                    "--order", "disease,control", "--pair-by", "donor",
                                                    "--replicates-by", "donor", "--covariate", "0", "--stats",
                                                    "--pairs", "--factors", "1,0", "--name", "opt", "--n-perm",
                                                    "500", "--icc-perm", "200", "--q-max", "0.3"])
    assert code == 0, err
    t2 = pd.read_csv(os.path.join(out_dir, "opt.abundance.tsv"), sep="\t")
    assert set(t2.contrast) == {"disease_vs_control"} and t2[t2.K == 1].log2fc.iloc[0] < -1
    assert t2[t2.K == 1].pattern.iloc[0] == "down", "with a looser q the fold counts"
    assert (t2.n_pairs == 3).all() and "replicate_pattern" in t2.columns
    for e in ("pairs.tsv", "replicates.tsv"):
        assert os.path.isfile(os.path.join(out_dir, f"opt.abundance.{e}")), e
    s2 = open(os.path.join(out_dir, "opt.abundance.settings.txt")).read()
    assert "pairs: column donor" in s2 and "the summed share of factors 0 (--covariate)" in s2
    assert "q below 0.3" in s2 and "chosen on one study" in s2
    assert "Benjamini-Hochberg q" in open(os.path.join(out_dir, "opt.abundance.caption.md")).read()
    # the profile
    code, out, err = run(["profile"] + common + ["--model", "toyR", "--out-dir", out_dir, "--top", "2"])
    assert code == 0, err
    pstem = "toyR.profile"
    for e in ("shares.tsv", "samples.tsv", "similarity.tsv", "markers.tsv", "enriched.tsv", "sex.tsv", "png", "pdf",
              "caption.md", "settings.txt"):
        assert os.path.isfile(os.path.join(out_dir, f"{pstem}.{e}")), e
    wide = pd.read_csv(os.path.join(out_dir, f"{pstem}.shares.tsv"), sep="\t")
    assert wide["sample"].tolist() == keys and list(wide.columns) == ["sample", "0", "1", "2", "3"]
    assert np.allclose(wide[["0", "1", "2", "3"]].sum(axis=1), 100.0) and np.isclose(wide.loc[3, "1"], want)
    ov = pd.read_csv(os.path.join(out_dir, f"{pstem}.samples.tsv"), sep="\t")
    assert list(ov.columns) == ["sample", "total_M", "top_factors", "most_similar", "r_most_similar"]
    assert ov[ov["sample"] == "d1"].most_similar.iloc[0] in ("d2", "d3"), "a disease Sample is most like another"
    sex = pd.read_csv(os.path.join(out_dir, f"{pstem}.sex.tsv"), sep="\t").set_index("sample")
    assert sex.loc["c2", "sex_call"] == "male" and sex.loc["c1", "sex_call"] == "female"
    ps = open(os.path.join(out_dir, f"{pstem}.settings.txt")).read()
    assert "sex check: the raw panel" in ps and "--y-relative not given" in ps and "not facts of the Catalog" in ps
    assert "least like any other Sample" in out
    assert "one bar per Sample" in open(os.path.join(out_dir, f"{pstem}.caption.md")).read()
    code, out, err = run(["profile"] + common + ["--model", "toyR", "--out-dir", out_dir, "--source", "raw",
                                                  "--markers", "G0a,NOPE", "--no-plot", "--name", "raw"])
    assert code == 0, err
    assert "marker genes not found: NOPE" in open(os.path.join(out_dir, "raw.profile.settings.txt")).read()
    assert not os.path.exists(os.path.join(out_dir, "raw.profile.png"))
    # stops: one sentence each
    one = os.path.join(TMP, "one.tsv")
    with open(one, "w") as fh:
        fh.write("sample\tcondition\nc1\tcontrol\nd1\tdisease\n")
    for argv, words in (
            (["abundance"] + common + ["--model", "toyR", "--sheet", one], "one Sample each"),
            (["abundance"] + common + ["--model", "solo", "--sheet", sheet], "fitted on each Sample alone"),
            (["abundance"] + common + ["--model", "toyR", "--sheet", sheet, "--group-by", "stage"], "no column stage"),
            (["abundance"] + common + ["--model", "toyR", "--sheet", sheet, "--covariate", "1"], "--replicates-by"),
            (["abundance"] + common + ["--model", "toyR", "--sheet", sheet, "--factors", "9", "--out-dir",
                                       os.path.join(TMP, "bad")], "factors [9] not in the table"),
            (["profile", "--dataset", "s3://example-bucket/toy-multi/toy-multi-c1/catalog.yaml", "--catalog-dir",
              os.path.join(folder, "toy-multi-c1"), "--model", "toyR"], "holds one Sample")):
        code, out, err = run(argv)
        last = err.strip().splitlines()[-1]
        assert code == 2 and words in last and last.startswith("error: "), (argv, err)
    # 1 against 1 with no test
    code, out, err = run(["abundance"] + common + ["--model", "toyR", "--sheet", one, "--descriptive", "--no-plot",
                                                    "--out-dir", os.path.join(TMP, "desc")])
    assert code == 0 and "flagged" in out and "test: none (--descriptive)" in open(
        os.path.join(TMP, "desc", "toyR.abundance.settings.txt")).read(), err


def main():
    try:
        check_shares()
        print("  ok: shares")
        W, tab = check_abundance()
        print("  ok: abundance")
        check_pairs_and_replicates(W)
        print("  ok: pairs_and_replicates")
        check_profiles()
        print("  ok: profiles")
        check_figure(W, tab)
        print("  ok: figure")
        check_sheet()
        print("  ok: sheet")
        folder, keys, sheet = toy_folder()
        check_open(folder, keys)
        print("  ok: open")
        check_script(folder, keys, sheet)
        print("  ok: script")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_samples.py (8 checks)")


if __name__ == "__main__":
    main()
