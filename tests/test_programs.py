#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (programs.py). Transform: author. Offline: the toy Catalog of
#   the region tests.
"""cartoagent_lite.programs: the tidy table of a published marker table, the table of every label, and the script.

Run: python3 tests/test_programs.py   (needs numpy and pandas; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)
os.environ["CARTOAGENT_LITE_INDEX"] = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")

if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas")):
    print("SKIP tests/test_programs.py (numpy or pandas not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import programs as PG  # noqa: E402
from cartoagent_lite import region_de as rde  # noqa: E402

TMP = tempfile.mkdtemp(prefix="programs-test-")


def published():
    return pd.DataFrame({"gene": ["A", "B", "C", "D", "E"], "factor": ["0", "0", "0", "1", "1"],
                         "Chi2": [50.0, 90.0, 10.0, 70.0, 5.0], "pval": [1e-9, 1e-20, 1e-4, 1e-12, 0.01],
                         "FoldChange": [8.0, 3.0, 1.2, 4.0, 9.0], "gene_total": [100.0, 200.0, 300.0, 400.0, 50.0],
                         "log10pval": [9.0, 20.0, 4.0, 12.0, 2.0]})


def check_tidy():
    said = []
    t = PG.tidy_published(published(), "m", {0: "zero"}, note=lambda fmt, *a: said.append(fmt % a))
    assert list(t.columns) == rde.MARKER_COLS + ["frac_in_K"]
    assert t["gene"].tolist() == ["B", "A", "D"], "C fails the fold change, E the p-value; ranked by p-value"
    assert t["rank"].tolist() == [1, 2, 1] and t["name"].tolist() == ["zero", "zero", "1"]
    assert t["count"].isna().all() and t["frac_in_K"].isna().all() and any("3 of 5 rows pass" in s for s in said)
    fc = PG.tidy_published(published(), "m", {}, rank_by="fc", top=1, min_fc=1.0, max_pval=0.05)
    assert fc["gene"].tolist() == ["A", "E"]
    assert PG.tidy_published(published(), "m", {}, factors=[1])["K"].tolist() == [1]
    try:
        PG.tidy_published(published().drop(columns=["Chi2"]), "m", {})
    except PG.ProgramsError as e:
        assert "Chi2" in str(e)
    else:
        raise AssertionError("a table without Chi2 must stop")


def check_labels():
    counts = pd.DataFrame({0: [60.0, 20.0], 1: [20.0, 0.0], 2: [0.0, 0.0]}, index=["A", "D"])
    t = PG.tidy_published(published(), "m", {0: "zero"})
    lab = PG.label_table(t, counts, {0: "zero"}, 3, top=1)
    assert lab["share"].tolist() == [0.8, 0.2, 0.0] and lab["n_markers"].tolist() == [2, 1, 0]
    assert lab["top_genes"].tolist() == ["B (3)", "D (4)", ""] and lab["name"].tolist() == ["zero", "1", "2"]
    sh = PG.gene_shares(counts)
    assert sh.at["A", 0] == 0.75 and sh.at["D", 1] == 0.0


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = PG.main(argv)
    return code, out.getvalue(), err.getvalue()


def stops(argv, words):
    code, _out, err = run(argv)
    lines = [ln for ln in err.splitlines() if ln.startswith("error: ")]
    assert code == 2 and len(lines) == 1 and words in lines[0], (code, err)


def check_script():
    out_dir = os.path.join(TMP, "results")
    common = ["--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--model", "toyR", "--out-dir", out_dir]
    code, out, err = run(common + ["--labels", "1"])
    assert code == 0, err
    assert sorted(os.listdir(out_dir)) == ["toyR.labels.tsv", "toyR.markers.tsv", "toyR.programs.settings.txt"]
    lab = pd.read_csv(os.path.join(out_dir, "toyR.labels.tsv"), sep="\t")
    model = pd.read_csv(os.path.join(toy.TOY, "toyR-model.tsv"), sep="\t", index_col=0)
    assert lab["K"].tolist() == [0, 1, 2, 3] and lab["name"].tolist() == ["Tubule", "TCell", "Vessel", "BCell"]
    assert np.allclose(lab["share"], model.sum(axis=0).to_numpy() / model.to_numpy().sum(), atol=1e-5)
    assert lab["top_genes"].iloc[0].startswith("G0a (20)")
    mk = pd.read_csv(os.path.join(out_dir, "toyR.markers.tsv"), sep="\t")
    assert set(mk["K"]) == {1} and mk["gene"].iloc[0] == "G1a" and mk["rank"].tolist() == list(range(1, len(mk) + 1))
    assert np.isclose(mk["share_of_gene"].iloc[0], 300.0 / model.loc["G1a"].sum(), atol=1e-5)
    settings = open(os.path.join(out_dir, "toyR.programs.settings.txt")).read()
    for words in ("toyR-bulk-de.tsv", "draft names", "min_fc: 1.5", "max_pval: 0.001", "labels of the marker table: 1"):
        assert words in settings, words
    assert "TCell" in out and "Tubule" not in out and "drafts written by an AI" in out
    stops(common + ["--labels", "8"], "outside 0 to 3")
    stops(common + ["--top", "0"], "--top must be 1 or more")
    folder = os.path.join(TMP, "node")
    shutil.copytree(toy.TOY, folder)
    cat = open(os.path.join(folder, "catalog.yaml")).read().replace("    de: toyR-bulk-de.tsv\n", "")
    open(os.path.join(folder, "catalog.yaml"), "w").write(cat)
    stops(["--dataset", toy.ADDR, "--catalog-dir", folder, "--model", "toyR", "--out-dir", out_dir],
          "publishes no marker table")


def main():
    try:
        for fn in (check_tidy, check_labels, check_script):
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
        assert "scipy" not in sys.modules
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_programs.py (3 checks)")


if __name__ == "__main__":
    main()
