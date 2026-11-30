#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (the marker dot plot). Transform: author. Offline.
"""cartoagent_lite.dotplot: the numbers, the gene picking, the script on a synthetic Dataset read through
folder_fetcher (no network), the local and redraw routes, and every stop with its sentence.

Run: python3 tests/test_dotplot.py   (needs numpy, pandas and matplotlib; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import os
import shutil
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

FIX = os.path.join(TESTS_DIR, "fixtures", "dotplot")
TOY = os.path.join(FIX, "toy")
SEVERAL = os.path.join(FIX, "several")
ADDR = "s3://example-bucket/toy/catalog.yaml"
SCRIPT = os.path.join(REPO_ROOT, "cartoagent_lite", "dotplot.py")
# a made-up CartoStore index: a Dataset given by its id is looked up here, never on the network
os.environ["CARTOAGENT_LITE_INDEX"] = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")

if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas", "matplotlib")):
    print("SKIP tests/test_dotplot.py (numpy, pandas or matplotlib not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cartoagent_lite import bookmark_file as bf  # noqa: E402
from cartoagent_lite import dotplot as ld  # noqa: E402

TMP = tempfile.mkdtemp(prefix="dotplot-test-")


def run(argv):
    """(exit code, stdout, stderr) of main(argv)."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = ld.main(argv)
    return code, out.getvalue(), err.getvalue()


def toy(model="toyA", *extra, out=None, catalog_dir=TOY, address=ADDR):
    out = out or tempfile.mkdtemp(dir=TMP)
    return (*run(["--dataset", address, "--catalog-dir", catalog_dir, "--model", model, "--out-dir", out,
                  *extra]), out)


def read(path):
    return pd.read_csv(path, sep="\t", dtype={"label": str})


def stops(argv, words):
    code, _, err = run(argv)
    assert code == 2, (argv, code, err)
    for w in words:
        assert w in err, (w, err)
    return err


# ---------------------------------------------------------------- 1. numbers

def check_numbers():
    pb = pd.DataFrame({0: [90.0, 10.0, 5.0], 1: [10.0, 80.0, 5.0], 2: [0.0, 10.0, 90.0]}, index=["A", "B", "C"])
    rows = [{"K": k, "members": [k]} for k in (0, 1, 2)]
    m = ld.method_metrics(pb, rows, ["A", "B", "C", "Z"], fold={("A", 0): 8.0})
    sums = m[m.gene != "Z"].groupby("gene")["share_within_method"].sum()
    assert np.allclose(sums, 1.0), sums
    a0 = m[(m.gene == "A") & (m.K == 0)].iloc[0]
    assert a0.enrichment_source == ld.SRC_PUNKST and abs(a0.log2_enrichment - 3.0) < 1e-12
    b1 = m[(m.gene == "B") & (m.K == 1)].iloc[0]
    c, cg, nk, n = 80.0, 100.0, 95.0, 300.0
    want = np.log2(((c + 0.5) / (nk + 0.5)) / ((cg - c + 0.5) / (n - nk + 0.5)))
    assert b1.enrichment_source == ld.SRC_RATIO and abs(b1.log2_enrichment - want) < 1e-12
    z = m[m.gene == "Z"]
    assert z.share_within_method.isna().all() and (z.enrichment_source == "").all()
    # the counts per source in the block info
    _, info = ld.block_table("b", "x", pb, [dict(r, label=str(r["K"]), colour="#000000") for r in rows],
                             ["A", "B", "C"], {}, fold={("A", 0): 8.0, ("B", 1): 4.0})
    assert info["punkst_cells"] == 2 and info["ratio_cells"] == 7, info
    # published_de: both layouts give the same columns
    pub = ld.published_de([{"gene": "A", "factor": "0", "Chi2": "1", "pval": "0", "FoldChange": "8",
                            "gene_total": "1", "log10pval": "300"}])
    mk = ld.published_de(pd.DataFrame({"K": [0], "gene": ["A"], "fold_change": [8.0], "log10p": [300.0]}))
    assert list(pub.columns) == ld.DE_COLS and pub.equals(mk), (pub, mk)


# ---------------------------------------------------------------- 2. pick_top

def check_pick_top():
    de = pd.DataFrame({"gene": ["A", "B", "C", "D", "E", "B", "F", "G", "H"],
                       "K": [0, 0, 0, 0, 0, 1, 1, 2, 2],
                       "fold_change": [2.0, 9.0, 5.0, 3.0, 1.6, 9.0, 2.0, 2.0, 2.0],
                       "log10p": [50.0, 50.0, 40.0, 40.0, 99.0, 90.0, 10.0, 5.0, 5.0]})
    blocks, picks = ld.pick_top(de, [2, 1, 0], top=2, genes=["A", "B", "C", "D", "F", "G", "H"])
    # label 0: E is not in the count table; A and B tie on log10p, B has the larger fold change
    assert blocks[0] == ("0", ["B", "A"]), blocks
    # label 1: B was taken by label 0, so only F is left
    assert blocks[1] == ("1", ["F"]), blocks
    # label 2: G and H tie on log10p and fold change: by gene
    assert blocks[2] == ("2", ["G", "H"]), blocks
    assert [p["rank"] for p in picks] == [1, 2, 1, 1, 2]
    assert {"gene", "label", "rank", "fold_change", "log10p"} <= set(picks[0])
    assert ld.pick_top(de, [3], top=2)[0] == []          # a label with no gene is left out
    try:
        ld.pick_top(de, [0], top=0)
        raise AssertionError("top 0 accepted")
    except ld.DotplotError:
        pass


# ---------------------------------------------------------------- 3. end to end

def check_end_to_end():
    code, out, err, d = toy()
    assert code == 0, err
    files = {k: os.path.join(d, f"toyA.dotplot.{k}") for k in ("png", "pdf", "tsv", "genes.tsv", "caption.md")}
    for f in files.values():
        assert os.path.isfile(f), f
    with open(files["png"], "rb") as f:
        png = f.read()
    with open(files["pdf"], "rb") as f:
        assert f.read(5) == b"%PDF-"
    assert png[:8] == b"\x89PNG\r\n\x1a\n" and len(png) > 20000, len(png)
    tab = read(files["tsv"])
    assert list(tab.columns[:len(ld.TIDY_COLS)]) == ld.TIDY_COLS
    assert tab.label.nunique() == 4 and tab.gene.nunique() == 8 and len(tab) == 32
    assert list(dict.fromkeys(tab.label)) == ["0 AlphaCell", "1 BetaCell", "2 GammaCell", "3 DeltaCell"]
    rgb = bf._colors_from_rows(bf._tsv_rows(open(os.path.join(TOY, "toyA-rgb.tsv")).read()), "rgb")
    colours = dict(zip(tab.K, tab.colour))
    assert all(colours[int(k)] == v.lower() for k, v in rgb.items()), (colours, rgb)
    genes = read(files["genes.tsv"])
    assert list(genes.columns) == ["gene", "theme", "label", "rank", "fold_change", "log10p"]
    assert genes.groupby("label").size().tolist() == [2, 2, 2, 2]
    assert list(genes.gene) == ["GA1", "GA2", "GB1", "GB2", "GC1", "GC2", "GD1", "GD2"]
    cap = open(files["caption.md"]).read()
    for words in ("share of the gene's counts", "not a fraction of cells or pixels",
                  "https://example-bucket.s3.amazonaws.com/toy/toyA-model.tsv", "for 8 dots", "for 24 dots",
                  "written by an AI, not reviewed", "(whole Sample)"):
        assert words in cap, words
    assert "read https://example-bucket.s3.amazonaws.com/toy/toyA-bulk-de.tsv" in out
    assert "alias_ai" in err and "not reviewed" in err
    assert "figure: " in out and cap.strip() in out


# ---------------------------------------------------------------- 4. which count table

def check_count_tables():
    code, out, err, d = toy("toyB")
    assert code == 0, err
    cap = open(os.path.join(d, "toyB.dotplot.caption.md")).read()
    assert "the published per-cluster cell counts" in cap and "toyB-pseudobulk.tsv.gz" in cap, cap
    code, out, err, d = toy("toyA", "--table", "post")
    assert code == 0, err
    cap = open(os.path.join(d, "toyA.dotplot.caption.md")).read()
    assert "overlapping pixels count a molecule more than once" in cap and "pixel-pseudobulk" in cap, cap


# ---------------------------------------------------------------- 5. genes, rows, names, label text

def check_options():
    code, out, err, d = toy("toyA", "--genes", "First:GA3,GB3;Second:GC1")
    assert code == 0, err
    tab = read(os.path.join(d, "toyA.dotplot.tsv"))
    assert list(dict.fromkeys(tab.gene)) == ["GA3", "GB3", "GC1"]
    assert list(dict.fromkeys(tab.theme)) == ["First", "Second"]
    g = read(os.path.join(d, "toyA.dotplot.genes.tsv"))
    assert list(g.columns) == ["gene", "theme"], g.columns
    assert "as given" in open(os.path.join(d, "toyA.dotplot.caption.md")).read()

    code, out, err, d = toy("toyA", "--rows", "0,2,others")
    assert code == 0, err
    tab = read(os.path.join(d, "toyA.dotplot.tsv"))
    assert list(dict.fromkeys(tab.label)) == ["0 AlphaCell", "2 GammaCell", "All other labels"]
    sums = tab.groupby("gene").share_within_method.sum()
    assert np.allclose(sums, 1.0, atol=1e-5), sums
    assert "one row for all the others" in open(os.path.join(d, "toyA.dotplot.caption.md")).read()

    code, out, err, d = toy("toyA", "--names", "none")
    assert code == 0, err
    tab = read(os.path.join(d, "toyA.dotplot.tsv"))
    assert list(dict.fromkeys(tab.label)) == ["0", "1", "2", "3"], tab.label.unique()
    assert "AI" not in open(os.path.join(d, "toyA.dotplot.caption.md")).read()

    code, out, err, d = toy("toyA", "--label-mode", "K:name")
    assert code == 0, err
    tab = read(os.path.join(d, "toyA.dotplot.tsv"))
    assert tab.label.iloc[0] == "0:AlphaCell"
    # a program model id gets 'All other programs'
    assert ld.others_name("t12-f48") == "All other programs" and ld.others_name("toyA") == "All other labels"

    code, out, err, d = toy("toyA", "--genes", "GA1,NOPE")
    assert code == 0, err
    assert "NOPE" in err and "left out" in open(os.path.join(d, "toyA.dotplot.caption.md")).read()


# ---------------------------------------------------------------- 6. local tables

def check_local_route():
    code, _, err, d = toy()
    assert code == 0, err
    loc = tempfile.mkdtemp(dir=TMP)
    code, out, err = run(["--counts", os.path.join(TOY, "toyA-model.tsv"),
                          "--markers", os.path.join(TOY, "toyA-bulk-de.tsv"),
                          "--names", os.path.join(TOY, "toyA-alias-ai.tsv"),
                          "--colors", os.path.join(TOY, "toyA-rgb.tsv"), "--model", "toyA", "--out-dir", loc])
    assert code == 0, err
    with open(os.path.join(d, "toyA.dotplot.tsv"), "rb") as f1, open(os.path.join(loc, "toyA.dotplot.tsv"), "rb") as f2:
        assert f1.read() == f2.read(), "the local route gives another table"
    code, out, err = run(["--counts", os.path.join(TOY, "toyA-model.tsv"), "--out-dir", loc])
    assert code == 2 and "publishes no marker table" in err, err


# ---------------------------------------------------------------- 7. redraw

def check_tidy():
    code, out, err, d = toy()
    assert code == 0, err
    table = os.path.join(d, "toyA.dotplot.tsv")
    sizes, pngs = [], []
    for i, cell in enumerate(("2.9", "3.2", "3.2")):
        o = os.path.join(d, f"redraw{i}")
        code, out, err = run(["--tidy", table, "--cell-mm", cell, "--out-dir", o])
        assert code == 0, err
        line = [x for x in out.splitlines() if x.startswith("figure: ")][0]
        sizes.append(float(line.split()[1]))
        assert sorted(os.listdir(o)) == ["toyA.dotplot.pdf", "toyA.dotplot.png"], os.listdir(o)
        with open(os.path.join(o, "toyA.dotplot.png"), "rb") as f:
            pngs.append(f.read())
    assert sizes[1] > sizes[0], sizes
    assert pngs[1] == pngs[2], "two redraws of one table differ"
    with open(os.path.join(d, "toyA.dotplot.png"), "rb") as f:
        assert f.read() == pngs[0], "a redraw at the same size differs from the first drawing"
    code, out, err = run(["--tidy", table, "--genes", "GD1,GA1", "--out-dir", os.path.join(d, "r")])
    assert code == 0, err


# ---------------------------------------------------------------- 8. stops

def check_stops():
    out = tempfile.mkdtemp(dir=TMP)
    base = ["--dataset", ADDR, "--catalog-dir", TOY, "--out-dir", out]
    stops(base + ["--model", "toyZ"], ["The Catalog has no factor layer 'toyZ'; it has: toyA, toyB, toyC."])
    stops(base, ["Give the model with --model; this Dataset has: toyA, toyB, toyC."])
    stops(base + ["--model", "toyC"], ["Model toyC publishes no gene-by-label count table (no `model` or `post` "
                                       "entry in the Catalog)"])
    stops(["--dataset", "s3://example-bucket/several/catalog.yaml", "--catalog-dir", SEVERAL, "--model", "toyA",
           "--out-dir", out], ["This Catalog holds several Samples; give the address of one Sample's catalog.yaml."])
    named = os.path.join(out, "named.tsv")
    with open(named, "w") as f:
        f.write("Feature\tA\tB\tC\nG1\t1\t2\t3\nG2\t4\t5\t6\n")
    stops(["--counts", named, "--genes", "G1", "--out-dir", out],
          ["has no label columns named 0, 1, 2, ...; found: Feature, A, B, C."])
    stops(["--dataset", "not-an-address", "--model", "x"],
          ["'not-an-address' is not a Catalog address, a name in data/catalogs.json or a CartoStore id."])
    stops(["--dataset", "gs://bucket/x/catalog.yaml", "--model", "x"], ["is not an s3:// address"])
    stops(["--dataset", "toy-multi", "--model", "x"],
          ["toy-multi holds the Samples a, b: give one of the ids toy-multi-a, toy-multi-b."])
    stops(base + ["--model", "toyA", "--counts", named], ["exactly one of"])

    def offline(timeout=60, urlopen=None):
        def fetch(url, start=None, length=None):
            raise bf.FetchError(f"{url} could not be read (no network here).", url=url)
        return fetch
    keep = bf.http_fetcher
    bf.http_fetcher = offline
    try:
        stops(["--dataset", ADDR, "--model", "toyA", "--out-dir", out],
              ["The Dataset could not be read: https://example-bucket.s3.amazonaws.com/toy/catalog.yaml did not "
               "answer (no network here).", "must allow example-bucket.s3.amazonaws.com."])
    finally:
        bf.http_fetcher = keep
    # a missing file of the Dataset (folder copy without the DE table)
    part = tempfile.mkdtemp(dir=TMP)
    for f in os.listdir(TOY):
        if f != "toyA-bulk-de.tsv":
            shutil.copyfile(os.path.join(TOY, f), os.path.join(part, f))
    stops(["--dataset", ADDR, "--catalog-dir", part, "--model", "toyA", "--out-dir", out],
          ["toyA-bulk-de.tsv did not answer (HTTP 404)"])
    # the missing-package sentence, as a script and imported
    code = ("import importlib.util, runpy, sys\n"
            "real = importlib.util.find_spec\n"
            "importlib.util.find_spec = lambda n, *a: None if n == 'pandas' else real(n, *a)\n"
            f"sys.argv = ['dotplot.py', '--help']\nrunpy.run_path({SCRIPT!r}, run_name='__main__')\n")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 2, (r.returncode, r.stderr)
    assert ("error: The dot plot needs the Python packages numpy, pandas and matplotlib, and pandas cannot be "
            "imported here. Install them with: python3 -m pip install numpy pandas matplotlib") in r.stderr, r.stderr
    keep = importlib.util.find_spec
    importlib.util.find_spec = lambda n, *a: None if n == "matplotlib" else keep(n, *a)
    try:
        assert ld.missing_packages() == ["matplotlib"]
    finally:
        importlib.util.find_spec = keep


# ---------------------------------------------------------------- 9. the same inputs give the same files

def check_repeatable():
    _, _, _, a = toy()
    _, _, _, b = toy()
    for ext in ("png", "tsv", "genes.tsv", "caption.md"):
        with open(os.path.join(a, f"toyA.dotplot.{ext}"), "rb") as f1, \
                open(os.path.join(b, f"toyA.dotplot.{ext}"), "rb") as f2:
            assert f1.read() == f2.read(), ext


# ---------------------------------------------------------------- 10. inside ROIs (--rois), punkst replaced by a stand-in

def _rois_setup():
    sys.path.insert(0, TESTS_DIR)
    import regions_toy as rtoy
    from cartoagent_lite import regions as R
    d = tempfile.mkdtemp(dir=TMP)
    os.environ["FAKE_PUNKST_SOURCE"] = rtoy.write_molecules(os.path.join(d, "molecules.tsv"))
    punkst = rtoy.stand_in(d)
    files = []
    for title, (x0, y0, x1, y1) in (("hot_01", (60, 60, 160, 160)), ("hot_02", (250, 160, 330, 240))):
        ring = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]], float)
        files.append(str(R.write_roi(os.path.join(d, f"hot.{title}.geojson"), [ring], title)))
    base = ["--dataset", rtoy.ADDR, "--catalog-dir", rtoy.TOY, "--model", "toyR", "--punkst", punkst,
            "--work", os.path.join(d, "work")]
    return d, base, files


def check_rois():
    d, base, files = _rois_setup()
    out = os.path.join(d, "out")
    code, so, err = run(base + ["--rois", *files, "--out-dir", out])
    assert code == 0, err
    for ext in ("dotplot.png", "dotplot.pdf", "dotplot.tsv", "dotplot.genes.tsv", "dotplot.caption.md", "counts.tsv"):
        assert os.path.isfile(os.path.join(out, f"toyR.hot.{ext}")), ext
    cap = open(os.path.join(out, "toyR.hot.dotplot.caption.md")).read()
    for words in ("the molecules inside 2 regions (hot.hot_01.geojson, hot.hot_02.geojson), pooled into one block",
                  "labels that hold at least 2% of the molecules inside the regions, largest first,",
                  "draft names", "in the order of the rows", "the share of the gene's molecules inside the regions",
                  "punkst de-chisq (one against the rest) on the regions' own count table",
                  "toyR.hot.counts.tsv"):
        assert words in cap, (words, cap)
    tab = read(os.path.join(out, "toyR.hot.dotplot.tsv"))
    assert list(dict.fromkeys(tab["block"])) == ["2 regions, pooled"]
    labels = list(dict.fromkeys(tab["label"]))
    assert labels == ["1 TCell", "3 BCell", "0 Tubule", "2 Vessel"], labels   # largest first; all 4 hold >= 2%
    assert set(tab["enrichment_source"]) <= {ld.SRC_PUNKST, ld.SRC_RATIO} and (tab["enrichment_source"] ==
                                                                            ld.SRC_PUNKST).any()
    genes = read(os.path.join(out, "toyR.hot.dotplot.genes.tsv"))
    assert list(genes["label"])[:2] == ["1", "1"], genes                                 # genes follow the rows
    counts = pd.read_csv(os.path.join(out, "toyR.hot.counts.tsv"), sep="\t")
    assert list(counts.columns) == ["gene", "0", "1", "2", "3"] and {"G1a", "G3a"} <= set(counts["gene"])
    assert "rows (labels holding at least 0.02 of the regions' molecules): 1 TCell" in so, so
    # one block per region, chosen rows, and a share that keeps fewer labels
    out2 = os.path.join(d, "each")
    code, so, err = run(base + ["--rois", *files, "--each", "--rows", "1,3,others", "--out-dir", out2,
                                "--name", "each"])
    assert code == 0, err
    tab = read(os.path.join(out2, "each.dotplot.tsv"))
    assert list(dict.fromkeys(tab["block"])) == ["hot_01", "hot_02"]
    assert list(dict.fromkeys(tab["label"])) == ["1 TCell", "3 BCell", "All other labels"]
    assert os.path.isfile(os.path.join(out2, "each.hot_01.counts.tsv"))
    assert "one block per region" in open(os.path.join(out2, "each.dotplot.caption.md")).read()
    code, so, err = run(base + ["--rois", *files, "--min-share", "0.3", "--out-dir", os.path.join(d, "s")])
    assert code == 0 and "rows (labels holding at least 0.3" in so, err
    shown = list(dict.fromkeys(read(os.path.join(d, "s", "toyR.hot.dotplot.tsv"))["label"]))
    assert shown[-1] == "All other labels" and len(shown) < 5, shown
    # no marker test result: every dot takes the ratio of rates, with a note
    os.environ["FAKE_DECHISQ_EMPTY"] = "1"
    try:
        code, so, err = run(base + ["--rois", files[0], "--out-dir", os.path.join(d, "e")])
    finally:
        del os.environ["FAKE_DECHISQ_EMPTY"]
    assert code == 0 and "no gene passed the marker test" in err, err
    assert "for 0 dots" in open(os.path.join(d, "e", "toyR.hot.dotplot.caption.md")).read()
    # stops
    stops(["--rois", files[0], "--counts", "x.tsv"], ["--rois needs the Dataset"])
    stops(base + ["--rois", os.path.join(d, "missing.geojson")], ["ROI file", "was not found"])
    stops(base + ["--rois", files[0], "--min-share", "2"], ["--min-share is a share between 0 and 1"])
    stops(toy_args() + ["--each"], ["--each goes with --rois"])


def toy_args():
    return ["--dataset", ADDR, "--catalog-dir", TOY, "--model", "toyA", "--out-dir", tempfile.mkdtemp(dir=TMP)]


def check_scope_words():
    tab = pd.DataFrame({"block": "b", "label": ["1 A", "2 B"], "colour": "#ff0000", "gene": "G", "theme": "",
                        "share_within_method": [0.7, 0.3], "log2_enrichment": [1.0, -1.0]})
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for words, want in ((None, "(within method)"), (ld.SCOPE_ROIS, "(inside the regions)")):
        fig, _ = ld.plot_dotplot(tab, scope_words=words)
        texts = [t.get_text() for t in fig.findobj(matplotlib.text.Text)]
        assert any(want in t for t in texts) and sum("within method" in t for t in texts) == (2 if not words else 0)
        plt.close(fig)


def check_dataset_id():
    """A CartoStore id in place of the address: one line says what it became, and the files are the same."""
    code, so, err, by_id = toy(address="toy-dotplot")
    assert code == 0 and so.startswith(f"dataset toy-dotplot = {ADDR}\n"), (so, err)
    code, so2, _, by_addr = toy()
    assert code == 0 and not so2.startswith("dataset ")
    names = sorted(os.listdir(by_addr))
    assert names == sorted(os.listdir(by_id)) and any(n.endswith(".tsv") for n in names)
    for n in names:
        if n.endswith((".tsv", ".txt")):
            with open(os.path.join(by_id, n), "rb") as a, open(os.path.join(by_addr, n), "rb") as b:
                assert a.read() == b.read(), n


CHECKS = [check_numbers, check_pick_top, check_end_to_end, check_count_tables, check_options, check_local_route,
          check_tidy, check_stops, check_repeatable, check_rois, check_scope_words, check_dataset_id]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_dotplot.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
