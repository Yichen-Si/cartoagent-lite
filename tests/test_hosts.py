#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (hosts.py). Transform: author. Offline: made-up hexagon
#   probabilities, and the toy Catalog of the region tests with a hexagon file written by tests/pmtiles_toy.py.
"""cartoagent_lite.hosts: where a factor's signal sits, compartment means, the factors that carry a gene, and the
script on a toy Dataset.

Run: python3 tests/test_hosts.py   (needs numpy and pandas; prints SKIP without them)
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
    print("SKIP tests/test_hosts.py (numpy or pandas not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import pmtiles_toy as tiles  # noqa: E402
import regions_toy as toy  # noqa: E402
from cartoagent_lite import hosts as H  # noqa: E402

TMP = tempfile.mkdtemp(prefix="hosts-test-")
Z, TX, TY = 18, 131072, 131071       # the tile that covers x 0..152.9 µm, y 0..152.9 µm


def matrix():
    """40 hexagons, 3 factors: factor 2 is weak everywhere and sits mostly where factor 0 leads."""
    P = np.zeros((40, 3))
    P[:10] = [0.7, 0.1, 0.2]        # led by 0, much of 2
    P[10:] = [0.05, 0.9, 0.05]      # led by 1, little of 2
    return P


def check_hosts():
    P = matrix()
    assert H.lead_excluding(P, 0).tolist() == [2] * 10 + [1] * 30, "the factor itself never leads"
    s, t = H.signal_hosts(P, 2)
    assert s["n_hex"] == 40 and np.isclose(s["mass"], 3.5) and np.isclose(s["share"], 3.5 / 40)
    r = t.set_index("lead")
    assert t["lead"].tolist() == [0, 1] and t["rank"].tolist() == [1, 2]
    assert np.isclose(r.loc[0, "fraction"], 2.0 / 3.5) and np.isclose(r.loc[0, "hex_fraction"], 0.25)
    assert np.isclose(r.loc[0, "enrichment"], (2.0 / 3.5) / 0.25) and r.loc[1, "lead_hexes"] == 30
    assert len(H.signal_hosts(np.zeros((0, 3)), 1)[1]) == 0
    for bad, words in ((lambda: H.signal_hosts(P, 3), "outside 0..2"),
                       (lambda: H.parse_groups(["a"], 3), "NAME=K,K"),
                       (lambda: H.parse_groups(["other=1"], 3), "unique"),
                       (lambda: H.parse_groups(["a=7"], 3), "outside 0..2")):
        try:
            bad()
        except H.HostsError as e:
            assert words in str(e), (words, str(e))
        else:
            raise AssertionError(words)


def check_compartments():
    P = matrix()
    groups = H.parse_groups(["zero=0", "again=0,1"], 3)
    c = H.compartments(P, 2, groups, high=0.15).set_index("compartment")
    assert c.index.tolist() == ["zero", "again", "other"]
    assert c.loc["zero", "n_hex"] == 10 and c.loc["again", "n_hex"] == 30, "the first group listing a lead wins"
    assert np.isclose(c.loc["zero", "mean_posterior"], 0.2) and c.loc["zero", "n_hex_high"] == 10
    assert np.isclose(c.loc["zero", "signal_share"], 2.0 / 3.5) and np.isnan(c.loc["zero", "enrichment_vs_other"])
    c = H.compartments(P, 2, H.parse_groups(["zero=0"], 3)).set_index("compartment")
    assert np.isclose(c.loc["zero", "enrichment_vs_other"], 0.2 / 0.05) and c.loc["zero", "n_hex_high"] == 0


def check_genes():
    pb = pd.DataFrame({0: [90.0, 0.0, 5.0], 1: [10.0, 0.0, 5.0]}, index=["A", "B", "c"])
    t = H.gene_hosts(pb, ["A", "B"])
    a = t[t["gene"] == "A"]
    assert a["factor"].tolist() == [0, 1] and a["fraction"].tolist() == [0.9, 0.1] and a["rank"].tolist() == [1, 2]
    assert np.isclose(a["per10k"].iloc[0], 1e4 * 100 / 110)
    b = t[t["gene"] == "B"].iloc[0]
    assert b["factor"] == -1 and b["rank"] == 0 and np.isnan(b["fraction"])
    assert H.match_genes(["a", "C", "zz"], pb.index) == ({"a": "A", "C": "c"}, ["zz"])
    path = os.path.join(TMP, "pb.tsv")
    pb.rename_axis("Feature").to_csv(path, sep="\t")
    assert H.read_pseudobulk(path).equals(pb.rename_axis("gene"))


def catalog_folder():
    """The toy Catalog with a hexagon file: a 10 x 10 lattice; x < 60 is led by factor 0 with some of factor 3."""
    folder = os.path.join(TMP, "toy")
    shutil.copytree(toy.TOY, folder)
    feats, rows = [], []
    for n in range(100):
        x, y = 10.0 + 12 * (n % 10), 10.0 + 12 * (n // 10)
        post = {"0": 0.7, "3": 0.3} if x < 60 else {"1": 0.9, "3": 0.1}
        top = max(post, key=post.get)
        u, v = int(x / 152.9 * 4096), int(4096 - y / 152.9 * 4096)
        feats.append({"id": n + 1, "attrs": {"lon": x, "lat": y, "topK": int(top), "topP": post[top], **post},
                      "rings": [[(u - 12, v - 12), (u + 12, v - 12), (u + 12, v + 12), (u - 12, v + 12)]]})
        rows.append((x, y, post))
    fields = {f: "Number" for f in ["lon", "lat", "topK", "topP", "0", "1", "2", "3"]}
    tiles.write_archive(os.path.join(folder, "toyR.pmtiles"),
                        {(Z, TX, TY): tiles.vector_tile([{"name": "hex", "features": feats}])},
                        metadata={"vector_layers": [{"id": "hex", "fields": fields}]})
    return folder, rows


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = H.main(argv)
    return code, out.getvalue(), err.getvalue()


def stops(argv, words):
    code, _out, err = run(argv)
    lines = [ln for ln in err.splitlines() if ln.startswith("error: ")]
    assert code == 2 and len(lines) == 1 and words in lines[0], (code, err)


def check_script():
    folder, rows = catalog_folder()
    out_dir = os.path.join(TMP, "results")
    common = ["--dataset", toy.ADDR, "--catalog-dir", folder, "--model", "toyR", "--out-dir", out_dir]
    code, out, err = run(common + ["--labels", "3", "--group", "tubule=0", "--genes", "G1b,g0a,NOPE"])
    assert code == 0, err
    assert sorted(os.listdir(out_dir)) == ["toyR.gene_hosts.tsv", "toyR.hosts.groups.tsv",
                                           "toyR.hosts.settings.txt", "toyR.hosts.tsv"]
    h = pd.read_csv(os.path.join(out_dir, "toyR.hosts.tsv"), sep="\t").set_index("lead")
    mass = sum(p.get("3", 0.0) for _x, _y, p in rows)
    assert h.loc[0, "n_hex"] == 100 and np.isclose(h.loc[0, "fraction"], 50 * 0.3 / mass, atol=1e-5)
    assert np.isclose(h.loc[0, "enrichment"], (50 * 0.3 / mass) / 0.5, atol=1e-5) and h.loc[0, "lead_name"] == "Tubule"
    g = pd.read_csv(os.path.join(out_dir, "toyR.hosts.groups.tsv"), sep="\t").set_index("compartment")
    assert g.loc["tubule", "n_hex"] == 50 and np.isclose(g.loc["tubule", "mean_posterior"], 0.3, atol=1e-5)
    assert g.loc["tubule", "n_hex_high"] == 50 and g.loc["other", "n_hex_high"] == 0
    t = pd.read_csv(os.path.join(out_dir, "toyR.gene_hosts.tsv"), sep="\t")
    top = t[(t["gene"] == "G1b") & (t["rank"] == 1)].iloc[0]
    assert top["factor"] == 1 and top["name"] == "TCell" and np.isclose(top["fraction"], 200 / 362)
    assert set(t["gene"]) == {"G1b", "G0a"} and "NOPE" in err and "Tubule" in out
    settings = open(os.path.join(out_dir, "toyR.hosts.settings.txt")).read()
    for words in ("100 hexagons", "groups: tubule=0", "high: 0.3", "Catalog key `model`", "not in the table: NOPE",
                  "not the same cell"):
        assert words in settings, words
    code, out, err = run(common + ["--labels", "3", "--box", "0,0,60,200", "--name", "box"])
    hb = pd.read_csv(os.path.join(out_dir, "box.hosts.tsv"), sep="\t")
    assert code == 0 and hb["n_hex"].iloc[0] == 50 and hb["lead"].tolist() == [0] and set(hb["roi"]) == {"box"}
    stops(common, "Give --labels")
    stops(common + ["--labels", "9"], "outside 0 to 3")
    stops(common + ["--labels", "x"], "whole numbers")
    stops(common + ["--genes", "NOPE"], "None of the genes")
    stops(common + ["--genes", "G1b", "--group", "a=1"], "--group goes with --labels")
    stops(common + ["--labels", "1", "--box", "900,900,950,950"], "No hexagon")
    stops(["--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--model", "toyR", "--labels", "1",
           "--out-dir", out_dir], "toyR.pmtiles")


def main():
    try:
        for fn in (check_hosts, check_compartments, check_genes, check_script):
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
        assert "scipy" not in sys.modules
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_hosts.py (4 checks)")


if __name__ == "__main__":
    main()
