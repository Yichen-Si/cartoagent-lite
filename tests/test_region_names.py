#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 with cartoagent_lite/region_names.py (the inputs of the
#   annotation loop for the regions of a quick partition). Transform: author. OFFLINE: a synthetic hexagon lattice
#   and gene table; the three readers of a Dataset are replaced, so no network and no punkst.
"""region_names.py: the regions of a partition as layers, hexagons matched between two models, region genes from
the factors' gene tables and from counted molecules, the annotation view read back by annotview and catalog (the
loop's own readers), the packets, a merge of proposals with catalog.py, the names table (draft or unnamed, never
approved), the map with its caption file, labels kept on a second run, and the script's stops.

Run: python3 tests/test_region_names.py
"""

import io
import json
import math
import os
import sys
import tempfile
from contextlib import redirect_stderr, redirect_stdout
from types import SimpleNamespace

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import pandas as pd
    import scipy  # noqa: F401
    import matplotlib  # noqa: F401
except ImportError:
    print("SKIP test_region_names (needs numpy, pandas, scipy and matplotlib)")
    sys.exit(0)

from cartoagent_lite import annotview as AV  # noqa: E402
from cartoagent_lite import catalog as CT  # noqa: E402
from cartoagent_lite import domains as D  # noqa: E402
from cartoagent_lite import partition as PT  # noqa: E402
from cartoagent_lite import region_names as RN  # noqa: E402

PITCH = 12.0
GENES = [f"g{i}" for i in range(12)]          # genes 3k .. 3k+2 belong to factor k


def lattice(nx=40, ny=30):
    """Left half factor 0, right half factor 1, a 3 x 3 island of factor 2 in the left half, two 2 x 2 islands of
    factor 3 (under the floor)."""
    xs, ys, lab = [], [], []
    for j in range(ny):
        for i in range(nx):
            xs.append(i * PITCH + (PITCH / 2 if j % 2 else 0.0))
            ys.append(j * PITCH * math.sqrt(3) / 2)
            k = 0 if i < nx // 2 else 1
            if 5 <= i < 8 and 5 <= j < 8:
                k = 2
            if (30 <= i < 32 and 5 <= j < 7) or (30 <= i < 32 and 20 <= j < 22):
                k = 3
            lab.append(k)
    lab = np.array(lab, np.int32)
    P = np.full((len(lab), 4), 0.05, np.float32)
    P[np.arange(len(lab)), lab] = 0.85
    return np.column_stack([xs, ys]), P, lab


def gene_table():
    B = np.full((12, 4), 1.0)
    for k in range(4):
        B[3 * k:3 * k + 3, k] = [60.0, 40.0, 20.0]
    return pd.DataFrame(B, index=GENES, columns=[str(k) for k in range(4)])


def write_partition(tmp):
    xy, P, lab = lattice()
    fids = np.arange(4)
    res = PT.partition(xy, P, lab, smooth=0, link_factor=1.6, cos_cut=0.9, min_hex=9)
    dom, cls_of, n = res["dom"], res["cls_of"], res["n_domains"]
    gj = D.build_partition_geojson(xy, P, fids, dom, cls_of, n, 30.0, None, {}, "test")
    _final, cls_label = PT.final_labels(dom, cls_of, n)
    prefix = os.path.join(tmp, "partition_m4")
    PT.write_assignments(prefix + ".assignments.tsv.gz", xy, fids[lab], fids[res["lab"]], dom, res["comp"], cls_label,
                         P, fids)
    PT.class_table(gj, P, fids, dom, n, res["merges"], res["pitch"], {}).to_csv(prefix + ".classes.tsv", sep="\t",
                                                                                index=False)
    with open(prefix + ".metrics.json", "w") as fh:
        json.dump(dict(res["metrics"], model="m4", hex_pitch=res["pitch"]), fh)
    with open(prefix + ".geojson", "w") as fh:
        json.dump(gj, fh)
    return prefix, xy, P, lab


def test_layers_and_genes():
    with tempfile.TemporaryDirectory() as tmp:
        prefix, xy, P, lab = write_partition(tmp)
        part = RN.read_partition(prefix)
        layers, tokens = RN.region_layers(part, domains=True)
        assert sorted(tokens["class"].values()) == ["C01", "C02", "C03"] and set(layers) == {"class", "domain"}
        assert int((layers["class"] < 0).sum()) == 8 and int((layers["domain"] < 0).sum()) == 8
        assert sorted(np.unique(layers["class"]).tolist()) == [-1, 1, 2, 3]
        island = layers["class"][lab == 2]
        assert len(set(island.tolist())) == 1 and int((layers["class"] == island[0]).sum()) == 9
        # hexagons of a second model: another order, the last digit written differently
        order = np.random.default_rng(0).permutation(len(xy))
        rows = RN.match_rows(part["xy"], xy[order] + 0.004)
        assert np.array_equal(order[rows], np.arange(len(xy)))
        try:
            RN.match_rows(part["xy"], xy[order][:-1])
            raise AssertionError("a hexagon the other model lacks stops")
        except RN.NamesError as e:
            assert "1 hexagons" in str(e)
        genes, B = RN.gene_matrix(gene_table(), 4, "m4")
        assert genes == GENES and B.shape == (12, 4)
        for bad in (gene_table().iloc[:, :3], gene_table() * -1):
            try:
                RN.gene_matrix(bad, 4, "m4")
                raise AssertionError("a table with other columns or a negative value stops")
            except RN.NamesError:
                pass
        C = part["P"].astype(float)
        shares, frame = RN.modelled_shares(layers["class"], C, B)
        assert abs(frame.sum() - 1) < 1e-9 and all(abs(v.sum() - 1) < 1e-9 for v in shares.values())
        ev = RN.region_evidence(layers["class"], C, np.full(len(xy), -1), genes, shares, frame, 5, 3)
        r = int(island[0])
        assert [g for g, _s in ev[r]["genes"][:3]] == ["g6", "g7", "g8"] and ev[r]["comp"][0][0] == 2
        assert ev[r]["hex"] == 9 and ev[r]["sections"] == [0] and ev[r]["programs"] == []
        assert abs(ev[r]["comp"][0][1] - 0.85) < 1e-3
        # counted molecules: the frame is all regions together; a gene outside the model is left out
        cs, cf = RN.counted_shares({1: {"g0": 30, "g3": 10, "other": 99}, 2: {"g3": 40}}, genes)
        assert abs(cs[1][0] - 0.75) < 1e-9 and abs(cf[3] - 50 / 80) < 1e-9 and cs[2][3] == 1.0
        try:
            RN.counted_shares({1: {"other": 5}}, genes)
            raise AssertionError("a region with no molecule of the model's genes stops")
        except RN.NamesError:
            pass
    print("ok test_layers_and_genes")


def _patch(xy, P):
    """Replace the three readers of a Dataset; returns the function that puts them back."""
    old = (RN._open, RN._gene_table, RN._dataset_names, RN._hexagons)
    RN._open = lambda dataset, catalog_dir: SimpleNamespace(address=SimpleNamespace(catalog_id="toy-dataset"))

    def table(catalog, model, work):
        os.makedirs(work, exist_ok=True)
        path = os.path.join(work, f"{model}-model.tsv")
        gene_table().to_csv(path, sep="\t")
        return gene_table(), path, f"https://x/{model}-model.tsv"
    RN._gene_table = table
    RN._dataset_names = lambda catalog, model, k: {0: ("Left", "the Dataset's names table written by an AI (a draft)")}
    RN._hexagons = lambda catalog, model, catalog_dir, xy1: (P.astype(float), P.argmax(1).astype(np.int64))

    def back():
        RN._open, RN._gene_table, RN._dataset_names, RN._hexagons = old
    return back


def _run(argv):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = RN.main(argv)
    return code, out.getvalue(), err.getvalue()


def test_script():
    with tempfile.TemporaryDirectory() as tmp:
        prefix, xy, P, lab = write_partition(tmp)
        res, work = os.path.join(tmp, "results"), os.path.join(tmp, "work")
        back = _patch(xy, P)
        try:
            argv = ["inputs", "--partition", prefix, "--dataset", "toy", "--out-dir", res, "--work", work, "--name",
                    "toy"]
            code, out, err = _run(argv)
            assert code == 0, err
            view = os.path.join(res, "toy.view")
            for f in ("toy.json", "labels_toy.json", "annotate.html", "manifest.json", "genes.txt",
                      "no_home_check.pair_verdicts.tsv"):
                assert os.path.isfile(os.path.join(view, f)), f
            for f in ("toy.composition.m4.tsv", "toy.markers.tsv", "toy.packets.factors.json",
                      "toy.packets.regions.json", "toy.names.tsv", "toy.settings.txt"):
                assert os.path.isfile(os.path.join(res, f)), f
            assert not [f for f in os.listdir(res) if f.endswith(".png")]
            doc = AV._read_doc(view, "toy")                      # the loop's own reader takes the document
            assert doc["n"] == len(xy) and doc["k"] == 4 and list(doc["regions"]) == ["class"]
            assert len(doc["regions"]["class"]) == 3 and doc["source"]["genes_from"] == "model"
            comp = pd.read_csv(os.path.join(res, "toy.composition.m4.tsv"), sep="\t")
            assert len(comp) == 3 and abs(comp[[f"p{k}" for k in range(4)]].sum(axis=1) - 1).max() < 1e-3
            assert sum(t.startswith("0:Left:") for t in comp["top_factors"]) == 1       # the Dataset's name of factor 0
            mk = pd.read_csv(os.path.join(res, "toy.markers.tsv"), sep="\t")
            assert set(mk["genes_from"]) == {"model"} and mk.groupby("region")["rank"].min().eq(1).all()
            names = pd.read_csv(os.path.join(res, "toy.names.tsv"), sep="\t", keep_default_na=False)
            assert list(names.columns) == RN.NAME_COLS and (names["status"] == "unnamed").all()
            st = open(os.path.join(res, "toy.settings.txt")).read()
            assert "region genes from: model" in st and "specific-gene share floor" in st and "draft" in st
            pk = json.load(open(os.path.join(res, "toy.packets.regions.json")))
            items = pk["items"]["region_class"]
            assert len(items) == 3 and pk["round"] == 1
            fpk = json.load(open(os.path.join(res, "toy.packets.factors.json")))
            assert len(fpk["items"]["factor"]) == 4 and fpk["round"] == 0
            labels = json.load(open(os.path.join(view, "labels_toy.json")))
            assert labels["labels"]["factor"]["0"]["label"] == "Left"
            assert labels["labels"]["factor"]["0"]["confidence"] == CT.PROVISIONAL
            # the agent's proposals for two of the three regions, merged with catalog.py as it is
            ids = sorted(items, key=int)
            prop = dict(name="toy", build=pk["build"], round=1, proposals={"region_class": {
                r: dict(label=f"Tissue {r}", genes=items[r]["evidence_genes"][:2], confidence="low",
                        sources=["test"]) for r in ids[:2]}})
            pp = os.path.join(res, "toy.proposals.json")
            json.dump(prop, open(pp, "w"))
            with redirect_stdout(io.StringIO()):
                CT.merge(view, "toy", os.path.join(res, "toy.packets.regions.json"), pp, 2)
            code, out, err = _run(["names", "--view", view, "--name", "toy", "--dpi", "60"])
            assert code == 0, err
            assert "2 with a draft name, 1 unnamed" in out and "No name is approved" in out
            names = pd.read_csv(os.path.join(res, "toy.names.tsv"), sep="\t", keep_default_na=False)
            assert names["status"].tolist() == ["draft", "draft", "unnamed"]
            assert names["name"].tolist()[:2] == [f"Tissue {r}" for r in ids[:2]]
            assert names["genes"].iloc[0] == ", ".join(items[ids[0]]["evidence_genes"][:2])
            assert names["class"].tolist() == ["C01", "C02", "C03"] and "approved" not in set(names["status"])
            assert abs(float(names["area_um2"].iloc[2]) - 9 * math.sqrt(3) / 2 * PITCH ** 2) < 0.2
            png = os.path.join(res, "toy.names.class.png")
            assert os.path.getsize(png) > 1000
            cap = open(os.path.join(res, "toy.names.class.caption.md")).read()
            leg = open(os.path.join(res, "toy.names.class.legend.tsv")).read().splitlines()
            assert leg[0] == "region\tcolor\tname" and len(leg) == 1 + (names["layer"] == "class").sum(), leg[:3]
            cols = RN.region_colors(60)
            assert len(cols) == 60 and not {"#7f7f7f", "#c7c7c7"} & set(cols), "grey is kept for 'in no region'"
            assert "2 names are drafts" in cap and "none is approved" in cap and "size floor" in cap
            # a second run keeps the labels (the regions are the same); the domains are a second layer
            code, out, err = _run(argv + ["--fine-model", "m4b", "--domains"])
            assert code == 2 and "labels of another set of regions" in err    # other layers: another build
            code, out, err = _run(argv)
            assert code == 0, err
            names2 = pd.read_csv(os.path.join(res, "toy.names.tsv"), sep="\t", keep_default_na=False)
            assert names2["status"].tolist() == ["draft", "draft", "unnamed"]
            code, out, err = _run(argv[:-1] + ["two", "--fine-model", "m4b", "--domains"])
            assert code == 0, err
            doc2 = AV._read_doc(os.path.join(res, "two.view"), "two")
            assert list(doc2["regions"]) == ["class", "domain"] and doc2["fine_k"] == 4
            assert doc2["regions"]["class"]["1"]["programs"]
            assert os.path.isfile(os.path.join(res, "two.view", "genes.programs.txt"))
            assert os.path.isfile(os.path.join(res, "two.composition.m4b.tsv"))
            # stops: one sentence
            for bad, words in ((["inputs", "--partition", prefix + "x", "--dataset", "toy", "--out-dir", res],
                                "was not found"),
                               (argv + ["--top-terms", "0"], "--top-terms"),
                               (["names", "--view", os.path.join(res, "none.view"), "--name", "toy"],
                                "cannot be read")):
                code, out, err = _run(bad)
                assert code == 2 and words in err, err
                assert err.startswith("error: ") and err.count("\n") == 1, err
        finally:
            back()
    print("ok test_script")


def test_no_scipy_no_other_program():
    src = open(os.path.join(REPO_ROOT, "cartoagent_lite", "region_names.py")).read()
    assert "scipy" not in src and "subprocess" not in src
    print("ok test_no_scipy_no_other_program")


def main():
    test_layers_and_genes()
    test_script()
    test_no_scipy_no_other_program()
    print("PASS test_region_names")


if __name__ == "__main__":
    main()
