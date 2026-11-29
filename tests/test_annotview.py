#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite with cartoagent_lite/annotview.py. OFFLINE and synthetic: the two-copy slide of
#   tests/test_tissue_domains.py (write_slide), the tissue-encoded K = 24 seeds and tissue region rows of tests/test_tree_route.py,
#   and a hand-written run directory (sections, thin, home) built here with fixed seeds. SKIPS (exit 0) when
#   numpy/scipy/pandas are absent.
"""cartoagent_lite.annotview on a synthetic two-section slide.

  - build: the tree layer has one region per tissue, each with its own consensus factor on top, positive specific genes and
    the right sections; the peel layer drops its RESIDUE and unstable beds; fine domains are the kept thin unit (small) and the
    rescued large domain of a kept large program (rescued), never a non-rescued large domain, an unkept program's unit or a
    rescued domain of a program not kept in the large tier; every factor / program specific score is positive; the JSON has no
    NaN; the page, labels file and manifest are written
  - merge_labels: a valid pass merges (prev and the pass history kept on relabel; an independent check never replaces the
    label), an unknown id, an unknown kind, an empty label and another build refuse and write nothing; a rebuild keeps labels
    of the same build and refuses over labels of another build
  - notes: merge_notes keeps the later entry per item and refuses another build, unknown ids / kinds and malformed entries
    without writing; serve saves a PUT to notes_<name>.json, serves the page, refuses other paths and a non-loopback host
  - layers: extra region layers keep their order (tree, as given, peel) and get regions and a label kind; a beds file with a
    `round` column gives bed rounds; an alluvial ordering file is checked, written and listed (build --allu-order and
    `order`), stays listed over a rebuild only while it still checks, and bad layer names / orderings refuse without writing
  - the page's script passes `node --check` (when node is on PATH); it fetches only its own JSON files; its alluvial crossing
    score (aluCross, cut out of the script) equals a brute-force pair count on random alluvia; the wompwomp credit is there

Run: python3 tests/test_annotview.py
"""
import base64
import contextlib
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

try:
    import numpy as np
    import pandas as pd
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_annotview: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import annotview as AV  # noqa: E402
import test_tissue_domains as TT  # noqa: E402
import test_tree_route as TR  # noqa: E402

QUIET = contextlib.redirect_stdout
PROFILE = "pup_xenium5k"                  # the expected values below were written for the pup's former module constants
KEPT_FINE, UNKEPT_FINE = 24, 25          # the two strip programs of write_slide: 24 kept in the fine tier, 25 not
RESCUED, NOT_RESCUED, LARGE_UNKEPT = 3, 5, 4
TECH = 7                                  # the factor tree_report.json lists as excluded


def refuses(fn, *want):
    try:
        with QUIET(io.StringIO()):
            fn()
    except ValueError as e:
        assert all(w in str(e) for w in want), (want, str(e))
        return str(e)
    raise AssertionError(f"expected a ValueError naming {want}")


def fixture(tmp):
    """The two-copy slide with tissue-encoded seeds, tree rows (bed = tissue), peel rows with a RESIDUE and an unstable bed,
    and a run directory: sections, thin units (program 24 kept, 25 not), large domains (3 rescued + kept, 4 rescued but not
    kept in the large tier, 5 kept but not rescued), home verdicts and STATUS.json."""
    d = f"{tmp}/slide"
    with QUIET(io.StringIO()):
        _, cp, _, x, y = TT.write_slide(d, 2)
    S = TT.section_design(np.random.default_rng(11))
    models = TR.tissue_seeds(d, 2, S)
    tree_rows, _, _ = TR.tissue_regions(d, 2, f"{d}/tree")
    # the tree arm's report beside its rows: factor TECH was excluded there (e.g. a --tech-regex the module default would
    # not match); the page must follow the report, not recompute
    json.dump({"excluded_factors": [TECH], "settings": {"k": 24, "tech_regex": "^custom-"}}, open(f"{d}/tree_report.json", "w"))
    tis = np.tile(S["tis"], 2)
    strip = np.tile(S["strip"], 2)
    # peel: bed = tissue; bed 0 is the RESIDUE bed, bed 1 unstable
    np.savez_compressed(f"{d}/peel_rows.npz", x=x.astype(np.float32), y=y.astype(np.float32), bed=tis.astype(np.int32),
                        intissue=np.ones(len(x), bool), round=np.zeros(len(x), np.int8))
    with open(f"{d}/peel_beds.tsv", "w") as fh:     # round: beds 2..23 kept over rounds 1..3, bed 1 unstable in round 2
        fh.write("bed\tround\tstable\tn_hex\tn_rows\tn_sections\ttop_factors\ttop_genes\tmerged_into\n")
        for b in range(24):
            n = int((tis == b).sum())
            rd = 4 if b == 0 else 2 if b == 1 else 1 + b % 3
            fh.write(f"{b}\t{rd}\t{0 if b == 1 else 1}\t{n}\t{n}\t2\t\t{'RESIDUE' if b == 0 else f'g{b}:0.1;g{b + 1}:0.05'}\t\n")
        fh.write("24\t3\t1\t0\t0\t2\t\tg24:0.1\t22\n")   # merged into bed 22 (peel moves its rows there): stable, no hexagon
    # two more region layers of the same hex rows: a coarser one (4 tissues per class) and a finer one (one class per block)
    for nm, bed in (("coarse", tis // 4), ("block", np.tile(S["blk"], 2))):
        np.savez_compressed(f"{d}/{nm}_rows.npz", x=x.astype(np.float32), y=y.astype(np.float32), bed=bed.astype(np.int32),
                            intissue=np.ones(len(x), bool))
    run = f"{tmp}/run"
    for s in ("sections", "thin", "home"):
        os.makedirs(f"{run}/{s}")
    np.savez_compressed(f"{run}/sections/sections.npz", x=x, y=y, section=cp.astype(np.int64))
    U = pd.DataFrame(dict(unit=["T001", "T002", "T003"], program=[KEPT_FINE, UNKEPT_FINE, KEPT_FINE],
                          size=[int((strip == 0).sum()), int((strip == 1).sum()), 4], extent_um=[252.0, 252.0, 30.0],
                          width=[2.0, 2.0, 1.0], kind=["thin", "thin", "satellite"]))
    U.to_csv(f"{run}/thin/thin_units.tsv", sep="\t", index=False)
    sat = np.flatnonzero((tis == 10) & (cp == 0))[:4]
    asg = pd.concat([pd.DataFrame(dict(x=x[strip == 0], y=y[strip == 0], unit="T001")),
                     pd.DataFrame(dict(x=x[strip == 1], y=y[strip == 1], unit="T002")),
                     pd.DataFrame(dict(x=x[sat], y=y[sat], unit="T003"))])
    with gzip.open(f"{run}/thin/thin_assignments.tsv.gz", "wt") as fh:
        asg.to_csv(fh, sep="\t", index=False, float_format="%.2f")
    parts = []
    for p, dom, res in ((RESCUED, 0, 1), (LARGE_UNKEPT, 1, 1), (NOT_RESCUED, 2, 0)):
        m = (tis == p) & (cp == 0)
        parts.append(pd.DataFrame(dict(x=x[m], y=y[m], program=p, domain=dom, rescued=res)))
    with gzip.open(f"{run}/home/large_domains.tsv.gz", "wt") as fh:
        pd.concat(parts).to_csv(fh, sep="\t", index=False, float_format="%.2f")
    hv = [("fine", KEPT_FINE, True), ("fine", UNKEPT_FINE, False), ("large", RESCUED, True), ("large", LARGE_UNKEPT, False),
          ("large", NOT_RESCUED, True), ("coarse", 7, True)]
    pd.DataFrame([dict(ds="", factor=f, bed=("T" if t == "fine" else "L" if t == "large" else "CF") + str(f), mass=1.0,
                       enrichment=3.0, verdict="GENUINE" if k else "INCONCLUSIVE", tier=t, kept=k, hex=10) for t, f, k in hv]
                 ).to_csv(f"{run}/home/home_verdicts.tsv", sep="\t", index=False)
    json.dump({"calibration": "UNDERPOWERED (no positive controls): descriptive only"}, open(f"{run}/home/STATUS.json", "w"))
    own = [f"g{g}" for g in np.flatnonzero(S["base"][3] > S["base"][3].min() * 1.5)]   # tissue 3's own 8 genes
    assert len(own) == 8, own
    return dict(d=d, run=run, models=models, tree_rows=tree_rows, tis=tis, cp=cp, strip=strip, own=own, S=S, x=x, y=y,
                blk=np.tile(S["blk"], 2))


def extra_layers(F):
    return [("coarse", f"{F['d']}/coarse_rows.npz"), ("block", f"{F['d']}/block_rows.npz")]


def do_build(F, out, **kw):
    d = F["d"]
    kw.setdefault("profile", PROFILE)
    with QUIET(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return AV.build(F["run"], F["tree_rows"], f"{d}/hex.txt", f"{d}/hex.json",
                        [f"{d}/k24_s{s}.results.tsv" for s in (1, 2, 3)], F["models"], f"{d}/fine.results.tsv",
                        f"{d}/fine.model.tsv", out, "syn", peel_rows=f"{d}/peel_rows.npz", peel_beds=f"{d}/peel_beds.tsv", log=lambda m: None, **kw)


def test_build(F, out):
    res = do_build(F, out)
    for k in ("data", "labels", "page", "manifest"):
        assert os.path.isfile(res[k]), k
    txt = open(res["data"]).read()
    assert "NaN" not in txt and "Infinity" not in txt
    doc = json.loads(txt)
    tis, cp = F["tis"], F["cp"]
    # tree layer: one region per tissue, its own consensus factor on top (the excluded TECH factor nowhere), both sections
    R = doc["regions"]["tree"]
    assert sorted(map(int, R)) == list(range(24)), sorted(R)
    for r, e in R.items():
        assert e["hex"] == int((tis == int(r)).sum()), (r, e["hex"])
        assert e["sections"] == [0, 1], (r, e["sections"])
        if int(r) != TECH:
            assert e["comp"][0][0] == int(r), (r, e["comp"][:2])
        assert TECH not in [j for j, _ in e["comp"]], (r, e["comp"])
        assert e["genes"] and all(s > 0 for _, s in e["genes"]), (r, e["genes"][:3])
    # technical factors: exactly tree_report.json's list (the module default regex would exclude none here)
    assert doc["excluded_factors"] == [TECH] and doc["factors"][str(TECH)].get("technical") is True, doc["excluded_factors"]
    assert sum(bool(t.get("technical")) for t in doc["factors"].values()) == 1
    # factor tables are ranked on seed 1's RAW beta (mass-weighted, as home_check.specificity), not the normalised profiles
    g1, B1 = AV.read_model_k(F["models"][0], 24)
    want = AV.gene_tables(g1, B1, np.arange(24), 12, profile=PROFILE)
    for j in range(24):
        assert doc["factors"][str(j)]["specific"] == want[j]["specific"], j
        assert doc["factors"][str(j)]["top"] == want[j]["top"], j
    own3 = {g for g, _ in R["3"]["genes"][:8]}
    assert own3 == set(F["own"]), (sorted(own3), F["own"])
    # peel layer: RESIDUE (0) and unstable (1) beds are not regions
    assert sorted(map(int, doc["regions"]["peel"])) == list(range(2, 24)), sorted(doc["regions"]["peel"])
    lay = np.frombuffer(__import__("base64").b64decode(doc["layers"]["peel"]), "<i4")
    assert (lay[np.isin(tis, [0, 1])] == -1).all()
    # fine domains
    fds = doc["fine_domains"]
    kinds = sorted((f["kind"], f["program"]) for f in fds)
    assert kinds == [("rescued", RESCUED), ("small", KEPT_FINE)], kinds
    assert all(f["program"] not in (NOT_RESCUED, UNKEPT_FINE, LARGE_UNKEPT) for f in fds)
    small = [f for f in fds if f["kind"] == "small"][0]
    assert small["unit"] == "T001" and small["hex"] == int((F["strip"] == 0).sum()) and small["shape"] == "thin", small
    resc = [f for f in fds if f["kind"] == "rescued"][0]
    want = int(((tis == RESCUED) & (cp == 0) & (F["strip"] != 0)).sum())
    assert resc["hex"] == want and resc["sections"] == [0] and resc["region"]["tree"] == RESCUED, (resc, want)
    fd = np.frombuffer(__import__("base64").b64decode(doc["fd"]), "<i4")
    assert int((fd == resc["id"]).sum()) == want and int((fd >= 0).sum()) == small["hex"] + want
    assert resc["id"] in R[str(RESCUED)]["fine_domains"]
    # factor / program tables: specific scores positive, home verdicts attached, kept lists
    for t in list(doc["factors"].values()) + list(doc["programs"].values()):
        assert t["top"] and all(s > 0 for _, s in t["specific"]), t["specific"][:3]
    assert doc["programs"][str(KEPT_FINE)]["home"]["fine"]["kept"] is True
    assert doc["kept"] == {"fine": [KEPT_FINE], "large": sorted([NOT_RESCUED, RESCUED])}, doc["kept"]
    assert len(doc["factors"]) == 24 and len(doc["programs"]) == TT.KF
    assert doc["calibration"].startswith("UNDERPOWERED")
    L = json.load(open(res["labels"]))
    assert L["build"] == doc["build"] and L["name"] == "syn", L
    man = json.load(open(res["manifest"]))
    assert man == [dict(name="syn", label="syn", data="syn.json", labels="labels_syn.json")], man
    return doc, res


def test_layers(F, tmp):
    """More region layers (kept in order: tree, the extra layers as given, peel), each with its own regions and label kind;
    bed rounds from a beds file with a `round` column; the alluvial ordering checked, written and listed (build and `order`),
    kept by a rebuild while it still checks; bad layer names and bad orderings refuse before anything is written."""
    out = f"{tmp}/view_layers"
    d = F["d"]
    tis, blk = F["tis"], F["blk"]
    good = {"layers": ["tree", "coarse", "block"], "method": "test",
            "order": {"coarse": [5, 4, 3, 2, 1, 0], "tree": list(range(23, -1, -1)), "block": [0, 1]}}
    op = _write(f"{d}/order.json", json.dumps(good))
    refuses(lambda: do_build(F, out, extra_layers=[("tree", f"{d}/coarse_rows.npz")]), "layer name")
    refuses(lambda: do_build(F, out, extra_layers=[("a b", f"{d}/coarse_rows.npz")]), "layer name")
    refuses(lambda: do_build(F, out, extra_layers=[("12", f"{d}/coarse_rows.npz")]), "layer name", "digits only")
    refuses(lambda: do_build(F, out, extra_layers=extra_layers(F) + [("coarse", f"{d}/block_rows.npz")]), "layer name")
    for bad, want in (({"layers": ["coarse"], "order": {}}, "at least 2"),
                      ({"layers": ["coarse", "nope"], "order": {}}, "not in this build"),
                      ({"layers": ["tree", "coarse"], "order": {"coarse": [0, 0]}}, "repeated"),
                      ({"layers": ["tree", "coarse"], "order": {"coarse": [99]}}, "unknown region ids"),
                      ({"layers": ["tree", "coarse"], "order": {"tree": ["3"]}}, "integer"),
                      ({"layers": ["tree", "coarse"], "order": {"peel": [2]}}, "not in `layers`"),
                      ({"layers": ["coarse", "tree", "block"], "order": {}}, "not in the build's layer order"),
                      ({"order": {}}, "layers")):
        e = refuses(lambda: do_build(F, out, extra_layers=extra_layers(F), allu_order=_write(f"{d}/bad.json", json.dumps(bad))), want)
        assert ("layer order" in e) == ("layer order" in want), e     # only the out-of-order file names the order
    # a path that does not exist refuses at the input checks, before the composition is computed
    real = AV.composition
    AV.composition = lambda *a, **k: (_ for _ in ()).throw(AssertionError("computed before checking --allu-order"))
    try:
        do_build(F, out, extra_layers=extra_layers(F), allu_order=f"{d}/no_such_order.json")
        raise AssertionError("a missing --allu-order file was accepted")
    except FileNotFoundError as e:
        assert "no_such_order.json" in str(e), e
    finally:
        AV.composition = real
    # a subset of the layers in build order (the other columns unticked in the page) checks
    AV.check_order({"layers": ["tree", "block"], "order": {}}, {"tree": {}, "coarse": {}, "block": {}, "peel": {}})
    assert not os.path.exists(out), "a refused build wrote its output directory"
    res = do_build(F, out, extra_layers=extra_layers(F), allu_order=op)
    doc = json.load(open(res["data"]))
    assert list(doc["layers"]) == ["tree", "coarse", "block", "peel"], list(doc["layers"])
    dec = lambda k: np.frombuffer(__import__("base64").b64decode(doc["layers"][k]), "<i4")
    assert (dec("coarse") == tis // 4).all() and (dec("block") == blk).all()
    assert sorted(map(int, doc["regions"]["coarse"])) == list(range(6))
    assert sorted(map(int, doc["regions"]["block"])) == sorted(set(blk.tolist()))
    for r, e in doc["regions"]["coarse"].items():
        assert e["hex"] == int((tis // 4 == int(r)).sum()) and e["genes"], r
    assert {"region_coarse", "region_block"} <= set(AV.valid_ids(doc))
    for f in doc["fine_domains"]:
        assert set(f["region"]) == {"tree", "coarse", "block", "peel"}, f["region"]
    # rounds: the peel beds file has a round column; the extra layers have no beds file, so no rounds
    R = doc["rounds"]
    assert list(R) == ["peel"], list(R)
    assert R["peel"]["rounds"] == [1, 2, 3, 4], R["peel"]["rounds"]
    by = {b["bed"]: b for b in R["peel"]["beds"]}
    assert by[0]["residue"] and by[0]["hex"] == 0 and by[0]["genes"] == [], by[0]
    assert not by[1]["stable"] and by[1]["hex"] == 0 and by[1]["round"] == 2, by[1]
    assert by[5]["stable"] and by[5]["hex"] == int((tis == 5).sum()) and by[5]["round"] == 3 and by[5]["genes"] == ["g5", "g6"]
    assert by[5]["merged_into"] is None
    # a bed peel merged into another: stable, no hexagon on the map (its rows went to the survivor), the survivor's id as text
    assert by[24]["stable"] and by[24]["hex"] == 0 and by[24]["merged_into"] == "22" and by[24]["round"] == 3, by[24]
    assert "24" not in doc["regions"]["peel"]
    # the ordering file and its manifest listing
    O = json.load(open(f"{out}/alluorder_syn.json"))
    assert O["layers"] == good["layers"] and O["order"] == good["order"] and O["method"] == "test", O
    man = json.load(open(res["manifest"]))
    assert man == [dict(name="syn", label="syn", data="syn.json", labels="labels_syn.json", order="alluorder_syn.json")], man
    # a rebuild without --allu-order keeps the listing while the file still checks; one without the layers drops it
    do_build(F, out, extra_layers=extra_layers(F))
    assert json.load(open(res["manifest"]))[0].get("order") == "alluorder_syn.json"
    do_build(F, out)                                       # another build id; the labels file holds no label, so no refusal
    assert "order" not in json.load(open(res["manifest"]))[0], "an ordering of layers no longer built stayed listed"
    # `order` subcommand: checks against the written document, refuses without writing, lists on success
    os.remove(f"{out}/alluorder_syn.json")
    do_build(F, out, extra_layers=extra_layers(F))
    assert "order" not in json.load(open(res["manifest"]))[0]
    refuses(lambda: AV.set_order(out, "syn", {"layers": ["tree", "coarse"], "order": {"tree": [77]}}, log=lambda m: None),
            "unknown region ids")
    assert not os.path.exists(f"{out}/alluorder_syn.json")
    with QUIET(io.StringIO()):
        assert AV.main(["order", "--out", out, "--name", "syn", "--file", op]) == 0
    assert json.load(open(res["manifest"]))[0]["order"] == "alluorder_syn.json"
    assert json.load(open(f"{out}/alluorder_syn.json"))["order"]["coarse"] == [5, 4, 3, 2, 1, 0]
    # the CLI's --layer spec
    out2 = f"{tmp}/view_cli"
    with QUIET(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        AV.main(["build", "--run-dir", F["run"], "--tree-rows", F["tree_rows"], "--hex", f"{d}/hex.txt", "--meta", f"{d}/hex.json",
                 "--seed-results", *[f"{d}/k24_s{s}.results.tsv" for s in (1, 2, 3)], "--seed-models", *F["models"],
                 "--fine-results", f"{d}/fine.results.tsv", "--fine-model", f"{d}/fine.model.tsv", "--out", out2, "--name", "syn",
                 "--layer", f"coarse={d}/coarse_rows.npz", "--peel-rows", f"{d}/peel_rows.npz", "--peel-beds", f"{d}/peel_beds.tsv",
                 "--profile", PROFILE])
    assert list(json.load(open(f"{out2}/syn.json"))["layers"]) == ["tree", "coarse", "peel"]
    try:
        with QUIET(io.StringIO()):
            AV.main(["build", "--run-dir", F["run"], "--tree-rows", F["tree_rows"], "--hex", "h", "--meta", "m", "--seed-results", "a",
                     "--seed-models", "b", "--fine-results", "c", "--fine-model", "e", "--out", out2, "--name", "syn", "--layer", "nofile"])
        raise AssertionError("--layer without NAME= was accepted")
    except SystemExit as e:
        assert "NAME=rows.npz" in str(e), e
    return doc


def _write(p, txt):
    open(p, "w").write(txt)
    return p


def test_merge(F, out, doc):
    lp = f"{out}/labels_syn.json"
    first = {"name": "syn", "build": doc["build"],
             "labels": {"region_tree": {"3": "tissue three", "5": {"label": "tissue five", "confidence": "low", "evidence": "genes"}},
                        "program": {str(KEPT_FINE): "strip program"}, "domain": {"0": "strip"}}}
    with QUIET(io.StringIO()):
        cov = AV.merge_labels(out, "syn", first, 1)
    assert cov["region_tree"] == "2 / 24", cov
    L = json.load(open(lp))
    e3 = L["labels"]["region_tree"]["3"]
    assert e3["label"] == "tissue three" and e3["pass"] == 1, e3
    with QUIET(io.StringIO()):
        AV.merge_labels(out, "syn", {"region_tree": {"3": "tissue three, revised"}}, 2)
    e3 = json.load(open(lp))["labels"]["region_tree"]["3"]
    assert e3["label"] == "tissue three, revised" and e3["prev"] == "tissue three" and e3["pass"] == 2, e3
    assert [(h["pass"], h["label"]) for h in e3["history"]] == [(1, "tissue three"), (2, "tissue three, revised")], e3
    with QUIET(io.StringIO()):          # an independent check is recorded beside the label and never replaces it
        AV.merge_labels(out, "syn", {"region_tree": {"3": {"label": "another reading", "evidence": "blind"}}}, 1, independent=True)
    e3 = json.load(open(lp))["labels"]["region_tree"]["3"]
    assert e3["label"] == "tissue three, revised" and e3["pass"] == 2 and len(e3["history"]) == 2, e3
    assert e3["checks"] == [{"pass": 1, "label": "another reading", "confidence": "", "evidence": "blind"}], e3
    before = open(lp).read()
    refuses(lambda: AV.merge_labels(out, "syn", {"region_tree": {"99": "x"}}, 3), "unknown ids", "99")
    refuses(lambda: AV.merge_labels(out, "syn", {"region_nope": {"3": "x"}}, 3), "unknown kind")
    refuses(lambda: AV.merge_labels(out, "syn", {"factor": {"2": "  "}}, 3), "empty")
    refuses(lambda: AV.merge_labels(out, "syn", {"name": "syn", "build": "0000", "labels": {"factor": {"2": "x"}}}, 3), "build")
    refuses(lambda: AV.merge_labels(out, "syn", {"factor": {"2": "x"}}, 0), "pass")
    assert open(lp).read() == before, "a refused merge wrote the labels file"
    lf = _write(f"{F['d']}/pass3.json", json.dumps({"name": "syn", "build": doc["build"], "labels": {"factor": {"3": "factor three"}}}))
    with QUIET(io.StringIO()):
        assert AV.main(["merge", "--out", out, "--name", "syn", "--labels", lf, "--pass", "3"]) == 0      # the CLI
    assert json.load(open(lp))["labels"]["factor"]["3"]["label"] == "factor three"
    # a rebuild of the same data keeps the labels; labels of another build refuse the rebuild
    do_build(F, out)
    assert json.load(open(lp))["labels"]["region_tree"]["3"]["label"] == "tissue three, revised"
    L = json.load(open(lp))
    L["build"] = "another"
    json.dump(L, open(lp, "w"))
    snap = {f: open(f"{out}/{f}", "rb").read() for f in ("syn.json", "labels_syn.json", "manifest.json")}
    refuses(lambda: do_build(F, out), "not this build")
    for f, b in snap.items():          # the refusal comes before any write: the old data still resolves the old labels
        assert open(f"{out}/{f}", "rb").read() == b, f"a refused rebuild rewrote {f}"
    # independent checks alone are tied to ids too: another build's checks-only file refuses the rebuild as well
    only = {"name": "syn", "build": "another", "labels": {"region_tree": {"3": {"checks": [
        {"pass": 1, "label": "x", "confidence": "", "evidence": ""}]}}}}
    json.dump(only, open(lp, "w"))
    refuses(lambda: do_build(F, out), "not this build")
    json.dump(L, open(lp, "w"))
    # names that would make <name>.json the manifest or another dataset's labels / notes file are refused
    for bad in ("manifest", "labels_syn", "notes_syn", "alluorder_syn"):
        refuses(lambda: AV._id_ok(bad), "reserved")


def test_notes(out, doc):
    """merge_notes: the later t wins per entry, an older one is ignored, refusals write nothing; serve: PUT saves, GET serves
    the page, other paths / builds refuse, a non-loopback host refuses; merge takes a notes file's labels as a pass."""
    import threading
    import urllib.error
    import urllib.request
    lp = f"{out}/labels_syn.json"       # test_merge left it marked as another build
    json.dump(dict(json.load(open(lp)), build=doc["build"]), open(lp, "w"))
    np_ = f"{out}/notes_syn.json"
    note = lambda lab, t, com="": {"label": lab, "comment": com, "t": t}
    body = lambda notes, build=doc["build"]: {"name": "syn", "build": build, "notes": notes}
    AV.merge_notes(out, "syn", body({"region_tree": {"3": note("mine", "2026-10-17T10:00:00.000Z", "why")}}))
    AV.merge_notes(out, "syn", body({"region_tree": {"3": note("older", "2026-10-17T09:00:00.000Z"),
                                                     "5": note("five", "2026-10-17T09:00:00.000Z")}}))
    N = json.load(open(np_))["notes"]["region_tree"]
    assert N["3"] == note("mine", "2026-10-17T10:00:00.000Z", "why") and N["5"]["label"] == "five", N
    before = open(np_).read()
    refuses(lambda: AV.merge_notes(out, "syn", body({"region_tree": {"3": note("x", "t")}}, build="0000")), "build")
    refuses(lambda: AV.merge_notes(out, "syn", body({"region_tree": {"99": note("x", "t")}})), "unknown id")
    refuses(lambda: AV.merge_notes(out, "syn", body({"region_nope": {"3": note("x", "t")}})), "unknown kind")
    refuses(lambda: AV.merge_notes(out, "syn", body({"factor": {"2": {"label": "x"}}})), "t required")
    refuses(lambda: AV.merge_notes(out, "syn", body({"factor": {"2": dict(note("x", "t"), extra=1)}})), "t required")
    refuses(lambda: AV.merge_notes(out, "syn", body({"factor": {"2": note("x" * (AV.NOTE_MAX + 1), "t")}})), "chars")
    for bad_t in ("~", "", "yesterday", "2026-10-17"):                  # t must be a date and time
        refuses(lambda: AV.merge_notes(out, "syn", body({"factor": {"2": note("x", bad_t)}})), "ISO 8601")
    assert open(np_).read() == before, "a refused notes merge wrote the file"
    # times compare as UTC, not as text: 13:30+02:00 is 11:30Z, older than a 12:00Z edit
    AV.merge_notes(out, "syn", body({"factor": {"4": note("noon", "2026-10-17T12:00:00.000Z")}}))
    AV.merge_notes(out, "syn", body({"factor": {"4": note("offset", "2026-10-17T13:30:00+02:00")}}))
    assert json.load(open(np_))["notes"]["factor"]["4"]["label"] == "noon"
    with QUIET(io.StringIO()):          # a notes file merges as a pass
        AV.merge_labels(out, "syn", np_, 4)
    assert json.load(open(f"{out}/labels_syn.json"))["labels"]["region_tree"]["5"]["label"] == "five"
    refuses(lambda: AV.serve(out, 0, "8.8.8.8", log=lambda m: None), "loopback")
    srv = AV.serve(out, 0, log=lambda m: None)
    th = threading.Thread(target=srv.serve_forever, daemon=True)
    th.start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"

    def put(path, obj, headers=None, raw=None):
        rq = urllib.request.Request(base + path, data=raw if raw is not None else json.dumps(obj).encode(), method="PUT",
                                    headers=dict({"Content-Type": "application/json"}, **(headers or {})))
        try:
            with urllib.request.urlopen(rq, timeout=10) as r:
                return r.status, json.loads(r.read())
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read())
    try:
        code, j = put("/notes_syn.json", body({"factor": {"2": note("factor two", "2026-10-17T11:00:00.000Z")}}))
        assert code == 200 and j["entries"] == 4, (code, j)
        # another Host (a rebound domain) is refused for writes and reads
        assert put("/notes_syn.json", body({}), headers={"Host": "attacker.example"})[0] == 403
        rq = urllib.request.Request(base + "/syn.json", headers={"Host": f"attacker.example:{srv.server_address[1]}"})
        try:
            urllib.request.urlopen(rq, timeout=10)
            raise AssertionError("a foreign Host could read the data")
        except urllib.error.HTTPError as e:
            assert e.code == 403, e.code
        # bad bodies get a 400 or 413, never a dropped connection
        assert put("/notes_syn.json", None, raw=b"[" * 5000 + b"]" * 5000)[0] == 400, "deep nesting"
        assert put("/notes_manifest.json", {"name": "manifest", "build": "x", "notes": {}})[0] == 400, "reserved name"
        good = open(np_).read()
        open(np_, "w").write("[]")                                           # a notes file that is not a notes document
        assert put("/notes_syn.json", body({"factor": {"2": note("y", "2026-10-17T12:00:00Z")}}))[0] == 400
        open(np_, "w").write(good)
        assert json.load(open(np_))["notes"]["factor"]["2"]["label"] == "factor two"
        with urllib.request.urlopen(base + "/annotate.html", timeout=10) as r:
            assert r.status == 200 and b"Region annotation" in r.read()
        assert put("/labels_syn.json", body({}))[0] == 404, "only notes files accept PUT"
        code, j = put("/notes_syn.json", body({"factor": {"2": note("x", "t")}}, build="0000"))
        assert code == 400 and "build" in j["error"], (code, j)
        assert put("/notes_other.json", {"name": "other", "build": "x", "notes": {}})[0] == 400
        # hand-off: POST queues a region's outline, handoff-done records the bookmark, a re-send keeps it
        def post(path, obj):
            rq = urllib.request.Request(base + path, data=json.dumps(obj).encode(), method="POST",
                                        headers={"Content-Type": "application/json"})
            try:
                with urllib.request.urlopen(rq, timeout=10) as r:
                    return r.status, json.loads(r.read())
            except urllib.error.HTTPError as e:
                return e.code, json.loads(e.read())
        reg = int(sorted(doc["regions"]["tree"], key=int)[0])
        code, e = post("/handoff_syn.json", {"layer": "tree", "region": reg})
        assert code == 200 and e["status"] == "queued" and e["id"] == f"syn.tree.{reg}", (code, e)
        fc = json.load(open(os.path.join(out, e["file"])))
        assert fc["features"][0]["properties"]["region"] == reg and "not the CartoScope frame" in fc["properties"]["frame"]
        assert post("/handoff_syn.json", {"layer": "nope", "region": reg})[0] == 400
        assert post("/handoff_syn.json", {"layer": "tree", "region": 10 ** 6})[0] == 400
        assert post("/notes_syn.json", {"layer": "tree", "region": reg})[0] == 404
        refuses(lambda: AV.handoff_done(out, "syn", e["id"], "https://evil.example/x"), "cartoscope.app")
        url = "https://test.cartoscope.app/b/abc123"
        assert AV.handoff_done(out, "syn", e["id"], url)["status"] == "done"
        code, e2 = post("/handoff_syn.json", {"layer": "tree", "region": reg})
        assert code == 200 and e2["status"] == "done" and e2["bookmark"] == url, e2
        with urllib.request.urlopen(base + "/handoff_syn.json", timeout=10) as r:
            assert json.loads(r.read())["queue"][e["id"]]["bookmark"] == url
    finally:
        srv.shutdown()
        srv.server_close()


def test_refusals(F, tmp):
    """tree_report.json missing or of another K refuses before anything is written; a NaN refuses instead of becoming null;
    the build id moves with seed 1's model."""
    d = F["d"]
    rp = f"{d}/tree_report.json"
    keep = open(rp).read()
    out = f"{tmp}/view_refused"
    try:
        os.remove(rp)
        refuses(lambda: do_build(F, out), "tree_report.json", "missing")
        json.dump({"excluded_factors": [1], "settings": {"k": 12}}, open(rp, "w"))
        refuses(lambda: do_build(F, out), "K = 12")
        json.dump({"excluded_factors": [30]}, open(rp, "w"))
        refuses(lambda: do_build(F, out), "excluded_factors")
    finally:
        open(rp, "w").write(keep)
    # a region model fitted on fewer genes than the hex build's features: region genes would be ranked on genes the
    # region model's list lacks, so the build refuses and names the gene
    mp = f"{d}/hex.json"
    mkeep = open(mp).read()
    try:
        meta = json.loads(mkeep)
        meta["dictionary"]["hexOnlyGene"] = len(meta["dictionary"])
        meta["n_features"] = len(meta["dictionary"])
        json.dump(meta, open(mp, "w"))
        refuses(lambda: do_build(F, out), "differs from the hex build's features", "hexOnlyGene")
    finally:
        open(mp, "w").write(mkeep)
    assert not os.path.exists(out), "a refused build wrote its output directory"
    p = f"{tmp}/nan.json"
    refuses(lambda: AV._dump(p, {"a": [1.0, float("nan")]}), "$.a[1]", "not finite")
    refuses(lambda: AV._dump(p, {"b": np.float32("inf")}), "not finite")
    assert not os.path.exists(p) and not os.path.exists(p + ".tmp")
    # build id: same inputs -> same id; seed 1's model refit (one value changed) -> another id; excluded set -> another id
    m1 = F["models"][0]
    m1b = f"{tmp}/k24_s1_refit.model.tsv"
    lines = open(m1).read().splitlines()
    cells = lines[1].split("\t")
    cells[1] = str(float(cells[1]) + 1.0)
    open(m1b, "w").write("\n".join([lines[0], "\t".join(cells)] + lines[2:]) + "\n")
    lay, fd, top = {"tree": np.arange(10)}, np.full(10, -1), np.zeros(10, int)
    a = AV._build_id(lay, fd, [], top, [TECH], [m1, f"{d}/fine.model.tsv"])
    assert a == AV._build_id(lay, fd, [], top, [TECH], [m1, f"{d}/fine.model.tsv"])
    assert a != AV._build_id(lay, fd, [], top, [TECH], [m1b, f"{d}/fine.model.tsv"]), "seed-1 refit kept the build id"
    assert a != AV._build_id(lay, fd, [], top, [], [m1, f"{d}/fine.model.tsv"]), "excluded set not in the build id"


def test_no_profile(F, tmp):
    """Generalizable-gates sweep (2026-10-27): with no profile the build refuses before any input is opened or anything is
    written, naming the missing key; gene_tables without a value or a profile refuses too (no pup default)."""
    from cartoagent_lite import profiles
    out = f"{tmp}/view_noprofile"
    for prof in (None, "none"):
        try:
            do_build(F, out, profile=prof)
            raise AssertionError("a build with no profile ran")
        except profiles.ProfileRequired as e:
            assert "annotview.join_min" in str(e) and "--profile" in str(e), e
    assert not os.path.exists(out), "a refused build wrote its output directory"
    try:
        AV.gene_tables(["a", "b"], np.ones((2, 2)), np.arange(2), 2)
        raise AssertionError("gene_tables ran with no spec_share_min")
    except profiles.ProfileRequired as e:
        assert "annotview.spec_share_min" in str(e), e
    S = AV.settings(PROFILE)                                   # the pup and MOSTA profiles declare every key, verbatim
    assert (S["join_min"], S["layer_min"], S["spec_share_min"], S["missing_max"]) == (0.99, 0.5, 1e-4, 0.01), S
    assert {k: v for k, v in AV.settings("mosta_stereoseq").items() if not k.startswith("_")} == \
        {k: v for k, v in S.items() if not k.startswith("_")}


def test_specific_mass_weighted():
    """gene_tables ranks as home_check.specificity does (P(g|not k) weighted by factor mass): with one heavy factor its
    specific sets equal specificity's top-r on the raw beta, while the same ranking on column-normalised profiles differs."""
    from cartoagent_lite.home_check import specificity
    rng = np.random.default_rng(5)
    G, K, r = 60, 6, 5
    B = rng.gamma(2.0, 1.0, (G, K)) + 0.5
    B[:, 0] *= 200.0                                                    # one heavy factor
    genes = [f"g{i}" for i in range(G)]
    T = AV.gene_tables(genes, B, np.arange(K), r, profile=PROFILE)
    sp = specificity(B, rank=r)
    for j in range(K):
        assert {g for g, _ in T[j]["specific"]} == {genes[i] for i in np.flatnonzero(sp[:, j])}, j
    N = AV.gene_tables(genes, B / B.sum(0), np.arange(K), r, profile=PROFILE)
    assert any([g for g, _ in N[j]["specific"]] != [g for g, _ in T[j]["specific"]] for j in range(K)), \
        "fixture does not discriminate raw from normalised ranking"


def test_page(out):
    html = open(f"{out}/annotate.html").read()
    assert html == open(AV.PAGE_SRC).read()
    scripts = re.findall(r"<script>(.*?)</script>", html, re.S)
    assert len(scripts) == 1 and "<script src" not in html, "one inline script, no external script"
    js = scripts[0]
    urls = re.findall(r"""https?://""", html)
    assert not urls, urls
    assert re.search(r"function lsGet\(k,d\)\{try\{", js) and re.search(r"function lsSet\(k,v\)\{try\{", js), \
        "both localStorage accessors are guarded"
    assert js.count("localStorage") == 2, "localStorage used outside lsGet / lsSet"
    for w in ("manifest.json", "labels_", "notes_", '"PUT"', "@", "replaceState", "MISCALIBRATED", "WARN", "history", "checks"):
        assert w in js, w
    node = shutil.which("node")
    if not node:
        return "node not on PATH: syntax check and harness skipped"
    p = f"{out}/annotate_check.js"
    open(p, "w").write(js)
    r = subprocess.run([node, "--check", p], capture_output=True, text=True, timeout=60)
    os.remove(p)
    assert r.returncode == 0, r.stderr
    # harness: the page's own esc and parseHash, cut out of the script, on hostile and edge inputs
    esc = re.search(r"^function esc\(s\)\{.*$", js, re.M)
    ph = re.search(r"^function parseHash\(\)\{\n.*?\}\n", js, re.M | re.S)
    assert esc and ph, "esc / parseHash not found in the page script"
    cases = ["#syn", "#syn:42", "#syn@fine", "#syn:7@label", "#bad name", "#syn:-1", "#syn:12x", "", "#a<b"]
    harness = ("var location={hash:''};\n" + esc.group(0) + "\n" + ph.group(0) + "\nvar out={esc:esc('<a href=\"x\">&\\'</a>'),"
               "nul:esc(null),h:[]};\n" + "".join(f"location.hash={json.dumps(c)};out.h.push(parseHash());\n" for c in cases)
               + "console.log(JSON.stringify(out));\n")
    p = f"{out}/annotate_harness.js"
    open(p, "w").write(harness)
    r = subprocess.run([node, p], capture_output=True, text=True, timeout=60)
    os.remove(p)
    assert r.returncode == 0, r.stderr
    res = json.loads(r.stdout)
    assert res["esc"] == "&lt;a href=&quot;x&quot;&gt;&amp;&#39;&lt;/a&gt;" and res["nul"] == "", res
    none = {"ds": None, "pick": None, "view": None}
    want = [{"ds": "syn", "pick": None, "view": None}, {"ds": "syn", "pick": 42, "view": None},
            {"ds": "syn", "pick": None, "view": "fine"}, {"ds": "syn", "pick": 7, "view": "label"}, none, none, none, none, none]
    assert res["h"] == want, list(zip(cases, res["h"]))
    # the alluvial's weighted crossing score (Fenwick sweep) against a brute-force pair count on random alluvia, ties included
    assert "arXiv:2509.03761" in html and "wompwomp" in html and "MIT" in html, "wompwomp credit missing"
    cross = re.search(r"^function aluCross\(nc,order,combos\)\{\n.*?\n  return L;\}\n", js, re.M | re.S)
    assert cross, "aluCross not found in the page script"
    rng = np.random.default_rng(3)
    cases = []
    for _ in range(25):
        J, ncls = int(rng.integers(2, 5)), [int(v) for v in rng.integers(1, 7, 4)]
        combos = [[[int(rng.integers(0, ncls[j])) for j in range(J)], int(rng.integers(1, 50))] for _ in range(int(rng.integers(1, 40)))]
        order = [[int(c) for c in rng.permutation(ncls[j])] for j in range(J)]
        pos = [{c: q for q, c in enumerate(o)} for o in order]
        brute = sum(combos[x][1] * combos[y][1] for j in range(J - 1) for x in range(len(combos)) for y in range(x + 1, len(combos))
                    if (pos[j][combos[x][0][j]] - pos[j][combos[y][0][j]]) * (pos[j + 1][combos[x][0][j + 1]] - pos[j + 1][combos[y][0][j + 1]]) < 0)
        cases.append(dict(J=J, order=order, combos=combos, brute=brute))
    p = f"{out}/annotate_cross.js"
    open(p, "w").write(cross.group(0) + f"\nvar C={json.dumps(cases)};\nconsole.log(JSON.stringify(C.map(function(c){{return aluCross(c.J,c.order,c.combos);}})));\n")
    r = subprocess.run([node, p], capture_output=True, text=True, timeout=60)
    os.remove(p)
    assert r.returncode == 0, r.stderr
    got = json.loads(r.stdout)
    assert got == [c["brute"] for c in cases], list(zip(got, [c["brute"] for c in cases]))
    assert any(c["brute"] for c in cases) and any(not c["brute"] for c in cases), "fixture lacks zero / non-zero crossing cases"
    # a release page (built before build ids: k24 / fine tables, no build / k / frame, int16 sec and top) reads as this
    # build's page, in the page (upgrade, decI) and on the server (_read_doc)
    up = re.search(r"^function upgrade\(D\)\{\n.*?\n  return D;\}\n", js, re.M | re.S)
    dI = re.search(r"^function decI\(b64,n\)\{.*$", js, re.M)
    dc = re.search(r"^function dec\(b64,T\)\{.*$", js, re.M)
    assert up and dI and dc, "upgrade / decI / dec not found in the page script"
    rel = dict(name="rel", n=3, k24={"0": {"top": [], "specific": []}, "1": {}}, fine={"0": {"home": {}}},
               sec=base64.b64encode(np.array([0, 1, 1], "<i2").tobytes()).decode(),
               top=base64.b64encode(np.array([0, 1, 1], "<i4").tobytes()).decode())
    p = f"{out}/annotate_compat.js"
    open(p, "w").write(up.group(0) + dI.group(0) + "\n" + dc.group(0) + f"\nvar D=upgrade({json.dumps(rel)});\n"
                       "console.log(JSON.stringify({f:Object.keys(D.factors).length,p:Object.keys(D.programs).length,k:D.k,"
                       "b:D.build,fr:D.frame,s:Array.from(decI(D.sec,3)),t:Array.from(decI(D.top,3))}));\n")
    r = subprocess.run([node, p], capture_output=True, text=True, timeout=60)
    os.remove(p)
    assert r.returncode == 0, r.stderr
    assert json.loads(r.stdout) == dict(f=2, p=1, k=2, b=None, fr="raw hex coordinates", s=[0, 1, 1], t=[0, 1, 1]), r.stdout
    rd = tempfile.mkdtemp()
    json.dump(dict(rel, regions={}, fine_domains=[]), open(f"{rd}/rel.json", "w"))
    d = AV._read_doc(rd, "rel")
    assert d["factors"] is not None and set(d["factors"]) == {"0", "1"} and set(d["programs"]) == {"0"} and d["build"] is None
    assert set(AV.valid_ids(d)) >= {"factor", "program", "domain"}, "notes on a release page validate"
    shutil.rmtree(rd)
    return "node --check, the esc / parseHash harness, the crossing-score recount and the release-page compat check passed"


def main():
    tmp = tempfile.mkdtemp()
    t0 = time.time()
    try:
        t = time.time(); F = fixture(tmp); print(f"  fixture {time.time() - t:.1f}s")
        out = f"{tmp}/view"
        t = time.time(); doc, _ = test_build(F, out); print(f"  test_build {time.time() - t:.1f}s")
        t = time.time(); test_merge(F, out, doc); print(f"  test_merge {time.time() - t:.1f}s")
        t = time.time(); test_notes(out, doc); print(f"  test_notes {time.time() - t:.1f}s")
        t = time.time(); test_refusals(F, tmp); print(f"  test_refusals {time.time() - t:.1f}s")
        t = time.time(); test_layers(F, tmp); print(f"  test_layers {time.time() - t:.1f}s")
        t = time.time(); test_no_profile(F, tmp); print(f"  test_no_profile {time.time() - t:.1f}s")
        t = time.time(); test_specific_mass_weighted(); print(f"  test_specific_mass_weighted {time.time() - t:.1f}s")
        t = time.time(); node = test_page(out); print(f"  test_page {time.time() - t:.1f}s ({node})")
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_annotview ({time.time() - t0:.1f}s): 24 tree regions each led by its own consensus factor with positive "
          f"region genes; technical factors = tree_report.json's; factor genes on seed 1's raw beta (= home_check "
          f"specificity); peel drops RESIDUE and unstable beds; fine domains = the kept thin unit + the rescued domain of a kept "
          f"large program only; merge keeps prev and the pass history, an independent check leaves the label, refuses unknown ids / "
          f"kinds, empty labels, another build and pass 0; notes: later t wins, refusals write nothing, serve PUT saves and "
          f"refuses other paths / builds / non-loopback hosts; hand-off POST queues one region's outline, handoff-done "
          f"records a cartoscope.app bookmark and a re-send keeps it; rebuild keeps "
          f"same-build labels, refuses another build's without writing; missing / other-K report and NaN refuse; build id "
          f"moves with seed 1's model; extra layers kept in order with their own regions, peel bed rounds, the alluvial ordering "
          f"checked / written / listed and refused when malformed; page: {node}")


if __name__ == "__main__":
    main()
