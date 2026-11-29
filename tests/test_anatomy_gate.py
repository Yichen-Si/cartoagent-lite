#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-18 with cartoagent_lite/anatomy_gate.py. OFFLINE and synthetic: term names (term_*),
#   genes (g<i>), a grid of hexagons on two sections and a hand-written annotview build document generated here. SKIPS (exit 0)
#   when numpy/scipy/pandas are absent.
"""cartoagent_lite.anatomy_gate on synthetic data.

  - anatomy: a TSV and the same file as JSON load to the same sections, structures resolved to catalog terms through
    synonyms; one file with every error (unknown field, section not an integer, a section twice, a stage that is not a number,
    a structure the catalog lacks, a structure in two lists, a child present under an absent parent, an adjacency cell that is
    not a pair, a pair naming one term) refuses naming each of them; a region's section without a row and a row for a section
    the build lacks refuse; a section with hexagons but no region may have a row
  - verdict: a child of an absent term is contradicted -> "unknown" (prev and history kept) with an independent check
    `anatomy_gate:contradicted`; a present term passes as not contradicted; a declared `term:` is used when the label is free
    text; not identified is no evidence (passes); not in field warns and never fails; a region over two sections absent in one
    only passes with a warning; a section stage outside the term's window warns; "unknown" is skipped; a label naming no term is
    unresolved and gets no check; a fine-domain tag is judged over its own sections (absent -> unknown) with no adjacency;
    factor labels are not gated
  - adjacency: touching an expected neighbour (anatomy pair, catalog adjacent) passes; an expected neighbour carried only by
    regions it does not touch warns; no carrier in the layer is untestable; catalog adjacency reads both ways; an adjacent name
    the catalog does not know refuses, only with the adjacency check on
  - persistent: a term contradicted in one pass gives no recommendation, re-proposed and contradicted again in a later pass
    gives exactly one RECOMMEND line; nothing else changes; the region re-proposed as a sibling term that fails again gets
    its own region line (no term failed twice under the new name)
  - dry run and refusals write no label; another build refuses; two dry runs write identical reports; the CLI runs check and run

Run: python3 tests/test_anatomy_gate.py
"""
import base64
import contextlib
import io
import json
import os
import shutil
import sys
import tempfile
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import pandas as pd  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_anatomy_gate: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import anatomy_gate as G  # noqa: E402
from cartoagent_lite import annotview as AV  # noqa: E402
from cartoagent_lite import catalog as C  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402

PUP = profiles.load("pup_xenium5k")      # the profile these synthetic checks were written under (persist_passes 2)

QUIET = contextlib.redirect_stdout
CAT_HEAD = "term\tparent\tsynonyms\tpositive\tnegative\tstage_min\tstage_max\tlocation\tadjacent\tsources\n"
ANAT_HEAD = "section\tplane\tstage\tpresent\tabsent\tnot_in_field\tnot_identified\tadjacent\trois\tnote\n"
# region -> (section, x columns); three grid rows each (y 0, 1, 2), pitch 1: columns 1 apart touch, 3 apart do not
REGIONS = {0: (0, (0, 1)), 1: (0, (2, 3)), 2: (0, (4, 5)), 4: (0, (8, 9)), 3: (0, (12, 13)), 6: (0, (16, 17)),
           7: (1, (110, 111)), 8: (1, (114, 115)), 5: (1, (104, 105))}
SEC1_R3 = (100, 101, 102, 103)                              # region 3 also covers these columns of section 1
NO_REGION = ((0, (20,)), (2, (200, 201)))                   # hexagons without a region; section 2 holds no region at all


def refuses(fn, *want):
    try:
        with QUIET(io.StringIO()):
            fn()
    except ValueError as e:
        assert all(w in str(e) for w in want), (want, str(e))
        return str(e)
    raise AssertionError(f"expected a ValueError naming {want}")


def _write(p, txt):
    with open(p, "w") as fh:
        fh.write(txt)
    return p


def catalog_tsv(d):
    rows = ["term_a\t\t\tg0\t\t\t\t\t\t",
            "term_a1\tterm_a\tterm_a_one\tg1\t\t\t\t\t\t",
            "term_a2\tterm_a\t\tg7\t\t\t\t\t\t",
            "term_b\t\t\tg2\t\t\t\t\t\t",
            "term_c\t\t\tg3\t\t\t\t\t\t",
            "term_d\t\t\tg4\t\t\t\t\tterm_b\t",
            "term_e\t\t\tg5\t\t2\t4\t\tterm_b\t",
            "term_f\t\t\tg6\t\t\t\t\t\t"]
    return _write(f"{d}/cat.tsv", CAT_HEAD + "\n".join(rows) + "\n")


def anatomy_tsv(d, rows=None, name="anat.tsv"):
    rows = rows or ["0\ttransverse\t3\tterm_b\tterm_a\tterm_c\tterm_e\tterm_b|term_d\troi_0.geojson\tsynthetic",
                    "1\ttransverse\t6\tterm_a\t\t\t\tterm_a|term_f\t\t"]
    return _write(f"{d}/{name}", ANAT_HEAD + "\n".join(rows) + "\n")


def b64(a, t):
    return base64.b64encode(np.ascontiguousarray(a, dtype=t).tobytes()).decode()


def build_doc(d, build="b0001"):
    """An annotview build: one tree layer of 9 regions on a grid over two sections (REGIONS), 2 factors, 1 program, 2 fine
    domains (one per section)."""
    xs, ys, ss, ls = [], [], [], []
    cols = [(r, s, c) for r, (s, cs) in REGIONS.items() for c in cs] + [(3, 1, c) for c in SEC1_R3] + \
        [(-1, s, c) for s, cs in NO_REGION for c in cs]
    for r, s, c in cols:
        for yy in range(3):
            xs.append(c)
            ys.append(yy)
            ss.append(s)
            ls.append(r)
    lab = np.array(ls)
    regions = {}
    for r in sorted(set(ls) - {-1}):
        m = lab == r
        regions[str(r)] = dict(hex=int(m.sum()), sections=sorted({int(s) for s, k in zip(ss, ls) if k == r}), comp=[], genes=[],
                               programs=[], fine_domains=[])
    doc = dict(name="syn", build=build, n=len(xs), pitch=1.0, x=b64(xs, "<f4"), y=b64(ys, "<f4"), sec=b64(ss, "<i4"),
               layers={"tree": b64(ls, "<i4")}, regions={"tree": regions},
               factors={"0": dict(top=[["g0", 0.5]], specific=[]), "1": dict(top=[["g2", 0.5]], specific=[])},
               programs={"0": dict(top=[["g1", 0.5]], specific=[])}, settings={},
               fine_domains=[dict(id=0, kind="small", unit="u0", program=0, hex=3, sections=[0]),
                             dict(id=1, kind="small", unit="u1", program=0, hex=3, sections=[1])])
    os.makedirs(f"{d}/view", exist_ok=True)
    json.dump(doc, open(f"{d}/view/syn.json", "w"))
    return f"{d}/view", doc


def label_round(view, labels, pass_no):
    with QUIET(io.StringIO()):
        AV.merge_labels(view, "syn", {"name": "syn", "labels": labels}, pass_no)


def test_anatomy(d, cat):
    a = G.load_anatomy(anatomy_tsv(d), cat)
    s0, s1 = a["sections"][0], a["sections"][1]
    assert list(a["sections"]) == [0, 1] and s0["stage"] == 3.0 and s0["plane"] == "transverse", a
    assert s0["present"] == ["term_b"] and s0["absent"] == ["term_a"] and s0["not_in_field"] == ["term_c"], s0
    assert s0["not_identified"] == ["term_e"] and s0["adjacent"] == [["term_b", "term_d"]] and s0["rois"] == ["roi_0.geojson"]
    assert s1["present"] == ["term_a"] and s1["adjacent"] == [["term_a", "term_f"]] and s1["absent"] == []
    js = {"sections": [dict(section=0, plane="transverse", stage=3, present=["TERM_B"], absent=["term_a"], not_in_field=["term_c"],
                            not_identified=["term_e"], adjacent=[["term_b", "term_d"]], rois=["roi_0.geojson"], note="synthetic"),
                       dict(section=1, plane="transverse", stage=6, present=["term_a"], adjacent=["term_a|term_f"])]}
    aj = G.load_anatomy(_write(f"{d}/anat.json", json.dumps(js)), cat)
    assert aj["sections"] == a["sections"], "JSON and TSV anatomy files differ"
    syn = G.load_anatomy(anatomy_tsv(d, ["0\t\t\t\tterm_a_one\t\t\t\t\t"], "syn.tsv"), cat)
    assert syn["sections"][0]["absent"] == ["term_a1"], syn                # a synonym resolves to its term
    bad = ANAT_HEAD.rstrip("\n") + "\textra\n" + "\n".join([
        "0\t\t\t\t\t\t\t\t\t\t",
        "x1\t\t\t\t\t\t\t\t\t\t",                                          # section not an integer
        "1.5\t\t\t\t\t\t\t\t\t\t",                                         # nor this
        "0\t\t\t\t\t\t\t\t\t\t",                                           # a section twice
        "2\t\tearly\t\t\t\t\t\t\t\t",                                      # stage not a number
        "3\t\t\tterm_zz\t\t\t\t\t\t\t",                                    # not a catalog term
        "4\t\t\tterm_b\tterm_b\t\t\t\t\t\t",                               # present and absent
        "5\t\t\tterm_a_one\tterm_a\t\t\t\t\t\t",                           # child present, parent absent
        "6\t\t\t\t\t\t\tterm_b\t\t\t",                                     # adjacency not a pair
        "7\t\t\t\t\t\t\tterm_b|TERM_B\t\t\t"])                             # a pair naming one term
    refuses(lambda: G.load_anatomy(_write(f"{d}/bad.tsv", bad + "\n"), cat), "unknown field", "'extra'", "'x1' is not an integer",
            "'1.5' is not an integer", "(section 0): listed twice", "'early' is not a number", "'term_zz' is not a catalog term",
            "'term_b' is both present and absent", "'term_a' is absent but its child 'term_a1' is present",
            "['term_b'] are not pairs", "names one term")
    refuses(lambda: G.load_anatomy(_write(f"{d}/b.json", json.dumps({"sections": "x"})), cat), "JSON anatomy")
    refuses(lambda: G.load_anatomy(_write(f"{d}/b.tsv", ANAT_HEAD), cat), "no section")
    return a


def test_gate(d, cat, anat_path):
    view, doc = build_doc(d)
    lp = f"{view}/labels_syn.json"
    sec_only0 = anatomy_tsv(d, ["0\t\t\t\t\t\t\t\t\t"], "only0.tsv")
    refuses(lambda: G.run(view, "syn", sec_only0, cat, 2, profile=PUP), "build sections [1] have no anatomy row")
    extra = anatomy_tsv(d, ["0\t\t\t\t\t\t\t\t\t", "1\t\t\t\t\t\t\t\t\t", "7\t\t\t\t\t\t\t\t\t"], "extra.tsv")
    refuses(lambda: G.run(view, "syn", extra, cat, 2, profile=PUP), "anatomy sections [7] are not in the build [0, 1, 2]")
    with_2 = anatomy_tsv(d, ["0\t\t\t\t\t\t\t\t\t", "1\t\t\t\t\t\t\t\t\t", "2\t\t\t\t\t\t\t\t\t"], "with2.tsv")
    G.check_sections(G.load_anatomy(with_2, cat), doc)                     # a section with hexagons but no region may have a row
    # a section array stored as 2-byte ids decodes (as 4-byte) to the wrong ids and the wrong count: refused, not read
    s = G._decode(doc["sec"], "<i4")
    s2 = np.concatenate([s, s[-1:]]) if len(s) % 2 else s
    refuses(lambda: G.check_sections(G.load_anatomy(with_2, cat), dict(doc, sec=b64(s2, "<i2"))), "sec decodes to",
            f"not n = {doc['n']}")
    assert G.build_sections(doc) == [0, 1]
    label_round(view, {"region_tree": {"0": "term_a1", "1": "term_b",
                                       "2": {"label": "region two", "evidence": "genes: g4 | term: term_d | round 1"},
                                       "3": "TERM_A", "4": "term_e", "5": "term_e", "6": "term_c", "7": "unknown",
                                       "8": "free text label"},
                       "factor": {"0": "term_a"}, "domain": {"0": "term_a", "1": "term_a"}}, 1)
    before = open(lp).read()
    out = f"{d}/gate_dry.json"
    with QUIET(io.StringIO()):
        rep = G.run(view, "syn", anat_path, cat, 2, out=out, adjacency=True, dry_run=True, profile=PUP)
    assert open(lp).read() == before, "a dry run wrote the labels file"
    first = open(out).read()
    with QUIET(io.StringIO()):
        G.run(view, "syn", anat_path, cat, 2, out=out, adjacency=True, dry_run=True, profile=PUP)
    assert open(out).read() == first, "the report is not deterministic"
    by = {it["id"]: it for it in rep["items"] if it["kind"] == "region_tree"}
    dom = {it["id"]: it for it in rep["items"] if it["kind"] == "domain"}
    assert rep["counts"]["contradicted"] == 2 and rep["counts"]["not_contradicted"] == 7 and rep["counts"]["unresolved"] == 1
    assert rep["counts"]["skipped"] == {"unknown": 1, "not gated": 1}, rep["counts"]
    assert dom["0"]["status"] == "contradicted" and dom["0"]["sections"] == [0] and dom["1"]["status"] == "not_contradicted", dom
    assert "adjacency" not in dom["1"], dom["1"]                           # adjacency is between regions only
    assert "7" not in by and by["8"]["status"] == "unresolved" and by["8"]["term"] is None
    r0 = by["0"]
    assert r0["status"] == "contradicted" and r0["contradicted"] == [[0, "term_a"]] and r0["term_from"] == "label", r0
    assert by["1"]["status"] == "not_contradicted" and by["1"]["present"] == [0] and by["1"]["reason"].startswith("listed present")
    r2 = by["2"]
    assert r2["term"] == "term_d" and r2["term_from"] == "declared term" and r2["status"] == "not_contradicted", r2
    r3 = by["3"]                                                           # absent in section 0, present in section 1
    assert r3["term"] == "term_a" and r3["status"] == "not_contradicted" and r3["sections"] == [0, 1], r3
    assert any("absent in section(s) [0] only" in w for w in r3["warnings"]), r3["warnings"]
    r4 = by["4"]                                                           # not identified: no evidence of absence
    assert r4["status"] == "not_contradicted" and r4["reason"] == "not described in its section(s)" and r4["warnings"] == [
        "adjacency: touches no region carrying ['term_b'] (carriers [1])"], r4
    assert any("stage 6 outside 'term_e'" in w for w in by["5"]["warnings"]), by["5"]["warnings"]
    r6 = by["6"]
    assert r6["status"] == "not_contradicted" and r6["not_in_field"] == [[0, "term_c"]], r6   # warns, never fails
    assert r6["warnings"] == ["not in field in section(s) 0 (term_c)"], r6["warnings"]
    adj = {i: by[i]["adjacency"]["verdict"] for i in by if "adjacency" in by[i]}
    assert adj == {"1": "touches", "2": "touches", "3": "untestable", "4": "no expected neighbour touches",
                   "5": "no expected neighbour touches"}, adj
    # term_b lists no neighbour itself: term_d through the anatomy pair, term_e through term_e's catalog row (read both ways)
    assert by["1"]["adjacency"]["expected"] == ["term_d", "term_e"] and by["2"]["adjacency"]["expected"] == ["term_b"]
    odd = dict(cat, terms=[dict(t, adjacent=["term_zz"]) if t["term"] == "term_f" else t for t in cat["terms"]])
    refuses(lambda: G.run(view, "syn", anat_path, odd, 2, adjacency=True, dry_run=True, profile=PUP), "'term_f' lists adjacent 'term_zz'")
    with QUIET(io.StringIO()):
        G.run(view, "syn", anat_path, odd, 2, dry_run=True, profile=PUP)                # read only with --adjacency
    assert rep["recommendations"] == [] and rep["dry_run"] is True
    # the real pass: contradicted -> unknown, checks recorded
    with QUIET(io.StringIO()):
        rep = G.run(view, "syn", anat_path, cat, 2, profile=PUP)
    L = json.load(open(lp))["labels"]["region_tree"]
    e0 = L["0"]
    assert e0["label"] == "unknown" and e0["prev"] == "term_a1" and e0["pass"] == 2 and e0["confidence"] == "anatomy_gate", e0
    assert [h["label"] for h in e0["history"]] == ["term_a1", "unknown"], e0["history"]
    assert e0["checks"] == [{"pass": 2, "label": "term_a1", "confidence": "anatomy_gate:contradicted",
                             "evidence": f"term=term_a1 | sections=0 | absent in section(s) 0 (term_a) | anatomy "
                                         f"{rep['anatomy']['sha256'][:12]}"}], e0["checks"]
    assert L["1"]["label"] == "term_b" and L["1"]["checks"][0]["confidence"] == "anatomy_gate:not_contradicted"
    assert L["3"]["label"] == "TERM_A" and "checks" not in L["8"] and "checks" not in L["7"]
    assert json.load(open(lp))["labels"]["factor"]["0"]["label"] == "term_a"   # factor labels are not gated
    D = json.load(open(lp))["labels"]["domain"]                             # fine-domain tags are, over their own sections
    assert D["0"]["label"] == "unknown" and D["0"]["prev"] == "term_a" and D["1"]["label"] == "term_a", D
    # persistent: re-proposed through a synonym and contradicted again
    label_round(view, {"region_tree": {"0": "term_a_one"}}, 3)
    lines = io.StringIO()
    with QUIET(lines):
        rep = G.run(view, "syn", anat_path, cat, 4, profile=PUP)
    rec = [ln for ln in lines.getvalue().splitlines() if ln.startswith("RECOMMEND")]
    assert len(rec) == 1 and "term 'term_a1'" in rec[0] and "in 2 passes [2, 4]" in rec[0] and "nothing was changed" in rec[0], rec
    assert rep["persistent"] == [{"by": "term", "term": "term_a1", "passes": [2, 4], "items": ["region_tree:0"]}], \
        rep["persistent"]
    with QUIET(io.StringIO()):
        assert G.run(view, "syn", anat_path, cat, 5, persist=3)["recommendations"] == []   # label already unknown: no new fail
    # re-proposed as a sibling (term_a2: its parent term_a is still absent): no term fails twice, the region does
    label_round(view, {"region_tree": {"0": "term_a2"}}, 6)
    lines = io.StringIO()
    with QUIET(lines):
        rep = G.run(view, "syn", anat_path, cat, 7, profile=PUP)
    rec = [ln for ln in lines.getvalue().splitlines() if ln.startswith("RECOMMEND")]
    assert rep["persistent"][1] == {"by": "region", "item": "region_tree:0", "terms": ["term_a1", "term_a2"],
                                    "passes": [2, 4, 7]} and len(rep["persistent"]) == 2, rep["persistent"]
    assert len(rec) == 2 and "region region_tree:0" in rec[1] and "under terms ['term_a1', 'term_a2']" in rec[1], rec
    # refusals write nothing
    before = open(lp).read()
    refuses(lambda: G.run(view, "syn", anat_path, cat, 0), "pass")
    refuses(lambda: G.run(view, "syn", anat_path, cat, 6, persist=0), "persist")
    L = json.load(open(lp))
    L["labels"]["region_tree"]["1"]["checks"].append({"pass": 9, "label": "x", "confidence": "anatomy_gate:contradicted",
                                                      "evidence": "hand edit"})
    _write(f"{d}/hand.json", json.dumps(L))
    os.replace(lp, f"{d}/keep.json")
    shutil.copy(f"{d}/hand.json", lp)
    refuses(lambda: G.run(view, "syn", anat_path, cat, 6, profile=PUP), "'hand edit'", "expected 'term=<T>")
    os.replace(f"{d}/keep.json", lp)
    assert open(lp).read() == before
    build_doc(d, build="b0002")                                            # the labels are of b0001
    refuses(lambda: G.run(view, "syn", anat_path, cat, 6, out=f"{d}/never.json", profile=PUP), "not this build")
    assert not os.path.exists(f"{d}/never.json") and open(lp).read() == before
    build_doc(d)
    return view


def test_cli(d, cat_path, anat_path, view):
    out = io.StringIO()
    with QUIET(out):
        assert G.main(["check", "--anatomy", anat_path, "--catalog", cat_path, "--view", view, "--name", "syn"]) == 0
    s = out.getvalue()
    assert "ANATOMY_OK 2 sections, absent 1, not in field 1, adjacency pairs 2; sections match build b0001" in s, s
    p = f"{d}/cli_gate.json"
    out = io.StringIO()
    with QUIET(out):
        assert G.main(["run", "--view", view, "--name", "syn", "--anatomy", anat_path, "--catalog", cat_path, "--pass", "7",
                       "--out", p, "--adjacency", "--dry-run", "--profile", "pup_xenium5k"]) == 0
    assert "ANATOMY_GATE name=syn build=b0001 pass=7" in out.getvalue() and "DRY-RUN" in out.getvalue(), out.getvalue()
    rep = json.load(open(p))
    assert rep["pass_no"] == 7 and rep["settings"] == {"persist": 2, "adjacency": True}, rep["settings"]


def test_no_profile(d, cat, anat_path, view):
    """No profile and no --persist: the run refuses before reading or writing anything, naming anatomy_gate.persist_passes."""
    lp = f"{view}/labels_syn.json"
    before = open(lp).read()
    for call in (lambda: G.run(view, "syn", anat_path, cat, 8, dry_run=True),
                 lambda: G.run(view, "syn", anat_path, cat, 8, profile=profiles.Profile.none()),
                 lambda: G.persistent([])):
        try:
            call()
        except profiles.ProfileRequired as e:
            assert "anatomy_gate.persist_passes" in str(e) and "--profile" in str(e), str(e)
        else:
            raise AssertionError("no profile: expected ProfileRequired")
    assert open(lp).read() == before
    with QUIET(io.StringIO()):                                            # an explicit persist needs no profile
        assert G.run(view, "syn", anat_path, cat, 8, persist=2, dry_run=True)["settings"]["persist"] == 2
    assert PUP.get("anatomy_gate", "persist_passes") == 2 == profiles.load("mosta_stereoseq").get("anatomy_gate", "persist_passes")


def main():
    tmp = tempfile.mkdtemp()
    t0 = time.time()
    try:
        cat_path = catalog_tsv(tmp)
        cat = C.load_catalog(cat_path)
        test_anatomy(tmp, cat)
        anat_path = anatomy_tsv(tmp)
        view = test_gate(tmp, cat, anat_path)
        test_cli(tmp, cat_path, anat_path, view)
        test_no_profile(tmp, cat, anat_path, view)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_anatomy_gate ({time.time() - t0:.1f}s): TSV = JSON anatomy, synonyms resolve, every anatomy error refused "
          f"together, sections must match the build both ways; a child of an absent term -> unknown with prev, history and an "
          f"independent check; present / declared term / not identified pass as not contradicted; not in field and a "
          f"one-of-two-sections absence warn, never fail; stage window warns; unknown skipped, unresolved unchecked; adjacency "
          f"touches / warns / untestable; fine-domain tags gated; RECOMMEND exactly at 2 passes, per term and per region "
          f"(sibling re-proposal); dry run, refusals and another build write nothing; "
          f"deterministic report; CLI")


if __name__ == "__main__":
    main()
