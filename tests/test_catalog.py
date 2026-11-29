#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-18 with cartoagent_lite/catalog.py. OFFLINE and synthetic: term names (term_*), genes
#   (g<i>) and a hand-written annotview build document generated here. SKIPS (exit 0) when numpy/pandas are absent.
"""cartoagent_lite.catalog on synthetic data.

  - catalog: a TSV and the same catalog as JSON load to the same terms; one file with every error (unknown column, empty term,
    duplicate term, synonym naming another term, unknown parent, parent cycle, no positive marker, a gene both positive and
    negative, a stage that is not a number, min > max, an adjacent name that is no term, a term adjacent to itself) refuses
    naming each of them; a JSON stage [min, max] loads, and refuses beside stage_min
  - universe: a model.tsv header is skipped, a plain list loads, a duplicate (also up to case) refuses
  - overlap: hyper_tail equals a brute-force count over every draw on small universes; a term with more positive hits ranks
    first; a positive hit that also hits a negative marker scores lower than the same hit without one; off-panel markers are
    dropped before K and counted; a term with no marker on panel never hits; the stage flag marks, never drops; case-insensitive
  - evidence: round 0 holds factor and program packets only, no label, no home / abroad; round 1 adds region and domain
    packets, current labels and home / abroad with their lights (presence rule v1: program supported green, genes only amber,
    no qualifying core evidence red, unassessable grey, from presence_v1 when the table has it; pre-v1 tables: GENUINE green,
    MIDDLE / INCONCLUSIVE amber, ECHO-n / AMBIENT-DECLARED red), the terms the anatomy gate rejected per region, and per factor / program the regions listing it;
    --kinds keeps only the kinds asked for; an unknown verdict, a program of another model, a build tier whose verdict differs
    from pair_verdicts.tsv, a universe missing a build gene, round 1 without verdicts and region kinds at round 0 refuse; two
    runs write identical files
  - merge: cited genes keep the confidence, no cited gene leaves the name provisional, the pass lands in labels_<name>.json
    through annotview.merge_labels (history, prev); a gene outside the item's evidence, another build, another round, a region
    against round-0 packets, an unknown field, an empty label, a confidence the tools reserve (stale, combined, anatomy_gate)
    and a '|' in term, note or sources refuse and write nothing; an independent check leaves the
    label; the CLI runs check, evidence and merge

Run: python3 tests/test_catalog.py
"""
import contextlib
import io
import itertools
import json
import math
import os
import shutil
import sys
import tempfile
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np  # noqa: F401
    import pandas as pd
except ImportError:
    print("SKIP test_catalog: numpy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import catalog as C  # noqa: E402
import functools  # noqa: E402

PUP = "pup_xenium5k"                                  # the profile these expectations were written under (top_terms 5)
EV = functools.partial(C.evidence, profile=PUP)
OV = functools.partial(C.overlap, profile=PUP)
QUIET = contextlib.redirect_stdout
GENES = [f"g{i}" for i in range(60)]
HEAD = "term\tparent\tsynonyms\tpositive\tnegative\tstage_min\tstage_max\tlocation\tadjacent\tsources\n"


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
    rows = ["term_a\t\tterm_alpha\tg0;g1;g2;g3\tg50\t2\t6\tcore\tterm_b\tsource one",
            "term_b\t\t\tg0;g40;g41\tg1\t\t\t\t\t",
            "term_c\tterm_a\t\tg2;G3;g30;zz_off\t\t5\t9\t\t\t",           # G3: matched case-insensitively; zz_off off panel
            "term_d\t\t\tg10;g11;g12\t\t\t\t\t\t",
            "term_off\t\t\tzz1;zz2\t\t\t\t\t\t"]                               # no marker on panel: untestable
    return _write(f"{d}/cat.tsv", HEAD + "\n".join(rows) + "\n")


def build_doc(d):
    """A minimal annotview build: 4 domain-seed factors, 3 fine programs, one tree layer of 2 regions, 2 fine domains."""
    tg = lambda gs: [[g, 0.1] for g in gs]
    doc = dict(name="syn", build="b0001", n=10,
               factors={"0": dict(top=tg(["g0", "g1", "g2"]), specific=tg(["g3", "g0"])),
                        "1": dict(top=tg(["g0", "g40"]), specific=tg(["g41", "g1"])),
                        "2": dict(top=tg(["g10", "g11"]), specific=tg(["g12"])),
                        "3": dict(top=tg(["g20"]), specific=[], technical=True)},
               programs={"0": dict(top=tg(["g2", "g3"]), specific=tg(["g30"]),
                                   home={"fine": dict(verdict="GENUINE", kept=True, hex=10)}),
                         "1": dict(top=tg(["g10"]), specific=tg(["g11"]),
                                   home={"coarse": dict(verdict="INCONCLUSIVE", kept=False, hex=4)}),
                         "2": dict(top=tg(["g20"]), specific=tg(["g21"]), home={})},
               regions={"tree": {"0": dict(hex=6, sections=[0, 1], comp=[[0, 0.5], [1, 0.2]], genes=tg(["g1", "g2", "g3"]),
                                           programs=[[0, 0.7]], fine_domains=[0]),
                                 "1": dict(hex=4, sections=[1], comp=[[2, 0.6]], genes=tg(["g10", "g12"]),
                                           programs=[[1, 0.5], [2, 0.3]], fine_domains=[1])}},
               fine_domains=[dict(id=0, kind="small", unit="T001", program=0, hex=3, sections=[0], region={"tree": 0}),
                             dict(id=1, kind="rescued", unit="L1.0", program=1, hex=2, sections=[1], region={"tree": 1})],
               settings={})
    os.makedirs(f"{d}/view", exist_ok=True)
    json.dump(doc, open(f"{d}/view/syn.json", "w"))
    return f"{d}/view", doc


def verdicts_tsv(d, extra=()):
    rows = [(0, "T0", "GENUINE", 3.0, 0.4), (0, "P3", "ECHO-2", 1.5, 0.05), (0, "L1", "MIDDLE", 2.5, 0.1),
            (1, "CF1", "INCONCLUSIVE", 2.0, 0.2), (2, "T2", "AMBIENT-DECLARED", "", "")] + list(extra)
    p = f"{d}/pair_verdicts.tsv"
    pd.DataFrame(rows, columns=["factor", "bed", "verdict", "enrichment", "residency"]).to_csv(p, sep="\t", index=False)
    return p


def test_catalog(d):
    cat = C.load_catalog(catalog_tsv(d))
    T = {t["term"]: t for t in cat["terms"]}
    assert list(T) == ["term_a", "term_b", "term_c", "term_d", "term_off"]
    a = T["term_a"]
    assert a["positive"] == ["g0", "g1", "g2", "g3"] and a["negative"] == ["g50"] and a["synonyms"] == ["term_alpha"], a
    assert a["stage"] == [2.0, 6.0] and a["location"] == "core" and a["adjacent"] == ["term_b"] and a["sources"] == ["source one"]
    assert T["term_c"]["parent"] == "term_a" and T["term_b"]["stage"] is None and T["term_b"]["parent"] is None
    js = dict(terms=[dict(term=t["term"], parent=t["parent"], synonyms=t["synonyms"], positive=t["positive"],
                          negative=t["negative"], location=t["location"], adjacent=t["adjacent"], sources=t["sources"],
                          **({"stage": t["stage"]} if t["stage"] else {})) for t in cat["terms"]])
    cj = C.load_catalog(_write(f"{d}/cat.json", json.dumps(js)))
    assert cj["terms"] == cat["terms"], "JSON and TSV catalogs differ"
    bad = HEAD.rstrip("\n") + "\textra\n" + "\n".join([
        "term_a\t\t\tg0\t\t\t\t\t\t\t",
        "\t\t\tg1\t\t\t\t\t\t\t",                       # empty term
        "term_a\t\t\tg2\t\t\t\t\t\t\t",                 # duplicate term
        "term_b\t\tTERM_A\tg3\t\t\t\t\t\t\t",           # synonym naming another term (case-insensitive)
        "term_c\tnope\t\tg4\t\t\t\t\t\t\t",             # unknown parent
        "term_d\tterm_e\t\tg5\t\t\t\t\t\t\t",           # cycle d -> e -> d
        "term_e\tterm_d\t\tg6\t\t\t\t\t\t\t",
        "term_f\t\t\t\t\t\t\t\t\t\t",                   # no positive marker
        "term_g\t\t\tg7;g8\tG8\t\t\t\t\t\t",            # both positive and negative
        "term_h\t\t\tg9\t\tearly\t\t\t\t\t",            # stage not a number
        "term_i\t\t\tg9\t\t7\t3\t\t\t\t",               # min > max
        "term_j\t\t\tg1, g2\t\t\t\t\t\t\t",             # a comma-separated cell: one marker that would never match
        "term_k\t\t\tg9\t\t\t\t\tnope_adj\t\t",         # adjacent naming no term
        "term_l\t\t\tg9\t\t\t\t\tTERM_L\t\t"])          # adjacent naming the term itself
    e = refuses(lambda: C.load_catalog(_write(f"{d}/bad.tsv", bad + "\n")), "unknown field", "'extra'", "empty term",
                "comma or a space ['g1, g2']", "adjacent ['nope_adj'] name no term", "adjacent names the term itself",
                "already names term 'term_a'", "unknown parent 'nope'", "parent cycle", "no positive marker",
                "both positive and negative ['G8']", "'early' is not a number", "stage_min 7 > stage_max 3")
    assert e.count("already names") == 2, e                                  # the duplicate term and the synonym
    refuses(lambda: C.load_catalog(_write(f"{d}/b.json", json.dumps({"terms": [{"term": "x", "positive": ["g1"],
                                                                                "stage": [1]}]}))), "[min, max]")
    refuses(lambda: C.load_catalog(_write(f"{d}/b1.json", json.dumps({"terms": [{"term": "x", "positive": ["g1"], "stage": [1, 4],
                                                                                 "stage_min": 2}]}))), "both given")
    refuses(lambda: C.load_catalog(_write(f"{d}/b2.json", json.dumps({"terms": "x"}))), "JSON catalog")
    refuses(lambda: C.load_catalog(_write(f"{d}/b3.tsv", HEAD)), "no term")
    return cat


def test_universe(d):
    model = _write(f"{d}/model.tsv", "Feature\t0\t1\n" + "".join(f"{g}\t1.0\t2.0\n" for g in GENES))
    assert C.read_universe(model) == GENES
    assert C.read_universe(_write(f"{d}/u.txt", "gene\ng1\ng2\n")) == ["g1", "g2"]
    assert C.read_universe(_write(f"{d}/u2.txt", "g1\ng2\n")) == ["g1", "g2"]
    refuses(lambda: C.read_universe(_write(f"{d}/u3.txt", "g1\ng1\n")), "duplicate")
    refuses(lambda: C.read_universe(_write(f"{d}/u4.txt", "g1\nG1\n")), "duplicate", "'g1' / 'G1'")
    refuses(lambda: C.read_universe(_write(f"{d}/u5.txt", "gene\n")), "no gene")
    return model


def test_overlap(cat):
    for N, K, n in ((8, 3, 4), (9, 4, 5), (7, 0, 3), (6, 6, 2)):          # exact tail = brute force over every draw
        succ = set(range(K))
        draws = list(itertools.combinations(range(N), n))
        for h in range(0, min(K, n) + 1):
            want = sum(len(succ & set(s)) >= h for s in draws) / len(draws)
            p, lp = C.hyper_tail(h, N, K, n)
            assert abs(p - want) < 1e-12 and abs(lp - (-math.log10(want))) < 1e-9, (N, K, n, h, p, want)
    p, lp = C.hyper_tail(200, 20000, 200, 200)                              # far below double range: -log10 p stays finite
    want = sum(math.log10(v) for v in range(19801, 20001)) - sum(math.log10(v) for v in range(1, 201))   # log10 C(20000, 200)
    assert p == 0.0 and abs(lp - want) < 1e-6 and lp > 400, (p, lp, want)
    refuses(lambda: C.hyper_tail(1, 5, 6, 2), "need")
    hits = OV(["g0", "g1", "g2", "G3"], cat, GENES)
    by = {h["term"]: h for h in hits}
    assert [h["term"] for h in hits][0] == "term_a" and "term_off" not in by and "term_d" not in by, hits
    a = by["term_a"]
    assert a["h"] == 4 and a["K"] == 4 and a["n"] == 4 and a["N"] == 60 and a["genes"] == ["g0", "g1", "g2", "G3"], a
    assert a["neg_genes"] == [] and a["p_neg"] == 1.0 and a["off_panel"] == 0 and a["in_window"] is None
    assert a["location"] == "core" and by["term_c"]["location"] == "", a                 # the catalog location rides along
    c = by["term_c"]
    assert c["K"] == 3 and c["off_panel"] == 1 and c["h"] == 2 and c["parent"] == "term_a", c   # zz_off dropped before K
    b = by["term_b"]                                                       # g0 hits; g1 hits its negative marker
    assert b["h"] == 1 and b["neg_genes"] == ["g1"] and b["p_neg"] < 1, b
    plain = OV(["g0", "g9", "g8", "g7"], cat, GENES)              # the same one positive hit, no negative hit
    pb = {h["term"]: h for h in plain}["term_b"]
    assert pb["h"] == 1 and pb["neg_genes"] == [] and b["score"] < pb["score"], (b, pb)
    assert OV(["g0", "g1", "g2", "G3"], cat, GENES, top=1) == hits[:1]
    w = {h["term"]: h["in_window"] for h in OV(["g0", "g1", "g2", "g3"], cat, GENES, stage=8)}
    assert w == {"term_a": False, "term_c": True, "term_b": None}, w      # flagged, never dropped
    assert OV(["zz1", "zz2"], cat, GENES) == []                     # query genes off the universe are cut first
    assert OV(["g0", "g1", "g2", "g3"], cat, GENES) == OV(["g3", "g2", "g1", "g0"], cat, GENES), "order-dependent"


def test_evidence(d, cat, model):
    view, doc = build_doc(d)
    vt = verdicts_tsv(d)
    p0 = f"{d}/packets_r0.json"
    with QUIET(io.StringIO()):
        pk = EV(view, "syn", cat, model, 0, p0)
    assert set(pk["items"]) == {"factor", "program"}, list(pk["items"])
    assert pk["build"] == "b0001" and pk["round"] == 0 and pk["universe"]["n"] == 60 and pk["catalog"]["terms"] == 5
    f0 = pk["items"]["factor"]["0"]
    assert f0["evidence_genes"] == ["g0", "g1", "g2", "g3"] and f0["catalog"][0]["term"] == "term_a", f0
    assert pk["items"]["factor"]["3"]["technical"] is True
    for it in list(pk["items"]["factor"].values()) + list(pk["items"]["program"].values()):
        assert not {"label", "home", "abroad", "home_tiers"} & set(it), sorted(it)
    first = open(p0).read()
    with QUIET(io.StringIO()):
        EV(view, "syn", cat, model, 0, p0)
    assert open(p0).read() == first, "evidence is not deterministic"
    refuses(lambda: EV(view, "syn", cat, model, 1, f"{d}/x.json"), "--verdicts")
    refuses(lambda: EV(view, "syn", cat, GENES[:30], 0, f"{d}/x.json"), "not in the universe", "g40")
    refuses(lambda: EV(view, "syn", cat, model, 1, f"{d}/x.json", verdicts=verdicts_tsv(d, [(9, "T9", "GENUINE", 1, 1)])),
            "[9]", "another fine model")
    refuses(lambda: EV(view, "syn", cat, model, 1, f"{d}/x.json", verdicts=verdicts_tsv(d, [(1, "P2", "MAYBE", 1, 1)])),
            "'MAYBE'", "no traffic light")
    assert all(C.light(old) == C.light(new) == "red" for old, new in C.NOT_PROGRAM.items())   # legacy and current codes agree
    assert [C.light(v) for v in ("GENUINE", "MIDDLE", "INCONCLUSIVE", "ECHO-3", "AMBIENT-DECLARED", "EYES")] == \
        ["green", "amber", "amber", "red", "red", "red"]       # EYES: every verdict home_check can write has a light
    # presence rule v1: one light per label; a v1 table is lit from presence_v1, never from its pre-v1 record code
    assert [C.light(v) for v in ("program supported", "genes only", "no qualifying core evidence", "unassessable")] == \
        ["green", "amber", "red", "grey"]
    refuses(lambda: C.light("genes only: Tnfsf11"), "no traffic light")     # the gene list is a separate column, never in the label
    v1t = f"{d}/pv_v1.tsv"
    open(v1t, "w").write("factor\tbed\tverdict\tpresence_v1\tenrichment\tresidency\n0\tT0\tGENUINE\tgenes only\t9\t0.5\n"
                         "0\tP3\tNOTPROG-TAIL\tno qualifying core evidence\t2\t0.1\n0\tL1\tGENUINE\tprogram supported\t3\t0.2\n")
    ha = C.home_abroad(v1t, [0, 1])[0]
    assert [(e["bed"], e["verdict"], e["presence"], e["light"]) for e in ha["home"]] == [("T0", "GENUINE", "genes only", "amber")], ha
    assert [(e["bed"], e["light"]) for e in ha["abroad"]] == [("L1", "green"), ("P3", "red")], ha["abroad"]
    assert C.row_light({"verdict": "GENUINE"}) == "green" and C.row_light({"verdict": "GENUINE", "presence": "unassessable"}) == "grey"
    refuses(lambda: EV(view, "syn", cat, model, -1, f"{d}/x.json"), "round")
    assert not os.path.exists(f"{d}/x.json")
    refuses(lambda: EV(view, "syn", cat, model, 1, f"{d}/x.json", verdicts=verdicts_tsv(d, [(0, "T0", "MIDDLE", 1, 1)])),
            "program 0 T0", "two home-check runs")                         # the build's tier says GENUINE
    refuses(lambda: EV(view, "syn", cat, model, 0, f"{d}/x.json", kinds=["region"]), "round 0: factor, program only")
    refuses(lambda: EV(view, "syn", cat, model, 0, f"{d}/x.json", kinds=["regions"]), "choose from")
    vt = verdicts_tsv(d)
    gate = {"pass": 2, "label": "term_a", "confidence": "anatomy_gate:contradicted",
            "evidence": "term=term_a | sections=0,1 | absent in section(s) 0 (term_a), 1 (term_a) | anatomy 000000000000"}
    json.dump({"name": "syn", "build": "b0001", "labels": {
        "factor": {"0": {"label": "name zero", "confidence": "high"}},
        "region_tree": {"0": {"label": "unknown", "confidence": "anatomy_gate", "checks": [gate]}}}},
        open(f"{view}/labels_syn.json", "w"))
    p1 = f"{d}/packets_r1.json"
    with QUIET(io.StringIO()):
        pk1 = EV(view, "syn", cat, model, 1, p1, verdicts=vt)
    assert set(pk1["items"]) == {"factor", "program", "region_tree", "domain"}, list(pk1["items"])
    unk = {"label": "unknown", "confidence": "anatomy_gate"}
    r0 = pk1["items"]["region_tree"]["0"]
    assert r0["label"] == unk and r0["rejected"] == [{"term": "term_a", "pass": 2}], r0      # the gate's rejection is shown
    assert pk1["items"]["region_tree"]["1"]["rejected"] == [] and pk1["items"]["domain"]["0"]["rejected"] == []
    assert pk1["items"]["program"]["0"]["regions"] == [["tree", 0, 0.7, unk]], pk1["items"]["program"]["0"]["regions"]
    assert pk1["items"]["factor"]["2"]["regions"] == [["tree", 1, 0.6, None]] and pk1["items"]["factor"]["3"]["regions"] == []
    with QUIET(io.StringIO()):
        tags = EV(view, "syn", cat, model, 1, f"{d}/tags.json", verdicts=vt, kinds=["region", "domain"])
        names = EV(view, "syn", cat, model, 1, f"{d}/names.json", verdicts=vt, kinds=["program", "factor"])
    assert set(tags["items"]) == {"region_tree", "domain"} and set(names["items"]) == {"factor", "program"}
    assert names["settings"]["kinds"] == ["factor", "program"] and names["items"] == {k: pk1["items"][k] for k in names["items"]}
    assert pk1["items"]["factor"]["0"]["label"] == {"label": "name zero", "confidence": "high"}
    assert pk1["items"]["factor"]["1"]["label"] is None
    p0i = pk1["items"]["program"]["0"]
    assert [(e["bed"], e["light"]) for e in p0i["home"]] == [("T0", "green")], p0i["home"]
    assert [(e["bed"], e["verdict"], e["light"]) for e in p0i["abroad"]] == [("L1", "MIDDLE", "amber"), ("P3", "ECHO-2", "red")]
    assert p0i["home_tiers"]["fine"]["light"] == "green"
    assert pk1["items"]["program"]["1"]["home"][0]["light"] == "amber"
    p2 = pk1["items"]["program"]["2"]["home"][0]
    assert p2["light"] == "red" and p2["enrichment"] is None, p2
    assert r0["comp"][0] == [0, 0.5, {"label": "name zero", "confidence": "high"}] and r0["comp"][1][2] is None, r0["comp"]
    assert r0["catalog"][0]["term"] == "term_a" and r0["catalog"][0]["genes"] == ["g1", "g2", "g3"], r0["catalog"]
    assert r0["evidence_genes"][:3] == ["g1", "g2", "g3"] and "g41" in r0["evidence_genes"] and "g30" in r0["evidence_genes"]
    dm = pk1["items"]["domain"]["1"]
    assert dm["program"] == 1 and dm["evidence_genes"] == ["g10", "g11"] and dm["region"] == {"tree": 1}, dm
    json.dump({"name": "syn", "build": "other", "labels": {"factor": {"0": {"label": "x"}}}}, open(f"{view}/labels_syn.json", "w"))
    refuses(lambda: EV(view, "syn", cat, model, 1, f"{d}/x.json", verdicts=vt), "not this build")
    os.remove(f"{view}/labels_syn.json")
    return view, p0, p1


def test_merge(d, view, p0, p1):
    lp = f"{view}/labels_syn.json"
    prop = lambda items, rnd=0, build="b0001": {"name": "syn", "build": build, "round": rnd, "proposals": items}
    good = prop({"factor": {"0": {"label": "tissue a program", "genes": ["G3", "g0"], "term": "term_a", "confidence": "medium",
                                  "sources": ["catalog"], "note": "top hit"},
                            "2": {"label": "unknown"}},
                 "program": {"0": {"label": "program zero", "genes": ["g30"]}}})
    with QUIET(io.StringIO()):
        cov, prov = C.merge(view, "syn", p0, good, 1)
    assert prov == {"factor": ["2"]} and cov["factor"] == "2 / 4", (cov, prov)
    L = json.load(open(lp))["labels"]
    f0 = L["factor"]["0"]
    assert f0["label"] == "tissue a program" and f0["confidence"] == "medium" and f0["pass"] == 1, f0
    assert f0["evidence"].startswith("genes: g3, g0 | term: term_a | sources: catalog | note: top hit | round 0"), f0["evidence"]
    assert L["factor"]["2"]["confidence"] == "provisional" and "none cited" in L["factor"]["2"]["evidence"]
    before = open(lp).read()
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x", "genes": ["g2"]}}}), 2),
            "factor 1", "['g2']", "not in its evidence_genes")
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x"}}}, build="b9"), 2), "build 'b9'")
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x"}}}, rnd=1), 2), "round 1")
    refuses(lambda: C.merge(view, "syn", p0, prop({"region_tree": {"0": {"label": "x"}}}), 2), "region_tree", "no packet")
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"9": {"label": "x"}}}), 2), "factor 9", "no packet")
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x", "why": "y"}}}), 2), "fields")
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": " "}}}), 2), "empty")
    refuses(lambda: C.merge(view, "syn", p0, prop({}), 2), "no proposal")
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x"}}}), 0), "pass")
    for conf in ("stale", "combined", "anatomy_gate:contradicted"):        # confidences the tools reserve
        refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x", "genes": ["g0"], "confidence": conf}}}),
                                2), f"confidence {conf!r} is reserved")
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x", "genes": ["g0"], "note": "y | term: term_b"}}}),
                            2), "'|' in ['note']")                         # a note must not declare the term the gate judges
    refuses(lambda: C.merge(view, "syn", p0, prop({"factor": {"1": {"label": "x", "genes": ["g0"], "term": "a|b",
                                                                    "sources": ["s | term: term_b"]}}}), 2), "['term', 'sources']")
    assert open(lp).read() == before, "a refused merge wrote the labels file"
    stale = dict(json.load(open(p0)), build="old")
    refuses(lambda: C.merge(view, "syn", stale, dict(prop({"factor": {"1": {"label": "x"}}}), build="old"), 2), "rebuild the packets")
    # round 1: a region name citing a gene of its listed factor; a rename keeps prev and history
    r1 = prop({"region_tree": {"0": {"label": "region zero", "genes": ["g41", "g2"]}},
               "factor": {"0": {"label": "tissue a program, revised", "genes": ["g1"]}}}, rnd=1)
    with QUIET(io.StringIO()):
        C.merge(view, "syn", p1, r1, 2)
    L = json.load(open(lp))["labels"]
    assert L["region_tree"]["0"]["label"] == "region zero" and L["region_tree"]["0"]["confidence"] == "proposed"
    f0 = L["factor"]["0"]
    assert f0["prev"] == "tissue a program" and [h["pass"] for h in f0["history"]] == [1, 2], f0
    with QUIET(io.StringIO()):                                             # an independent check leaves the label
        C.merge(view, "syn", p1, prop({"factor": {"0": {"label": "another reading", "genes": ["g0"]}}}, rnd=1), 3,
                independent=True)
    f0 = json.load(open(lp))["labels"]["factor"]["0"]
    assert f0["label"] == "tissue a program, revised" and f0["checks"][0]["label"] == "another reading", f0


def test_two_universes(d, cat, view):
    """Two models whose gene lists differ: the program fit dropped g12, g40, g41 (used only by the region model's factors
    and regions). Each packet's overlap uses its own model's universe; a gene missing from its own model's universe refuses."""
    prog = [g for g in GENES if g not in ("g12", "g40", "g41")]
    refuses(lambda: EV(view, "syn", cat, prog, 0, f"{d}/x.json"), "region model", "g12", "g40")   # one universe
    with QUIET(io.StringIO()):
        pk = EV(view, "syn", cat, prog, 1, f"{d}/two.json", verdicts=verdicts_tsv(d), region_universe=GENES)
    assert pk["universe"]["n"] == 57 and pk["region_universe"]["n"] == 60, (pk["universe"], pk["region_universe"])
    it = pk["items"]
    for kind, i, U in (("factor", "0", GENES), ("program", "0", prog), ("region_tree", "0", GENES)):
        q = C._genes_of(view and json.load(open(f"{view}/syn.json"))[kind + "s"][i]) if kind != "region_tree" else ["g1", "g2", "g3"]
        assert it[kind][i]["catalog"] == OV(q, cat, U), (kind, it[kind][i]["catalog"])
    assert it["program"]["0"]["catalog"] != OV(C._genes_of(json.load(open(f"{view}/syn.json"))["programs"]["0"]), cat,
                                                       GENES), "program overlap did not use the program universe"
    refuses(lambda: EV(view, "syn", cat, GENES, 0, f"{d}/x.json", region_universe=prog), "region model", "g40")
    refuses(lambda: EV(view, "syn", cat, [g for g in GENES if g != "g30"], 0, f"{d}/x.json", region_universe=GENES),
            "program model", "g30")
    with QUIET(io.StringIO()):                       # single universe: no region_universe recorded
        assert EV(view, "syn", cat, GENES, 0, f"{d}/one.json")["region_universe"] is None
    up, ur = _write(f"{d}/prog.txt", "\n".join(prog) + "\n"), _write(f"{d}/reg.txt", "\n".join(GENES) + "\n")
    with QUIET(io.StringIO()):
        assert C.main(["evidence", "--view", view, "--name", "syn", "--catalog", cat["path"], "--universe", up,
                       "--region-universe", ur, "--round", "0", "--out", f"{d}/two_cli.json", "--profile", PUP]) == 0
    assert json.load(open(f"{d}/two_cli.json"))["region_universe"]["n"] == 60
    # a region-only gene (in a region's genes, in no factor): the region check alone must catch it
    doc = json.load(open(f"{view}/syn.json"))
    assert all("gR" not in C._genes_of(e) for e in doc["factors"].values())
    next(iter(doc["regions"].values()))[next(iter(next(iter(doc["regions"].values()))))]["genes"].append(["gR", 1.0])
    v2 = f"{d}/view_region_only"
    os.makedirs(v2, exist_ok=True)
    json.dump(doc, open(f"{v2}/syn.json", "w"))
    refuses(lambda: EV(v2, "syn", cat, GENES + ["gR"], 0, f"{d}/x.json", region_universe=GENES), "region model", "gR")
    with QUIET(io.StringIO()):
        assert EV(v2, "syn", cat, GENES, 0, f"{d}/x.json", region_universe=GENES + ["gR"])["region_universe"]["n"] == 61


def test_cli(d, model, view):
    cp = catalog_tsv(d)
    out = io.StringIO()
    with QUIET(out):
        assert C.main(["check", "--catalog", cp, "--universe", model]) == 0
    s = out.getvalue()
    assert "CATALOG_OK 5 terms, 1 with a parent" in s and "off panel 3" in s and "untestable" in s and "term_off" in s, s
    p = f"{d}/cli_packets.json"
    with QUIET(io.StringIO()):
        assert C.main(["evidence", "--view", view, "--name", "syn", "--catalog", cp, "--universe", model, "--round", "0",
                       "--out", p, "--top", "2", "--profile", PUP]) == 0
    pk = json.load(open(p))
    assert all(len(it["catalog"]) <= 2 for it in pk["items"]["factor"].values()) and pk["settings"]["top"] == 2
    pr = _write(f"{d}/props.json", json.dumps({"name": "syn", "build": "b0001", "round": 0,
                                                "proposals": {"program": {"1": {"label": "program one", "genes": ["g11"]}}}}))
    with QUIET(io.StringIO()):
        assert C.main(["merge", "--view", view, "--name", "syn", "--packets", p, "--proposals", pr, "--pass", "4"]) == 0
    assert json.load(open(f"{view}/labels_syn.json"))["labels"]["program"]["1"]["label"] == "program one"


def test_no_profile(d, cat, model):
    """No profile and no `top`: overlap and evidence refuse (ProfileRequired naming catalog.top_terms) before any packet is
    written; an explicit top needs no profile; the GATE line counts the truncation and the untestable terms on stderr."""
    from cartoagent_lite import profiles
    view, _ = build_doc(f"{d}/np")
    for fn in (lambda: C.overlap(["g0"], cat, GENES), lambda: C.evidence(view, "syn", cat, model, 0, f"{d}/np.json")):
        try:
            with QUIET(io.StringIO()):
                fn()
        except profiles.ProfileRequired as e:
            assert "catalog.top_terms" in str(e) and "pass --profile" in str(e), e
        else:
            raise AssertionError("must refuse without a profile")
    assert not os.path.exists(f"{d}/np.json")
    assert C.overlap(["g0", "g1", "g2", "G3"], cat, GENES, top=1) == OV(["g0", "g1", "g2", "G3"], cat, GENES)[:1]
    err = io.StringIO()
    with QUIET(io.StringIO()), contextlib.redirect_stderr(err):
        C.evidence(view, "syn", cat, model, 0, f"{d}/np_top.json", top=1)
    assert "GATE catalog.top_terms=1 (explicit) truncated: " in err.getvalue() and "untestable terms" in err.getvalue() \
        and "term_off" in err.getvalue(), err.getvalue()
    assert profiles.load("mosta_stereoseq").get("catalog", "top_terms") == profiles.load(PUP).get("catalog", "top_terms") == 5


def main():
    tmp = tempfile.mkdtemp()
    t0 = time.time()
    try:
        cat = test_catalog(tmp)
        model = test_universe(tmp)
        test_no_profile(tmp, cat, model)
        test_overlap(cat)
        view, p0, p1 = test_evidence(tmp, cat, model)
        test_merge(tmp, view, p0, p1)
        test_two_universes(tmp, cat, view)
        test_cli(tmp, model, view)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_catalog ({time.time() - t0:.1f}s): TSV = JSON catalog, every catalog error refused together; universe "
          f"header / duplicates; hypergeometric tail = brute force, finite -log10 p far below double range; positive hits "
          f"rank, a negative hit lowers the score, off-panel markers dropped before K, stage flagged not dropped; round 0 = "
          f"factor / program genes only, round 1 adds regions, domains, labels and home / abroad lights; unknown verdict, "
          f"other model, short universe refuse; merge keeps cited confidence, uncited stays provisional, refuses uncited-evidence "
          f"genes / other build / other round / round-0 regions and writes nothing; independent check; one universe per model "
          f"(region vs program overlap, a gene off its own model's universe refuses); CLI")


if __name__ == "__main__":
    main()
