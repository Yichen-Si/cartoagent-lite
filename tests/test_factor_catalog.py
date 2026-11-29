#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-18 with cartoagent_lite/factor_catalog.py. OFFLINE and synthetic: term names (term_*),
#   genes (g<i>), a hand-written annotview build document, home_check pair_verdicts.tsv and subfactor lineage generated here.
#   SKIPS (exit 0) when numpy/scipy/pandas are absent.
"""cartoagent_lite.factor_catalog on synthetic data.

  - lights: presence rule v1 labels when a tier carries one (genes only + no qualifying core evidence -> amber headline);
    on the pre-v1 fixture below: GENUINE green, MIDDLE / INCONCLUSIVE amber, ECHO-n / AMBIENT-DECLARED red, no verdict grey (a program without home
    tiers, every K_low factor and child); the headline is the best home tier (INCONCLUSIVE + ECHO-2 -> amber); an unknown
    verdict refuses; abroad rows come from pair_verdicts.tsv sorted by enrichment, a P<b> bed names peel region b and its
    label; without pair_verdicts.tsv abroad is null; a tier verdict that differs from pair_verdicts.tsv refuses
  - status: cited specific genes -> supported; cited top-only genes, no cited gene, a provisional or stale confidence, a cited
    gene outside the item's genes, "unknown" and no label -> provisional, each with its reason; children provisional with
    their lineage (op, parents, share); program lineage lists the op and the child keys
  - diff: new (a supported name matching no term, its cited genes as positive markers), renamed (declared term -> synonym;
    relabelled from another term), unsupported (named provisional items; a term only provisional items reach), markers
    (cited genes missing from the term) and conflicts (a cited gene the term lists negative); the marker catalog file is
    unchanged and writing the proposal over it refuses
  - rounds / stop: a first round continues; a round with no change but a stale dependent continues (never "stable"); a
    change continues; then stop = stable; the budget stops alone and with stable; a build change and a round recorded
    without the lineage directory continue; a round number other than the next (0, 1, 2, ...), a budget of 0 and an empty
    ledger refuse
  - release: refused with no round, while the rule says continue (nothing written), without the rounds' lineage
    directory; --allow-open records an open release; refused when the labels moved since the last round, and when a stale
    re-merge kept the label text (stale set differs); v2 holds region catalog, labels, factor catalog, diff, unresolved.tsv
    (provisional, technical tagged, any red home tier, unknown, unlabelled, children, a term the anatomy gate contradicted in
    2 passes) and provenance (input sha256s, stop, rounds); an existing version refuses; another build's lineage and a
    missing lineage directory refuse, an empty one means no subfactor op
  - CLI: build, round and release require --lineage, round, stop --fail-if-continue, an open release

Run: python3 tests/test_factor_catalog.py
"""
import base64
import contextlib
import csv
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
    import pandas as pd
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_factor_catalog: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import annotview as AV  # noqa: E402
from cartoagent_lite import factor_catalog as FC  # noqa: E402

QUIET = contextlib.redirect_stdout
PUP = "pup_xenium5k"     # the profile these expectations were written under (anatomy_gate.persist_passes 2)
N = 40
HEAD = "term\tparent\tsynonyms\tpositive\tnegative\tstage_min\tstage_max\tlocation\tadjacent\tsources\n"
MARKERS = HEAD + "".join([
    "term_alpha\t\t\tg0\t\t\t\t\t\t\n",
    "term_beta\t\tterm_beta cells\tg1\t\t\t\t\t\t\n",
    "term_delta\t\t\tg3\tg13\t\t\t\t\t\n",
    "term_zeta\t\t\tg19\t\t\t\t\t\t\n"])
HOME = {"0": {"fine": ("GENUINE", True)}, "1": {"fine": ("MIDDLE", False)},
        "2": {"coarse": ("INCONCLUSIVE", False), "large": ("ECHO-2", False)}, "3": {"fine": ("AMBIENT-DECLARED", False)}}
PAIRS = [(0, "T0", "GENUINE", 5.0, 0.6), (0, "P1", "GENUINE", 3.0, 0.2), (0, "P0", "MIDDLE", 2.5, 0.1),
         (1, "T1", "MIDDLE", 2.0, 0.3), (1, "P0", "ECHO-1", 2.1, 0.05), (2, "CF2", "INCONCLUSIVE", 1.0, 0.1),
         (2, "L2", "ECHO-2", 1.2, 0.2), (3, "T3", "AMBIENT-DECLARED", 1.0, 0.4)]


def refuses(fn, *want, exc=ValueError):
    try:
        with QUIET(io.StringIO()):
            fn()
    except exc as e:
        assert all(w in str(e) for w in want), (want, str(e))
        return str(e)
    raise AssertionError(f"expected a {exc.__name__} naming {want}")


def b64(a, t):
    return base64.b64encode(np.ascontiguousarray(a, dtype=t).tobytes()).decode()


def ev(genes, term=None):
    """Label evidence as cartoagent_lite.catalog.merge writes it."""
    return " | ".join([f"genes: {', '.join(genes) if genes else 'none cited (provisional)'}"] + ([f"term: {term}"] if term else [])
                      + ["round 1"])


def world(tmp, build="b0001"):
    """An annotview build (2 K_low factors, 5 programs, layers tree + peel, 3 fine domains), its labels (passes 1-2), a
    pair_verdicts.tsv, a marker catalog and a subfactor lineage (S1 split program 4; domain 2 an unlabelled dependent)."""
    view, lin = f"{tmp}/view", f"{tmp}/sf"
    os.makedirs(view, exist_ok=True)
    os.makedirs(lin, exist_ok=True)
    reg = lambda h: dict(hex=h, sections=[0], comp=[], genes=[], programs=[], fine_domains=[])   # noqa: E731
    progs = {}
    for p in range(5):
        progs[str(p)] = dict(top=[[f"g{p}", 0.5], [f"g{p + 5}", 0.3]], specific=[[f"g{p}", 2.0], [f"g{p + 10}", 1.5]])
        if str(p) in HOME:
            progs[str(p)]["home"] = {t: dict(verdict=v, kept=k, hex=7) for t, (v, k) in HOME[str(p)].items()}
    z = np.zeros(N)
    doc = dict(name="syn", build=build, n=N, pitch=1.0, k=2, fine_k=5, x=b64(np.arange(N), "<f4"), y=b64(z, "<f4"),
               sec=b64(z, "<i4"), inn=b64(np.ones(N), "u1"), top=b64(np.arange(N) % 5, "<i4"), fd=b64(z - 1, "<i4"),
               layers={"tree": b64(np.arange(N) % 3, "<i4"), "peel": b64(np.arange(N) % 2, "<i4")},
               regions={"tree": {"0": reg(14), "1": reg(13), "2": reg(13)}, "peel": {"0": reg(20), "1": reg(20)}},
               factors={"0": dict(top=[["g0", 0.5]], specific=[["g0", 2.0]]),
                        "1": dict(top=[["g1", 0.5]], specific=[["g1", 2.0]], technical=True)},
               programs=progs, fine_domains=[dict(id=d, kind="small", unit=f"u{d}", program=d, hex=4) for d in range(3)],
               settings={})
    json.dump(doc, open(f"{view}/syn.json", "w"))
    p1 = {"program": {"0": dict(label="term_beta cells", evidence=ev(["g0"]))}}
    p2 = {"factor": {"0": dict(label="term_alpha", confidence="proposed", evidence=ev(["g0"])),
                     "1": dict(label="something", confidence="provisional", evidence=ev([]))},
          "program": {"0": dict(label="term_alpha", confidence="proposed", evidence=ev(["g0", "g10"])),
                      "1": dict(label="term_beta cells", confidence="proposed", evidence=ev(["g6"])),
                      "2": dict(label="Gamma fresh", confidence="proposed", evidence=ev(["g2", "g12"])),
                      "3": dict(label="delta-like", confidence="proposed", evidence=ev(["g3", "g13"], term="term_delta"))},
          "region_tree": {"0": "Region A", "1": "unknown"}, "region_peel": {"0": "Peel zero", "1": "Peel one"},
          "domain": {"0": "D zero"}}
    with QUIET(io.StringIO()):
        AV.merge_labels(view, "syn", {"name": "syn", "labels": p1}, 1)
        AV.merge_labels(view, "syn", {"name": "syn", "labels": p2}, 2)
        for pss in (2, 3):                                  # the anatomy gate contradicted term_delta in two passes
            AV.merge_labels(view, "syn", {"name": "syn", "labels": {"region_tree": {"0": dict(
                label="unknown", confidence="anatomy_gate:contradicted", evidence="term=term_delta | absent in section 0")}}},
                pss, independent=True)
    pd.DataFrame(PAIRS, columns=["factor", "bed", "verdict", "enrichment", "residency"]).to_csv(
        f"{tmp}/pair_verdicts.tsv", sep="\t", index=False)
    open(f"{tmp}/markers.tsv", "w").write(MARKERS)
    kids = [dict(id=f"S1.{j}", factor=j, share=0.5, top=[[f"g{j}", 0.4]], specific=[[f"g{j + 20}", 2.0]], partners={},
                 n_seeds=3, stable=True) for j in range(2)]
    json.dump(dict(name="syn", build=build, ops=[dict(op="S1", kind="subfactorize", pass_no=2, programs=[4], k=2, seeds=[1, 2, 3],
                                                     fit_id="sf0123456789", children=kids, stale={"domain": {"2": "x"}},
                                                     unlabelled={"domain": ["2"]})]),
              open(f"{lin}/lineage_syn.json", "w"))
    return view, lin


def entry(fc, key):
    return next(e for e in fc["entries"] if e["key"] == key)


def listing(d):
    return sorted((r, f, open(os.path.join(r, f), "rb").read()) for r, _, fs in os.walk(d) for f in fs) if os.path.isdir(d) else []


# ---------------------------------------------------------------------------------------------------- lights / status ---
def test_catalog(tmp, view, lin):
    fc = FC.factor_catalog(view, "syn", f"{tmp}/pair_verdicts.tsv", lin)
    b = fc["build"]
    assert [e["key"] for e in fc["entries"]] == [f"{b}:k_low:0", f"{b}:k_low:1"] + [f"{b}:fine:{p}" for p in range(5)] + \
        ["sf0123456789:0", "sf0123456789:1"], [e["key"] for e in fc["entries"]]
    assert set(fc["fits"]) == {f"{b}:k_low", f"{b}:fine", "sf0123456789"} and fc["fits"]["sf0123456789"]["parents"] == [4]
    lights = {e["key"]: e["light"] for e in fc["entries"]}
    want = {f"{b}:fine:0": "green", f"{b}:fine:1": "amber", f"{b}:fine:2": "amber", f"{b}:fine:3": "red", f"{b}:fine:4": "grey",
            f"{b}:k_low:0": "grey", "sf0123456789:0": "grey"}
    assert all(lights[k] == v for k, v in want.items()), lights
    assert FC.verdict_light("ECHO-3") == "red" and FC.verdict_light(None) == "grey" and FC.verdict_light("NOT_MEASURED") == "grey"
    refuses(lambda: FC.verdict_light("MAYBE"), "has no traffic light")
    # presence rule v1: a home tier carrying its v1 label is lit from it, never from the record code; the label is kept
    hv1 = FC.home_rows(5, {"home": {"fine": dict(verdict="GENUINE", kept=False, hex=3, presence="genes only"),
                                    "coarse": dict(verdict="NOTPROG-TAIL", kept=False, hex=2)}},
                       [dict(bed="CF5", residency=0.1, enrichment=2.0, presence="no qualifying core evidence")])
    assert [(r["tier"], r["light"], r.get("presence")) for r in hv1] == \
        [("coarse", "red", "no qualifying core evidence"), ("fine", "amber", "genes only")], hv1
    assert FC.headline(hv1) == "amber" and FC.verdict_light("unassessable") == "grey"
    p0 = entry(fc, f"{b}:fine:0")
    assert p0["home"] == [dict(tier="fine", bed="T0", verdict="GENUINE", light="green", kept=True, hex=7, residency=0.6,
                               enrichment=5.0)], p0["home"]
    assert [a["bed"] for a in p0["abroad"]] == ["P1", "P0"] and p0["abroad"][0]["residency"] == 0.2, p0["abroad"]
    assert p0["abroad"][0]["region"] == dict(layer="peel", id=1, label="Peel one") and p0["abroad"][1]["light"] == "amber"
    assert [h["light"] for h in entry(fc, f"{b}:fine:2")["home"]] == ["amber", "red"]
    st = {e["key"]: (e["status"], e["reasons"]) for e in fc["entries"]}
    assert st[f"{b}:fine:0"] == ("supported", []) and entry(fc, f"{b}:fine:0")["distinguishing"] == ["g0", "g10"], st
    assert st[f"{b}:fine:2"][0] == st[f"{b}:fine:3"][0] == st[f"{b}:k_low:0"][0] == "supported", st
    assert st[f"{b}:fine:1"] == ("provisional", ["no cited gene is among its specific (distinguishing) genes"]), st
    assert st[f"{b}:k_low:1"][1] == ["confidence provisional", "no cited gene"] and entry(fc, f"{b}:k_low:1")["technical"]
    assert st[f"{b}:fine:4"] == ("provisional", ["unnamed"]) and st["sf0123456789:1"][0] == "provisional", st
    assert entry(fc, "sf0123456789:1")["lineage"] == dict(op="S1", parents=[4], parent_fit=f"{b}:fine", share=0.5, n_seeds=3,
                                                          stable=True)
    assert entry(fc, f"{b}:fine:4")["lineage"] == [dict(op="S1", kind="subfactorize", fit_id="sf0123456789",
                                                        children=["sf0123456789:0", "sf0123456789:1"])]
    assert entry(fc, f"{b}:fine:0")["prev"] == "term_beta cells" and entry(fc, f"{b}:fine:3")["declared_term"] == "term_delta"
    item = dict(top=[["g1", 0.5]], specific=[["g1", 2.0]])
    assert FC.judge(dict(label="x", confidence="stale", evidence=ev(["g1"])), item)[1][0].startswith("stale")
    assert FC.judge(dict(label="x", evidence=ev(["g1", "g9"])), item)[1] == ["cited gene(s) ['g9'] are not among its top / "
                                                                            "specific genes"]
    assert FC.judge(dict(label="Unknown"), item)[:2] == ("provisional", ["unknown"])
    assert FC.cited_genes("note: genes: g1 | x") == [] and FC.cited_genes("genes: g1, g2 | term: t") == ["g1", "g2"]
    # without pair_verdicts.tsv: home from the build, abroad null
    fc0 = FC.factor_catalog(view, "syn")
    p0 = entry(fc0, f"{fc0['build']}:fine:0")
    assert p0["abroad"] is None and p0["home"][0]["residency"] is None and p0["light"] == "green", p0
    assert "abroad not measured" in fc0["home_check"] and "sf0123456789:0" not in {e["key"] for e in fc0["entries"]}
    # refusals
    bad = pd.read_csv(f"{tmp}/pair_verdicts.tsv", sep="\t")
    bad.loc[bad.bed == "T1", "verdict"] = "GENUINE"
    bad.to_csv(f"{tmp}/pv_other.tsv", sep="\t", index=False)
    refuses(lambda: FC.factor_catalog(view, "syn", f"{tmp}/pv_other.tsv"), "T1", "two home-check runs")
    bad.loc[bad.bed == "T1", "verdict"] = "WHATEVER"
    bad.to_csv(f"{tmp}/pv_bad.tsv", sep="\t", index=False)
    refuses(lambda: FC.factor_catalog(view, "syn", f"{tmp}/pv_bad.tsv"), "has no traffic light")
    os.makedirs(f"{tmp}/lin_other", exist_ok=True)
    json.dump(dict(name="syn", build="zzz", ops=[]), open(f"{tmp}/lin_other/lineage_syn.json", "w"))
    refuses(lambda: FC.factor_catalog(view, "syn", lineage_dir=f"{tmp}/lin_other"), "lineage of 'syn' build 'zzz'")
    refuses(lambda: FC.factor_catalog(view, "syn", lineage_dir=f"{tmp}/typo"), "no such lineage directory", exc=FileNotFoundError)
    os.makedirs(f"{tmp}/empty_sf")                       # step 10 skipped: an existing directory without a lineage = no op
    fe = FC.factor_catalog(view, "syn", lineage_dir=f"{tmp}/empty_sf")
    assert not any(e["model"] == "child" for e in fe["entries"]) and "lineage" not in fe["inputs"], fe["inputs"]
    return fc


# ---------------------------------------------------------------------------------------------------- diff --------------
def test_diff(tmp, fc):
    before = open(f"{tmp}/markers.tsv", "rb").read()
    d = FC.catalog_diff(fc, f"{tmp}/markers.tsv")
    b = fc["build"]
    assert d["new"] == [dict(term="Gamma fresh", positive=["g2", "g12"], items=[f"{b}:fine:2"],
                             sources=[f"factor_catalog {b}:fine:2"])], d["new"]
    ren = {(r["item"], r["via"]): r for r in d["renamed"]}
    assert ren[(f"{b}:fine:3", "declared term")]["term"] == "term_delta", d["renamed"]
    assert ren[(f"{b}:fine:0", "relabelled")]["prev_term"] == "term_beta" and ren[(f"{b}:fine:0", "relabelled")]["term"] == \
        "term_alpha" and len(d["renamed"]) == 2, d["renamed"]
    assert {u["item"] for u in d["unsupported"]} == {f"{b}:k_low:1", f"{b}:fine:1"}, d["unsupported"]
    assert d["terms_unsupported"] == ["term_beta"], d["terms_unsupported"]
    assert d["markers"] == [dict(term="term_alpha", add_positive=["g10"], items=[f"{b}:fine:0"])], d["markers"]
    assert d["conflicts"] == [dict(item=f"{b}:fine:3", name="delta-like", term="term_delta", negative_cited=["g13"])]
    refuses(lambda: FC.write_proposal(f"{tmp}/markers.tsv", d), "is the marker catalog")
    assert open(f"{tmp}/markers.tsv", "rb").read() == before, "the marker catalog changed"
    return d


# ---------------------------------------------------------------------------------------------------- rounds / stop -----
def test_rounds(tmp, view, lin, out):
    rec =lambda n: FC.record_round(view, "syn", n, out, lin, log=lambda m: None)    # noqa: E731
    stop = lambda b=5: FC.stop_decision(FC.load_rounds(out, "syn")[1], b)            # noqa: E731
    s0 = rec(0)
    assert s0["n_stale"] == 1 and s0["unlabelled"] == {"domain": ["2"]} and s0["max_pass"] == 2, s0
    d = stop()
    assert not d["stop"] and "first round" in d["message"] and "1 stale" in d["message"], d
    rec(1)
    d = stop()
    assert not d["stop"] and d["n_changed"] == 0 and d["n_stale"] == 1 and "stable" not in d["reasons"], d
    assert FC.stop_decision(FC.load_rounds(out, "syn")[1], 1)["reasons"] == ["budget"], "budget alone"
    refuses(lambda: rec(1), "the next round is 2")
    refuses(lambda: rec(3), "the next round is 2")                    # rounds are consecutive: the budget counts them
    refuses(lambda: FC.record_round(view, "syn", 1, f"{tmp}/fresh", lin, log=lambda m: None), "the next round is 0")
    refuses(lambda: stop(0), "budget must be")
    refuses(lambda: FC.stop_decision(dict(rounds=[]), 3), "no round recorded")
    with QUIET(io.StringIO()):
        AV.merge_labels(view, "syn", {"name": "syn", "labels": {"domain": {"2": "D two"}}}, 3)
    rec(2)
    d = stop()
    assert not d["stop"] and d["changed"] == {"domain": ["2"]} and d["n_stale"] == 0, d
    rec(3)
    d = stop()
    assert d["stop"] and d["reasons"] == ["stable"] and d["message"].startswith("stop: stable"), d
    assert stop(3)["reasons"] == ["stable", "budget"]
    R = FC.load_rounds(out, "syn")[1]["rounds"]
    moved = [R[-2], dict(R[-1], build="other")]
    assert "build changed" in FC.stop_decision(moved, 9)["message"] and not FC.stop_decision(moved, 9)["stop"]
    unseen = [R[-2], dict(R[-1], lineage=None)]                       # the last round recorded without --lineage
    assert R[-1]["lineage"] == os.path.abspath(lin) and not FC.stop_decision(unseen, 9)["stop"], R[-1]["lineage"]
    assert "lineage directory changed" in FC.stop_decision(unseen, 9)["message"]
    return d


# ---------------------------------------------------------------------------------------------------- release -----------
def test_release(tmp, view, lin, out):
    pv, mk = f"{tmp}/pair_verdicts.tsv", f"{tmp}/markers.tsv"
    rel = lambda v, **k: FC.release(view, "syn", out, v, 5, pv, lin, mk, log=lambda m: None, profile=PUP, **k)   # noqa: E731
    o2 = f"{tmp}/open_out"
    os.makedirs(o2)
    shutil.copy(f"{out}/rounds_syn.json", f"{o2}/rounds_syn.json")
    R = json.load(open(f"{o2}/rounds_syn.json"))
    R["rounds"] = R["rounds"][:2]                            # the state after round 1: the rule says continue
    R["rounds"][-1].update(FC.snapshot(view, "syn", lin))
    json.dump(R, open(f"{o2}/rounds_syn.json", "w"))
    s0 = listing(o2)
    refuses(lambda: FC.release(view, "syn", o2, 1, 5, pv, lin, mk, profile=PUP), "release refused", "changed since round 0")
    assert listing(o2) == s0, "a refused release wrote"
    refuses(lambda: FC.release(view, "syn", f"{tmp}/no_rounds", 1, 5, pv, lin, mk, allow_open=True, profile=PUP),
            "no round recorded")
    refuses(lambda: FC.release(view, "syn", o2, 1, 5, pv, None, mk, allow_open=True, profile=PUP), "lineage differ from round 1")
    # no profile: the release refuses (anatomy_gate.persist_passes undeclared) before anything is written
    from cartoagent_lite import profiles
    refuses(lambda: FC.release(view, "syn", o2, 1, 5, pv, lin, mk, allow_open=True), "anatomy_gate.persist_passes",
            "pass --profile", exc=profiles.ProfileRequired)
    assert listing(o2) == s0, "a release with no profile wrote"
    p = FC.release(view, "syn", o2, 1, 5, pv, lin, mk, allow_open=True, log=lambda m: None, profile=PUP)
    prov = json.load(open(f"{p}/provenance.json"))
    assert prov["parameters"]["allow_open"] and not prov["stop"]["stop"], prov["stop"]
    with QUIET(io.StringIO()):                               # labels move after the last round: release refused
        AV.merge_labels(view, "syn", {"name": "syn", "labels": {"region_tree": {"2": "Region C"}}}, 4)
    s1 = listing(out)
    refuses(lambda: rel(1), "labels changed since round 3", "record a round first")
    assert listing(out) == s1
    FC.record_round(view, "syn", 4, out, lin, log=lambda m: None)
    refuses(lambda: rel(1), "the stop rule says continue")   # round 4 changed a label: continue
    FC.record_round(view, "syn", 5, out, lin, log=lambda m: None)
    s1 = listing(out)                                        # stable now; a subfactor-style stale re-merge keeps the text
    with QUIET(io.StringIO()):
        AV.merge_labels(view, "syn", {"name": "syn", "labels": {"region_tree": {"2": dict(label="Region C", confidence="stale")}}},
                        6)
    refuses(lambda: rel(2), "stale differ from round 5", "record a round first")
    assert listing(out) == s1, "a refused release wrote"
    with QUIET(io.StringIO()):                               # re-tagged with the same text: the round-5 state again
        AV.merge_labels(view, "syn", {"name": "syn", "labels": {"region_tree": {"2": "Region C"}}}, 7)
    p = rel(2)
    assert sorted(os.listdir(p)) == ["catalog_diff.json", "factor_catalog.json", "labels_syn.json", "provenance.json",
                                     "region_catalog.json", "unresolved.tsv"], os.listdir(p)
    prov = json.load(open(f"{p}/provenance.json"))
    assert prov["stop"]["reasons"] == ["stable", "budget"] and len(prov["rounds"]) == 6 and prov["version"] == 2, prov["stop"]
    for role, f in (("labels", f"{view}/labels_syn.json"), ("markers", mk), ("verdicts", pv), ("lineage", f"{lin}/lineage_syn.json"),
                    ("rounds", f"{out}/rounds_syn.json")):
        assert prov["inputs"][role]["sha256"] == AV._file_sha(f), role
    assert json.load(open(f"{p}/labels_syn.json")) == json.load(open(f"{view}/labels_syn.json"))
    rc = json.load(open(f"{p}/region_catalog.json"))
    assert rc["layers"]["tree"]["2"]["label"] == "Region C" and rc["layers"]["peel"]["0"]["hex"] == 20 and \
        rc["domains"]["2"]["label"] == "D two", rc["layers"]
    for d in AV._read_doc(view, "syn")["fine_domains"]:      # a released domain keeps its section assignment
        assert rc["domains"][str(d["id"])]["sections"] == d.get("sections"), d["id"]
    mk_in_out = f"{tmp}/clash/factor_catalog_syn.json"        # --out / --name that would land on the marker catalog: refused
    os.makedirs(f"{tmp}/clash")
    shutil.copy(mk, mk_in_out)
    refuses(lambda: FC.build(view, "syn", f"{tmp}/clash", pv, lin, mk_in_out, log=lambda m: None), "is the marker catalog")
    assert open(mk_in_out, "rb").read() == open(mk, "rb").read(), "the marker catalog was overwritten"
    rows = list(csv.reader(open(f"{p}/unresolved.tsv"), delimiter="\t"))
    assert rows[0] == ["kind", "id", "name", "reason"], rows[0]
    got = {(r[0], r[1].split(":")[-1], r[3].split(":")[0].split(" ")[0]) for r in rows[1:]}
    b = prov["build"]
    for want in [("program", "1", "no"), ("program", "3", "home"), ("program", "4", "unnamed"), ("factor", "1", "technical"),
                 ("program", "2", "home"),                   # an ECHO-2 tier under an amber headline is still listed
                 ("region_tree", "1", "unknown"), ("child", "0", "child"), ("term", "term_delta", "contradicted")]:
        assert want in got, (want, sorted(got))
    assert not any(r[0] == "region_tree" and r[1] == "2" for r in rows), "a labelled region listed"
    assert not any(r[3] == "unlabelled dependent of a subfactor op" for r in rows), "domain 2 is labelled now"
    assert json.load(open(f"{p}/factor_catalog.json"))["build"] == b
    refuses(lambda: rel(2), "release_v2", "never overwritten")
    return p, len(rows) - 1


# ---------------------------------------------------------------------------------------------------- CLI ---------------
def test_cli(tmp):
    view, lin = world(f"{tmp}/cli")
    out = f"{tmp}/cli/fc"
    common = ["--view", view, "--name", "syn", "--out", out]
    buf = io.StringIO()
    with QUIET(buf):
        rc = FC.main(["build"] + common + ["--verdicts", f"{tmp}/cli/pair_verdicts.tsv", "--lineage", lin, "--markers",
                                           f"{tmp}/cli/markers.tsv"])
    assert rc == 0 and "FACTOR_CATALOG name=syn" in buf.getvalue() and "new=1" in buf.getvalue(), buf.getvalue()
    assert os.path.isfile(f"{out}/factor_catalog_syn.json") and os.path.isfile(f"{out}/catalog_diff_syn.json")
    for cmd in (["round", "--round", "0"], ["release", "--version", "1", "--budget", "4"]):   # --lineage is required
        try:
            with QUIET(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                FC.main([cmd[0]] + common + cmd[1:])
            raise AssertionError(f"{cmd[0]} without --lineage ran")
        except SystemExit as e:
            assert e.code == 2, e.code
    with QUIET(io.StringIO()):
        assert FC.main(["round"] + common + ["--round", "0", "--lineage", lin]) == 0
        assert FC.main(["round"] + common + ["--round", "1", "--lineage", lin]) == 0
    buf = io.StringIO()
    with QUIET(buf):
        rc = FC.main(["stop", "--out", out, "--name", "syn", "--budget", "4", "--fail-if-continue"])
    assert rc == 1 and "stop=no continue" in buf.getvalue() and "1 stale" in buf.getvalue(), buf.getvalue()
    buf = io.StringIO()
    with QUIET(buf):
        rc = FC.main(["release"] + common + ["--version", "1", "--budget", "4", "--lineage", lin, "--allow-open",
                                             "--profile", PUP])
    assert rc == 0 and "FACTOR_CATALOG_RELEASE" in buf.getvalue() and "(OPEN)" in buf.getvalue(), buf.getvalue()
    assert os.path.isdir(f"{out}/release_v1")


def main():
    t0 = time.time()
    tmp = tempfile.mkdtemp()
    try:
        view, lin = world(tmp)
        fc = test_catalog(tmp, view, lin)
        d = test_diff(tmp, fc)
        test_rounds(tmp, view, lin, f"{tmp}/fc")
        _, n_unres = test_release(tmp, view, lin, f"{tmp}/fc")
        test_cli(tmp)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_factor_catalog ({time.time() - t0:.1f} s): {len(fc['entries'])} entries over 3 fits, lights green / amber / "
          f"red / grey with the best home tier as headline, abroad P<b> beds named as peel regions; status supported / "
          f"provisional with reasons; diff new {len(d['new'])}, renamed {len(d['renamed'])}, unsupported {len(d['unsupported'])}, "
          f"markers {len(d['markers'])}, conflicts {len(d['conflicts'])}, catalog untouched; stop: first round, stale-only and "
          f"changed rounds continue, stable / budget / both stop, build or lineage change continues, rounds consecutive; release "
          f"refused with no round, while open, moved, stale or without the lineage, open release recorded, v2 bundle with "
          f"{n_unres} unresolved rows and input sha256s, no overwrite; CLI (--lineage required)")


if __name__ == "__main__":
    main()
