#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting workstream.
#   Import date: 2026-08-14. Transform: author. OFFLINE — synthetic fixtures;
#   numpy parts SKIP (exit 0) when numpy is absent, driver parts always run.
"""factor-vetting units: xk best-match math, driver batching/merge contract,
prior-report parser totals. Run: python3 tests/test_factor_vetting.py"""

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(TESTS_DIR)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import factor_vet_driver as drv  # noqa: E402


def test_final_fields():
    """The verifier-override rule: an EXPLICIT empty corrected_second_best is a
    correction (rejected rewording cleared), not an omission — the old `or`
    fallback resurrected the rejected alias (codex review PR#7)."""
    a = {"proposed_alias": "A", "second_best_alias": "B"}
    # explicit clear: "" must survive, not fall back to B
    assert drv.final_fields(a, {"upheld": False, "corrected_alias": "C",
                                "corrected_second_best": ""}) == ("C", "")
    # omitted key: fall back to the annotator's
    assert drv.final_fields(a, {"upheld": False, "corrected_alias": "C"}) == ("C", "B")
    # upheld: annotator's values verbatim
    assert drv.final_fields(a, {"upheld": True}) == ("A", "B")
    # empty corrected_alias is NOT a valid clear — falls back (merge aborts on
    # empty aliases downstream)
    assert drv.final_fields(a, {"upheld": False, "corrected_alias": "",
                                "corrected_second_best": "D"}) == ("A", "D")


def test_awk_for():
    cmd = drv.awk_for([3, 7], "b.tsv")
    assert cmd == "awk -F'\\t' 'NR==1 || $1==3 || $1==7' b.tsv", cmd


def test_selector_numbers_exact():
    """Fix round 1 item 12: awk selectors carry the band edge exactly (full precision); the 2-decimal form only when it reads back
    as the same number (the pup's 0.60 keeps its bytes); prose keeps 2 decimals."""
    assert drv._exact(0.6, ".2f") == "0.60" and drv._exact(0.005, "g") == "0.005"
    assert drv._exact(0.605, ".2f") == "0.605" and float(drv._exact(0.605, ".2f")) == 0.605
    assert drv._exact(0.0051234567, "g") == repr(0.0051234567)
    assert drv._bands(drv.profiles.load("pup_xenium5k"))[2:] == ("0.60", "0.30")


def test_stratified_sample():
    cwd = os.getcwd()
    os.chdir(REPO)
    try:
        _stratified_sample_body()
    finally:
        os.chdir(cwd)


def _stratified_sample_body():
    s = drv.stratified_sample("pup_xenium5k")
    assert len(s) == 48 and len(set(s)) == 48, len(s)
    prior = {}
    with open(f"{drv.REF}/prior_verdicts_f192.tsv") as fh:
        fh.readline()
        for line in fh:
            p = line.split("\t")
            prior[int(p[0])] = p[1]
    counts = {}
    for f in s:
        counts[prior[f]] = counts.get(prior[f], 0) + 1
    assert counts == {"RELIABLE-PROGRAM": 22, "REAL-BUT-UNSTABLE": 8,
                      "UNCERTAIN": 6, "NOISE": 12}, counts
    assert s == drv.stratified_sample("pup_xenium5k"), "sample not deterministic"


def test_driver_refuses_without_profile():
    """generalizable-gates sweep: the vetting arms, prose and gate values are
    pup evidence in the profile; with no profile `prompts` refuses before
    writing anything, and a profile without the fragment refuses too."""
    from cartoagent_lite.profiles import ProfileRequired
    tmp = tempfile.mkdtemp()
    cwd = os.getcwd()
    os.chdir(tmp)
    try:
        for prof in (None, "none", "mosta_stereoseq"):
            try:
                drv.emit_prompts("f48", prof)
                raise AssertionError(f"emit_prompts ran under profile {prof!r}")
            except ProfileRequired as e:
                assert "factor_vet_driver." in str(e), e
            assert not os.path.exists(drv.LV), "refused run left files behind"
        try:
            drv.stratified_sample(None)
            raise AssertionError("stratified_sample ran without a profile")
        except ProfileRequired as e:
            assert "stratified_quota" in str(e), e
        try:
            drv.main(["prompts", "--arm", "f48"])
            raise AssertionError("CLI prompts ran without --profile")
        except ProfileRequired:
            pass
    finally:
        os.chdir(cwd)
        shutil.rmtree(tmp)


def test_merge_contract():
    tmp = tempfile.mkdtemp()
    try:
        os.makedirs(f"{tmp}/{drv.LV}/results")
        os.makedirs(f"{tmp}/{drv.FV}")
        ann = {"factors": [
            {"factor": 0, "current_alias": "A", "proposed_alias": "AA",
             "second_best_alias": "AB", "verdict": "RELIABLE-PROGRAM",
             "confidence": "high", "evidence": "e0", "focus_role": "none",
             "alias_change": True},
            {"factor": 1, "current_alias": "B", "proposed_alias": "BB",
             "second_best_alias": "", "verdict": "NOISE",
             "confidence": "low", "evidence": "e1", "focus_role": "none",
             "alias_change": True}]}
        ver = {"reviews": [
            {"factor": 0, "upheld": True, "issue": "",
             "corrected_verdict": "RELIABLE-PROGRAM", "corrected_alias": "AA",
             "corrected_second_best": "AB"},
            {"factor": 1, "upheld": False, "issue": "coherent nb",
             "corrected_verdict": "REAL-BUT-UNSTABLE", "corrected_alias": "BX",
             "corrected_second_best": ""}]}
        json.dump(ann, open(f"{tmp}/{drv.LV}/results/ann_f48_b1.json", "w"))
        json.dump(ver, open(f"{tmp}/{drv.LV}/results/ver_f48_b1.json", "w"))
        # merge validates against the batch manifest emit_prompts writes;
        # the manifest pins the bundle content by sha256
        bundle_p = f"{tmp}/{drv.LV}/evidence_fake.tsv"
        open(bundle_p, "w").write("factor\tstuff\n0\tx\n1\ty\n")
        bsha = hashlib.sha256(open(bundle_p, "rb").read()).hexdigest()
        exp_p = f"{tmp}/{drv.LV}/results/expected_f48.json"

        def write_manifest(batches):
            json.dump({"batches": batches, "bundle": bundle_p,
                       "bundle_sha256": bsha}, open(exp_p, "w"))

        write_manifest({"1": [0, 1]})
        cwd = os.getcwd()
        os.chdir(tmp)
        try:
            drv.merge("f48")
        finally:
            os.chdir(cwd)
        rows = open(f"{tmp}/{drv.FV}/verdicts_f48.tsv").read().rstrip().split("\n")
        assert len(rows) == 3
        r1 = rows[2].split("\t")
        # verifier-final: overturned row carries corrected verdict+alias, flags set
        assert (r1[1], r1[2], r1[5], r1[6]) == ("REAL-BUT-UNSTABLE", "BX", "0", "1"), r1
        al = open(f"{tmp}/{drv.FV}/proposed_alias_f48.tsv").read()
        assert "0\tAA\n" in al and "1\tBX\n" in al, al

        # a manifest that expects MORE than the results is an incomplete run,
        # not a finished one: merge must refuse, never write a truncated table
        write_manifest({"1": [0, 1], "2": [2, 3]})
        os.chdir(tmp)
        try:
            drv.merge("f48")
            raise AssertionError("merge accepted a missing batch")
        except SystemExit as e:
            assert "incomplete" in str(e) or "missing" in str(e), e
        finally:
            os.chdir(cwd)

        # NO manifest at all = a legacy/transferred run: refuse with the
        # remediation, never fall back to globbing batches
        os.unlink(f"{tmp}/{drv.LV}/results/expected_f48.json")
        os.chdir(tmp)
        try:
            drv.merge("f48")
            raise AssertionError("merge ran without a manifest")
        except SystemExit as e:
            assert "prompts --arm f48" in str(e), e
        finally:
            os.chdir(cwd)
        write_manifest({"1": [0, 1]})

        # JSON type drift: a string "false" is truthy — merge must demand a
        # real boolean, or a verifier correction records as upheld
        bad = json.load(open(f"{tmp}/{drv.LV}/results/ver_f48_b1.json"))
        bad["reviews"][1]["upheld"] = "false"
        json.dump(bad, open(f"{tmp}/{drv.LV}/results/ver_f48_b1.json", "w"))
        os.chdir(tmp)
        try:
            drv.merge("f48")
            raise AssertionError("merge accepted a string 'upheld'")
        except SystemExit as e:
            assert "boolean" in str(e), e
        finally:
            os.chdir(cwd)

        # an "agreement" that changes the verdict is self-contradictory
        bad["reviews"][1]["upheld"] = True  # corrected_verdict still differs
        json.dump(bad, open(f"{tmp}/{drv.LV}/results/ver_f48_b1.json", "w"))
        os.chdir(tmp)
        try:
            drv.merge("f48")
            raise AssertionError("merge accepted upheld=true with a changed verdict")
        except SystemExit as e:
            assert "cannot change the verdict" in str(e), e
        finally:
            os.chdir(cwd)

        # bundle rebuilt since prompts were emitted: the digest must refuse
        write_manifest({"1": [0, 1]})
        open(bundle_p, "a").write("2\tz\n")
        os.chdir(tmp)
        try:
            drv.merge("f48")
            raise AssertionError("merge accepted a rebuilt bundle")
        except SystemExit as e:
            assert "changed since prompts were emitted" in str(e), e
        finally:
            os.chdir(cwd)
    finally:
        shutil.rmtree(tmp)


def test_probe_feature_filter():
    """_probe_features: base-ROI strip + the duplicate-title refusal live
    together, post-strip, so duplicated DOM./SUP. base ROIs (a doubled
    partition upload) never trip the guard while duplicated PROBE titles —
    which blend gene counts in title-keyed consumers — refuse loudly."""
    import factor_probe as fp
    geom = {"type": "Polygon",
            "coordinates": [[[0, 0], [1, 0], [1, 1], [0, 0]]]}

    def feat(title):
        return {"type": "Feature", "properties": {"title": title},
                "geometry": geom}

    gj = {"type": "FeatureCollection", "features": [
        feat("DOM.MUS"), feat("DOM.MUS"), feat("probeA"), feat("probeB")]}
    out = fp._probe_features(gj)
    kept = [f["properties"]["title"] for f in out["features"]]
    assert kept == ["probeA", "probeB"], kept

    gj = {"type": "FeatureCollection", "features": [feat("twin"), feat("twin")]}
    try:
        fp._probe_features(gj)
        raise AssertionError("duplicate probe titles accepted")
    except SystemExit as e:
        assert "twin" in str(e), e


def test_prior_parser_totals():
    cwd = os.getcwd()
    os.chdir(REPO)
    try:
        r = subprocess.run([sys.executable, "scripts/factor_prior_verdicts.py",
                            "--out", os.devnull], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        assert "121" in r.stdout and "39" in r.stdout, r.stdout
        # the defaulted-verdict factors are disclosed, never silent
        assert "default verdict" in r.stderr, r.stderr
    finally:
        os.chdir(cwd)


def test_ingest_prior_contract():
    """Inherited f192 verdicts land in the workflow schema with honest
    provenance: audit split matches the agreement file, alias-less rows say
    so in their issue, verdicts stay verbatim."""
    cwd = os.getcwd()
    os.chdir(REPO)
    try:
        import factor_ingest_prior as ing
        prior = ing.tsv(ing.PRIOR)
        agree = ing.tsv(ing.AGREE)
        rows = ing.build(prior, agree)
        ing.self_check(rows, prior, agree)
        by_f = {r["factor"]: r for r in rows}
        assert all(by_f[p["factor"]]["verdict"] == p["verdict"] for p in prior)
        dis = [a["factor"] for a in agree if a["agree"] == "0"]
        assert all(by_f[f]["provenance"] == "inherited+audit-disagree"
                   and by_f[f]["issue"] for f in dis)
        assert all(r["confidence"] == "inherited" for r in rows)
        # scraper-defaulted verdicts carry the disclosure note
        defaulted = [p["factor"] for p in prior
                     if p.get("source") == "default-upheld"]
        assert all("NOT read out of the report" in by_f[f]["issue"]
                   for f in defaulted), "default-upheld rows lack the note"
    finally:
        os.chdir(cwd)


def test_xk_best_match():
    try:
        import numpy as np
    except ImportError:
        print("SKIP xk test: numpy not available")
        return
    import factor_xk as fx
    M = np.array([[9.0, 0, 0], [0, 9.0, 0], [0, 0, 9.0], [1, 1, 1]])
    V = fx.sqrt_basis(M)
    cos, arg = fx.best_match(V, V[:, [2, 0, 1]])  # permuted copy
    assert np.allclose(cos, 1.0), cos
    assert list(arg) == [1, 2, 0], arg
    other = fx.sqrt_basis(np.array([[0.0, 9], [9, 0], [0, 0], [1, 1]]))
    cos2, _ = fx.best_match(V[:, [2]], other)  # factor 2's gene absent in other
    assert cos2[0] < 0.5, cos2
    eg = fx.eff_genes(np.ones((100, 1)))
    assert abs(eg[0] - 100) < 1e-6, eg


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS test_factor_vetting")
