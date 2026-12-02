#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (annotate_scheme.py, annotate_review.py, annotate_labels.py).
#   Transform: author. Offline: the toy Catalog of the region tests.
"""cartoagent_lite.annotate_scheme / annotate_review / annotate_labels: the statistics and the prompt of cartloader's
scheme, the checks of an answer, the names table, and the script (evidence, apply, candidates) on the toy Dataset.

Run: python3 tests/test_annotate_labels.py   (needs numpy and pandas; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import json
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
    print("SKIP tests/test_annotate_labels.py (numpy or pandas not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import regions_toy as toy  # noqa: E402
from cartoagent_lite import annotate_labels as AL  # noqa: E402
from cartoagent_lite import annotate_review as V  # noqa: E402
from cartoagent_lite import annotate_scheme as S  # noqa: E402

TMP = tempfile.mkdtemp(prefix="annotate-test-")


def matrix():
    return pd.DataFrame({"0": [400.0, 380.0, 10.0, 8.0, 50.0], "1": [5.0, 6.0, 300.0, 200.0, 50.0],
                         "2": [20.0, 25.0, 5.0, 4.0, 50.0]}, index=["A", "B", "C", "D", "E"])


def check_scheme():
    m = matrix()
    chi2, fc, tot = S.de_stats(m.to_numpy())
    a, b, c, d = 400.5, 25.5, 448.5, 640.5                 # gene A in label 0, each cell + 0.5
    assert np.isclose(fc[0, 0], a * d / (b * c)) and np.isclose(tot[0, 0], 425.0)
    n = a + b + c + d
    assert np.isclose(chi2[0, 0], n * (a * d - b * c) ** 2 / ((a + b) * (c + d) * (a + c) * (b + d)))
    de = S.compute_de(m)
    assert set(de[de["factor"] == "0"]["gene"]) == {"A", "B"} and set(de[de["factor"] == "1"]["gene"]) == {"C", "D"}
    assert S.marker_genes(de, top_n=1)["0"] == ["A"]
    b = S.build_profiles(m, None, [], {}, tissue="toy tissue", top_n=2)
    p0 = b.profiles[0]
    assert p0["factor"] == "0" and p0["marker_genes"] == ["A", "B"] and b.tissues == ["toy tissue"]
    assert set(p0["evidence"]["marker_specificity"].values()) <= {"exclusive", "highest", "top3", "shared"}
    ctx = S.prompt_context(b.profiles, [], b.tissues, [], "human", "either", False)
    name, system, user, schema, ids = S.build_request(ctx, b.profiles[:2], "batch01")
    assert ids == ["0", "1"] and "toy tissue" in user and '"id": "0"' in user
    assert "for contrast only" in user and S.EXT_HEADING not in user, "the third label is listed for contrast"
    assert schema["required"] == ["dataset_summary", "annotations"]
    ext = {"notes": f"\n\n{S.EXT_HEADING}\n- a note\n", "factors": {"0": {"roi": 1}}, "trailer": "\nTRAILER"}
    _n, _s, user2, _sc, _i = S.build_request(ctx, b.profiles[:2], "batch01", ext)
    assert user2.endswith("TRAILER") and '"cartoagent": {"roi": 1}' in user2 and "- a note" in user2
    try:
        S.prompt_context(b.profiles, [], b.tissues, [], "human", "either", True)
    except S.SchemeError as e:
        assert "--closed requires --candidates" in str(e)
    else:
        raise AssertionError("a closed list without candidates must stop")
    assert S.normalize_alias("naive T cell") and len(S.make_batches(b.profiles, 2)) == 2


def answer(evi, **change):
    prof = {p["factor"]: p for p in evi["profiles"]}
    rows = []
    for f in evi["usable"]:
        g = prof[f]["marker_genes"]
        rows.append({"factor": f, "label": f"{g[0]} program", "alias": f"{g[0]}Program", "kind": "program",
                     "compartment": "program", "confidence": "high", "key_genes": g[:3], "alternatives": [],
                     "rationale": "Test answer.", "in_candidate_set": False})
    doc = {"dataset_summary": "Toy.", "annotations": rows}
    doc.update(change)
    return doc


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = AL.main(argv)
    return code, out.getvalue(), err.getvalue()


def stops(argv, words):
    code, _out, err = run(argv)
    lines = [ln for ln in err.splitlines() if ln.startswith("error: ")]
    assert code == 2 and len(lines) == 1 and words in lines[0], (code, err)


def check_script():
    res, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    common = ["evidence", "--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--model", "toyR", "--organism", "human",
              "--tissue", "toy tissue (test)", "--out-dir", res, "--work-dir", work]
    stops(common, "No label of toyR has 5 marker genes")
    code, out, err = run(common + ["--min-markers", "1"])
    assert code == 0, err
    o = os.path.join(res, "toyR")
    assert sorted(os.listdir(res)) == ["toyR.evidence.json", "toyR.evidence.settings.txt", "toyR.evidence.tsv",
                                       "toyR.names.json", "toyR.prompt.md", "toyR.schema.json"]
    assert sorted(os.listdir(os.path.join(work, "toyR"))) == ["toyR-bulk-de.tsv", "toyR-model.tsv", "toyR-rgb.tsv"]
    evi = json.load(open(o + ".evidence.json"))
    assert evi["family"] == "external" and evi["mode"] == "either" and evi["n_labels"] == 4 and "names" not in evi
    assert evi["usable"] == ["0", "1", "2", "3"] and evi["tissues"] == ["toy tissue (test)"]
    assert evi["profiles"][0]["marker_genes"][:2] == ["G0a", "G0b"]
    prompt = open(o + ".prompt.md").read()
    names = json.load(open(o + ".names.json"))
    assert names["0"] == {"current": "Tubule", "source": "alias_ai", "status": "draft", "alias": "",
                          "alias_ai": "Tubule"}
    for words in ("toy tissue (test)", S.EXT_HEADING, "Profiles: toyR-model.tsv; DE: toyR-bulk-de.tsv", "gene panel (",
                  S.EXT_RULES_HEADING, f"`{o}.annotations.json`", "annotate_labels.py", f" apply {o}.annotations.json",
                  "Response schema (JSON Schema)"):
        assert words in prompt, words
    assert "Tubule" not in prompt and "TCell" not in prompt, "the prompt leaves the names in use out"
    tsv = pd.read_csv(o + ".evidence.tsv", sep="\t")
    assert tsv["factor"].tolist() == [0, 1, 2, 3] and tsv["usable"].all() and "abundance" in tsv.columns
    st = open(o + ".evidence.settings.txt").read()
    for words in ("organism: human", "tissue: toy tissue (test)", "Catalog key `model`", "Catalog key `de`",
                  "min_markers: 1", "labels sent: 4 of 4", "joint.v2"):
        assert words in st, words

    # the answer: an invented gene and a missing label stop; nothing but the validation table is written
    bad = answer(evi)
    bad["annotations"][0]["key_genes"] = ["NOTAGENE"]
    bad["annotations"].pop()
    json.dump(bad, open(o + ".annotations.json", "w"))
    stops(["apply", o + ".annotations.json"], "2 error(s)")
    val = pd.read_csv(o + ".validation.tsv", sep="\t")
    assert (val["severity"] == "error").sum() == 2 and not os.path.exists(o + ".names.tsv")
    assert any("not on the gene panel" in m for m in val["message"]) and any("not annotated" in m for m in val["message"])

    good = answer(evi)
    good["annotations"][3].update(label="Unresolved", alias="Unresolved", kind="unresolved", confidence="low")
    json.dump(good, open(o + ".annotations.json", "w"))
    code, out, err = run(["apply", o + ".annotations.json", "--annotator", "test agent"])
    assert code == 0, err
    for f in ("validation.tsv", "annotations.tsv", "alias.tsv", "review.tsv", "diff.tsv", "names.tsv",
              "apply.settings.txt"):
        assert os.path.isfile(f"{o}.{f}"), f
    ann = pd.read_csv(o + ".annotations.tsv", sep="\t")
    assert ann["status"].tolist() == ["assigned", "assigned", "assigned", "unfitted"]
    diff = pd.read_csv(o + ".diff.tsv", sep="\t")
    assert diff["current_name"].tolist() == ["Tubule", "TCell", "Vessel", "BCell"]
    assert diff["new_name"].iloc[0] == "G0a program" and diff["vs_current"].iloc[0] == "different"
    nt = pd.read_csv(o + ".names.tsv", sep="\t")
    assert list(nt.columns) == list(AL.NAMES_COLUMNS) and nt["status"].tolist() == ["draft"] * 4
    assert nt["name"].iloc[0] == "G0a program" and nt["name"].iloc[3].startswith("Unresolved (")
    assert "was: Tubule" in nt["note"].iloc[0] and "annotate_labels.py apply" in nt["evidence_source"].iloc[0]
    assert "annotator: test agent" in open(o + ".apply.settings.txt").read()
    assert "draft until the user approves" in out

    # an approved row is kept; a draft row is replaced
    lines = open(o + ".names.tsv").read().split("\n")
    c = lines[1].split("\t")
    c[1], c[2] = "Proximal tubule", "approved"
    lines[1] = "\t".join(c)
    open(o + ".names.tsv", "w").write("\n".join(lines))
    good["annotations"][1]["label"] = "T cells"
    json.dump(good, open(o + ".annotations.json", "w"))
    assert run(["apply", o + ".annotations.json"])[0] == 0
    nt = pd.read_csv(o + ".names.tsv", sep="\t")
    assert nt["name"].tolist()[:2] == ["Proximal tubule", "T cells"] and nt["status"].tolist()[:2] == ["approved",
                                                                                                    "draft"]
    assert "proposed " in nt["note"].iloc[0] and "G0a program" in nt["note"].iloc[0]
    assert "kept 1" in open(o + ".apply.settings.txt").read()

    # batches; markers computed when the Dataset publishes no marker table; stops
    code, out, err = run(common + ["--min-markers", "1", "--batch-size", "2", "--name", "b"])
    assert code == 0 and os.path.isfile(os.path.join(res, "b.batch02.prompt.md")), err
    p2 = open(os.path.join(res, "b.batch02.prompt.md")).read()
    assert "This is batch02 of 2" in p2 and "b.batch01.annotations.json" in p2 and "for contrast only" in p2
    stops(["apply", os.path.join(res, "b.batch01.annotations.json"), o + ".annotations.json"], "different runs")
    folder = os.path.join(TMP, "node")
    shutil.copytree(toy.TOY, folder)
    cat = open(os.path.join(folder, "catalog.yaml")).read()
    open(os.path.join(folder, "catalog.yaml"), "w").write(cat.replace("    de: toyR-bulk-de.tsv\n", ""))
    alt = ["evidence", "--dataset", toy.ADDR, "--catalog-dir", folder, "--model", "toyR", "--organism", "human",
           "--tissue", "t", "--out-dir", os.path.join(TMP, "r2"), "--work-dir", work, "--min-markers", "1"]
    assert run(alt)[0] == 0
    assert "computed from the gene-by-label table" in open(os.path.join(TMP, "r2", "toyR.evidence.settings.txt")).read()
    open(os.path.join(folder, "catalog.yaml"), "w").write(cat.replace("    model: toyR-model.tsv\n", ""))
    stops(alt, "publishes no gene-by-label table")
    stops(common + ["--closed", "--min-markers", "1"], "--closed requires --candidates.")
    multi = os.path.join(TMP, "toy-multi")
    toy.toy_multi(multi)
    jm = ["evidence", "--model", "toyR", "--organism", "human", "--tissue", "t", "--out-dir", os.path.join(TMP, "r3"),
          "--work-dir", work, "--min-markers", "1"]
    stops(jm + ["--dataset", toy.MULTI_ADDR, "--catalog-dir", multi], "holds several Samples")
    sample = toy.MULTI_ADDR.replace("multi-catalog.yaml", "toy-multi-c1/catalog.yaml")
    code, _o, err = run(jm + ["--dataset", sample, "--catalog-dir", os.path.join(multi, "toy-multi-c1")])
    assert code == 0, err
    assert "joint fit: yes" in open(os.path.join(TMP, "r3", "toyR.evidence.settings.txt")).read()
    assert "joint fit: no" in st
    stops(common[:6] + ["nomodel"] + common[7:] + ["--min-markers", "1"], "no factor layer 'nomodel'")
    stops(["apply", os.path.join(TMP, "none.annotations.json")], "not found")


def check_names_table():
    p = os.path.join(TMP, "n", "names.tsv")
    r = AL.merge_names(p, {1: {"name": "B", "note": "n1"}, 0: {"name": "A"}}, today="2026-01-01")
    assert r == {"added": [0, 1], "updated": [], "kept": []}
    rows = AL.read_names_table(p)
    assert [x["K"] for x in rows] == ["0", "1"] and rows[1]["status"] == "draft" and rows[1]["note"] == "n1"
    text = open(p).read().replace("0\tA\tdraft", "0\tA\trejected")
    open(p, "w").write(text)
    r = AL.merge_names(p, {0: {"name": "A2"}, 1: {"name": "B2"}, 5: {"name": "F"}}, today="2026-01-01")
    assert r == {"added": [5], "updated": [1], "kept": [0]}
    rows = {x["K"]: x for x in AL.read_names_table(p)}
    assert rows["0"]["name"] == "A" and rows["0"]["note"] == "proposed 2026-01-01: A2" and rows["1"]["name"] == "B2"
    open(p, "w").write("id\tname\n0\tA\n")
    try:
        AL.read_names_table(p)
    except AL.AnnotateError as e:
        assert "columns K and name" in str(e)
    else:
        raise AssertionError("a table without K must stop")


def check_candidates():
    out = os.path.join(TMP, "cand", "c.json")
    code, _o, err = run(["candidates", "--organism", "human", "--tissue", "toy tissue", "--out", out])
    assert code == 0, err
    prompt = open(out[:-5] + ".prompt.md").read()
    assert "toy tissue" in prompt and "--ingest" in prompt and os.path.isfile(out[:-5] + ".schema.json")
    raw = {"candidates": [{"label": "t cell", "kind": "cell_type", "canonical_markers": ["G1a", "G1b", "XX"]},
                          {"label": "Unknown", "kind": "cell_type", "canonical_markers": ["G0a"]}]}
    issues = []
    V.check_schema(raw, S.CANDIDATES_SCHEMA, "$", issues)
    if [i for i in issues if i[1] == "error"]:               # the schema asks for more fields: fill them plainly
        need = S.CANDIDATES_SCHEMA["properties"]["candidates"]["items"]["required"]
        for c in raw["candidates"]:
            for k in need:
                c.setdefault(k, "" if k not in ("canonical_markers", "tissues") else [])
    json.dump(raw, open(out[:-5] + ".raw.json", "w"))
    code, o, err = run(["candidates", "--organism", "human", "--tissue", "toy tissue", "--ingest",
                        out[:-5] + ".raw.json", "--out", out])
    assert code == 0, err
    doc = json.load(open(out))
    labels = [c["label"] for c in doc["candidates"]]
    assert labels and "Unknown" not in labels and all(" " not in x for x in labels)
    res = os.path.join(TMP, "rc")
    code, _o, err = run(["evidence", "--dataset", toy.ADDR, "--catalog-dir", toy.TOY, "--model", "toyR",
                         "--organism", "human", "--tissue", "toy tissue", "--out-dir", res, "--work-dir",
                         os.path.join(TMP, "work"), "--min-markers", "1", "--candidates", out, "--closed"])
    assert code == 0, err
    prompt = open(os.path.join(res, "toyR.prompt.md")).read()
    assert "a closed list" in prompt and labels[0] in prompt
    open(out[:-5] + ".raw.json", "w").write("{}")
    stops(["candidates", "--organism", "human", "--tissue", "t", "--ingest", out[:-5] + ".raw.json", "--out", out],
          "does not follow the schema")


def main():
    checks = (check_scheme, check_script, check_names_table, check_candidates)
    try:
        for fn in checks:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
        assert "scipy" not in sys.modules
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_annotate_labels.py ({len(checks)} checks)")


if __name__ == "__main__":
    main()
