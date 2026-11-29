#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-27 (generalizable-gates sweep, user ruling "profile, not default").
#   Transform: author. Pins behaviours of cartoagent_lite/profiles.py (docs/profiles.md). Stdlib only, offline.
"""Declared dataset profiles: load by name and by path, merge of per-module fragments, the ProfileRequired refusal,
the UNMEASURED default for optional detectors, Profile.none(), fragment schema refusals (duplicate key, unknown field,
missing / unclassed provenance), copies not references, cwd independence, config-relative paths.

Run: python3 tests/test_profiles.py
"""

import copy
import json
import os
import pickle
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import profiles as P  # noqa: E402

KIT = {"band_min": {"value": 20, "provenance": "INHERITED: original domain_kit default", "source": "cartoagent_lite/kit.py:176"},
       "_comment": "comment keys are not loaded"}
QC = {"tech_genes": {"value": ["Gm42418", "AY036118"], "provenance": "DRAFT", "source": "cartoagent_lite/qc_checks.py",
                     "note": "pup / MOSTA artefact genes"}}


def write(d, fn, obj_or_text):
    with open(os.path.join(d, fn), "w") as fh:
        fh.write(obj_or_text if isinstance(obj_or_text, str) else json.dumps(obj_or_text))


def two_fragment_dir():
    d = tempfile.mkdtemp(prefix="cartoagent_lite_profile_test_")
    write(d, "kit.json", KIT)
    write(d, "qc_checks.json", QC)
    write(d, "README.md", "not a fragment")
    return d


def expect(exc, fn, label, contains=()):
    try:
        fn()
    except exc as e:
        for c in contains:
            assert c in str(e), f"{label}: message lacks {c!r}: {e}"
        return e
    raise AssertionError(f"{label}: expected {exc.__name__}, none raised")


def check_load_named():
    assert {"pup_xenium5k", "mosta_stereoseq"} <= set(P.available()), P.available()
    for name in ("pup_xenium5k", "mosta_stereoseq"):
        prof = P.load(name)
        assert prof.name == name and os.path.isdir(prof.path)
        assert "_meta" in prof.modules(), prof.modules()   # module groups add their own fragments beside _meta
        assert prof.keys("_meta") == ["dataset", "lattice_um", "panel", "platform"], prof.keys("_meta")
        assert prof.get("_meta", "lattice_um") == 18
        assert P.provenance_class(prof.provenance("_meta", "lattice_um")) == "DECLARED"
    assert P.load("pup_xenium5k").get("_meta", "platform") == "Xenium Prime 5K"
    assert P.load("mosta_stereoseq").get("_meta", "platform") == "Stereo-seq"
    expect(P.ProfileError, lambda: P.load("no_such_profile"), "unknown name",
           contains=("no_such_profile", "pup_xenium5k", "mosta_stereoseq"))


def check_merge_two_fragments():
    d = two_fragment_dir()
    prof = P.load(d)                                   # absolute path -> a path, not a name
    assert prof.modules() == ["kit", "qc_checks"], prof.modules()
    assert prof.keys("kit") == ["band_min"], "comment key loaded"
    assert prof.get("kit", "band_min") == 20
    assert prof.get("qc_checks", "tech_genes") == ["Gm42418", "AY036118"]
    assert prof.provenance("kit", "band_min") == "INHERITED: original domain_kit default"
    assert prof.source("kit", "band_min") == "cartoagent_lite/kit.py:176"
    assert prof.entry("qc_checks", "tech_genes")["note"] == "pup / MOSTA artefact genes"
    assert prof.to_dict() == {"kit": {"band_min": KIT["band_min"]}, "qc_checks": QC}
    assert prof.has("kit", "band_min") and not prof.has("kit", "gap_ratio") and not prof.has("peel", "bar")


def check_profile_required():
    prof = P.load(two_fragment_dir())
    e = expect(P.ProfileRequired, lambda: prof.get("kit", "gap_ratio"), "missing key",
               contains=("kit.gap_ratio", "must declare", os.path.join(prof.path, "kit.json")))
    assert isinstance(e, LookupError) and not str(e).startswith("'"), "message must not be KeyError-quoted"
    assert (e.module, e.key) == ("kit", "gap_ratio")
    e2 = pickle.loads(pickle.dumps(e))                 # a worker's refusal reaches the parent intact
    assert type(e2) is P.ProfileRequired and str(e2) == str(e) and e2.key == "gap_ratio"
    expect(P.ProfileRequired, lambda: prof.get("peel", "bar"), "missing module", contains=("peel.bar",))
    expect(P.ProfileRequired, lambda: prof.provenance("peel", "bar"), "provenance of missing", contains=("peel.bar",))
    # only UNMEASURED is accepted as a default: a literal default would reinstate an undeclared constant
    expect(TypeError, lambda: prof.get("kit", "gap_ratio", 5.0), "literal default", contains=("UNMEASURED",))
    expect(TypeError, lambda: prof.get("kit", "band_min", default=None), "None default")


def check_unmeasured_default():
    prof = P.load(two_fragment_dir())
    v = prof.get("qc_checks", "mito_regex", default=P.UNMEASURED)
    assert P.is_unmeasured(v) and v is P.UNMEASURED and str(v) == "UNMEASURED"
    assert prof.get("kit", "band_min", default=P.UNMEASURED) == 20, "declared value must win over the default"
    for other in (None, 0, False, [], "", "UNMEASURED"):
        assert not P.is_unmeasured(other) and v != other, f"UNMEASURED equals {other!r}"
    expect(TypeError, lambda: bool(v), "truth value")   # never readable as 'found none'
    assert copy.copy(v) is v and copy.deepcopy(v) is v and pickle.loads(pickle.dumps(v)) is v
    assert copy.deepcopy({"g": v})["g"] is v


def check_none():
    for prof in (P.Profile.none(), P.load(None), P.load("none"), P.from_config({})):
        assert prof.name == "none" and prof.path is None and prof.modules() == []
        e = expect(P.ProfileRequired, lambda: prof.get("kit", "band_min"), "none() required",
                   contains=("'none'", "kit.band_min", "--profile"))
        assert e.module == "kit"
        assert P.is_unmeasured(prof.get("qc_checks", "tech_genes", P.UNMEASURED))


def check_returns_copies():
    prof = P.load(two_fragment_dir())
    g = prof.get("qc_checks", "tech_genes")
    g.append("Mki67")
    prof.entry("qc_checks", "tech_genes")["value"].append("Malat1")
    prof.to_dict()["qc_checks"]["tech_genes"]["value"].clear()
    assert prof.get("qc_checks", "tech_genes") == ["Gm42418", "AY036118"], "profile mutated through a returned value"


def check_schema_refusals():
    bad = {
        "dup key": '{"a": {"value": 1, "provenance": "DRAFT", "source": "x"}, '
                   '"a": {"value": 2, "provenance": "DRAFT", "source": "x"}}',
        "unknown field": {"a": {"value": 1, "provenance": "DRAFT", "source": "x", "vlaue": 2}},
        "missing provenance": {"a": {"value": 1, "source": "x"}},
        "missing source": {"a": {"value": 1, "provenance": "DRAFT"}},
        "missing value": {"a": {"provenance": "DRAFT", "source": "x"}},
        "unclassed provenance": {"a": {"value": 1, "provenance": "set by me", "source": "x"}},
        "empty source": {"a": {"value": 1, "provenance": "RULING", "source": " "}},
        "bare value": {"a": 1},
        "not an object": "[1, 2]",
        "bad json": "{",
        "NaN value": '{"a": {"value": NaN, "provenance": "DRAFT", "source": "x"}}',      # Codex PR #58: a NaN bar opened its gate
        "Infinity in a list": '{"a": {"value": [1, Infinity], "provenance": "DRAFT", "source": "x"}}',
    }
    for label, content in bad.items():
        d = tempfile.mkdtemp(prefix="cartoagent_lite_profile_bad_")
        write(d, "kit.json", content)
        expect(P.ProfileError, lambda: P.load(d), label, contains=("kit.json",))
    d = tempfile.mkdtemp(prefix="cartoagent_lite_profile_bad_")
    write(d, "kit-v2.json", {})
    expect(P.ProfileError, lambda: P.load(d), "non-identifier module name")
    expect(P.ProfileError, lambda: P.load(os.path.join(d, "missing_dir")), "missing directory")
    # every provenance class is accepted, case-insensitive, with free text after the class word
    for cls in P.PROVENANCE_CLASSES:
        d = tempfile.mkdtemp(prefix="cartoagent_lite_profile_ok_")
        write(d, "kit.json", {"a": {"value": 1, "provenance": f"{cls.lower()}: on X", "source": "x"}})
        assert P.provenance_class(P.load(d).provenance("kit", "a")) == cls


def check_cwd_independence_and_config_paths():
    reference = P.load("pup_xenium5k").to_dict()
    prev = os.getcwd()
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_cwd_test_")
    os.mkdir(os.path.join(tmp, "pup_xenium5k"))        # a same-named cwd directory must not shadow the repo profile
    try:
        os.chdir(tmp)
        assert P.load("pup_xenium5k").to_dict() == reference, "name lookup depends on cwd"
    finally:
        os.chdir(prev)
    # a config's relative "profile" path resolves against the config file's directory, not the cwd
    root = tempfile.mkdtemp(prefix="cartoagent_lite_cfg_test_")
    prof_dir = os.path.join(root, "myprofile")
    os.mkdir(prof_dir)
    write(prof_dir, "kit.json", KIT)
    cfg_path = os.path.join(root, "run.json")
    cfg = {"profile": "./myprofile"}
    write(root, "run.json", cfg)
    assert P.from_config(cfg, cfg_path).get("kit", "band_min") == 20
    assert P.from_config({"profile": "mosta_stereoseq"}, cfg_path).name == "mosta_stereoseq"
    assert P.load(P.load("mosta_stereoseq")).name == "mosta_stereoseq", "a Profile passes through load()"


def check_cli_arg():
    import argparse
    ap = P.add_cli_arg(argparse.ArgumentParser())
    assert ap.parse_args([]).profile is None and P.load(ap.parse_args([]).profile).name == "none"
    assert P.load(ap.parse_args(["--profile", "pup_xenium5k"]).profile).name == "pup_xenium5k"


def check_units_per_um():
    """Fix round 1 item 2: one resolver for coordinate units (kit, peel, sections, qc_checks, tree_regions): the flag wins, else
    thin_tier.units_per_um (MOSTA 2.0, pup 1.0), neither refuses; a module params dict carrying '_profile' works too."""
    assert P.units_per_um(None, "mosta_stereoseq") == 2.0 and P.units_per_um(None, "pup_xenium5k") == 1.0
    assert P.units_per_um(3, "mosta_stereoseq") == 3.0
    assert P.units_per_um(None, {"_profile": P.load("mosta_stereoseq")}) == 2.0
    try:
        P.units_per_um(None, None)
        raise AssertionError("no flag and no profile must refuse")
    except P.ProfileRequired as e:
        assert "thin_tier.units_per_um" in str(e), e
    for bad in (0, -2.0, float("nan"), True, float("inf"), float("-inf")):   # fix round 2 item 5: inf refused too
        try:
            P.units_per_um(bad, "pup_xenium5k")
            raise AssertionError(f"accepted units_per_um {bad!r}")
        except ValueError:
            pass
    # the CLI path: argparse's float() takes "inf" / "nan"; the resolver refuses them before any file is read
    from cartoagent_lite import tree_regions as TR
    for flag in ("inf", "nan"):
        try:
            TR.main(["build", "--hex", "no_hex", "--features", "no_feat", "--results", "no_r", "--models", "no_m",
                     "--lattice-um", "18", "--out", "no_out", "--units-per-um", flag, "--profile", "pup_xenium5k"])
            raise AssertionError(f"the CLI accepted --units-per-um {flag}")
        except ValueError as e:
            assert "finite number > 0" in str(e), e


CHECKS = [check_load_named, check_merge_two_fragments, check_profile_required, check_unmeasured_default, check_none,
          check_returns_copies, check_schema_refusals, check_cwd_independence_and_config_paths, check_cli_arg,
          check_units_per_um]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_profiles.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
