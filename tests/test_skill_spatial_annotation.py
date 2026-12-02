#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy).
"""The spatial-annotation skill: SKILL.md names no script, command or option of either tool, says which commands page
to follow, where it runs (a server and local data; the short route for a deployed Dataset anywhere, with its limits)
and what the scripts do and do not do yet; reference/lite.md names
only scripts, sub-commands and options that exist and points to the runbook; the skill stays generic; cartoagent's own
pages are not in lite.

Run: python3 tests/test_skill_spatial_annotation.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "spatial-annotation")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")
SUBS = {"catalog": ("check", "evidence", "merge"), "anatomy_gate": ("check", "run"),
        "factor_catalog": ("build", "round", "stop", "release"), "subfactor": ("combine", "subfactorize", "stale"),
        "annotview": ("build", "merge", "serve"), "qc_checks": ("mask", "artefact"), "tree_route": ("run",),
        "region_names": ("inputs", "names")}
PLAIN = ("ksuggest", "hex_outline", "partition")

from test_skill_marker_dotplot import GENERIC  # noqa: E402


def read(*parts):
    with open(os.path.join(SKILL_DIR, *parts), encoding="utf-8") as f:
        return f.read()


def options(script, *sub):
    r = subprocess.run([sys.executable, os.path.join(LITE, script + ".py"), *sub, "--help"], capture_output=True,
                       text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert r.returncode == 0 and "usage:" in r.stdout, (script, sub, r.stderr[-300:])
    return set(OPT.findall(r.stdout)) | {"--help"}


def check_files():
    for f in FILES:
        assert os.path.isfile(os.path.join(SKILL_DIR, f)), f
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent.md")), \
        "reference/cartoagent.md belongs to cartoagent's copy only"
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent"))
    for f in ("runbooks/annotation_loop.md", "docs/catalog_format.md", "docs/annotation_loop.svg"):
        assert os.path.isfile(os.path.join(REPO_ROOT, f)), f"reference/lite.md points to {f}"


def check_skill_md():
    text = read("SKILL.md")
    m = re.match(r"---\nname: spatial-annotation\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 372 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's annotate-regions was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert "need a server and local data" in text
    assert not re.search(r"\b\w+\.py\b", text), "no script named"
    assert not re.search(r"cartoagent\s+(annotate|names|domains|tissue-domains)\b", text), "no command"
    assert not OPT.search(text), "no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes\s*\|$", ln)]
    never = [ln for ln in table if re.search(r"\|\s*no\s*\|\s*yes\s*\|$", ln)]
    assert not later, later                                          # the short route does it since 2026-12-02
    route = [ln for ln in table if "no new fit" in ln]
    assert len(route) == 1 and re.search(r"\|\s*yes, the short route below\s*\|\s*yes\s*\|$", route[0]), route
    short = text.split("## From a deployed Dataset, no fit", 1)
    assert len(short) == 2, "the short route has its own section"
    short = short[1].split("\n## ", 1)[0]
    for words in ("The user gives the size floor", "not tested over repeated fits", "under the size floor",
                  "not a second line of evidence", "every light is grey", "need local fits",
                  "Every name is a draft", "approval is the user's word"):
        assert words in short, words
    assert len(never) == 1 and "approved names" in never[0], never
    for words in ("Round 0 is genes only", "Names cite shown genes", "it never confirms", "not contradicted",
                  "**draft** until the user", "The tools call no network and no LLM",
                  "the user chooses", "Release only when the user says so", "never confirmed",
                  "Nothing is uploaded by the loop itself"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    lite = read("reference", "lite.md")
    have = {}
    for script, subs in SUBS.items():
        for sub in subs:
            have[(script, sub)] = options(script, sub)
    for script in PLAIN:
        have[(script, None)] = options(script)
    for script, sub in re.findall(r"`(\w+)\.py(?: (\w+))?", lite):
        assert os.path.isfile(os.path.join(LITE, script + ".py")), f"no script {script}.py"
        if script in SUBS and sub:
            assert sub in SUBS[script], f"{script}.py has no sub-command {sub}"
    for span in re.findall(r"`([^`\n]*\.py[^`\n]*)`", lite):       # a code span that names a script: its options exist
        m = re.match(r"(?:python3 \S*?)?(\w+)\.py(?: (\w+))?", span)
        if not m or not OPT.search(span):
            continue
        script, sub = m.group(1), m.group(2)
        key = (script, sub if script in SUBS else None)
        assert key in have, f"a script or sub-command this test does not know: {span}"
        bad = sorted(set(OPT.findall(span)) - have[key])
        assert not bad, f"no option {bad}: {span}"
    everything = set().union(*have.values())
    bad = sorted(set(OPT.findall(lite)) - everything)
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    tail = lite.split("## Not done by the scripts yet", 1)
    assert len(tail) == 2 and "no new fit" in tail[1] and "Approved names" in tail[1]
    route = lite.split("## From a deployed Dataset, no fit", 1)
    assert len(route) == 2 and "**What still needs local fits**" in route[1]
    for words in ("They need a server and local data", "runbooks/annotation_loop.md", "docs/catalog_format.md",
                  "ProfileRequired", "Never pick K yourself", "never approved"):
        assert words in lite, words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_spatial_annotation.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
