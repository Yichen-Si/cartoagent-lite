#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-29 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help checks need numpy, pandas and matplotlib).
"""The define-regions skill: SKILL.md names no command of either tool, says which commands page to follow and where
it runs, and cites only files that exist; reference/lite.md and reference/regions.md name only options that
cartoagent_lite/regions.py (or, for the dot plot and the Bookmark lines, dotplot.py and bookmark_file.py) has, and
the commands in their code blocks parse; the skill stays generic; cartoagent's own page is not in lite.

Run: python3 tests/test_skill_define_regions.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "define-regions")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"), os.path.join("reference", "regions.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")

from test_skill_marker_dotplot import GENERIC, code_blocks  # noqa: E402


def read(*parts):
    with open(os.path.join(SKILL_DIR, *parts), encoding="utf-8") as f:
        return f.read()


def options(script, *sub):
    r = subprocess.run([sys.executable, os.path.join(LITE, script), *sub, "--help"], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert r.returncode == 0 and "usage:" in r.stdout, r.stderr
    return set(OPT.findall(r.stdout)) | {"--help"}


def check_files():
    for f in FILES:
        assert os.path.isfile(os.path.join(SKILL_DIR, f)), f
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent.md")), \
        "reference/cartoagent.md belongs to cartoagent's copy only"
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent"))


def check_skill_md():
    text = read("SKILL.md")
    m = re.match(r"---\nname: define-regions\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 391 and 'Use for "' in desc and "Runs anywhere for detection" in desc, len(desc)
    assert "cartoagent" not in desc, "the description names neither tool"
    assert FOLLOW in text, "SKILL.md must say which commands page to follow"
    assert "**Where it runs.**" in text
    assert "regions.py" not in text and not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(roi|plot|bookmark)", text), "SKILL.md names no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert not re.search(r"claude", text, re.I)
    assert len(text.splitlines()) < 500
    for link in re.findall(r"\]\((reference/[^)]+)\)", text):
        assert os.path.isfile(os.path.join(SKILL_DIR, link)), f"SKILL.md cites {link}, which does not exist"
    for words in ("**An ROI file is the identity of a region.**", "**Tune to find the structures the user describes, "
                  "not a count.**", "detected from the factor map, not drawn by hand", "**do not detect**",
                  "Open the review figure and look at it yourself"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    det = options("regions.py", "detect")
    dot = options("dotplot.py")
    bm = options("bookmark_file.py", "write") | options("bookmark_file.py", "check")
    lite = read("reference", "lite.md")
    calls = [line for line in code_blocks(lite) if re.search(r"python3?\s+\S*\.py", line)]
    assert sum("regions.py" in c for c in calls) >= 2, "the factors list and the detect command in code blocks"
    for line in calls:
        have = det if "regions.py" in line else dot if "dotplot.py" in line else bm
        bad = sorted(set(OPT.findall(line.split("#")[0])) - have)
        assert not bad, f"no option {bad}: {line.strip()}"
    bad = sorted(set(OPT.findall(lite)) - det - dot - bm)
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    bad = sorted(set(OPT.findall(read("reference", "regions.md"))) - det)
    assert not bad, f"reference/regions.md names options that regions.py detect does not have: {bad}"
    sys.path.insert(0, REPO_ROOT)
    from cartoagent_lite import regions as R
    for col in R.TABLE_COLS:
        assert f"`{col}`" in read("reference", "regions.md") or col in lite, f"the column {col} is not explained"


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_define_regions.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
