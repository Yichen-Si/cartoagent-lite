#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Stdlib only, offline (the --help check needs numpy, pandas and matplotlib).
"""The marker-dotplot skill: SKILL.md names no command of either tool, says which commands page to follow and where
it runs, and cites only files that exist; reference/lite.md names only options that cartoagent_lite/dotplot.py has;
the skill stays generic; cartoagent's own page is not in lite.

Run: python3 tests/test_skill_marker_dotplot.py
"""

import importlib.util
import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "marker-dotplot")
SCRIPT = os.path.join(REPO_ROOT, "cartoagent_lite", "dotplot.py")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"), os.path.join("reference", "dots.md"))
# the generic-skill rules of the cartoagent skill linter that matter here (a copy of this skill is linted there)
GENERIC = {
    "model id": re.compile(r"(?<![\w<-])t\d+(?:\.\d+)?[-_]f\d+\b"),
    "batch path": re.compile(r"\bbatch=\d{4}_\d{2}\b"),
    "dated id": re.compile(r"(?<![\w.-])[a-z][a-z0-9]*(?:-[a-z0-9]+){2,}-20\d{6}[a-z]?(?:-[a-z0-9]+)*(?![\w-])"),
    "factor number": re.compile(r"\b(?:[Ff]actor|[Pp]rogram|[Cc]luster|[Tt]opic) #?\d+\b(?!\.\.)"),
    "machine path": re.compile(r"(?:^|(?<=[\s`'\"(=:,]))/(?:Users|home|private|tmp|var|opt|mnt|data|scratch)/[\w.~-]"),
    "home path": re.compile(r"(?:^|(?<=[\s`'\"(=:,]))~/[\w-]"),
}


def read(*parts):
    with open(os.path.join(SKILL_DIR, *parts), encoding="utf-8") as f:
        return f.read()


def code_blocks(text):
    """Logical lines (backslash continuations joined) of the fenced code blocks."""
    out, block, inside = [], [], False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            if inside:
                out += "\n".join(block).replace("\\\n", " ").splitlines()
                block = []
            inside = not inside
            continue
        if inside:
            block.append(line)
    return out


def check_files():
    for f in FILES:
        assert os.path.isfile(os.path.join(SKILL_DIR, f)), f
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent.md")), \
        "reference/cartoagent.md belongs to cartoagent's copy only"
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent"))


def check_skill_md():
    text = read("SKILL.md")
    m = re.match(r"---\nname: marker-dotplot\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 300 and 'Use for "' in desc, len(desc)
    assert FOLLOW in text, "SKILL.md must say which commands page to follow"
    assert "**Where it runs.**" in text, "SKILL.md must say in one line where it can run"
    assert "dotplot.py" not in text, "SKILL.md names no script: the commands are in reference/"
    assert not re.search(r"cartoagent\s+plot", text), "SKILL.md names no cartoagent command"
    assert not re.search(r"claude", text, re.I), "SKILL.md names no agent product"
    assert len(text.splitlines()) < 500
    for link in re.findall(r"\]\((reference/[^)]+)\)", text):
        assert os.path.isfile(os.path.join(SKILL_DIR, link)), f"SKILL.md cites {link}, which does not exist"
    assert "never** the fraction of cells or pixels" in text


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
    for name in FILES[1:]:
        assert not re.search(r"claude", read(name), re.I), f"{name} is copied into cartoagent: no agent product"


def check_lite_md_options():
    if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas", "matplotlib")):
        print("  SKIP: lite_md_options (numpy, pandas or matplotlib not importable)")
        return
    r = subprocess.run([sys.executable, SCRIPT, "--help"], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert r.returncode == 0 and "usage:" in r.stdout, r.stderr
    have = set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)", r.stdout)) | {"--help"}
    text = read("reference", "lite.md")
    calls = [line for line in code_blocks(text) if re.search(r"python3?\s+\S*dotplot\.py", line)]
    assert len(calls) >= 3, "reference/lite.md shows the draw, local and redraw commands in code blocks"
    for line in calls:
        bad = sorted(set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)", line.split("#")[0])) - have)
        assert not bad, f"dotplot.py has no option {bad}: {line.strip()}"
    named = set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])", text))
    bad = sorted(named - have)
    assert not bad, f"reference/lite.md names options that dotplot.py does not have: {bad}"
    dots = read("reference", "dots.md")
    sys.path.insert(0, REPO_ROOT)
    from cartoagent_lite import dotplot as ld
    for col in ld.TIDY_COLS + ld.DETAIL_COLS:
        assert f"`{col}`" in dots, f"reference/dots.md does not explain the column {col}"


CHECKS = [check_files, check_skill_md, check_generic, check_lite_md_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_marker_dotplot.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
