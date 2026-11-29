#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Stdlib only, offline.
"""The section-identification skill: SKILL.md names no command of either tool and says which commands page to
follow; reference/lite.md names only subcommands and options that cartoagent_lite/sections.py has; every heading
SKILL.md cites is a heading of reference/procedure.md; cartoagent's own page is not in lite.

Run: python3 tests/test_skill_section_identification.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "section-identification")
SCRIPT = os.path.join(REPO_ROOT, "cartoagent_lite", "sections.py")
SUBCOMMANDS = ("detect", "points", "pin", "catalog")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
CITED = ("Completion criteria", "Mask failure modes", "The count floor", "Point-lattice path",
         "Vision drafts of a mapping")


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
    assert os.path.isfile(os.path.join(SKILL_DIR, "reference", "lite.md"))
    assert os.path.isfile(os.path.join(SKILL_DIR, "reference", "procedure.md"))
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent.md")), \
        "reference/cartoagent.md belongs to cartoagent's copy only"
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent"))


def check_skill_md():
    text = read("SKILL.md")
    assert FOLLOW in text, "SKILL.md must say which commands page to follow"
    assert "**Where it runs.**" in text, "SKILL.md must say in one line where it can run"
    assert "sections.py" not in text, "SKILL.md names no script: the commands are in reference/"
    assert not re.search(r"cartoagent\s+sections", text), "SKILL.md names no cartoagent command"
    assert not re.search(r"claude", text, re.I), "SKILL.md names no agent product"


def check_cited_headings():
    headings = {m.group(1).strip() for m in re.finditer(r"^#{2,4} (.+)$", read("reference", "procedure.md"), re.M)}
    missing = [h for h in CITED if h not in headings]
    assert not missing, f"reference/procedure.md lacks the headings {missing}"
    skill = " ".join(read("SKILL.md").split())                     # a citation may break over two lines
    for h in CITED:
        assert f'"{h}"' in skill, f'SKILL.md does not cite "{h}"'


def check_lite_md_names_no_agent():
    text = read("reference", "lite.md")
    assert not re.search(r"claude", text, re.I), "lite.md is copied into cartoagent: no agent product's name"


def help_text(sub):
    r = subprocess.run([sys.executable, SCRIPT, sub, "--help"], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    if r.returncode != 0 or "usage:" not in r.stdout:
        return None, r.stderr or "no usage text"
    return r.stdout, ""


def check_lite_md_commands():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        print("  SKIP: lite_md_commands (numpy or scipy not importable)")
        return
    text = read("reference", "lite.md")
    calls = [line for line in code_blocks(text) if re.match(r"\s*python3?\s+\S*sections\.py", line)]
    assert calls, "reference/lite.md has no sections.py call in a code block"
    helps = {}
    for sub in SUBCOMMANDS:
        out, err = help_text(sub)
        assert out is not None, f"sections.py {sub} --help failed: {err}"
        helps[sub] = set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)", out))
    for line in calls:
        m = re.search(r"sections\.py\"?\s+(\S+)", line)
        assert m and m.group(1) in SUBCOMMANDS, f"unknown subcommand in: {line.strip()}"
        flags = set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)", line.split("#")[0]))
        bad = sorted(flags - helps[m.group(1)])
        assert not bad, f"sections.py {m.group(1)} has no option {bad}: {line.strip()}"
    every = set().union(*helps.values()) | {"--help"}
    named = set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])", text))
    bad = sorted(f for f in named - every if not f.endswith("-"))
    assert not bad, f"reference/lite.md names options that no subcommand has: {bad}"


CHECKS = [check_files, check_skill_md, check_cited_headings, check_lite_md_names_no_agent, check_lite_md_commands]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_section_identification.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
