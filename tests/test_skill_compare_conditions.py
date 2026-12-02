#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy, pandas and matplotlib).
"""The compare-conditions skill: SKILL.md names no command of either tool, says which commands page to follow,
where it runs, what the script does (composition of regions) and does not do yet (the tests, the other kinds of
composition), and what not to conclude; reference/lite.md names only options the script has and explains every
one; the skill stays generic; cartoagent's own pages are not in lite.

Run: python3 tests/test_skill_compare_conditions.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "compare-conditions")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")

from test_skill_marker_dotplot import GENERIC  # noqa: E402


def read(*parts):
    with open(os.path.join(SKILL_DIR, *parts), encoding="utf-8") as f:
        return f.read()


def options(script):
    r = subprocess.run([sys.executable, os.path.join(LITE, script), "--help"], capture_output=True, text=True,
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
    m = re.match(r"---\nname: compare-conditions\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 351 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(composition|de|da|plot|markers|sc|samples)\b", text), "no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes\s*\|$", ln)]
    assert len(yes) == 1 and "composition of regions" in yes[0], yes
    for kind in ("cell clusters", "gene sets", "label groups", "whole Sample", "within each factor",
                 "quick screen", "across Samples"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the script: the table must say so"
    for words in ("no p-value, with code of your own", "they are not tests", "Two regions of one Sample are not two "
                  "conditions", "settings file", "Open every figure", "caption\n  file", "coverage", "weighted",
                  "counts each share rests on"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = options("composition.py")
    lite = read("reference", "lite.md")
    for block in re.findall(r"```bash\n(.*?)```", lite, re.S):
        for cmd in block.replace("\\\n", " ").splitlines():
            if re.search(r"python3?\s+\S*\.py", cmd):
                bad = sorted(set(OPT.findall(cmd)) - have)
                assert not bad, f"no option {bad}: {cmd.strip()}"
    bad = sorted(set(OPT.findall(lite)) - have)
    assert not bad, f"reference/lite.md names options that the script lacks: {bad}"
    missing = sorted(have - set(OPT.findall(lite)) - {"--help"})
    assert not missing, f"reference/lite.md does not explain {missing}"
    tail = lite.split("## Not done by the script yet", 1)
    assert len(tail) == 2
    for words in ("cell clusters", "gene sets", "label groups", "whole Sample", "volcano", "across Samples",
                  "no p-value"):
        assert words in tail[1], words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_compare_conditions.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
