#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help checks need numpy, pandas and matplotlib).
"""The compare-models skill: SKILL.md names no command of either tool, says which commands page to follow, where it
runs, what the scripts do and do not do yet (agreement in space, choosing K: the rule of thumb before the rules),
and what not to conclude;
reference/lite.md names only options the scripts have and explains every one; the skill stays generic; cartoagent's
own pages are not in lite.

Run: python3 tests/test_skill_compare_models.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "compare-models")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")

from test_skill_marker_dotplot import GENERIC  # noqa: E402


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
    m = re.match(r"---\nname: compare-models\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 427 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(compare-models|colors|plot|models|align)", text), "no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if re.search(r"\|\s*(not yet|no)\s*\|\s*yes\s*\|$", ln)]
    assert len(yes) == 5 and any("agreement in space" in ln for ln in yes), yes
    assert any("choosing K among the published models" in ln for ln in yes), yes
    thumb, rules = text.index("**Rule of thumb first.**"), text.index("**Then the two rules.**")
    assert text.index("## 4 · Which K") < thumb < rules, "the rule of thumb comes before the rules"
    for words in ("a larger K is almost always the better fit", "near-empty factors", "The user chooses K"):
        assert words in text, words
    for kind in ("agreement in space", "choosing K", "serial sections"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the scripts: the table must say so"
    for words in ("Do not compute the missing part with code of your own.", "not a correspondence",
                  "they are not tests", "\"the same genes\", not\n  \"the same cells\"", "one kidney\n  study",
                  "settings file", "Open every figure", "caption file", "draft"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    cmp_ = options("compare_models.py")
    col = options("match_colors.py")
    fac = options("maps.py", "factors")
    kre = options("k_report.py")
    lite = read("reference", "lite.md")
    for block in re.findall(r"```bash\n(.*?)```", lite, re.S):
        for cmd in block.replace("\\\n", " ").splitlines():
            if not re.search(r"python3?\s+\S*\.py", cmd):
                continue
            have = (cmp_ if "compare_models.py" in cmd else col if "match_colors.py" in cmd else
                    kre if "k_report.py" in cmd else fac)
            bad = sorted(set(OPT.findall(cmd)) - have)
            assert not bad, f"no option {bad}: {cmd.strip()}"
    bad = sorted(set(OPT.findall(lite)) - cmp_ - col - fac - kre)
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    missing = sorted((cmp_ | col | kre) - set(OPT.findall(lite)) - {"--help"})
    assert not missing, f"reference/lite.md does not explain {missing}"
    assert "--color-table" in lite and "## Not done by the scripts yet" in lite
    for words in ("Agreement in space", "choosing K"):
        assert words in lite.split("## Not done by the scripts yet", 1)[1], words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_compare_models.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
