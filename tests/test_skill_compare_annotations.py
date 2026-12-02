#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy, pandas and matplotlib).
"""The compare-annotations skill: SKILL.md names no command of either tool, says which commands page to follow,
where it runs, what the scripts do (the crosstab of two layers with the agreement, the molecules in no cell,
composition, label groups, marker shares, Sankey flows; since 2026-12-01 the last three too) and do not do yet (the
test, the marker ceiling, three layers in one Sankey), and what not to conclude; reference/lite.md names only options
the scripts have and explains every option of the crosstab, marker shares and Sankey scripts; the skill stays generic;
cartoagent's own pages are not in lite.

Run: python3 tests/test_skill_compare_annotations.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "compare-annotations")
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
    m = re.match(r"---\nname: compare-annotations\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 342 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(composition|crosstab|plot|sankey|groups|marker-ceiling|colors)\b", text), \
        "no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes\s*\|$", ln)]
    assert len(yes) == 6 and "crosstab of two layers" in yes[0] and "in no cell" in yes[1], yes
    assert "label groups" in yes[3] and "marker shares" in yes[4] and "Sankey" in yes[5], yes
    for kind in ("p-values", "marker ceiling", "three layers", "whole Samples"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the scripts: the table must say so"
    for words in ("no p-value, with code of your own", "none is a test", "One region is an anecdote",
                  "settings file", "Open every figure", "caption file", "both_coverage", "no cell",
                  "cell without a\ncluster", "NMI", "ARI", "Missing is not a class", "The groups are the user's decision",
                  "Fix the gene sets and their matching labels before you read any share"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = {n: options(f"{n}.py") for n in ("crosstab", "composition", "groups", "marker_shares", "sankey")}
    lite = read("reference", "lite.md")
    for block in re.findall(r"```bash\n(.*?)```", lite, re.S):
        for cmd in block.replace("\\\n", " ").splitlines():
            m = re.search(r"python3?\s+\S*?(\w+)\.py", cmd)
            if m and m.group(1) in have:
                bad = sorted(set(OPT.findall(cmd)) - have[m.group(1)])
                assert not bad, f"no option {bad}: {cmd.strip()}"
    bad = sorted(set(OPT.findall(lite)) - set().union(*have.values()))
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    for n in ("crosstab", "marker_shares", "sankey"):
        missing = sorted(have[n] - set(OPT.findall(lite)) - {"--help", "--catalog-dir", "--dataset"})
        assert not missing, f"reference/lite.md does not explain {missing} of {n}.py"
    tail = lite.split("## Not done by the scripts yet", 1)
    assert len(tail) == 2
    for words in ("p-values", "marker ceiling", "three layers", "whole Samples", "no p-value"):
        assert words in tail[1], words
    for words in ("column\n  `topK`", "plus 60 µm", "joined to the molecules on the cell id", "`no cell`",
                  "`cell without a cluster`"):
        assert words in lite, words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_compare_annotations.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
