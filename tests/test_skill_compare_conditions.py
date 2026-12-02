#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy, pandas and matplotlib).
"""The compare-conditions skill: SKILL.md names no command of either tool, says which commands page to follow,
where it runs, what the scripts do (composition of regions, the genes that differ between two regions within each
factor, the quick screen, the Samples of a Multi-sample dataset) and do not do yet (whole Samples, cell types),
which test to use and what not to conclude; reference/lite.md names only options the scripts have and explains every one; the skill stays generic; cartoagent's own pages are not in lite.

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


def options(script, *command):
    r = subprocess.run([sys.executable, os.path.join(LITE, script), *command, "--help"], capture_output=True, text=True,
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
    assert len(desc) <= 336 and 'Use for "' in desc, len(desc)       # no longer than it was when it became shared
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(composition|de|da|plot|markers|sc|samples)\b", text), "no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes\s*\|$", ln)]
    assert len(yes) == 8 and "composition of regions" in yes[0], yes
    assert "clusters of segmented cells" in yes[0]
    assert "label groups" in yes[1] and "gene sets" in yes[2]                 # in lite since 2026-12-01
    assert "two regions" in yes[3] and "within each factor" in yes[3] and "volcano" in yes[3]
    assert "quick screen" in yes[4]
    assert "Sample sheet" in yes[5] and "one Sample as one observation" in yes[6]      # in lite since 2026-12-02
    assert "one dot per Sample" in yes[6] and "one region per Sample" in yes[7]
    for kind in ("whole Sample", "no model", "spatial blocks", "whole Samples", "cell type"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the scripts: the table must say so"
    for words in ("no p-value, with code of your own", "they are not tests", "Two regions of one Sample are not two "
                  "conditions", "settings file", "Open every figure", "caption\n  file", "coverage", "weighted",
                  "the result to report", "never the reported test", "**beta > 0 means higher in B**",
                  "`fold_change` > 1 means higher in A", "do not report `low_n` rows", "a bound", "neighbour's marker",
                  "Never tune a threshold", "The quick screen finds candidates", "it does not say why",
                  "Its caption is a file beside it", "**one Sample as one observation**", "`min_p_design`",
                  "not a fact", "grid units inside the regions, not Samples", "Sections of one donor are not "
                  "independent Samples", "Few Samples per group", "It is a draft"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = (options("composition.py") | options("region_de.py") | options("sample_de.py")
            | options("samples.py", "sheet") | options("samples.py", "abundance") | options("samples.py", "profile"))
    lite = read("reference", "lite.md")
    for block in re.findall(r"```bash\n(.*?)```", lite, re.S):
        for cmd in block.replace("\\\n", " ").splitlines():
            if re.search(r"python3?\s+\S*\.py", cmd):
                bad = sorted(set(OPT.findall(cmd)) - have)
                assert not bad, f"no option {bad}: {cmd.strip()}"
    bad = sorted(set(OPT.findall(lite)) - have)
    assert not bad, f"reference/lite.md names options that the scripts lack: {bad}"
    missing = sorted(have - set(OPT.findall(lite)) - {"--help"})
    assert not missing, f"reference/lite.md does not explain {missing}"
    tail = lite.split("## Not done by the scripts yet", 1)
    assert len(tail) == 2
    for words in ("gene sets", "label groups", "whole Sample", "no model", "spatial blocks", "whole Samples",
                  "one cell type", "no p-value"):
        assert words in tail[1], words
    flat = " ".join(lite.split())
    for words in ("**beta > 0 means higher in B.**", "**fold_change > 1 means higher in A**",
                  "conditional-de-region-pixel", "settings file states every one used", "p-values are far too small",
                  "multi-conditional-de-pixel", "**log2fc above 0 means higher in B**", "The sheet is a draft",
                  "grid units, not Samples", "needs no punkst"):
        assert words in flat, words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_compare_conditions.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
