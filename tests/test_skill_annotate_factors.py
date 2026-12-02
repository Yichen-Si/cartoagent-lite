#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy and pandas).
"""The annotate-factors skill: SKILL.md names no command of either tool, says which commands page to follow, where
it runs, what the script does (evidence, prompt, checks, a names table with draft rows) and does not do yet
(per-Sample evidence, spatial evidence, vetting, the adversarial check, the review page), and that only the user
approves a name; reference/lite.md names only options the script has and explains every option of
annotate_labels.py; the skill stays generic; cartoagent's own pages are not in lite.

Run: python3 tests/test_skill_annotate_factors.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "annotate-factors")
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
    assert sorted(os.listdir(os.path.join(SKILL_DIR, "reference"))) == ["lite.md"], \
        "reference/cartoagent.md and reference/cartoagent/ belong to cartoagent's copy only"


def check_skill_md():
    text = read("SKILL.md")
    m = re.match(r"---\nname: annotate-factors\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 393 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\b\w+\.py\b", text), "no script named"
    assert not re.search(r"cartoagent\s+(annotate|names|info|markers|composition)\b", text), "no command"
    assert not OPT.search(text), "no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes\s*\|$", ln)]
    never = [ln for ln in table if re.search(r"\|\s*no\s*\|\s*yes\s*\|$", ln)]
    assert len(yes) == 6 and "the evidence of every label" in yes[0] and "names table" in yes[5], yes
    for kind in ("Multi-sample dataset", "spatial evidence", "vetting checks", "no published tables",
                 "adversarial check", "review page"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the script: the table must say so"
    assert len(never) == 2 and "Record" in never[0] and "API" in never[1]
    for words in ("Organism and tissue: ask the user; never guess", "Do not open the file of the names in use",
                  "Every listed label exactly once", "Never cite a gene that is not shown for that label",
                  "Every new row has the status\n  `draft`", "is never changed", "Only the user approves",
                  "Agreement is not approval", "Do not compute a missing part with code of your own",
                  "nothing leaves the machine", 'must say "draft names"'):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = {"annotate_labels": options("annotate_labels.py", "evidence") | options("annotate_labels.py", "apply")
            | options("annotate_labels.py", "candidates"), "datasets": options("datasets.py", "show")}
    lite = read("reference", "lite.md")
    seen = set()
    for block in re.findall(r"```bash\n(.*?)```", lite, re.S):
        for cmd in block.replace("\\\n", " ").splitlines():
            m = re.search(r"python3?\s+\S*?(\w+)\.py", cmd)
            if m:
                assert m.group(1) in have, f"a script this test does not know: {cmd.strip()}"
                seen.add(m.group(1))
                bad = sorted(set(OPT.findall(cmd)) - have[m.group(1)])
                assert not bad, f"no option {bad}: {cmd.strip()}"
    assert "annotate_labels" in seen
    for sub in ("evidence", "apply", "candidates"):
        assert f"annotate_labels.py\" {sub} " in lite, f"the page shows a command for {sub}"
    bad = sorted(set(OPT.findall(lite)) - set().union(*have.values()))
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    missing = sorted(have["annotate_labels"] - set(OPT.findall(lite)) - {"--help"})
    assert not missing, f"reference/lite.md does not explain {missing} of annotate_labels.py"
    tail = lite.split("## Not done by the script yet", 1)
    assert len(tail) == 2
    for words in ("Multi-sample dataset", "spatial evidence", "vetting", "adversarial check", "review page",
                  "Records", "code of your own"):
        assert words in tail[1], words
    for words in ("do not open it before the", "settings.txt", "only the rows the user named", "draft names",
                  "the same rows and numbers", "are not options"):
        assert words in lite.replace("\n", " ").replace("Change only", "only"), words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_annotate_factors.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
