#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Standard library only; offline.
"""The find-datasets skill: SKILL.md names no command and no option of either tool, says which commands page to
follow and where it runs, and cites only files that exist; reference/lite.md names only options that
cartoagent_lite/datasets.py has (or, for the lines about other scripts, that those scripts have), and the commands
in its code blocks parse; the skill stays generic; cartoagent's own pages are not in lite.

Run: python3 tests/test_skill_find_datasets.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "find-datasets")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")
SUBCOMMANDS = ("search", "collections", "show")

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
    m = re.match(r"---\nname: find-datasets\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 405 and 'Use for "' in desc, len(desc)
    assert "cartoagent" not in desc, "the description names neither tool"
    assert FOLLOW in text, "SKILL.md must say which commands page to follow"
    assert "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+[a-z]", text.split("-->", 1)[1]), "SKILL.md names no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert not re.search(r"claude", text, re.I)
    assert len(text.splitlines()) < 500
    for link in re.findall(r"\]\((reference/[^)]+)\)", text):
        assert os.path.isfile(os.path.join(SKILL_DIR, link)), f"SKILL.md cites {link}, which does not exist"
    for words in ("**Ask the user when several Datasets fit**", "written by an AI and reviewed by nobody",
                  "never assume a marker was measured", "A Collection has no Catalog", "The user chooses K.",
                  "| `lda` (ids of the form `t<w>-f<K>`) |", "`<cell model>-cell`"):
        assert words in text, words
    # the families the skill explains are the ones the script reports
    from cartoagent_lite import datasets as D
    shown = {D.model_family(*a) for a in (("t12-f3", None), ("x", {"cells_id": "x"}), ("x", {"square_id": "x"}),
                                          ("x", None))}
    assert shown == {"lda", "cell", "square", "external"}
    for fam in shown:
        assert f"| `{fam}`" in text, f"family {fam} is not explained"


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_lite_md():
    lite = read("reference", "lite.md")
    have = {sub: options("datasets.py", sub) for sub in SUBCOMMANDS}
    others = set()   # options of the other scripts the page names (read from their source: they need numpy)
    for script, opt in (("regions.py", "--dataset"), ("dotplot.py", "--dataset"), ("bookmark_file.py", "--catalog")):
        with open(os.path.join(LITE, script), encoding="utf-8") as f:
            assert f'add_argument("{opt}"' in f.read(), (script, opt)
        others.add(opt)
    calls = [line for line in code_blocks(lite) if re.search(r"python3?\s+\S*\.py", line)]
    assert all("datasets.py" in c for c in calls) and len(calls) >= 8, calls
    used = set()
    for line in calls:
        m = re.search(r"datasets\.py\"?\s+(\w+)", line)
        assert m and m.group(1) in SUBCOMMANDS, line
        used.add(m.group(1))
        bad = sorted(set(OPT.findall(line.split("#")[0])) - have[m.group(1)])
        assert not bad, f"{m.group(1)} has no option {bad}: {line.strip()}"
    assert used == set(SUBCOMMANDS), used
    bad = sorted(set(OPT.findall(lite)) - set().union(*have.values()) - others)
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    # what the page promises about the scripts is what they do
    from cartoagent_lite import cartostore as cs
    from cartoagent_lite import datasets as D
    assert cs.INDEX_URL + "datasets.parquet" in lite and "`collections.parquet`" in lite
    assert f"`{cs.INDEX_ENV}`" in lite and "`cartostore.s3.amazonaws.com`" in lite
    for col in D.SEARCH_COLUMNS + ("model", "family", "K", "layers"):
        assert col in lite, f"the column {col} is not explained"
    for script in ("regions.py", "dotplot.py", "bookmark_file.py"):
        assert script in lite
        with open(os.path.join(LITE, script), encoding="utf-8") as f:
            assert "resolve_for_script" in f.read(), f"{script} is said to take an id"
    for script in ("roi_annotate.py", "conditional.py", "domains.py"):
        assert script in lite and os.path.isfile(os.path.join(LITE, script))
    assert os.path.isfile(os.path.join(REPO_ROOT, "data", "catalogs.json"))


CHECKS = [check_files, check_skill_md, check_generic, check_lite_md]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_find_datasets.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
