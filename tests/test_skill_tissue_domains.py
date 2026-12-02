#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy, pandas and scipy).
"""The tissue-domains skill: SKILL.md names no command of either tool, says which commands page to follow, where
each route runs (the quick route anywhere, the full route on a server with local data), what the scripts do and do
not do yet, and that the quick route gives only part of the contract; reference/lite.md names only options the
scripts have and explains every option of partition.py; the skill stays generic; cartoagent's own pages are not in
lite.

Run: python3 tests/test_skill_tissue_domains.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "tissue-domains")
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
    m = re.match(r"---\nname: tissue-domains\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 401 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\b\w+\.py\b", text), "no script named"
    assert not re.search(r"cartoagent\s+(domains|tissue-domains|fit|plot|annotate|names)\b", text), "no command"
    assert not OPT.search(text), "no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes", ln)]
    for kind in ("class tree", "molecules per hexagon"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the scripts: the table must say so"
    assert any("on a server with local data" in ln and "full route" in ln for ln in table)
    for words in ("The quick route runs anywhere", "The full route needs a server and local data",
                  "It cannot run in a hosted session", "The quick route gives only part of the contract",
                  "The classes are not Tissue regions", "A group\n   under the floor is a candidate, never a finding",
                  "NO-CLEAN-CUT", "Never set a cut by hand", "Fragment pools are proposals",
                  "look at it yourself", "drafts until the user\n   approves them",
                  "Do not compute a missing part with code of your own", "never a silent default"):
        assert " ".join(words.split()) in " ".join(text.split()), words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = {"partition": options("partition.py"),
            "tissue_domains": set().union(*(options("tissue_domains.py", s)
                                            for s in ("dry-run", "run", "figures", "fit-seed"))),
            "tree_route": options("tree_route.py", "run")}
    lite = read("reference", "lite.md")
    seen = set()
    for cmd in re.findall(r"python3\s+\S*?\w+\.py[^\n`]*", lite.replace("\n  ", " ").replace("\nslide", " slide")):
        m = re.search(r"(\w+)\.py", cmd)
        assert m.group(1) in have, f"a script this test does not know: {cmd.strip()}"
        seen.add(m.group(1))
        bad = sorted(set(OPT.findall(cmd)) - have[m.group(1)])
        assert not bad, f"no option {bad}: {cmd.strip()}"
    assert seen == set(have), seen
    bad = sorted(set(OPT.findall(lite)) - set().union(*have.values()) - {"--export"})    # --export is sbatch's
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    missing = sorted(have["partition"] - set(OPT.findall(lite)) - {"--help"})
    assert not missing, f"reference/lite.md does not explain {missing} of partition.py"
    for f in ("k24_fit.sbatch", "peel.sbatch", "thin.sbatch", "census.sbatch", "example_config.json"):
        assert f in lite and os.path.isfile(os.path.join(REPO_ROOT, "scripts", "tissue_domains", f)), f
    for f in ("runbooks/tissue_domains.md", "runbooks/tree_regions.md", "docs/profiles.md"):
        assert f in lite and os.path.isfile(os.path.join(REPO_ROOT, f)), f
    for words in ("No punkst", "on a server with local data", "never on a login node", "settings.txt",
                  "counts each hexagon once", "Not done by the scripts yet", "starting values"):
        assert words in " ".join(lite.split()), words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_tissue_domains.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
