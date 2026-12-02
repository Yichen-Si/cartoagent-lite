#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy, pandas and matplotlib).
"""The characterize-programs skill: SKILL.md names no command of either tool, says which commands page to follow,
where it runs, what the scripts do (every label with its genes, the factors that carry a gene, hosts, neighbours)
and do not do yet (whole Samples, vetting, the Names table), and that every name is a draft; reference/lite.md
names only options the scripts have and explains every option of programs.py, hosts.py and coloc.py; the skill stays
generic; cartoagent's own pages are not in lite.

Run: python3 tests/test_skill_characterize_programs.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "characterize-programs")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")
OWN = ("programs", "hosts", "coloc")
OTHERS = ("datasets", "dotplot", "maps", "composition", "crosstab")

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
    m = re.match(r"---\nname: characterize-programs\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 428 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc and "DRAFT" in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(coloc|hosts|markers|info|plot|annotate|names|crosstab|composition)\b", text), \
        "no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes\s*\|$", ln)]
    never = [ln for ln in table if re.search(r"\|\s*no\s*\|\s*yes\s*\|$", ln)]
    assert len(yes) == 8 and "top marker genes" in yes[0] and "hosts" in yes[6] and "neighbours" in yes[7], yes
    for kind in ("whole Sample", "most similar labels", "grid figure", "vetting row"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the scripts: the table must say so"
    assert len(never) == 1 and "Names table" in never[0]
    for words in ("call every name a DRAFT until the user approves it", "never by name", "could a different lineage run this",
                  "co-location, never \"the same cells\"", "the same pixel is never counted", "Keep every label\n  apart",
                  "do not call a pair the hard run contradicts", "does not use partner B", "caption file",
                  "settings file", "One region is an anecdote", "Do not compute a missing part with code of your own",
                  "never by you"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = {n: options(f"{n}.py") for n in OWN + OTHERS[1:]}
    have["datasets"] = options("datasets.py", "show")
    have["maps"] = options("maps.py", "factors")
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
    assert set(OWN) <= seen, "the page shows a command for each of the skill's own scripts"
    bad = sorted(set(OPT.findall(lite)) - set().union(*have.values()))
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    for n in OWN:
        missing = sorted(have[n] - set(OPT.findall(lite)) - {"--help"})
        assert not missing, f"reference/lite.md does not explain {missing} of {n}.py"
    tail = lite.split("## Not done by the scripts yet", 1)
    assert len(tail) == 2
    for words in ("whole Sample", "most similar labels", "grid figure", "vetting row", "Names table",
                  "code of your own"):
        assert words in tail[1], words
    for words in ("Keep `all`", "no caption text in it", "installed command writes the same rows and numbers",
                  "share_of_gene", "enrichment_vs_other", "replication.tsv"):
        assert words in lite, words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_characterize_programs.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
