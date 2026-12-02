#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help checks need numpy, pandas and matplotlib).
"""The visium-hd skill: SKILL.md names no command of either tool, says which commands page to follow, where it runs,
what the scripts do on a Visium HD Dataset (maps at the bin size, the H&E with other layers, composition and crosstabs
with square bins and cells placed by position, marker genes) and do not do yet (jittered molecule maps, the H&E at
native resolution, the check of the molecule file, square pseudo-cells); reference/lite.md names only options the
scripts have; the skill stays generic; cartoagent's own page is not in lite.

Run: python3 tests/test_skill_visium_hd.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "visium-hd")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")
HELP = {"datasets": [["search"], ["show"]], "pmtiles_read": [["show"]], "maps": [["factors"], ["genes"]],
        "overlay": [[]], "composition": [[]], "crosstab": [[]], "sankey": [[]], "marker_shares": [[]],
        "programs": [[]], "dotplot": [[]], "region_de": [[]]}

from test_skill_marker_dotplot import GENERIC  # noqa: E402


def read(*parts):
    with open(os.path.join(SKILL_DIR, *parts), encoding="utf-8") as f:
        return f.read()


def options(script):
    out = {"--help"}
    for sub in HELP[script]:
        r = subprocess.run([sys.executable, os.path.join(LITE, f"{script}.py")] + sub + ["--help"],
                           capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
        assert r.returncode == 0 and "usage:" in r.stdout, (script, sub, r.stderr)
        out |= set(OPT.findall(r.stdout))
    return out


def check_files():
    for f in FILES:
        assert os.path.isfile(os.path.join(SKILL_DIR, f)), f
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent.md")), \
        "reference/cartoagent.md belongs to cartoagent's copy only"
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent"))


def check_skill_md():
    text = read("SKILL.md")
    m = re.match(r"---\nname: visium-hd\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 418 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(composition|crosstab|draw|raster|sankey|info|sc)\b", text), "no command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if "| not yet |" in ln]
    for kind in ("H&E image under", "square bins and SpaceRanger cells", "crosstab, Sankey", "dot plots"):
        assert any(kind in ln for ln in yes), kind
    for kind in ("jittered molecules", "native resolution", "keeps every record", "pseudo-cells", "local Run"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the scripts: the table must say so"
    for words in ("*record*", "**by\nposition**", "never a class", "never pool", "drafts", "Coverage", "only when the Dataset holds both",
                  "not because records are unlabelled", "caption file", "Open every image"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = {n: options(n) for n in HELP}
    lite = read("reference", "lite.md")
    for block in re.findall(r"```bash\n(.*?)```", lite, re.S):
        for cmd in block.replace("\\\n", " ").splitlines():
            m = re.search(r"python3?\s+\S*?(\w+)\.py", cmd)
            if m:
                assert m.group(1) in have, f"no such script here: {cmd.strip()}"
                bad = sorted(set(OPT.findall(cmd)) - have[m.group(1)])
                assert not bad, f"no option {bad}: {cmd.strip()}"
    bad = sorted(set(OPT.findall(lite)) - set().union(*have.values()))
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    tail = lite.split("## Not done by the scripts yet", 1)
    assert len(tail) == 2
    for words in ("jittered molecules", "native resolution", "pseudo-cells", "whole Samples"):
        assert words in tail[1], words
    for words in ("--scale 2", "fill=cluster", "pixel=2", "point in square", "`no cell`", "`cell\n  without a cluster`",
                  "Most molecules read from", "CARTOAGENT_PUNKST"):
        assert words in lite, words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_visium_hd.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
