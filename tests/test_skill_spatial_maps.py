#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help checks need numpy, pandas and matplotlib).
"""The spatial-maps skill: SKILL.md names no command of either tool, says which commands page to follow, where it
runs and what can be drawn with and without the installed command, and cites only files that exist;
reference/lite.md names only options that cartoagent_lite/maps.py and overlay.py (or, for the factor table,
regions.py) have, the commands in its code blocks parse, every layer setting it names is one overlay.py takes, it states the order in which punkst is looked for and lists what is not drawn
yet; the skill stays generic; cartoagent's own page is not in lite.

Run: python3 tests/test_skill_spatial_maps.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "spatial-maps")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
OPT = re.compile(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])")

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
    m = re.match(r"---\nname: spatial-maps\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 414 and 'Use for "' in desc, len(desc)
    assert "cartoagent" not in desc, "the description names neither tool"
    assert FOLLOW in text, "SKILL.md must say which commands page to follow"
    assert "**Where it runs.**" in text
    assert not re.search(r"\.py\b", text), "SKILL.md names no script"
    assert not re.search(r"cartoagent\s+(draw|plot|roi|raster)", text), "SKILL.md names no cartoagent command"
    assert not OPT.search(text), "SKILL.md names no option: the commands are in reference/"
    assert not re.search(r"claude", text, re.I)
    assert len(text.splitlines()) < 500
    for link in re.findall(r"\]\((reference/[^)]+)\)", text):
        assert os.path.isfile(os.path.join(SKILL_DIR, link)), f"SKILL.md cites {link}, which does not exist"
    # honest about what the scripts draw today: a row per kind, and the rule for a kind they do not draw
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    not_yet = [ln for ln in table if re.search(r"\|\s*not yet\s*\|", ln)]
    assert len(yes) == 6 and len(not_yet) >= 5, (len(yes), len(not_yet))
    for kind in ("whole Sample", "hexagons", "panel", "molecules as points"):
        assert any(kind in ln for ln in not_yet), f"{kind} is not drawn by the scripts yet: the table must say so"
    for kind in ("DAPI, H&E", "several layers in one picture"):
        assert any(kind in ln for ln in yes), f"{kind} is drawn by the scripts: the table must say so"
    for words in ("Do not draw the missing kind with code of your own.", "Never describe a map you did not see.",
                  "draft names", "transcript density, not a stain", "at most 4 genes"):
        assert words in text, words
    # several layers in one picture: the six stacks bottom to top, auto by default, and what to do after drawing
    part = text.split("## 6 · Several layers in one picture", 1)[1].split("\n## ", 1)[0]
    stacks = re.findall(r"^\| [^|]+ \| (`[^|]+`) \|$", part, re.M)
    assert stacks[:6] == ["`dapi`, `factors:<model>`", "`dapi`, `genes:<GENE1>+<GENE2>`", "`dapi`, `cells`",
                          "`factors:<model>`, `cells`", "`cells`, `genes:<GENE1>+<GENE2>`",
                          "`dapi`, `cells`, `genes:<GENE1>+<GENE2>`"], stacks
    for words in ("bottom to top", "Auto mode is on by default", "never the stain's", "Everything the user named is drawn",
                  "no caption text", "open the figure, read the caption file, change one setting, draw again",
                  "it can only be the first layer"):
        assert words in " ".join(part.split()), words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    fac = options("maps.py", "factors")
    gen = options("maps.py", "genes")
    det = options("regions.py", "detect")
    ovl = options("overlay.py")
    lite = read("reference", "lite.md")
    calls = [line for line in code_blocks(lite) if re.search(r"python3?\s+\S*\.py", line)]
    assert sum("maps.py\" factors" in c for c in calls) >= 2 and sum("maps.py\" genes" in c for c in calls) >= 1
    blocks = re.findall(r"```bash\n(.*?)```", lite, re.S)
    for block in blocks:
        for cmd in block.replace("\\\n", " ").splitlines():
            if not re.search(r"python3?\s+\S*\.py", cmd):
                continue
            have = det if "regions.py" in cmd else ovl if "overlay.py" in cmd else gen if " genes " in cmd else fac
            bad = sorted(set(OPT.findall(cmd.split("#")[0])) - have)
            assert not bad, f"no option {bad}: {cmd.strip()}"
    assert any("overlay.py" in c and c.count("--layer") == 2 for c in calls), "one command that stacks two layers"
    bad = sorted(set(OPT.findall(lite)) - fac - gen - det - ovl)
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    # every option of the scripts is in the options table (the punkst and catalog-dir lines are prose)
    missing = sorted((fac | gen | ovl) - set(OPT.findall(lite)) - {"--help"})
    assert not missing, f"reference/lite.md does not explain {missing}"
    # every layer setting the page names is one overlay.py takes, and every one it takes is named
    sys.path.insert(0, REPO_ROOT)
    from cartoagent_lite import overlay
    part = lite.split("## 4 · Several layers in one picture", 1)[1].split("\n## ", 1)[0]
    named = set(re.findall(r"`([a-z]+)=", part))
    takes = {s for v in overlay.SETTINGS.values() for s in v}
    assert named == takes, (sorted(named - takes), sorted(takes - named))
    for row in re.findall(r"^\| [^|]+ \| (`--layer [^|]+`) \|$", part, re.M):
        for layer in re.findall(r"--layer (\S+?)`?(?= |$)", row.strip("`")):
            overlay.parse_layer(layer.replace("<K>", "1"))


def check_punkst_order_and_limits():
    lite = read("reference", "lite.md")
    order = ["`--punkst PATH`", "`CARTOAGENT_PUNKST`", "`<work>/punkst/bin/punkst`", "`punkst` on `PATH`",
             "downloads the punkst release build", "it stops with one sentence"]
    at = [lite.find(w) for w in order]
    assert all(p >= 0 for p in at) and at == sorted(at), (order, at)
    assert "CARTOAGENT_LITE_PUNKST`" not in lite, "the older name is still read but no longer advertised"
    assert "## Not drawn yet" in lite
    tail = lite.split("## Not drawn yet", 1)[1]
    for kind in ("whole Sample", "y up", "molecules", "panel", "hexagons"):
        assert kind in tail, kind
    assert "Images of the tissue (DAPI, H&E) and cell boundaries are drawn as layers of one picture" in tail


CHECKS = [check_files, check_skill_md, check_generic, check_options, check_punkst_order_and_limits]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_spatial_maps.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
