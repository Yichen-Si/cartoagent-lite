#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Offline (the --help check needs numpy, pandas and matplotlib).
"""The gradient-profiles skill: SKILL.md names no command of either tool, says which commands page to follow, where
it runs, what the scripts do (the profile along an axis, zones, candidate axes) and do not do yet (the heatmap, curved
bands, the distance to structures, Runbooks), and that a profile does not test; reference/lite.md names only options
the scripts have and explains every option of axis_profile.py and axis_trace.py; the geometry page names no command;
the skill stays generic; cartoagent's own pages are not in lite.

Run: python3 tests/test_skill_gradient_profiles.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)
SKILL_DIR = os.path.join(REPO_ROOT, "skills", "gradient-profiles")
LITE = os.path.join(REPO_ROOT, "cartoagent_lite")
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
FILES = ("SKILL.md", os.path.join("reference", "lite.md"), os.path.join("reference", "axis-geometry.md"))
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
    m = re.match(r"---\nname: gradient-profiles\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 415 and 'Use for "' in desc, len(desc)       # no longer than cartoagent's was
    assert "cartoagent" not in desc
    assert FOLLOW in text and "**Where it runs.**" in text
    for page in (text, read("reference", "axis-geometry.md")):
        assert not re.search(r"\b\w+\.py\b", page), "no script named"
        assert not re.search(r"cartoagent\s+(profile|plot|draw|roi|composition|markers|de)\b", page), "no command"
        assert not OPT.search(page), "no option: the commands are in reference/"
    assert len(text.splitlines()) < 500
    table = [ln for ln in text.splitlines() if ln.startswith("| ") and ln.count("|") == 4]
    yes = [ln for ln in table if re.search(r"\|\s*yes\s*\|\s*yes\s*\|$", ln)]
    later = [ln for ln in table if re.search(r"\|\s*not yet\s*\|\s*yes\s*\|$", ln)]
    never = [ln for ln in table if re.search(r"\|\s*no\s*\|\s*yes\s*\|$", ln)]
    assert len(yes) == 7 and "drawn by hand" in yes[0] and "candidate axes" in yes[6], yes
    for kind in ("heatmap", "cut to the ROIs", "curved band", "distance to many small structures"):
        assert any(kind in ln for ln in later), f"{kind} is not done by the scripts: the table must say so"
    assert len(never) == 1 and "Runbook" in never[0]
    for words in ("A profile only sums", "It does not test", "look at it", "d > 0 is on the left of the direction of "
                  "travel", "Zone files cannot carry it", "One axis on one tissue section is one observation",
                  "DRAFT until the user approves", "Do not compute a missing part with code of your own",
                  "caption goes in the markdown file beside the image"):
        assert words in text, words


def check_generic():
    for name in FILES:
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"
        assert not re.search(r"claude", text, re.I), f"{name} is copied into cartoagent: no agent product"


def check_options():
    have = {"axis_profile": options("axis_profile.py"),
            "axis_trace": options("axis_trace.py", "options") | options("axis_trace.py", "pick"),
            "composition": options("composition.py"), "region_de": options("region_de.py"),
            "maps": options("maps.py", "factors")}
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
    assert {"axis_profile", "axis_trace"} <= seen, "the page shows a command for each of the skill's own scripts"
    bad = sorted(set(OPT.findall(lite)) - set().union(*have.values()))
    assert not bad, f"reference/lite.md names options that no script has: {bad}"
    for n in ("axis_profile", "axis_trace"):
        missing = sorted(have[n] - set(OPT.findall(lite)) - {"--help"})
        assert not missing, f"reference/lite.md does not explain {missing} of {n}.py"
    tail = lite.split("## Not done by the scripts yet", 1)
    assert len(tail) == 2
    for words in ("heatmap", "cut to the ROIs", "curved band", "distance to many small structures", "Runbook",
                  "code of your own"):
        assert words in tail[1], words
    for words in ("no caption text in it", "installed command writes the same rows and numbers", "settings.txt",
                  "--depth-range=-50,100", "have no default"):
        assert words in lite, words


CHECKS = [check_files, check_skill_md, check_generic, check_options]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_gradient_profiles.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
