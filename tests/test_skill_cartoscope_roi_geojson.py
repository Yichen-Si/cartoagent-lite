#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Stdlib only, offline.
"""The cartoscope-roi-geojson skill: SKILL.md says which commands page to follow and where it runs, holds the rules
for the user's browser word for word, names only browser-module functions that js/ has and no file of either tool;
reference/lite.md names only files that exist; the skill stays generic and names no agent product but the browser
driver "Claude in Chrome"; cartoagent's own page is not in lite.

Run: python3 tests/test_skill_cartoscope_roi_geojson.py
"""

import os
import re
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)

from test_skill_marker_dotplot import GENERIC  # noqa: E402

NAME = "cartoscope-roi-geojson"
SKILL_DIR = os.path.join(REPO_ROOT, "skills", NAME)
FILES = ("SKILL.md", os.path.join("reference", "lite.md"))
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
RULES = (
    "**Upload, rename, delete, burst draw and names upload are confirmed once per batch** (site, Dataset, count,\n"
    "  titles).",
    "**An online Bookmark is saved only when the user asks for a link, only after approving that one Bookmark, and is\n"
    "  always Unlisted, never Public**.",
    "**Never sign in for the user**, and never type, read or store credentials.",
    "**Local data only through its public copy**; never serve local files to CartoScope.",
)


def read(*parts, skill_dir=SKILL_DIR):
    with open(os.path.join(skill_dir, *parts), encoding="utf-8") as f:
        return f.read()


def js_functions():
    """{'_cartoRoiIo': {'uploadRois', ...}, ...}: what each module in js/ puts on window."""
    out = {}
    jsdir = os.path.join(REPO_ROOT, "js")
    for name in sorted(os.listdir(jsdir)):
        if not name.endswith(".js"):
            continue
        with open(os.path.join(jsdir, name), encoding="utf-8") as f:
            src = f.read()
        for m in re.finditer(r"window\.(_carto\w+) = \{(.*?)\};", src, re.S):
            out.setdefault(m.group(1), set()).update(re.findall(r"^\s*(\w+)\s*:", m.group(2), re.M))
    return out


def check_files_in(skill_dir):
    for f in FILES:
        assert os.path.isfile(os.path.join(skill_dir, f)), f
    assert not os.path.exists(os.path.join(skill_dir, "reference", "cartoagent.md")), \
        "reference/cartoagent.md belongs to cartoagent's copy only"
    assert not os.path.exists(os.path.join(skill_dir, "reference", "cartoagent"))


def check_front_matter(text, name, limit=450):
    m = re.match(rf"---\nname: {name}\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= limit and 'Use for "' in desc, len(desc)
    assert "cartoagent" not in desc, "the description names neither tool"
    return desc


def check_shared_form(text):
    assert FOLLOW in text, "SKILL.md must say which commands page to follow"
    assert "**Where it runs.**" in text
    assert "A copy elsewhere is made by a build step: do not edit a copy." in text
    assert not re.search(r"\.(py|js)\b", text), "SKILL.md names no script or module file: they are in reference/"
    assert "CLAUDE_PLUGIN_ROOT" not in text and "$LITE" not in text and "cartoagent_lite" not in text
    assert not re.search(r"`cartoagent\s|cartoagent\s+(roi|bookmark|cartoscope|info|draw)\b", text), \
        "SKILL.md names no cartoagent command"
    assert len(text.splitlines()) < 500


def check_no_agent_product(*texts):
    for text in texts:
        rest = text.replace("Claude in Chrome", "")
        assert not re.search(r"claude", rest, re.I), "names no agent product but the browser driver Claude in Chrome"


def check_generic_in(skill_dir):
    for name in FILES:
        text = read(name, skill_dir=skill_dir)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic"


def check_functions(text):
    have = js_functions()
    calls = set(re.findall(r"(_carto\w+)\.(\w+)\(", text))
    assert calls, "SKILL.md calls the browser modules"
    bad = sorted(f"{mod}.{fn}" for mod, fn in calls if fn not in have.get(mod, set()))
    assert not bad, f"not in js/: {bad}"


def check_lite_paths(text):
    paths = re.findall(r"\$LITE/([\w./-]+)", text)
    assert paths, "reference/lite.md names the files under $LITE"
    bad = [p for p in paths if not os.path.exists(os.path.join(REPO_ROOT, p.rstrip(".,")))]
    assert not bad, f"reference/lite.md names files that do not exist: {bad}"


def check_files():
    check_files_in(SKILL_DIR)


def check_skill_md():
    text = read("SKILL.md")
    check_front_matter(text, NAME)
    check_shared_form(text)
    i = text.index("## Rules for the user's browser")
    rules = text[i:text.index("\n## ", i + 4)]
    for sentence in RULES:
        assert sentence in rules, sentence
    assert text.index("**Where it runs.**") < i < text.index("## Session setup")
    assert "hosted session" in text[:i], "says that it does not run in a hosted session"


def check_generic():
    check_generic_in(SKILL_DIR)
    check_no_agent_product(read("SKILL.md"), read("reference", "lite.md"))


def check_browser_functions():
    check_functions(read("SKILL.md"))


def check_lite_md():
    text = read("reference", "lite.md")
    check_lite_paths(text)
    for module in ("fiber", "ui", "roi_io", "flows"):
        assert f"$LITE/js/cartoscope_{module}.js" in text, module


CHECKS = [check_files, check_skill_md, check_generic, check_browser_functions, check_lite_md]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_cartoscope_roi_geojson.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
