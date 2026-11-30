#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (one SKILL.md shared with cartoagent, ADR 0022 of cartoagent).
#   Transform: author. Stdlib only, offline.
"""The cartoscope-burst-draw skill: SKILL.md says which commands page to follow and where it runs, points to the
browser rules of skill cartoscope-roi-geojson in one line under the title, names only browser-module functions that
js/ has and no Dataset (the worked example lives in docs/burst_draw_example.md); reference/lite.md names only files
that exist; cartoagent's own page is not in lite.

Run: python3 tests/test_skill_cartoscope_burst_draw.py
"""

import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, TESTS_DIR)

import test_skill_cartoscope_roi_geojson as T  # noqa: E402

NAME = "cartoscope-burst-draw"
SKILL_DIR = os.path.join(REPO_ROOT, "skills", NAME)
RULES_LINE = ("A batch change: confirm prefix, first number, colour and maximum count once; rules in skill "
              "`cartoscope-roi-geojson`.")


def read(*parts):
    return T.read(*parts, skill_dir=SKILL_DIR)


def check_files():
    T.check_files_in(SKILL_DIR)
    assert os.path.isfile(os.path.join(REPO_ROOT, "docs", "burst_draw_example.md"))


def check_skill_md():
    text = read("SKILL.md")
    T.check_front_matter(text, NAME)
    T.check_shared_form(text)
    title = text.index("\n# CartoScope burst draw\n")
    assert text[title:].split("\n\n")[1] == RULES_LINE, "the rules line sits right under the title"
    assert "Appendix" not in text and "registry key" not in text, "the worked example lives in docs/"


def check_generic():
    T.check_generic_in(SKILL_DIR)
    T.check_no_agent_product(read("SKILL.md"), read("reference", "lite.md"))


def check_browser_functions():
    T.check_functions(read("SKILL.md"))


def check_lite_md():
    text = read("reference", "lite.md")
    T.check_lite_paths(text)
    assert "$LITE/js/cartoscope_burst.js" in text and "$LITE/docs/burst_draw_example.md" in text


CHECKS = [check_files, check_skill_md, check_generic, check_browser_functions, check_lite_md]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_cartoscope_burst_draw.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
