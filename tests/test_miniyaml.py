#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (Bookmark files). Transform: author. Stdlib only, offline.
"""cartoagent_lite.miniyaml: both fixture catalogs read to the objects PyYAML gives (kept as JSON beside them),
one-line lists and maps, quoted texts, typed scalars, each refused form names its line, and load(dump(x)) == x.

Run: python3 tests/test_miniyaml.py
"""

import json
import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

from cartoagent_lite import miniyaml as m  # noqa: E402

FIX = os.path.join(TESTS_DIR, "fixtures", "bookmark")
EXAMPLE = os.path.join(os.path.dirname(TESTS_DIR), "data", "examples", "igan_infiltrates.bookmark.yaml")


def check_catalogs():
    for name in ("igan", "pup"):
        with open(os.path.join(FIX, name, "catalog.yaml"), encoding="utf-8") as f:
            got = m.load(f.read())
        with open(os.path.join(FIX, name, "catalog.expected.json"), encoding="utf-8") as f:
            want = json.load(f)
        assert got == want, f"{name}/catalog.yaml read differently from PyYAML"


def check_forms():
    text = """
# a comment
title: IgAN kidney, immune infiltrates   # after a value
quoted: "a: b # not a comment"
single: 'it''s'
empty_list: []
empty_map: {}
list: [infiltrate 1, "infiltrate, 2", 3, 2.5, true, null]
map: {kind: gene, id: PTPRC, color: "#FF00FF"}
items:
  - kind: background
    id: sge
  -   kind: factor
      id: t12
- not here
"""
    try:
        m.load(text)
    except m.YamlError as e:
        assert "line 15" in str(e), e
    else:
        raise AssertionError("a list item below a map at the same level was accepted")
    text = text.replace("- not here\n", "")
    got = m.load(text)
    assert got["title"] == "IgAN kidney, immune infiltrates"
    assert got["quoted"] == "a: b # not a comment"
    assert got["single"] == "it's"
    assert got["empty_list"] == [] and got["empty_map"] == {}
    assert got["list"] == ["infiltrate 1", "infiltrate, 2", 3, 2.5, True, None]
    assert got["map"] == {"kind": "gene", "id": "PTPRC", "color": "#FF00FF"}
    assert got["items"] == [{"kind": "background", "id": "sge"}, {"kind": "factor", "id": "t12"}]
    # scalars typed as PyYAML types them
    s = m.load("a: yes\nb: off\nc: 1e5\nd: 1.0e-5\ne: 007x\nf: ~\ng: -3\nh: .5\ni: 2026-05-27\n")
    assert s == {"a": True, "b": False, "c": "1e5", "d": 1e-5, "e": "007x", "f": None, "g": -3, "h": 0.5,
                 "i": "2026-05-27"}, s


def check_refusals():
    cases = {
        "a: 1\nb: |\n  text\n": ("line 2", "multi-line text"),
        "a: &x 1\n": ("line 1", "anchor or alias"),
        "a: !tag 1\n": ("line 1", "a tag"),
        "a:\n\t- 1\n": ("line 2", "tab"),
        "a: [1, [2]]\n": ("line 1", "inside another"),
        "a: [1,\n  2]\n": ("line 1", "over several lines"),
        "a: b\n  c\n": ("line 2", "indentation"),
        "a: 1\na: 2\n": ("line 2", "twice"),
        "a: 0755\n": ("line 1", "quotes"),
        "a: \"open\n": ("line 1", "not closed"),
    }
    for text, (line, words) in cases.items():
        try:
            m.load(text)
        except m.YamlError as e:
            assert str(e).startswith(line + ":") and words in str(e), (text, str(e))
        else:
            raise AssertionError(f"accepted: {text!r}")


def check_round_trip():
    objs = [
        {"a": "", "b": " x", "c": "-1", "d": "1.0", "e": "yes", "f": "a: b", "g": [1, "x, y", None, True, 1e-05],
         "h": [{"k": "v", "l": []}, [1, 2], [[1, 2]]], "i": {}, "j": "2026-05-27", "k": "#FF00FF", "l": "it's",
         "m": "x\ny", "n": "0755", "o": "é µm²", "p": -0.0, "q": 2.5e20, "r": "null", "s": "[x]"},
        [], {}, "text", 3,
    ]
    with open(EXAMPLE, encoding="utf-8") as f:
        objs.append(m.load(f.read()))
    for x in objs:
        text = m.dump(x)
        assert m.load(text) == x, (x, text)
    try:
        import yaml
    except ImportError:
        print("  SKIP: PyYAML comparison (PyYAML not importable)")
        return
    for x in objs:
        assert yaml.safe_load(m.dump(x)) == x, x


def check_json_settings():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "s.json")
        with open(p, "w") as f:
            f.write('{"title": "x", "layers": []}')
        assert m.loads_file(p) == {"title": "x", "layers": []}
        with open(p, "w") as f:
            f.write('{"title": ')
        try:
            m.loads_file(p)
        except m.YamlError as e:
            assert "line 1" in str(e)
        else:
            raise AssertionError("bad JSON accepted")


CHECKS = [check_catalogs, check_forms, check_refusals, check_round_trip, check_json_settings]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_miniyaml.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
