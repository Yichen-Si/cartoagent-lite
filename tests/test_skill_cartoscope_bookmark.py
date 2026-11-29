#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (one SKILL.md shared with cartoagent).
#   Transform: author. Stdlib only, offline.
"""The cartoscope-bookmark skill: SKILL.md names no command of either tool and says which commands page to follow,
states the known limits of the test site and stays generic; reference/lite.md names only subcommands and options
that cartoagent_lite/bookmark_file.py has; reference/settings.md lists every settings key the writer reads;
cartoagent's own page is not in lite; the site appears in the code only through the one setting.

Run: python3 tests/test_skill_cartoscope_bookmark.py
"""

import os
import re
import subprocess
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import bookmark_file as bf  # noqa: E402

SKILL_DIR = os.path.join(REPO_ROOT, "skills", "cartoscope-bookmark")
SCRIPT = os.path.join(REPO_ROOT, "cartoagent_lite", "bookmark_file.py")
SUBCOMMANDS = {"write": ["write"], "check": ["check"], "read": ["read"], "script upload": ["script", "upload"],
               "script download": ["script", "download"]}
FOLLOW = "If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`."
# the generic-skill rules of the cartoagent skill linter that matter here (a copy of this skill is linted there)
GENERIC = {
    "model id": re.compile(r"(?<![\w<-])t\d+(?:\.\d+)?[-_]f\d+\b"),
    "batch path": re.compile(r"\bbatch=\d{4}_\d{2}\b"),
    "dated id": re.compile(r"(?<![\w.-])[a-z][a-z0-9]*(?:-[a-z0-9]+){2,}-20\d{6}[a-z]?(?:-[a-z0-9]+)*(?![\w-])"),
    "factor number": re.compile(r"\b(?:[Ff]actor|[Pp]rogram|[Cc]luster|[Tt]opic) #?\d+\b(?!\.\.)"),
    "machine path": re.compile(r"(?:^|(?<=[\s`'\"(=:,]))/(?:Users|home|private|tmp|var|opt|mnt|data|scratch)/[\w.~-]"),
    "home path": re.compile(r"(?:^|(?<=[\s`'\"(=:,]))~/[\w-]"),
}


def read(*parts):
    with open(os.path.join(SKILL_DIR, *parts), encoding="utf-8") as f:
        return f.read()


def code_blocks(text):
    out, block, inside = [], [], False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            if inside:
                out += "\n".join(block).replace("\\\n", " ").splitlines()
                block = []
            inside = not inside
            continue
        if inside:
            block.append(line)
    return out


def check_files():
    for f in ("SKILL.md", os.path.join("reference", "lite.md"), os.path.join("reference", "settings.md")):
        assert os.path.isfile(os.path.join(SKILL_DIR, f)), f
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent.md")), \
        "reference/cartoagent.md belongs to cartoagent's copy only"
    assert not os.path.exists(os.path.join(SKILL_DIR, "reference", "cartoagent"))


def check_skill_md():
    text = read("SKILL.md")
    m = re.match(r"---\nname: cartoscope-bookmark\ndescription: >\n(.*?)\n---\n", text, re.S)
    assert m, "front matter holds only name and description"
    desc = " ".join(m.group(1).split())
    assert len(desc) <= 450 and 'Use for "' in desc, len(desc)
    assert FOLLOW in text, "SKILL.md must say which commands page to follow"
    assert "**Where it runs.**" in text
    assert "bookmark_file.py" not in text, "SKILL.md names no script: the commands are in reference/"
    assert not re.search(r"cartoagent\s+bookmark", text), "SKILL.md names no cartoagent command"
    assert not re.search(r"claude", text, re.I), "SKILL.md names no agent product"
    assert len(text.splitlines()) < 500
    i = text.index("## Known limits of the test site")
    limits = text[i:text.index("\n## ", i + 4)]
    assert "Rotation and flip are not restored from a file" in limits
    assert "Dataset was changed by hand is opened without a warning" in limits
    # files first, the signed-in route second
    assert text.index("## Files first") < text.index("## Online Bookmarks (signed in)")
    # the user-facing steps, word for word as the browser scripts follow them
    for words in ("Open `<site>/datasets`", "click **Bookmark**", "Click **Preview**, then **Open\n> bookmark**",
                  "Click **Save and share current work**", "click **Download**"):
        assert words in text, words


def check_generic():
    for name in ("SKILL.md", os.path.join("reference", "lite.md"), os.path.join("reference", "settings.md")):
        text = read(name)
        for rule, pat in GENERIC.items():
            m = pat.search(text)
            assert not m, f"{name}: {rule} {m.group(0)!r}: skills stay generic (examples live in data/examples/)"
    assert not re.search(r"claude", read("reference", "lite.md"), re.I), "lite.md is copied into cartoagent"


def help_flags(words):
    r = subprocess.run([sys.executable, SCRIPT, *words, "--help"], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert r.returncode == 0 and "usage:" in r.stdout, f"bookmark_file.py {' '.join(words)} --help failed: {r.stderr}"
    return set(re.findall(r"(?<![\w-])(--?[a-z][\w-]*)", r.stdout))


def check_lite_md_commands():
    text = read("reference", "lite.md")
    calls = [line for line in code_blocks(text) if re.search(r"python3?\s+\S*bookmark_file\.py", line)]
    assert len(calls) >= 5, "reference/lite.md shows each subcommand in a code block"
    helps = {k: help_flags(v) for k, v in SUBCOMMANDS.items()}
    seen = set()
    for line in calls:
        m = re.search(r"bookmark_file\.py\"?\s+(script\s+\S+|\S+)", line)
        sub = re.sub(r"\s+", " ", m.group(1)) if m else None
        assert sub in SUBCOMMANDS, f"unknown subcommand in: {line.strip()}"
        seen.add(sub)
        flags = set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)", line.split("#")[0]))
        bad = sorted(flags - helps[sub])
        assert not bad, f"bookmark_file.py {sub} has no option {bad}: {line.strip()}"
    assert seen == set(SUBCOMMANDS), seen
    every = set().union(*helps.values()) | {"--help"}
    named = set(re.findall(r"(?<![\w-])(--[a-z][\w-]*)(?![\w-])", text))
    bad = sorted(named - every)
    assert not bad, f"reference/lite.md names options that no subcommand has: {bad}"


def check_settings_keys():
    text = read("reference", "settings.md")
    table = text[text.index("## Keys"):text.index("## ROI files")]
    for key in bf.TOP_KEYS:
        assert f"| `{key}` |" in table, key
    for kind, keys in bf.LAYER_KEYS.items():
        for key in keys:
            if key in ("kind", "id", "opacity", "visible"):
                assert f"| layer `{key}` |" in table, key
            else:
                assert f"| {kind} `{key}` |" in table, (kind, key)
    for key in bf.ROI_KEYS:
        assert f"| roi `{key}` |" in table, key
    for key in ("canvas", "margin"):
        assert f"`{key}`" in table, key
    for form in ("fit: rois", "fit: dataset", "box:", "center:"):
        assert form in table, form


def check_one_site_setting():
    with open(SCRIPT, encoding="utf-8") as f:
        src = f.read()
    doc_end = src.index('"""', src.index('"""') + 3) + 3
    body = src[doc_end:]
    hosts = [line for line in body.splitlines() if "cartoscope.app" in line]
    assert hosts == ['SITE_DEFAULT = "https://test.cartoscope.app"          # THE one setting'], hosts
    for name in ("playwright_bookmark_upload.js", "playwright_bookmark_download.js"):
        with open(os.path.join(REPO_ROOT, "js", name), encoding="utf-8") as f:
            js = f.read()
        assert "cartoscope.app" not in js, f"{name} takes the site from CFG"
        assert js.count("__CFG__") == 1, name


CHECKS = [check_files, check_skill_md, check_generic, check_lite_md_commands, check_settings_keys,
          check_one_site_setting]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_skill_cartoscope_bookmark.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
