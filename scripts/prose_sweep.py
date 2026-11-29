#!/usr/bin/env python3
# Provenance: adapted 2026-08-16 from earlier analysis code by the same author (not distributed).
#   Structure, zone machinery and self-test culture adapted, with strip_noncontent
#   inlined from a sibling link checker. Transform: adapt — rules re-scoped to
#   docs/review_prose.md's countable subset; the original's four report-scoped
#   numeric rules deliberately not carried (see docstring). No dataset content
#   carried.
"""Machine-check the countable slice of docs/review_prose.md over a markdown file.

    python3 scripts/prose_sweep.py <file.md>
    python3 scripts/prose_sweep.py --self-test

TWO RULES, the ones review_prose.md states countably:
  * every sentence has a subject the reader can point at — no sentence opens
    on a bare `This`/`That`/`It`/`There` + verb (checked per SENTENCE: the
    review-surface rule is stricter than the source's per-paragraph form);
  * cut-on-sight throat-clearing — "Importantly", "Notably", "worth noting".

WHY IT EXISTS (inherited verbatim in spirit): self-attested countable rules
produce conformance passes that a blinded recheck falsifies. A ✓ should be
earned, not claimed — so this script REFUSES to print a clean report over
zero counted sentences; a tick over nothing measured is the same unearned
tick in a new costume.

THE VERBATIM ZONE IS EXCLUDED MECHANICALLY. Quoted agent output — verifier
issue notes, annotator evidence sentences, probe notes — is evidence, not
prose, and must never be rewritten to satisfy a rule. Fenced code, GFM table
rows (where the evidence strings live on review surfaces) and blockquotes are
therefore blanked before anything is counted.

DELIBERATELY NOT CARRIED from the source script, so the next sync does not
re-litigate: the 25/30-word sentence caps, the two-quantities-per-sentence
rule and the six-contrastive budget are not part of review_prose.md's
adopted rule set. They are report-scoped, like the figure and sweep rules
its § "Deliberately not adopted" already defers to the next REPORT_f*.md
revision — adopt them there first, then extend this sweep.

NOT WIRED AS A HARD GATE anywhere. A hard gate on a prose heuristic teaches
people to route around it. Run it before asking for review and record the
✓/✗ beside the page's provenance — never a tally, which the next edit
silently invalidates.

# Known ceilings: recall — a subject-free sentence phrased without a matched
#   pronoun+verb token passes, and novel throat-clearing ("it bears
#   mentioning") passes; treat zero hits as "nothing COUNTED", not "clean".
#   Blockquote continuation lines without a leading `>` are counted as prose.
#   A `**Field:**` line is exempt as ONE line — a value wrapping onto
#   following lines is counted as prose, so keep fields single-line (the
#   latch that exempted whole follow-on blocks silently swallowed real
#   violations; deep-review round-1). "e.g. " ends a sentence to the
#   splitter, which can manufacture a false opener; a 4-space-indented
#   OPENING line counts as prose; BARE covers the stated pronouns plus
#   their plurals (these/those).
"""
import os
import re
import sys

# --- zone stripping (inlined from the original link checker) ---------------

def strip_noncontent(text):
    """Blank out fenced code and HTML comments, preserving line count.

    Order matters: the fence test runs FIRST. With the comment test first, an
    unclosed `<!--` inside a ```html block latched in_comment for the rest of
    the file — which silently zeroed real violations in the original analysis.
    """
    out, in_fence, fence_tok, in_comment = [], False, "", False
    for ln in text.split("\n"):
        s = ln.strip()
        if in_fence:
            out.append("")
            if s.startswith(fence_tok):
                in_fence = False
            continue
        if not in_comment and (s.startswith("```") or s.startswith("~~~")):
            in_fence, fence_tok = True, s[:3]
            out.append("")
            continue
        if in_comment:
            out.append("")
            if "-->" in ln:
                in_comment = False
            continue
        if "<!--" in ln and "-->" not in ln[ln.index("<!--"):]:
            in_comment = True
            out.append(ln[: ln.index("<!--")])
            continue
        out.append(re.sub(r"<!--.*?-->", "", ln))
    return "\n".join(out)


# A header FIELD, matched by colon-adjacency rather than a closed keyword
# list (a list both misses fields and over-matches bolded lead-in prose —
# the source shipped both bugs).
HEADER_FIELD = re.compile(r"^\*\*[A-Z][^*]{0,30}:\*\*|^\*\*[A-Z][^*]{0,30}\*\*:")
SETEXT = re.compile(r"^(=+|-{2,})\s*$")

# review_prose: "Every sentence has a subject the reader can point at —
# never open on bare this, that, it, there is."
BARE = re.compile(r"^(?:\*\*)?(This|That|It|There|These|Those)\s+"
                  r"(is|are|was|were|means|shows|leaves|makes)\b", re.I)

# review_prose "Cut on sight": throat-clearing that claims importance
# instead of earning it.
THROAT = re.compile(r"\b(?:Importantly|Notably|worth noting)\b", re.I)


def zones(path):
    """Prose lines only, every exempt zone blanked (line count preserved).

    Exempt beyond the source: blockquotes — on review surfaces a `>` block is
    quoted agent output (the verbatim zone), never this repo's own prose.
    Captions are deliberately NOT exempt: review_prose counts captions as
    page text ("captions, headings, explanation lines").
    """
    raw = open(path, encoding="utf-8-sig", errors="replace").read()
    lines = strip_noncontent(raw).split("\n")
    out, indent_code = [], False
    for i, ln in enumerate(lines):
        s = ln.strip()
        if ln.startswith("    ") and (indent_code or (out and not out[-1])):
            indent_code = True          # an indented code block is code
            out.append("")
            continue
        indent_code = False
        if HEADER_FIELD.match(s):
            out.append("")              # the field LINE only: a value wrapping
            continue                    # onto following lines is prose (the
                                        # old latch swallowed real violations)
        if SETEXT.match(s) and out and out[-1]:
            out[-1] = ""                # a setext heading and its underline
            out.append("")
            continue
        if s.startswith("|") or (s.count("|") >= 2 and "---" not in s
                                 and i and "|" in lines[i - 1]):
            out.append("")              # a GFM table row need not start with |
            continue
        if s.startswith(">"):
            out.append("")              # blockquote: the verbatim zone
            continue
        if s.startswith("#") or not s:
            out.append("")
            continue
        out.append(s)
    return out


def paragraphs(prose):
    """Blank-line-separated units, each list item its own unit (gluing
    adjacent bullets inflated counts the first time the source ran)."""
    paras = []
    for block in re.split(r"\n\s*\n", "\n".join(prose)):
        if not block.strip():
            continue
        cur = []
        for ln in block.split("\n"):
            if re.match(r"^[-*+]\s+|^\d+\.\s+", ln.strip()) and cur:
                paras.append(" ".join(cur).strip())
                cur = [ln.strip()]
            else:
                cur.append(ln.strip())
        if cur:
            paras.append(" ".join(cur).strip())
    return [p for p in paras if p]


def sentences(paras):
    out = []
    for p in paras:
        body = re.sub(r"^[-*+]\s+|^\d+\.\s+", "", p)
        for s in re.split(r"(?<=[.!?])\s+(?=[A-Z`*\[])", body):
            s = s.strip()
            if len(s.split()) > 3:
                out.append(s)
    return out


def sweep(path):
    sents = sentences(paragraphs(zones(path)))
    return {
        "sents": sents,
        "bare": [s[:70] for s in sents if BARE.match(s)],
        "throat": [(m.group(0), s[:70]) for s in sents
                   for m in THROAT.finditer(s)],
    }


def _self_test():
    """Each structural case is a bug the source shipped with; the rule cases
    pin this port's re-scope (per-sentence bare check, throat tokens,
    blockquote-as-verbatim-zone)."""
    import tempfile
    fails, ran = [], [0]
    PLAIN = "The verifier re-reads the raw evidence before any verdict changes."

    def W(s=1, b=0, t=0):
        return {"sents": s, "bare": b, "throat": t}

    def case(label, text, want):
        ran[0] += 1
        with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False,
                                         encoding="utf-8") as fh:
            fh.write(text)
            tmp = fh.name
        try:
            r = sweep(tmp)
        finally:
            os.unlink(tmp)
        got = {"sents": len(r["sents"]), "bare": len(r["bare"]),
               "throat": len(r["throat"])}
        if got != want:
            fails.append(f"FAIL {label}\n   want {want}\n   got  {got}")
        else:
            print(f"  ok  [{label}]")

    case("plain sentence counted, clean", PLAIN, W())
    case("fenced code is not prose", "```bash\n" + PLAIN + "\n```\n", W(0))
    case("tilde-fenced code is not prose", "~~~\n" + PLAIN + "\n~~~\n", W(0))
    case("unclosed <!-- in a fence does not eat the file",
         "```html\n<!-- todo\n```\n\n" + PLAIN, W())
    case("same-line comment keeps the prose after it",
         "<!-- note --> " + PLAIN, W())
    case("header field value exempt", "**Status:** " + PLAIN, W(0))
    case("unlisted header field also exempt", "**Kind:** " + PLAIN, W(0))
    case("field followed by prose is still prose (no latch)",
         "**Status:** partial\nThis is a problem sentence right here.",
         W(1, 1))
    case("bolded lead-in is NOT a header field",
         "**Sources are limited** and the sweep still counts this sentence.",
         W())
    case("pipe-prefixed table row exempt (evidence cells)",
         "| f | " + PLAIN + " |", W(0))
    case("setext heading is a heading", "A Heading\n=========\n\n" + PLAIN, W())
    case("indented code block exempt",
         "Some ordinary prose sits here.\n\n    " + PLAIN + "\n", W(1))
    case("BOM does not break matching", "﻿**Status:** partial\n\n" + PLAIN,
         W())
    case("blockquote is the verbatim zone",
         "> It is unstable and the verifier said so in these words.\n\n"
         + PLAIN, W(1))
    case("bare opener at paragraph start caught",
         "This is a problem sentence right here.", W(1, 1))
    case("bare opener mid-paragraph caught (per-sentence check)",
         "The factor holds at both scales. It is unstable at the finer one.",
         W(2, 1))
    case("subjected opener is not bare",
         "This factor is stable across both models.", W())
    case("throat-clearing caught", "Notably, the verdict held either way.",
         W(1, 0, 1))
    case("worth-noting caught without a bare opener",
         "The result is worth noting for the next arm.", W(1, 0, 1))
    case("It-is-worth-noting trips both rules",
         "It is worth noting the verdict held either way.", W(1, 1, 1))
    for f in fails:
        print(f)
    print()
    if fails:
        print("FAIL prose_sweep self-test")
        return 1
    print(f"PASS prose_sweep self-test ({ran[0]} controls)")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--self-test":
        sys.exit(_self_test())
    if len(sys.argv) != 2:
        sys.exit("usage: prose_sweep.py <file.md> | --self-test")
    path = sys.argv[1]
    r = sweep(path)
    # A clean report over ZERO counted sentences is the unearned tick this
    # script exists to prevent.
    if not r["sents"]:
        sys.exit(f"{path}: 0 running-prose sentences — nothing was measured, "
                 "so nothing is attested")
    print(f"file: {path}")
    print(f"  running-prose sentences          : {len(r['sents'])}")
    print(f"  bare openers (subjectless start) : {len(r['bare'])}")
    for b in r["bare"]:
        print(f"      {b}…")
    print(f"  throat-clearing tokens           : {len(r['throat'])}")
    for tok, s in r["throat"]:
        print(f"      [{tok}] {s}…")
