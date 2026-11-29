#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting workstream.
#   Import date: 2026-08-14. Transform: author. Stdlib-only.
"""Parse the prior t18-f192 ANNOTATION_REPORT.md into a per-factor verdict TSV.

The prior agentic run (the original analysis) shipped verdicts only as
markdown tables; this recovers a machine-readable baseline for validating the
ported workflow. Verify-don't-assert: parsed class totals MUST equal the
report's §1 headline (121 RP / 18 RBU / 14 UNC / 39 NOISE) or we exit loudly.

Precedence: §4 NOISE > §3 RBU > §2 verdict code > default RP (annotation
upheld with no material alias change — the report lists only changed rows).
"""

import argparse
import re
import sys

# fallback only — the binding totals are parsed out of the report's own §1
# headline table, so the guard validates the report against itself rather
# than against a literal someone will "fix" when it fires
HEADLINE_FALLBACK = {"RELIABLE-PROGRAM": 121, "REAL-BUT-UNSTABLE": 18,
                     "UNCERTAIN": 14, "NOISE": 39}
VCODE = {"RP": "RELIABLE-PROGRAM", "RBU": "REAL-BUT-UNSTABLE", "UNC": "UNCERTAIN"}


def parse_headline(md):
    """§1 table rows like `| **RELIABLE-PROGRAM** | 121 | 63.0% | ...`."""
    got = {}
    try:
        for c in rows(section(md, r"## 1\..*?\n", r"\n## 2\.")):
            name = re.sub(r"\*+", "", c[0]).strip()
            if name in HEADLINE_FALLBACK and len(c) > 1 and c[1].isdigit():
                got[name] = int(c[1])
    except SystemExit:
        pass
    if set(got) == set(HEADLINE_FALLBACK):
        return got
    print(f"WARNING: could not parse the §1 headline table (got {got}) — "
          "falling back to the hardcoded totals", file=sys.stderr)
    return HEADLINE_FALLBACK


def expand_ids(cell):
    """'F137–F143' / 'F154, F155' / 'F150 †' -> [137..143] / [154,155] / [150]."""
    ids = []
    for m in re.finditer(r"F(\d+)(?:\s*[–-]\s*F(\d+))?", cell):
        lo = int(m.group(1))
        hi = int(m.group(2)) if m.group(2) else lo
        ids.extend(range(lo, hi + 1))
    return ids


def rows(section_text):
    for line in section_text.split("\n"):
        if line.startswith("|") and not re.match(r"^\|\s*[-:]", line) \
                and "Factor" not in line.split("|")[1]:
            yield [c.strip() for c in line.strip("|").split("|")]


def section(md, start_pat, end_pat):
    m = re.search(start_pat, md)
    if not m:
        raise SystemExit(f"section {start_pat!r} not found")
    e = re.search(end_pat, md[m.end():])
    return md[m.end():m.end() + e.start()] if e else md[m.end():]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--report", default="data/factor_vetting_reference/ANNOTATION_REPORT.md")
    ap.add_argument("--out", default="data/factor_vetting_reference/prior_verdicts_f192.tsv")
    args = ap.parse_args(argv)
    md = open(args.report).read()

    headline = parse_headline(md)
    N = sum(headline.values())
    verdict = {i: "RELIABLE-PROGRAM" for i in range(N)}
    alias = {i: "" for i in range(N)}
    current = {i: "" for i in range(N)}
    overturned = {i: 0 for i in range(N)}
    src = {i: "default-upheld" for i in range(N)}

    # §2 alias changes: | F0 | mass | rec | current | verified | V | evidence |
    for c in rows(section(md, r"## 2\. ALIAS CHANGES.*?\n", r"\n## 3\.")):
        ids = expand_ids(c[0])
        if len(ids) != 1 or len(c) < 7:
            continue
        f = ids[0]
        code = re.sub(r"[*†\s]", "", c[5])
        verdict[f] = VCODE.get(code, code)
        current[f], alias[f] = c[3], c[4]
        overturned[f] = int("†" in c[0] or "†" in c[5])
        src[f] = "s2"

    # §3 RBU: | **F117** | mass | rec | Program | Where |
    for c in rows(section(md, r"## 3\. REAL-BUT-UNSTABLE.*?\n", r"\n## 4\.")):
        for f in expand_ids(c[0]):
            verdict[f] = "REAL-BUT-UNSTABLE"
            if not alias[f]:
                alias[f] = re.sub(r"\*+", "", c[3])[:120]
            src[f] = "s3" + ("+s2" if src[f] == "s2" else "")

    # §4 NOISE: grouped rows | F137–F143 | aliases | rec | verified | evidence |
    for c in rows(section(md, r"## 4\. NOISE.*?\n", r"\n## 5\.")):
        for f in expand_ids(c[0]):
            verdict[f] = "NOISE"
            alias[f] = re.sub(r"`", "", c[3])[:120] if len(c) > 3 else alias[f]
            overturned[f] = max(overturned[f], int("†" in c[0]))
            src[f] = "s4"

    counts = {}
    for v in verdict.values():
        counts[v] = counts.get(v, 0) + 1
    if counts != headline:
        print(f"PARSE MISMATCH: {counts} != headline {headline}", file=sys.stderr)
        for k in headline:
            if counts.get(k, 0) != headline[k]:
                print(f"  {k}: parsed {counts.get(k, 0)} expected {headline[k]}",
                      file=sys.stderr)
        raise SystemExit(1)

    defaulted = sorted(f for f in range(N) if src[f] == "default-upheld")
    if defaulted:
        # these verdicts were never read out of the report — they are the
        # precedence default; downstream must not present them as read
        print(f"NOTE: {len(defaulted)} factor(s) kept the default verdict "
              f"(no §2/§3/§4 row): {', '.join(f'F{f}' for f in defaulted)}",
              file=sys.stderr)

    with open(args.out, "w") as fh:
        fh.write("factor\tverdict\tverified_alias\tcurrent_alias\toverturned\tsource\n")
        for f in range(N):
            fh.write(f"{f}\t{verdict[f]}\t{alias[f]}\t{current[f]}\t"
                     f"{overturned[f]}\t{src[f]}\n")
    print(f"WROTE {args.out}: {counts}")


if __name__ == "__main__":
    main()
