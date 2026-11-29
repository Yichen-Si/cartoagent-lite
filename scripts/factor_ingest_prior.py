#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting (user paradigm statement
#   2026-08-15: the agentic workflow starts from no or partial vetted work;
#   inherited MANUAL vetting is ingested into the same review pipeline, not
#   held aside as frozen reference). Transform: author. Stdlib only.
"""Ingest inherited (manually vetted) verdicts into the workflow schema.

Reads the prior t18-f192 vetting (parsed from the original t18-f192 run by
factor_prior_verdicts.py) plus the ported-workflow audit of its 48-factor
stratified sample, and writes data/factor_vetting/verdicts_f192.tsv in the
same shape the review site consumes for the de-novo arms — with one extra
column, ``provenance``:

  inherited                 not audited by this repo's workflow (144 rows)
  inherited+audit-agree     audited; the ported workflow agreed (43)
  inherited+audit-disagree  audited; the ported workflow disagreed (5) —
                            the review queue puts these in tier 0

Ingestion rules:
  * The inherited verdict and alias are carried unchanged; nothing here
    re-adjudicates. ``upheld`` stays 1 and the prior run's own corrections
    (``overturned``) are recorded in the evidence text, because that
    correction already happened inside the inherited effort.
  * ``confidence`` is the literal string "inherited": the prior table
    carries no confidence, and inventing one would fake precision.
  * The evidence field is an ingestion record (this repo's own sentence),
    NOT a quoted agent sentence — the review site labels it accordingly.

Run: python3 scripts/factor_ingest_prior.py            # writes + self-checks
"""

import argparse
import csv
import os
import sys

PRIOR = "data/factor_vetting_reference/prior_verdicts_f192.tsv"
AGREE = "data/factor_vetting/agreement_f192val.tsv"
OUT = "data/factor_vetting/verdicts_f192.tsv"
CLASSES = {"RELIABLE-PROGRAM", "REAL-BUT-UNSTABLE", "UNCERTAIN", "NOISE"}
HDR = ["factor", "verdict", "best_alias", "second_best_alias", "confidence",
       "upheld", "class_disagreement", "issue", "evidence", "current_alias",
       "provenance"]


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build(prior_rows, agree_rows):
    audit = {a["factor"]: a for a in agree_rows}
    out = []
    for p in prior_rows:
        f = p["factor"]
        a = audit.get(f)
        if a is None:
            prov, audit_txt, issue = "inherited", "not sampled by the audit", ""
        elif a["agree"] == "1":
            prov, audit_txt, issue = ("inherited+audit-agree",
                                      "the ported workflow agreed", "")
        else:
            prov = "inherited+audit-disagree"
            audit_txt = f'the ported workflow disagreed (ported={a["ported"]})'
            issue = (f'Ported-workflow audit disagreed: inherited '
                     f'{p["verdict"]} vs ported {a["ported"]}.')
        if a is not None and a["prior"] != p["verdict"]:
            raise SystemExit(f'factor {f}: agreement file prior={a["prior"]} '
                             f'!= prior table {p["verdict"]}')
        if p.get("source") == "default-upheld":
            # the scraper's precedence default, not a verdict read out of the
            # report — the badge must not present it as a read verdict
            issue = (issue + " " if issue else "") + (
                "Verdict was NOT read out of the report (no §2/§3/§4 row) — "
                "it is the parser's default (annotation upheld, no material "
                "alias change recorded).")
        if not p["verified_alias"]:
            issue = (issue + " " if issue else "") + (
                "No alias was recovered from the prior effort — review must "
                "supply a name (or send to re-adjudication) before this "
                "factor can enter the alias lifecycle.")
        evidence = (
            "Ingestion record: verdict and alias inherited from the prior "
            "manual vetting effort (the original t18-f192 run, parsed by "
            "factor_prior_verdicts.py). "
            f'Corrected during that effort before inheritance: '
            f'{"yes" if p["overturned"] == "1" else "no"}. '
            f"Audit status: {audit_txt}.")
        out.append({"factor": f, "verdict": p["verdict"],
                    "best_alias": p["verified_alias"], "second_best_alias": "",
                    "confidence": "inherited", "upheld": "1",
                    "class_disagreement": "0", "issue": issue,
                    "evidence": evidence, "current_alias": p["current_alias"],
                    "provenance": prov})
    return out


def self_check(rows, prior_rows, agree_rows):
    # SystemExit, not assert: this gates a checked-in artifact and asserts
    # vanish under `python -O` (the run would then print self-check OK on
    # checks that never ran)
    def need(cond, msg):
        if not cond:
            raise SystemExit(f"self-check FAILED: {msg}")
    n = len(prior_rows)
    need(len(rows) == n, f"expected {n} rows (prior table), got {len(rows)}")
    need({r["factor"] for r in rows} == {p["factor"] for p in prior_rows},
         "factor id set != prior table")
    need(all(r["verdict"] in CLASSES for r in rows), "bad verdict class")
    n_dis = sum(1 for r in rows if r["provenance"].endswith("audit-disagree"))
    n_agr = sum(1 for r in rows if r["provenance"].endswith("audit-agree"))
    want_dis = sum(1 for a in agree_rows if a["agree"] == "0")
    need((n_dis, n_agr) == (want_dis, len(agree_rows) - want_dis),
         f"audit split {n_dis}/{n_agr} != agreement file")
    # partial vetting is expected: rows without an inherited alias must say so
    need(all(r["best_alias"] or "No alias" in r["issue"] for r in rows),
         "alias-less row without the No-alias note")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--prior", default=PRIOR)
    ap.add_argument("--agreement", default=AGREE)
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    prior_rows, agree_rows = tsv(args.prior), tsv(args.agreement)
    rows = build(prior_rows, agree_rows)
    self_check(rows, prior_rows, agree_rows)
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        # QUOTE_NONE + sanitizer: every reader of this file is a naive
        # split("\t") — RFC-4180 quoting would render as literal ""..."" text
        w = csv.DictWriter(fh, fieldnames=HDR, delimiter="\t",
                           lineterminator="\n", quoting=csv.QUOTE_NONE,
                           quotechar=None)
        w.writeheader()
        w.writerows([{k: str(v).replace("\t", " ").replace("\n", " ")
                      for k, v in r.items()} for r in rows])
    n_dis = sum(1 for r in rows if r["provenance"].endswith("audit-disagree"))
    n_noalias = sum(1 for r in rows if not r["best_alias"])
    print(f"WROTE {args.out} ({len(rows)} inherited verdicts; "
          f"{n_dis} audit disagreements -> tier 0; "
          f"{n_noalias} without an inherited alias); self-check OK",
          file=sys.stderr)


if __name__ == "__main__":
    main()
