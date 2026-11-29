# Provenance: ported 2026-10-19 from earlier analysis code by the same author (not distributed).
#   For the CartoScope paper Fig S8b: the "XR calls" block of the per-cell chondroclast check and its record
#   (Amendments 1 and 3). Stdlib only.
"""The per-cell chondro-osseous junction call: F118 lineage, then septoclast-like vs osteoclast-type.

  python -m cartoagent_lite.junction_call call --profile pup_xenium5k --cells cells.tsv.gz --out calls.tsv
      recompute lineage / call / hctype from a per-cell table's count columns (depth, n118, ocax, sept, col10a1);
      if the table already carries call / hctype, the agreement is printed

Rules (per cell, counts of molecules assigned to the cell; the thresholds are profile keys, the pup's values in brackets):
  s118 = n118 / max(depth, 1)            n118 = F118 core (pup: Acp5, Atp6v0d2, Ctsk, Mmp9)
  r_oc = log2((ocax + c) / (sept + c))   c = r_oc_pseudocount (1); ocax = cathepsin axis (pup: Ctsk + Acp5 + Atp6v0d2);
                                         sept = MMP axis (pup: Mmp13 + Mmp14 + Pdgfrb)
  lineage  = s118 >= t118 and n118 >= floor118
  call     = ''                              if not lineage
             'septoclast-like'               if r_oc <  t_r  (MMP-high, cathepsin-poor)
             'osteoclast-type'               if r_oc >= t_r and s118 >= s118_strict
             'osteoclast-type (low share)'   if r_oc >= t_r and s118 <  s118_strict
  hctype   = col10a1 / max(depth, 1) >= t_hc and col10a1 >= hc_min

Dataset profile (generalizable-gates sweep 2026-10-27, user ruling "profile, not default"): t118, floor118, t_r, s118_strict,
t_hc, hc_min and r_oc_pseudocount are keys of data/profiles/<dataset>/junction_call.json; only pup_xenium5k declares them (the
values this module carried before, verbatim: calibrated on the pup's hand cells). A dataset without them refuses
(profiles.ProfileRequired) -- this call has no meaning before its own calibration. The count columns' gene sets (n118_genes,
ocax_genes, sept_genes, hc_genes) are declared there too and printed with the run; a profile that does not declare them gets
"UNMEASURED: gene sets not declared" (the columns are built upstream, so the module cannot check them).

What this module does not do (the gap to the original job). The thresholds t118, t_r and t_hc were calibrated on the
1,841 hand-drawn cells (minimum hand-osteoclast share, midpoint of the hand osteoclast / septoclast medians, 10th
percentile of the hand hypertrophic chondrocytes); the pup profile holds them at full precision from the run of record's
manifest.json, so a new dataset needs its own calibration before these numbers mean anything. Building the count columns
(junction region, cell-to-molecule join, gene sets from the frozen core members) also stays upstream. The HC flag here is
the table's hctype (pup t_hc = 2.32 %, >= 5 molecules); the contact survey's "Col10a1 share >= 2 %" exclusion
is a different, later rule and is not this flag.
"""
import argparse
import csv
import gzip
import math
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import profiles

MODULE = "junction_call"
# The thresholds of record (sweep/v3chondro_pc_substrate/manifest.json, job 52281010; each cited in the pup profile) are
# profile keys, required; the gene sets of the count columns are declared there as well, optional (UNMEASURED when absent).
THRESHOLD_KEYS = ("t118", "floor118", "t_r", "s118_strict", "t_hc", "hc_min", "r_oc_pseudocount")
GENE_KEYS = ("n118_genes", "ocax_genes", "sept_genes", "hc_genes")

SEPT, OC, OC_LOW = "septoclast-like", "osteoclast-type", "osteoclast-type (low share)"
COUNTS = ("depth", "n118", "ocax", "sept", "col10a1")


def thresholds(profile):
    """{t118, floor118, t_r, s118_strict, t_hc, hc_min, r_oc_pseudocount} from the profile (a name, a path, a Profile or None):
    every key is required (ProfileRequired names the first missing one)."""
    prof = profiles.load(profile)
    return {k: prof.get(MODULE, k) for k in THRESHOLD_KEYS}


def gene_sets(profile):
    """{count column: declared gene list, or UNMEASURED} -- what each count column is made of, as the profile declares it."""
    prof = profiles.load(profile)
    return {k: prof.get(MODULE, k, default=profiles.UNMEASURED) for k in GENE_KEYS}


def call_cell(depth, n118, ocax, sept, col10a1, *, t118, floor118, t_r, s118_strict, t_hc, hc_min, r_oc_pseudocount):
    """Per-cell counts -> dict(s118, r_oc, lineage, call, hctype). Every threshold is required (thresholds(profile) gives them);
    max(depth, 1) only guards the division of an empty cell."""
    d = max(depth, 1)
    s118 = n118 / d
    r_oc = math.log2((ocax + r_oc_pseudocount) / (sept + r_oc_pseudocount))
    lineage = s118 >= t118 and n118 >= floor118
    if not lineage:
        call = ""
    elif r_oc < t_r:
        call = SEPT
    else:
        call = OC if s118 >= s118_strict else OC_LOW
    hctype = col10a1 / d >= t_hc and col10a1 >= hc_min
    return dict(s118=s118, r_oc=r_oc, lineage=lineage, call=call, hctype=hctype)


def _open(path):
    return gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")


def read(path):
    with _open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        rows = list(rd)
    if not set(COUNTS) <= set(rd.fieldnames or ()):
        raise ValueError(f"{path}: needs count columns {list(COUNTS)} (a per-cell cells.tsv)")
    return rows


def call_rows(rows, profile=None):
    """Rows with the count columns -> one result dict per row (tile / cell carried when present). profile: the dataset profile
    whose junction_call thresholds the call uses (none = refusal)."""
    th = thresholds(profile)
    out = []
    for r in rows:
        try:
            c = call_cell(*(int(float(r[k])) for k in COUNTS), **th)
        except ValueError as e:
            raise ValueError(f"row {r.get('tile', '')}/{r.get('cell', '')}: non-numeric count ({e})") from None
        out.append(dict(tile=r.get("tile", ""), cell=r.get("cell", ""), **c))
    return out


def agreement(rows, calls):
    """Rows carrying call / hctype columns -> {column: (n agreeing, n)}."""
    res = {}
    for col in ("call", "hctype", "lineage"):
        if rows and col in rows[0]:
            got = [str(c[col]) if col != "call" else c[col] for c in calls]
            res[col] = (sum(r[col] == g for r, g in zip(rows, got)), len(rows))
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("call"); c.add_argument("--cells", required=True); c.add_argument("--out", required=True)
    profiles.add_cli_arg(c)
    a = ap.parse_args(argv)
    prof = profiles.load(a.profile)
    th = thresholds(prof)                          # refuse before reading the table
    for k in THRESHOLD_KEYS:
        print(f"GATE {MODULE}.{k}={th[k]!r} ({profiles.provenance_class(prof.provenance(MODULE, k))}; profile {prof.name})",
              file=sys.stderr)
    for k, v in gene_sets(prof).items():
        print(f"GENES {MODULE}.{k}: " + ("UNMEASURED: gene sets not declared in the profile; the count column's genes are "
                                         "unknown here" if profiles.is_unmeasured(v) else "+".join(v)), file=sys.stderr)
    rows = read(a.cells)
    calls = call_rows(rows, prof)
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["tile", "cell", "s118", "r_oc", "lineage", "call", "hctype"])
        for q in calls:
            w.writerow([q["tile"], q["cell"], repr(q["s118"]), repr(q["r_oc"]), q["lineage"], q["call"], q["hctype"]])
    n = {k: sum(q["call"] == k for q in calls) for k in (SEPT, OC, OC_LOW)}
    print(f"{len(calls)} cells: lineage {sum(q['lineage'] for q in calls)}, " + ", ".join(f"{k} {v}" for k, v in n.items())
          + f", hctype {sum(q['hctype'] for q in calls)} -> {a.out}")
    for col, (k, m) in agreement(rows, calls).items():
        print(f"agreement with the input's {col}: {k} / {m}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
