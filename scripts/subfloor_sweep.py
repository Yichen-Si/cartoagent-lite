#!/usr/bin/env python3
"""Sub-floor domain sweep — find the domains a partition's size floor dropped.

Ported 2026-08-26 from earlier analysis code by the same author (not distributed).
Import record: PROVENANCE.tsv. Companion doc: docs/domain_partition.md, section
"After the partition: the sub-floor sweep (mandatory follow-up)".

Why this exists (the worked example that motivated it, pup Xenium 5K):
a domain-size floor does not merely blur labels — it can drop ENTIRE INSTANCES of
exactly the tissue a factor is anchored on. In the pup, 27% of hexagons were unassigned
(= domains under the 200-hexagon floor); ranking those sub-floor domains by per-factor
mass found (i) a chain of organized-lymphoid structures dominated by the anchored factor
F102 — one 166-hexagon domain, 79% pure, holding a fifth of the official lymphoid home's
F102 mass — and (ii) the kidney's nephrogenic rim, 92% pure for the intermediate-mesoderm
factor. Both were invisible to every class-based census and removal. One cheap job.

Inputs (all produced by the standard partition pipeline):
  --masks      npz with `cls` (per-hexagon class id, unassigned = -1) and `cnt`
               (per-hexagon molecule count), hexagon-file line order
  --hexdom     TSV x, y, domain_id per hexagon (same order); header row skipped
  --theta      projection results.tsv (row-per-hexagon topic proportions; the sweep
               streams it, columns 3.. = K topics)
  --factors    comma-separated factor indices to rank by (default: all, top-mass table
               per factor is emitted only for --factors)
  --floor      the domain-size floor the partition used (report-only; default: the
               declared profile's subfloor_sweep.floor -- generalizable-gates sweep,
               docs/profiles.md; with neither --floor nor --profile the run refuses)
  --profile    declared dataset profile (name under data/profiles/ or a path)
  --out        output prefix

Outputs:
  <out>_subfloor_domains.tsv   one row per sub-floor domain: n_hex, n_mol, dominant
                               factor + share, per-requested-factor mass
  <out>_summary.txt            top domains per requested factor + the dominant-factor
                               census of the whole unassigned territory
Rule-12 note: a domain's dominant factor is computed from per-hexagon top-factor mass —
good enough to NAME a candidate, not to certify it; candidates need their own follow-up
(marker counts, ROI overlap, neighbourhood census) before any claim.
"""
import argparse
import json  # noqa: F401  (kept for parity with the pipeline's io conventions)
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite import profiles  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--masks", required=True)
    ap.add_argument("--hexdom", required=True)
    ap.add_argument("--theta", required=True)
    ap.add_argument("--factors", default="")
    ap.add_argument("--floor", type=int, default=None)
    ap.add_argument("--out", required=True)
    profiles.add_cli_arg(ap)
    a = ap.parse_args(argv)
    if a.floor is None:   # read before any input (docs/profiles.md rule 3)
        a.floor = profiles.load(a.profile).get("subfloor_sweep", "floor")

    z = np.load(a.masks)
    cls = z["cls"].astype(np.int64)
    cnt = z["cnt"].astype(np.float64)
    hexdom = np.loadtxt(a.hexdom, skiprows=1)
    dom = hexdom[:, 2].astype(int)
    N = len(cls)
    assert len(dom) == N, f"hexdom rows {len(dom)} != mask rows {N}"
    una = cls == -1
    print(f"hexagons {N:,}; unassigned {int(una.sum()):,} ({una.mean():.3f})")

    want = [int(x) for x in a.factors.split(",") if x != ""]
    top_f = np.zeros(N, np.int32)
    top_m = np.zeros(N, np.float64)
    fmass = {k: np.zeros(N, np.float64) for k in want}
    K = None
    n_zero = 0  # all-zero theta rows: counted as factor 0 with zero mass
    with open(a.theta) as fh:
        fh.readline()
        for i, line in enumerate(fh):
            tp = line.split("\t", 3)
            th = np.fromstring(tp[3], sep="\t")
            if K is None:
                K = len(th)
            assert len(th) == K, f"row {i}: {len(th)} topics (first row had {K})"
            s = th.sum()
            if s <= 0:
                n_zero += 1
                continue
            th = th / s
            j = int(np.argmax(th))
            top_f[i] = j
            top_m[i] = th[j] * cnt[i]
            for k in want:
                fmass[k][i] = th[k] * cnt[i]
    assert i + 1 == N, f"theta rows {i + 1} != mask rows {N}"
    print(f"GATE zero-sum theta rows: {n_zero} of {N} hexagons carry no topic mass "
          "(counted as factor 0 with zero mass in the dominant-factor census)",
          file=sys.stderr)

    rows = np.flatnonzero(una)
    uniq, inv = np.unique(dom[rows], return_inverse=True)
    D = len(uniq)
    dm = np.zeros((D, K))
    np.add.at(dm, (inv, top_f[rows]), top_m[rows])
    d_hex = np.bincount(inv)
    d_mol = np.bincount(inv, weights=cnt[rows])
    d_top = dm.argmax(1)
    d_share = dm.max(1) / np.maximum(dm.sum(1), 1e-9)
    d_f = {k: np.bincount(inv, weights=fmass[k][rows]) for k in want}

    with open(f"{a.out}_subfloor_domains.tsv", "w") as fh:
        cols = "\t".join(f"f{k}_mass" for k in want)
        fh.write(f"domain\tn_hex\tn_mol\ttop_factor\ttop_share{chr(9) + cols if want else ''}\n")
        for r in np.argsort(d_hex)[::-1]:
            extra = "\t".join(f"{d_f[k][r]:.0f}" for k in want)
            fh.write(f"{uniq[r]}\t{d_hex[r]}\t{d_mol[r]:.0f}\tF{d_top[r]}\t"
                     f"{d_share[r]:.3f}{chr(9) + extra if want else ''}\n")

    with open(f"{a.out}_summary.txt", "w") as fh:
        def w(s):
            print(s)
            fh.write(s + "\n")
        w(f"sub-floor domains: {D:,} (floor was {a.floor} hexagons)")
        w("\ndominant factors across the unassigned territory (molecule-weighted):")
        fc = np.zeros(K)
        np.add.at(fc, top_f[rows], cnt[rows])
        for j in np.argsort(fc)[::-1][:15]:
            w(f"  F{j:<5} {fc[j]:>14,.0f}  ({fc[j] / fc.sum():.3f})")
        for k in want:
            w(f"\ntop sub-floor domains by F{k} mass "
              f"(unassigned F{k} total {fmass[k][rows].sum():,.0f}):")
            for r in np.argsort(d_f[k])[::-1][:10]:
                w(f"  dom {uniq[r]:>6}  {d_hex[r]:>4} hex  F{k} mass {d_f[k][r]:>10,.0f}"
                  f"  dominant F{d_top[r]} ({d_share[r]:.2f})")
    print(f"WROTE {a.out}_subfloor_domains.tsv / _summary.txt")


if __name__ == "__main__":
    main()
