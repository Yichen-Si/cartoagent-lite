#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A (domain partition, labeling loop).
#   Import date: 2026-08-11. Transform: author. Needs numpy (same optional-extra
#   policy as cartoagent_lite.domains). Design: docs/domain_partition.md — evidence =
#   factor composition in a chosen basis model + aliases + info.tsv top genes.
"""Per-class labeling evidence for a domain partition.

Joins a partition's per-hex assignments (from cartoagent_lite.domains) to a hexagon
factor table of the EVIDENCE basis model — which may be a different model than
the partition was computed on (e.g. partition on contiguous f48, describe in
the curated f192 vocabulary). The two hex layers of a catalog share the same
lattice; the join is nearest-centroid (KDTree) with a quarter-pitch tolerance and
aborts if >1% of assigned hexes land beyond it. (A rounded-string join is NOT
safe here: %.2f-formatted vs raw-float32 coordinates flip on .X5 half
boundaries, which a 13.35-pitch lattice hits constantly.)

Output TSV, one row per class: n_domains, n_hex, pct_of_classified_hex (share of
the hexes this partition classified, NOT of the dataset), top factors
(id:alias:mean-posterior) and the union of the top factors' leading
TopGene_pval genes — the batch-review table's raw material.

Usage:
  python3 scripts/class_evidence.py \
    --assignments partition_t18-f48_s10_m200_assignments.tsv.gz \
    --hex-tsv hex_t18-f192.tsv --info t18-f192-info.tsv \
    --alias t18-f192-alias.tsv --out class_evidence.tsv --profile pup_xenium5k

The join-coverage refusal floor and the table sizes (top factors, genes per
factor, how many factors contribute genes, gene cap) come from the declared
dataset profile, module class_evidence (generalizable-gates sweep,
docs/profiles.md); without a profile the run refuses before reading inputs.
"""

import argparse
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite.domains import load_hex_table, require_deps  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--assignments", required=True, help="*_assignments.tsv.gz from cartoagent_lite.domains")
    ap.add_argument("--hex-tsv", required=True, help="hex table of the evidence basis model")
    ap.add_argument("--info", required=True, help="{model}-info.tsv (TopGene_pval column)")
    ap.add_argument("--alias", required=True, help="{model}-alias.tsv (index, alias)")
    ap.add_argument("--allow-finer-vocabulary", action="store_true",
                    help="permit --info/--alias describing MORE factors than "
                         "--hex-tsv holds (normally a mismatched pair)")
    ap.add_argument("--top-factors", type=int, default=None,
                    help="default: the profile's class_evidence.top_factors")
    ap.add_argument("--genes-per-factor", type=int, default=None,
                    help="default: the profile's class_evidence.genes_per_factor")
    ap.add_argument("--out", required=True)
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)

    # profile values first, before any input is read (docs/profiles.md rule 3)
    prof = profiles.load(args.profile)
    CE = "class_evidence"
    if args.top_factors is None:
        args.top_factors = prof.get(CE, "top_factors")
    if args.genes_per_factor is None:
        args.genes_per_factor = prof.get(CE, "genes_per_factor")
    gene_factors = prof.get(CE, "gene_factors")
    max_genes = prof.get(CE, "max_genes")
    min_cov = prof.get(CE, "min_join_coverage")

    require_deps()
    import numpy as np

    alias = {}
    with open(args.alias) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            alias[int(row["index"])] = row["alias"]
    genes = {}
    with open(args.info) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            genes[int(row["Factor"])] = [g.strip() for g in row["TopGene_pval"].split(",")]

    from scipy.spatial import cKDTree
    from cartoagent_lite.domains import median_pitch

    xy, P, fids, _ = load_hex_table(args.hex_tsv)

    # --hex-tsv, --info and --alias must ALL be the evidence model's own files;
    # the partition's model never enters this check (the documented cross-model
    # use — partition on f48, describe in f192 — passes f192 for all three).
    # Both mismatch directions are fatal: too small a vocabulary leaves the
    # hex table's factors undescribed, and too large a one (f48 hex table +
    # f192 info/alias) labels every class with the WRONG factorization's names
    # — the ids collide, so every lookup silently reads the other model's row.
    def id_range(d):
        return f"{min(d)}..{max(d)} ({len(d)} ids)" if d else "empty"

    hex_ids = {int(f) for f in fids}
    no_alias = sorted(hex_ids - set(alias))
    no_info = sorted(hex_ids - set(genes))
    if no_alias or no_info:
        raise SystemExit(
            f"--hex-tsv factor ids {id_range(hex_ids)} are not all described by "
            f"--alias {id_range(alias)} / --info {id_range(genes)}: "
            f"{len(no_alias)} absent from alias {no_alias[:8]}, "
            f"{len(no_info)} absent from info {no_info[:8]} — pass the info/alias "
            "files of the hex table's own model (a finer model containing its ids "
            "additionally needs --allow-finer-vocabulary; the guard below refuses "
            "it otherwise).")

    info_ids = set(alias) | set(genes)
    if len(info_ids) > len(hex_ids) and not args.allow_finer_vocabulary:
        raise SystemExit(
            f"--alias/--info describe {id_range(info_ids)} but --hex-tsv holds only "
            f"{id_range(hex_ids)} — a coarse hex table with a finer model's "
            "vocabulary labels every class with the wrong factorization's names "
            "(f48 factor 7 is not f192 factor 7). Pass the evidence model's own "
            "hex table, or --allow-finer-vocabulary if the pair really is one model.")

    tree = cKDTree(xy)
    # Stays in code (generalizable-gates sweep): a quarter of the dataset's own
    # median lattice pitch is a geometric tolerance (well inside the half-pitch
    # at which a point becomes ambiguous between two lattice sites), data-internal.
    tol = median_pitch(xy, tree) / 4

    ax, ay, acls, adom = [], [], [], []
    with gzip.open(args.assignments, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            if row["class"] == "-":  # fragments
                continue
            ax.append(float(row["x"]))
            ay.append(float(row["y"]))
            acls.append(row["class"])
            adom.append(int(row["domain"]))
    pts = np.column_stack([ax, ay])
    dist, nn_row = tree.query(pts, k=1, workers=-1)
    ok = dist <= tol
    n_assigned, n_joined = len(pts), int(ok.sum())
    print(f"GATE class_evidence.min_join_coverage={min_cov} "
          f"({profiles.provenance_class(prof.provenance(CE, 'min_join_coverage'))}): "
          f"{n_assigned - n_joined} of {n_assigned} assigned hexes beyond {tol:.2f} "
          "are left out of the class profiles", file=sys.stderr)
    if n_assigned == 0 or n_joined / n_assigned < min_cov:
        raise SystemExit(
            f"lattice join covered {n_joined}/{n_assigned} assigned hexes "
            f"within {tol:.2f}um — evidence basis and partition are not on "
            "the same hex lattice?")

    cls_hex = {}      # class token -> [hex row indices in P]
    cls_domains = {}  # class token -> set of domain ids
    for j in np.where(ok)[0]:
        c = acls[j]
        cls_hex.setdefault(c, []).append(int(nn_row[j]))
        cls_domains.setdefault(c, set()).add(adom[j])

    total = sum(len(v) for v in cls_hex.values())  # classified hexes, not the dataset
    rows = []
    for c in sorted(cls_hex, key=lambda c: -len(cls_hex[c])):
        rows_c = np.array(cls_hex[c])
        prof = P[rows_c].mean(0)
        top = np.argsort(-prof)[: args.top_factors]
        tf = "|".join(
            f"{int(fids[i])}:{alias.get(int(fids[i]), '?')}:{prof[i]:.3f}" for i in top)
        gset, seen = [], set()
        for i in top[:gene_factors]:
            for g in genes.get(int(fids[i]), [])[: args.genes_per_factor]:
                if g not in seen:
                    seen.add(g)
                    gset.append(g)
        rows.append({
            "class": c,
            "n_domains": len(cls_domains[c]),
            "n_hex": len(rows_c),
            # denominator = hexes THIS partition classified (fragments excluded),
            # not the exported hex count: the column is a composition share.
            "pct_of_classified_hex": round(100 * len(rows_c) / total, 2),
            "top_factors": tf,
            "top_genes": ", ".join(gset[:max_genes]),
        })

    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"WROTE {args.out} ({len(rows)} classes, join {n_joined}/{n_assigned})")


if __name__ == "__main__":
    main()
