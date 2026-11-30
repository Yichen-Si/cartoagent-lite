#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Phase-2 (DESIGN.md §9 Phase-2 gate:
#   "K1/P1 parity on the fixture set"). Import date: 2026-08-10. Transform: author.
#   Ground truth = browser-extracted Compare>Conditional grids, the original capture files (not distributed),
#   captured 2026-08 by a batch browser script via MUI apiRef.
#   2026-11-30: the molecules are read with punkst (cartoagent_lite.roi_annotate), no longer with pmpoint; the
#   numbers of docs/conditional_parity.md were made with pmpoint's table.
"""Parity study: headless Conditional reconstruction vs browser-extracted grids.

Compares `cartoagent_lite.conditional` against real CartoScope numbers, per
(ROI, factor) group and per gene, and scores two candidate attribution rules:

  argmax    count of transcripts in the ROI whose {decode}_K1 == factor
  posterior sum of {decode}_P1 over those same transcripts

The capture folder is not hardcoded: pass `--capture-dir` (or set
CARTOAGENT_LITE_CAPTURE_DIR). Extracts and the kept molecule table land under
`--out-dir` (default `local/parity`, gitignored).

Run (see docs/conditional_parity.md for the pinned invocation):

  python3 scripts/parity_conditional.py \\
      --capture-dir <capture-dir> \\
      --dataset <catalog> --factor-model <model-id>
"""

import argparse
import csv
import glob
import gzip
import hashlib
import json
import math
import os
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import conditional as cond  # noqa: E402
from cartoagent_lite.catalogs import load_catalogs  # noqa: E402
from cartoagent_lite.roi_annotate import NO_LABEL, point_in_polygon, table_columns  # noqa: E402

CAPTURE_ENV = "CARTOAGENT_LITE_CAPTURE_DIR"

# Where the browser extracts and the ROI geometry live inside the capture folder.
BROWSER_TSV_GLOBS = (
    "data/archive_cartoscope_extraction/conditional_tsv/batch_conditional_*.tsv",
    "data/batch_conditional_*.tsv",
)
ROI_GEOJSON_REL = "data/roi_geometries_combined_all.geojson"

# The two header variants the batch extractions emitted.
ROI_COL = "roi"
FACTOR_COLS = ("factor_id", "factor")
COUNT_COLS = ("roi1Count", "count")

# Group sizes at or above this that repeat across many groups mean the extraction
# ran with a `.slice(0, N)` cap (SKILL.md Phase 5 Step 2) — a capped group can only
# be compared over the genes the browser actually reported.
CAP_CANDIDATES = (15, 20)


# ── browser ground truth ─────────────────────────────────────────────────────

def _pick(cols, candidates, path):
    for c in candidates:
        if c in cols:
            return c
    raise SystemExit(f"{path}: no column among {candidates}; header = {cols}")


def load_browser_tsv(path):
    """-> {(roi, factor_id): {gene: count}} plus the detected top-N cap (or None)."""
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        cols = reader.fieldnames or []
        fcol = _pick(cols, FACTOR_COLS, path)
        ccol = _pick(cols, COUNT_COLS, path)
        if ROI_COL not in cols:
            raise SystemExit(f"{path}: no '{ROI_COL}' column; header = {cols}")
        groups = {}
        for row in reader:
            key = (row[ROI_COL], int(row[fcol]))
            groups.setdefault(key, {})[row["gene"]] = int(row[ccol])

    sizes = [len(g) for g in groups.values()]
    cap = None
    for c in CAP_CANDIDATES:
        # A cap shows up as a hard ceiling that many groups sit exactly on.
        if sizes and max(sizes) == c and sizes.count(c) >= 3:
            cap = c
            break
    return groups, cap


def load_all_browser(capture_dir):
    files = []
    for pattern in BROWSER_TSV_GLOBS:
        files.extend(sorted(glob.glob(os.path.join(capture_dir, pattern))))
    if not files:
        raise SystemExit(
            f"No browser Conditional TSVs under {capture_dir} "
            f"(looked for: {', '.join(BROWSER_TSV_GLOBS)})"
        )
    out = []
    for path in files:
        groups, cap = load_browser_tsv(path)
        out.append({"path": path, "groups": groups, "cap": cap})
    return out


# ── case selection ───────────────────────────────────────────────────────────

def select_rois(browser_files, known_titles, per_file):
    """Deterministic: the first `per_file` ROIs (sorted) of each file that have geometry.

    Deliberately not hand-picked — every (ROI, factor) group those ROIs carry is
    compared, which spans the high-count / low-count range on its own (a
    single-cell ROI's dominant factor has hundreds of transcripts, its tail
    factors have one or two).
    """
    selected = []
    for bf in browser_files:
        rois = sorted({roi for roi, _ in bf["groups"]})
        usable = [r for r in rois if r in known_titles]
        skipped = [r for r in rois if r not in known_titles]
        bf["skipped_no_geometry"] = skipped
        bf["selected"] = usable[:per_file]
        selected.extend(bf["selected"])
    return selected


# ── comparison ───────────────────────────────────────────────────────────────

def compare_group(browser_genes, recon_genes):
    """Per-(ROI,factor) metrics.

    The primary comparison is over the genes the **browser reported** — that set
    is well defined whether or not the extraction was capped (`.slice(0, N)`, see
    CAP_CANDIDATES; the cap is per extraction batch AND per group, so it cannot be
    assumed away at file level). Genes only the reconstruction has are reported
    separately as `n_recon_only`: for a capped/truncated group they are expected
    (the browser kept its top N); for an uncapped group they are a real gap.

    Verdicts:
      exact            every browser-reported count reproduced, no recon-only genes
      exact_truncated  every browser-reported count reproduced, recon has more genes
      mismatch         at least one browser-reported count disagrees
    """
    reported = set(browser_genes)
    recon_only = sorted(set(recon_genes) - reported)
    diffs = [(g, browser_genes[g], recon_genes.get(g, 0)) for g in sorted(reported)]
    mismatches = [d for d in diffs if d[1] != d[2]]

    b_sum = sum(browser_genes.values())
    r_sum = sum(recon_genes.get(g, 0) for g in reported)
    rel = abs(r_sum - b_sum) / b_sum if b_sum else (0.0 if r_sum == 0 else float("inf"))

    if mismatches:
        verdict = "mismatch"
    elif recon_only:
        verdict = "exact_truncated"
    else:
        verdict = "exact"

    # For a truncated group, the browser's rows should be the TOP n by count —
    # i.e. no dropped gene outranks a kept one. If that fails, the browser lost
    # rows at random (a partially populated grid), not to a top-N slice.
    if recon_only and reported:
        top_n_consistent = (
            min(recon_genes.get(g, 0) for g in reported)
            >= max(recon_genes[g] for g in recon_only)
        )
    else:
        top_n_consistent = ""

    return {
        "top_n_consistent": top_n_consistent,
        "n_genes_browser": len(reported),
        "n_genes_recon": len(recon_genes),
        "n_genes_compared": len(reported),
        "n_genes_equal": len(reported) - len(mismatches),
        "n_recon_only": len(recon_only),
        "n_browser_zero_rows": sum(1 for v in browser_genes.values() if v == 0),
        "browser_sum": b_sum,
        "recon_sum": r_sum,
        "max_abs_diff": max((abs(d[1] - d[2]) for d in mismatches), default=0),
        "rel_diff_sum": rel,
        "verdict": verdict,
        "mismatches": mismatches,
    }


def load_transcripts(path, decode_id):
    """Export -> [(x, y, gene, factor_id)] (small: the parity ROIs are single cells)."""
    opener = gzip.open if path.endswith(".gz") else open
    out = []
    with opener(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        xi, yi, gi = table_columns(header, path)
        ki = header.index(f"{decode_id}_K1")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[ki] in NO_LABEL:
                continue
            out.append((float(p[xi]), float(p[yi]), p[gi], int(p[ki])))
    return out


def _dist_to_ring(px, py, ring):
    best = float("inf")
    for i in range(len(ring) - 1):
        x1, y1 = ring[i]
        x2, y2 = ring[i + 1]
        dx, dy = x2 - x1, y2 - y1
        seg = dx * dx + dy * dy
        t = 0.0 if seg == 0 else max(0.0, min(1.0, ((px - x1) * dx + (py - y1) * dy) / seg))
        best = min(best, math.hypot(px - (x1 + t * dx), py - (y1 + t * dy)))
    return best


def explain_mismatch(roi, factor_id, gene, browser_n, recon_n, transcripts):
    """Distance from the ROI boundary of the transcripts that flipped the count.

    If the browser counted MORE, the extra transcripts are ones our ray casting
    put outside — report the closest such transcript. If it counted FEWER, the
    culprits are the ones we put inside. A distance of ~0 means the disagreement
    is a boundary-convention difference, not a different attribution rule.
    """
    ring = roi["coords"]
    cand = [
        (_dist_to_ring(x, y, ring), point_in_polygon(x, y, ring), x, y)
        for x, y, g, fid in transcripts
        if g == gene and fid == factor_id
    ]
    want_inside = browser_n < recon_n  # we over-counted -> blame an inside point
    side = [c for c in cand if c[1] is want_inside]
    if not side:
        return float("nan"), 0
    side.sort()
    return side[0][0], len(side)


def posterior_error(browser_genes, post_genes):
    """How badly the P1-weighted rule reproduces the same browser numbers."""
    genes = set(browser_genes) | set(post_genes)
    if not genes:
        return 0.0, 0
    diffs = [abs(browser_genes.get(g, 0) - post_genes.get(g, 0.0)) for g in genes]
    equal = sum(1 for g in genes
                if abs(browser_genes.get(g, 0) - post_genes.get(g, 0.0)) < 1e-9)
    return max(diffs), equal


# ── main ─────────────────────────────────────────────────────────────────────

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--capture-dir", default=os.environ.get(CAPTURE_ENV),
                        help=f"Folder holding the original capture files (not distributed): the browser "
                             f"Compare>Conditional extracts and the ROI GeoJSON (default: ${CAPTURE_ENV})")
    parser.add_argument("--dataset", required=True, help="Catalog name from the registry")
    parser.add_argument("--factor-model", required=True, help="Factor model id")
    parser.add_argument("--out-dir", default=os.path.join(REPO_ROOT, "local", "parity"),
                        help="Output dir for the cache + results (gitignored)")
    parser.add_argument("--rois-per-file", type=int, default=6,
                        help="ROIs taken from each browser TSV (default: 6)")
    parser.add_argument("--roi", nargs="+", default=None,
                        help="Explicit ROI titles instead of the deterministic pick")
    parser.add_argument("--catalogs", default=None)
    parser.add_argument("--punkst", default=None, metavar="PATH", help="the punkst program (as in conditional.py)")
    parser.add_argument("--work", default="work", metavar="DIR", help="the working folder (as in conditional.py)")
    parser.add_argument("--pmpoint-bin", default=None, help="no longer used and ignored")
    parser.add_argument("--zoom", type=int, default=None)
    parser.add_argument("--refresh", action="store_true",
                        help="Ignore the kept molecule table and read it again")
    args = parser.parse_args(argv)

    if not args.capture_dir:
        parser.error(f"--capture-dir is required (or set {CAPTURE_ENV})")
    capture_dir = os.path.expanduser(args.capture_dir)
    os.makedirs(args.out_dir, exist_ok=True)

    catalogs = load_catalogs(args.catalogs)
    if args.dataset not in catalogs:
        parser.error(f"Dataset '{args.dataset}' not in registry: {sorted(catalogs)}")
    dataset_cfg = catalogs[args.dataset]
    if args.factor_model not in dataset_cfg["decode_ids"]:
        parser.error(f"Model '{args.factor_model}' not in '{args.dataset}': "
                     f"{list(dataset_cfg['decode_ids'])}")
    decode_id = dataset_cfg["decode_ids"][args.factor_model]["decode_id"]

    # 1. Browser ground truth
    browser_files = load_all_browser(capture_dir)
    print(f"Browser extracts: {len(browser_files)} file(s)", file=sys.stderr)
    for bf in browser_files:
        print(f"  {os.path.basename(bf['path'])}: {len(bf['groups'])} (ROI,factor) "
              f"groups, top-N cap = {bf['cap']}", file=sys.stderr)

    # 2. ROI geometry -> a subset GeoJSON for the selected ROIs
    geo_path = os.path.join(capture_dir, ROI_GEOJSON_REL)
    if not os.path.exists(geo_path):
        raise SystemExit(f"ROI geometry not found: {geo_path}")
    with open(geo_path) as f:
        geo = json.load(f)
    by_title = {}
    for feat in geo["features"]:
        title = feat.get("properties", {}).get("title")
        if title:
            by_title[title] = feat

    if args.roi:
        selected = list(args.roi)
        for bf in browser_files:
            bf["selected"] = [r for r in selected if any(k[0] == r for k in bf["groups"])]
            bf["skipped_no_geometry"] = []
        missing = [r for r in selected if r not in by_title]
        if missing:
            raise SystemExit(f"No geometry for: {', '.join(missing)}")
    else:
        selected = select_rois(browser_files, set(by_title), args.rois_per_file)
    if not selected:
        raise SystemExit("No ROIs selected")
    print(f"Selected {len(selected)} ROIs: {', '.join(selected)}", file=sys.stderr)

    subset_path = os.path.join(args.out_dir, "parity_rois.geojson")
    with open(subset_path, "w") as f:
        json.dump({"type": "FeatureCollection",
                   "features": [by_title[r] for r in selected]}, f)

    # 3. Reconstruction (all factors — the browser's factor list is not a filter)
    # The cache key must identify the GEOMETRY the export was taken for, not just
    # how many ROIs there were: a different ROI set of the same size would collide
    # on the old name and silently compare new geometry against unrelated cached
    # transcripts. Key on the selected titles, the written geometry, and the zoom
    # (which changes what is read).
    with open(subset_path, "rb") as _sf:
        _geom_digest = hashlib.sha256(_sf.read()).hexdigest()[:16]
    _cache_key = hashlib.sha256(
        ("|".join(selected) + f"|zoom={args.zoom}|geom={_geom_digest}").encode()
    ).hexdigest()[:16]
    cache = os.path.join(
        args.out_dir,
        f"transcripts_{args.dataset}_{len(selected)}roi_{_cache_key}.tsv.gz",
    )
    if args.refresh and os.path.exists(cache):
        os.unlink(cache)
    counts, posteriors, stats, rois = cond.reconstruct(
        subset_path, dataset_cfg, decode_id, factor_ids=None, zoom=args.zoom,
        transcript_cache=cache, punkst=args.punkst, work=args.work,
    )
    print(f"molecule table: {stats['n_rows']} transcripts, {stats['n_in_roi']} inside "
          f"{len(rois)} ROIs, {stats['n_unassigned']} unassigned", file=sys.stderr)

    # 4. Compare, group by group
    transcripts = load_transcripts(cache, decode_id)
    roi_by_title = {r["title"]: r for r in rois}
    results = []
    for bf in browser_files:
        for roi in bf["selected"]:
            for (r, fid), genes in sorted(bf["groups"].items()):
                if r != roi:
                    continue
                recon = counts.get(roi, {}).get(fid, {})
                m = compare_group(genes, recon)
                p_max, p_eq = posterior_error(genes, posteriors.get(roi, {}).get(fid, {}))
                explained = []
                for gene, b, rc in m["mismatches"]:
                    dist, n_cand = explain_mismatch(
                        roi_by_title[roi], fid, gene, b, rc, transcripts,
                    )
                    explained.append((gene, b, rc, dist, n_cand))
                m.update({
                    "file": os.path.basename(bf["path"]),
                    "file_cap": bf["cap"],
                    "roi": roi,
                    "factor_id": fid,
                    "posterior_max_abs_diff": p_max,
                    "posterior_n_genes_equal": p_eq,
                    "explained": explained,
                    "max_boundary_dist": max(
                        (e[3] for e in explained if e[3] == e[3]), default=0.0,
                    ),
                })
                results.append(m)

    # 5. Empty case: factors the browser never listed for these ROIs
    listed = {}
    for bf in browser_files:
        for (r, fid) in bf["groups"]:
            listed.setdefault(r, set()).add(fid)
    empty_rows = []
    for roi in selected:
        recon_f = {f: sum(g.values()) for f, g in counts.get(roi, {}).items() if g}
        never_listed = sorted(set(recon_f) - listed.get(roi, set()))
        min_listed = min((recon_f.get(f, 0) for f in listed.get(roi, set())), default=0)
        max_unlisted = max((recon_f[f] for f in never_listed), default=0)
        # A factor id the reconstruction attributes nothing to -> empty grid.
        zero_factor = next(
            (f for f in range(dataset_cfg["decode_ids"][args.factor_model]["n_factors"])
             if f not in recon_f), None,
        )
        empty_rows.append({
            "roi": roi,
            "n_factors_recon": len(recon_f),
            "n_factors_browser": len(listed.get(roi, set())),
            "min_recon_total_among_browser_listed": min_listed,
            "max_recon_total_among_never_listed": max_unlisted,
            "example_zero_factor": zero_factor,
        })

    # Verify the empty path end-to-end through attribute_conditional's factor filter.
    empty_probe = []
    for row in empty_rows:
        if row["example_zero_factor"] is None:
            continue
        sub, _, _ = cond.attribute_conditional(
            cache, [r for r in rois if r["title"] == row["roi"]], decode_id,
            factor_ids=[row["example_zero_factor"]],
        )
        got = sub[row["roi"]][row["example_zero_factor"]]
        empty_probe.append((row["roi"], row["example_zero_factor"], got))

    # 6. Write results
    res_path = os.path.join(args.out_dir, "parity_results.tsv")
    fields = ["file", "file_cap", "roi", "factor_id", "verdict", "n_genes_browser",
              "n_genes_recon", "n_genes_compared", "n_genes_equal", "n_recon_only",
              "top_n_consistent", "n_browser_zero_rows", "browser_sum", "recon_sum",
              "max_abs_diff", "rel_diff_sum", "max_boundary_dist",
              "posterior_max_abs_diff", "posterior_n_genes_equal"]
    with open(res_path, "w") as f:
        f.write("\t".join(fields) + "\n")
        for m in results:
            f.write("\t".join(str(m[k]) for k in fields) + "\n")

    mm_path = os.path.join(args.out_dir, "parity_mismatches.tsv")
    with open(mm_path, "w") as f:
        f.write("file\troi\tfactor_id\tgene\tbrowser\trecon\t"
                "boundary_dist_of_flipped_transcript\tn_candidates\n")
        for m in results:
            for gene, b, r, dist, n_cand in m["explained"]:
                f.write(f"{m['file']}\t{m['roi']}\t{m['factor_id']}\t{gene}\t{b}\t{r}\t"
                        f"{dist:.6f}\t{n_cand}\n")

    empty_path = os.path.join(args.out_dir, "parity_empty_case.tsv")
    with open(empty_path, "w") as f:
        cols = list(empty_rows[0].keys())
        f.write("\t".join(cols) + "\n")
        for row in empty_rows:
            f.write("\t".join(str(row[c]) for c in cols) + "\n")

    # 7. Summary
    n = len(results)
    by_verdict = {}
    for m in results:
        by_verdict[m["verdict"]] = by_verdict.get(m["verdict"], 0) + 1
    genes_cmp = sum(m["n_genes_compared"] for m in results)
    genes_eq = sum(m["n_genes_equal"] for m in results)
    worst = max((m["max_abs_diff"] for m in results), default=0)
    post_eq = sum(m["posterior_n_genes_equal"] for m in results)
    zero_rows = sum(m["n_browser_zero_rows"] for m in results)
    flips = [e for m in results for e in m["explained"]]
    zero_rows_wrong = sum(1 for e in flips if e[1] == 0)
    pct = (lambda k, t: f"{100.0 * k / t:.3f}%" if t else "n/a")

    print("\n=== PARITY SUMMARY ===")
    print(f"ROIs                          : {len(selected)}")
    print(f"(ROI,factor) groups compared  : {n}")
    for v in sorted(by_verdict):
        print(f"  {v:28s}: {by_verdict[v]}")
    print(f"browser-reported gene rows    : {genes_cmp}")
    print(f"  reproduced exactly          : {genes_eq} ({pct(genes_eq, genes_cmp)})")
    print(f"  browser-reported zeros      : {zero_rows} "
          f"(genes present only in the reference ROI), "
          f"{zero_rows - zero_rows_wrong} reproduced as 0")
    print(f"max abs diff (argmax rule)    : {worst}")
    # Score top-N consistency over EVERY group that has recon-only genes, not only
    # the ones whose counts otherwise matched. A `mismatch` group with dropped genes
    # is precisely where a half-populated grid would hide, so scoring
    # `verdict == "exact_truncated"` excludes the evidence it is meant to weigh.
    trunc = [m for m in results if m["n_recon_only"] > 0]
    trunc_mm = sum(1 for m in trunc if m["verdict"] == "mismatch")
    print(f"recon-only genes (browser cap): "
          f"{sum(m['n_recon_only'] for m in results)} across {len(trunc)} "
          f"group(s) with recon-only genes ({trunc_mm} of them also mismatch); "
          f"browser rows are a valid top-N in "
          f"{sum(1 for m in trunc if m['top_n_consistent'] is True)}/{len(trunc)}")
    print(f"\ndisagreeing gene rows         : {len(flips)}")
    for gene, b, r, dist, n_cand in sorted(flips, key=lambda e: -abs(e[1] - e[2]))[:10]:
        print(f"  {gene:10s} browser={b} recon={r}  "
              f"flipped transcript is {dist:.4f} from the ROI boundary")
    if flips:
        print(f"  max boundary distance over all disagreements: "
              f"{max(e[3] for e in flips if e[3] == e[3]):.4f}")
    print(f"\nP1-weighted (posterior) rule  :")
    print(f"  gene rows equal             : {post_eq} ({pct(post_eq, genes_cmp)})")
    print(f"  max abs diff                : "
          f"{max((m['posterior_max_abs_diff'] for m in results), default=0):.3f}")
    n_factors = dataset_cfg["decode_ids"][args.factor_model]["n_factors"]
    full = [r for r in empty_rows if r["max_recon_total_among_never_listed"] == 0]
    empties = sum(n_factors - r["n_factors_recon"] for r in full)
    print(f"\nempty case:")
    print(f"  ROIs whose browser factor list == recon's non-empty factor set: "
          f"{len(full)}/{len(empty_rows)}")
    print(f"    -> {empties} factor-level empty results agreeing "
          f"({n_factors} factors x those ROIs, minus the non-empty ones)")
    print(f"  ROIs where the browser queried only part of the factor list: "
          f"{len(empty_rows) - len(full)} "
          f"({', '.join(r['roi'] for r in empty_rows if r not in full) or 'none'})")
    print(f"  probes through the factor filter (requested factor, nothing attributed):")
    for roi, fid, got in empty_probe[:5]:
        print(f"    {roi} factor {fid}: {got!r}")
    print(f"\nresults : {res_path}")
    print(f"mismatch: {mm_path}")
    print(f"empty   : {empty_path}")


if __name__ == "__main__":
    main()
