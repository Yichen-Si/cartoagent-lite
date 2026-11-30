#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (roi_annotate.py and conditional.py read the molecules with
#   punkst and no longer with pmpoint). Transform: author. The pmpoint command line is the one the earlier
#   cartoagent_lite/pmpoint.py built. See PROVENANCE.tsv.
"""Compare the per-ROI counts of today's reader with those of `pmpoint export`, for the same ROIs.

    python3 scripts/compare_roi_annotation.py --roi-geojson rois.geojson --dataset <catalog-name> \\
        --factor-model <model-id> --pmpoint /path/to/pmpoint [--punkst /path/to/punkst] [--out-dir DIR]

It reads the molecules around the ROIs twice: with pmpoint (github.com/seqscope/pmpoint, the program
cartoagent-lite used until 2026-11-30) and with `roi_annotate.export_molecules` (punkst, or Python where punkst
gives no labels). From each table it counts, per ROI: the molecules, the molecules per gene, the molecules per
factor (the factor composition) and the molecules per factor and gene (the conditional counts). It prints one
line per ROI with the largest difference of each, and for every molecule that is inside the ROI in one table only,
how far it lies from the ROI outline.

Why two tables can differ: pmpoint writes every y 0.0093 µm too far south, and punkst writes x and y rounded to
three decimals, so a molecule that close to an ROI outline can change side.

pmpoint is needed only here. Without it the script prints a line that starts with `not run:` and exits 0.
Exit 0: compared (or not run); 1: a difference that the outline does not explain (a molecule that changed side lies
further than --tolerance from the outline, or a count differs with no such molecule).
"""

import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import conditional as cond  # noqa: E402
from cartoagent_lite import roi_annotate as ra  # noqa: E402
from cartoagent_lite.catalogs import load_catalogs  # noqa: E402

TOLERANCE = 0.02     # µm: pmpoint's y offset (0.0093) plus the rounding of both tables


def pmpoint_table(pmpoint, dataset_cfg, boxes, out_path, zoom):
    """Run `pmpoint export` for the boxes -> out_path. Returns the path; SystemExit with one sentence on failure."""
    import json
    base = dataset_cfg.get("s3_base") or dataset_cfg.get("http_base")
    region = out_path + ".region.geojson"
    with open(region, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [[
                [x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]]}} for x0, y0, x1, y1 in boxes]}, fh)
    cmd = [pmpoint, "export", "--in", f"{base}/{ra.GENES_ALL_FILE}", "--polygon", region, "--zoom", str(zoom),
           "--out-tsv", out_path]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True)
    except OSError as e:
        raise SystemExit(f"error: pmpoint could not be started ({pmpoint}: {e}).")
    if r.returncode != 0:
        raise SystemExit(f"error: pmpoint failed (exit {r.returncode}): {(r.stderr or '').strip()[-300:]}")
    return out_path


def edge_distance(px, py, ring):
    """The distance of a point to the outline of a closed ring."""
    best = math.inf
    for (x0, y0), (x1, y1) in zip(ring[:-1], ring[1:]):
        dx, dy = x1 - x0, y1 - y0
        length = dx * dx + dy * dy
        t = 0.0 if length == 0 else max(0.0, min(1.0, ((px - x0) * dx + (py - y0) * dy) / length))
        best = min(best, math.hypot(px - (x0 + t * dx), py - (y0 + t * dy)))
    return best


def inside_molecules(table, rois, decode_id):
    """{ROI title: [(gene, label or None, edge distance)]} of the molecules inside each ROI (each ROI on its own)."""
    import gzip
    out = {r["title"]: [] for r in rois}
    boxes = []
    for r in rois:
        xs, ys = [p[0] for p in r["coords"]], [p[1] for p in r["coords"]]
        boxes.append((min(xs), max(xs), min(ys), max(ys)))
    opener = gzip.open if table.endswith(".gz") else open
    with opener(table, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header in ([], [""]):
            return out
        xi, yi, gi = ra.table_columns(header, table)
        ki = header.index(f"{decode_id}_K1")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            px, py = float(parts[xi]), float(parts[yi])
            for r, (x0, x1, y0, y1) in zip(rois, boxes):
                if px < x0 or px > x1 or py < y0 or py > y1 or not ra.point_in_polygon(px, py, r["coords"]):
                    continue
                k = None if parts[ki] in ra.NO_LABEL else int(parts[ki])
                out[r["title"]].append((parts[gi], k, edge_distance(px, py, r["coords"])))
    return out


def compare(old, new, tolerance=TOLERANCE):
    """Rows of the comparison, one dict per ROI, from two inside_molecules results."""
    rows = []
    for title in old:
        a, b = old[title], new[title]
        genes_a, genes_b = Counter(g for g, _, _ in a), Counter(g for g, _, _ in b)
        fac_a = Counter(k for _, k, _ in a if k is not None)
        fac_b = Counter(k for _, k, _ in b if k is not None)
        con_a = Counter((k, g) for g, k, _ in a if k is not None)
        con_b = Counter((k, g) for g, k, _ in b if k is not None)
        key_a, key_b = Counter((g, k) for g, k, _ in a), Counter((g, k) for g, k, _ in b)
        moved = []                                  # the edge distance of every molecule in one table only
        for which, only, mols in (("pmpoint", key_a - key_b, a), ("today", key_b - key_a, b)):
            for key, n in only.items():
                near = sorted(d for g, k, d in mols if (g, k) == key)[:n]
                moved += [(which, key[0], key[1], d) for d in near]

        def largest(x, y):
            return max((abs(x[k] - y[k]) for k in set(x) | set(y)), default=0)

        top_a = fac_a.most_common(1)[0][0] if fac_a else None
        top_b = fac_b.most_common(1)[0][0] if fac_b else None
        share = max((abs(fac_a[k] / max(sum(fac_a.values()), 1) - fac_b[k] / max(sum(fac_b.values()), 1))
                     for k in set(fac_a) | set(fac_b)), default=0.0)
        rows.append({"roi": title, "pmpoint": len(a), "today": len(b), "gene": largest(genes_a, genes_b),
                     "factor": largest(fac_a, fac_b), "conditional": largest(con_a, con_b),
                     "share": share, "same_top": top_a == top_b, "moved": moved,
                     "explained": all(d <= tolerance for _, _, _, d in moved)
                     and (bool(moved) or (genes_a == genes_b and con_a == con_b))})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description="Compare per-ROI counts of today's reader with pmpoint's.")
    ap.add_argument("--roi-geojson", required=True, help="GeoJSON FeatureCollection with ROI polygons")
    ap.add_argument("--dataset", required=True, help="Catalog name from the registry (see --catalogs)")
    ap.add_argument("--factor-model", required=True, help="Factor model id within the dataset")
    ap.add_argument("--catalogs", default=None, help="Path to catalogs.json")
    ap.add_argument("--pmpoint", default=None, metavar="PATH", help="the pmpoint program (default: pmpoint on PATH)")
    ap.add_argument("--punkst", default=None, metavar="PATH", help="the punkst program (as in roi_annotate.py)")
    ap.add_argument("--work", default="work", metavar="DIR", help="the working folder (as in roi_annotate.py)")
    ap.add_argument("--margin", type=float, default=cond.DEFAULT_MARGIN, help="µm read around each ROI")
    ap.add_argument("--out-dir", default=None, help="keep the two molecule tables here (default: deleted)")
    ap.add_argument("--tolerance", type=float, default=TOLERANCE,
                    help=f"µm from the outline within which a molecule may change side (default {TOLERANCE})")
    args = ap.parse_args(argv)

    pmpoint = args.pmpoint or shutil.which("pmpoint")
    if not pmpoint or not (os.path.isfile(pmpoint) and os.access(pmpoint, os.X_OK)):
        print("not run: the comparison with pmpoint (no pmpoint program was found; give --pmpoint PATH)")
        return 0
    catalogs = load_catalogs(args.catalogs)
    if args.dataset not in catalogs:
        ap.error(f"Dataset '{args.dataset}' not in registry. Available: {', '.join(sorted(catalogs))}")
    cfg = catalogs[args.dataset]
    if args.factor_model not in cfg["decode_ids"]:
        ap.error(f"Model '{args.factor_model}' not in dataset '{args.dataset}'.")
    decode_id = cfg["decode_ids"][args.factor_model]["decode_id"]
    rois = ra.load_roi_geojson(args.roi_geojson)
    boxes = ra.region_boxes(cond.roi_filter_geojson(rois, margin=args.margin))

    out_dir = args.out_dir or tempfile.mkdtemp(prefix="cartoagent_lite_compare_")
    os.makedirs(out_dir, exist_ok=True)
    try:
        old_table = pmpoint_table(pmpoint, cfg, boxes, os.path.join(out_dir, "molecules.pmpoint.tsv"), cfg["zoom"])
        new_table = os.path.join(out_dir, "molecules.today.tsv")
        try:
            how = ra.export_molecules(cfg, boxes, new_table, zoom=cfg["zoom"], decode_ids=[decode_id],
                                      punkst=args.punkst, work=args.work)
        except ra.ExportError as e:
            raise SystemExit(f"error: {e}")
        rows = compare(inside_molecules(old_table, rois, decode_id), inside_molecules(new_table, rois, decode_id),
                       args.tolerance)
    finally:
        if not args.out_dir:
            shutil.rmtree(out_dir, ignore_errors=True)

    print(f"today's reader: {how['reader']}; model {args.factor_model}; {len(rois)} ROI(s)")
    print("roi\tmolecules_pmpoint\tmolecules_today\tlargest_gene_count_difference\t"
          "largest_factor_count_difference\tlargest_conditional_count_difference\t"
          "largest_factor_share_difference\tsame_top_factor\tmolecules_in_one_table_only\t"
          "their_largest_distance_to_the_outline_um")
    bad = 0
    for r in rows:
        far = max((d for _, _, _, d in r["moved"]), default=0.0)
        print(f"{r['roi']}\t{r['pmpoint']}\t{r['today']}\t{r['gene']}\t{r['factor']}\t{r['conditional']}\t"
              f"{r['share']:.6f}\t{'yes' if r['same_top'] else 'no'}\t{len(r['moved'])}\t{far:.4f}")
        for which, gene, k, d in r["moved"]:
            print(f"  inside only in {which}'s table: {gene}, factor {k if k is not None else 'none'}, "
                  f"{d:.4f} µm from the outline")
        bad += not r["explained"]
    if bad:
        print(f"{bad} ROI(s) differ in a way the outline does not explain.")
        return 1
    print("Every difference is a molecule on the ROI outline.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
