# Provenance: cartoagent-lite Phase-2 (DESIGN.md §2 "Compare>Conditional is reconstructible
#   headlessly" + §9 Phase-2 gate). Import date: 2026-08-10. Transform: author.
#   No counterpart in earlier analysis code by the same author (not distributed): the original analysis obtained this
#   data only by driving the browser (Compare > Conditional, as in the cartoscope-annotate-roi
#   skill). The reconstruction rule
#   was validated against that browser output — see docs/conditional_parity.md.
#   Reuses cartoagent_lite.roi_annotate helpers (load_roi_geojson, point_in_polygon,
#   export_molecules) rather than re-implementing them.
#   2026-11-30: the molecules are read with punkst (roi_annotate.export_molecules); pmpoint is no longer called.
"""Headless reconstruction of CartoScope's Compare > Conditional grid.

CartoScope's Conditional view answers: *within ROI1, which genes does factor F
account for, and how many transcripts each?* It is computed in-browser from the
pmtiles data, so it has no server API — but the inputs are all present in the
molecule table of genes_all.pmtiles (read with punkst, `roi_annotate.export_molecules`):
every transcript row carries, per decode layer, the top-1
factor id (`{decode_id}_K1`) and its posterior (`{decode_id}_P1`).

Reconstruction rule (validated, see docs/conditional_parity.md):

    conditional_count(roi, factor, gene)
        = number of transcripts of `gene` inside `roi` whose `_K1` == `factor`

i.e. a hard argmax attribution, NOT a posterior-weighted split. The posterior sum
over the same transcripts is computed alongside so callers (and the parity study)
can see both.

Differences from `cartoagent_lite.roi_annotate.assign_transcripts_to_rois`, deliberate:

  * ROI membership is evaluated **independently per ROI** (no first-match `break`).
    The browser computes each ROI's grid on its own, so a transcript inside two
    overlapping ROIs is counted by both. `roi_annotate.assign_transcripts_to_rois`
    stops at the first containing ROI, which is right for a partition of cells
    but would under-count an overlapping ROI here.
  * The region that is read is one small bbox **per ROI** (see
    `roi_filter_geojson`), not one bbox around all of them — Conditional cases are
    usually a handful of scattered single-cell ROIs, and one enclosing bbox would
    export the whole tissue between them.

Usage:
  python3 cartoagent_lite/conditional.py \\
    --roi-geojson rois.geojson \\
    --dataset <catalog-name> \\
    --factor-model <model-id> \\
    --factor 44 113 \\
    --output conditional.tsv
"""

import argparse
import gzip
import hashlib
import json
import os
import sys
import tempfile
from collections import Counter, defaultdict

if __package__ in (None, ""):  # direct script invocation: put repo root on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite.catalogs import load_catalogs
from cartoagent_lite.roi_annotate import (
    NO_LABEL,
    ExportError,
    export_molecules,
    load_roi_geojson,
    point_in_polygon,
    region_boxes,
    table_columns,
)

# Margin (dataset coordinate units — 1 unit = 1 µm for the registry's catalogs)
# added around each ROI bbox before the molecules of that box are read. The reader
# does its own filtering; reading a slightly larger box than the ROI keeps
# ROI membership decided by *this* module's ray casting instead of the reader's
# boundary convention.
# Not a dataset gate (generalizable-gates sweep 2026-10-27, docs/profiles.md): the margin only pads the export box past the
# ROI, so it removes no in-ROI transcript; membership is decided afterwards by this module's ray casting. On a dataset whose
# coordinate unit is not 1 um (MOSTA: 0.5 um) it is 2 units = 1 um of padding, still past the boundary. Stays in code.
DEFAULT_MARGIN = 2.0


# ── the region that is read ──────────────────────────────────────────────────

def roi_filter_geojson(rois, margin=DEFAULT_MARGIN):
    """One bbox Feature per ROI — the smallest geometry that still covers them all.

    The reader takes the union of the boxes, so N scattered
    single-cell ROIs cost N tiny boxes instead of one tissue-spanning bbox.
    """
    if not rois:
        raise ValueError("roi_filter_geojson: no ROIs")
    features = []
    for roi in rois:
        xs = [p[0] for p in roi["coords"]]
        ys = [p[1] for p in roi["coords"]]
        x0, x1 = min(xs) - margin, max(xs) + margin
        y0, y1 = min(ys) - margin, max(ys) + margin
        features.append({
            "type": "Feature",
            "properties": {"name": roi["title"]},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[
                    [x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0],
                ]],
            },
        })
    return {"type": "FeatureCollection", "features": features}


# ── core attribution ─────────────────────────────────────────────────────────

def attribute_conditional(transcript_tsv, rois, decode_id, factor_ids=None):
    """Per-ROI, per-factor, per-gene transcript attribution from a molecule table.

    Parameters
    ----------
    transcript_tsv : str
        The molecule table of `roi_annotate.export_molecules` (plain or .gz). Needs x, y, gene
        (also read as `#x`, `X`, `Y`) and the `{decode_id}_K1` / `{decode_id}_P1` columns.
        A molecule has no label when its K1 is empty, `-1` or `NA`. An empty file is no molecule.
    rois : list
        ROI dicts from `cartoagent_lite.roi_annotate.load_roi_geojson`.
    decode_id : str
        Decode layer id, e.g. the `decode_id` of a registry factor model.
    factor_ids : iterable of int or None
        Restrict to these factors. A requested factor with no attributed
        transcripts is still present in the result, mapped to an empty dict —
        that is the reconstruction of an empty Conditional grid, and it is
        distinguishable from "factor never requested". None = every factor seen.

    Returns
    -------
    (counts, posteriors, stats)
        counts     : {roi_title: {factor_id: {gene: int}}}   argmax attribution
        posteriors : {roi_title: {factor_id: {gene: float}}} summed `_P1` over the
                     same transcripts (the posterior-weighted variant)
        stats      : {"n_rows", "n_in_roi", "n_unassigned"} — `n_unassigned`
                     counts in-ROI transcripts whose K1/P1 was NA.
    """
    wanted = None if factor_ids is None else set(int(f) for f in factor_ids)

    counts = {roi["title"]: defaultdict(Counter) for roi in rois}
    posteriors = {roi["title"]: defaultdict(lambda: defaultdict(float)) for roi in rois}
    if wanted is not None:  # pre-seed so an empty grid is an explicit empty result
        for roi in rois:
            for fid in wanted:
                counts[roi["title"]][fid]
                posteriors[roi["title"]][fid]

    # Per-ROI bbox prefilter: ray casting is the expensive step, a bbox reject is not.
    boxes = []
    for roi in rois:
        xs = [p[0] for p in roi["coords"]]
        ys = [p[1] for p in roi["coords"]]
        boxes.append((min(xs), max(xs), min(ys), max(ys)))

    n_rows = n_in_roi = n_unassigned = 0
    opener = gzip.open if transcript_tsv.endswith(".gz") else open
    with opener(transcript_tsv, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        k1_col, p1_col = f"{decode_id}_K1", f"{decode_id}_P1"
        if header in ([], [""]):          # no molecule in the region: an empty table
            x_idx = y_idx = gene_idx = k1_idx = p1_idx = 0
        else:
            x_idx, y_idx, gene_idx = table_columns(header, f"transcript export {transcript_tsv}")
            for col in (k1_col, p1_col):
                if col not in header:
                    present = [c for c in header if c.endswith("_K1")]
                    raise ValueError(
                        f"transcript export {transcript_tsv} has no column '{col}'. "
                        f"Decode layers present: {sorted(present) or 'none'}"
                    )
            k1_idx, p1_idx = header.index(k1_col), header.index(p1_col)

        for line in f:
            n_rows += 1
            parts = line.rstrip("\n").split("\t")
            px, py = float(parts[x_idx]), float(parts[y_idx])
            hit = False
            for i, roi in enumerate(rois):
                x0, x1, y0, y1 = boxes[i]
                if px < x0 or px > x1 or py < y0 or py > y1:
                    continue
                if not point_in_polygon(px, py, roi["coords"]):
                    continue
                # Independent membership: no break — overlapping ROIs both count.
                hit = True
                k1_val, p1_val = parts[k1_idx], parts[p1_idx]
                if k1_val in NO_LABEL or p1_val in ("", "NA"):
                    continue
                fid = int(k1_val)
                if wanted is not None and fid not in wanted:
                    continue
                title = roi["title"]
                counts[title][fid][parts[gene_idx]] += 1
                posteriors[title][fid][parts[gene_idx]] += float(p1_val)
            if hit:
                n_in_roi += 1
                if parts[k1_idx] in NO_LABEL or parts[p1_idx] in ("", "NA"):
                    n_unassigned += 1

    plain_counts = {r: {f: dict(g) for f, g in fs.items()} for r, fs in counts.items()}
    plain_post = {r: {f: dict(g) for f, g in fs.items()} for r, fs in posteriors.items()}
    stats = {"n_rows": n_rows, "n_in_roi": n_in_roi, "n_unassigned": n_unassigned}
    return plain_counts, plain_post, stats


def conditional_rows(counts, posteriors, min_count=1):
    """Flatten attribution dicts into sorted output rows.

    Yields (roi, factor_id, gene, count, posterior_sum), ordered by ROI, factor,
    then count descending / gene ascending — the browser grid's default order.
    `min_count=0` keeps the (roi, factor) pairs that attributed nothing, as a
    single row with gene "" so an empty grid is visible in the output file.
    """
    for roi in sorted(counts):
        for fid in sorted(counts[roi]):
            genes = counts[roi][fid]
            post = posteriors.get(roi, {}).get(fid, {})
            if not genes:
                if min_count <= 0:
                    yield (roi, fid, "", 0, 0.0)
                continue
            for gene, cnt in sorted(genes.items(), key=lambda kv: (-kv[1], kv[0])):
                if cnt < min_count:
                    continue
                yield (roi, fid, gene, cnt, post.get(gene, 0.0))


def write_conditional_tsv(path, rows):
    """Write the parity-comparable TSV: roi, factor_id, gene, count, posterior_sum.

    `count` is the argmax attribution — the column that reproduces the browser's
    `roi1Count`. `posterior_sum` is the P1-weighted alternative, carried so the
    two rules stay comparable without a second run.
    """
    n = 0
    with open(path, "w") as f:
        f.write("roi\tfactor_id\tgene\tcount\tposterior_sum\n")
        for roi, fid, gene, cnt, post in rows:
            f.write(f"{roi}\t{fid}\t{gene}\t{cnt}\t{post:.6f}\n")
            n += 1
    return n


def check_cache_meta(cache_path, expected):
    """Refuse a --transcript-cache that cannot be proven to match this request.

    The sidecar `<cache>.meta.json` written at export time is the binding; a
    cache without one is unverifiable and refused the same way (a stale cache
    silently returns zero/partial counts — the one failure this gate exists
    to make loud). Delete the cache to re-export.
    """
    meta_path = cache_path + ".meta.json"
    if not os.path.exists(meta_path):
        raise SystemExit(
            f"--transcript-cache {cache_path} has no {meta_path} sidecar, so it "
            "cannot be verified against this request (dataset/zoom/margin/ROI "
            "region). Delete the cache to re-export it with a sidecar."
        )
    with open(meta_path) as fh:
        stored = json.load(fh)
    diffs = [k for k in sorted(set(stored) | set(expected))
             if stored.get(k) != expected.get(k)]
    if diffs:
        detail = "; ".join(
            f"{k}: cached {stored.get(k)!r} vs requested {expected.get(k)!r}"
            for k in diffs
        )
        raise SystemExit(
            f"--transcript-cache {cache_path} was exported for a DIFFERENT "
            f"request — {detail}. Delete the cache or rerun with the arguments "
            "it was exported under."
        )


# ── end-to-end ───────────────────────────────────────────────────────────────

def reconstruct(roi_geojson, dataset_cfg, decode_id, factor_ids=None, zoom=None,
                transcript_cache=None, margin=DEFAULT_MARGIN,
                roi_filter=None, punkst=None, work="work"):
    """ROI GeoJSON -> (counts, posteriors, stats, rois), reading the molecules as needed
    (roi_annotate.export_molecules: punkst, found with `punkst` and `work` as
    cartoagent_lite.punkst_run says, or Python when no working punkst can be had).

    `transcript_cache` reuses/keeps an export; without it the export is ephemeral
    and deleted afterwards (a transcript dump can be GBs). A kept export gets a
    `<cache>.meta.json` sidecar binding it to dataset/zoom/margin/ROI region;
    reuse under different arguments (or without the sidecar) is refused.
    """
    rois = load_roi_geojson(roi_geojson)
    if roi_filter is not None:
        keep = set(roi_filter)
        rois = [r for r in rois if r["title"] in keep]
        missing = keep - set(r["title"] for r in rois)
        if missing:
            raise ValueError(
                f"ROIs not found in {roi_geojson}: {', '.join(sorted(missing))}"
            )
    if not rois:
        raise ValueError(f"no ROIs loaded from {roi_geojson}")

    zoom = dataset_cfg["zoom"] if zoom is None else zoom

    # The export contains only the transcripts inside THIS request's region;
    # a cache from a different ROI set / zoom / margin / dataset would silently
    # yield zero or partial counts, so the cache is bound to the request.
    region_geojson = roi_filter_geojson(rois, margin=margin)
    cache_meta = {
        "catalog_id": dataset_cfg.get("catalog_id"),
        "zoom": zoom,
        "margin": margin,
        "region_sha256": hashlib.sha256(
            json.dumps(region_geojson, sort_keys=True).encode()
        ).hexdigest(),
    }

    ephemeral = None
    try:
        if transcript_cache and os.path.exists(transcript_cache):
            check_cache_meta(transcript_cache, cache_meta)
            print(f"Using cached transcripts: {transcript_cache}", file=sys.stderr)
            transcript_path = transcript_cache
        else:
            transcript_path = transcript_cache
            if not transcript_path:
                # NamedTemporaryFile, not mktemp: mktemp hands back a name and lets
                # anything else claim it before the table is written. Closed immediately —
                # the reader wants a path to create, not an open handle.
                with tempfile.NamedTemporaryFile(
                    suffix=".tsv.gz", delete=False,
                ) as tmp:
                    transcript_path = tmp.name
                ephemeral = transcript_path
            try:
                export_molecules(
                    dataset_cfg, region_boxes(region_geojson), transcript_path, zoom=zoom,
                    decode_ids=[decode_id], punkst=punkst, work=work,
                )
            except ExportError as e:
                if transcript_cache and os.path.exists(transcript_cache):
                    os.unlink(transcript_cache)       # never leave a part-written table to be reused
                raise SystemExit(f"error: {e}")
            if transcript_cache:
                with open(transcript_cache + ".meta.json", "w") as fh:
                    json.dump(cache_meta, fh)

        counts, posteriors, stats = attribute_conditional(
            transcript_path, rois, decode_id, factor_ids=factor_ids,
        )
        return counts, posteriors, stats, rois
    finally:
        if ephemeral and os.path.exists(ephemeral):
            os.unlink(ephemeral)


# ── CLI ──────────────────────────────────────────────────────────────────────

def main(argv=None):
    parser = argparse.ArgumentParser(
        description=(
            "Headless Compare>Conditional: per-gene transcript counts attributed "
            "to a factor inside each ROI"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "The 'count' column reproduces CartoScope's roi1Count (argmax K1 "
            "attribution); 'posterior_sum' is the P1-weighted alternative. "
            "See docs/conditional_parity.md."
        ),
    )
    parser.add_argument("--roi-geojson", required=True,
                        help="GeoJSON FeatureCollection with ROI polygons")
    parser.add_argument("--dataset", required=True,
                        help="Catalog name from the registry (see --catalogs)")
    parser.add_argument("--factor-model", required=True,
                        help="Factor model id within the dataset")
    parser.add_argument("--factor", nargs="+", type=int, default=None,
                        help="Factor id(s) to attribute (default: all factors present)")
    parser.add_argument("--roi", nargs="+", default=None,
                        help="Restrict to these ROI titles (default: every ROI in the file)")
    parser.add_argument("--output", required=True, help="Output TSV path")
    parser.add_argument("--catalogs", default=None,
                        help="Path to catalogs.json (default: CARTOAGENT_LITE_CATALOGS env, "
                             "then repo data/catalogs.json)")
    parser.add_argument("--punkst", default=None, metavar="PATH",
                        help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier download in the "
                             "working folder, PATH, else the release build is downloaded)")
    parser.add_argument("--work", default="work", metavar="DIR",
                        help="the working folder, where a downloaded punkst is kept (default: work)")
    parser.add_argument("--pmpoint-bin", default=None,
                        help="no longer used and ignored: the molecules are read with punkst")
    parser.add_argument("--zoom", type=int, default=None,
                        help="Override the catalog's zoom level")
    parser.add_argument("--transcript-cache", default=None,
                        help="Cache path for the molecule table (reused across runs; "
                             "without it the export is deleted afterwards). A "
                             ".meta.json sidecar binds it to this request; reuse "
                             "under different ROIs/zoom/margin is refused")
    parser.add_argument("--margin", type=float, default=DEFAULT_MARGIN,
                        help=f"Margin around each ROI bbox that is read "
                             f"(dataset coordinate units, 1 unit = 1 µm; "
                             f"default: {DEFAULT_MARGIN})")
    parser.add_argument("--min-count", type=int, default=1,
                        help="Drop genes below this count (0 also emits empty "
                             "roi/factor pairs as a blank-gene row; default: 1)")
    args = parser.parse_args(argv)

    catalogs = load_catalogs(args.catalogs)
    if args.dataset not in catalogs:
        parser.error(
            f"Dataset '{args.dataset}' not in registry. "
            f"Available: {', '.join(sorted(catalogs))}"
        )
    dataset_cfg = catalogs[args.dataset]
    if args.factor_model not in dataset_cfg["decode_ids"]:
        parser.error(
            f"Model '{args.factor_model}' not in dataset '{args.dataset}'. "
            f"Available: {', '.join(dataset_cfg['decode_ids'])}"
        )
    decode_id = dataset_cfg["decode_ids"][args.factor_model]["decode_id"]
    if args.pmpoint_bin:
        print("Note: --pmpoint-bin is no longer used; the molecules are read with punkst.", file=sys.stderr)

    counts, posteriors, stats, rois = reconstruct(
        args.roi_geojson, dataset_cfg, decode_id,
        factor_ids=args.factor, zoom=args.zoom,
        transcript_cache=args.transcript_cache,
        margin=args.margin, roi_filter=args.roi, punkst=args.punkst, work=args.work,
    )
    print(
        f"{stats['n_in_roi']}/{stats['n_rows']} exported transcripts fell in "
        f"{len(rois)} ROI(s); {stats['n_unassigned']} had no {decode_id} assignment",
        file=sys.stderr,
    )
    n = write_conditional_tsv(
        args.output, conditional_rows(counts, posteriors, min_count=args.min_count),
    )
    print(f"Wrote {n} rows to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
