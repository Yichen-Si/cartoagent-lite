#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A (domain partition, upload step).
#   Import date: 2026-08-13. Transform: author. Stdlib-only.
"""Build CartoScope upload payloads from a partition GeoJSON, with polygon
simplification sized to the bookmark budget.

Bookmark saves serialize every session asset into ONE DynamoDB item with a
hard 400 KB limit (measured live: `DynamoDB:DynamoDbException — Item size has
exceeded the maximum allowed size` on ~2 MB of raw alpha-shape geometry).
Douglas-Peucker each ring until the total payload fits the target.

Usage:
  python3 scripts/partition_payloads.py --geojson partition.geojson \
    --catalog-id <id> --out upload_payloads.js [--target-kb 300]
"""

import argparse
import json
import math

TAB20 = ["#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728",
         "#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2",
         "#7f7f7f", "#c7c7c7", "#bcbd22", "#dbdb8d", "#17becf", "#9edae5"]


def degenerate(pts):
    """No polygon in this vertex list: < 3 distinct vertices, or zero area
    (collinear). Shoelace inlined — this script stays stdlib-only."""
    if len(set(map(tuple, pts))) < 3:
        return True
    a = 0.0
    for i in range(len(pts)):
        (x1, y1), (x2, y2) = pts[i], pts[(i + 1) % len(pts)]
        a += x1 * y2 - x2 * y1
    return a == 0.0


def dp_simplify(ring, tol):
    """Douglas-Peucker on a closed ring (first == last); keeps closure.

    None when the ring carries no polygon. The degeneracy test runs BEFORE the
    short-ring early return: a <= 4-vertex collinear/zero-area ring would
    otherwise be emitted unsimplified AND unchecked.
    """
    pts = ring[:-1] if ring[0] == ring[-1] else list(ring)
    if degenerate(pts):
        return None
    if len(pts) <= 4:
        return ring

    def seg_dist(p, a, b):
        ax, ay = a; bx, by = b; px, py = p
        dx, dy = bx - ax, by - ay
        L2 = dx * dx + dy * dy
        if L2 == 0:
            return math.hypot(px - ax, py - ay)
        t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / L2))
        return math.hypot(px - (ax + t * dx), py - (ay + t * dy))

    def rec(lo, hi, keep):
        dmax, idx = -1.0, None
        for i in range(lo + 1, hi):
            d = seg_dist(pts[i], pts[lo], pts[hi])
            if d > dmax:
                dmax, idx = d, i
        if dmax > tol and idx is not None:
            rec(lo, idx, keep)
            keep.add(idx)
            rec(idx, hi, keep)

    keep = {0, len(pts) - 1}
    rec(0, len(pts) - 1, keep)
    out = [pts[i] for i in sorted(keep)]
    if degenerate(out):  # 3 distinct, non-collinear vertices = a valid triangle
        return None
    return out + [out[0]]


def build(geojson, catalog_id, zoom, tol, precision=1):
    """(payloads, dropped) — dropped = (title, lost_parts, total_parts) for
    every feature that lost ANY MultiPolygon part, whole-feature loss included.
    Partial loss must be reported too: it silently deletes geometry AND shrinks
    the payload, so it would otherwise help the budget loop "succeed"."""
    gj = json.load(open(geojson))
    classes = [f for f in gj["features"] if f["properties"]["level"] == "class"]
    domains = [f for f in gj["features"] if f["properties"]["level"] == "domain"]
    color = {c["properties"]["class_token"]: TAB20[i % 20] for i, c in enumerate(classes)}

    def rnd(v):
        return round(v, precision)

    dropped = []

    def payload(f):
        p = f["properties"]
        parts = f["geometry"]["coordinates"]
        polys = []
        for poly in parts:
            ring = dp_simplify(poly[0], tol)
            if ring:
                polys.append([[[rnd(x), rnd(y)] for x, y in ring]])
        if len(polys) < len(parts):
            dropped.append((p["title"], len(parts) - len(polys), len(parts)))
        if not polys:
            return None
        return {"catalogId": catalog_id, "expectedLoadingOption": "all", "zoomLevel": zoom,
                "title": p["title"], "color": color[p["class_token"]],
                "geometry": {"type": "Feature", "properties": {},
                             "geometry": {"type": "MultiPolygon", "coordinates": polys}}}

    out = [payload(f) for f in domains] + [payload(f) for f in classes]
    return [o for o in out if o], dropped


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--geojson", required=True)
    ap.add_argument("--catalog-id", required=True)
    ap.add_argument("--zoom", type=int, default=18)
    ap.add_argument("--target-kb", type=float, default=300.0,
                    help="max estimated bookmark-asset payload (DynamoDB item is 400 KB)")
    ap.add_argument("--out", required=True, help=".js (window._up = ...) or .json")
    args = ap.parse_args(argv)

    if args.target_kb >= 400:
        raise SystemExit(
            f"--target-kb {args.target_kb:.0f} is at or above DynamoDB's 400 KB "
            "item limit, so a payload this guard 'passes' is guaranteed to fail "
            "at bookmark save (the item also carries the rest of the session "
            "asset). Use the default 300 KB of headroom, or lower.")

    tol, tol_cap, fit = 5.0, 200.0, False
    while True:
        payloads, dropped = build(args.geojson, args.catalog_id, args.zoom, tol)
        kb = len(json.dumps(payloads, separators=(",", ":"))) / 1024
        fit = kb <= args.target_kb
        if fit:
            break
        nxt = min(tol * 1.6, tol_cap)  # last rung is the cap itself, not past it
        if nxt <= tol:
            break
        tol = nxt
    if not payloads and not dropped:   # nothing eligible at all (a dropped-geometry case is diagnosed below, not here)
        levels = sorted({str(f["properties"].get("level")) for f in json.load(open(args.geojson))["features"]})
        raise SystemExit(
            f"no payload: the GeoJSON has no feature at level class or domain (levels present: {levels}) "
            "— nothing written. This converter takes the tier-1 partition GeoJSON; a thin-tier GeoJSON "
            "(level thin, cartoagent_lite.thin_tier) is inspection-only and has no bookmark payload form yet.")
    if not fit:
        raise SystemExit(
            f"{kb:.0f} KB at the {tol:.1f} um tolerance ceiling (cap {tol_cap:.0f}) "
            f"still exceeds --target-kb {args.target_kb:.0f} — nothing written. "
            "Re-run the partition with a larger --min-hex (fewer, bigger domains) "
            "or split the upload across two bookmarks.")
    if dropped:
        detail = ", ".join(f"{t} ({lost}/{tot} parts)" for t, lost, tot in dropped)
        raise SystemExit(
            f"{len(dropped)} feature(s) lost polygon parts at tolerance {tol:.1f} um "
            f"— nothing written: {detail}. The upload must carry every ring of every "
            "GeoJSON feature (a part lost here also shrinks the payload, so the "
            "budget check above cannot be trusted); these rings are degenerate, "
            "check the partition or lower --target-kb pressure with a larger "
            "--min-hex.")
    titles = [p["title"] for p in payloads]
    dup = sorted({t for t in titles if titles.count(t) > 1})
    if dup:
        raise SystemExit(f"duplicate payload titles {dup} — deleteRois refuses them; "
                         "two class tokens renamed to one label must merge in the "
                         "GeoJSON, not repeat here.")
    body = json.dumps(payloads, separators=(",", ":"))
    with open(args.out, "w") as fh:
        fh.write(("window._up = " + body + ";") if args.out.endswith(".js") else body)
    print(f"WROTE {args.out}: {len(payloads)} payloads, {kb:.0f} KB at tolerance {tol:.1f} um")


if __name__ == "__main__":
    main()
