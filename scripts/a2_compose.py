#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A2 (frontier compose).
#   Import date: 2026-08-13. Transform: author. Stdlib-only (replays tree.json).
"""Compose a mixed-frontier ROI set from the A2 tree -> driver upload payloads.

Frontier = one base cut (collapsed groups) + named groups expanded into their
member domains (covering polygon kept), optionally region-filtered. All
geometry is ring reuse from the partition GeoJSON — no computation. Titles:
  group == one shipped class      -> DOM.<LABEL>            (live vocabulary)
  group above class level         -> SUP.<NAME>             (auto-named)
  group below class level         -> DOM.<LABEL>.G<k>       (subgroup)
  expanded member domain          -> DOM.<LABEL>/D###       (shipped title)

Examples:
  python3 scripts/a2_compose.py --profile pup_xenium5k --catalog-id <id> --expand DOM.CARTILAGE \
    --out local/a2/frontier.js
  python3 scripts/a2_compose.py --profile pup_xenium5k --catalog-id <id> --base-cut 0.90 --expand-all \
    --verify local/domain_partition/upload_payloads.json --out /dev/null
(no --profile: refuses, naming a2_compose.simplify_tol_start; the ladder is in GeoJSON coordinate units)
"""

import argparse
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_HERE, os.path.dirname(_HERE)]
# classes_at is pure-python; cartoagent_lite.domains guards its own numpy import
from cartoagent_lite import profiles  # noqa: E402  (stdlib only)
from cartoagent_lite.domains import classes_at  # noqa: E402
from partition_payloads import dp_simplify, TAB20  # noqa: E402

# The simplification tolerance ladder is in the GeoJSON's coordinate units, so it is a dataset value:
# data/profiles/<name>/a2_compose.json (simplify_tol_start / _step / _cap), via --profile (docs/profiles.md).
# Stay here (infrastructure, the same for every dataset): DynamoDB's 400 KB bookmark item limit, the 300 KB default
# budget under it, and CartoScope's zoomLevel 18.
PROFILE_MODULE = "a2_compose"
LADDER_KEYS = ("simplify_tol_start", "simplify_tol_step", "simplify_tol_cap")


def title_groups(groups, tree, cut):
    """(title, doms) list in final-label vocabulary.

    Label-pure groups on the coarse side of the shipped level coalesce per
    label (that's what the human C-token merges did at 0.90); on the finer
    side a split label becomes numbered DOM.<L>.G<k> subgroups. Mixed groups
    are SUP.<top2+n> auto-names (deduped)."""
    def hexsum(ds):
        return sum(tree["domains"][d]["n_hex"] for d in ds)

    full_of, hex_of_label = {}, {}
    for dd in tree["domains"]:
        full_of.setdefault(dd["label"], set()).add(dd["id"] - 1)
        hex_of_label[dd["label"]] = hex_of_label.get(dd["label"], 0) + dd["n_hex"]

    pure, subs, mixed = {}, {}, []
    for doms in groups.values():
        labels = {tree["domains"][d]["label"] for d in doms}
        if len(labels) == 1:
            L = labels.pop()
            if set(doms) == full_of[L] or cut <= tree["t1_cut"]:
                pure.setdefault(L, []).extend(doms)
            else:
                subs.setdefault(L, []).append(doms)
        else:
            mixed.append(doms)
    titled = [(f"DOM.{L}", ds) for L, ds in pure.items()]
    for L, gs in subs.items():
        for k, ds in enumerate(sorted(gs, key=hexsum, reverse=True), 1):
            titled.append((f"DOM.{L}.G{k}", ds))
    seen = {}
    for ds in sorted(mixed, key=hexsum, reverse=True):
        hx = {}
        for d in ds:
            dd = tree["domains"][d]
            hx[dd["label"]] = hx.get(dd["label"], 0) + dd["n_hex"]
        ms = sorted(hx, key=lambda l: -hx[l])
        nm = "+".join(ms[:2]) + (f"+{len(ms) - 2}" if len(ms) > 2 else "")
        seen[nm] = seen.get(nm, 0) + 1
        titled.append((f"SUP.{nm}" + (f"#{seen[nm]}" if seen[nm] > 1 else ""), ds))
    titled.sort(key=lambda t: hexsum(t[1]), reverse=True)
    return titled, full_of


def bbox_of(coords):
    xs = [p[0] for poly in coords for ring in poly for p in ring]
    ys = [p[1] for poly in coords for ring in poly for p in ring]
    return min(xs), min(ys), max(xs), max(ys)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tree", default="local/a2/tree.json")
    ap.add_argument("--base-cut", type=float, help="collapsed level (default: tree t0_cut)")
    ap.add_argument("--expand", default="", help="comma list of group titles to expand "
                    "(match on DOM.X / SUP.X / bare label, case-insensitive)")
    ap.add_argument("--expand-all", action="store_true")
    ap.add_argument("--region", help="x0,y0,x1,y1 bbox filter for expanded members")
    ap.add_argument("--catalog-id", required=True)
    ap.add_argument("--zoom", type=int, default=18)
    ap.add_argument("--target-kb", type=float, default=300.0)
    ap.add_argument("--out", required=True, help=".js (window._up = ...) or .json")
    ap.add_argument("--verify", help="shipped payloads .json — assert same title set "
                    "(use with --base-cut 0.90 --expand-all)")
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)
    prof = profiles.load(args.profile)                # every dataset value first: ProfileRequired names a missing key
    tol0, tol_step, tol_cap = (float(prof.get(PROFILE_MODULE, k)) for k in LADDER_KEYS)
    print("GATE a2_compose " + ", ".join(
        f"{k}={prof.get(PROFILE_MODULE, k)} ({profiles.provenance_class(prof.provenance(PROFILE_MODULE, k))})"
        for k in LADDER_KEYS) + f", profile '{prof.name}'", file=sys.stderr)

    if args.target_kb >= 400:
        raise SystemExit(
            f"--target-kb {args.target_kb:.0f} is at or above DynamoDB's 400 KB "
            "item limit, so a payload this guard 'passes' is guaranteed to fail "
            "at bookmark save (the item also carries the rest of the session "
            "asset). Use the default 300 KB of headroom, or lower.")

    tree = json.load(open(args.tree))
    gj = json.load(open(tree["source"]["geojson"]))
    dom_geo = {f["properties"]["domain_id"]: f for f in gj["features"]
               if f["properties"]["level"] == "domain"}
    cls_geo = {f["properties"]["class_token"]: f for f in gj["features"]
               if f["properties"]["level"] == "class"}

    cut = args.base_cut if args.base_cut is not None else tree["t0_cut"]
    n = tree["n_domains"]
    cls = classes_at(n, tree["merges"], cut)
    groups = {}
    for d in range(n):
        groups.setdefault(cls[d], []).append(d)
    titled, full_of = title_groups(groups, tree, cut)

    # normalize to the bare label: the documented DOM.X form must also match a
    # class nested inside a SUP group at this cut (class_names holds bare names)
    want = {w.strip().upper().removeprefix("DOM.")
            for w in args.expand.split(",") if w.strip()}
    base_names = {t.upper() for t, _ in titled} | \
                 {t.upper().split(".", 1)[-1] for t, _ in titled}
    class_names = {L.upper() for L in full_of}
    unknown = want - base_names - class_names
    if unknown:
        raise SystemExit(f"--expand names not found at cut {cut}: {sorted(unknown)}\n"
                         f"base groups: {', '.join(t for t, _ in titled)}")

    region = tuple(float(v) for v in args.region.split(",")) if args.region else None

    def in_region(feat):
        if not region:
            return True
        x0, y0, x1, y1 = bbox_of(feat["geometry"]["coordinates"])
        return not (x1 < region[0] or x0 > region[2] or y1 < region[1] or y0 > region[3])

    def dom_rings(doms):
        return [poly[0] for d in doms if d + 1 in dom_geo
                for poly in dom_geo[d + 1]["geometry"]["coordinates"]]

    # ── tiered assemble: SUP -> classes -> domains ──
    # A base group stays one polygon unless it (or a class inside it) is
    # expanded; a split SUP emits member-class polygons (no SUP cover); an
    # expanded class keeps its cover + member domains (region-filtered).
    feats, n_exp, ncolor = [], 0, 0

    def emit(title, rings):
        nonlocal ncolor
        k = 2
        t = title
        while any(f["title"] == t for f in feats):  # straddle-split label parts
            t = f"{title}#{k}"
            k += 1
        feats.append({"title": t, "color": TAB20[ncolor % 20], "rings": rings})
        ncolor += 1
        return feats[-1]["color"]

    def emit_domains(doms, color):
        kept = [dom_geo[d + 1] for d in doms if d + 1 in dom_geo
                and in_region(dom_geo[d + 1])]
        for f in kept:
            feats.append({"title": f["properties"]["title"], "color": color,
                          "rings": [poly[0] for poly in f["geometry"]["coordinates"]]})
        return len(kept)

    for t, doms in titled:
        tu, bare = t.upper(), t.upper().split(".", 1)[-1]
        grp_want = args.expand_all or tu in want or bare in want
        by_label = {}
        for d in doms:
            by_label.setdefault(tree["domains"][d]["label"], []).append(d)
        cls_want = [L for L in by_label if L.upper() in want]
        if t.startswith("SUP.") and (grp_want or cls_want):
            n_exp += 1
            for L in sorted(by_label, key=lambda l: -sum(
                    tree["domains"][d]["n_hex"] for d in by_label[l])):
                ds = by_label[L]
                rings = ([poly[0] for poly in cls_geo[L]["geometry"]["coordinates"]]
                         if L in cls_geo and set(ds) == full_of[L] else dom_rings(ds))
                color = emit(f"DOM.{L}", rings)
                if args.expand_all or L in cls_want:
                    if not emit_domains(ds, color) and region:
                        print(f"note: DOM.{L} has no members in region")
        else:
            rings = ([poly[0] for poly in cls_geo[t[4:]]["geometry"]["coordinates"]]
                     if t.startswith("DOM.") and t[4:] in cls_geo
                     and set(doms) == full_of.get(t[4:], set()) else dom_rings(doms))
            color = emit(t, rings)
            if grp_want or cls_want:
                n_exp += 1
                if not emit_domains(doms, color) and region:
                    print(f"note: {t} has no members in region")

    # payload build with the same escalating-tolerance budget loop as shipped
    tol, payloads, kb, fit = tol0, None, None, False
    while True:
        payloads, dropped = [], []  # (title, lost_parts, total_parts), as shipped
        for f in feats:
            polys = []
            for ring in f["rings"]:
                r = dp_simplify(ring, tol)
                if r:
                    polys.append([[[round(x, 1), round(y, 1)] for x, y in r]])
            if len(polys) < len(f["rings"]):
                dropped.append((f["title"], len(f["rings"]) - len(polys),
                                len(f["rings"])))
            if polys:
                payloads.append({"catalogId": args.catalog_id,
                                 "expectedLoadingOption": "all", "zoomLevel": args.zoom,
                                 "title": f["title"], "color": f["color"],
                                 "geometry": {"type": "Feature", "properties": {},
                                              "geometry": {"type": "MultiPolygon",
                                                           "coordinates": polys}}})
        kb = len(json.dumps(payloads, separators=(",", ":"))) / 1024
        fit = kb <= args.target_kb
        if fit:
            break
        nxt = min(tol * tol_step, tol_cap)  # last rung is the cap itself, not past it
        if nxt <= tol:
            break
        tol = nxt
    if not fit:  # writing an over-budget payload just moves the failure to save
        raise SystemExit(f"cannot fit {len(feats)} ROIs under {args.target_kb:g} KB: "
                         f"{kb:.0f} KB at the {tol:.1f} um tolerance ceiling — "
                         "expand fewer groups, narrow --region, or raise --target-kb "
                         "(the DynamoDB bookmark item hard-caps at 400 KB)")
    if dropped:
        detail = ", ".join(f"{t} ({lost}/{tot} parts)" for t, lost, tot in dropped)
        raise SystemExit(
            f"{len(dropped)} ROI(s) lost polygon parts at tolerance {tol:.1f} um "
            f"— nothing written: {detail}. The frontier must carry every ring it "
            "composed (a part lost here also shrinks the payload, so the budget "
            "check above cannot be trusted); these rings are degenerate in the "
            "partition GeoJSON.")
    titles = [p["title"] for p in payloads]
    dup = sorted({t for t in titles if titles.count(t) > 1})
    if dup:  # a written artifact's guard must not vanish under python -O
        raise SystemExit(f"duplicate payload titles {dup} — deleteRois refuses them; "
                         "the emit() dedup did not cover this collision.")

    if args.verify:
        shipped = {p["title"] for p in json.load(open(args.verify))}
        if set(titles) != shipped:
            raise SystemExit(
                f"verify FAIL: only-here={sorted(set(titles) - shipped)[:5]} "
                f"only-shipped={sorted(shipped - set(titles))[:5]} — nothing written.")
        print(f"verify OK: {len(titles)} titles == shipped set")

    body = json.dumps(payloads, separators=(",", ":"))
    with open(args.out, "w") as fh:
        fh.write(("window._up = " + body + ";") if args.out.endswith(".js") else body)
    print(f"WROTE {args.out}: {len(payloads)} payloads ({len(titled)} groups at cut "
          f"{cut}, {n_exp} expanded) {kb:.0f} KB at tolerance {tol:.1f} um")


if __name__ == "__main__":
    main()
