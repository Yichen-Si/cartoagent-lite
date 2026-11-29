#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A (domain partition, labeling loop).
#   Import date: 2026-08-11. Transform: author. Needs numpy + matplotlib.path
#   (optional-extra policy). The point-in-polygon-with-bbox-prefilter pattern
#   follows the organ-label step of earlier analysis code by the same author (not distributed).
"""Anchor concordance: vote existing labeled geometry onto partition classes.

When a dataset already has labeled regions — hand-drawn organ ROIs, a prior
reviewed partition, collaborator annotations — those labels outrank fresh
LLM proposals. This script assigns each partition hex to each anchor layer
(point-in-polygon on anchor features' `title`) and reports, per partition
class, the majority anchor label and the covered fraction. The labeling loop
then uses priority: hand anchors > prior reviewed labels > fresh evidence.

Anchors are GeoJSON FeatureCollections with a `title` (or `name`) property.
A two-level partition GeoJSON (this repo's own output, `properties.level`) votes
with its `level == "class"` features only — its domain features come first in
file order and would otherwise win every first-match vote.

--rename remaps anchor titles (e.g. class tokens C14 -> lymphoid) via a
2-column TSV; lookup strips a `DOM.` prefix and a `/D###` suffix and tries both
zero-paddings, so `C1`, `C01` and `DOM.C01/D012` all hit the same key. Keys that
match nothing are listed on stderr.

Usage:
  python3 scripts/anchor_concordance.py \
    --assignments partition_*_assignments.tsv.gz \
    --anchors organ_rois.geojson --anchors domains_refined.geojson \
    --rename cls_names.tsv --out concordance.tsv --profile pup_xenium5k

The minimum anchor coverage below which a class gets no vote ('-') comes from
the declared dataset profile, anchor_concordance.min_cover, unless --min-cover
is passed (generalizable-gates sweep, docs/profiles.md); with neither the run
refuses. The number of classes left without a vote is logged on stderr.
"""

import argparse
import csv
import gzip
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite.domains import require_deps  # noqa: E402


def load_assignments(path):
    import numpy as np
    xs, ys, cls = [], [], []
    with gzip.open(path, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            if row["class"] == "-":
                continue
            xs.append(float(row["x"]))
            ys.append(float(row["y"]))
            cls.append(row["class"])
    return np.column_stack([xs, ys]), np.array(cls)


def rename_title(title, rename, matched):
    """Anchor title -> renamed label, tolerating the repo's own title shapes.

    Titles are `DOM.<tok>` / `DOM.<tok>/D###` but rename TSVs are keyed by the
    bare class token, and hand-written ones use unpadded `C1` where tokens are
    `C01` — so try the raw title, the stripped core, and both paddings.
    """
    core = title[4:] if title.startswith("DOM.") else title
    core = core.split("/D")[0]
    cands = [title, core]
    if core[:1] == "C" and core[1:].isdigit():
        cands += ["C" + core[1:].lstrip("0"), f"C{int(core[1:]):02d}"]
    for k in cands:
        if k in rename:
            matched.add(k)
            return rename[k]
    return title


def assign_anchor(xy, geojson_path, rename, matched):
    import numpy as np
    try:
        from matplotlib.path import Path as MplPath
    except ImportError:
        raise SystemExit(
            "scripts/anchor_concordance.py needs matplotlib (matplotlib.path, for "
            "point-in-polygon).\nRun it inside an env that has it, e.g.:\n"
            "  python3 scripts/anchor_concordance.py ...")
    name = os.path.basename(geojson_path)
    lab = np.full(len(xy), -1, np.int32)
    names = []
    geo = json.load(open(geojson_path))
    feats = geo["features"]
    # This repo's two-level partition GeoJSON emits every domain feature BEFORE
    # the class features, so first-match voting would hand each hex a
    # DOM.<tok>/D### domain title and no class would ever vote. Classes only.
    if any("level" in f["properties"] for f in feats):
        feats = [f for f in feats if f["properties"].get("level") == "class"]
        print(f"{name}: two-level partition — voting on its {len(feats)} "
              "level=class features only", file=sys.stderr)
    hits = np.zeros(len(xy), np.int32)
    for fi, feat in enumerate(feats):
        t = feat["properties"].get("title") or feat["properties"].get("name") or f"f{fi}"
        names.append(rename_title(t, rename, matched))
        g = feat["geometry"]
        polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        this = np.zeros(len(xy), bool)
        for poly in polys:
            ring = np.asarray(poly[0], float)
            if len(ring) < 3:
                continue
            mn, mx = ring.min(0), ring.max(0)
            box = ((xy[:, 0] >= mn[0]) & (xy[:, 0] <= mx[0])
                   & (xy[:, 1] >= mn[1]) & (xy[:, 1] <= mx[1]))
            if not box.any():
                continue
            idx = np.where(box)[0]
            this[idx[MplPath(ring).contains_points(xy[idx])]] = True
        hits += this
        lab[this & (lab < 0)] = fi  # first match wins
    n_over = int((hits > 1).sum())
    if n_over:
        print(f"{name}: {n_over} hex(es) fell inside more than one anchor feature "
              "— the first one in file order won", file=sys.stderr)
    return lab, names


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--assignments", required=True)
    ap.add_argument("--anchors", action="append", required=True,
                    help="labeled GeoJSON; repeatable, one vote column each")
    ap.add_argument("--rename", help="TSV old_title<TAB>new_title applied to all anchors")
    ap.add_argument("--min-cover", type=float, default=None,
                    help="report '-' when an anchor covers less of the class "
                         "(default: the profile's anchor_concordance.min_cover)")
    ap.add_argument("--out", required=True)
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)
    if args.min_cover is None:   # profile value read before any input (rule 3)
        args.min_cover = profiles.load(args.profile).get("anchor_concordance", "min_cover")

    require_deps()
    import numpy as np

    rename = {}
    if args.rename:
        n_bad = 0
        with open(args.rename) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2 or not parts[1].strip():
                    n_bad += 1
                    continue
                rename[parts[0]] = parts[1]
        if n_bad:
            print(f"{args.rename}: skipped {n_bad} line(s) with no tab-separated "
                  "new title (hand-edited file — check for stray tokens)", file=sys.stderr)

    xy, cls = load_assignments(args.assignments)
    layers, matched = [], set()
    for p in args.anchors:
        layers.append((os.path.basename(p), *assign_anchor(xy, p, rename, matched)))
    unused = sorted(set(rename) - matched)
    if unused:
        print(f"{args.rename}: {len(unused)} rename key(s) matched no anchor title: "
              f"{', '.join(unused)}", file=sys.stderr)

    cols = ["class", "n_hex"]
    for nm, _, _ in layers:
        cols += [f"{nm}:vote", f"{nm}:frac"]
    n_novote = {nm: 0 for nm, _, _ in layers}
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for c in sorted(set(cls.tolist()), key=lambda t: (len(t), t)):
            m = cls == c
            row = [c, int(m.sum())]
            for lnm, lab, names in layers:
                l = lab[m]
                cov = float((l >= 0).mean())
                if cov < args.min_cover:
                    row += ["-", round(cov, 2)]
                    n_novote[lnm] += 1
                    continue
                vals, cnt = np.unique(l[l >= 0], return_counts=True)
                row += [names[vals[np.argmax(cnt)]], round(cnt.max() / l.size, 2)]
            w.writerow(row)
    n_cls = len(set(cls.tolist()))
    for lnm, n in n_novote.items():
        print(f"GATE min_cover={args.min_cover}: {lnm} left {n} of {n_cls} classes "
              "without a vote ('-'; low coverage, not discordance)", file=sys.stderr)
    print(f"WROTE {args.out} ({len(set(cls.tolist()))} classes x {len(layers)} anchor layers)")


if __name__ == "__main__":
    main()
