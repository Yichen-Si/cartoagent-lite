#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A (domain partition, labeling loop).
#   Import date: 2026-08-11. Transform: author. Needs numpy + matplotlib
#   (optional-extra policy). The drill-down primitive of the interactive
#   labeling loop: one image per open question, so a remote user can judge.
"""Render a partition class in context: whole-tissue locator + zoom.

Target class in red; optional --also classes get distinct colors (merge-
question rendering: target vs the class it might merge into). Everything
else pale. Zoom panel frames the target's bbox with margin.

Usage:
  python3 scripts/render_class.py --assignments partition_..._assignments.tsv.gz \
    --target C18 --also C05 --out drilldown/C18_vs_C05.png [--title "..."]
"""

import argparse
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite.domains import require_deps  # noqa: E402

ALSO_COLORS = ["#1f77b4", "#2ca02c", "#9467bd", "#8c564b", "#e377c2"]


def main(argv=None):
    require_deps()
    import numpy as np
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        raise SystemExit(
            "scripts/render_class.py needs matplotlib (the whole output is a PNG).\n"
            "Run it inside an env that has it, e.g.:\n"
            "  python3 scripts/render_class.py ...")

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--assignments", required=True)
    ap.add_argument("--target", required=True, help="class token, e.g. C18")
    ap.add_argument("--also", action="append", default=[],
                    help="comparison class token(s), each gets its own color")
    ap.add_argument("--title", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--dpi", type=int, default=110)
    args = ap.parse_args(argv)

    xs, ys, cls = [], [], []
    with gzip.open(args.assignments, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            xs.append(float(row["x"]))
            ys.append(float(row["y"]))
            cls.append(row["class"])
    xy = np.column_stack([xs, ys])
    cls = np.array(cls)
    tgt = cls == args.target
    if not tgt.any():
        raise SystemExit(f"no hexes for class {args.target}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 9),
                                   gridspec_kw={"width_ratios": [1, 1.4]})
    for ax in (ax1, ax2):
        ax.scatter(xy[:, 0], xy[:, 1], s=0.25, c="0.88", linewidths=0)
        for k, other in enumerate(args.also):
            m = cls == other
            ax.scatter(xy[m, 0], xy[m, 1], s=0.4, c=ALSO_COLORS[k % len(ALSO_COLORS)],
                       linewidths=0, label=other)
        ax.scatter(xy[tgt, 0], xy[tgt, 1], s=0.5, c="#d62728", linewidths=0,
                   label=args.target)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_xticks([])
        ax.set_yticks([])
    mn, mx = xy[tgt].min(0), xy[tgt].max(0)
    pad = 0.12 * max(mx - mn)
    ax1.add_patch(plt.Rectangle((mn[0] - pad, mn[1] - pad),
                                (mx - mn)[0] + 2 * pad, (mx - mn)[1] + 2 * pad,
                                fill=False, ec="#d62728", lw=1.2))
    ax1.set_title("locator")
    ax2.set_xlim(mn[0] - pad, mx[0] + pad)
    ax2.set_ylim(mx[1] + pad, mn[1] - pad)  # inverted-y zoom
    ax2.set_title(f"zoom: {args.target}" + (f" (red) vs {','.join(args.also)}" if args.also else " (red)"))
    leg = ax2.legend(loc="upper right", markerscale=20, fontsize=9)
    for h in leg.legend_handles:
        h.set_sizes([30])
    fig.suptitle(args.title or args.target, fontsize=12)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi)
    print(f"WROTE {args.out}")


if __name__ == "__main__":
    main()
