#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting workstream (remote-visible
#   run figures). Import date: 2026-08-14. Transform: author. numpy+matplotlib.
"""Figures for the factor-vetting runs, written into the tailnet-served dir.

  fig_xk_validation.png   xk_min vs true recovery, colored by prior verdict
  fig_agreement_<arm>.png confusion matrix ported-vs-prior verdicts
  fig_atlas_<model>.png   per-factor spatial loading panels titled with
                          verdict + vetted alias (verdict color-coded)

Run: python3 scripts/factor_vet_figs.py [--serve-dir local/a2/figs]
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from cartoagent_lite.domains import load_hex_table  # noqa: E402
from factor_xk import spearman, auc  # noqa: E402

FV = "data/factor_vetting"
REF = "data/factor_vetting_reference"
VCOL = {"RELIABLE-PROGRAM": "#2a9d3a", "REAL-BUT-UNSTABLE": "#e8871a",
        "UNCERTAIN": "#888888", "NOISE": "#d62728"}
VORD = ["RELIABLE-PROGRAM", "REAL-BUT-UNSTABLE", "UNCERTAIN", "NOISE"]


# the strict shared reader: a short row must stop the figure build the same
# way it stops the site build — a silently mis-plotted atlas is worse than an
# error (the figures render BEFORE the site in the bootstrap order)
from factor_review_site import tsv  # noqa: E402


def fig_xk_validation(out, empty_cutoff=4500):
    rows = tsv(f"{REF}/xk_validation_f192.tsv")
    fig, ax = plt.subplots(figsize=(7, 6))
    for v in VORD:
        r = [x for x in rows if x["verdict"] == v
             and float(x["eff_genes"]) < empty_cutoff]
        ax.scatter([float(x["recovery"]) for x in r],
                   [float(x["xk_min"]) for x in r],
                   s=22, c=VCOL[v], label=f"{v} (n={len(r)})", alpha=0.8, lw=0)
    empt = [x for x in rows if float(x["eff_genes"]) >= empty_cutoff]
    ax.scatter([float(x["recovery"]) for x in empt],
               [float(x["xk_min"]) for x in empt], s=30, facecolors="none",
               edgecolors="k", label=f"empty slot (n={len(empt)})")
    ax.axhline(0.60, c="k", ls=":", lw=0.8)
    ax.axhline(0.30, c="k", ls=":", lw=0.8)
    ax.text(0.01, 0.61, "XK-STABLE ≥0.60", fontsize=8, va="bottom")
    ax.text(0.01, 0.29, "XK-LOW <0.30", fontsize=8, va="top")
    ax.set_xlabel("true recovery (median cos_√P across 12 refits)")
    ax.set_ylabel("xk_min (cross-K proxy, this repo)")
    # headline statistics COMPUTED from the plotted rows — a hardcoded title
    # keeps asserting the old numbers after the data moves
    ne = [x for x in rows if float(x["eff_genes"]) < empty_cutoff]
    sp = spearman([float(x["recovery"]) for x in ne],
                  [float(x["xk_min"]) for x in ne])
    a = auc([float(x["xk_min"]) for x in ne if x["verdict"] == "RELIABLE-PROGRAM"],
            [float(x["xk_min"]) for x in ne if x["verdict"] == "NOISE"])
    ax.set_title(f"Cross-K proxy vs true refit recovery — {len(rows)} "
                 f"prior-labeled factors\nspearman {sp:.3f} (non-empty) · "
                 f"RP-vs-NOISE AUC {a:.3f}")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"WROTE {out}")


def fig_agreement(arm, out):
    rows = tsv(f"{FV}/agreement_{arm}.tsv")
    M = np.zeros((4, 4), int)
    for r in rows:
        M[VORD.index(r["prior"]), VORD.index(r["ported"])] += 1
    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    ax.imshow(M, cmap="Greens", vmin=0, vmax=max(1, M.max()))
    short = ["RP", "RBU", "UNC", "NOISE"]
    for i in range(4):
        for j in range(4):
            if M[i, j]:
                ax.text(j, i, str(M[i, j]), ha="center", va="center",
                        fontsize=13, fontweight="bold",
                        color="white" if M[i, j] > M.max() * 0.6 else "black")
    ax.set_xticks(range(4), short)
    ax.set_yticks(range(4), short)
    ax.set_xlabel("ported workflow (this repo)")
    ax.set_ylabel("prior run (held-out baseline)")
    n = len(rows)
    ag = int(np.trace(M))
    # derive the miss characterization from M itself — one non-UNCERTAIN miss
    # in a future arm must not ship under a subtitle the matrix contradicts
    unc = VORD.index("UNCERTAIN")
    misses = [(i, j) for i in range(4) for j in range(4)
              if i != j and M[i, j]]
    sub = ("all misses on the UNCERTAIN boundary"
           if misses and all(unc in m for m in misses)
           else "no misses" if not misses
           else "misses include non-UNCERTAIN disagreements")
    ax.set_title(f"{arm}: verdict agreement {ag}/{n} ({100 * ag / n:.0f}%)\n{sub}")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"WROTE {out}")


def fig_atlas(model, verdicts_path, out, ncol=6):
    verd = {int(r["factor"]): r for r in tsv(verdicts_path)}
    xy, P, factor_ids, _ = load_hex_table(f"local/domain_partition/hex_{model}.tsv")
    K = P.shape[1]
    nrow = (K + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * 2.1, nrow * 3.3))
    sub = np.random.default_rng(0).random(len(xy)) < 0.25  # render thinning only
    order = np.argsort(factor_ids)
    for ax_i, k in enumerate(order):
        ax = axes.flat[ax_i]
        fid = int(factor_ids[k])
        v = verd.get(fid, {})
        w = P[sub, k]
        ax.scatter(xy[sub, 0], xy[sub, 1], s=0.15, c=w, cmap="inferno",
                   vmax=max(np.percentile(w, 99.5), 1e-3), lw=0, rasterized=True)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_xticks([])
        ax.set_yticks([])
        vd = v.get("verdict", "?")
        alias = v.get("best_alias", "")[:26]
        conf = v.get("confidence", "")
        for s in ax.spines.values():
            s.set_color(VCOL.get(vd, "0.7"))
            s.set_linewidth(2)
        ax.set_title(f"{model}-{fid:03d} [{vd.replace('RELIABLE-PROGRAM', 'RP').replace('REAL-BUT-UNSTABLE', 'RBU')}]\n{alias} ({conf})",
                     fontsize=6.5)
    for ax in axes.flat[K:]:
        ax.axis("off")
    fig.suptitle(f"{model} factor vetting atlas — spatial loading + verifier-final verdict",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.99])
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"WROTE {out}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--serve-dir", default="local/a2/figs")
    ap.add_argument("--atlas", default="t18-f48", help="model for the atlas ('' skips)")
    ap.add_argument("--empty-cutoff", type=float, default=4500,
                    help="eff_genes above this = empty slot (0.9x the 5010-gene "
                         "panel; change for a different panel)")
    args = ap.parse_args(argv)
    os.makedirs(args.serve_dir, exist_ok=True)
    # sync current run artifacts next to the figures so the served viewer
    # (view.html) always shows the live state
    import shutil
    import glob
    serve_root = os.path.dirname(args.serve_dir.rstrip("/")) or "."
    for pat in ("REPORT_*.md", "verdicts_*.tsv", "agreement_*.tsv",
                "proposed_alias_*.tsv"):
        for src in glob.glob(f"{FV}/{pat}"):
            shutil.copy(src, serve_root)
    fig_xk_validation(f"{args.serve_dir}/fig_xk_validation.png",
                      empty_cutoff=args.empty_cutoff)
    if os.path.exists(f"{FV}/agreement_f192val.tsv"):
        fig_agreement("f192val", f"{args.serve_dir}/fig_agreement_f192val.png")
    if args.atlas:
        # arm <-> model is declared in arms.json; deriving the arm by slicing
        # the model id would label one catalog's atlas with another's verdicts
        arms = json.load(open(f"{FV}/arms.json")).get("arms", [])
        arm = next((a["arm"] for a in arms if a.get("model") == args.atlas), None)
        if arm is None:
            raise SystemExit(f"no arm in {FV}/arms.json declares model "
                             f"{args.atlas!r}")
        if os.path.exists(f"{FV}/verdicts_{arm}.tsv"):
            fig_atlas(args.atlas, f"{FV}/verdicts_{arm}.tsv",
                      f"{args.serve_dir}/fig_atlas_{args.atlas}.png")


if __name__ == "__main__":
    main()
