#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Workstream A2 (hierarchy overview).
#   Import date: 2026-08-13. Transform: author. Needs numpy+scipy (cartoagent_lite.domains).
"""A2 overview: full UPGMA tree over the fine partition -> tiered HTML + JSON.

Spine = the merge log of the SAME greedy UPGMA that produced the live 45-class
bookmark; any cut is a prefix replay, so the shipped level is reproduced
exactly (hard anchor check against the GeoJSON's per-domain class_token, all
305 domains). Output:
  local/a2/tree.json  — merge log + per-domain labels/stats (compose input)
  local/a2/tree.html  — 3-tier collapsible overview (supergroup/class/domain)

Run:
  python3 scripts/a2_tree.py --profile pup_xenium5k
  (without --profile, every dataset value must be given as a flag or the run refuses, naming a2_tree.<key>)
"""

import argparse
import gzip
import html
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite.domains import (  # noqa: E402
    load_hex_table, domain_profiles, upgma_merges, classes_at, class_tokens,
    union_cohesion)

# The cut levels (t1_cut: the shipped class level; t0_target: the aimed supergroup count) and the default inputs are
# dataset values: data/profiles/<name>/a2_tree.json, via --profile (docs/profiles.md). Stay here: the cut-sweep display grid
# (cosine heights 0.98 -> 0.44, dimensionless) and the 0.02 alignment tolerance (the writers' 2-decimal coordinates).
PROFILE_MODULE = "a2_tree"


def load_labels(path):
    if not os.path.exists(path):
        raise SystemExit(f"labels TSV not found: {path} (class_token<TAB>label; "
                         "the default lives in gitignored local/ — pass --labels)")
    labels, n_bad = {}, 0
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 or not parts[1].strip():
                n_bad += 1  # a one-column line used to unpack-crash, late
                continue
            labels[parts[0]] = parts[1]
    if n_bad:
        print(f"{path}: skipped {n_bad} line(s) with no tab-separated label "
              "(hand-edited file — check for stray tokens)", file=sys.stderr)
    return labels


def group_name(member_labels, hex_of_label):
    """Auto-name a merged group from its member class labels: top-2 by hex."""
    ms = sorted(set(member_labels), key=lambda l: -hex_of_label[l])
    name = "+".join(ms[:2])
    if len(ms) > 2:
        name += f"+{len(ms) - 2}"
    return name


def load_alias(path):
    """Factor id -> alias. A missing table is not fatal (aliases are garnish)
    but it is announced — silence renders every factor as '?'."""
    alias = {}
    if not os.path.exists(path):
        print(f"note: no alias table at {path} — aliases render as ? "
              "— pass --alias", file=sys.stderr)
        return alias
    with open(path) as fh:
        fh.readline()
        for line in fh:
            if line.strip():
                i, a = line.rstrip("\n").split("\t")[:2]
                alias[i] = a
    return alias


def fmt_factors(tf, alias, model, k=3):
    """'1:0.503|12:0.086' -> 't18-f48-001·SkeletalMuscleFiber .50 · ...'.

    Factor NUMBER always shown next to the alias so a wrong label cannot
    silently steer the reading (user requirement 2026-08-14)."""
    out = []
    for part in tf.split("|")[:k]:
        bits = part.split(":")
        if len(bits) < 2:
            continue
        name = alias.get(bits[0], "?")[:20]
        out.append(f"{model}-{int(bits[0]):03d}·{name} .{bits[-1].split('.')[-1][:2]}")
    return " · ".join(out)


def cohesion_at(n, merges, cut):
    """Per-domain weakest internal merge sim of its group at this cut (1.0 for
    singletons) — how tight each displayed group actually is."""
    cl = [[i] for i in range(n)]
    ms = [1.0] * n
    for a, b, sim in merges:
        if sim < cut:
            break
        cl[a] = cl[a] + cl[b]
        cl[b] = []
        ms[a] = min(ms[a], ms[b], sim)
    coh = [1.0] * n
    for g in cl:  # ms lives on the absorber == g[0]; propagate to members
        for i in g:
            coh[i] = ms[g[0]]
    return coh


def make_thumbs(xy, dom0, node_hex_masks, outdir, H=120):
    """One PNG per node: member hexes (crimson) over the assigned-hex
    silhouette (gray). Same orientation as the reviewed *_map.png (y down)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    x0, y0 = xy.min(0)
    xr, yr = xy.max(0) - xy.min(0)
    W = max(40, int(round(H * xr / yr)))
    c = np.clip(((xy[:, 0] - x0) / xr * (W - 1)).astype(int), 0, W - 1)
    r = np.clip(((xy[:, 1] - y0) / yr * (H - 1)).astype(int), 0, H - 1)
    bg = np.full((H, W, 3), 255, np.uint8)
    kept = dom0 >= 0
    for dr in (0, 1):
        for dc in (0, 1):
            bg[np.clip(r[kept] + dr, 0, H - 1), np.clip(c[kept] + dc, 0, W - 1)] = 225
    for fname, mask in node_hex_masks:
        img = bg.copy()
        for dr in (0, 1):
            for dc in (0, 1):
                img[np.clip(r[mask] + dr, 0, H - 1),
                    np.clip(c[mask] + dc, 0, W - 1)] = (214, 39, 40)
        plt.imsave(os.path.join(outdir, fname), img)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hex-tsv", help="default: the profile's a2_tree.hex_tsv")
    ap.add_argument("--assignments", help="default: the profile's a2_tree.assignments")
    ap.add_argument("--geojson", help="default: the profile's a2_tree.geojson")
    ap.add_argument("--labels", help="default: the profile's a2_tree.labels")
    ap.add_argument("--model", help="model id (default: parsed from the --hex-tsv name)")
    ap.add_argument("--alias", help="factor alias TSV "
                    "(default: <--hex-tsv dir>/<model>-alias.tsv)")
    ap.add_argument("--workdir", default="local/a2")
    ap.add_argument("--t1-cut", type=float, default=None,
                    help="the shipped class level (default: the profile's a2_tree.t1_cut)")
    ap.add_argument("--t0-target", type=int, default=None,
                    help="aim supergroup count (default: the profile's a2_tree.t0_target)")
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)
    # every dataset value first (docs/profiles.md): a flag given wins, else the profile's; neither -> ProfileRequired
    prof = profiles.load(args.profile)
    for key in ("hex_tsv", "assignments", "geojson", "labels", "t1_cut", "t0_target"):
        if getattr(args, key) is None:
            setattr(args, key, prof.get(PROFILE_MODULE, key))
            print(f"GATE a2_tree.{key}={getattr(args, key)} ({profiles.provenance_class(prof.provenance(PROFILE_MODULE, key))}"
                  f", profile '{prof.name}')", file=sys.stderr)
    args.t1_cut, args.t0_target = float(args.t1_cut), int(args.t0_target)
    os.makedirs(args.workdir, exist_ok=True)

    model = args.model
    if not model:
        m = re.fullmatch(r"hex_(.+?)\.tsv(\.gz)?", os.path.basename(args.hex_tsv))
        if not m:
            raise SystemExit(f"cannot derive the model from {args.hex_tsv!r} "
                             "(expected hex_<model>.tsv[.gz]) — pass --model")
        model = m.group(1)

    print(f"Loading {args.hex_tsv}", file=sys.stderr)
    xy, P, factor_ids, hex_top = load_hex_table(args.hex_tsv)
    asg = np.loadtxt(gzip.open(args.assignments, "rt"), skiprows=1, usecols=(0, 1, 3))
    # atol only: np.allclose's default rtol=1e-5 is ~80 units at Web-Mercator
    # scale, which would wave through a wholly different hex table. allclose (not
    # `dev > 0.02`) because a NaN coordinate makes every comparison False —
    # allclose returns False on NaN, so the guard fires instead of passing.
    if len(asg) != len(xy) or not np.allclose(xy, asg[:, :2], rtol=0, atol=0.02):
        dev = (float(np.abs(xy - asg[:, :2]).max()) if len(asg) == len(xy)
               else float("inf"))
        raise SystemExit(f"hex table and assignments rows do not align "
                         f"({len(xy)} vs {len(asg)} rows, max |dxy| {dev:.4g} > 0.02)")
    dom0 = asg[:, 2].astype(np.int32) - 1  # 0 = dropped -> -1

    ndom = int(dom0.max()) + 1
    R = domain_profiles(P, dom0, ndom)
    merges = upgma_merges(R)

    cls1 = classes_at(ndom, merges, args.t1_cut)
    tok, _, _, dom_sizes = class_tokens(dom0, cls1, ndom)
    labels = load_labels(args.labels)
    label_of = [labels.get(tok[cls1[d]], tok[cls1[d]]) for d in range(ndom)]

    # ── anchor: replay must reproduce the shipped per-domain class exactly ──
    gj = json.load(open(args.geojson))
    dom_props = [f["properties"] for f in gj["features"]
                 if f["properties"]["level"] == "domain"]
    dom_feats = {p["domain_id"]: p for p in dom_props}
    # the dict comprehension is where an incomplete anchor hides: duplicate ids
    # collapse into one entry and absent ids are simply never compared
    if len(dom_props) != len(dom_feats):
        raise SystemExit(f"{args.geojson} carries {len(dom_props)} domain features "
                         f"but only {len(dom_feats)} distinct domain_ids — the "
                         "duplicates would collapse silently in the anchor check")
    want = set(range(1, ndom + 1))
    missing, extra = sorted(want - set(dom_feats)), sorted(set(dom_feats) - want)
    if missing or extra:
        raise SystemExit(f"ANCHOR INCOMPLETE: {args.geojson} covers "
                         f"{len(dom_feats)}/{ndom} domains — missing {missing[:8]}, "
                         f"unexpected {extra[:8]}. The GeoJSON and the assignments "
                         "table are not the same run, so the anchor proves nothing.")
    bad = [(d, label_of[d - 1], p["class_token"]) for d, p in dom_feats.items()
           if label_of[d - 1] != p["class_token"]]
    if bad:
        raise SystemExit(f"ANCHOR FAIL: {len(bad)} domains diverge from shipped "
                         f"classes, e.g. {bad[:5]}")
    print(f"anchor OK: {len(dom_feats)} domains reproduce shipped classes at "
          f"cut {args.t1_cut}", file=sys.stderr)

    # ── cut sweep + tier-0 choice ──
    sweep = []
    for cut in np.arange(0.98, 0.44, -0.02):
        n = int(np.max(classes_at(ndom, merges, float(cut)))) + 1
        sweep.append((round(float(cut), 2), n))
    t0_cut = min((c for c in sweep if c[0] < args.t1_cut),
                 key=lambda c: (abs(c[1] - args.t0_target), c[0]))[0]

    # ── tiers: supergroup -> final class -> domain ──
    hex_of_label, doms_of_label = {}, {}
    for d in range(ndom):
        L = label_of[d]
        hex_of_label[L] = hex_of_label.get(L, 0) + int(dom_sizes[d])
        doms_of_label.setdefault(L, []).append(d)
    cls0 = classes_at(ndom, merges, t0_cut)
    sup_of_label, straddle_of = {}, {}  # majority (by hex) t0 group per final label
    for L, ds in doms_of_label.items():
        votes = {}
        for d in ds:
            votes[int(cls0[d])] = votes.get(int(cls0[d]), 0) + int(dom_sizes[d])
        sup_of_label[L] = max(votes, key=votes.get)
        straddle_of[L] = len(votes)  # 1 = nests exactly; >1 = majority-assigned
        if len(votes) > 1:
            print(f"note: class {L} straddles {len(votes)} supergroups at cut "
                  f"{t0_cut}; assigned by hex majority", file=sys.stderr)
    sups = {}
    for L, g in sup_of_label.items():
        sups.setdefault(g, []).append(L)
    sup_list = sorted(sups.values(), key=lambda ls: -sum(hex_of_label[l] for l in ls))
    sup_names = [group_name(ls, hex_of_label) for ls in sup_list]

    total_hex = int(dom_sizes.sum())

    # ── evidence layer: cohesion, aliases, spatial thumbnails ──
    alias = load_alias(args.alias or os.path.join(os.path.dirname(args.hex_tsv),
                                                  f"{model}-alias.tsv"))
    coh0 = cohesion_at(ndom, merges, t0_cut)
    coh1 = cohesion_at(ndom, merges, args.t1_cut)
    lut_lab = {L: i for i, L in enumerate(hex_of_label)}
    lab_arr = np.array([lut_lab[label_of[d]] for d in range(ndom)], np.int32)
    sup_arr = np.zeros(ndom, np.int32)
    for i, ls in enumerate(sup_list):
        for L in ls:
            sup_arr[lab_arr == lut_lab[L]] = i
    hex_lab = np.where(dom0 >= 0, lab_arr[np.maximum(dom0, 0)], -1)
    hex_sup = np.where(dom0 >= 0, sup_arr[np.maximum(dom0, 0)], -1)

    def safe(s):
        return "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in s)

    masks = [(f"sup{i + 1:02d}.png", hex_sup == i) for i in range(len(sup_list))]
    by_file = {}  # safe() is lossy: two labels sharing a PNG would silently
    for L in hex_of_label:  # overwrite each other's thumbnail
        fn = f"cls_{safe(L)}.png"
        if fn in by_file:
            raise SystemExit(f"labels {by_file[fn]!r} and {L!r} both render as "
                             f"{fn} — rename one (they differ only in punctuation)")
        by_file[fn] = L
        masks.append((fn, hex_lab == lut_lab[L]))
    masks += [(f"dom_D{d + 1:03d}.png", dom0 == d) for d in range(ndom)]
    print(f"rendering {len(masks)} thumbnails...", file=sys.stderr)
    make_thumbs(xy, dom0, masks, os.path.join(args.workdir, "thumbs"))

    sup_entries = []
    for i, ls in enumerate(sup_list):
        ordered = sorted(ls, key=lambda l: -hex_of_label[l])
        e = {"token": f"SUP{i + 1:02d}", "name": sup_names[i],
             "classes": [{"label": L, "straddles": straddle_of[L]} for L in ordered]}
        n_str = sum(1 for L in ordered if straddle_of[L] > 1)
        if n_str:
            e["straddling_classes"] = n_str
        sup_entries.append(e)

    tree = {
        "source": {"hex_tsv": args.hex_tsv, "assignments": args.assignments,
                   "geojson": args.geojson, "labels": args.labels},
        "n_domains": ndom, "total_assigned_hex": total_hex,
        "t1_cut": args.t1_cut, "t0_cut": t0_cut, "sweep": sweep,
        # full precision: a cut between a sim and its rounded value would
        # replay to a different partition than the one shown here
        "merges": [[a, b, s] for a, b, s in merges],
        "domains": [{"id": d + 1, "label": label_of[d], "n_hex": int(dom_sizes[d]),
                     "top_factors": dom_feats.get(d + 1, {}).get("top_factors", "")}
                    for d in range(ndom)],
        "supergroups": sup_entries,
    }
    jp = os.path.join(args.workdir, "tree.json")
    json.dump(tree, open(jp, "w"))
    print(f"WROTE {jp}")

    # ── HTML ──
    def pct(n):
        return f"{100 * n / total_hex:.1f}%"

    def esc(s):
        return html.escape(str(s))

    derivation = next(iter(dom_feats.values())).get("source", "")

    def factor_table(mask, k=8):
        """Meta-level factor representation: top-k by mean posterior over the
        node's hexes, with argmax share — numbers first, aliases second."""
        mp = P[mask].mean(0)
        am = np.bincount(hex_top[mask], minlength=P.shape[1]) / max(mask.sum(), 1)
        cols = np.argsort(-mp)[:k]
        tr = "".join(
            f"<tr><td class='fid'>{model}-{int(factor_ids[c]):03d}</td>"
            f"<td>{esc(alias.get(str(int(factor_ids[c])), '?'))}</td>"
            f"<td>{mp[c]:.3f}</td><td>{100 * am[c]:.1f}%</td></tr>"
            for c in cols)
        return ('<table class="ft"><tr><th>factor</th><th>alias (unvetted)</th>'
                f'<th>mean P</th><th>argmax</th></tr>{tr}</table>')

    def coh_text(ds, cls, coh):
        """A node unioning several components of ITS cut joins BELOW the cut, so
        the min of their cohesions over-states the group; report the join.

        Used for both tiers: a supergroup that pulled in a straddling class by
        hex majority is exactly this case (measured: min says 0.98 where the
        union joins at 0.00). Degenerates to the min for a genuine single
        cluster, since the last internal merge IS the weakest one."""
        if len({int(cls[d]) for d in ds}) < 2:
            return f"coh {min(coh[d] for d in ds):.2f}"
        u = union_cohesion(ndom, merges, ds)
        return (f"coh {u:.2f} (components join below cut)" if u is not None
                else "coh n/a (components never join)")

    rows = []
    for i, ls in enumerate(sup_list):
        sh = sum(hex_of_label[l] for l in ls)
        sd = sum(len(doms_of_label[l]) for l in ls)
        sup_doms = [d for L in ls for d in doms_of_label[L]]
        nst = sum(1 for L in ls if straddle_of[L] > 1)
        rows.append(f'<details class="sup"><summary><img class="th" '
                    f'src="thumbs/sup{i + 1:02d}.png">{esc(sup_names[i])} '
                    f'<span class="tok">SUP{i + 1:02d}</span><span class="st">'
                    f'{len(ls)} classes · {sd} domains · {sh:,} hex ({pct(sh)}) '
                    f'· {coh_text(sup_doms, cls0, coh0)}'
                    + (f' (incl. {nst} straddling class'
                       f'{"es" if nst > 1 else ""} pulled in by hex majority)'
                       if nst else '')
                    + '</span></summary>')
        rows.append(factor_table(hex_sup == i))
        for L in sorted(ls, key=lambda l: -hex_of_label[l]):
            ds = sorted(doms_of_label[L], key=lambda d: -dom_sizes[d])
            rows.append(f'<details class="cls"><summary><img class="th" '
                        f'src="thumbs/cls_{safe(L)}.png">DOM.{esc(L)}<span class="st">'
                        f'{len(ds)} domains · {hex_of_label[L]:,} hex '
                        f'({pct(hex_of_label[L])}) · {coh_text(ds, cls1, coh1)}'
                        + (f' · straddles {straddle_of[L]} groups at cut {t0_cut} '
                           '(shown under hex-majority)' if straddle_of[L] > 1 else '')
                        + '</span></summary>')
            rows.append(factor_table(hex_lab == lut_lab[L]))
            for d in ds:
                tf = fmt_factors(dom_feats.get(d + 1, {}).get("top_factors", ""),
                                 alias, model)
                rows.append(f'<div class="dom"><img class="th td" '
                            f'src="thumbs/dom_D{d + 1:03d}.png">D{d + 1:03d}'
                            f'<span class="st">{int(dom_sizes[d]):,} hex · '
                            f'{esc(tf)}</span></div>')
            rows.append("</details>")
        rows.append("</details>")

    sweep_tab = "".join(f"<tr><td>{c:.2f}</td><td>{n}</td></tr>" for c, n in sweep)
    stem = os.path.splitext(os.path.basename(args.geojson))[0]
    nstraddle = sum(1 for v in straddle_of.values() if v > 1)
    nest_note = ("" if not nstraddle else
                 f" — except {nstraddle} label(s) whose domains straddle more than "
                 f"one tier-0 group (the class merges cross the {t0_cut} cut); those "
                 "sit under their hex-majority group and say so in the row")
    doc = f"""<!doctype html><meta charset="utf-8">
<title>A2 hierarchy — {esc(model)} {esc(stem)}</title>
<style>
 body{{font:14px/1.45 -apple-system,sans-serif;margin:24px;max-width:960px}}
 summary{{cursor:pointer;font-weight:600;padding:2px 0;display:flex;
   align-items:center;gap:8px;flex-wrap:wrap}}
 details[open]>summary::before{{content:"▾ "}}
 details:not([open])>summary::before{{content:"▸ "}}
 details{{margin:2px 0 2px 18px;border-left:2px solid #ddd;padding-left:8px}}
 details.sup>summary{{font-size:15px}}
 .cls summary{{font-weight:500}}
 .dom{{margin-left:26px;color:#333;display:flex;align-items:center;gap:8px;
   padding:1px 0}}
 .st{{color:#888;font-weight:400;font-size:12px}}
 .tok{{color:#b60;font-weight:400;font-size:12px}}
 .th{{height:96px;border:1px solid #eee}}
 .td{{height:72px}}
 table{{border-collapse:collapse;font-size:12px;margin:8px 0}}
 td,th{{border:1px solid #ccc;padding:1px 8px;text-align:right}}
 .ft{{margin:4px 0 6px 26px}}
 .ft td,.ft th{{border-color:#e5e5e5}}
 .ft td:nth-child(2){{text-align:left;color:#666}}
 .fid{{font-family:ui-monospace,monospace;font-size:11px}}
 .hdr{{color:#555}}
</style>
<h2>A2 hierarchy overview — {esc(stem)} ({esc(model)} fine partition)</h2>
<p class="hdr">{ndom} domains · {total_hex:,} assigned hexagons · UPGMA merge-log
replay (anchored to the shipped partition GeoJSON
({esc(os.path.basename(args.geojson))}) at cut {args.t1_cut}).
Tier-0 cut {t0_cut} → {len(sup_list)} supergroups. Ask to re-cut at any height
below.</p>
<p class="hdr"><b>Derivation</b>: {esc(derivation)}. Grouping = UPGMA
(average-linkage) on per-domain mean factor posteriors (sqrt → L2, cosine);
every tier is a cut of ONE merge tree, so nesting is exact{nest_note}.
<b>Thumbnails</b>: red = the node's member hexagons on the assigned-hex
silhouette (gray), orientation matches the reviewed partition map.
<b>coh</b> = the node's weakest internal merge similarity — low coh means the
group only holds together near its formation height (1.00 = single domain
never merged); any node — supergroup or label — that unions several components
of its own cut reports the height at which they actually join, not the
flattering per-component min.
<b>Factors</b>: every level carries its factor table (top-8 by
mean posterior over the node's hexes; argmax = share of hexes where that
factor wins). Ids are canonical <code>{esc(model)}-###</code>; aliases are
shown but UNVETTED — trust the number, not the name, until the factor-vetting
pass lands.</p>
<details><summary>Cut sweep (cos height → n groups)</summary>
<table><tr><th>cut</th><th>groups</th></tr>{sweep_tab}</table></details>
{"".join(rows)}
"""
    hp = os.path.join(args.workdir, "tree.html")
    open(hp, "w").write(doc)
    print(f"WROTE {hp}")
    print("sweep:", ", ".join(f"{c:.2f}:{n}" for c, n in sweep))
    print(f"t0_cut={t0_cut} -> {len(sup_list)} supergroups; t1={args.t1_cut} -> "
          f"{len(hex_of_label)} classes; leaves={ndom}")


if __name__ == "__main__":
    main()
