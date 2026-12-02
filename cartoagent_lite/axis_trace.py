#!/usr/bin/env python3
# Provenance: options, pick, axis_linestring and the two figures moved 2026-12-02 from seqscope/cartoagent
#   cartoagent/axis_options.py (MIT) at 4659b1c, unchanged in what they compute; the tracing itself is
#   axis_options.chains (ChangHee Lee's, unchanged). New here: the mask read from a Dataset's hexagon file and the
#   script. cartoagent's `profile axis-options` and `profile axis-pick` call these functions. See PROVENANCE.tsv.
"""axis_trace — candidate axes through the hexagons of chosen factors, then the one the user picks as an axis file.

    python3 cartoagent_lite/axis_trace.py options --dataset ADDRESS --model MODEL --factors K,K \
        --links UM,UM --min-points N [--rois FILE ..] [--out-dir DIR] [--name NAME]
    python3 cartoagent_lite/axis_trace.py pick --options DIR/NAME --link UM --chains I[,J] [--reverse] \
        --out AXIS.geojson

`options` reads the model's hexagons (the Catalog's hexagon file, over https, with Python alone; inside the ROIs when
given), keeps those whose most probable factor is one of --factors (or whose probabilities over them add up to
--min-posterior), joins the hexagons closer than each link distance into pieces and traces one centre line (the
longest path) through every piece with at least --min-points hexagons: axis_options.chains. The chains are numbered
longest first, per link distance. It writes NAME.options.tsv (section link_um chain n_points length_um x0 y0 x1 y1),
the figure NAME.options.png (one panel per link distance; y up, as CartoScope shows the tissue) and NAME.options.npz
and NAME.options.json (the mask, for `pick`). Nothing is merged or dropped silently: the pieces too small for a chain
are counted on the screen. Show the figure to the user and let them pick the link distance and the chains.

`pick` takes the chosen chains in the order given (each later chain turned to start at its end nearer the previous
one; the gap between them is a straight segment) and writes one GeoJSON LineString in µm, which axis_profile.py reads
with --axis-file, and a figure beside it (AXIS.png). --reverse runs it the other way (position 0 at the other end).

--links and --min-points have no default: they are choices for each tissue. The tracing needs scipy (the module
axis_options uses it). Several tissue sections on one slide: give one section with --rois. Exit 0 done; 2 wrong usage
or a stop (one sentence on stderr after `error: `).
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib", "scipy")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if "numpy" not in _MISSING:
    import numpy as np

FIELDS = ["section", "link_um", "chain", "n_points", "length_um", "x0", "y0", "x1", "y1"]
STEP_UM = 20.0          # densifying step of a drawn chain (a sampling step, not a gate)
MAX_CHAINS = 10         # display: chains drawn per panel (all are listed in the table)


class AxisTraceError(ValueError):
    """A stop with one sentence for the user."""


def _chains(xy, link_um, min_points=None, um_per_unit=1.0, step_um=STEP_UM, log=None):
    from cartoagent_lite import axis_options as AO
    if min_points is None:
        raise AxisTraceError("--min-points has no default: give the smallest number of hexagons a piece needs.")
    return AO.chains(xy, link_um, um_per_unit=float(um_per_unit), min_points=int(min_points), step_um=step_um, log=log)


def options(xy, sec, links, min_points, um_per_unit=1.0, step_um=STEP_UM, log=None, chains=_chains):
    """Every chain at every link distance in every section: (rows with FIELDS, {(section, link): [chain, ..]}).
    chains: the tracing function (axis_options.chains with explicit values; cartoagent passes its own wrapper)."""
    rows, by = [], {}
    for s_ in sorted(set(np.asarray(sec).tolist())) or [0]:
        m = np.asarray(sec) == s_
        for L in links:
            cs = chains(xy[m], L, min_points=min_points, um_per_unit=um_per_unit, step_um=step_um, log=log)
            by[(s_, float(L))] = cs
            for i, c in enumerate(cs, 1):
                P = c["path"]
                rows.append(dict(section=int(s_), link_um=float(L), chain=i, n_points=c["n_points"],
                                 length_um=round(c["length_um"]), x0=float(P[0, 0]), y0=float(P[0, 1]),
                                 x1=float(P[-1, 0]), y1=float(P[-1, 1])))
    return rows, by


def pick(xy, sec, link_um, want, section=None, min_points=None, um_per_unit=1.0, step_um=STEP_UM, log=None,
         chains=_chains):
    """The chains numbered `want` (1-based, longest first) at link_um in one section -> (section, [chain, ..])."""
    S = sorted(set(np.asarray(sec).tolist())) or [0]
    if section is None and len(S) > 1:
        raise AxisTraceError(f"several sections ({S}): pick one with --section")
    s_ = S[0] if section is None else int(section)
    if s_ not in S:
        raise AxisTraceError(f"section {s_} not among {S}")
    cs = chains(np.asarray(xy)[np.asarray(sec) == s_], link_um, min_points=min_points, um_per_unit=um_per_unit,
                step_um=step_um, log=log)
    bad = [i for i in want if not 1 <= i <= len(cs)]
    if bad:
        raise AxisTraceError(f"chains {bad} not among 1..{len(cs)} at link {link_um:g} um"
                             + (f" in section {s_}" if len(S) > 1 else ""))
    return s_, [cs[i - 1] for i in want]


def axis_linestring(selected, um_per_unit=1.0, reverse=False):
    """One polyline through the chosen chains, in the order given: each chain after the first is turned so that it
    starts at its end nearer to the previous chain's end, and the gap between them is a straight segment. reverse:
    run the whole line the other way (s = 0 at the other end). Returns (coords in um (k x 2), bridged gaps in um)."""
    if not selected:
        raise AxisTraceError("no chain selected")
    parts = [np.asarray(selected[0]["path"], float)]
    if len(selected) > 1:   # the first chain's direction: its end that is nearer to the second chain comes last
        nxt = np.asarray(selected[1]["path"], float)
        dend = min(np.hypot(*(parts[0][-1] - nxt[0])), np.hypot(*(parts[0][-1] - nxt[-1])))
        dstart = min(np.hypot(*(parts[0][0] - nxt[0])), np.hypot(*(parts[0][0] - nxt[-1])))
        if dstart < dend:
            parts[0] = parts[0][::-1]
    gaps = []
    for c in selected[1:]:
        P = np.asarray(c["path"], float)
        end = parts[-1][-1]
        if np.hypot(*(P[-1] - end)) < np.hypot(*(P[0] - end)):
            P = P[::-1]
        gaps.append(float(np.hypot(*(P[0] - end)) * um_per_unit))
        parts.append(P)
    coords = np.concatenate(parts) * float(um_per_unit)
    keep = np.r_[True, np.hypot(*np.diff(coords, axis=0).T) > 1e-9]   # drop repeated vertices at the joins
    coords = coords[keep]
    if reverse:
        coords = coords[::-1]
    if len(coords) < 2:
        raise AxisTraceError("the chosen chains give fewer than two distinct vertices")
    return coords, gaps


def arc(P):
    """Cumulative arc length along a polyline (0 at the first vertex)."""
    P = np.asarray(P, float)
    return np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]


def draw(ax, xy, bg, cs, title, label=True):
    """One panel: background points light grey, mask points grey, each chain a coloured line from an open circle
    (its first vertex), numbered at its middle."""
    import matplotlib

    if bg is not None and len(bg):
        ax.scatter(bg[:, 0], bg[:, 1], s=0.2, c="0.88", lw=0, rasterized=True)
    if len(xy):
        ax.scatter(xy[:, 0], xy[:, 1], s=0.6, c="0.5", lw=0, rasterized=True)
    cmap = matplotlib.colormaps["tab10"]
    for i, c in enumerate(cs, 1):
        P = c["path"]
        col = cmap((i - 1) % 10)
        ax.plot(P[:, 0], P[:, 1], "-", color=col, lw=2)
        ax.plot(*P[0], "o", mfc="white", mec=col, ms=4)
        if label:
            m = P[len(P) // 2]
            ax.annotate(f"{c.get('number', i)}", m, color=col, fontsize=9, weight="bold", xytext=(4, 4),
                        textcoords="offset points")
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9)


def options_figure(xy, bg, sec, links, by, out_png, max_chains=MAX_CHAINS):
    """The options figure: one panel per (section, link), chains numbered as in the table (y up, as CartoScope)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    S = sorted(set(np.asarray(sec).tolist())) or [0]
    fig, axs = plt.subplots(len(S), len(links), figsize=(6 * len(links), 6.5 * len(S)), squeeze=False)
    for r, s_ in enumerate(S):
        m = np.asarray(sec) == s_
        for axi, L in zip(axs[r], links):
            cs = by.get((s_, float(L)), [])
            shown = cs[:max_chains]
            hidden = len(cs) - len(shown)
            draw(axi, xy[m], bg, shown,
                 (f"section {s_}, " if len(S) > 1 else "") + f"link {L:g} µm: {len(cs)} chain{'' if len(cs) == 1 else 's'}"
                 + (f" ({hidden} more in table)" if hidden else "") + "\n"
                 + ", ".join(f"{i}: {c['length_um'] / 1000:.2f} mm" for i, c in enumerate(shown[:6], 1)))
    fig.savefig(out_png, dpi=100, bbox_inches="tight")
    plt.close(fig)
    return out_png


def pick_figure(xy, bg, selected, want, title, out_png, axis_coords=None):
    """The chosen chains, numbered, and (axis_coords) the written axis as a thin black line from s = 0 (square) with
    an arrow along its travel direction."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 8))
    draw(ax, xy, bg, [dict(c, number=i) for c, i in zip(selected, want)], title)
    if axis_coords is not None and len(axis_coords) >= 2:
        A = np.asarray(axis_coords, float)
        ax.plot(A[:, 0], A[:, 1], "-", color="black", lw=0.8)
        ax.plot(*A[0], "s", color="black", ms=5)
        ax.annotate("s = 0", A[0], fontsize=8, xytext=(5, -10), textcoords="offset points")
        s = arc(A)
        i = int(np.searchsorted(s, s[-1] / 2))
        i = min(max(i, 1), len(A) - 1)
        ax.annotate("", xy=A[i], xytext=A[i - 1], arrowprops=dict(arrowstyle="-|>", color="black", lw=0.8))
    fig.savefig(out_png, dpi=110, bbox_inches="tight")
    plt.close(fig)
    return out_png


def linestring_feature(coords, name, length, **props):
    """The axis as a GeoJSON Feature (LineString, µm, 4 decimals)."""
    return {"type": "Feature", "properties": {"name": name, "length_um": round(length, 3), **props},
            "geometry": {"type": "LineString", "coordinates": [[round(float(a), 4), round(float(b), 4)]
                                                                 for a, b in coords]}}


# ---------------------------------------------------------------- the mask of a Dataset

def mask_points(catalog, model, factors, rois=(), min_posterior=None, say=None):
    """(mask xy, background xy, the rule in words, the file read): the hexagons of a model (centre inside the ROIs
    when given) and those whose most probable factor is one of `factors` (or whose probabilities over them add up
    to min_posterior)."""
    from cartoagent_lite import datasets as D
    from cartoagent_lite import pmtiles_read as T
    from cartoagent_lite import regions as R
    entry = catalog.factor(model)
    _key, value = D.hexagon_file(entry)
    if value is None:
        raise AxisTraceError(D.hexagon_stop(entry, model) or f"The Catalog lists no hexagon file for model {model}.")
    src = catalog.link(value)
    if say:
        say(f"read {src}")
    rings = [r for rs in rois for r in rs]
    box = R.rings_bounds(rings) if rings else None
    h = T.hexagons(T.open_archive(src), box)
    x, y = np.asarray(h["x"], float), np.asarray(h["y"], float)
    keep = R.inside_rings(rings, x, y) if rings else np.ones(len(x), bool)
    bg = np.c_[x, y][keep]
    if min_posterior is not None:
        cols = [j for j, f in enumerate(h["factors"]) if int(f) in set(factors)]
        tot = np.asarray(h["P"], float)[:, cols].sum(axis=1) if cols else np.zeros(len(x))
        mask = tot[keep] >= min_posterior
        rule = f"sum of posteriors over {factors} >= {min_posterior:g}"
    else:
        mask = np.isin(np.asarray(h["topK"]).astype(int)[keep], factors)
        rule = f"top factor in {factors}"
    return bg[mask], bg, rule, src


def _floats(spec, what):
    try:
        v = [float(t) for t in str(spec).split(",") if t.strip()]
    except ValueError:
        v = []
    if not v or any(not x > 0 for x in v):
        raise AxisTraceError(f"{what} needs positive numbers N,N, got '{spec}'.")
    return v


def _ints(spec, what):
    try:
        v = [int(t) for t in str(spec).split(",") if t.strip()]
    except ValueError:
        v = []
    if not v:
        raise AxisTraceError(f"{what} needs whole numbers I,J, got '{spec}'.")
    return v


def _parser():
    p = argparse.ArgumentParser(
        prog="axis_trace.py",
        description="Candidate axes (centre lines) through the hexagons of chosen factors, for the user to pick, and "
                    "the picked one as an axis file for axis_profile.py.")
    sub = p.add_subparsers(dest="cmd", required=True)
    o = sub.add_parser("options", help="trace every candidate centre line; write the table and the figure")
    o.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml or a CartoStore id")
    o.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    o.add_argument("--model", required=True, help="the factor model whose hexagons form the mask")
    o.add_argument("--factors", required=True, metavar="K,K", help="the factors that outline the structure")
    o.add_argument("--min-posterior", type=float,
                   help="a hexagon is in the mask when its probabilities over --factors add up to this (default: its "
                        "most probable factor is one of them)")
    o.add_argument("--links", required=True, metavar="UM,UM",
                   help="link distances in µm, e.g. 200,400,600 (a choice for each tissue: no default)")
    o.add_argument("--min-points", required=True, type=int,
                   help="pieces with fewer hexagons get no chain (a choice for each tissue: no default)")
    o.add_argument("--rois", nargs="+", default=[], metavar="FILE", help="ROI files: only the hexagons inside them")
    o.add_argument("--max-chains", type=int, default=MAX_CHAINS,
                   help=f"chains drawn per panel (default {MAX_CHAINS}; the table lists all)")
    o.add_argument("--out-dir", default="results/axis", metavar="DIR", help="the results folder (default "
                                                                            "results/axis)")
    o.add_argument("--name", default="axis", help="first part of the file names (default axis)")
    k = sub.add_parser("pick", help="write the chosen chains as one axis (GeoJSON LineString)")
    k.add_argument("--options", required=True, metavar="DIR/NAME", help="the folder and name of an `options` run")
    k.add_argument("--link", required=True, type=float, help="the link distance, µm (one of the options)")
    k.add_argument("--chains", required=True, metavar="I,J", help="the chain numbers at that link, in axis order")
    k.add_argument("--reverse", action="store_true", help="run the axis the other way (position 0 at the other end)")
    k.add_argument("--out", required=True, metavar="AXIS.geojson", help="the axis file to write")
    return p


def _run_options(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite import regions as R
    from cartoagent_lite.region_counts import read_roi_features
    from cartoagent_lite.tables import write_tsv
    import pandas as pd
    links = _floats(args.links, "--links")
    factors = sorted(set(_ints(args.factors, "--factors")))
    if args.min_points < 1 or args.max_chains < 1:
        raise AxisTraceError("--min-points and --max-chains must be at least 1.")
    rois = [R.rings_of(feat["geometry"]) for f in args.rois for _, feat in read_roi_features(f)]
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    lay = C.layer_of(catalog, args.model)
    bad = [k for k in factors if lay.n_labels and not 0 <= k < lay.n_labels]
    if bad:
        raise AxisTraceError(f"--factors {bad} are outside 0 to {lay.n_labels - 1} of {args.model}.")
    xy, bg, rule, src = mask_points(catalog, args.model, factors, rois, args.min_posterior,
                                    say=lambda m: print(m, flush=True))
    if not len(bg):
        raise AxisTraceError(f"No hexagon of {args.model} lies here.")
    sec = np.zeros(len(xy), int)
    gates = []
    rows, by = options(xy, sec, links, args.min_points, log=gates.append)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / args.name
    paths = [str(write_tsv(pd.DataFrame(rows, columns=FIELDS), f"{stem}.options.tsv")),
             str(options_figure(xy, bg, sec, links, by, Path(f"{stem}.options.png"), max_chains=args.max_chains))]
    np.savez_compressed(f"{stem}.options.npz", xy=xy, section=sec, bg=bg)
    meta = {"dataset": dataset, "model": args.model, "factors": factors, "mask_rule": rule, "hexagons": src,
            "rois": list(args.rois), "links_um": links, "min_points": args.min_points, "um_per_unit": 1.0,
            "step_um": STEP_UM, "sections": "none", "n_mask_points": int(len(xy)), "n_background_points": int(len(bg))}
    Path(f"{stem}.options.json").write_text(json.dumps(meta, indent=1) + "\n")
    paths += [f"{stem}.options.npz", f"{stem}.options.json"]
    for g in gates:
        print(g.replace("GATE axis_options.min_points", "--min-points"))
    print(f"{len(xy)} hexagons ({rule}); {len(rows)} chains over {len(links)} link distances:")
    for r in rows:
        if r["chain"] <= args.max_chains:
            print(f"  link {r['link_um']:g} µm, chain {r['chain']}: {r['length_um']} µm, {r['n_points']} hexagons")
    for p_ in paths:
        print(p_)
    if not rows:
        raise AxisTraceError(f"No piece of the mask has {args.min_points} hexagons or more at links {args.links} µm; "
                             "lower --min-points or raise --links.")
    print("Look at the figure and pick a link distance and the chains that follow the structure, then run "
          f"axis_trace.py pick --options {stem} --link L --chains I[,J] --out AXIS.geojson")
    return 0


def _run_pick(args):
    npz, jpath = Path(f"{args.options}.options.npz"), Path(f"{args.options}.options.json")
    if not npz.exists() or not jpath.exists():
        raise AxisTraceError(f"{args.options}.options.npz or .json was not found: run axis_trace.py options first.")
    meta = json.loads(jpath.read_text())
    z = np.load(npz)
    xy, sec, bg = z["xy"], z["section"], z["bg"]
    want = _ints(args.chains, "--chains")
    s_, sel = pick(xy, sec, args.link, want, min_points=meta["min_points"], um_per_unit=meta.get("um_per_unit", 1.0),
                   step_um=meta.get("step_um", STEP_UM))
    coords, gaps = axis_linestring(sel, um_per_unit=meta.get("um_per_unit", 1.0), reverse=args.reverse)
    length = float(arc(coords)[-1])
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    feat = linestring_feature(coords, out.stem, length, link_um=args.link, chains=want, section=int(s_),
                              bridged_gaps_um=[round(g, 1) for g in gaps], dataset=meta.get("dataset"),
                              model=meta.get("model"), factors=meta.get("factors"),
                              source=f"axis_trace.py pick --options {args.options}")
    out.write_text(json.dumps(feat, indent=1) + "\n")
    png = out.with_suffix(".png")
    pick_figure(xy, bg, sel, want, f"axis: link {args.link:g} µm, chains {','.join(map(str, want))} "
                f"({length / 1000:.2f} mm)", png, axis_coords=coords)
    print(f"axis: link {args.link:g} µm, chains {want}: {length:.0f} µm, {len(coords)} vertices"
          + (f"; straight bridges of {', '.join(f'{g:.0f}' for g in gaps)} µm" if gaps else ""))
    print(out)
    print(png)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: axis_trace.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import composition as C
    from cartoagent_lite import dotplot as dp
    args = _parser().parse_args(argv)
    try:
        return _run_options(args) if args.cmd == "options" else _run_pick(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (AxisTraceError, C.CompositionError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:      # RegionsError, TilesError: one sentence each
        if type(e).__name__ not in ("RegionsError", "TilesError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
