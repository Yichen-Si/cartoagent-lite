#!/usr/bin/env python3
# Provenance: the palette, the shades, the colour distance, the colour assignment and the reading of a
#   compare-models table are moved from seqscope/cartoagent cartoagent/colors.py and cartoagent/commands/colors.py
#   (MIT) at 4c064be2; the script is new. Transform: adapt (errors are MatchColorsError, the one-to-one matching is
#   an argument so that cartoagent passes its scipy function). See PROVENANCE.tsv.
"""match_colors — colour model B like model A: a colour table for B in which each factor matched to a factor of A
takes A's colour.

    python3 cartoagent_lite/match_colors.py TABLE [--reverse] [--min-score 0.3] [--out-dir DIR] [--name N]

TABLE is <name>.compare-models.tsv of compare_models.py (or of cartoagent's compare-models). A keeps its colours
(the table's color_a column, or --ref-colors). The rule:

- one-to-one pairs on the similarity (each colour of A is given at most once); a factor of B whose pair reaches
  --min-score takes the colour of its partner ("matched");
- another factor of B whose best similarity reaches --min-score takes a lighter or darker shade of its most similar
  A factor's colour ("shade");
- every other factor gets a colour far from all colours in use and from every colour of A ("new").

--min-score 0.3 is the default cartoagent has; it was set by hand on one kidney study. The settings file states the
values used.

Results (plain files in --out-dir): <name>.colors.tsv (layer K name hex ref_layer ref_K ref_name score how; give it
to maps.py factors --color-table) and <name>.colors.settings.txt. Exit 0 done; 2 wrong usage or a stop (one
sentence on stderr after `error: `).
"""

from __future__ import annotations

import argparse
import colorsys
import importlib.util
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

_MISSING = [p for p in ("numpy", "pandas") if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

MISSING_HEX = "#808080"
DEFAULT_MIN_SCORE = 0.3
TABLE_COLS = ["layer", "K", "name", "hex", "ref_layer", "ref_K", "ref_name", "score", "how"]
SCORES = ("similarity", "spatial_frac")
# Okabe-Ito without black (colour-blind safe); used when n <= 7.
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]
# matplotlib tab20, saturated members first, then the light partners; used when n <= 20.
TAB20 = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
         "#7f7f7f", "#bcbd22", "#17becf",
         "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5", "#c49c94", "#f7b6d2",
         "#c7c7c7", "#dbdb8d", "#9edae5"]


class MatchColorsError(ValueError):
    """A problem the user can fix; str(e) is one sentence."""


# ---------------------------------------------------------------- colours

def hex_to_rgb(h):
    """'#ff6565' or 'ff6565' (or '#f66') -> (255, 101, 101)."""
    s = str(h).strip().lstrip("#")
    if len(s) == 3:
        s = "".join(c * 2 for c in s)
    if len(s) != 6:
        raise MatchColorsError(f"not a hex color: {h!r}")
    try:
        return tuple(int(s[i:i + 2], 16) for i in (0, 2, 4))
    except ValueError:
        raise MatchColorsError(f"not a hex color: {h!r}") from None


def rgb_to_hex(r, g=None, b=None):
    """(r, g, b) numbers 0-255 (or a 3-tuple) -> '#rrggbb', rounded and clamped."""
    if g is None:
        r, g, b = r
    return "#{:02x}{:02x}{:02x}".format(*(max(0, min(255, int(round(v)))) for v in (r, g, b)))


def extend(n):
    """n deterministic, well-separated colours beyond tab20 (golden-angle hue, alternating lightness and
    saturation)."""
    out = []
    for i in range(n):
        h = (0.07 + i * 0.618033988749895) % 1.0
        light = (0.45, 0.65, 0.35)[i % 3]
        sat = (0.85, 0.60, 0.75)[(i // 3) % 3]
        out.append(rgb_to_hex(*(c * 255 for c in colorsys.hls_to_rgb(h, light, sat))))
    return out


def palette(n):
    """n distinct hex colours, deterministic: Okabe-Ito (n <= 7), tab20 (n <= 20), then extended."""
    if n <= len(OKABE_ITO):
        return OKABE_ITO[:n]
    if n <= len(TAB20):
        return TAB20[:n]
    return TAB20 + extend(n - len(TAB20))


def distance(h1, h2):
    """Euclidean RGB distance (0-441) between two hex colours."""
    a, b = hex_to_rgb(h1), hex_to_rgb(h2)
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def shade(hex_color, i, avoid=(), min_distance=40.0):
    """A variant of a colour for the i-th (i >= 1) extra label sharing it: lightness offsets +0.15, -0.15, +0.30,
    -0.30, ... (HLS, clamped to [0.12, 0.90]), starting at the i-th offset and skipping candidates within
    `min_distance` (RGB) of the base or of any colour in `avoid`."""
    r, g, b = (c / 255 for c in hex_to_rgb(hex_color))
    h, light, s = colorsys.rgb_to_hls(r, g, b)
    offs = [sgn * 0.15 * n for n in range(1, 7) for sgn in (1, -1)]
    offs = offs[(i - 1) % len(offs):] + offs[:(i - 1) % len(offs)]
    taken = [hex_color] + list(avoid)
    cands = []
    for o in offs:
        c = rgb_to_hex(*(v * 255 for v in colorsys.hls_to_rgb(h, min(0.90, max(0.12, light + o)), s)))
        cands.append(c)
        if all(distance(c, t) >= min_distance for t in taken):
            return c
    return max(cands, key=lambda c: min(distance(c, t) for t in taken))


# ---------------------------------------------------------------- scores and the assignment

def compare_scores(df, score="similarity"):
    """(scores DataFrame ref-K x target-K, names_a, names_b, layer_a, layer_b, colours_a) of a compare-models table.
    score: similarity, or spatial_frac (spatial_frac_of_b of cartoagent's compare-models --spatial). With
    spatial_frac the joint mass is kept in .attrs['joint'] for reverse_scores."""
    if not {"K_a", "K_b", "similarity"} <= set(df.columns):
        raise MatchColorsError("The table is not a compare-models table (it needs the columns K_a, K_b and "
                               "similarity).")
    df = df.copy()
    for c in ("K_a", "K_b"):
        df[c] = df[c].astype(int)
    if "layer_a" not in df.columns:
        df["layer_a"], df["layer_b"] = "A", "B"
    la, lb = str(df.layer_a.iloc[0]), str(df.layer_b.iloc[0])
    col = {"similarity": "similarity", "spatial_frac": "spatial_frac_of_b"}.get(score)
    if col is None:
        raise MatchColorsError(f"unknown score '{score}' ({', '.join(SCORES)})")
    if col not in df.columns:
        raise MatchColorsError(f"no column {col} (run `cartoagent compare-models --spatial`)")
    S = df.pivot_table(index="K_a", columns="K_b", values=col, aggfunc="first")
    if col == "spatial_frac_of_b":
        S.attrs["joint"] = df.pivot_table(index="K_a", columns="K_b", values="spatial_joint", aggfunc="first")
    cola = dict(zip(df.K_a.astype(int), df.color_a)) if "color_a" in df.columns else {}
    S.index, S.columns = S.index.astype(int), S.columns.astype(int)
    na = dict(zip(df.K_a.astype(int), df.name_a.astype(str)))
    nb = dict(zip(df.K_b.astype(int), df.name_b.astype(str)))
    return S, na, nb, la, lb, cola


def reverse_scores(S):
    """The scores the other way round (B is the reference): with a joint mass in .attrs['joint'], the share of each
    A label's mass in each B label; else the transpose."""
    joint = S.attrs.get("joint")
    if joint is not None:
        out = (joint.div(joint.sum(axis=1).replace(0, np.nan), axis=0)).T
    else:
        out = S.T
    out.index, out.columns = out.index.astype(int), out.columns.astype(int)
    return out


def _one_to_one(m):
    from cartoagent_lite.compare_models import one_to_one
    return one_to_one(m)


def assign(S, ref_hex, min_score=DEFAULT_MIN_SCORE, match=None):
    """S: ref-K x target-K scores. Rows {K, hex, ref_K, score, how} per target K (module doc). match(m) -> [(i, j)],
    the one-to-one pairs of a score matrix with the largest sum (default compare_models.one_to_one)."""
    match = match or _one_to_one
    m = np.nan_to_num(S.to_numpy(dtype=float), nan=0.0)
    pick = {int(S.columns[j]): int(S.index[i]) for i, j in match(m) if m[i, j] >= min_score}
    used = {ref_hex.get(k, MISSING_HEX) for k in pick.values()}
    # shades and new colours keep away from the whole reference palette, not only from the matched colours: a
    # reference label that matched nothing is still drawn in its colour next to this layer
    ref_all = set(ref_hex.values())
    nshade = {}
    rows = []
    for j, kb in enumerate(S.columns.astype(int)):
        i = int(np.argmax(m[:, j]))
        best, sc = int(S.index[i]), float(m[i, j])
        if kb in pick:
            ka = pick[kb]
            rows.append({"K": kb, "hex": ref_hex.get(ka, MISSING_HEX), "ref_K": ka,
                         "score": float(m[list(S.index).index(ka), j]), "how": "matched"})
        elif sc >= min_score:
            nshade[best] = nshade.get(best, 0) + 1
            base = ref_hex.get(best, MISSING_HEX)
            h = shade(base, nshade[best], avoid=used | (ref_all - {base}))
            used.add(h)
            rows.append({"K": kb, "hex": h, "ref_K": best, "score": sc, "how": "shade"})
        else:
            rows.append({"K": kb, "hex": None, "ref_K": best, "score": sc, "how": "new"})
    pal = palette(120)
    for row in rows:
        if row["hex"] is None:
            avoid = used | ref_all
            cand = max(pal, key=lambda h: min([distance(h, u) for u in avoid] or [999]))
            row["hex"] = cand
            used.add(cand)
            pal.remove(cand)
    return rows


def colour_table(rows, na, nb, la, lb, ref_hex=None, include_ref=False, ref_ks=(), warn=None):
    """The colour table (TABLE_COLS) of B's rows from assign, sorted by K; include_ref: A's own rows first (how =
    reference), for the K in ref_ks."""
    out = pd.DataFrame([{"layer": lb, "K": r["K"], "name": nb.get(r["K"], str(r["K"])), "hex": r["hex"],
                         "ref_layer": la, "ref_K": r["ref_K"], "ref_name": na.get(r["ref_K"], str(r["ref_K"])),
                         "score": r["score"], "how": r["how"]} for r in rows], columns=TABLE_COLS).sort_values("K")
    if include_ref:
        if la == lb:
            if warn:
                warn("both layers are called '%s': --include-ref skipped (rows would collide)", la)
        else:
            ref = pd.DataFrame([{"layer": la, "K": k, "name": na.get(k, str(k)), "hex": h, "ref_layer": la,
                                 "ref_K": k, "ref_name": na.get(k, str(k)), "score": 1.0, "how": "reference"}
                                for k, h in sorted((ref_hex or {}).items()) if k in set(ref_ks)], columns=TABLE_COLS)
            out = pd.concat([ref, out], ignore_index=True)
    return out


def read_ref_colors(path):
    """{K: '#rrggbb'} of a colours table (K or index, and hex or color, or R G B)."""
    from cartoagent_lite import bookmark_file as bf
    import re
    if not Path(path).exists():
        raise MatchColorsError(f"The colours table {path} was not found.")
    return {int(k): v.lower() for k, v in bf.read_colors(path).items() if re.fullmatch(r"-?\d+", k)}


# ---------------------------------------------------------------- the script

def _note(fmt, *args):
    print("note: " + (fmt % args if args else fmt), file=sys.stderr, flush=True)


def _parser():
    p = argparse.ArgumentParser(
        prog="match_colors.py",
        description="Colour model B like model A from a compare-models table: each factor of B that is matched to "
                    "a factor of A takes A's colour. Writes a colour table for B (give it to maps.py factors "
                    "--color-table) and a settings file.")
    p.add_argument("table", help="<name>.compare-models.tsv of compare_models.py")
    p.add_argument("--reverse", action="store_true", help="colour model A like model B instead")
    p.add_argument("--min-score", type=float, default=DEFAULT_MIN_SCORE,
                   help="below this a factor gets a new colour instead of its best match's (default %(default)s; "
                        "set by hand on one kidney study)")
    p.add_argument("--score", choices=SCORES, default="similarity",
                   help="similarity (default), or spatial_frac for a table that holds the agreement in space (made by "
                        "cartoagent's compare-models)")
    p.add_argument("--ref-colors", metavar="TSV",
                   help="the reference model's colours (K and hex) instead of the table's color column")
    p.add_argument("--include-ref", action="store_true",
                   help="also write the reference model's rows (one file for both models)")
    p.add_argument("--out-dir", default="results/colors", metavar="DIR", help="the results folder (default "
                   "results/colors)")
    p.add_argument("--name", help="first part of the file names (default <B>_like_<A>)")
    return p


def _run(args):
    import re

    from cartoagent_lite.tables import read_tsv, write_tsv
    if not Path(args.table).exists():
        raise MatchColorsError(f"The table {args.table} was not found.")
    df = read_tsv(args.table)
    S, na, nb, la, lb, cola = compare_scores(df, args.score)
    if args.reverse:
        S = reverse_scores(S)
        na, nb, la, lb = nb, na, lb, la
        cola = dict(zip(df.K_b.astype(int), df.color_b)) if "color_b" in df.columns else {}
    if args.ref_colors:
        ref_hex, src = read_ref_colors(args.ref_colors), args.ref_colors
    elif cola:
        ref_hex, src = cola, "the table's colour column"
    else:
        raise MatchColorsError(f"The table has no colours for {la}; give them with --ref-colors TSV.")
    rows = assign(S, ref_hex, args.min_score)
    out = colour_table(rows, na, nb, la, lb, ref_hex, args.include_ref, ref_ks=S.index, warn=_note)
    name = args.name or f"{re.sub(r'[^A-Za-z0-9_.-]+', '_', lb)}_like_{re.sub(r'[^A-Za-z0-9_.-]+', '_', la)}"
    od = Path(args.out_dir)
    od.mkdir(parents=True, exist_ok=True)
    path = write_tsv(out, od / f"{name}.colors.tsv")
    counts = out[out.layer == lb].how.value_counts()
    how = ", ".join(f"{int(counts.get(k, 0))} {k}" for k in ("matched", "shade", "new"))
    st = od / f"{name}.colors.settings.txt"
    st.write_text("\n".join([
        f"table: {args.table}",
        f"coloured: {lb}; reference: {la} (colours from {src})",
        f"score: {args.score}",
        f"min score: {args.min_score:g}",
        "one-to-one pairs: numpy assignment with the largest summed score",
        f"result: {how}",
        "",
        "A matched factor takes its partner's colour; a factor whose best score reaches the min score takes a shade "
        "of its best partner's colour; the others get a new colour far from those in use. The default min score "
        "0.3 was set by hand on one kidney study.",
    ]) + "\n", encoding="utf-8")
    print(f"{lb} coloured like {la} ({src}): {how}")
    print(path)
    print(st)
    print(f"use: python3 cartoagent_lite/maps.py factors ... --model {lb} --color-table {path}")
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: match_colors.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except (MatchColorsError, bf.BookmarkFileError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
