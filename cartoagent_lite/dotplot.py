# Provenance: ported 2026-11-28 from cartoagent/dotplot.py and the table helpers of
#   cartoagent/commands/_plot/dotplot.py (seqscope/cartoagent, Apache-2.0) at 26b996937491e5cc1a30452ecc20cb24cb23ffa6;
#   moved, not copied: cartoagent now takes this code from here through cartoagent/lite.py. The Dataset route
#   (published_* , pick_top, caption, write_results, main) is new. Transform: port / author. See PROVENANCE.tsv.
"""dotplot — the marker dot plot: readers, numbers, table checks, table preparation and the drawing, plus a script
that draws it for one model of a deployed Dataset from the small tables the Dataset publishes.

One block of rows per method (an annotation layer of one Sample in one scope: the whole Sample, an ROI, pooled
ROIs), genes in columns grouped into themes. For gene g and row label k of a method:

- size = share_within_method = c_gk / c_g, the share of the gene's counts (within the method and scope) held by
  label k; c_g sums over ALL labels of the method, shown or not. Dot area ~ sqrt(share) by default (figstyle.dot_matrix
  scale 'sqrt'), ~ share with scale 'linear'. Size legend 5/10/20/50/100%.
- colour = log2_enrichment of g in k against the other labels of the same method: log2(fold change) of punkst
  de-chisq 1-vs-rest (a marker table) where punkst reports (g, k); otherwise the rate ratio
  log2[((c_gk + 0.5) / (N_k + 0.5)) / ((c_g - c_gk + 0.5) / (N - N_k + 0.5))] of the count table, a descriptive
  ratio, not a test. RdBu_r, clipped at +-vlim (default 6). Lumped rows ('All other ...', label groups) always take
  the ratio.
- nothing is scaled across methods: every block's numbers come from its own count table.

Python here only sums and divides counts; the statistic (fold change) comes from punkst.

Tidy table (TIDY_COLS first, then detail columns): one row per block x row label x gene, in display order (blocks,
rows within a block, genes theme-contiguous). `plot_dotplot` draws a figure from such a table, so a tidy table
written by any route (or edited by hand) can be redrawn. Dots are drawn with figstyle.dot_matrix (cell-centred
coordinates), then resized so that a 100% dot is S_MAX = 56 pt^2 at a 2.9 mm cell, scaled with the cell. Rows are
drawn by their label text, so labels within a block must differ (check_tidy).

Errors a user can fix are DotplotError (a ValueError; str(e) is the sentence). Warnings go to `warn(fmt, *args)`
(default: `note: ...` on stderr). Needs numpy, pandas and matplotlib.

Script use (exit 0 done, 2 wrong usage or a stop with one sentence):

    python3 dotplot.py --dataset ADDRESS --model ID [options]      # a deployed Dataset (its published tables)
    python3 dotplot.py --dataset ADDRESS --model ID --rois FILE ...  # inside ROIs (molecules read with punkst)
    python3 dotplot.py --counts TABLE [--markers TABLE] [options]  # tables on disk
    python3 dotplot.py --tidy TABLE [look options]                 # redraw a table written before

It writes <name>.dotplot.{png,pdf,tsv,genes.tsv,caption.md} into --out-dir (only png and pdf with --tidy) and keeps
nothing else: no record, no cache. With --rois it also writes the count table(s) of the regions
(<name>.counts.tsv) there, and keeps punkst's region exports and marker tests in --work (region_counts).
"""

from __future__ import annotations

import argparse
import importlib.util
import math
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlparse

PACKAGES = ("numpy", "pandas", "matplotlib")


def missing_packages():
    """The packages of PACKAGES that cannot be imported here."""
    return [p for p in PACKAGES if importlib.util.find_spec(p) is None]


def packages_sentence(missing):
    return ("The dot plot needs the Python packages numpy, pandas and matplotlib, and "
            f"{', '.join(missing)} cannot be imported here. Install them with: "
            "python3 -m pip install numpy pandas matplotlib")


_MISSING = missing_packages()
if _MISSING:
    if __name__ == "__main__":
        print(f"error: {packages_sentence(_MISSING)}", file=sys.stderr)
        sys.exit(2)
    raise ImportError(packages_sentence(_MISSING))

if __package__ in (None, ""):  # direct script invocation: put the cartoagent-lite folder on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cartoagent_lite import figstyle  # noqa: E402
from cartoagent_lite.tables import read_tsv, write_tsv  # noqa: E402


class DotplotError(ValueError):
    """Something the user can fix; str(e) is one plain sentence."""


def _note(fmt, *args):
    """The default `warn`: 'note: <fmt % args>' on stderr."""
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


TIDY_COLS = ["block", "label", "colour", "gene", "theme", "share_within_method", "log2_enrichment"]
DETAIL_COLS = ["layer", "K", "members", "count", "gene_total", "label_total", "method_total", "per_10k",
               "enrichment_source", "log2_fold_change_punkst", "log2_rate_ratio_pseudobulk"]
SHARE_REF = (0.05, 0.10, 0.20, 0.50, 1.00)   # size legend steps
VLIM = 6.0                                   # colour limit of log2 enrichment (values beyond take the end colours)
CELL_MM = 2.9                                # mm per gene column / label row
S_MAX = 56.0                                 # source: scatter size (pt^2) of a 100% dot at a 2.9 mm cell
DOT_FILL = math.sqrt(S_MAX) / 72 * 25.4 / CELL_MM   # 100% dot diameter / cell (~0.91; dot_matrix's own is 0.95)
PSEUDO = 0.5                                 # pseudocount of the pseudobulk rate ratio
OTHER_K = -2                                 # K of the lumped 'All other ...' row
OTHER_TOKEN = "others"                       # --rows token for that row
EDGE = "#555555"                             # dot and legend-dot outline
CHIP_EDGE = "#333333"                        # colour chip outline
SEP = "#c8c8c8"                              # theme separators
BRACKET = "#333333"                          # theme brackets
SIZE_TITLE = "Share of gene's\nmolecules\n(within method)"
# the colour-bar title: "log" with a subscript 2 (mathtext, set in the text font by \mathregular)
CBAR_TITLE = "log$_\\mathregular{2}$ enrichment\nvs other labels\n(within method)"
MINUS = "−"                             # a true minus sign in the colour-bar tick labels
ROW_PAD_MM = 9 / 72 * 25.4                   # row names end this far left of the plot (their tick pad, 9 pt)
TITLE_ALIGNS = ("left", "right")             # block titles: from the figure's left edge, or ending at the row names
SRC_PUNKST = "punkst_fold_change"
SRC_RATIO = "pseudobulk_rate_ratio"


# ---------------------------------------------------------------- inputs

def _k(c):
    """Column label -> int K when it is one (pseudobulk columns '0'..'n-1'), else the string."""
    s = str(c).strip()
    return int(s) if re.fullmatch(r"-?\d+", s) else s


def read_pseudobulk(paths):
    """Gene x label counts from one or several pseudobulk tables (`cartoagent pseudobulk`: gene 0 .. n-1; punkst
    `Feature 0 ..` copies and other gene-indexed tables also work: the first column is the gene). Several tables
    are summed (genes and labels outer-joined, missing = 0). Non-numeric columns are dropped; duplicate gene rows
    are summed. Columns are int K where the header is an integer."""
    if isinstance(paths, (str, Path)):
        paths = [paths]
    out = None
    for p in paths:
        if not Path(p).exists():
            raise DotplotError(f"pseudobulk table not found: {p}")
        df = counts_frame(read_tsv(p), p)
        out = df if out is None else out.add(df, fill_value=0.0)
    return out.fillna(0.0)


def counts_frame(df, what):
    """Gene x label counts (floats; columns int K where the header is an integer) of one gene-first table read
    already (`what` names it in a sentence): the first column is the gene, non-numeric columns are dropped,
    duplicate gene rows are summed."""
    if df.shape[1] < 2:
        raise DotplotError(f"{what}: not a pseudobulk table (expected gene followed by label columns)")
    gene_col = df.columns[0]
    df = df.set_index(df[gene_col].astype(str)).drop(columns=[gene_col])
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.loc[:, df.notna().any(axis=0)].fillna(0.0).astype(float)
    if df.shape[1] == 0:
        raise DotplotError(f"{what}: no numeric label columns")
    df.columns = [_k(c) for c in df.columns]
    df = df.groupby(level=0).sum()
    return df


def layer_key(s):
    return str(s).strip().lower().replace("_", "-")


def read_markers(path, layer=None, warn=_note):
    """{(gene, K): fold_change} of a 1-vs-rest markers table (`cartoagent markers`, punkst de-chisq; columns K gene
    fold_change, optional layer). With a layer column, the rows of `layer` (any spelling; a table holding one layer
    is used for any block with a warning when the ids differ). Compare tables (`markers --compare/--rest`) are not
    1-vs-rest and are refused. The first row of a repeated (gene, K) wins."""
    if not Path(path).exists():
        raise DotplotError(f"markers table not found: {path}")
    mk = read_tsv(path)
    need = [c for c in ("K", "gene", "fold_change") if c not in mk.columns]
    if need:
        raise DotplotError(f"{path}: not a markers table, missing columns {need} (expected the "
                               "`cartoagent markers` table: layer K name rank gene fold_change ...)")
    if {"label_a", "label_b"} & set(mk.columns):
        raise DotplotError(f"{path}: a compare table (`markers --compare/--rest`) is not a 1-vs-rest table; "
                               "give the 1-vs-rest markers table of the same scope")
    if layer is not None and "layer" in mk.columns:
        lays = list(dict.fromkeys(mk["layer"].astype(str)))
        sel = mk["layer"].astype(str).map(layer_key) == layer_key(layer)
        if sel.any():
            mk = mk[sel]
        elif len(lays) == 1:
            warn("%s: markers of layer '%s' used for block layer '%s'", path, lays[0], layer)
        else:
            raise DotplotError(f"{path}: no rows of layer '{layer}' (have {', '.join(lays)})")
    out = {}
    for g, k, f in zip(mk["gene"].astype(str), mk["K"], mk["fold_change"]):
        try:
            key = (g, int(k))
        except (TypeError, ValueError):
            key = (g, str(k))
        if key not in out and pd.notna(f):
            out[key] = float(f)
    return out


TEXT_COLS = ("block", "label", "theme")      # columns whose text may hold a line break


def breaks_as_text(tab):
    """A copy of the table with every line break in a name written as the two characters \\n, so that each row
    of the saved table is one line (a line break inside a quoted field breaks simple readers)."""
    tab = tab.copy()
    for c in TEXT_COLS:
        if c in tab.columns:
            tab[c] = tab[c].map(lambda v: v.replace("\n", "\\n") if isinstance(v, str) else v)
    return tab


def text_as_breaks(tab):
    """The reverse of `breaks_as_text`, for a table read back with --tidy."""
    for c in TEXT_COLS:
        if c in tab.columns:
            tab[c] = tab[c].map(lambda v: v.replace("\\n", "\n") if isinstance(v, str) else v)
    return tab


def parse_genes(spec):
    """'THEME:G1,G2;THEME2:G3' -> [(theme, [genes])]. A part without 'THEME:' has the theme '' (no bracket)."""
    out = []
    for part in str(spec).split(";"):
        part = part.strip()
        if not part:
            continue
        theme, sep, genes = part.rpartition(":") if ":" in part else ("", "", part)
        gs = [g.strip() for g in genes.split(",") if g.strip()]
        if not gs:
            raise DotplotError(f"--genes: theme '{theme}' lists no genes ('{part}')")
        out.append((theme.strip().replace("\\n", "\n"), gs))
    return _check_themes(out, "--genes")


def read_genes_tsv(path):
    """A TSV with `gene` and optional `theme` columns -> [(theme, [genes])] in file order (themes contiguous by
    first appearance)."""
    if not Path(path).exists():
        raise DotplotError(f"--genes-tsv not found: {path}")
    t = read_tsv(path)
    if "gene" not in t.columns:
        raise DotplotError(f"{path}: needs a `gene` column (and optionally `theme`)")
    themes = t["theme"].fillna("").astype(str) if "theme" in t.columns else pd.Series("", index=t.index)
    out = {}
    for g, th in zip(t["gene"].astype(str).str.strip(), themes.str.strip().str.replace("\\n", "\n", regex=False)):
        if g:
            out.setdefault(th, []).append(g)
    return _check_themes(list(out.items()), path)


def _check_themes(blocks, what):
    seen, dup = set(), []
    for _, gs in blocks:
        for g in gs:
            if g in seen:
                dup.append(g)
            seen.add(g)
    if dup:
        raise DotplotError(f"{what}: gene(s) listed twice: {', '.join(dict.fromkeys(dup))}")
    if not seen:
        raise DotplotError(f"{what}: no genes")
    return blocks


# ---------------------------------------------------------------- metrics

def method_metrics(pb, rows, genes, fold=None, pseudo=PSEUDO):
    """Per row x gene of one method (pb: gene x label counts of ONE method in ONE scope).

    rows: [{'K': row key, 'members': [label K, ...]}]; a row's counts are the sum of its members' columns (one
    label: members [K]; a label group or the lumped 'All other' row: several). fold: {(gene, K): punkst fold
    change}, used for single-label rows only. Returns a DataFrame row K gene count gene_total label_total
    method_total share_within_method per_10k log2_enrichment enrichment_source log2_fold_change_punkst
    log2_rate_ratio_pseudobulk, rows x genes in the given order; `row` is the row's position in `rows` (unique,
    unlike K: a group row's K may equal a label's). Genes absent from pb get NaN share and enrichment (no dot)."""
    fold = fold or {}
    gene_tot = pb.sum(axis=1)
    lab_tot = pb.sum(axis=0)
    N = float(lab_tot.sum())
    present = pd.Index(genes).isin(pb.index)
    cg = gene_tot.reindex(genes).fillna(0.0)
    recs = []
    for ri, r in enumerate(rows):
        mem = [m for m in r["members"] if m in pb.columns]
        c = pb[mem].sum(axis=1).reindex(genes).fillna(0.0) if mem else pd.Series(0.0, index=genes)
        nk = float(lab_tot[mem].sum()) if mem else 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.log2(((c + pseudo) / (nk + pseudo)) / ((cg - c + pseudo) / (N - nk + pseudo)))
        single = len(r["members"]) == 1 and r["K"] != OTHER_K
        for gi, g in enumerate(genes):
            fc = fold.get((g, r["members"][0])) if single else None
            lfc = math.log2(max(fc, 1e-9)) if fc is not None else np.nan
            ok = bool(present[gi])
            share = (c[g] / cg[g] if cg[g] > 0 else 0.0) if ok else np.nan
            rr = float(ratio[g]) if ok else np.nan
            recs.append({"row": ri, "K": r["K"], "gene": g, "count": float(c[g]) if ok else np.nan,
                         "gene_total": float(cg[g]) if ok else np.nan, "label_total": nk, "method_total": N,
                         "share_within_method": share,
                         "per_10k": (1e4 * c[g] / nk if nk > 0 else 0.0) if ok else np.nan,
                         "log2_enrichment": lfc if fc is not None else rr,
                         "enrichment_source": SRC_PUNKST if fc is not None else (SRC_RATIO if ok else ""),
                         "log2_fold_change_punkst": lfc, "log2_rate_ratio_pseudobulk": rr})
    return pd.DataFrame(recs)


def theme_of(gene_blocks):
    return {g: th for th, gs in gene_blocks for g in gs}


OTHER_MEASURES = ("A table with other measures (for example the share of all molecules in the region) cannot be "
                  "redrawn as a marker dot plot: compute it with --block.")
SHARE_TOL = 1e-4     # a share against count / gene_total (the table is written with 6 significant digits)
SUM_TOL = 1e-3       # the shares of one gene in one block against 1


def _members(v):
    return [x.strip() for x in str(v).split(",") if x.strip()]


def check_shares(tab, what="tidy table"):
    """The dot sizes are what the figure says they are: share_within_method = the share of the gene's molecules
    that the label holds within its method.

    - Every share lies in 0..1.
    - With the columns count and gene_total: share = count / gene_total (0 when the gene has no molecules).
    - Per block and gene the shares do not add up above 1, and add up to 1 when the block shows every molecule of
      the method: it has an 'All other ...' row (K = OTHER_K), or its rows' label_total add up to method_total.
      A gene without molecules in the method adds up to 0. A block whose rows share labels (a label that is also
      in a group row, known from the members column) counts molecules twice on purpose and is not summed.
    Genes absent from a block (empty share) are skipped."""
    share = pd.to_numeric(tab["share_within_method"], errors="coerce")

    def _where(i):
        return f"{tab['gene'].iloc[i]} in '{tab['label'].iloc[i]}' (block '{tab['block'].iloc[i]}')"

    off = np.flatnonzero(((share < -SHARE_TOL) | (share > 1 + SHARE_TOL)).to_numpy())
    if len(off):
        raise DotplotError(f"{what}: share_within_method must lie between 0 and 1 (the share of a gene's "
                               f"molecules that one label holds), but it is {share.iloc[off[0]]:g} for "
                               f"{_where(off[0])}. {OTHER_MEASURES}")
    if {"count", "gene_total"} <= set(tab.columns):
        c = pd.to_numeric(tab["count"], errors="coerce")
        t = pd.to_numeric(tab["gene_total"], errors="coerce")
        want = (c / t).where(t > 0, 0.0)
        bad = np.flatnonzero((share.notna() & c.notna() & t.notna() & ((share - want).abs() > SHARE_TOL)).to_numpy())
        if len(bad):
            i = bad[0]
            raise DotplotError(f"{what}: share_within_method is not count / gene_total in {len(bad)} row(s); "
                                   f"the first is {_where(i)}: {share.iloc[i]:g}, but {c.iloc[i]:g} / "
                                   f"{t.iloc[i]:g} = {want.iloc[i]:g}. {OTHER_MEASURES}")
    for b, tb in tab.assign(_share=share).groupby("block", sort=False):
        first = tb.drop_duplicates("label")
        if "members" in tb.columns:
            mem = [m for v in first["members"] for m in _members(v)]
            if len(mem) != len(set(mem)):
                continue
        sums = tb.groupby("gene", sort=False)["_share"].sum(min_count=1).dropna()
        over = sums[sums > 1 + SUM_TOL]
        if len(over):
            raise DotplotError(f"{what}: in block '{b}' the shares of {over.index[0]} add up to "
                                   f"{over.iloc[0]:.3g}, more than 1. The rows of a block cannot hold more than all "
                                   f"of a gene's molecules. {OTHER_MEASURES}")
        whole = ((pd.to_numeric(first["K"], errors="coerce") == OTHER_K).any() if "K" in tb.columns
                 else first["label"].astype(str).str.startswith("All other").any())
        if not whole and {"label_total", "method_total"} <= set(tb.columns):
            lt = pd.to_numeric(first["label_total"], errors="coerce").sum()
            mt = pd.to_numeric(first["method_total"], errors="coerce").max()
            whole = bool(mt > 0 and abs(lt - mt) <= SUM_TOL * mt)
        if whole:
            short = sums[((sums - 1).abs() > SUM_TOL) & (sums > SUM_TOL)]
            if len(short):
                raise DotplotError(f"{what}: in block '{b}' the shares of {short.index[0]} add up to "
                                       f"{short.iloc[0]:.3g}, not 1, although the block shows every label (or has "
                                       f"an 'All other ...' row). {OTHER_MEASURES}")
    return tab


def check_tidy(tab, what="tidy table"):
    """The tidy columns are present, the shares are shares within the method (check_shares), and each row of a
    block is one label text: rows are drawn by their label, so two rows reading the same (or one label x gene
    given twice) would be merged into one row."""
    miss = [c for c in TIDY_COLS if c not in tab.columns]
    if miss:
        raise DotplotError(f"{what}: this is not a marker dot plot table: it has no column "
                               f"{', '.join(miss)} (the columns needed are {' '.join(TIDY_COLS)}). {OTHER_MEASURES}")
    lab = tab["label"].astype(str)
    dup = tab.assign(label=lab).duplicated(["block", "label", "gene"], keep=False)
    keys = [c for c in ("K", "members") if c in tab.columns]
    clash = []
    if keys:   # one label text standing for different rows (K / members) of a block
        kk = tab[keys].astype(str).agg("|".join, axis=1)
        n = pd.DataFrame({"block": tab["block"], "label": lab, "key": kk}).groupby(
            ["block", "label"], sort=False)["key"].nunique()
        clash = [f"{b}: {lbl}" for (b, lbl), v in n.items() if v > 1]
    if dup.any() or clash:
        which = clash or list(dict.fromkeys(f"{b}: {lbl}" for b, lbl in zip(tab.loc[dup, "block"], lab[dup])))
        raise DotplotError(f"{what}: several rows of a block read the same label ({'; '.join(which[:5])}); "
                               "give each row its own label text (e.g. --label-mode K:name or members:name)")
    return check_shares(tab, what)


# ---------------------------------------------------------------- drawing

def _ordered(seq):
    return list(dict.fromkeys(seq))


class _Measure:
    """Text widths in mm at the output dpi (one probe figure for all measurements)."""

    def __init__(self):
        import matplotlib.pyplot as plt
        self.fig = plt.figure(figsize=(2, 1))
        self.r = self.fig.canvas.get_renderer()

    def __call__(self, s, fs, **kw):
        t = self.fig.text(0, 0, s, fontsize=fs, **kw)
        w = t.get_window_extent(renderer=self.r).width / self.fig.dpi * 25.4
        t.remove()
        return w

    def close(self):
        import matplotlib.pyplot as plt
        plt.close(self.fig)


HDR_MIN_FS = 4.6     # smallest theme header font (pt)
HDR_GAP_MM = 0.6     # least free space between neighbouring theme headers
HEADING_MODES = ("raise", "level")   # --theme-headings: raise a header that runs into another / keep all level
HDR_LEVEL_GAP_MM = 0.3   # least free space between level headers (about half a space at 6 pt)
# --theme-valign: edge = the lowest edge of each heading's letters on one line (as before); bottom = the last lines
# of all headings on one base line; top = the first lines on one base line
HEADING_VALIGNS = ("edge", "bottom", "top")
HEADING_WRAPS = ("auto", "none")    # --theme-wrap: wrap a heading wider than its columns / never wrap it


def _wrap_pieces(text):
    """A theme name cut where a line may break: at a space (the space is dropped) or after '/' (the '/' stays at
    the end of its line). [(piece, joiner to the next piece)]. A '/' standing alone ('A / B') stays with the word
    before it."""
    pieces = []
    for word in text.split():
        parts = [p for p in re.split(r"(?<=/)", word) if p]
        if word == "/" and pieces:
            prev, _ = pieces[-1]
            pieces[-1] = (prev + " /", " ")
            continue
        for i, part in enumerate(parts):
            pieces.append((part, "" if i < len(parts) - 1 else " "))
    return pieces


def wrap_heading(text, width_mm, fs, text_mm):
    """The lines of a theme heading that fill at most `width_mm` each (greedy; never shrunk). A piece that is
    wider than `width_mm` by itself gets a line of its own and stays wider."""
    lines, cur = [], ""
    for piece, joiner in _wrap_pieces(text):
        trial = cur + piece
        if cur and text_mm(trial.rstrip(), fs) > width_mm:
            lines.append(cur.rstrip())
            trial = piece
        cur = trial + joiner
    if cur.strip():
        lines.append(cur.rstrip())
    return lines or [text]


HDR_MAX_SHIFT = 0.5      # a level heading moves sideways by at most this share of its bracket (`span`, mm): its
#                          centre stays over its own columns
_WALL = 1e9              # weight of the plot's edges in _spread: they do not move (within 1e-3 mm)


def _spread(heads, gap, lo, hi):
    """Centres (mm) that keep neighbouring level headings `gap` apart, each moved sideways as little as possible
    (least squares over the moves, ordered: pool adjacent violators), so that a heading may lean over a neighbour
    that has room on one side only. The plot's edges (lo, hi mm; or a heading's own centred edge when that is
    already further out) do not move. None when that would move a heading by more than HDR_MAX_SHIFT of its
    bracket (`span`, mm: the centre of a heading stays over its own columns), or past an edge: the headings do
    not fit side by side."""
    if len(heads) < 2:
        return None
    left = min(lo, heads[0]["cx"] - heads[0]["w"] / 2)
    right = max(hi, heads[-1]["cx"] + heads[-1]["w"] / 2)
    # the items in order (position, weight, least distance to the previous one): left edge, headings, right edge
    items = [(left, _WALL, 0.0), (heads[0]["cx"], 1.0, heads[0]["w"] / 2)]
    items += [(b["cx"], 1.0, (a["w"] + b["w"]) / 2 + gap) for a, b in zip(heads, heads[1:])]
    items.append((right, _WALL, heads[-1]["w"] / 2))
    off, d = [], 0.0
    for _, _, dist in items:
        d += dist
        off.append(d)
    pools = []                                      # [weighted sum, weight, count]: y = x - offset, non-decreasing
    for (x, wt, _), o in zip(items, off):
        pools.append([(x - o) * wt, wt, 1])
        while len(pools) > 1 and pools[-2][0] / pools[-2][1] > pools[-1][0] / pools[-1][1]:
            s, wt2, c = pools.pop()
            pools[-1][0] += s
            pools[-1][1] += wt2
            pools[-1][2] += c
    fit = [s / wt for s, wt, c in pools for _ in range(c)]
    xs = [f + o for f, o in zip(fit, off)]
    if abs(xs[0] - left) > 1e-3 or abs(xs[-1] - right) > 1e-3:
        return None                                 # the headings are wider than the room between the edges
    xs = xs[1:-1]
    if any(abs(x - h["cx"]) > HDR_MAX_SHIFT * h["span"] + 1e-9 for h, x in zip(heads, xs)):
        return None
    return xs


def _level_headers(out, gene_blocks, cell, fs, text_mm, hdr_pad, wrap="auto"):
    """--theme-headings level: every header on the base line, in the font size given (never shrunk), centred over
    its columns. A header with its own line breaks keeps them. Any other header wider than its columns wraps (at
    spaces or after '/') onto as many lines as it needs, growing upward. A header that cannot be made as narrow as
    its columns (one long word over one or two columns) reaches over its neighbours' columns, and those
    neighbours wrap narrower to leave it room. When headings still run into each other, they move sideways (each
    so far that its centre stays over its own columns, never past the plot's edges; _spread), so that a heading leans over a
    neighbour that has room on one side only; the move is `shift_mm`. Fills `out` and returns [(header, the
    neighbour it ran into)] of the headers for which neither wrapping nor moving made room: they are to be
    raised, and the others are laid out without them. wrap 'none': no header is wrapped (a header keeps its own
    line breaks only)."""
    gap = HDR_LEVEL_GAP_MM + hdr_pad                # least free space between two neighbours
    n_cols = sum(len(gs) for _, gs in gene_blocks)
    drawn = n_cols / (n_cols + 0.2)                 # drawn mm per layout mm (plot_dotplot: xlim -0.1 .. n + 0.1)
    xs, heads = 0, []
    for th, gs in gene_blocks:
        x0, x1 = xs + 0.1, xs + len(gs) - 0.1
        xs += len(gs)
        if not th:
            continue
        given = "\n" in th
        fixed = given or wrap == "none"             # its lines are the ones in its name
        # the narrowest the header can be: its widest given line, or its widest piece between two break points
        need = max(text_mm(t, fs) for t in (th.split("\n") if fixed else [q for q, _ in _wrap_pieces(th)] or [th]))
        heads.append({"x0": x0, "x1": x1, "cx": ((x0 + x1) / 2 + 0.1) * cell, "text": th, "given": given,
                      "fixed": fixed,
                      "own": len(gs) * cell - gap,      # headers that keep to this width never meet
                      "need": need})

    def lay(h, width):
        h["lines"] = h["text"].split("\n") if h["fixed"] else wrap_heading(h["text"], width, fs, text_mm)
        h["w"] = max(text_mm(t, fs) for t in h["lines"])

    def arrange(low):
        """Lay the level headers out centred; returns the pairs of neighbours that run into each other."""
        for h in low:
            lay(h, max(h["own"], h["need"]))
        for i, h in enumerate(low):   # a neighbour reaches over this header's columns: wrap narrower for it
            if h["fixed"] or h["w"] > h["own"]:
                continue                            # its lines are fixed, or it is already as narrow as it can be
            room = min(2 * (abs(h["cx"] - o["cx"]) - gap) - o["w"] for o in low[max(i - 1, 0):i + 2] if o is not h) \
                if len(low) > 1 else h["w"]
            if room < h["w"]:
                lay(h, max(room, h["need"]))
        # (the layout's mm are a little wider than the drawn ones, by 1 / drawn: the axis spans the columns plus
        # 0.2; a plot of few columns can so draw two headings closer than laid out. Less than half the least
        # gap as drawn counts as running into each other too)
        return [(x, y) for x, y in zip(low, low[1:])
                if y["cx"] - y["w"] / 2 < x["cx"] + x["w"] / 2 + gap - 1e-6
                or y["cx"] * drawn - y["w"] / 2 < x["cx"] * drawn + x["w"] / 2 + gap / 2]

    def moves(low):
        """(headers as drawn, their moved centres or None): a whole space between the moved headings when there
        is room for it, else the least gap; measured as drawn, between the plot's edges."""
        true = [dict(h, cx=h["cx"] * drawn, span=(h["x1"] - h["x0"]) * cell * drawn) for h in low]
        return true, (_spread(true, HDR_GAP_MM + hdr_pad, 0.0, n_cols * cell)
                      or _spread(true, gap, 0.0, n_cols * cell))

    up = []
    while True:
        low = [h for h in heads if all(h is not u for u, _ in up)]
        hits = arrange(low)
        if not hits:
            break
        true, moved = moves(low)
        if moved is not None:                       # a heading leans over a neighbour that has room on one side
            for h, t, cx in zip(low, true, moved):
                h["shift"], h["cx"] = cx - t["cx"], cx / drawn
            break
        # of a pair, the one that reaches furthest past its own columns gives way. The first pair's, unless
        # raising another pair's lets every other heading stay level (so that no heading is raised for a lack
        # of room elsewhere in the row)
        losers = [(x, y) if x["w"] - x["own"] > max(y["w"] - y["own"], 0.0) else (y, x) for x, y in hits]
        pick = losers[0]
        for cand in losers[1:]:
            rest = [h for h in low if h is not cand[0]]
            if not arrange(rest) or moves(rest)[1] is not None:
                pick = cand
                break
        up.append(pick)
    for h, _ in up:
        lay(h, max(h["own"], h["need"]))
    made = {}
    for h in heads:
        made[id(h)] = {"x0": h["x0"], "x1": h["x1"], "label": "\n".join(h["lines"]), "fs": fs,
                       "left_mm": h["cx"] - h["w"] / 2, "right_mm": h["cx"] + h["w"] / 2,
                       "height_mm": len(h["lines"]) * fs * 25.4 / 72 * 1.05, "raise_mm": 0.0,
                       "given_lines": h["given"], "name": " ".join(h["text"].split()),
                       **({"shift_mm": h["shift"]} if h.get("shift") else {})}
        out.append(made[id(h)])
    return [(made[id(h)], made[id(o)]) for h, o in up]


def theme_headers(gene_blocks, cell, fs, text_mm, hdr_pad=0.0, mode="raise", min_fs=HDR_MIN_FS, wrap="auto",
                  warn=_note):
    """Theme header layout: [{x0, x1 (bracket ends, data units), label, fs, left_mm, right_mm (from the plot's left
    edge), height_mm, raise_mm}] for the
    themes with a name, and the extra top margin (mm) the raised headers need.

    As the source: a header wider than its bracket (+0.6 mm; minus hdr_pad) wraps once (at ' / ', else at the first
    space), then shrinks down to min_fs (HDR_MIN_FS; --theme-font-pt below it: that size). Added here: a header that still runs into the previous one (narrow
    themes of one or two genes) is raised above its neighbours, with a thin leader down to its bracket, so
    neighbouring headers never overlap.

    A header whose name holds a line break of its own ('Neonatal /\\nembryonic') keeps exactly those lines (it is
    never wrapped again, only shrunk) and stays level, without a leader: when it runs into a neighbour, the
    neighbour is raised instead. Only when two such headers side by side run into each other is the second one
    raised, since headers never overlap. Raised headers that would run into each other are stacked.

    mode 'level' (--theme-headings level): every header stays on the base line in the font size given; a header
    wider than its columns (less HDR_LEVEL_GAP_MM and hdr_pad) wraps at spaces or after '/' onto as many lines as it
    needs, growing upward, and the top margin grows with the tallest one. It is never shrunk. A header of one long
    word over one or two columns reaches over its neighbours' columns, and they wrap narrower to leave it room
    (_level_headers). Only when no wrapping makes room for two neighbours is one of them raised, with its leader,
    and a warning names it.

    wrap 'none' (--theme-wrap none): no header is wrapped by the layout (its own line breaks stay); in mode raise a
    header that does not fit is made smaller, then raised, and in mode level it is moved sideways or raised."""
    if mode not in HEADING_MODES:
        raise DotplotError(f"theme headings are {' or '.join(HEADING_MODES)}, not '{mode}'")
    if wrap not in HEADING_WRAPS:
        raise DotplotError(f"--theme-wrap is {' or '.join(HEADING_WRAPS)}, not '{wrap}'")
    out = []
    if mode == "level":
        up = []
        for h, other in _level_headers(out, gene_blocks, cell, fs, text_mm, hdr_pad, wrap=wrap):
            up.append(h)
            warn("--theme-headings level: the theme heading '%s' does not fit over its %d column(s) even "
                        "on several lines and would run into '%s', so it was raised above the others (it is "
                        "never made smaller by itself). To keep it level, give all theme headings a smaller font "
                        "with --theme-font-pt PT (now %g pt), or give the theme a shorter name, more columns or a "
                        "larger --cell-mm", h["name"], round(h["x1"] - h["x0"] + 0.2), other["name"], fs)
    else:
        up, xs = [], 0
        for th, gs in gene_blocks:
            x0, x1 = xs + 0.1, xs + len(gs) - 0.1
            xs += len(gs)
            if not th:
                continue
            avail = (x1 - x0) * cell + 0.6
            given = "\n" in th                          # the lines were chosen in the theme name
            label = th if given or wrap == "none" or text_mm(th, fs) <= avail - hdr_pad else \
                th.replace(" / ", "/\n", 1) if " / " in th else th.replace(" ", "\n", 1)
            lines = label.split("\n")
            widest = max(text_mm(line, fs) for line in lines)
            hfs = fs if widest <= avail else max(min_fs, fs * avail / widest)
            w = max(text_mm(line, hfs) for line in lines)
            cx = ((x0 + x1) / 2 + 0.1) * cell          # mm from the plot's left edge (xlim starts at -0.1)
            out.append({"x0": x0, "x1": x1, "label": label, "fs": hfs, "left_mm": cx - w / 2,
                        "right_mm": cx + w / 2, "height_mm": len(lines) * hfs * 25.4 / 72 * 1.05, "raise_mm": 0.0,
                        "given_lines": given})
    for i, h in enumerate(out if mode == "raise" else []):   # against every earlier header still at the base line
        hit = [o for o in out[:i] if o not in up and h["left_mm"] < o["right_mm"] + HDR_GAP_MM]
        if not hit:
            continue
        if not h["given_lines"] or any(o["given_lines"] for o in hit):
            up.append(h)                            # two headers with their own lines: the second gives way
        else:                                       # a header with its own lines stays low: raise the others
            up += hit
    low = [h for h in out if h not in up]
    for h in up:   # just above the tallest low header it would run into (left or right neighbour)
        near = [o["height_mm"] for o in low if o["left_mm"] < h["right_mm"] + HDR_GAP_MM
                and o["right_mm"] > h["left_mm"] - HDR_GAP_MM]
        h["raise_mm"] = max(near + [0.0]) + 0.3
    done = []
    for h in sorted(up, key=lambda o: o["left_mm"]):   # a raised header that runs into another raised one goes above it
        for o in done * (len(done) if mode == "level" else 1):   # (level: until it is clear of every one)
            if (o["left_mm"] < h["right_mm"] + HDR_GAP_MM and o["right_mm"] > h["left_mm"] - HDR_GAP_MM
                    and h["raise_mm"] < o["raise_mm"] + o["height_mm"] + 0.3
                    and o["raise_mm"] < h["raise_mm"] + h["height_mm"] + 0.3):
                h["raise_mm"] = o["raise_mm"] + o["height_mm"] + 0.3
        done.append(h)
    base = max((h["height_mm"] for h in out if not h["raise_mm"]), default=0.0)
    extra = max([h["raise_mm"] + h["height_mm"] - base for h in out if h["raise_mm"]] + [0.0])
    if mode == "level":   # the top margin holds two lines of headers; level headers of more lines need more
        extra += max(0.0, base - 2 * fs * 25.4 / 72 * 1.05)
    return out, extra


def _line_up_headings(fig, texts, hdrs, cell, valign):
    """Put the theme headings on base lines (--theme-valign bottom | top). As drawn by default, the lowest edge of
    every heading's letters is on one line, so a heading whose last line has letters that reach below the line
    (g, y, p, /) stands a little higher than one without. bottom: the last line of every heading that is not
    raised stands on one base line, as high as keeps the lowest letter of any of them where it was. top: their
    first lines stand on one base line, at the height of the first line of the tallest one; a heading of fewer
    lines is then higher above its bracket. A raised heading stays raised by the same amount above that base
    line. The lines of one heading keep matplotlib's spacing."""
    renderer = fig.canvas.get_renderer()
    k = 25.4 / fig.dpi                                 # mm per pixel of the layout
    rows = []
    for t in texts:
        try:
            lines = t._get_layout(renderer)[1]             # [(line, (width, ascent, descent), base line xy)]
            ys = [xy[1] for _, _, xy in lines]
            rows.append(((ys[0] - ys[-1]) * k, lines[-1][1][2] * k))   # (first over last base line, descent)
        except Exception:   # noqa: BLE001 - a heading that cannot be measured keeps its place
            return
    low = [r for r, h in zip(rows, hdrs) if not h["raise_mm"]] or rows
    base = 0.45 * cell + max(d for _, d in low)        # mm above the plot's top edge
    tallest = max(up for up, _ in low)
    for t, (up, _), h in zip(texts, rows, hdrs):
        y = base + h["raise_mm"]
        if valign == "top" and not h["raise_mm"]:
            y += tallest - up
        t.set_verticalalignment("baseline")
        t.set_y(-y / cell)


def _cbar_labels(vlim):
    """Tick labels of the colour bar, with true minus signs (U+2212), not hyphens."""
    v = float(vlim)
    return [f"<{MINUS}{v:g}", f"{MINUS}{v / 2:g}", "0", f"{v / 2:g}", f">{v:g}"]


def plot_dotplot(tab, title="", vlim=VLIM, cell_mm=CELL_MM, size_scale="sqrt", share_ref=SHARE_REF,
                 font_size=6.5, hdr_pad=0.0, size_title=SIZE_TITLE, cbar_title=CBAR_TITLE, block_title_align="left",
                 theme_headings="raise", theme_font_pt=None, theme_valign="edge", theme_wrap="auto",
                 style=None, warn=_note, scope_words=None):
    """Draw the manuscript dot plot from a tidy table (TIDY_COLS; order of first appearance = order of blocks,
    rows within a block, genes and themes). Returns (fig, info) with info {width_mm, height_mm, genes, themes,
    blocks: [(title, [labels])], side_legend}.

    Layout (ported from the Fig. 2b dot plot): one axes per block, stacked with a 4.2 mm gap; a bold block title
    above each block at the left edge; row labels with a colour chip beside them; theme brackets and headers above
    the first block (a header that does not fit wraps once, then shrinks to >= 4.6 pt; hdr_pad = mm of free space
    required around each header) and light separators between themes; italic gene names rotated under the last
    block; the size legend and the colour bar at the right (side by side when the plot is short).
    block_title_align 'right': each block title ends where the row names end (right-aligned with them) instead of
    starting at the figure's left edge; the left margin grows when a title is wider than the row names.
    theme_headings 'level': every theme header on one base line, long ones wrapped onto more lines, never shrunk
    (theme_headers). theme_font_pt: the font size of the theme headers alone (default None: font_size - 0.5); a
    larger one adds its extra height to the top margin. theme_valign: how headings of one and of more lines line
    up (HEADING_VALIGNS; _line_up_headings); theme_wrap 'none': the layout wraps no heading. scope_words: the words
    that replace 'within method' in the two legend titles (e.g. 'inside the regions'; default None: unchanged)."""
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    if theme_font_pt is not None and not float(theme_font_pt) > 0:
        raise DotplotError(f"--theme-font-pt must be a positive size in points, not {theme_font_pt}")
    if theme_headings not in HEADING_MODES:
        raise DotplotError(f"theme headings are {' or '.join(HEADING_MODES)}, not '{theme_headings}'")
    if block_title_align not in TITLE_ALIGNS:
        raise DotplotError(f"block titles are aligned {' or '.join(TITLE_ALIGNS)}, not '{block_title_align}'")
    if theme_valign not in HEADING_VALIGNS:
        raise DotplotError(f"--theme-valign is {', '.join(HEADING_VALIGNS)}, not '{theme_valign}'")
    if theme_wrap not in HEADING_WRAPS:
        raise DotplotError(f"--theme-wrap is {' or '.join(HEADING_WRAPS)}, not '{theme_wrap}'")
    check_tidy(tab)
    if scope_words:
        size_title = size_title.replace("within method", scope_words)
        cbar_title = cbar_title.replace("within method", scope_words)
    fs = float(font_size)
    small = fs - 0.5
    (style or figstyle.style)(fs)
    plt.rcParams.update({"xtick.labelsize": fs, "ytick.labelsize": fs, "legend.fontsize": small,
                         "legend.title_fontsize": small, "xtick.major.size": 2, "ytick.major.size": 2})
    tab = tab.copy()
    tab["label"] = tab["label"].astype(str)
    tab["theme"] = tab["theme"].fillna("").astype(str)
    genes = _ordered(tab["gene"])
    th_of = {g: t for g, t in zip(tab["gene"], tab["theme"])}
    themes = _ordered(th_of[g] for g in genes)
    gene_blocks = [(th, [g for g in genes if th_of[g] == th]) for th in themes]
    genes = [g for _, gs in gene_blocks for g in gs]          # theme-contiguous
    blocks = []
    for b in _ordered(tab["block"]):
        tb = tab[tab["block"] == b]
        labs = _ordered(tb["label"])
        colour = {lab: tb.loc[tb["label"] == lab, "colour"].iloc[0] for lab in labs}
        blocks.append((str(b), labs, colour, tb))
    n_rows = sum(len(labs) for _, labs, _, _ in blocks)
    n_g = len(genes)
    if not n_rows or not n_g:
        raise DotplotError("nothing to draw: the dot plot has no rows or no genes")

    text_mm = _Measure()
    cell = float(cell_mm)
    right_leg, top, gap = 19.0, 7.5, 4.2
    bottom = max(16.0, max(text_mm(g, fs, fontstyle="italic") for g in genes) + 3.0)
    plot_w = n_g * cell
    names_all = [lab for _, labs, _, _ in blocks for lab in labs]
    lab_w = max(text_mm(n, fs) for n in names_all) + 9 / 72 * 25.4 + 1.0
    hfs = small if theme_font_pt is None else float(theme_font_pt)
    hdrs, raise_mm = theme_headers(gene_blocks, cell, hfs, text_mm, hdr_pad, mode=theme_headings,
                                   min_fs=HDR_MIN_FS if theme_font_pt is None else min(HDR_MIN_FS, hfs),
                                   wrap=theme_wrap, warn=warn)
    top += raise_mm
    if hfs > small:   # the top margin holds two lines of headers at the default size: add what larger ones need
        top += 2 * (hfs - small) * 25.4 / 72 * 1.05
    # the bold block title may reach 0.3 x plot width into the area above the plot, but must end before the first
    # theme header and before the first bracket line (0.2 cell in, ~0.7 mm above the plot, level with the title)
    title_w = max(text_mm(b, fs, fontweight="bold") for b, *_ in blocks)
    h0 = hdrs[0] if hdrs and hdrs[0]["x0"] < 0.2 else None      # a header over the first theme
    hdr_x0 = h0["left_mm"] if h0 else plot_w
    # (the source clipped hdr_x0 - 1 at 0; a header wider than its bracket can start left of the plot, so here the
    # title then moves left of it instead of running into it)
    if block_title_align == "right":   # the title ends at the row names' right edge: it needs its whole width there
        left = 1.0 + max(lab_w, title_w + ROW_PAD_MM)
    else:
        left = 1.0 + max(lab_w, title_w - min(plot_w * 0.3, hdr_x0 - 1.0, 0.2 * cell - 0.6))
    height = top + bottom + n_rows * cell + gap * (len(blocks) - 1)
    # the stacked legends need ~ 53 mm; a short plot gets the colour bar beside the size legend instead
    side = height < 55.0
    if side:
        right_leg = 38.0
        height = max(height, top + 34.0 + 2.0)
        bottom = height - top - n_rows * cell - gap * (len(blocks) - 1)
    width = left + plot_w + right_leg + 1.0
    fig = plt.figure(figsize=figstyle.mm(width, height))

    norm_v = float(vlim)
    y_cursor = height - top
    axes, to_s = [], None
    gi = {g: i for i, g in enumerate(genes)}
    for bi, (b, labs, colour, t) in enumerate(blocks):
        nr = len(labs)
        h = nr * cell
        ax = fig.add_axes([left / width, (y_cursor - h) / height, plot_w / width, h / height])
        axes.append(ax)
        y_cursor -= h + gap
        ri = {k: i for i, k in enumerate(labs)}
        col = np.full((nr, n_g), np.nan)
        size = np.full((nr, n_g), np.nan)
        for lab, g, s, e in zip(t["label"], t["gene"], t["share_within_method"], t["log2_enrichment"]):
            col[ri[lab], gi[g]] = float(e) if pd.notna(e) else np.nan
            size[ri[lab], gi[g]] = max(float(s), 0.0) if pd.notna(s) else np.nan
        sc, to_s0, _ = figstyle.dot_matrix(ax, col, size, vmax=norm_v, smax=1.0, cell_mm=cell, grid=False, edge=EDGE,
                                    edge_lw=0.25, scale=size_scale)
        # the source's dot size: a 100% dot is S_MAX pt^2 at 2.9 mm (DOT_FILL of the cell; dot_matrix fills 0.95)
        k_s = (cell * DOT_FILL / 25.4 * 72) ** 2 / float(to_s0(1.0))
        sc.set_sizes(sc.get_sizes() * k_s)
        to_s = (lambda f, k: (lambda v: f(v) * k))(to_s0, k_s)
        for c in ax.collections:
            c.set_zorder(3)
        # source coordinates (dots at integers, xlim -0.6..n-0.4) shifted by +0.5 to dot_matrix's cell centres
        ax.set_xlim(-0.1, n_g + 0.1)
        ax.set_ylim(nr, 0)
        ax.set_yticks(np.arange(nr) + 0.5)
        ax.set_yticklabels(labs)
        ax.tick_params(axis="y", length=0, pad=9.0)
        sw = 1.9 / cell                      # colour chip side in data units (1.9 mm)
        for i, k in enumerate(labs):
            ax.add_patch(mpl.patches.Rectangle((-0.1 - 0.5 / cell - sw, i + 0.5 - sw / 2), sw, sw,
                                               transform=ax.transData, facecolor=colour[k], edgecolor=CHIP_EDGE,
                                               linewidth=0.3, clip_on=False))
        xs = 0
        for _, gs in gene_blocks[:-1]:
            xs += len(gs)
            ax.axvline(xs, color=SEP, lw=0.4, zorder=1)
        ax.grid(False)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.set_xticks(np.arange(n_g) + 0.5)
        if bi == len(blocks) - 1:
            ax.set_xticklabels(genes, rotation=90, fontstyle="italic")
            ax.tick_params(axis="x", length=1.5, pad=1)
        else:
            ax.set_xticklabels([])
            ax.tick_params(axis="x", length=0)
        right = block_title_align == "right"
        fig.text((left - ROW_PAD_MM if right else 1.0) / width, (y_cursor + gap + h + 0.35) / height, b,
                 ha="right" if right else "left", va="bottom", fontsize=fs, fontweight="bold")
    ax0 = axes[0]
    heading_texts = []
    for h_ in hdrs:
        ax0.annotate("", xy=(h_["x0"], -0.25), xytext=(h_["x1"], -0.25), xycoords="data", annotation_clip=False,
                     arrowprops=dict(arrowstyle="-", lw=0.5, color=BRACKET))
        xc = (h_["x0"] + h_["x1"]) / 2 + h_.get("shift_mm", 0.0) / (plot_w / (n_g + 0.2))   # (mm as drawn)
        heading_texts.append(ax0.text(xc, -0.45 - h_["raise_mm"] / cell, h_["label"], ha="center", va="bottom",
                                      fontsize=h_["fs"], linespacing=0.95))
        if h_["raise_mm"]:   # a raised header: a thin leader down to its bracket
            ax0.plot([xc, xc], [-0.25, -0.4 - h_["raise_mm"] / cell], color=BRACKET, lw=0.3, clip_on=False)
    text_mm.close()
    if theme_valign != "edge":
        _line_up_headings(fig, heading_texts, hdrs, cell, theme_valign)
    if title:
        fig.text(1.0 / width, 1 - 1.0 / height, title, ha="left", va="top", fontsize=fs, fontstyle="italic")

    # legends: dot size (the same to_s as the dots), colour bar
    lx = (width - right_leg + 1.5) / width
    lax = fig.add_axes([lx, (height - top - 30) / height, (right_leg - 3) / width, 28 / height])
    lax.axis("off")
    hs = figstyle.size_handles(list(share_ref), lambda v: float(to_s(v)), fmt="{:.0%}", face="#9a9a9a", edge=EDGE,
                        lw=0.25)
    for h_, v in zip(hs, share_ref):
        h_.set_label(f"{v * 100:g}%")
    lax.legend(handles=hs, title=size_title, loc="upper left", frameon=False, labelspacing=0.55,
               handletextpad=0.4, borderpad=0, title_fontsize=small, fontsize=small, alignment="left")
    cy = max(2.0, min(bottom + 1.0, height - top - 53.0))
    if side:                                   # colour bar beside the size legend, same top
        lx = (width - right_leg + 1.5 + 19.0) / width
        cy = height - top - 30.0
    cax = fig.add_axes([lx, cy / height, 2.2 / width, 14 / height])
    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-norm_v, norm_v), cmap=figstyle.cmap(figstyle.DIV_CMAP))
    cb = fig.colorbar(sm, cax=cax, ticks=[-norm_v, -norm_v / 2, 0, norm_v / 2, norm_v])
    cb.ax.set_yticklabels(_cbar_labels(norm_v))
    cb.ax.tick_params(labelsize=small, length=1.5, width=0.4, pad=1)
    cb.outline.set_linewidth(0.4)
    fig.text(lx, (cy + 15.0) / height, cbar_title, fontsize=small, ha="left", va="bottom", linespacing=1.0)
    info = {"width_mm": round(width, 2), "height_mm": round(height, 2), "genes": genes,
            "themes": [th for th, _ in gene_blocks], "blocks": [(b, labs) for b, labs, _, _ in blocks],
            "side_legend": side, "theme_font_pt": hfs,
            "raised_themes": [" ".join(h_["label"].split()) for h_ in hdrs if h_["raise_mm"]]}
    return fig, info


# ---------------------------------------------------------------- block specs, rows and the tidy table

def parse_block(spec):
    """'TITLE=LAYER:PB.tsv[,PB2.tsv][:MARKERS.tsv]' -> (title, layer, [pb paths], markers path or None). The
    paths must not contain '=' or ':'."""
    title, sep, rest = str(spec).rpartition("=")   # the last '=': a title may hold one ('K = 48')
    if not sep:
        title, rest = "", str(spec)
    parts = rest.split(":")
    if len(parts) not in (2, 3) or not parts[0].strip() or not parts[1].strip():
        raise DotplotError(f"--block needs TITLE=LAYER:PB.tsv[:MARKERS.tsv], got '{spec}'")
    layer = parts[0].strip()
    pbs = [x.strip() for x in parts[1].split(",") if x.strip()]
    mk = parts[2].strip() if len(parts) == 3 and parts[2].strip() else None
    return (title.strip() or layer), layer, pbs, mk


def parse_rows(specs):
    """--rows values -> {key: [tokens]} (a repeated key appends)."""
    out = {}
    for spec in specs or []:
        key, sep, toks = str(spec).partition(":")
        if not sep or not key.strip():
            raise DotplotError(f"--rows needs KEY:K,K[,others], got '{spec}'")
        out.setdefault(key.strip(), [])
        out[key.strip()] += [t.strip() for t in toks.split(",") if t.strip()]
    return out


def others_name(layer, given=None):
    if given:
        return given
    lid = layer_key(layer)
    return "All other programs" if re.match(r"^t\d+-f\d+", lid) or "lda" in lid else "All other labels"


def size_ref(spec):
    """'5,10,20' (percentages) -> [0.05, 0.10, 0.20], the dot sizes of the size legend."""
    refs = [float(x.strip()) for x in str(spec).split(",") if x.strip()] if spec else []
    if not refs or any(v <= 0 or v > 100 for v in refs):
        raise DotplotError(f"--size-ref takes percentages in (0, 100], got {spec!r}")
    return [v / 100 for v in refs]


def marker_names(path, layer):
    """{K: name} from a markers table's name column (rows of `layer`), for labels without other names."""
    t = read_tsv(path)
    if "name" not in t.columns:
        return {}
    if "layer" in t.columns:
        sel = t["layer"].astype(str).map(layer_key) == layer_key(layer)
        if sel.any():
            t = t[sel]
    out = {}
    for k, n in zip(t["K"], t["name"]):
        try:
            out.setdefault(int(k), str(n))
        except (TypeError, ValueError):
            continue
    return out


def block_rows(title, layer, labels, tokens, names, colours, label_mode="members:name", max_members=None,
               name_genes=None, others=None, groups=None, mapping=None, missing=figstyle.MISSING_HEX, warn=_note):
    """[{'K', 'members', 'label', 'colour'[, 'group']}] of one block from its --rows tokens.

    labels: the label K of the block's count table; tokens: label K (as text), 'others' (one 'All other ...' row of
    every label not shown) or a group name. names {K: name} and colours {K: '#rrggbb'} are plain dicts (a label
    without a colour takes `missing`). groups: an object with .names, .color(group), .index(group) and .source;
    mapping {K: group}. others: the text of the 'others' row (default from others_name)."""
    mapping = mapping or {}
    rows, others_at, seen = [], None, {}

    def _once(key, tok):   # a repeated --rows token would draw the same row twice
        if key in seen:
            raise DotplotError(f"--rows {title}: '{tok}' repeats '{seen[key]}'; list each label, group or "
                               "'others' once")
        seen[key] = tok

    for tok in tokens:
        if tok.lower() == OTHER_TOKEN:
            if others_at is not None:
                raise DotplotError(f"--rows {title}: 'others' given twice")
            others_at = len(rows)
            rows.append(None)
            continue
        if re.fullmatch(r"-?\d+", tok):
            k = int(tok)
            _once(("label", k), tok)
            if k not in labels:
                raise DotplotError(f"block '{title}': label {k} is not a column of the pseudobulk of {layer} "
                                   f"(labels {labels[0]}..{labels[-1]})")
            colour = (groups.color(mapping[k]) if groups is not None and k in mapping
                      else colours.get(k, missing))
            nm = names.get(k)
            nm = None if nm is None or str(nm) == str(k) else nm   # an unnamed label shows 'K', not 'K K'
            rows.append({"K": k, "members": [k], "colour": colour,
                         "label": figstyle.label_text(k, nm, label_mode, members=None, max_members=max_members,
                                                      name_genes=name_genes)})
            continue
        if groups is None:
            raise DotplotError(f"--rows {title}: '{tok}' is not a label K or 'others' (group names need "
                               "--groups)")
        hit = [g for g in groups.names if g == tok] or [g for g in groups.names if g.lower() == tok.lower()]
        if not hit:
            raise DotplotError(f"--rows {title}: '{tok}' is not a label K, 'others' or a group of "
                               f"{groups.source} (groups: {', '.join(groups.names)})")
        g = hit[0]
        _once(("group", g), tok)
        mem = sorted(k for k, gg in mapping.items() if gg == g)
        if not mem:
            raise DotplotError(f"block '{title}': group '{g}' holds no label of {layer}")
        gk = groups.index(g)
        rows.append({"K": gk, "members": mem, "colour": groups.color(g), "group": g,
                     "label": figstyle.label_text(gk, g, label_mode, members=mem, max_members=max_members,
                                                  name_genes=name_genes)})
    shown = [m for r in rows if r for m in r["members"]]
    dup = sorted({m for m in shown if shown.count(m) > 1})
    if dup:
        warn("block '%s': label(s) %s are in more than one row; their molecules count in each", title, dup)
    if others_at is not None:
        rest = [k for k in labels if k not in set(shown)]
        nm = others_name(layer, others)
        rows[others_at] = {"K": OTHER_K, "members": rest, "colour": figstyle.OTHER_COLOR, "label": nm}
        if not rest:
            warn("block '%s': the 'others' row is empty (every label is shown)", title)
    texts = [r["label"] for r in rows]
    same = sorted({t for t in texts if texts.count(t) > 1})
    if same:
        raise DotplotError(f"block '{title}': several rows would read {same} with --label-mode "
                           f"{label_mode}; use --label-mode K:name or members:name so each row reads "
                           "differently")
    return rows


def block_table(title, layer, pb, rows, genes, theme, fold=None, pseudobulk=None, markers=None):
    """(frame, info) of one block: method_metrics of its rows with the block, label, colour, theme, layer and
    members columns; info {title, layer, pseudobulk, markers, rows, punkst_cells, ratio_cells, absent_genes}.
    theme: {gene: theme}; pseudobulk and markers are what info records as the block's inputs."""
    m = method_metrics(pb, rows, genes, fold)
    # rows are matched by position ('row'), never by K: a group row's K (its group index) can equal a label K
    m.insert(0, "block", title)
    m.insert(1, "label", [rows[i]["label"] for i in m["row"]])
    m.insert(2, "colour", [rows[i]["colour"] for i in m["row"]])
    m.insert(4, "theme", m["gene"].map(theme))
    m["layer"] = layer
    m["members"] = [",".join(str(x) for x in rows[i]["members"]) for i in m["row"]]
    src = m["enrichment_source"].value_counts().to_dict()
    info = {"title": title, "layer": layer, "pseudobulk": pseudobulk, "markers": markers,
            "rows": [{"K": int(r["K"]), "label": r["label"], "members": [int(x) for x in r["members"]],
                      **({"group": r["group"]} if "group" in r else {})} for r in rows],
            "punkst_cells": int(src.get(SRC_PUNKST, 0)), "ratio_cells": int(src.get(SRC_RATIO, 0)),
            "absent_genes": [g for g in genes if g not in pb.index]}
    return m, info


def join_blocks(frames, infos, genes, warn=_note):
    """The tidy table (TIDY_COLS + DETAIL_COLS) of the blocks' frames. Stops on a gene that no block's count table
    has; a gene missing from some blocks only is a warning (no dots there)."""
    nowhere = [g for g in genes if not any(g not in b["absent_genes"] for b in infos)]
    if nowhere:
        raise DotplotError(f"gene(s) in no block's pseudobulk: {', '.join(nowhere)} (check the spelling, or "
                           "whether the gene is on the panel)")
    for b in infos:
        if b["absent_genes"]:
            warn("block '%s': %d gene(s) not in its pseudobulk, no dots: %s", b["title"],
                 len(b["absent_genes"]), ", ".join(b["absent_genes"]))
    tab = pd.concat(frames, ignore_index=True)
    return tab[TIDY_COLS + DETAIL_COLS]


def reorder_tidy(tab, gene_blocks, what):
    """A tidy table cut to the genes of gene_blocks, in their order and with their themes (rows keep their
    order). `what` names the table in the sentence when a gene is not in it."""
    want = [g for _, gs in gene_blocks for g in gs]
    miss = [g for g in want if g not in set(tab["gene"])]
    if miss:
        raise DotplotError(f"gene(s) not in {what}: {', '.join(miss)}")
    th = theme_of(gene_blocks)
    tab = tab[tab["gene"].isin(want)].copy()
    tab["theme"] = tab["gene"].map(th)
    tab["_g"] = tab["gene"].map({g: i for i, g in enumerate(want)})
    tab["_b"] = tab["block"].map({b: i for i, b in enumerate(dict.fromkeys(tab["block"]))})
    tab["_r"] = tab.groupby("block", sort=False)["label"].transform(
        lambda s: s.map({v: i for i, v in enumerate(dict.fromkeys(s))}))
    tab = tab.sort_values(["_b", "_r", "_g"]).drop(columns=["_g", "_b", "_r"])
    return tab


# ---------------------------------------------------------------- a deployed Dataset's published tables

# the counts are the model's (or the cells') counts, not molecules read from the map: the legend says counts
LITE_SIZE_TITLE = "Share of the gene's\ncounts held\nby the label"
LITE_CBAR_TITLE = "log$_\\mathregular{2}$ enrichment\nvs other labels"
TOP_DEFAULT = 2
MIN_SHARE_DEFAULT = 0.02                # --rois rows: labels holding at least this share of the regions' molecules
SCOPE_ROIS = "inside the regions"       # legend words of a dot plot inside ROIs
COUNT_KEYS = ("model", "post")          # the gene-by-label count table of a Catalog entry, first that exists
NAME_KEYS = ("alias", "alias_ai")       # the names table, first that exists
DE_COLS = ["gene", "K", "fold_change", "log10p"]


@dataclass
class Published:
    """The small tables of one model (a layer): from a Catalog (published_tables) or from files (local_tables).

    counts: gene x label counts (columns int K); counts_key: 'model', 'post' or '' (a file); counts_from: its link
    or path. fold: {(gene, K): fold change} of the marker table; de: the marker table (gene, K, fold_change,
    log10p) or None; de_from: its link or path. names {K: name}; names_key: the Catalog key or file they came
    from, or None; colours {K: '#rrggbb'}; cells: the model is a model of segmented cells."""
    model: str
    counts: pd.DataFrame
    counts_key: str
    counts_from: str
    fold: dict = field(default_factory=dict)
    de: pd.DataFrame | None = None
    de_from: str | None = None
    names: dict = field(default_factory=dict)
    names_key: str | None = None
    colours: dict = field(default_factory=dict)
    cells: bool = False
    squares: bool = False

    @property
    def labels(self):
        return sorted(c for c in self.counts.columns if isinstance(c, int) and c >= 0)


def published_de(table):
    """A marker table as columns gene, K (int), fold_change, log10p: a published DE table (`gene factor Chi2 pval
    FoldChange gene_total log10pval`) or a marker table of the cartoagent layout (`K gene fold_change` [log10p]).
    table: a DataFrame or a list of dict rows."""
    df = table if isinstance(table, pd.DataFrame) else pd.DataFrame(list(table))
    cols = set(df.columns)
    if {"gene", "factor", "FoldChange"} <= cols:
        out = pd.DataFrame({"gene": df["gene"].astype(str).str.strip(), "K": df["factor"],
                            "fold_change": df["FoldChange"],
                            "log10p": df["log10pval"] if "log10pval" in cols else np.nan})
    elif {"gene", "K", "fold_change"} <= cols:
        if {"label_a", "label_b"} & cols:
            raise DotplotError("a compare table (`markers --compare/--rest`) is not a 1-vs-rest table; give the "
                               "1-vs-rest marker table")
        out = pd.DataFrame({"gene": df["gene"].astype(str).str.strip(), "K": df["K"],
                            "fold_change": df["fold_change"], "log10p": df["log10p"] if "log10p" in cols else np.nan})
    else:
        raise DotplotError("The marker table has neither the published columns (gene factor FoldChange log10pval) "
                           f"nor the columns K gene fold_change; found: {', '.join(map(str, list(df.columns)[:6]))}.")
    k = pd.to_numeric(out["K"], errors="coerce")
    bad = k.isna() | (k != k.round())
    if bad.any():
        found = list(dict.fromkeys(out.loc[bad, "K"]))[:5]
        raise DotplotError("The marker table names labels that are not numbers 0, 1, 2, ...; found: "
                           f"{', '.join(map(str, found))}.")
    out["K"] = k.astype(int)
    out["fold_change"] = pd.to_numeric(out["fold_change"], errors="coerce").astype(float)
    out["log10p"] = pd.to_numeric(out["log10p"], errors="coerce").astype(float)
    return out[DE_COLS].reset_index(drop=True)


def fold_changes(de):
    """{(gene, K): fold change} of a marker table (published_de); the first row of a repeated pair wins."""
    out = {}
    if de is None:
        return out
    for g, k, f in zip(de["gene"], de["K"], de["fold_change"]):
        if (g, int(k)) not in out and pd.notna(f):
            out[(g, int(k))] = float(f)
    return out


def _check_labels(counts, headers, model):
    if not any(isinstance(c, int) and c >= 0 for c in counts.columns):
        raise DotplotError(f"The count table of {model or 'the model'} has no label columns named 0, 1, 2, ...; "
                           f"found: {', '.join(map(str, list(headers)[:5]))}.")


def _rgb_colours(rows):
    """{K: '#rrggbb'} of a colour table's rows (cartloader -rgb.tsv: Name Color_index R G B, 0..1; or 0..255; or a
    hex column). K from Name, else Color_index, K, index or factor (when every value is an integer), else the row
    order. Rounded as cartoagent's colour tables are: int(round(v * 255))."""
    if not rows:
        return {}
    cols = {str(c).lower(): c for c in rows[0].keys() if c}
    ks = None
    for key in ("name", "color_index", "k", "index", "factor"):
        if key in cols:
            vals = [str(r.get(cols[key]) or "").strip() for r in rows]
            if all(re.fullmatch(r"-?\d+", v) for v in vals):
                ks = [int(v) for v in vals]
                break
    if ks is None:
        ks = list(range(len(rows)))
    if all(c in cols for c in ("r", "g", "b")):
        rgb = [[float(r[cols[c]]) for c in ("r", "g", "b")] for r in rows]
        scale = 255.0 if max(v for row in rgb for v in row) <= 1.0 else 1.0
        hexes = ["#{:02x}{:02x}{:02x}".format(*(max(0, min(255, int(round(v * scale)))) for v in row))
                 for row in rgb]
    else:
        hc = cols.get("color_hex") or cols.get("hex") or cols.get("color")
        if hc is None:
            return {}
        hexes = ["#" + str(r[hc]).strip().lstrip("#").lower() for r in rows]
    return dict(zip(ks, hexes))


def _alias_names(rows):
    """{K: name} of a names table's rows (index alias, or K name)."""
    if not rows:
        return {}
    cols = {str(c).lower(): c for c in rows[0].keys() if c}
    kc = next((cols[c] for c in ("index", "k", "factor", "id") if c in cols), None)
    nc = cols.get("alias") or cols.get("name")
    out = {}
    if kc is None or nc is None:
        return out
    for r in rows:
        k, n = str(r.get(kc) or "").strip(), str(r.get(nc) or "").strip()
        if re.fullmatch(r"-?\d+", k) and n:
            out.setdefault(int(k), n)
    return out


def published_tables(catalog, model, table=None):
    """The Published tables of `model` in a Catalog (bookmark_file.load_catalog): the count table (key `table`, else
    the first of COUNT_KEYS the entry has), the marker table (`de`), the colours (`rgb`) and the names (the first
    of NAME_KEYS). Reads only those small files."""
    entry = catalog.factor(model)
    keys = (table,) if table else COUNT_KEYS
    key = next((k for k in keys if entry.get(k)), None)
    if key is None:
        if table:
            have = [k for k in COUNT_KEYS if entry.get(k)]
            raise DotplotError(f"Model {model} publishes no `{table}` count table in the Catalog"
                               + (f"; it has: {', '.join(have)}." if have else "."))
        raise DotplotError(f"Model {model} publishes no gene-by-label count table (no `model` or `post` entry in the "
                           "Catalog), so the dot plot cannot be made from the published tables.")
    rows = catalog.table(entry[key])
    raw = pd.DataFrame(rows)
    link = catalog.link(entry[key])
    counts = counts_frame(raw, link)
    _check_labels(counts, list(raw.columns), model)
    de = de_from = None
    if entry.get("de"):
        de = published_de(catalog.table(entry["de"]))
        de_from = catalog.link(entry["de"])
    colours = _rgb_colours(catalog.table(entry["rgb"])) if entry.get("rgb") else {}
    nkey = next((k for k in NAME_KEYS if entry.get(k)), None)
    names = _alias_names(catalog.table(entry[nkey])) if nkey else {}
    return Published(model=str(model), counts=counts, counts_key=key, counts_from=link, fold=fold_changes(de), de=de,
                     de_from=de_from, names=names, names_key=nkey, colours=colours, cells="cells_id" in entry,
                     squares="square_id" in entry)


def local_tables(counts, markers=None, names=None, colors=None, model=""):
    """The Published tables from files: a gene-by-label count table (first column the gene, one column per label),
    optionally a marker table (published_de layouts), a names table and a colours table (bookmark_file's
    read_names / read_colors layouts)."""
    from cartoagent_lite import bookmark_file as bf
    if not Path(counts).exists():
        raise DotplotError(f"The count table {counts} was not found.")
    raw = read_tsv(counts)
    pb = counts_frame(raw, counts)
    _check_labels(pb, list(raw.columns), model or Path(counts).name)
    de = None
    if markers:
        if not Path(markers).exists():
            raise DotplotError(f"The marker table {markers} was not found.")
        de = published_de(read_tsv(markers))
    nm, cl = {}, {}
    if names:
        nm = {int(k): v for k, v in bf.read_names(names).items() if re.fullmatch(r"-?\d+", k) and v}
    if colors:
        cl = {int(k): v.lower() for k, v in bf.read_colors(colors).items() if re.fullmatch(r"-?\d+", k)}
    return Published(model=str(model or ""), counts=pb, counts_key="", counts_from=str(counts), fold=fold_changes(de),
                     de=de, de_from=str(markers) if markers else None, names=nm,
                     names_key=str(names) if names else None, colours=cl, cells=False)


def pick_top(de, labels, top=TOP_DEFAULT, genes=None, keep_order=False):
    """The top marker genes of each label: per label in ascending K (keep_order: in the order given), its rows of
    the marker table sorted by log10p (descending), then fold_change (descending), then gene; the first `top` genes
    that are in `genes` (the count table's; None: any) and that no earlier label took. Returns (gene_blocks
    [(str(K), [genes])], leaving out labels with no gene, picks [{gene, label, rank, fold_change, log10p}])."""
    if top is None or int(top) < 1:
        raise DotplotError(f"--top must be 1 or more, not {top}")
    have = None if genes is None else set(genes)
    taken, blocks, picks = set(), [], []
    for k in ([int(x) for x in labels] if keep_order else sorted(int(x) for x in labels)):
        t = de[de["K"] == k].sort_values(["log10p", "fold_change", "gene"], ascending=[False, False, True],
                                         kind="mergesort", na_position="last")
        got = []
        for g, fc, lp in zip(t["gene"], t["fold_change"], t["log10p"]):
            if g in taken or (have is not None and g not in have):
                continue
            taken.add(g)
            got.append(g)
            picks.append({"gene": g, "label": k, "rank": len(got), "fold_change": float(fc), "log10p": float(lp)})
            if len(got) == int(top):
                break
        if got:
            blocks.append((str(k), got))
    return blocks, picks


def published_block(pub, gene_blocks, rows=None, title=None, label_mode="members:name", others=None, warn=_note):
    """(tidy table, block info) of one block from Published tables: rows = the --rows tokens (default every label),
    block_rows with the published names and colours, block_table, join_blocks. title default: the model id."""
    labels = pub.labels
    title = title or pub.model or "dotplot"
    tokens = [str(t) for t in rows] if rows else [str(k) for k in labels]
    genes = [g for _, gs in gene_blocks for g in gs]
    rws = block_rows(title, pub.model, labels, tokens, pub.names, pub.colours, label_mode, others=others, warn=warn)
    frame, info = block_table(title, pub.model, pub.counts, rws, genes, theme_of(gene_blocks), pub.fold,
                              pseudobulk=[pub.counts_from], markers=pub.de_from)
    tab = join_blocks([frame], [info], genes, warn=warn)
    return tab, info


def _counts_words(pub):
    if pub.counts_key == "model":
        return "the model's gene-by-label count table"
    if pub.counts_key == "post":
        if pub.squares:
            return "the published per-cluster counts of the square bins"
        return ("the published per-cluster cell counts" if pub.cells else
                "the published pixel count table, in which overlapping pixels count a molecule more than once")
    return "the count table given"


def caption(pub, info, finfo, picked, name=None, left_out=()):
    """The caption of the figure, plain text. picked: the number of genes per label taken from the marker table
    (pick_top), or None when the genes were given. name: the first part of the file names (default the model id).
    left_out: genes given that the count table lacks (they were left out of the figure)."""
    labels = pub.labels
    rows = info["rows"]
    n_lab = sum(1 for r in rows if r["K"] != OTHER_K)
    has_other = any(r["K"] == OTHER_K for r in rows)
    model = pub.model or "(no id)"
    if n_lab == len(labels) and not has_other:
        r_txt = f"Rows: the {n_lab} labels of the model"
    else:
        r_txt = f"Rows: {n_lab} of the {len(labels)} labels of the model" + (
            ", and one row for all the others" if has_other else "")
    if pub.names and pub.names_key == "alias_ai":
        r_txt += ", with the Dataset's published names (table alias_ai: written by an AI, not reviewed)"
    elif pub.names and pub.names_key == "alias":
        r_txt += ", with the Dataset's published names (table alias)"
    elif pub.names and pub.names_key:
        r_txt += f", with the names of {Path(pub.names_key).name}"
    m = len(finfo["genes"])
    if picked:
        c_txt = (f"Columns: {m} genes: for each label the {picked} genes with the smallest p-value in the published "
                 "marker table that an earlier label had not taken; the number above a group of genes is the label "
                 "they were picked for.")
    else:
        c_txt = f"Columns: {m} genes, as given."
    scope = " (whole Sample)" if pub.counts_key else ""
    vlim = finfo.get("vlim", VLIM)
    text = (f"Marker genes by label, model {model}{scope}. {r_txt}. {c_txt}\n"
            "Dot size: the share of the gene's counts that the label holds (count in the label / count in all "
            "labels), area proportional to the square root of the share. "
            f"Counts are {_counts_words(pub)} ({pub.counts_from}); they are not a fraction of cells or pixels that "
            "express the gene.\n"
            f"Dot colour: log2 enrichment against all other labels of this model, clipped at +-{vlim:g}: the fold "
            "change of the published one-against-the-rest marker test (punkst de-chisq) for "
            f"{info['punkst_cells']} dots, and the ratio of rates from the count table (pseudocount {PSEUDO:g}, a "
            f"description, not a test) for {info['ratio_cells']} dots. The table {name or pub.model or 'dotplot'}"
            ".dotplot.tsv has every number.")
    if left_out:
        text += (f"\n{len(left_out)} gene(s) given are not in the count table and are left out: "
                 f"{', '.join(left_out)}.")
    return text


def write_results(fig, tab, text, picks, out_dir, name, dpi=300):
    """Write <name>.dotplot.{png,pdf} (the figure, closed afterwards), .tsv (the table behind it, %.6g), .caption.md
    and .genes.tsv (how the genes were chosen: picks rows, or gene and theme when given) into out_dir. Returns
    {png, pdf, table, caption, genes} paths."""
    prefix = Path(out_dir) / f"{name}.dotplot"
    png, pdf = figstyle.save_figure(fig, str(prefix), dpi=dpi, formats=("png", "pdf"))
    table = write_tsv(breaks_as_text(tab), f"{prefix}.tsv")
    cap = Path(f"{prefix}.caption.md")
    cap.write_text(text.rstrip("\n") + "\n", encoding="utf-8")
    theme = dict(zip(tab["gene"], tab["theme"]))
    if picks:
        g = pd.DataFrame([{"gene": p["gene"], "theme": theme.get(p["gene"], str(p["label"])), "label": p["label"],
                           "rank": p["rank"], "fold_change": p["fold_change"], "log10p": p["log10p"]} for p in picks])
    else:
        genes = list(dict.fromkeys(tab["gene"]))
        g = pd.DataFrame({"gene": genes, "theme": [theme[x] for x in genes]})
    genes_path = write_tsv(breaks_as_text(g), f"{prefix}.genes.tsv")
    return {"png": png, "pdf": pdf, "table": str(table), "caption": str(cap), "genes": str(genes_path)}


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="dotplot.py",
        description="Marker dot plot of one model (layer): labels in rows, genes in columns. Dot size = the share of "
                    "the gene's counts that the label holds; colour = log2 enrichment against the other labels of "
                    "the model. From a deployed Dataset's published tables (--dataset), from tables on disk "
                    "(--counts), or redrawn from a table written before (--tidy).")
    src = p.add_argument_group("input (exactly one of --dataset, --counts, --tidy)")
    src.add_argument("--dataset", metavar="ADDRESS",
                     help="the Catalog address: s3://bucket/path[/catalog.yaml] or its "
                          "https://bucket.s3.amazonaws.com/... form; read anonymously over https. A CartoStore "
                          "Dataset id or a CartoScope dataset link is looked up in the CartoStore index first")
    src.add_argument("--catalog-dir", metavar="DIR",
                     help="read the Dataset's files from a local copy of its folder instead of the network")
    src.add_argument("--model", metavar="ID",
                     help="the model (layer) id as the Catalog writes it (default: the only one); with --counts, "
                          "the name of the layer")
    src.add_argument("--table", choices=COUNT_KEYS,
                     help="which published count table: model (default when the model has one) or post")
    src.add_argument("--counts", metavar="TABLE",
                     help="a gene-by-label count table on disk (first column the gene, one column per label 0, 1, ...)")
    src.add_argument("--markers", metavar="TABLE",
                     help="a marker table on disk (the published DE layout, or K gene fold_change)")
    src.add_argument("--tidy", metavar="TABLE", help="redraw a <name>.dotplot.tsv written before; nothing is computed")
    src.add_argument("--names", metavar="TSV",
                     help="names of the labels (columns K or index, and name or alias); 'none' shows numbers only. "
                          "Default: the Dataset's names table")
    src.add_argument("--colors", metavar="TSV",
                     help="colours of the labels (K or index, and hex, or R G B). Default: the Dataset's colours")
    pick = p.add_argument_group("genes and rows")
    pick.add_argument("--top", type=int, default=TOP_DEFAULT, metavar="N",
                      help=f"marker genes per label, picked from the marker table (default {TOP_DEFAULT})")
    gx = pick.add_mutually_exclusive_group()
    gx.add_argument("--genes", metavar="'THEME:G1,G2;THEME2:G3'",
                    help="the genes to show, in order, grouped under headings; replaces --top")
    gx.add_argument("--genes-tsv", metavar="FILE", help="the same from a table with columns gene and theme")
    pick.add_argument("--rows", metavar="K,K[,others]",
                      help="the labels to show, in order; 'others' adds one row for all the rest (default: every "
                           "label)")
    pick.add_argument("--label-mode", choices=figstyle.LABEL_MODES, default="members:name",
                      help="row text: members:name ('12 Podocyte', default), K:name ('12:Podocyte'), name or K")
    reg = p.add_argument_group("inside ROIs (with --dataset and --model; the molecules are read with punkst)")
    reg.add_argument("--rois", nargs="+", metavar="FILE",
                     help="ROI files (CartoScope GeoJSON, µm); the dot plot counts the molecules inside them")
    reg.add_argument("--each", action="store_true",
                     help="one block per ROI instead of one block of all the ROIs pooled")
    reg.add_argument("--min-share", type=float, default=MIN_SHARE_DEFAULT, metavar="S",
                     help="without --rows: show the labels that hold at least this share of the regions' molecules "
                          f"(default {MIN_SHARE_DEFAULT:g}), largest first, and one row for all the others")
    reg.add_argument("--work", default="work", metavar="DIR",
                     help="the working folder for punkst, its region exports and marker tests (default work)")
    reg.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an "
                     "earlier download into --work, PATH, else the punkst release build for this machine is downloaded)")
    look = p.add_argument_group("look")
    look.add_argument("--title", help="a small title at the top left (default: none)")
    look.add_argument("--cell-mm", type=float, default=CELL_MM, help=f"mm per gene column and label row (default "
                                                                      f"{CELL_MM:g})")
    look.add_argument("--font-size", type=float, default=6.5, help="font size in pt (default 6.5)")
    look.add_argument("--vlim", type=float, default=VLIM,
                      help=f"colour limit of the log2 enrichment (default {VLIM:g})")
    look.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    out = p.add_argument_group("output")
    out.add_argument("--out-dir", default="results/marker-dotplot", metavar="DIR",
                     help="the results folder (default results/marker-dotplot)")
    out.add_argument("--name", help="first part of the file names (default: the model id; 'dotplot' when there is "
                                    "none; the table's name for --tidy)")
    return p


def _fetch_sentence(e):
    url = getattr(e, "url", None) or ""
    status = getattr(e, "status", None)
    if status:
        reason = f"HTTP {status}"
    else:
        m = re.search(r"\(([^()]*)\)\.?$", str(e))
        reason = m.group(1) if m else str(e)
    host = urlparse(url).hostname or "the Dataset's host"
    return (f"The Dataset could not be read: {url} did not answer ({reason}). Check the address. If it is right, "
            f"the network settings of this session must allow {host}.")


def _reading(fetch):
    def wrapped(url, start=None, length=None):
        print(f"read {url}", flush=True)
        return fetch(url, start, length)
    return wrapped


def _gene_blocks(args):
    if args.genes:
        return parse_genes(args.genes)
    if args.genes_tsv:
        return read_genes_tsv(args.genes_tsv)
    return None


def _draw(tab, args):
    import matplotlib
    matplotlib.use("Agg")
    figstyle.style(args.font_size)
    return plot_dotplot(tab, title=args.title or "", vlim=args.vlim, cell_mm=args.cell_mm, font_size=args.font_size,
                        size_title=LITE_SIZE_TITLE, cbar_title=LITE_CBAR_TITLE)


def _run_tidy(args):
    if not Path(args.tidy).exists():
        raise DotplotError(f"--tidy table not found: {args.tidy}")
    tab = check_tidy(text_as_breaks(read_tsv(args.tidy, dtype={"label": str})), args.tidy)
    gb = _gene_blocks(args)
    if gb:
        tab = reorder_tidy(tab, gb, args.tidy)
    fig, finfo = _draw(tab, args)
    base = re.sub(r"\.tsv(\.gz)?$", "", Path(args.tidy).name)
    name = args.name or re.sub(r"\.dotplot$", "", base)
    paths = figstyle.save_figure(fig, str(Path(args.out_dir) / f"{name}.dotplot"), dpi=args.dpi,
                                 formats=("png", "pdf"))
    for p in paths:
        print(p)
    print(f"figure: {finfo['width_mm']:g} x {finfo['height_mm']:g} mm")
    return 0


def _published(args):
    if args.counts:
        for opt in ("dataset", "catalog_dir", "table"):
            if getattr(args, opt):
                raise DotplotError(f"--{opt.replace('_', '-')} reads a Dataset: not with --counts")
        names = None if (args.names or "").lower() == "none" else args.names
        pub = local_tables(args.counts, args.markers, names, args.colors, model=args.model or "")
        print(f"read {args.counts}" + (f"\nread {args.markers}" if args.markers else ""), flush=True)
        return pub
    from cartoagent_lite import bookmark_file as bf
    if args.markers:
        raise DotplotError("--markers goes with --counts; a Dataset's marker table is read from its Catalog")
    addr = bf.parse_address(args.dataset)
    fetch = bf.folder_fetcher(args.catalog_dir, addr.https_folder) if args.catalog_dir else bf.http_fetcher()
    catalog = bf.load_catalog(addr, _reading(fetch))
    model = args.model
    if not model:
        ids = catalog.factor_ids()
        if len(ids) != 1:
            raise DotplotError(f"Give the model with --model; this Dataset has: {', '.join(ids) or 'none'}.")
        model = ids[0]
    pub = published_tables(catalog, model, args.table)
    if (args.names or "").lower() == "none":
        pub.names, pub.names_key = {}, None
    elif args.names:
        pub.names = {int(k): v for k, v in bf.read_names(args.names).items() if re.fullmatch(r"-?\d+", k) and v}
        pub.names_key = args.names
    if args.colors:
        pub.colours = {int(k): v.lower() for k, v in bf.read_colors(args.colors).items() if re.fullmatch(r"-?\d+", k)}
    return pub


def _run(args):
    if sum(bool(x) for x in (args.dataset, args.counts, args.tidy)) != 1:
        raise DotplotError("give exactly one of --dataset ADDRESS, --counts TABLE or --tidy TABLE")
    if args.vlim <= 0 or args.cell_mm <= 0:
        raise DotplotError("--vlim and --cell-mm must be positive")
    if args.tidy:
        if args.rois:
            raise DotplotError("--rois computes a dot plot; --tidy only redraws one")
        return _run_tidy(args)
    if args.rois:
        return _run_rois(args)
    if args.each:
        raise DotplotError("--each goes with --rois")
    pub = _published(args)
    if pub.names and pub.names_key == "alias_ai":
        _note("names come from the Dataset's alias_ai table (written by an AI, not reviewed)")
    gb = _gene_blocks(args)
    picks, picked, left_out = [], None, []
    if gb is None:
        if pub.de is None:
            raise DotplotError(f"Model {pub.model or args.counts} publishes no marker table, so give the genes with "
                               "--genes or --genes-tsv.")
        gb, picks = pick_top(pub.de, pub.labels, top=args.top, genes=pub.counts.index)
        picked = args.top
        for k in pub.labels:
            n = sum(1 for p in picks if p["label"] == k)
            if n < args.top:
                _note("label %s: %d of %d marker genes left (the marker table has no more that an earlier label "
                      "had not taken)", k, n, args.top)
        if not gb:
            raise DotplotError(f"The marker table of {pub.model or args.counts} has no gene of the count table.")
    else:
        flat = [g for _, gs in gb for g in gs]
        left_out = [g for g in flat if g not in pub.counts.index]
        if left_out and len(left_out) < len(flat):
            _note("%d gene(s) not in the count table, left out: %s", len(left_out), ", ".join(left_out))
            gb = [(th, [g for g in gs if g in pub.counts.index]) for th, gs in gb]
            gb = [(th, gs) for th, gs in gb if gs]
        else:
            left_out = []
    rows = [t.strip() for t in args.rows.split(",") if t.strip()] if args.rows else None
    tab, info = published_block(pub, gb, rows=rows, label_mode=args.label_mode)
    fig, finfo = _draw(tab, args)
    finfo["vlim"] = args.vlim
    name = args.name or pub.model or "dotplot"
    text = caption(pub, info, finfo, picked, name=name, left_out=left_out)
    out = write_results(fig, tab, text, picks, args.out_dir, name, dpi=args.dpi)
    for key in ("png", "pdf", "table", "genes", "caption"):
        print(out[key])
    print(f"figure: {finfo['width_mm']:g} x {finfo['height_mm']:g} mm")
    print()
    print(text)
    return 0


def region_rows(table, min_share=MIN_SHARE_DEFAULT):
    """(rows tokens, shares): the labels of a gene x label count table that hold at least min_share of its
    molecules, largest first (ties by K), then 'others'; shares {K: share} of every label."""
    tot = table.sum(axis=0)
    N = float(tot.sum())
    share = {int(k): (float(v) / N if N > 0 else 0.0) for k, v in tot.items() if isinstance(k, int) and k >= 0}
    keep = sorted((k for k, v in share.items() if v >= min_share), key=lambda k: (-share[k], k))
    if not keep:
        raise DotplotError(f"No label holds {min_share:g} of the molecules inside the regions; lower --min-share or "
                           "give --rows.")
    return [str(k) for k in keep] + ([OTHER_TOKEN] if len(keep) < len(share) else []), share


def _roi_stem(paths):
    stems = {Path(p).name.split(".")[0] for p in paths}
    return stems.pop() if len(stems) == 1 else "regions"


def region_caption(pub, infos, finfo, picked, n_regions, files, pooled, row_rule, src, name, left_out=()):
    """The caption of a dot plot inside ROIs, plain text. row_rule: the --min-share value when the rows were chosen
    by share, else None (rows given)."""
    model = pub.model or "(no id)"
    rows = infos[0]["rows"]
    n_lab = sum(1 for r in rows if r["K"] != OTHER_K)
    has_other = any(r["K"] == OTHER_K for r in rows)
    scope = (f"the molecules inside {n_regions} region{'s' if n_regions != 1 else ''} ({', '.join(files)}), "
             + ("pooled into one block" if pooled else "one block per region"))
    if row_rule is not None:
        r_txt = (f"Rows: the {n_lab} labels that hold at least {row_rule:.0%} of the molecules inside the regions, "
                 "largest first" + (", and one row for all the others" if has_other else ""))
    else:
        r_txt = f"Rows: {n_lab} labels, as given" + (", and one row for all the others" if has_other else "")
    if pub.names and pub.names_key == "alias_ai":
        r_txt += ", with the Dataset's published names (table alias_ai: written by an AI, not reviewed: draft names)"
    elif pub.names and pub.names_key == "alias":
        r_txt += ", with the Dataset's published names (table alias)"
    elif pub.names and pub.names_key:
        r_txt += f", with the names of {Path(pub.names_key).name}"
    m = len(finfo["genes"])
    if picked:
        c_txt = (f"Columns: {m} genes: for each shown label, in the order of the rows, the {picked} genes with the "
                 "smallest p-value in the Dataset's published marker table (whole Sample) that an earlier label had "
                 "not taken; the number above a group of genes is the label they were picked for.")
    else:
        c_txt = f"Columns: {m} genes, as given."
    pc = sum(i["punkst_cells"] for i in infos)
    rc_ = sum(i["ratio_cells"] for i in infos)
    vlim = finfo.get("vlim", VLIM)
    text = (f"Marker genes by label, model {model}: {scope}. {r_txt}. {c_txt}\n"
            "Dot size: the share of the gene's molecules inside the regions that the label holds (each molecule "
            "counted once, for its top label), area proportional to the square root of the share. The molecules were "
            f"read with punkst export-pmtiles from {src}; the counts are in {name}.counts.tsv"
            f"{'' if pooled else ' and one counts table per region'}. They are not a fraction of cells or pixels "
            "that express the gene.\n"
            f"Dot colour: log2 enrichment against all other labels inside the regions, clipped at +-{vlim:g}: the "
            "fold change of punkst de-chisq (one against the rest) on the regions' own count table for "
            f"{pc} dots, and the ratio of rates from that count table (pseudocount {PSEUDO:g}, a description, not a "
            f"test) for {rc_} dots. The table {name}.dotplot.tsv has every number.")
    if left_out:
        text += (f"\n{len(left_out)} gene(s) given are not in the regions' count table and are left out: "
                 f"{', '.join(left_out)}.")
    return text


def _dechisq_fold(binary, table, prefix, warn=_note):
    """{(gene, K): fold change} of punkst de-chisq on a count table (gene, 0..n-1); {} when no gene passed."""
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import region_counts as rc
    pb = rc.write_punkst_counts(table, f"{prefix}.pseudobulk.tsv")
    out = pr.de_chisq(binary, pb, f"{prefix}.dechisq")
    if not Path(out).exists() or Path(out).stat().st_size == 0:
        warn("%s: no gene passed the marker test; every dot is coloured by the ratio of rates", prefix)
        return {}, out
    return fold_changes(published_de(read_tsv(out))), out


def _run_rois(args):
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import region_counts as rc
    if not args.dataset:
        raise DotplotError("--rois needs the Dataset: give --dataset ADDRESS and --model ID")
    if args.counts or args.table:
        raise DotplotError("--rois counts the molecules inside the regions: not with --counts or --table")
    if not 0 < args.min_share < 1:
        raise DotplotError(f"--min-share is a share between 0 and 1, not {args.min_share}")
    for f in args.rois:
        if not Path(f).is_file():
            raise DotplotError(f"ROI file {f} was not found.")
    pub = _published(args)
    if pub.names and pub.names_key == "alias_ai":
        _note("names come from the Dataset's alias_ai table (written by an AI, not reviewed)")
    from cartoagent_lite import bookmark_file as bf
    addr = bf.parse_address(args.dataset)
    fetch = bf.folder_fetcher(args.catalog_dir, addr.https_folder) if args.catalog_dir else bf.http_fetcher()
    catalog = bf.load_catalog(addr, fetch)
    binary = pr.require(pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True)),
                        ("export-pmtiles", "de-chisq"))
    print(f"punkst: {binary}")
    n_labels = (max(pub.labels) + 1) if pub.labels else None
    tables, plan, exports = rc.region_tables(binary, catalog, pub.model, args.rois, args.work, pool=not args.each,
                                             n_labels=n_labels, note=_note)
    name = args.name or f"{pub.model}.{_roi_stem(args.rois)}"
    out_dir = Path(args.out_dir)
    frames = {r: counts_frame(t, r) for r, t in tables.items()}
    pooled = None
    for t in frames.values():
        pooled = t if pooled is None else pooled.add(t, fill_value=0.0)
    pooled = pooled.fillna(0.0)
    count_paths = {}
    if args.each:
        for r, t in tables.items():
            count_paths[r] = str(write_tsv(t, out_dir / f"{name}.{r}.counts.tsv"))
        all_t = pooled.reset_index().rename(columns={"index": "gene"})
        all_t.columns = ["gene"] + [str(c) for c in all_t.columns[1:]]
        count_paths["all"] = str(write_tsv(all_t, out_dir / f"{name}.counts.tsv"))
    else:
        count_paths["pooled"] = str(write_tsv(tables["pooled"], out_dir / f"{name}.counts.tsv"))
    n_regions = sum(len(f) for _, f in plan)
    for r, t in frames.items():
        print(f"{r}: {t.values.sum():,.0f} labelled molecules, {t.shape[0]} genes")
    if args.rows:
        tokens = [t.strip() for t in args.rows.split(",") if t.strip()]
        row_rule = None
    else:
        tokens, share = region_rows(pooled, args.min_share)
        row_rule = args.min_share
        print(f"rows (labels holding at least {args.min_share:g} of the regions' molecules): "
              + ", ".join(f"{k} {pub.names.get(int(k), '')} {share[int(k)]:.1%}".replace("  ", " ")
                          for k in tokens if k != OTHER_TOKEN))
    gb = _gene_blocks(args)
    picks, picked, left_out = [], None, []
    have = pooled.index
    if gb is None:
        if pub.de is None:
            raise DotplotError(f"Model {pub.model} publishes no marker table, so give the genes with --genes or "
                               "--genes-tsv.")
        shown = [int(t) for t in tokens if re.fullmatch(r"-?\d+", t)]
        gb, picks = pick_top(pub.de, shown, top=args.top, genes=have, keep_order=True)
        picked = args.top
        if not gb:
            raise DotplotError(f"The marker table of {pub.model} has no gene of the regions' count table.")
    else:
        flat = [g for _, gs in gb for g in gs]
        left_out = [g for g in flat if g not in have]
        if left_out and len(left_out) < len(flat):
            _note("%d gene(s) not in the regions' count table, left out: %s", len(left_out), ", ".join(left_out))
            gb = [(th, [g for g in gs if g in have]) for th, gs in gb]
            gb = [(th, gs) for th, gs in gb if gs]
        else:
            left_out = []
    genes = [g for _, gs in gb for g in gs]
    theme = theme_of(gb)
    blocks, infos = [], []
    work = Path(args.work) / "regions" / re.sub(r"[^A-Za-z0-9._-]+", "_", addr.catalog_id)
    for r, pb in frames.items():
        title = (f"{n_regions} region{'s' if n_regions != 1 else ''}, pooled" if r == "pooled" else r)
        fold, de_path = _dechisq_fold(binary, tables[r], work / f"{re.sub(r'[^A-Za-z0-9._-]+', '_', r)}.{pub.model}")
        labels = sorted(c for c in pb.columns if isinstance(c, int) and c >= 0)
        rws = block_rows(title, pub.model, labels, tokens, pub.names, pub.colours, args.label_mode)
        frame, info = block_table(title, pub.model, pb, rws, genes, theme, fold,
                                  pseudobulk=[count_paths.get(r, count_paths.get("pooled"))], markers=de_path)
        blocks.append(frame)
        infos.append(info)
    tab = join_blocks(blocks, infos, genes)
    import matplotlib
    matplotlib.use("Agg")
    figstyle.style(args.font_size)
    fig, finfo = plot_dotplot(tab, title=args.title or "", vlim=args.vlim, cell_mm=args.cell_mm,
                              font_size=args.font_size, scope_words=SCOPE_ROIS)
    finfo["vlim"] = args.vlim
    src = catalog.link((catalog.assets.get("sge") or {}).get("all"))
    text = region_caption(pub, infos, finfo, picked, n_regions, [Path(f).name for f in args.rois], not args.each,
                          row_rule, src, name, left_out)
    out = write_results(fig, tab, text, picks, out_dir, name, dpi=args.dpi)
    for p_ in list(count_paths.values()):
        print(p_)
    for key in ("png", "pdf", "table", "genes", "caption"):
        print(out[key])
    print(f"figure: {finfo['width_mm']:g} x {finfo['height_mm']:g} mm")
    print()
    print(text)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    args = _parser().parse_args(argv)
    try:
        if args.dataset:   # an id, a CartoScope dataset link or a name of data/catalogs.json -> its address
            args.dataset = cartostore.resolve_for_script(args.dataset)
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = _fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except ValueError as e:      # punkst_run.PunkstError, regions.RegionsError: one sentence each
        if type(e).__name__ not in ("PunkstError", "RegionsError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
