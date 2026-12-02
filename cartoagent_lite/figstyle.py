# Provenance: ported 2026-11-28 from cartoagent/plotting.py (seqscope/cartoagent, Apache-2.0) at
#   26b996937491e5cc1a30452ecc20cb24cb23ffa6; the names below moved word for word (cartoagent now takes them from
#   here through cartoagent/lite.py). MISSING_HEX and save_figure are new. add_axes_mm, renderer and swatch_edge
#   (_swatch_edge) moved from cartoagent/plotting.py at 5aa9141 (2026-12-01). Transform: port. See PROVENANCE.tsv.
"""figstyle — the figure style and the small drawing helpers several plots share (matplotlib, numpy).

Conventions: sizes in mm (`mm(w, h)` -> inches); fonts 6-7 pt Arial (Helvetica, then Liberation Sans and DejaVu
Sans as fallback); PDFs embed TrueType (fonttype 42) so text stays editable; PNGs are 300 dpi.
Dot plots: colour = log2 enrichment (diverging, centred at 0), dot area = share; see `dot_matrix`.
Label text (`label_text`): K, name, K:name, or for label groups members:name ('10, 37 Macrophage') and
'name (members)', with an optional cap on the member list ('+n') and gene lists in parentheses cut to N genes.

This module does not choose a matplotlib backend and does not import pyplot at import time; `style` writes
matplotlib.rcParams (the object pyplot's rcParams is). `save_figure` is a plain save into one folder.
"""

import re
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib import font_manager
from matplotlib.lines import Line2D

MM = 1 / 25.4
FONT_SIZE = 6.5
FONTS = ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans")
OTHER_COLOR = "#a6a6a6"     # lumped labels
MASK_COLOR = "#f2f2f2"      # masked heatmap cells
MISSING_HEX = "#808080"     # a label without a colour
INK = "#222222"
MUTED = "#666666"
DIV_CMAP = "RdBu_r"         # polarity: blue - light - red, centred at 0
MEMBER_MODES = ("members:name", "name (members)")   # label groups: '10, 37 Macrophage', 'Macrophage (10, 37)'
LABEL_MODES = ("K", "name", "K:name") + MEMBER_MODES


def cmap(name, bad=MASK_COLOR):
    """Named colormap with NaN/masked cells drawn in `bad`."""
    return matplotlib.colormaps[name].with_extremes(bad=bad)


def mm(w, h=None):
    """mm -> inches; mm(w, h) -> (w_in, h_in) for figsize."""
    return w * MM if h is None else (w * MM, h * MM)


def pick_font(candidates=FONTS):
    """First installed font family of `candidates` (DejaVu Sans always exists)."""
    for f in candidates:
        try:
            font_manager.findfont(font_manager.FontProperties(family=f), fallback_to_default=False)
            return f
        except Exception:  # noqa: BLE001 - matplotlib raises ValueError or its own error
            continue
    return "DejaVu Sans"


_STYLED = [FONT_SIZE]        # the font size of the last style() call: figure() keeps it


def style(font_size=FONT_SIZE):
    """Apply the figure rcParams (idempotent). Returns the chosen font family. The font size given is the one
    every figure() made afterwards has, until the next call (a command calls style once, with its --font-size)."""
    fam = pick_font()
    _STYLED[0] = font_size
    small = max(font_size - 0.5, 5)
    matplotlib.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [fam, "DejaVu Sans"],
        "font.size": font_size, "axes.titlesize": font_size + 0.5, "axes.labelsize": font_size,
        "xtick.labelsize": small, "ytick.labelsize": small, "legend.fontsize": small,
        "legend.title_fontsize": font_size, "figure.titlesize": font_size + 1,
        "axes.linewidth": 0.5, "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK, "ytick.color": INK, "axes.titleweight": "bold",
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
        "ytick.major.size": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.titlepad": 3,
        "axes.labelpad": 2, "legend.frameon": False, "legend.handlelength": 1.0,
        "legend.handleheight": 0.8, "legend.handletextpad": 0.4, "legend.borderaxespad": 0,
        "legend.borderpad": 0, "legend.labelspacing": 0.25, "legend.columnspacing": 0.8,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 300, "figure.dpi": 300,  # layout measures text at the output dpi
        "image.interpolation": "none",
        "lines.linewidth": 0.75, "patch.linewidth": 0.3,
    })
    return fam


def save_figure(fig, prefix, dpi=300, formats=("png", "pdf"), creator="cartoagent-lite", close=True):
    """Save <prefix>.<fmt> for each format (white background, the tight box with a 0.02 in margin; the PDF's
    Creator is `creator`). Makes the parent folder; closes the figure unless close=False. Returns the paths."""
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in formats:
        p = Path(f"{prefix}.{fmt}")
        fig.savefig(p, dpi=dpi, facecolor="white", bbox_inches="tight", pad_inches=0.02,
                    metadata={"Creator": creator} if fmt == "pdf" else None)
        paths.append(str(p))
    if close:
        import matplotlib.pyplot as plt
        plt.close(fig)
    return paths


_GENE_TOKEN = re.compile(r"[A-Z][A-Z0-9\-/]*[0-9A-Z]\+?")   # a gene symbol ('CD8A', 'HLA-DRA', 'PDGFRB+')


def shorten_genes(name, n_genes):
    """Keep the first `n_genes` genes of each comma-separated gene list inside parentheses of a label name, with
    no ellipsis: 'Podocyte (NPHS1, NPHS2, PODXL)' -> 'Podocyte (NPHS1, NPHS2)' for n_genes 2. A parenthesis whose
    items are not all gene symbols ('(P2)', '(early, late)') is kept as it is; ';' separates lists inside one
    parenthesis. n_genes None or < 1: the name unchanged."""
    if name is None or not n_genes or int(n_genes) < 1:
        return name
    n = int(n_genes)

    def seg(x):
        items = [t.strip() for t in x.split(",")]
        if len(items) > n and all(_GENE_TOKEN.fullmatch(t) for t in items):
            return ", ".join(items[:n])
        return x.strip()

    def rep(m):
        return "(" + "; ".join(seg(x) for x in m.group(1).split(";")) + ")"
    return re.sub(r"\(([^()]*)\)", rep, str(name))


def members_text(members, max_members=None):
    """'10, 37' from a member list (K ints or strings, or a 'K,K' string); with max_members, the first
    max_members then '+n' for the rest ('10, 37, +3')."""
    if members is None:
        return ""
    if isinstance(members, str):
        members = [m.strip() for m in members.split(",") if m.strip()]
    vals = []
    for m in members:
        if m is None or (isinstance(m, float) and np.isnan(m)):
            continue
        vals.append(str(int(m)) if isinstance(m, (int, np.integer, float)) and float(m).is_integer() else str(m))
    if max_members is not None and int(max_members) >= 0 and len(vals) > int(max_members):
        rest = len(vals) - int(max_members)
        vals = vals[:int(max_members)] + [f"+{rest}"]
    return ", ".join(vals)


def label_text(k, name=None, mode="K:name", members=None, max_members=None, name_genes=None):
    """Display label of label K: 'K', 'name', 'K:name' (name == str(K) collapses to 'K'), or with members
    'members:name' -> '10, 37 Macrophage' and 'name (members)' -> 'Macrophage (10, 37)'. members: the labels a
    group holds (a list or 'K,K'); None means the label stands for itself (members = [K]); an empty list (a
    background group) shows the name alone. max_members caps the list ('+n' for the rest); name_genes shortens
    gene lists in parentheses of the name to their first N genes (shorten_genes)."""
    k = str(int(k)) if isinstance(k, (int, np.integer, float)) and float(k).is_integer() else str(k)
    name = None if name is None or (isinstance(name, float) and np.isnan(name)) else str(name)
    if name is not None and name_genes:
        name = shorten_genes(name, name_genes)
    if mode in MEMBER_MODES:
        mem = members_text([k] if members is None else members, max_members)
        if not name:
            return mem or k
        if not mem:
            return name
        return f"{mem} {name}" if mode == "members:name" else f"{name} ({mem})"
    if mode == "K" or not name or name == k:
        return k
    if mode == "name":
        return name
    return f"{k}:{name}"


def size_handles(values, to_size, fmt="{:g}", face=MUTED, edge="none", lw=0.0):
    """Legend handles of dot sizes (for size_legend or a place_legends spec's `handles`): `to_size(v)` gives
    the scatter `s` (points^2)."""
    return [Line2D([], [], ls="", marker="o", markersize=np.sqrt(float(to_size(v))), markerfacecolor=face,
                   markeredgecolor=edge, markeredgewidth=lw, label=fmt.format(v)) for v in values]


# ---------------------------------------------------------------- dot matrix

SIZE_SCALES = ("sqrt", "linear")
DOT_SIZE_SCALES = SIZE_SCALES + ("log1p",)    # log1p: `plot crosstab --size-scale log1p`


def dot_area_fraction(f, scale="sqrt", s0=0.01):
    """Dot area as a fraction of the largest dot, for a size f in [0, 1] (f = 1 fills the cell): 'sqrt' (area ~
    sqrt f), 'linear' (area ~ f) or 'log1p' (area ~ log(1 + f / s0), s0 a share, e.g. 0.01 for 1%: a log scale,
    so a big share is drawn much less than proportionally larger than a small one)."""
    f = np.asarray(f, dtype=float)
    if scale == "sqrt":
        return np.sqrt(f)
    if scale == "linear":
        return f
    if scale == "log1p":
        if not s0 > 0:
            raise ValueError(f"dot size scale log1p needs s0 above 0, got {s0!r}")
        return np.log1p(f / s0) / np.log1p(1.0 / s0)
    raise ValueError(f"unknown dot size scale {scale!r} ({', '.join(DOT_SIZE_SCALES)})")


def dot_matrix(ax, color, size, vmax=None, smax=1.0, cell_mm=3.0, cmap_name=DIV_CMAP, grid=True, vmin=None,
               edge=INK, edge_lw=0.2, scale="sqrt", s0=0.01):
    """Dot plot of two rows x cols matrices on `ax` (row i at y = i + 0.5, top to bottom): dot colour =
    `color` (log2 enrichment; diverging map centred at 0, +-vmax, default the 98th percentile of |color|
    and at least 1; values beyond take the end colours; vmin: a sequential range vmin..vmax instead). Dot
    area grows with `size` / smax (share in [0, 1] by default; a dot of `smax` fills a `cell_mm` cell):
    scale "sqrt" (default, the manuscript convention: area ~ sqrt(share), so small shares stay visible),
    "linear" (area ~ share) or "log1p" (area ~ log(1 + share / s0), see dot_area_fraction). NaN cells are left
    empty. Returns (scatter, to_s, vmax): to_s maps a size value to the scatter `s` (points^2), for
    `size_legend` / `size_handles`."""
    if scale not in DOT_SIZE_SCALES:
        raise ValueError(f"unknown dot size scale {scale!r} ({', '.join(DOT_SIZE_SCALES)})")
    if scale == "log1p":
        dot_area_fraction(0.0, scale, s0)        # checks s0
    c, s = np.asarray(color, dtype=float), np.asarray(size, dtype=float)
    nr, nc = c.shape
    finite = c[np.isfinite(c)]
    vmax = vmax or (max(1.0, float(np.percentile(np.abs(finite), 98))) if finite.size else 1.0)
    vmin = -vmax if vmin is None else vmin
    dmax = (cell_mm * 0.95 / 25.4 * 72) ** 2   # points^2 of a dot filling a cell

    def to_s(v):
        f = np.clip(np.nan_to_num(v) / smax, 0, 1)
        if scale == "log1p":
            return dmax * dot_area_fraction(f, scale, s0)
        return dmax * (np.sqrt(f) if scale == "sqrt" else f)

    yy, xx = np.mgrid[0:nr, 0:nc]
    ok = np.isfinite(c) & np.isfinite(s)
    sc = ax.scatter(xx[ok] + 0.5, yy[ok] + 0.5, s=to_s(s[ok]), c=np.clip(c[ok], vmin, vmax), cmap=cmap(cmap_name),
                    vmin=vmin, vmax=vmax, edgecolors=edge, linewidths=edge_lw)
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)
    if grid:
        for i in range(nr):
            ax.axhline(i + 0.5, color="#eeeeee", lw=0.3, zorder=0)
    return sc, to_s, vmax


# ---------------------------------------------------------------- layout in mm (moved from cartoagent/plotting.py)

def add_axes_mm(fig, x, y, w, h, **kw):
    """Axes at (x, y) mm from the figure's lower-left corner, size w x h mm."""
    W, H = (v / MM for v in fig.get_size_inches())
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


def renderer(fig):
    """The figure's renderer after a draw (to measure text)."""
    fig.canvas.draw()
    return fig.canvas.get_renderer()


def swatch_edge(c):
    """A thin grey edge for near-white swatches (e.g. #FFFFFF), which vanish on a white background; else 'none'."""
    try:
        r, g, b = matplotlib.colors.to_rgb(c)
    except ValueError:
        return "none"
    return "#999999" if 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.92 else "none"
