# Provenance: ported 2026-10-08 from earlier analysis code by the same author (not distributed).
#   The per-section layer pages of the original, generalized to any finished run;
#   redesigned 2026-10-08 (user review): coloured regions, own ids by area, molecule shares, rescued outlines.
"""Overview and zoom figures of a finished tissue-domains run (report only: reads the run's outputs, writes <out>/figures/).

  overview.png  A tissue regions (small-K peel): coloured so that neighbouring regions differ, closed borders; unassigned tissue
                solid plum. B large program domains (fine model, at or above the area floor; program supported (kept)),
                rescued ones (a program its region's average hides, added after the peel) outlined red. C small program
                domains (below the floor: layers, sheaths, fronts, compact bodies; program supported (kept)). D composite with
                the zoom windows. (A pre-v1 home table -- no `presence` column -- is titled as kept by the pre-v1 home check.)
  zooms.png     up to `max_zooms` windows of `zoom_mm`, picked greedily where the most distinct program-supported (kept) programs meet
                (large and small domains counted apart); a window needs >= `min_programs`. None qualify -> no zooms.png.

Every element carries its own id, numbered by area like clusters: R1… regions, L1… large and S1… small program domains (one
id per program: all of a program's domains of that size share it). No element is 100 % one program, so legends say
"L1 · top program 2 · SkeletalMuscleCell, 41 % of molecules" (share of the element's attributed molecules, from the census) and
the program-mass enrichment (theta mass, not a fold of its own genes). Program names come from `figures.alias` (TSV index,
alias) and are provisional until localized and their own pair is program supported; the fine model is named once (`figures.model_label`). Orientation: `figures.orient`, raster operations applied
in order (rot90, rot90cw, transpose, flip_lr, flip_ud), e.g. ["rot90cw"] for the pup.

  python -m cartoagent_lite.tissue_domains figures --config cfg.json
"""
import os

import numpy as np
import pandas as pd

CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#0fa3b1"]   # categorical order; no red: red is reserved for the rescued outline
PASTEL = ["#c6d8ee", "#f4d2bd", "#cde7d7", "#f1e3b0", "#e9cde1", "#d6d1ec", "#d8e7c0", "#f1c9c6", "#c9e4ea", "#e6dccb"]
OTHER, INK, MUTED, BG = "#5c5b55", "#1f1e1b", "#6b6a64", "#fcfbf8"
GREY, BORDER, FAINT, FAINT_LINE = "#d9d8d0", "#6f6e67", "#ebeae4", "#c9c8c0"
UNASSIGNED = "#8e1b6e"                                    # unassigned tissue: solid plum, no region colour or grey uses it
RESCUED = "#c0262d"                                       # outline of rescued large domains
LARGE_D, SMALL_D = "#eb6834", "#2a78d6"                   # panel D
OPS = {"rot90": lambda g: np.rot90(g, 1), "rot90cw": lambda g: np.rot90(g, -1), "transpose": lambda g: g.T,
       "flip_lr": lambda g: g[:, ::-1], "flip_ud": lambda g: g[::-1, :]}
SWAPS = {"rot90", "rot90cw", "transpose"}
DEFAULTS = dict(alias=None, orient=[], title=None, model_label="the fine model", zoom_mm=3.0, max_zooms=4, min_programs=5)


# ------------------------------------------------------------------------------------------------ inputs
def load(rows, beds, home):
    """Rows of the draw of record (peel rows npz, beds tsv) with their region, kept (program supported) large / small program domain and
    rescued flag (home stage dir: thin_beds.npz, home_verdicts.tsv; census/theta_mass_beds.tsv and region_composition.tsv
    when present). Without large domains in the run (home.large_domains off) the rescued coarse families stand in."""
    z = np.load(rows)
    bt = pd.read_csv(beds, sep="\t")
    stable = bt.bed[(bt.bed >= 0) & (bt.stable == 1) & (bt.n_hex > 0)].astype(int).tolist()
    region = np.where(np.isin(z["bed"], stable), z["bed"], -1).astype(float)
    tissue = z["intissue"].astype(bool) if "intissue" in z.files else np.ones(len(region), bool)
    tb = np.load(os.path.join(home, "thin_beds.npz"))
    hv = pd.read_csv(os.path.join(home, "home_verdicts.tsv"), sep="\t")
    kept = {t: set(hv.factor[(hv.tier == t) & hv.kept.astype(bool)].astype(int)) for t in ("fine", "coarse", "large")}
    enr = {(t, int(f)): e for t, f, e in zip(hv.tier, hv.factor, hv.enrichment)}
    small = np.where(np.isin(tb["prog"], list(kept["fine"])), tb["prog"], -1).astype(float)
    n = len(small)
    if "lfam" in tb.files:
        large = np.where(np.isin(tb["lfam"], list(kept["large"])), tb["lfam"], -1).astype(float)
        rescued = (tb["lres"] == 1) & (large >= 0)
        ltier, lpre = "large", "L"
    else:                                     # an earlier home stage: only the rescued subset exists
        cf = tb["cfam"] if "cfam" in tb.files else -np.ones(n, int)
        large = np.where(np.isin(cf, list(kept["coarse"])), cf, -1).astype(float)
        rescued = large >= 0
        ltier, lpre = "coarse", "CF"
    share = {}
    tmf = os.path.join(home, "census", "theta_mass_beds.tsv")
    if os.path.exists(tmf):                   # the element's own program, as a share of the molecules attributed in it
        tm = pd.read_csv(tmf, sep="\t")
        tot = tm.groupby("bed").mass.sum()
        for f, b, m in zip(tm.factor, tm.bed, tm.mass):
            share[(str(b), int(f))] = m / tot[b] if tot[b] > 0 else np.nan
    comp = os.path.join(home, "region_composition.tsv")
    comp = pd.read_csv(comp, sep="\t") if os.path.exists(comp) else None
    return dict(x=z["x"], y=z["y"], region=region, tissue=tissue, small=small, large=large, rescued=rescued, enr=enr,
                share=share, comp=comp, ltier=ltier, lpre=lpre, v1="presence" in hv.columns)


def names(path):
    if not path:
        return {}
    a = pd.read_csv(path, sep="\t")
    return {int(i): str(n).split(" [")[0] for i, n in zip(a.iloc[:, 0], a.iloc[:, 1]) if isinstance(n, str) and n}


def lab(f, N):
    return f"{f} · {N[f]}" if N.get(f) else f"{f}"


def ids_by_area(arr, prefix):
    """{value: 'R1'…} numbered by area (rows), largest first, like cluster ids."""
    c = pd.Series(arr[arr >= 0]).value_counts()
    return {int(v): f"{prefix}{i + 1}" for i, v in enumerate(c.index)}


# ------------------------------------------------------------------------------------------------ raster
def hex_raster(x, y, arrs, pitch, units_per_um, ops):
    """Raster of a pointy-top hexagon lattice on the half-pitch grid (each hexagon fills two adjacent pixels, no moiré),
    re-oriented by `ops`. Returns the grids and the pixel size (width, height) in mm."""
    dy = pitch * np.sqrt(3) / 2
    ix = np.round((x - x.min()) / (pitch / 2)).astype(int)
    iy = np.round((y - y.min()) / dy).astype(int)
    out = []
    for a in arrs:
        g = np.full((iy.max() + 1, ix.max() + 2), np.nan)
        g[iy, ix] = a; g[iy, ix + 1] = a
        for o in ops:
            g = OPS[o](g)
        out.append(np.ascontiguousarray(g))
    mm = units_per_um * 1000.0
    w, h = pitch / 2 / mm, dy / mm
    if sum(o in SWAPS for o in ops) % 2:
        w, h = h, w
    return out, w, h


def edges(G):
    """Pixels on a boundary between two different finite values (both sides marked)."""
    b = np.zeros(G.shape, bool)
    d = np.isfinite(G[:, :-1]) & np.isfinite(G[:, 1:]) & (G[:, :-1] != G[:, 1:]); b[:, :-1] |= d; b[:, 1:] |= d
    d = np.isfinite(G[:-1, :]) & np.isfinite(G[1:, :]) & (G[:-1, :] != G[1:, :]); b[:-1, :] |= d; b[1:, :] |= d
    return b


def outline(mask, width=1):
    """Pixels of `mask` within `width` px of a non-mask pixel: a closed outline. The raster's edge is not a boundary (a
    cropped zoom window does not outline what it cuts)."""
    from scipy import ndimage
    p = np.pad(mask, width, mode="edge")
    inner = ndimage.binary_erosion(p, iterations=width, border_value=1)[width:-width, width:-width]
    return mask & ~inner


def line_px(G, panel_in, dpi=170, pts=1.6):
    """Outline width in raster pixels that survives display at `dpi`: one raster pixel is often under one screen pixel."""
    return max(1, int(round(G.shape[1] / (panel_in * dpi) * pts * dpi / 72)))


def region_colours(GR, n_col=len(PASTEL)):
    """Greedy map colouring: regions touching in the raster get different colours (largest first, most constrained)."""
    adj = {}
    for a, b in ((GR[:, :-1], GR[:, 1:]), (GR[:-1, :], GR[1:, :])):
        m = (a >= 0) & (b >= 0) & (a != b)
        for u, v in set(zip(a[m].astype(int).tolist(), b[m].astype(int).tolist())):
            adj.setdefault(u, set()).add(v); adj.setdefault(v, set()).add(u)
    size = pd.Series(GR[GR >= 0]).value_counts()
    col = {}
    for r in sorted(size.index.astype(int), key=lambda r: (-len(adj.get(r, ())), -size[r])):
        used = {col[v] for v in adj.get(r, ()) if v in col}
        col[r] = next((c for c in range(n_col) if c not in used), int(r) % n_col)
    return {r: PASTEL[c] for r, c in col.items()}


# ------------------------------------------------------------------------------------------------ drawing helpers
def _rgb(c):
    import matplotlib.colors as mc
    return np.array(mc.to_rgb(c))


def backdrop(GR, GT, mode, rcol=None):
    """RGB backdrop. mode 'regions': each region its colour, closed dark borders (region | region, region | unassigned,
    tissue | off-tissue), unassigned solid plum. 'grey': regions grey with borders, unassigned solid plum. 'faint': one light
    tone, light borders. 'zoom': regions in their colours faded halfway to white, dark borders, unassigned solid plum."""
    rgb = np.ones(GR.shape + (3,)) * _rgb(BG)
    tis = GT == 1
    reg = tis & (GR >= 0)
    un = tis & ~reg
    if mode == "faint":
        rgb[tis] = _rgb(FAINT)
    else:
        rgb[un] = _rgb(UNASSIGNED)      # ponytail: solid fill; a pixel hatch vanishes when the raster is downsampled
        if mode == "grey":
            rgb[reg] = _rgb(GREY)
        else:
            for r, c in rcol.items():
                m = GR == r
                rgb[m] = _rgb(c) if mode == "regions" else 0.3 * _rgb(c) + 0.7 * np.ones(3)   # zoom: a hint, borders carry it
    lab = np.where(tis, np.where(GR >= 0, GR, -1.0), np.nan)
    bd = edges(lab) & tis
    if mode == "faint":
        bd &= reg & edges(np.where(reg, GR, np.nan))
    rgb[bd] = _rgb(FAINT_LINE if mode == "faint" else BORDER)
    return rgb


def paint(rgb, G, colours, alpha=1.0):
    for v, c in colours.items():
        m = G == v
        rgb[m] = (1 - alpha) * rgb[m] + alpha * _rgb(c)
    return rgb


def anchor(G, v, ext):
    """A label point inside the largest connected piece of value v."""
    from scipy import ndimage
    lb, n = ndimage.label(G == v)
    if n == 0:
        return None
    big = 1 + int(np.argmax(ndimage.sum(np.ones_like(lb), lb, range(1, n + 1))))
    yy, xx = np.where(lb == big); k = np.argmin((yy - yy.mean()) ** 2 + (xx - xx.mean()) ** 2)
    H, W = G.shape; x0, x1, y0, y1 = ext
    return x0 + (xx[k] + 0.5) / W * (x1 - x0), y1 - (yy[k] + 0.5) / H * (y1 - y0)


def put_labels(ax, G, ids, values, ext, size=7):
    import matplotlib.patheffects as pe
    halo = [pe.withStroke(linewidth=2.4, foreground="white")]
    for v in values:
        p = anchor(G, v, ext)
        if p:
            ax.text(*p, ids[v], fontsize=size, color=INK, ha="center", va="center", fontweight="bold", path_effects=halo)


def scalebar(ax, ext):
    x0, x1, y0, y1 = ext
    L = 1.0 if (x1 - x0) > 3 else 0.5
    xs, ys = x0 + 0.04 * (x1 - x0), y0 + 0.04 * (y1 - y0)
    ax.plot([xs, xs + L], [ys, ys], color=INK, lw=2.2, solid_capstyle="butt")
    ax.text(xs + L / 2, ys + 0.015 * (y1 - y0), f"{L:g} mm", ha="center", va="bottom", fontsize=8, color=INK)


def legend(ax, items, title, fontsize=7.4):
    from matplotlib.patches import Patch
    ax.set_axis_off()
    hs = [Patch(facecolor=c, edgecolor=(e or "none"), linewidth=1.4, label=(l if len(l) <= 92 else l[:90] + "…"))
          for l, c, *rest in items for e in [rest[0] if rest else None]]
    ax.legend(handles=hs, title=title, loc="upper left", frameon=False, fontsize=fontsize, title_fontsize=fontsize + 0.8,
              handlelength=1.2, borderaxespad=0, alignment="left")


def present(G):
    a = pd.Series(G[np.isfinite(G) & (G >= 0)]).value_counts()
    return [int(v) for v in a.index]


def describe(d, N, f, bed, tier):
    """'top program 2 · SkeletalMuscleCell, 41 % of molecules; program mass 8× enriched' (share when the census is present).
    Not "mostly": the top program often holds well under half of an element's molecules. The × value is the factor's
    theta-mass enrichment in the bed (home_verdicts.tsv `enrichment`), not a fold of its own genes: the core-gene evidence is
    the presence label, not this number."""
    s = d["share"].get((bed, f))
    e = d["enr"].get((tier, f))
    out = f"top program {lab(f, N)}"
    if s is not None and np.isfinite(s):
        out += f", {s:.0%} of molecules"
    if e is not None and np.isfinite(e):
        out += f"; program mass {e:.0f}× enriched"
    return out


def region_text(d, N, b):
    if d["comp"] is None:
        return ""
    sug = dict(zip(d["comp"].region.astype(str), d["comp"].suggested.fillna("")))
    toks = sug.get(f"P{b}", "").split()[:2]
    return ", ".join(f"{lab(int(t.split(':')[0]), N)} {float(t.split(':')[1]):.0%}" for t in toks)


# ------------------------------------------------------------------------------------------------ zoom choice
def pick_zooms(GD, GF, win, max_n, min_programs, min_px=8):
    """Greedy windows (win = (rows, cols) pixels) holding the most distinct kept (program supported) programs (large and small domains
    counted apart); each next window must not overlap the earlier ones. Returns [(row0, col0, n_programs)].
    ponytail: one uniform_filter per program, O(programs x pixels); fine at ~200 programs on a slide raster."""
    from scipy import ndimage
    H, W = GD.shape
    wy, wx = win
    if wy >= H or wx >= W:
        return []
    score = np.zeros((H, W))
    for G in (GD, GF):
        for v in np.unique(G[np.isfinite(G) & (G >= 0)]):
            px = ndimage.uniform_filter((G == v).astype(float), size=(wy, wx), mode="constant") * wy * wx
            score += px >= min_px
    hy, hx = wy // 2, wx // 2
    valid = np.zeros((H, W), bool)
    valid[hy:H - (wy - hy) + 1, hx:W - (wx - hx) + 1] = True        # the whole window inside the raster
    score[~valid] = 0
    out = []
    while len(out) < max_n:
        i, j = np.unravel_index(np.argmax(score), score.shape)
        if score[i, j] < min_programs:
            break
        out.append((int(i - hy), int(j - hx), int(score[i, j])))
        score[max(i - wy, 0):i + wy, max(j - wx, 0):j + wx] = 0     # no overlap with this window
    return out


# ------------------------------------------------------------------------------------------------ figures
def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def overview(d, G, pw, ph, N, fc, out):
    plt = _plt()
    GR, GL, GS, GT, GX = G
    H, W = GR.shape; ext = (0, W * pw, 0, H * ph)
    asp = (H * ph) / (W * pw); FW = 25.0; mw = FW / 3.3
    FH = 2 * (mw * asp + 0.55) + 1.0
    fig = plt.figure(figsize=(FW, FH), facecolor=BG)
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 0.68, 1, 0.68], left=0.01, right=0.99, top=1 - 1.0 / FH, bottom=0.01,
                          wspace=0.03, hspace=0.10)
    axs = [[fig.add_subplot(gs[r, 2 * c]) for c in range(2)] for r in range(2)]
    lgs = [[fig.add_subplot(gs[r, 2 * c + 1]) for c in range(2)] for r in range(2)]
    for row in axs:
        for ax in row:
            ax.set_axis_off()
    rid, lid, sid = d["rid"], d["lid"], d["sid"]
    # A: tissue regions
    ax = axs[0][0]
    ax.imshow(backdrop(GR, GT, "regions", d["rcol"]), extent=ext, interpolation="nearest")
    region, tissue = d["region"], d["tissue"]
    size = pd.Series(region[region >= 0]).value_counts()
    big = [int(b) for b in size.index[size >= 0.01 * tissue.sum()]]
    put_labels(ax, GR, rid, big, ext, size=6.8)
    cov = float((region >= 0)[tissue].mean()) if tissue.any() else 0.0
    items = [(f"{rid[b]}" + (f" · {region_text(d, N, b)}" if region_text(d, N, b) else ""), d["rcol"][b]) for b in big[:16]]
    if len(big) > 16:
        items.append((f"{len(big) - 16} more labelled regions (R{17}–R{len(big)})", GREY))
    items.append((f"unassigned tissue (no stable region), {1 - cov:.0%}", UNASSIGNED))
    legend(lgs[0][0], items, f"Tissue regions: {size.size}, {cov:.0%} of tissue. Drawn by the small-K peel;\n"
                             "mixtures, listed by their main fine programs (share of molecules).\nColours only separate neighbours.")
    ax.set_title("A  Tissue regions", fontsize=10.5, loc="left", color=INK); scalebar(ax, ext)
    # B: large, C: small program domains
    kept_by = ("program supported by its own core genes (presence rule v1)" if d.get("v1") else
               "kept by the pre-v1 home check (fixed 3x line)")
    for (r, c), Gx, ids, tier, pre, letter, what in (((0, 1), GL, lid, d["ltier"], d["lpre"], "B", "Large program domains"),
                                                     ((1, 0), GS, sid, "fine", "T", "C", "Small program domains")):
        ax = axs[r][c]
        rgb = backdrop(GR, GT, "faint")
        order = present(Gx)
        col = {v: (CAT[i] if i < len(CAT) else OTHER) for i, v in enumerate(order)}
        rgb = paint(rgb, Gx, col)
        if letter == "B":
            rgb[outline(GX == 1, line_px(GX, mw))] = _rgb(RESCUED)
        ax.imshow(rgb, extent=ext, interpolation="nearest")
        put_labels(ax, Gx, ids, order[:len(CAT)], ext)
        items = [(ids[v] + " · " + describe(d, N, v, pre + str(v), tier), col[v]) for v in order[:len(CAT)]]
        if len(order) > len(CAT):
            items.append((f"{len(order) - len(CAT)} more ({ids[order[len(CAT)]]}–{ids[order[-1]]}), one neutral colour", OTHER))
        if letter == "B":
            items.append(("red outline: rescued — a program its tissue region's average hides, added after the peel", "#ffffff", RESCUED))
            title = ("Large program domains: at or above the area floor; one fine\nprogram dominates (never all of it); " + kept_by)
        else:
            title = ("Small program domains: below the area floor (layers, sheaths,\nfronts, compact bodies); " + kept_by)
        legend(lgs[r][c], items, title)
        ax.set_title(f"{letter}  {what}: {len(order)} programs", fontsize=10.5, loc="left", color=INK); scalebar(ax, ext)
    # D: composite
    ax = axs[1][1]
    rgb = backdrop(GR, GT, "grey")
    rgb = paint(rgb, np.where(GL >= 0, 1.0, np.nan), {1.0: LARGE_D}, alpha=0.85)
    rgb = paint(rgb, np.where(GS >= 0, 1.0, np.nan), {1.0: SMALL_D})
    ax.imshow(rgb, extent=ext, interpolation="nearest")
    import matplotlib.patches as mp
    wy, wx = d["win"]
    for k, (i, j, _n) in enumerate(d["zooms"]):
        ax.add_patch(mp.Rectangle((j * pw, (H - i - wy) * ph), wx * pw, wy * ph, fill=False, ec=INK, lw=1.2))
        ax.text(j * pw, (H - i) * ph, f" Z{k + 1}", fontsize=8, color=INK, va="bottom", fontweight="bold")
    legend(lgs[1][1], [("tissue region", GREY), ("unassigned tissue", UNASSIGNED), ("large program domain", LARGE_D),
                       ("small program domain (drawn on top)", SMALL_D)]
           + ([(f"Z1–Z{len(d['zooms'])}: zoom windows", "#ffffff", INK)] if d["zooms"] else []), "Composite")
    ax.set_title("D  Composite", fontsize=10.5, loc="left", color=INK); scalebar(ax, ext)
    fig.suptitle(fc["title"], fontsize=13, color=INK, x=0.01, ha="left", y=1 - 0.25 / FH)
    fig.text(0.01, 1 - 0.62 / FH, f"Programs from {fc['model_label']}. Ids are per figure, numbered by area (R regions, L large and "
             "S small program domains); '24 · Nerve' = program 24 of that model with its current, provisional name.",
             fontsize=9.5, color=MUTED, ha="left", va="top")
    fig.savefig(out, dpi=170, facecolor=BG); plt.close(fig)
    return out


def zoom_page(d, G, pw, ph, N, fc, out):
    plt = _plt()
    GR, GL, GS, GT, GX = G
    zs, (wy, wx) = d["zooms"], d["win"]
    n = len(zs); ncol = min(n, 2); nrow = (n + 1) // 2
    FH = 8.2 * nrow + 0.8
    fig = plt.figure(figsize=(21 * ncol / 2 + 1, FH), facecolor=BG)
    gs = fig.add_gridspec(nrow, 2 * ncol, width_ratios=[1, 0.95] * ncol, left=0.01, right=0.99, top=1 - 0.8 / FH,
                          bottom=0.01, wspace=0.04, hspace=0.10)
    rid, lid, sid = d["rid"], d["lid"], d["sid"]
    for k, (i, j, nprog) in enumerate(zs):
        r, c = divmod(k, 2)
        sl = (slice(i, i + wy), slice(j, j + wx))
        gr, gl, gs_, gt, gx = (g[sl] for g in G)
        ext = (0, wx * pw, 0, wy * ph)
        ax = fig.add_subplot(gs[r, 2 * c]); lg = fig.add_subplot(gs[r, 2 * c + 1]); ax.set_axis_off()
        rgb = backdrop(gr, gt, "zoom", d["rcol"])
        larges, smalls = present(gl), present(gs_)
        lcol = {v: (CAT[q] if q < len(CAT) else OTHER) for q, v in enumerate(larges)}
        scol = {v: (CAT[q] if q < len(CAT) else OTHER) for q, v in enumerate(smalls)}
        rgb = paint(rgb, gl, lcol, alpha=0.35)                               # large: light tint of its colour + outline
        for v in larges:
            rgb[outline(gl == v)] = _rgb(lcol[v])
        rgb[outline(gx == 1)] = _rgb(RESCUED)
        rgb = paint(rgb, gs_, scol)                                          # small: solid
        ax.imshow(rgb, extent=ext, interpolation="nearest")
        import matplotlib.patches as mp
        ax.add_patch(mp.Rectangle((ext[0], ext[2]), ext[1] - ext[0], ext[3] - ext[2], fill=False, lw=1.2, ec=INK, zorder=5))  # window frame
        regs = [b for b in present(gr) if (gr == b).sum() >= 0.02 * gr.size]
        put_labels(ax, gr, rid, regs, ext, size=7.5)
        put_labels(ax, gl, lid, larges, ext, size=8)
        put_labels(ax, gs_, sid, smalls[:len(CAT)], ext, size=8)
        items = [(f"{rid[b]}" + (f" · {region_text(d, N, b)}" if region_text(d, N, b) else ""), d["rcol"][b]) for b in regs[:6]]
        items += [(lid[v] + " · " + describe(d, N, v, d["lpre"] + str(v), d["ltier"]), lcol[v], lcol[v]) for v in larges[:len(CAT)]]
        items += [(sid[v] + " · " + describe(d, N, v, "T" + str(v), "fine"), scol[v]) for v in smalls[:len(CAT)]]
        rest = len(smalls) - len(CAT)
        if rest > 0:
            items.append((f"{rest} more small domains in view (unlabelled, neutral colour)", OTHER))
        legend(lg, items, "Regions R (faded colours, dark borders); large domains L\n(tint + outline; red outline = rescued); "
                          "small domains S (solid)", fontsize=7.2)
        scalebar(ax, ext)
        ax.set_title(f"Z{k + 1}  {wx * pw:.1f} mm window, {nprog} distinct programs", fontsize=10.5, loc="left", color=INK)
    fig.suptitle(f"{fc['title']}: zooms where the most distinct programs meet (picked automatically)", fontsize=12.5, color=INK,
                 x=0.01, ha="left")
    fig.savefig(out, dpi=170, facecolor=BG); plt.close(fig)
    return out


def run(cfg, out_dir=None, log=print):
    """Draw overview.png (and zooms.png when a window qualifies) from a finished run. Returns the written paths."""
    from cartoagent_lite import tissue_domains as TD
    rows, beds = TD._record_draw(cfg)
    return run_files(rows, beds, TD.stage_dir(cfg, "home"), out_dir or os.path.join(cfg["out"], "figures"), cfg["name"],
                     cfg["lattice_um"], cfg["units_per_um"], cfg.get("figures"), log)


def run_files(rows, beds, home, out_dir, name, lattice_um, units_per_um=None, figures=None, log=print, profile=None):
    """run() on explicit files: the record draw's peel rows / beds and the home stage dir. units_per_um None = the
    profile's thin_tier.units_per_um (profiles.units_per_um; neither refuses: no 1.0 default)."""
    from cartoagent_lite import profiles
    units_per_um = profiles.units_per_um(units_per_um, profile)
    fc = dict(DEFAULTS, **(figures or {}))
    fc["title"] = fc["title"] or name
    os.makedirs(out_dir, exist_ok=True)
    d = load(rows, beds, home)
    N = names(fc["alias"])
    pitch = lattice_um * units_per_um
    G, pw, ph = hex_raster(d["x"], d["y"], [d["region"], d["large"], d["small"], d["tissue"].astype(float),
                                            d["rescued"].astype(float)], pitch, units_per_um, fc["orient"])
    d["rid"] = ids_by_area(d["region"][d["tissue"]], "R")
    d["lid"] = ids_by_area(d["large"], "L")
    d["sid"] = ids_by_area(d["small"], "S")
    d["rcol"] = region_colours(G[0])
    d["win"] = (max(int(round(fc["zoom_mm"] / ph)), 10), max(int(round(fc["zoom_mm"] / pw)), 10))
    d["zooms"] = pick_zooms(G[1], G[2], d["win"], int(fc["max_zooms"]), int(fc["min_programs"])) if fc["max_zooms"] else []
    paths = [overview(d, G, pw, ph, N, fc, os.path.join(out_dir, "overview.png"))]
    if d["zooms"]:
        paths.append(zoom_page(d, G, pw, ph, N, fc, os.path.join(out_dir, "zooms.png")))
    log(f"figures: {', '.join(paths)} ({len(d['zooms'])} zooms)")
    return paths
