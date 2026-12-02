#!/usr/bin/env python3
# Provenance: the pixel grid (Frame, auto_scale, make_frame, box_frame, fit_image), the overlays (add_outline,
#   add_scalebar and the scale-bar label rules), the legend rows and the two punkst argument lists are moved from
#   seqscope/cartoagent cartoagent/commands/draw.py (Apache-2.0) at c6a0d46de81908530b2244cc23dc1ce94d5c6cb2, and
#   the sidecar keys from cartoagent/orient.py write_sidecar / Placement.describe; the script, the figure and the
#   default scale bar are new. Transform: adapt (errors are MapsError, log lines go to a `note` callback, an outline
#   is a list of rings instead of a shapely geometry). See PROVENANCE.tsv.
"""maps — pixel maps of the factors or of a few genes of a deployed Dataset, for an ROI or a box.

    python3 cartoagent_lite/maps.py factors --dataset s3://bucket/path/catalog.yaml --model MODEL \
        (--roi FILE.geojson | --box X0,Y0,X1,Y1) [--factors K,K [--others '#404040']] [--color-table TSV] [--name N]
    python3 cartoagent_lite/maps.py genes --dataset s3://bucket/path/catalog.yaml --genes G1,G2 \
        (--roi FILE.geojson | --box X0,Y0,X1,Y1) [--density-background] [--name N]

The Dataset is read anonymously over https. punkst reads the molecules of the box (`export-pmtiles`, only the tiles
the box needs) and draws them (`draw-pixel-factors`, `draw-pixel-features`); cartoagent_lite.punkst_run finds or
downloads it. Results (plain files) go to --out-dir, working files (punkst, the molecule table, colour tables) to
--work. No record of how a result was made is kept. Exit 0 done; 2 wrong usage or a stop (one sentence on stderr
after `error: `).

Stage 1 of the map drawing: one model's factor map and gene maps of an ROI or a box, each with the ROI outline, a
scale bar and a legend. A whole Sample, more than 4 genes, cell outlines, hexagons, molecule dots, image rasters,
panels, turned images and the majority label per pixel are not drawn here (cartoagent draws them).

The pixel grid. Every image of one box and one --scale has the same size and bounds: the box [xmin, xmax) x
[ymin, ymax) is widened outward to the --scale grid, W = (xmax - xmin) / scale and H likewise; pixel (i, j) covers
x in [xmin + i * scale, xmin + (i + 1) * scale); row 0 is ymin (punkst's orientation: y runs down the image).
cartoagent's `draw factors` and `draw genes` use these same functions, so the same box and scale give the same
image in both.

Each image has a sidecar <png>.json with the micrometres per pixel, the bounds and the map from µm to pixel, in
the form cartoagent writes for an image that was not turned.
"""

from __future__ import annotations

import argparse
import difflib
import importlib.util
import json
import math
import os
import sys
import time
from pathlib import Path

PACKAGES = ("numpy", "pandas", "matplotlib")


def missing_packages():
    return [p for p in PACKAGES if importlib.util.find_spec(p) is None]


def packages_sentence(missing):
    return ("Drawing maps needs the Python packages numpy, pandas and matplotlib, and "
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
from PIL import Image, ImageDraw, ImageFont  # noqa: E402  (Pillow comes with matplotlib)

DEFAULT_SCALE = 0.5
MIN_MOL_PER_PX = 0.2        # density_scale target: mean molecules per pixel
MAX_DENSITY_SCALE = 2.0     # density_scale never goes coarser than this
AUTO_SCALES = (0.5, 1, 2, 4, 5, 10, 20, 50, 100)
MAX_PIXELS = 16_000_000
MAX_GENES = 4               # a gene map with more colours than this cannot be read
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]   # the gene colours
FACTOR_SUBCOMMANDS = ("export-pmtiles", "draw-pixel-factors")
GENE_SUBCOMMANDS = ("export-pmtiles", "draw-pixel-features")
THREADS = 8
LEGEND_ROWS = 14            # rows of the legend drawn on the figure (the legend table always holds every row)
PIXEL_CONVENTION = "pixel (c, r) covers [c, c+1) x [r, r+1) in (u, v); row 0 at the top"


class MapsError(ValueError):
    """Something the user can fix; str(e) is one plain sentence."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


# ---------------------------------------------------------------- frame

class Frame:
    """Pixel grid shared by all images of a run. whole=True: the whole Sample."""

    BOX_OPTION = "--box"        # the option named when the box is too small (cartoagent: --bbox)

    def __init__(self, xmin, ymin, xmax, ymax, scale, whole=False):
        self.scale = float(scale)
        self.xmin, self.ymin = float(xmin), float(ymin)
        self.width = int(round((float(xmax) - self.xmin) / self.scale))
        self.height = int(round((float(ymax) - self.ymin) / self.scale))
        if self.width < 2 or self.height < 2:
            raise MapsError(f"image would be {self.width}x{self.height} px; check {self.BOX_OPTION}/--scale")
        self.xmax = self.xmin + self.width * self.scale
        self.ymax = self.ymin + self.height * self.scale
        self.whole = whole
        self.given = None       # the box as given (the box + --pad) when snapping to the grid changed it

    def __repr__(self):
        return f"Frame({self.bounds}, scale={self.scale:g}, size={self.size})"

    @property
    def bounds(self):
        return (self.xmin, self.ymin, self.xmax, self.ymax)

    @property
    def size(self):
        return (self.width, self.height)

    def punkst_args(self, shift=0.0):
        """--xmin .. --ymax (+ --scale). shift moves the box by `shift` µm (pixel-centre sampling)."""
        f = lambda v: f"{v + shift:.6f}"   # noqa: E731
        return ["--xmin", f(self.xmin), "--xmax", f(self.xmax), "--ymin", f(self.ymin),
                "--ymax", f(self.ymax), "--scale", f"{self.scale:g}"]

    def to_px(self, x, y):
        """µm -> continuous pixel coordinates (row 0 = ymin)."""
        return ((np.asarray(x, dtype=float) - self.xmin) / self.scale,
                (np.asarray(y, dtype=float) - self.ymin) / self.scale)

    def describe(self):
        d = {"bounds": [round(v, 4) for v in self.bounds], "scale": self.scale, "size": list(self.size)}
        if self.given is not None:
            d["bbox_given"] = [round(v, 4) for v in self.given]
            d["bbox_snapped"] = True
        return d


def density_scale(density, min_per_px=None):
    """Default µm/px for a Sample whose mean molecule density is `density` molecules per µm²: the smallest
    AUTO_SCALES step >= DEFAULT_SCALE that gives at least `min_per_px` (MIN_MOL_PER_PX) molecules per pixel, never
    coarser than MAX_DENSITY_SCALE; DEFAULT_SCALE when the density is unknown (None or 0)."""
    min_per_px = MIN_MOL_PER_PX if min_per_px is None else float(min_per_px)
    if not density:
        return DEFAULT_SCALE
    for s in AUTO_SCALES:
        if s >= DEFAULT_SCALE and density * s * s >= min_per_px:
            return float(min(s, MAX_DENSITY_SCALE))
    return float(MAX_DENSITY_SCALE)


def auto_scale(bounds, scale=None, max_pixels=MAX_PIXELS, base=DEFAULT_SCALE, note=_quiet):
    """`scale` if given; else `base`, or the smallest AUTO_SCALES step >= base with <= max_pixels."""
    if scale is not None:
        if scale <= 0:
            raise MapsError("--scale must be > 0")
        return float(scale)
    w, h = bounds[2] - bounds[0], bounds[3] - bounds[1]
    for s in (base,) + tuple(v for v in AUTO_SCALES if v > base):
        if (w / s) * (h / s) <= max_pixels:
            if s != base:
                note("frame %.0fx%.0f um: --scale %g um/px (auto, <= %d Mpx)", w, h, s, max_pixels // 10**6)
            return float(s)
    return float(AUTO_SCALES[-1])


def make_frame(bounds, scale=None, pad=0.0, whole=False, max_pixels=MAX_PIXELS, base=DEFAULT_SCALE, frame=None,
               note=_quiet):
    """Frame for (xmin, ymin, xmax, ymax) + pad, snapped outward to the scale grid. frame: the Frame class to
    make (default Frame)."""
    xmin, ymin, xmax, ymax = (float(v) for v in bounds)
    xmin, ymin, xmax, ymax = xmin - pad, ymin - pad, xmax + pad, ymax + pad
    if xmin >= xmax or ymin >= ymax:
        raise MapsError(f"empty box {bounds}")
    s = auto_scale((xmin, ymin, xmax, ymax), scale, max_pixels, base, note=note)
    x0, y0 = math.floor(xmin / s + 1e-9) * s, math.floor(ymin / s + 1e-9) * s
    x1, y1 = math.ceil(xmax / s - 1e-9) * s, math.ceil(ymax / s - 1e-9) * s
    return (frame or Frame)(x0, y0, x1, y1, s, whole=whole)


def box_frame(bbox, scale=None, pad=0.0, base=DEFAULT_SCALE, frame=None, note=_quiet):
    """make_frame for a box the user gave. When the box's edges are not on the --scale grid the frame is widened
    outward to it, so that maps of other boxes at the same scale share one pixel grid; `note` then says so with
    the frame actually drawn, and the frame keeps the box as given (its describe() adds bbox_given, which goes
    into the sidecar)."""
    fr = make_frame(bbox, scale, pad, base=base, frame=frame, note=note)
    given = tuple(float(v) + d for v, d in zip(bbox, (-pad, -pad, pad, pad)))
    if any(abs(a - b) > 1e-6 for a, b in zip(given, fr.bounds)):
        fr.given = given
        note("the box %s was widened to the --scale %g grid (the frame of every map at this scale starts on "
             "a multiple of %g um): the image covers x %g..%g, y %g..%g, %d x %d px. A box whose edges are "
             "multiples of %g is drawn exactly", " ".join(f"{v:g}" for v in given), fr.scale, fr.scale,
             fr.xmin, fr.xmax, fr.ymin, fr.ymax, fr.width, fr.height, fr.scale)
    return fr


def fit_image(png, frame, note=_quiet):
    """Crop or pad (black, at the far edges) a tool's PNG to exactly frame.size; returns the size the tool
    wrote. Origins agree, so this keeps alignment."""
    im = Image.open(png)
    got = im.size
    if got != frame.size:
        canvas = Image.new(im.mode, frame.size, 0)
        canvas.paste(im.crop((0, 0, min(got[0], frame.width), min(got[1], frame.height))), (0, 0))
        canvas.save(png)
        note("%s: %dx%d -> %dx%d", Path(png).name, *got, *frame.size)
    return got


# ---------------------------------------------------------------- overlays

def hex_to_rgb(h):
    """'#ff6565' or 'ff6565' (or '#f66') -> (255, 101, 101)."""
    s = str(h).strip().lstrip("#")
    if len(s) == 3:
        s = "".join(c * 2 for c in s)
    if len(s) != 6:
        raise MapsError(f"not a hex color: {h!r}")
    try:
        return tuple(int(s[i:i + 2], 16) for i in (0, 2, 4))
    except ValueError:
        raise MapsError(f"not a hex color: {h!r}") from None


def rgb_to_hex(rgb):
    return "#{:02x}{:02x}{:02x}".format(*(max(0, min(255, int(round(v)))) for v in rgb))


def _rgb(color):
    return tuple(color) if isinstance(color, (tuple, list)) else hex_to_rgb(color)


def add_outline(png, outlines, frame, width=2):
    """Draw region outlines on a frame image. outlines: [(colour, [ring, ...])], a colour as '#rrggbb' or an
    (r, g, b) tuple and each ring an (n, 2) array of µm (an exterior boundary; closed here). `frame` is anything
    with to_px(x, y) -> pixel coords."""
    im = Image.open(png).convert("RGB")
    d = ImageDraw.Draw(im)
    for color, rings in outlines:
        c = _rgb(color)
        for ring in rings:
            x, y = frame.to_px(*np.asarray(ring).T)
            pts = list(zip(x.tolist(), y.tolist()))
            d.line(pts + pts[:1], fill=c, width=int(width), joint="curve")
    im.save(png)


def _font(px):
    """(font, has_micro): DejaVu Sans from matplotlib when available (has 'µ'), else PIL's default."""
    try:
        from matplotlib import font_manager
        path = font_manager.findfont("DejaVu Sans")
        try:
            return ImageFont.truetype(path, px), True
        except TypeError:     # a Pillow that takes whole pixel sizes only
            return ImageFont.truetype(path, int(round(px))), True
    except Exception:     # noqa: BLE001 - any font problem: fall back to the bitmap font
        px = int(round(px))
        try:
            return ImageFont.load_default(size=px), False
        except TypeError:     # Pillow < 10.1
            return ImageFont.load_default(), False


def expansion_note(expansion):
    """'expansion-corrected (3x)' for an Expansion factor other than 1, else ''."""
    e = float(expansion or 1.0)
    return f"expansion-corrected ({e:g}x)" if e != 1 else ""


def scalebar_units(um, expansion=1.0):
    """Length in Catalog coordinate units of a scale bar of `um` tissue µm: um x the Expansion factor (an expansion
    assay's coordinates are tissue µm times the factor)."""
    return float(um) * float(expansion or 1.0)


PT_MM = 25.4 / 72           # one typographic point in mm
SCALEBAR_LABEL_DIV = 22     # default label height: the shorter image side / 22 pixels (at least 10)


def scalebar_label_px(size, label_pt=None, print_width_mm=None):
    """Font size in pixels of the scale-bar label of an image of `size` (W, H) pixels. Default (no label_pt):
    max(10, shorter side / 22), a size relative to the image, so its size in print depends on how wide the image
    is printed. With label_pt and print_width_mm (the width the image has on the page): label_pt points in
    print, i.e. label_pt x (25.4 / 72) mm x (W / print_width_mm) pixels per mm (a fraction of a pixel is kept:
    the font is scaled to it)."""
    W, H = int(size[0]), int(size[1])
    if label_pt is None and print_width_mm is None:
        return max(10, round(min(W, H) / SCALEBAR_LABEL_DIV))
    if label_pt is None or print_width_mm is None:
        raise MapsError("the scale-bar label size in print needs both --scalebar-pt (points) and "
                        "--print-width-mm (the width at which the image is printed)")
    if not (label_pt > 0 and print_width_mm > 0):
        raise MapsError("--scalebar-pt and --print-width-mm must be > 0")
    return max(1.0, round(float(label_pt) * PT_MM * W / float(print_width_mm), 2))


def scalebar_label_pt(label_px, width_px, print_width_mm):
    """Points in print of a label of `label_px` pixels on an image `width_px` wide printed `print_width_mm` wide."""
    return float(label_px) * float(print_width_mm) / float(width_px) / PT_MM


def add_scalebar(png, frame, um, color="#ffffff", label=True, expansion=1.0, label_px=None, note=_quiet):
    """Scale bar of `um` tissue µm at the bottom right of the image as displayed. With an Expansion factor E the
    bar spans um x E Catalog units and its label adds 'expansion-corrected (Ex)'. label_px: font size of the label
    in pixels (default: scalebar_label_px of the image, shorter side / 22). Returns the bar length in pixels."""
    im = Image.open(png).convert("RGB")
    d = ImageDraw.Draw(im)
    W, H = im.size
    L = scalebar_units(um, expansion) / frame.scale
    if L > 0.9 * W:
        note("scale bar of %g um (%d px) is wider than the image (%d px)", um, L, W)
    side = min(W, H)
    t = max(2, round(side / 80))
    m = max(4, round(side * 0.04))
    x1, y1 = W - m, H - m
    # pixels x1 - L .. x1 - 1: exactly L pixels wide (PIL rectangles include both corners)
    d.rectangle([x1 - L, y1 - t, x1 - 1, y1], fill=_rgb(color))
    if label:
        f, micro = _font(label_px if label_px else scalebar_label_px((W, H)))
        lines = [f"{um:g} {'µ' if micro else 'u'}m"]
        if expansion_note(expansion):
            lines.insert(0, expansion_note(expansion))
        gap = 3 if not label_px else max(3, round(label_px * 0.25))
        y = y1 - t - gap
        for text in reversed(lines):   # bottom line (the length) just above the bar, the note above it
            bb = d.textbbox((0, 0), text, font=f)
            tw, th = bb[2] - bb[0], bb[3] - bb[1]
            tx = min(x1 - L / 2 - tw / 2, W - 2 - tw)   # centred over the bar, kept inside the image
            d.text((max(2, tx) - bb[0], y - th - bb[1]), text, fill=_rgb(color), font=f)
            y -= th + gap
    im.save(png)
    return L


def nice_scalebar(frame, share=0.25):
    """A round scale-bar length in µm (1, 2 or 5 times a power of ten) of at most `share` of the image width."""
    span = frame.width * frame.scale * share
    if span <= 0:
        return None
    p = 10 ** math.floor(math.log10(span))
    for m in (5, 2, 1):
        if m * p <= span:
            return float(m * p)
    return float(p)


# ---------------------------------------------------------------- legend, sidecar, punkst arguments

def legend_rows(image, layer, ks, names, hexes):
    """The rows of <name>.<what>.legend.tsv for one image: image, layer, K, name, color."""
    return [{"image": Path(image).name, "layer": layer, "K": int(k), "name": n, "color": c}
            for k, n, c in zip(ks, names, hexes)]


def draw_factors_args(frame, out_png, prefix=None, result_set=None, binary=False, in_data=None, in_color=None,
                      channels=None, top_only=False, island_smooth=0, fill_empty_islands=False, min_prob=None,
                      pmtiles=None):
    """The arguments of `punkst draw-pixel-factors` (no program name) for one frame.

    Input, one of: `prefix` + `result_set` (an export-pmtiles prefix and the index of the model's columns in it),
    `prefix` + binary=True (a decode's own <prefix>.bin), or `in_data` (a '#x y K1 P1 ..' table).
    Colours, one of: channels = ([K, ...], ['#hex', ...]) (only these labels are drawn) or `in_color` (a colour
    table for every label). top_only: each molecule in the colour of its most probable label. island_smooth N
    (with fill_empty_islands) and min_prob are punkst's own options."""
    args = ["draw-pixel-factors"]
    if pmtiles is not None:
        source, model, k = pmtiles
        args += ["--pmtiles", source, "--pmtiles-factor-prefix", model, "--K", k, "--pmtiles-unit-count"]
    elif in_data is not None:
        args += ["--in-data", in_data, "--suppress-kp-warnings"]
    elif binary:
        args += ["--in", prefix, "--binary", "--filter"]
    else:
        args += ["--in", prefix, "--filter", "--result-set", result_set, "--suppress-kp-warnings"]
    if channels is not None:
        ks, hexes = channels
        args += ["--channel-list"] + list(ks) + ["--color-list"] + [h.lstrip("#") for h in hexes]
    else:
        args += ["--in-color", in_color]
    if top_only:
        args.append("--top-only")
    if island_smooth:
        args += ["--island-smooth", int(island_smooth)] + (["--fill-empty-islands"] if fill_empty_islands else [])
    if min_prob is not None:
        args += ["--min-prob", min_prob]
    return args + frame.punkst_args() + ["--out", out_png]


def draw_genes_args(frame, out_png, tsv, index, columns, genes, hexes, threads=THREADS, density_background=False,
                    background_max=None, density_quantile=None, pmtiles=None):
    """The arguments of `punkst draw-pixel-features` (no program name) for one frame: the molecules of `genes` in
    their colours `hexes`, from a molecule table `tsv` with its `index`. columns: the 0-based positions of
    (x, y, gene, count) in the table. density_background: every molecule in grey under them."""
    args = ["draw-pixel-features"]
    if pmtiles is not None:
        args += ["--pmtiles", pmtiles]
    else:
        ix, iy, ig, ic = columns
        args += ["--in-tsv", tsv, "--in-index", index, "--icol-x", ix, "--icol-y", iy,
                 "--icol-feature", ig, "--icol-val", ic]
    args += ["--feature-list"] + list(genes) + \
           ["--color-list"] + [h.lstrip("#") for h in hexes]
    if density_background:
        args.append("--density-background")
        if background_max is not None:
            args += ["--background-max", background_max]
        if density_quantile is not None:
            args += ["--density-adjust-quantile", density_quantile]
    return args + frame.punkst_args() + ["--threads", threads, "--out", out_png]


def placement(frame):
    """How an image that was not turned sits on the Catalog's µm: the `orient` block of a sidecar (the keys
    cartoagent's orient.Placement.describe gives for the orientation 'raw')."""
    s, (W, H) = frame.scale, frame.size
    # the matrix product with the identity is cartoagent's own arithmetic (no turn): it writes 0.0 where a frame
    # that starts at 0 would otherwise give -0.0
    um = np.eye(3) @ np.array([[1 / s, 0, -frame.xmin / s], [0, 1 / s, -frame.ymin / s], [0, 0, 1]])
    r = lambda m: [[round(float(v), 9) for v in row] for row in m]   # noqa: E731
    return {"spec": "raw", "name": "raw", "flip_y": False, "rotate_cw_deg": 0.0, "exact": True, "rotate_smooth": 1,
            "bounds": [frame.xmin, frame.ymin, frame.xmin + W * s, frame.ymin + H * s],
            "um_per_px": s, "raw_size": [W, H], "size": [W, H], "axes": {"right": "+x", "down": "+y"},
            "um_to_px": r(um[:2].tolist()), "px_to_um": r(np.linalg.inv(um)[:2].tolist()),
            "pixel_convention": PIXEL_CONVENTION}


def write_sidecar(png, frame, extra=None):
    """<png>.json of an image that was not turned: image, um_per_px, bounds, size and orient (the map µm -> pixel),
    then the keys of `extra`. Returns its path."""
    o = placement(frame)
    d = {"image": Path(png).name, "um_per_px": frame.scale, "bounds": o["bounds"], "size": list(frame.size),
         "orient": o}
    d.update(extra or {})
    p = Path(f"{png}.json")
    p.write_text(json.dumps(d, indent=1) + "\n")
    return str(p)


# ---------------------------------------------------------------- the figure

def figure(png, legend, title, out_png, frame=None, legend_title=None, more=None):
    """The map with a title and a legend beside it, as one picture. png: the map (with its outline and scale bar).
    legend: [(text, '#rrggbb')]. frame: the map's Frame; with it the axes show the Catalog's µm. more: a last
    legend line in grey (for example '+ 34 more in the legend table'). Returns out_png."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    img = np.asarray(Image.open(png).convert("RGB"))
    h, w = img.shape[:2]
    side = 5.0
    fw, fh = (side, max(2.0, side * h / w)) if w >= h else (max(2.0, side * w / h), side)
    fig, ax = plt.subplots(figsize=(fw + 2.6, fh + 0.7), dpi=200)
    if frame is not None:
        ax.imshow(img, interpolation="nearest", extent=(frame.xmin, frame.xmax, frame.ymax, frame.ymin))
        ax.set_xlabel("x (µm)", fontsize=7)
        ax.set_ylabel("y (µm)", fontsize=7)
        ax.tick_params(labelsize=6)
    else:
        ax.imshow(img, interpolation="nearest")
        ax.set_axis_off()
    ax.set_aspect("equal")
    if title:
        ax.set_title(title, fontsize=8)
    handles = [Patch(facecolor=c, edgecolor="#888888", linewidth=0.4, label=t) for t, c in legend]
    if more:
        handles.append(Patch(facecolor="none", edgecolor="none", label=more))
    if handles:
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=6, frameon=False,
                  title=legend_title, title_fontsize=6, borderaxespad=0.0)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, facecolor="white", bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return str(out_png)


# ---------------------------------------------------------------- the script

def safe_name(s):
    """File-name-safe form of a name (letters, digits, '-', '_', '.'; anything else -> '_')."""
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in str(s)) or "x"


def parse_box(s):
    """'X0,Y0,X1,Y1' (commas or spaces) -> (x0, y0, x1, y1), min < max."""
    parts = str(s).replace(",", " ").split()
    try:
        v = [float(x) for x in parts]
    except ValueError:
        v = []
    if len(v) != 4 or v[0] >= v[2] or v[1] >= v[3]:
        raise MapsError(f"--box must be XMIN,YMIN,XMAX,YMAX in µm with min < max, got '{s}'.")
    return tuple(v)


def read_regions(paths):
    """[(title, colour, [ring, ...])] of the ROI files given (every ROI of every file, exterior rings in µm)."""
    from cartoagent_lite import region_counts as rc
    from cartoagent_lite import regions as R
    out = []
    for p in paths or []:
        for title, feat in rc.read_roi_features(p):
            rings = R.rings_of(feat["geometry"])
            if rings:
                out.append((title, feat["properties"].get("color") or R.DEFAULT_COLOR, rings))
    if paths and not out:
        raise MapsError("The ROI file given holds no region with an area.")
    return out


def metainfo_count(text):
    """The molecule count of a Sample (`N:` / `n_count:` of a metainfo.yaml text), or None."""
    import re
    lines = text.splitlines()
    for n, line in enumerate(lines):
        if line.rstrip() == "N:":
            for sub in lines[n + 1:]:
                if sub and not sub[0].isspace():
                    break
                m = re.match(r"^\s+n_count\s*:\s*['\"]?([-+0-9.eE]+)['\"]?\s*$", sub)
                if m:
                    return float(m.group(1))
    return None


def sample_density(catalog):
    """Mean molecules per µm² over the Sample's box (metainfo.yaml beside the Catalog: N.n_count and size), or None
    when it does not say. The rule cartoagent uses for its default scale."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import regions as R
    try:
        text = catalog.read("metainfo.yaml").decode("utf-8-sig", "replace")
    except bf.FetchError:
        return None
    n, b = metainfo_count(text), R.metainfo_size(text)
    if not n or b is None:
        return None
    area = (b[2] - b[0]) * (b[3] - b[1])
    return n / area if area > 0 else None


def plan_frames(regions, box, pad, scale, base, note=_note):
    """[(tag, Frame, regions outlined)]: one frame for a box (every region only outlined), else one per region
    (its bounds + pad). tag is None when there is one frame."""
    if box is not None:
        return [(None, box_frame(box, scale, pad, base=base, note=note), regions)]
    out = []
    for title, color, rings in regions:
        xy = np.vstack(rings)
        b = (float(xy[:, 0].min()), float(xy[:, 1].min()), float(xy[:, 0].max()), float(xy[:, 1].max()))
        out.append((safe_name(title), make_frame(b, scale, pad, base=base, note=note), [(title, color, rings)]))
    tags = [t for t, _, _ in out]
    if len(set(tags)) != len(tags):
        raise MapsError("Two regions of the ROI file have the same title; give each region its own title, or give "
                        "--box to draw them on one map.")
    return [(None if len(out) == 1 else t, f, r) for t, f, r in out]


def _parser():
    p = argparse.ArgumentParser(prog="maps.py", description="Draw a pixel map of the factors of one model, or of a "
                                "few genes, for an ROI or a box of a deployed Dataset: the map with the ROI "
                                "outline and a scale bar, a legend table, and the map with its legend as one "
                                "figure.")
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(q):
        src = q.add_argument_group("Dataset")
        src.add_argument("--dataset", required=True, metavar="ADDRESS",
                         help="the Catalog address: s3://bucket/path[/catalog.yaml] or its "
                              "https://bucket.s3.amazonaws.com form; read anonymously over https. A CartoStore "
                              "Dataset id or a CartoScope dataset link is looked up in the CartoStore index first")
        src.add_argument("--catalog-dir", metavar="DIR",
                         help="read the Dataset's small files from a local copy of its folder instead of the network")
        fr = q.add_argument_group("where (give --roi or --box; a whole Sample is not drawn by this script)")
        fr.add_argument("--roi", action="append", metavar="FILE.geojson",
                        help="an ROI file (CartoScope GeoJSON, µm): one map per region, its box plus --pad, with "
                             "the outline drawn. With --box the regions are only outlined")
        fr.add_argument("--box", metavar="XMIN,YMIN,XMAX,YMAX",
                        help="a box in the Catalog's µm (the coordinates CartoScope shows): one map")
        fr.add_argument("--pad", type=float, default=None, metavar="UM",
                        help="µm added around the region or the box (default 40 for --roi, 0 for --box)")
        fr.add_argument("--scale", type=float, default=None, metavar="UM_PER_PX",
                        help=f"µm per pixel (default: from the Sample's molecule density, the finest of "
                             f"{', '.join(f'{s:g}' for s in AUTO_SCALES if s <= MAX_DENSITY_SCALE)} with at least "
                             f"{MIN_MOL_PER_PX} molecules per pixel; 1 for a typical Xenium Sample)")
        lk = q.add_argument_group("outline and scale bar")
        lk.add_argument("--outline", default="#ffffff", metavar="COLOR",
                        help="colour of the ROI outline (default white; 'roi' = each ROI's own colour)")
        lk.add_argument("--no-outline", action="store_true", help="do not draw the ROI outline")
        lk.add_argument("--outline-width", type=int, default=2, metavar="PX", help="outline width in pixels (2)")
        lk.add_argument("--scalebar", type=float, default=None, metavar="UM",
                        help="length of the scale bar in µm (default: a round length of about a quarter of the "
                             "image width)")
        lk.add_argument("--no-scalebar", action="store_true", help="do not draw the scale bar")
        o = q.add_argument_group("output")
        o.add_argument("--name", default="map", help="first part of the file names (default map)")
        o.add_argument("--out-dir", default="results/maps", metavar="DIR",
                       help="the results folder (default results/maps)")
        o.add_argument("--work", default="work", metavar="DIR",
                       help="the working folder for punkst, the molecule table and colour tables (default work)")
        o.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an "
                       "earlier download into --work, PATH, else the punkst release build for this machine is "
                       "downloaded)")

    f = sub.add_parser("factors", help="the factor map of one model")
    common(f)
    g = f.add_argument_group("what")
    g.add_argument("--model", required=True, metavar="ID", help="the model (layer) id as the Catalog writes it")
    g.add_argument("--factors", metavar="K,K",
                   help="draw only these factors, each in its own colour (default: every factor)")
    g.add_argument("--colors", metavar="HEX,HEX", help="with --factors: their colours, in the same order")
    g.add_argument("--others", metavar="COLOR",
                   help="with --factors: draw every other factor in this one colour (for example '#404040') instead "
                        "of leaving it black, so that black means no molecule")
    g.add_argument("--color-table", metavar="TSV",
                   help="the factors' colours from a table (K and hex; rows of other layers are left out when it has "
                        "a layer column), for example one written by match_colors.py; a factor it lacks keeps the "
                        "Dataset's colour")
    g.add_argument("--top-only", action="store_true",
                   help="colour each molecule by its most probable factor only (default: the blend of its top "
                        "factors, weighted by their probability)")
    ge = sub.add_parser("genes", help="a map of a few genes, one colour each")
    common(ge)
    g = ge.add_argument_group("what")
    g.add_argument("--genes", required=True, metavar="G,G", help=f"the genes to draw (at most {MAX_GENES})")
    g.add_argument("--colors", metavar="HEX,HEX", help="their colours, in the same order (default: a fixed "
                   "colour-blind-safe list)")
    g.add_argument("--density-background", action="store_true",
                   help="draw every molecule of the box in grey under the genes, so that the tissue shows")
    return p


def _color_list(text, n, fallback):
    if not text:
        return list(fallback)[:n]
    cs = [c.strip() for c in text.split(",") if c.strip()]
    if len(cs) < n:
        raise MapsError(f"--colors gives {len(cs)} colour(s) for {n} item(s); give one colour each.")
    return [rgb_to_hex(hex_to_rgb(c)) for c in cs[:n]]


def read_color_table(path, layer=None):
    """{K: '#rrggbb'} of a colour table with columns K and hex (or color); with a layer column only the rows of
    `layer` (spelled with - or _ alike)."""
    import pandas as pd
    if not Path(path).exists():
        raise MapsError(f"The colour table {path} was not found.")
    df = pd.read_csv(path, sep="\t", dtype=str)
    hexcol = next((c for c in ("hex", "color", "Color_hex") if c in df.columns), None)
    if "K" not in df.columns or hexcol is None:
        raise MapsError(f"The colour table {path} needs the columns K and hex.")
    if "layer" in df.columns and layer is not None:
        key = lambda v: str(v).strip().lower().replace("_", "-")   # noqa: E731
        df = df[df["layer"].map(key) == key(layer)]
        if df.empty:
            raise MapsError(f"The colour table {path} has no rows for {layer}.")
    out = {}
    for k, h in zip(df["K"], df[hexcol]):
        if str(k).strip().lstrip("-").isdigit():
            out.setdefault(int(k), rgb_to_hex(hex_to_rgb(h)))
    return out


def _top_factors(tsv, decode_id, frame):
    """{K: molecules whose most probable factor is K} inside the frame, from the molecule table."""
    import pandas as pd
    from cartoagent_lite import region_counts as rc
    from cartoagent_lite.tables import read_header
    hdr = [rc.RENAME.get(h, h) for h in read_header(tsv)]
    col = f"{decode_id}_K1"
    if col not in hdr:
        return {}
    pos = [hdr.index(c) for c in ("x", "y", col)]
    df = pd.read_csv(tsv, sep="\t", header=None, skiprows=1, usecols=pos)
    x, y, k = (pd.to_numeric(df[i], errors="coerce") for i in pos)
    keep = (x >= frame.xmin) & (x < frame.xmax) & (y >= frame.ymin) & (y < frame.ymax) & k.notna() & (k >= 0)
    return {int(a): int(b) for a, b in k[keep].astype(int).value_counts().items()}


def _columns(tsv, wanted):
    from cartoagent_lite import region_counts as rc
    from cartoagent_lite.tables import read_header
    hdr = [rc.RENAME.get(h, h) for h in read_header(tsv)]
    missing = [w for w in wanted if w not in hdr]
    if missing:
        raise MapsError(f"The molecule table {tsv} has no column {missing[0]} (it has {', '.join(hdr)}).")
    return hdr, [hdr.index(w) for w in wanted]


def _finish(png, frame, regions, args, bar):
    """Outline and scale bar on a drawn map; returns the scale-bar entry of the sidecar (or None)."""
    if regions and not args.no_outline:
        add_outline(png, [(c if args.outline == "roi" else args.outline, rings) for _, c, rings in regions],
                    frame, args.outline_width)
    if bar:
        add_scalebar(png, frame, bar, note=_note)
        return {"tissue_um": bar, "units": scalebar_units(bar)}
    return None


def _run(args):
    import pandas as pd
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    from cartoagent_lite.tables import write_tsv
    t0 = time.time()
    if not args.roi and not args.box:
        raise MapsError("Give the region to draw: --roi FILE.geojson or --box XMIN,YMIN,XMAX,YMAX (µm). This "
                        "script does not draw a whole Sample.")
    if args.scale is not None and args.scale <= 0:
        raise MapsError("--scale must be > 0")
    if args.scalebar is not None and args.scalebar <= 0:
        raise MapsError("--scalebar must be > 0 (or give --no-scalebar)")
    box = parse_box(args.box) if args.box else None
    regions = read_regions(args.roi)
    pad = (0.0 if box is not None else 40.0) if args.pad is None else args.pad
    genes = None
    if args.cmd == "genes":
        genes = list(dict.fromkeys(g.strip() for g in args.genes.split(",") if g.strip()))
        if not genes:
            raise MapsError("Give the genes to draw with --genes G1,G2.")
        if len(genes) > MAX_GENES:
            raise MapsError(f"{len(genes)} genes were given; a gene map shows at most {MAX_GENES}, one colour each. "
                            "Draw them in several maps.")
        gene_hexes = _color_list(args.colors, len(genes), OKABE_ITO)
    catalog = R._open_catalog(args)
    cid = catalog.address.catalog_id
    if genes is not None:
        known = catalog._gene_bins()
        bad = [g for g in genes if g not in known]
        if bad:
            hint = difflib.get_close_matches(bad[0], list(known), n=3)
            raise MapsError(f"Gene {bad[0]} is not on the panel of this Dataset"
                            + (f" (did you mean {', '.join(hint)}?)." if hint else "."))
    else:
        entry = catalog.factor(args.model)
        decode_id = str(entry.get("decode_id") or args.model)
        names, nkey, colours = R.names_colours(catalog, args.model)
        if not colours:
            raise MapsError(f"Model {args.model} publishes no colour table, so its factor map cannot be drawn.")
        if args.color_table:
            colours = {**colours, **read_color_table(args.color_table, args.model)}
        n_labels = max(colours) + 1
        chosen = R.parse_factors(args.factors, n_labels) if args.factors else None
        if chosen is None and (args.colors or args.others):
            raise MapsError("--colors and --others go with --factors K,K.")
        if chosen is not None:
            want = [int(t) for t in args.factors.split(",") if t.strip()]
            chosen = list(dict.fromkeys(want))          # the order given, which is the order of --colors
            chosen_hex = _color_list(args.colors, len(chosen), [colours.get(k, R.MISSING_HEX) for k in chosen])
            others = rgb_to_hex(hex_to_rgb(args.others)) if args.others else None
    archive = R.molecules_source(catalog)
    density = sample_density(catalog)
    base = density_scale(density)
    if args.scale is None and density:
        print(f"scale: {base:g} µm per pixel (from the Sample's {density:.3f} molecules per µm²; --scale sets "
              "another)")
    frames = plan_frames(regions, box, pad, args.scale, base)
    binary = pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True))
    command = "draw-pixel-features" if genes is not None else "draw-pixel-factors"
    # Full factor legends still use the ranking from the molecule table.
    use_pmtiles = (genes is not None or chosen is not None) and "--pmtiles" in pr.options(binary, command)
    pr.require(binary, (command,) if use_pmtiles else
               (GENE_SUBCOMMANDS if genes is not None else FACTOR_SUBCOMMANDS))
    print(f"punkst: {binary}")
    out_dir, work = Path(args.out_dir), Path(args.work)
    out_dir.mkdir(parents=True, exist_ok=True)
    (work / "maps").mkdir(parents=True, exist_ok=True)
    what = "genes" if genes is not None else safe_name(args.model)
    kind = "genes" if genes is not None else "factors"
    outputs, legend, lines = [], [], []
    for tag, frame, outlined in frames:
        stem = f"{args.name}.{tag}.{what}" if tag else f"{args.name}.{what}"
        png = out_dir / f"{stem}.png"
        print(f"frame{' ' + tag if tag else ''}: x {frame.xmin:g}..{frame.xmax:g}, y {frame.ymin:g}..{frame.ymax:g} "
              f"µm, {frame.width} x {frame.height} px at {frame.scale:g} µm per pixel")
        prefix = tsv = None
        if not use_pmtiles:
            prefix = R.read_molecules(binary, catalog, work, frame.bounds)
            tsv = f"{prefix}.tsv"
            with open(tsv) as fh:
                if sum(1 for _ in zip(fh, range(2))) < 2:      # a header and no molecule: punkst cannot draw it
                    raise MapsError(f"The box x {frame.xmin:g}..{frame.xmax:g}, y {frame.ymin:g}..{frame.ymax:g} µm "
                                    "holds no molecule, so no map can be drawn; give a box or ROI inside the tissue.")
        bar = None if args.no_scalebar else (args.scalebar or nice_scalebar(frame))
        extra = {"kind": kind, "layer": None if genes is not None else args.model,
                 "input": str(archive) if use_pmtiles else str(tsv)}
        if frame.given is not None:
            extra["bbox_given"] = frame.describe()["bbox_given"]
        if genes is not None:
            cols = None if use_pmtiles else _columns(tsv, ["x", "y", "gene", "count"])[1]
            pr.run(binary, draw_genes_args(frame, png, tsv, f"{prefix}.index", cols, genes, gene_hexes,
                                           density_background=args.density_background,
                                           pmtiles=archive if use_pmtiles else None))
            fit_image(png, frame)
            rows = legend_rows(png, "genes", list(range(len(genes))), genes, gene_hexes)
            shown = [(g, h) for g, h in zip(genes, gene_hexes)]
            if args.density_background:
                shown.append(("all molecules", "#808080"))
            title = f"{cid}: {', '.join(genes)}"
            legend_title, more = None, None
        else:
            from cartoagent_lite import region_counts as rc
            from cartoagent_lite.tables import read_header
            rs = None
            if not use_pmtiles:
                try:
                    shares = rc.label_shares(rc.read_export(tsv, ["count", f"{decode_id}_K1"]), [decode_id])
                    rc.check_export_labels(shares, tsv, note=_note)
                except R.RegionsError as e:
                    raise MapsError(str(e)) from None
                rs = R.result_set(read_header(tsv), decode_id)
            model_input = (archive, decode_id, int(entry.get("n_factors") or n_labels)) if use_pmtiles else None
            extra["pixel_mode"] = "top" if args.top_only else "blend"
            if chosen is not None and not others:
                dargs = draw_factors_args(frame, png, prefix=prefix, result_set=rs, channels=(chosen, chosen_hex),
                                          top_only=args.top_only, pmtiles=model_input)
            else:
                table = dict(colours)
                if chosen is not None:
                    sel = dict(zip(chosen, chosen_hex))
                    table = {k: sel.get(k, others) for k in colours}
                cmap = R.write_punkst_color_table(table, work / "maps" / f"{safe_name(stem)}.colors.tsv", note=_note)
                dargs = draw_factors_args(frame, png, prefix=prefix, result_set=rs, in_color=cmap,
                                          top_only=args.top_only, pmtiles=model_input)
            pr.run(binary, dargs)
            fit_image(png, frame)
            if chosen is not None:
                ks, hexes = chosen, chosen_hex
                shown = [(f"{k}: {names[k]}" if k in names else str(k), h) for k, h in zip(ks, hexes)]
                more = None
                if others:
                    shown.append(("other factors", others))
            else:
                ks = sorted(colours)
                hexes = [rgb_to_hex(hex_to_rgb(colours[k])) for k in ks]
                counts = _top_factors(tsv, decode_id, frame)
                order = sorted((k for k in ks if counts.get(k)), key=lambda k: (-counts[k], k)) or ks
                shown = [(f"{k}: {names[k]}" if k in names else str(k), rgb_to_hex(hex_to_rgb(colours[k])))
                         for k in order[:LEGEND_ROWS]]
                more = (f"+ {len(ks) - len(shown)} more in the legend table" if len(ks) > len(shown) else None)
            rows = legend_rows(png, args.model, ks, [names.get(k, str(k)) for k in ks], hexes)
            title = f"{cid} {args.model}" + (f": factors {', '.join(map(str, chosen))}" if chosen is not None else "")
            legend_title = None
            if chosen is None:
                legend_title = "most molecules in this map first"
            if nkey == "alias_ai":
                legend_title = (legend_title + "\n" if legend_title else "") + "draft names (AI, not reviewed)"
        sb = _finish(png, frame, outlined, args, bar)
        if sb:
            extra["scalebar"] = sb
        outputs += [str(png), write_sidecar(png, frame, extra)]
        fig = figure(png, shown, title + (f", {tag}" if tag else ""), out_dir / f"{stem}.figure.png", frame=frame,
                     legend_title=legend_title, more=more)
        outputs.append(fig)
        legend += rows
        lines.append(f"{png}  {frame.width}x{frame.height} px at {frame.scale:g} µm per pixel"
                     + (f", scale bar {bar:g} µm" if bar else ""))
    lpath = out_dir / f"{args.name}.{kind}.legend.tsv"
    write_tsv(pd.DataFrame(legend), lpath)
    outputs.append(str(lpath))
    if genes is None and nkey == "alias_ai":
        print("names: the Catalog's alias_ai table (draft names, written by an AI and not reviewed)")
    for ln in lines:
        print(ln)
    for o in outputs:
        print(o)
    print(f"done in {time.time() - t0:.0f} s")
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite import maps as package   # run as a script, this file is also __main__
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    args = _parser().parse_args(argv)
    try:
        args.dataset = cartostore.resolve_for_script(args.dataset)
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (MapsError, package.MapsError, R.RegionsError, pr.PunkstError, bf.BookmarkFileError, dp.DotplotError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
