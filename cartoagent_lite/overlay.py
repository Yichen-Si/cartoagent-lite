#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (several layers of a Dataset in one picture). Transform:
#   author. The pixel grid, the scale bar, the sidecar and the punkst argument lists are those of maps.py. See
#   PROVENANCE.tsv.
"""overlay — several layers of a deployed Dataset stacked in one picture, for an ROI or a box.

    python3 cartoagent_lite/overlay.py --dataset s3://bucket/path/catalog.yaml (--box X0,Y0,X1,Y1 | --roi FILE.geojson)
        --layer LAYER [--layer LAYER ...] [--auto on|off] [--name N] [--out-dir DIR] [--work DIR]

--layer is given once per layer, the bottom layer first. A layer is a word, then settings after commas:

    dapi | hne | any image name of the Catalog      [,opacity=0..1,brightness=X,contrast=X,hue=DEGREES]
    factors:MODEL    [,only=13+17,colors=red+#00ff00,mute=COLOR,opacity=0..1,pixel=UM,source=punkst|ready]
    genes:PTPRC+CD3E [,colors=yellow+magenta,size=UM,opacity=0..1]
    cells            [,color=COLOR,width=PX,opacity=0..1]      cell boundaries (cells:ID takes those of one entry)
    roi              [,color=COLOR,width=PX,opacity=0..1]      the outlines of --roi (roi:FILE.geojson: of that file)

Who draws what. An image is read from its tiles in the colours they hold; an image whose tiles carry transparency
(DAPI and other stains) is a see-through layer and may sit anywhere, an image without (H&E) is solid and can only
be the first layer. Factors and genes are drawn by punkst (`draw-pixel-factors`, `draw-pixel-features`): a pixel
that holds molecules of two factors shows a mix of their colours. The Catalog's ready-made factor picture is used
only with source=ready, or where the molecules of the box carry no factor label. Cell boundaries are read in
Python.

--auto on (the default) chooses what was not set: opacity, line and dot styles, the brightness of a dim stain,
gene colours, and another colour for a factor whose colour is too close to a stain. With --auto off the colours
stay as the Catalog or the user gives them, and a clash is only said in the caption file. Everything that was
named is drawn, however crowded; the caption file says when a layer is crowded.

Results in --out-dir: <name>.overlay.png (the stack, one pixel per grid cell, no marks), <png>.json (where it sits
and every chosen value), <name>.overlay.figure.png (the picture with its legend and a scale bar; no caption text),
<name>.overlay.legend.tsv and <name>.overlay.caption.md (what is shown bottom to top, the scale, and what could
mislead). Working files go to --work. Exit 0 done; 2 wrong usage or a stop (one sentence after `error: `).

In Python: `specs = [parse_layer(t) for t in texts]`, `result = draw(Source(catalog, work), frame, specs)`,
`write(result, frame, out_dir, stem)`. cartoagent's `draw overlay` calls these.
"""

from __future__ import annotations

import argparse
import colorsys
import difflib
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path
from types import SimpleNamespace

if __package__ in (None, ""):  # direct script invocation: put the cartoagent-lite folder on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    from cartoagent_lite import maps as M
except ImportError as _e:      # numpy, pandas or matplotlib is missing: maps says which, in one sentence
    if __name__ == "__main__":
        print(f"error: {_e}", file=sys.stderr)
        sys.exit(2)
    raise

import numpy as np  # noqa: E402
from PIL import Image, ImageDraw  # noqa: E402  (Pillow comes with matplotlib)

KINDS = ("factors", "genes", "cells", "roi")
SETTINGS = {
    "image": ("opacity", "brightness", "contrast", "hue"),
    "factors": ("only", "colors", "mute", "opacity", "pixel", "source"),
    "genes": ("colors", "size", "opacity"),
    "cells": ("color", "width", "opacity"),
    "roi": ("color", "width", "opacity"),
}
IMAGE_ALIASES = {"h&e": "hne", "he": "hne", "h_e": "hne"}
SCALES = (0.25, 0.5, 1, 2, 4, 8, 16, 32, 64, 128)
MAX_SIDE = 1600             # the longer side of the picture, in pixels, when the scale is chosen here
FACTOR_PIXELS = 200         # a factor pixel is at most 1/200 of the longer side: a small region is drawn finer
CLASH = 40.0                # two colours closer than this (CIE76) are easily mistaken for each other
PRESENT = 0.02              # a factor that was not named is checked for a clash when it holds this share
MUTE = "#707070"            # the one colour of the factors that were not named
FIXED_OPACITY = 0.8         # --auto off: every layer above the bottom one
READY_FLOOR = 30            # a pixel of the ready-made factor picture darker than this (0..255) holds no factor
LEGEND_ROWS = 14            # rows of one layer on the figure (the legend table holds every row)
# gene colours: bright ones over a dark picture (no blue or cyan first: stains are blue), darker ones over H&E
GENES_DARK = ["#ffff00", "#ff00ff", "#00ff00", "#ff7f00", "#ffffff", "#ff3030", "#00ffff", "#b0ff00", "#ff9ecf",
              "#9d7bff", "#ffd27f", "#7fffd4"]
GENES_LIGHT = ["#00a000", "#0050ff", "#000000", "#ff7f00", "#00c8ff", "#ffe000", "#8000ff", "#005030", "#a00000",
               "#ff00a0", "#606060", "#00ffa0"]


class OverlayError(ValueError):
    """Something the user can fix; str(e) is one plain sentence."""


# ---------------------------------------------------------------- colours

def colour(text):
    """'#rrggbb' of a colour given as hex or as a name matplotlib knows ('white', 'tab:blue')."""
    from matplotlib import colors as mc
    t = str(text).strip()
    if len(t) in (3, 6) and all(c in "0123456789abcdefABCDEF" for c in t):
        t = "#" + t                    # a hex code typed without its '#'
    try:
        return mc.to_hex(mc.to_rgb(t))
    except ValueError:
        raise OverlayError(f"'{text}' is not a colour; give a name such as white or a hex code such as "
                           "'#ff00ff'.") from None


def rgb01(h):
    return np.array(M.hex_to_rgb(h), dtype=np.float32) / 255


def _linear(rgb):
    rgb = np.asarray(rgb, dtype=np.float64)
    return np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)


def luminance(rgb):
    """Relative luminance (0 black .. 1 white) of sRGB values 0..1."""
    v = _linear(rgb)
    return 0.2126 * v[..., 0] + 0.7152 * v[..., 1] + 0.0722 * v[..., 2]


def lab(rgb):
    """sRGB 0..1 -> CIE L*a*b* (D65)."""
    m = np.array([[0.4124564, 0.3575761, 0.1804375], [0.2126729, 0.7151522, 0.0721750],
                  [0.0193339, 0.1191920, 0.9503041]])
    xyz = _linear(rgb) @ m.T / np.array([0.95047, 1.0, 1.08883])
    f = np.where(xyz > 216 / 24389, np.cbrt(xyz), (24389 / 27 * xyz + 16) / 116)
    return np.stack([116 * f[..., 1] - 16, 500 * (f[..., 0] - f[..., 1]), 200 * (f[..., 1] - f[..., 2])], axis=-1)


def distance(hex1, hex2):
    """CIE76 distance of two colours: about 2 is just visible, under 40 two marks are easily mixed up."""
    return float(np.linalg.norm(lab(rgb01(hex1)) - lab(rgb01(hex2))))


def rotate_hue(h, degrees):
    r, g, b = (v / 255 for v in M.hex_to_rgb(h))
    hh, s, v = colorsys.rgb_to_hsv(r, g, b)
    return M.rgb_to_hex(tuple(255 * c for c in colorsys.hsv_to_rgb((hh + degrees / 360.0) % 1.0, s, v)))


# ---------------------------------------------------------------- the auto rules (small pure functions)

def choose_scale(span_um, finest=0.25, max_side=MAX_SIDE):
    """µm per pixel of the stack: the finest step of SCALES that is not finer than the finest layer needs
    (`finest`) and keeps the longer side of the picture (span_um) at most max_side pixels."""
    for s in SCALES:
        if s >= finest - 1e-9 and span_um / s <= max_side:
            return float(s)
    return float(SCALES[-1])


def factor_pixel(frame_scale, span_um, density_scale):
    """How many grid pixels wide one factor pixel is. punkst draws factors at the Sample's density scale (1 µm for
    a typical Xenium Sample), or finer when the region is small: at most span / FACTOR_PIXELS; never finer than the
    grid."""
    target = min(float(density_scale), span_um / FACTOR_PIXELS)
    return max(1, int(round(target / frame_scale)))


def auto_brightness(values, signal_share):
    """(gain, why) for a stain from its intensities (0..1) at the pixels that have signal: raised so that the 99th
    percentile reaches 0.9 when it is under 0.5; left alone when under 5 % of the box has signal."""
    v = np.asarray(values, dtype=float)
    if signal_share < 0.05 or not len(v):
        return 1.0, "as stored (too little signal in the box to measure)"
    p99 = float(np.percentile(v, 99))
    if p99 >= 0.5:
        return 1.0, "as stored"
    gain = round(min(0.9 / max(p99, 1e-3), 4.0), 2)
    return gain, f"dim (99th percentile of its intensity {p99:.2f}): brightness x{gain:g}"


def auto_opacity(kind, under, named=False):
    """Opacity of a layer from what lies under it. under: None (nothing), 'stain' or 'solid' (an image)."""
    if under is None:
        return 1.0
    if kind == "factors":
        return 0.85 if named else (0.6 if under == "stain" else 0.5)
    if kind == "image":
        return 0.8
    return 1.0 if kind == "genes" else 0.9


def see_through(alpha, opacity, weight):
    """A layer's alpha over an image: `opacity` where the image has something to show (weight 1), solid where it
    has nothing (weight 0)."""
    return alpha * (1.0 - (1.0 - opacity) * np.clip(weight, 0, 1))


def line_style(under_luminance, cell_px, light_ground=False):
    """(colour, width in pixels) of outlines from the luminance of the picture under them: white on a dark
    picture and black on a light one; 2 px when the cells are wide enough. On a light ground (a solid picture such
    as H&E) black is taken as soon as it contrasts more than white (luminance 0.18); on a dark ground only over a
    clearly light picture (0.4), so that lines over a blue stain stay white."""
    lum = np.asarray(under_luminance, dtype=float)
    dark = (not len(lum)) or float(np.median(lum)) < (0.18 if light_ground else 0.4)
    return ("#ffffff" if dark else "#000000"), (2.0 if cell_px >= 40 else 1.0)


def dot_radius(n_most, width, height, scale):
    """Radius in pixels of a gene dot: 2 µm wide, between 1.5 and 4 px, made smaller (down to 1 px) while the
    commonest gene's dots would cover more than 15 % of the picture."""
    r = min(4.0, max(1.5, 1.0 / scale))
    while r > 1.0 and n_most * math.pi * r * r > 0.15 * width * height:
        r = max(1.0, round(r - 0.5, 1))
    return r


def pick_colours(n, taken, palette, limit=CLASH):
    """n colours from the palette, in its order, leaving out those closer than `limit` to a colour already in the
    picture (taken: ['#hex']); the palette is gone through again when it runs out."""
    free = [c for c in palette if all(distance(c, t) >= limit for t in taken)] or list(palette)
    return [free[i % len(free)] for i in range(n)]


def clashes(colours, taken, limit=CLASH):
    """[(key, label of the colour it is close to, distance)] for {key: '#hex'} against [(label, '#hex')]."""
    out = []
    for k, c in colours.items():
        for label, t in taken:
            d = distance(c, t)
            if d < limit:
                out.append((k, label, round(d)))
                break
    return out


def fix_clashes(colours, check, taken, limit=CLASH):
    """Move the hue of each colour of `check` (keys of colours) that is closer than `limit` to a taken colour
    ([(label, '#hex')]) until it is not, and not next to another colour in view. Returns (new colours,
    [(key, old, new, label)]); a colour no hue can save (a grey) is left as it is and has new == old."""
    out, changes = dict(colours), []
    for k, label, _ in clashes({k: colours[k] for k in check if k in colours}, taken, limit):
        old, new = colours[k], colours[k]
        others = [out[j] for j in check if j != k and j in out]
        for deg in (30, -30, 60, -60, 90, -90, 120, -120, 150, -150, 180):
            cand = rotate_hue(old, deg)
            if all(distance(cand, t) >= limit for _, t in taken) and all(distance(cand, o) >= 15 for o in others):
                new = cand
                break
        out[k] = new
        changes.append((k, old, new, label))
    return out, changes


# ---------------------------------------------------------------- layer texts

def _number(key, value, low=None, high=None):
    try:
        v = float(value)
    except ValueError:
        v = float("nan")
    if not math.isfinite(v) or (low is not None and v < low) or (high is not None and v > high):
        span = f" from {low:g} to {high:g}" if high is not None else (f" above {low:g}" if low else "")
        raise OverlayError(f"The setting {key}={value} of a --layer must be a number{span}.")
    return v


def parse_layer(text):
    """One --layer text -> {"text", "kind" (image, factors, genes, cells, roi), "what", "set": {setting: value}}."""
    head, *rest = [p.strip() for p in str(text).split(",")]
    word, _, what = head.partition(":")
    kind = word.lower() if word.lower() in KINDS else "image"
    spec = {"text": str(text), "kind": kind, "what": what.strip() if kind != "image" else head, "set": {}}
    if not head:
        raise OverlayError("A --layer is empty; give an image name, factors:MODEL, genes:A+B, cells or roi.")
    if kind == "image":
        spec["what"] = IMAGE_ALIASES.get(head.lower(), head)
    elif kind == "factors" and not spec["what"]:
        raise OverlayError("A factor layer names its model: --layer factors:MODEL.")
    elif kind == "genes":
        spec["what"] = list(dict.fromkeys(g.strip() for g in what.split("+") if g.strip()))
        if not spec["what"]:
            raise OverlayError("A gene layer names its genes: --layer genes:GENE1+GENE2.")
    for piece in rest:
        k, eq, v = piece.partition("=")
        k, v = k.strip().lower(), v.strip()
        if not eq or k not in SETTINGS[kind] or not v:
            raise OverlayError(f"'{piece}' is not a setting of the layer '{head}'; its settings are "
                               f"{', '.join(s + '=' for s in SETTINGS[kind])}.")
        if k == "opacity":
            v = _number(k, v, 0, 1)
        elif k in ("brightness", "contrast", "pixel", "size", "width"):
            v = _number(k, v, 1e-6)
        elif k == "hue":
            v = _number(k, v)
        elif k in ("color", "mute"):
            v = colour(v)
        elif k == "colors":
            v = [colour(c) for c in v.split("+") if c.strip()]
        elif k == "only":
            try:
                v = list(dict.fromkeys(int(t) for t in v.split("+") if t.strip()))
            except ValueError:
                raise OverlayError(f"only={v} must be factor numbers joined by +, for example only=5+12.") from None
        elif k == "source" and v not in ("punkst", "ready"):
            raise OverlayError("source= is punkst (drawn from the molecules) or ready (the Catalog's ready-made "
                               "factor picture).")
        spec["set"][k] = v
    return spec


# ---------------------------------------------------------------- where the data comes from

class Source:
    """What the layers are read with: the Catalog, the working folder and punkst. cartoagent gives its own."""

    def __init__(self, catalog, work, punkst=None, catalog_dir=None, say=print):
        self.catalog, self.work, self.given, self.catalog_dir, self.say = catalog, Path(work), punkst, catalog_dir, say
        self._binary, self._density = None, False

    def binary(self):
        from cartoagent_lite import punkst_run as pr
        if self._binary is None:
            self._binary = pr.require(pr.ensure(self.work, self.given, note=lambda m: self.say(m)),
                                      ("export-pmtiles", "draw-pixel-factors", "draw-pixel-features"))
            self.say(f"punkst: {self._binary}")
        return self._binary

    def molecules(self, frame):
        """The prefix of the molecule table of the frame's box (<prefix>.tsv, <prefix>.index), read with punkst."""
        from cartoagent_lite import regions as R
        return R.read_molecules(self.binary(), self.catalog, self.work, frame.bounds, say=self.say)

    def run(self, args):
        from cartoagent_lite import punkst_run as pr
        pr.run(self.binary(), args)

    def archive(self, value):
        """A PMTiles file the Catalog names: from --catalog-dir when it is there, else over https."""
        from cartoagent_lite import pmtiles_read as P
        local = Path(self.catalog_dir) / str(value) if self.catalog_dir else None
        return P.open_archive(str(local) if local is not None and local.exists() else self.catalog.link(value))

    def density_scale(self):
        if self._density is False:
            self._density = M.density_scale(M.sample_density(self.catalog))
        return self._density

    def folder(self, frame):
        d = (self.work / "overlay" / M.safe_name(self.catalog.address.catalog_id)
             / ("box_" + "_".join(f"{v:g}" for v in frame.bounds) + f"_s{frame.scale:g}"))
        d.mkdir(parents=True, exist_ok=True)
        return d


# ---------------------------------------------------------------- pixels

def over(under, rgba, opacity=1.0):
    """Lay an RGBA layer (floats 0..1, plain alpha) over an RGB picture."""
    a = rgba[..., 3:4] * opacity
    return rgba[..., :3] * a + under * (1 - a)


def stamp(mask, r):
    """Every true pixel of a mask grown to a disk of radius r pixels."""
    out = np.zeros_like(mask)
    H, W = mask.shape
    n = int(math.floor(r))
    for dy in range(-n, n + 1):
        for dx in range(-n, n + 1):
            if dx * dx + dy * dy <= r * r + 1e-9:
                out[max(0, dy):H + min(0, dy), max(0, dx):W + min(0, dx)] |= \
                    mask[max(0, -dy):H + min(0, -dy), max(0, -dx):W + min(0, -dx)]
    return out


def enlarge(a, n, frame):
    """A picture drawn at n grid pixels per pixel, on the grid of the frame."""
    if n > 1:
        a = np.repeat(np.repeat(a, n, axis=0), n, axis=1)
    out = np.zeros((frame.height, frame.width) + a.shape[2:], dtype=a.dtype)
    h, w = min(frame.height, a.shape[0]), min(frame.width, a.shape[1])
    out[:h, :w] = a[:h, :w]
    return out


def nearest_labels(rgb, colours, floor=READY_FLOOR):
    """The factor of each pixel of a ready-made factor picture (uint8 RGB): the factor whose Catalog colour is
    nearest, -1 where the picture is darker than `floor`."""
    keys = np.array(sorted(colours))
    tab = np.array([M.hex_to_rgb(colours[k]) for k in keys], dtype=np.float32)
    flat = rgb.reshape(-1, 3)
    uniq, inv = np.unique(flat, axis=0, return_inverse=True)
    d = ((uniq[:, None, :].astype(np.float32) - tab[None]) ** 2).sum(axis=2)
    labels = keys[d.argmin(axis=1)][np.asarray(inv).ravel()].reshape(rgb.shape[:2]).astype(np.int32)
    labels[rgb.max(axis=2) < floor] = -1
    return labels


def adjust(rgba, stain, brightness=1.0, contrast=1.0, hue=0.0):
    """Brightness, contrast and hue of an image layer (floats 0..1). A stain's strength is its alpha, so brightness
    and contrast act on that; a solid picture's act on its colours."""
    out = rgba.copy()
    if hue:
        from matplotlib import colors as mc
        hsv = mc.rgb_to_hsv(np.clip(out[..., :3], 0, 1))
        hsv[..., 0] = (hsv[..., 0] + hue / 360.0) % 1.0
        out[..., :3] = mc.hsv_to_rgb(hsv)
    if brightness != 1 or contrast != 1:
        ch = slice(3, 4) if stain else slice(0, 3)
        v = out[..., ch] * brightness
        out[..., ch] = np.clip((v - 0.5) * contrast + 0.5 if contrast != 1 else v, 0, 1)
    return out


def stain_colour(rgba, stain):
    """The colour an image layer is seen in: a stain's colour where it is bright, a solid picture's median colour
    of its tissue (pixels that are not white)."""
    if stain:
        a = rgba[..., 3]
        top = float(np.percentile(a, 99.5)) if a.size else 0.0
        m = a >= max(0.8 * top, 1e-3)
        return M.rgb_to_hex(255 * rgba[..., :3][m].mean(axis=0)) if m.any() else "#000000"
    m = luminance(rgba[..., :3]) < 0.8
    return M.rgb_to_hex(255 * np.median(rgba[..., :3][m], axis=0)) if m.any() else "#ffffff"


def factor_counts(tsv, decode_id, frame):
    """({K: molecules whose first factor is K}, molecules, molecules with a label) inside the frame."""
    import pandas as pd
    from cartoagent_lite import region_counts as rc
    from cartoagent_lite.tables import read_header
    hdr = [rc.RENAME.get(h, h) for h in read_header(tsv)]
    col = f"{decode_id}_K1"
    if col not in hdr:
        return {}, 0, 0
    pos = [hdr.index(c) for c in ("x", "y", col)]
    try:
        df = pd.read_csv(tsv, sep="\t", header=None, skiprows=1, usecols=pos)
    except pd.errors.EmptyDataError:      # a header and no molecule: the box is outside the tissue
        return {}, 0, 0
    x, y, k = (pd.to_numeric(df[i], errors="coerce") for i in pos)
    inside = (x >= frame.xmin) & (x < frame.xmax) & (y >= frame.ymin) & (y < frame.ymax)
    has = inside & k.notna() & (k >= 0)
    return ({int(a): int(b) for a, b in k[has].astype(int).value_counts().items()}, int(inside.sum()),
            int(has.sum()))


# ---------------------------------------------------------------- the layers

def _legend(spec, mark, name, color, key=""):
    return {"layer": spec["text"].split(",")[0], "mark": mark, "key": key, "name": name, "color": color or ""}


def read_image(src, frame, spec, first, auto):
    """An image layer, ready to lay down: read from its tiles, with brightness, contrast and hue applied."""
    from cartoagent_lite import pmtiles_read as P
    maps = src.catalog.basemaps()
    by_lower = {str(k).lower(): k for k in maps}
    name = by_lower.get(str(spec["what"]).lower())
    if name is None:
        raise OverlayError(f"This Dataset has no image '{spec['what']}'; its images are: "
                           f"{', '.join(map(str, maps)) or 'none'}.")
    value = maps[name]
    if isinstance(value, dict):          # a background with a dark and a light form
        value = value.get(value.get("default")) or next((v for k, v in value.items() if k != "default"), None)
    try:
        arr, facts = P.image(src.archive(value), frame.bounds, frame.scale)
    except P.TilesError as e:
        raise OverlayError(str(e)) from None
    stain = bool(facts["has_alpha"])
    if not stain and not first:
        raise OverlayError(f"{name} is a solid picture (its tiles have no transparency), so it can only be the "
                           "first --layer.")
    st, rgba = spec["set"], arr.astype(np.float32) / 255
    signal = rgba[..., 3] > 0.02 if stain else luminance(rgba[..., :3]) < 0.9
    share = float(signal.mean())
    gain, why = 1.0, "as stored"
    if "brightness" in st:
        gain, why = st["brightness"], f"brightness x{st['brightness']:g} (given)"
    elif auto and stain:
        gain, why = auto_brightness(rgba[..., 3][signal], share)
    rgba = adjust(rgba, stain, gain, st.get("contrast", 1.0), st.get("hue", 0.0))
    notes = []
    if share < 0.01:
        notes.append(f"{name} shows almost nothing in this box (signal on {share:.1%} of it).")
    shown = stain_colour(rgba, stain)
    chosen = {"image": str(name), "form": "see-through stain" if stain else "solid picture", "brightness": gain,
              "contrast": st.get("contrast", 1.0), "hue": st.get("hue", 0.0), "colour_seen": shown,
              "signal_share": round(share, 4), "tiles": {k: facts[k] for k in ("zoom", "tiles", "tile_px")},
              "stored_um_per_px": round(facts["um_per_px"], 4)}
    words = f"the {name} image, {'a see-through stain' if stain else 'a solid picture'} in the colours of its tiles"
    words += "" if why == "as stored" else f", {why}"
    if "contrast" in st:
        words += f", contrast x{st['contrast']:g}"
    if "hue" in st:
        words += f", hue turned by {st['hue']:g} degrees"
    legend = [_legend(spec, "swatch" if stain else "text", f"{name} (image)" if stain
                      else f"{name}: image, colours as stored", shown if stain else "")]
    return {"rgba": rgba, "stain": stain, "name": str(name), "colour": shown, "chosen": chosen, "words": words,
            "notes": notes, "legend": legend}


def _ready_factors(src, frame, entry, model):
    from cartoagent_lite import pmtiles_read as P
    value = (entry.get("pmtiles") or {}).get("raster")
    if not value:
        return None, None
    try:
        arr, facts = P.image(src.archive(value), frame.bounds, frame.scale, smooth=False)
    except P.TilesError:
        return None, None
    return arr[..., :3], facts


def factors_layer(src, frame, spec, state, auto):
    from cartoagent_lite import regions as R
    from cartoagent_lite.tables import read_header
    st, model = spec["set"], spec["what"]
    try:
        entry = src.catalog.factor(model)
    except Exception as e:      # noqa: BLE001 - the Catalog's own sentence (it lists the models it has)
        raise OverlayError(str(e)) from None
    decode_id = str(entry.get("decode_id") or model)
    names, nkey, colours = R.names_colours(src.catalog, model)
    colours = {int(k): M.rgb_to_hex(M.hex_to_rgb(v)) for k, v in colours.items()}
    if not colours:
        raise OverlayError(f"Model {model} publishes no colour table, so its factors cannot be drawn.")
    only = st.get("only")
    if only is not None:
        bad = [k for k in only if k not in colours]
        if bad:
            raise OverlayError(f"Model {model} has no factor {bad[0]}; its factors are {min(colours)} to "
                               f"{max(colours)}.")
        for k, c in zip(only, st.get("colors", [])):
            colours[k] = c
    notes, chosen = [], {"model": model}
    # where the pixels come from
    source, why, counts, ready = st.get("source", "punkst"), "", {}, None
    if source == "punkst":
        prefix = src.molecules(frame)
        tsv = f"{prefix}.tsv"
        counts, n_mol, n_lab = factor_counts(tsv, decode_id, frame)
        if not n_lab:
            why = (f"the molecules of this box carry no factor label of {model}" if n_mol
                   else "the box holds no molecule")
            ready = _ready_factors(src, frame, entry, model)[0]
            if ready is not None:
                source = "ready"
                notes.append(f"{why[0].upper()}{why[1:]}, so the Catalog's ready-made factor picture is used: its "
                             "colours blend at edges and it is coarser than the molecules.")
            else:
                notes.append(f"{why[0].upper()}{why[1:]} and the Catalog has no ready-made picture of it: the "
                             "factor layer is empty.")
        elif n_lab < 0.95 * n_mol:
            notes.append(f"{1 - n_lab / n_mol:.0%} of the molecules in this box carry no factor label: no colour "
                         "there means 'not labelled', not 'no factor'; source=ready draws the Catalog's ready-made "
                         "picture instead.")
    else:
        ready = _ready_factors(src, frame, entry, model)[0]
        if ready is None:
            raise OverlayError(f"The Catalog has no ready-made factor picture of {model} for this box; leave out "
                               "source=ready to draw from the molecules.")
        notes.append("The Catalog's ready-made factor picture is used (source=ready): its colours blend at edges.")
    labels = None
    if source == "ready":
        labels = nearest_labels(ready, colours)
        ks, cnt = np.unique(labels[labels >= 0], return_counts=True)
        counts = {int(a): int(b) for a, b in zip(ks, cnt)}
    total = max(sum(counts.values()), 1)
    # colours: a clash with a stain is fixed (auto) or said (auto off)
    check = list(only) if only is not None else [k for k in sorted(counts) if counts[k] / total >= PRESENT]
    label = lambda k: f"factor {k}" + (f" ({names[k]})" if names.get(k) else "")   # noqa: E731
    used, changed = dict(colours), []
    if auto:
        used, changes = fix_clashes(colours, check, state["stains"])
        for k, old, new, against in changes:
            if new != old:
                changed.append({"factor": k, "catalog": old, "drawn": new, "close_to": against})
                notes.append(f"{label(k)[0].upper()}{label(k)[1:]} is drawn in {new} instead of {old}, which is "
                             f"close to the colour of {against}; the legend shows the colour used.")
            else:
                notes.append(f"The colour of {label(k)} ({old}) is close to the colour of {against} and no change "
                             "of hue separates them; colors= sets another.")
    else:
        for k, against, d in clashes({k: colours[k] for k in check}, state["stains"]):
            notes.append(f"Warning: the colour of {label(k)} ({colours[k]}) is close to the colour of {against} "
                         "and can be mistaken for it; colors= sets another.")
    mute = st.get("mute", MUTE)
    table = used if only is None else {k: (used[k] if k in only else mute) for k in used}
    # the pixels
    if source == "punkst":
        span = max(frame.xmax - frame.xmin, frame.ymax - frame.ymin)
        n = (max(1, int(round(st["pixel"] / frame.scale))) if "pixel" in st
             else factor_pixel(frame.scale, span, src.density_scale()))
        coarse = M.Frame(frame.xmin, frame.ymin, frame.xmin + math.ceil(frame.width / n) * n * frame.scale,
                         frame.ymin + math.ceil(frame.height / n) * n * frame.scale, frame.scale * n)
        tag = hashlib.md5(json.dumps([model, sorted(table.items()), n]).encode()).hexdigest()[:10]
        folder = src.folder(frame)
        png = folder / f"factors_{M.safe_name(model)}_{tag}.png"
        if n_lab:
            cmap = R.write_punkst_color_table(table, folder / f"colors_{tag}.tsv")
            rs = R.result_set(read_header(tsv), decode_id)
            src.run(M.draw_factors_args(coarse, png, prefix=prefix, result_set=rs, in_color=cmap))
            M.fit_image(png, coarse)
            rgb = enlarge(np.asarray(Image.open(png).convert("RGB")), n, frame).astype(np.float32) / 255
        else:
            rgb = np.zeros((frame.height, frame.width, 3), dtype=np.float32)
        alpha = (rgb.max(axis=2) > 0).astype(np.float32)
        if n_lab and not alpha.any():      # labels that punkst cannot draw (for example labels with no probability)
            ready = _ready_factors(src, frame, entry, model)[0]
            why = f"the factor labels of {model} in this box are in a form punkst does not draw"
            if ready is not None:
                source, labels = "ready", nearest_labels(ready, colours)
                notes = [t for t in notes if "source=ready draws" not in t]
                notes.append(f"{why[0].upper()}{why[1:]}, so the Catalog's ready-made factor picture is used: its "
                             "colours blend at edges and it is coarser than the molecules.")
            else:
                notes.append(f"{why[0].upper()}{why[1:]} and the Catalog has no ready-made picture of it: the "
                             "factor layer is empty.")
    if source == "punkst":
        chosen.update(source="punkst draw-pixel-factors", factor_pixel_um=coarse.scale, pixel_mode="blend")
        notes.append("A pixel that holds molecules of two factors shows a mix of their colours.")
        how = f"drawn by punkst from the molecules, one {coarse.scale:g} µm square per pixel that holds a molecule"
    else:
        tab = np.zeros((max(table) + 2, 3), dtype=np.float32)
        for k, v in table.items():
            tab[k] = rgb01(v)
        rgb = tab[labels] if (only is not None or changed) else ready.astype(np.float32) / 255
        alpha = (labels >= 0).astype(np.float32)
        chosen.update(source="the Catalog's ready-made factor picture", why=why or "source=ready")
        how = "the Catalog's ready-made factor picture"
    # opacity
    under = state["under_kind"]
    op = st["opacity"] if "opacity" in st else (auto_opacity("factors", under, only is not None) if auto
                                                else (FIXED_OPACITY if state["below"] else 1.0))
    mute_ratio = 1.0
    if auto and "opacity" not in st and under is not None:
        alpha = see_through(alpha, op, state["weight"])
        if only is not None:
            mute_ratio = 0.3
            muted = np.abs(rgb - rgb01(mute)).max(axis=2) < 0.03
            alpha = np.where(muted, alpha * mute_ratio, alpha)
        chosen["opacity"], op_words, op = op, f"opacity {op:g} where the image shows something, solid elsewhere", 1.0
    else:
        chosen["opacity"], op_words = op, f"opacity {op:g}"
    chosen.update(only=only, mute=mute if only is not None else None, mute_opacity=mute_ratio, colours_changed=changed,
                  colours={str(k): used[k] for k in (only if only is not None else sorted(counts))})
    # legend and words
    shown = list(only) if only is not None else sorted(counts, key=lambda k: (-counts[k], k))
    legend = [_legend(spec, "swatch", (f"{k}: {names[k]}" if names.get(k) else str(k)), used[k], key=k) for k in shown]
    if only is not None:
        legend.append(_legend(spec, "swatch", "all other factors", mute))
        notes.append("Grey is every factor that was not named, not one factor.")
        for k in only:
            if not counts.get(k):
                notes.append(f"{label(k)[0].upper()}{label(k)[1:]} has no pixel in this box.")
    elif len(shown) > LEGEND_ROWS:
        notes.append(f"{len(shown)} factors are in view; naming a few with only= turns the others grey.")
    if nkey == "alias_ai":
        notes.append(f"The factor names of {model} are draft names (written by an AI, not reviewed).")
    words = (f"the factors of {model}, {how}; " + (f"factors {', '.join(map(str, only))} in colour and all others "
             f"in one grey ({mute})" if only is not None else "every factor in its colour") + f"; {op_words}")
    state["taken"] += [used[k] for k in check]
    return {"rgba": np.dstack([rgb, alpha]).astype(np.float32), "opacity": op, "chosen": chosen, "words": words,
            "notes": notes, "legend": legend}


def genes_layer(src, frame, spec, state, auto):
    st, genes = spec["set"], spec["what"]
    try:
        known = src.catalog._gene_bins()
    except Exception:      # noqa: BLE001 - no gene table: the names are not checked
        known = None
    if known:
        bad = [g for g in genes if g not in known]
        if bad:
            hint = difflib.get_close_matches(bad[0], list(known), n=3)
            raise OverlayError(f"Gene {bad[0]} is not on the panel of this Dataset"
                               + (f" (did you mean {', '.join(hint)}?)." if hint else "."))
    prefix = src.molecules(frame)
    tsv = f"{prefix}.tsv"
    _, cols = M._columns(tsv, ["x", "y", "gene", "count"])
    with open(tsv) as fh:
        if sum(1 for _ in zip(fh, range(2))) < 2:      # a header and no molecule: punkst cannot draw it
            raise OverlayError("The box holds no molecule, so no gene can be drawn; give a box inside the tissue.")
    folder = src.folder(frame)
    masks = []
    for g in genes:                       # punkst draws each gene by itself: the pixels that hold it
        png = folder / f"gene_{M.safe_name(g)}.png"
        src.run(M.draw_genes_args(frame, png, tsv, f"{prefix}.index", cols, [g], ["#ffffff"]))
        M.fit_image(png, frame)
        masks.append(np.asarray(Image.open(png).convert("L")) > 0)
    counts = {g: int(m.sum()) for g, m in zip(genes, masks)}
    light = state["canvas"] == "white"
    palette = GENES_LIGHT if light else GENES_DARK
    given = list(st.get("colors", []))[:len(genes)]
    taken = [h for _, h in state["stains"]] + state["taken"] + given
    rest = pick_colours(len(genes) - len(given), taken if auto else [], palette)
    cols_used = given + rest
    notes = []
    for g, against, d in clashes(dict(zip(genes, cols_used)), state["stains"]):
        notes.append(f"{'Warning: the' if not auto else 'The'} colour of {g} ({dict(zip(genes, cols_used))[g]}) is "
                     f"close to the colour of {against}; colors= sets another.")
    if "size" in st:
        r, why = max(0.5, st["size"] / 2 / frame.scale), "given"
    elif auto:
        r, why = dot_radius(max(counts.values(), default=0), frame.width, frame.height, frame.scale), "auto"
    else:
        r, why = max(1.0, 1.0 / frame.scale), "2 µm wide"
    rim = r >= 2.5
    rgb = np.zeros((frame.height, frame.width, 3), dtype=np.float32)
    alpha = np.zeros((frame.height, frame.width), dtype=np.float32)
    order = sorted(range(len(genes)), key=lambda i: -counts[genes[i]])     # the rarest gene is drawn last, on top
    covered = {}
    for i in order:
        if not counts[genes[i]]:
            continue
        fill = stamp(masks[i], r) if r > 0.5 else masks[i]
        if rim:
            edge = stamp(masks[i], r + 1) & ~fill
            rgb[edge], alpha[edge] = (1.0 if light else 0.0), 0.7
        rgb[fill], alpha[fill] = rgb01(cols_used[i]), 1.0
        covered[genes[i]] = float(fill.mean())
    for g in genes:
        if not counts[g]:
            notes.append(f"{g} has no molecule in this box.")
        elif covered[g] > 0.3:
            notes.append(f"The dots of {g} cover {covered[g]:.0%} of the picture and run together; a smaller size= "
                         "or a smaller box separates them.")
    if len(genes) > len(set(cols_used)):
        notes.append(f"{len(genes)} genes share {len(set(cols_used))} colours: some genes have the same colour.")
    elif len(genes) > 6:
        notes.append(f"{len(genes)} genes are drawn; so many colours are hard to tell apart.")
    notes.append(f"One dot per pixel that holds the gene; a dot is {2 * r * frame.scale:.2g} µm wide, larger than "
                 "a molecule.")
    op = st["opacity"] if "opacity" in st else (auto_opacity("genes", state["under_kind"]) if auto
                                                else (FIXED_OPACITY if state["below"] else 1.0))
    chosen = {"genes": genes, "colours": dict(zip(genes, cols_used)), "pixels_with_gene": counts,
              "dot_radius_px": r, "dot_radius_why": why, "rim": rim, "opacity": op}
    legend = [_legend(spec, "dot", f"{g} ({counts[g]:,})", h, key=g) for g, h in zip(genes, cols_used)]
    words = (f"{len(genes)} gene{'s' if len(genes) != 1 else ''} ({', '.join(genes)}) drawn by punkst, one dot of "
             f"radius {r:g} px per pixel that holds the gene; opacity {op:g}")
    state["taken"] += cols_used
    return {"rgba": np.dstack([rgb, alpha]).astype(np.float32), "opacity": op, "chosen": chosen, "words": words,
            "notes": notes, "legend": legend}


def cell_source(catalog, wanted=None):
    """(the Catalog's file of cell boundaries, the id of the entry that names it). Segmented cells come before
    squares; `wanted` names one entry."""
    found = [(f, (f.get("pmtiles") or {}).get("boundaries")) for f in catalog.factors()]
    found = [(f, b) for f, b in found if b]
    if wanted:
        hit = [(f, b) for f, b in found if str(f["id"]) == wanted]
        if not hit:
            raise OverlayError(f"The Catalog has no cell boundaries named '{wanted}'; it has: "
                               f"{', '.join(str(f['id']) for f, _ in found) or 'none'}.")
        found = hit
    if not found:
        raise OverlayError("This Dataset has no cell boundaries (its Catalog names no boundaries file).")
    found.sort(key=lambda fb: "cells_id" not in fb[0])
    return found[0][1], str(found[0][0]["id"])


def draw_lines(frame, rings, width):
    """The alpha (0..1) of rings (arrays of µm) drawn as closed lines `width` pixels wide."""
    S = 2 if max(frame.size) * 2 <= 4000 else 1
    im = Image.new("L", (frame.width * S, frame.height * S), 0)
    d = ImageDraw.Draw(im)
    w = max(1, int(round(width * S)))
    for ring in rings:
        x, y = frame.to_px(*np.asarray(ring, dtype=float).T)
        pts = list(zip((x * S).tolist(), (y * S).tolist()))
        d.line(pts + pts[:1], fill=255, width=w, joint="curve")
    if S > 1:
        im = im.resize(frame.size, Image.LANCZOS)
    return np.asarray(im).astype(np.float32) / 255


def _line_layer(frame, groups, width, op):
    rgb = np.zeros((frame.height, frame.width, 3), dtype=np.float32)
    alpha = np.zeros((frame.height, frame.width), dtype=np.float32)
    for hexc, rings in groups:
        a = draw_lines(frame, rings, width)
        rgb[a > 0] = rgb01(hexc)
        alpha = np.maximum(alpha, a)
    return np.dstack([rgb, alpha]).astype(np.float32)


def cells_layer(src, frame, spec, state, auto):
    from cartoagent_lite import pmtiles_read as P
    st = spec["set"]
    value, owner = cell_source(src.catalog, spec["what"] or None)
    try:
        rings = [r for c in P.cells(src.archive(value), frame.bounds) for r in c["rings"][:1]]
    except P.TilesError as e:
        raise OverlayError(str(e)) from None
    notes = []
    widths = [float(np.ptp(np.asarray(r)[:, 0])) / frame.scale for r in rings]
    cell_px = float(np.median(widths)) if widths else 0.0
    col, width = "#ffffff", 1.0
    if auto:
        plain = draw_lines(frame, rings, 1) > 0.5 if rings else np.zeros((frame.height, frame.width), bool)
        col, width = line_style(luminance(state["under"][plain]), cell_px, state["canvas"] == "white")
    elif state["canvas"] == "white":
        col = "#000000"
    col, width = st.get("color", col), st.get("width", width)
    op = st["opacity"] if "opacity" in st else (auto_opacity("cells", state["under_kind"]) if auto and state["below"]
                                                else (FIXED_OPACITY if state["below"] else 1.0))
    if not rings:
        notes.append("No cell boundary lies in this box.")
    elif cell_px < 15:
        notes.append(f"The cells are about {cell_px:.0f} px wide here, so their boundaries read as a mesh; a "
                     "smaller box shows single cells.")
    for _, against, _ in clashes({"cells": col}, state["stains"]):
        if rings:
            notes.append(f"The colour of the cell boundaries ({col}) is close to the colour of {against}; color= "
                         "sets another.")
    chosen = {"file": str(value), "entry": owner, "cells": len(rings), "color": col, "width_px": width,
              "median_cell_px": round(cell_px, 1), "opacity": op}
    words = f"{len(rings):,} cell boundaries ({owner}), {col} lines {width:g} px wide; opacity {op:g}"
    return {"rgba": _line_layer(frame, [(col, rings)], width, 1.0), "opacity": op, "chosen": chosen, "words": words,
            "notes": notes, "legend": [_legend(spec, "line", f"cell boundaries ({len(rings):,})", col)]}


def roi_layer(src, frame, spec, state, auto):
    st = spec["set"]
    regions = M.read_regions([spec["what"]]) if spec["what"] else state["regions"]
    if not regions:
        raise OverlayError("The layer roi draws the regions of --roi FILE.geojson, and none was given; give --roi, "
                           "or name the file as roi:FILE.geojson.")
    width = st.get("width", 3.0 if max(frame.size) > 1200 else 2.0)
    op = st.get("opacity", 1.0)
    groups = [(st.get("color") or colour(c), rings) for _, c, rings in regions]
    legend = [_legend(spec, "line", str(t), h) for (t, _, _), (h, _) in zip(regions, groups)]
    chosen = {"regions": [str(t) for t, _, _ in regions], "colors": [h for h, _ in groups], "width_px": width,
              "opacity": op}
    words = f"the outline of {len(regions)} region{'s' if len(regions) != 1 else ''}, lines {width:g} px wide"
    return {"rgba": _line_layer(frame, groups, width, 1.0), "opacity": op, "chosen": chosen, "words": words,
            "notes": [], "legend": legend}


LAYERS = {"factors": factors_layer, "genes": genes_layer, "cells": cells_layer, "roi": roi_layer}


# ---------------------------------------------------------------- the stack

def draw(src, frame, specs, auto=True, regions=None):
    """Draw the stack bottom to top on the frame. Returns {"rgb": uint8 (H, W, 3), "layers": [what was chosen for
    each], "legend": [rows], "notes": [sentences for the caption], "words": [one phrase per layer], "canvas"}."""
    if not specs:
        raise OverlayError("Give at least one --layer: an image name, factors:MODEL, genes:A+B, cells or roi.")
    H, W = frame.height, frame.width
    images = {i: read_image(src, frame, s, i == 0, auto) for i, s in enumerate(specs) if s["kind"] == "image"}
    solid = 0 in images and not images[0]["stain"]
    state = {"canvas": "white" if solid else "black", "regions": regions or [], "taken": [],
             "stains": [(im["name"], im["colour"]) for im in images.values()],
             "under": np.full((H, W, 3), 1.0 if solid else 0.0, dtype=np.float32),
             "under_kind": None, "weight": np.zeros((H, W), dtype=np.float32), "below": 0}
    layers, legend, notes, words = [], [], [], []
    for i, s in enumerate(specs):
        if s["kind"] == "image":
            out = images[i]
            st = s["set"]
            out["opacity"] = st["opacity"] if "opacity" in st else (
                1.0 if i == 0 else (auto_opacity("image", "x") if auto else FIXED_OPACITY))
            out["chosen"]["opacity"] = out["opacity"]
            out["words"] += f"; opacity {out['opacity']:g}"
        else:
            out = LAYERS[s["kind"]](src, frame, s, state, auto)
        state["under"] = over(state["under"], out["rgba"], out["opacity"])
        if s["kind"] == "image":
            if out["stain"]:
                a = out["rgba"][..., 3]
                top = float(np.percentile(a, 99)) if a.size else 0.0
                state["weight"] = np.maximum(state["weight"], np.clip(a / max(top, 1e-3), 0, 1))
                state["under_kind"] = state["under_kind"] or "stain"
            else:
                state["weight"][:] = 1.0
                state["under_kind"] = "solid"
        state["below"] += 1
        layers.append({"layer": s["text"], "kind": s["kind"], **out["chosen"]})
        legend += out["legend"]
        notes += out["notes"]
        words.append(out["words"])
    rgb = (np.clip(state["under"], 0, 1) * 255).round().astype(np.uint8)
    return {"rgb": rgb, "layers": layers, "legend": legend, "notes": list(dict.fromkeys(notes)), "words": words,
            "canvas": state["canvas"], "auto": bool(auto)}


# ---------------------------------------------------------------- the files

def _mark(d, box, mark, hexc, ground):
    x0, y0, x1, y1 = box
    rgb = M.hex_to_rgb(hexc) if hexc else None
    if mark == "swatch":
        d.rectangle(box, fill=rgb, outline=(150, 150, 150))
        return
    d.rectangle(box, fill=ground, outline=(150, 150, 150))
    if mark == "line":
        d.line((x0 + 2, (y0 + y1) / 2, x1 - 2, (y0 + y1) / 2), fill=rgb, width=max(2, round((y1 - y0) / 8)))
    elif mark == "dot":
        q = (x1 - x0) * 0.22
        d.ellipse((x0 + q, y0 + q, x1 - q, y1 - q), fill=rgb)


def figure(png, frame, legend, out_png, canvas="black", scalebar=None):
    """The picture with a scale bar on it and its legend beside it: no title and no caption text."""
    pic = Image.open(png).convert("RGB")
    k = max(1, math.ceil(900 / max(pic.size)))             # a small picture is enlarged by a whole number
    if k > 1:
        pic = pic.resize((pic.width * k, pic.height * k), Image.NEAREST)
    Wp, Hp = pic.size
    if scalebar:
        shown = SimpleNamespace(scale=frame.scale / k)
        light = canvas == "white"
        m, L, lab_px = max(4, round(min(Wp, Hp) * 0.04)), scalebar / shown.scale, M.scalebar_label_px((Wp, Hp))
        x0, y0 = max(0, int(Wp - m - L - m / 2)), max(0, int(Hp - m - lab_px * 1.9))
        a = np.asarray(pic).astype(np.float32)             # a backing box, so the bar reads on any picture
        a[y0:Hp - m // 2, x0:Wp - m // 2] = a[y0:Hp - m // 2, x0:Wp - m // 2] * 0.3 + (255.0 if light else 0.0) * 0.7
        Image.fromarray(a.astype(np.uint8)).save(out_png)
        M.add_scalebar(out_png, shown, scalebar, color="#000000" if light else "#ffffff")
        pic = Image.open(out_png).convert("RGB")
    fs = max(14, round(Hp / 44))
    font, _ = M._font(fs)
    row = round(fs * 1.5)
    ground = (255, 255, 255) if canvas == "white" else (0, 0, 0)
    sections = list(dict.fromkeys(r["layer"] for r in legend))
    lines = []                                              # (mark or None for a heading, colour, text)
    for sec in sections:
        rows = [r for r in legend if r["layer"] == sec]
        lines.append((None, None, sec))
        tail = [r for r in rows if r["name"] == "all other factors"]
        body = [r for r in rows if r not in tail]
        more = max(0, len(body) - LEGEND_ROWS)
        for r in body[:LEGEND_ROWS] + tail:
            lines.append((r["mark"], r["color"], r["name"]))
        if more:
            lines.append(("text", None, f"+ {more} more in the legend table"))
        lines.append(("gap", None, ""))
    probe = ImageDraw.Draw(Image.new("RGB", (4, 4)))
    text_w = max((probe.textbbox((0, 0), t, font=font)[2] for _, _, t in lines), default=0)
    Wl = int(text_w + fs * 3.2)
    Hf = max(Hp, round(fs * 0.6) + row * len(lines))
    im = Image.new("RGB", (Wp + Wl, Hf), "white")
    im.paste(pic, (0, 0))
    d = ImageDraw.Draw(im)
    x, y = Wp + round(fs * 0.8), round(fs * 0.6)
    for mark, hexc, text in lines:
        if mark is None:
            d.text((x, y), text, fill="black", font=font, stroke_width=1 if fs >= 16 else 0, stroke_fill="black")
        elif mark == "text":
            d.text((x, y), text, fill=(70, 70, 70), font=font)
        elif mark != "gap":
            _mark(d, (x, y + 2, x + fs, y + 2 + fs), mark, hexc, ground)
            d.text((x + fs * 1.5, y), text, fill="black", font=font)
        y += row if mark != "gap" else row // 2
    im.save(out_png)
    return str(out_png)


def caption_text(title, result, frame, scalebar):
    """The caption file: what is shown bottom to top, the scale, and what could mislead."""
    lines = [f"# {title}", "", "Layers, bottom to top:", ""]
    lines += [f"{i}. `{layer['layer']}`: {w}." for i, (layer, w) in enumerate(zip(result["layers"], result["words"]), 1)]
    lines += ["", f"Region: x {frame.xmin:g} to {frame.xmax:g} µm, y {frame.ymin:g} to {frame.ymax:g} µm (the "
              f"Catalog's coordinates), {frame.scale:g} µm per pixel, {frame.width} x {frame.height} px. "
              + (f"The scale bar is {scalebar:g} µm long. " if scalebar else "")
              + "y runs down the picture; CartoScope shows y up.", "",
              f"Settings that were not given were chosen by {'auto mode' if result['auto'] else 'fixed defaults (auto off)'}; "
              "the file beside the picture that ends in .json lists every value.", ""]
    notes = result["notes"] + ["Images, molecules and cell boundaries are placed as the Catalog publishes them; how "
                               "well they are registered to each other was not measured."]
    lines += ["To keep in mind:", ""] + [f"- {n}" for n in notes]
    return "\n".join(lines) + "\n"


def write(result, frame, out_dir, stem, title=None, scalebar=None, say=print):
    """Write the five files of one stack into out_dir; returns their paths, the stacked PNG first."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    png = out / f"{stem}.overlay.png"
    Image.fromarray(result["rgb"]).save(png)
    cap = out / f"{stem}.overlay.caption.md"
    cap.write_text(caption_text(title or stem, result, frame, scalebar), encoding="utf-8")
    leg = out / f"{stem}.overlay.legend.tsv"
    with open(leg, "w", encoding="utf-8") as fh:
        fh.write("image\tlayer\tmark\tkey\tname\tcolor\n")
        for r in result["legend"]:
            fh.write(f"{png.name}\t{r['layer']}\t{r['mark']}\t{r['key']}\t{r['name']}\t{r['color']}\n")
    fig = figure(png, frame, result["legend"], out / f"{stem}.overlay.figure.png", result["canvas"], scalebar)
    extra = {"kind": "overlay", "auto": result["auto"], "canvas": result["canvas"],
             "stack": [layer["layer"] for layer in result["layers"]], "layers": result["layers"],
             "notes": result["notes"], "caption": cap.name, "figure": Path(fig).name, "legend": leg.name,
             "scalebar_on_figure": {"tissue_um": scalebar} if scalebar else None}
    if frame.given is not None:
        extra["bbox_given"] = frame.describe()["bbox_given"]
    side = M.write_sidecar(png, frame, json.loads(json.dumps(extra, default=lambda o: o.item() if hasattr(o, "item")
                                                             else str(o))))
    return [str(png), side, fig, str(leg), str(cap)]


# ---------------------------------------------------------------- the script

def plan(regions, box, pad, scale, finest=0.25, note=M._note):
    """[(tag, Frame, regions)]: one frame for a box, else one per region of the ROI files (its bounds + pad)."""
    def one(bounds, make):
        b = (bounds[0] - pad, bounds[1] - pad, bounds[2] + pad, bounds[3] + pad)
        s = scale or choose_scale(max(b[2] - b[0], b[3] - b[1]), finest)
        return make(bounds, s, pad, note=note)
    if box is not None:
        return [(None, one(box, M.box_frame), regions)]
    out = []
    for title, color, rings in regions:
        xy = np.vstack(rings)
        b = (float(xy[:, 0].min()), float(xy[:, 1].min()), float(xy[:, 0].max()), float(xy[:, 1].max()))
        out.append((M.safe_name(title), one(b, M.make_frame), [(title, color, rings)]))
    tags = [t for t, _, _ in out]
    if len(set(tags)) != len(tags):
        raise OverlayError("Two regions of the ROI file have the same title; give each region its own title, or "
                           "give --box to draw them in one picture.")
    return [(None if len(out) == 1 else t, f, r) for t, f, r in out]


def _parser():
    p = argparse.ArgumentParser(prog="overlay.py", description="Stack several layers of a deployed Dataset in one "
                                "picture of an ROI or a box: images (DAPI, H&E), factors, genes, cell boundaries "
                                "and ROI outlines.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Catalog address: s3://bucket/path[/catalog.yaml] or its https form; read anonymously. "
                        "A CartoStore Dataset id or a CartoScope dataset link is looked up first")
    p.add_argument("--catalog-dir", metavar="DIR",
                   help="read the Dataset's files from a local copy of its folder where they are there")
    p.add_argument("--layer", action="append", metavar="LAYER",
                   help="one layer, bottom first; give it once per layer: an image name (dapi, hne), factors:MODEL, "
                        "genes:A+B, cells or roi, then settings after commas (opacity=, brightness=, contrast=, "
                        "hue=; only=5+12, colors=, mute=, pixel=, source=ready; size=; color=, width=)")
    p.add_argument("--auto", choices=("on", "off"), default="on",
                   help="on (default): opacity, line and dot styles, brightness and clashing colours are chosen for "
                        "you. off: fixed values; colours are yours to set and a clash is only said in the caption")
    p.add_argument("--roi", action="append", metavar="FILE.geojson",
                   help="an ROI file (CartoScope GeoJSON, µm): one picture per region, its box plus --pad, with the "
                        "outline on top. With --box the regions are only outlined")
    p.add_argument("--box", metavar="XMIN,YMIN,XMAX,YMAX", help="a box in the Catalog's µm: one picture")
    p.add_argument("--pad", type=float, default=None, metavar="UM",
                   help="µm added around the region or the box (default 40 for --roi, 0 for --box)")
    p.add_argument("--scale", type=float, default=None, metavar="UM_PER_PX",
                   help=f"µm per pixel (default: the finest of 0.25, 0.5, 1, 2 ... that keeps the longer side at "
                        f"most {MAX_SIDE} pixels)")
    p.add_argument("--scalebar", type=float, default=None, metavar="UM",
                   help="length of the scale bar on the figure in µm (default: a round length of about a quarter of "
                        "the width)")
    p.add_argument("--no-scalebar", action="store_true", help="leave the scale bar off the figure")
    p.add_argument("--name", default="map", help="first part of the file names (default map)")
    p.add_argument("--out-dir", default="results/maps", metavar="DIR", help="the results folder (default results/maps)")
    p.add_argument("--work", default="work", metavar="DIR",
                   help="the working folder for punkst, the molecule table and layer pictures (default work)")
    p.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                   "download into --work, PATH, else the punkst release build for this machine is downloaded)")
    return p


def _run(args):
    from cartoagent_lite import regions as R
    t0 = time.time()
    if not args.layer:
        raise OverlayError("Give at least one --layer: an image name, factors:MODEL, genes:A+B, cells or roi.")
    if not args.roi and not args.box:
        raise OverlayError("Give the region to draw: --roi FILE.geojson or --box XMIN,YMIN,XMAX,YMAX (µm).")
    if args.scale is not None and args.scale <= 0:
        raise OverlayError("--scale must be > 0")
    if args.scalebar is not None and args.scalebar <= 0:
        raise OverlayError("--scalebar must be > 0 (or give --no-scalebar)")
    specs = [parse_layer(t) for t in args.layer]
    box = M.parse_box(args.box) if args.box else None
    regions = M.read_regions(args.roi)
    if regions and not any(s["kind"] == "roi" for s in specs):
        specs.append(parse_layer("roi"))                   # the outline of --roi goes on top unless it was placed
    pad = (0.0 if box is not None else 40.0) if args.pad is None else args.pad
    catalog = R._open_catalog(args)
    src = Source(catalog, args.work, args.punkst, args.catalog_dir)
    finest = 0.25
    if all(s["kind"] == "factors" for s in specs):         # factors alone need no finer grid than punkst draws
        finest = src.density_scale()
    outputs = []
    for tag, frame, outlined in plan(regions, box, pad, args.scale, finest):
        stem = f"{args.name}.{tag}" if tag else args.name
        print(f"frame{' ' + tag if tag else ''}: x {frame.xmin:g}..{frame.xmax:g}, y {frame.ymin:g}..{frame.ymax:g} "
              f"µm, {frame.width} x {frame.height} px at {frame.scale:g} µm per pixel")
        if frame.width * frame.height > M.MAX_PIXELS:
            raise OverlayError(f"The picture would be {frame.width} x {frame.height} px; give a coarser --scale or "
                               "a smaller region.")
        result = draw(src, frame, specs, auto=args.auto == "on", regions=outlined)
        bar = None if args.no_scalebar else (args.scalebar or M.nice_scalebar(frame))
        title = f"{catalog.address.catalog_id}: " + " + ".join(s["text"].split(",")[0] for s in specs) + \
            (f", {tag}" if tag else "")
        files = write(result, frame, args.out_dir, stem, title=title, scalebar=bar)
        for i, (layer, w) in enumerate(zip(result["layers"], result["words"]), 1):
            print(f"layer {i}: {w}")
        for n in result["notes"]:
            print(f"note: {n}")
        outputs += files
    for o in outputs:
        print(o)
    print(f"done in {time.time() - t0:.0f} s")
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import dotplot as dp
    from cartoagent_lite import maps as mp
    from cartoagent_lite import overlay as package   # run as a script, this file is also __main__
    from cartoagent_lite import pmtiles_read as P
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
    except (OverlayError, package.OverlayError, mp.MapsError, R.RegionsError, pr.PunkstError, P.TilesError,
            bf.BookmarkFileError, dp.DotplotError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
