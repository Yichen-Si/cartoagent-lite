#!/usr/bin/env python3
# Provenance: moved 2026-12-02 from seqscope/cartoagent cartoagent/coloc.py (MIT) at 4659b1c, unchanged in what it
#   computes (tokens, windows, counts, nulls, pooling, interval, calls); that module was a rewrite of miniagent
#   miniagent/coexp.py. cartoagent now takes this code from here through cartoagent/lite.py. New here: the area of
#   a region inside a window without shapely (clip_area, area_fn_of), the plain neighbours figure, its caption, the
#   settings file and the script. See PROVENANCE.tsv.
"""coloc — do two labels sit next to each other more often than chance, region by region.

    python3 cartoagent_lite/coloc.py --dataset ADDRESS --model MODEL --rois FILE [FILE ..] \
        [--box NAME=xmin,ymin,xmax,ymax ..] [--focus K] [--out-dir DIR] [--work DIR]

The script reads the molecules inside each region with punkst (composition.molecule_table), runs the counting below
twice, with soft and with hard labels, and writes <name>.soft.pairs.tsv, <name>.hard.pairs.tsv, the directed tables
<name>.soft.contacts.tsv and <name>.hard.contacts.tsv, a plain figure of the soft table
(<name>.neighbours.{png,pdf}, no caption text in it) with <name>.neighbours.caption.md, and
<name>.coloc.settings.txt (the values used). With --focus K it also writes the calls for that label
(<name>.calls.tsv, <name>.replication.tsv). Exit 0 done; 2 wrong usage or a stop (one sentence on stderr after
`error: `). cartoagent's `coloc`, `coloc calls` and `plot neighbours` use the functions of this file.

Co-localization here means: two labels sit in DIFFERENT pixels closer than a distance more often than a null
expects. The same pixel is never counted. (In microscopy the word often means two signals that overlap in one
pixel. That is not what is counted here: what two labels share inside one pixel is left out on purpose.)

The counting needs numpy and pandas only (no scipy). A caller reads the molecules and the regions and calls
`tokens_from_molecules`, `region_tables`, `make_calls`; cartoagent's `plot coloc` reads `grid_table`.

Ported from miniagent (miniagent/coexp.py and `ma coexp run`; PROVENANCE.tsv). Kept unchanged from that module:
the pixel tokens of hard labels, the windows on the absolute grid and their order, the window gates, the pooling
over windows, the window bootstrap and its draws (`boot_multipliers`), the percentile rule and the support rule.
The soft tokens, the pixel-grid counting, the rings and the quasi-independence null follow the definitions that the
earlier analysis checked by brute force (below); tests/test_coloc.py repeats that check.

Tokens (what is counted)
  Molecules are put on square pixels of `pixel_um` (2 um) on the absolute grid floor(x / pixel_um).
  soft   one token per pixel and label: mass = sum over the pixel's molecules of count x P over the molecule's top
         labels (<layer>_K1.., <layer>_P1..).
  hard   one token per pixel: the label with the largest summed mass (ties: the lowest id), mass 1.
  Listed labels keep their id; every other label becomes the one token `other`. `-k all` lists every label, so
  `other` is then empty.

Windows (the replicates)
  Square windows of `window_um` (250) on the absolute grid floor(x / window_um) of the pixel centre. A window is
  used when it holds at least `min_window_tokens` (20) tokens and, when a region polygon is given, at least
  `min_window_area` (0.1) of its area lies inside the polygon (`area_fn`: area of polygon and window in common).
  Pairs across window edges are not counted, and the expected counts are fitted inside each window.

Counts (window w, labels a and b)
  disk r       O_ab = sum over ordered pairs of DIFFERENT pixels p, q with |p - q| < r (pixel centres, strict) of
               m_a(p) x m_b(q). The centre pixel is excluded, so the posterior mass two labels share inside one
               pixel never counts.
  ring r0-r1   the same with r0 <= |p - q| < r1 (= disk r1 minus disk r0): no pixel pair of the disk r0.
  The sums are made with one fast Fourier transform per label on the window's pixel grid (`grid_counts`).

Expected counts
  qi    quasi-independence of the full label x label contact table of the window: Q_ab = n_a n_b - S_ab (n = label
        mass in the window, S_ab = sum over pixels of m_a m_b, the pairs that sit in one pixel), Q_aa = 0, and
        E_ab = u_a v_b Q_ab with u, v found by iterative proportional fitting so that every label's row and column
        totals of the cross-label counts (a != b) are reproduced. Each label keeps its own number of neighbours,
        and its own clustering (the diagonal) is left out, so a label that is dense or clumped is not enriched
        with everything. The table is the FULL one: every listed label and `other`. A shorter label list merges
        labels into `other`, which changes the expected counts of the listed pairs. With three labels or fewer
        the fit reproduces every count (fold x1 everywhere). So a window where fewer than four labels have mass
        gets E = 0 and is left out of the pooling (as the earlier analysis left such windows out), and a region
        needs at least four labels (`run_region`).
        The folds of one label are relative to each other: a label that sits with one strong partner has lower
        folds with every other label.
  nbr   the earlier neighbourhood-ratio null of miniagent coexp.1, hard labels only: E_ab = T_a (n_b - [a = b]) /
        (N - 1), T_a = all neighbours of a. Kept to compare with results made before the qi null.

Self pairs (`self_null`, `cartoagent coloc --self`): one more row per label, a == b
  obs        O_aa of the window: ordered pairs of DIFFERENT pixels within the band, both of label a (mass product
             for soft tokens). Each pair of pixels is counted in both orders, as the directed table counts it.
  labelling  (default) random labelling of the occupied pixels of the window. The places of the tissue's pixels
             are kept, and which pixel carries which label vector is shuffled. With n occupied pixels (pixels with
             any token), P ordered pairs of different occupied pixels within the band and m_a(p) the mass of label
             a in pixel p, a shuffle puts two different vectors i != j on an ordered pair of pixels with
             probability 1 / (n (n - 1)), so the expected product on one pair is
             (sum_{i != j} m_a(i) m_a(j)) / (n (n - 1)) = (n_a^2 - S_aa) / (n (n - 1)), and over the P pairs
               E_aa = P x (n_a^2 - S_aa) / (n (n - 1)).
             Exact, no simulation (`expected_self`; tests/test_coloc_self.py checks it against every
             shuffle).
  csr        complete spatial randomness inside the whole window: the same formula with every pixel of the window
             counted as occupied. Tissue never fills a window (lumens, the region edge, empty space), so under csr
             every label looks clumped; it is offered only to compare.
  The windows are those where the cross-label null was fitted, and the pooling, the window bootstrap (the same
  draws: `boot_multipliers` of the same seed), n_windows and the support rule are those of every other row. The
  rows carry `null` = labelling or csr; the cross-label rows of the same table carry `null` = qi and are not
  changed by the option. A self fold is a clumping index on another scale than the cross-label folds: a label that
  fills cells or forms a structure is always above x1. Compare labels with each other, and the disk with the
  ring; never a self fold with a cross-label fold. `make_calls` leaves self rows out.

Pooling and interval (unchanged from miniagent)
  A window where E_ab = 0 is left out of that pair. fold = sum_w (O_ab + O_ba) / sum_w (E_ab + E_ba); obs and exp
  in the table are half of those sums (the number of a-b pixel pairs, mass weighted). ci_lo, ci_hi: 2.5 and 97.5
  percentiles of the fold over `n_boot` (1000) resamples of the windows with replacement (seed 1; the same draws
  for every pair and radius). Windows are neighbouring tiles, not independent replicates: the interval is
  approximate, and with fewer than `min_ci_windows` (8) windows it is not reliable (ci_reliable = 0).
  n_windows = windows where both labels have at least `min_points` (10; pixels for hard labels, mass for soft
  ones) and E_ab > 0. supported = obs >= `min_o` (20), exp >= `min_e` (10) and n_windows >= `min_windows` (3).

The directed table (`region_tables`, OUT.contacts.tsv; drawn by `plot neighbours`)
  One row per ordered pair (a, b) of reported labels and per disk or ring, a == b and `other` included.
  obs        sum over the windows of O_ab, direction a -> b. A window adds to (a, b) when E_ab > 0 there, as in the
             pairs table. A label's pairs with itself (a == b) have no expected count under qi: they are summed
             over the windows where the null was fitted (at least four labels with mass).
  row_total  sum of obs over EVERY label b of the region, the label itself and the labels left out of the tables
             (report_min_share) included; row_share = obs / row_total, the share of label a's neighbours within the
             band that are label b. With every label reported, the row_share values of one label a sum to 1.
  exp        sum over the same windows of E_ab; empty for a == b under qi, unless the run had `self_null`: then
             exp, fold, log2fold, the interval, n_windows and the support of a == b are those of the self row, and
             the column `null` names the null of every row.
  fold, log2fold, ci_lo, ci_hi, n_windows, supported, ci_reliable: those of the unordered pair, exactly the row of
             the pairs table (both directions summed), so the fold of (a, b) equals the fold of (b, a). Relation to
             the pairs table: pairs.obs = (obs_ab + obs_ba) / 2, pairs.exp = (exp_ab + exp_ba) / 2, pairs.fold =
             (obs_ab + obs_ba) / (exp_ab + exp_ba). Under qi the counts and the fitted table are symmetric, so
             obs_ab = obs_ba and exp_ab = exp_ba up to rounding and the fold is also obs / exp of the row. For
             a == b: empty under qi; under nbr fold = obs / exp with no interval.

Calls (`make_calls`; rules of the earlier analysis)
  testable       both labels >= `min_share` (0.2%) of the region, the soft row supported, n_windows >=
                 `min_windows` (8), and a hard row for the same pair;
  clear          testable, the 95% interval excludes x1, |log2 fold| >= `min_log2` (0.5), hard row of the same sign;
  estimate only  a row exists but it is not testable;
  not estimated  no row, or the partner is below `min_share` of the region;
  replicated     clear in the same direction in >= ceil(`share` x T) of T >= `min_testable` testable regions, and
                 clear in the opposite direction in none (share 2/3, T >= 3). `needed` counts with the exact
                 fraction (`as_share`): 2/3 x 6 = 4, 2/3 x 9 = 6. The calls table stores the share as text that
                 reads back exactly ('2/3'); a decimal of three or more digits that is the rounding of a simple
                 fraction (0.667, 0.666667, as earlier tables stored 2/3) is read as that fraction;
  ring call      among the testable regions, the ring's interval excludes x1 (replication: the same count rule).
"""

from __future__ import annotations

import argparse
import importlib.util
import logging
import math
import sys
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas", "matplotlib")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]

if not _MISSING:
    import numpy as np
    import pandas as pd

log = logging.getLogger("cartoagent")

VERSION = "coloc.2"
OTHER = "other"
RADII = (7.0, 15.0, 30.0)
WINDOW_UM = 250.0
PIXEL_UM = 2.0
MIN_O, MIN_E, MIN_WINDOWS, MIN_POINTS = 20.0, 10.0, 3, 10
MIN_WINDOW_TOKENS = 20
MIN_WINDOW_AREA = 0.1          # fraction of the window area inside the region polygon
MIN_CI_WINDOWS = 8
N_BOOT, SEED = 1000, 1
DIGITS = 2                     # decimals of token coordinates when a token is given its window (as miniagent)
EXPECT = ("qi", "nbr")
SELF_NULLS = ("labelling", "csr")    # nulls of a label's pairs with itself (self_null); the module text has both
IPF_TOL, IPF_MAX_ITER = 1e-12, 20000   # as the earlier analysis's own check of the fit
QI_MIN_LABELS = 4             # fewer labels with mass in a window: the fit reproduces every count there
FFT_TOL = 1e-11                # soft counts below this x n_a x n_b are rounding noise of the transform: set to 0
BOOT_CHUNK = 4000              # pairs bootstrapped at a time (memory)

# calls
CALL_MIN_WINDOWS = 8
CALL_MIN_LOG2 = 0.5
CALL_MIN_SHARE = 0.002
CALL_SHARE = Fraction(2, 3)
SHARE_MAX_DENOMINATOR = 12     # a decimal close to p/q with q up to this is read as p/q ...
SHARE_MIN_DIGITS = 3           # ... when it has at least this many digits after the point (0.55 stays 55%)
CALL_MIN_TESTABLE = 3
STATUS = ("clear", "testable", "estimate only", "not estimated")

PAIR_COLS = ["roi", "a", "b", "radius", "band", "r_in", "r_out", "obs", "exp", "fold", "log2fold", "ci_lo", "ci_hi",
             "n_windows", "windows_used", "supported", "ci_reliable", "share_a", "share_b", "mode", "expect"]
WINDOW_COLS = ["roi", "window", "x0", "y0", "x1", "y1", "area_in_region", "radius", "band", "a", "b", "n_a", "n_b",
               "obs", "exp"]
CALL_COLS = ["focus", "partner", "roi", "radius", "fold", "log2fold", "ci_lo", "ci_hi", "n_windows", "supported",
             "share_focus", "share_partner", "hard_fold", "hard_log2fold", "ring", "ring_fold", "ring_ci_lo",
             "ring_ci_hi", "ring_n_windows", "status", "testable", "clear", "call", "ring_call", "reason",
             "min_testable", "replication_share"]
CONTACT_COLS = ["roi", "a", "b", "radius", "band", "r_in", "r_out", "obs", "row_total", "row_share", "exp", "fold",
                "log2fold", "ci_lo", "ci_hi", "n_windows", "windows_used", "supported", "ci_reliable", "share_a",
                "share_b", "mode", "expect"]
REPLICATION_COLS = ["focus", "partner", "radius", "n_rois_with_row", "n_testable", "n_clear_up", "n_clear_down",
                    "needed", "replicated", "direction", "verdict", "median_fold_testable", "min_fold_testable",
                    "max_fold_testable", "disk_text", "ring", "ring_n_up", "ring_n_down", "ring_replicated",
                    "ring_direction", "ring_median_fold", "ring_text", "per_roi"]


class ColocInputError(ValueError):
    """An option or input is unusable (the command layer turns it into exit 4)."""


CoexpInputError = ColocInputError      # the name before the rename, for a saved script that catches it


# ---------------------------------------------------------------------------------------------- options

def parse_radii(spec):
    """'7,15,30' or ['7', '15', '30'] or numbers -> sorted distinct floats."""
    items = spec if isinstance(spec, (list, tuple)) else [spec]
    out = []
    for it in items:
        for t in str(it).replace(" ", ",").split(","):
            if t.strip():
                try:
                    out.append(float(t))
                except ValueError:
                    raise ColocInputError(f"--radii: '{t}' is not a number (give e.g. 7,15,30)") from None
    return sorted(set(out))


def validate_options(radii=RADII, window_um=WINDOW_UM, pixel_um=PIXEL_UM, min_window_tokens=MIN_WINDOW_TOKENS,
                     min_window_area=MIN_WINDOW_AREA, n_boot=N_BOOT, expect="qi", soft=True):
    """Cheap option checks, made before any molecule is read."""
    radii = [float(r) for r in (radii or [])]
    if not radii or min(radii) <= 0 or not all(math.isfinite(r) for r in radii):
        raise ColocInputError("--radii must be positive numbers, e.g. 7,15,30")
    if not (pixel_um and float(pixel_um) > 0):
        raise ColocInputError(f"--pixel-um must be above 0, not {pixel_um}")
    if min(radii) <= float(pixel_um):
        raise ColocInputError(f"the smallest radius ({min(radii):g} um) must be larger than the pixel "
                              f"({float(pixel_um):g} um): a smaller disk holds no neighbouring pixel")
    if not (window_um and float(window_um) > 0):
        raise ColocInputError(f"--window-um must be above 0, not {window_um}")
    if float(window_um) < 2 * max(radii):
        raise ColocInputError(f"--window-um {float(window_um):g} is smaller than twice the largest radius "
                              f"({max(radii):g} um): most neighbourhoods would be cut by the window edge")
    if int(min_window_tokens) < 2:
        raise ColocInputError("--min-window-tokens must be at least 2")
    if not 0 <= float(min_window_area) <= 1:
        raise ColocInputError("--min-window-area is a fraction of the window area (0 to 1)")
    if int(n_boot) < 0:
        raise ColocInputError("--boot must be 0 or more")
    if expect not in EXPECT:
        raise ColocInputError(f"--expect must be one of {', '.join(EXPECT)}, not {expect!r}")
    if expect == "nbr" and soft:
        raise ColocInputError("--expect nbr is the earlier null for hard labels: add --hard, or use --expect qi")


def band_list(radii):
    """The disks (one per radius) and then the rings between consecutive radii:
    [{label, band, r_in, r_out}], label '15' for a disk and 'ring:15-30' for a ring."""
    radii = sorted({float(r) for r in radii})
    out = [{"label": f"{r:g}", "band": "disk", "r_in": 0.0, "r_out": r} for r in radii]
    out += [{"label": f"ring:{a:g}-{b:g}", "band": "ring", "r_in": a, "r_out": b} for a, b in zip(radii, radii[1:])]
    return out


def band_label(text):
    """A user's radius or ring ('15', '15.0', 'ring:15-30', '15-30') -> the label used in the tables."""
    s = str(text).strip()
    if s.startswith("ring:"):
        s = s[5:]
    try:
        if "-" in s:
            a, b = (float(v) for v in s.split("-", 1))
            return f"ring:{a:g}-{b:g}"
        return f"{float(s):g}"
    except ValueError:
        raise ColocInputError(f"'{text}' is not a radius (15) or a ring (15-30)") from None


# ---------------------------------------------------------------------------------------------- tokens

def layer_columns(df, layer):
    """(K columns, P columns) of a layer in a molecule table: <layer>_K1.. and <layer>_P1.."""
    kc = [c for c in (f"{layer}_K{i}" for i in range(1, 10)) if c in df.columns]
    pc = [c for c in (f"{layer}_P{i}" for i in range(1, 10)) if c in df.columns]
    if not kc or len(kc) != len(pc):
        raise ColocInputError(f"the molecule table has no label columns for layer '{layer}' "
                              f"({layer}_K1, {layer}_P1 ...)")
    return kc, pc


def parse_labels(spec):
    """'all' -> None; 'K,K' -> distinct non-negative integers in the order given."""
    if spec is None or str(spec).strip().lower() == "all":
        return None
    out = []
    for t in str(spec).split(","):
        t = t.strip()
        if not t:
            continue
        if not t.isdigit():
            raise ColocInputError(f"-k: '{t}' is not a label id (give 'all' or integers K,K)")
        out.append(int(t))
    if not out:
        raise ColocInputError("-k: give 'all' or a list of label ids K,K")
    return list(dict.fromkeys(out))


def pixel_mass(x, y, count, ks, ps, pixel_um=PIXEL_UM):
    """Label mass per pixel: DataFrame ix iy k m, one row per pixel and label. m = sum over the pixel's molecules of
    count x P over the label slots (entries with K < 0, or P not above 0, are skipped)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ks = np.asarray(ks).reshape(x.size, -1)
    ps = np.asarray(ps, dtype=float).reshape(x.size, -1)
    n, k = ks.shape
    cnt = np.ones(n) if count is None else np.asarray(count, dtype=float)
    empty = pd.DataFrame({"ix": np.zeros(0, np.int64), "iy": np.zeros(0, np.int64), "k": np.zeros(0, np.int64),
                          "m": np.zeros(0)})
    if n == 0:
        return empty
    ix = np.repeat(np.floor(x / pixel_um).astype(np.int64), k)
    iy = np.repeat(np.floor(y / pixel_um).astype(np.int64), k)
    kk = ks.ravel().astype(np.int64)
    mm = (ps * cnt[:, None]).ravel()
    ok = (kk >= 0) & (mm > 0) & np.isfinite(mm)
    if not ok.any():
        return empty
    g = pd.DataFrame({"ix": ix[ok], "iy": iy[ok], "k": kk[ok], "m": mm[ok]})
    return g.groupby(["ix", "iy", "k"], sort=False)["m"].sum().reset_index()


def make_tokens(x, y, count, ks, ps, labels=None, soft=True, pixel_um=PIXEL_UM):
    """Molecules -> (tokens, label names). tokens: DataFrame ix iy token mass, one row per pixel (hard) or per
    pixel and label (soft); label names: the listed ids as text, in the order given (all: ascending), then
    'other'. labels None = every label that occurs."""
    g = pixel_mass(x, y, count, ks, ps, pixel_um)
    listed = sorted(int(k) for k in g["k"].unique()) if labels is None else [int(k) for k in labels]
    names = [str(k) for k in listed] + [OTHER]
    if g.empty:
        return pd.DataFrame({"ix": g["ix"], "iy": g["iy"], "token": np.zeros(0, object), "mass": g["m"]}), names
    if not soft:
        # the pixel's top label: largest summed mass, ties to the lowest id (as miniagent factor_tokens)
        key = pd.MultiIndex.from_arrays([g["ix"].to_numpy(), g["iy"].to_numpy()]).factorize()[0]
        order = np.lexsort((g["k"].to_numpy(), -g["m"].to_numpy(), key))
        g = g.iloc[order]
        g = g[~pd.Series(key[order]).duplicated().to_numpy()].assign(m=1.0)
    tok = np.where(np.isin(g["k"].to_numpy(), listed), g["k"].astype(str).to_numpy(), OTHER).astype(object)
    out = pd.DataFrame({"ix": g["ix"].to_numpy(), "iy": g["iy"].to_numpy(), "token": tok, "mass": g["m"].to_numpy()})
    if soft:       # several unlisted labels of one pixel are one 'other' token
        out = out.groupby(["ix", "iy", "token"], sort=False)["mass"].sum().reset_index()
    return out, names


def tokens_from_molecules(df, layer, labels=None, soft=True, pixel_um=PIXEL_UM):
    """Molecule table (x y [count] <layer>_K1 <layer>_P1 ..) -> (tokens, label names, info)."""
    kc, pc = layer_columns(df, layer)
    cnt = df["count"].to_numpy() if "count" in df.columns else None
    tokens, names = make_tokens(df["x"].to_numpy(), df["y"].to_numpy(), cnt, df[kc].to_numpy(), df[pc].to_numpy(),
                                labels=labels, soft=soft, pixel_um=pixel_um)
    n_pix = int(len(tokens[["ix", "iy"]].drop_duplicates())) if len(tokens) else 0
    info = {"molecules": int(len(df)), "tokens": int(len(tokens)), "pixels": n_pix, "label_slots": len(kc),
            "pixel_um": float(pixel_um), "mode": "soft" if soft else "hard", "labels": len(names) - 1}
    return tokens, names, info


# ---------------------------------------------------------------------------------------------- counting

def _fast_len(n):
    """Smallest length >= n whose only prime factors are 2, 3 and 5 (fast transform sizes)."""
    n = int(n)
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n
        n += 1


def disk_kernel(radius, pixel_um, shape):
    """0/1 array of `shape` for a circular convolution: 1 at the pixel offsets (dx, dy) != (0, 0) whose centre
    distance is below `radius` (strict), offsets wrapped around the array edges."""
    r = int(math.ceil(radius / pixel_um))
    d = np.arange(-r, r + 1)
    inside = ((d[:, None] ** 2 + d[None, :] ** 2) * float(pixel_um) ** 2) < float(radius) ** 2
    inside[r, r] = False
    K = np.zeros(shape)
    dx, dy = np.nonzero(inside)
    K[(dx - r) % shape[0], (dy - r) % shape[1]] = 1.0
    return K


def grid_counts(ix, iy, li, mass, L, radii, pixel_um=PIXEL_UM, integer=False):
    """Pair counts of one window on its pixel grid.
    ix, iy: pixel indices of the tokens; li: label index (0..L-1); mass: token mass.
    Returns (O, n, S): O (R, L, L) with O[r, a, b] = sum over ordered pairs of different pixels p, q closer than
    radii[r] of m_a(p) m_b(q); n (L,) label mass; S (L, L) = sum over pixels of m_a m_b (pairs within one pixel).
    integer: the masses are whole numbers (hard labels), so the counts are rounded to whole numbers."""
    radii = [float(r) for r in radii]
    O = np.zeros((len(radii), L, L))
    n = np.zeros(L)
    S = np.zeros((L, L))
    if len(ix) == 0:
        return O, n, S
    ix, iy = np.asarray(ix, np.int64), np.asarray(iy, np.int64)
    present, lp = np.unique(np.asarray(li), return_inverse=True)
    x0, y0 = ix.min(), iy.min()
    H, W = int(ix.max() - x0 + 1), int(iy.max() - y0 + 1)
    M = np.zeros((len(present), H, W))
    np.add.at(M, (lp, ix - x0, iy - y0), np.asarray(mass, float))
    flat = M.reshape(len(present), -1)
    n[present] = flat.sum(1)
    S[np.ix_(present, present)] = flat @ flat.T
    pad = int(math.ceil(max(radii) / pixel_um))
    shape = (_fast_len(H + pad), _fast_len(W + pad))
    F = np.fft.rfft2(M, s=shape)
    scale = np.outer(n[present], n[present])
    for r_i, r in enumerate(radii):
        FK = np.fft.rfft2(disk_kernel(r, pixel_um, shape))
        C = np.fft.irfft2(F * FK[None], s=shape)[:, :H, :W].reshape(len(present), -1)
        o = flat @ C.T
        o = np.rint(o) if integer else np.where(o < FFT_TOL * scale, 0.0, o)
        O[r_i][np.ix_(present, present)] = np.maximum(o, 0.0)
    return O, n, S


def to_bands(O_disks, radii, scale=None, integer=False):
    """Disk counts (R, L, L), radii ascending -> band counts (R + R - 1, L, L) in the order of band_list: the disks,
    then the rings (disk r1 minus disk r0)."""
    if len(radii) < 2:
        return O_disks.copy()
    rings = O_disks[1:] - O_disks[:-1]
    if integer:
        rings = np.rint(rings)
    elif scale is not None:
        rings = np.where(rings < FFT_TOL * scale, 0.0, rings)
    return np.concatenate([O_disks, np.maximum(rings, 0.0)], 0)


def pixel_pairs(ix, iy, radii, pixel_um=PIXEL_UM):
    """Ordered pairs of different pixels closer than each radius among the pixels (ix, iy), each given once:
    array (R,). The same kernel and transform as grid_counts, on a 0/1 grid."""
    radii = [float(r) for r in radii]
    out = np.zeros(len(radii))
    ix, iy = np.asarray(ix, np.int64), np.asarray(iy, np.int64)
    if len(ix) < 2:
        return out
    x0, y0 = ix.min(), iy.min()
    H, W = int(ix.max() - x0 + 1), int(iy.max() - y0 + 1)
    M = np.zeros((H, W))
    M[ix - x0, iy - y0] = 1.0
    pad = int(math.ceil(max(radii) / pixel_um))
    shape = (_fast_len(H + pad), _fast_len(W + pad))
    F = np.fft.rfft2(M, s=shape)
    for r_i, r in enumerate(radii):
        C = np.fft.irfft2(F * np.fft.rfft2(disk_kernel(r, pixel_um, shape)), s=shape)[:H, :W]
        out[r_i] = max(float(np.rint((M * C).sum())), 0.0)
    return out


def window_pixels(w, window_um, pixel_um):
    """How many pixels have their centre in window index w along one axis (the rule window_stats assigns with)."""
    lo = int(math.floor(w * window_um / pixel_um)) - 2
    hi = int(math.ceil((w + 1) * window_um / pixel_um)) + 2
    c = np.round((np.arange(lo, hi + 1) + 0.5) * pixel_um, DIGITS)
    return int((np.floor(c / window_um) == w).sum())


# ---------------------------------------------------------------------------------------------- expected counts

def expected_self(n, S_diag, pairs, n_pixels):
    """Expected count of a label's pairs with itself when the label vectors are dealt at random over `n_pixels`
    pixels: E_aa = P x (n_a^2 - S_aa) / (n (n - 1)) (the module text derives it).
    n: (L,) label mass; S_diag: (L,) sum over pixels of m_a^2; pairs: (B,) ordered pairs of different pixels
    within each band among those pixels. Returns (B, L)."""
    n, S_diag, pairs = np.asarray(n, float), np.asarray(S_diag, float), np.asarray(pairs, float)
    if n_pixels < 2:
        return np.zeros((len(pairs), len(n)))
    return pairs[:, None] * np.maximum(n * n - S_diag, 0.0)[None, :] / (float(n_pixels) * (n_pixels - 1.0))


def expected_qi(O, n, S, tol=IPF_TOL, max_iter=IPF_MAX_ITER):
    """Quasi-independence expected counts of one window. O: (B, L, L) counts per band; n: (L,) label mass;
    S: (L, L) within-pixel products. Q_ab = n_a n_b - S_ab, Q_aa = 0; E_ab = u_a v_b Q_ab, with u and v fitted so
    that the row and column totals of the cross-label counts (a != b) are reproduced. Returns (E, converged per
    band). A label without cross-label counts gets E = 0 in its row and column."""
    O = np.asarray(O, float)
    n = np.asarray(n, float)
    B, L = O.shape[0], O.shape[-1]
    E = np.zeros_like(O)
    keep = np.flatnonzero(n > 0)
    if len(keep) < 2:
        return E, np.ones(B, bool)
    Q = np.outer(n[keep], n[keep]) - np.asarray(S, float)[np.ix_(keep, keep)]
    np.fill_diagonal(Q, 0.0)
    Q = np.maximum(Q, 0.0)
    Oc = O[:, keep][:, :, keep].copy()
    idx = np.arange(len(keep))
    Oc[:, idx, idx] = 0.0
    R, C = Oc.sum(2), Oc.sum(1)                       # (B, l)
    u, v = np.ones_like(R), np.ones_like(C)
    den = np.where(R > 0, R, 1.0)
    done = np.zeros(B, bool)
    for _ in range(int(max_iter)):
        qv = v @ Q.T
        u = np.divide(R, qv, out=np.zeros_like(R), where=qv > 0)
        qu = u @ Q
        v = np.divide(C, qu, out=np.zeros_like(C), where=qu > 0)
        err = np.max(np.abs(u * (v @ Q.T) - R) / den, axis=1)
        done = err < tol
        if done.all():
            break
    E[np.ix_(np.arange(B), keep, keep)] = u[:, :, None] * v[:, None, :] * Q[None]
    return E, done


def expected_nbr(O, n):
    """The neighbourhood-ratio expected counts of miniagent coexp.1 (one class of labels; hard tokens):
    E_ab = T_a (n_b - [a = b]) / (N - 1), T_a = sum over c of O_ac. O: (..., L, L), self pairs already removed."""
    O = np.asarray(O, float)
    n = np.asarray(n, float)
    L = O.shape[-1]
    nb = np.maximum(n[..., None, :] - np.eye(L), 0.0)
    T = O.sum(-1)
    D = n.sum(-1)[..., None] - 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        E = T[..., :, None] * nb / D[..., :, None]
    return np.where(D[..., :, None] > 0, E, 0.0)


# ---------------------------------------------------------------------------------------------- windows

def window_stats(tokens, labels, radii=RADII, window_um=WINDOW_UM, pixel_um=PIXEL_UM, expect="qi", area_fn=None,
                 min_window_tokens=MIN_WINDOW_TOKENS, min_window_area=MIN_WINDOW_AREA, self_null=None):
    """Counts and expected counts per window. tokens: DataFrame ix iy token mass; labels: the full label list
    (tokens with other labels are dropped). Returns a dict:
      bands      band_list(radii)
      windows    [{id, wx, wy, x0, y0, x1, y1, area, tokens, used}] for every window that holds tokens, sorted by
                 (wx, wy) as miniagent sorts them (the bootstrap draws follow this order)
      n_all      (windows, L) label mass per window;  n, O, E: the used windows only, O and E (W, bands, L, L)
      converged  share of qi fits that reached the tolerance
      too_few_labels  used windows where fewer than QI_MIN_LABELS labels have mass (qi: E = 0 there)
      E_self     with self_null ('labelling' or 'csr'): (W, bands, L) expected counts of each label's pairs with
                 itself in the used windows (expected_self); else None
    """
    radii = sorted({float(r) for r in radii})
    L = len(labels)
    lab_idx = {lab: i for i, lab in enumerate(labels)}
    tok = tokens[tokens["token"].isin(list(lab_idx))]
    if len(tok) < len(tokens):
        log.info("coloc: %d tokens with labels outside the list were dropped", len(tokens) - len(tok))
    if tok.empty:
        raise ColocInputError("no tokens: none of the listed labels occurs in the region")
    ix, iy = tok["ix"].to_numpy(np.int64), tok["iy"].to_numpy(np.int64)
    li = tok["token"].map(lab_idx).to_numpy(np.int64)
    mass = tok["mass"].to_numpy(float)
    integer = bool(np.all(mass == np.rint(mass)))
    cx = np.round((ix + 0.5) * pixel_um, DIGITS)
    cy = np.round((iy + 0.5) * pixel_um, DIGITS)
    wx = np.floor(cx / window_um).astype(np.int64)
    wy = np.floor(cy / window_um).astype(np.int64)
    uniq, wi = np.unique(np.stack([wx, wy], 1), axis=0, return_inverse=True)
    wi = np.asarray(wi).reshape(-1)
    W_all = len(uniq)
    n_all = np.zeros((W_all, L))
    np.add.at(n_all, (wi, li), mass)
    n_tok = np.bincount(wi, minlength=W_all)
    windows = []
    for i, (a, b) in enumerate(uniq):
        box = (float(a * window_um), float(b * window_um), float((a + 1) * window_um), float((b + 1) * window_um))
        area = float(area_fn(*box)) if area_fn else None
        big = area is None or area >= min_window_area * window_um ** 2
        windows.append({"id": f"w{int(a)}_{int(b)}", "wx": int(a), "wy": int(b), "x0": box[0], "y0": box[1],
                        "x1": box[2], "y1": box[3], "area": area, "tokens": int(n_tok[i]),
                        "enough_tokens": bool(n_tok[i] >= min_window_tokens), "enough_area": bool(big),
                        "used": bool(n_tok[i] >= min_window_tokens and big)})
    used = np.array([w["used"] for w in windows], bool)
    if not used.any():
        raise ColocInputError(f"no window of {window_um:g} um has at least {min_window_tokens} tokens "
                              f"(--min-window-tokens) and {min_window_area:g} of its area inside the region "
                              "(--min-window-area): the region is too small or too empty for this window size")
    bands = band_list(radii)
    order = np.argsort(wi, kind="stable")
    bounds = np.searchsorted(wi[order], np.arange(W_all + 1))
    O = np.zeros((int(used.sum()), len(bands), L, L))
    E = np.zeros_like(O)
    E_self = np.zeros((O.shape[0], len(bands), L)) if self_null else None
    full = {}                          # csr: pixel pairs of a whole window, by its size in pixels
    n_conv = n_fit = n_few = 0
    for j, w in enumerate(np.flatnonzero(used)):
        sel = order[bounds[w]:bounds[w + 1]]
        Od, nw, S = grid_counts(ix[sel], iy[sel], li[sel], mass[sel], L, radii, pixel_um, integer=integer)
        O[j] = to_bands(Od, radii, scale=np.outer(nw, nw), integer=integer)
        if self_null == "labelling":   # the occupied pixels of the window: those with any token
            pix = np.unique(np.stack([ix[sel], iy[sel]], 1), axis=0)
            Pd = pixel_pairs(pix[:, 0], pix[:, 1], radii, pixel_um)
            E_self[j] = expected_self(nw, np.diag(S), to_bands(Pd[:, None, None], radii, integer=True)[:, 0, 0],
                                      len(pix))
        elif self_null == "csr":       # every pixel of the window
            size = (window_pixels(windows[w]["wx"], window_um, pixel_um),
                    window_pixels(windows[w]["wy"], window_um, pixel_um))
            if size not in full:
                gx, gy = np.meshgrid(np.arange(size[0]), np.arange(size[1]), indexing="ij")
                Pd = pixel_pairs(gx.ravel(), gy.ravel(), radii, pixel_um)
                full[size] = to_bands(Pd[:, None, None], radii, integer=True)[:, 0, 0]
            E_self[j] = expected_self(nw, np.diag(S), full[size], size[0] * size[1])
        if expect == "qi" and int((nw > 0).sum()) < QI_MIN_LABELS:
            n_few += 1                 # the fit would give E = O: the window says nothing, so it is left out
        elif expect == "qi":
            E[j], conv = expected_qi(O[j], nw, S)
            n_conv += int(conv.sum())
            n_fit += len(conv)
        else:
            E[j] = expected_nbr(O[j], nw)
    return {"bands": bands, "windows": windows, "n_all": n_all, "n": n_all[used], "O": O, "E": E,
            "integer": integer, "converged": (n_conv / n_fit) if n_fit else None, "too_few_labels": n_few,
            "E_self": E_self}


# ---------------------------------------------------------------------------------------------- pooling

def boot_multipliers(W, n_boot=N_BOOT, seed=SEED):
    """(n_boot, W) window multiplicities of a with-replacement bootstrap; the same for a seed (as miniagent)."""
    rng = np.random.default_rng(seed)
    if W == 0 or n_boot <= 0:
        return np.zeros((0, W))
    return np.stack([np.bincount(rng.integers(0, W, W), minlength=W) for _ in range(n_boot)]).astype(float)


def _ratio(O, E):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(E > 0, O / E, np.nan)


def _log2(v):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log2(v)


def _pct(a, q):
    """nanpercentile over axis 0 without all-nan warnings (as miniagent)."""
    out = np.full(a.shape[1:], np.nan)
    if a.shape[0] == 0:
        return out
    ok = np.isfinite(a) | np.isinf(a)
    has = ok.any(0)
    if has.any():
        aa = np.where(ok, a, np.nan)
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            out = np.nanpercentile(aa, q, axis=0)
        out = np.where(has, out, np.nan)
    return out


def pool_pairs(O, E, n, ia, ib, min_points=MIN_POINTS, n_boot=N_BOOT, seed=SEED, mult=None):
    """Pool the windows for the label pairs (ia[i], ib[i]), both directions summed, and bootstrap over windows.
    O, E: (W, B, L, L); n: (W, L). Returns a dict of (B, P) arrays: O_sym, E_sym (sums of both directions), fold,
    ci_lo, ci_hi (fold scale), n_windows, O_ab, E_ab (direction a -> b). A window where E_ab = 0 does not add its
    O_ab (the pair cannot be judged there)."""
    O, E, n = np.asarray(O, float), np.asarray(E, float), np.asarray(n, float)
    ia, ib = np.asarray(ia, np.int64), np.asarray(ib, np.int64)
    W = O.shape[0]
    if mult is None:
        mult = boot_multipliers(W, n_boot, seed)
    Oab, Oba = O[:, :, ia, ib], O[:, :, ib, ia]            # (W, B, P)
    Eab, Eba = E[:, :, ia, ib], E[:, :, ib, ia]
    Oab, Oba = np.where(Eab > 0, Oab, 0.0), np.where(Eba > 0, Oba, 0.0)
    ok = ((n[:, ia] >= min_points) & (n[:, ib] >= min_points))[:, None, :] & (Eab > 0)
    Osym, Esym = Oab.sum(0) + Oba.sum(0), Eab.sum(0) + Eba.sum(0)
    shp = Osym.shape
    lo, hi = np.full(shp, np.nan), np.full(shp, np.nan)
    if mult.shape[0]:
        flat = [a.reshape(W, -1) for a in (Oab, Oba, Eab, Eba)]
        lo_f, hi_f = lo.reshape(-1), hi.reshape(-1)
        for s in range(0, flat[0].shape[1], BOOT_CHUNK):
            cols = slice(s, s + BOOT_CHUNK)
            ob = mult @ flat[0][:, cols] + mult @ flat[1][:, cols]
            eb = mult @ flat[2][:, cols] + mult @ flat[3][:, cols]
            rb = _ratio(ob, eb)
            lo_f[cols], hi_f[cols] = _pct(rb, 2.5), _pct(rb, 97.5)
    return {"O_sym": Osym, "E_sym": Esym, "fold": _ratio(Osym, Esym), "ci_lo": lo, "ci_hi": hi,
            "n_windows": ok.sum(0), "O_ab": Oab.sum(0), "E_ab": Eab.sum(0), "O_ba": Oba.sum(0), "E_ba": Eba.sum(0),
            "n_boot": int(mult.shape[0])}


# ---------------------------------------------------------------------------------------------- one region

def label_key(lab):
    """Sort key of a label name: ids by number, then 'other' and any other text."""
    s = str(lab)
    return (0, int(s), "") if s.isdigit() else (1, 0, s)


def contacts_table(roi, labels, bands, O, E, n, keep, share, pooled, ia, ib, sup, ci_ok, expect="qi", mode="soft",
                   min_points=MIN_POINTS, min_o=MIN_O, min_e=MIN_E, min_windows=MIN_WINDOWS,
                   min_ci_windows=MIN_CI_WINDOWS, own=None):
    """The directed label x label table of one region (CONTACT_COLS; the module text says what each column is).
    O, E: (W, B, L, L) of the windows used; n: (W, L); keep: the indices of the reported labels; pooled: the result
    of pool_pairs for the pairs (ia, ib), with sup and ci_ok (B, P) as the pairs table has them.
    own: the self rows of the run, {null, pooled, sup, ci_ok} for the labels `keep` in that order (region_tables);
    they fill exp, fold, the interval, n_windows and the support of a == b, and the table gets the column `null`."""
    W, B, L = O.shape[0], O.shape[1], O.shape[-1]
    if not len(keep):
        return pd.DataFrame(columns=CONTACT_COLS)
    eye = np.eye(L, dtype=bool)
    fitted = E.reshape(W, B, -1).sum(-1) > 0                         # (W, B): the null was fitted in this window
    gate = E > 0
    if expect == "qi":                # no expected count for a label's own pairs: the windows where the fit was made
        gate = np.where(eye[None, None], fitted[:, :, None, None], gate)
    obs = np.where(gate, O, 0.0).sum(0)                              # (B, L, L), direction a -> b
    exp = np.where(gate, E, 0.0).sum(0)
    total = obs.sum(-1)                                              # (B, L): every label b, reported or not
    enough = n >= min_points                                         # (W, L)
    nan = np.full((B, L, L), np.nan)
    fold, lo, hi, nw, sp, rel = (nan.copy() for _ in range(6))
    if len(ia):
        for m, v in ((fold, pooled["fold"]), (lo, pooled["ci_lo"]), (hi, pooled["ci_hi"]),
                     (nw, pooled["n_windows"]), (sp, sup), (rel, ci_ok)):
            m[:, ia, ib] = v
            m[:, ib, ia] = v
    d = np.arange(L)
    nw[:, d, d] = (enough[:, None, :] & gate[:, :, d, d]).sum(0)
    if expect == "qi":
        exp[:, d, d] = np.nan
    else:                             # nbr: a label's own pairs have an expected count, and so a fold (no interval)
        fold[:, d, d] = _ratio(obs[:, d, d], exp[:, d, d])
        sp[:, d, d] = (obs[:, d, d] >= min_o) & (exp[:, d, d] >= min_e) & (nw[:, d, d] >= min_windows)
        rel[:, d, d] = nw[:, d, d] >= min_ci_windows
    keep = np.asarray(keep, np.int64)
    if own is not None:
        ps = own["pooled"]
        for m, v in ((exp, ps["E_ab"]), (fold, ps["fold"]), (lo, ps["ci_lo"]), (hi, ps["ci_hi"]),
                     (nw, ps["n_windows"]), (sp, own["sup"]), (rel, own["ci_ok"])):
            m[:, keep, keep] = v
    ra, rb = np.repeat(keep, len(keep)), np.tile(keep, len(keep))
    rows = []
    for bi, band in enumerate(bands):
        tot = total[bi, ra]
        rows.append(pd.DataFrame({
            "roi": str(roi), "a": [labels[i] for i in ra], "b": [labels[i] for i in rb], "radius": band["label"],
            "band": band["band"], "r_in": band["r_in"], "r_out": band["r_out"], "obs": obs[bi, ra, rb],
            "row_total": tot, "row_share": np.divide(obs[bi, ra, rb], tot, out=np.full(len(ra), np.nan),
                                                     where=tot > 0),
            "exp": exp[bi, ra, rb], "fold": fold[bi, ra, rb], "log2fold": _log2(fold[bi, ra, rb]),
            "ci_lo": lo[bi, ra, rb], "ci_hi": hi[bi, ra, rb], "n_windows": nw[bi, ra, rb].astype(int),
            "windows_used": W, "supported": sp[bi, ra, rb], "ci_reliable": rel[bi, ra, rb], "share_a": share[ra],
            "share_b": share[rb], "mode": mode, "expect": expect}))
        if own is not None:
            rows[-1]["null"] = np.where(ra == rb, own["null"], expect)
    return pd.concat(rows, ignore_index=True)[CONTACT_COLS + (["null"] if own is not None else [])]


def run_region(tokens, labels, roi="all", **kw):
    """The result block of one region: (pairs DataFrame, windows DataFrame or None, info dict).
    pairs: one row per unordered pair of different labels and per disk or ring (PAIR_COLS); a < b in label order.
    Labels below `report_min_share` of the region's mass are left out of the tables (they stay in the null).
    With self_null also one row per label with a == b, after the other rows, and the column `null`.
    Options: those of region_tables."""
    return region_tables(tokens, labels, roi=roi, **kw)[:3]


def region_tables(tokens, labels, roi="all", radii=RADII, window_um=WINDOW_UM, pixel_um=PIXEL_UM, expect="qi",
                  area_fn=None, soft=True, n_boot=N_BOOT, seed=SEED, min_o=MIN_O, min_e=MIN_E,
                  min_windows=MIN_WINDOWS, min_points=MIN_POINTS, min_window_tokens=MIN_WINDOW_TOKENS,
                  min_window_area=MIN_WINDOW_AREA, min_ci_windows=MIN_CI_WINDOWS, report_min_share=0.0,
                  windows_table=False, contacts=False, self_null=None):
    """run_region and, with contacts, the directed table: (pairs, windows or None, info, contacts or None).
    contacts: one row per ordered pair of reported labels, a label with itself included (contacts_table).
    self_null: None, or the null of a label's pairs with itself ('labelling' or 'csr'; the module text): the pairs
    table then has one more row per reported label (a == b) after the cross-label rows, and both tables the column
    `null`. The cross-label rows are the same with and without it."""
    if self_null is not None and self_null not in SELF_NULLS:
        raise ColocInputError(f"the null of self pairs must be one of {', '.join(SELF_NULLS)}, not {self_null!r}")
    if self_null and expect != "qi":
        raise ColocInputError("self pairs (--self) go with --expect qi: the nbr null already gives a label's pairs "
                              "with itself an expected count of its own")
    ws = window_stats(tokens, labels, radii, window_um, pixel_um, expect, area_fn, min_window_tokens,
                      min_window_area, self_null=self_null)
    bands, n, O, E = ws["bands"], ws["n"], ws["O"], ws["E"]
    L, W = len(labels), O.shape[0]
    total = ws["n_all"].sum()
    share = ws["n_all"].sum(0) / total if total > 0 else np.zeros(L)
    nsum = n.sum(0)
    if expect == "qi" and int((nsum > 0).sum()) < 4:
        raise ColocInputError(
            f"the null needs at least four labels with molecules in the region ('other' counts as one), and there "
            f"are {int((nsum > 0).sum())}: with three or fewer it reproduces every count, so every fold would be "
            "x1. Use -k all, or list at least three labels")
    keep = [i for i in range(L) if nsum[i] > 0 and share[i] >= report_min_share]
    ia = np.array([a for u, a in enumerate(keep) for b in keep[u + 1:]], np.int64)
    ib = np.array([b for u, a in enumerate(keep) for b in keep[u + 1:]], np.int64)
    mode = "soft" if soft else "hard"
    info = {"roi": str(roi), "windows": len(ws["windows"]), "windows_used": W,
            "windows_too_few_tokens": int(sum(not w["enough_tokens"] for w in ws["windows"])),
            "windows_outside_region": int(sum(w["enough_tokens"] and not w["enough_area"] for w in ws["windows"])),
            "window_ids": [w["id"] for w in ws["windows"] if w["used"]],
            "ci_reliable": bool(W >= min_ci_windows), "labels_reported": len(keep),
            "labels_with_mass": int((ws["n_all"].sum(0) > 0).sum()), "total_mass": float(total),
            "qi_fits_converged": ws["converged"], "windows_too_few_labels": ws["too_few_labels"],
            "shares": {labels[i]: float(share[i]) for i in keep}}
    rows = []
    P = sup = ci_ok = None
    if len(ia):
        P = pool_pairs(O, E, n, ia, ib, min_points=min_points, n_boot=n_boot, seed=seed)
        obs, exp = P["O_sym"] / 2.0, P["E_sym"] / 2.0
        sup = (obs >= min_o) & (exp >= min_e) & (P["n_windows"] >= min_windows)
        ci_ok = P["n_windows"] >= min_ci_windows
        l2 = _log2(P["fold"])
        for bi, band in enumerate(bands):
            rows.append(pd.DataFrame({
                "roi": str(roi), "a": [labels[i] for i in ia], "b": [labels[i] for i in ib],
                "radius": band["label"], "band": band["band"], "r_in": band["r_in"], "r_out": band["r_out"],
                "obs": obs[bi], "exp": exp[bi], "fold": P["fold"][bi], "log2fold": l2[bi], "ci_lo": P["ci_lo"][bi],
                "ci_hi": P["ci_hi"][bi], "n_windows": P["n_windows"][bi].astype(int), "windows_used": W,
                "supported": sup[bi].astype(int), "ci_reliable": ci_ok[bi].astype(int),
                "share_a": share[ia], "share_b": share[ib], "mode": mode, "expect": expect}))
    own = None
    pair_cols = PAIR_COLS
    if self_null:
        pair_cols = PAIR_COLS + ["null"]
        info["self_null"] = self_null
        for r in rows:
            r["null"] = expect
    if self_null and len(keep):
        kk = np.asarray(keep, np.int64)
        fitted = E.reshape(W, len(bands), -1).sum(-1) > 0         # the windows where the cross-label null was fitted
        Es = np.zeros_like(E)
        Es[:, :, kk, kk] = np.where(fitted[:, :, None], ws["E_self"][:, :, kk], 0.0)
        # the same pooling and the same bootstrap draws as the cross-label rows (boot_multipliers of this seed)
        PS = pool_pairs(O, Es, n, kk, kk, min_points=min_points, n_boot=n_boot, seed=seed)
        obs_s, exp_s = PS["O_sym"] / 2.0, PS["E_sym"] / 2.0       # O_aa and E_aa: ordered pairs of pixels
        sup_s = (obs_s >= min_o) & (exp_s >= min_e) & (PS["n_windows"] >= min_windows)
        ci_s = PS["n_windows"] >= min_ci_windows
        l2s = _log2(PS["fold"])
        own = {"null": self_null, "pooled": PS, "sup": sup_s, "ci_ok": ci_s}
        for bi, band in enumerate(bands):
            rows.append(pd.DataFrame({
                "roi": str(roi), "a": [labels[i] for i in kk], "b": [labels[i] for i in kk],
                "radius": band["label"], "band": band["band"], "r_in": band["r_in"], "r_out": band["r_out"],
                "obs": obs_s[bi], "exp": exp_s[bi], "fold": PS["fold"][bi], "log2fold": l2s[bi],
                "ci_lo": PS["ci_lo"][bi], "ci_hi": PS["ci_hi"][bi], "n_windows": PS["n_windows"][bi].astype(int),
                "windows_used": W, "supported": sup_s[bi].astype(int), "ci_reliable": ci_s[bi].astype(int),
                "share_a": share[kk], "share_b": share[kk], "mode": mode, "expect": expect, "null": self_null}))
    pairs = pd.concat(rows, ignore_index=True)[pair_cols] if rows else pd.DataFrame(columns=pair_cols)
    wtab = None
    if windows_table:
        parts = []
        used = [w for w in ws["windows"] if w["used"]]
        for wi_, w in enumerate(used):
            for bi, band in enumerate(bands):
                if not len(ia):
                    continue
                both = (n[wi_, ia] > 0) & (n[wi_, ib] > 0)
                if not both.any():
                    continue
                a_, b_ = ia[both], ib[both]
                parts.append(pd.DataFrame({
                    "roi": str(roi), "window": w["id"], "x0": w["x0"], "y0": w["y0"], "x1": w["x1"], "y1": w["y1"],
                    "area_in_region": w["area"], "radius": band["label"], "band": band["band"],
                    "a": [labels[i] for i in a_], "b": [labels[i] for i in b_], "n_a": n[wi_, a_], "n_b": n[wi_, b_],
                    "obs": (O[wi_, bi, a_, b_] + O[wi_, bi, b_, a_]) / 2.0,
                    "exp": (E[wi_, bi, a_, b_] + E[wi_, bi, b_, a_]) / 2.0}))
        wtab = pd.concat(parts, ignore_index=True)[WINDOW_COLS] if parts else pd.DataFrame(columns=WINDOW_COLS)
    ctab = None
    if contacts:
        ctab = contacts_table(roi, labels, bands, O, E, n, keep, share, P, ia, ib, sup, ci_ok, expect=expect,
                              mode=mode, min_points=min_points, min_o=min_o, min_e=min_e, min_windows=min_windows,
                              min_ci_windows=min_ci_windows, own=own)
    return pairs, wtab, info, ctab


# ---------------------------------------------------------------------------------------------- calls

def read_pairs(paths):
    """One or several OUT.pairs.tsv (a path, a comma list or a list) -> one table, labels as text."""
    if isinstance(paths, (str, bytes)) or hasattr(paths, "__fspath__"):
        paths = [p for p in str(paths).split(",") if p.strip()]
    frames = []
    for p in paths:
        t = pd.read_csv(p, sep="\t", dtype={"a": str, "b": str, "roi": str, "radius": str})
        miss = [c for c in ("roi", "a", "b", "radius", "fold", "ci_lo", "ci_hi", "n_windows") if c not in t.columns]
        if miss:
            raise ColocInputError(f"{p}: not a pairs table of a coloc run (no column {', '.join(miss)})")
        t["radius"] = [band_label(v) for v in t["radius"]]
        frames.append(t)
    if not frames:
        raise ColocInputError("no pairs table given")
    return pd.concat(frames, ignore_index=True)


def _pair_index(t, focus):
    """Rows of a pairs table that involve `focus`, indexed by (roi, radius, partner)."""
    focus = str(focus)
    s = t[(t["a"] == focus) | (t["b"] == focus)].copy()
    first = s["a"] == focus
    s["partner"] = np.where(first, s["b"], s["a"])
    if "share_a" in s.columns:
        s["share_focus"] = np.where(first, s["share_a"], s["share_b"])
        s["share_partner"] = np.where(first, s["share_b"], s["share_a"])
    s = s.drop_duplicates(["roi", "radius", "partner"])
    return s.set_index(["roi", "radius", "partner"])


def count_text(up, dn, T):
    """'9/9 ↑', '5/7 ↓', '2↑1↓/8' or '0/4': regions with a call / testable regions."""
    if up and dn:
        return f"{up}↑{dn}↓/{T}"
    if up:
        return f"{up}/{T} ↑"
    if dn:
        return f"{dn}/{T} ↓"
    return f"0/{T}"


def as_share(value):
    """A replication share as an exact Fraction. Takes a fraction ('2/3', also '4/6'), a decimal ('0.75') or a
    number. A decimal with at least SHARE_MIN_DIGITS digits after the point that is the rounding of a simple
    fraction p/q (q up to SHARE_MAX_DENOMINATOR) to the digits it has is read as p/q: '0.667' and '0.666667' (as
    calls tables of the earlier version stored 2/3) are 2/3. Anything else is kept as typed: '0.666666' is not the
    rounding of 2/3, '0.3' is 3/10, and a two-digit share is a percentage ('0.55' is 55%, not 6/11; '0.67' is 67%).
    Raises ColocInputError."""
    if isinstance(value, Fraction):
        return value
    text = str(value).strip() if value is not None and not isinstance(value, bool) else ""
    if isinstance(value, float):
        text = repr(float(value))       # the shortest text that gives this number: 0.666667, 0.6666666666666666
    try:
        if "/" in text:
            num, _, den = text.partition("/")
            return Fraction(Fraction(num.strip()), Fraction(den.strip()))
        dec = Decimal(text)
        exact = Fraction(dec)
    except (ValueError, ZeroDivisionError, InvalidOperation, TypeError, OverflowError):
        raise ColocInputError(f"'{value}' is not a share: give a fraction (2/3) or a number (0.75)") from None
    if not dec.is_finite():
        raise ColocInputError(f"'{value}' is not a share: give a fraction (2/3) or a number (0.75)")
    if exact.denominator <= SHARE_MAX_DENOMINATOR or -dec.as_tuple().exponent < SHARE_MIN_DIGITS:
        return exact
    # half of the last digit given (at least 1e-12, for a number such as 2 / 3 computed in floating point)
    half_unit = max(Fraction(1, 2) * Fraction(10) ** dec.as_tuple().exponent, Fraction(1, 10 ** 12))
    for q in range(2, SHARE_MAX_DENOMINATOR + 1):
        near = Fraction(round(exact * q), q)
        if abs(near - exact) <= half_unit:
            return near
    return exact


def share_text(share):
    """The text a calls table and a Record store for a share, read back exactly by as_share: '2/3', '0.75', '1'
    (a decimal when the fraction has one, else p/q)."""
    f = as_share(share)
    d = f.denominator
    while d % 2 == 0:
        d //= 2
    while d % 5 == 0:
        d //= 5
    if d != 1:
        return f"{f.numerator}/{f.denominator}"
    text = format(Decimal(f.numerator) / Decimal(f.denominator), "f")
    return text.rstrip("0").rstrip(".") if "." in text else text


def needed(T, share=CALL_SHARE):
    """Regions that must agree among T testable ones: ceil(share x T), with the share as an exact fraction
    (as_share), so 2/3 x 6 is 4 and 2/3 x 9 is 6 whether the share was given as 2/3, 0.667 or 0.666667. The one
    rule `coloc calls` and `plot coloc` both count with."""
    return int(math.ceil(as_share(share) * T)) if T else 0


def is_replicated(up, dn, T, share=CALL_SHARE, min_testable=CALL_MIN_TESTABLE):
    need = needed(T, share)
    return bool(T >= min_testable and ((up >= need and dn == 0) or (dn >= need and up == 0)))


def _log2_of(fold):
    if fold is None or (isinstance(fold, float) and math.isnan(fold)):
        return float("nan")
    return float("-inf") if fold <= 0 else math.log2(fold)


def make_calls(soft, hard, focus, radius, ring=None, min_windows=CALL_MIN_WINDOWS, min_log2=CALL_MIN_LOG2,
               min_share=CALL_MIN_SHARE, share=CALL_SHARE, min_testable=CALL_MIN_TESTABLE, rois=None):
    """Calls of one focus label against every partner, per region, and their replication over regions.
    soft, hard: pairs tables (read_pairs) of the soft and the hard-label run; hard may be None.
    radius: the disk ('15'); ring: the ring ('15-30') or None. Returns (calls, replication) DataFrames."""
    focus, radius = str(focus), band_label(radius)
    ring = band_label(ring) if ring else None
    # a label's pairs with itself (`coloc --self`) are on another scale and get no call
    soft = soft[soft["a"].astype(str) != soft["b"].astype(str)]
    if hard is not None:
        hard = hard[hard["a"].astype(str) != hard["b"].astype(str)]
    S = _pair_index(soft, focus)
    H = _pair_index(hard, focus) if hard is not None and len(hard) else None
    if S.empty:
        raise ColocInputError(f"label {focus} is in no row of the soft pairs table: it was not listed in -k, or it "
                              "is below --report-min-share in every region")
    have = set(S.index.get_level_values("radius"))
    for what, lab in (("--radius", radius), ("--ring", ring)):
        if lab and lab not in have:
            raise ColocInputError(f"{what} {lab}: the pairs table has {', '.join(sorted(have))}")
    roi_order = list(dict.fromkeys(soft["roi"].astype(str))) if rois is None else [str(r) for r in rois]
    disk = S[S.index.get_level_values("radius") == radius]
    partners = sorted(set(disk.index.get_level_values("partner")), key=label_key)
    rows = []

    def get(T, roi, rad, p):
        k = (roi, rad, p)
        return T.loc[k] if T is not None and k in T.index else None

    for p in partners:
        for roi in roi_order:
            r = get(S, roi, radius, p)
            rec = dict.fromkeys(CALL_COLS)
            rec.update(focus=focus, partner=p, roi=roi, radius=radius, ring=ring, min_testable=int(min_testable),
                       replication_share=share_text(share), testable=False, clear=False, ring_call="")
            if r is None or pd.isna(r["fold"]):
                rec.update(status="not estimated", call="absent", reason="no_row")
                rows.append(rec)
                continue
            fold, lo, hi = float(r["fold"]), float(r["ci_lo"]), float(r["ci_hi"])
            l2 = _log2_of(fold)
            sup = bool(int(r["supported"])) if "supported" in r.index and pd.notna(r["supported"]) else True
            sf = float(r["share_focus"]) if "share_focus" in r.index else float("nan")
            sp = float(r["share_partner"]) if "share_partner" in r.index else float("nan")
            rec.update(fold=fold, log2fold=l2, ci_lo=lo, ci_hi=hi, n_windows=int(r["n_windows"]), supported=int(sup),
                       share_focus=sf, share_partner=sp)
            h = get(H, roi, radius, p)      # a hard row without a fold is still a hard row (its sign never agrees)
            if h is not None:
                rec.update(hard_fold=float(h["fold"]), hard_log2fold=_log2_of(float(h["fold"])))
            if ring:
                g = get(S, roi, ring, p)
                if g is not None:
                    rec.update(ring_fold=float(g["fold"]), ring_ci_lo=float(g["ci_lo"]),
                               ring_ci_hi=float(g["ci_hi"]), ring_n_windows=int(g["n_windows"]))
            if sp < min_share:          # the partner is too rare in this region: no estimate is shown
                rec.update(status="not estimated", call="absent", reason=f"partner_rare(<{min_share:g})")
                rows.append(rec)
                continue
            reason = []
            if sf < min_share:
                reason.append(f"focus_rare(<{min_share:g})")
            if not sup:
                reason.append("unsupported")
            if int(r["n_windows"]) < min_windows:
                reason.append(f"few_windows({int(r['n_windows'])})")
            if h is None:
                reason.append("no_hard_row")
            testable = not reason
            sign = 1 if l2 > 0 else -1
            ci_ok = (lo > 1) if sign > 0 else (hi < 1)
            fold_ok = abs(l2) >= min_log2
            hard_ok = h is not None and bool(np.sign(rec["hard_log2fold"]) == sign)
            clear = bool(testable and ci_ok and fold_ok and hard_ok)
            if testable and not clear:
                reason += [t for ok_, t in ((ci_ok, "ci_includes_1"), (fold_ok, f"|log2|<{min_log2:g}"),
                                            (hard_ok, "hard_sign_differs")) if not ok_]
            call = ("up" if sign > 0 else "down") if clear else ("ns" if testable else "untestable")
            ring_call = ""
            if testable and ring and rec["ring_ci_lo"] is not None:
                ring_call = "up" if rec["ring_ci_lo"] > 1 else "down" if rec["ring_ci_hi"] < 1 else "ns"
            rec.update(testable=testable, clear=clear, call=call, ring_call=ring_call, reason=";".join(reason),
                       status="clear" if clear else "testable" if testable else "estimate only")
            rows.append(rec)
    calls = pd.DataFrame(rows, columns=CALL_COLS)
    return calls, replication(calls, share=share, min_testable=min_testable)


def table_share(calls):
    """The replication share a calls table carries (exact: '2/3', or 0.666667 as earlier tables stored it), or the
    default 2/3."""
    if "replication_share" in calls.columns and calls["replication_share"].notna().any():
        return as_share(calls["replication_share"].dropna().iloc[0])
    return CALL_SHARE


def replication(calls, share=None, min_testable=None, rois=None):
    """Replication over regions of a calls table (one row per focus and partner). share / min_testable default to
    the values the calls table carries. rois: count only these regions."""
    if share is None:
        share = table_share(calls)
    if min_testable is None:
        min_testable = int(calls["min_testable"].dropna().iloc[0]) if "min_testable" in calls.columns and \
            calls["min_testable"].notna().any() else CALL_MIN_TESTABLE
    c = calls if rois is None else calls[calls["roi"].astype(str).isin([str(r) for r in rois])]
    out = []
    for (focus, partner), g in c.groupby(["focus", "partner"], sort=False):
        t = g[g["testable"].astype(bool)]
        T = len(t)
        up, dn = int((t["call"] == "up").sum()), int((t["call"] == "down").sum())
        rep = is_replicated(up, dn, T, share, min_testable)
        if rep:
            verdict = "replicated_up" if up else "replicated_down"
        elif up and dn:
            verdict = "conflicting"
        elif up or dn:
            verdict = "partial_up" if up else "partial_down"
        else:
            verdict = "none" if T else "untestable"
        rup, rdn = int((t["ring_call"] == "up").sum()), int((t["ring_call"] == "down").sum())
        has_ring = g["ring"].notna().any() and bool(str(g["ring"].dropna().iloc[0]))
        lf = pd.to_numeric(t["log2fold"], errors="coerce")
        rf = pd.to_numeric(t["ring_fold"], errors="coerce") if has_ring else pd.Series(dtype=float)
        cells = []
        for x in g.itertuples(index=False):
            if x.fold is None or pd.isna(x.fold):
                cells.append(f"{x.roi}:-")
                continue
            mark = {"up": "+", "down": "-", "ns": "ns", "untestable": "?", "absent": "-"}.get(x.call, "?")
            cells.append(f"{x.roi}:x{x.fold:.2f}[{x.ci_lo:.2f},{x.ci_hi:.2f}]{mark}")
        out.append({
            "focus": focus, "partner": partner, "radius": g["radius"].iloc[0],
            "n_rois_with_row": int(pd.to_numeric(g["fold"], errors="coerce").notna().sum()), "n_testable": T,
            "n_clear_up": up, "n_clear_down": dn, "needed": needed(T, share), "replicated": rep,
            "direction": "up" if up and not dn else "down" if dn and not up else "",
            "verdict": verdict,
            "median_fold_testable": float(2 ** lf.median()) if T else float("nan"),
            "min_fold_testable": float(pd.to_numeric(t["fold"]).min()) if T else float("nan"),
            "max_fold_testable": float(pd.to_numeric(t["fold"]).max()) if T else float("nan"),
            "disk_text": count_text(up, dn, T),
            "ring": g["ring"].dropna().iloc[0] if has_ring else None,
            "ring_n_up": rup if has_ring else None, "ring_n_down": rdn if has_ring else None,
            "ring_replicated": is_replicated(rup, rdn, T, share, min_testable) if has_ring else None,
            "ring_direction": ("up" if rup and not rdn else "down" if rdn and not rup else "") if has_ring else None,
            "ring_median_fold": float(rf.median()) if has_ring and T and rf.notna().any() else float("nan"),
            "ring_text": count_text(rup, rdn, T) if has_ring else None,
            "per_roi": " ".join(cells)})
    return pd.DataFrame(out, columns=REPLICATION_COLS)


# ---------------------------------------------------------------------------------------------- figure table

def parse_groups(spec):
    """'replicated:93,76;not replicated:24,2' -> [(header, [partner, ...])]."""
    out = []
    for part in str(spec or "").split(";"):
        if not part.strip():
            continue
        name, sep, body = part.partition(":")
        items = [t.strip() for t in body.split(",") if t.strip()]
        if not sep or not name.strip() or not items:
            raise ColocInputError(f"--groups '{part.strip()}': write 'HEADER:K,K;HEADER:K,K'")
        out.append((name.strip(), items))
    return out


def grid_table(calls, focus=None, rows=None, cols=None, groups=None):
    """What `plot coloc` draws: (cells, summary, row groups, columns, focus).
    cells: the calls rows of the shown partners and regions, with `row`, `col` and `group`;
    summary: one row per shown partner with the 'clear / testable' counts over the SHOWN regions;
    row groups: [(header or None, [partner])]."""
    c = calls.copy()
    for col in ("focus", "partner", "roi"):
        c[col] = c[col].astype(str)
    foci = list(dict.fromkeys(c["focus"]))
    if focus is None:
        if len(foci) != 1:
            raise ColocInputError(f"the calls table holds several focus labels ({', '.join(foci)}): give --focus")
        focus = foci[0]
    c = c[c["focus"] == str(focus)]
    if c.empty:
        raise ColocInputError(f"--focus {focus}: the calls table has focus {', '.join(foci)}")
    all_rois = list(dict.fromkeys(c["roi"]))
    all_partners = list(dict.fromkeys(c["partner"]))
    cols = [str(v) for v in cols] if cols else all_rois
    bad = [v for v in cols if v not in all_rois]
    if bad:
        raise ColocInputError(f"--cols: no region {', '.join(bad)} in the calls table (it has {', '.join(all_rois)})")
    if groups:
        row_groups = [(h, [str(p) for p in ps]) for h, ps in groups]
        if rows:
            raise ColocInputError("give --rows or --groups, not both (--groups also sets the row order)")
    else:
        row_groups = [(None, [str(p) for p in rows] if rows else all_partners)]
    shown = [p for _, ps in row_groups for p in ps]
    bad = [p for p in shown if p not in all_partners]
    if bad:
        raise ColocInputError(f"no partner {', '.join(bad)} in the calls table (it has {', '.join(all_partners)})")
    if len(set(shown)) != len(shown):
        raise ColocInputError("a partner is listed twice in --rows / --groups")
    c = c[c["partner"].isin(shown) & c["roi"].isin(cols)].copy()
    group_of = {p: h for h, ps in row_groups for p in ps}
    c["row"] = c["partner"].map({p: i for i, p in enumerate(shown)})
    c["col"] = c["roi"].map({r: j for j, r in enumerate(cols)})
    c["group"] = c["partner"].map(group_of)
    c = c.sort_values(["row", "col"]).reset_index(drop=True)
    rep = replication(c, rois=cols)
    rep["row"] = rep["partner"].astype(str).map({p: i for i, p in enumerate(shown)})
    rep["group"] = rep["partner"].astype(str).map(group_of)
    return c, rep.sort_values("row").reset_index(drop=True), row_groups, cols, str(focus)


# ---------------------------------------------------------------------------------------------- one panel of cells

def region_shares(t, rois):
    """{label: its share of the region, the mean over `rois`} from share_a of a contacts table (a label that a
    region does not report counts 0 there)."""
    s = t[t["roi"].isin(rois)].drop_duplicates(["roi", "a"])
    tot = s.groupby("a")["share_a"].sum()
    return {str(k): float(v) / len(rois) for k, v in tot.items()}


def panel_table(t, band, rois, gates=(MIN_O, MIN_E, MIN_WINDOWS), share_of="all"):
    """The cells of one panel of a contacts table: one row per ordered pair (a, b) for the band, the regions `rois`
    put together. obs, exp, row_total and n_windows are summed over the regions. One region: fold and supported are
    the table's. Several: fold = (obs_ab + obs_ba) / (exp_ab + exp_ba) of the sums (the fold of the pair, as the
    pairs table defines it, so it is the same both ways) and supported = at least min_o pairs seen, min_e expected
    and min_windows windows, over the regions together. share = obs / row_total (share_of all), or obs /
    (row_total - the label's pairs with itself) with the label itself left out (others)."""
    s = t[(t["radius"] == band) & t["roi"].isin(rois)]
    if s.empty:
        return pd.DataFrame(columns=["a", "b", "obs", "exp", "row_total", "n_windows", "n_regions", "fold",
                                     "log2fold", "supported", "share", "self", "ci_lo", "ci_hi"])
    one = s["roi"].nunique() == 1
    g = s.groupby(["a", "b"], sort=False).agg(
        obs=("obs", "sum"), exp=("exp", lambda v: v.sum(min_count=1)), row_total=("row_total", "sum"),
        n_windows=("n_windows", "sum"), n_regions=("roi", "nunique"), fold_1=("fold", "first"),
        supported_1=("supported", "first"), ci_lo=("ci_lo", "first"), ci_hi=("ci_hi", "first")).reset_index()
    g["self"] = g["a"] == g["b"]
    if one:
        g["fold"], g["supported"] = g["fold_1"], g["supported_1"]
    else:
        back = g.set_index(["b", "a"])[["obs", "exp"]]
        idx = pd.MultiIndex.from_frame(g[["a", "b"]])
        ob = back["obs"].reindex(idx).to_numpy()
        eb = back["exp"].reindex(idx).to_numpy()
        o2 = np.where(np.isfinite(ob), g["obs"] + ob, 2 * g["obs"])
        e2 = np.where(np.isfinite(eb), g["exp"] + eb, 2 * g["exp"])
        with np.errstate(divide="ignore", invalid="ignore"):
            g["fold"] = np.where(e2 > 0, o2 / e2, np.nan)
        min_o, min_e, min_w = gates
        sup = (o2 / 2 >= min_o) & (e2 / 2 >= min_e) & (g["n_windows"] >= min_w)
        g["supported"] = np.where(np.isfinite(g["fold"]), sup.astype(float), np.nan)
        g["ci_lo"] = g["ci_hi"] = np.nan              # an interval is made per region, not for regions together
    with np.errstate(divide="ignore", invalid="ignore"):
        g["log2fold"] = np.log2(g["fold"].astype(float))
    den = g["row_total"].astype(float)
    if share_of == "others":
        own = g[g["self"]].set_index("a")["obs"]
        den = den - g["a"].map(own).fillna(0.0)
    g["share"] = np.where(den > 0, g["obs"] / den.where(den > 0, 1.0), np.nan)
    if share_of == "others":
        g.loc[g["self"], "share"] = np.nan
    return g.drop(columns=["fold_1", "supported_1"])


# ---------------------------------------------------------------------------------------------- region area in a window

def _clip_ring(ring, x0, y0, x1, y1):
    """The ring ((x, y) points, closed or not) cut to the box, Sutherland-Hodgman: a list of points. For a ring
    that is not convex the result may run along the box edge twice; its area is still the area in common."""
    pts = [(float(x), float(y)) for x, y in ring]
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts = pts[:-1]
    for axis, bound, keep_above in ((0, x0, True), (0, x1, False), (1, y0, True), (1, y1, False)):
        if not pts:
            break
        out = []
        for i, cur in enumerate(pts):
            prev = pts[i - 1]
            cin = cur[axis] >= bound if keep_above else cur[axis] <= bound
            pin = prev[axis] >= bound if keep_above else prev[axis] <= bound
            if cin != pin:
                t = (bound - prev[axis]) / (cur[axis] - prev[axis])
                out.append((prev[0] + t * (cur[0] - prev[0]), prev[1] + t * (cur[1] - prev[1])))
            if cin:
                out.append(cur)
        pts = out
    return pts


def _ring_area(pts):
    a = 0.0
    for i, (x, y) in enumerate(pts):
        px, py = pts[i - 1]
        a += px * y - x * py
    return abs(a) / 2.0


def clip_area(polygons, x0, y0, x1, y1):
    """Area that polygons and the box [x0, x1] x [y0, y1] have in common. polygons: [[exterior, hole, ..], ..] (the
    coordinates of a GeoJSON MultiPolygon); the holes are taken off. Polygons are taken not to overlap each other."""
    total = 0.0
    for rings in polygons:
        for i, ring in enumerate(rings):
            a = _ring_area(_clip_ring(ring, x0, y0, x1, y1))
            total += a if i == 0 else -a
    return total


def polygons_of(features):
    """[[exterior, hole, ..], ..] of GeoJSON features (Polygon or MultiPolygon), or of (title, feature) pairs."""
    out = []
    for f in features:
        f = f[1] if isinstance(f, (tuple, list)) else f
        g = f.get("geometry") or f
        if g.get("type") == "Polygon":
            out.append(g["coordinates"])
        elif g.get("type") == "MultiPolygon":
            out.extend(g["coordinates"])
        else:
            raise ColocInputError(f"A region must be a polygon; found a geometry of type {g.get('type')}.")
    return out


def area_fn_of(features):
    """The `area_fn` of window_stats for a region given as GeoJSON features: (x0, y0, x1, y1) -> the area of the
    region inside that window."""
    polys = polygons_of(features)

    def area_fn(x0, y0, x1, y1):
        return clip_area(polys, x0, y0, x1, y1)
    return area_fn


# ---------------------------------------------------------------------------------------------- the plain figure

FIG_MIN_SHARE = 0.01        # a label below this share of the regions is not drawn (the tables keep it)
FIG_VLIM = 2.0              # the colour runs from -FIG_VLIM to +FIG_VLIM (log2 fold)


def neighbours_matrix(contacts, band, rois=None, min_share=FIG_MIN_SHARE, gates=(MIN_O, MIN_E, MIN_WINDOWS)):
    """(labels, share, log2fold, cells, left_out) for the figure: the labels drawn (at least min_share of the
    regions, `other` never; in number order), two labels x labels arrays (row a, column b: the share of a's
    neighbours that are b; the log2 fold of the pair) and the cells of panel_table."""
    rois = list(rois or dict.fromkeys(contacts["roi"].astype(str)))
    t = contacts.assign(roi=contacts["roi"].astype(str), a=contacts["a"].astype(str), b=contacts["b"].astype(str),
                        radius=contacts["radius"].astype(str))
    cells = panel_table(t, band, rois, gates)
    if cells.empty:
        have = ", ".join(sorted(set(t["radius"])))
        raise ColocInputError(f"The contacts table has no rows for the band {band}; it has {have}.")
    shares = region_shares(t, rois)
    every = [k for k in dict.fromkeys(cells["a"]) if k != OTHER]
    labels = sorted((k for k in every if shares.get(k, 0.0) >= min_share), key=label_key)
    if len(labels) < 2:
        raise ColocInputError(f"Fewer than two labels reach {min_share:g} of the regions; lower --min-share.")
    pos = {k: i for i, k in enumerate(labels)}
    S = np.full((len(labels), len(labels)), np.nan)
    F = np.full_like(S, np.nan)
    for r in cells.itertuples(index=False):
        if r.a in pos and r.b in pos:
            S[pos[r.a], pos[r.b]] = r.share
            F[pos[r.a], pos[r.b]] = r.log2fold
    return labels, S, F, cells, [k for k in every if k not in pos]


def draw_neighbours(contacts, prefix, band, names=None, rois=None, min_share=FIG_MIN_SHARE, vlim=FIG_VLIM,
                    label_mode="K:name", font_size=6.5, cell_mm=3.4, dpi=300, gates=(MIN_O, MIN_E, MIN_WINDOWS)):
    """The plain figure of a contacts table: one dot plot, the same labels on rows and columns; dot size = the
    share of the row label's neighbours that are the column label, dot colour = log2 fold of the pair over chance.
    No caption text in it. Returns ([png, pdf], info for the caption)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from cartoagent_lite import figstyle as fs
    labels, S, F, cells, left_out = neighbours_matrix(contacts, band, rois, min_share, gates)
    names = names or {}
    text = [fs.label_text(k, names.get(k), mode=label_mode) for k in labels]
    n = len(labels)
    fs.style(font_size)
    char_mm = font_size * 0.19
    left = max(len(x) for x in text) * char_mm + 4
    top = max(len(x) for x in text) * char_mm * 0.75 + 3
    grid = n * cell_mm
    w, h = left + grid + 30, top + grid + 6
    fig = plt.figure(figsize=fs.mm(w, h))
    ax = fs.add_axes_mm(fig, left, 4, grid, grid)
    smax = float(np.nanmax(S)) if np.isfinite(S).any() else 1.0
    smax = min(1.0, max(smax, 0.05))
    Fd = np.where(np.isfinite(S) & ~np.isfinite(F), 0.0, F)      # a cell with a share and no fold: drawn white
    sc, to_s, _v = fs.dot_matrix(ax, Fd, S, vmax=vlim, smax=smax, cell_mm=cell_mm, scale="linear")
    ax.set_xlim(0, n)
    ax.set_ylim(n, 0)
    ax.set_xticks(np.arange(n) + 0.5)
    ax.set_yticks(np.arange(n) + 0.5)
    ax.set_xticklabels(text, rotation=90)
    ax.set_yticklabels(text)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    cax = fs.add_axes_mm(fig, left + grid + 5, 4 + grid - 22, 2.5, 20)
    cb = fig.colorbar(sc, cax=cax, ticks=[-vlim, 0, vlim])
    cb.set_label("log2 fold")
    cb.outline.set_linewidth(0.3)
    steps = [v for v in (0.02, 0.05, 0.1, 0.2, 0.5, 1.0) if v <= smax * 1.0001][-4:]
    handles = fs.size_handles(steps, to_s, fmt="{:.0%}")
    lax = fs.add_axes_mm(fig, left + grid + 3, 4, 26, max(grid - 28, 12))
    lax.axis("off")
    lax.legend(handles=handles, title="share of row's\nneighbours", loc="upper left", frameon=False,
               labelspacing=0.8, borderaxespad=0.0)
    paths = fs.save_figure(fig, prefix, dpi=dpi)
    sup = cells[(cells["a"].isin(labels)) & (cells["b"].isin(labels)) & (cells["a"] != cells["b"])]
    weak = int(((sup["supported"].fillna(0) <= 0) & sup["fold"].notna()).sum())
    return [str(x) for x in paths], {"band": band, "labels": labels, "left_out": left_out, "weak_cells": weak,
                                     "cells": int(len(sup)), "n_regions": int(cells["n_regions"].max()),
                                     "min_share": min_share, "vlim": vlim, "smax": smax}


def band_words(band):
    b = str(band)
    if b.startswith("ring:"):
        lo, hi = b[5:].split("-")
        return f"between {lo} and {hi} µm"
    return f"within {b} µm"


def neighbours_caption(info, model, mode, regions, dataset=None, names_note=None, self_null=None):
    """The caption of the plain figure (markdown text; the figure itself holds no caption)."""
    n = len(regions)
    lines = [f"**Which labels of {model} sit next to which** ({mode} labels, pixels {band_words(info['band'])} of "
             f"each other, {n} region{'s' if n != 1 else ''}: {', '.join(map(str, regions))}"
             + (f"; {dataset}" if dataset else "") + ").",
             "Rows and columns are the same labels. Dot size: the share of the row label's neighbours that are the "
             "column label (a share of the row, so A next to B and B next to A differ). Dot colour: log2 of the "
             f"fold of the pair over chance, the same both ways, clipped at ±{info['vlim']:g}; chance is a null "
             "fitted inside windows in which each label keeps its own number of neighbours. Two labels in the same "
             "pixel are never counted.",
             ("The diagonal is a label next to itself: its colour is measured against another null (random "
              "labelling of the occupied pixels) and says how much the label clumps; do not compare it with the "
              "other cells." if self_null else
              "The diagonal is a label next to itself: it has a share and no fold."),
             f"{len(info['left_out'])} label(s) below {info['min_share']:.0%} of the regions are not drawn"
             + (f" ({', '.join(info['left_out'])})" if info["left_out"] else "") + "; the tables keep them. "
             f"{info['weak_cells']} of the {info['cells']} cells drawn rest on too few pairs for a reliable fold "
             "(column `supported` of the table); they are drawn like the others."]
    if n > 1:
        lines.append("The regions are put together by adding their counts, so a large region outweighs a small one.")
    lines.append("The folds describe; a claim needs the calls of one label (soft and hard labels, disk and ring).")
    if names_note:
        lines.append(names_note)
    return "\n\n".join(lines)


# ---------------------------------------------------------------------------------------------- the script

GATE_OPTIONS = (("min_o", MIN_O), ("min_e", MIN_E), ("min_windows", MIN_WINDOWS), ("min_points", MIN_POINTS),
                ("min_window_tokens", MIN_WINDOW_TOKENS), ("min_window_area", MIN_WINDOW_AREA),
                ("min_ci_windows", MIN_CI_WINDOWS))


def run_regions(table, layer, regions, labels=None, soft=True, radii=RADII, self_pairs=False, note=None, **kw):
    """(pairs, contacts, infos, skipped) of a molecule table (composition.molecule_table) for one mode: one block
    per region of `regions` ([(name, [(title, feature)])]); a region that cannot be analysed is left out with its
    reason, unless it is the only one. kw: the options of region_tables. The contacts table always holds the self
    folds (null: labelling); the pairs table holds self rows only with self_pairs."""
    pairs, cons, infos, skipped = [], [], [], {}
    roi_col = table["roi"].astype(str)
    feats = dict(regions)
    names = [n for n in feats if (roi_col == n).any()]
    expect = kw.get("expect", "qi")
    self_null = SELF_NULLS[0] if expect == "qi" else None
    for roi in names:
        g = table[roi_col == roi]
        try:
            tokens, labs, tinfo = tokens_from_molecules(g, layer, labels, soft=soft, pixel_um=kw.get("pixel_um",
                                                                                                    PIXEL_UM))
            pr, _wt, info, ct = region_tables(tokens, labs, roi=roi, radii=radii, area_fn=area_fn_of(feats[roi]),
                                              soft=soft, contacts=True, self_null=self_null, **kw)
        except ColocInputError as e:
            if len(names) == 1:
                raise ColocInputError(f"Region {roi}: {e}") from None
            skipped[roi] = str(e)
            if note:
                note(f"region {roi} left out: {e}")
            continue
        if not self_pairs and self_null:
            pr = pr[pr["a"] != pr["b"]].drop(columns=["null"]).reset_index(drop=True)
        info.update(tinfo)
        infos.append(info)
        pairs.append(pr)
        cons.append(ct)
    if not pairs:
        raise ColocInputError("No region could be analysed: " + "; ".join(f"{k}: {v}" for k, v in skipped.items()))
    return pd.concat(pairs, ignore_index=True), pd.concat(cons, ignore_index=True), infos, skipped


def add_names(t, names, layer, cols=("a", "b")):
    """Insert name_<col> after the label columns and add the layer column."""
    at = max(t.columns.get_loc(c) for c in cols) + 1
    for i, c in enumerate(cols):
        t.insert(at + i, f"name_{c}", [names.get(v, v) for v in t[c].astype(str)])
    t["layer"] = layer
    return t


def settings_text(dataset, layer, mode_infos, regions, labels, radii, opts, calls=None, punkst=None, table=None,
                  figure=None):
    """The settings file: the values used, one per line."""
    lines = [f"dataset: {dataset}", f"layer: {layer}",
             "labels: " + ("all" if labels is None else ",".join(map(str, labels))
                           + " (every other label is one label `other`, which changes the null)"),
             "modes: soft (each molecule's probabilities over its most probable labels) and hard (one label per "
             "pixel, the one with most mass)",
             "radii (µm): " + ", ".join(f"{r:g}" for r in radii) + "; the rings between them are counted too",
             f"window: {opts['window_um']:g} µm; pixel: {opts['pixel_um']:g} µm; null: {opts['expect']}",
             f"interval: {opts['n_boot']} resamples of the windows, seed {opts['seed']}",
             "gates: " + ", ".join(f"{k} {opts[k]:g}" for k, _ in GATE_OPTIONS),
             f"report_min_share: {opts['report_min_share']:g}",
             f"punkst: {punkst}" if punkst else "punkst: not run"]
    for name, feats in regions:
        ex = (table.attrs.get("exports", {}) if table is not None else {}).get(name)
        lines.append(f"region {name}: {len(feats)} outline(s); molecule table {ex}"
                     + ("; no molecule inside, left out" if table is not None
                        and name in table.attrs.get("empty", []) else ""))
    for mode, (infos, skipped) in mode_infos.items():
        for i in infos:
            lines.append(f"{mode}, region {i['roi']}: {i['molecules']} molecules, {i['pixels']} pixels, "
                         f"{i['labels_with_mass']} labels; {i['windows_used']} of {i['windows']} windows used "
                         f"({i['windows_outside_region']} mostly outside the region, {i['windows_too_few_tokens']} "
                         "with too few tokens)" + ("" if i["ci_reliable"] else "; too few windows for a reliable "
                                                                              "interval"))
        for r, why in skipped.items():
            lines.append(f"{mode}, region {r}: left out ({why})")
    if figure:
        lines.append(f"figure: band {figure['band']}, labels of at least {figure['min_share']:g} of the regions, "
                     f"colour clipped at ±{figure['vlim']:g}, largest dot {figure['smax']:.0%}")
    if calls:
        lines.append("calls: " + ", ".join(f"{k} {v}" for k, v in calls.items()))
    lines += ["", "fold = pairs seen / pairs expected. The gates and the call rules are the defaults of the earlier "
              "analyses they were chosen on; each is an option. Windows are neighbouring tiles, not independent "
              "replicates: the intervals are approximate."]
    return "\n".join(lines) + "\n"


def _parser():
    p = argparse.ArgumentParser(
        prog="coloc.py",
        description="Do two labels (programs, cell clusters) sit next to each other more often than chance, region "
                    "by region? Labels in different pixels within a distance are counted against a null fitted "
                    "inside windows; the same pixel is never counted. The molecules are read with punkst. Writes "
                    "the tables for soft and hard labels, a plain figure with its caption file and a settings "
                    "file; with --focus, the calls for one label.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--model", required=True, metavar="LAYER",
                   help="the layer: a model decoded per pixel, or CELLMODEL-cell for the clusters of segmented cells")
    p.add_argument("--rois", nargs="+", default=[], metavar="FILE",
                   help="ROI files (CartoScope GeoJSON, µm); every ROI is one region, named by its title")
    p.add_argument("--box", action="append", default=[], metavar="NAME=xmin,ymin,xmax,ymax",
                   help="a box in µm as one more region (repeatable)")
    p.add_argument("--labels", default="all", metavar="all|K,K",
                   help="the labels kept apart (default all; a shorter list merges the others into one label, "
                        "which changes the null)")
    p.add_argument("--focus", metavar="K", help="also write the calls for this label (its number)")
    p.add_argument("--radii", default="7,15,30", metavar="R,R", help="disk radii in µm (default 7,15,30)")
    p.add_argument("--radius", metavar="UM", help="the disk of the figure and of the calls (default 15 when it is "
                                                  "among the radii, else the middle one)")
    p.add_argument("--ring", metavar="A-B", help="the ring of the ring calls (default: the ring that starts at "
                                                 "--radius)")
    p.add_argument("--band", metavar="BAND", help="the band of the figure when it is not the disk of --radius, for "
                                                  "example ring:15-30")
    p.add_argument("--self", dest="self_pairs", action="store_true",
                   help="add one row per label next to itself to the pairs tables (the contacts tables always "
                        "hold them)")
    g = p.add_argument_group("windows, interval and gates (the defaults of the earlier analyses; cartoagent's)")
    g.add_argument("--window-um", type=float, default=WINDOW_UM, help=f"window side in µm (default {WINDOW_UM:g})")
    g.add_argument("--pixel-um", type=float, default=PIXEL_UM, help=f"pixel side in µm (default {PIXEL_UM:g})")
    g.add_argument("--boot", type=int, default=N_BOOT, help=f"resamples of the windows (default {N_BOOT})")
    g.add_argument("--seed", type=int, default=SEED, help=f"seed of the resampling (default {SEED})")
    for k, v in GATE_OPTIONS:
        g.add_argument("--" + k.replace("_", "-"), type=type(v), default=v, help=f"default {v:g}")
    g.add_argument("--report-min-share", type=float, default=0.0, metavar="SHARE",
                   help="leave labels below this share of a region out of the tables (default 0: keep all)")
    c = p.add_argument_group("call rules (with --focus; the defaults of the earlier analyses; cartoagent's)")
    c.add_argument("--call-min-windows", type=int, default=CALL_MIN_WINDOWS, help=f"default {CALL_MIN_WINDOWS}")
    c.add_argument("--min-log2-fold", type=float, default=CALL_MIN_LOG2, help=f"default {CALL_MIN_LOG2:g}")
    c.add_argument("--call-min-share", type=float, default=CALL_MIN_SHARE, help=f"default {CALL_MIN_SHARE:g}")
    c.add_argument("--replication-share", default=share_text(CALL_SHARE), metavar="SHARE",
                   help=f"default {share_text(CALL_SHARE)}")
    c.add_argument("--min-testable", type=int, default=CALL_MIN_TESTABLE, help=f"default {CALL_MIN_TESTABLE}")
    f = p.add_argument_group("figure")
    f.add_argument("--min-share", type=float, default=FIG_MIN_SHARE,
                   help=f"a label below this share of the regions is not drawn (default {FIG_MIN_SHARE:g})")
    f.add_argument("--label-mode", choices=("K", "name", "K:name"), default="K:name")
    f.add_argument("--no-plot", action="store_true", help="no figure")
    f.add_argument("--font-size", type=float, default=6.5, help="font size in pt (default 6.5)")
    f.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
    p.add_argument("--allow-partial-labels", action="store_true",
                   help="go on when most molecules of a region came back without a label (say so in the report)")
    p.add_argument("--fill-cell-labels", action="store_true",
                   help="for a CELLMODEL-cell layer: read in Python the clusters of the cells that punkst returned "
                        "without one (slower)")
    p.add_argument("--out-dir", default="results/coloc", metavar="DIR", help="the results folder (default "
                                                                             "results/coloc)")
    p.add_argument("--work", default="work", metavar="DIR", help="the working folder (default work)")
    p.add_argument("--name", help="first part of the file names (default: the layer)")
    p.add_argument("--punkst", metavar="PATH", help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier "
                                                    "download, PATH, else the release build is downloaded)")
    return p


def _run(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import regions as R
    from cartoagent_lite.tables import write_tsv
    labels = parse_labels(args.labels)
    radii = parse_radii([args.radii])
    validate_options(radii, args.window_um, args.pixel_um, args.min_window_tokens, args.min_window_area, args.boot,
                     "qi", True)
    if not 0 <= args.report_min_share < 1 or not 0 <= args.min_share < 1:
        raise ColocInputError("--report-min-share and --min-share are shares between 0 and 1, for example 0.001.")
    disks = [f"{r:g}" for r in radii]
    radius = band_label(args.radius) if args.radius else ("15" if "15" in disks else disks[len(disks) // 2])
    if radius not in disks:
        raise ColocInputError(f"--radius {radius} is not among the radii {', '.join(disks)}.")
    rings = [b["label"] for b in band_list(radii) if b["band"] == "ring"]
    ring = band_label(args.ring) if args.ring else next((r for r in rings if r.startswith(f"ring:{radius}-")), None)
    band = band_label(args.band) if args.band else radius
    share = as_share(args.replication_share)
    if not 0 < share <= 1 or args.min_testable < 1:
        raise ColocInputError("--replication-share is a share (above 0, up to 1) and --min-testable at least 1.")
    regions = C.plan(args.rois, [C.parse_box(b) for b in args.box])
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    lid = args.model.strip()
    cm = C.cell_model(catalog, lid)
    if not cm:
        C.decode_id(catalog, lid)
    layer = C.layer_of(catalog, lid)
    alias_ai = R.names_colours(catalog, cm or lid)[1] == "alias_ai"
    bad = [k for k in (labels or []) if layer.n_labels and k >= layer.n_labels]
    if bad:
        raise ColocInputError(f"--labels: {', '.join(map(str, bad))} is outside 0 to {layer.n_labels - 1} of "
                              f"{lid}.")
    names = {str(int(k)): str(v) for k, v in (layer.names or {}).items()}
    binary = pr.require(pr.ensure(args.work, args.punkst, note=lambda m: print(m, flush=True)), ["export-pmtiles"])
    table = C.molecule_table(binary, catalog, [lid], regions, args.work, allow=args.allow_partial_labels,
                             note=C._note, say=lambda m: print(m, flush=True), fill_cells=args.fill_cell_labels)
    for r in table.attrs["empty"]:
        C._note("region %s holds no molecule of this Dataset: it is left out", r)
    opts = {"window_um": args.window_um, "pixel_um": args.pixel_um, "expect": "qi", "n_boot": args.boot,
            "seed": args.seed, "report_min_share": args.report_min_share,
            **{k: getattr(args, k) for k, _ in GATE_OPTIONS}}
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / (args.name or C._safe(lid))
    paths, tabs, mode_infos = [], {}, {}
    for mode in ("soft", "hard"):
        pt, ct, infos, skipped = run_regions(table, lid, regions, labels, soft=mode == "soft", radii=radii,
                                             self_pairs=args.self_pairs,
                                             note=lambda m: print(f"note: {m}", file=sys.stderr), **opts)
        tabs[mode] = (add_names(pt, names, lid), add_names(ct, names, lid))
        mode_infos[mode] = (infos, skipped)
        paths += [str(write_tsv(tabs[mode][0], f"{stem}.{mode}.pairs.tsv")),
                  str(write_tsv(tabs[mode][1], f"{stem}.{mode}.contacts.tsv"))]
        for i in infos:
            print(f"{mode:<4} {i['roi']}: {i['molecules']} molecules, {i['pixels']} pixels, "
                  f"{i['labels_with_mass']} labels; {i['windows_used']} of {i['windows']} windows used"
                  + ("" if i["ci_reliable"] else f" (fewer than {args.min_ci_windows}: the intervals are not "
                                                 "reliable)"))
    names_note = (f"The label names of {lid} come from the Dataset's alias_ai table: written by an AI, not "
                  "reviewed (draft names).") if alias_ai else None
    figure = None
    if not args.no_plot:
        used = [i["roi"] for i in mode_infos["soft"][0]]
        figs, figure = draw_neighbours(tabs["soft"][1], f"{stem}.neighbours", band, names, rois=used,
                                       min_share=args.min_share, label_mode=args.label_mode,
                                       font_size=args.font_size, dpi=args.dpi,
                                       gates=(args.min_o, args.min_e, args.min_windows))
        cap = Path(f"{stem}.neighbours.caption.md")
        cap.write_text(neighbours_caption(figure, lid, "soft", used, dataset, names_note, SELF_NULLS[0]) + "\n",
                       encoding="utf-8")
        paths += figs + [str(cap)]
    call_rules = None
    if args.focus is not None:
        soft_t = read_pairs([f"{stem}.soft.pairs.tsv"])
        hard_t = read_pairs([f"{stem}.hard.pairs.tsv"])
        calls, rep = make_calls(soft_t, hard_t, str(args.focus).strip(), radius, ring,
                                min_windows=args.call_min_windows, min_log2=args.min_log2_fold,
                                min_share=args.call_min_share, share=share, min_testable=args.min_testable)
        for t in (calls, rep):
            t.insert(1, "focus_name", [names.get(v, v) for v in t["focus"]])
            t.insert(3, "partner_name", [names.get(v, v) for v in t["partner"]])
        calls["layer"] = lid
        paths += [str(write_tsv(calls, f"{stem}.calls.tsv")), str(write_tsv(rep, f"{stem}.replication.tsv"))]
        call_rules = {"focus": args.focus, "radius": radius, "ring": ring, "min_windows": args.call_min_windows,
                      "min_log2_fold": args.min_log2_fold, "min_share": args.call_min_share,
                      "replication_share": share_text(share), "min_testable": args.min_testable}
        print(f"calls for label {args.focus} ({names.get(str(args.focus), '')}), disk {radius} µm"
              + (f", ring {ring[5:]} µm" if ring else "") + ":")
        for r in rep.itertuples(index=False):
            if r.n_rois_with_row:
                print(f"  {r.partner:>5} {str(r.partner_name)[:28]:<28} {r.disk_text}")
    st = Path(f"{stem}.coloc.settings.txt")
    st.write_text(settings_text(dataset, lid, mode_infos, regions, labels, radii, opts, call_rules, binary, table,
                                figure), encoding="utf-8")
    paths.append(str(st))
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: coloc.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import composition as C
    from cartoagent_lite import dotplot as dp
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (ColocInputError, C.CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:      # PunkstError, RegionsError, TilesError: one sentence each
        if type(e).__name__ not in ("PunkstError", "RegionsError", "TilesError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
