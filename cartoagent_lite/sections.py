# Provenance: ported 2026-10-04 from earlier analysis code by the same author (not distributed).
#   The Stereo-seq chip segmenter, its review figure and pairwise pin test, and the Xenium catalog builder. Dataset values, chip ids and
#   per-chip overrides removed; the fitted defaults are kept as starting values. Runbook:
#   runbooks/section_identification.md.
"""sections — find the tissue sections on a slide or chip and give them reviewable, stable ids.

Procedure (one function per step; `identify` runs 1-4 and is the one detection-side caller of the merge;
`pin` replays the same merge_by_gap on the frozen fixture):
  1 mask     density raster -> tissue mask: threshold, opening, closing, hole fill    tissue_mask
  2 split    4-connected components; optional erode/regrow seeds, or an image-derived     label_components /
             extent split by comparable nuclei cores                                    label_by_extent
  3 merge    rejoin the pieces of one section: single linkage under a per-slide gap      merge_by_gap
             threshold read off the slide's own gap valley, refused when the group's
             diameter, merged area or (optionally) a touch/size test says "two sections";
             optionally, small leftovers are then absorbed into the nearest large section
  4 number   row bands by centroid y, then x -> S01, S02 ... (detection ids)             number
  5 review   merged sections filled + every pre-merge component outlined and numbered    review_figure
  6 pin      the reviewed grouping is ground truth, scored over ALL component pairs      merge_components +
                                                                                         pairwise_agreement
  7 catalog  detection ids -> curated reference ids; over-splits merged into one row     build_catalog

Point-lattice input (a punkst hex file; any regular hexagonal or square lattice): `point_sections` runs 1-4 on a
point-count raster, gives every point its section, splits touching serial sections on the points' own lattice
(`split_touching`), and lists sections for the reviewer without changing them (`review_flags`). Irregular points (cell
centroids) are refused: rasterise them and use `detect`. It is the serial-section catalog tool; `hexagon_sections` is the
tissue_domains pipeline's detector (fixed order, consumed by the null draws). Not interchangeable: see point_sections.

Two id tiers. Detection ids (S01..) are reproducible on the same mask and NOT stable against a change
in the detected set: add one section and everything after it renumbers. The persistent id is the
curated reference id written by step 7; centroids travel with every row so ids can be re-matched.

Units: rasters are [y, x] arrays at `um_per_bin`; all geometry is micrometres in that frame with
y = row * um_per_bin. The review figure draws with origin="lower", so the first row band is at the bottom.

Dataset profile (docs/profiles.md; user ruling 2026-10-27 "profile, not default"): no detection value is a module default.
DetectParams' former defaults (the Stereo-seq chip fit), the count-valley shape bars, hexagon_sections' glass rule
(100 um / 1 mm2 / 10 %), point_sections' bin and lattice share, split_touching's trigger and review_flags' bars live in the
declared profile's `sections` fragment (data/profiles/<name>/sections.json, with provenance; the pup and MOSTA profiles
declare the former values verbatim). An explicit argument / flag wins. With no profile a step refuses (MissingParam, a
ProfileRequired naming sections.<key>); `DetectParams.from_profile(profile, **overrides)` builds a full parameter set.
Values may also be given as arguments (a function keyword, or a DetectParams field; `DetectParams.from_values` builds one
from a mapping); then no profile is needed. `detect`, `write_detection`, `write_points`, `pin` and `write_catalog` are the
library forms of the commands below. Other input and result problems raise SectionsError (a ValueError). Geometric
tolerances that are properties of a lattice, not of a dataset, stay in code with a comment: the hexagon / square cell
areas, the 1.05-pitch lattice adjacency, the 5 % nearest-neighbour tolerance and the 0.9 / 0.5 angular-harmonic cut.

Usage:
  python3 -m cartoagent_lite.sections detect --npz raster.npz --density mid --um-per-bin 25 --out-dir out/ --profile P
  python3 -m cartoagent_lite.sections detect --npz raster.npz --extent tissuecut --cores cells --um-per-bin 25 --out-dir out/ --profile P
  python3 -m cartoagent_lite.sections pin --fixture out/sections.npz --groups reviewed_groups.txt --profile P
  python3 -m cartoagent_lite.sections catalog --sections out/sections.tsv --mapping mapping.tsv --out catalog.tsv
"""
import argparse
import csv
import itertools
import math
import os
import sys
from dataclasses import dataclass, fields, replace
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import profiles  # noqa: E402

MOD = "sections"

try:
    import numpy as np
    from scipy import ndimage
    from scipy.spatial import cKDTree
    HAVE_DEPS = True
except ImportError:  # pragma: no cover - exercised via tests' skip path
    HAVE_DEPS = False


class SectionsError(ValueError):
    """An input or result problem the user can fix."""


class MissingParam(profiles.ProfileRequired):
    """A step needs a value that neither an argument nor the profile gives. `key` / `module` name it (sections.<key>);
    `arg` is the argument or DetectParams field that carries it. A ProfileRequired (so a LookupError, not a ValueError):
    callers that catch ProfileRequired see it as before."""

    def __init__(self, key, arg=None, module=MOD, profile_name="none", profile_path=None):
        self.arg = arg or key
        super().__init__(profile_name, profile_path, module, key)

    def __reduce__(self):
        return (MissingParam, (self.key, self.arg, self.module, self.profile_name, self.profile_path))


class NoFloor(SectionsError):
    """`floor_from_valley` found no count floor it could stand behind; the message gives the reason."""


# Every value this module reads, by its profile key (module `sections`): what it does and where the values
# cartoagent-lite uses came from (class word first, as docs/adr/0006-parameter-files.md asks). Command help strings read these.
PARAM_DOCS = {
    "detect_min_count": "TUNED: per-bin density floor; below it is background (fitted at 25 um/bin on four "
                        "hand-reviewed Stereo-seq chips)",
    "detect_open_px": "TUNED: square opening in bins; removes isolated speckle (Stereo-seq chip fit, 25 um/bin)",
    "detect_close_px": "TUNED: square closing in bins; fills pinholes so the mask follows the outline (Stereo-seq chip fit)",
    "detect_fill_holes": "CONVENTION: fill holes in the mask (a section has no interior glass)",
    "detect_erode_px": "CONVENTION: > 0 seeds components by erosion then regrows them; splits touching sections but "
                       "deletes small ones; 0 = off, set per slide",
    "detect_min_area_um2": "TUNED: component floor in um2 applied before the merge; a real fragment below it is dropped, "
                           "not attached (Stereo-seq chip fit)",
    "detect_row_gap_um": "TUNED: centroid-y jump that starts a new row band of section ids; changes ids, never membership",
    "detect_extent_thresh": "TUNED: covered fraction per bin that counts as extent (two-signal path; Stereo-seq chips)",
    "detect_core_ratio": "TUNED: a core splits an extent component only at >= this share of its largest core "
                         "(two-signal path; Stereo-seq chips)",
    "detect_merge_gap_um": "CONVENTION: < 0 derives the merge distance per slide from its own gap valley; 0 = no "
                           "merging; > 0 = fixed um",
    "detect_merge_min_jump": "TUNED: the gap valley needs a multiplicative jump of at least this (the reviewed Stereo-seq "
                             "chips' jumps were 2.04-3.77)",
    "detect_merge_diameter_um": "TUNED: cap on a merged group's largest internal gap, um; 0 disables (largest legitimate "
                                "multi-piece section on the reviewed chips 690 um, a chained over-merge 2,225 um)",
    "detect_merge_touch_um": "INHERITED: two section-sized pieces merge only within this gap; active only with "
                             "merge_size_frac > 0",
    "detect_merge_size_frac": "CONVENTION: fragment test min(area) / median component area; 0 = off",
    "detect_merge_max_area_mult": "TUNED: ceiling on a merged section's area as a multiple of the median section; 0 "
                                  "disables (true sections within 1.12-1.18x on the reviewed chips, an over-merge 1.74x)",
    "detect_merge_frag_reach_um": "CONVENTION: extra reach for fragment pairs only, um; 0 = off; set per slide",
    "detect_merge_absorb_frac": "CONVENTION: 0 < f < 1 absorbs sections under f x the largest into the nearest kept "
                                "section after merging; 0 = off; opt-in per run",
    "count_valley_bins": "CONVENTION: kernel-density resolution of the log-count histogram (grid = 4 x bins points)",
    "count_valley_sigma": "CONVENTION: minimum kernel width in bins of the log range",
    "count_valley_min_peak": "DRAFT: a count group qualifies at >= this share of the non-empty bins or of the molecules",
    "count_valley_depth": "DRAFT: a valley must fall below this fraction of the smaller peak",
    "hexagon_gap_um": "RULING: tissue apart by more than this much glass (um) is another section (registered for one "
                      "Xenium tier; not calibrated on data)",
    "hexagon_min_mm2": "RULING: a piece under this area (mm2) joins its nearest larger section (not calibrated on data)",
    "hexagon_small_slide_share": "DRAFT: with no piece at or over hexagon_min_mm2, the floor becomes this share of the "
                                 "largest piece",
    "point_bin_um": "CONVENTION: raster bin of point_sections, um (the bin the Stereo-seq pixel values were fitted at)",
    "lattice_share": "DRAFT: point_sections refuses a point set where fewer than this share sit on the lattice",
    "split_mult": "TUNED: split_touching opens sections over this multiple of the median section (two reviewed "
                  "serial-section slides; 1.5x cut real necks)",
    "split_disc_pitch": "TUNED: core disc radius in lattice pitches (two reviewed slides: flat over 4.5-6.5)",
    "split_occ": "TUNED: a core point's disc holds >= this share of the section's 95th-percentile disc count",
    "split_core_ratio": "TUNED: a core counts at >= this share of the largest core (two reviewed slides)",
    "flag_frag_frac": "DRAFT: review flag possible_fragment at <= this share of the nearest neighbour's points",
    "flag_pair_mult": "DRAFT: review flag possible_touching_pair at >= this multiple of the nearest peer's points",
    "flag_reach_um": "DRAFT: review flags look for neighbours within this edge-to-edge distance, um",
    "units_per_um": "DECLARED: coordinate units per micrometre of a point table",
}

# Keyword arguments of point_sections that are Parameter-file values (sections.<name>), besides DetectParams.
POINT_KEYS = ("point_bin_um", "lattice_share", "split_mult", "split_disc_pitch", "split_occ", "split_core_ratio",
              "flag_frag_frac", "flag_pair_mult", "flag_reach_um")
VALLEY_KEYS = ("bins", "sigma", "min_peak", "depth")          # sections.count_valley_<name>
HEXAGON_KEYS = ("gap_um", "min_mm2", "small_slide_share")     # sections.hexagon_<name>


@dataclass
class DetectParams:
    """Every field is required: there are no module defaults (docs/profiles.md). Build one from a declared profile with
    DetectParams.from_profile(profile, **overrides) (keys sections.detect_<field>), or from plain values with
    DetectParams.from_values(values, **overrides). The values the pup and MOSTA profiles declare (in brackets below) were
    fitted at 25 um/bin against four hand-reviewed Stereo-seq chips. Treat them as starting values: refit on a slide the
    reviewer has grouped, then pin (step 6). None means "not given": the first step that reads it refuses (MissingParam)."""
    min_count: float               # [5] per-bin density floor; below this is background
    open_px: int                   # [3] square SE; removes isolated speckle
    close_px: int                  # [5] square SE; fills pinholes so the mask follows the outline
    fill_holes: bool               # [True]
    erode_px: int                  # [0] >0 seeds via erosion then regrows; splits touching sections, but also
                                   # deletes genuinely small ones, so it is off by default
    min_area_um2: float            # [30,000] component floor, applied BEFORE merging: a real fragment below it is
                                   # dropped, not attached -- lower it if the review shows lost satellites
    row_gap_um: float              # [400] centroid-y jump that starts a new row band
    extent_thresh: float           # [0.25] covered fraction per bin that counts as extent (label_by_extent)
    core_ratio: float              # [0.25] a core splits an extent component only at >= this share of its largest core
    # [-1] <0: derive per slide from the gap valley; 0: no merging; >0: fixed um
    merge_gap_um: float
    # [1.5] The derived threshold needs a valley: sorted nearest-neighbour gaps must jump by at least this factor
    # somewhere, else no pair merges on distance. Without it a slide of two or three whole sections reads
    # their mutual gap as the threshold and merges them all. The reviewed chips' jumps were 2.04-3.77.
    merge_min_jump: float
    # [1200] Cap on a merged group's DIAMETER (largest internal gap). Single linkage is transitive: hops of 79 and
    # 135 um once joined three sections whose extreme pair sat 2,225 um apart. Legitimate multi-piece
    # sections reached 690 um. 0 disables.
    merge_diameter_um: float
    # [50] Two section-sized components merge only if touching (gap <= touch_um). Active only with size_frac > 0.
    merge_touch_um: float
    # [0] min(area)/median component area at or below which a pair counts as fragment + body. 0 disables both
    # the touch rule above and the fragment reach below. Off by default: on a slide whose median component
    # is itself a fragment, any useful value catches nearly every component (27 -> 42 sections, measured).
    merge_size_frac: float
    # [1.4] Ceiling on a merged section's area as a multiple of the slide's median SECTION area. On two of the three
    # reviewed chips without fragment overrides true sections sat within 1.12x of their median (1.18x on the third); the
    # over-merge this guards against was 1.74x. Fragment unions are exempt, which a torn chip needs: its
    # largest true section is itself 1.74x. 0 disables.
    merge_max_area_mult: float
    # Fragment = the two GROUPS being joined, min(group area) / median component area <= size_frac. So a satellite
    # attached to one body cannot bridge it into another; the price is that pieces of one torn section which pair
    # up first (e.g. a 2x2 tear) can exceed size_frac as halves and then rejoin only by touch. Raise size_frac or
    # use merge_absorb_frac for such a slide; the review figure shows the split.
    # Extended reach for fragment pairs only: a torn-off satellite can sit further from its body (90-177 um)
    # than the nearest true neighbours sit from each other (168 um), so no distance alone separates them.
    # Set per slide, never globally -- fragmenting is a mounting fact about one slide. [0] 0 disables.
    merge_frag_reach_um: float
    # Opt-in, per run (0 < frac < 1): after merging, every section smaller than this fraction of the LARGEST
    # section joins the nearest section at or above it, at any distance -- there is no reach limit, by design,
    # so a stray piece anywhere on the slide ends up in some section. For slides known to carry one or a few large sections, where
    # satellites otherwise survive as sections of their own: their opposite-side gap trips the diameter cap,
    # the unmerged specks drag the median section to speck size, and the ceiling then refuses every union
    # with the body. Off by default because size cannot tell a speck from a small real section (a barnyard
    # chip's small strips beside larger sections), and no guard is relaxed instead. [0] 0 disables.
    merge_absorb_frac: float

    @classmethod
    def from_profile(cls, profile, **overrides):
        """Every field from the profile's sections.detect_<field>; an override that is not None wins. A field neither
        overridden nor declared refuses (ProfileRequired). An unknown override name refuses (TypeError)."""
        names = [f.name for f in fields(cls)]
        bad = sorted(set(overrides) - set(names))
        if bad:
            raise TypeError(f"DetectParams.from_profile: unknown field(s) {bad}")
        prof = profiles.load(profile)
        return cls(**{n: overrides[n] if overrides.get(n) is not None else prof.get(MOD, "detect_" + n) for n in names})

    @classmethod
    def from_values(cls, values=None, **overrides):
        """A DetectParams from a mapping keyed sections.detect_<field> (a Parameter-file module or a cartoagent-lite `sections` profile
        fragment; an entry may be a bare value or {"value": ...}), then `overrides` by field name; an override that is
        not None wins. A field neither gives stays None (refused when a step reads it). An unknown override name
        refuses (TypeError)."""
        names = [f.name for f in fields(cls)]
        bad = sorted(set(overrides) - set(names))
        if bad:
            raise TypeError(f"DetectParams.from_values: unknown field(s) {bad}")
        values = values or {}

        def val(n):
            if overrides.get(n) is not None:
                return overrides[n]
            v = values.get("detect_" + n)
            return v.get("value") if isinstance(v, dict) else v
        return cls(**{n: val(n) for n in names})


def _need(p, *names):
    for n in names:
        if getattr(p, n) is None:
            raise MissingParam("detect_" + n, f"DetectParams.{n}")


def _setting(explicit, key, arg=None, profile=None):
    """An explicit value wins; else the profile's sections.<key>; neither refuses (MissingParam). No built-in default."""
    if explicit is not None:
        return explicit
    try:
        return profiles.load(profile).get(MOD, key)
    except profiles.ProfileRequired as e:
        raise MissingParam(key, arg, MOD, e.profile_name, e.profile_path) from None


def _need_deps():
    if not HAVE_DEPS:
        sys.exit("cartoagent_lite.sections needs numpy and scipy")


_MASK = ("min_count", "open_px", "close_px", "fill_holes")
_PATH_FIELDS = {
    "density": _MASK + ("erode_px", "min_area_um2", "row_gap_um"),
    "extent": ("extent_thresh", "open_px", "close_px", "fill_holes", "min_area_um2", "core_ratio", "row_gap_um"),
    "points": ("open_px", "close_px", "fill_holes", "erode_px", "min_area_um2", "row_gap_um"),
    "merge": (),
}


def merge_fields(p):
    """The DetectParams fields merge_by_gap reads under p's own switches (merge_gap_um 0 reads nothing else; < 0 adds
    merge_min_jump; merge_size_frac > 0 adds merge_touch_um)."""
    if p.merge_gap_um is None or p.merge_gap_um == 0:
        return ("merge_gap_um",)
    out = ["merge_gap_um"] + (["merge_min_jump"] if p.merge_gap_um < 0 else [])
    out += ["merge_max_area_mult", "merge_size_frac", "merge_frag_reach_um", "merge_diameter_um", "merge_absorb_frac"]
    if p.merge_size_frac:
        out.append("merge_touch_um")
    return tuple(out)


def check_params(p, path):
    """Raise MissingParam for the first field `path` reads that p does not give, before any work starts. path:
    'density' (single-signal identify), 'extent' (two-signal identify), 'points' (point_sections: min_count is fixed
    at 1 there) or 'merge' (merge_by_gap / pin only)."""
    if path not in _PATH_FIELDS:
        raise ValueError(f"check_params: path must be one of {sorted(_PATH_FIELDS)}, got {path!r}")
    _need(p, *_PATH_FIELDS[path])
    _need(p, *merge_fields(p))


# ------------------------------------------------------------------------------ 1-2 mask and split

def count_valley(density, bins=None, sigma=None, min_peak=None, depth=None, profile=None):
    """The floor from `count_valley_explain`, or None when it refuses (the reason is dropped; floor_from_valley keeps it)."""
    return count_valley_explain(density, bins, sigma, min_peak, depth, profile=profile)[0]


def count_valley_explain(density, bins=None, sigma=None, min_peak=None, depth=None, profile=None):
    """(floor, None) or (None, reason). bins / sigma / min_peak / depth: explicit, else the profile's
    sections.count_valley_<name>; neither refuses (MissingParam).
    A per-slide count floor read off the data: the lowest point of the smoothed
    log10-count density (non-empty bins) between the HIGHEST-COUNT qualifying group (tissue) and the next qualifying
    group below it. The floor is a suggestion a person confirms against the histogram, so every unclear case fails
    closed: None, with the reason, when no second group qualifies (one group, or a dip too shallow to separate two)
    or when the top group is ambiguous (below). Raises on a raster with no non-empty bin or with a non-finite value
    (inf / NaN would turn the density into NaN and read as "one group").

    The density is a kernel estimate in log10 space, not a fixed-bin histogram: each distinct value (integer
    rasters) or fine-histogram bin (float rasters) contributes a Gaussian whose width is at least `sigma` / `bins`
    of the log range and, for integer counts, at least the log gap to the next integer -- otherwise the empty space
    between 1, 2 and 3 reads as valleys and one Poisson group splits in two. The grid extends past the data range,
    so a group sitting at the lowest or highest value is a peak like any other. Ties: a flat valley floor gives its
    first (lowest-count) point.

    Why not one fixed floor or Otsu: a whole-chip export can carry three groups -- isolated specks (1-10 counts),
    the diffuse lawn over the bare chip, and tissue -- and a two-class split (Otsu) can land between specks and lawn
    or inside the lawn's shoulder, letting chip area back into the mask. Picking the two HEAVIEST groups fails the
    same way: when specks + lawn outweigh tissue the cut lands between specks and lawn and the lawn passes as tissue.
    Tissue is the top-count group whatever its share, so the floor sits directly below it. A slide already cut to
    the tissue outline has ONE group; there is nothing to remove, and any count floor then cuts real low-count tissue
    (it removed 41% of one such section). None makes the caller say so instead of masking.

    A group qualifies when its basin holds >= `min_peak` of the non-empty bins OR >= `min_peak` of the molecules
    (sum of counts); both shares are counted from the data (each value falls in the basin whose grid span holds its
    log). A group under both shares is ignored. The valley must fall below `depth` x the smaller of the two peaks (a
    shallow dip is sampling noise inside one group, not a second group). Merging compares a merged group's TALLEST
    tip with the next peak (the lowest point anywhere between them against `depth` x the smaller of those two), the
    same test the final floor uses -- so a small bump bridging two large groups is absorbed by one of them and does
    not chain them into one group.

    Ambiguous top group (refused): when fewer than `min_peak` of the non-empty bins sit in the top group's SPAN --
    from the low point under it up, i.e. exactly the bins the floor would keep -- and a group below it holds
    >= `min_peak` of the bins in its own span (spans split the bins at the low point between consecutive
    qualifying groups, so an ignored fragment, such as one isolated tail value of the tissue, counts with the group
    it sits against instead of vanishing). Such a top group qualified on molecules only. Two slides give this same
    histogram: a small section (3 % of bins) above the chip lawn, and a small cluster of very hot hexagons (artefact,
    a dense fragment: 0.5 % of bins, 8 % of molecules) above real tissue. The data alone cannot tell them apart -- the
    shape is scale-free, and a lawn can hold as many molecules as tissue -- and reading the hot cluster as tissue drops
    almost all real tissue, so the rule refuses rather than guess; the person reads the histogram and passes
    min_count. A top group that qualifies on bins gets its floor whatever lies below it (specks + lawn heavy +
    tissue at 5 % of bins), and so does a molecule-only top group with no bin-qualifying group below it.

    Known limits: tissue with two densities (a sparse tissue plus a dense organ, each its own qualifying group)
    puts the floor under the DENSE group and drops the sparse tissue; and a hot cluster large enough to hold
    >= `min_peak` of the bins is read as tissue (5 % of bins at 15,000 counts above 50 % tissue at 1,500 keeps only
    the cluster). Both look like "tissue above background" in the histogram; check the mask against the image."""
    bins = _setting(bins, "count_valley_bins", "bins", profile)
    sigma = _setting(sigma, "count_valley_sigma", "sigma", profile)
    min_peak = _setting(min_peak, "count_valley_min_peak", "min_peak", profile)
    depth = _setting(depth, "count_valley_depth", "depth", profile)
    d = np.asarray(density, float)
    if not np.isfinite(d).all():
        raise SectionsError(f"count_valley: the raster has {int((~np.isfinite(d)).sum())} non-finite value(s) "
                            "(inf / NaN); clean or clip it before reading a floor")
    d = d[d > 0]
    if not d.size:
        raise SectionsError("count_valley: the raster has no non-empty bin")
    integer = bool(np.all(d == np.round(d)))
    if integer:                                    # one kernel per distinct count, as wide as the gap to its neighbours
        u, w = np.unique(d, return_counts=True)
        loc = np.log10(u)
        gap = np.log10((u + 0.5) / np.maximum(u - 0.5, 0.5 * u))
    else:
        w, e = np.histogram(np.log10(d), bins=10 * bins)
        loc = (e[:-1] + e[1:]) / 2
        keep = w > 0
        w, loc, gap = w[keep], loc[keep], np.zeros(keep.sum())
    span = max(loc.max() - loc.min(), 0.1)
    h = np.maximum(sigma * span / bins, gap)
    g = np.linspace(loc.min() - 3 * h.max(), loc.max() + 3 * h.max(), 4 * bins)
    f = np.zeros_like(g)
    for i in range(0, len(loc), 4096):            # chunks keep a large float raster's memory flat
        l, ww, hh = loc[i:i + 4096, None], w[i:i + 4096, None], h[i:i + 4096, None]
        f += (ww / hh * np.exp(-0.5 * ((g - l) / hh) ** 2)).sum(0)
    pk = [i for i in range(1, len(g) - 1) if f[i] >= f[i - 1] and f[i] > f[i + 1]]
    # A group's basin runs between the low points either side of its peak; bin and molecule shares come from the
    # values that fall in it (a wide kernel at low integer counts is short but can hold half the bins).
    cut = [0] + [p + int(np.argmin(f[p:q + 1])) for p, q in zip(pk, pk[1:])] + [len(g) - 1]
    which = np.searchsorted(g[cut[1:-1]], np.log10(d))
    nbin = np.bincount(which, minlength=len(pk)) / d.size
    mol = np.bincount(which, weights=d, minlength=len(pk)) / d.sum()
    # Neighbouring peaks with a shallow dip between them (the same `depth` test) are ONE group split by sampling noise
    # -- a sparse tissue group shows two tips -- so they merge (taller tip kept, shares summed) before qualifying;
    # otherwise "the top group" would be half of the tissue and its twin the "group below".
    grp = []                                       # [tip, bin share, molecule share], ascending in count
    for j, p in enumerate(pk):
        if grp:
            r = grp[-1][0]
            if f[r + int(np.argmin(f[r:p + 1]))] > depth * min(f[r], f[p]):
                grp[-1] = [r if f[r] >= f[p] else p, grp[-1][1] + nbin[j], grp[-1][2] + mol[j]]
                continue
        grp.append([p, nbin[j], mol[j]])
    q = [x for x in grp if x[1] >= min_peak or x[2] >= min_peak]
    if len(q) < 2:
        return None, (f"one count group (no second group holds >= {min_peak:.0%} of the bins or of the molecules): "
                      "no floor")
    # The ambiguity test reads each qualifying group's SPAN, not its own basin: consecutive qualifying groups split the
    # bins at their mutual low point, so a non-qualifying fragment (one isolated tail value of the tissue forms its own
    # tip) is credited to the group it sits against instead of vanishing from every share. The top group's span is
    # then exactly the bins the floor keeps -- the quantity the refusal protects.
    ks = [x[0] + int(np.argmin(f[x[0]:y[0] + 1])) for x, y in zip(q, q[1:])]
    side = np.searchsorted(g[ks], np.log10(d), side="right")
    sbin = np.bincount(side, minlength=len(q))
    smol = np.bincount(side, weights=d, minlength=len(q)) / d.sum()
    if sbin[-1] < min_peak * d.size and any(sbin[i] >= min_peak * d.size for i in range(len(q) - 1)):
        return None, (f"ambiguous: a small high-count group ({sbin[-1]:,} of {d.size:,} non-empty bins = "
                      f"{sbin[-1] / d.size:.2%}, {smol[-1]:.1%} of molecules) sits above a larger group; it may be a "
                      "small section or a cluster of hot hexagons above the tissue. Read the histogram")
    a, b = q[-2][0], q[-1][0]                      # q ascends in count: tissue on top, the next group below it
    k = ks[-1]
    if f[k] > depth * min(f[a], f[b]):
        return None, "the dip below the top-count group is too shallow to separate two groups: no floor"
    return float(10 ** g[k]), None


def floor_from_valley(density, bins=None, sigma=None, min_peak=None, depth=None, profile=None):
    """The count floor for `tissue_mask` read off the raster (count_valley_explain): integer counts are ceiled to the
    next whole count (which keeps the same bins); a float raster keeps the float floor. Raises NoFloor with the reason
    and what to do when the valley rule refuses."""
    r = np.asarray(density)
    t, why = count_valley_explain(r, bins, sigma, min_peak, depth, profile=profile)
    if t is None:
        raise NoFloor(f"--min-count-auto: {why}. Look at the count histogram of the non-empty bins: "
                      "one group (an export already cut to the tissue looks like this) means no count mask, since a "
                      "floor would only cut low-count tissue; if you see a background group, read the valley off the "
                      "histogram and pass it with --min-count (without --min-count-auto).")
    return int(np.ceil(t)) if np.issubdtype(r.dtype, np.integer) or np.all(r == np.round(r)) else t


def tissue_mask(density, p):
    """Threshold, then opening removes shot noise and closing fills pinholes."""
    _need(p, *_MASK)
    m = density >= p.min_count
    if p.open_px:
        m = ndimage.binary_opening(m, np.ones((p.open_px, p.open_px)))
    if p.close_px:
        m = ndimage.binary_closing(m, np.ones((p.close_px, p.close_px)))
    if p.fill_holes:
        m = ndimage.binary_fill_holes(m)
    return m


def _disk(r):
    y, x = np.ogrid[-r:r + 1, -r:r + 1]
    return (x * x + y * y) <= r * r


_CROSS = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], bool) if HAVE_DEPS else None


def _regrow(seeds, mask):
    """Grow eroded seed labels back out to fill `mask` without merging them. Runs to convergence (the fill is
    monotone over a finite mask): the original 200-iteration cap silently truncated long thin appendages."""
    lab = seeds.copy()
    while True:
        # 4-connected growth, matching the labelling: a square footprint crossed diagonal-only contacts and
        # handed a component whose seed eroded away to its diagonal neighbour.
        nxt = np.where(mask & (lab == 0), ndimage.maximum_filter(lab, footprint=_CROSS), lab)
        if np.array_equal(nxt, lab):
            return lab
        lab = nxt


def label_components(mask, p):
    """4-connectivity: diagonal-only contact is a sampling artefact at a boundary, and 8-connectivity
    would fuse neighbours."""
    _need(p, "erode_px")
    struct = ndimage.generate_binary_structure(2, 1)
    if p.erode_px:
        lab, _ = ndimage.label(ndimage.binary_erosion(mask, _disk(p.erode_px)), structure=struct)
        return _regrow(lab, mask)
    return ndimage.label(mask, structure=struct)[0]


def label_by_extent(extent, cores, um_per_bin, p):
    """Outline from `extent` (an image-derived tissue mask: no diffuse transcript lawn, no shredding),
    separation from `cores` (a nuclei/cell-centroid mask: nuclei stop at the section boundary).

    An extent component is split only where it holds two or more cores of COMPARABLE size (>= core_ratio
    of its largest). A detached appendage is a few percent of its parent; two touching sections are within
    a factor of a few. The ratio is scale-free, which matters because absolute fragment and neighbour
    distances disagree between slides. A component holding no qualifying core survives whole, and the split
    is resolved strictly inside the component. Pieces below min_area_um2 are dropped.
    """
    _need(p, "min_area_um2", "core_ratio")
    struct = ndimage.generate_binary_structure(2, 1)
    core_lab, n_core = ndimage.label(cores, struct)
    core_area = np.bincount(core_lab.ravel(), minlength=n_core + 1) * um_per_bin ** 2
    ext_lab, n_ext = ndimage.label(extent, struct)
    out = np.zeros_like(ext_lab)
    nxt = 0
    for t in range(1, n_ext + 1):
        comp = ext_lab == t
        if comp.sum() * um_per_bin ** 2 < p.min_area_um2:
            continue
        inside = np.unique(core_lab[comp])
        inside = inside[inside > 0]
        if len(inside) > 1:
            inside = inside[core_area[inside] >= p.core_ratio * core_area[inside].max()]
        if len(inside) <= 1:
            nxt += 1
            out[comp] = nxt
            continue
        seed = np.where(comp & np.isin(core_lab, inside), core_lab, 0)
        _, idx = ndimage.distance_transform_edt(seed == 0, return_indices=True)
        claim = np.where(comp, seed[idx[0], idx[1]], 0)
        for c in inside:
            piece = claim == c
            if piece.sum() * um_per_bin ** 2 < p.min_area_um2:
                continue
            nxt += 1
            out[piece] = nxt
    return out


# ------------------------------------------------------------------------------ 4 number

def extract(lab, um_per_bin, min_area_um2):
    """Geometry per label in um (centroid over the label's own pixels), dropping labels below the floor."""
    n = int(lab.max())
    if n == 0:
        return []
    cents = ndimage.center_of_mass(lab > 0, lab, list(range(1, n + 1)))
    areas = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    out = []
    for i, (sl, (cy, cx), a) in enumerate(zip(ndimage.find_objects(lab), cents, areas), start=1):
        if sl is None or a * um_per_bin ** 2 < min_area_um2:
            continue
        ys, xs = sl
        out.append(dict(label=i, area_um2=float(a) * um_per_bin ** 2,
                        # pixel [r, c] spans [c, c + 1) x [r, r + 1) bins, so its centre is at (c + 0.5, r + 0.5)
                        centroid_x_um=(float(cx) + 0.5) * um_per_bin, centroid_y_um=(float(cy) + 0.5) * um_per_bin,
                        bbox_x_min_um=xs.start * um_per_bin, bbox_x_max_um=xs.stop * um_per_bin,
                        bbox_y_min_um=ys.start * um_per_bin, bbox_y_max_um=ys.stop * um_per_bin))
    return out


def number(recs, row_gap_um, prefix="S"):
    """Row-major ids: sort by centroid y, start a new band wherever consecutive centroids jump by more than
    `row_gap_um`, then sort each band by x. Adds section_id, row_band, col_in_row."""
    if not recs:
        return []
    row_gap_um = _setting(row_gap_um, "detect_row_gap_um", "row_gap_um")
    recs = sorted(recs, key=lambda r: r["centroid_y_um"])
    bands, band = [], [recs[0]]
    for prev, cur in zip(recs, recs[1:]):
        if cur["centroid_y_um"] - prev["centroid_y_um"] > row_gap_um:
            bands.append(band)
            band = []
        band.append(cur)
    bands.append(band)
    out, k = [], 0
    for bi, b in enumerate(bands, start=1):
        for ci, r in enumerate(sorted(b, key=lambda r: r["centroid_x_um"]), start=1):
            k += 1
            out.append(dict(r, section_id=f"{prefix}{k:02d}", row_band=bi, col_in_row=ci))
    return out


def relabel(lab, numbered):
    """Raster of 1-based ORDERED ids (matching section_id), so downstream code indexes it directly."""
    remap = np.zeros(int(lab.max()) + 1, dtype=np.int32)
    for i, r in enumerate(numbered, start=1):
        remap[r["label"]] = i
    return remap[lab]


def assign_points(sec, x_um, y_um, um_per_bin):
    """Section index (1-based, the order of section_id) for every point, the nearest section for points that
    fall outside all of them: tissue edges trimmed by the opening, components dropped under min_area_um2,
    background. For per-point consumers that must not lose thin edge structures to label 0. Coordinates are
    in the raster's frame (bin = floor(coord / um_per_bin)); points beyond the raster clip to its edge."""
    if not sec.any():
        raise SectionsError("no sections to assign points to")
    x_um, y_um = np.asarray(x_um, dtype=float), np.asarray(y_um, dtype=float)
    if x_um.shape != y_um.shape or not (np.isfinite(x_um).all() and np.isfinite(y_um).all()):
        raise SectionsError("x and y must be finite and the same shape")
    _, (iy, ix) = ndimage.distance_transform_edt(sec == 0, return_indices=True)
    gy = np.clip((y_um // um_per_bin).astype(np.int64), 0, sec.shape[0] - 1)
    gx = np.clip((x_um // um_per_bin).astype(np.int64), 0, sec.shape[1] - 1)
    return sec[iy[gy, gx], ix[gy, gx]]


# ------------------------------------------------------------------------------ 3 merge

def component_gaps(lab, um_per_bin):
    """(n+1, n+1) shortest edge-to-edge distances between labels, in um; row/col 0 unused."""
    n = int(lab.max())
    g = np.full((n + 1, n + 1), np.inf)
    for i in range(1, n + 1):
        mi = lab == i
        if not mi.any():
            continue
        di = ndimage.distance_transform_edt(~mi)
        for j in range(i + 1, n + 1):
            mj = lab == j
            if mj.any():
                g[i, j] = g[j, i] = float(di[mj].min() * um_per_bin)
    return g


def gap_threshold(gaps, min_jump):
    """Per-slide merge distance from the valley in nearest-neighbour gaps: cut at the largest
    MULTIPLICATIVE jump. Within-section and between-section scales differ between slides by a factor
    (one slide's sections sat >= 660 um apart, another's interquartile 75-177 um), so no global threshold
    works. Returns 0.0 (merge nothing on distance) when no jump reaches `min_jump`. A slide with no split
    sections can still show a jump, so the review stays the check. min_jump is required
    (DetectParams.merge_min_jump, sections.detect_merge_min_jump): no built-in default."""
    min_jump = _setting(min_jump, "detect_merge_min_jump", "min_jump")
    nn = [r[np.isfinite(r)].min() for r in gaps[1:, 1:] if np.isfinite(r).any()]
    if len(nn) < 2:
        return 0.0
    nn = np.sort(np.array(nn))
    ratios = nn[1:] / np.maximum(nn[:-1], 1e-9)
    k = int(np.argmax(ratios))
    if ratios[k] < min_jump:
        return 0.0
    return float((nn[k] + nn[k + 1]) / 2)


def merge_by_gap(lab, um_per_bin, p, gaps=None, areas=None, _ceiling=True):
    """Single-linkage merge of labels closer than the threshold, candidate pairs in increasing-gap order,
    ties broken by label id: deterministic for a given numbering, and `identify` numbers geometrically, which
    the pin fixture freezes. A union is refused when
      - the group's diameter would pass merge_diameter_um (stops chaining through),
      - the merged area would pass merge_max_area_mult x median section area (fragment unions exempt),
      - both sides are section-sized and not touching (only when merge_size_frac > 0).
    "Fragment" is judged on the two GROUPS being joined, so a satellite already attached to one body cannot
    carry it into another. With merge_absorb_frac > 0, small leftovers then join the nearest kept section.
    `areas` (index 1..n) lets a caller supply real areas when `lab` is a one-pixel-per-label stand-in.
    Returns (merged raster with labels 1..m, threshold used)."""
    _need(p, *merge_fields(p))
    n = int(lab.max())
    if p.merge_gap_um == 0:              # merging off means off, fragment reach included
        return lab, 0.0
    if gaps is None:
        gaps = component_gaps(lab, um_per_bin)
    t = gap_threshold(gaps, p.merge_min_jump) if p.merge_gap_um < 0 else p.merge_gap_um
    if areas is None:
        area = np.bincount(lab.ravel(), minlength=n + 1).astype(float) * um_per_bin ** 2
    else:
        area = np.asarray(areas, dtype=float)
    live = area[1:][area[1:] > 0]
    med = float(np.median(live)) if live.size else 0.0

    # The ceiling needs the SECTION scale, which only exists after a merge: pass 1 merges without it.
    ceiling = 0.0
    if _ceiling and p.merge_max_area_mult:
        pass1, _ = merge_by_gap(lab, um_per_bin, p, gaps, area, _ceiling=False)
        sums = {}
        for c in range(1, n + 1):
            m = pass1[lab == c]
            if m.size:
                sums[int(m[0])] = sums.get(int(m[0]), 0.0) + area[c]
        if sums:
            ceiling = float(np.median(list(sums.values()))) * p.merge_max_area_mult

    def is_frag(a, b):
        return bool(p.merge_size_frac) and med > 0 and min(area[a], area[b]) / med <= p.merge_size_frac

    parent = list(range(n + 1))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    members = {i: {i} for i in range(1, n + 1)}
    reach = max(t, p.merge_frag_reach_um)
    cand = sorted((float(gaps[i, j]), i, j)
                  for i in range(1, n + 1) for j in range(i + 1, n + 1)
                  if gaps[i, j] <= reach and (gaps[i, j] <= t or (p.merge_frag_reach_um and is_frag(i, j))))
    for g, i, j in cand:
        ri, rj = find(i), find(j)
        if ri == rj:
            continue
        ga, gb = sum(area[k] for k in members[ri]), sum(area[k] for k in members[rj])
        frag = bool(p.merge_size_frac) and med > 0 and min(ga, gb) / med <= p.merge_size_frac
        if g > t and not frag:                    # admitted on fragment reach, but no longer a fragment
            continue
        if p.merge_size_frac and med > 0 and g > p.merge_touch_um and not frag:
            continue
        union = members[ri] | members[rj]
        if ceiling and ga + gb > ceiling and not frag:
            continue
        if p.merge_diameter_um and max((gaps[a, b] for a, b in itertools.combinations(union, 2)
                                        if np.isfinite(gaps[a, b])), default=0.0) > p.merge_diameter_um:
            continue
        parent[ri] = rj
        members[rj] = members.pop(ri) | members[rj]
    if p.merge_absorb_frac and _ceiling:          # final pass only; pass 1 just estimates the section scale
        if not 0 < p.merge_absorb_frac < 1:
            raise SectionsError(f"merge_absorb_frac must be in (0, 1), got {p.merge_absorb_frac}")
        garea = {r: sum(area[k] for k in m) for r, m in members.items()}
        floor = p.merge_absorb_frac * max(garea.values())
        kept = [r for r in members if garea[r] >= floor]
        for r in [r for r in members if garea[r] < floor]:
            g, tgt = min((min(gaps[a, b] for a in members[r] for b in members[k]), k) for k in kept)
            if np.isfinite(g):                    # roots only: kept roots stay roots, so find() stays valid
                parent[r] = tgt
    roots = {r: k for k, r in enumerate(sorted({find(i) for i in range(1, n + 1)}), start=1)}
    remap = np.zeros(n + 1, dtype=np.int32)
    for i in range(1, n + 1):
        remap[i] = roots[find(i)]
    return remap[lab], t


def merge_components(gaps, areas, um_per_bin, p):
    """Replay the merge on a frozen fixture (gaps + areas, no raster). merge_by_gap reads `lab` only for
    the label count and the final relabel, so one pixel per component is a faithful stand-in -- provided
    the REAL areas come along (areas derived from the stand-in would make every area rule vacuous).
    Returns {displayed component id: merged group id}."""
    n = len(gaps) - 1
    lab = np.arange(1, n + 1, dtype=np.int32).reshape(1, n)
    merged, _ = merge_by_gap(lab, um_per_bin, p, np.asarray(gaps), np.asarray(areas))
    return {c: int(merged[0, c - 1]) for c in range(1, n + 1)}


def pairwise_agreement(truth, got):
    """Score a grouping against the reviewed one over every component pair. A count is not a test: two
    partitions can share a count with different identities (27 sections at 94.24 % pairwise, measured,
    when a fixture was keyed on raw rather than displayed ids). Both arguments map component -> group.
    Returns (agreeing pairs, total pairs, list of disagreeing (i, j))."""
    if set(truth) != set(got):
        raise SectionsError(f"component sets differ: {sorted(set(truth) ^ set(got))}")
    bad = [(i, j) for i, j in itertools.combinations(sorted(truth), 2)
           if (truth[i] == truth[j]) != (got[i] == got[j])]
    total = len(truth) * (len(truth) - 1) // 2
    return total - len(bad), total, bad


def groups_to_map(groups, n):
    """Reviewed multi-component groups (displayed ids) -> {component: group}; unnamed components stand alone."""
    m = {}
    for gi, g in enumerate(groups, start=1):
        for c in g:
            if c in m or not 1 <= c <= n:
                raise SectionsError(f"component {c} repeated or outside 1..{n}")
            m[c] = gi
    nxt = len(groups)
    for c in range(1, n + 1):
        if c not in m:
            nxt += 1
            m[c] = nxt
    return m


# ------------------------------------------------------------------------------ 1-4 together

def identify(um_per_bin, p, density=None, extent=None, cores=None, prefix="S"):
    """Steps 1-4. Pass `density` (single-signal path) or `extent` + `cores` (two-signal path; `extent` is a
    covered-fraction raster thresholded at extent_thresh, `cores` a count raster thresholded at 1).

    Components are numbered exactly as the review figure prints them (extract, then number) BEFORE the merge,
    and the fixture written by `write_detection` is keyed on those ids. Reviewers group the ids they can see; a fixture
    keyed on raw label order has the right count and the wrong identities.

    Returns dict: components / sections rasters (ordered ids), component / section rows (sections carry a
    `components` list), gaps, areas (index 0 unused), threshold."""
    if (density is None) == (extent is None or cores is None):
        raise SectionsError("pass density, or extent and cores")
    check_params(p, "density" if density is not None else "extent")
    if density is not None:
        lab = label_components(tissue_mask(density, p), p)
    else:
        ext = ndimage.binary_fill_holes(extent >= p.extent_thresh)
        if not ext.any():
            raise SectionsError("extent raster is empty at extent_thresh")
        lab = label_by_extent(ext, tissue_mask(cores, replace(p, min_count=1)), um_per_bin, p)
    comp_rows = number(extract(lab, um_per_bin, p.min_area_um2), p.row_gap_um, prefix="C")
    if not comp_rows:
        raise SectionsError("no components above min_area_um2")
    comp = relabel(lab, comp_rows)
    n = len(comp_rows)
    gaps = component_gaps(comp, um_per_bin)
    areas = np.bincount(comp.ravel(), minlength=n + 1).astype(float) * um_per_bin ** 2
    merged, t = merge_by_gap(comp, um_per_bin, p, gaps, areas)
    sec_rows = number(extract(merged, um_per_bin, 0.0), p.row_gap_um, prefix=prefix)
    sec = relabel(merged, sec_rows)
    for i, r in enumerate(comp_rows, start=1):
        r["section"] = int(sec[comp == i][0])
    for i, r in enumerate(sec_rows, start=1):
        r["components"] = [c for c, cr in enumerate(comp_rows, start=1) if cr["section"] == i]
    return dict(components=comp, sections=sec, component_rows=comp_rows, section_rows=sec_rows,
                gaps=gaps, areas=areas, threshold=t)


def detect(um_per_bin, p, density=None, extent=None, cores=None, prefix="S", min_count_auto=False, valley=None,
           profile=None):
    """`identify`, optionally with the count floor read off the density raster (min_count_auto: p.min_count must then
    be None, and `valley` gives count_valley's bins / sigma / min_peak / depth; a value it lacks comes from the profile's
    sections.count_valley_<name>). Every value is checked before the floor is read. Raises NoFloor when the valley rule
    refuses. Returns identify's dict plus `params` (the DetectParams used) and `min_count_auto` (the floor read, or
    None)."""
    floor = None
    if min_count_auto:
        if density is None:
            raise SectionsError("min_count_auto reads a density raster (the two-signal path takes its outline from extent)")
        if p.min_count is not None:
            raise SectionsError("min_count_auto and min_count both set the floor; pass one")
        valley = dict(valley or {})
        unknown = sorted(set(valley) - set(VALLEY_KEYS))
        if unknown:
            raise TypeError(f"detect: unknown valley key(s) {unknown}")
        prof = profiles.load(profile)
        valley = {k: _setting(valley.get(k), "count_valley_" + k, k, prof) for k in VALLEY_KEYS}
        check_params(replace(p, min_count=1), "density")
        floor = floor_from_valley(density, **valley)
        p = replace(p, min_count=floor)
    res = identify(um_per_bin, p, density=density, extent=extent, cores=cores, prefix=prefix)
    res.update(params=p, min_count_auto=floor)
    return res


# ------------------------------------------------------------------------------ hexagon lattice (tissue domains)

def hexagon_sections(xy_um, pitch_um, ids=None, gap_um=None, min_mm2=None, small_slide_share=None, profile=None):
    """Section id 0..S-1 for every hexagon of a lattice: `identify` on a hexagon-count raster, then `assign_points`,
    then a size fold.

    gap_um / min_mm2: explicit, else the profile's sections.hexagon_gap_um / hexagon_min_mm2; neither refuses
    (MissingParam). small_slide_share (explicit, else sections.hexagon_small_slide_share) is needed only when no piece
    reaches min_mm2: missing, that case refuses. The DetectParams of this path are fixed by this function (no opening, a disk closing, a fixed merge
    distance, every cap off), not read from the detect_* values.

    xy_um (N, 2) hexagon centres in micrometres; pitch_um the lattice pitch. ids: optional (N,) caller-supplied
    section ids; an id >= 0 wins (that hexagon keeps the caller's grouping and is never merged or folded), -1
    leaves the hexagon to detection. Caller sections come first in the result (ascending caller id), detected
    sections after them, largest first (hexagon count, ties to the first hexagon): the order the per-section null
    draws of the tissue-domain pipeline consume (a different order gives different draws).

    The raster (single-signal path): hexagon count per bin at um_per_bin = pitch_um, so every
    bin under an unbroken lattice holds at least one hexagon; tissue = >= 1 hexagon (min_count 1). No opening
    (it shreds thin ribbons). Closing with a DISK of odd diameter >= gap_um / pitch_um + 1
    bins bridges glass up to about gap_um in every direction (a square reaches ~1.4x farther along its diagonal:
    45-degree glass of ~150 um was bridged), and the fixed merge threshold gap_um + pitch_um (bin centre to bin
    centre, Euclidean: glass plus one hexagon) rejoins what the closing did not. `tissue_mask` keeps its square
    for the Stereo-seq path; the disk is applied here and handed to `identify` as an already-closed mask. The diameter
    cap, the area ceiling and the gap-valley threshold are off: a section here is tissue not separated by more than
    gap_um of glass, transitively, whatever its size. Components under min_mm2 (mask area) are dropped before the merge
    and their hexagons reach the nearest section through assign_points (this also keeps the O(n^2) gap matrix to
    the large pieces). After assignment, a detected section whose HEXAGON area (count x sqrt(3)/2 pitch^2) is
    under min_mm2 folds into the section of its nearest hexagon in a section at or over it (detected or the
    caller's). With no free piece at or over min_mm2: if a caller section is at or over it, every free hexagon
    joins its nearest hexagon in such a caller section (detection is skipped: lowering the floor would turn
    every speck into a component, and the gap matrix grows with the square of their count, only for all of
    them to fold anyway); if none is (a slide of small sections), the floor becomes the small-slide share of
    the largest piece's mask area, for detection and the fold alike: pieces of comparable size stay sections,
    specks fold. One tissue section returns all zeros."""
    prof = profiles.load(profile)
    gap_um = float(_setting(gap_um, "hexagon_gap_um", "gap_um", prof))
    min_mm2 = float(_setting(min_mm2, "hexagon_min_mm2", "min_mm2", prof))
    if small_slide_share is None:                           # read now; required only below
        small_slide_share = prof.get(MOD, "hexagon_small_slide_share", default=profiles.UNMEASURED)
    xy = np.asarray(xy_um, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all():
        raise SectionsError("xy_um must be a finite (N, 2) array with N > 0")
    pitch_um = float(pitch_um)
    if not pitch_um > 0:
        raise SectionsError(f"pitch_um must be > 0, got {pitch_um}")
    pin_ids = np.full(len(xy), -1, dtype=np.int64) if ids is None else np.asarray(ids, dtype=np.int64)
    if pin_ids.shape != (len(xy),) or (pin_ids < -1).any():
        raise SectionsError("ids: one id per hexagon, >= 0 to pin it, -1 to detect")
    cal = np.unique(pin_ids[pin_ids >= 0])
    lab = np.searchsorted(cal, pin_ids).astype(np.int64)    # caller sections 0..len(cal)-1
    free = np.where(pin_ids < 0)[0]
    if not len(free):
        return lab
    um = pitch_um                                           # um per bin
    hex_mm2 = (3 ** 0.5 / 2) * pitch_um ** 2 / 1e6
    k = 2 * int(np.ceil(gap_um / (2 * um))) + 1             # odd closing diameter, >= gap / bin + 1 bins
    pad = k + 2                                             # binary closing erodes at the raster edge
    rel = xy[free] - (xy[free].min(0) - pad * um)
    gx, gy = (rel[:, 0] // um).astype(np.int64), (rel[:, 1] // um).astype(np.int64)
    dens = np.zeros((int(gy.max()) + pad + 1, int(gx.max()) + pad + 1), np.int32)   # [y, x]
    np.add.at(dens, (gy, gx), 1)
    # Isotropic closing (disk, not tissue_mask's square), then fill; identify gets the closed mask as its density.
    m = ndimage.binary_fill_holes(ndimage.binary_closing(dens >= 1, _disk(k // 2)))
    # This path's own parameters, not dataset values: every bin with a hexagon is tissue, the mask is already closed, a
    # fixed merge distance (gap + one hexagon), every cap and fragment rule off. The fields this path never reads are None
    # (extent_thresh / core_ratio: the two-signal path only; merge_min_jump: only when merge_gap_um < 0; merge_touch_um:
    # only when merge_size_frac > 0), so a change that started reading one fails loudly. row_gap_um only numbers the
    # detected sections inside `identify`: with every cap off the merge is the connected components of the fixed-distance
    # graph (order-free), assign_points takes the nearest section pixel (label-free), and the detected sections are
    # renumbered below largest first (ties: first hexagon), so no row_gap_um value can change the result; inf = one band.
    p = DetectParams(min_count=1, open_px=0, close_px=0, fill_holes=False, erode_px=0, min_area_um2=min_mm2 * 1e6,
                     row_gap_um=math.inf, extent_thresh=None, core_ratio=None,
                     merge_gap_um=gap_um + pitch_um, merge_min_jump=None, merge_diameter_um=0.0, merge_touch_um=None,
                     merge_size_frac=0.0, merge_max_area_mult=0.0, merge_frag_reach_um=0.0, merge_absorb_frac=0.0)
    cal_big = np.bincount(lab[pin_ids >= 0], minlength=len(cal)) * hex_mm2 >= min_mm2
    areas = np.bincount(label_components(m, p).ravel())[1:] * um ** 2
    if not any(a >= p.min_area_um2 for a in areas):
        if cal_big.any():                                   # every free piece is a speck: join the big caller sections
            ok = np.where((pin_ids >= 0) & cal_big[lab])[0]
            _, j = cKDTree(xy[ok]).query(xy[free])
            lab[free] = lab[ok][j]
            return np.unique(lab, return_inverse=True)[1].astype(np.int64)
        # no piece reaches min_mm2 (a slide of small sections): the floor becomes the small-slide share of the largest
        # piece, so pieces of comparable size are sections and glass specks fold into them (a zero floor made every
        # speck a section, quadratically slow)
        if profiles.is_unmeasured(small_slide_share):
            raise MissingParam("hexagon_small_slide_share", "small_slide_share", MOD, prof.name, prof.path)
        min_mm2 = small_slide_share * float(areas.max()) / 1e6
        p = replace(p, min_area_um2=min_mm2 * 1e6)
    r = identify(um, p, density=m.astype(np.int32))
    det = assign_points(r["sections"], rel[:, 0], rel[:, 1], um).astype(np.int64) - 1
    lab[free] = len(cal) + det
    big = np.r_[cal_big, np.bincount(det, minlength=len(r["section_rows"])) * hex_mm2 >= min_mm2]
    if big.any() and not big.all():
        small = free[~big[lab[free]]]                       # detected hexagons only: caller sections never fold
        if len(small):
            ok = big[lab]
            _, j = cKDTree(xy[ok]).query(xy[small])
            lab[small] = lab[ok][j]
    lab = np.unique(lab, return_inverse=True)[1].astype(np.int64)   # compact; caller sections first
    nc = len(np.unique(pin_ids[pin_ids >= 0]))
    det = np.unique(lab[lab >= nc])
    if len(det) > 1:                                        # detected sections largest first
        cnt = np.bincount(lab, minlength=lab.max() + 1)
        first = np.full(lab.max() + 1, len(lab))
        np.minimum.at(first, lab, np.arange(len(lab)))
        order = sorted(det, key=lambda d: (-cnt[d], first[d]))
        remap = np.arange(lab.max() + 1)
        remap[order] = nc + np.arange(len(order))
        lab = remap[lab]
    return lab


# ------------------------------------------------------------------------------ points (hexagon or square lattice)

# The values below are arguments, else the profile's sections.<key> (pup / MOSTA values in brackets): point_bin_um [25]
# (point_sections' raster bin: the bin DetectParams' pixel values were fitted at); split_mult / split_disc_pitch / split_occ /
# split_core_ratio [3.0 / 5.5 / 0.9 / 0.5]; flag_frag_frac / flag_pair_mult / flag_reach_um [0.25 / 1.8 / 200]; lattice_share
# [0.8]. The comment below keeps their names (SPLIT_MULT = split_mult, ...) and their fitting record.
# split_touching: a section over SPLIT_MULT x the slide's median section (points) is opened on its own lattice (no binning, no
# smoothing). A core point's disc of SPLIT_DISC_PITCH pitches holds >= SPLIT_OCC of the section's 95th-percentile disc count; cores are
# adjacency components; >= 2 cores of >= SPLIT_CORE_RATIO x the largest (and >= min_area_um2) split it, every point to its nearest
# core. Fitted against two reviewed serial-section slides (one Stereo-seq, one Xenium): flat over 4.5-6.5 pitches, 3.5 lost one
# touching row; core ratio 0.25 / 0.5 split the same blocks. The trigger is load-bearing: at 2x / 3x the same blocks split, at 1.5x
# and with no trigger single sections with a real neck were cut (34 -> 36 and -> 44 sections on one reviewed slide), so a fused PAIR
# (~2x median) is not opened -- review_flags lists it instead. A coarser raster or a smoothed one bridged one-row glass gaps.
# review_flags: <= FRAG_FRAC / >= PAIR_MULT x a neighbour within FLAG_REACH_UM (um). point_sections: LATTICE_SHARE of points must
# have a nearest neighbour within 5 % of pitch_um, or the input is refused.


def _lattice_components(xy, pitch_um, keep):
    """Adjacency components (neighbours within 1.05 pitch) of the kept points; -1 elsewhere. 1.05 pitch is a lattice tolerance,
    not a dataset value: on a hexagonal or square lattice the next neighbour shell sits at sqrt(3) / sqrt(2) pitch, so any
    tolerance well under that gap gives the same graph (kept in code)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    idx = np.where(keep)[0]
    pr = cKDTree(xy[idx]).query_pairs(1.05 * pitch_um, output_type="ndarray")
    g = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(idx), len(idx)))
    out = np.full(len(xy), -1, np.int64)
    out[idx] = connected_components(g, directed=False)[1]
    return out


def split_touching(xy_um, sec, pitch_um, p=None, split_mult=None, split_disc_pitch=None, split_occ=None,
                   split_core_ratio=None, profile=None):
    """Split sections that are touching serial sections (split_*: explicit, else the profile's sections.split_<name>;
    neither refuses. p None = DetectParams.from_profile(profile), of which only min_area_um2 is read). A section over SPLIT_MULT x the median section (points) is opened on its
    native lattice: a core point's disc of SPLIT_DISC_PITCH pitches holds >= SPLIT_OCC of an interior point's count (the section's
    95th percentile), so necks and glass gaps narrower than the disc drop out; cores are adjacency components. With >= 2 cores of
    >= SPLIT_CORE_RATIO x the largest and >= p.min_area_um2, every point of the section goes to its nearest core; otherwise it stays
    whole (one large section with no neck does not split). Shapes in exact contact, with no glass between them, do not split. Needs a
    regular lattice at pitch_um (adjacency is 1.05 pitch): `point_sections` checks that before calling it.
    Returns ids 0..S'-1 (a split section keeps its id for one core; the others are appended): `point_sections` renumbers them."""
    prof = profiles.load(profile)
    SPLIT_MULT = _setting(split_mult, "split_mult", None, prof)
    SPLIT_DISC_PITCH = _setting(split_disc_pitch, "split_disc_pitch", None, prof)
    SPLIT_OCC = _setting(split_occ, "split_occ", None, prof)
    SPLIT_CORE_RATIO = _setting(split_core_ratio, "split_core_ratio", None, prof)
    if p is None:
        p = DetectParams.from_profile(prof)
    _need(p, "min_area_um2")
    sec = np.asarray(sec, np.int64).copy()
    cnt = np.bincount(sec)
    big = np.where(cnt > SPLIT_MULT * np.median(cnt[cnt > 0]))[0] if len(cnt) > 2 else []
    pt_um2 = lattice_cell_um2(xy_um, pitch_um)
    for s in big:
        m = np.where(sec == s)[0]
        P = xy_um[m]
        disc = cKDTree(P).query_ball_point(P, (SPLIT_DISC_PITCH + 0.25) * pitch_um, return_length=True)  # +0.25: off lattice radii
        core = _lattice_components(P, pitch_um, disc >= SPLIT_OCC * np.percentile(disc, 95))
        u, c = np.unique(core[core >= 0], return_counts=True)
        keep = u[(c >= SPLIT_CORE_RATIO * c.max()) & (c * pt_um2 >= p.min_area_um2)] if len(u) else u
        if len(keep) < 2:
            continue
        ok = np.isin(core, keep)
        h = core[ok][cKDTree(P[ok]).query(P)[1]]
        for k in np.unique(h)[1:]:
            sec[m[h == k]] = sec.max() + 1
    return np.unique(sec, return_inverse=True)[1].astype(np.int64)


def review_flags(xy_um, sec, pitch_um, flag_frag_frac=None, flag_pair_mult=None, flag_reach_um=None, profile=None):
    """Report-only flags for the review gate (flag_*: explicit, else the profile's sections.flag_<name>; neither refuses),
    each against the nearest other section within FLAG_REACH_UM edge to edge:
      possible_fragment      <= FRAG_FRAC x that neighbour's points: a torn piece? (series continuity: serial sections vary smoothly
                             in size). The same geometry was a real fragment on one reviewed slide and a real small section on another.
      possible_touching_pair >= PAIR_MULT x that neighbour's points: two serial sections fused? split_touching opens only sections over
                             SPLIT_MULT x the slide median, so a fused pair is not split.
      split_check_not_run    on a slide of <= 2 sections, every section: split_touching needs a slide median to judge "over
                             SPLIT_MULT x" against and opens nothing here, and with no third section the pair rule may have no peer,
                             so two serial sections fused by a strand would otherwise pass silently. No split rule exists for this
                             case (opening every section cut real necks, see SPLIT_MULT), so the reviewer checks it. Neighbour -1,
                             neighbour_n_points and gap_um None.
    Nothing is changed. To act on a fragment: pin a sections file in your own project, or re-run the point path
    with merge_frag_reach_um R and merge_size_frac F (both needed; the size rule gates the reach). Returns
    [(section, n_points, flag, neighbour, neighbour_n_points, gap_um)], sorted by section (split_check_not_run rows last)."""
    prof = profiles.load(profile)
    FRAG_FRAC = _setting(flag_frag_frac, "flag_frag_frac", None, prof)
    PAIR_MULT = _setting(flag_pair_mult, "flag_pair_mult", None, prof)
    FLAG_REACH_UM = _setting(flag_reach_um, "flag_reach_um", None, prof)
    sec = np.asarray(sec, np.int64)
    cnt = np.bincount(sec)
    S = len(cnt)
    unchecked = [(s, int(cnt[s]), "split_check_not_run", -1, None, None) for s in range(S)] if S <= 2 else []
    if S < 2:
        return unchecked
    trees = [cKDTree(xy_um[sec == s]) for s in range(S)]
    cen = np.array([xy_um[sec == s].mean(0) for s in range(S)])
    rad = np.array([np.sqrt(((xy_um[sec == s] - cen[s]) ** 2).sum(1)).max() for s in range(S)])
    near = []                                               # (section, neighbour, gap) within the reach
    for s in range(S):
        for o in range(s + 1, S):
            if np.hypot(*(cen[s] - cen[o])) - rad[s] - rad[o] > FLAG_REACH_UM + pitch_um:
                continue                                    # bounding circles already farther than the reach
            g = max(float(trees[o].query(xy_um[sec == s])[0].min()) - pitch_um, 0.0)   # centre to centre minus one spacing
            if g <= FLAG_REACH_UM:
                near += [(s, o, g), (o, s, g)]
    out = []
    for s in range(S):
        nb = sorted((g, o) for a, o, g in near if a == s)
        frag = nb[:1] if nb and cnt[s] <= FRAG_FRAC * cnt[nb[0][1]] else []    # nearest neighbour only
        peers = [(g, o) for g, o in nb if cnt[o] > FRAG_FRAC * cnt[s]]          # a pair is judged against sections, not its own fragments
        if frag:
            g, o = frag[0]
            out.append((s, int(cnt[s]), "possible_fragment", int(o), int(cnt[o]), round(g, 1)))
        elif peers and cnt[s] >= PAIR_MULT * cnt[peers[0][1]]:
            g, o = peers[0]
            out.append((s, int(cnt[s]), "possible_touching_pair", int(o), int(cnt[o]), round(g, 1)))
    return out + unchecked


def lattice_cell_um2(xy_um, pitch_um):
    """Area one lattice point stands for: a hexagon (sqrt(3)/2 pitch^2) on a hexagonal lattice, a square (pitch^2) on a square one.
    The type comes from the directions of the neighbour vectors at the pitch (all equal mod 60 deg on a hexagonal lattice, mod 90 deg
    on a square one: the 6th / 4th angular harmonic is ~1), so missing sites and rotation do not change it. Raises otherwise.
    Kept in code (lattice geometry, not dataset values): the cell areas, the 1.05-pitch neighbour radius and the harmonic cut
    0.9 / 0.5 (an exact lattice gives 1.0 for its own harmonic and ~0 for the other; the cut only has to separate the two)."""
    xy = np.asarray(xy_um, float)
    pick = np.arange(0, len(xy), max(1, len(xy) // 20000))
    pairs = [(i, j) for i, nb in zip(pick, cKDTree(xy).query_ball_point(xy[pick], 1.05 * pitch_um)) for j in nb if j != i]
    if not pairs:
        raise SectionsError(f"not a lattice at pitch {pitch_um} um: no point has a neighbour within 1.05 pitch")
    i, j = np.array(pairs).T
    th = np.arctan2(*(xy[j] - xy[i]).T[::-1])
    h6, h4 = (abs(np.exp(1j * k * th).mean()) for k in (6, 4))
    if h6 >= 0.9 and h4 < 0.5:
        return 3 ** 0.5 / 2 * pitch_um ** 2
    if h4 >= 0.9 and h6 < 0.5:
        return float(pitch_um) ** 2
    raise SectionsError(f"not a hexagonal or square lattice at pitch {pitch_um} um: neighbour-direction harmonics "
                        f"6th {h6:.2f}, 4th {h4:.2f}")


def point_sections(xy_um, pitch_um, p=None, point_bin_um=None, lattice_share=None, split_mult=None, split_disc_pitch=None,
                   split_occ=None, split_core_ratio=None, flag_frag_frac=None, flag_pair_mult=None, flag_reach_um=None,
                   profile=None):
    """Sections of a regular point lattice (punkst hexagon centres; hexagonal or square) at spacing pitch_um: `identify` on a
    point-count raster of max(point_bin_um, pitch) bins with min_count 1 (any point is tissue; the other DetectParams as given, the
    pixel ones in those bins), every point to its section (`assign_points`, never 0), then `split_touching`. Refuses a point set where
    fewer than lattice_share of the points have a nearest neighbour within 5 % of pitch_um (cell centroids: the lattice adjacency would
    cut single sections; rasterise them and use `detect`). Returns dict: section (N,) ids 0..S-1, result (identify's, for the pin
    fixture), components / sections rasters for the review figure (sections re-drawn from the points, the highest section id in a bin
    shared by two, so a split shows as one outline in two colours), um_per_bin, origin_um, threshold, n_components, cell_um2, flags
    (`review_flags`), and the rasters `write_points` saves: saved_sections (post-split, ids 1..S in the order of `section` + 1, one
    lattice point per bin, so assign_points on it reproduces `section`), saved_components (the components raster at that bin),
    saved_um_per_bin.

    Not interchangeable with `hexagon_sections` (above). That one is the tissue-domain detector: a fixed glass rule, caller
    ids, a size fold, and a section ORDER the per-section null draws consume. This one is the serial-section catalog tool for points:
    DetectParams' merge, the touching-pair split, review flags, row-major ids for review and `build_catalog`. Their ids and order
    differ on the same points; a caller must not switch one for the other.

    Values: every keyword in POINT_KEYS (sections.<name>) and the DetectParams fields of the 'points' path are required and
    checked before any work: explicit, else the profile (p None = DetectParams.from_profile(profile)); neither refuses
    (MissingParam). The 5 % nearest-neighbour tolerance stays in code: a lattice tolerance, far inside the gap to the next
    shell (sqrt(2) pitch)."""
    _need_deps()
    prof = profiles.load(profile)
    POINT_BIN_UM = _setting(point_bin_um, "point_bin_um", None, prof)
    LATTICE_SHARE = _setting(lattice_share, "lattice_share", None, prof)
    split = dict(split_mult=split_mult, split_disc_pitch=split_disc_pitch, split_occ=split_occ,
                 split_core_ratio=split_core_ratio)
    flags = dict(flag_frag_frac=flag_frag_frac, flag_pair_mult=flag_pair_mult, flag_reach_um=flag_reach_um)
    split = {k: _setting(v, k, None, prof) for k, v in split.items()}
    flags = {k: _setting(v, k, None, prof) for k, v in flags.items()}
    if p is None:
        p = DetectParams.from_profile(prof)
    p = replace(p, min_count=1)
    check_params(p, "points")
    xy = np.asarray(xy_um, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all():
        raise SectionsError("xy_um must be a finite (N, 2) array with N > 0")
    if not pitch_um > 0:
        raise SectionsError(f"pitch_um must be > 0, got {pitch_um}")
    nn = cKDTree(xy).query(xy[:: max(1, len(xy) // 20000)], k=2)[0][:, 1] if len(xy) > 1 else np.array([pitch_um])
    share = float(np.mean(np.abs(nn / pitch_um - 1) <= 0.05))
    if share < LATTICE_SHARE:
        raise SectionsError(f"not a regular lattice at pitch {pitch_um} um: {share:.0%} of points have a nearest neighbour "
                            f"within 5 % of it (median {np.median(nn):.3g} um; need {LATTICE_SHARE:.0%}). Check the pitch and "
                            f"the coordinate units per um; for cell centroids, rasterise and use detect")
    cell = lattice_cell_um2(xy, pitch_um) if len(xy) > 1 else 3 ** 0.5 / 2 * pitch_um ** 2
    um = max(POINT_BIN_UM, float(pitch_um))
    origin = xy.min(0) - 10 * um
    rel = xy - origin
    gx, gy = (rel[:, 0] // um).astype(np.int64), (rel[:, 1] // um).astype(np.int64)
    dens = np.zeros((int(gy.max()) + 11, int(gx.max()) + 11), np.int32)
    np.add.at(dens, (gy, gx), 1)
    r = identify(um, p, density=dens)
    sec = assign_points(r["sections"], rel[:, 0], rel[:, 1], um).astype(np.int64) - 1
    sec = split_touching(xy, sec, pitch_um, p, **split)
    rows = number([dict(label=s, centroid_x_um=float(xy[sec == s, 0].mean()), centroid_y_um=float(xy[sec == s, 1].mean()))
                   for s in range(int(sec.max()) + 1)], p.row_gap_um)
    order = np.empty(len(rows), np.int64)
    order[[r["label"] for r in rows]] = np.arange(len(rows))
    sec = order[sec]                                       # row-major ids, as `identify` numbers: independent of the input order
    ras = np.zeros_like(r["sections"])                     # sections as the points say, for the figure: in a bin two sections
    np.maximum.at(ras, (gy, gx), sec + 1)                  # share, the higher id is drawn
    # The saved raster: POST-split, final ids, at a bin of um / k <= pitch / 2, whose diagonal is under the lattice
    # spacing, so every lattice point has a bin to itself and assign_points on it returns each point's own id (the identify bin
    # cannot: a split runs through bins two sections share). Bins between points stay 0, so any other point (a molecule, a cell)
    # takes its nearest lattice point's section. Off-lattice points closer than the bin may share one (the later point's id is kept).
    k = int(np.ceil(2 * um / pitch_um))
    fu = um / k
    fine = np.zeros((ras.shape[0] * k, ras.shape[1] * k), np.int32)
    fine[(rel[:, 1] // fu).astype(np.int64), (rel[:, 0] // fu).astype(np.int64)] = sec + 1
    return dict(section=sec, result=r, components=r["components"], sections=ras, um_per_bin=um, origin_um=origin, cell_um2=cell,
                threshold=r["threshold"], n_components=len(r["component_rows"]), flags=review_flags(xy, sec, pitch_um, **flags),
                saved_sections=fine, saved_components=r["components"].repeat(k, 0).repeat(k, 1), saved_um_per_bin=fu)


# ------------------------------------------------------------------------------ 5 review

def inner_point(mask):
    """(row, col) of the mask's innermost pixel, where a label is drawn: a centroid can fall in a ring's hole
    or a C's mouth, on another outline."""
    return np.unravel_index(ndimage.distance_transform_edt(mask).argmax(), mask.shape)


def draw_review(ax, comp, sec, um_per_bin, title="", section_ids=None):
    """Draw the merge DECISION, not the result, on the axes `ax`: each section filled in one colour with a bold id +
    area, every pre-merge component outlined in black with its own small id. A merge reads as several outlines inside
    one colour -- exactly what the reviewer is asked to judge. Final labels alone cannot be checked: you can see a
    section is large, not that it swallowed three components. A section id with no pixel gets no label. Draws only;
    the caller owns the figure (review_figure saves a plain one)."""
    import matplotlib.pyplot as plt
    from matplotlib import colors as mcolors

    nc, ns = int(comp.max()), int(sec.max())
    section_ids = section_ids or [f"S{i:02d}" for i in range(1, ns + 1)]
    area = np.bincount(sec.ravel(), minlength=ns + 1) * um_per_bin ** 2
    base = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
    lut = np.ones((ns + 1, 4))
    for i in range(1, ns + 1):
        lut[i] = mcolors.to_rgba(base[(i - 1) % len(base)])
    ax.imshow(lut[sec], origin="lower", interpolation="nearest")
    for i in range(1, nc + 1):
        m = comp == i
        ax.contour(m.astype(float), levels=[0.5], colors="black", linewidths=0.6)
        cy, cx = inner_point(m)
        ax.text(cx, cy, str(i), fontsize=7, ha="center", va="center",
                bbox=dict(fc="white", ec="none", alpha=0.55, pad=0.4))
    # Section label above the section's top edge, so it never hides the component numbers
    # (with origin="lower" the top edge is the bbox's largest row).
    for i, sl in enumerate(ndimage.find_objects(sec), start=1):
        if sl is None:
            continue
        ys, xs = sl
        ax.text((xs.start + xs.stop) / 2, ys.stop + 1, f"{section_ids[i - 1]} · {area[i] / 1e6:.2f} mm²",
                color="white", fontsize=10, fontweight="bold", ha="center", va="bottom",
                bbox=dict(fc="black", ec="none", alpha=0.62, pad=1.2))
    ax.set_title(f"{title + ' — ' if title else ''}{ns} sections from {nc} components\n"
                 "filled colour = one section · black outline + small number = a pre-merge component\n"
                 "several outlines in one colour = those components were MERGED", fontsize=13)
    ax.set_xticks([])
    ax.set_yticks([])


def review_figure(comp, sec, um_per_bin, out_png, title="", section_ids=None):
    """The review figure (draw_review) as a plain PNG at `out_png`; returns `out_png`."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(15, 15))
    draw_review(ax, comp, sec, um_per_bin, title, section_ids)
    fig.tight_layout()
    fig.savefig(out_png, dpi=110, bbox_inches="tight")
    plt.close(fig)
    return out_png


# ------------------------------------------------------------------------------ 7 catalog

GEOM = ("centroid_x_um", "centroid_y_um", "bbox_x_min_um", "bbox_x_max_um",
        "bbox_y_min_um", "bbox_y_max_um", "area_um2")
EXCLUDED = ("debris", "unlabeled")


def merge_geometries(geoms):
    """Over-split detections of one reference section: bbox union, area sum, area-weighted centroid."""
    tot = sum(g["area_um2"] for g in geoms)
    return dict(
        centroid_x_um=sum(g["centroid_x_um"] * g["area_um2"] for g in geoms) / tot,
        centroid_y_um=sum(g["centroid_y_um"] * g["area_um2"] for g in geoms) / tot,
        bbox_x_min_um=min(g["bbox_x_min_um"] for g in geoms), bbox_x_max_um=max(g["bbox_x_max_um"] for g in geoms),
        bbox_y_min_um=min(g["bbox_y_min_um"] for g in geoms), bbox_y_max_um=max(g["bbox_y_max_um"] for g in geoms),
        area_um2=tot)


def build_catalog(section_rows, mapping_rows):
    """Detection ids -> persistent reference ids. `mapping_rows` (one per detection): detection, ref_id,
    status in {mapped, over-split, debris, unlabeled}, optional confidence / notes. Every detection must be
    mapped exactly once and every mapped detection must exist -- a missing row raises rather than vanishing.
    A reference id takes exactly one `mapped` detection (the others in its group are `over-split`), and an
    excluded row may not carry a ref_id, so a duplicated or discarded reference id raises too. Unlabeled
    tissue is never given an invented reference id. Returns (catalog rows, excluded rows)."""
    if not section_rows:
        raise SectionsError("no sections to catalog")
    by_id = {r["section_id"]: r for r in section_rows}
    seen, groups, excluded = set(), {}, []
    for m in mapping_rows:
        absent = {"detection", "status", "ref_id"} - set(m)
        if absent:
            raise SectionsError(f"mapping row lacks column(s) {sorted(absent)}: {m}")
        d, status = m["detection"], (m["status"] or "").strip()
        if d not in by_id:
            raise SectionsError(f"mapping names unknown detection {d}")
        if d in seen:
            raise SectionsError(f"detection {d} mapped twice")
        seen.add(d)
        if status in EXCLUDED:
            if str(m.get("ref_id") or "").strip():
                raise SectionsError(f"detection {d} is {status} but carries ref_id {m['ref_id']!r}")
            excluded.append(dict(detection=d, status=status, notes=m.get("notes") or ""))
            continue
        if status not in ("mapped", "over-split") or not str(m.get("ref_id") or "").strip():
            raise SectionsError(f"detection {d}: status {status!r} needs a ref_id, or use {EXCLUDED}")
        groups.setdefault(m["ref_id"].strip(), []).append(m)
    missing = sorted(set(by_id) - seen)
    if missing:
        raise SectionsError(f"detections with no mapping row: {missing}")
    for ref, ms in groups.items():
        n_mapped = sum((m["status"] or "").strip() == "mapped" for m in ms)
        if n_mapped != 1:
            raise SectionsError(f"ref_id {ref}: {n_mapped} 'mapped' rows "
                                f"({', '.join(m['detection'] for m in ms)}); mark extra pieces 'over-split'")
    out = []
    for ref, ms in groups.items():
        dets = [m["detection"] for m in ms]
        geom = merge_geometries([{k: float(by_id[d][k]) for k in GEOM} for d in dets])
        notes = [m.get("notes") or "" for m in ms]
        out.append(dict(ref_id=ref, source_detections=",".join(dets), is_merged=len(dets) > 1,
                        confidence=";".join(sorted({m.get("confidence") or "" for m in ms} - {""})),
                        **{k: round(v, 2) for k, v in geom.items()},
                        bbox_width_um=round(geom["bbox_x_max_um"] - geom["bbox_x_min_um"], 2),
                        bbox_height_um=round(geom["bbox_y_max_um"] - geom["bbox_y_min_um"], 2),
                        notes="; ".join(n for n in notes if n)))
    out.sort(key=lambda r: (not r["ref_id"].isdecimal(), int(r["ref_id"]) if r["ref_id"].isdecimal() else r["ref_id"]))
    return out, excluded


# ------------------------------------------------------------------------------ files (the command layer's writers)

def read_rows(path):
    """A TSV with a header row -> list of dicts (strings)."""
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_rows(path, rows, cols):
    """Rows -> TSV with the given columns (extra keys ignored; lists comma-joined, floats rounded to 2 decimals)."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (",".join(map(str, v)) if isinstance(v, list) else
                            round(v, 2) if isinstance(v, float) else v) for k, v in r.items()})
    return str(path)


def read_groups(path):
    """One reviewed multi-component group per line, comma-separated displayed component ids; # comments."""
    out = []
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                out.append(tuple(int(x) for x in line.replace(" ", "").split(",") if x))
    return out


_read_tsv = read_rows          # the names the command line and older callers use
_write_tsv = write_rows
_read_groups = read_groups


def read_points(path, x_col="1", y_col="2", units_per_um=None):
    """(N, 2) micrometre coordinates of a TSV / punkst hex file: column NAMES read the first row as a header; 0-based INDICES
    read every row as data (a punkst hex file has no header: key, x, y, ...). Only the columns up to x and y are split, so a
    wide hex file stays small. units_per_um (coordinate units per micrometre) is required (no profile lookup here; the
    `points` command reads it from the profile's thin_tier.units_per_um first): a half-micrometre file read as
    micrometres puts the points twice the lattice pitch apart."""
    if units_per_um is None:
        raise MissingParam("units_per_um")
    if not units_per_um > 0:
        raise SectionsError(f"units_per_um must be > 0, got {units_per_um}")
    if str(x_col).isdigit() != str(y_col).isdigit():
        raise SectionsError("x and y columns must both be names (header row) or both 0-based indices (no header)")
    with open(path) as f:
        lines = (l.rstrip("\r\n") for l in f)
        lines = (l for l in lines if l.strip() and not l.startswith("#"))
        if str(x_col).isdigit():
            ix, iy = int(x_col), int(y_col)
        else:
            header = next(lines, "").split("\t")
            if x_col not in header or y_col not in header:
                raise SectionsError(f"columns {x_col!r} / {y_col!r} not in the header {header[:8]}")
            ix, iy = header.index(x_col), header.index(y_col)
        n = max(ix, iy) + 1
        xy = [(float(r[ix]), float(r[iy])) for r in (l.split("\t", n) for l in lines)]
    if not xy:
        raise SectionsError(f"{path}: no data rows")
    return np.array(xy) / units_per_um


def out_path(out, name, folder=False):
    """Where an output file goes: <out>/<name> when `out` is a results folder, else <out>.<name> (`out` a prefix)."""
    return os.path.join(out, name) if folder else f"{out}.{name}"


def _make_parent(out, folder):
    if folder:
        os.makedirs(out, exist_ok=True)
    else:
        Path(out_path(out, "x")).parent.mkdir(parents=True, exist_ok=True)


def write_detection(res, out, um_per_bin, title="", folder=False, figure=None):
    """Write `detect` / `identify` results: components.tsv, sections.tsv, sections.npz (the pin fixture: everything a
    replay reads -- gaps, areas, um_per_bin, n -- keyed on displayed ids) and review.png, named <out>.<name> (`out` a
    prefix) or, with folder=True, <out>/<name> (`out` a results folder). `figure` draws the review figure, called as
    figure(components, sections, um_per_bin, png_path, title, section_ids) (default: review_figure). Returns
    {name: path}."""
    figure = figure or review_figure
    _make_parent(out, folder)
    cols = ["section_id", "row_band", "col_in_row", *GEOM]
    paths = dict(components=write_rows(out_path(out, "components.tsv", folder), res["component_rows"], cols + ["section"]),
                 sections=write_rows(out_path(out, "sections.tsv", folder), res["section_rows"], cols + ["components"]))
    paths["fixture"] = out_path(out, "sections.npz", folder)
    np.savez_compressed(paths["fixture"], components=res["components"],
                        sections=res["sections"], gaps=res["gaps"], areas=res["areas"],
                        um_per_bin=np.float64(um_per_bin), n=np.int32(len(res["component_rows"])),
                        threshold=np.float64(res["threshold"]))
    paths["review"] = figure(res["components"], res["sections"], um_per_bin, out_path(out, "review.png", folder), title,
                             [r["section_id"] for r in res["section_rows"]])
    return paths


def point_rows(xy_um, section, cell_um2, prefix="S"):
    """One row per section of a point set: section_id, section, n_points, area_um2 (points x cell area), centroid and
    bbox in um -- section_id + GEOM, what build_catalog reads."""
    rows = []
    for s in range(int(section.max()) + 1):
        q = xy_um[section == s]
        rows.append(dict(section_id=f"{prefix}{s + 1:02d}", section=s, n_points=len(q), area_um2=len(q) * cell_um2,
                         centroid_x_um=float(q[:, 0].mean()), centroid_y_um=float(q[:, 1].mean()),
                         bbox_x_min_um=float(q[:, 0].min()), bbox_x_max_um=float(q[:, 0].max()),
                         bbox_y_min_um=float(q[:, 1].min()), bbox_y_max_um=float(q[:, 1].max())))
    return rows


REVIEW_COLS = ("section", "section_id", "n_points", "flag", "neighbour", "neighbour_id", "neighbour_n_points", "gap_um")


def review_rows(flags, rows):
    """review_flags tuples -> rows with section ids (neighbour_id empty for split_check_not_run)."""
    return [dict(section=f[0], section_id=rows[f[0]]["section_id"], n_points=f[1], flag=f[2], neighbour=f[3],
                 neighbour_id=rows[f[3]]["section_id"] if f[3] >= 0 else "", neighbour_n_points=f[4], gap_um=f[5])
            for f in flags]


def write_points(xy_um, res, out, prefix="S", title="", folder=False, figure=None):
    """Write `point_sections` results: sections.txt (one section index per input point), sections.tsv (point_rows),
    sections_review.tsv (review_flags), sections.npz (the merge fixture, as write_detection writes it, with the POST-split
    rasters in the final ids at the finer saved bin plus origin_um, so assign_points on it agrees with sections.txt; pin
    reads gaps and areas only, so the bin does not change it) and review.png, named as write_detection names them
    (`folder`, `figure` likewise). Returns {name: path} plus rows and review_rows (the row dicts)."""
    figure = figure or review_figure
    _make_parent(out, folder)
    sec = res["section"]
    paths = dict(points=out_path(out, "sections.txt", folder))
    np.savetxt(paths["points"], sec, fmt="%d")
    rows = point_rows(np.asarray(xy_um, float), sec, res["cell_um2"], prefix)
    paths["sections"] = write_rows(out_path(out, "sections.tsv", folder), rows, list(rows[0]))
    review = review_rows(res["flags"], rows)
    paths["review_flags"] = write_rows(out_path(out, "sections_review.tsv", folder), review, list(REVIEW_COLS))
    r = res["result"]
    paths["fixture"] = out_path(out, "sections.npz", folder)
    np.savez_compressed(paths["fixture"], components=res["saved_components"], sections=res["saved_sections"],
                        gaps=r["gaps"], areas=r["areas"], um_per_bin=np.float64(res["saved_um_per_bin"]),
                        origin_um=np.asarray(res["origin_um"], np.float64), n=np.int32(res["n_components"]),
                        threshold=np.float64(res["threshold"]))
    paths["review"] = figure(res["components"], res["sections"], res["um_per_bin"], out_path(out, "review.png", folder),
                             title, [r["section_id"] for r in rows])
    return dict(paths, rows=rows, review_rows=review)


def pin(fixture, groups, p):
    """Step 6: replay the merge (DetectParams merge fields only) on a fixture written by write_detection / write_points and
    score it against the reviewed grouping (a groups file, or a list of tuples of displayed component ids) over every
    component pair. Returns dict: n_components, n_sections, n_reviewed, agree, pairs, disagree (list of
    {i, j, reviewed, merged} with 'same' / 'different')."""
    check_params(p, "merge")
    f = np.load(fixture)
    n = int(f["n"])
    truth = groups_to_map(read_groups(groups) if isinstance(groups, (str, os.PathLike)) else list(groups), n)
    got = merge_components(f["gaps"], f["areas"], float(f["um_per_bin"]), p)
    ok, tot, bad = pairwise_agreement(truth, got)

    def word(same):
        return "same" if same else "different"
    return dict(n_components=n, n_sections=len(set(got.values())), n_reviewed=len(set(truth.values())), agree=ok,
                pairs=tot, disagree=[dict(i=i, j=j, reviewed=word(truth[i] == truth[j]), merged=word(got[i] == got[j]))
                                     for i, j in bad])


def write_catalog(sections_tsv, mapping_tsv, out):
    """Step 7 on files: build_catalog(sections TSV, mapping TSV) -> `out` (TSV) and <out stem>.excluded.tsv.
    Returns dict: rows, excluded, catalog (path), excluded_path."""
    rows, excluded = build_catalog(read_rows(sections_tsv), read_rows(mapping_tsv))
    ex = os.path.splitext(str(out))[0] + ".excluded.tsv"
    return dict(rows=rows, excluded=excluded,
                catalog=write_rows(out, rows, list(rows[0]) if rows else ["ref_id"]),
                excluded_path=write_rows(ex, excluded, ["detection", "status", "notes"]))


# ------------------------------------------------------------------------------ CLI

def _add_params(ap, merge_only=False):
    for f in fields(DetectParams):
        if merge_only and not f.name.startswith("merge_"):
            continue                              # pin replays the merge only; mask flags would be ignored
        flag = "--" + f.name.replace("_", "-")
        hlp = f"default: the profile's {MOD}.detect_{f.name}"
        if f.type in (bool, "bool"):
            ap.add_argument(flag, type=lambda s: s.lower() in ("1", "true", "yes"), default=None, help=hlp)
        else:
            ap.add_argument(flag, type={"int": int, "float": float}.get(f.type, f.type), default=None, help=hlp)


def _params(a, profile=None):
    # None = flag not given: the profile's sections.detect_<field> (no profile and no flag refuses, ProfileRequired)
    return DetectParams.from_profile(profile, **{f.name: getattr(a, f.name, None) for f in fields(DetectParams)})


def cmd_detect(a):
    prof = profiles.load(a.profile)
    p = _params(a, prof)                                   # every value read before the raster (docs/profiles.md rule 3)
    if a.min_count_auto:
        p = replace(p, min_count=None)
    d = np.load(a.npz)
    try:
        res = detect(a.um_per_bin, p, density=d[a.density] if a.density else None,
                     extent=d[a.extent] if a.extent else None, cores=d[a.cores] if a.extent else None,
                     prefix=a.prefix, min_count_auto=a.min_count_auto, profile=prof)
    except NoFloor as e:
        sys.exit(str(e))
    if a.min_count_auto:
        print(f"--min-count-auto: valley below the highest-count group -> min_count {res['min_count_auto']:g}")
    paths = write_detection(res, a.out_dir, a.um_per_bin, a.title, folder=True)
    print(f"{len(res['component_rows'])} components -> {len(res['section_rows'])} sections "
          f"(merge threshold {res['threshold']:.0f} um) -> {a.out_dir}  review: {paths['review']}")


def cmd_points(a):
    if (a.units_per_um is not None and not a.units_per_um > 0) or not a.pitch_um > 0:
        raise SystemExit("--units-per-um and --pitch-um must be > 0")
    if a.min_count is not None:
        raise SystemExit("points: every point is tissue (min_count 1); --min-count does not apply")
    prof = profiles.load(a.profile)
    p = _params(a, prof)                                   # read before the points (docs/profiles.md rule 3)
    a.units_per_um = profiles.units_per_um(a.units_per_um, prof)   # flag, else thin_tier.units_per_um (no 1.0 default)
    xy = read_points(a.points, a.x_col, a.y_col, units_per_um=a.units_per_um)
    res = point_sections(xy, a.pitch_um, p, profile=prof)
    out = write_points(xy, res, a.out_dir, prefix=a.prefix, title=a.title, folder=True)
    rows = out["rows"]
    print(f"{len(xy):,} points: {res['n_components']} components -> {int(res['section'].max()) + 1} sections (merge "
          f"threshold {res['threshold']:.0f} um; touching sections split on the lattice) -> {a.out_dir}  "
          f"review: {out['review']}")
    for f in res["flags"]:
        if f[3] < 0:                                       # split_check_not_run: no neighbour
            print(f"  REVIEW {rows[f[0]]['section_id']} ({f[1]} points) {f[2]}: <= 2 sections, check by eye for a fused serial pair")
            continue
        print(f"  REVIEW {rows[f[0]]['section_id']} ({f[1]} points) {f[2]} of {rows[f[3]]['section_id']} ({f[4]} points, {f[5]} um away)")


def cmd_pin(a):
    r = pin(a.fixture, a.groups, _params(a, profiles.load(a.profile)))   # pin takes merge flags only; the rest from the profile
    print(f"{r['n_components']} components -> {r['n_sections']} sections (reviewed {r['n_reviewed']}); "
          f"pairwise {r['agree']}/{r['pairs']}")
    for x in r["disagree"]:
        print(f"  disagree: components {x['i']} and {x['j']} -- reviewed {x['reviewed']}, merged {x['merged']}")
    return 1 if r["disagree"] else 0


def cmd_catalog(a):
    r = write_catalog(a.sections, a.mapping, a.out)
    rows = r["rows"]
    print(f"{len(rows)} reference sections ({sum(x['is_merged'] for x in rows)} merged from over-splits), "
          f"{len(r['excluded'])} excluded -> {a.out}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="cartoagent_lite.sections", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("detect", help="steps 1-5: rasters -> components, sections, fixture, review figure")
    d.add_argument("--npz", required=True)
    g = d.add_mutually_exclusive_group(required=True)
    g.add_argument("--density", help="npz key of a count raster (single-signal path)")
    g.add_argument("--extent", help="npz key of a covered-fraction raster (two-signal path; needs --cores)")
    d.add_argument("--cores", help="npz key of a nuclei/cell-centroid count raster")
    d.add_argument("--um-per-bin", type=float, required=True)
    d.add_argument("--out-dir", required=True)
    d.add_argument("--prefix", default="S")
    d.add_argument("--title", default="")
    d.add_argument("--min-count-auto", action="store_true",
                   help="single-signal path: set --min-count from the count histogram (count_valley); refuses a "
                        "one-group raster")
    _add_params(d)
    d.set_defaults(min_count=None)                # None = not given, so an explicit --min-count 5 still conflicts
    profiles.add_cli_arg(d)
    pt = sub.add_parser("points", help="steps 1-5 on a regular point lattice (a punkst hex file): one section id per point")
    pt.add_argument("--points", required=True, help="TSV or punkst hex file (hexagonal or square lattice; not cell centroids)")
    pt.add_argument("--x-col", default="1", help="column name (header row) or 0-based index (no header); punkst hex: 1")
    pt.add_argument("--y-col", default="2", help="column name or 0-based index; punkst hex: 2")
    pt.add_argument("--units-per-um", type=float, default=None,
                    help="coordinate units per micrometre (default: the profile's thin_tier.units_per_um)")
    pt.add_argument("--pitch-um", type=float, required=True, help="the lattice spacing (hexagon pitch) in micrometres")
    pt.add_argument("--out-dir", required=True)
    pt.add_argument("--prefix", default="S")
    pt.add_argument("--title", default="")
    _add_params(pt)
    profiles.add_cli_arg(pt)
    pn = sub.add_parser("pin", help="step 6: replay the merge on a fixture against a reviewed grouping")
    pn.add_argument("--fixture", required=True)
    pn.add_argument("--groups", required=True)
    _add_params(pn, merge_only=True)
    profiles.add_cli_arg(pn)
    c = sub.add_parser("catalog", help="step 7: detection ids -> reference ids")
    c.add_argument("--sections", required=True)
    c.add_argument("--mapping", required=True)
    c.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    _need_deps()
    if a.cmd == "detect":
        if a.extent and not a.cores:
            ap.error("--extent needs --cores")
        if a.min_count_auto and not a.density:
            ap.error("--min-count-auto reads a --density raster (the two-signal path takes its outline from --extent)")
        if a.min_count_auto and a.min_count is not None:
            ap.error("--min-count-auto and --min-count both set the floor; pass one")
        return cmd_detect(a)
    if a.cmd == "points":
        return cmd_points(a)
    if a.cmd == "pin":
        return cmd_pin(a)
    return cmd_catalog(a)


if __name__ == "__main__":
    sys.exit(main())
