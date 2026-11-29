# Provenance: cartoagent-lite (new file). Adapted 2026-10-16 from earlier prototype code by the same author (not distributed): mixture tree / class cut / QC
#   scripts. The mask widening, candidate-blacklist and nuclear pile-up checks, and the seed / arm program comparisons. Dataset
#   switches, file names, program ids and gene lists removed; every lattice and unit is an argument. See PROVENANCE.tsv.
"""qc_checks — quality checks around a tissue-domain run: the tissue mask, a candidate gene blacklist, a nuclear pile-up check,
and program comparisons between fine-model seeds and between two runs.

  1 mask        hexagons with molecules >= a count FLOOR (the slide's count valley, a value you choose from the molecules-per-
                hexagon histogram; sections.count_valley(<molecules per hexagon>) -- the rule behind `sections detect
                --min-count-auto` -- suggests one, which a person still confirms against the histogram; no floor = one
                count group = no mask, refused), dilated by DILATE_HEX (2) hops on the 1.6-pitch hexagon pair graph
                (exact on a hex lattice: one hexagon -> 7 rows at 1 hop, 19 at 2; no square-grid raster), then the largest
                connected piece (ties: the piece with the lowest first row). write_mask / read_mask keep (x, y, keep) in hex-file
                order; apply_mask writes the on-mask rows of a punkst prep (hex file + meta n_units).
  2 features    filter_features writes a training feature subset (the fit's --features) without technical genes (a regex) and
                ruled blacklist genes (`drop`; an unknown name refuses).
  3 artefact    the candidate blacklist check, from one stream of the hex file. Per query gene: counts on / off the mask and the
                lawn ratio (share of all off-mask counts / share of all on-mask counts; ambient or artefact RNA is over-represented
                on the bare chip, a tissue gene reaches it at about its tissue share; NaN without off-mask rows). Then the gene's
                per-hexagon share (counts / the row's molecules) over on-mask rows against the REFERENCE artefact set (default
                Gm42418) and the PROLIFERATION set (default Mki67 + Top2a + Cenpf; both defaults are mouse symbols: on another
                species pass --reference and --proliferation), four ways: r_ Pearson; rho_ Spearman; wc_ Pearson inside each
                class of >= MIN_CLASS_HEX (50, --min-class-hex) on-mask rows, averaged weighted by class size (removes "both
                high in the same tissue"; NaN without classes); loc_ Pearson of each share minus its Gaussian-smoothed value
                (normalised convolution over occupied bins of pitch / 2, sigma = SMOOTH_UM um, --smooth-um; keeps fine-scale
                co-variation, drops regional trends). candidate = r_artefact >= r_floor and r_artefact - r_prolif >= R_MARGIN
                (0.1, --r-margin) and lawn_ratio > 1, where r_floor = R_ART_MIN (0.2, --r-art-min), raised to the largest
                positive r_artefact among the --controls genes (known biology) plus R_MARGIN when controls are given; an
                anti-correlated control does not raise it. REPORT-ONLY:
                nothing is dropped until a gene is ruled. assessable = lawn ratio, r_artefact and r_prolif all finite; an
                unassessable gene (no off-mask counts, e.g. a tissue-cut slide) reads candidate False, so read `assessable`
                before reading False as cleared. lawn_only = assessable, lawn_ratio > 1, r_artefact < r_floor: richer off tissue
                but not co-varying with the reference (another artefact route, or diffusion of abundant transcripts; read it,
                it is not a candidate). A reference or proliferation share that is constant on the mask refuses. lawn_ratios
                lists every gene's lawn ratio (>= LAWN_MIN_COUNTS counts, --lawn-min-counts), most lawn-enriched first. There is
                no default query list: the genes to check are always an argument. The five thresholds are starting values, not
                derived from a slide: SMOOTH_UM (180 um = 10 hexagons at an 18 um pitch) is the scale of the regional trends
                removed, so set it to the scale of the tissue's own gradients; MIN_CLASS_HEX and LAWN_MIN_COUNTS are counts, so
                scale them with the slide's depth. R_ART_MIN and R_MARGIN were set after looking at one MOSTA section
                (E16.5_E1S3: control Col2a1 0.194, fixed-list Camk1d 0.233) and a Pearson r on per-hexagon shares is not
                portable across depth or platform (control Malat1 reaches 0.233 on MOSTA E9.5): pass --controls so each run
                sets its own floor, and read r_floor.
  4 nuclear     optional, given a DAPI raster already in memory: nuclei = 256-bin Otsu on the Gaussian-smoothed (sigma 1 px) tissue
                pixels (> 0), opened 3 x 3. One registration shift (grid +-NUC_SHIFT_UM in NUC_STEP_UM steps) maximises the anchor
                gene's nuclear enrichment (default Malat1, nuclear-retained; mouse symbols, --anchor / --contrast elsewhere);
                the contrast gene (default Actb) is reported at that
                shift. Per gene: MIDs, share on nuclear pixels, enrichment = that share / the share of all reads (> 1 piles on
                nuclei, < 1 sits off them). A gene that piles on nuclei is nuclear-retained, not a lawn artefact.
  5 programs    program_match: Hungarian on the cosine of two models' programs over their shared genes (each program column / its
                sum, L2-normalised); `matched` = the number of assigned pairs with cosine >= the profile's qc_checks.program_cos_min (pup 0.8;
                no profile: UNMEASURED). seed_stability: each kept program of the first fine-model seed and its partner in every
                other seed; stable = kept with a partner (cosine >= program_cos_min) in >= qc_checks.seeds_min (pup 2) seeds,
                counting itself (no profile: refuses). kept_programs reads home_verdicts.tsv;
                compare_kept counts kept programs in both runs / one only, per tier and over any tier.

All coordinates are raw dataset units; pitch_raw = lattice_um x units_per_um.

Dataset profile (docs/profiles.md; user ruling 2026-10-27 "profile, not default"; docs/generalizable_gates.md): the values
quoted above (2 hops, the largest piece, Gm42418, Mki67 / Top2a / Cenpf, 180 um, 50, 1000, 0.2, 0.1, Malat1, Actb, 30 / 3 um,
cosine 0.8, 2 seeds) are no longer module defaults. They live in the declared profile's qc_checks fragment
(data/profiles/<name>/qc_checks.json, with their provenance; the pup and MOSTA profiles declare the former defaults verbatim).
An explicit argument / flag wins over the profile. With no profile:
  - a value a step needs to run (dilation hops, largest piece, the smoothing / class / count / correlation bars, the nuclear
    anchor and shift grid, the seed cosine and count) refuses with ProfileRequired naming qc_checks.<key>;
  - the artefact check's gene sets are optional: with no reference or no proliferation set declared, the correlations,
    r_floor, candidate and lawn_only are UNMEASURED (the TSV says UNMEASURED, ARTEFACT_DONE prints candidates=UNMEASURED),
    never False; counts and lawn ratios are still measured. The nuclear contrast gene is optional the same way;
  - program_match's `matched` is UNMEASURED without a cosine bar (pairs and cosines need none), and with no shared gene
    whatever the bar (nothing was compared).
Gate removal: `mask` prints `GATE qc_checks.mask_largest_piece ... removed N of M dilated rows` on stderr (no output file
changes).

Usage:
  python -m cartoagent_lite.qc_checks mask --hex H --pitch-um 18 [--units-per-um 1] --floor N --out mask.npz --profile P \\
      [--hops N] [--all-pieces] [--meta M --hex-out H2 --meta-out M2]
  python -m cartoagent_lite.qc_checks features --features F --out F2 [--regex R] [--drop g1 g2 ...]
  python -m cartoagent_lite.qc_checks artefact --hex H --features F --mask mask.npz --pitch-um 18 [--units-per-um 1] \\
      --query g1 g2 ... --profile P [--reference g ...] [--proliferation g ...] [--classes rows.npz] [--smooth-um U] \\
      [--min-class-hex N] [--lawn-min-counts N] [--r-art-min R] [--r-margin R] [--controls c1 c2 ...] \\
      --out artefact.tsv
  python -m cartoagent_lite.qc_checks nuclear --reads reads.tsv --dapi dapi.npy --um-per-px 0.3 --origin-um X Y --genes g1 ... \\
      --profile P [--anchor G] [--contrast G] [--y-up] --out nuclear.tsv
  python -m cartoagent_lite.qc_checks seeds --models m1 m2 m3 --homes h1 h2 h3 --k K --profile P [--tier fine] [--cos-min C] \\
      --out seeds.tsv
"""
import argparse
import json
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pandas as pd

from cartoagent_lite import profiles  # noqa: E402

# Every former module default (DILATE_HEX, REFERENCE, PROLIFERATION, SMOOTH_UM, MIN_CLASS_HEX, LAWN_MIN_COUNTS, R_ART_MIN,
# R_MARGIN, COS_MIN, SEEDS_MIN, NUC_ANCHOR, NUC_CONTRAST, NUC_SHIFT_UM, NUC_STEP_UM, tissue_mask's largest=True) now lives in
# the dataset profile's qc_checks fragment (module docstring; data/profiles/<name>/qc_checks.json). qc_checks reads none of
# them from code.
MOD = "qc_checks"
UNMEASURED = profiles.UNMEASURED


def _setting(explicit, profile, key, optional=False):
    """An explicit argument wins; else the profile's qc_checks.<key>. optional: UNMEASURED when undeclared (a detector input);
    otherwise an undeclared key refuses (ProfileRequired). No built-in default (docs/profiles.md)."""
    if explicit is not None:
        return explicit
    prof = profiles.load(profile)
    return prof.get(MOD, key, default=UNMEASURED) if optional else prof.get(MOD, key)


def _source(explicit, profile, key):
    """Where a setting came from, for GATE log lines: 'explicit' or the profile's provenance class."""
    if explicit is not None:
        return "explicit"
    return profiles.provenance_class(profiles.load(profile).provenance(MOD, key)) or "declared"


ARTEFACT_COLS = ["gene", "present", "counts_on", "counts_off", "lawn_ratio", "r_artefact", "rho_artefact", "wc_artefact",
                 "loc_artefact", "r_prolif", "rho_prolif", "wc_prolif", "loc_prolif", "assessable", "r_floor", "candidate",
                 "lawn_only"]


# ------------------------------------------------------------------ 1 mask ------------------------------------------
def hex_graph(xy, pitch_raw):
    """(indptr, indices): the symmetric 1.6-pitch pair graph of the rows xy (raw units; cartoagent_lite.thin_tier.pair_graph)."""
    from scipy.spatial import cKDTree
    from cartoagent_lite.thin_tier import pair_graph
    xy = np.asarray(xy, np.float64)
    assert xy.ndim == 2 and xy.shape[1] == 2 and len(xy), "xy: (N, 2) coordinates"
    assert np.isfinite(pitch_raw) and pitch_raw > 0, f"pitch_raw must be > 0, got {pitch_raw!r}"
    return pair_graph(cKDTree(xy), float(pitch_raw))


def _csr(adj):
    from scipy.sparse import csr_matrix
    ip, ix = adj
    n = len(ip) - 1
    return csr_matrix((np.ones(len(ix), np.int8), ix, ip), shape=(n, n))


def dilate(keep, adj, hops):
    """keep widened by `hops` breadth-first steps on the pair graph adj (hex_graph): a row joins when a neighbour is kept. Only
    rows of the graph (the hex file's rows) can join, so glass without hexagons is never filled. hops is required (the profile's
    qc_checks.mask_dilate_hex through tissue_mask)."""
    keep = np.asarray(keep, bool)
    A = _csr(adj)
    assert len(keep) == A.shape[0], f"keep has {len(keep)} rows, the graph {A.shape[0]}"
    assert int(hops) == hops and hops >= 0, f"hops must be a whole number >= 0, got {hops!r}"
    cur = keep.copy()
    for _ in range(int(hops)):
        cur = cur | (A @ cur.astype(np.int8) > 0)
    return cur


def largest_piece(keep, adj):
    """(keep restricted to its largest connected piece on adj, sizes of every piece descending). Ties: the piece holding the
    lowest row index. Nothing kept -> (all False, [])."""
    from scipy.sparse.csgraph import connected_components
    keep = np.asarray(keep, bool)
    idx = np.flatnonzero(keep)
    if not len(idx):
        return keep.copy(), []
    sub = _csr(adj)[idx][:, idx]
    _, lab = connected_components(sub, directed=False)
    sizes = np.bincount(lab)
    first = np.full(len(sizes), len(idx)); np.minimum.at(first, lab, np.arange(len(idx)))
    best = min(range(len(sizes)), key=lambda c: (-sizes[c], first[c]))
    out = np.zeros(len(keep), bool); out[idx[lab == best]] = True
    return out, sorted(sizes.tolist(), reverse=True)


def tissue_mask(tot, floor, xy, pitch_raw, hops=None, largest=None, profile=None, log=None):
    """(keep, report): rows with molecules tot >= floor, dilated by `hops` on the 1.6-pitch pair graph, then (largest) the largest
    connected piece. floor None (the slide has one count group, no valley) refuses: there is no mask to make. hops / largest:
    explicit, else the profile's qc_checks.mask_dilate_hex / mask_largest_piece; neither refuses (ProfileRequired). Report:
    hex_kept, counts_kept (molecules on the mask), counts_kept_share, seed_hex (rows at or above the floor), ring_hex (rows the
    dilation added that survive), ring_median_count, pieces (after dilation), largest_share (the largest piece's share of the
    dilated rows). log: when given, one GATE line with the rows the largest-piece rule removed (the report is unchanged)."""
    if floor is None:
        raise ValueError("one count group: no mask (no count valley in the molecules-per-hexagon histogram, so no floor)")
    hops_src, largest_src = _source(hops, profile, "mask_dilate_hex"), _source(largest, profile, "mask_largest_piece")
    hops = _setting(hops, profile, "mask_dilate_hex")
    largest = bool(_setting(largest, profile, "mask_largest_piece"))
    tot = np.asarray(tot, np.float64)
    assert len(tot) == len(xy), f"tot has {len(tot)} rows, xy {len(xy)}"
    assert np.isfinite(floor), f"floor must be finite, got {floor!r}"
    seed = tot >= float(floor)
    if not seed.any():
        raise ValueError(f"no row reaches the count floor {floor} (max {tot.max():g}): no mask")
    adj = hex_graph(xy, pitch_raw)
    wide = dilate(seed, adj, hops)
    keep, sizes = largest_piece(wide, adj) if largest else (wide, largest_piece(wide, adj)[1])
    ring = keep & ~seed
    rep = dict(n_rows=int(len(tot)), floor=float(floor), hops=int(hops), seed_hex=int(seed.sum()), hex_kept=int(keep.sum()),
               counts_kept=float(tot[keep].sum()), counts_kept_share=float(tot[keep].sum() / max(tot.sum(), 1e-12)),
               ring_hex=int(ring.sum()), ring_median_count=float(np.median(tot[ring])) if ring.any() else float("nan"),
               pieces=len(sizes), largest_share=float(sizes[0] / wide.sum()), largest=bool(largest))
    if log is not None:
        log(f"GATE qc_checks.mask_dilate_hex={hops} ({hops_src}) added {int((wide & ~seed).sum())} rows to {int(seed.sum())} at "
            f"the floor; GATE qc_checks.mask_largest_piece={largest} ({largest_src}) removed "
            f"{int(wide.sum() - keep.sum())} of {int(wide.sum())} dilated rows ({len(sizes) - 1 if largest else 0} other pieces)")
    return keep, rep


def write_mask(path, x, y, keep):
    """npz (x, y, keep) in hex-file order."""
    x, y, keep = np.asarray(x), np.asarray(y), np.asarray(keep, bool)
    assert len(x) == len(y) == len(keep), "x, y and keep must have one value per hex row"
    np.savez_compressed(path, x=x.astype(np.float64), y=y.astype(np.float64), keep=keep)
    return path


def read_mask(path, n):
    """keep (n,) bool from a write_mask npz; refuses a mask of another length (not this hex file's)."""
    z = np.load(path)
    for k in ("x", "y", "keep"):
        assert k in z.files, f"{path}: no `{k}` array (a qc_checks mask has x, y, keep)"
    keep = z["keep"].astype(bool)
    assert len(keep) == n, f"{path}: {len(keep)} mask rows, the hex file has {n}"
    return keep


def apply_mask(hex_in, meta_in, keep, hex_out, meta_out):
    """Write the on-mask rows of a punkst prep: the kept hex lines (order kept) and the meta with n_units updated. -> rows kept."""
    keep = np.asarray(keep, bool)
    meta = json.load(open(meta_in))
    if "n_units" in meta:
        assert int(meta["n_units"]) == len(keep), f"{meta_in}: n_units {meta['n_units']}, the mask has {len(keep)} rows"
    n = kept = 0
    with open(hex_in) as fi, open(hex_out, "w") as fo:
        for i, line in enumerate(fi):
            assert i < len(keep), f"{hex_in}: more rows than the mask's {len(keep)}"
            if keep[i]:
                fo.write(line); kept += 1
            n = i + 1
    assert n == len(keep), f"{hex_in}: {n} rows, the mask has {len(keep)}"
    meta["n_units"] = kept
    json.dump(meta, open(meta_out, "w"))
    return kept


# ------------------------------------------------------------------ 2 features --------------------------------------
def filter_features(features_in, features_out, regex=None, drop=()):
    """Write a training feature subset: every line of features_in except genes matching `regex` (re.search) or named in `drop`.
    Comment lines are kept, so the file stays a punkst features file. -> (kept names, dropped names). A `drop` name that is not a
    feature refuses (a misspelt blacklist would drop nothing silently)."""
    from cartoagent_lite.kit import read_features
    names = read_features(features_in)
    drop = set(drop)
    unknown = sorted(drop - set(names))
    if unknown:
        raise ValueError(f"{features_in}: drop names not among the features: {', '.join(unknown)}")
    pat = re.compile(regex) if regex else None
    kept, dropped = [], []
    with open(features_in) as fi, open(features_out, "w") as fo:
        for line in fi:
            if line.startswith("#"):
                fo.write(line); continue
            g = line.split("\t", 1)[0].rstrip("\n")
            if g in drop or (pat is not None and pat.search(g)):
                dropped.append(g)
            else:
                kept.append(g); fo.write(line)
    if not kept:
        raise ValueError(f"{features_in}: every feature was dropped (regex {regex!r}, {len(drop)} drop names)")
    return kept, dropped


# ------------------------------------------------------------------ 3 artefact --------------------------------------
def _pearson(a, b):
    a, b = np.asarray(a, np.float64), np.asarray(b, np.float64)
    if len(a) < 3 or a.std() == 0 or b.std() == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def _within(v, w, cls, min_hex):
    num = den = 0.0
    for c in np.unique(cls):
        j = cls == c
        n = int(j.sum())
        if c < 0 or n < min_hex:
            continue
        r = _pearson(v[j], w[j])
        if np.isnan(r):
            continue
        num += n * r; den += n
    return num / den if den else float("nan")


def _smoother(xy, bin_raw, sigma_bins):
    """Normalised-convolution smoother over occupied bins of size bin_raw: returns f(v) = v - the Gaussian-weighted mean of v
    around each row (rows sharing a bin are summed, never overwritten)."""
    from scipy import ndimage
    ix = np.floor((xy[:, 0] - xy[:, 0].min()) / bin_raw).astype(np.int64)
    iy = np.floor((xy[:, 1] - xy[:, 1].min()) / bin_raw).astype(np.int64)
    shape = (int(iy.max()) + 1, int(ix.max()) + 1)
    occ = np.zeros(shape); np.add.at(occ, (iy, ix), 1.0)
    socc = ndimage.gaussian_filter(occ, sigma_bins, mode="constant")

    def local(v):
        G = np.zeros(shape); np.add.at(G, (iy, ix), v)
        return v - (ndimage.gaussian_filter(G, sigma_bins, mode="constant") / np.maximum(socc, 1e-12))[iy, ix]
    return local


def _stream_counts(hexfile, keep, sel, n_features):
    """One pass over the hex file: (tot_on (F,), tot_off (F,) gene counts on / off the mask, mol (n_on,) molecules of each
    on-mask row, X (n_on, len(sel)) counts of the selected gene indices on each on-mask row, F)."""
    col = {g: j for j, g in enumerate(sel)}
    tot = {True: {}, False: {}}
    mol, rows = [], []
    n = 0
    with open(hexfile) as fh:
        for i, line in enumerate(fh):
            assert i < len(keep), f"{hexfile}: more rows than the mask's {len(keep)}"
            p = line.rstrip("\n").split("\t")
            on = bool(keep[i]); acc = tot[on]
            r = np.zeros(len(sel))
            for t in p[5:]:
                g, c = t.split(" ")
                g = int(g); c = int(c)
                acc[g] = acc.get(g, 0) + c
                if on and g in col:
                    r[col[g]] += c
            if on:
                m = int(p[4])
                assert m > 0, f"{hexfile} row {i}: on-mask row with {m} molecules"
                mol.append(m); rows.append(r)
            n = i + 1
    assert n == len(keep), f"{hexfile}: {n} rows, the mask has {len(keep)}"
    F = 1 + max([max(d) for d in tot.values() if d] + [0])
    assert F <= n_features, f"{hexfile}: gene index {F - 1} beyond the {n_features} features"
    on_v, off_v = np.zeros(F), np.zeros(F)
    for g, c in tot[True].items():
        on_v[g] = c
    for g, c in tot[False].items():
        off_v[g] = c
    return on_v, off_v, np.array(mol, np.float64), np.array(rows).reshape(len(mol), len(sel))


def artefact_check(hexfile, features, keep, xy, pitch_raw, query, reference=None, proliferation=None,
                   classes=None, smooth_um=None, units_per_um=None, min_class_hex=None,
                   r_art_min=None, r_margin=None, controls=(), log=print, return_totals=False, profile=None):
    """The candidate blacklist table (ARTEFACT_COLS, one row per query gene) from one stream of the hex file. keep: the mask in
    hex-file order; xy: the hex rows' raw coordinates; pitch_raw: the lattice pitch in raw units; classes: one class id per hex
    row (-1 = none; e.g. the `bed` of a region rows file) or None. A reference gene that is not a feature refuses; so does a
    proliferation set with no feature, and so does a reference or proliferation share that is constant on the mask (every r
    would be NaN and no gene could be a candidate). controls: known-biology genes; when given, the candidate floor is raised
    to max(r_art_min, the largest POSITIVE r_artefact over the present controls + r_margin): an artefact gene rises with
    the reference, so only controls that also rise with it set the floor (an anti-correlated control does not); a control
    absent from the features is logged.
    reference / proliferation / smooth_um / min_class_hex / r_art_min / r_margin: explicit, else the profile's qc_checks
    artefact_* keys; units_per_um: explicit, else the profile's thin_tier.units_per_um (read only when the check is measured,
    where the loc_ smoother needs it; neither refuses). The two gene sets are optional: when either is undeclared the check is UNMEASURED -- the r_ / rho_ / wc_ /
    loc_ columns, r_floor, candidate and lawn_only hold UNMEASURED (assessable False: nothing was assessed), counts and the
    lawn ratio are still measured, and the bars are not read. With both sets the bars are required (ProfileRequired).
    return_totals: also return (tot_on, tot_off), the per-gene counts on / off the mask (for
    lawn_ratios) -> (table, tot_on, tot_off, names)."""
    from scipy.stats import rankdata
    from cartoagent_lite.kit import read_features
    reference = _setting(None if reference is None else list(reference), profile, "artefact_reference_genes", optional=True)
    proliferation = _setting(None if proliferation is None else list(proliferation), profile, "artefact_proliferation_genes",
                             optional=True)
    measured = not (profiles.is_unmeasured(reference) or profiles.is_unmeasured(proliferation))
    if measured:                                         # read every bar before the stream (docs/profiles.md rule 3)
        smooth_um = _setting(smooth_um, profile, "artefact_smooth_um")
        r_art_min = _setting(r_art_min, profile, "artefact_r_art_min")
        r_margin = _setting(r_margin, profile, "artefact_r_margin")
        units_per_um = profiles.units_per_um(units_per_um, profile)   # the loc_ smoother's um scale (thin_tier.units_per_um)
        if classes is not None:
            min_class_hex = _setting(min_class_hex, profile, "artefact_min_class_hex")
    names = read_features(features)
    idx = {g: i for i, g in enumerate(names)}
    keep = np.asarray(keep, bool); xy = np.asarray(xy, np.float64)
    assert len(xy) == len(keep), f"xy has {len(xy)} rows, the mask {len(keep)}"
    assert keep.any(), "the mask keeps no row"
    query = list(query)
    assert query, "artefact_check: no query gene (there is no default list; name the genes to check)"
    controls = list(controls)
    if not measured:
        return _artefact_unmeasured(hexfile, names, idx, keep, query, reference, proliferation, controls, log, return_totals)
    for name, v in (("r_art_min", r_art_min), ("r_margin", r_margin)):
        if not np.isfinite(v) or not -1 <= v <= 2:
            raise ValueError(f"{name} must be a finite correlation threshold in [-1, 2], got {v}")
    if [g for g in controls if g not in idx]:
        log(f"artefact_check: control genes absent: {', '.join(g for g in controls if g not in idx)}")
    miss = [g for g in reference if g not in idx]
    if miss or not len(reference):
        raise ValueError(f"reference artefact gene(s) not among the features: {', '.join(miss) or '(none given)'}")
    prol = [g for g in proliferation if g in idx]
    if not prol:
        raise ValueError(f"no proliferation gene among the features ({', '.join(proliferation)})")
    if len(prol) < len(proliferation):
        log(f"artefact_check: proliferation genes absent: {', '.join(g for g in proliferation if g not in idx)}")
    sel = sorted({idx[g] for g in list(query) + list(reference) + prol + controls if g in idx})
    scol = {g: j for j, g in enumerate(sel)}
    tot_on, tot_off, mol, X = _stream_counts(hexfile, keep, sel, len(names))
    F = len(names)
    tot_on = np.pad(tot_on, (0, F - len(tot_on))); tot_off = np.pad(tot_off, (0, F - len(tot_off)))
    share = X / mol[:, None]
    fr = lambda genes: share[:, [scol[idx[g]] for g in genes]].sum(1)
    art, pro = fr(reference), fr(prol)
    for tag, v, genes in (("reference", art, reference), ("proliferation", pro, prol)):
        if not np.nanstd(v) > 0:
            raise ValueError(f"the {tag} share ({', '.join(genes)}) is constant on the mask: every r would be NaN")
    xy_on = xy[keep]
    lattice_um = float(pitch_raw) / float(units_per_um)
    local = _smoother(xy_on, float(pitch_raw) / 2.0, smooth_um / (lattice_um / 2.0))
    art_l, pro_l = local(art), local(pro)
    cls = None
    if classes is not None:
        classes = np.asarray(classes)
        assert len(classes) == len(keep), f"classes has {len(classes)} rows, the hex file {len(keep)}"
        cls = classes[keep].astype(np.int64)
    rk = lambda v: rankdata(v)
    s_on = tot_on / max(tot_on.sum(), 1e-12)
    s_off = tot_off / tot_off.sum() if tot_off.sum() else np.full(F, np.nan)
    def stats(g):
        k = idx[g]; v = share[:, scol[k]]; vl = local(v)
        lr = float(s_off[k] / s_on[k]) if s_on[k] > 0 else float("nan")
        d = dict(gene=g, present=True, counts_on=int(tot_on[k]), counts_off=int(tot_off[k]), lawn_ratio=lr)
        for tag, ref, refl in (("artefact", art, art_l), ("prolif", pro, pro_l)):
            d[f"r_{tag}"] = _pearson(v, ref)
            d[f"rho_{tag}"] = _pearson(rk(v), rk(ref))
            d[f"wc_{tag}"] = _within(v, ref, cls, min_class_hex) if cls is not None else float("nan")
            d[f"loc_{tag}"] = _pearson(vl, refl)
        return d
    r_floor = float(r_art_min)
    cr = [stats(g)["r_artefact"] for g in controls if g in idx]
    cr = [c for c in cr if np.isfinite(c) and c > 0]      # positive only (user ruling 2026-10-24)
    if cr:
        r_floor = max(r_floor, max(cr) + float(r_margin))
        log(f"artefact_check: candidate floor {r_floor:.3f} (max positive r_artefact over {len(cr)} controls {max(cr):.3f} "
            f"+ margin {r_margin}; minimum {r_art_min})")
    rows = []
    for g in query:
        if g not in idx:
            rows.append(dict(gene=g, present=False, assessable=False, r_floor=r_floor, candidate=False, lawn_only=False))
            continue
        d = stats(g); lr = d["lawn_ratio"]
        d["assessable"] = bool(np.isfinite(lr) and np.isfinite(d["r_artefact"]) and np.isfinite(d["r_prolif"]))
        d["r_floor"] = r_floor
        # 2026-10-24: the old rule (r_artefact > r_prolif and lawn > 1) flagged genes whose two correlations both sit near
        # zero (MOSTA E16.5_E1S3: Actb -0.002 vs -0.027, Col2a1 0.194 vs -0.018, both controls). A candidate now needs a real
        # co-variation with the reference and a clear margin over proliferation. NaN compares False: never a candidate.
        d["candidate"] = bool(d["r_artefact"] >= r_floor and d["r_artefact"] - d["r_prolif"] >= r_margin and lr > 1)
        d["lawn_only"] = bool(d["assessable"] and lr > 1 and d["r_artefact"] < r_floor)
        rows.append(d)
    T = pd.DataFrame(rows, columns=ARTEFACT_COLS)
    if return_totals:
        return T, tot_on, tot_off, names
    return T


UNMEASURED_COLS = [c for c in ARTEFACT_COLS if c.startswith(("r_", "rho_", "wc_", "loc_"))] + ["candidate", "lawn_only"]
assert "r_floor" in UNMEASURED_COLS


def _artefact_unmeasured(hexfile, names, idx, keep, query, reference, proliferation, controls, log, return_totals):
    """artefact_check with an undeclared reference or proliferation set: counts and lawn ratios per query gene; every
    correlation, r_floor, candidate and lawn_only UNMEASURED (the detector needs genes the dataset does not declare: not
    'found none'); assessable False."""
    which = [k for k, v in (("artefact_reference_genes", reference), ("artefact_proliferation_genes", proliferation))
             if profiles.is_unmeasured(v)]
    log(f"artefact_check: UNMEASURED: no {' / '.join(MOD + '.' + k for k in which)} declared (no profile, or the profile does "
        f"not declare them): correlations, r_floor, candidate and lawn_only are UNMEASURED; counts and lawn ratios only")
    sel = sorted({idx[g] for g in query + controls if g in idx})
    tot_on, tot_off, _, _ = _stream_counts(hexfile, keep, sel, len(names))
    F = len(names)
    tot_on = np.pad(tot_on, (0, F - len(tot_on))); tot_off = np.pad(tot_off, (0, F - len(tot_off)))
    s_on = tot_on / max(tot_on.sum(), 1e-12)
    s_off = tot_off / tot_off.sum() if tot_off.sum() else np.full(F, np.nan)
    rows = []
    for g in query:
        d = dict(gene=g, present=g in idx, assessable=False, **{c: UNMEASURED for c in UNMEASURED_COLS})
        if g in idx:
            k = idx[g]
            d.update(counts_on=int(tot_on[k]), counts_off=int(tot_off[k]),
                     lawn_ratio=float(s_off[k] / s_on[k]) if s_on[k] > 0 else float("nan"))
        rows.append(d)
    T = pd.DataFrame(rows, columns=ARTEFACT_COLS)
    if return_totals:
        return T, tot_on, tot_off, names
    return T


def lawn_ratios(tot_on, tot_off, genes, min_counts=None, profile=None):
    """Every gene with >= min_counts counts (on + off): counts and lawn ratio (off share / on share), most lawn-enriched first.
    No off-mask counts -> lawn_ratio NaN for every gene. min_counts: explicit, else the profile's
    qc_checks.artefact_lawn_min_counts; neither refuses."""
    min_counts = _setting(min_counts, profile, "artefact_lawn_min_counts")
    tot_on, tot_off = np.asarray(tot_on, np.float64), np.asarray(tot_off, np.float64)
    assert len(tot_on) == len(tot_off) == len(genes), "tot_on, tot_off and genes must have one value per gene"
    s_on = tot_on / max(tot_on.sum(), 1e-12)
    s_off = tot_off / tot_off.sum() if tot_off.sum() else np.full(len(genes), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        lr = np.where(s_on > 0, s_off / np.where(s_on > 0, s_on, 1), np.nan)
    ok = (tot_on + tot_off) >= min_counts
    T = pd.DataFrame(dict(gene=np.asarray(genes, object)[ok], counts_on=tot_on[ok].astype(np.int64),
                          counts_off=tot_off[ok].astype(np.int64), lawn_ratio=lr[ok]))
    return T.sort_values(["lawn_ratio", "gene"], ascending=[False, True], na_position="last", kind="mergesort").reset_index(drop=True)


# ------------------------------------------------------------------ 4 nuclear ---------------------------------------
def otsu(v):
    """256-bin Otsu threshold of the values v (the bin centre maximising the between-class variance)."""
    v = np.asarray(v, np.float64).ravel()
    assert len(v), "otsu: no values"
    h, e = np.histogram(v, 256); c = (e[:-1] + e[1:]) / 2; w = np.cumsum(h); m = np.cumsum(h * c); w1 = w[-1] - w
    mu0 = m / np.maximum(w, 1); mu1 = (m[-1] - m) / np.maximum(w1, 1); b = w * w1 * (mu0 - mu1) ** 2
    return float(c[np.argmax(b)])


def nuclear_pileup(rx_um, ry_um, rgene, rn, dapi, um_per_px, origin_um, genes, anchor=None, contrast=None,
                   shift_um=None, step_um=None, y_down=True, profile=None):
    """Where do a gene's reads pile up: on nuclei or not? -> (table, shift).

    reads: rx_um, ry_um (um), rgene (gene name per read row), rn (MIDs per read row). dapi: a 2-D raster already in memory, pixel
    (0, 0) at origin_um = (x0, y0) um; col = (x - x0) / um_per_px; row = (y - y0) / um_per_px when y_down (y grows down the
    image), else (y0 - y) / um_per_px (y grows up; origin = the top edge). The shift (dx, dy) um is ADDED to the read coordinates
    before the pixel lookup. Only reads at least shift_um inside the raster are used, so every shift sees the same reads.
    Nuclei: Otsu on the Gaussian-smoothed (sigma 1 px) tissue pixels (> 0), opened 3 x 3. The shift on the grid
    [-shift_um, shift_um] in step_um steps (first maximum in grid order) maximises the anchor's enrichment. Table per gene:
    gene, mids, nuclear_share, enrichment (nuclear share / all reads' nuclear share; NaN without reads). shift: dx, dy,
    anchor_enrichment (at the shift and unshifted), contrast_enrichment, nuclear_pixel_share, all_reads_share, n_reads_used.
    anchor / shift_um / step_um: explicit, else the profile's qc_checks.nuclear_anchor / nuclear_shift_um / nuclear_step_um;
    the anchor sets the registration, so an undeclared one refuses (ProfileRequired). contrast: explicit, else
    qc_checks.nuclear_contrast; undeclared -> contrast and contrast_enrichment are UNMEASURED.
    The image constants below (Gaussian sigma 1 px, 256-bin Otsu, 3 x 3 opening, tissue = smoothed signal > 0) stay in code:
    pixel-scale image processing of the nuclear mask, descriptive only (audit rows qc_checks.py:450 / :453, low severity)."""
    from scipy import ndimage
    anchor = _setting(anchor, profile, "nuclear_anchor")
    contrast = _setting(contrast, profile, "nuclear_contrast", optional=True)
    shift_um = float(_setting(shift_um, profile, "nuclear_shift_um"))
    step_um = float(_setting(step_um, profile, "nuclear_step_um"))
    rx, ry = np.asarray(rx_um, np.float64), np.asarray(ry_um, np.float64)
    rg, rn = np.asarray(rgene, object), np.asarray(rn, np.float64)
    assert len(rx) == len(ry) == len(rg) == len(rn), "reads: x, y, gene and count need one value per read row"
    D = np.asarray(dapi, np.float64)
    assert D.ndim == 2, f"dapi must be a 2-D raster, got shape {D.shape}"
    S = ndimage.gaussian_filter(D, 1.0)
    tissue = S > 0
    if not tissue.any():
        raise ValueError("nuclear_pileup: the DAPI raster has no tissue pixel (> 0)")
    nuc = ndimage.binary_opening(S > otsu(S[tissue]), np.ones((3, 3), bool))
    x0, y0 = map(float, origin_um)
    H, W = D.shape
    w_um, h_um = W * um_per_px, H * um_per_px
    cx = rx - x0; cy = (ry - y0) if y_down else (y0 - ry)
    inside = (cx >= shift_um) & (cx < w_um - shift_um) & (cy >= shift_um) & (cy < h_um - shift_um)
    if not inside.any():
        raise ValueError(f"nuclear_pileup: no read lies {shift_um} um inside the raster")
    cx, cy, rg, rn = cx[inside], cy[inside], rg[inside], rn[inside]
    if not (rg == anchor).any():
        raise ValueError(f"nuclear_pileup: no {anchor} read inside the raster (the anchor gene sets the registration)")

    def on_nuc(dx, dy, sel=None):
        c = np.floor((cx + dx) / um_per_px).astype(np.int64)
        r = np.floor((cy + (dy if y_down else -dy)) / um_per_px).astype(np.int64)
        c = np.clip(c, 0, W - 1); r = np.clip(r, 0, H - 1)
        hit = nuc[r, c]
        w = rn if sel is None else rn[sel]
        h = hit if sel is None else hit[sel]
        return float((w * h).sum() / w.sum()) if w.sum() else float("nan")

    grid = np.arange(-shift_um, shift_um + step_um / 10.0, step_um)
    a_sel = rg == anchor
    best = None
    for dx in grid:
        for dy in grid:
            e = on_nuc(dx, dy, a_sel) / max(on_nuc(dx, dy), 1e-12)
            if best is None or e > best[0]:
                best = (e, float(dx), float(dy))
    _, dx, dy = best
    base = on_nuc(dx, dy)
    if profiles.is_unmeasured(contrast):
        c_enr = UNMEASURED                               # no contrast gene declared: not measured, not "no contrast"
    else:
        c_sel = rg == contrast
        c_enr = on_nuc(dx, dy, c_sel) / base if c_sel.any() and base else float("nan")
    shift = dict(dx=dx, dy=dy, anchor=anchor, anchor_enrichment=best[0],
                 anchor_unshifted=on_nuc(0.0, 0.0, a_sel) / max(on_nuc(0.0, 0.0), 1e-12), contrast=contrast,
                 contrast_enrichment=c_enr,
                 nuclear_pixel_share=float(nuc[tissue].mean()), all_reads_share=base, n_reads_used=int(inside.sum()))
    rows = []
    for g in genes:
        sel = rg == g; n = int(rn[sel].sum())
        ns = on_nuc(dx, dy, sel) if n else float("nan")
        rows.append(dict(gene=g, mids=n, nuclear_share=ns, enrichment=ns / base if n and base else float("nan")))
    return pd.DataFrame(rows, columns=["gene", "mids", "nuclear_share", "enrichment"]), shift


# ------------------------------------------------------------------ 5 programs --------------------------------------
def _unit_cols(B):
    B = np.asarray(B, np.float64)
    s = B.sum(0)
    B = B / np.where(s > 0, s, 1.0)
    n = np.linalg.norm(B, axis=0)
    return B / np.where(n > 0, n, 1.0)


def program_match(genes_a, B_a, genes_b, B_b, cos_min=None, profile=None):
    """Match two models' programs. B: genes x programs (punkst model.tsv beta). Restricted to the shared genes, each program
    column divided by its sum, L2-normalised, then Hungarian on the cosine. -> {"n_shared": shared genes, "pairs": every
    assignment [(a, b, cos)] in a order, "matched": the number of pairs with cos >= cos_min, "cos": the (Ka, Kb) cosine matrix
    over the shared genes (None without shared genes)}. No shared gene -> pairs [] and matched UNMEASURED, whatever the bar
    (nothing was compared): the caller says "not comparable", which is not "no match". cos_min: explicit, else the profile's qc_checks.program_cos_min; with neither,
    "matched" is UNMEASURED (pairs and cosines need no bar)."""
    from scipy.optimize import linear_sum_assignment
    cos_min = _setting(cos_min, profile, "program_cos_min", optional=True)
    B_a, B_b = np.asarray(B_a, np.float64), np.asarray(B_b, np.float64)
    assert B_a.ndim == 2 and B_a.shape[0] == len(genes_a), f"B_a {B_a.shape} vs {len(genes_a)} genes"
    assert B_b.ndim == 2 and B_b.shape[0] == len(genes_b), f"B_b {B_b.shape} vs {len(genes_b)} genes"
    assert len(set(genes_a)) == len(genes_a) and len(set(genes_b)) == len(genes_b), "duplicate gene names in a model"
    ib = {g: i for i, g in enumerate(genes_b)}
    shared = [(i, ib[g]) for i, g in enumerate(genes_a) if g in ib]
    if not shared:                                       # nothing compared: "matched" is UNMEASURED whatever the bar, never 0
        return {"n_shared": 0, "pairs": [], "matched": UNMEASURED, "cos": None}
    ia, jb = np.array(shared).T
    C = _unit_cols(B_a[ia]).T @ _unit_cols(B_b[jb])
    r, c = linear_sum_assignment(-C)
    pairs = [(int(a), int(b), float(C[a, b])) for a, b in zip(r, c)]
    matched = UNMEASURED if profiles.is_unmeasured(cos_min) else int(sum(p[2] >= cos_min for p in pairs))
    return {"n_shared": len(shared), "pairs": pairs, "matched": matched, "cos": C}


def kept_programs(home_dir):
    """{tier: set of kept factor ids} from <home_dir>/home_verdicts.tsv (home_check.HOME_COLS); every tier in the file appears,
    possibly empty. A missing file refuses."""
    from cartoagent_lite.home_check import HOME_COLS
    path = os.path.join(home_dir, "home_verdicts.tsv")
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path}: no home_verdicts.tsv (has the home stage run?)")
    T = pd.read_csv(path, sep="\t")
    miss = [c for c in HOME_COLS if c not in T.columns]
    assert not miss, f"{path}: columns missing: {', '.join(miss)}"
    kept = T["kept"]
    if kept.dtype != bool:
        s = kept.astype(str).str.strip()
        assert s.isin(["True", "False"]).all(), f"{path}: `kept` is not boolean ({sorted(set(s))[:5]})"
        kept = s == "True"
    out = {t: set() for t in T["tier"].astype(str).unique()}
    for t, f in zip(T["tier"].astype(str)[kept.to_numpy()], T["factor"][kept.to_numpy()]):
        out[t].add(int(f))
    return out


def seed_stability(models, kept, cos_min=None, seeds_min=None, profile=None):
    """models: [(genes, B)] per fine-model seed (the first is the reference); kept: [set of kept factor ids] per seed. One row
    per kept program of the first seed: partner_<s>, cos_<s>, kept_<s> for every other seed s (2, 3, ...; partner -1 and cos NaN
    when the seeds share no gene or the program has no assignment), n_seeds = 1 + the seeds whose partner has cos >= cos_min
    AND is kept there, stable = n_seeds >= seeds_min. cos_min / seeds_min: explicit, else the profile's
    qc_checks.program_cos_min / seeds_min; neither refuses (ProfileRequired)."""
    cos_min = _setting(cos_min, profile, "program_cos_min")
    seeds_min = _setting(seeds_min, profile, "seeds_min")
    assert len(models) == len(kept) and len(models) >= 1, "one kept set per model"
    g1, B1 = models[0]
    match = [program_match(g1, B1, g, B, cos_min) for g, B in models[1:]]
    rows = []
    for a in sorted(kept[0]):
        assert 0 <= a < np.asarray(B1).shape[1], f"kept program {a} is not a column of the first seed's model"
        d = dict(program=int(a)); n = 1
        for s, m in enumerate(match, start=2):
            pb = {p[0]: (p[1], p[2]) for p in m["pairs"]}
            b, c = pb.get(a, (-1, float("nan")))
            k = b >= 0 and b in kept[s - 1]
            d[f"partner_{s}"], d[f"cos_{s}"], d[f"kept_{s}"] = int(b), c, bool(k)
            n += int(k and c >= cos_min)
        d["n_seeds"] = n; d["stable"] = n >= seeds_min
        rows.append(d)
    cols = ["program"] + [f"{p}_{s}" for s in range(2, len(models) + 1) for p in ("partner", "cos", "kept")] + ["n_seeds", "stable"]
    return pd.DataFrame(rows, columns=cols)


def compare_kept(kept_a, kept_b, pairs=None, cos_min=None, profile=None):
    """Kept programs of two runs, per tier and over any tier ("any" = the union of tiers): n_a, n_b, both, a_only, b_only. pairs
    None = the same fine model (programs compared by factor id); else program_match pairs [(a, b, cos)], and an a program counts
    as in both when its partner has cos >= cos_min and is kept in b. cos_min (read only with pairs): explicit, else the
    profile's qc_checks.program_cos_min; neither refuses (ProfileRequired)."""
    if pairs is None:
        to_b = None
    else:
        cos_min = _setting(cos_min, profile, "program_cos_min")
        to_b = {int(a): int(b) for a, b, c in pairs if c >= cos_min}
    tiers = sorted(set(kept_a) | set(kept_b))
    sets = [(t, set(kept_a.get(t, ())), set(kept_b.get(t, ()))) for t in tiers]
    sets.append(("any", set().union(*kept_a.values()) if kept_a else set(), set().union(*kept_b.values()) if kept_b else set()))
    rows = []
    for t, A, B in sets:
        mapped = {a: (a if to_b is None else to_b.get(a)) for a in A}
        both = {a for a, b in mapped.items() if b is not None and b in B}
        hit = {mapped[a] for a in both}
        rows.append(dict(tier=t, n_a=len(A), n_b=len(B), both=len(both), a_only=len(A) - len(both), b_only=len(B) - len(hit)))
    return pd.DataFrame(rows, columns=["tier", "n_a", "n_b", "both", "a_only", "b_only"])


# ------------------------------------------------------------------ CLI ---------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("mask", help="count floor -> dilation -> largest piece (npz x, y, keep)")
    m.add_argument("--hex", required=True); m.add_argument("--pitch-um", type=float, required=True)
    m.add_argument("--units-per-um", type=float, default=None, help="default: the profile's thin_tier.units_per_um")
    m.add_argument("--floor", type=float, required=True, help="molecules per hexagon (the slide's count valley)")
    m.add_argument("--hops", type=int, default=None, help="dilation hops (default: the profile's qc_checks.mask_dilate_hex)")
    m.add_argument("--all-pieces", action="store_true",
                   help="keep every piece (default: the profile's qc_checks.mask_largest_piece)")
    m.add_argument("--out", required=True)
    m.add_argument("--meta"); m.add_argument("--hex-out"); m.add_argument("--meta-out")
    profiles.add_cli_arg(m)
    f = sub.add_parser("features", help="training feature subset without technical / ruled genes")
    f.add_argument("--features", required=True); f.add_argument("--out", required=True)
    f.add_argument("--regex"); f.add_argument("--drop", nargs="*", default=[])
    a = sub.add_parser("artefact", help="candidate blacklist table (+ <out>_lawn.tsv)")
    a.add_argument("--hex", required=True); a.add_argument("--features", required=True); a.add_argument("--mask", required=True)
    a.add_argument("--pitch-um", type=float, required=True)
    a.add_argument("--units-per-um", type=float, default=None, help="default: the profile's thin_tier.units_per_um")
    a.add_argument("--query", nargs="+", required=True)
    a.add_argument("--reference", nargs="+", default=None, help="reference artefact genes (default: the profile's "
                   "qc_checks.artefact_reference_genes; undeclared -> correlations and candidate UNMEASURED)")
    a.add_argument("--proliferation", nargs="+", default=None, help="proliferation genes (default: the profile's "
                   "qc_checks.artefact_proliferation_genes; undeclared -> UNMEASURED)")
    a.add_argument("--classes", help="a region rows npz (`bed` per hex row)")
    a.add_argument("--smooth-um", type=float, default=None, help="loc_ sigma, um (default: the profile's qc_checks.artefact_smooth_um)")
    a.add_argument("--min-class-hex", type=int, default=None, help="wc_: classes with fewer on-mask rows are skipped (default: "
                   "the profile's qc_checks.artefact_min_class_hex)")
    a.add_argument("--lawn-min-counts", type=int, default=None, help="<out>_lawn.tsv: genes with fewer counts are left out "
                   "(default: the profile's qc_checks.artefact_lawn_min_counts)")
    a.add_argument("--r-art-min", type=float, default=None, help="candidate: minimum r_artefact (default: the profile's "
                   "qc_checks.artefact_r_art_min)")
    a.add_argument("--r-margin", type=float, default=None, help="candidate: minimum r_artefact - r_prolif (default: the "
                   "profile's qc_checks.artefact_r_margin)")
    a.add_argument("--controls", nargs="*", default=[], help="known-biology genes: the candidate floor rises above their largest positive r_artefact")
    a.add_argument("--out", required=True)
    profiles.add_cli_arg(a)
    n = sub.add_parser("nuclear", help="nuclear pile-up per gene from reads + a DAPI array")
    n.add_argument("--reads", required=True, help="TSV with columns x_um, y_um, gene, n")
    n.add_argument("--dapi", required=True, help=".npy raster, or .npz with a `dapi` array")
    n.add_argument("--um-per-px", type=float, required=True); n.add_argument("--origin-um", type=float, nargs=2, required=True)
    n.add_argument("--genes", nargs="+", required=True)
    n.add_argument("--anchor", default=None, help="registration anchor gene (default: the profile's qc_checks.nuclear_anchor)")
    n.add_argument("--contrast", default=None, help="contrast gene (default: the profile's qc_checks.nuclear_contrast; "
                   "undeclared -> UNMEASURED)")
    n.add_argument("--y-up", action="store_true")
    n.add_argument("--out", required=True)
    profiles.add_cli_arg(n)
    s = sub.add_parser("seeds", help="seed stability of kept programs across fine-model seeds")
    s.add_argument("--models", nargs="+", required=True); s.add_argument("--homes", nargs="+", required=True)
    s.add_argument("--k", type=int, required=True); s.add_argument("--tier", default="fine")
    s.add_argument("--cos-min", type=float, default=None, help="partner cosine (default: the profile's qc_checks.program_cos_min)")
    s.add_argument("--out", required=True)
    profiles.add_cli_arg(s)
    p = ap.parse_args(argv)
    prof = profiles.load(getattr(p, "profile", None))
    if p.cmd == "artefact" and (p.units_per_um is not None or prof.has(*profiles.UNITS_PER_UM_KEY)):
        p.units_per_um = profiles.units_per_um(p.units_per_um, prof)   # flag, else thin_tier.units_per_um (no 1.0 default);
                                                                       # left None only when neither is given: artefact_check
                                                                       # needs it on its measured path alone (and refuses there)

    if p.cmd == "mask":
        from cartoagent_lite.punkst_io import read_hex_index
        largest = False if p.all_pieces else _setting(None, prof, "mask_largest_piece")
        hops = _setting(p.hops, prof, "mask_dilate_hex")          # both read before any file (docs/profiles.md rule 3)
        p.units_per_um = profiles.units_per_um(p.units_per_um, prof)   # flag, else thin_tier.units_per_um (no 1.0 default)
        _, x, y, tot = read_hex_index(p.hex)
        keep, rep = tissue_mask(tot, p.floor, np.column_stack([x, y]), p.pitch_um * p.units_per_um, hops=p.hops,
                                largest=False if p.all_pieces else None, profile=prof,
                                log=lambda m: print(m, file=sys.stderr))
        assert rep["hops"] == hops and rep["largest"] == bool(largest)
        write_mask(p.out, x, y, keep)
        json.dump(rep, open(os.path.splitext(p.out)[0] + ".json", "w"), indent=1)
        if p.hex_out or p.meta_out:
            assert p.meta and p.hex_out and p.meta_out, "--hex-out needs --meta and --meta-out"
            apply_mask(p.hex, p.meta, keep, p.hex_out, p.meta_out)
        print(f"MASK_DONE kept={rep['hex_kept']}/{rep['n_rows']} ring={rep['ring_hex']} pieces={rep['pieces']}")
    elif p.cmd == "features":
        kept, dropped = filter_features(p.features, p.out, regex=p.regex, drop=p.drop)
        print(f"FEATURES_DONE kept={len(kept)} dropped={len(dropped)}")
    elif p.cmd == "artefact":
        from cartoagent_lite.punkst_io import read_hex_index
        lawn_min = _setting(p.lawn_min_counts, prof, "artefact_lawn_min_counts")   # read before the stream (rule 3)
        _, x, y, _ = read_hex_index(p.hex)
        keep = read_mask(p.mask, len(x))
        cls = None
        if p.classes:
            z = np.load(p.classes)
            assert "bed" in z.files, f"{p.classes}: no `bed` array"
            cls = z["bed"]
        T, on, off, names = artefact_check(p.hex, p.features, keep, np.column_stack([x, y]),
                                           None if p.units_per_um is None else p.pitch_um * p.units_per_um,
                                           p.query, reference=p.reference, proliferation=p.proliferation, classes=cls,
                                           smooth_um=p.smooth_um, units_per_um=p.units_per_um, min_class_hex=p.min_class_hex,
                                           return_totals=True, r_art_min=p.r_art_min, r_margin=p.r_margin, controls=p.controls,
                                           profile=prof)
        T.to_csv(p.out, sep="\t", index=False)
        lawn_ratios(on, off, names, min_counts=lawn_min).to_csv(os.path.splitext(p.out)[0] + "_lawn.tsv", sep="\t",
                                                                 index=False)
        if any(profiles.is_unmeasured(v) for v in T.candidate):
            print(f"ARTEFACT_DONE genes={len(T)} present={int(T.present.sum())} assessable={int(T.assessable.sum())} "
                  f"candidates=UNMEASURED lawn_only=UNMEASURED r_floor=UNMEASURED r_margin=UNMEASURED")
        else:
            r_margin = _setting(p.r_margin, prof, "artefact_r_margin")
            print(f"ARTEFACT_DONE genes={len(T)} present={int(T.present.sum())} assessable={int(T.assessable.sum())} "
                  f"candidates={int(T.candidate.sum())} lawn_only={int(T.lawn_only.sum())} r_floor={float(T.r_floor.iloc[0]):.3f} "
                  f"r_margin={r_margin}")
    elif p.cmd == "nuclear":
        R = pd.read_csv(p.reads, sep="\t")
        miss = [c for c in ("x_um", "y_um", "gene", "n") if c not in R.columns]
        assert not miss, f"{p.reads}: columns missing: {', '.join(miss)}"
        D = np.load(p.dapi)
        D = D["dapi"] if hasattr(D, "files") else D
        T, sh = nuclear_pileup(R.x_um, R.y_um, R.gene, R.n, D, p.um_per_px, p.origin_um, p.genes, anchor=p.anchor,
                               contrast=p.contrast, y_down=not p.y_up, profile=prof)
        T.to_csv(p.out, sep="\t", index=False)
        # default=str only touches the UNMEASURED sentinel (contrast undeclared); every declared run dumps as before
        json.dump(sh, open(os.path.splitext(p.out)[0] + "_shift.json", "w"), indent=1, default=str)
        print(f"NUCLEAR_DONE shift=({sh['dx']:+.1f},{sh['dy']:+.1f}) um anchor_enrichment={sh['anchor_enrichment']:.2f}")
    elif p.cmd == "seeds":
        from cartoagent_lite.punkst_io import read_beta
        assert len(p.models) == len(p.homes), "one home directory per model"
        cos_min = _setting(p.cos_min, prof, "program_cos_min")   # both read before any file (rule 3)
        seeds_min = _setting(None, prof, "seeds_min")
        models = [read_beta(mp, p.k) for mp in p.models]
        kept = []
        for h in p.homes:
            kp = kept_programs(h)
            assert p.tier in kp, f"{h}: no tier {p.tier!r} in home_verdicts.tsv ({', '.join(sorted(kp))})"
            kept.append(kp[p.tier])
        T = seed_stability(models, kept, cos_min=cos_min, seeds_min=seeds_min)
        T.to_csv(p.out, sep="\t", index=False)
        print(f"SEEDS_DONE kept={len(T)} stable={int(T.stable.sum())}")


if __name__ == "__main__":
    main()
