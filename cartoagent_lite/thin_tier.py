# Provenance: cartoagent-lite (new file). Authored 2026-09-04 from earlier analysis code by the same author (not distributed):
#   an exploration and its preregistration (frozen constants C1-C5).
"""thin_tier — a second, organ-agnostic tier on top of the tier-1 domain kit (cartoagent_lite.domains): the thin coherent
structures the area floor discards (sheaths, epithelia, vessel walls, nerves, bone collars) admitted as `thin` units.

Rule (pitch-free; p = lattice pitch; the registered form = Amendments 1-20 in soft mode with the sub-floor zone pass — the ruled fine tier of
the original analysis's final pipeline and the default; --no-zone-subfloor gives the Amendment 1-16 rule on Amendment 20's width):
  candidates      per-program MEMBERSHIP components (Amendment 5): hexagons with posterior >= C1_ABS and >= C1_ENR x the program's
                  section-wide mean, outside coarse domains of that program, size >= MIN_SIZE (20; Amendment 14: --min-area-um2), no upper
                  cap. `--candidates argmax` is the legacy rule of runs 1-4: sub-floor components of the 2-round majority-smoothed labels.
  C1 coherence    mean posterior of the unit's program over its hexagons >= C1_ABS (0.15) AND >= C1_ENR (4) x that program's mean posterior
                  over all hexagons (ubiquity-normalised; Amendment 1). --c1-abs is a per-call value, never a module global (Amendment 15).
  C2 third program the program is not the label of either of the two most-contacted flanking coarse domains (a flank labelled -1
                  tests nothing)
  C3 shape        THIN at any size: geodesic width <= C3_WIDTH (4 hexagons; width = lattice sites / (shortest-path length in pitches + 1)
                  on the component's own 1.6 p graph — Amendment 20; link lengths rounded to 0.001 p — Amendment 21, exact hop counts on a clean lattice; the 6-NN graph before it overstated widths on a layer with near-duplicate
                  centres); below the floor only: a compact body (extent >= C3_LEN = 14 p) or >= C3_BAND (50 %) of hexagons within one pitch
                  of a coarse boundary (Amendment 7). --c3-width-um / --c3-extent-um / --min-area-um2 give physical bars, divided by the
                  measured pitch and snapped to a whole count within 0.1 % (Amendment 15 registered rounding; real numbers + snapping since
                  the 2026-10-01 review); the embryo runs of record pass the pup's 72 um / 252 um / 20 hexagons at 18 um (Amendment 20).
                  summary.json `effective_um` states the bars in micrometres. Argmax mode keeps its registered clause (extent >= 14 p and extent/(p*sqrt(size)) >= 1.4,
                  or the band; a disc scores 1.49 on that statistic).
  C4 distinct     beta-cosine to every flanking program < C4_COS (0.6)
  ownership       hexagons shared by admitted units go as blocks to the higher-ENRICHMENT unit; a unit left under MIN_SIZE or under half
                  its body is dropped as `overlap` (Amendment 9)
  zone pass       a SECOND membership pass at ZONE_ABS (0.10): a body at/above the floor, not thin, on a coarse boundary, passing C2/C4, with
                  enrichment >= ZONE_ENR (50) is admitted as kind `zone` (Amendment 11). It runs regardless of --c1-abs (Amendment 15; before
                  it the pass was gated on ZONE_ABS < C1_ABS, so a floor at or below 0.10 switched it off silently and the 0.10 / 0.05 rungs
                  of every earlier C1 ladder exclude zones; --no-zone-pass is the explicit switch). Sub-floor zone pass (Amendments 17 + 19,
                  default on): the same field also yields bodies below the floor (sub-floor C3 routes) and thin bodies at any size — a minority
                  program concentrated in a small mixed-hexagon structure (the resorption front: F118 averaging 0.11 per hexagon, 104x).
                  One structure, one unit (Amendment 20): a zone-pass body that passes C1-C4 but shares a hexagon with an ADMITTED main-pass
                  unit of its program is that unit's `twin` — flagged in candidates.tsv (C3 stays the shape verdict), never a second unit,
                  whatever its kind. Amendment 19 matched any main-pass candidate (so a rejected core erased its whole structure, and in the
                  nulls a scrambled core failing C1 did) and exempted kind `zone` (so a boundary halo still became a second unit).
                  Amendment 21: a twin whose every main-pass partner then loses the ownership step is retried once on the free hexagons
                  (same half-body and minimum-size rule), so a structure is never erased with its core; counted as `twins_retried`.
  flankless       a candidate with no labelled flanking coarse domain (pup, Amendment 15: 802 of 2,447 units, 27 % of admitted hexagons)
                  passes C2 and C4 vacuously: the registered rule (`--flankless vacuous`; admitted_flankless counts every unit with no flank
                  program tested; admitted_by_flank_source splits all admitted units by flank source). `--flankless surround` (Amendment 15 option,
                  not registered) lets the adjacent unassigned surround's majority 2-round label stand in as the flank for C2 / C4.
sections + fragment pools (Amendment 22): a slide may carry several tissue sections. Sections = tissue pieces apart by > 100 um of glass
                  (cartoagent_lite.sections.hexagon_sections over identify + assign_points; a speck under 1 mm2 joins its nearest section) or
                  the caller's ids. Each program's mean,
                  the permutation strata, the shift null (each section moved inside itself, at most 0.5 x sqrt(area), never under 300 um)
                  and "a coarse domain elsewhere" are per section; one section reproduces Amendment 21 exactly. A fragment = a main-pass
                  membership component of 15 % of the unit minimum (3 hexagons at 20) up to the minimum, on hexagons no admitted unit owns,
                  passing C1 (true field), C2, C4. A program's fragments are pooled over the slide; the pool is admitted when it reaches
                  the unit minimum and both nulls, pooled the same way, stay under C5_NULL (20 %) of it in every draw. Pools are reported
                  apart (fragment_pools.tsv, fragment_assignments.tsv.gz), with the number of sections holding a fragment.
A candidate whose program equals an adjacent coarse domain's label is a fragment of it: flagged by `attach_domain` in
candidates.tsv (formerly described as kind `attach`), never a unit.
Null: labels permuted within strata of coarse membership (each coarse domain, and the unassigned set) over the whole
section (G2 < 10 % of observed), AND a structure-preserving SHIFT null: the whole label field translated by a random vector
of 1-3 mm (SHIFT_UM, micrometres; `--units-per-um` scales it for a dataset in other units — Amendment 15; before it the length was
drawn in dataset units, so a Stereo-seq section in half-micrometre units was shifted 0.5-1.5 mm), 20 draws (G2b < 10 %). C5: a program whose larger null-max reaches >= 20 % of its observed admitted hexagons has its
units flagged `background` (Amendments 2-3), split into `satellite` (the program labels a coarse domain elsewhere) / `background` (Amendment 13).

Candidate minimum (Amendment 14): MIN_SIZE = 20 hexagons is the registered pup value at 18 um (~5,600 um^2). It is a
count, not an area, so at a finer lattice it excludes structures it was meant to admit: a 50 um disc is 14-16 hexagons at
12 um. `--min-area-um2` derives the minimum from the measured pitch (area / hexagon area, rounded up, at least 1); `--min-size`
sets it directly. Neither is set by default, so registered runs are unchanged; the value used is written to summary.json.
The minimum is a per-call value passed through score() and soft_candidates(); the module constant MIN_SIZE is never rebound.

Assignments contract: `--assignments` carries ONE ROW PER HEX-TABLE ROW (x, y, factor, domain; domain 0 = unassigned),
which is what the registered pup path writes. A tier-1 kit that deduplicates before writing (the original analysis's kit adapter drops
near-coincident centres at 0.6 x pitch; this repo's `domains` keeps every row; the tier itself dedups at pitch / 3) writes fewer rows;
pass its kept-row index as `--keep-index` (one 0-based hex-table row index per assignment row); a dropped row inherits
the assignment of its kept representative (the nearest kept row within 0.6 x pitch), else it is unassigned with its argmax
factor. A short file without a keep index is refused, never re-derived from coordinates. Coarse labels: run() takes each domain's
majority of the assignments file's factor column; --coarse-label-rule only RECORDS how that column was made (assignments-majority by default;
peel-majority for the A9 peel layer); an array caller passes its own name (the embryo driver: mean-posterior or peel-majority).
Amendment 18's share representation (a domain represents every program at mean share >= the C1 floor) was evaluated as a fine-tier rule and
NOT adopted (code at cartoagent-lite bc15a94); its coarse-family report is cartoagent_lite.domains.coarse_families.

Declared dataset profile (generalizable-gates sweep, 2026-10-27): every constant named above (C1_ABS 0.15, C1_ENR 4, C3_WIDTH 4, C3_LEN 14,
C3_BAND 0.5, C4_COS 0.6, MIN_SIZE 20, ZONE_ABS / ZONE_ENR, SHIFT_UM, C5_NULL, the section and fragment constants, the Amendment 20 bars) is
the PUP's registered value and now lives in data/profiles/<dataset>/thin_tier.json (keys in CORE_KEYS / GROUP_KEYS) with its provenance;
every entry takes --profile NAME|PATH (or profile=), and a run with no profile refuses (profiles.ProfileRequired naming thin_tier.<key>).
The names in this docstring describe the registered rule; the values a run used are in its summary.json and on stderr (PROFILE / GATE).

Usage:
  python -m cartoagent_lite.thin_tier --profile pup_xenium5k --hex-tsv hex_t18-f192.tsv \\
      --assignments partition_t18-f192_s10_m200_assignments.tsv.gz --model-tsv t18-f192-model.tsv \\
      --floor 200 --out-dir thin/ [--alias t18-f192-alias.tsv] [--null 20] [--units-per-um 2] [--candidates argmax]
  python -m cartoagent_lite.thin_tier results --profile pup_xenium5k --results whole_s1.results.tsv --model whole_s1.model.tsv --kit domain_kit/ --lattice-um 12 \\
      --out-dir thin/ [--peel-rows peel/a9/peel_vhd_rows.npz --peel-beds peel/a9/peel_vhd_beds.tsv] [--hex prep/hex_d12.txt] \\
      [--sections auto|none|<file>] [--no-kit-filter] [--enrichment-remainder]
  python3 -m cartoagent_lite.thin_tier selftest

Results-table entry (`results`; results_inputs + run_results): the punkst fit itself rather than the CartoScope hexagon layer, which lacks
gene counts, hides hexagons under 100 molecules and carries tile-clipped duplicates. The settings of record are the defaults (soft mode,
sub-floor zone pass, the pup's physical bars, 20 draws of each null). Amendment 23 (frozen 2026-10-06): --enrichment-remainder (item 2 with
its membership rule, item 5; off by default) and, report-only, thin_units_extra.tsv (with --hex) and fragment_pools_extra.tsv (item 3); with
the switch off every Amendment 22 file is unchanged.
"""
import argparse
import csv
import gzip
import json
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from cartoagent_lite import profiles

# ---- declared dataset profile (generalizable-gates sweep, 2026-10-27; docs/profiles.md) ---------------------------------------------
# Every gate value of this module (the registered C1-C5 constants, the zone pass, the shift-null and section geometry, the fragment share,
# the Amendment 20 physical bars, the peel / kit refusals, the report-only counts and the sensitivity rungs) lives in the dataset profile
# fragment data/profiles/<name>/thin_tier.json with its provenance; nothing here defaults to the pup's values. thin_params(profile)
# reads them ONCE at the top of an entry; a missing key raises profiles.ProfileRequired naming thin_tier.<key>. What stays in code is
# lattice geometry relative to the MEASURED pitch (PHYSICAL: the 1.6 p link graph, the pitch / 3 dedup, the 0.9 p site merge, the 1.01 p
# on-tissue test, the 25 % pitch-vs-lattice tolerance, the hexagon-area formula (sqrt(3)/2) p^2), the 1e-6 / 1e-12 / 1e-300 guards
# against division by zero, and the 5 p alpha-shape radius of the geojson (viewer cosmetics).
_F, _I, _FL = float, int, "floatlist"
CORE_KEYS = {"c1_abs": _F, "c1_enr": _F, "c3_len": _F, "c3_elong": _F, "c3_band": _F, "c4_cos": _F, "min_size": _I, "smooth": _I,
             "c5_null": _F, "c3_width": _F, "zone_abs": _F, "zone_enr": _F, "shift_um": (_FL, 2), "shift_frac": _F, "shift_min_um": _F, "frag_share": _F, "own_half_body": _F, "c1_ladder": (_FL, None),
             "c5_ladder": (_FL, None), "c1_enr_sensitivity": (_FL, 2), "sparse_mol": _I, "ring_hops": _I, "nn_draws": _I}
GROUP_KEYS = {                                   # read only when the run uses them (still at the top of that run)
    "units": {"units_per_um": _F},                                       # no --units-per-um given
    "phys": {"phys_min_area_um2": _F, "phys_width_um": _F, "phys_extent_um": _F},   # the results entry's Amendment 20 bars
    "peel": {"peel_map_min": _F, "peel_link": _F},                       # peel beds as tier 1 (Amendment 16)
    "kit": {"kit_agree_min": _F},                                        # the file-based entry's kit / model identity check
    "keep_index": {"kit_dedup_pitch": _F},                               # --keep-index (a deduplicating kit)
    "floor": {"kit_floor": _I},                                          # the legacy file CLI with no --floor
    "section_min": {"pup_tissue_um2": _F, "ref_hex_area_um2": _F},       # experiment section_relative_min
    "embedded": {"embed_frac": _F},                                      # experiment embedded
    "specific": {"c4_specific_min_fc": _F},                              # experiment c4_specific_rank
}
PHYS = "phys"   # run_results' bar defaults: "the profile's Amendment 20 physical bars" (None = per-lattice hexagon counts, as before)


def _coerce(key, kind, v):
    """The profile value in the Python type the module constant had (summary.json writes several: 4 and 4.0 differ by a byte)."""
    if isinstance(kind, tuple):
        n = kind[1]
        if not isinstance(v, list) or (n is not None and len(v) != n) or not all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in v):
            raise profiles.ProfileError(f"thin_tier.{key}: expected a list of {n or 'some'} numbers, got {v!r}")
        return [float(x) for x in v]
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise profiles.ProfileError(f"thin_tier.{key}: expected a number, got {v!r}")
    if kind is int:
        if float(v) != int(v): raise profiles.ProfileError(f"thin_tier.{key}: expected a whole number, got {v!r}")
        return int(v)
    return float(v)


def thin_params(profile, *groups):
    """The thin tier's gate values from a declared dataset profile: a name, a path, a profiles.Profile, None (= the empty profile: every
    key refuses) or a dict this function returned (extended by `groups`). Reads CORE_KEYS plus each named group of GROUP_KEYS; any missing
    key raises profiles.ProfileRequired naming thin_tier.<key>. Returns {key: value, '_profile': Profile, '_groups': set}."""
    if isinstance(profile, dict) and "_profile" in profile:
        prm = profile
        if set(groups) <= prm["_groups"]: return prm
        prm = dict(prm); prof = prm["_profile"]
    else:
        prof = profiles.load(profile); prm = {"_profile": prof, "_groups": set()}
        for k, kind in CORE_KEYS.items(): prm[k] = _coerce(k, kind, prof.get("thin_tier", k))
    for g in groups:
        if g in prm["_groups"]: continue
        for k, kind in GROUP_KEYS[g].items(): prm[k] = _coerce(k, kind, prof.get("thin_tier", k))
        prm["_groups"] = prm["_groups"] | {g}
    return prm


def _pclass(prm, key):
    """The provenance class word of a profile key (for the GATE log lines)."""
    return profiles.provenance_class(prm["_profile"].provenance("thin_tier", key)) or "?"


def _gate(msg):
    """A gate-removal report line on stderr (docs/profiles.md: never into an output file, so outputs stay byte-identical)."""
    print("GATE thin_tier." + msg, file=sys.stderr)


_MOVED = {"C1_ABS": "c1_abs", "C1_ENR": "c1_enr", "C3_LEN": "c3_len", "C3_ELONG": "c3_elong", "C3_BAND": "c3_band", "C4_COS": "c4_cos",
          "MIN_SIZE": "min_size", "SMOOTH": "smooth", "C5_NULL": "c5_null", "C3_WIDTH": "c3_width", "ZONE_ABS": "zone_abs",
          "ZONE_ENR": "zone_enr", "SHIFT_UM": "shift_um", "SECTION_GAP_UM": "sections.hexagon_gap_um", "SECTION_MIN_MM2": "sections.hexagon_min_mm2",
          "SHIFT_FRAC": "shift_frac", "SHIFT_MIN_UM": "shift_min_um", "FRAG_SHARE": "frag_share", "SPARSE_MOL": "sparse_mol",
          "RING_HOPS": "ring_hops", "NN_DRAWS": "nn_draws", "KIT_AGREE_MIN": "kit_agree_min", "KIT_DEDUP_PITCH": "kit_dedup_pitch",
          "PUP_TISSUE_UM2": "pup_tissue_um2", "PUP_HEX_AREA_UM2": "ref_hex_area_um2", "EMBED_FRAC": "embed_frac",
          "PHYS_MIN_AREA_UM2": "phys_min_area_um2", "PHYS_WIDTH_UM": "phys_width_um", "PHYS_EXTENT_UM": "phys_extent_um",
          "PEEL_MAP_MIN": "peel_map_min", "PEEL_LINK": "peel_link"}


def legacy_constants(profile):
    """The moved module constants valued from `profile` ({NAME: value}), for the equivalence harnesses that run a pre-sweep driver
    reading tt.C1_ABS etc. (the original thin-tier driver); new code reads thin_params, never these names."""
    prof = profiles.load(profile); kinds = {**CORE_KEYS, **{k: v for g in GROUP_KEYS.values() for k, v in g.items()}}; out = {}
    for n, k in _MOVED.items():                                          # only these keys: other profile settings stay optional
        v = prof.get(*k.split(".")) if "." in k else _coerce(k, kinds[k], prof.get("thin_tier", k))
        out[n] = tuple(v) if isinstance(v, list) else v                  # SHIFT_UM was a tuple
    return out


def __getattr__(name):
    """The module constants moved to the profile: a stale `from cartoagent_lite.thin_tier import MIN_SIZE` fails loudly, naming the key."""
    moved = _MOVED
    if name in moved and "." in moved[name]:
        mod, key = moved[name].split(".")
        raise AttributeError(f"cartoagent_lite.thin_tier.{name} moved to the dataset profile: key '{key}' of data/profiles/<dataset>/{mod}.json "
                             f"(read by cartoagent_lite.{mod})")
    if name in moved:
        raise AttributeError(f"cartoagent_lite.thin_tier.{name} moved to the dataset profile (generalizable-gates sweep): read "
                             f"thin_params(profile)['{moved[name]}'] (data/profiles/<dataset>/thin_tier.json, key '{moved[name]}')")
    raise AttributeError(f"module 'cartoagent_lite.thin_tier' has no attribute {name!r}")


def _deps():
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    return csr_matrix, connected_components, cKDTree


def dedupe(xy, tol):
    """Indices of the first hexagon per cluster of centres within tol (pmtiles exports carry near-duplicates)."""
    _, _, cKDTree = _deps()
    tree = cKDTree(xy); keep = np.ones(len(xy), bool)
    for i, j in tree.query_pairs(r=tol, output_type="ndarray"):
        if keep[i] and keep[j]:
            keep[max(i, j)] = False
    return np.where(keep)[0]


def lattice(xy):
    """(tree, nbr (N,6), pitch) on deduplicated centres; pitch = median distance to the 6 nearest."""
    _, _, cKDTree = _deps()
    tree = cKDTree(xy); d, nbr = tree.query(xy, k=7, workers=-1)
    return tree, nbr[:, 1:], float(np.median(d[:, 1:]))


def components(lab, tree, radius, allowed=None):
    csr_matrix, connected_components, _ = _deps()
    pairs = tree.query_pairs(r=radius, output_type="ndarray")
    ok = lab[pairs[:, 0]] == lab[pairs[:, 1]]
    if allowed is not None:
        ok &= allowed[pairs[:, 0]] & allowed[pairs[:, 1]]
    same = pairs[ok]
    G = csr_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(len(lab),) * 2)
    return connected_components(G, directed=False)[1]


def load_betas(path, factor_ids):
    with open(path) as fh:
        rd = csv.reader(fh, delimiter="\t"); h = next(rd)
        cols = {int(c): i for i, c in enumerate(h) if c.strip().lstrip("-").isdigit()}
        rows = [[float(r[cols[f]]) for f in factor_ids] for r in rd]
    B = np.array(rows, dtype=np.float64)
    B /= np.maximum(np.linalg.norm(B, axis=0, keepdims=True), 1e-12)
    return B.T @ B                       # factor x factor cosine, in factor_ids order


def soft_candidates(P, coarse_dom, coarse_lab, tree, pitch, bg, abs_floor=None, min_size=None, sec=None, frags=None, frag_min=None,
                    remainder=False, *, profile=None):
    """Amendment 5: per-program membership components. A hexagon belongs to program L's field when P[:, L] >= abs_floor
    (the profile's c1_abs by default; zone_abs for the zone pass of Amendment 11) and P[:, L] / bg[L] >= c1_enr, excluding hexagons inside
    coarse domains labelled L (already represented). Yields (idx, L); no upper size cap (a soft ribbon is never a coarse domain).
    bg (S, F): each program's mean per section, sec (N,) the section of each hexagon (None = one section; Amendment 22). frags: a list
    that collects the components of frag_min..min_size-1 hexagons as (idx, L) (Amendment 22 fragments).
    remainder (Amendment 23 item 2, membership pinned as item 5): the enrichment clause is judged against the rest of the section, as C1 is — each component of
    the absolute-floor field (P[:, L] >= abs_floor, outside own coarse domains) keeps the hexagons with P[:, L] >= C1_ENR x the
    program's mean over its section MINUS that component, and the kept hexagons' components are the candidates (one pass). A program
    filling much of a small section in one piece is then not capped by its own presence; separate pieces still count each other."""
    csr_matrix, connected_components, _ = _deps()
    prm = thin_params(profile); c1_enr = prm["c1_enr"]
    abs_floor = prm["c1_abs"] if abs_floor is None else abs_floor; min_size = prm["min_size"] if min_size is None else min_size
    pairs = tree.query_pairs(r=pitch * 1.6, output_type="ndarray")
    labs = np.asarray(coarse_lab, dtype=int)            # int whatever the caller built (an empty layer arrives as float)
    own = np.where(coarse_dom >= 0, labs[np.maximum(coarse_dom, 0)], -1) if len(labs) else np.full(len(coarse_dom), -1)   # a section with no coarse domain: nothing is 'own'
    lo = min_size if frags is None else frag_min
    if remainder:
        sec0 = np.zeros(len(P), np.int64) if sec is None else np.asarray(sec, np.int64)
        S = int(sec0.max()) + 1 if len(sec0) else 1
        sn = np.bincount(sec0, minlength=S).astype(np.float64)
    for L in range(P.shape[1]):
        if remainder:
            m = (P[:, L] >= abs_floor) & (own != L)
            if m.sum() < lo: continue
            m = _remainder_field(P[:, L], m, sec0, sn, S, pairs, csr_matrix, connected_components, c1_enr)
        else:
            m = (P[:, L] >= abs_floor) & (P[:, L] >= c1_enr * (bg[0, L] if sec is None else bg[sec, L])) & (own != L)
        if m.sum() < lo: continue
        ok = m[pairs[:, 0]] & m[pairs[:, 1]]; same = pairs[ok]
        G = csr_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(len(m),) * 2)
        comp = connected_components(G, directed=False)[1]; comp[~m] = -1
        size = np.bincount(comp[m])
        for c in np.where(size >= min_size)[0]:
            yield np.where(comp == c)[0], L
        if frags is not None:              # grouped by sorting: a speckled program has thousands of small components
            im = np.where(m)[0]; im = im[np.argsort(comp[im], kind="stable")]; st = np.r_[0, np.cumsum(size)]
            for c in np.where((size >= frag_min) & (size < min_size))[0]: frags.append((im[st[c]:st[c + 1]], L))


def _remainder_field(p, m, sec0, sn, S, pairs, csr_matrix, connected_components, c1_enr):
    """Amendment 23 item 5 (membership under item 2): within each 1.6 p component of the field m, keep the hexagons with p >= c1_enr x the mean of p
    over the hexagon's section minus that component (floor 1e-6, as the whole-section reference)."""
    ok = m[pairs[:, 0]] & m[pairs[:, 1]]; same = pairs[ok]
    comp = connected_components(csr_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(len(m),) * 2), directed=False)[1]
    ssum = np.bincount(sec0, weights=p.astype(np.float64), minlength=S)
    im = np.where(m)[0]
    key = comp[im] * S + sec0[im]                                     # (component, section) cells of the field
    u, inv = np.unique(key, return_inverse=True)
    csum = np.bincount(inv, weights=p[im].astype(np.float64)); cn = np.bincount(inv).astype(np.float64)
    us = u % S
    rest = sn[us] - cn
    ref = np.where(rest > 0, (ssum[us] - csum) / np.maximum(rest, 1), 0.0)
    keep = np.zeros(len(m), bool)
    keep[im] = p[im] >= c1_enr * np.maximum(ref, 1e-6)[inv]
    return keep


def pair_graph(tree, pitch):
    """(indptr, indices): the symmetric graph of all centre pairs within 1.6 p — the graph every candidate component is built on."""
    pairs = tree.query_pairs(r=pitch * 1.6, output_type="ndarray"); n = tree.n
    a = np.r_[pairs[:, 0], pairs[:, 1]]; b = np.r_[pairs[:, 1], pairs[:, 0]]; o = np.argsort(a, kind="stable")
    return np.r_[0, np.cumsum(np.bincount(a, minlength=n))], b[o]


def geodesic_width(idx, adj, loc, xy, pitch):
    """sites / (geodesic length + 1) inside the component, on the component's own 1.6-pitch pair graph (Amendment 20). The length is a
    double-sweep shortest path with links weighted by their length in pitches; sites = centres after merging those within 0.9 p (one per
    lattice site). On a clean lattice every link is one pitch and every centre a site, so this is the hop-count width of Amendment 7
    exactly; on a layer that keeps near-duplicate centres (39.5 % of the pup's rows sit within 0.9 p of another, after the pitch / 3
    dedup) the 6-NN graph used before missed 15.9 % of the links and overstated widths, and hop counts on the pair graph would let
    paths skip rows. A w-wide ribbon scores ~w (a closed ring ~2w); a compact body of n sites ~0.6-0.9*sqrt(n), so compact blobs up to
    ~45 hexagons can route as thin. adj = pair_graph(...); loc is a reusable N-long int array of -1 (global -> local index)."""
    csr_matrix, _, _ = _deps(); from scipy.sparse.csgraph import dijkstra
    ip, ix = adj; n = len(idx); loc[idx] = np.arange(n)
    st, ln = ip[idx], ip[idx + 1] - ip[idx]
    flat = np.repeat(st - np.r_[0, np.cumsum(ln)[:-1]], ln) + np.arange(int(ln.sum()))
    col = loc[ix[flat]]; row = np.repeat(np.arange(n), ln); keep = col >= 0
    row, col = row[keep], col[keep]; loc[idx] = -1
    w = np.round(np.hypot(*(xy[idx[row]] - xy[idx[col]]).T) / pitch, 3)   # Amendment 21: exact on a clean lattice, so float noise cannot pick the sweep's end
    G = csr_matrix((w, (row, col)), shape=(n, n))
    d0 = dijkstra(G, directed=False, indices=0); a = int(np.argmax(np.where(np.isfinite(d0), d0, -1)))
    d1 = dijkstra(G, directed=False, indices=a); L = float(np.max(d1[np.isfinite(d1)]))
    L = float(round(L)) if abs(L - round(L)) <= 1e-6 * max(1.0, L) else L   # float noise on an exact lattice must not move a tie
    sites = len(dedupe(xy[idx], 0.9 * pitch)) if n > 1 else n
    return sites / (L + 1)


def score(xy, P, lab2, coarse_dom, coarse_lab, nbr, tree, pitch, floor, cos, band=None, mode="argmax", Pcand=None, nbrv=None, min_size=None,
          c1_abs=None, zone_pass=True, flankless="vacuous", c3_width=None, c3_len=None, units_per_um=None, zone_subfloor=False, adj=None,
          sec=None, frag_out=None, frag_min=None, enrichment_remainder=False, *, embedded=False, c4_bar=None, profile=None):
    """Score every candidate -> list of dicts (admitted flag + all criteria). score()'s own defaults are the runs 1-4 rule
    (argmax, no sub-floor zone pass); run() / run_arrays() / the CLI default to the registered soft mode with zone_subfloor on.
    mode argmax: sub-floor components of lab2; mode soft: membership components (Amendment 5), overlaps between admitted units
    resolved block-wise by the higher ENRICHMENT (Amendment 9). coarse_lab (n_dom,) int: each coarse domain's label (-1 = none).
    Pcand (soft nulls): the scrambled posterior field the CANDIDATES are drawn from; C1 is always measured on the true P
    (Amendment 7 — the same logic as the label nulls of Amendments 2-3). nbrv: distance-validated neighbours (width, surround).
    min_size: candidate minimum (hexagons); c1_abs: the C1 absolute floor; zone_pass: the Amendment-11 pass at ZONE_ABS;
    zone_subfloor (Amendments 17, 19, 20): that pass also yields sub-floor bodies and thin bodies at any size, and one structure gives
    one unit — a zone-pass body that would be admitted but shares a hexagon with an admitted (C1-C4) main-pass unit of the same program
    is that unit's `twin` and is not admitted, whatever its kind (Amendment 20; before it, kind `zone` was exempt and twins were matched
    against any main-pass candidate, admitted or not); flankless:
    'vacuous' | 'surround'; c3_width / c3_len: the thin width (hexagons) and compact extent (pitches), both compared as real numbers;
    units_per_um: dataset units per micrometre (extent_um only); adj: pair_graph(tree, pitch), built here when not passed (width).
    sec (N,): section of each hexagon (Amendment 22; None = one section): every enrichment is against the program's mean in the unit's own
    section. frag_out (soft mode): a list that receives the Amendment 22 fragments — main-pass membership components of frag_min to
    min_size - 1 hexagons, kept on their hexagons no admitted unit owns (>= frag_min of them), passing C1 on the true field, C2 and C4 —
    as dicts (program_col, idx, sec). enrichment_remainder (Amendment 23 item 2; default off = Amendments 1-22): a candidate's (and a
    fragment's) enrichment is its mean share over the program's mean share in the REST of its section (the section minus the candidate),
    so a program that fills much of a small section is not capped by its own presence; the membership field's enrichment clause is
    judged the same way (item 5, pinned at the freeze, user "Accept, switch off": soft_candidates remainder, per component of the
    absolute-floor field; separate pieces of one program still count each other).
    Admitted units keep `idx` (their candidate body; Amendment 23 item 3 reports on it).
    profile (keyword): the dataset profile (name, path, Profile or a thin_params dict); every bar left None comes from it, and the empty
    profile refuses (profiles.ProfileRequired)."""
    prm = thin_params(profile, *(("embedded",) if embedded else ()), *(("units",) if units_per_um is None else ()))
    units_per_um = prm["units_per_um"] if units_per_um is None else units_per_um     # extent_um only
    C1_ENR, C3_ELONG, C3_BAND, ZONE_ABS, ZONE_ENR, HALF = prm["c1_enr"], prm["c3_elong"], prm["c3_band"], prm["zone_abs"], prm["zone_enr"], prm["own_half_body"]
    c4_bar = prm["c4_cos"] if c4_bar is None else float(c4_bar)
    N = len(xy)
    min_size = prm["min_size"] if min_size is None else int(min_size)
    c1_abs = prm["c1_abs"] if c1_abs is None else float(c1_abs)          # Amendment 15: per call, never a module global
    c3_width = prm["c3_width"] if c3_width is None else float(c3_width); c3_len = prm["c3_len"] if c3_len is None else float(c3_len)
    if flankless not in ("vacuous", "surround"):
        raise ValueError(f"flankless must be 'vacuous' (registered) or 'surround', not {flankless!r}")
    if mode not in ("argmax", "soft"):
        raise ValueError(f"mode must be 'soft' or 'argmax', not {mode!r}")
    labs = np.asarray(coarse_lab, dtype=int)
    if band is None:
        diff = coarse_dom[nbr] != coarse_dom[:, None]
        bnd = diff.any(1)
        band = bnd | bnd[nbr].any(1)     # within one pitch of a boundary
    if nbrv is None:
        d6 = np.hypot(*(xy[nbr] - xy[:, None, :]).transpose(2, 0, 1)); nbrv = np.where(d6 <= pitch * 1.6, nbr, -1)
    loc = -np.ones(N, int)
    adj = pair_graph(tree, pitch) if adj is None else adj
    S = 1 if sec is None else int(sec.max()) + 1       # Amendment 22: the ubiquity reference is each program's mean in its own section
    bg = np.maximum(P.mean(0), 1e-6)[None] if S == 1 else np.stack([np.maximum(P[sec == s].mean(0), 1e-6) for s in range(S)])
    sec_ = None if S == 1 else sec
    sec_of = (lambda idx: 0) if S == 1 else (lambda idx: int(np.bincount(sec[idx]).argmax()))
    if enrichment_remainder:               # Amendment 23 item 2: the reference is the section minus the candidate's hexagons in it
        sec0 = np.zeros(N, int) if S == 1 else sec
        ssum = P.sum(0, dtype=np.float64)[None] if S == 1 else np.stack([P[sec0 == s].sum(0, dtype=np.float64) for s in range(S)])   # no copy of P on one section
        sn = np.bincount(sec0, minlength=S)
        def ref(idx, su, L):
            ins = idx[sec0[idx] == su]; rest = sn[su] - len(ins)
            return max((ssum[su, L] - float(P[ins, L].sum(dtype=np.float64))) / rest, 1e-6) if rest > 0 else 1e-6
    else:
        ref = lambda idx, su, L: bg[su, L]
    frags = [] if (frag_out is not None and mode == "soft") else None
    Pc = P if Pcand is None else Pcand
    if mode == "soft":
        comp = -np.ones(N, int)            # filled after overlap resolution
        cands = [(idx, L, False) for idx, L in soft_candidates(Pc, coarse_dom, coarse_lab, tree, pitch, bg, c1_abs, min_size=min_size, sec=sec_, frags=frags, frag_min=frag_min,
                                                                      remainder=enrichment_remainder, profile=prm)]
        if zone_pass:                      # Amendment 11: the zone pass — bodies at/above the floor from the relaxed membership field;
                                           # Amendment 15: independent of c1_abs (was gated on ZONE_ABS < C1_ABS, off at a 0.10 / 0.05 floor)
            # Amendment 17 (zone_subfloor): the relaxed-share / high-enrichment field also yields sub-floor bodies — a minority program
            # strongly concentrated in a small mixed-hexagon structure (the resorption front: F118 0.11 of each hexagon, 104x); they pass
            # the ordinary sub-floor C3 routes (thin / compact / interface), not the zone route
            zmin = min_size if zone_subfloor else floor
            cands += [(idx, L, True) for idx, L in soft_candidates(Pc, coarse_dom, coarse_lab, tree, pitch, bg, ZONE_ABS, min_size=min_size, sec=sec_,
                                                                       remainder=enrichment_remainder, profile=prm) if len(idx) >= zmin]
    else:
        comp = components(lab2, tree, pitch * 1.6)
        size = np.bincount(comp)
        cands = ((np.where(comp == c)[0], int(lab2[np.where(comp == c)[0][0]]), False) for c in np.where((size >= min_size) & (size < floor))[0])
    out = []; inn = np.zeros(N, bool)
    for idx, L, zpass in cands:
        if L < 0: continue
        coh = float(P[idx, L].mean())
        ext = float(np.hypot(np.ptp(xy[idx, 0]), np.ptp(xy[idx, 1])))
        inn[idx] = True; nb = nbr[idx].ravel(); out_all = nb[~inn[nb]]
        nv = nbrv[idx].ravel(); out_v = nv[(nv >= 0)]; out_v = out_v[~inn[out_v]]; inn[idx] = False   # adjacent (distance-validated) contacts
        outside = out_all[coarse_dom[out_all] >= 0]
        fl = np.bincount(coarse_dom[outside]) if len(outside) else np.array([])
        flanks = [int(f) for f in np.argsort(-fl)[:2] if fl[f] > 0]
        fl_lab = [int(labs[f]) for f in flanks if labs[f] >= 0]
        flank_src = "domain" if fl_lab else ("domain-unlabelled" if flanks else "")
        if flankless == "surround" and not fl_lab and len(out_v):     # Amendment 15 option: the unassigned surround's majority label stands in
            sl = lab2[out_v]; sl = sl[sl >= 0]                         # (adjacent hexagons only: a tissue gap is not a flank)
            if len(sl): fl_lab = [int(np.bincount(sl).argmax())]; flank_src = "surround"
        ribbon = ext >= c3_len * pitch and ext / (pitch * np.sqrt(len(idx))) >= C3_ELONG
        bandfrac = float(band[idx].mean())
        width = geodesic_width(idx, adj, loc, xy, pitch)
        if mode == "soft":                 # Amendment 7: thin (geodesic width) at any size; sub-floor only: compact body OR boundary band;
            thin = width <= c3_width; sub = len(idx) < floor                                        # Amendment 11: kind zone only from the
            compact = sub and ext >= c3_len * pitch; interface = sub and bandfrac >= C3_BAND         # zone pass (relaxed floor ZONE_ABS): a body
            zone = zpass and (not sub) and (not thin) and bandfrac >= C3_BAND                       # at/above the floor on a coarse boundary
            if zpass and not zone_subfloor: thin = compact = interface = False                      # with enrichment >= ZONE_ENR (checked as C1);
            emb = False
            if embedded and not sub and not (thin or zone):    # experiment: a coherent sub-dominant body inside OTHER programs' coarse domains
                cd = coarse_dom[idx]; inside = cd >= 0
                emb = bool(inside.any() and ((labs[cd[inside]] != L) & (labs[cd[inside]] >= 0)).sum() >= prm["embed_frac"] * len(idx))
            c3 = thin or compact or interface or zone or emb        # under zone_subfloor a zone-pass body takes the sub-floor routes below the floor and thin at any size
            kind = "thin" if thin else ("interface" if interface else ("zone" if zone else ("embedded" if emb else "compact")))
        else:                              # runs 1-4 as registered (the elongation clause is satisfied by a disc: 1.49 >= 1.4)
            c3 = ribbon or bandfrac >= C3_BAND; kind = "ribbon" if ribbon else "interface"
        maxcos = max((float(cos[L, f]) for f in fl_lab), default=0.0)
        su = sec_of(idx); enr = float(coh / ref(idx, su, L))
        c1 = (coh >= ZONE_ABS and enr >= ZONE_ENR) if zpass else (coh >= c1_abs and enr >= C1_ENR)
        c2, c4 = L not in fl_lab, maxcos < c4_bar
        attach = -1
        if not c2 and flank_src == "domain":
            attach = next(f for f in flanks if labs[f] == L)
        out.append(dict(comp=len(out), program_col=L, size=int(len(idx)), extent_um=round(ext / units_per_um, 1), coherence=round(coh, 3), enrichment=round(enr, 2), attach=attach,
                        cx=round(float(xy[idx, 0].mean()), 1), cy=round(float(xy[idx, 1].mean()), 1),
                        ribbon=bool(ribbon), width=round(width, 2), kind=kind, band_frac=round(bandfrac, 2), flank_cols=fl_lab, flank_src=flank_src, max_cos=round(maxcos, 3),
                        C1=bool(c1), C2=bool(c2), C3=bool(c3), C4=bool(c4), admitted=bool(c1 and c2 and c3 and c4),
                        C1_lo=bool(coh >= c1_abs and enr >= prm["c1_enr_sensitivity"][0]), C1_hi=bool(coh >= c1_abs and enr >= prm["c1_enr_sensitivity"][1]),
                        idx=idx, zpass=bool(zpass), twin=False, sec=su))
    for u in out: u["size_pre"] = u["size"]
    if mode == "soft" and zone_subfloor:    # Amendment 20: one structure, one unit — a would-be-admitted zone-pass body sharing a hexagon with an
        cover = {}                          # admitted main-pass unit of its program is that unit's twin (in the nulls too: there most main
        for u in out:                       # candidates fail C1 on the true field, and only an admitted one can claim a twin)
            if u["admitted"] and not u["zpass"]: cover.setdefault(u["program_col"], []).append(u["idx"])
        cover = {L: np.concatenate(v) for L, v in cover.items()}
        for u in out:
            if u["admitted"] and u["zpass"] and u["program_col"] in cover and np.isin(u["idx"], cover[u["program_col"]]).any():
                u["twin"] = True; u["admitted"] = False
    if mode == "soft":                     # overlaps between admitted units: greedy block claim in descending ENRICHMENT (Amendment 9) —
        for u in sorted((u for u in out if u["admitted"]), key=lambda u: -u["enrichment"]):  # the rarer, more specific program keeps every hexagon
            i = u["idx"]; free = i[comp[i] < 0]; comp[free] = u["comp"]                       # it claims; the other keeps the remainder
            u["size"] = int(len(free))
            if u["size"] < min_size or u["size"] < HALF * u["size_pre"]:                         # a unit that lost half its body is not that unit
                u["admitted"] = False; u["overlap"] = True; comp[free] = -1; u["size"] = int(len(free))
        if zone_subfloor:                  # Amendment 21: a twin whose every main-pass partner lost the step above is that structure's only
            for u in sorted((u for u in out if u["twin"]), key=lambda u: -u["enrichment"]):   # remaining unit: one retry on the free hexagons
                L = u["program_col"]
                if any(v["admitted"] and not v["zpass"] and v["program_col"] == L and np.isin(v["idx"], u["idx"]).any() for v in out):
                    continue
                i = u["idx"]; free = i[comp[i] < 0]; u["twin"] = False; u["twin_retried"] = True; u["size"] = int(len(free))
                if u["size"] >= min_size and u["size"] >= HALF * u["size_pre"]:
                    comp[free] = u["comp"]; u["admitted"] = True
                else:
                    u["overlap"] = True
    else:
        for u in out: comp[u["idx"]] = u["comp"]
    for idx, L in (frags or []):           # Amendment 22: fragments on the hexagons no admitted unit owns
        free = idx[comp[idx] < 0]
        if len(free) < frag_min: continue
        coh = float(P[free, L].mean()); su = sec_of(free)
        if not (coh >= c1_abs and coh / ref(free, su, L) >= C1_ENR): continue
        inn[free] = True; nb = nbr[free].ravel(); out_all = nb[~inn[nb]]; inn[free] = False
        outside = out_all[coarse_dom[out_all] >= 0]
        fl = np.bincount(coarse_dom[outside]) if len(outside) else np.array([])
        fl_lab = [int(labs[f]) for f in np.argsort(-fl)[:2] if fl[f] > 0 and labs[f] >= 0]
        if L in fl_lab or max((float(cos[L, f]) for f in fl_lab), default=0.0) >= c4_bar: continue
        frag_out.append(dict(program_col=L, idx=free, sec=su))
    # pieces: connected components of each unit's final hexagons on the 1.6 p lattice
    pairs = tree.query_pairs(r=pitch * 1.6, output_type="ndarray"); ok = (comp[pairs[:, 0]] >= 0) & (comp[pairs[:, 0]] == comp[pairs[:, 1]])
    csr_matrix, connected_components, _ = _deps(); e = pairs[ok]
    lab = connected_components(csr_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(N, N)), directed=False)[1]
    owned = np.where(comp >= 0)[0]; keyc = comp[owned].astype(np.int64) * (N + 1) + lab[owned]
    npieces = {}
    for c in np.unique(comp[owned]): npieces[int(c)] = int(len(np.unique(keyc[comp[owned] == c])))
    for u in out: u["pieces"] = npieces.get(u["comp"], 0) if u["admitted"] else 0
    for u in out:
        if not u["admitted"]: del u["idx"]
    return out, comp, band


def expand_assignments(A, ki, xy0, lab0, factor_ids, radius):
    """--keep-index: a deduplicating kit's short assignments (factor, domain per kept row) back to one row per hex-table row.
    ki = the kit's kept-row index (0-based hex-table rows, one per assignment row). A dropped row inherits the assignment of
    its kit representative — the nearest KEPT row within `radius` (the kit's dedup radius) — so that whichever row the
    tier's own finer dedup later keeps carries the kit's domain; a dropped row with no kept row in range is unassigned
    (domain 0) with its argmax factor. The tier's lattice stays the hex table's, as in the registered path."""
    from scipy.spatial import cKDTree
    ki = np.asarray(ki, dtype=int).ravel(); n_hex = len(xy0)
    if len(ki) != len(A):
        raise SystemExit(f"keep index rows {len(ki)} != assignments rows {len(A)}")
    if len(ki) and (ki.min() < 0 or ki.max() >= n_hex or len(np.unique(ki)) != len(ki)):
        raise SystemExit(f"keep index is not a set of hex-table row indices in [0, {n_hex})")
    full = np.c_[np.asarray(factor_ids)[lab0].astype(float), np.zeros(n_hex)]
    full[ki] = A
    dropped = np.setdiff1d(np.arange(n_hex), ki)
    if len(dropped) and len(ki):
        d, j = cKDTree(np.asarray(xy0)[ki]).query(np.asarray(xy0)[dropped], distance_upper_bound=radius)
        hit = np.isfinite(d); full[dropped[hit]] = A[j[hit]]
    return full


def check_assignments(A_xy, xy0, path, floor, atol=0.01):
    """Tier-1/tier-2 identity: the kit's rows are the hex table's rows (coordinates written at 2 decimals), and the kit was
    built at the floor this run declares (the kit stamps it in the file name as _m<floor>_). Row count alone cannot tell a
    sibling model's or another floor's kit from the right one — every model of one catalog shares the lattice."""
    if len(A_xy) != len(xy0) or not np.allclose(A_xy, xy0, atol=atol):
        bad = int((np.abs(A_xy - xy0) > atol).any(1).sum()) if len(A_xy) == len(xy0) else len(xy0)
        raise SystemExit(f"assignments coordinates differ from the hex table on {bad} rows — a different lattice or model export")
    m = re.search(r"_m(\d+)_", os.path.basename(path))
    if m and int(m.group(1)) != int(floor):
        raise SystemExit(f"assignments were built at floor {m.group(1)} ({os.path.basename(path)}) but --floor is {floor}")


def check_kit_model(kit_factor, hex_top_factor, path, *, profile=None):
    """The kit's per-hexagon factor is the hex table's top factor after the kit's majority smoothing, so the two agree on most rows
    of the right model (pup: 65 %) and on a few per cent for a sibling model of the same catalog (f48 or f96 kit against the f192
    table: 5-8 %), whose factor ids are a subset and whose file name carries the same floor. Refused below the profile's kit_agree_min."""
    prm = thin_params(profile, "kit")
    agree = float(np.mean(np.asarray(kit_factor) == np.asarray(hex_top_factor)))
    _gate(f"kit_agree_min={prm['kit_agree_min']} ({_pclass(prm, 'kit_agree_min')}): kit / hex-table top-factor agreement {agree:.4f}"
          f" -> {'refused' if agree < prm['kit_agree_min'] else 'kept'}")
    if agree < prm["kit_agree_min"]:
        raise SystemExit(f"the kit's factor labels agree with this hex table's top factor on {agree:.1%} of rows ({os.path.basename(path)}) — a different model's kit")


def run(hex_tsv, assignments, model_tsv, floor, out_dir, alias=None, n_null=0, seed=0, source="", mode="soft", min_size=None, min_area_um2=None, keep_index=None,
        units_per_um=None, c1_abs=None, zone_pass=True, flankless="vacuous", c3_width_um=None, c3_extent_um=None, zone_subfloor=True,
        coarse_label_rule="assignments-majority", sections="auto", enrichment_remainder=False, lattice_um=None, *, profile=None):
    """File-based entry (the registered pup path): hex-layer TSV + the kit's assignments TSV + model betas. sections: "auto", None or one
    section id per hex-table row (read_sections), kept through the dedup. lattice_um: the declared lattice (run_arrays refuses a measured
    pitch off by > 25 %); None = the hex table's file name (hex_t18-f192.tsv -> 18), logged, or no check when the name carries none.
    profile (keyword): the dataset profile; floor None = its kit_floor, units_per_um None = its units_per_um."""
    from cartoagent_lite.domains import load_hex_table
    prm = thin_params(profile, "kit", *(("floor",) if floor is None else ()), *(("units",) if units_per_um is None else ()),
                      *(("keep_index",) if keep_index is not None else ()))
    floor = prm["kit_floor"] if floor is None else floor
    units_per_um = prm["units_per_um"] if units_per_um is None else units_per_um
    xy0, P0, factor_ids, lab0 = load_hex_table(hex_tsv)
    with gzip.open(assignments, "rt") if assignments.endswith(".gz") else open(assignments) as fh:
        rd = csv.reader(fh, delimiter="\t"); h = next(rd)
        try: ix, iy, ifac, idom = (h.index(c) for c in ("x", "y", "factor", "domain"))
        except ValueError: raise SystemExit(f"assignments header {h[:5]} lacks x/y/factor/domain — not a tier-1 kit assignments file")
        rows = [r for r in rd]; A_xy = np.array([[float(r[ix]), float(r[iy])] for r in rows]); A = np.array([[float(r[ifac]), float(r[idom])] for r in rows])
    ki = np.loadtxt(keep_index, dtype=int, ndmin=1) if keep_index is not None else None
    if ki is not None and (len(ki) != len(A) or ki.min() < 0 or ki.max() >= len(xy0) or len(np.unique(ki)) != len(ki)):
        raise SystemExit(f"keep index ({len(ki)} rows) is not a set of hex-table row indices matching the {len(A)} assignment rows")
    check_assignments(A_xy, xy0 if ki is None else xy0[ki], assignments, floor)   # the same lattice (the kept rows, for a deduplicating kit) and the kit the floor was set for
    check_kit_model(A[:, 0], np.asarray(factor_ids)[lab0] if ki is None else np.asarray(factor_ids)[lab0][ki], assignments, profile=prm)   # and the same model: a sibling model's kit shares the lattice, the floor and a subset of the factor ids
    col_of = {int(f): i for i, f in enumerate(factor_ids)}
    _, _, pitch0 = lattice(xy0)
    if lattice_um is None:                   # fallback: a hex table named for its lattice (hex_t18-f192.tsv), checked after dedup
        m = re.search(r"(?:^|[_-])t(\d+)(?=[_.-])", os.path.basename(hex_tsv))
        lattice_um = int(m.group(1)) if m else None
        print(f"lattice: {lattice_um} um from the file name {os.path.basename(hex_tsv)} (--lattice-um overrides)" if m else
              f"lattice: no --lattice-um and none in the file name: the measured pitch is not checked against a declared one")
    if ki is not None:                       # the kit's kept-row index: expand its short assignments back to one row per hex row
        A = expand_assignments(A, ki, xy0, lab0, factor_ids, prm["kit_dedup_pitch"] * pitch0)
    if len(A) != len(xy0):
        raise SystemExit(f"assignments rows {len(A)} != hex rows {len(xy0)} — the kit writes one row per hex-table row (pass --keep-index for a deduplicated kit)")
    col_of = {int(f): i for i, f in enumerate(factor_ids)}
    keep = dedupe(xy0, pitch0 / 3.0)
    xy, P, lab0 = xy0[keep], P0[keep], lab0[keep]
    if not (isinstance(sections, str) or sections is None):
        if len(sections) != len(xy0): raise SystemExit(f"sections file has {len(sections)} ids for {len(xy0)} hex-table rows")
        sections = np.asarray(sections)[keep]
    coarse_dom = A[keep, 1].astype(int) - 1                       # -1 = unassigned
    coarse_lab_hex = np.array([col_of[int(f)] for f in A[keep, 0]])
    n_dom = coarse_dom.max() + 1
    coarse_lab = np.array([np.bincount(coarse_lab_hex[coarse_dom == d]).argmax() if (coarse_dom == d).any() else -1 for d in range(n_dom)])
    if (coarse_lab < 0).any():
        raise SystemExit(f"{int((coarse_lab < 0).sum())} kit domain(s) have no hexagon after dedup — the assignments do not belong to this hex table")
    cos = load_betas(model_tsv, factor_ids)
    alias_map = {}
    if alias and not os.path.exists(alias):
        raise SystemExit(f"--alias {alias}: no such file (omit the flag for F### titles)")
    if alias:
        for r in csv.DictReader(open(alias), delimiter="\t"):
            k = r.get("index") or r.get("Factor") or r.get("factor"); v = r.get("alias") or r.get("Alias")
            if k is not None and v: alias_map[int(k)] = v
    return run_arrays(xy, P, factor_ids, lab0, coarse_dom, coarse_lab, cos, floor, out_dir, alias_map, n_null, seed, source, mode, min_size, min_area_um2,
                      units_per_um=units_per_um, c1_abs=c1_abs, zone_pass=zone_pass, flankless=flankless, c3_width_um=c3_width_um, c3_extent_um=c3_extent_um,
                      zone_subfloor=zone_subfloor, coarse_label_rule=coarse_label_rule, lattice_um=lattice_um,
                      inputs=dict(hex_table=os.path.basename(hex_tsv), assignments=os.path.basename(assignments), model=os.path.basename(model_tsv)),
                      sections=sections, enrichment_remainder=enrichment_remainder, profile=prm)


def read_sections(arg):
    """--sections: 'auto' (cartoagent_lite.sections.hexagon_sections), 'none' (one section) or a file of one integer section id per row of the
    input table, in its row order (filtered with the rows; ids 0..S-1; the entry checks the row count)."""
    if arg in ("auto", "none"): return None if arg == "none" else "auto"
    return np.loadtxt(arg, dtype=int, ndmin=1)


# ---- results-table entry: the punkst fit (results.tsv + model.tsv) on its own lattice, coarse map from a domain kit or a peel ----------
# Amendment 20's physical bars (the pup's 20 hexagons at 18 um / thin <= 72 um / extent >= 252 um on every lattice), Amendment 16's peel
# mapping share and the peel link are profile keys phys_*, peel_map_min, peel_link (thin_params groups "phys", "peel").


def read_results(path, log=print):
    """A punkst results.tsv (cartoagent_lite.punkst_io.read_results: col0 id, col1 x, col2 y, then K topic columns named by id, streamed into
    preallocated float32 arrays). -> xy (N,2) float64, P (N,K) float32, factor_ids (K,), lab0 = argmax column."""
    from cartoagent_lite.punkst_io import read_results as _read
    try:
        xy0, P0, factor_ids = _read(path, log)
    except ValueError as e:
        raise SystemExit(str(e))
    return xy0, P0, factor_ids, P0.argmax(1)


def read_model_cos(path, K, specific_rank=None, *, profile=None):
    """Beta cosines from a punkst model.tsv (cartoagent_lite.punkst_io.read_beta: the K topic columns in file order; else columns 1..K).
    specific_rank (multi-section experiment): each pair's cosine over the union of the two programs' top-`rank` genes by fold
    change P(g|k) / mean P(g|other) that are also >= the profile's c4_specific_min_fc (pup 2x; fewer specific genes than `rank` must
    not pull in shared abundant ones), so abundant genes two adjacent tissues share do not make their programs look alike; no specific
    gene in either -> the whole-profile cosine (absence of distinguishing genes is not evidence of distinctness). The profile is read
    only with specific_rank (the plain cosine has no gate)."""
    from cartoagent_lite.punkst_io import read_beta
    min_fc = thin_params(profile, "specific")["c4_specific_min_fc"] if specific_rank else None
    B = read_beta(path, K)[1]
    Bw = B / np.maximum(np.linalg.norm(B, axis=0, keepdims=True), 1e-12); full = Bw.T @ Bw
    if specific_rank:
        Bn = B / np.maximum(B.sum(0, keepdims=True), 1e-300); F = Bn.shape[1]
        fc = Bn / np.maximum((Bn.sum(1, keepdims=True) - Bn) / max(F - 1, 1), 1e-300)
        # >= min_fc: abundant shared genes (fold ~1) never count
        top = [{g for g in np.argsort(-fc[:, k])[:int(specific_rank)].tolist() if fc[g, k] >= min_fc} for k in range(F)]
        cos = full.copy()
        for k in range(F):
            for f in range(k + 1, F):
                g = sorted(top[k] | top[f])
                if not g: continue      # nothing distinguishes them: keep the whole-profile cosine
                a, b = B[g, k], B[g, f]
                cos[k, f] = cos[f, k] = float(a @ b / max(np.linalg.norm(a) * np.linalg.norm(b), 1e-300))
        return cos
    return full


def hex_molecules(path, xy, tol=0.01):   # tol: punkst_io.join_tol(pitch) from results_inputs (0.01 on lattices >= 10 raw units)
    """Molecules per results row from the punkst hex file (col1 x, col2 y, col4 molecule total; no header), co-ordered with the results:
    the results may drop hexagons (embryo fits drop single-molecule ones), so rows are matched by walking both files in order with
    coordinates within tol. Every results row must find its hex row."""
    mol = np.empty(len(xy)); i = 0
    with open(path) as fh:
        for line in fh:
            if i == len(xy): break
            p = line.split("\t", 5)
            if abs(float(p[1]) - xy[i, 0]) <= tol and abs(float(p[2]) - xy[i, 1]) <= tol:
                mol[i] = float(p[4]); i += 1
    if i < len(xy): raise SystemExit(f"{path}: results row {i} ({xy[i, 0]}, {xy[i, 1]}) has no hex row in order — the files are not co-ordered")
    return mol


def read_kit_report(kit_dir):
    from cartoagent_lite.kit import read_report     # one kit_report reader (cartoagent_lite.kit)
    return read_report(kit_dir)


def peel_coarse(xy, lab0, pitch0, floor, peel_rows, peel_beds, log=print, *, profile=None):
    """Amendment 16: the A9 peel beds as tier 1. Each thin-tier hexagon takes the bed of the nearest peel row within pitch / 2 (the share
    mapped must reach the profile's peel_map_min); stable beds only; a bed's connected components (peel_link x pitch0) of >= floor hexagons
    are the coarse domains, numbered in component order, each labelled by its modal top program (peel-majority). -> coarse_dom, coarse_lab,
    hb (bed per hexagon)."""
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    prm = thin_params(profile, "peel"); PEEL_MAP_MIN, PEEL_LINK = prm["peel_map_min"], prm["peel_link"]
    pz = np.load(peel_rows); pxy = np.column_stack([pz["x"], pz["y"]]).astype(float)
    pb = pz["bed"].astype(np.int64)
    with open(peel_beds) as fh:
        stable = set(int(float(r["bed"])) for r in csv.DictReader(fh, delimiter="\t")
                     if float(r["bed"]) >= 0 and float(r["stable"]) == 1 and float(r["n_hex"]) > 0)
    _, _, pp = lattice(pxy); dd, ii = cKDTree(pxy).query(xy)
    hb = np.where(dd <= pp / 2, pb[ii], -1); share = float((dd <= pp / 2).mean())
    log(f"peel: pitch {pp:.2f} units; thin-tier hexagons on a peel row within pitch/2 {share:.4f}")
    _gate(f"peel_map_min={PEEL_MAP_MIN} ({_pclass(prm, 'peel_map_min')}): mapped share {share:.4f} -> {'refused' if share < PEEL_MAP_MIN else 'kept'}; "
          f"stable-bed filter keeps {len(stable)} beds, unmapped or unstable hexagons {int((~np.isin(hb, list(stable))).sum())} of {len(hb)}")
    if share < PEEL_MAP_MIN: raise SystemExit(f"peel mapping share {share:.4f} under {PEEL_MAP_MIN} stops the section (Amendment 16 section 5)")
    hb = np.where(np.isin(hb, list(stable)), hb, -1)
    pr = cKDTree(xy).query_pairs(r=PEEL_LINK * pitch0, output_type="ndarray"); pr = pr[(hb[pr[:, 0]] == hb[pr[:, 1]]) & (hb[pr[:, 0]] >= 0)]
    _, comp = connected_components(coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(xy), len(xy))), directed=False)
    comp = np.where(hb >= 0, comp, -1); ids, cnt = np.unique(comp[comp >= 0], return_counts=True)
    coarse_dom = np.full(len(xy), -1, np.int64)
    for k, c in enumerate(ids[cnt >= floor]):
        coarse_dom[comp == c] = k
    n_dom = int(coarse_dom.max()) + 1
    coarse_lab = np.array([int(np.bincount(lab0[coarse_dom == d]).argmax()) for d in range(n_dom)])
    log(f"peel coarse domains {n_dom} from {len(stable)} stable beds; hexagons in a domain {float((coarse_dom >= 0).mean()):.4f}")
    return coarse_dom, coarse_lab, hb


def results_inputs(results_tsv, kit_dir, peel_rows=None, peel_beds=None, hex_file=None, sections="auto", kit_filter=True, log=print, *, profile=None):
    """Read a punkst fit and its tier-1 map into the arrays run_results takes (a dict; every per-hexagon array is row-aligned, so a caller
    may subset them together). The kit (kit_dir/kit_report.txt: floor; kit_dir/domain_map.npz: x, y, dom per kit row, dom -1 = sub-floor)
    is joined on coordinates rounded to punkst_io.coord_decimals(pitch) decimals (2 on lattices >= 1 raw unit); kit_filter (default, the runs of record) drops results rows not in the kit map,
    otherwise they stay unassigned. Rows are deduplicated at pitch / 3. Coarse map: the kit's domains labelled by their mean posterior
    (mean-posterior), or with peel_rows (npz x, y, bed) + peel_beds (tsv bed, stable, n_hex) the peel beds (peel_coarse; peel-majority).
    hex_file: the punkst hex file, for molecules per hexagon (report-only). sections: 'auto', None or one id per results row.
    profile (keyword): the dataset profile, read (before any work) only with peel_rows (peel_map_min, peel_link); the kit mode has no gate."""
    from cartoagent_lite.punkst_io import kit_key_join, join_tol, coord_decimals, sample_pitch
    prm = thin_params(profile, "peel") if peel_rows else None
    kit = read_kit_report(kit_dir); floor = int(kit["floor"])
    log(f"kit floor {floor}, kit lattice {kit.get('lattice_um')} um, kit n_hex {kit.get('n_hex')}")
    xy0, P0, factor_ids, lab0 = read_results(results_tsv, log)
    log(f"fine results: {len(xy0)} hexagons x {P0.shape[1]} programs")
    praw = sample_pitch(xy0)               # the joins' tolerance / key decimals only (0.01 / 2 on every lattice >= 10 raw units)
    mol0 = hex_molecules(hex_file, xy0, tol=join_tol(praw)) if hex_file else None
    if not (isinstance(sections, str) or sections is None):
        if len(sections) != len(xy0): raise SystemExit(f"sections file has {len(sections)} ids for {len(xy0)} results rows")
        sections = np.asarray(sections, dtype=int)
    z = np.load(os.path.join(kit_dir, "domain_map.npz"))
    kx, ky, kdom = z["x"].astype(float), z["y"].astype(float), z["dom"].astype(int)
    coarse0 = kit_key_join(xy0, kx, ky, kdom, missing=-2, decimals=coord_decimals(praw))
    miss = int((coarse0 == -2).sum())
    if kit_filter:
        log(f"kit join: {len(xy0)-miss} matched, {miss} results rows not in the kit map (dropped)")
        ok = coarse0 != -2
    else:
        log(f"kit join: {len(xy0)-miss} matched, {miss} results rows not in the kit map (kept, unassigned)")
        ok = np.ones(len(xy0), bool); coarse0 = np.where(coarse0 == -2, -1, coarse0)
    xy0, P0, lab0, coarse0 = xy0[ok], P0[ok], lab0[ok], coarse0[ok]
    _, _, pitch0 = lattice(xy0); keep = dedupe(xy0, pitch0 / 3.0)
    d = dict(xy=xy0[keep], P=P0[keep], lab0=lab0[keep], coarse_dom=coarse0[keep], factor_ids=factor_ids, floor=floor, pitch0=pitch0,
             dropped=miss if kit_filter else 0, kit_unmatched=miss, results=results_tsv,
             mol=None if mol0 is None else mol0[ok][keep], sec=sections if isinstance(sections, str) or sections is None else sections[ok][keep], hb=None)
    log(f"deduped {int(ok.sum())} -> {len(keep)}; raw pitch estimate {pitch0:.2f} units")
    if peel_rows:
        d["coarse_dom"], d["coarse_lab"], d["hb"] = peel_coarse(d["xy"], d["lab0"], pitch0, floor, peel_rows, peel_beds, log, profile=prm)
        d["label_rule"] = "peel-majority"
    else:
        P, cd = d["P"], d["coarse_dom"]; n_dom = int(cd.max()) + 1
        d["coarse_lab"] = np.array([int(P[cd == k].mean(0).argmax()) if (cd == k).any() else -1 for k in range(n_dom)])
        d["label_rule"] = "mean-posterior"
    return d


PER_HEX = ("xy", "P", "lab0", "coarse_dom", "hb", "mol", "sec")   # the per-hexagon arrays of a results_inputs dict


def positive_float(v):
    """argparse type: a finite number > 0 (a zero or negative --units-per-um would divide by zero or flip every
    distance; Codex review on PR #29)."""
    import argparse, math
    x = float(v)
    if not math.isfinite(x) or x <= 0:
        raise argparse.ArgumentTypeError(f"must be a finite number > 0, got {v}")
    return x


def run_results(d, model_tsv, out_dir, lattice_um, units_per_um=None, mode="soft", c1_abs=None, zone_subfloor=True, n_null=20, seed=0,
                min_area_um2=PHYS, c3_width_um=PHYS, c3_extent_um=PHYS, source="", dataset="",
                enrichment_remainder=False, log=print, *, section_relative_min=False, embedded=False, c4_specific_rank=None, c4_coloc_bar=None,
                profile=None):
    """The thin tier on a results_inputs dict: beta cosines from model_tsv, run_arrays (soft mode, sub-floor zone pass, the profile's
    Amendment 20 physical bars (PHYS; None = per-lattice hexagon counts), 20 draws of each null — the settings of record), then in peel mode
    the coarse families (cartoagent_lite.domains.coarse_families: coarse_family.tsv.gz + summary keys). lattice_um: the dataset's lattice, given
    explicitly (run_arrays refuses a pitch / units_per_um off by > 25 %). summary.json adds dataset, kit_floor, fine_results,
    dropped_results_rows and cartoagent_lite ($CARTOAGENT_LITE_COMMIT). profile (keyword): the dataset profile (required: every bar comes from it;
    units_per_um None = its units_per_um)."""
    from cartoagent_lite.domains import coarse_families
    from cartoagent_lite.punkst_io import coord_decimals
    groups = (("phys",) if PHYS in (min_area_um2, c3_width_um, c3_extent_um) else ()) + (("specific",) if c4_specific_rank else ())
    prm = thin_params(profile, *groups, *(("units",) if units_per_um is None else ()), *(("section_min",) if section_relative_min else ()),
                      *(("embedded",) if embedded else ()))
    min_area_um2 = prm["phys_min_area_um2"] if min_area_um2 == PHYS else min_area_um2
    c3_width_um = prm["phys_width_um"] if c3_width_um == PHYS else c3_width_um
    c3_extent_um = prm["phys_extent_um"] if c3_extent_um == PHYS else c3_extent_um
    xy, P, factor_ids, coarse_dom, floor = d["xy"], d["P"], d["factor_ids"], d["coarse_dom"], d["floor"]
    cos = read_model_cos(model_tsv, P.shape[1], c4_specific_rank, profile=prm); log(f"betas {cos.shape}")
    summ = run_arrays(xy, P, factor_ids, d["lab0"], coarse_dom, d["coarse_lab"], cos, floor, out_dir, None, n_null, seed, source, mode=mode,
                      units_per_um=units_per_um, c1_abs=c1_abs, coarse_label_rule=d["label_rule"], zone_subfloor=zone_subfloor,
                      lattice_um=float(lattice_um), min_area_um2=min_area_um2, c3_width_um=c3_width_um, c3_extent_um=c3_extent_um,
                      sections=d["sec"], molecules=d["mol"], enrichment_remainder=enrichment_remainder,
                      section_relative_min=section_relative_min, embedded=embedded, c4_coloc_bar=c4_coloc_bar, profile=prm)
    summ.update(c4_specific_rank=c4_specific_rank, dataset=dataset, kit_floor=floor, fine_results=d["results"], dropped_results_rows=d["dropped"], cartoagent_lite=os.environ.get("CARTOAGENT_LITE_COMMIT", ""))
    if d["hb"] is not None:                  # Amendment 18 section 3: coarse families (domains representing a program their peel bed does not)
        fam, no_bed = coarse_families(np.ascontiguousarray(P, dtype=np.float32), coarse_dom, d["hb"], prm["c1_abs"] if c1_abs is None else float(c1_abs))
        summ["coarse_family_domains_without_bed"] = int(no_bed)
        with gzip.open(os.path.join(out_dir, "coarse_family.tsv.gz"), "wt") as fh:
            fh.write("x\ty\tprogram\n")
            dec = coord_decimals(float(d["pitch0"]), 3)      # 3 = the writer of record, kept on every lattice >= 1 raw unit
            for (x, y), f in zip(xy[fam >= 0], fam[fam >= 0]): fh.write(f"{x:.{dec}f}\t{y:.{dec}f}\t{int(factor_ids[f])}\n")
        summ["coarse_family_hex_by_program"] = {int(factor_ids[f]): int((fam == f).sum()) for f in np.unique(fam[fam >= 0])}
        log(f"coarse families: {summ['coarse_family_hex_by_program']}")
    json.dump(summ, open(os.path.join(out_dir, "summary.json"), "w"), indent=1)
    return summ


def run_arrays(xy, P, factor_ids, lab0, coarse_dom, coarse_lab, cos, floor, out_dir, alias_map=None, n_null=0, seed=0, source="", mode="soft", min_size=None, min_area_um2=None,
               units_per_um=None, c1_abs=None, zone_pass=True, flankless="vacuous", c3_width_um=None, c3_extent_um=None, coarse_label_rule="caller",
               zone_subfloor=True, lattice_um=None, inputs=None, sections="auto", molecules=None, enrichment_remainder=False,
               section_relative_min=False, embedded=False, c4_coloc_bar=None, *, profile=None):
    """Array entry: xy (N,2) deduplicated centres; P (N,F) posteriors; factor_ids (F,); lab0 (N,) column index of each
    hexagon's dominant program; coarse_dom (N,) coarse domain id per hexagon (-1 = unassigned); coarse_lab (n_dom,) int, the
    label (program column) of each coarse domain, -1 = none (a C2/C4 flank only when labelled); cos (F,F) beta cosines. units_per_um: dataset units per micrometre (Stereo-seq
    E18.5: 2.0) — the shift null, the min-area and C3 conversions and the *_um fields are in micrometres (Amendment 15). lattice_um: the
    lattice the dataset is known to have (um); the measured pitch / units_per_um must agree within 25 % or the call refuses (a wrong
    units_per_um silently rescales the shift null and every um bar). inputs: names of the input files, recorded in summary.json.
    sections (Amendment 22): "auto" = cartoagent_lite.sections.hexagon_sections (tissue pieces apart by > SECTION_GAP_UM of glass), an (N,) array of
    section ids >= 0 (a provider's sample labels; ids a filter left non-contiguous are compacted inside, outputs keep the original id), or None = one section. Per section: the programs' means (every enrichment), the
    permutation strata, the shift null (inside the section, at most SHIFT_FRAC x sqrt(area)) and "a coarse domain elsewhere" (satellites).
    One section reproduces Amendment 21 exactly. Fragment pools: fragment_pools.tsv / fragment_assignments.tsv.gz (soft mode).
    Amendment 23: enrichment_remainder (item 2, default off) — every candidate / fragment enrichment against the program's mean share in the
    rest of its section; summary.json then records enrichment_reference. molecules (N,) molecules per hexagon, optional and REPORT-ONLY
    (item 3): with it thin_units_extra.tsv is written; fragment_pools_extra.tsv is always written (its molecule columns empty without it).
    Neither changes a decision or any other output file.
    profile (keyword, required): the dataset profile (a name, a path, a profiles.Profile or a thin_params dict). Every bar left None and
    every constant (C1-C5, zone pass, shift null, sections, fragments, report counts, sensitivity rungs) comes from it; with no profile the
    call refuses (profiles.ProfileRequired naming thin_tier.<key>) before any work. units_per_um None = the profile's units_per_um."""
    from cartoagent_lite.domains import smooth_majority, alpha_shape_polys
    from cartoagent_lite.sections import hexagon_sections
    from cartoagent_lite.punkst_io import coord_decimals
    prm = thin_params(profile, *(("units",) if units_per_um is None else ()), *(("section_min",) if section_relative_min else ()),
                      *(("embedded",) if embedded else ()))
    units_per_um = prm["units_per_um"] if units_per_um is None else units_per_um
    SHIFT_UM, SHIFT_MIN_UM, SHIFT_FRAC, C5_NULL = prm["shift_um"], prm["shift_min_um"], prm["shift_frac"], prm["c5_null"]
    print(f"PROFILE thin_tier: {prm['_profile'].name} ({prm['_profile'].path}); c1_abs {prm['c1_abs']} ({_pclass(prm, 'c1_abs')}), "
          f"c1_enr {prm['c1_enr']}, c4_cos {prm['c4_cos']}, c5_null {C5_NULL}, zone {prm['zone_abs']}/{prm['zone_enr']}, min_size {prm['min_size']}",
          file=sys.stderr)
    alias_map = alias_map or {}
    n_dom = int(coarse_dom.max()) + 1
    P = np.ascontiguousarray(P, dtype=np.float32)
    tree, nbr, pitch = lattice(xy)
    units_per_um = float(units_per_um); pitch_um = pitch / units_per_um
    if lattice_um is not None and abs(pitch_um / float(lattice_um) - 1) > 0.25:
        raise ValueError(f"measured pitch {pitch:.2f} units = {pitch_um:.2f} um at units_per_um {units_per_um}, but the lattice is {lattice_um} um — "
                         f"set units_per_um (or the declared lattice) for this dataset")
    snap = lambda x: float(round(x)) if abs(x - round(x)) <= 1e-3 * max(1.0, abs(x)) else float(x)   # a physical bar within 0.1 % of a whole
    if min_area_um2 is not None:            # count is that count (pitch noise around the nominal must not flip exact-integer ties)
        min_size = max(1, int(np.ceil(snap(min_area_um2 / ((3 ** 0.5 / 2) * pitch_um ** 2)))))   # Amendment 14: rounded UP, never under the area asked
    min_size = prm["min_size"] if min_size is None else int(min_size)     # per call
    c1_abs = prm["c1_abs"] if c1_abs is None else float(c1_abs)
    c3_width = prm["c3_width"] if c3_width_um is None else snap(float(c3_width_um) / pitch_um)  # a physical bar in lattice units, a real number snapped to a
    c3_len = prm["c3_len"] if c3_extent_um is None else snap(float(c3_extent_um) / pitch_um)     # whole count within 0.1 % (review 2026-10-01; Amendment 15 rounded)
    if mode not in ("argmax", "soft"):
        raise ValueError(f"mode must be 'soft' or 'argmax', not {mode!r}")
    cl = np.asarray(coarse_lab, dtype=float) if len(coarse_lab) else np.zeros(0)
    if cl.ndim != 1 or len(cl) != n_dom:
        raise ValueError(f"coarse_lab must be one label per coarse domain ({n_dom}), got shape {cl.shape} (the A18 share matrix was removed, cartoagent-lite bc15a94)")
    if not (np.isfinite(cl).all() and (cl == np.round(cl)).all() and ((cl >= -1) & (cl < P.shape[1])).all()):
        raise ValueError("coarse_lab must hold whole program columns in [0, F) or -1 for an unlabelled domain")
    coarse_lab = cl.astype(int)
    zone_subfloor = bool(zone_subfloor and zone_pass)                     # inert without the zone pass: record what ran
    if isinstance(sections, str):
        if sections != "auto": raise ValueError(f"sections must be 'auto', an array of section ids or None, not {sections!r}")
        # the section split's gap / minimum area are cartoagent_lite.sections' own profile keys (sections.hexagon_gap_um / hexagon_min_mm2,
        # pup and MOSTA 100 um / 1 mm2 = Amendment 22's values): one source, read from the same profile
        sec = hexagon_sections(xy / units_per_um, pitch_um, profile=prm["_profile"])
    else:
        sec = np.zeros(len(xy), int) if sections is None else np.asarray(sections, dtype=int)
    if len(sec) != len(xy) or sec.min() < 0: raise ValueError("sections: one id >= 0 per hexagon")
    sec_ids, sec = np.unique(sec, return_inverse=True)   # surviving ids may skip values (a section with no fine row left): compacted
    sec = sec.reshape(-1).astype(int)                     # to 0..S-1 inside; outputs carry the original id sec_ids[s] (identity when
    S = len(sec_ids); sec_ix = [np.where(sec == s)[0] for s in range(S)]   # the ids are already 0..S-1)
    sid = lambda s: int(sec_ids[s])
    hexarea_um2 = (3 ** 0.5 / 2) * pitch_um ** 2
    shift_hi = [max(SHIFT_MIN_UM, min(SHIFT_UM[1], SHIFT_FRAC * float(np.sqrt(len(ix) * hexarea_um2)))) for ix in sec_ix]
    shift_lo = [SHIFT_UM[0] * h / SHIFT_UM[1] for h in shift_hi]
    min_size_abs = min_size
    if section_relative_min:              # experiment: the unit minimum scales with the section's tissue area against the pup's, never under
        floor_um2 = prm["frag_share"] * prm["min_size"] * prm["ref_hex_area_um2"]   # the reference's fragment minimum as an area (pup: 3 x 280.6 um^2)
        msz = sorted({max(int(np.ceil(snap(floor_um2 / hexarea_um2))), min(min_size, int(np.ceil(snap(min_size * len(ix) * hexarea_um2 / prm["pup_tissue_um2"])))))
                      for ix in sec_ix})
        if len(msz) > 1:                  # ponytail: one minimum per slide; per-section minima need score() to take an array
            raise NotImplementedError(f"section_relative_min: sections give different minima {msz}")
        min_size = msz[0]
    # the registered fragment floor, not the experiment's lowered minimum; the 2 is structural (a fragment is a connected piece, >= 2 hexagons)
    frag_min = max(2, int(np.ceil(round(prm["frag_share"] * min_size_abs, 6))))
    lab2 = smooth_majority(lab0, nbr, prm["smooth"], nlab=P.shape[1])
    d6 = np.hypot(*(xy[nbr] - xy[:, None, :]).transpose(2, 0, 1)); nbrv = np.where(d6 <= pitch * 1.6, nbr, -1); del d6
    if c4_coloc_bar is not None:          # experiment: C4 on spatial co-location (posterior correlation over hexagons) instead of beta
        Z = P - P.mean(0); Z /= np.maximum(np.sqrt((Z * Z).mean(0)), 1e-12)   # cosine; a sibling split co-mixes in the same
        cos = (Z.T @ Z) / len(Z); del Z                                       # hexagons, a distinct neighbour does not
    kw = dict(mode=mode, nbrv=nbrv, adj=pair_graph(tree, pitch), min_size=min_size, embedded=bool(embedded), profile=prm,
              c4_bar=prm["c4_cos"] if c4_coloc_bar is None else float(c4_coloc_bar), zone_pass=zone_pass, flankless=flankless, c3_width=c3_width, c3_len=c3_len, units_per_um=units_per_um,
              zone_subfloor=bool(zone_subfloor), sec=None if S == 1 else sec, frag_min=frag_min, enrichment_remainder=bool(enrichment_remainder))
    if molecules is not None:
        molecules = np.asarray(molecules, dtype=np.float64)
        if molecules.shape != (len(xy),) or not np.isfinite(molecules).all() or (molecules < 0).any():
            raise ValueError("molecules: one finite count >= 0 per hexagon")
    frag_obs = []
    units, comp, band = score(xy, P, lab2, coarse_dom, coarse_lab, nbr, tree, pitch, floor, cos, c1_abs=c1_abs, frag_out=frag_obs, **kw)
    adm = [u for u in units if u["admitted"]]
    os.makedirs(out_dir, exist_ok=True)
    def write_cands(path, cands):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["program", "size", "size_pre", "pieces", "extent_um", "coherence", "enrichment", "ribbon", "width", "kind", "pass", "band_frac", "flank_programs", "max_cos", "C1", "C2", "C3", "C4", "admitted", "overlap", "attach_domain", "cx", "cy", "flank_source", "twin"])
            for u in cands:
                w.writerow([int(factor_ids[u["program_col"]]), u["size"], u["size_pre"], u["pieces"], u["extent_um"], u["coherence"], u["enrichment"], int(u["ribbon"]), u["width"], u["kind"], "zone" if u.get("zpass") else "main", u["band_frac"],
                            ",".join(str(int(factor_ids[c])) for c in u["flank_cols"]), u["max_cos"], int(u["C1"]), int(u["C2"]), int(u["C3"]), int(u["C4"]), int(u["admitted"]), int(u.get("overlap", False)), u["attach"] + 1 if u["attach"] >= 0 else 0, u["cx"], u["cy"], u.get("flank_src", ""), int(u.get("twin", False))])
    write_cands(os.path.join(out_dir, "candidates.tsv"), units)
    att = [u for u in units if u["attach"] >= 0 and u["C3"]]
    flankless_adm = [u for u in adm if not u["flank_cols"]]               # C2 / C4 untested: no labelled flank and no surround stand-in
    summary = dict(inputs=inputs or {}, n_hex=int(len(xy)), pitch_um=round(pitch_um, 4), pitch_units=round(pitch, 4), units_per_um=units_per_um, floor=floor, mode=mode, min_size=min_size, min_area_um2=min_area_um2,
                   c1_abs=c1_abs, c1_enr=prm["c1_enr"], c3_width=c3_width, c3_width_um=c3_width_um, c3_len=c3_len, c3_extent_um=c3_extent_um, c3_subfloor_routes=True,
                   section_relative_min=bool(section_relative_min), min_size_absolute=min_size_abs, embedded=bool(embedded),
                   c4="beta cosine" if c4_coloc_bar is None else f"co-location >= {float(c4_coloc_bar)}",
                   effective_um=dict(min_size_um2=round(min_size * (3 ** 0.5 / 2) * pitch_um ** 2, 1), thin_width_um=round(c3_width * pitch_um, 2),
                                     compact_extent_um=round(c3_len * pitch_um, 2)), width_graph="pair-1.6p", twin_rule="admitted-main-any-kind",
                   zone_abs=prm["zone_abs"], zone_enr=prm["zone_enr"], zone_pass=bool(zone_pass), zone_subfloor=zone_subfloor, flankless=flankless, coarse_label_rule=coarse_label_rule,
                   shift_um=list(SHIFT_UM), shift_units=[SHIFT_UM[0] * units_per_um, SHIFT_UM[1] * units_per_um],
                   c5_per_pass=True, overlap="greedy-by-enrichment", candidates=len(units), admitted=len(adm),
                   admitted_flankless=[len(flankless_adm), int(sum(u["size"] for u in flankless_adm))],
                   admitted_by_flank_source={k or "none": [int(sum(1 for u in adm if u["flank_src"] == k)), int(sum(u["size"] for u in adm if u["flank_src"] == k))] for k in ("domain", "domain-unlabelled", "surround", "")},
                   admitted_by_pass={p_: [int(sum(1 for u in adm if u["zpass"] == z)), int(sum(u["size"] for u in adm if u["zpass"] == z))] for p_, z in (("main", False), ("zone", True))},
                   twins=[int(sum(1 for u in units if u.get("twin"))), int(sum(u["size_pre"] for u in units if u.get("twin")))],
                   twins_retried=[int(sum(1 for u in units if u.get("twin_retried"))), int(sum(u["size"] for u in units if u.get("twin_retried") and u["admitted"]))],
                   overlap_dropped=int(sum(1 for u in units if u.get("overlap"))), overlap_hex_reassigned=int(sum(u["size_pre"] - u["size"] for u in adm)), units_in_pieces=int(sum(1 for u in adm if u["pieces"] > 1)),
                   admitted_by_kind={k: [int(sum(1 for u in adm if u["kind"] == k)), int(sum(u["size"] for u in adm if u["kind"] == k))] for k in ("thin", "compact", "interface", "zone", "embedded", "ribbon")},
                   admitted_hex=int(sum(u["size"] for u in adm)), rejected_by={k: int(sum(1 for u in units if not u[k])) for k in ("C1", "C2", "C3", "C4")},   # C3 = shape only; twins pass C1-C4 and are counted under twins
                   attach_fragments=len(att), attach_hex=int(sum(u["size"] for u in att)))
    if enrichment_remainder: summary["enrichment_reference"] = "section-remainder"   # Amendment 23 item 2 (absent = the whole section)
    # what each criterion removes, on the common candidate set (docs/generalizable_gates.md rule 7; stderr only, outputs unchanged)
    for k, keys in (("C1", "c1_abs/c1_enr (zone pass: zone_abs/zone_enr)"), ("C2", "flank label (no constant)"), ("C3", "c3_width/c3_len/c3_band"), ("C4", "c4_cos")):
        _gate(f"{keys} [{k}] ({_pclass(prm, 'c1_abs') if k == 'C1' else (_pclass(prm, 'c4_cos') if k == 'C4' else (_pclass(prm, 'c3_width') if k == 'C3' else '-'))}): "
              f"fails {summary['rejected_by'][k]} of {len(units)} candidates")
    _gate(f"own_half_body={prm['own_half_body']} ({_pclass(prm, 'own_half_body')}): {summary['overlap_dropped']} candidates dropped as overlap; "
          f"{summary['twins'][0]} twins; {len(adm)} admitted ({summary['admitted_hex']} hexagons)")
    if mode == "argmax":                   # Amendment 1's enrichment sensitivity: valid only without zone-pass bodies and overlap resolution
        lo, hi = prm["c1_enr_sensitivity"]
        summary["sensitivity_admitted_hex"] = {f"enr{lo:g}": int(sum(u["size"] for u in units if u["C1_lo"] and u["C2"] and u["C3"] and u["C4"])),
                                               f"enr{prm['c1_enr']:g}": int(sum(u["size"] for u in adm)),
                                               f"enr{hi:g}": int(sum(u["size"] for u in units if u["C1_hi"] and u["C2"] and u["C3"] and u["C4"]))}
    if mode == "soft":                     # Amendment 6: sensitivity of the admitted set to the absolute bar (candidates regenerated, no nulls);
        ladder, ladder_kind = {}, {}       # Amendment 15: only C1 varies along the ladder (the zone pass runs at every rung) and each rung is split by kind
        for alt in prm["c1_ladder"]:
            ua = adm if alt == c1_abs else [u for u in score(xy, P, lab2, coarse_dom, coarse_lab, nbr, tree, pitch, floor, cos, band, c1_abs=alt, **kw)[0] if u["admitted"]]
            ladder[f"abs{alt:.2f}"] = int(sum(u["size"] for u in ua))
            ladder_kind[f"abs{alt:.2f}"] = {k: int(sum(u["size"] for u in ua if u["kind"] == k)) for k in ("thin", "compact", "interface", "zone", "embedded")}
        summary["sensitivity_c1_abs_admitted_hex"] = ladder; summary["sensitivity_c1_abs_admitted_hex_by_kind"] = ladder_kind
    pool_sizes = lambda fr: {L: sum(len(f["idx"]) for f in fr if f["program_col"] == L) for L in {f["program_col"] for f in fr}}
    from scipy.spatial import cKDTree
    background = set()
    labelled = {int(c) for c in coarse_lab if int(c) >= 0}               # Amendment 13: programs that label a coarse domain
    dom_sec = [int(np.bincount(sec[coarse_dom == d]).argmax()) if (coarse_dom == d).any() else -1 for d in range(n_dom)] if S > 1 else [0] * n_dom
    labelled_sec = {(dom_sec[d], int(c)) for d, c in enumerate(coarse_lab) if int(c) >= 0}   # Amendment 22: "elsewhere" = in the unit's section
    is_sat = lambda u: (u["sec"], u["program_col"]) in labelled_sec
    summary["coarse_labelled_programs"] = len(labelled); summary["n_coarse_domains"] = int(n_dom)
    if n_null and not adm and not frag_obs:   # Amendment 22: a slide whose only structures are fragments still runs its nulls (for the pools)
        raise SystemExit("no unit admitted and no fragment on the observed field — the nulls and gates would read 0/0 as a pass; check the inputs")
    if n_null:
        rng = np.random.default_rng(seed); tot = []; per = {}; draws_strat = []; draws_shift = []
        strata = [np.where(coarse_dom == d)[0] for d in range(-1, n_dom)]
        if S > 1:                          # Amendment 22: permute within (coarse membership, section)
            strata = [ix[sec[ix] == s] for ix in strata for s in range(S)]
        fpool_strat = []; fpool_shift = []
        for i in range(n_null):
            perm = np.arange(len(xy))
            for ix in strata:
                if len(ix) > 1: perm[ix] = perm[rng.permutation(ix)]
            fr = []
            ua, _, _ = score(xy, P, lab2[perm], coarse_dom, coarse_lab, nbr, tree, pitch, floor, cos, band, Pcand=P[perm] if mode == "soft" else None, c1_abs=c1_abs, frag_out=fr, **kw)
            fpool_strat.append(pool_sizes(fr))
            if i == 0: write_cands(os.path.join(out_dir, "null_stratified_permutation_1_candidates.tsv"), ua)
            tot.append(sum(u["size"] for u in ua if u["admitted"]))
            byp = {}
            for u in ua:
                if u["admitted"]: k = (u["program_col"], bool(u.get("zpass"))); byp[k] = byp.get(k, 0) + u["size"]
            for L, v in byp.items(): per.setdefault(L, []).append(v)
            draws_strat.append(byp)
        # structure-preserving null: translate the label field; hexagons landing > 1 pitch from tissue get no label (-1)
        tot_shift = []; per_shift = {}; radii = []
        trees = [tree] if S == 1 else [cKDTree(xy[ix]) for ix in sec_ix]
        for i in range(n_null):            # Amendment 22: each section is translated on its own, inside itself (never onto another section)
            j = np.empty(len(xy), np.int64); on = np.empty(len(xy), bool)
            for s, ix in enumerate(sec_ix):
                r = rng.uniform(shift_lo[s], shift_hi[s]) * units_per_um; radii.append(r); th = rng.uniform(0, 2 * np.pi)
                d, js = trees[s].query((xy if S == 1 else xy[ix]) + np.array([r * np.cos(th), r * np.sin(th)]), k=1, workers=-1)
                j[ix] = js if S == 1 else ix[js]; on[ix] = d <= pitch * 1.01
            labp = np.where(on, lab2[j], -1).astype(lab2.dtype)
            Pp = None
            if mode == "soft":
                Pp = P[j]; Pp[~on] = 0.0    # the translated field supplies the candidates; off-tissue hexagons carry no membership
            fr = []
            ua, _, _ = score(xy, P, labp, coarse_dom, coarse_lab, nbr, tree, pitch, floor, cos, band, Pcand=Pp, c1_abs=c1_abs, frag_out=fr, **kw)
            fpool_shift.append(pool_sizes(fr))
            ua = [u for u in ua if u["program_col"] >= 0]
            if i == 0: write_cands(os.path.join(out_dir, "null_shift_1_candidates.tsv"), ua)
            tot_shift.append(sum(u["size"] for u in ua if u["admitted"]))
            byp = {}
            for u in ua:
                if u["admitted"]: k = (u["program_col"], bool(u.get("zpass"))); byp[k] = byp.get(k, 0) + u["size"]
            for L, v in byp.items(): per_shift.setdefault(L, []).append(v)
            draws_shift.append(byp)
        obs_by = {}                        # Amendment 12: C5 per (program, pass) — a program's zone bodies and its thin units are different fields
        for u in adm: k = (u["program_col"], bool(u.get("zpass"))); obs_by[k] = obs_by.get(k, 0) + u["size"]
        with open(os.path.join(out_dir, "null_by_program.tsv"), "w") as fh:
            fh.write("program\talias\tpass\tobserved_hex\tstrat_null_mean\tstrat_null_max\tshift_null_mean\tshift_null_max\tnull_max_over_observed\tbackground\tlabels_domain\n")
            for L in sorted(obs_by, key=lambda L: -obs_by[L]):
                nm = per.get(L, []); ns = per_shift.get(L, [])
                nmax = max(nm) if nm else 0; nmean = (sum(nm) / n_null) if nm else 0.0; smax = max(ns) if ns else 0; smean = (sum(ns) / n_null) if ns else 0.0
                ratio = max(nmax, smax) / obs_by[L]
                bg = ratio >= C5_NULL
                if bg: background.add(L)
                f = int(factor_ids[L[0]]); fh.write(f"{f}\t{alias_map.get(f, '')}\t{'zone' if L[1] else 'main'}\t{obs_by[L]}\t{nmean:.0f}\t{nmax}\t{smean:.0f}\t{smax}\t{ratio:.3f}\t{int(bg)}\t{int(L[0] in labelled)}\n")
        # Amendment 8: G2 / G2b on the C5-retained set (per draw, max over draws) and the share of admitted hexagons C5 retains
        obs_ret = sum(v for L, v in obs_by.items() if L not in background)
        ret_strat = max((sum(v for L, v in d.items() if L not in background) for d in draws_strat), default=0)
        ret_shift = max((sum(v for L, v in d.items() if L not in background) for d in draws_shift), default=0)
        summary["G2_retained"] = round(ret_strat / max(1, obs_ret), 3); summary["G2b_retained"] = round(ret_shift / max(1, obs_ret), 3)
        summary["c5_retained_share"] = round(obs_ret / max(1, summary["admitted_hex"]), 3)
        summary["null_stratified_permutation_hex"] = [int(np.mean(tot)), int(max(tot))]
        summary["G2_null_over_observed_max"] = round(max(tot) / max(1, summary["admitted_hex"]), 3)
        summary["null_shift_hex"] = [int(np.mean(tot_shift)), int(max(tot_shift))]
        summary["G2b_shift_over_observed_max"] = round(max(tot_shift) / max(1, summary["admitted_hex"]), 3)
        summary["shift_draw_um"] = [round(min(radii) / units_per_um, 1), round(max(radii) / units_per_um, 1)]   # the lengths actually drawn
        _gate(f"c5_null={C5_NULL} ({_pclass(prm, 'c5_null')}): {len(background)} of {len(obs_by)} (program, pass) fields flagged background/satellite "
              f"({sum(v for L, v in obs_by.items() if L in background)} of {summary['admitted_hex']} admitted hexagons; {n_null} draws of each null)")
        for thr in prm["c5_ladder"]:
            key = f"c5_at_{int(round(thr * 100))}pct"
            bgset = {L for L in obs_by if (max(per.get(L, [0]) + per_shift.get(L, [0])) / obs_by[L]) >= thr}
            flagged = [u for u in adm if (u["program_col"], bool(u.get("zpass"))) in bgset]; sat = [u for u in flagged if is_sat(u)]   # Amendment 13
            summary[key] = dict(background_programs=len(bgset), thin_units=len(adm) - len(flagged), thin_hex=int(sum(u["size"] for u in adm) - sum(u["size"] for u in flagged)),
                                satellite_units=len(sat), satellite_hex=int(sum(u["size"] for u in sat)), background_units=len(flagged) - len(sat), background_hex=int(sum(u["size"] for u in flagged) - sum(u["size"] for u in sat)))
        with open(os.path.join(out_dir, "null_summary.tsv"), "w") as fh:
            fh.write("null\tmean_admitted_hex\tmax_admitted_hex\tobserved_admitted_hex\n")
            fh.write(f"stratified_label_permutation\t{np.mean(tot):.0f}\t{max(tot)}\t{summary['admitted_hex']}\n")
            fh.write(f"shifted_label_field\t{np.mean(tot_shift):.0f}\t{max(tot_shift)}\t{summary['admitted_hex']}\n")
    # Amendment 22: fragment pools — a program's fragments pooled over the slide; admitted when the pool reaches the unit minimum and both
    # nulls, pooled the same way, stay under C5_NULL of it in every draw
    summary.update(n_sections=S, section_hex=[len(ix) for ix in sec_ix], section_mm2=[round(len(ix) * hexarea_um2 / 1e6, 3) for ix in sec_ix],
                   sections_under_50_floors=[sid(s) for s, ix in enumerate(sec_ix) if len(ix) < 50 * floor], shift_hi_um=[round(h, 1) for h in shift_hi], frag_min=frag_min)
    if not np.array_equal(sec_ids, np.arange(S)):          # only when compacted: the section of each section_hex / section_mm2 entry
        summary["section_ids"] = [sid(s) for s in range(S)]
    obs_pool = pool_sizes(frag_obs); pools = []
    for L in sorted(obs_pool, key=lambda L: -obs_pool[L]):
        fl = [f for f in frag_obs if f["program_col"] == L]
        nmax = max((d.get(L, 0) for d in fpool_strat), default=0) if n_null else None
        smax = max((d.get(L, 0) for d in fpool_shift), default=0) if n_null else None
        ratio = max(nmax, smax) / obs_pool[L] if n_null else None
        pools.append(dict(L=L, frags=fl, hex=obs_pool[L], secs=len({f["sec"] for f in fl}), nmax=nmax, smax=smax, ratio=ratio,
                          admitted=bool(n_null and obs_pool[L] >= min_size and ratio < C5_NULL), has_units=any(u["program_col"] == L for u in adm)))
    with open(os.path.join(out_dir, "fragment_pools.tsv"), "w") as fh:
        fh.write("program\talias\tfragments\thex\tsections_with\tn_sections\tstrat_null_max\tshift_null_max\tnull_max_over_observed\tadmitted\thas_units\n")
        for q in pools:
            f = int(factor_ids[q["L"]]); r = "" if q["ratio"] is None else f"{q['ratio']:.3f}"
            fh.write(f"{f}\t{alias_map.get(f, '')}\t{len(q['frags'])}\t{q['hex']}\t{q['secs']}\t{S}\t{'' if q['nmax'] is None else q['nmax']}\t{'' if q['smax'] is None else q['smax']}\t{r}\t{int(q['admitted'])}\t{int(q['has_units'])}\n")
    dec = coord_decimals(pitch)             # coordinate decimals: 2 (the writers of record) on every lattice >= 1 raw unit
    with gzip.open(os.path.join(out_dir, "fragment_assignments.tsv.gz"), "wt") as fh:
        fh.write("x\ty\tpool\tsection\n")
        for q in pools:
            if not q["admitted"]: continue
            for fr in q["frags"]:
                for i in fr["idx"]: fh.write(f"{xy[i, 0]:.{dec}f}\t{xy[i, 1]:.{dec}f}\tP{int(factor_ids[q['L']])}\t{sid(fr['sec'])}\n")
    ap_ = [q for q in pools if q["admitted"]]
    summary["fragment_pools"] = dict(reported=len(pools), admitted=len(ap_), admitted_hex=int(sum(q["hex"] for q in ap_)),
                                     admitted_without_units=int(sum(1 for q in ap_ if not q["has_units"])))
    def kind_of(u):                    # Amendment 13: a C5-flagged unit whose program labels a coarse domain elsewhere is a satellite of it
        if (u["program_col"], bool(u.get("zpass"))) not in background: return u["kind"]
        return "satellite" if is_sat(u) else "background"
    unit_id = -np.ones(len(xy), int)
    with open(os.path.join(out_dir, "thin_units.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["unit", "program", "alias", "size", "size_pre", "pieces", "extent_um", "coherence", "enrichment", "ribbon", "width", "band_frac", "flank_programs", "max_cos", "kind", "pass"])
        for t, u in enumerate(adm, 1):
            f = int(factor_ids[u["program_col"]]); unit_id[comp == u["comp"]] = t
            w.writerow([f"T{t:03d}", f, alias_map.get(f, ""), u["size"], u["size_pre"], u["pieces"], u["extent_um"], u["coherence"], u["enrichment"], int(u["ribbon"]), u["width"], u["band_frac"],
                        ",".join(str(int(factor_ids[c])) for c in u["flank_cols"]), u["max_cos"], kind_of(u), "zone" if u["zpass"] else "main"])
    with gzip.open(os.path.join(out_dir, "thin_assignments.tsv.gz"), "wt") as fh:
        fh.write("x\ty\tunit\n")
        for i in np.where(unit_id > 0)[0]:
            fh.write(f"{xy[i, 0]:.{dec}f}\t{xy[i, 1]:.{dec}f}\tT{unit_id[i]:03d}\n")
    feats = []; dropped_geo = []
    for t, u in enumerate(adm, 1):
        pts = xy[comp == u["comp"]]; rings = alpha_shape_polys(pts, 5 * pitch)
        if not rings: dropped_geo.append(t); continue
        f = int(factor_ids[u["program_col"]]); name = (alias_map.get(f) or f"F{f}").replace("/", "-")   # '/' is the app's group separator
        feats.append({"type": "Feature", "geometry": {"type": "MultiPolygon", "coordinates": [[r] for r in rings]},
                      "properties": {"title": f"THIN.{name}/T{t:03d}", "level": "thin", "unit": f"T{t:03d}", "program": f, "n_hex": u["size"],
                                     "extent_um": u["extent_um"], "coherence": u["coherence"], "width": u["width"], "kind": kind_of(u), "pass": "zone" if u["zpass"] else "main", "source": source}})
    json.dump({"type": "FeatureCollection", "features": feats}, open(os.path.join(out_dir, "thin_units.geojson"), "w"))
    summary["geojson_dropped_units"] = dropped_geo                       # units with no alpha-shape ring (flat point sets); in the TSVs, not the geojson
    # Amendment 23 item 3: reported, never deciding — new files only, so every file above is the same with or without them
    ex = dict(P=P, sec=sec, S=S, mol=molecules, adj=kw["adj"], pitch=pitch, remainder=bool(enrichment_remainder), xy=xy, sec_ids=sec_ids, profile=prm)
    if molecules is not None:
        write_unit_extras(os.path.join(out_dir, "thin_units_extra.tsv"), adm, comp, factor_ids, min_size, **ex)
    write_pool_extras(os.path.join(out_dir, "fragment_pools_extra.tsv"), pools, factor_ids, frag_min, c1_abs, np.random.default_rng([seed, 23]), sec_ix, **ex)
    json.dump(summary, open(os.path.join(out_dir, "summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))
    return summary


def _enrichment_fn(P, sec_ix, sec, mol, remainder):
    """enr(H, s, L, weighted) = (sum w_h P_hL / sum w_h over H) / the same over section s, or over s minus H under `remainder`; w = 1
    (area) or molecules (weighted: both sides). Section sums are computed once per (section, program) and cached; None when a side
    carries no weight."""
    cache = {}
    def side(s, L, weighted):
        k = (s, L, weighted)
        if k not in cache:
            ix = sec_ix[s]; w = mol[ix] if weighted else None
            cache[k] = (float(P[ix, L].sum(dtype=np.float64)), float(len(ix))) if w is None else (float((w * P[ix, L]).sum()), float(w.sum()))
        return cache[k]
    def enr(H, s, L, weighted=False):
        wh = mol[H] if weighted else np.ones(len(H))
        if wh.sum() <= 0: return None
        a, b = side(s, L, weighted)
        if remainder:
            ins = sec[H] == s; a -= float((wh[ins] * P[H[ins], L]).sum()); b -= float(wh[ins].sum())
        if b <= 0: return None
        return float((wh * P[H, L]).sum()) / float(wh.sum()) / max(a / b, 1e-6)
    return enr


def _largest_piece(H, xy, pitch):
    """Size of the largest connected piece of the hexagons H on the 1.6 p graph."""
    if len(H) < 2: return int(len(H))
    csr_matrix, connected_components, cKDTree = _deps()
    e = cKDTree(xy[H]).query_pairs(r=pitch * 1.6, output_type="ndarray")
    lab = connected_components(csr_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(H),) * 2), directed=False)[1]
    return int(np.bincount(lab).max())


def _hop(ids, adj):
    """Every neighbour (1.6 p pair graph) of the hexagons ids."""
    ip, ix = adj; st, ln = ip[ids], ip[ids + 1] - ip[ids]
    flat = np.repeat(st - np.r_[0, np.cumsum(ln)[:-1]], ln) + np.arange(int(ln.sum()))
    return np.unique(ix[flat])


def _fmt(v, nd=4):
    return "" if v is None else (f"{v:.{nd}f}" if isinstance(v, float) else str(v))


def write_unit_extras(path, adm, comp, factor_ids, min_size, P, sec, S, mol, adj, pitch, remainder, xy, sec_ids=None, *, profile=None):
    """Amendment 23 item 3, per admitted unit (row order = thin_units.tsv). On the candidate body (the hexagons thin_units' coherence and
    enrichment are measured on): its molecules, molecules per hexagon over its section's, and the molecule-weighted enrichment (both sides
    weighted) beside the area enrichment of thin_units. On the unit's final hexagons: the sparse core — whether, without its hexagons under
    the profile's sparse_mol molecules, its largest connected piece still reaches the unit minimum."""
    SPARSE_MOL = thin_params(profile)["sparse_mol"]
    with open(path, "w") as fh:
        fh.write("unit\tprogram\tsection\tbody_hex\tbody_molecules\tmol_per_hex_rel\tenrichment\tenrichment_mol\tsize\tsparse_core_hex\tsparse_core\n")
        enr = _enrichment_fn(P, [np.where(sec == s)[0] for s in range(S)], sec, mol, remainder)
        msec = np.bincount(sec, weights=mol, minlength=S) / np.maximum(np.bincount(sec, minlength=S), 1)   # mean molecules per hexagon by section
        for t, u in enumerate(adm, 1):
            H, s, L = u["idx"], u["sec"], u["program_col"]
            rel = float(mol[H].mean() / msec[s]) if msec[s] > 0 else None
            fin = np.where(comp == u["comp"])[0]; core = _largest_piece(fin[mol[fin] >= SPARSE_MOL], xy, pitch)
            fh.write(f"T{t:03d}\t{int(factor_ids[L])}\t{s if sec_ids is None else int(sec_ids[s])}\t{len(H)}\t{int(round(float(mol[H].sum())))}\t{_fmt(rel)}\t{u['enrichment']}\t"
                     f"{_fmt(enr(H, s, L, True), 2)}\t{u['size']}\t{core}\t{int(core >= min_size)}\n")


def write_pool_extras(path, pools, factor_ids, frag_min, c1_abs, rng, sec_ix, P, sec, S, mol, adj, pitch, remainder, xy, sec_ids=None, *, profile=None):
    """Amendment 23 item 3, per fragment pool and section (one row per (program, section holding its fragments); reported, never deciding).
    Pool-wide: sections holding fragments of the sections where the program is present at all (a hexagon with share >= the C1 floor), and
    the largest section's share of the pool's hexagons. Per section: fragments and hexagons; the area and molecule-weighted enrichment of
    the section's fragment hexagons together (reference as the run: whole section, or its rest under enrichment_remainder); molecules per
    hexagon relative to the section; fragments whose hexagons with >= SPARSE_MOL molecules still hold frag_min together; the inside-to-ring
    share contrast (ring = the hexagons within RING_HOPS steps of the fragments, outside them); nearest-neighbour dispersion of the fragment
    centroids against NN_DRAWS tissue-restricted random placements of as many hexagon centres in the section (ratio < 1 = clustered; p =
    share of placements at least as clustered, one-sided); and the rank among the programs with fragments in the section on each measure
    (1 = most structure-like: largest hex, fragments, enrichments, contrast; smallest NN ratio; ties share the best rank).
    SPARSE_MOL / RING_HOPS / NN_DRAWS are the profile's sparse_mol / ring_hops / nn_draws."""
    _, _, cKDTree = _deps()
    prm = thin_params(profile); SPARSE_MOL, RING_HOPS, NN_DRAWS = prm["sparse_mol"], prm["ring_hops"], prm["nn_draws"]
    enr = _enrichment_fn(P, sec_ix, sec, mol, remainder)
    rows = []
    for q in pools:
        L = q["L"]; fr = q["frags"]
        present = [s for s in range(S) if (P[sec_ix[s], L] >= c1_abs).any()]
        with_ = sorted({f["sec"] for f in fr}); hx = {s: sum(len(f["idx"]) for f in fr if f["sec"] == s) for s in with_}
        for s in with_:
            fs = [f for f in fr if f["sec"] == s]; H = np.concatenate([f["idx"] for f in fs])
            ring = np.setdiff1d(_hop(H, adj), H)
            for _ in range(RING_HOPS - 1): ring = np.setdiff1d(np.union1d(ring, _hop(ring, adj)), H)
            contrast = float(P[H, L].mean()) / max(float(P[ring, L].mean()), 1e-6) if len(ring) else None
            nn = p_nn = None
            if len(fs) >= 2:
                cen = np.array([xy[f["idx"]].mean(0) for f in fs]); obs = float(cKDTree(cen).query(cen, k=2)[0][:, 1].mean())
                pool_s = sec_ix[s]; k = len(fs)
                rnd = np.array([cKDTree(xy[d]).query(xy[d], k=2)[0][:, 1].mean() for d in (rng.choice(pool_s, k, replace=False) for _ in range(NN_DRAWS))]) if len(pool_s) >= k else None
                if rnd is not None and rnd.mean() > 0: nn = obs / float(rnd.mean()); p_nn = float((1 + (rnd <= obs).sum()) / (NN_DRAWS + 1))
            r = dict(_s=s, program=int(factor_ids[L]), section=s if sec_ids is None else int(sec_ids[s]), fragments=len(fs), hex=int(len(H)), sections_with=len(with_), sections_present=len(present),
                     largest_section_share=max(hx.values()) / q["hex"], admitted=int(q["admitted"]),
                     enrichment=enr(H, s, L), ring_contrast=contrast, nn_ratio=nn, nn_p=p_nn,
                     molecules=None, mol_per_hex_rel=None, enrichment_mol=None, sparse_core_fragments=None)
            if mol is not None:
                m_s = mol[sec_ix[s]].mean()
                r.update(molecules=int(round(float(mol[H].sum()))), mol_per_hex_rel=float(mol[H].mean() / m_s) if m_s > 0 else None,
                         enrichment_mol=enr(H, s, L, True),
                         sparse_core_fragments=int(sum(_largest_piece(f["idx"][mol[f["idx"]] >= SPARSE_MOL], xy, pitch) >= frag_min for f in fs)))
            rows.append(r)
    ranked = (("hex", -1), ("fragments", -1), ("enrichment", -1), ("enrichment_mol", -1), ("ring_contrast", -1), ("nn_ratio", 1))
    for s in range(S):
        rs = [r for r in rows if r["_s"] == s]                  # the compacted index: r["section"] holds the original id
        for key, sgn in ranked:
            for r in rs:
                v = r[key]; r["rank_" + key] = None if v is None else 1 + sum(1 for o in rs if o[key] is not None and sgn * o[key] < sgn * v)
    cols = ["program", "section", "fragments", "hex", "sections_with", "sections_present", "largest_section_share", "admitted", "enrichment",
            "enrichment_mol", "molecules", "mol_per_hex_rel", "sparse_core_fragments", "ring_contrast", "nn_ratio", "nn_p"] + ["rank_" + k for k, _ in ranked]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r[c], 2 if c.startswith("enrichment") else 4) for c in cols) + "\n")


def _selftest():
    """Synthetic hex lattice: two big programs A|B, a 2-wide ribbon of C at the interface, a 2-wide ribbon of A2 (a sibling of A,
    cosine 0.95) inside A, speckle elsewhere. Expect: C admitted; A2 rejected by C4; speckle rejected.
    Every expectation was written for the pup's registered constants: the selftest runs under the pup profile, named explicitly."""
    import functools
    from cartoagent_lite.domains import smooth_majority, connected_domains
    PUP = thin_params("pup_xenium5k")
    score = functools.partial(globals()["score"], profile=PUP)              # noqa: F823 (local names: every call below names the profile)
    run_arrays = functools.partial(globals()["run_arrays"], profile=PUP)
    MIN_SIZE, C3_WIDTH = PUP["min_size"], PUP["c3_width"]
    rng = np.random.default_rng(1)
    n = 120; pts = []; 
    for j in range(n):
        for i in range(n):
            pts.append((i + 0.5 * (j % 2), j * np.sqrt(3) / 2))
    xy = np.array(pts) * 18.0; N = len(xy)                       # 18-um lattice
    lab = np.where(xy[:, 0] < 60 * 18, 0, 1)                      # A left, B right
    ribbon = (xy[:, 0] >= 59 * 18) & (xy[:, 0] < 61 * 18); lab[ribbon] = 2          # C at the interface
    sib = (xy[:, 0] >= 20 * 18) & (xy[:, 0] < 22 * 18) & (xy[:, 1] > 10 * 18); lab[sib] = 3   # A2 inside A
    spk = rng.random(N) < 0.02; lab[spk] = rng.integers(4, 8, spk.sum())
    F = 8; P = np.full((N, F), 0.03, np.float32); P[np.arange(N), lab] = 0.79
    tree, nbr, pitch = lattice(xy)
    lab10 = smooth_majority(lab, nbr, 10, nlab=F)
    dom, n_dom = connected_domains(lab10, xy, tree, 200, 1.6, pitch)
    coarse_lab = np.array([np.bincount(lab10[dom == d]).argmax() for d in range(n_dom)])
    B = 0.02 * rng.random((320, F))                                              # sparse gene blocks per program
    for f in range(F): B[f * 40:(f + 1) * 40, f] += rng.random(40)
    B[:, 3] = B[:, 0] + 0.1 * rng.random(320)                                   # A2 = a sibling of A
    B /= np.linalg.norm(B, axis=0, keepdims=True); cos = B.T @ B
    lab2 = smooth_majority(lab, nbr, 2, nlab=F)
    units, comp, band = score(xy, P, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos)
    adm = {u["program_col"]: u for u in units if u["admitted"]}
    assert 2 in adm and adm[2]["C3"], f"interface ribbon C not admitted: {[u for u in units if u['program_col']==2]}"
    assert max(cos[0, 1], cos[0, 2], cos[1, 2]) < 0.3, "toy betas: unrelated programs must be distinct"
    assert 3 not in adm and any(u["program_col"] == 3 and not u["C4"] for u in units), "sibling ribbon A2 should fail C4"
    assert not any(u["program_col"] >= 4 for u in adm.values()), "speckle admitted"
    assert cos[0, 3] >= 0.9, cos[0, 3]
    # Amendment 5 (soft candidates): a 1-wide MIXTURE ribbon of program 4 along the top of B (P 0.40 vs the flank's 0.45,
    # so B stays the argmax and the argmax tier cannot see it); soft mode must admit it, argmax mode must not.
    mix = (xy[:, 0] >= 61 * 18) & (xy[:, 1] >= 100 * 18 * np.sqrt(3) / 2) & (xy[:, 1] < 101 * 18 * np.sqrt(3) / 2)
    P[mix] = 0.02; P[mix, 1] = 0.45; P[mix, 4] = 0.40
    assert (np.argmax(P[mix], 1) == 1).all()
    units_s, comp_s, _ = score(xy, P, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos, mode="soft")
    adm_s = {u["program_col"]: u for u in units_s if u["admitted"]}
    assert 4 in adm_s and adm_s[4]["C3"] and 2 in adm_s, f"soft mode: mixture ribbon (4) and C should be admitted: {sorted(adm_s)}"
    units_a, _, _ = score(xy, P, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos)
    assert 4 not in {u["program_col"] for u in units_a if u["admitted"]}, "argmax mode should not see the mixture ribbon"
    assert not any(u["program_col"] in (0, 1) for u in adm_s.values()), "own-domain programs must not form soft units"
    assert len(set(comp_s[comp_s >= 0])) == len(adm_s), "soft units must partition their hexagons"
    assert all(u["pieces"] == 1 for u in adm_s.values()), {k: u["pieces"] for k, u in adm_s.items()}
    assert adm_s[4]["kind"] == "thin" and adm_s[4]["width"] <= 1.5, adm_s[4]
    # Amendment 7: a compact sub-floor body (12x12 block of program 5 inside A, 144 hex) is admitted as kind compact; a compact
    # body at/above the floor (15x15 block of program 6 inside B, 225 hex) is rejected by C3 (width ~ sqrt(n), not thin)
    blk = (xy[:, 0] >= 30 * 18) & (xy[:, 0] < 42 * 18) & (xy[:, 1] >= 30 * 18 * np.sqrt(3) / 2) & (xy[:, 1] < 42 * 18 * np.sqrt(3) / 2)
    P[blk] = 0.02; P[blk, 5] = 0.8
    big = (xy[:, 0] >= 80 * 18) & (xy[:, 0] < 95 * 18) & (xy[:, 1] >= 30 * 18 * np.sqrt(3) / 2) & (xy[:, 1] < 45 * 18 * np.sqrt(3) / 2)
    P[big] = 0.02; P[big, 6] = 0.8
    bnd = (xy[:, 0] >= 57 * 18) & (xy[:, 0] < 63 * 18) & (xy[:, 1] >= 60 * 18 * np.sqrt(3) / 2) & (xy[:, 1] < 100 * 18 * np.sqrt(3) / 2)  # 6x40 block (240 hex) astride A|B
    P[:, 7] = 0.0005; P[bnd] = 0.02; P[bnd, 7] = 0.2                                   # a rare program (enrichment ~50x) on a boundary: a zone
    units_7, _, _ = score(xy, P, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos, mode="soft")
    adm_7 = {u["program_col"]: u for u in units_7 if u["admitted"]}
    assert 5 in adm_7 and adm_7[5]["kind"] == "compact" and adm_7[5]["width"] > C3_WIDTH, [u for u in units_7 if u["program_col"] == 5]
    assert 6 not in adm_7 and any(u["program_col"] == 6 and not u["C3"] and u["size"] >= 200 for u in units_7), [u for u in units_7 if u["program_col"] == 6]
    z7 = [u for u in units_7 if u["program_col"] == 7]
    assert 7 in adm_7 and adm_7[7]["kind"] == "zone" and adm_7[7]["zpass"] and adm_7[7]["size_pre"] >= 200, "a rare boundary body at the relaxed floor is a zone: " + str(z7)
    assert not any(u["program_col"] == 7 and not u["zpass"] and u["admitted"] for u in units_7), "the main pass must not admit the zone body"
    # Amendment 17: a sub-floor MINORITY body — program 8 at 0.11 of each hexagon in a 3 x 30 strip (90 hex) inside domain A — is missed by
    # the Amendment 1-16 rule (main pass needs 0.15; the zone pass needs the floor) and admitted with zone_subfloor
    jj = np.rint(xy[:, 1] / (18 * np.sqrt(3) / 2)).astype(int); ii = np.rint(xy[:, 0] / 18 - 0.5 * (jj % 2)).astype(int)   # lattice indices
    P8 = np.hstack([P, np.full((len(P), 2), 0.0005, P.dtype)]); cos8 = np.zeros((P8.shape[1],) * 2); cos8[:F, :F] = cos; cos8[F, F] = cos8[F + 1, F + 1] = 1.0
    strip = (ii >= 45) & (ii < 48) & (jj >= 80) & (jj < 110); assert strip.sum() == 90, strip.sum()
    P8[strip, 8] = 0.11
    off = [u for u in score(xy, P8, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft")[0] if u["program_col"] == 8 and u["admitted"]]
    on = [u for u in score(xy, P8, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True)[0] if u["program_col"] == 8 and u["admitted"]]
    assert not off, "registered rule must not admit the minority strip: " + str(off)
    assert len(on) == 1 and on[0]["zpass"] and on[0]["size"] == 90 and on[0]["kind"] in ("thin", "compact", "interface"), "zone_subfloor must admit it: " + str(on)
    on_all = score(xy, P8, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True)[0]
    assert any(u["program_col"] == 7 and u["kind"] == "zone" and u["admitted"] for u in on_all), "the at-floor zone must be unchanged under zone_subfloor"
    # a soft null with Pcand = the field shifted by 30 hexagons must not admit the translated ribbons (C1 measured on the true field)
    sh = np.roll(np.arange(len(xy)), 30 * n + 30)   # 30 rows down and 30 columns right: every structure lands on foreign tissue
    units_n, _, _ = score(xy, P, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos, mode="soft", Pcand=P[sh])
    assert sum(u["size"] for u in units_n if u["admitted"]) < 0.2 * sum(u["size"] for u in units_7 if u["admitted"]), "shifted-field null admitted too much"
    # a section whose tier-1 partition has no domain at all (coarse_dom all -1, coarse_lab empty) must run in soft mode
    units_e, _, _ = score(xy, P, lab2, -np.ones(len(xy), int), np.zeros(0, int), nbr, tree, pitch, 200, cos, mode="soft")
    assert isinstance(units_e, list), "soft mode must run on a section with no coarse domain"
    # an empty coarse layer arrives as a FLOAT array (np.array of an empty list): it must still run
    assert isinstance(score(xy, P, lab2, -np.ones(len(xy), int), np.array([]), nbr, tree, pitch, 200, cos, mode="soft")[0], list)
    # Amendment 19 (a): a core of program 8 at 0.30 (3 x 10 = 30 hex) inside a 0.11 halo (7 x 16 = 112 hex): the main pass sees the core,
    # the zone pass sees core + halo. One structure, ONE unit: the zone body is the core's twin and is not admitted (before Amendment 19
    # the ownership step split it into the main core plus a second, 82-hex halo unit of the same program carrying the body's statistics)
    P9 = P8.copy(); halo = (ii >= 45) & (ii < 52) & (jj >= 50) & (jj < 66); core = (ii >= 47) & (ii < 50) & (jj >= 53) & (jj < 63)
    P9[halo, 8] = 0.11; P9[core, 8] = 0.30; assert halo.sum() == 112 and core.sum() == 30
    u9 = [u for u in score(xy, P9, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True)[0] if u["program_col"] == 8 and abs(u["cy"] - xy[halo, 1].mean()) < 200]
    assert sum(u["admitted"] for u in u9) == 1 and any(u["admitted"] and not u["zpass"] and u["size"] == 30 for u in u9) and any(u["twin"] and u["zpass"] for u in u9), u9
    # Amendment 19 (b): a 2-wide minority ribbon of program 9 at 0.11, 220 hex (at/above the floor): thin at any size, so admitted as kind
    # thin under zone_subfloor (Amendment 17 alone rejected it at the floor while admitting it below)
    rib = (ii >= 10) & (ii < 12) & (jj >= 5) & (jj < 115); P9[rib, 9] = 0.11; assert rib.sum() == 220
    u10 = [u for u in score(xy, P9, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True)[0] if u["program_col"] == 9]
    assert any(u["admitted"] and u["kind"] == "thin" and u["zpass"] and u["size"] == 220 for u in u10), u10
    # Amendment 14: the candidate minimum as an area. Twenty hexagons' area at this pitch reproduces the default candidates byte
    # for byte; sixteen hexagons' area lets a 4x4 body of program 5 (16 hex, invisible at the registered 20) become a candidate;
    # a following default run is unaffected, because the minimum is a per-call value.
    import tempfile, shutil
    sm = (ii >= 100) & (ii < 104) & (jj >= 10) & (jj < 14)                                     # a 4x4 block by lattice index, inside B
    assert sm.sum() == 16, sm.sum()
    P[sm] = 0.02; P[sm, 5] = 0.8
    hexarea = (3 ** 0.5 / 2) * pitch ** 2
    tmp = tempfile.mkdtemp(prefix="thin_tier_a14_")
    def cands(**kw):
        d = os.path.join(tmp, "_".join(f"{k}{v}" for k, v in kw.items()) or "default"); run_arrays(xy, P, np.arange(F), P.argmax(1), dom, coarse_lab, cos, 200, d, mode="soft", **kw)
        return open(os.path.join(d, "candidates.tsv")).read(), json.load(open(os.path.join(d, "summary.json")))
    c_def, s_def = cands()
    c_20, s_20 = cands(min_area_um2=20 * hexarea)
    c_16, s_16 = cands(min_area_um2=16 * hexarea)
    c_def2, s_def2 = cands()
    assert s_def["min_size"] == MIN_SIZE == 20 and s_20["min_size"] == 20 and s_16["min_size"] == 16, (s_def["min_size"], s_20["min_size"], s_16["min_size"])
    c_15p, s_15p = cands(min_area_um2=15.3 * hexarea); assert s_15p["min_size"] == 16, s_15p["min_size"]    # rounded up, never under the area asked
    shutil.rmtree(tmp)
    assert c_20 == c_def, "20 hexagons' area must reproduce the registered default"
    rows16 = [r.split("\t") for r in c_16.splitlines()[1:]]
    assert any(r[0] == "5" and r[2] == "16" for r in rows16), "the 16-hex body of program 5 must be a candidate at min_size 16"
    assert not any(r[0] == "5" and r[2] == "16" for r in (r.split("\t") for r in c_def.splitlines()[1:])), "it must not be one at the registered 20"
    assert c_def2 == c_def and MIN_SIZE == 20, "a default run after an override must be unaffected"
    # --keep-index: a kit that dropped three rows; the expansion restores its rows, re-fills the dropped ones as unassigned with
    # their argmax factor, and refuses a wrong length or a duplicate index
    A_full = np.c_[lab.astype(float), (dom + 1).astype(float)]
    drop = np.array([5, 700, N - 1]); ki = np.setdiff1d(np.arange(N), drop)
    A_exp = expand_assignments(A_full[ki], ki, xy, lab, np.arange(F), 0.6 * pitch)          # lattice rows: no kept row within 0.6 pitch
    assert A_exp.shape == A_full.shape and (A_exp[ki] == A_full[ki]).all() and (A_exp[drop, 1] == 0).all() and (A_exp[drop, 0] == lab[drop]).all()
    xy_d = np.r_[xy, xy[[5]] + np.array([[2.0, 1.0]])]                                     # a near-duplicate 2.2 um from row 5, dropped by a 0.6-pitch kit
    lab_d = np.r_[lab, [7]]; ki_d = np.arange(N)                                             # the kit kept every lattice row, dropped the duplicate
    A_d = expand_assignments(A_full, ki_d, xy_d, lab_d, np.arange(F), 0.6 * pitch)
    assert (A_d[N] == A_full[5]).all(), "a dropped near-duplicate must inherit its kept representative's assignment"
    for bad in (ki[:-1], np.r_[ki[:-1], ki[0]]):
        try:
            expand_assignments(A_full[ki], bad, xy, lab, np.arange(F), 0.6 * pitch); raise AssertionError("a bad keep index was accepted")
        except SystemExit:
            pass
    # Amendment 15. (i) The zone pass runs at every rung of the C1 ladder: the 240-hex zone of program 7 is in the 0.10 and 0.05 rungs too
    bk = s_def["sensitivity_c1_abs_admitted_hex_by_kind"]
    assert bk["abs0.15"]["zone"] == 240 and bk["abs0.10"]["zone"] == 240 and bk["abs0.05"]["zone"] == 240, bk
    assert s_def["zone_pass"] is True and s_def["shift_units"] == [1000.0, 3000.0] and s_def["units_per_um"] == 1.0 and s_def["c1_abs"] == 0.15, s_def
    # (ii) a dataset in half-micrometre units: the same lattice at units_per_um 2 gives the same candidates (program, size, kind), pitch_um 18,
    #      the min-area conversion at the physical pitch, and a shift null drawn in dataset units of twice the length
    tmp = tempfile.mkdtemp(prefix="thin_tier_a15_")
    run_arrays(xy * 2.0, P, np.arange(F), P.argmax(1), dom, coarse_lab, cos, 200, tmp, mode="soft", units_per_um=2.0, min_area_um2=20 * hexarea)
    s_u = json.load(open(os.path.join(tmp, "summary.json"))); c_u = open(os.path.join(tmp, "candidates.tsv")).read(); shutil.rmtree(tmp)
    key = lambda txt: [tuple(r.split("\t")[i] for i in (0, 1, 4, 9)) for r in txt.splitlines()[1:]]      # program, size, extent_um, kind
    assert key(c_u) == key(c_def) and s_u["min_size"] == 20 and abs(s_u["pitch_um"] - 18.0) < 0.05 and s_u["pitch_units"] > 35 and s_u["shift_units"] == [2000.0, 6000.0] and s_u["shift_um"] == [1000.0, 3000.0], (s_u["min_size"], s_u["pitch_um"], s_u["shift_units"])
    # (iii) --flankless surround: with no coarse domain at all, the sibling ribbon A2 (program 3, cosine 0.97 to the A it sits in) passes C4
    #       vacuously under the registered rule and fails it when the unassigned surround's label stands in as the flank
    units_v, _, _ = score(xy, P, lab2, -np.ones(len(xy), int), np.zeros(0, int), nbr, tree, pitch, 200, cos, mode="soft")
    units_su, _, _ = score(xy, P, lab2, -np.ones(len(xy), int), np.zeros(0, int), nbr, tree, pitch, 200, cos, mode="soft", flankless="surround")
    adm_v = {u["program_col"] for u in units_v if u["admitted"]}; adm_su = {u["program_col"] for u in units_su if u["admitted"]}
    assert 3 in adm_v and 3 not in adm_su and any(u["program_col"] == 3 and u["flank_src"] == "surround" and not u["C4"] for u in units_su), (adm_v, adm_su)
    assert all(u["flank_src"] == "" for u in units_v) and all(u["attach"] < 0 for u in units_su), "no domain, no attach"
    # (iv) C3 in micrometres: 72 / 252 um equal the registered 4 hexagons / 14 pitches on this exact 18-um lattice (candidates byte for byte);
    #      the bars are real numbers (72 um / pitch), so a measured pitch of 17.998 um gives 4.0004, not a rounded-up 5
    tmp = tempfile.mkdtemp(prefix="thin_tier_a15c3_")
    run_arrays(xy, P, np.arange(F), P.argmax(1), dom, coarse_lab, cos, 200, tmp, mode="soft", c3_width_um=72.0, c3_extent_um=252.0)
    s_c3 = json.load(open(os.path.join(tmp, "summary.json"))); c_c3 = open(os.path.join(tmp, "candidates.tsv")).read(); shutil.rmtree(tmp)
    assert abs(s_c3["c3_width"] - 4) < 1e-9 and abs(s_c3["c3_len"] - 14) < 1e-9 and c_c3 == c_def, (s_c3["c3_width"], s_c3["c3_len"])
    # (v) the null path end to end (two draws of each null; it was the one route no selftest ran — the first cluster re-run tripped on it):
    #     the shift is drawn in dataset units of twice the micrometre length, the C5 / G2 fields are written, the zone survives both nulls
    tmp = tempfile.mkdtemp(prefix="thin_tier_a15null_")
    s_n = run_arrays(xy * 2.0, P, np.arange(F), P.argmax(1), dom, coarse_lab, cos, 200, tmp, mode="soft", n_null=2, seed=0, units_per_um=2.0)
    nb_rows = [r.split("\t") for r in open(os.path.join(tmp, "null_by_program.tsv")).read().splitlines()[1:]]
    cand = list(csv.DictReader(open(os.path.join(tmp, "candidates.tsv")), delimiter="\t")); shutil.rmtree(tmp)
    assert s_n["rejected_by"]["C3"] == sum(r["C3"] == "0" and r["twin"] == "0" for r in cand) and s_n["twins"][0] == sum(r["twin"] == "1" for r in cand), s_n   # twins are not C3 failures
    assert s_n["shift_units"] == [2000.0, 6000.0] and "G2_retained" in s_n and "G2b_retained" in s_n, s_n
    hi = s_n["shift_hi_um"][0]; assert 1100.0 > hi > 900.0 and hi / 3 <= s_n["shift_draw_um"][0] <= s_n["shift_draw_um"][1] <= hi, s_n["shift_draw_um"]   # the drawn lengths in um (H1); the 4 mm2 toy section caps the shift at 0.5 x sqrt(area) (Amendment 22)
    assert s_def["zone_subfloor"] is True and "sensitivity_admitted_hex" not in s_def and s_def["admitted_by_pass"]["zone"][1] >= 240, s_def
    assert any(r[0] == "7" and r[2] == "zone" and r[9] == "0" for r in nb_rows), "the zone body must survive both nulls: " + str(nb_rows)
    # Amendment 20 (a): one structure, one unit for every kind — an at-floor BOUNDARY halo of program 8 (6 x 40 astride A|B at 0.11,
    # kind zone) around an admitted 3 x 10 main core at 0.30 is the core's twin (Amendment 19 exempted kind zone: two units)
    P10 = P8.copy(); P10[:, 8] = 0.0001
    zh = (ii >= 57) & (ii < 63) & (jj >= 10) & (jj < 50); zc = (ii >= 59) & (ii < 62) & (jj >= 20) & (jj < 30)
    P10[zh, 8] = 0.11; P10[zc, 8] = 0.30; assert zh.sum() == 240 and zc.sum() == 30
    u20 = [u for u in score(xy, P10, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True)[0] if u["program_col"] == 8]
    assert [(u["zpass"], u["size"]) for u in u20 if u["admitted"]] == [(False, 30)] and any(u["twin"] and u["zpass"] and u["kind"] == "zone" for u in u20), u20
    # (b) a structure whose main-pass core is REJECTED keeps its unit: an 8 x 8 core of program 9 at 0.30 (not thin, not compact, off the
    # boundary: C3 fails) inside an 8 x 21 body at 0.11 (168 hex, compact) — the body is admitted (Amendment 19 matched any candidate: none)
    P11 = P8.copy(); bb = (ii >= 80) & (ii < 88) & (jj >= 55) & (jj < 76); bc = (ii >= 80) & (ii < 88) & (jj >= 60) & (jj < 68)
    P11[bb, 9] = 0.11; P11[bc, 9] = 0.30; assert bb.sum() == 168 and bc.sum() == 64
    u21 = [u for u in score(xy, P11, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True)[0] if u["program_col"] == 9]
    assert any(not u["zpass"] and not u["C3"] for u in u21) and [(u["zpass"], u["size"]) for u in u21 if u["admitted"]] == [(True, 168)], u21
    # (c) in a null the candidates come from the scrambled field and C1 from the true one: a scrambled core over a uniform true body fails C1,
    # so it cannot claim the body as its twin
    P12 = P8.copy(); ub_ = (ii >= 95) & (ii < 103) & (jj >= 85) & (jj < 106); P12[ub_, 9] = 0.12
    Pc12 = P12.copy(); Pc12[(ii >= 97) & (ii < 101) & (jj >= 90) & (jj < 98), 9] = 0.30
    u22 = [u for u in score(xy, P12, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True, Pcand=Pc12)[0] if u["program_col"] == 9]
    assert any(u["admitted"] and u["zpass"] for u in u22) and not any(u["twin"] for u in u22), u22
    # (d) the width graph: on a lattice that keeps near-duplicate centres (40 % doubled 0.4 pitch away, as pmtiles exports do after a
    # pitch / 3 dedup), a 2-wide ribbon still scores ~2 on its own 1.6-pitch graph (the 6-NN graph lost links and scored it far wider)
    rj = np.random.default_rng(3); base = np.array([(i + 0.5 * (j % 2), j * np.sqrt(3) / 2) for j in range(60) for i in range(20)]) * 18.0
    dup = rj.random(len(base)) < 0.4; ang = rj.random(dup.sum()) * 2 * np.pi
    xj = np.r_[base, base[dup] + 7.2 * np.c_[np.cos(ang), np.sin(ang)]]; bi_ = np.r_[np.arange(len(base)), np.where(dup)[0]]
    tj, nj, pj = lattice(xj); rib_j = np.where(np.isin(bi_ % 20, (9, 10)))[0]
    wj = geodesic_width(rib_j, pair_graph(tj, pj), -np.ones(len(xj), int), xj, pj)
    assert wj <= 3.0, f"a 2-wide ribbon on a near-duplicate lattice must stay thin: width {wj:.2f}"
    # (f) Amendment 21: a twin whose main-pass partner loses ownership is retried, not erased. Program 9 (a 4 x 12 block at 0.40, higher
    # enrichment) takes the whole 3 x 10 core of program 8; the core falls under half its body, and the 0.11 body of program 8 (its twin)
    # claims the free 64 of its 112 hexagons. Before Amendment 21 the structure ended with no unit of program 8.
    P13 = P8.copy(); h13 = (ii >= 45) & (ii < 52) & (jj >= 50) & (jj < 66); c13 = (ii >= 47) & (ii < 50) & (jj >= 53) & (jj < 63)
    b13 = (ii >= 46) & (ii < 50) & (jj >= 52) & (jj < 64); P13[h13, 8] = 0.11; P13[c13, 8] = 0.30; P13[b13, 9] = 0.40
    assert h13.sum() == 112 and c13.sum() == 30 and b13.sum() == 48
    u23 = [u for u in score(xy, P13, lab2, dom, coarse_lab, nbr, tree, pitch, 200, cos8, mode="soft", zone_subfloor=True)[0] if abs(u["cy"] - xy[h13, 1].mean()) < 200]
    a8 = [u for u in u23 if u["program_col"] == 8 and u["admitted"]]
    assert any(u["program_col"] == 9 and u["admitted"] and not u["zpass"] and u["size"] == 48 for u in u23), u23
    assert any(u["program_col"] == 8 and not u["zpass"] and u.get("overlap") for u in u23), "the core must lose the ownership step: " + str(u23)
    assert len(a8) == 1 and a8[0]["zpass"] and a8[0].get("twin_retried") and a8[0]["size"] == 64, u23
    # exact link weights: a clean lattice's widths equal Amendment 7's hop-count widths (the 2-wide ribbon of program 4 scores <= 1.5 above)
    assert geodesic_width(np.where(mix)[0], pair_graph(tree, pitch), -np.ones(N, int), xy, pitch) == 1.0, "a 1-wide ribbon must score exactly 1"
    # (e) the fixes the 10-01 review found unguarded: flankless counting, -1 labels, label validation, physical bars around 18 um,
    # the units check, and zone_subfloor recorded as inert without the zone pass
    ue = score(xy, P, lab2, dom, np.array([-1, -1]), nbr, tree, pitch, 200, cos, mode="soft")[0]
    assert any(u["flank_src"] == "domain-unlabelled" and u["flank_cols"] == [] for u in ue) and not any(u["flank_src"] == "domain" for u in ue), "a -1 label tests nothing"
    for bad in (np.zeros((n_dom, F)), np.array([0.0, np.nan]), np.array([0, F])):
        try:
            run_arrays(xy, P, np.arange(F), P.argmax(1), dom, bad, cos, 200, tempfile.mkdtemp(), mode="soft"); raise AssertionError(f"bad coarse_lab accepted: {bad}")
        except ValueError:
            pass
    try:
        run_arrays(xy, P, np.arange(F), P.argmax(1), dom, coarse_lab, cos, 200, tempfile.mkdtemp(), mode="soft", lattice_um=36); raise AssertionError("units check skipped")
    except ValueError:
        pass
    for scale in (17.998 / 18, 18.002 / 18):
        tmp = tempfile.mkdtemp(); s_sc = run_arrays(xy * scale, P, np.arange(F), P.argmax(1), dom, coarse_lab, cos, 200, tmp, mode="soft", c3_width_um=72.0, c3_extent_um=252.0,
                                                    min_area_um2=20 * hexarea, lattice_um=18); shutil.rmtree(tmp)
        assert s_sc["c3_width"] == 4.0 and s_sc["c3_len"] == 14.0 and s_sc["min_size"] == 20, (scale, s_sc["c3_width"], s_sc["c3_len"], s_sc["min_size"])
    tmp = tempfile.mkdtemp(); s_nd = run_arrays(xy, P, np.arange(F), P.argmax(1), -np.ones(len(xy), int), np.zeros(0), cos, 200, tmp, mode="soft", zone_pass=False); shutil.rmtree(tmp)
    assert s_nd["zone_subfloor"] is False and s_nd["admitted_flankless"] == s_nd["admitted_by_flank_source"]["none"] and s_nd["admitted"] > 0, s_nd
    # Amendment 22: sections and fragment pools. The toy field is one section; its two halves moved 2 mm apart are two; "auto" on one
    # section reproduces sections=None exactly; cut by 36-um glass lines every 126 um (still one section), the C ribbon falls into
    # 12-hexagon pieces under the unit minimum and comes back as an admitted fragment pool
    from cartoagent_lite.sections import hexagon_sections
    assert hexagon_sections(xy, 18.0, profile=PUP["_profile"]).max() == 0
    s2 = hexagon_sections(xy + np.c_[np.where(xy[:, 0] < 60 * 18, 0.0, 2000.0), np.zeros(N)], 18.0, profile=PUP["_profile"])
    assert s2.max() == 1 and len(np.unique(s2[xy[:, 0] < 59 * 18])) == 1 and len(np.unique(s2[xy[:, 0] >= 61 * 18])) == 1, np.bincount(s2)
    outs = []
    for secs in ("auto", None):
        tmp = tempfile.mkdtemp(); run_arrays(xy, P, np.arange(F), P.argmax(1), dom, coarse_lab, cos, 200, tmp, mode="soft", sections=secs)
        outs.append(open(os.path.join(tmp, "thin_units.tsv")).read() + open(os.path.join(tmp, "candidates.tsv")).read()); shutil.rmtree(tmp)
    assert outs[0] == outs[1], "one auto-detected section must reproduce sections=None"
    chop = (xy[:, 1] % 126.0) < 90.0      # the ribbon kept on the upper half only: a whole-field stripe is 1.7 % of the toy, so dense that
    labf = np.where(xy[:, 0] < 60 * 18, 0, 1); labf[ribbon & (xy[:, 1] >= 60 * 18 * np.sqrt(3) / 2)] = 2   # chance triples of it nearly match
    labf[spk] = rng.integers(4, 8, spk.sum()); Pf = np.full((N, F), 0.03, np.float32); Pf[np.arange(N), labf] = 0.79   # its pieces in the permutation null
    tmp = tempfile.mkdtemp(); s_f = run_arrays(xy[chop], Pf[chop], np.arange(F), Pf[chop].argmax(1), dom[chop], coarse_lab, cos, 200, tmp, mode="soft", n_null=2, seed=0)
    pools = {int(r["program"]): r for r in csv.DictReader(open(os.path.join(tmp, "fragment_pools.tsv")), delimiter="\t")}
    units_f = [r for r in csv.DictReader(open(os.path.join(tmp, "thin_units.tsv")), delimiter="\t")]; shutil.rmtree(tmp)
    assert s_f["n_sections"] == 1 and not any(r["program"] == "2" for r in units_f), (s_f["n_sections"], units_f)
    assert 2 in pools and pools[2]["admitted"] == "1" and int(pools[2]["fragments"]) >= 6, pools.get(2)
    assert not any(pools[L]["admitted"] == "1" for L in pools if L >= 5), {L: pools[L] for L in pools if L >= 5}   # speckle is never a pool
    print(f"thin_tier selftest OK: pitch {pitch:.1f}, coarse domains {n_dom}, candidates {len(units)}, admitted {sorted(adm)} (C ribbon {adm[2]['size']} hex, coherence {adm[2]['coherence']}), A2 rejected by C4 (cos {cos[0,3]:.2f}); soft mode admits the mixture ribbon ({adm_s[4]['size']} hex, width {adm_s[4]['width']}) that argmax mode misses; compact sub-floor body admitted (width {adm_7[5]['width']}), compact >= floor rejected; shifted-field null admits {sum(u['size'] for u in units_n if u['admitted'])} hex")


def main_results(argv):
    """`thin_tier results ...`: the results-table entry (results_inputs + run_results)."""
    ap = argparse.ArgumentParser(prog="thin_tier results", description="thin tier on a punkst fit (results.tsv + model.tsv) with a domain kit or peel beds as tier 1")
    ap.add_argument("--results", required=True, help="punkst results.tsv of the fine fit (id, x, y, one column per program)")
    ap.add_argument("--model", required=True, help="the fit's model.tsv (betas)")
    ap.add_argument("--kit", required=True, help="domain kit directory: kit_report.txt (floor) + domain_map.npz (x, y, dom)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--lattice-um", type=float, required=True, help="the dataset's lattice in micrometres (checked against the measured pitch)")
    ap.add_argument("--units-per-um", type=positive_float, default=None, help="dataset coordinate units per micrometre (Stereo-seq: 2); default: the profile's units_per_um")
    profiles.add_cli_arg(ap)
    ap.add_argument("--peel-rows", help="peel_<ds>_rows.npz (x, y, bed): the peel beds replace the kit's domains as tier 1 (Amendment 16)")
    ap.add_argument("--peel-beds", help="peel_<ds>_beds.tsv (bed, stable, n_hex); required with --peel-rows")
    ap.add_argument("--hex", help="punkst hex file (col4 = molecules per hexagon): Amendment 23 item 3 report columns (report-only)")
    ap.add_argument("--sections", default="auto", help="auto (glass gaps, cartoagent_lite.sections) | none (one section) | a file of one section id per results row")
    ap.add_argument("--no-kit-filter", action="store_true", help="keep results rows absent from the kit map (unassigned) instead of dropping them (the runs of record drop them)")
    ap.add_argument("--candidates", choices=("argmax", "soft"), default="soft")
    ap.add_argument("--c1-abs", type=float, default=None, help="C1 absolute floor; default: the profile's c1_abs")
    ap.add_argument("--zone-subfloor", action=argparse.BooleanOptionalAction, default=True)
    ap.add_argument("--phys-bars", action=argparse.BooleanOptionalAction, default=True, help="Amendment 20 (default): the profile's physical bars (phys_*) on every lattice; --no-phys-bars = per-lattice hexagon counts")
    ap.add_argument("--enrichment-remainder", action="store_true", help="Amendment 23 item 2: enrichment against the rest of the section (default off = Amendment 22)")
    ap.add_argument("--null", type=int, default=20); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--source", default=""); ap.add_argument("--dataset", default="")
    a = ap.parse_args(argv)
    if bool(a.peel_rows) != bool(a.peel_beds): ap.error("--peel-rows and --peel-beds go together")
    secs = read_sections(a.sections)
    bars = dict(min_area_um2=PHYS, c3_width_um=PHYS, c3_extent_um=PHYS) if a.phys_bars else dict(min_area_um2=None, c3_width_um=None, c3_extent_um=None)
    prm = thin_params(a.profile, *(("phys",) if a.phys_bars else ()), *(("units",) if a.units_per_um is None else ()),
                      *(("peel",) if a.peel_rows else ()))                 # every key the run reads, before any input is read
    d = results_inputs(a.results, a.kit, a.peel_rows, a.peel_beds, a.hex, secs, kit_filter=not a.no_kit_filter, profile=prm)
    return run_results(d, a.model, a.out_dir, a.lattice_um, a.units_per_um, a.candidates, a.c1_abs, a.zone_subfloor, a.null, a.seed,
                       source=a.source, dataset=a.dataset, enrichment_remainder=a.enrichment_remainder, profile=prm, **bars)


def main(argv=None):
    if argv is None and len(sys.argv) > 1 and sys.argv[1] == "selftest":
        return _selftest()
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv[:1] == ["results"]:
        return main_results(argv[1:])
    ap = argparse.ArgumentParser(prog="thin_tier", description=__doc__.split("\n\n")[0])
    ap.add_argument("--hex-tsv", required=True); ap.add_argument("--assignments", required=True); ap.add_argument("--model-tsv", required=True)
    ap.add_argument("--floor", type=int, default=None, help="the coarse kit's min-hex (candidates are below it); default: the profile's kit_floor")
    profiles.add_cli_arg(ap)
    ap.add_argument("--out-dir", required=True); ap.add_argument("--alias"); ap.add_argument("--null", type=int, default=0); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--source", default="")
    ap.add_argument("--candidates", choices=("argmax", "soft"), default="soft", help="soft (default, the registered rule since Amendment 5): per-program membership components; argmax: sub-floor components of the 2-round labels (runs 1-4)")
    ap.add_argument("--c1-abs", type=float, default=None, help="absolute coherence floor (default: the profile's c1_abs; pup registered 0.15, Amendment 6's 0.10 was withdrawn by Amendment 11); a per-call value")
    ap.add_argument("--units-per-um", type=positive_float, default=None, help="dataset coordinate units per micrometre (Stereo-seq E18.5: 2; default: the profile's units_per_um); scales the shift null and the *_um fields (Amendment 15)")
    ap.add_argument("--zone-subfloor", action=argparse.BooleanOptionalAction, default=True, help="Amendments 17 + 19 (default on, the ruled fine tier): the zone pass (share >= the profile's zone_abs, enrichment >= its zone_enr; pup 0.10 / 50) also admits bodies below the floor and thin bodies at any size, never a twin of a main-pass candidate; --no-zone-subfloor = the Amendment 1-16 rule")
    ap.add_argument("--coarse-label-rule", choices=("assignments-majority", "kit-majority", "peel-majority", "mean-posterior"), default="assignments-majority", help="RECORDED ONLY (does not change the computation): how the assignments file's factor column labelled its domains; run() always takes each domain's majority of that column")
    ap.add_argument("--no-zone-pass", action="store_true", help="switch the Amendment-11 zone pass off explicitly (it runs by default at every --c1-abs)")
    ap.add_argument("--flankless", choices=("vacuous", "surround"), default="vacuous", help="a candidate with no labelled flanking coarse domain: vacuous (registered) passes C2/C4; surround uses the adjacent unassigned surround's majority label as the flank")
    ap.add_argument("--c3-width-um", type=float, default=None, help="C3 thin width as a physical width, divided by the measured pitch (a real number); default: the profile's c3_width hexagons (pup registered 4)")
    ap.add_argument("--c3-extent-um", type=float, default=None, help="C3 compact-body extent as a physical length, divided by the measured pitch (a real number); default: the profile's c3_len pitches (pup registered 14)")
    ap.add_argument("--min-size", type=int, default=None, help="candidate minimum in hexagons (default: the profile's min_size; pup registered 20)")
    ap.add_argument("--min-area-um2", type=float, default=None, help="candidate minimum as an area, converted with the measured pitch (Amendment 14); overrides --min-size")
    ap.add_argument("--keep-index", default=None, help="kept-row index of a deduplicating tier-1 kit (one hex-table row index per assignment row)")
    ap.add_argument("--sections", default="auto", help="auto (glass gaps, cartoagent_lite.sections) | none (one section) | a file of one section id per hex-table row")
    ap.add_argument("--enrichment-remainder", action="store_true", help="Amendment 23 item 2: enrichment against the rest of the section (default off = Amendment 22)")
    ap.add_argument("--lattice-um", type=float, default=None, help="the hex table's lattice in micrometres (checked against the measured pitch); "
                                                                   "default: from a file name like hex_t18-f192.tsv")
    a = ap.parse_args(argv)
    run(a.hex_tsv, a.assignments, a.model_tsv, a.floor, a.out_dir, a.alias, a.null, a.seed, a.source, a.candidates, a.min_size, a.min_area_um2, a.keep_index,
        units_per_um=a.units_per_um, c1_abs=a.c1_abs, zone_pass=not a.no_zone_pass, flankless=a.flankless, c3_width_um=a.c3_width_um, c3_extent_um=a.c3_extent_um,
        zone_subfloor=a.zone_subfloor, coarse_label_rule=a.coarse_label_rule, sections=read_sections(a.sections), enrichment_remainder=a.enrichment_remainder,
        lattice_um=a.lattice_um, profile=a.profile)


if __name__ == "__main__":
    main()
