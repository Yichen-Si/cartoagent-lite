#!/usr/bin/env python3
# Provenance: ported 2026-10-06 from earlier analysis code by the same author (not distributed).
#   The peel loop (A9, Amendments 1-9), with the primitives it imports (smooth, segment, union_jaccard, to_master, DENSE_FRAC;
#   class_rows, embryo branch, now through cartoagent_lite.kit.record_cls) and the ret_split / partners core of the draw
#   comparison. (The PEEL block of the thin-tier driver lives in cartoagent_lite.thin_tier.peel_coarse.)
"""peel — the peel-and-refit domain map (stable-tissue peeling; Amendment 9 is the rule of record).

Round 0 segments three whole-slide K = 24 seed fits (punkst results.tsv, argmax): 6-NN majority vote x10, then equal-label
connected components at 1.6 pitch; the reference (seed 1) domains are its components holding >= floor rows. Gene-count
profiles per domain are streamed from the hex file; classes = average linkage on sqrt-profile cosine cut at the domain kit's
cut of record. A class is STABLE when its split-tolerant union Jaccard against each other seed's components is >= BAR; stable
classes become beds. The in-tissue rows no bed holds (the residue) are refitted alone (K = 24, three seeds), segmented and
classed again at the same cut, and so on.

  rim (Amendment 5)        every residue fit carries one ring of peeled in-tissue rows (within 1.1 pitch) as context; a stable
                           residue domain that matches a bed it touches (sqrt-cosine >= cut) EXTENDS that bed.
  merge (Amendment 6)      a domain's candidates are all beds holding >= 5 % of its rim rows that it matches; same-tissue
                           candidates merge into the largest (merge_same_tissue) and the domain extends the survivor.
  classveto (Amendment 9)  two beds merge only when the modal record class over each bed's in-tissue rows is the same and known.
  gate                     in a residue round where the gap rule certifies no cut, no new bed opens (extensions still happen).
  stop                     EMPTY consecutive rounds that peel nothing, residue < MIN_SHARE of the in-tissue rows, or round MAXR;
                           the terminal residue is one RESIDUE bed, so every in-tissue row ends in exactly one bed.

In-tissue = molecules >= DENSE_FRAC x the mean molecules per row of the row's SECTION (one section = the slide mean of the
original). Fits, classes, the residue share and the stop rule stay slide-wide.

Two draws of the loop are mandatory: `compare` picks the draw of record (the larger stable share) and lists every bed of record
with its split-tolerant return in the other draw; a bed is draw-dependent when it needed > 1 attempt or returns < BAR.

The peel -> coarse adapter (the thin tier's tier-1 map from the beds of record) is cartoagent_lite.thin_tier.peel_coarse.

Inputs are a punkst prep (hex file, its .json meta, features), three K = 24 seed results.tsv, the domain kit's cut, and the
record classes (explicit source: the kit's classes, or an npz with one `cls` per hex row). Pitch is the NOMINAL lattice pitch
in micrometres; coordinates are in units of units_per_um; the floor is an area (default 200 hexagons at 18 um).

CLI:
  python3 cartoagent_lite/peel.py run --hex H --meta M --features F --seeds S1 S2 S3 --kit KITDIR --record kit|REC.npz \\
      --pitch-um 18 --units-per-um 1 --out OUT --name pup --punkst /path/to/punkst --threads 4 --profile pup_xenium5k
  python3 cartoagent_lite/peel.py compare --draws OUT_A OUT_B --name pup --out beds_of_record.tsv --profile pup_xenium5k

The numbers above (K = 24, >= floor, BAR, 1.1 pitch aside, 5 %, EMPTY / MIN_SHARE / MAXR, DENSE_FRAC, 200 hexagons at 18 um) are the
Amendment 9 settings of record on the PUP: every one but the one-ring rim radius is a key of the declared dataset profile
(data/profiles/<name>/peel.json + kit.json; docs/profiles.md). A run with no profile refuses (profiles.ProfileRequired).
"""
import argparse
import csv
import functools
import glob
import json
import os
import resource
import subprocess
from concurrent.futures import ThreadPoolExecutor
import sys
import time

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial import cKDTree
from scipy.spatial.distance import squareform

from cartoagent_lite import profiles
from cartoagent_lite.kit import gap_cut, kit_params, read_report, record_cls, segment, smooth
from cartoagent_lite.punkst_io import read_hex_index as pass_master
from cartoagent_lite.punkst_io import JOIN_TOL, join_tol, read_labels, read_results, to_master

# ---- declared dataset profile (generalizable-gates sweep, 2026-10-27; docs/profiles.md) ---------------------------------------------
# The Amendment 9 settings of record (A6 rules + the kit-class veto) -- BAR 0.70, K 24, EMPTY 3,
# MAXR 12, MIN_SHARE 0.02, the in-tissue fraction 0.0678, RIM_SHARE 0.05, the 200-hexagon floor at 18 um, the 1 % missing-result
# refusal and the punkst residue-fit settings -- are the PUP's values and live in data/profiles/<name>/peel.json with their
# provenance (peel_params / fit_settings read them once; a missing key raises profiles.ProfileRequired naming peel.<key>). The
# peel also reads the kit fragment (smoothing iterations and the gap rule, kit.kit_params).
# Stays in code: the hexagon area / pitch^2 below and the one-ring rim radius (PHYSICAL lattice geometry: one ring of a hexagonal
# lattice lies at 1 p, the next at sqrt(3) p, and 1 p < 1.1 p < sqrt(3) p), the majority rules of the returns (> 0.5 / >= 0.5 of a
# component or bed: CONVENTION, a majority boundary), the top-6 genes label (UI).
HEX_UM2 = 3 ** 0.5 / 2       # hexagon area / pitch^2 (PHYSICAL)
RIM_RING = 1.1               # rim = peeled in-tissue rows within one ring (x pitch, PHYSICAL)
MODULE = "peel"
PEEL_KEYS = ("bar", "k", "empty", "maxr", "min_share", "dense_frac", "rim_share", "floor_hex18", "result_missing_max")
FIT_KEYS = ("fit_min_count_train", "fit_minibatch", "fit_unit_epochs", "fit_min_epochs")
_MOVED = {"BAR": "bar", "K": "k", "EMPTY": "empty", "MAXR": "maxr", "MIN_SHARE": "min_share", "DENSE_FRAC": "dense_frac",
          "RIM_SHARE": "rim_share", "FLOOR_UM2": "floor_um2"}
T0 = time.time()


def __getattr__(name):
    """The module constants moved to the profile: a stale `peel.DENSE_FRAC` fails loudly, naming the key."""
    if name in _MOVED:
        raise AttributeError(f"cartoagent_lite.peel.{name} moved to the declared dataset profile (peel.{_MOVED[name]}): read it with "
                             f"peel.peel_params(profile)[{_MOVED[name]!r}] (docs/profiles.md)")
    raise AttributeError(f"module 'cartoagent_lite.peel' has no attribute {name!r}")


def peel_params(profile):
    """The peel's gate values from a declared dataset profile (a name, a path, a profiles.Profile, None = the empty profile, or a
    dict this function returned): every key of PEEL_KEYS at once (ProfileRequired names a missing peel.<key>), plus floor_um2 =
    floor_hex18 x HEX_UM2 x 18^2 (the area of 200 hexagons at 18 um on the pup). -> {key: value, '_profile': Profile}."""
    if isinstance(profile, dict) and profile.get("_module") == MODULE:
        return profile
    prof = profile["_profile"] if isinstance(profile, dict) and "_profile" in profile else profiles.load(profile)
    p = {k: prof.get(MODULE, k) for k in PEEL_KEYS}
    p["floor_um2"] = p["floor_hex18"] * HEX_UM2 * 18.0 ** 2
    p["_profile"], p["_module"] = prof, MODULE
    return p


def fit_settings(profile):
    """The punkst residue-fit settings of a declared dataset profile (peel.fit_* keys): {min_count_train, minibatch, unit_epochs,
    min_epochs}. A missing key raises profiles.ProfileRequired."""
    if isinstance(profile, dict) and profile.get("_module") == "peel_fit":
        return profile
    prof = profile["_profile"] if isinstance(profile, dict) and "_profile" in profile else profiles.load(profile)
    s = {k[len("fit_"):]: prof.get(MODULE, k) for k in FIT_KEYS}
    s["_module"] = "peel_fit"
    return s


def _gate(prm, key, msg):
    """A gate report line on stderr (docs/profiles.md: never into an output file, so outputs stay byte-identical)."""
    prov = profiles.provenance_class(prm["_profile"].provenance(MODULE, key)) or "?"
    print(f"GATE peel.{key}={prm[key]} ({prov}) {msg}", file=sys.stderr, flush=True)


def log(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


def floor_hexagons(min_area_um2, pitch_um):
    """The domain floor as a hexagon count on a lattice of nominal pitch pitch_um."""
    return int(round(min_area_um2 / (HEX_UM2 * pitch_um ** 2)))


# ------------------------------------------------- kit primitives ---------------------------------------------------
# smooth / segment / gap_cut come from cartoagent_lite.kit (outputs bit-identical to this module's former copies, checked at
# integration). classes_at stays here: it symmetrises D and is 0-based (kit.kit_classes is neither). record_classes wraps
# kit.record_cls (one implementation of the kit-class re-derivation) and also takes the pup's npz source. The punkst readers
# (read_labels, to_master, pass_master = read_hex_index) are cartoagent_lite.punkst_io's.
def union_jaccard(ca, cb):
    """Split-tolerant return. Every component of cb is assigned to the component of ca that holds MORE THAN HALF of its
    rows, if any; a's match is the union of the components assigned to it. ca/cb on one row index, -1 = absent."""
    sa, sb = np.bincount(ca[ca >= 0]), np.bincount(cb[cb >= 0])
    m = (ca >= 0) & (cb >= 0)
    key = ca[m].astype(np.int64) * len(sb) + cb[m]
    u, inter = np.unique(key, return_counts=True)
    a, b = u // len(sb), u % len(sb)
    own = inter > 0.5 * sb[b]                       # at most one a per b can hold its majority
    I = np.bincount(a[own], weights=inter[own], minlength=len(sa))
    U = np.bincount(a[own], weights=sb[b[own]], minlength=len(sa))
    return I / np.maximum(sa + U - I, 1)


# ------------------------------------------------------------------- I/O ---------------------------------------------
def labels_on(path, K, keys, x, y, tol=JOIN_TOL):
    """Argmax labels of a results file placed on the rows (keys, x, y); rows the fit dropped get -1. tol: join_tol(pitch)."""
    ks, rx, ry, lab = read_labels(path, K)
    idx = to_master(ks, rx, ry, keys, x, y, tol=tol)
    out = np.full(len(keys), -1, np.int16)
    out[idx] = lab
    return out


def _add_tokens(row, line):
    for tok in line.rstrip("\n").split("\t")[5:]:
        g, c = tok.split()
        row[int(g)] += int(c)


def profiles_from_lines(lines, dom, ndom, F):
    """Per-domain gene profile from hex lines aligned with `dom` (-1 = no domain)."""
    prof = np.zeros((ndom, F), np.int64)
    for line, d in zip(lines, dom):
        if d >= 0:
            _add_tokens(prof[d], line)
    return prof


def profiles_from_file(hexfile, dom, ndom, F):
    """Same, streaming the file (row i of the file <-> dom[i])."""
    prof = np.zeros((ndom, F), np.int64)
    with open(hexfile) as fh:
        for i, line in enumerate(fh):
            if dom[i] >= 0:
                _add_tokens(prof[dom[i]], line)
    return prof


def composition_on(path, K, keys, x, y, dom, ndom, tol=JOIN_TOL):
    """Composition profile per domain (ndom, K): the mean K posterior of a results file over each domain's rows that have a
    result (the fit drops < 1 %). The factors are this fit's own, so the profile is comparable within its round only."""
    xy, P, _ = read_results(path)
    assert P.shape[1] == K, f"{path}: {P.shape[1]} topics, expected {K}"
    idx = to_master(None, xy[:, 0], xy[:, 1], keys, x, y, tol=tol)
    d = dom[idx]; m = d >= 0
    prof = np.zeros((ndom, K)); np.add.at(prof, d[m], P[m])
    n = np.bincount(d[m], minlength=ndom)
    assert (n > 0).all(), "a domain without any posterior row"
    prof /= n[:, None]
    assert np.allclose(prof.sum(1), 1, atol=1e-2), "composition profiles do not sum to 1: not posteriors"
    return prof


read_kit = read_report                          # kit_report.txt as a dict of strings (one reader: cartoagent_lite.kit)


def record_classes(source, keys, x, y, kit_dir=None, tol=JOIN_TOL):
    """Record tissue class per master row (-1 = none). source = "kit": the domain kit's classes re-derived from its
    prof_genes_x_domains.tsv.gz at its cut (cartoagent_lite.kit.record_cls = halving_dropmap.class_rows, embryo branch; fcluster ids,
    1-based) and placed on the rows through domain_map.npz; otherwise a path to an npz holding one `cls` per master row (the
    pup's LOTO masks)."""
    N = len(keys)
    if source != "kit":
        cls = np.load(source)["cls"].astype(np.int64)
        assert len(cls) == N, (len(cls), N)
        return cls
    z = np.load(f"{kit_dir}/domain_map.npz")
    return record_cls(kit_dir, z["dom"], N, to_master(None, z["x"], z["y"], keys, x, y, tol=tol))   # tol: join_tol(pitch)


# ------------------------------------------------------- same-tissue tests ---------------------------------------------
def sqrt_cos(a, b):
    """Cosine between two profiles under the kit's sqrt transform (the metric gap_cut / classes_at use)."""
    assert len(a) == len(b), f"profiles of different spaces ({len(a)} vs {len(b)})"
    pa = np.sqrt(a / max(a.sum(), 1e-300)); pb = np.sqrt(b / max(b.sum(), 1e-300))
    return float(pa @ pb / max(np.linalg.norm(pa) * np.linalg.norm(pb), 1e-300))


def classes_at(C, cut):
    D = np.clip(1 - C, 0, None); np.fill_diagonal(D, 0)
    if len(C) == 1:
        return np.zeros(1, np.int64)
    return fcluster(linkage(squareform((D + D.T) / 2, checks=False), method="average"),
                    t=1 - cut, criterion="distance") - 1


def merge_same_tissue(bed, beds, bed_prof, cands, cut, klass=None):
    """Amendment 6: beds a residue domain touches and matches are one tissue already cut apart. The largest candidate survives
    (ties -> lowest id); every other candidate whose profile passes the same-tissue test against the survivor (sqrt-cosine >=
    cut) is merged into it (rows relabelled, profile summed, `merged_into` logged). klass (Amendment 9): bed -> record class;
    a candidate of a different or unknown (-1) class never merges. Returns (survivor, merged ids)."""
    size = {b: int((bed == b).sum()) for b in cands}
    kc = {b: klass(b) for b in cands} if klass else {}
    surv = max(cands, key=lambda b: (size[b], -b))
    merged = []
    for b in cands:
        if klass and (kc[b] < 0 or kc[b] != kc[surv]):
            continue
        if b != surv and sqrt_cos(bed_prof[surv], bed_prof[b]) >= cut:
            bed[bed == b] = surv; pb = bed_prof.pop(b)
            bed_prof[surv] = bed_prof[surv] + pb
            beds[surv]["n_hex"] += beds[b]["n_hex"]; beds[b]["n_hex"] = 0; beds[b]["merged_into"] = surv
            merged.append(b)
    return surv, merged


# ------------------------------------------------------------- one round ---------------------------------------------
def segment_round(x, y, labs, K, pitch, floor, iters):
    """labs: per-seed argmax arrays over the same rows (-1 = dropped); iters: majority-vote iterations (the profile's
    kit.smooth_iters). Returns per seed (sm, comp) and, for the reference (seed 0), dom (-1 sub-floor) + ndom."""
    maps = []
    for lab in labs:
        lab = lab.copy()
        miss = lab < 0
        if miss.any():                         # rows the fit dropped: borrow the nearest labelled row
            t = cKDTree(np.column_stack([x[~miss], y[~miss]]))
            lab[miss] = lab[~miss][t.query(np.column_stack([x[miss], y[miss]]))[1]]
        maps.append(segment(x, y, lab, K, pitch=pitch, iters=iters)[:2])
    comp0 = maps[0][1]
    sizes = np.bincount(comp0)
    keep = np.where(sizes >= floor)[0]
    remap = np.full(len(sizes), -1, np.int64); remap[keep] = np.arange(len(keep))
    return maps, remap[comp0], len(keep)


def matched_classes(cls_rows, comp):
    """Per row of another seed's map: the reference class its component is matched to by the return rule (a component goes
    to the class holding more than half of its rows; -1 = matched to none)."""
    ok = (cls_rows >= 0) & (comp >= 0)
    ncomp = int(comp.max()) + 1 if comp.size else 0
    best = np.full(max(ncomp, 1), -1, np.int64)
    if ok.any():
        key = comp[ok].astype(np.int64) * (int(cls_rows.max()) + 1) + cls_rows[ok]
        u, n = np.unique(key, return_counts=True)
        b, c = u // (int(cls_rows.max()) + 1), u % (int(cls_rows.max()) + 1)
        size = np.bincount(comp[comp >= 0], minlength=ncomp)
        win = n > 0.5 * size[b]
        best[b[win]] = c[win]
    return np.where(comp >= 0, best[np.maximum(comp, 0)], -1)


def dump_round(path, r, K, rx, ry, maps, cls_rows, stable, rets, isrim):
    """dump=True: one round's three seed maps for the process figure (seed 1 = the reference classes; seeds 2-3 = each row's
    component matched to a reference class by the return rule). Nothing the run reads."""
    rim = isrim if len(isrim) == len(rx) else np.zeros(len(rx), bool)
    np.savez_compressed(path, round=r, K=K, x=np.asarray(rx, np.float32), y=np.asarray(ry, np.float32),
                        cls1=cls_rows.astype(np.int16), cls2=matched_classes(cls_rows, maps[1][1]).astype(np.int16),
                        cls3=matched_classes(cls_rows, maps[2][1]).astype(np.int16),
                        sm1=maps[0][0].astype(np.int16), sm2=maps[1][0].astype(np.int16), sm3=maps[2][0].astype(np.int16),
                        stable=np.asarray(stable, bool), rets=np.asarray(rets, np.float32), rim=rim)


def stability(cls_rows, maps, bar):
    """Per class: return under every other seed (union Jaccard against that seed's components)."""
    rets = np.column_stack([union_jaccard(cls_rows, comp) for _, comp in maps[1:]])
    return rets, rets.min(1) >= bar


def in_tissue(tot, sec, dense_frac=None, *, profile=None):
    """Rows with molecules >= dense_frac x the mean molecules per row of their section; the per-section cut values. dense_frac
    None -> the profile's peel.dense_frac (0.0678 on the pup); no profile -> profiles.ProfileRequired."""
    if dense_frac is None:
        dense_frac = peel_params(profile)["dense_frac"]
    S = int(sec.max()) + 1
    dense = np.array([dense_frac * tot[sec == s].mean() for s in range(S)])
    return tot >= dense[sec], dense


def section_ids(sections, x, y, pitch_um, units_per_um, profile=None):
    """Section id per hex row: "auto" = cartoagent_lite.sections.hexagon_sections (tissue pieces apart by the profile's glass gap, 100 um on
    the pup); an (N,) array of ids 0..S-1; None = one section. profile: the declared dataset profile ("auto" only)."""
    if isinstance(sections, str):
        if sections != "auto":
            raise ValueError(f"sections must be 'auto', an array of section ids or None, not {sections!r}")
        from cartoagent_lite.sections import hexagon_sections
        prof = profile["_profile"] if isinstance(profile, dict) and "_profile" in profile else profile
        return hexagon_sections(np.column_stack([x, y]) / units_per_um, pitch_um, profile=prof)
    sec = np.zeros(len(x), np.int64) if sections is None else np.asarray(sections, np.int64)
    if len(sec) != len(x) or sec.min() < 0 or len(np.unique(sec)) != sec.max() + 1:
        raise ValueError("sections: one id per hex row, ids 0..S-1 with no empty id")
    return sec


# --------------------------------------------------------------- the loop --------------------------------------------
def run(hexfile, meta, features, seeds, kit_cut, record_cls, out, fit, *, pitch_um, units_per_um=None, min_area_um2=None,
        name="peel", sections="auto", bar=None, k=None, empty=None, maxr=None, rim=True, merge=True, gate=True, classveto=True,
        master=None, dump=False, floor_hex=None, profile="gene", cut_gene=None, dataset_profile=None):
    """The peel-and-refit loop. dataset_profile: the declared dataset profile (name, path, Profile or peel_params dict): min_area_um2 /
    bar / k / empty / maxr None -> its peel.floor_um2 / bar / k / empty / maxr (the Amendment 9 settings on the pup), and the
    in-tissue fraction, rim share, stop share, missing-result refusal, smoothing iterations and gap rule come from it (no profile ->
    profiles.ProfileRequired before any file is read). hexfile/meta/features: the punkst prep; seeds: three K = k results.tsv
    over the hex rows (round 0); kit_cut: the domain kit's cut of record (round 0 and every round); record_cls: one record
    class per hex row (-1 = none; record_classes), used by classveto and the record tables; fit(hex, meta, features, K, seed,
    prefix) -> results.tsv path (punkst_fit, or a mock). Writes <out>/peel_<name>_{rows.npz,rounds.tsv,record.tsv,beds.tsv}
    (and dump_rNN.npz when dump) and returns (bed per hex row, bed records, round records). floor_hex: the domain floor in
    hexagons, taken as is instead of floor_hexagons(min_area_um2, pitch_um) (a descended kit's integer floor: the two
    roundings of one area can differ by a hexagon). profile "composition" (a composition kit): each round's classes and its
    gap-rule gate use the mean seed-1 posterior per domain of that round's own fit, at the kit's cut; every test between rounds
    (extension to a bed, same-tissue merge) stays on gene profiles at cut_gene, since successive refits share genes, not
    factors."""
    prm = peel_params(dataset_profile)                 # every peel value, read once, before any work (docs/profiles.md rule 3)
    kprm = kit_params(prm)                             # the kit's smoothing iterations and gap rule
    units_per_um = profiles.units_per_um(units_per_um, prm)   # None -> thin_tier.units_per_um (neither refuses)
    min_area_um2 = prm["floor_um2"] if min_area_um2 is None else min_area_um2
    bar = prm["bar"] if bar is None else bar
    k = prm["k"] if k is None else k
    empty = prm["empty"] if empty is None else empty
    maxr = prm["maxr"] if maxr is None else maxr
    MIN_SHARE, RIM_SHARE, MISS = prm["min_share"], prm["rim_share"], prm["result_missing_max"]
    os.makedirs(out, exist_ok=True)
    meta_d = json.load(open(meta)); F = int(meta_d["n_features"])
    genes = [None] * F
    for g, i in meta_d["dictionary"].items():
        genes[i] = g
    pitch = pitch_um * units_per_um
    floor = floor_hexagons(min_area_um2, pitch_um) if floor_hex is None else int(floor_hex)
    assert profile in ("gene", "composition"), profile
    assert profile == "gene" or cut_gene is not None, "a composition peel needs the gene cut for its cross-round tests"
    log(f"{name}: master pass"); keys, x, y, tot = master or pass_master(hexfile); N = len(keys)
    sec = section_ids(sections, x, y, pitch_um, units_per_um, profile=prm)
    intis, dense = in_tissue(tot, sec, prm["dense_frac"])
    _gate(prm, "dense_frac", f"in-tissue cut: {N - int(intis.sum()):,} of {N:,} rows below it ({len(dense)} section(s)); "
          f"floor {floor} hexagons (peel.floor_hex18 {prm['floor_hex18']} at 18 um, {profiles.provenance_class(prm['_profile'].provenance(MODULE, 'floor_hex18'))})")
    log(f"{name}: {N:,} rows, in-tissue {intis.sum():,} (molecules >= {', '.join(f'{d:.1f}' for d in dense)} in "
        f"{len(dense)} section(s)); floor {floor} pitch {pitch}")
    record_cls = np.asarray(record_cls, np.int64)
    assert len(record_cls) == N, (len(record_cls), N)
    bed = np.full(N, -1, np.int64); bed_round = np.full(N, -1, np.int64)
    beds, rounds = [], []
    # ---- round 0: the three whole-slide seeds ----
    labs = [labels_on(p, k, keys, x, y, tol=join_tol(pitch)) for p in seeds]
    for i, lab in enumerate(labs):                      # punkst --transform results are FILTERED, not 1:1 -> tolerance 1 %
        miss = lab < 0
        log(f"r0 seed {i + 1}: {miss.sum()} rows without a result ({miss[intis].sum()} in-tissue); nearest label borrowed")
        assert miss.mean() < MISS, f"seed {i + 1}: {miss.sum()} rows without a result"
    maps, dom, ndom = segment_round(x, y, labs, k, pitch, floor, kprm["smooth_iters"])
    log(f"r0: {ndom} domains >= floor in the reference; sub-floor/unassigned {(dom < 0).sum():,}")
    prof = profiles_from_file(hexfile, dom, ndom, F)
    comp = profile == "composition"
    gcut, C = gap_cut(composition_on(seeds[0], k, keys, x, y, dom, ndom, tol=join_tol(pitch)) if comp else prof, profile=kprm)
    cut = kit_cut
    xcut = cut_gene if comp else cut               # cross-round tests: gene profiles, gene cut
    log(f"r0: gap-rule cut {gcut} vs kit cut of record {kit_cut:.4f} -> CUT_0 = {cut:.4f}"
        + (f" (composition profile; cross-round gene cut {xcut:.4f})" if comp else ""))
    cl = classes_at(C, cut)
    residue = intis.copy()                    # rows still to be explained
    lines = None                              # hex lines of the residue rows (kept in memory from round 1 on)
    rx, ry = x, y                             # the rows of the current round's maps
    r, Kr, streak = 0, k, 0                   # streak = consecutive rounds that peeled nothing
    bed_prof = {}                             # bed id -> aggregate gene profile
    isrim = np.zeros(0, bool)                 # per fit row of the current round: True = rim context row (Amendment 5)
    while True:
        cls_rows = np.where(dom >= 0, cl[np.maximum(dom, 0)], -1)
        ncls = int(cl.max()) + 1
        rets, stable = stability(cls_rows, maps, bar)
        if dump:
            dump_round(f"{out}/dump_r{r:02d}.npz", r, Kr, rx, ry, maps, cls_rows, stable, rets, isrim)
        share_before = residue.sum() / intis.sum()
        n_peel = n_gate = n_ext = n_merge = 0
        for c in range(ncls):
            members = np.where(cl == c)[0]
            rows = np.where(cls_rows == c)[0]
            agg = prof[members].sum(0); top = np.argsort(agg)[::-1][:6]
            topg = ";".join(f"{genes[g]}:{agg[g] / max(agg.sum(), 1) * 1e4:.0f}" for g in top)
            rec = dict(round=r, K=Kr, cls=c, n_domains=len(members), n_rows=len(rows), attempts=streak + 1,
                       returns=" ".join(f"{v:.3f}" for v in rets[c]), stable=int(stable[c]), top_genes=topg, extends="", cos_to_bed="",
                       rim_share="")
            if rim and r > 0 and stable[c]:                     # contiguity + identity: extend the bed a domain touches
                ext, keep_d, coss = {}, [], []
                for d in members:
                    drows = np.where(dom == d)[0]
                    rb = bed[res_idx[drows[isrim[drows]]]]
                    if merge:
                        cnt = np.bincount(rb) if len(rb) else np.zeros(0, int)
                        cands = [b for b in np.nonzero(cnt >= RIM_SHARE * len(rb))[0].tolist()
                                 if b in bed_prof and sqrt_cos(prof_res[d], bed_prof[b]) >= xcut]
                        coss.append(",".join(f"{b}:{sqrt_cos(prof_res[d], bed_prof[b]):.3f}" for b in cands) or "-")
                        if not cands:
                            keep_d.append(d); continue
                        kfn = None
                        if classveto:
                            def kfn(b):
                                rc = record_cls[(bed == b) & intis & (record_cls >= 0)]
                                return int(np.bincount(rc).argmax()) if len(rc) else -1
                        tb, mg = merge_same_tissue(bed, beds, bed_prof, cands, xcut, klass=kfn)
                        if mg:
                            n_merge += len(mg); rec["merged"] = ";".join(f"{b}>{tb}" for b in mg) + (";" + rec["merged"] if rec.get("merged") else "")
                    else:
                        tb = int(np.bincount(rb).argmax()) if len(rb) else -1
                        cs = sqrt_cos(prof_res[d], bed_prof[tb]) if tb in bed_prof else 0.0
                        coss.append(f"{cs:.3f}")
                        if cs < xcut:
                            keep_d.append(d); continue
                    gl = res_idx[drows[~isrim[drows]]]; gl = gl[intis[gl] & (bed[gl] < 0)]
                    bed[gl] = tb; bed_round[gl] = r; beds[tb]["n_hex"] += len(gl)
                    bed_prof[tb] += prof_res[d]
                    ext[tb] = ext.get(tb, 0) + len(gl)
                rec["rim_share"] = f"{isrim[rows].mean():.3f}"; rec["cos_to_bed"] = " ".join(coss)
                if ext:
                    rec["extends"] = ";".join(f"{b}:{n}" for b, n in sorted(ext.items(), key=lambda t: -t[1])); n_ext += 1
                    if not keep_d:                              # every domain extended: nothing left to open a bed
                        rec["bed"] = -2; rec["n_hex"] = sum(ext.values()); n_peel += 1; beds.append(rec); continue
                    members = np.array(keep_d); rows = np.where(np.isin(dom, members))[0]
                    agg = prof_res[members].sum(0)
            if stable[c]:
                if gate and r > 0 and gcut is None:             # no certified cut -> no new bed; an extension still moved rows
                    rec["bed"] = -3; rec["n_hex"] = 0; n_gate += 1; n_peel += bool(rec.get("extends"))
                    beds.append(rec); continue
                gl = rows if r == 0 else res_idx[rows]          # residue-local -> master rows
                gl = gl[intis[gl] & (bed[gl] < 0)]
                bid = len(beds)
                bed[gl] = bid; bed_round[gl] = r
                rec["bed"] = bid; rec["n_hex"] = len(gl); bed_prof[bid] = agg.astype(np.float64).copy()
                n_peel += 1
            else:
                rec["bed"] = -1; rec["n_hex"] = 0
            beds.append(rec)
        residue = intis & (bed < 0)
        share_after = residue.sum() / intis.sum()
        streak = streak + 1 if n_peel == 0 else 0
        rounds.append(dict(round=r, K=Kr, n_domains=ndom, n_classes=ncls, peeled=n_peel, consolidated=0, gated=n_gate, empty_streak=streak,
                           extended=n_ext, merged=n_merge, rim_rows=int(isrim.sum()),
                           share_before=f"{share_before:.4f}", share_after=f"{share_after:.4f}",
                           gap_cut=f"{gcut:.4f}" if gcut else "none", cut_used=f"{cut:.4f}"))
        log(f"r{r}: K={Kr} classes {ncls} peeled {n_peel} (gated {n_gate}) residue {share_before:.3f} -> {share_after:.3f}")
        if streak >= empty or share_after < MIN_SHARE or r >= maxr:
            why = (("no class peeled" if empty == 1 else f"{streak} consecutive empty rounds") if streak >= empty
                   else (f"residue < {MIN_SHARE * 100:g} %" if share_after < MIN_SHARE else f"MAXR {maxr}"))
            log(f"STOP after round {r}: {why}"); rounds[-1]["stop"] = why
            break
        # ---- next round: residue fit ----
        r += 1
        res_idx = np.where(residue)[0]
        if rim:                                # one ring of peeled in-tissue rows around the residue, as context
            pe = np.where(intis & (bed >= 0))[0]
            dd, _ = cKDTree(np.column_stack([x[res_idx], y[res_idx]])).query(np.column_stack([x[pe], y[pe]]), k=1,
                                                                            distance_upper_bound=RIM_RING * pitch)
            fitm = residue.copy(); fitm[pe[np.isfinite(dd)]] = True
            res_idx = np.where(fitm)[0]; isrim = ~residue[res_idx]
            with open(hexfile) as fh:          # one file pass per round
                lines = [l for i, l in enumerate(fh) if fitm[i]]
            line_idx = res_idx.copy()
        elif lines is None:                    # one more file pass: keep the residue rows' hex lines
            with open(hexfile) as fh:
                lines = [l for i, l in enumerate(fh) if residue[i]]
            line_idx = res_idx.copy()
        else:                                  # shrink the in-memory lines to the new residue
            sel = residue[line_idx]
            lines = [l for l, s in zip(lines, sel) if s]; line_idx = line_idx[sel]
        assert np.array_equal(line_idx, res_idx)
        Kr = k
        rdir = f"{out}/r{r}"; os.makedirs(rdir, exist_ok=True)
        hexr = f"{rdir}/hex_res.txt"
        with open(hexr, "w") as fh:
            fh.writelines(lines)
        m2 = dict(meta_d); m2["n_units"] = len(lines); json.dump(m2, open(f"{rdir}/hex_res.json", "w"))
        rx, ry, rkeys = x[res_idx], y[res_idx], [keys[i] for i in res_idx]
        log(f"r{r}: residue {residue.sum():,} rows ({share_after:.3f}) + rim {int(isrim.sum()):,}; fitting K={Kr} x 3 seeds")
        labs = []
        with ThreadPoolExecutor(seed_workers(fit)) as ex:     # the three seeds at once when the cores allow; results in seed order
            fits = list(ex.map(lambda s: fit(hexr, f"{rdir}/hex_res.json", features, Kr, s, f"{rdir}/s{s}"), (1, 2, 3)))
        for s, res in zip((1, 2, 3), fits):
            lab = labels_on(res, Kr, rkeys, rx, ry, tol=join_tol(pitch))
            log(f"  r{r} s{s}: {(lab < 0).sum()} rows without a result; nearest label borrowed")
            assert (lab < 0).mean() < MISS, f"r{r} s{s}: {(lab < 0).sum()} rows without a result"
            labs.append(lab)
        maps, dom, ndom = segment_round(rx, ry, labs, Kr, pitch, floor, kprm["smooth_iters"])
        prof = profiles_from_lines(lines, dom, ndom, F)
        prof_res = profiles_from_lines(lines, np.where(isrim, -1, dom), ndom, F) if rim else prof   # residue rows only
        if ndom >= 2:
            gcut, C = gap_cut(composition_on(fits[0], Kr, rkeys, rx, ry, dom, ndom, tol=join_tol(pitch)) if comp else prof,
                              profile=kprm)
        else:
            gcut, C = None, np.ones((max(ndom, 1), max(ndom, 1)))
        cl = classes_at(C, cut) if ndom >= 1 else np.zeros(0, np.int64)
        log(f"r{r}: {ndom} residue domains >= floor; gap-rule diagnostic {gcut}")
        if ndom == 0:
            rounds.append(dict(round=r, K=Kr, n_domains=0, n_classes=0, peeled=0, share_before=f"{share_after:.4f}",
                               share_after=f"{share_after:.4f}", gap_cut="none", cut_used=f"{cut:.4f}", stop="no domain >= floor"))
            log(f"STOP after round {r}: no residue domain reaches the floor"); break
    # ---- terminal residue = one bed ----
    res_bid = len(beds)
    bed[residue] = res_bid; bed_round[residue] = r + 1
    beds.append(dict(round=r + 1, K=0, cls=-1, n_domains=0, n_rows=int(residue.sum()), returns="", stable=0,
                     top_genes="RESIDUE", bed=res_bid, n_hex=int(residue.sum())))
    assert (bed[intis] >= 0).all(), "an in-tissue row has no bed"
    _write_outputs(out, name, x, y, bed, bed_round, intis, rounds, beds, res_bid, record_cls)
    log(f"DONE {name}: {len(beds) - 1} peeled beds, stable share "
        f"{((bed >= 0) & (bed != res_bid) & intis).sum() / intis.sum():.3f}, residue {residue.sum() / intis.sum():.3f}")
    div = 2**30 if sys.platform == "darwin" else 2**20   # ru_maxrss: bytes on macOS, KiB on Linux
    log(f"PEAK_RSS self {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / div:.2f} GiB, "
        f"fits {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / div:.2f} GiB")
    return bed, beds, rounds


def _write_outputs(out, name, x, y, bed, bed_round, intis, rounds, beds, res_bid, record_cls):
    np.savez_compressed(f"{out}/peel_{name}_rows.npz", x=x.astype(np.float32), y=y.astype(np.float32),
                        bed=bed.astype(np.int32), round=bed_round.astype(np.int8), intissue=intis)
    with open(f"{out}/peel_{name}_rounds.tsv", "w") as fh:
        cols = ["round", "K", "n_domains", "n_classes", "peeled", "consolidated", "gated", "extended", "merged", "rim_rows", "empty_streak",
                "share_before", "share_after", "gap_cut", "cut_used", "stop"]
        fh.write("\t".join(cols) + "\n")
        for rr in rounds:
            fh.write("\t".join(str(rr.get(c, "")) for c in cols) + "\n")
    # record classes: best bed per record class, best record class per bed
    rec_line = {}
    m = intis & (record_cls >= 0)
    for c in np.unique(record_cls[m]):
        rows = m & (record_cls == c)
        bb = np.bincount(bed[rows], minlength=len(beds))
        b = int(bb.argmax()); inter = bb[b]; union = rows.sum() + (bed == b).sum() - inter
        rec_line[int(c)] = (b, inter / union, int(rows.sum()))
    with open(f"{out}/peel_{name}_record.tsv", "w") as fh:
        fh.write("record_cls\tn_rows\tbest_bed\tjaccard\tbed_round\n")
        for c, (b, j, n) in sorted(rec_line.items()):
            fh.write(f"{c}\t{n}\t{b}\t{j:.3f}\t{beds[b]['round'] if b != res_bid else 'RESIDUE'}\n")
    with open(f"{out}/peel_{name}_beds.tsv", "w") as fh:
        fh.write("bed\tround\tK\tcls\tn_domains\tn_rows\tn_hex\tstable\treturns\ttop_genes\tbest_record_cls\trecord_jaccard\tattempts\textends\t"
                 "cos_to_bed\trim_share\tmerged\tmerged_into\n")
        for rec in beds:
            brc, bj = "", ""
            if rec["bed"] >= 0 and rec["n_hex"] > 0:
                rows = bed == rec["bed"]
                cc = np.bincount(record_cls[rows & (record_cls >= 0)], minlength=1)
                if cc.sum():
                    c = int(cc.argmax()); inter = cc[c]
                    union = rows.sum() + ((record_cls == c) & intis).sum() - inter
                    brc, bj = str(c), f"{inter / union:.3f}"
            fh.write("\t".join(str(rec[k]) for k in ["bed", "round", "K", "cls", "n_domains", "n_rows", "n_hex", "stable", "returns", "top_genes"])
                     + f"\t{brc}\t{bj}\t{rec.get('attempts', '')}\t{rec.get('extends', '')}\t{rec.get('cos_to_bed', '')}"
                     f"\t{rec.get('rim_share', '')}\t{rec.get('merged', '')}\t{rec.get('merged_into', '')}\n")


def usable_cores():
    """CPUs this process may run on (a SLURM / cgroup allocation, not the whole node)."""
    return len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)


def seed_workers(fit, cores=None):
    """Seed fits to run at once in a peel round: as many of the 3 as fit in the usable cores at the fit's threads each, at least 1.
    Each fit is the same command either way; only the wall clock changes."""
    import inspect
    kw = getattr(fit, "keywords", {}) or {}
    try:
        dflt = inspect.signature(getattr(fit, "func", fit)).parameters["threads"].default
    except (KeyError, TypeError, ValueError):
        dflt = 1
    threads = max(1, int(kw.get("threads", dflt if isinstance(dflt, int) else 1)))   # a bare punkst_fit runs at its default (4), not 1
    return max(1, min(3, (cores or usable_cores()) // threads))


def punkst_fit(hexr, metar, feat, K, seed, prefix, punkst="punkst", threads=4, reproducible_init=True, *, settings=None,
               profile=None):
    """punkst topic-model on a residue: epochs = max(min_epochs, round(unit_epochs / n)), --minibatch-size minibatch,
    --min-count-train min_count_train, --transform; the four values are the declared dataset profile's peel.fit_* keys (settings =
    fit_settings(profile), or profile given; on the pup max(2, round(1.2M / n)), 500, 20). Read only when punkst actually runs.
    An existing non-empty <prefix>.results.tsv is REUSED (replays with the fits of record; a changed config needs a new out).
    punkst writes under <prefix>.partial and its files are renamed to <prefix>.* only after it exits 0 (results last), so a fit
    killed mid-write (a time limit) leaves no <prefix>.results.tsv to be reused."""
    n = json.load(open(metar))["n_units"]
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    res = f"{prefix}.results.tsv"
    if os.path.exists(res) and os.path.getsize(res) > 0:
        log(f"  reuse {res}"); return res
    fs = fit_settings(settings if settings is not None else profile)   # no profile -> profiles.ProfileRequired (peel.fit_*)
    epochs = max(fs["min_epochs"], round(fs["unit_epochs"] / n))
    tmp = f"{prefix}.partial"
    for f in glob.glob(glob.escape(tmp) + ".*"):          # a killed earlier attempt
        os.remove(f)
    cmd = [punkst, "topic-model", "--in-data", hexr, "--in-meta", metar, "--features", feat, "--n-topics", str(K),
           "--out-prefix", tmp, "--threads", str(threads), "--seed", str(seed), "--n-epochs", str(epochs),
           "--minibatch-size", str(fs["minibatch"]), "--min-count-train", str(fs["min_count_train"]), "--transform"] \
        + (["--reproducible-init"] if reproducible_init else [])   # without it --seed does not identify a fit
    t = time.time()
    with open(f"{prefix}.fit.log", "w") as lf:
        rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
    tres = f"{tmp}.results.tsv"
    assert rc == 0 and os.path.exists(tres) and os.path.getsize(tres) > 0, f"punkst failed rc={rc} ({prefix})"
    for f in sorted(glob.glob(glob.escape(tmp) + ".*"), key=lambda f: f == tres):
        os.replace(f, prefix + f[len(tmp):])
    log(f"  fit K={K} seed={seed} n={n:,} epochs={epochs} {time.time() - t:.0f}s")
    return res


# ---------------------------------------------------- two draws: the draw of record -----------------------------------
def _tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_draw(out, name):
    """(rows npz, {bed: beds.tsv row} for beds >= 0, RESIDUE bed id) of one draw."""
    z = np.load(f"{out}/peel_{name}_rows.npz")
    beds = {int(b["bed"]): b for b in _tsv(f"{out}/peel_{name}_beds.tsv") if int(b["bed"]) >= 0}
    res = max(b for b, r in beds.items() if r["top_genes"] == "RESIDUE")
    return z, beds, res


def partners(bedA, resA, bedB, resB, intis):
    """For every stable bed of A: the B bed holding most of its rows, the Jaccard, and its rows."""
    m = intis & (bedA >= 0) & (bedA != resA)
    out = {}
    for a in np.unique(bedA[m]):
        rows = m & (bedA == a)
        cnt = np.bincount(bedB[rows][bedB[rows] >= 0], minlength=1)
        if not cnt.sum():
            out[int(a)] = (-1, 0.0, int(rows.sum())); continue
        b = int(cnt.argmax()); inter = cnt[b]
        union = rows.sum() + ((bedB == b) & intis).sum() - inter
        out[int(a)] = (b, inter / union, int(rows.sum()))
    return out


def ret_split(bedX, resX, bedY, resY, intis):
    """Split-tolerant return of every stable X bed in Y: the share of its rows lying in Y beds that are themselves mostly
    (>= 0.5) inside it. A bed Y splits still returns; a bed Y merges into a larger neighbour (or leaves in its residue) does not.

    Known risk, awaiting a user ruling (review of cartoagent-lite PR #36, finding 7): resY is NOT excluded — Y's RESIDUE bed is scored like
    any bed, so when the X bed holds >= half of a small residue, the rows it left there count as returned (a bed of 4 rows whose
    6-row slide is all RESIDUE in Y returns 1.0). This is the A9 original's arithmetic, kept verbatim: excluding resY would change
    the beds of record. See runbooks/tissue_domains.md, Known risks."""
    m = intis & (bedX >= 0) & (bedX != resX)
    out = {}
    for a in np.unique(bedX[m]):
        rows = m & (bedX == a)
        yb = bedY[rows]; yb = yb[yb >= 0]
        cnt = np.bincount(yb, minlength=1)
        tot = 0
        for b in np.nonzero(cnt)[0]:
            size_b = ((bedY == b) & intis).sum()
            if cnt[b] / size_b >= 0.5:
                tot += cnt[b]
        out[int(a)] = tot / rows.sum()
    return out


def draw_of_record(outA, outB, name, bar=None, *, dataset_profile=None):
    """Amendment 3: the bed set of record = the draw with the larger stable share (ties -> A). Returns (index of the record
    draw, 0 = A, rows, summary); rows = (bed, round, attempts, rows, return in the other draw, draw_dependent, top_genes) per
    stable bed of record, largest first; draw-dependent = needed > 1 attempt or returns < bar (None = the declared dataset
    profile's peel.bar; neither -> profiles.ProfileRequired)."""
    if bar is None:
        bar = peel_params(dataset_profile)["bar"]
    zA, bedsA, resA = load_draw(outA, name); zB, bedsB, resB = load_draw(outB, name)
    assert np.allclose(zA["x"], zB["x"]) and np.array_equal(zA["intissue"], zB["intissue"]), "row order differs"
    intis = zA["intissue"]; bA, bB = zA["bed"].astype(int), zB["bed"].astype(int)
    stA = intis & (bA >= 0) & (bA != resA); stB = intis & (bB >= 0) & (bB != resB)
    n = int(intis.sum())
    rec = 0 if stA.sum() >= stB.sum() else 1
    bedsR, bR, resR, bO, resO = (bedsA, bA, resA, bB, resB) if rec == 0 else (bedsB, bB, resB, bA, resA)
    ret = ret_split(bR, resR, bO, resO, intis)
    rows_of = {a: int((intis & (bR == a)).sum()) for a in ret}
    rows = []
    for a in sorted(ret, key=lambda a: -rows_of[a]):
        att = int(bedsR[a].get("attempts") or 1)
        rows.append((a, int(bedsR[a]["round"]), att, rows_of[a], ret[a], int(att > 1 or ret[a] < bar), bedsR[a]["top_genes"]))
    no_partner = [sum(1 for p in partners(bX, rX, bY, rY, intis).values() if p[1] < 0.5)
                  for bX, rX, bY, rY in ((bA, resA, bB, resB), (bB, resB, bA, resA))]
    dep_rows = sum(t[3] for t in rows if t[5])
    summary = dict(record=[outA, outB][rec], stable_share=[round(float(stA.sum() / n), 4), round(float(stB.sum() / n), 4)],
                   stable_both=round(float((stA & stB).sum() / n), 4), beds_of_record=len(rows),
                   draw_dependent_beds=sum(t[5] for t in rows), draw_dependent_rows=dep_rows,
                   draw_dependent_share=round(float(dep_rows / n), 4), needed_more_attempts=sum(1 for t in rows if t[2] > 1),
                   return_below_bar=sum(1 for t in rows if t[4] < bar), no_partner_beds=no_partner, bar=bar)
    return rec, rows, summary


def write_beds_of_record(path, rows):
    with open(path, "w") as fh:
        fh.write("bed\tround\tattempts\trows\treturn_other\tdraw_dependent\ttop_genes\n")
        for t in rows:
            fh.write("\t".join(str(v) if not isinstance(v, float) else f"{v:.4f}" for v in t) + "\n")


# ------------------------------------------------------------------- CLI ----------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("run", help="the peel-and-refit loop (one draw)")
    a.add_argument("--hex", required=True, help="punkst prep hex file")
    a.add_argument("--meta", required=True, help="its .json (n_features, dictionary)")
    a.add_argument("--features", required=True, help="features file passed to the residue fits")
    a.add_argument("--seeds", nargs=3, required=True, help="three whole-slide K=--k results.tsv (round 0)")
    a.add_argument("--kit", required=True, help="domain kit directory (kit_report.txt cut; the kit record classes)")
    a.add_argument("--record", required=True, help="record classes: 'kit' or an npz with one `cls` per hex row")
    a.add_argument("--out", required=True); a.add_argument("--name", default="peel", help="output file infix (peel_<name>_*)")
    a.add_argument("--pitch-um", type=float, required=True, help="nominal lattice pitch in micrometres")
    a.add_argument("--units-per-um", type=float, default=None, help="coordinate units per micrometre (Stereo-seq: 2; default: "
                                                                   "the profile's thin_tier.units_per_um)")
    a.add_argument("--min-area-um2", type=float, default=None,
                   help="domain floor as an area (default: the profile's peel.floor_hex18 hexagons at 18 um); a descended kit's "
                        "floor wins and a disagreeing value is refused")
    a.add_argument("--descended-kit-proceed", action="store_true",
                   help="run on a descended kit (kit_report floor_rung > 0) at the kit's integer floor; refused otherwise")
    a.add_argument("--sections", default="auto", help="auto (hexagon_sections) | none | a file of one section id per hex row")
    a.add_argument("--bar", type=float, default=None); a.add_argument("--k", type=int, default=None)
    a.add_argument("--empty", type=int, default=None); a.add_argument("--maxr", type=int, default=None)
    for f in ("rim", "merge", "gate", "classveto"):
        a.add_argument(f"--{f}", action=argparse.BooleanOptionalAction, default=True)
    a.add_argument("--punkst", default="punkst"); a.add_argument("--threads", type=int, default=4)
    a.add_argument("--dump", action="store_true", help="write dump_rNN.npz per round (process figure)")
    profiles.add_cli_arg(a)                      # --bar / --k / --empty / --maxr / --min-area-um2 not given -> the profile's peel.*
    c = sub.add_parser("compare", help="two draws -> draw of record + draw-dependent beds")
    c.add_argument("--draws", nargs=2, required=True, help="the two draws' output directories")
    c.add_argument("--name", default="peel"); c.add_argument("--bar", type=float, default=None)
    c.add_argument("--out", required=True, help="beds-of-record TSV (a .json summary is written beside it)")
    profiles.add_cli_arg(c)                      # --bar not given -> the profile's peel.bar
    p = ap.parse_args(argv)
    if p.cmd == "compare":
        rec, rows, summ = draw_of_record(*p.draws, p.name, bar=p.bar, dataset_profile=p.profile)
        write_beds_of_record(p.out, rows)
        json.dump(summ, open(os.path.splitext(p.out)[0] + ".json", "w"), indent=1)
        print(json.dumps(summ))
        return
    prm = peel_params(p.profile)                 # every peel value (and the fit settings) before any file is read
    kit_params(prm)
    fs = fit_settings(prm)
    p.units_per_um = profiles.units_per_um(p.units_per_um, prm)
    kit = read_kit(p.kit)
    if kit.get("cut") in (None, "None"):
        raise SystemExit(f"{p.kit}: the kit has no clean cut (NO-CLEAN-CUT): no class map, the peel cannot run")
    floor_hex, min_area = None, (prm["floor_um2"] if p.min_area_um2 is None else p.min_area_um2)
    rung = int(kit.get("floor_rung", 0))
    if rung > 0:                                 # the orchestrator's halt before the peel, for the standalone CLI too
        if not p.descended_kit_proceed:
            raise SystemExit(f"{p.kit}: the kit floor descended to rung {rung} ({kit['floor']} hexagons): its class map is not "
                             f"of record until ruled; pass --descended-kit-proceed to run the peel at the kit's floor")
        floor_hex = int(kit["floor"])            # the kit's integer, not a second rounding of the area
        if p.min_area_um2 is not None and floor_hexagons(p.min_area_um2, p.pitch_um) != floor_hex:
            raise SystemExit(f"--min-area-um2 {p.min_area_um2} gives {floor_hexagons(p.min_area_um2, p.pitch_um)} hexagons but "
                             f"the descended kit's floor is {floor_hex}: the peel and coarse/thin floors would disagree")
    elif "floor_area_um2" in kit:                # a kit built at a set area: its integer too (the roundings differ: 14,030 um^2
        floor_hex = int(kit["floor"])            # at 12 um is 112 hexagons in the kit, 113 here)
        if p.min_area_um2 is not None and floor_hexagons(p.min_area_um2, p.pitch_um) != floor_hex:
            raise SystemExit(f"--min-area-um2 {p.min_area_um2} gives {floor_hexagons(p.min_area_um2, p.pitch_um)} hexagons but "
                             f"the kit's floor is {floor_hex}")
    for f in [p.hex, p.meta, p.features] + p.seeds:
        assert os.path.exists(f), f
    master = pass_master(p.hex)
    if p.sections in ("auto", "none"):
        sections = None if p.sections == "none" else "auto"
    else:
        sections = np.loadtxt(p.sections, dtype=np.int64, ndmin=1)
    rec = record_classes(p.record, *master[:3], kit_dir=p.kit, tol=join_tol(p.pitch_um * p.units_per_um))
    profile = kit.get("profile", "gene")
    if profile == "composition" and kit.get("cut_gene") in (None, "None"):
        raise SystemExit(f"{p.kit}: composition kit without a gene cut (cut_gene): the cross-round tests have no cut")
    run(p.hex, p.meta, p.features, p.seeds, float(kit["cut"]), rec, p.out,
        functools.partial(punkst_fit, punkst=p.punkst, threads=p.threads, settings=fs), pitch_um=p.pitch_um,
        units_per_um=p.units_per_um, min_area_um2=min_area, floor_hex=floor_hex, name=p.name, sections=sections, bar=p.bar, k=p.k,
        empty=p.empty, maxr=p.maxr, rim=p.rim, merge=p.merge, gate=p.gate, classveto=p.classveto, master=master, dump=p.dump,
        profile=profile, cut_gene=float(kit["cut_gene"]) if profile == "composition" else None, dataset_profile=prm)
    print("PEEL_LOOP_DONE")


if __name__ == "__main__":
    main()
