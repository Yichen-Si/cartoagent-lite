# Provenance: ported 2026-10-06 from earlier analysis code by the same author (not distributed).
#   The domain kit (Amendment 1) -> build / components / area_floor / gap_cut's logging / kit_classes / adjusted_rand /
#   crop_box / domain_profiles; the peel's gap_cut (the same rule, the function the peel imports); smooth / segment
#   (verbatim, pitch now an argument instead of an import-time DS global); class_rows, embryo branch -> record_cls; the
#   prof_genes_x_domains.tsv.gz format (now written by build from its own profile pass). Import record: PROVENANCE.tsv.
"""kit — the tier-1 domain kit: coarse tissue domains and their tissue classes from a K=24 punkst domain model.

  1 labels      argmax topic per hexagon of each seed's K=24 results.tsv (the COARSE domain model, never the K=192 program
                model: program-level argmax shatters tissues into program patches)
  2 smooth      6-NN majority vote x 10 on the first seed (the reference); the other seeds only feed the ARI report
  3 domains     equal-label connected components linked within 1.6 x pitch, kept at >= FLOOR hexagons
  4 floor       an AREA: 56,120 um^2 (the pup's 200 hexagons x 280.6 um^2 at 18 um) / this lattice's hexagon area, >= 20
                (200 at 18 um, 450 at 12 um, 50 at 36 um). Floor descent (on by default; --no-floor-descent = the single floor
                of PR #36): when fewer than BAND_MIN (20) domains reach the gap rule's band at the floor, steps 3-5 are redone
                at 1/2, then 1/4 of the area (FLOOR_RUNGS: the pup's 200/100/50 ladder)
                and the rung is recorded (kit_report floor_rung, floor_area_um2). Only a band failure descends;
                a ratio or sides failure of the cut never does. A kit that stops at rung 0 is the single-floor kit, byte for
                byte (no floor_rung line unless the cut is None)
  5 profiles    per-domain gene COUNTS from one pass over the hex file (each hex row onto its results row within 0.6 pitch)
  6 cut         gap rule on the per-domain NEAREST-NEIGHBOUR cosine of sqrt-profiles: the largest gap in [0.50, 0.999] with
                >= 5 % of domains on each side, accepted when >= 5 x the median gap; else NO-CLEAN-CUT (frozen outcome: no
                classes are built, kit_report says cut None, and the peel cannot run on this kit). With section ids, each
                domain's nearest neighbour is searched among the domains of its own section only (Amendment 23 item 6)
  7 classes     average linkage on 1 - cosine, cut at 1 - CUT, over every domain on the slide

Outputs in <out>/: kit_report.txt, domain_map.npz (x, y, raw, sm10, dom, tot), classes.tsv (only with a cut),
prof_genes_x_domains.tsv.gz (gene rows x DOM<id> columns, integer counts), seeds.tsv (role, path, bytes, md5 of every seed
results.tsv the kit read: the pup kit's seed of record was purged unrecorded, 2026-09-17). A descended kit with a cut adds two report-only
reads (no threshold, nothing gated): class_sections.tsv (domains per class per section) and class_seed_ari.tsv (each other
seed as the kit's reference at the chosen floor, its own cut and classes, class ARI against seed 1 over hexagons classed in
both).

The kit is a slide-wide fit (Amendment 23: tissue classes fitted across all sections). Components
cannot cross glass wider than 1.6 pitch, the floor is an absolute area, and the classes pool every domain on the slide. The one
per-section step is the gap rule's nearest-neighbour search (Amendment 23 item 6, user ruling "Within-section NN"): given
section ids (one per hex-file row; a domain's section is the majority section of its rows), a domain's nearest neighbour is
the most similar domain OF ITS OWN SECTION, so a tissue cut into several serial sections does not give every domain a
cross-section twin (which empties the "alone in its tissue" population the rule needs, or, with a batch shift between
sections, moves the cut between sections). A domain alone in its section has no neighbour (cosine -1: below the search band,
counted in the 5 % sides). The cut found this way is applied slide-wide: classes still link domains across sections. One
section (or no ids) is the original rule exactly, kit_report byte for byte; with several sections kit_report adds
nn_sections. Pitch is given in micrometres with units_per_um; every radius is applied in raw units.

Usage:
  python3 -m cartoagent_lite.kit --hex hex_18.txt --features hex_18.feature.stats.tsv --results k24_s1.results.tsv [k24_s2... ] \\
      --pitch-um 18 [--units-per-um 1] --name pup --out domain_kit/ --dataset-profile pup_xenium5k [--crop 0.25] \\
      [--sections sections.npz] [--no-floor-descent]

The numbers above (K = 24, x 10, 56,120 um^2 / 200 hexagons, >= 20, [0.50, 0.999], 5 %, 5 x, the 200/100/50 rungs, BAND_MIN 20) are
the PUP's: every one is a key of the declared dataset profile (data/profiles/<name>/kit.json, docs/profiles.md; kit_params). A run
with no profile refuses (profiles.ProfileRequired naming kit.<key>).
"""
import argparse
import gzip
import hashlib
import os
import sys
import time

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from cartoagent_lite import profiles
from cartoagent_lite.punkst_io import on_master, read_labels, read_results

# ---- declared dataset profile (generalizable-gates sweep, 2026-10-27; docs/profiles.md) ---------------------------------------------
# Every gate value of the kit (K, the smoothing iterations, the area floor and its descent rungs, the gap rule's band, band minimum,
# sides share and ratio bar, the G2 label, the report ladders) lives in data/profiles/<name>/kit.json with its provenance; nothing here
# defaults to the pup's. kit_params(profile) reads them ONCE; a missing key raises profiles.ProfileRequired naming kit.<key>.
# Stays in code (PHYSICAL lattice geometry, the same on every dataset): the 1.6 x pitch component link (first ring of a hexagonal
# lattice: 1 p < 1.6 p < sqrt(3) p), the 0.6 x pitch hex-row -> results-row join (a coordinate tolerance on one lattice), and the
# hexagon area at 18 um below. UI only: the top-6 genes of classes.tsv and the 1 % class log line.
HEX_AREA_18 = 280.6                       # um^2 of one hexagon at an 18 um pitch: (sqrt 3 / 2) 18^2 = 280.59, rounded to 0.1 as the
                                          # kit of record used it (the area -> hexagon roundings of every kit floor depend on it)
LINK, JOIN = 1.6, 0.6                     # x pitch: component link, results join (PHYSICAL, see above)
MODULE = "kit"
KEYS = ("k_dom", "smooth_iters", "smooth_ladder", "floor_sweep", "knee_frac", "area_floor_hex18", "area_floor_min_hex",
        "floor_rungs", "floor_descent", "band", "band_min", "gap_sides_frac", "gap_ratio", "seed_unstable_ari")
_MOVED = {"KDOM": "k_dom", "ITERS": "smooth_iters", "SMOOTH_ITERS": "smooth_ladder", "FLOOR_SWEEP": "floor_sweep",
          "PUP_FLOOR": "area_floor_hex18", "AREA_FLOOR": "area_floor_um2", "BAND_MIN": "band_min", "FLOOR_RUNGS": "floor_rungs",
          "PUP_HEX_AREA": "HEX_AREA_18 (physical) / area_floor_hex18"}


def __getattr__(name):
    """The module constants moved to the profile: a stale `kit.BAND_MIN` fails loudly, naming the key."""
    if name in _MOVED:
        raise AttributeError(f"cartoagent_lite.kit.{name} moved to the declared dataset profile (kit.{_MOVED[name]}): read it with "
                             f"kit.kit_params(profile)[{_MOVED[name].split()[0]!r}] (docs/profiles.md)")
    raise AttributeError(f"module 'cartoagent_lite.kit' has no attribute {name!r}")


def kit_params(profile):
    """The kit's gate values from a declared dataset profile (a name, a path, a profiles.Profile, None = the empty profile, or a
    dict this function returned). Every key in KEYS is read at once; a missing one raises profiles.ProfileRequired naming kit.<key>.
    Adds area_floor_um2 = HEX_AREA_18 x area_floor_hex18 (the 56,120 um^2 of the pup). Returns {key: value, '_profile': Profile}."""
    if isinstance(profile, dict) and profile.get("_module") == MODULE:
        return profile
    prof = profile["_profile"] if isinstance(profile, dict) and "_profile" in profile else profiles.load(profile)
    p = {k: prof.get(MODULE, k) for k in KEYS}
    p["band"] = tuple(float(v) for v in p["band"])
    p["floor_rungs"] = tuple(int(v) for v in p["floor_rungs"])
    assert len(p["band"]) == 2 and p["band"][0] < p["band"][1], f"kit.band: [low, high], got {p['band']}"
    p["area_floor_um2"] = HEX_AREA_18 * p["area_floor_hex18"]
    p["_profile"], p["_module"] = prof, MODULE
    return p


def _band_txt(band):
    """The search band as the logs always printed it ([0.50, 0.999] on the pup)."""
    return f"[{band[0]:.2f}, {band[1]:g}]"


def _gate(prm, key, msg):
    """A gate report line on stderr (docs/profiles.md: never into an output file or the run log, so outputs stay byte-identical)."""
    prov = profiles.provenance_class(prm["_profile"].provenance(MODULE, key)) or "?"
    print(f"GATE kit.{key}={prm[key]} ({prov}) {msg}", file=sys.stderr, flush=True)


# ------------------------------------------------------------------ segmentation ------------------------------------
def smooth(lab, nbr, iters, nlab):
    """Iterated majority vote over each row's neighbours (nbr (N, 6)) and itself; ties -> the lowest label."""
    cur = lab.copy()
    N = len(cur)
    base = np.arange(N, dtype=np.int64) * nlab
    for _ in range(iters):
        flat = (cur[nbr].astype(np.int64) + base[:, None]).ravel()
        cnt = np.bincount(flat, minlength=N * nlab).reshape(N, nlab)
        cnt[np.arange(N), cur] += 1
        cur = cnt.argmax(1).astype(cur.dtype)
    return cur


def segment(x, y, raw, nlab=None, *, pitch, sm=None, iters=None, profile=None):
    """6-NN majority x iters -> components at 1.6 pitch (raw units). Returns sm, comp, adjacency (all pairs within 1.6 pitch).
    `sm` given -> the smoothing step is skipped. nlab / iters None -> the profile's kit.k_dom / kit.smooth_iters (read only when
    smoothing runs)."""
    xy = np.column_stack([x, y])
    tree = cKDTree(xy)
    if sm is None:
        if nlab is None or iters is None:
            prm = kit_params(profile)
            nlab = prm["k_dom"] if nlab is None else nlab
            iters = prm["smooth_iters"] if iters is None else iters
        nbr = tree.query(xy, k=7)[1][:, 1:]
        sm = smooth(raw, nbr, iters, nlab)
    pr = tree.query_pairs(r=pitch * LINK, output_type="ndarray")
    n = len(x)
    adj = csr_matrix((np.ones(2 * len(pr), np.int8),
                      (np.r_[pr[:, 0], pr[:, 1]], np.r_[pr[:, 1], pr[:, 0]])), shape=(n, n))
    same = pr[sm[pr[:, 0]] == sm[pr[:, 1]]]
    g = csr_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(n, n))
    comp = connected_components(g, directed=False)[1]
    return sm, comp, adj


def components(lab, tree, floor, pitch):
    """(component id or -1 below floor, number kept, sizes) of equal-label components linked within 1.6 pitch."""
    pairs = tree.query_pairs(r=pitch * LINK, output_type="ndarray")
    same = pairs[lab[pairs[:, 0]] == lab[pairs[:, 1]]]
    Gm = csr_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])),
                    shape=(len(lab),) * 2)
    n, comp = connected_components(Gm, directed=False)
    sizes = np.bincount(comp)
    keep = sizes >= floor
    return np.where(keep[comp], comp, -1), int(keep.sum()), sizes


def area_floor(pitch_um, area_um2=None, *, profile=None):
    """Minimum domain size in hexagons at this lattice: area_um2 (None = the profile's kit area floor) / hexagon area, at least the
    profile's kit.area_floor_min_hex."""
    prm = kit_params(profile)
    area_um2 = prm["area_floor_um2"] if area_um2 is None else area_um2
    hex_area = HEX_AREA_18 * (pitch_um / 18.0) ** 2
    return max(prm["area_floor_min_hex"], int(round(area_um2 / hex_area)))


# ------------------------------------------------------------------ the cut and classes -----------------------------
def sqrt_cosine(prof):
    """Domain x domain cosine of sqrt-transformed share profiles (prof: domains x genes, counts; or domains x K, mean
    posteriors: the composition profile goes through the same transform, so every caller shares one metric)."""
    P = np.sqrt(prof / np.maximum(prof.sum(1, keepdims=True), 1e-300))
    Pn = P / np.maximum(np.linalg.norm(P, axis=1, keepdims=True), 1e-300)
    return Pn @ Pn.T


def nn_cosines(C, sections=None):
    """Each domain's nearest-neighbour cosine (C = sqrt_cosine), sorted DESCENDING. sections: one id per domain -> the
    neighbour among the domains of its own section only (Amendment 23 item 6; a domain alone in its section scores -1)."""
    Cnn = C.copy(); np.fill_diagonal(Cnn, -1.0)
    if sections is not None:
        sections = np.asarray(sections)
        assert sections.shape == (len(C),), f"sections: one id per domain ({len(C)}), got {sections.shape}"
        if len(np.unique(sections)) > 1:
            Cnn[sections[:, None] != sections[None, :]] = -1.0
    return np.sort(Cnn.max(1))[::-1] if len(C) else np.zeros(0)


def band_count(pv, *, profile=None):
    """Domains whose nearest-neighbour cosine is in the gap rule's search band (the profile's kit.band; [0.50, 0.999] on the pup)."""
    lo, hi = kit_params(profile)["band"]
    return int(((pv >= lo) & (pv <= hi)).sum())


def gap_cut(prof, log=None, sections=None, *, profile=None):
    """The same-tissue cut re-measured from the data: (cut or None = NO-CLEAN-CUT, C = sqrt_cosine(prof)); the rule on each
    domain's NEAREST-NEIGHBOUR cosine (nn_cosines) is gap_rule. `log` given -> the kit's diagnostic lines. sections: one
    section id per domain (prof row) -> each domain's nearest neighbour among the domains of its own section only (Amendment
    23 item 6; a domain alone in its section scores -1); None or one section = the slide-wide rule exactly. C stays the
    slide-wide cosine (the classes are clustered on it). profile: the declared dataset profile (gap_rule's values)."""
    prm = kit_params(profile)
    C = sqrt_cosine(prof)
    if len(C) == 0:                                         # no domain at the floor (the heredoc crashed here)
        if log:
            log("** NO-CLEAN-CUT: no domain at the floor **")
        return None, C
    pv = nn_cosines(C, sections)
    if sections is not None and log:
        us, cnt = np.unique(np.asarray(sections), return_counts=True)
        if len(us) > 1:
            log(f"nearest neighbour within each domain's section (Amendment 23 item 6): {len(us)} sections, domains per "
                f"section {cnt.tolist()}; {int((cnt == 1).sum())} section(s) with a single domain (no neighbour)")
    if log:
        iu = np.triu_indices(len(C), 1)
        pa = np.sort(C[iu])[::-1]
        if len(pa):
            log(f"domain-pair cos_sqrtP: n={len(pa):,} max {pa[0]:.3f} median {np.median(pa):.3f} min {pa[-1]:.3f}")
        log(f"nearest-neighbour cos per domain: n={len(pv)} max {pv[0]:.3f} median {np.median(pv):.3f} min {pv[-1]:.3f}")
    return gap_rule(pv, log, profile=prm), C


def gap_rule(pv, log=None, *, profile=None):
    """Cut (or None) from nearest-neighbour cosines pv sorted DESCENDING. Gap search in the profile's kit.band ([0.50, 0.999] on
    the pup: same-tissue fragments vs domains alone in their tissue; over all pairs the structure is invisible); both sides of a
    gap must hold >= kit.gap_sides_frac (5 %) of domains; the largest admissible gap must be >= kit.gap_ratio (5) x the median
    positive gap in the band (Amendment 1; the retired absolute 0.01 bar was a knife-edge on the pup). Fewer than kit.band_min
    (20) domains in the band -> None."""
    prm = kit_params(profile)
    (lo, hi), bmin, sides, bar = prm["band"], prm["band_min"], prm["gap_sides_frac"], prm["gap_ratio"]
    band = pv[(pv >= lo) & (pv <= hi)]
    if len(band) < bmin:
        if log:
            log(f"** NO-CLEAN-CUT: {len(band)} domains in {_band_txt(prm['band'])} (< {bmin}) **")
        return None
    gaps = band[:-1] - band[1:]
    n_hi = np.searchsorted(-pv, -band[:-1], side="left") + 1
    ok = (n_hi >= sides * len(pv)) & ((len(pv) - n_hi) >= sides * len(pv))
    cand = np.where(ok, gaps, -1)
    gi = int(cand.argmax())
    med = float(np.median(gaps[gaps > 0])) if (gaps > 0).any() else 0.0
    ratio = cand[gi] / med if med > 0 else 0.0
    cut = float((band[gi] + band[gi + 1]) / 2) if ratio >= bar else None
    if log:
        log("top gaps in the search band (width: hi -> lo | domains above):")
        for j in np.argsort(cand)[::-1][:5]:
            if cand[j] > 0:
                log(f"    {gaps[j]:.4f}: {band[j]:.3f} -> {band[j+1]:.3f} | {int(n_hi[j]):,} of {len(pv):,} domains")
        log(f"largest gap {cand[gi]:.4f} vs median gap {med:.5f} -> ratio {ratio:.1f}x (bar {bar:g}x)")
        log(f"CUT = {cut:.3f} (re-derived from this dataset's own nearest-neighbour distribution)" if cut is not None else
            f"** NO-CLEAN-CUT: largest gap < {bar:g}x median spacing (or <{sides * 100:g}% of domains on a side) in "
            f"[{lo:g},{hi:g}] - no class map is built for this dataset **")
    return cut


def kit_classes(C, cut):
    """Class id (1-based, fcluster) per domain: average linkage on 1 - C, cut at distance 1 - cut (the kit's own call; the
    distance matrix is not symmetrised, unlike record_cls's re-derivation)."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    D = np.clip(1 - C, 0, None)
    np.fill_diagonal(D, 0)
    Z = linkage(squareform(D, checks=False), method="average")
    return fcluster(Z, t=1 - cut, criterion="distance")


def adjusted_rand(a, b):
    """ARI from the contingency table."""
    ua, ia = np.unique(a, return_inverse=True)
    ub, ib = np.unique(b, return_inverse=True)
    C = np.zeros((len(ua), len(ub)), np.int64)
    np.add.at(C, (ia, ib), 1)
    n = C.sum()

    def c2(x):
        return (x.astype(np.float64) * (x - 1) / 2).sum()

    sij, sa, sb = c2(C), c2(C.sum(1)), c2(C.sum(0))
    exp = sa * sb / max(c2(np.array([n])), 1e-300)
    mx = (sa + sb) / 2
    return float((sij - exp) / (mx - exp)) if mx != exp else 1.0


# ------------------------------------------------------------------ inputs ------------------------------------------
def read_features(path):
    """Feature names in hex-file index order: first column of the hex build's own feature.stats.tsv (not a training subset:
    hex rows index every feature of the build)."""
    return [l.split("\t", 1)[0] for l in open(path) if not l.startswith("#")]


def crop_box(path, frac, log=print):
    """Central sub-box holding ~frac of the bounding-box AREA of a results file (one coarse pass)."""
    xs, ys = [], []
    with open(path) as fh:
        fh.readline()
        for i, line in enumerate(fh):
            if i % 37:
                continue
            p = line.split("\t", 3)
            xs.append(float(p[1])); ys.append(float(p[2]))
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    hw, hh = (x1 - x0) * np.sqrt(frac) / 2, (y1 - y0) * np.sqrt(frac) / 2
    log(f"pilot crop: x [{cx-hw:.0f},{cx+hw:.0f}] y [{cy-hh:.0f},{cy+hh:.0f}] "
        f"of extent x [{x0:.0f},{x1:.0f}] y [{y0:.0f},{y1:.0f}]")
    return (cx - hw, cx + hw, cy - hh, cy + hh)


def domain_profiles(hexfile, tree, dom, F, pitch, box=None, hex_sec=None):
    """One hex-file pass: (prof (n_domains, F) float64 gene counts, tot (N,) molecules per results row, dom_ids, n_line), plus
    row_sec (N,) when hex_sec is given. Each hex row goes to its nearest results row within 0.6 pitch; rows without one are
    skipped. hex_sec: one section id per hex-file line -> row_sec = the section of the hex row placed on each results row
    (last row wins, as for tot; -1 = none)."""
    dom_ids = {d: i for i, d in enumerate(sorted(set(dom[dom >= 0])))}
    prof = np.zeros((len(dom_ids), F))
    tot = np.zeros(len(dom))
    row_sec = None if hex_sec is None else np.full(len(dom), -1, np.int64)
    n_line, li = 0, -1
    with open(hexfile) as fh:
        for li, line in enumerate(fh):
            p = line.rstrip("\n").split("\t")
            hx, hy = float(p[1]), float(p[2])
            if box and not (box[0] <= hx <= box[1] and box[2] <= hy <= box[3]):
                continue
            dd, ii = tree.query([hx, hy], distance_upper_bound=pitch * JOIN)
            n_line += 1
            if not np.isfinite(dd):
                continue
            if row_sec is not None:
                row_sec[ii] = hex_sec[li]
            s = 0
            for tok in p[5:]:
                g, c = tok.split()
                gi_ = int(g)
                assert gi_ < F, f"gene index {gi_} >= F={F}: feature list does not match the hex build"
                c = int(c); s += c
                di = dom[ii]
                if di >= 0:
                    prof[dom_ids[di], gi_] += c
            tot[ii] = s
    if hex_sec is not None:
        assert li + 1 == len(hex_sec), f"hex_sec: {len(hex_sec)} ids for {li + 1} hex rows"
        return prof, tot, dom_ids, n_line, row_sec
    return prof, tot, dom_ids, n_line


def domain_sections(dom, dom_ids, row_sec):
    """Section per domain (in dom_ids order): the majority section of its rows that carry one (ties: the lower id)."""
    out = np.empty(len(dom_ids), np.int64)
    for d, i in dom_ids.items():
        s = row_sec[(dom == d) & (row_sec >= 0)]
        assert len(s), f"domain {d}: no row with a section"
        out[i] = np.bincount(s).argmax()
    return out


def _hex_classes(dom, dom_ids, cl):
    """Class per kit row (-1 = sub-floor) from the domain map and the class of each domain (dom_ids order)."""
    lut = np.full(int(dom.max()) + 2 if len(dom) else 1, -1, np.int64)
    for d, i in dom_ids.items():
        lut[d] = cl[i]
    return np.where(dom >= 0, lut[dom], -1)


def descended_reads(out, dom, dom_ids, cl, dsec, others, hexfile, tree, F, pitch, box, sec_arr, floor, log, profile=None):
    """Report-only reads of a descended kit (no threshold, nothing gated): class_sections.tsv (domains per class per section)
    and class_seed_ari.tsv (each other seed's components at the same floor taken as the kit's reference: its own profiles,
    cut and classes; class ARI against seed 1 over the hexagons classed in both). One extra hex pass per other seed.
    profile: the declared dataset profile (each other seed's gap rule)."""
    kc = _hex_classes(dom, dom_ids, cl)
    ds = np.zeros(len(cl), np.int64) if dsec is None else np.asarray(dsec, np.int64)
    secs = sorted(set(ds.tolist()))
    multi_hex = 0
    with open(f"{out}/class_sections.tsv", "w") as fh:
        fh.write("class\tn_domains\tn_hex\tn_sections\t" + "\t".join(f"s{v}" for v in secs) + "\n")
        for c in sorted(set(cl.tolist())):
            m = cl == c
            per = [int((ds[m] == v).sum()) for v in secs]
            nh = int((kc == c).sum())
            ns = sum(1 for v in per if v)
            multi_hex += nh if ns >= 2 else 0
            fh.write(f"{c}\t{int(m.sum())}\t{nh}\t{ns}\t" + "\t".join(map(str, per)) + "\n")
    share = multi_hex / max(int((kc >= 0).sum()), 1)
    aris = []
    with open(f"{out}/class_seed_ari.tsv", "w") as fh:
        fh.write("seed\tfloor\tn_domains\tcut\tn_classes\tn_hex_both\tclass_ari_vs_s1\n")
        for si, od in enumerate(others, 2):
            if sec_arr is None:
                po, _, oids, _ = domain_profiles(hexfile, tree, od, F, pitch, box)
                osec = None
            else:
                po, _, oids, _, rs = domain_profiles(hexfile, tree, od, F, pitch, box, sec_arr)
                osec = domain_sections(od, oids, rs)
            ocut, oC = gap_cut(po, None, osec, profile=profile)
            ari, ncl, nboth = "n/a", 0, 0
            if ocut is not None:
                ocl = kit_classes(oC, ocut)
                ncl = len(set(ocl.tolist()))
                okc = _hex_classes(od, oids, ocl)
                both = (kc >= 0) & (okc >= 0)
                nboth = int(both.sum())
                if nboth >= 2:
                    ari = f"{adjusted_rand(kc[both], okc[both]):.3f}"
            aris.append(ari)
            fh.write(f"s{si}\t{floor}\t{len(oids)}\t{ocut}\t{ncl}\t{nboth}\t{ari}\n")
    log(f"descended kit (report only): classes in >=2 sections: {share:.3f} of classed hexagons; class ARI "
        + " / ".join(f"s1-s{si} {a}" for si, a in enumerate(aris, 2)) + " (class_sections.tsv, class_seed_ari.tsv)")
    return share, aris


# ------------------------------------------------------------------ build -------------------------------------------
def composition_profiles(results, dom, dom_ids, k):
    """Composition profile per domain (n_domains, k): the mean K=k posterior over the domain's rows of one results.tsv whose rows
    are the kit's rows in order (read_labels without a crop). Rows sum to 1 up to the posterior's rounding."""
    _, P, _ = read_results(results)
    assert P.shape == (len(dom), k), f"{results}: {P.shape} posteriors vs {len(dom)} kit rows x K={k}"
    prof = np.zeros((len(dom_ids), k))
    m = dom >= 0
    idx = np.array([dom_ids[d] for d in dom[m]], np.int64)
    np.add.at(prof, idx, P[m])
    prof /= np.maximum(np.bincount(idx, minlength=len(dom_ids)), 1)[:, None]
    assert np.allclose(prof.sum(1), 1, atol=1e-2), "composition profiles do not sum to 1: not posteriors"
    return prof


def write_seeds(results, out):
    """<out>/seeds.tsv: which seed files built this kit (role, absolute path, bytes, md5), so a purged seed is at least named."""
    with open(f"{out}/seeds.tsv", "w") as fh:
        fh.write("role\tpath\tbytes\tmd5\n")
        for i, r in enumerate(results):
            h = hashlib.md5()
            with open(r, "rb") as src:
                for b in iter(lambda: src.read(1 << 20), b""): h.update(b)
            fh.write(f"{'reference' if i == 0 else 'other'}\t{os.path.abspath(r)}\t{os.path.getsize(r)}\t{h.hexdigest()}\n")


def build(hexfile, features, results, pitch_um, out, name, units_per_um=None, k=None, crop=0.0, log=print, sections=None,
          floor_descent=None, profile="gene", area_um2=None, *, dataset_profile=None):
    """Build the kit into `out`. results = K=k results.tsv paths, the first is the reference seed. sections: one section id
    per hex-file row (cartoagent_lite.sections.hexagon_sections / the orchestrator's sections stage) -> the gap rule's nearest
    neighbour within each domain's section (Amendment 23 item 6); None = one section. floor_descent: fewer than kit.band_min
    domains in the gap rule's band -> the floor steps down kit.floor_rungs (False = the single floor). profile: "gene" (the gene
    count profile) or "composition" (the reference seed's mean K=k posterior per domain) for the cut and the classes; a
    composition kit also records the gene cut (cut_gene: the peel's cross-round tests compare beds of different rounds, whose
    refits share genes but not factors). area_um2: the rung-0 floor area. dataset_profile: the declared dataset profile (name,
    path, Profile or kit_params dict); k / floor_descent / area_um2 None -> its kit.k_dom / kit.floor_descent / kit area floor,
    and every other gate value comes from it (none -> profiles.ProfileRequired before any file is read). units_per_um None ->
    the profile's thin_tier.units_per_um (profiles.units_per_um). Returns a summary dict
    (cut None = NO-CLEAN-CUT; n_sections = sections holding a domain; floor_rung = the rung the kit stopped at)."""
    t0 = time.time()
    prm = kit_params(dataset_profile)                       # every kit value, read once, before any work (docs/profiles.md rule 3)
    units_per_um = profiles.units_per_um(units_per_um, prm)
    k = prm["k_dom"] if k is None else k
    floor_descent = prm["floor_descent"] if floor_descent is None else floor_descent
    area_um2 = prm["area_floor_um2"] if area_um2 is None else area_um2
    FLOOR_RUNGS, BAND_MIN = prm["floor_rungs"], prm["band_min"]
    assert profile in ("gene", "composition"), profile
    assert not (crop and profile == "composition"), "a composition kit reads the reference posteriors uncropped"
    os.makedirs(out, exist_ok=True)
    pitch_um = float(pitch_um)
    pitch = pitch_um * units_per_um                         # raw units
    log(f"=== DOMAIN KIT: {name} === lattice {pitch_um:.0f}um (pitch {pitch} raw units), {len(results)} seed(s)"
        + (f"  SPATIAL PILOT crop={crop}" if crop else ""))
    featnames = read_features(features)
    F = len(featnames)
    log(f"features (from the hex build's own stats file): {F:,}")

    box = crop_box(results[0], crop, log) if crop else None
    maps, tree = [], None
    for si, rpath in enumerate(results):
        _, x, y, lab = read_labels(rpath, k, box)
        log(f"seed {si + 1}: {len(x):,} hexagons, {len(np.unique(lab))} live topics ({time.time()-t0:.0f}s)")
        if tree is None:
            xy0 = np.column_stack([x, y])
            tree = cKDTree(xy0)
            nbr = tree.query(xy0, k=7)[1][:, 1:]
            n_ref = len(x)
        assert len(x) == n_ref, f"seed {si + 1}: hexagon count differs ({len(x)} vs {n_ref})"
        maps.append(dict(x=x, y=y, raw=lab, nbr=nbr))
    m0 = maps[0]

    log("-- smoothing sweep (components at each floor) --")
    sweep_rows = []
    ITERS = prm["smooth_iters"]
    sm10 = smooth(m0["raw"], m0["nbr"], ITERS, k) if ITERS not in prm["smooth_ladder"] else None
    for it in prm["smooth_ladder"]:
        sm = smooth(m0["raw"], m0["nbr"], it, k)
        for fl in prm["floor_sweep"]:
            _, ndom, _ = components(sm, tree, fl, pitch)
            sweep_rows.append((it, fl, ndom))
        log(f"  iters={it:<3} " + " ".join(f"floor{fl}:{n}" for (i_, fl, n) in sweep_rows if i_ == it))
        if it == ITERS:
            sm10 = sm

    _, _, sizes10 = components(sm10, tree, 1, pitch)
    sz = np.sort(sizes10[sizes10 > 0])[::-1]
    cum = np.cumsum(sz) / sz.sum()
    knee = int(sz[np.searchsorted(cum, prm["knee_frac"])])
    sec_arr = None if sections is None else np.asarray(sections, np.int64)
    sm_other = [smooth(m["raw"], m["nbr"], ITERS, k) for m in maps[1:]]
    for rung in range(len(FLOOR_RUNGS)):                    # floor descent: rung 0 is the single-floor kit, line for line
        area = area_um2 / FLOOR_RUNGS[rung]
        FLOOR = area_floor(pitch_um, area, profile=prm)
        log(f"floor: min domain area {area:,.0f} um^2 / hex area {HEX_AREA_18 * (pitch_um / 18.0) ** 2:.1f} um^2 -> "
            f"FLOOR = {FLOOR} hexagons (knee diagnostic {knee}; swept ladder {prm['floor_sweep']} reported above)"
            + (f" [floor descent rung {rung}: {area_um2:,.0f} / {FLOOR_RUNGS[rung]}]" if rung else ""))
        dom, ndom, _ = components(sm10, tree, FLOOR, pitch)
        subfloor = int((dom < 0).sum())
        log(f"domains: {ndom} at floor {FLOOR}; sub-floor/unassigned hexagons {subfloor:,} ({100*subfloor/len(dom):.1f}% of section)")

        others = []
        for si, smo in enumerate(sm_other, 2):              # G2 seed stability (report)
            other = components(smo, tree, FLOOR, pitch)[0]
            others.append(other)
            both = (dom >= 0) & (other >= 0)
            if both.sum() < 2:                              # adjusted_rand of an empty overlap is 1.0: never report it
                log(f"G2 seed stability ARI(s1, s{si}) = n/a (no hexagon in a domain on both seeds)  ** SEED-UNSTABLE **")
                continue
            ari = adjusted_rand(dom[both], other[both])
            log(f"G2 seed stability ARI(s1, s{si}) = {ari:.3f}" + ("  ** SEED-UNSTABLE **" if ari < prm["seed_unstable_ari"] else ""))

        log("-- streaming hex file for per-domain profiles + density --")
        dsec = None
        if sec_arr is None:
            prof, tot, dom_ids, n_line = domain_profiles(hexfile, tree, dom, F, pitch, box)
        else:
            prof, tot, dom_ids, n_line, row_sec = domain_profiles(hexfile, tree, dom, F, pitch, box, sec_arr)
            dsec = domain_sections(dom, dom_ids, row_sec)
        log(f"streamed {n_line:,} hex rows; section molecules {tot.sum():,.0f} ({time.time()-t0:.0f}s)")
        cprof = composition_profiles(results[0], dom, dom_ids, k) if profile == "composition" else prof
        nb = band_count(nn_cosines(sqrt_cosine(cprof), dsec), profile=prm)
        if nb >= BAND_MIN or not floor_descent or rung == len(FLOOR_RUNGS) - 1:
            break
        log(f"floor descent: {nb} domains in the band (< {BAND_MIN}) at {FLOOR} hexagons -> rung {rung + 1} "
            f"({area_um2 / FLOOR_RUNGS[rung + 1]:.0f} um^2)")
    n_sec = 1 if dsec is None or not len(dsec) else len(np.unique(dsec))
    _gate(prm, "area_floor_hex18", f"-> {FLOOR} hexagons at {pitch_um:g} um (rung {rung}): {subfloor:,} of {len(dom):,} kit rows "
          f"in no domain; {ndom} domains kept")
    _gate(prm, "band_min", f"band {_band_txt(prm['band'])}: {nb} of {len(dom_ids)} domains in the band at the final floor")

    if profile == "composition":
        log("-- gene profile (cut_gene: the peel's cross-round tests) --")
        cut_gene = gap_cut(prof, log, dsec, profile=prm)[0]
        log(f"-- composition profile (K={k} mean posterior, reference seed): the cut and the classes --")
    CUT, C = gap_cut(cprof, log, dsec, profile=prm)
    if CUT is not None:
        cl = kit_classes(C, CUT)
        log(f"classes: {len(set(cl))} from {ndom} domains at cut {CUT:.3f}")
        with open(f"{out}/classes.tsv", "w") as fh:
            fh.write("class\tn_domains\tn_hex\ttop_genes\n")
            for c in sorted(set(cl)):
                members = [d for d, i in dom_ids.items() if cl[i] == c]
                nh = int(sum((dom == d).sum() for d in members))
                agg = prof[[dom_ids[d] for d in members]].sum(0)
                top_g = ";".join(f"{featnames[g]}:{agg[g]/max(agg.sum(),1)*1e4:.0f}"
                                 for g in np.argsort(agg)[::-1][:6])
                fh.write(f"{c}\t{len(members)}\t{nh}\t{top_g}\n")
                if nh >= 0.01 * len(dom):
                    log(f"  C{c}: {nh:,} hex, {len(members)} doms | {top_g}")
        if rung > 0 and profile == "composition":
            log("descended reads (class_sections, class_seed_ari) not computed: they classify on gene profiles")
        elif rung > 0:                                      # a descended kit: report-only reads for the user's ruling
            descended_reads(out, dom, dom_ids, cl, dsec, others, hexfile, tree, F, pitch, box, sec_arr, FLOOR, log, profile=prm)

    np.savez_compressed(f"{out}/domain_map.npz", dom=dom, tot=tot, x=m0["x"], y=m0["y"], raw=m0["raw"], sm10=sm10)
    ids = sorted(dom_ids)
    iprof = prof.astype(np.int64)
    with gzip.open(f"{out}/prof_genes_x_domains.tsv.gz", "wt") as fh:
        fh.write("gene\t" + "\t".join(f"DOM{d}" for d in ids) + "\n")
        for gi in range(F):
            fh.write(featnames[gi] + "\t" + "\t".join(map(str, iprof[:, gi])) + "\n")
    if profile == "composition":
        with gzip.open(f"{out}/prof_comp_x_domains.tsv.gz", "wt") as fh:
            fh.write("factor\t" + "\t".join(f"DOM{d}" for d in ids) + "\n")
            for f in range(k):
                fh.write(f"{f}\t" + "\t".join(f"{v:.9g}" for v in cprof[:, f]) + "\n")
    with open(f"{out}/kit_report.txt", "w") as fh:
        fh.write(f"dataset\t{name}\nlattice_um\t{pitch_um}\nn_hex\t{len(dom)}\n")
        fh.write(f"n_domains\t{ndom}\nfloor\t{FLOOR}\nknee\t{knee}\n")
        fh.write(f"subfloor_hex\t{subfloor}\ncut\t{CUT}\n")
        fh.write(f"section_molecules\t{tot.sum():.0f}\n")
        for it, fl, n in sweep_rows:
            fh.write(f"sweep_iters{it}_floor{fl}\t{n}\n")
        if n_sec > 1:                                       # one section: the original report byte for byte
            fh.write(f"nn_sections\t{n_sec}\n")
        if rung > 0 or (floor_descent and CUT is None):     # a rung-0 kit with a cut: the single-floor report byte for byte
            fh.write(f"floor_rung\t{rung}\n")
        if rung > 0 or area_um2 != prm["area_floor_um2"]:
            fh.write(f"floor_area_um2\t{area_um2 / FLOOR_RUNGS[rung]:.1f}\n")
        if profile == "composition":                       # a gene kit: the report byte for byte
            fh.write(f"profile\tcomposition\ncut_gene\t{cut_gene}\n")
    write_seeds(results, out)                               # last: a failed rebuild never pairs old outputs with new seeds
    log(f"WROTE {out}/")
    return dict(cut=CUT, floor=FLOOR, n_domains=ndom, n_hex=len(dom), knee=knee, subfloor_hex=subfloor,
                section_molecules=float(tot.sum()), n_sections=n_sec, floor_rung=rung, out=out)


# ------------------------------------------------------------------ record classes ----------------------------------
def read_profiles(path):
    """(domain ids, prof (n_domains, genes) float64, C-contiguous) from a prof_genes_x_domains.tsv.gz."""
    with gzip.open(path, "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        rows = [l.rstrip("\n").split("\t")[1:] for l in fh]
    prof = np.ascontiguousarray(np.array(rows, dtype=np.float64).T)
    return [int(c[3:]) for c in cols], prof


def read_report(kit_dir):
    """kit_report.txt of a domain kit as a dict of strings (cut 'None' = NO-CLEAN-CUT)."""
    with open(os.path.join(kit_dir, "kit_report.txt")) as fh:
        return dict(l.rstrip("\n").split("\t") for l in fh if "\t" in l)


def profile_file(kit):
    """The profile file a kit's cut and classes were made on (kit = read_report)."""
    return "prof_comp_x_domains.tsv.gz" if kit.get("profile") == "composition" else "prof_genes_x_domains.tsv.gz"


def record_cls(kit_dir, dom, n_master=None, ridx=None):
    """Tissue class of record per kit row (-1 = sub-floor), re-derived from the kit's profiles at its own cut and checked
    against its classes.tsv (the kit does not persist its domain -> class map). dom = the kit's domain_map 'dom'; with
    n_master / ridx (rows' positions in a master, e.g. punkst_io.to_master) the classes are placed on the master instead."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    kit = read_report(kit_dir)
    if kit.get("cut", "None") == "None":
        raise ValueError(f"{kit_dir}: NO-CLEAN-CUT kit, no tissue classes to record")
    ids, prof = read_profiles(f"{kit_dir}/{profile_file(kit)}")
    D = np.clip(1 - sqrt_cosine(prof), 0, None)
    np.fill_diagonal(D, 0)
    cl = fcluster(linkage(squareform((D + D.T) / 2, checks=False), method="average"),
                  t=1 - float(kit["cut"]), criterion="distance")
    d2c = {d: int(c) for d, c in zip(ids, cl)}
    n_ref = sum(1 for _ in open(f"{kit_dir}/classes.tsv")) - 1
    assert len(set(d2c.values())) == n_ref, "class map does not reproduce the kit"
    kc = np.array([d2c.get(int(d), -1) for d in dom], np.int64)
    return kc if ridx is None else on_master(n_master, ridx, kc)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hex", required=True, help="punkst hex file (key x y n_features n_molecules tokens)")
    ap.add_argument("--features", required=True, help="the hex build's own feature.stats.tsv (index order)")
    ap.add_argument("--results", required=True, nargs="+", help="K-topic domain-model results.tsv per seed; first = reference")
    ap.add_argument("--pitch-um", required=True, type=float, help="hexagon lattice pitch in micrometres")
    ap.add_argument("--units-per-um", type=float, default=None, help="raw coordinate units per micrometre (Stereo-seq: 2; "
                                                                     "default: the profile's thin_tier.units_per_um)")
    ap.add_argument("--name", required=True, help="dataset name written to kit_report.txt")
    ap.add_argument("--out", required=True)
    ap.add_argument("--k", type=int, default=None, help="topics in the domain model (default: the profile's kit.k_dom)")
    ap.add_argument("--crop", type=float, default=0.0, help="spatial pilot: keep this fraction of the bounding-box area")
    ap.add_argument("--no-floor-descent", action="store_true", help="the single area floor (PR #36): no descent to the profile's "
                                                                    "kit.floor_rungs when < kit.band_min domains reach the gap "
                                                                    "rule's band (default: the profile's kit.floor_descent)")
    ap.add_argument("--dataset-profile", default=None, metavar="NAME|PATH",
                    help="declared dataset profile (data/profiles/<name>/kit.json; docs/profiles.md): every gate value of the kit. "
                         "Named --dataset-profile here because --profile is the kit's gene / composition profile. No profile: the "
                         "run refuses (profiles.ProfileRequired names the missing key)")
    ap.add_argument("--sections", help="section id per hex-file row: an npz with `section` (the orchestrator's sections.npz) or a "
                                       "text file of one integer per row -> nearest neighbour within each domain's section "
                                       "(Amendment 23 item 6); default one section")
    ap.add_argument("--profile", choices=("gene", "composition"), default="gene",
                    help="domain profile for the cut and classes: gene counts, or the reference seed's mean K posterior")
    ap.add_argument("--area-um2", type=float, default=None, help="rung-0 floor area in um^2 (default: the profile's kit area floor, "
                                                                 "kit.area_floor_hex18 x 280.6 um^2)")
    a = ap.parse_args(argv)
    t0 = time.time()
    prm = kit_params(a.dataset_profile)                     # refuse a missing value before any file is read
    a.units_per_um = profiles.units_per_um(a.units_per_um, prm)
    sec = None
    if a.sections:
        sec = np.load(a.sections)["section"] if a.sections.endswith(".npz") else np.loadtxt(a.sections, dtype=np.int64, ndmin=1)
    r = build(a.hex, a.features, a.results, a.pitch_um, a.out, a.name, a.units_per_um, a.k, a.crop,
              log=lambda m: print(f"[{time.time()-t0:6.0f}s] {m}", flush=True), sections=sec,
              floor_descent=False if a.no_floor_descent else None, profile=a.profile, area_um2=a.area_um2, dataset_profile=prm)
    print("DOMAIN_KIT_" + ("PILOT_" if a.crop else "") + ("DONE" if r["cut"] is not None else "DONE NO-CLEAN-CUT"))


if __name__ == "__main__":
    main()
