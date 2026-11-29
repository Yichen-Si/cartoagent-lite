#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-04 with cartoagent_lite/sections.py. OFFLINE — synthetic rasters and
#   hand-built gap matrices only. SKIPS (exit 0) when numpy/scipy are absent so the stdlib-only test loop
#   stays green; the CLI round-trip additionally needs matplotlib.
"""cartoagent_lite.sections on synthetic slides: mask -> components -> merge -> number, the three merge guards
(diameter, area ceiling, fragment reach), the two-signal extent split, the pairwise pin, the catalog, and
hexagon_sections (the thin tier's point-cloud adapter: one section = all zeros, offset copies, speck fold, caller ids).

Run: python3 tests/test_sections.py
"""

import contextlib
import io
import os
import shutil
import sys
import tempfile
import time

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

from cartoagent_lite import sections as sc  # noqa: E402

if not sc.HAVE_DEPS:
    print("SKIP test_sections: numpy/scipy not available in this interpreter")
    sys.exit(0)

import numpy as np  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
import functools  # noqa: E402

from cartoagent_lite import profiles  # noqa: E402

# Profiles (docs/profiles.md): every expected value below was written against the former module defaults, which both profiles
# now declare verbatim. The chip segmenter (DetectParams, count_valley, detect / pin) runs under mosta_stereoseq (its values
# were fitted on Stereo-seq chips); the hexagon-lattice tools (hexagon_sections, point_sections, split_touching,
# review_flags, `points`) under pup_xenium5k.
PUP, MOSTA = profiles.load("pup_xenium5k"), profiles.load("mosta_stereoseq")
MDP = functools.partial(sc.DetectParams.from_profile, MOSTA)
CV = functools.partial(sc.count_valley, profile=MOSTA)
CVE = functools.partial(sc.count_valley_explain, profile=MOSTA)
HS = functools.partial(sc.hexagon_sections, profile=PUP)
PS = functools.partial(sc.point_sections, profile=PUP)
ST = functools.partial(sc.split_touching, profile=PUP)
RF = functools.partial(sc.review_flags, profile=PUP)

UM = 25.0  # um per bin


def slide():
    """Two rows of three 12x14-bin sections ~21 bins apart; the middle top one torn into halves (6 and 5
    columns, both above min_area) 100 um apart; one 2x2 speck below min_area."""
    d = np.zeros((60, 110), int)
    for y0 in (5, 37):
        for x0 in (5, 40, 75):
            d[y0:y0 + 12, x0:x0 + 14] = 20
    d[5:17, 46:49] = 0              # tear: columns 46-48 empty -> halves 40-45 and 49-53
    d[30:32, 100:102] = 20          # speck, below min_area
    return d


P = MDP(open_px=0, close_px=0)


def test_identify_merges_tear_and_numbers_row_major():
    r = sc.identify(UM, P, density=slide())
    assert len(r["component_rows"]) == 7, len(r["component_rows"])  # speck dropped, tear = 2 components
    assert len(r["section_rows"]) == 6
    assert 100 < r["threshold"] < 525, r["threshold"]
    ids = [(s["section_id"], s["row_band"], s["col_in_row"]) for s in r["section_rows"]]
    assert ids == [("S01", 1, 1), ("S02", 1, 2), ("S03", 1, 3), ("S04", 2, 1), ("S05", 2, 2), ("S06", 2, 3)]
    assert [len(s["components"]) for s in r["section_rows"]] == [1, 2, 1, 1, 1, 1]
    s2 = r["section_rows"][1]
    assert s2["bbox_x_min_um"] == 40 * UM and s2["bbox_x_max_um"] == 54 * UM
    assert set(np.unique(r["sections"])) == set(range(7))


def test_no_merge_keeps_components():
    r = sc.identify(UM, MDP(open_px=0, close_px=0, merge_gap_um=0), density=slide())
    assert len(r["section_rows"]) == 7


def merge(gaps, areas, **kw):
    g = np.full((len(areas) + 1,) * 2, np.inf)
    for (i, j), v in gaps.items():
        g[i, j] = g[j, i] = v
    return sc.merge_components(g, [0.0] + areas, UM, MDP(**kw))


def test_diameter_cap_stops_chaining():
    gaps = {(1, 2): 79, (2, 3): 135, (1, 3): 2225}
    assert len(set(merge(gaps, [1, 1, 1], merge_gap_um=200, merge_diameter_um=0,
                         merge_max_area_mult=0).values())) == 1
    got = merge(gaps, [1, 1, 1], merge_gap_um=200, merge_max_area_mult=0)
    assert got[1] == got[2] != got[3], got


def test_area_ceiling_refuses_two_sections():
    # 1+2 = two whole sections 50 um apart; 6+7 = halves of one section; 3,4,5 far away
    gaps = {(1, 2): 50, (6, 7): 25}
    for i in range(1, 8):
        for j in range(i + 1, 8):
            gaps.setdefault((i, j), 1000)
    got = merge(gaps, [1, 1, 1, 1, 1, .5, .5], merge_gap_um=100)
    assert got[1] != got[2] and got[6] == got[7], got
    got = merge(gaps, [1, 1, 1, 1, 1, .5, .5], merge_gap_um=100, merge_max_area_mult=0)
    assert got[1] == got[2]


def test_fragment_reach_attaches_satellite_not_neighbour():
    # body 1, satellite 2 at 150 um, neighbour body 3 at 120 um from 1; auto-free fixed threshold 100
    gaps = {(1, 2): 150, (1, 3): 120, (2, 3): 400}
    base = dict(merge_gap_um=100, merge_max_area_mult=0)
    got = merge(gaps, [1, .05, 1], **base)
    assert len(set(got.values())) == 3                       # reach off: satellite stranded
    got = merge(gaps, [1, .05, 1], merge_frag_reach_um=200, merge_size_frac=.55, **base)
    assert got[1] == got[2] != got[3], got


def test_merge_off_means_off_in_replay():
    # merge_gap_um=0 with fragment reach on: neither detection nor the pin replay may merge
    got = merge({(1, 2): 30}, [1, .05], merge_gap_um=0, merge_frag_reach_um=200, merge_size_frac=.55)
    assert got[1] != got[2], got


def test_regrow_restores_long_appendage():
    mask = np.zeros((15, 340), bool)
    mask[3:12, 3:12] = True                                  # 9x9 body
    mask[7, 12:325] = True                                   # 313-px, one-px-wide appendage
    lab = sc.label_components(mask, MDP(erode_px=1))
    assert lab.max() == 1 and (lab > 0).sum() == mask.sum()


def test_absorb_is_opt_in_and_takes_specks_into_the_large_section():
    # one 134 mm2 section, two satellites on opposite sides 1300 um off, slide threshold 1536 um: pass 1 refuses
    # both on the diameter cap, so the median "section" is a speck and the ceiling (1.4 x 0.8 mm2) refuses every
    # union with the body; absorb_frac resolves it after merging
    gaps = {(1, 2): 1300, (1, 3): 1300, (2, 3): 2600}
    assert len(set(merge(gaps, [134, .8, .6], merge_gap_um=1536).values())) == 3
    got = merge(gaps, [134, .8, .6], merge_gap_um=1536, merge_absorb_frac=.05)
    assert len(set(got.values())) == 1, got


def test_small_real_sections_survive_by_default():
    # review counterexamples to a size-relative exemption: none may merge at the defaults
    sec = {(1, 2): 50, **{(i, j): 2000 for i in range(1, 6) for j in range(i + 1, 6) if (i, j) != (1, 2)}}
    assert len(set(merge(sec, [100, 5, 5, 5, 5], merge_gap_um=100).values())) == 5
    chain = {(1, 2): 79, (2, 3): 135, (1, 3): 2225}
    got = merge(chain, [100, .5, .5], merge_gap_um=200)
    assert got[1] != got[3], got
    # absorb attaches each small section to its nearest kept section directly, never through another speck
    got = merge(chain, [100, .5, .5], merge_gap_um=0.1, merge_absorb_frac=.05, merge_max_area_mult=0)
    assert len(set(got.values())) == 1, got


def test_absorb_picks_nearest_kept_section_and_keeps_guards():
    # two kept bodies 3000 um apart; speck 3 hugs body 2; speck 4 is nearest body 1 (500 vs 900) but only
    # 50 um from speck 3: routing through an absorbed speck would send it to body 2
    g = {(1, 2): 3000, (1, 3): 2800, (2, 3): 200, (1, 4): 500, (2, 4): 900, (3, 4): 50}
    got = merge(g, [100, 100, .5, .5], merge_gap_um=10, merge_absorb_frac=.05)
    assert got[3] == got[2] and got[4] == got[1] and got[1] != got[2], got
    # the area ceiling still keeps two touching bodies apart with absorb on
    g = {(i, j): 3000 for i in range(1, 6) for j in range(i + 1, 6)}
    g[(1, 2)] = 50
    got = merge(g, [100, 100, .5, .5, .5], merge_gap_um=100, merge_absorb_frac=.05)
    assert got[1] != got[2] and len(set(got.values())) == 2, got


def test_absorb_replays_identically_in_pin():
    p = MDP(open_px=0, close_px=0, merge_absorb_frac=.9)
    r = sc.identify(UM, p, density=slide())
    assert len(r["section_rows"]) < 6                        # the torn S02 (0.08 mm2) is under 0.9 x largest
    detected = {c: row["section"] for c, row in enumerate(r["component_rows"], start=1)}
    replayed = sc.merge_components(r["gaps"], r["areas"], UM, p)
    ok, tot, bad = sc.pairwise_agreement(detected, replayed)
    assert not bad, bad


def test_satellite_cannot_bridge_two_bodies():
    # review case: the satellite attaches to body 1, then its 80 um link to body 3 must not carry body 1 along
    g = {(1, 2): 60, (2, 3): 80, (1, 3): 140}
    got = merge(g, [100, 1, 100], merge_gap_um=100, merge_size_frac=.1, merge_touch_um=50)
    assert got[1] != got[3], got


def test_paired_tear_pieces_rejoin_only_by_touch():
    # the price of the group-level fragment test, pinned: a section torn into four quarter pieces (2x2) whose
    # pieces pair up first; the two halves count as section-sized and are 100 um apart, beyond touch
    W = 1.0
    g = {(1, 2): 80, (3, 4): 85, (1, 3): 100, (2, 4): 100, (1, 4): 130, (2, 3): 130}
    for i in range(1, 5):
        for j in range(5, 10):
            g[(i, j)] = 3000
    for i in range(5, 10):
        for j in range(i + 1, 10):
            g[(i, j)] = 3000
    areas = [W / 4] * 4 + [W] * 5
    kw = dict(merge_gap_um=200, merge_size_frac=.3, merge_touch_um=50, merge_max_area_mult=0)
    got = merge(g, areas, **kw)
    assert got[1] == got[2] and got[3] == got[4] and got[1] != got[3], got     # split into halves
    got = merge(g, areas, **dict(kw, merge_size_frac=.6))                     # the documented remedy
    assert len({got[i] for i in range(1, 5)}) == 1, got


def test_label_point_lies_inside_nonconvex_components():
    yy, xx = np.mgrid[:41, :41]
    r = np.hypot(yy - 20, xx - 20)
    ring = (r >= 12) & (r <= 18)
    c_shape = ring & ~((xx > 20) & (abs(yy - 20) < 6))
    for m in (ring, c_shape):
        assert m[sc.inner_point(m)], sc.inner_point(m)


def test_no_valley_merges_nothing():
    two = merge({(1, 2): 1000}, [2, 2])                      # two whole sections, auto threshold
    assert len(set(two.values())) == 2, two
    d = slide()
    d[5:17, 46:49] = 20                                      # mend the tear: six whole sections, no valley
    r = sc.identify(UM, P, density=d)
    assert len(r["section_rows"]) == 6 and r["threshold"] == 0.0, (len(r["section_rows"]), r["threshold"])


def test_regrow_stays_four_connected():
    mask = np.zeros((10, 10), bool)
    mask[2:6, 2:6] = True
    mask[6, 6] = True                                        # touches the block's corner diagonally only
    lab = sc.label_components(mask, MDP(erode_px=1))
    assert lab[6, 6] != lab[3, 3], lab[6, 6]


def test_bad_inputs_fail_loud():
    sec = sc.identify(UM, P, density=slide())["sections"]
    for x, y in (([np.nan], [0.0]), ([0.0, 1.0], [0.0])):
        try:
            sc.assign_points(sec, x, y, UM)
            raise AssertionError(f"accepted {x}, {y}")
        except ValueError:
            pass
    try:
        merge({(1, 2): 50}, [1, .01], merge_gap_um=100, merge_absorb_frac=1.5)
        raise AssertionError("absorb_frac 1.5 accepted")
    except ValueError:
        pass


def test_assign_points_never_returns_zero():
    r = sc.identify(UM, P, density=slide())
    sec = r["sections"]
    x = np.array([5.5, 100.5, 0.0, 109.9, 10.0]) * UM      # in S01; in the dropped speck; corner; far edge; gap
    y = np.array([10.0, 30.5, 0.0, 59.9, 25.0]) * UM
    got = sc.assign_points(sec, x, y, UM)
    # speck (bin y30, x100) is 13.9 bins from S06 and 18.4 from S03; the gap point is 9 bins below S01
    assert got.tolist() == [1, 6, 1, 6, 1], got.tolist()
    # clipping: negative and beyond-raster coordinates take the nearest section of the clipped edge bin
    edge = sc.assign_points(sec, np.array([-500.0, 1e6]), np.array([-500.0, 1e6]), UM)
    assert edge.tolist() == [1, 6], edge.tolist()
    try:
        sc.assign_points(np.zeros((4, 4), np.int32), [0.0], [0.0], UM)
        raise AssertionError("empty raster accepted")
    except ValueError:
        pass


# ---------------------------------------------------------------- hexagon_sections (thin-tier adapter)

PITCH = 18.0


def lattice(w_um, h_um, x0=0.0, y0=0.0, pitch=PITCH):
    """Hexagon centres (um) of a pointy-row lattice filling a w x h rectangle."""
    dy = pitch * np.sqrt(3) / 2
    rows = []
    for i in range(int(h_um // dy) + 1):
        xs = np.arange(0.0, w_um, pitch) + (pitch / 2 if i % 2 else 0.0)
        rows.append(np.c_[x0 + xs, np.full(len(xs), y0 + i * dy)])
    return np.vstack(rows)


def test_hexagon_sections_one_section_is_all_zeros():
    xy = lattice(3000, 3000)
    s = HS(xy, PITCH)
    assert s.dtype == np.int64 and s.shape == (len(xy),) and not s.any()
    # glass lines of 36 um every 126 um (the thin-tier chop) and a 90 um tear stay one section
    chop = xy[((xy[:, 1] % 126.0) < 90.0) & ~((xy[:, 0] > 1500) & (xy[:, 0] < 1590))]
    assert not HS(chop, PITCH).any()
    # half-micrometre units are the caller's job: the adapter takes um, so the same slide x2 at pitch 36 um is one too
    assert not HS(xy * 2, 2 * PITCH).any()


def test_hexagon_sections_four_offset_copies_are_four_sections():
    one = lattice(2000, 1500)
    offs = [(0, 0), (4000, 0), (0, 3500), (4000, 3500)]
    xy = np.vstack([one + o for o in offs])
    copy = np.repeat(np.arange(4), len(one))
    s = HS(xy, PITCH)
    assert s.max() == 3 and len(np.unique(s)) == 4
    for c in range(4):
        assert len(np.unique(s[copy == c])) == 1, c
    assert [int(s[copy == c][0]) for c in range(4)] == [0, 1, 2, 3]   # equal sizes: ties to the first hexagon
    # largest first (Amendment 22's order, which the per-section null draws consume): drop rows from copies 0 and 2
    keep = ~(((copy == 0) & (np.arange(len(xy)) % 3 == 0)) | ((copy == 2) & (np.arange(len(xy)) % 7 == 0)))
    s2 = HS(xy[keep], PITCH)
    assert [int(s2[copy[keep] == c][0]) for c in range(4)] == [3, 0, 2, 1], s2
    # 150 um of glass between two copies (> 100 um) still separates them
    two = np.vstack([one, one + (2000 + 150 + PITCH, 0)])
    assert HS(two, PITCH).max() == 1
    # 60 um of glass does not
    assert not HS(np.vstack([one, one + (2000 + 60, 0)]), PITCH).any()


def test_hexagon_sections_glass_rule_is_isotropic():
    # a strip of glass at 45 degrees: a square closing reaches ~1.4x farther along its diagonal and bridged
    # ~150 um there; the disk closing gives the same answer as on the x axis
    xy = lattice(4000, 4000)
    for deg in (0, 45):
        n = np.array([np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))])
        d = (xy - 2000) @ n
        assert HS(xy[np.abs(d) > 75], PITCH).max() == 1, deg      # 150 um of glass: two
        assert not HS(xy[np.abs(d) > 30], PITCH).any(), deg       # 60 um: one


def test_hexagon_sections_folds_a_speck_unless_pinned():
    big = lattice(3000, 3000)
    speck = lattice(630, 630, x0=3000 + 300)                      # ~0.4 mm2, 300 um of glass from the section
    hex_mm2 = np.sqrt(3) / 2 * PITCH ** 2 / 1e6
    assert 0.35 < len(speck) * hex_mm2 < 0.45, len(speck) * hex_mm2
    xy = np.vstack([big, speck])
    s = HS(xy, PITCH)
    assert not s.any(), np.bincount(s)                            # folded into the big section
    # the caller pins the speck separate: its id wins and it is never folded
    ids = np.r_[np.full(len(big), -1), np.full(len(speck), 7)]
    s = HS(xy, PITCH, ids=ids)
    assert s.max() == 1 and (s[len(big):] == 0).all() and (s[:len(big)] == 1).all()   # caller sections first
    # a speck at or over min_mm2 is a section of its own
    assert HS(xy, PITCH, min_mm2=0.3).max() == 1
    # a pinned big section with only free specks left: the specks join it without lowering the detection floor
    # (that made every speck a component, and the gap matrix grows with the square of their count), so
    # detection never runs
    specks = np.vstack([lattice(40, 40, x0=3300 + 250 * (i % 20), y0=250 * (i // 20)) for i in range(300)])
    xy2 = np.vstack([big, specks])
    real = sc.identify
    def no_identify(*a, **k):
        raise AssertionError("identify ran on specks beside a big pinned section")
    sc.identify = no_identify
    try:
        s = HS(xy2, PITCH, ids=np.r_[np.full(len(big), 4), np.full(len(specks), -1)])
    finally:
        sc.identify = real
    assert not s.any(), np.bincount(s)
    # no piece reaches min_mm2: pieces of comparable size are sections, glass specks (one hexagon each) fold into them, fast
    assert HS(np.vstack([speck, speck + (2000, 0)]), PITCH).max() == 1
    rng = np.random.default_rng(0)
    glass = rng.uniform([-1500, -1500], [4500, 2000], (400, 2))
    glass = glass[cKDTree(np.vstack([speck, speck + (2000, 0)])).query(glass)[0] > 200]
    small2 = np.vstack([speck, speck + (2000, 0), glass])
    t0 = time.time()
    s = HS(small2, PITCH)
    assert s.max() == 1 and s[:len(speck)].max() == 0 and (s[len(speck):2 * len(speck)] == 1).all() and time.time() - t0 < 5, \
        (s.max(), time.time() - t0)
    # the fold counts HEXAGONS, not mask area: a sparse piece whose closed mask is ~1.5 mm2 but holds 0.75 mm2 of
    # hexagons survives identify's floor and is folded afterwards, into its nearest section
    sparse = lattice(1225, 1225, x0=-1225 - 300)[::2]
    assert len(sparse) * hex_mm2 < 1.0
    xy3 = np.vstack([big, sparse])
    assert HS(xy3, PITCH, min_mm2=1e-9).max() == 1     # detected as its own piece
    assert not HS(xy3, PITCH).any()


def test_hexagon_sections_caller_ids_and_bad_inputs():
    xy = lattice(1000, 1000)
    ids = np.where(xy[:, 0] < 500, 5, 9)
    assert HS(xy, PITCH, ids=ids).tolist() == np.where(xy[:, 0] < 500, 0, 1).tolist()
    for bad in (dict(xy_um=np.zeros((0, 2))), dict(xy_um=xy[:, :1]), dict(xy_um=xy, ids=np.full(len(xy), -2)),
                dict(xy_um=xy, ids=np.zeros(3)), dict(xy_um=np.r_[xy, [[np.nan, 0.0]]])):
        try:
            HS(pitch_um=PITCH, **bad)
            raise AssertionError(f"accepted {list(bad)}")
        except ValueError:
            pass


def test_label_by_extent_splits_only_comparable_cores():
    ext = np.zeros((30, 60), bool)
    ext[5:25, 5:55] = True                                   # one blob = two touching sections
    cores = np.zeros_like(ext, int)
    cores[8:22, 8:28] = 1
    cores[8:22, 32:52] = 1
    lab = sc.label_by_extent(ext, cores > 0, UM, P)
    assert lab.max() == 2 and (lab > 0).sum() == ext.sum()
    cores[:] = 0
    cores[8:22, 8:40] = 1
    cores[10:12, 50:52] = 1                                  # appendage core, far below core_ratio
    assert sc.label_by_extent(ext, cores > 0, UM, P).max() == 1


def test_pairwise_catches_same_count_wrong_identity():
    truth = sc.groups_to_map([(1, 2)], 4)                    # {1,2} {3} {4}
    ok, tot, bad = sc.pairwise_agreement(truth, {1: 1, 2: 2, 3: 3, 4: 3})
    assert len(set(truth.values())) == 3 and (ok, tot) == (4, 6) and set(bad) == {(1, 2), (3, 4)}
    try:
        sc.groups_to_map([(1, 2), (2, 3)], 4)
        raise AssertionError("component in two groups accepted")
    except ValueError:
        pass


def catalog_inputs():
    secs = [dict(section_id=f"S0{i}", centroid_x_um=x, centroid_y_um=0.0, bbox_x_min_um=x - 1,
                 bbox_x_max_um=x + 1, bbox_y_min_um=-1.0, bbox_y_max_um=1.0, area_um2=a)
            for i, x, a in ((1, 0.0, 1.0), (2, 10.0, 3.0), (3, 50.0, 2.0))]
    mapping = [dict(detection="S01", ref_id="7", status="over-split", confidence="high"),
               dict(detection="S02", ref_id="7", status="mapped", confidence="medium"),
               dict(detection="S03", ref_id="", status="unlabeled", notes="tissue between columns")]
    return secs, mapping


def test_catalog_merges_over_splits_and_excludes():
    rows, excluded = sc.build_catalog(*catalog_inputs())
    assert len(rows) == 1 and excluded[0]["detection"] == "S03"
    r = rows[0]
    assert r["ref_id"] == "7" and r["is_merged"] and r["source_detections"] == "S01,S02"
    assert r["area_um2"] == 4.0 and r["centroid_x_um"] == 7.5           # area-weighted
    assert (r["bbox_x_min_um"], r["bbox_x_max_um"]) == (-1.0, 11.0)
    assert r["confidence"] == "high;medium"


def test_catalog_fails_loud():
    secs, mapping = catalog_inputs()
    for bad in (mapping[:2],                                             # S03 unmapped
                mapping + [dict(detection="S09", ref_id="1", status="mapped")],
                mapping + [dict(mapping[0])],                            # mapped twice
                [dict(mapping[0], ref_id="")] + mapping[1:],             # ref-less mapping
                [dict(mapping[0], status="mapped")] + mapping[1:],       # two 'mapped' rows on one ref_id
                mapping[:2] + [dict(mapping[2], ref_id="9")],            # excluded row carrying a ref_id
                [{k: v for k, v in m.items() if k != "status"} for m in mapping]):   # missing column
        try:
            sc.build_catalog(secs, bad)
            raise AssertionError(f"accepted {bad}")
        except ValueError:
            pass
    try:
        sc.build_catalog([], [])                                           # no sections
        raise AssertionError("empty section table accepted")
    except ValueError:
        pass


def chip(lawn=True, seed=0):
    """A whole-chip export (synthetic): two tissue blocks (~2500 counts/bin) on a bare-chip lawn (~100) with sparse
    specks (1-10) beyond the lawn; lawn=False keeps tissue only (a slide already cut to the tissue outline)."""
    r = np.random.default_rng(seed)
    d = np.zeros((60, 110))
    if lawn:
        d[:40, :] = r.integers(1, 11, (40, 110)) * (r.random((40, 110)) < 0.3)
        d[10:60, 5:105] = r.lognormal(np.log(100), 0.3, (50, 100))
    for x0 in (15, 65):
        d[20:50, x0:x0 + 30] = r.lognormal(np.log(2500), 0.25, (30, 30))
    return d


def test_count_valley_cuts_lawn_from_tissue():
    t = CV(chip())
    assert 150 < t < 1500, t                          # between lawn and tissue, not between specks and lawn
    m = sc.tissue_mask(chip(), MDP(min_count=int(np.ceil(t))))
    assert m[20:50, 15:45].all() and m[20:50, 65:95].all() and not m[10:18, :].any() and not m[52:, :].any()


def test_count_valley_refuses_one_group():
    assert CV(chip(lawn=False)) is None  # tissue only: a floor would only cut tissue


def test_count_valley_edges():
    two = np.r_[np.ones(100), np.full(100, 100)]                     # groups at both ends of the range
    t = CV(two)
    assert t is not None and 1 < t < 100, t
    for s in range(5):                                               # one discrete group: integer gaps are not valleys
        assert CV(np.random.default_rng(s).poisson(2, 10000)) is None, s
    r = np.random.default_rng(1)                                     # low-valued floats keep a float floor
    v = np.r_[r.lognormal(np.log(.1), .1, 10000), r.lognormal(np.log(.5), .1, 10000)]
    assert .12 < CV(v) < .45
    try:
        CV(np.zeros((5, 5)))
        raise AssertionError("an empty raster returned a floor")
    except ValueError:
        pass


def lumps(*groups, seed=0):
    """Flat count lists: (n, None) is n specks of 1-10 counts, (n, mu) n rounded lognormal counts around mu."""
    r = np.random.default_rng(seed)
    return np.concatenate([r.integers(1, 11, n) if mu is None else np.round(r.lognormal(np.log(mu), .25, n))
                           for n, mu in groups])


def test_count_valley_tissue_is_the_top_group():
    # specks 50 % + lawn 35 % of bins outweigh tissue 15 %: the two heaviest groups are specks and lawn, and a floor
    # between THEM passes the lawn as tissue. Tissue is the highest-count group, so the cut sits just below it.
    t = CV(lumps((5000, None), (3500, 100), (1500, 2500)))
    assert t is not None and 150 < t < 1500, t


def test_count_valley_small_top_group_refuses():
    # whole-chip export, lawn 97 % of bins: a section at 3 % of bins qualifies on molecules (~40 %) alone. A cluster of
    # hot hexagons above real tissue gives the same histogram, so the floor is refused with the reason, not guessed.
    for s in range(20):
        t, why = CVE(lumps((9700, 100), (300, 2500), seed=s))
        assert t is None and why.startswith("ambiguous") and "(300 of 10,000 non-empty bins = 3.00%" in why, (s, t, why)


def test_count_valley_small_hot_cluster_refuses():
    # A cluster of very hot hexagons under 5 % of the bins above the tissue qualifies on molecules alone; read as
    # tissue, the floor under it dropped all but 0.5 % of the slide (review of 5b389ea). It must refuse.
    L, T = (5000, 100), (5000, 1500)
    for groups in ((L, T, (50, 15000)), (L, T, (100, 15000)), (L, T, (200, 6000)), (L, T, (50, 40000)),
                   ((4510, 100), T, (490, 15000)),
                   ((5000, None), (3500, 100), (1500, 2500), (150, 30000))):
        for s in range(10):
            v = lumps(*groups, seed=s)
            t, why = CVE(v)
            assert t is None and why.startswith("ambiguous"), (groups, s, t, why)
            assert CV(v) is None


def test_count_valley_hot_cluster_at_min_share_is_read_as_tissue():
    # The documented limit, pinned so a change to it is deliberate: a hot cluster holding >= 5 % of the bins is the
    # top bin-qualifying group, and the floor lands under IT -- above all of the real tissue, without a refusal.
    v = lumps((4500, 100), (5000, 1500), (500, 15000))
    t, why = CVE(v)
    assert t is not None and why is None and (v[4500:9500] < t).all() and (v[9500:] >= t).all(), (t, why)


def test_count_valley_tissue_at_min_share_keeps_its_floor():
    # specks + a heavy lawn + tissue at exactly 5 % of bins: tissue qualifies on bins, so the floor is above the lawn.
    # Over seeds: at seeds 16 and 30 one low tissue value (896 / 1093 counts) formed its own tip, and when shares were
    # read per basin its bin left the tissue at 4.99 % and the slide was refused (review of 4376da8). Shares now read
    # the qualifying groups' spans, so the stray value counts with the tissue.
    for s in range(40):
        v = lumps((2000, None), (7500, 100), (500, 2500), seed=s)
        t, why = CVE(v)
        assert t is not None and why is None and 150 < t < 1500, (s, t, why)
        assert (v[-500:] >= t).all() and (v[2000:9500] < t).mean() > .999, s
    for s in range(10):                                    # lawn + tissue alone: 5 % floors, 4.9 % still refuses
        v = lumps((9500, 100), (500, 2500), seed=s)
        assert CV(v) is not None, s
        assert CVE(lumps((9510, 100), (490, 2500), seed=s))[1].startswith("ambiguous"), s


def test_count_valley_bridge_bump_does_not_chain():
    # Codex review of 4376da8: 1 (49.5 %), 6 (1 %), 10 (49.5 %). Each adjacent dip is shallow against the SMALL bump,
    # but the dip between the two large groups is deep against them; merging compares tallest tips, so the bump
    # joins one side and the two large groups stay apart (a floor between them), as the final floor test would.
    d = np.r_[np.full(4950, 1.), np.full(100, 6.), np.full(4950, 10.)]
    t = CV(d)
    assert t is not None and 6 < t < 10, t


def test_count_valley_reasons():
    assert CVE(chip(lawn=False))[1].startswith("one count group")
    assert CVE(lumps((5000, 100), (5000, 1500))) == (CV(lumps((5000, 100), (5000, 1500))), None)


def test_count_valley_refuses_non_finite():
    for bad in (np.inf, np.nan):
        try:
            CV(np.r_[lumps((500, 100), (500, 2500)), bad])
            raise AssertionError(f"a raster with {bad} returned")
        except ValueError as e:
            assert "non-finite" in str(e), e


def test_cli_min_count_auto():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print("  (skip CLI auto floor: matplotlib absent)")
        return
    tmp = tempfile.mkdtemp()
    try:
        npz = os.path.join(tmp, "chip.npz")
        np.savez(npz, mid=chip(), cut=chip(lawn=False), low=chip() / 1e4)
        base = ["detect", "--npz", npz, "--um-per-bin", str(UM), "--min-count-auto", "--profile", "mosta_stereoseq"]
        sc.main(base + ["--density", "mid", "--out-dir", os.path.join(tmp, "a")])
        assert len(sc._read_tsv(os.path.join(tmp, "a", "sections.tsv"))) == 2
        sc.main(base + ["--density", "low", "--out-dir", os.path.join(tmp, "c")])   # a rounded floor (1) keeps nothing
        assert len(sc._read_tsv(os.path.join(tmp, "c", "sections.tsv"))) == 2
        # integer-valued raster: the CLI ceils the floor to a whole count (the branch the float cases above skip)
        np.savez(npz, cnt=np.round(chip()))
        t = CV(np.round(chip()))
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            sc.main(base + ["--density", "cnt", "--out-dir", os.path.join(tmp, "e")])
        assert f"min_count {int(np.ceil(t))}\n" in buf.getvalue() and t != np.ceil(t), (t, buf.getvalue())
        assert len(sc._read_tsv(os.path.join(tmp, "e", "sections.tsv"))) == 2
        np.savez(npz, mid=chip(), cut=chip(lawn=False), low=chip() / 1e4)
        try:
            sc.main(base + ["--density", "cut", "--out-dir", os.path.join(tmp, "b")])
            raise AssertionError("a one-group raster was masked")
        except SystemExit as e:
            assert "one count group" in str(e.code) and "pass it with --min-count" in str(e.code), e.code
        np.savez(npz, mid=chip(), hot=lumps((5000, 100), (5000, 1500), (50, 15000)).reshape(201, 50))
        try:
            sc.main(base + ["--density", "hot", "--out-dir", os.path.join(tmp, "h")])
            raise AssertionError("an ambiguous raster was masked")
        except SystemExit as e:
            assert "ambiguous: a small high-count group" in str(e.code) and "--min-count" in str(e.code), e.code
        for mc in ("50", "5"):                       # 5 is the default: an explicit default is still explicit
            try:
                sc.main(base + ["--density", "mid", "--min-count", mc, "--out-dir", os.path.join(tmp, "d")])
                raise AssertionError(f"two floor flags were accepted (--min-count {mc})")
            except SystemExit as e:
                assert e.code == 2, e.code
    finally:
        shutil.rmtree(tmp)


def test_cli_detect_then_pin():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print("  (skip CLI round-trip: matplotlib absent)")
        return
    tmp = tempfile.mkdtemp()
    try:
        npz = os.path.join(tmp, "slide.npz")
        np.savez(npz, mid=slide())
        out = os.path.join(tmp, "out")
        flags = ["--open-px", "0", "--close-px", "0", "--profile", "mosta_stereoseq"]
        sc.main(["detect", "--npz", npz, "--density", "mid", "--um-per-bin", str(UM), "--out-dir", out] + flags)
        for f in ("components.tsv", "sections.tsv", "sections.npz", "review.png"):
            assert os.path.getsize(os.path.join(out, f)) > 0, f
        rows = sc._read_tsv(os.path.join(out, "sections.tsv"))
        torn = [r["components"] for r in rows if "," in r["components"]]
        assert len(rows) == 6 and len(torn) == 1, rows
        groups = os.path.join(tmp, "groups.txt")
        with open(groups, "w") as f:
            f.write("# reviewed\n" + torn[0] + "\n")
        fx = os.path.join(out, "sections.npz")
        assert sc.main(["pin", "--fixture", fx, "--groups", groups, "--profile", "mosta_stereoseq"]) == 0      # pin takes merge flags only
        assert sc.main(["pin", "--fixture", fx, "--groups", groups, "--merge-gap-um", "0", "--profile", "mosta_stereoseq"]) == 1
        try:                                                     # a mask flag would be silently ignored
            sc.main(["pin", "--fixture", fx, "--groups", groups, "--min-area-um2", "5"])
            raise AssertionError("pin accepted a mask flag")
        except SystemExit as e:
            assert e.code == 2, e.code
    finally:
        shutil.rmtree(tmp)



# ---------------------------------------------------------------- point lattice (point_sections, split_touching, review_flags)
# (PITCH and lattice() are the hexagon_sections block's, above)


def _shapes(grid, specs):
    """Points of `grid` inside each (cx, cy, a, b) ellipse; part = index of the first ellipse holding the point."""
    part = np.full(len(grid), -1)
    for i, (cx, cy, a, b) in enumerate(specs):
        part[(((grid[:, 0] - cx) / a) ** 2 + ((grid[:, 1] - cy) / b) ** 2 <= 1) & (part < 0)] = i
    return grid[part >= 0], part[part >= 0]


def _one_each(s, part, shapes):
    """Each shape's majority section is its own and holds >= 98 % of it (the cut through a neck may cross a few points)."""
    maj = [np.bincount(s[part == c]).argmax() for c in shapes]
    assert len(set(maj)) == len(maj), maj
    assert all((s[part == c] == m).mean() >= 0.98 for c, m in zip(shapes, maj)), [(s[part == c] == m).mean() for c, m in zip(shapes, maj)]


def _bridged_row(fragment=True):
    """Four 1000 x 700 um ellipses with 60 um of glass between their tips, crossed by a 36 um tissue strand along the row: ONE lattice
    component (the case only the disc opening can split); six apart and a 1600 x 1100 um ellipse (a big section with no neck), every
    gap 400 um so identify merges nothing; optionally a 200 x 140 um piece 100 um off the big one."""
    grid = lattice(9000, 4200)
    specs = [(1000 + 1060 * i, 1000, 500, 350) for i in range(4)] + [(1000 + 1400 * i, 2100, 500, 350) for i in range(6)] + \
            [(5000, 3400, 800, 550)] + ([(6000, 3400, 100, 70)] if fragment else [])
    xy, part = _shapes(grid, specs)
    strand = (np.abs(grid[:, 1] - 1000) <= 18) & (grid[:, 0] > 1000) & (grid[:, 0] < 4180)
    known = {tuple(q) for q in np.round(xy, 6)}
    add = np.array([q for q in grid[strand] if tuple(np.round(q, 6)) not in known])
    # the strand's own points belong to the row section they sit beside
    add_part = np.minimum(((add[:, 0] - 1000 + 530) // 1060).astype(int), 3)
    return np.vstack([xy, add]), np.r_[part, add_part]


def test_split_touching_cuts_a_strand_and_keeps_a_whole_section():
    xy, part = _bridged_row()
    row = part < 4
    assert sc._lattice_components(xy[row], PITCH, np.ones(row.sum(), bool)).max() == 0     # the row IS connected on the lattice
    s = ST(xy, np.maximum(part - 3, 0), PITCH)
    assert len(np.unique(s)) == 12, np.unique(s)
    _one_each(s, part, range(12))                                   # four sections across the strand; the big one and the piece untouched
    # a lobe 0.07x a large section's size, joined by a strand: below the core ratio, so the section stays whole and keeps its lobe
    grid = lattice(9000, 6000)
    xy3, part3 = _shapes(grid, [(1000 + 1400 * i, 1000, 500, 350) for i in range(6)] + [(4000, 3000, 1100, 800), (5600, 3000, 300, 220)])
    known = {tuple(q) for q in np.round(xy3, 6)}
    add = np.array([q for q in grid[(np.abs(grid[:, 1] - 3000) <= 18) & (grid[:, 0] > 5000) & (grid[:, 0] < 5400)]
                    if tuple(np.round(q, 6)) not in known])
    xy3, part3 = np.vstack([xy3, add]), np.r_[part3, np.full(len(add), 6)]
    s3 = ST(xy3, np.minimum(part3, 6), PITCH)
    assert len(np.unique(s3)) == 7 and s3[part3 == 7][0] == s3[part3 == 6][0]
    # a broad contact with no glass (two blunt tips overlapping 10 um, a ~100 um neck) stays one section: the documented limit
    xy2, _ = _shapes(lattice(4000, 1000), [(1000, 500, 500, 350), (1990, 500, 500, 350)])
    assert len(np.unique(ST(xy2, np.zeros(len(xy2), np.int64), PITCH))) == 1


def test_point_sections_end_to_end_and_review_flags():
    xy, part = _bridged_row()
    r = PS(xy, PITCH)
    assert len(np.unique(r["section"])) == 11, np.unique(r["section"])
    _one_each(r["section"], part, range(11))                        # the piece 100 um off the big one joins it (closing + merge)
    assert r["section"][part == 11][0] == r["section"][part == 10][0]
    assert abs(r["cell_um2"] - 3 ** 0.5 / 2 * PITCH ** 2) < 1e-9
    assert set(np.unique(r["sections"])) == set(range(12))          # the review raster draws every section (0 = background)
    assert r["components"].max() == r["n_components"] < 11          # the strand made the row one component: the split did the rest
    # review_flags: a piece far smaller than its neighbour, a section ~2x its neighbour, nothing for same-size neighbours
    body, piece = lattice(1500, 1200), lattice(300, 300) + (1500 + 100, 400)
    twin, far = lattice(1500, 1200) + (3500, 0), lattice(300, 300) + (8000, 0)
    pair, single = lattice(3000, 1200) + (0, 3000), lattice(1500, 1200) + (3150, 3000)
    xy3 = np.vstack([body, piece, twin, far, pair, single])
    sec3 = np.repeat(np.arange(6), [len(q) for q in (body, piece, twin, far, pair, single)])
    f = RF(xy3, sec3, PITCH)
    assert [(a, k, o) for a, _, k, o, _, _ in f] == [(1, "possible_fragment", 0), (4, "possible_touching_pair", 5)], f
    assert 75 <= f[0][5] <= 85, f                                   # 97 um centre to centre, minus one 18 um spacing
    assert [k for _, _, k, _, _, _ in RF(body, np.zeros(len(body), np.int64), PITCH)] == ["split_check_not_run"]


def test_point_sections_mixed_sizes_square_lattice_and_refusals():
    big, small = lattice(1500, 1000), lattice(600, 600)            # one 1.5 mm2 section, four 0.36 mm2 ones, a fragment 30 um off
    parts = [big] + [small + (1700 + 800 * i, 0) for i in range(4)] + [lattice(200, 200) + (-230, 0)]
    pid = np.repeat(np.arange(6), [len(q) for q in parts])
    r = PS(np.vstack(parts), PITCH)
    assert len(np.unique(r["section"])) == 5 and all(len(np.unique(r["section"][pid == c])) == 1 for c in range(6))
    assert r["section"][pid == 5][0] == r["section"][pid == 0][0]   # the fragment joins the large section through the merge
    gx, gy = np.meshgrid(np.arange(0, 1200, 20.0), np.arange(0, 900, 20.0))   # a square lattice: accepted, area = pitch^2
    sq = np.c_[gx.ravel(), gy.ravel()]
    rs = PS(np.vstack([sq, sq + (2000, 0)]), 20.0)
    assert len(np.unique(rs["section"])) == 2 and rs["cell_um2"] == 400.0
    rng = np.random.default_rng(0)
    jit = lattice(2000, 2000) + rng.normal(0, 0.3 * PITCH, (len(lattice(2000, 2000)), 2))
    for bad, why in ((jit, "irregular"), (np.zeros((0, 2)), "empty"), (np.array([[0.0, 0.0], [18.0, np.nan]]), "NaN"),
                     (np.zeros((3, 3)), "shape")):
        try:
            PS(bad, PITCH)
            raise AssertionError(f"accepted {why}")
        except ValueError:
            pass
    try:                                                            # a lattice read at the wrong pitch (a units mistake) is refused
        PS(lattice(2000, 2000), 24.0)
        raise AssertionError("accepted a pitch-18 lattice at pitch 24")
    except ValueError as e:
        assert "regular lattice" in str(e), e
    for pitch in (0.0, -18.0):
        try:
            PS(lattice(500, 500), pitch)
            raise AssertionError(f"accepted pitch {pitch}")
        except ValueError:
            pass


def test_cli_points_hex_file_header_flags_pin_catalog():
    # six sections 250 um apart and a 0.05 mm2 piece 180 um off one: under the flag reach, and too shallow a gap jump for identify
    # to merge it (1.39 < merge_min_jump 1.5), so it stays its own section and is flagged
    specs = [(1000 + 1250 * i, 1000 + 950 * j, 500, 350) for j in range(2) for i in range(3)] + [(3500 + 500 + 180 + 150, 1000, 150, 105)]
    xy, part = _shapes(lattice(5000, 2600), specs)
    xy = xy * 2.0                                                   # half-micrometre units
    tmp = tempfile.mkdtemp()
    try:
        hexf = os.path.join(tmp, "hex.txt")                         # punkst hex layout: key, x, y, then counts; no header
        with open(hexf, "w") as f:
            for i, (x, y) in enumerate(xy):
                f.write(f"{i:08x}\t{x:.4f}\t{y:.4f}\t3\t12\t0 4\t1 8\n")
        out = os.path.join(tmp, "out")
        sc.main(["points", "--points", hexf, "--pitch-um", str(PITCH), "--units-per-um", "2", "--out-dir", out, "--profile", "pup_xenium5k"])
        sec = np.loadtxt(os.path.join(out, "sections.txt"), dtype=int)
        assert len(sec) == len(xy) and len(np.unique(sec)) == 7, np.unique(sec)
        _one_each(sec, part, range(7))
        rows = sc._read_tsv(os.path.join(out, "sections.tsv"))
        assert [r["section_id"] for r in rows] == [f"S{i:02d}" for i in range(1, 8)]
        assert abs(float(rows[0]["bbox_x_max_um"]) - xy[sec == 0, 0].max() / 2) < 0.01   # um, not raw units
        assert all(abs(float(r["area_um2"]) - int(r["n_points"]) * 3 ** 0.5 / 2 * PITCH ** 2) < 0.01 for r in rows)
        flags = sc._read_tsv(os.path.join(out, "sections_review.tsv"))
        assert [(int(f["section"]), f["flag"], int(f["neighbour"])) for f in flags] == \
            [(int(sec[part == 6][0]), "possible_fragment", int(sec[part == 2][0]))], flags
        assert os.path.getsize(os.path.join(out, "review.png")) > 0
        groups = os.path.join(tmp, "groups.txt")                    # the fixture pins: nothing merged, so no groups
        open(groups, "w").close()
        f = np.load(os.path.join(out, "sections.npz"))
        assert int(f["n"]) >= 1 and sc.main(["pin", "--fixture", os.path.join(out, "sections.npz"), "--groups", groups, "--profile", "mosta_stereoseq"]) == 0
        mapping = os.path.join(tmp, "mapping.tsv")                  # and sections.tsv feeds the catalog
        with open(mapping, "w") as fh:
            fh.write("detection\tref_id\tstatus\tconfidence\tnotes\n" + "".join(f"{r['section_id']}\tR{i}\tmapped\thigh\t\n" for i, r in enumerate(rows)))
        sc.main(["catalog", "--sections", os.path.join(out, "sections.tsv"), "--mapping", mapping, "--out", os.path.join(tmp, "cat.tsv")])
        assert len(sc._read_tsv(os.path.join(tmp, "cat.tsv"))) == 7
        tsv = os.path.join(tmp, "pts.tsv")                          # a header row with y BEFORE x: columns by name
        with open(tsv, "w") as fh:
            fh.write("id\ty_raw\tx_raw\textra\n" + "".join(f"c{i}\t{y}\t{x}\tz\n" for i, (x, y) in enumerate(xy)))
        out2 = os.path.join(tmp, "out2")
        sc.main(["points", "--points", tsv, "--x-col", "x_raw", "--y-col", "y_raw", "--pitch-um", str(PITCH),
                 "--units-per-um", "2", "--out-dir", out2, "--profile", "pup_xenium5k"])
        assert (np.loadtxt(os.path.join(out2, "sections.txt"), dtype=int) == sec).all()
        assert sc._read_tsv(os.path.join(out2, "sections.tsv"))[0]["bbox_x_max_um"] == rows[0]["bbox_x_max_um"]   # x not swapped
        for argv, why in ((["--units-per-um", "-2"], "negative units"), (["--min-count", "5"], "min-count"),
                          (["--x-col", "x_raw", "--y-col", "2"], "mixed name / index")):
            try:
                sc.main(["points", "--points", tsv, "--pitch-um", str(PITCH), "--out-dir", out2, "--profile", "pup_xenium5k", *argv])
                raise AssertionError(f"accepted {why}")
            except (SystemExit, ValueError):
                pass
    finally:
        shutil.rmtree(tmp)


def test_points_units_per_um_from_profile():
    """Fix round 1 item 2: `points` without --units-per-um reads the profile's thin_tier.units_per_um (MOSTA 2.0) instead of a
    1.0 default (which made half-micrometre coordinates twice the lattice pitch and refused): the same sections as the flag."""
    xy, _ = _shapes(lattice(3000, 1200), [(800, 600, 500, 350), (2200, 600, 500, 350)])
    tmp = tempfile.mkdtemp()
    try:
        np.savetxt(os.path.join(tmp, "p.tsv"), np.c_[np.arange(len(xy)), xy * 2.0], delimiter="\t")
        got = {}
        for tag, flag in (("flag", ["--units-per-um", "2"]), ("profile", [])):
            out = os.path.join(tmp, tag)
            sc.main(["points", "--points", os.path.join(tmp, "p.tsv"), "--pitch-um", str(PITCH), "--out-dir", out,
                     "--profile", "mosta_stereoseq", *flag])
            got[tag] = np.loadtxt(os.path.join(out, "sections.txt"), dtype=int)
        assert len(np.unique(got["flag"])) == 2 and (got["flag"] == got["profile"]).all(), (np.unique(got["profile"]))
    finally:
        shutil.rmtree(tmp)


def test_lattice_type_ids_origin_and_nearest_fragment():
    """Second review round: lattice type survives holes and rotation; ids do not depend on input order; the raster origin is saved;
    the fragment rule reads the nearest neighbour."""
    rng = np.random.default_rng(0)
    hexl = lattice(2000, 2000)
    sq = np.stack(np.meshgrid(np.arange(0, 2000, PITCH), np.arange(0, 2000, PITCH)), -1).reshape(-1, 2)
    rot = np.array([[np.cos(0.3), -np.sin(0.3)], [np.sin(0.3), np.cos(0.3)]])
    for pts, want in ((hexl, 3 ** 0.5 / 2 * PITCH ** 2), (hexl @ rot.T, 3 ** 0.5 / 2 * PITCH ** 2), (sq, PITCH ** 2)):
        for drop in (0.0, 0.3, 0.5):                                # holes lower the neighbour count, not the directions
            keep = pts[rng.random(len(pts)) >= drop]
            assert abs(sc.lattice_cell_um2(keep, PITCH) - want) < 1e-9, (drop, sc.lattice_cell_um2(keep, PITCH))
    # same points in another order: same section for every point
    xy, _ = _bridged_row()
    perm = rng.permutation(len(xy))
    a, b = PS(xy, PITCH)["section"], PS(xy[perm], PITCH)["section"]
    assert (a[perm] == b).all()
    # nearest neighbour decides: a same-size twin closer than a big section means no fragment flag
    small, twin, big = lattice(360, 360), lattice(360, 360) + (360 + 160, 0), lattice(1500, 1500) + (-180 - 1500, 0)
    xy4 = np.vstack([small, twin, big])
    sec4 = np.repeat(np.arange(3), [len(small), len(twin), len(big)])
    assert all(k != "possible_fragment" for _, _, k, _, _, _ in RF(xy4, sec4, PITCH)), RF(xy4, sec4, PITCH)
    # points far from 0: the saved origin maps native coordinates onto the rasters
    two = np.vstack([lattice(800, 600, 10000, 20000), lattice(800, 600, 11300, 20000)])
    tmp = tempfile.mkdtemp()
    try:
        np.savetxt(os.path.join(tmp, "p.tsv"), np.c_[np.arange(len(two)), two], delimiter="\t")   # key, x, y
        sc.main(["points", "--points", os.path.join(tmp, "p.tsv"), "--pitch-um", str(PITCH), "--out-dir", tmp, "--profile", "pup_xenium5k"])
        f = np.load(os.path.join(tmp, "sections.npz"))
        o, um = f["origin_um"], float(f["um_per_bin"])
        got = sc.assign_points(f["sections"], two[:, 0] - o[0], two[:, 1] - o[1], um)
        half = len(two) // 2
        assert len(set(got[:half])) == 1 and len(set(got[half:])) == 1 and got[0] != got[-1], np.unique(got)
    finally:
        shutil.rmtree(tmp)


def test_points_npz_raster_reproduces_sections_txt():
    """Review round 3 (P1): the saved raster is the POST-split one, in the final ids, so assign_points on it gives every input point
    its sections.txt id (the pre-split raster gave the four touching row sections one id)."""
    xy, _ = _bridged_row()
    tmp = tempfile.mkdtemp()
    try:
        np.savetxt(os.path.join(tmp, "p.tsv"), np.c_[np.arange(len(xy)), xy + (5000, 7000)], delimiter="\t")   # key, x, y
        sc.main(["points", "--points", os.path.join(tmp, "p.tsv"), "--pitch-um", str(PITCH), "--out-dir", tmp, "--profile", "pup_xenium5k"])
        txt = np.loadtxt(os.path.join(tmp, "sections.txt"), dtype=int)
        f = np.load(os.path.join(tmp, "sections.npz"))
        o, um = f["origin_um"], float(f["um_per_bin"])
        got = sc.assign_points(f["sections"], xy[:, 0] + 5000 - o[0], xy[:, 1] + 7000 - o[1], um) - 1
        assert len(np.unique(txt)) == 11 and (got == txt).all(), (np.unique(txt), (got != txt).sum())
        assert f["sections"].max() == len(sc._read_tsv(os.path.join(tmp, "sections.tsv")))
        assert f["components"].shape == f["sections"].shape                   # one um_per_bin for both rasters
    finally:
        shutil.rmtree(tmp)



def test_small_slide_fused_pair_is_flagged_not_silent():
    """Review round 3 (P2): on a slide of <= 2 sections split_touching opens nothing (no median to judge against), so two serial
    sections fused by a tissue strand came back as one section with no flag. Every section now carries split_check_not_run."""
    grid = lattice(3000, 1200)
    xy, part = _shapes(grid, [(800, 600, 500, 350), (1860, 600, 500, 350)])   # 60 um of glass between the tips
    known = {tuple(q) for q in np.round(xy, 6)}
    add = np.array([q for q in grid[(np.abs(grid[:, 1] - 600) <= 18) & (grid[:, 0] > 1200) & (grid[:, 0] < 1460)]
                    if tuple(np.round(q, 6)) not in known])
    xy = np.vstack([xy, add])
    r = PS(xy, PITCH)
    assert len(np.unique(r["section"])) == 1                        # fused, as documented: no split rule for this case
    assert [(a, k, o) for a, _, k, o, _, _ in r["flags"]] == [(0, "split_check_not_run", -1)], r["flags"]
    tmp = tempfile.mkdtemp()
    try:
        np.savetxt(os.path.join(tmp, "p.tsv"), np.c_[np.arange(len(xy)), xy], delimiter="\t")
        sc.main(["points", "--points", os.path.join(tmp, "p.tsv"), "--pitch-um", str(PITCH), "--out-dir", tmp, "--profile", "pup_xenium5k"])
        f = sc._read_tsv(os.path.join(tmp, "sections_review.tsv"))
        assert [(x["section_id"], x["flag"], x["neighbour_id"], x["gap_um"]) for x in f] == [("S01", "split_check_not_run", "", "")], f
    finally:
        shutil.rmtree(tmp)


def test_no_profile_refuses():
    """No profile: every step that needs a dataset value refuses with ProfileRequired naming sections.<key>; explicit values
    need no profile; DetectParams has no defaults."""
    xy = lattice(1500, 1000) if "lattice" in globals() else np.column_stack([np.arange(100) * 18.0, np.zeros(100)])
    calls = (
        ("hexagon_gap_um", lambda: sc.hexagon_sections(xy, PITCH)),
        ("hexagon_min_mm2", lambda: sc.hexagon_sections(xy, PITCH, gap_um=100.0)),
        ("count_valley_bins", lambda: sc.count_valley(np.arange(1, 50))),
        ("detect_min_count", lambda: sc.DetectParams.from_profile(None)),
        ("point_bin_um", lambda: sc.point_sections(xy, PITCH)),
        ("split_mult", lambda: sc.split_touching(xy, np.zeros(len(xy), np.int64), PITCH, MDP())),
        ("flag_frag_frac", lambda: sc.review_flags(xy, np.zeros(len(xy), np.int64), PITCH)),
    )
    for key, call in calls:
        try:
            call()
        except profiles.ProfileRequired as e:
            assert f"sections.{key}" in str(e) and "--profile" in str(e), (key, str(e))
        else:
            raise AssertionError(f"no profile: {key} must refuse")
    try:
        sc.DetectParams()
        raise AssertionError("DetectParams() must need every field")
    except TypeError:
        pass
    # explicit glass rule, no profile: runs (a caller's own declared values), same answer as the pup profile
    assert (sc.hexagon_sections(xy, PITCH, gap_um=100.0, min_mm2=1.0) == HS(xy, PITCH)).all()
    tmp = tempfile.mkdtemp()
    try:
        np.savetxt(os.path.join(tmp, "p.tsv"), np.c_[np.arange(len(xy)), xy], delimiter="\t")
        try:
            sc.main(["points", "--points", os.path.join(tmp, "p.tsv"), "--pitch-um", str(PITCH), "--out-dir", tmp])
            raise AssertionError("points with no profile must refuse")
        except profiles.ProfileRequired as e:
            assert "sections.detect_" in str(e), str(e)
        assert not os.path.exists(os.path.join(tmp, "sections.txt"))
    finally:
        shutil.rmtree(tmp)


# ------------------------------------------------------------------------------ one copy for both packages (2026-11-28)

def test_extract_centroid_is_pixel_centre():
    """A pixel [r, c] spans [c, c + 1) x [r, r + 1) bins: the centroid of a block is at its pixel centres."""
    lab = np.zeros((8, 10), int)
    lab[2:4, 4:6] = 1
    (r,) = sc.extract(lab, 10.0, 0.0)
    assert (r["centroid_x_um"], r["centroid_y_um"]) == (50.0, 30.0), r
    assert (r["bbox_x_min_um"], r["bbox_x_max_um"], r["bbox_y_min_um"], r["bbox_y_max_um"]) == (40.0, 60.0, 20.0, 40.0), r
    assert r["area_um2"] == 400.0


def test_values_as_arguments_need_no_profile():
    """Every value given as an argument, no profile: the same result as the profile that declares those values."""
    hexv = {k: PUP.get(sc.MOD, "hexagon_" + k) for k in sc.HEXAGON_KEYS}
    two = np.vstack([lattice(1500, 1200), lattice(1500, 1200) + (2000, 0)])
    assert (sc.hexagon_sections(two, PITCH, **hexv) == HS(two, PITCH)).all()
    speck = lattice(630, 630)                                       # the small-slide branch reads small_slide_share
    small = np.vstack([speck, speck + (2000, 0)])
    assert (sc.hexagon_sections(small, PITCH, **hexv) == HS(small, PITCH)).all()
    pt = {k: PUP.get(sc.MOD, k) for k in sc.POINT_KEYS}
    split = {k: v for k, v in pt.items() if k.startswith("split_")}
    flags = {k: v for k, v in pt.items() if k.startswith("flag_")}
    pp = sc.DetectParams.from_profile(PUP)
    xy, part = _bridged_row()
    base = np.maximum(part - 3, 0)
    assert (sc.split_touching(xy, base, PITCH, pp, **split) == ST(xy, base, PITCH)).all()
    assert sc.review_flags(xy, base, PITCH, **flags) == RF(xy, base, PITCH)
    a, b = sc.point_sections(xy, PITCH, pp, **pt), PS(xy, PITCH)
    assert (a["section"] == b["section"]).all() and a["flags"] == b["flags"] and a["threshold"] == b["threshold"]
    cv = {k: MOSTA.get(sc.MOD, "count_valley_" + k) for k in sc.VALLEY_KEYS}
    assert sc.count_valley(chip(), **cv) == CV(chip())
    p = sc.replace(MDP(open_px=0, close_px=0), min_count=None)
    d1 = sc.detect(UM, p, density=chip(), min_count_auto=True, valley=cv)
    d2 = sc.detect(UM, p, density=chip(), min_count_auto=True, profile=MOSTA)
    assert d1["min_count_auto"] == d2["min_count_auto"] and len(d1["section_rows"]) == len(d2["section_rows"]) == 2, \
        (d1["min_count_auto"], d2["min_count_auto"])


def test_missing_param_names_key_and_arg():
    import pickle
    none = sc.DetectParams(**{f.name: None for f in sc.fields(sc.DetectParams)})
    try:
        sc.identify(UM, none, density=slide())
        raise AssertionError("a DetectParams of None values must refuse")
    except sc.MissingParam as e:
        assert isinstance(e, profiles.ProfileRequired) and isinstance(e, LookupError) and not isinstance(e, ValueError)
        assert (e.key, e.arg, e.module) == ("detect_min_count", "DetectParams.min_count", "sections"), (e.key, e.arg)
        assert "sections.detect_min_count" in str(e) and "--profile" in str(e), str(e)
        back = pickle.loads(pickle.dumps(e))
        assert type(back) is sc.MissingParam and (back.key, back.arg) == (e.key, e.arg) and str(back) == str(e)
    try:
        sc.split_touching(lattice(300, 300), np.zeros(1, np.int64), PITCH, P)
        raise AssertionError("split_touching with no value and no profile must refuse")
    except sc.MissingParam as e:
        assert (e.key, e.arg) == ("split_mult", "split_mult"), (e.key, e.arg)
    try:
        sc.count_valley(chip())
        raise AssertionError("count_valley with no value and no profile must refuse")
    except sc.MissingParam as e:
        assert (e.key, e.arg) == ("count_valley_bins", "bins"), (e.key, e.arg)


def test_library_writers_folder_and_prefix():
    res = sc.detect(UM, P, density=slide())
    calls = []

    def figure(comp, sec, um, png, title, ids):
        calls.append((png, title, ids))
        return png
    tmp = tempfile.mkdtemp()
    try:
        folder = os.path.join(tmp, "out")
        a = sc.write_detection(res, folder, UM, "t", folder=True, figure=figure)
        b = sc.write_detection(res, os.path.join(tmp, "pre", "x"), UM, "t", figure=figure)
        assert a["sections"] == os.path.join(folder, "sections.tsv") and os.path.isfile(a["sections"])
        assert b["sections"] == os.path.join(tmp, "pre", "x.sections.tsv") and os.path.isfile(b["sections"])
        for k in ("components", "sections"):
            assert open(a[k], "rb").read() == open(b[k], "rb").read(), k
        assert [c[0] for c in calls] == [os.path.join(folder, "review.png"), os.path.join(tmp, "pre", "x.review.png")]
        assert calls[0][1] == "t" and calls[0][2] == [r["section_id"] for r in res["section_rows"]]
        r = sc.pin(a["fixture"], [(2, 3)], P)                         # the torn top-middle section: components 2 and 3
        assert (r["n_components"], r["n_sections"], r["agree"], r["pairs"], r["disagree"]) == (7, 6, 21, 21, []), r
        bad = sc.pin(a["fixture"], [], P)
        assert bad["disagree"] == [dict(i=2, j=3, reviewed="different", merged="same")], bad
        mapping = os.path.join(tmp, "mapping.tsv")
        sc.write_rows(mapping, [dict(detection=f"S0{i}", ref_id=str(i), status="mapped") for i in range(1, 6)] +
                      [dict(detection="S06", ref_id="", status="debris")], ["detection", "ref_id", "status"])
        c = sc.write_catalog(a["sections"], mapping, os.path.join(tmp, "cat.tsv"))
        assert len(c["rows"]) == 5 and len(c["excluded"]) == 1
        assert os.path.isfile(c["catalog"]) and c["excluded_path"] == os.path.join(tmp, "cat.excluded.tsv")
    finally:
        shutil.rmtree(tmp)


def test_review_figure_skips_missing_id():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print("skip test_review_figure_skips_missing_id: matplotlib not available")
        return
    comp = np.zeros((20, 20), np.int32)
    comp[2:5, 2:5] = 1
    comp[10:14, 10:14] = 2
    sec = np.where(comp == 2, 3, comp)                              # section ids 1 and 3; id 2 has no pixel
    tmp = tempfile.mkdtemp()
    try:
        png = sc.review_figure(comp, sec, UM, os.path.join(tmp, "review.png"))
        assert os.path.getsize(png) > 0
    finally:
        shutil.rmtree(tmp)


def test_from_values():
    p = sc.DetectParams.from_values({"detect_min_count": 5, "detect_open_px": {"value": 3}}, close_px=7)
    assert (p.min_count, p.open_px, p.close_px, p.fill_holes) == (5, 3, 7, None), p
    assert sc.DetectParams.from_values({"detect_min_count": 5}, min_count=9).min_count == 9
    assert sc.DetectParams.from_values(None).merge_gap_um is None
    try:
        sc.DetectParams.from_values({}, no_such_field=1)
        raise AssertionError("an unknown field must refuse")
    except TypeError as e:
        assert "from_values" in str(e)


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS test_sections")
