#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-17 with cartoagent_lite/hex_outline.py. OFFLINE, synthetic (a generated hexagon
#   lattice, fixed seed). SKIPS (exit 0) when numpy is absent.
"""cartoagent_lite.hex_outline on a synthetic lattice.

  - lattice: integer (column, row) round-trips the centres; an off-lattice point refuses
  - outline (exact): on a slide holding a ring with a hole, two separate blobs, a single hexagon and a background
    region, every centre lies inside its own region's outline and inside no other region's (even-odd rule); each outline's
    area is its hexagon count x the hexagon area; the ring region has an outer ring and a hole, the blobs two pieces
  - simplify at 1 pitch: fewer vertices, and >= 90 % of centres still in their own region
  - sections: a second section off the first's lattice refuses one global fit; fitted per section, every centre is owned
    by exactly its region and a region's pieces in both sections share one feature
  - CLI on an annotview-shaped build: writes the exact and the simplified GeoJSON, titled <layer>_<id>

Run: python3 tests/test_hex_outline.py
"""
import base64
import json
import os
import shutil
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
except ImportError:
    print("SKIP test_hex_outline: numpy not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import hex_outline as HO

P = 18.0


def slide(n=40, x0=103.7, y0=-51.2):
    c, r = np.meshgrid(np.arange(2 * n), np.arange(n)); keep = (c + r) % 2 == 0; c, r = c[keep], r[keep]
    x, y = x0 + c * P / 2, y0 + r * P * np.sqrt(3) / 2
    lab = np.zeros(len(x), np.int32)                                    # 0 = background region
    cx, cy = x0 + 40 * P / 2, y0 + 20 * P * np.sqrt(3) / 2; d = np.hypot(x - cx, y - cy)
    lab[(d > 3 * P) & (d < 7 * P)] = 1                                  # ring around a hole of background
    lab[np.hypot(x - (x0 + 8 * P / 2), y - (y0 + 6 * P * np.sqrt(3) / 2)) < 2.5 * P] = 2
    lab[np.hypot(x - (x0 + 70 * P / 2), y - (y0 + 32 * P * np.sqrt(3) / 2)) < 2.5 * P] = 2   # second piece of region 2
    one = np.argmin(np.hypot(x - (x0 + 70 * P / 2), y - (y0 + 6 * P * np.sqrt(3) / 2))); lab[one] = 3   # single hexagon
    lab[(c < 4) & (r < 3)] = -1                                         # some hexagons in no region
    return x, y, lab


def owner(feats, px, py):
    return [f["properties"]["region"] for f in feats if HO.inside((px, py), [g for pl in f["geometry"]["coordinates"] for g in pl])]


def shoelace(ring):
    a = np.asarray(ring, float); return 0.5 * abs(float(np.sum(a[:-1, 0] * a[1:, 1] - a[1:, 0] * a[:-1, 1])))


def test_lattice():
    x, y, _ = slide(); c, r, x0, y0 = HO.lattice(x, y, P)
    assert np.allclose(x0 + c * P / 2, x, atol=1e-6) and np.allclose(y0 + r * P * np.sqrt(3) / 2, y, atol=1e-6)
    try:
        HO.lattice(np.r_[x, x[5]], np.r_[y, y[5] + 0.4 * P], P); bad = False   # 0.4 pitch off its row: > pitch / 4 from any centre
    except ValueError:
        bad = True
    assert bad, "an off-lattice point must refuse"


def test_exact():
    x, y, lab = slide(); feats = HO.layer_outlines(x, y, lab, P, digits=6)
    by = {f["properties"]["region"]: f for f in feats}
    assert sorted(by) == [0, 1, 2, 3], sorted(by)
    hexarea = np.sqrt(3) / 2 * P * P
    for reg, f in by.items():
        polys = f["geometry"]["coordinates"]
        area = sum(shoelace(pl[0]) - sum(shoelace(h) for h in pl[1:]) for pl in polys)
        assert abs(area - (lab == reg).sum() * hexarea) < 1e-3 * hexarea, (reg, area / hexarea, (lab == reg).sum())
    assert len(by[1]["geometry"]["coordinates"]) == 1 and len(by[1]["geometry"]["coordinates"][0]) == 2, "ring = 1 piece with 1 hole"
    assert len(by[2]["geometry"]["coordinates"]) == 2, "two blobs = 2 pieces"
    rng = np.random.default_rng(0); idx = np.r_[rng.choice(len(x), 400, replace=False), np.flatnonzero(lab >= 1)]
    for i in idx:
        own = owner(feats, x[i], y[i])
        assert own == ([lab[i]] if lab[i] >= 0 else []), (i, lab[i], own)


def test_simplify():
    x, y, lab = slide(); ex = HO.layer_outlines(x, y, lab, P); s1 = HO.layer_outlines(x, y, lab, P, tol_pitch=1.0)
    nv = lambda F: sum(len(g) for f in F for pl in f["geometry"]["coordinates"] for g in pl)
    assert nv(s1) < 0.7 * nv(ex), (nv(s1), nv(ex))
    m = lab >= 0; hit = sum(owner(s1, x[i], y[i]) == [lab[i]] for i in np.flatnonzero(m))
    assert hit / m.sum() >= 0.9, hit / m.sum()


def test_sections():
    """Two sections, the second shifted off the first's lattice: one global fit refuses, a fit per section owns every centre."""
    x1, y1, l1 = slide(); x2, y2, l2 = slide(x0=103.7 + 40 * P + 600.0 + 0.37 * P, y0=-51.2 + 0.21 * P)
    x, y, lab, sec = np.r_[x1, x2], np.r_[y1, y2], np.r_[l1, l2], np.r_[np.zeros(len(x1), int), np.ones(len(x2), int)]
    try:
        HO.layer_outlines(x, y, lab, P); bad = False
    except ValueError:
        bad = True
    assert bad, "two offset lattices passed as one"
    feats = HO.layer_outlines(x, y, lab, P, digits=6, sections=sec)
    by = {f["properties"]["region"]: f for f in feats}
    assert len(by[2]["geometry"]["coordinates"]) == 4, "two blobs in each of two sections = 4 pieces"
    assert by[1]["properties"]["hexagons"] == int((lab == 1).sum())
    rng = np.random.default_rng(1)
    for i in np.r_[rng.choice(len(x), 400, replace=False), np.flatnonzero(lab >= 1)]:
        assert owner(feats, x[i], y[i]) == ([lab[i]] if lab[i] >= 0 else []), (i, sec[i], lab[i])


def test_cli():
    x, y, lab = slide(); d = tempfile.mkdtemp(prefix="hexoutline_")
    try:
        b64 = lambda a, t: base64.b64encode(np.ascontiguousarray(a, t).tobytes()).decode()
        json.dump({"name": "syn", "build": "x", "pitch": P, "frame": "raw hex coordinates", "x": b64(x, "<f4"), "y": b64(y, "<f4"),
                   "inn": b64(np.ones(len(x)), "u1"), "sec": b64(np.zeros(len(x)), "<i4"), "layers": {"tree": b64(lab, "<i4")}},
                  open(os.path.join(d, "syn.json"), "w"))
        HO.main(["--view", d, "--name", "syn", "--layer", "tree", "--simplify", "1"])
        for f in ("rois_syn_tree.geojson", "rois_syn_tree_s1.geojson"):
            fc = json.load(open(os.path.join(d, f)))
            assert [ft["properties"]["title"] for ft in fc["features"]] == ["tree_0", "tree_1", "tree_2", "tree_3"], f
            assert "not the CartoScope frame" in fc["properties"]["frame"]
    finally:
        shutil.rmtree(d)


def main():
    test_lattice(); test_exact(); test_simplify(); test_sections(); test_cli()
    print("PASS test_hex_outline: lattice round-trips and refuses off-lattice points; exact outlines own exactly their centres, "
          "areas = hexagon count x hexagon area, holes and pieces found; 1-pitch simplification cuts vertices and keeps >= 90 % "
          "of centres; sections on offset lattices fitted one by one; CLI writes exact + simplified GeoJSON")


if __name__ == "__main__":
    main()
