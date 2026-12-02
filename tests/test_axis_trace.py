#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (axis_trace.py). Transform: author. Offline: made-up points.
#   The long tests of the tracing are in tests/test_axis_options.py; seqscope/cartoagent (tests/test_axis_options.py)
#   runs its own on this file.
"""cartoagent_lite.axis_trace: the options of two separate pieces, the pick and the line through them, the figures,
the pick script and its stops.

  - options: two pieces give one chain each at a short link, one chain at a long link; a piece below the floor none
  - axis_linestring: the first chain turned towards the second, the gap bridged, --reverse
  - the pick script on a saved options run: the LineString, its length, a figure; the stops

Run: python3 tests/test_axis_trace.py   (needs numpy, pandas, matplotlib and scipy; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas", "matplotlib", "scipy")):
    print("SKIP tests/test_axis_trace.py (numpy, pandas, matplotlib or scipy not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402

from cartoagent_lite import axis_trace as AT  # noqa: E402

TMP = tempfile.mkdtemp(prefix="axis-trace-test-")


def points():
    """Two straight pieces of points 10 µm apart (0..400 and 500..800 along x, y = 0) and a small blob far away."""
    a = np.c_[np.arange(0, 401, 10.0), np.zeros(41)]
    b = np.c_[np.arange(500, 801, 10.0), np.zeros(31)]
    c = np.c_[[2000, 2010, 2000], [0, 0, 10.0]]
    return np.vstack([a, b, c])


def check_options():
    xy = points()
    sec = np.zeros(len(xy), int)
    gates = []
    rows, by = AT.options(xy, sec, [30, 150], 10, log=gates.append)
    short = [r for r in rows if r["link_um"] == 30]
    assert [r["length_um"] for r in short] == [400, 300], short
    long_ = [r for r in rows if r["link_um"] == 150]
    assert len(long_) == 1 and long_[0]["n_points"] == 72, long_
    assert len(gates) == 2 and "dropped 1 of 3 pieces" in gates[0], gates
    png = AT.options_figure(xy, xy, sec, [30, 150], by, os.path.join(TMP, "o.png"))
    assert os.path.getsize(png) > 1000
    try:
        AT.options(xy, sec, [30], None)
        raise AssertionError("no floor must stop")
    except AT.AxisTraceError as e:
        assert "--min-points" in str(e)
    return xy, sec


def check_line(xy, sec):
    s_, sel = AT.pick(xy, sec, 30, [2, 1], min_points=10)
    coords, gaps = AT.axis_linestring(sel)
    assert np.allclose(coords[0], [800, 0]) and np.allclose(coords[-1], [0, 0]), coords[[0, -1]]
    assert np.allclose(gaps, [100]) and np.isclose(AT.arc(coords)[-1], 800)
    rev, _ = AT.axis_linestring(sel, reverse=True)
    assert np.allclose(rev[0], [0, 0])
    try:
        AT.pick(xy, sec, 30, [3], min_points=10)
        raise AssertionError("a chain number that is not there must stop")
    except AT.AxisTraceError as e:
        assert "not among 1..2" in str(e)


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = AT.main(argv)
    return code, out.getvalue(), err.getvalue()


def check_pick_script(xy, sec):
    stem = os.path.join(TMP, "run")
    np.savez_compressed(f"{stem}.options.npz", xy=xy, section=sec, bg=xy)
    with open(f"{stem}.options.json", "w") as fh:
        json.dump({"dataset": "toy", "model": "m", "factors": [1], "min_points": 10}, fh)
    out = os.path.join(TMP, "axis.geojson")
    code, so, err = run(["pick", "--options", stem, "--link", "30", "--chains", "1,2", "--out", out])
    assert code == 0, err
    feat = json.load(open(out))
    assert feat["geometry"]["type"] == "LineString" and feat["properties"]["length_um"] == 800.0
    assert feat["properties"]["bridged_gaps_um"] == [100.0] and os.path.exists(os.path.join(TMP, "axis.png"))
    code, so, err = run(["pick", "--options", os.path.join(TMP, "none"), "--link", "30", "--chains", "1", "--out", out])
    assert code == 2 and "run axis_trace.py options first" in err, err
    code, so, err = run(["pick", "--options", stem, "--link", "30", "--chains", "x", "--out", out])
    assert code == 2 and "--chains needs whole numbers" in err, err


def main():
    try:
        xy, sec = check_options()
        print("  ok: options")
        check_line(xy, sec)
        print("  ok: line")
        check_pick_script(xy, sec)
        print("  ok: pick script")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_axis_trace.py (3 checks)")


if __name__ == "__main__":
    main()
