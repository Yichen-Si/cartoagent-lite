"""Multi-section experiment switches of the thin tier (defaults off = the registered tier).
One small section (42 x 42 hexagons at 18 um, ~0.5 mm^2, far under the pup's tissue) under one coarse domain of program 0:
an 8-hexagon disc of program 6 (a notochord-sized body) and a 15 x 15 block (225 >= the floor of 200) of program 5.
- section_relative_min: the unit minimum drops to the pup's fragment minimum as an area (3 hexagons here), so the disc is a unit.
- embedded: a body at/above the floor inside OTHER programs' coarse domains passes C3 as kind 'embedded'."""
import contextlib
import csv
import functools
import io
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite import thin_tier  # noqa: E402

# written for the pup's registered constants and experiment knobs: every run names the pup profile (generalizable-gates sweep)
PUP = "pup_xenium5k"
run_arrays = functools.partial(thin_tier.run_arrays, profile=PUP)
read_model_cos = functools.partial(thin_tier.read_model_cos, profile=PUP)


def units(d):
    with open(os.path.join(d, "thin_units.tsv")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    n = 42; xy = np.array([(i + 0.5 * (j % 2), j * np.sqrt(3) / 2) for j in range(n) for i in range(n)]) * 18.0; N = len(xy)
    jj = np.rint(xy[:, 1] / (18 * np.sqrt(3) / 2)).astype(int); ii = np.rint(xy[:, 0] / 18 - 0.5 * (jj % 2)).astype(int)
    F = F_ = 8; cos = np.eye(F); dom = np.zeros(N, int); cl = np.array([0])
    P = np.full((N, F), 0.01, np.float32); P[:, 0] = 0.93
    c = np.array([10 * 18.0, 10 * 18.0 * np.sqrt(3) / 2]); disc = np.argsort(((xy - c) ** 2).sum(1))[:8]
    P[disc] = 0.01; P[disc, 6] = 0.6; P[disc, 0] = 0.34
    blk = (ii >= 22) & (ii < 37) & (jj >= 20) & (jj < 35); assert blk.sum() == 225
    P[blk, 5] = 0.4; P[blk, 0] = 0.54
    P /= P.sum(1, keepdims=True)
    args = (xy, P, np.arange(F), P.argmax(1), dom, cl, cos, 200)
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        s0 = run_arrays(*args, f"{tmp}/d", mode="soft")
        s1 = run_arrays(*args, f"{tmp}/m", mode="soft", section_relative_min=True)
        s2 = run_arrays(*args, f"{tmp}/e", mode="soft", embedded=True)
        u0, u1, u2 = units(f"{tmp}/d"), units(f"{tmp}/m"), units(f"{tmp}/e")
    prog = lambda us: sorted((int(u["program"]), u["kind"]) for u in us)
    assert s0["min_size"] == 20 and s1["min_size"] == 3, (s0["min_size"], s1["min_size"])
    assert prog(u0) == [], prog(u0)                                   # registered tier: disc under the minimum, block fails C3
    assert (6, "thin") in prog(u1) and all(p != 5 for p, _ in prog(u1)), prog(u1)
    assert (5, "embedded") in prog(u2) and all(p != 6 for p, _ in prog(u2)), prog(u2)
    # c4 specific cosine: four programs share an abundant 100-gene block, each owns a 10-gene block; programs 0 and 1 also share
    # a 5-gene specific block. Full-profile cosine calls every pair alike; the specific cosine separates 0 / 2 and keeps 0 / 1 close.
    G, F = 145, 4; B = np.full((G, F), 1e-4); B[:100] = 1.0
    for k in range(F): B[100 + 10 * k:110 + 10 * k, k] = 0.3
    B[140:145, 0] = B[140:145, 1] = 0.3
    with tempfile.TemporaryDirectory() as tmp:
        mp = os.path.join(tmp, "model.tsv")
        with open(mp, "w") as fh:
            fh.write("Feature\t" + "\t".join(map(str, range(F))) + "\n")
            for i in range(G): fh.write(f"g{i}\t" + "\t".join(f"{v:.6g}" for v in B[i]) + "\n")
        full, spec = read_model_cos(mp, F), read_model_cos(mp, F, specific_rank=15)
    assert full[0, 2] > 0.95 and spec[0, 2] < 0.05, (full[0, 2], spec[0, 2])
    assert spec[0, 1] > spec[0, 2] + 0.3, (spec[0, 1], spec[0, 2])
    # identical programs have no distinguishing gene: the specific cosine falls back to the whole profile (1.0), never 0 = a C4 pass
    with tempfile.TemporaryDirectory() as tmp:
        mp = os.path.join(tmp, "model.tsv")
        with open(mp, "w") as fh:
            fh.write("Feature\t0\t1\t2\n")
            for i in range(50): fh.write(f"g{i}\t" + "\t".join([f"{1.0 + i % 7:.3f}"] * 3) + "\n")
        same = read_model_cos(mp, 3, specific_rank=15)
    assert np.allclose(same, 1.0), same
    # V1 is rotation-invariant: the same lattice rotated 30 degrees and shifted still gives the 3-hexagon minimum
    th = np.deg2rad(30.0); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    xyr = xy @ R.T + np.array([1234.5, -987.25])
    # V2 needs a LABELLED host: the same block inside an unlabelled coarse domain (-1) is not 'embedded'
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        s3 = run_arrays(xyr, *args[1:], f"{tmp}/r", mode="soft", section_relative_min=True)
        run_arrays(*args[:5], np.array([-1]), *args[6:], f"{tmp}/u", mode="soft", embedded=True)
        u4 = units(f"{tmp}/u")
    assert s3["min_size"] == 3, s3["min_size"]
    # c4_coloc_bar: with every beta cosine 1 the minimum-sized disc (program 6, inside program 0's domain) fails beta-cosine C4,
    # but its posterior does not co-mix with program 0's (it displaces it), so the co-location C4 passes it
    ones = np.ones((F_, F_))
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        sb = run_arrays(*args[:6], ones, 200, f"{tmp}/b", mode="soft", section_relative_min=True)
        sc = run_arrays(*args[:6], ones, 200, f"{tmp}/c", mode="soft", section_relative_min=True, c4_coloc_bar=0.3)
        run_arrays(*args[:6], ones, 200, f"{tmp}/n", mode="soft", section_relative_min=True, c4_coloc_bar=-1.0)   # every pair co-mixed
        ub, uc, un = units(f"{tmp}/b"), units(f"{tmp}/c"), units(f"{tmp}/n")
    assert all(int(u["program"]) != 6 for u in ub), prog(ub)
    assert all(int(u["program"]) != 6 for u in un), prog(un)        # the bar is applied, not the beta-cosine 0.6
    assert (6, "thin") in prog(uc) and sc["c4"] == "co-location >= 0.3" and sb["c4"] == "beta cosine", (prog(uc), sc["c4"])
    assert all(u["kind"] != "embedded" for u in u4), prog(u4)
    print("test_thin_multisection: ok")


if __name__ == "__main__":
    main()
