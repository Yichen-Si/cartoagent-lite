#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 (identity gate for cartoagent_lite.punkst_io, ported from earlier analysis code by the same author (not distributed)).
#   Runs where the real inputs live (the cluster); not part of CI.
"""Needs the original scripts (not distributed); kept as the record of how each port was checked.
Equivalence gate: each cartoagent_lite.punkst_io reader / join against the original code on the same real files.

The originals live inside sbatch heredocs, so this script cuts each original block out of the original file by its first and
last line (anchors, not line numbers), executes it as written, and compares with the port:
  read_results   thin_embryo.sbatch  "with open(RES) as fh:" .. "factor_ids = np.array(..."      (--results)
  read_beta      thin_embryo.sbatch  "with open(MOD) as fh:" .. "B = np.array(..."               (--model)
  kit_key_join   thin_embryo.sbatch  "key = {(round(..." .. "coarse0 = np.array(..."             (--results, --kit-map)
  kdtree_join    presence_census.sbatch "dd, ii = cKDTree(..." .. "rowbed = np.full(..."         (--hex, --peel-rows, --tol)
  read_labels    peel_loop.read_labels and domain_kit.sbatch's read_results                        (--labels, --k)
  read_hex_index peel_loop.pass_master                                                              (--hex)
  to_master      halving_readout.to_master: results rows onto hex rows                              (--results, --hex)
  co_ordered     the census semantics: every results row is yielded, in order, on its hex row; the rest are None; token
                 sum vs --section-total when given                                                  (--results, --hex)
Every option except --remote is optional; a check runs when its inputs are given.

Usage (a compute node of the cluster where the inputs are):
  python3 scripts/equiv_punkst_io.py --remote <originals> \\
      --results .../whole_s1.results.tsv --model .../whole_s1.model.tsv --hex .../hex_d12.txt --kit-map .../domain_map.npz \\
      --peel-rows .../peel/a9rep/peel_vhd_rows.npz --tol 3.0 --labels .../k24_s1/k24.results.tsv --section-total 738867562
Exit 0 and EQUIV_PUNKST_IO PASS when every check run is identical.
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402

from cartoagent_lite import punkst_io as pio  # noqa: E402


def block(path, first, last):
    """The original lines from the FIRST one starting with `first` through the next one starting with `last`, dedented."""
    lines = open(path).read().split("\n")
    i = [n for n, l in enumerate(lines) if l.lstrip().startswith(first)]
    assert i, f"{path}: anchor {first!r} not found"
    j = next(n for n in range(i[0], len(lines)) if lines[n].lstrip().startswith(last))
    ind = len(lines[i[0]]) - len(lines[i[0]].lstrip())
    return "\n".join(l[ind:] for l in lines[i[0]:j + 1])


def run(code, **ns):
    ns.update(np=np, csv=csv, log=lambda *a: None)
    exec(code, ns)
    return ns


def same(name, a, b, fails):
    ok = (a.dtype == b.dtype and np.array_equal(a, b)) if isinstance(a, np.ndarray) else a == b
    print(f"{'ok  ' if ok else 'FAIL'} {name}")
    if not ok:
        fails.append(name)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--remote", required=True, help="folder holding the original scripts (not distributed)")
    ap.add_argument("--results", help="a K=192 results.tsv (the thin-tier fine model)")
    ap.add_argument("--model", help="its model.tsv")
    ap.add_argument("--hex", help="the punkst hex file the results were fitted on")
    ap.add_argument("--kit-map", help="a domain kit's domain_map.npz")
    ap.add_argument("--peel-rows", help="a peel_<ds>_rows.npz")
    ap.add_argument("--tol", type=float, help="k-d tree join tolerance in raw units (census: its pitch / 4)")
    ap.add_argument("--labels", help="a K-topic domain-model results.tsv")
    ap.add_argument("--k", type=int, default=24)
    ap.add_argument("--section-total", type=int, help="expected molecules in the hex file")
    a = ap.parse_args()
    te, pc, dk = (f"{a.remote}/{f}" for f in ("thin_embryo.sbatch", "presence_census.sbatch", "domain_kit.sbatch"))
    sys.path.insert(0, a.remote)
    fails = []
    if a.results:
        ns = run(block(te, "with open(RES) as fh:", "factor_ids = np.array("), RES=a.results)
        xy, P, fid = pio.read_results(a.results)
        same("read_results xy", ns["xy0"], xy, fails); same("read_results P", ns["P0"], P, fails)
        same("read_results factor_ids", ns["factor_ids"], fid, fails)
        if a.model:
            ns2 = run(block(te, "with open(MOD) as fh:", "B = np.array("), MOD=a.model, K=P.shape[1])
            same("read_beta", ns2["B"], pio.read_beta(a.model, P.shape[1])[1], fails)
        if a.kit_map:
            z = np.load(a.kit_map)
            ns3 = run(block(te, "key = {(round(", "coarse0 = np.array("), kx=z["x"].astype(float), ky=z["y"].astype(float),
                      kdom=z["dom"].astype(int), xy0=xy)
            same("kit_key_join", ns3["coarse0"], pio.kit_key_join(xy, z["x"].astype(float), z["y"].astype(float),
                                                                 z["dom"].astype(int)), fails)
    if a.hex:
        import peel_loop
        ks, hx, hy, tot = pio.read_hex_index(a.hex)
        oks, ox, oy, otot = peel_loop.pass_master(a.hex)
        same("read_hex_index keys", oks, ks, fails)
        for n_, o_, p_ in (("x", ox, hx), ("y", oy, hy), ("molecules", otot, tot)):
            same(f"read_hex_index {n_}", o_, p_, fails)
        if a.peel_rows and a.tol:
            from scipy.spatial import cKDTree
            pz = np.load(a.peel_rows)
            ns4 = run(block(pc, "dd, ii = cKDTree(", "rowbed = np.full("), cKDTree=cKDTree, HX=hx, HY=hy, n0=len(hx),
                      pz=pz, CFG=dict(pitch=4 * a.tol), pbed=pz["bed"].astype(np.int64))
            ii, ok, dd = pio.kdtree_join(hx, hy, pz["x"], pz["y"], a.tol)
            same("kdtree_join ii", ns4["ii"], ii, fails); same("kdtree_join ok", ns4["ok"], ok, fails)
        if a.results:
            import halving_readout as R
            rx, ry = xy[:, 0], xy[:, 1]
            same("to_master", R.to_master(None, rx, ry, ks, hx, hy), pio.to_master(None, rx, ry, ks, hx, hy), fails)
            with open(a.results) as fh:
                fh.readline()
                want = [l.rstrip("\n").split("\t")[3:] for l in fh]
            got, none, mol = [], 0, 0
            for i, tk, th in pio.co_ordered(a.hex, a.results):
                mol += int(tk[:, 1].sum())
                if th is None:
                    none += 1
                else:
                    got.append(th)
            same("co_ordered results rows in order", got == want, True, fails)
            same("co_ordered dropped rows", none, len(ks) - len(want), fails)
            same("co_ordered molecules == hex col 4 total", mol, int(tot.sum()), fails)
            if a.section_total:
                same("co_ordered molecules == --section-total", mol, a.section_total, fails)
    if a.labels:
        import peel_loop
        ns5 = run(block(dk, "def read_results(path, box=None):", "return (np.asarray(xs)"), KDOM=a.k)
        ks_, x_, y_, lab_ = pio.read_labels(a.labels, a.k)
        ox_, oy_, olab_ = ns5["read_results"](a.labels)
        same("read_labels vs domain_kit x", ox_, x_, fails); same("read_labels vs domain_kit lab", olab_, lab_, fails)
        pk, px, py, plab = peel_loop.read_labels(a.labels, a.k)
        same("read_labels vs peel_loop keys", pk, ks_, fails); same("read_labels vs peel_loop lab", plab, lab_, fails)
        same("read_labels vs peel_loop y", py, y_, fails)
    print("EQUIV_PUNKST_IO " + ("FAIL " + ", ".join(fails) if fails else "PASS"))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
