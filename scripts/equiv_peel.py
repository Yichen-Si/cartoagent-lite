#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 with cartoagent_lite/peel.py (port of earlier analysis code by the same author (not distributed)).
#   Runs on the cluster where the inputs are (they live on scratch); compares DECOMPRESSED content (npz arrays, TSV bytes), never .gz bytes.
"""Needs the original scripts (not distributed); kept as the record of how each port was checked.
Equivalence harness: the ported cartoagent_lite.peel against the original scripts (not distributed) on the same real inputs.

  run      peel_loop.run (A9 flags) and cartoagent_lite.peel.run on one section, the residue fits REUSED from a frozen draw's r<k>/
           directories (punkst refits are not deterministic under threads), then every output compared: original vs port, and
           both vs the frozen draw when --ref is given. Also: record classes (halving_dropmap.class_rows vs record_classes),
           the area floor vs the original's hexagon count, and n_sections = 1 under sections="auto".
             DS=pup python3 scripts/equiv_peel.py run --orig <originals>/peel_loop.py --ds pup --pitch-um 18 --units-per-um 1 \\
                 --fits <scratch>/peel/a9 --ref <scratch>/peel/a9 --out <scratch>/equiv_peel_pup
  compare  the draw of record and the draw-dependent beds against the frozen beds_of_record_<ds>_<tag>.tsv (all columns; top_genes
           after dropping the --hide genes, compare_draws' display filter) and, with --orig, ret_split / partners against the
           original functions on the same arrays.
             python3 scripts/equiv_peel.py compare --draws peel/a9 peel/a9rep --name vhd --ref-tsv peel/beds_of_record_vhd_a9rep.tsv \\
                 [--orig <originals>/compare_draws.py] [--hide Gm42418,Cmss1,AY036118]
  coarse   cartoagent_lite.thin_tier.peel_coarse (the coarse stage's adapter) against the thin_embryo.sbatch PEEL block, executed from the
           sbatch heredoc itself (DATASET / PEEL env as for the thin-tier run of record): coarse_dom, coarse_lab and the hexagon
           beds must be equal.
             DATASET=vhd PEEL=a9rep python3 scripts/equiv_peel.py coarse --thin-embryo <originals>/thin_embryo.sbatch
"""
import argparse
import functools
import importlib.util
import io
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite import peel as P, profiles  # noqa: E402


def load_module(path, name):
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def same_outputs(a, b, name, label):
    """peel_<name>_{beds,rounds,record}.tsv bytes and rows.npz arrays (values + dtypes) equal; returns the failures."""
    bad = []
    for f in (f"peel_{name}_beds.tsv", f"peel_{name}_rounds.tsv", f"peel_{name}_record.tsv"):
        fa, fb = f"{a}/{f}", f"{b}/{f}"
        if not (os.path.exists(fa) and os.path.exists(fb)) or open(fa, "rb").read() != open(fb, "rb").read():
            bad.append(f)
    za, zb = np.load(f"{a}/peel_{name}_rows.npz"), np.load(f"{b}/peel_{name}_rows.npz")
    if sorted(za.files) != sorted(zb.files):
        bad.append(f"rows.npz keys {sorted(za.files)} vs {sorted(zb.files)}")
    else:
        bad += [f"rows.npz:{k}" for k in za.files if not (np.array_equal(za[k], zb[k]) and za[k].dtype == zb[k].dtype)]
    print(f"{label}: {'IDENTICAL' if not bad else 'DIFFER ' + ', '.join(bad)}", flush=True)
    return bad


def link_fits(src, dst):
    """Symlink every r<k>/s<s>.results.tsv of a frozen draw into dst so that punkst_fit reuses it."""
    n = 0
    for r in sorted(d for d in os.listdir(src) if re.fullmatch(r"r\d+", d)):
        os.makedirs(f"{dst}/{r}", exist_ok=True)
        for s in (1, 2, 3):
            f = f"{src}/{r}/s{s}.results.tsv"
            if os.path.exists(f) and not os.path.exists(f"{dst}/{r}/s{s}.results.tsv"):
                os.symlink(f, f"{dst}/{r}/s{s}.results.tsv"); n += 1
    return n


def cmd_run(a):
    os.environ.setdefault("DS", a.ds)
    assert os.environ["DS"] == a.ds, "DS must name the section (halving_readout reads it at import)"
    prm = P.peel_params(a.profile)                   # refuse a missing value before the original runs
    P.kit_params(prm)
    fs = P.fit_settings(prm)
    min_area = prm["floor_um2"] if a.min_area_um2 is None else a.min_area_um2
    PL = load_module(a.orig, "peel_loop")
    cfg = dict(PL.CFG[a.ds])
    bad = []
    floor = P.floor_hexagons(min_area, a.pitch_um)
    pitch = a.pitch_um * a.units_per_um
    print(f"floor: port {floor} vs original {cfg['floor']}; pitch: port {pitch} vs original {cfg['pitch']}")
    if floor != cfg["floor"] or pitch != cfg["pitch"]:
        bad.append("floor/pitch")
    master = PL.pass_master(cfg["hex"]); N = len(master[0])
    rec_o = PL.record_classes(a.ds, cfg, N, *master[:3])
    rec_p = P.record_classes(cfg["record"] or "kit", *master[:3], kit_dir=cfg["kit"])
    ok = np.array_equal(rec_o, rec_p)
    print(f"record classes: {'IDENTICAL' if ok else 'DIFFER'} ({(rec_p >= 0).sum():,} classed rows)")
    bad += [] if ok else ["record classes"]
    sec = P.section_ids("auto", master[1], master[2], a.pitch_um, a.units_per_um, profile=prm)
    print(f"sections auto: {sec.max() + 1}")
    bad += [] if sec.max() == 0 else ["n_sections != 1"]
    kit_cut = float(P.read_kit(cfg["kit"])["cut"])
    out_p = f"{a.out}/port"; os.makedirs(out_p, exist_ok=True)
    print(f"linked fits: port {link_fits(a.fits, out_p)}", flush=True)
    P.run(cfg["hex"], cfg["meta"], cfg["feat"], cfg["seeds"], kit_cut, rec_p, out_p,
          functools.partial(P.punkst_fit, punkst=PL.PUNKST, threads=PL.THREADS, settings=fs), pitch_um=a.pitch_um,
          units_per_um=a.units_per_um, min_area_um2=min_area, name=a.ds, master=master, dataset_profile=prm)
    if not a.skip_orig:
        out_o = f"{a.out}/orig"; os.makedirs(f"{out_o}/a9", exist_ok=True)
        print(f"linked fits: original {link_fits(a.fits, out_o + '/a9')}", flush=True)
        PL.run(a.ds, dict(cfg, out=out_o), PL.punkst_fit, bar=0.70, maxr=12, tag="a9", record_cls=rec_o, master=master, empty=3,
               gate=True, kfix=24, rim=True, merge=True, classveto=True)
        bad += same_outputs(f"{out_o}/a9", out_p, a.ds, "original vs port")
    if a.ref:
        bad += same_outputs(a.ref, out_p, a.ds, "frozen draw vs port")
    print("EQUIV_PEEL_RUN " + ("PASS" if not bad else "FAIL"))
    return not bad


def cmd_compare(a):
    hide = set(a.hide.split(",")) if a.hide else set()
    rec, rows, summ = P.draw_of_record(*a.draws, a.name, bar=a.bar, dataset_profile=a.profile)
    print(summ)
    buf = io.StringIO()
    for t in rows:
        toks = [x for x in t[6].split(";") if x.split(":")[0] not in hide]
        t = t[:6] + ((";".join(toks) if toks else t[6]),)
        buf.write("\t".join(str(v) if not isinstance(v, float) else f"{v:.4f}" for v in t) + "\n")
    ref = open(a.ref_tsv).read().split("\n", 1)[1]
    ok = buf.getvalue() == ref
    print(f"beds of record vs {a.ref_tsv}: {'IDENTICAL' if ok else 'DIFFER'} ({len(rows)} beds; record = {summ['record']})")
    if a.orig:
        CD = load_module(a.orig, "compare_draws")
        zA, _, rA = P.load_draw(a.draws[0], a.name); zB, _, rB = P.load_draw(a.draws[1], a.name)
        it, bA, bB = zA["intissue"], zA["bed"].astype(int), zB["bed"].astype(int)
        for f in ("ret_split", "partners"):
            for X, rX, Y, rY in ((bA, rA, bB, rB), (bB, rB, bA, rA)):
                o, p = getattr(CD, f)(X, rX, Y, rY, it), getattr(P, f)(X, rX, Y, rY, it)
                same = o == p
                print(f"{f}: {'IDENTICAL' if same else 'DIFFER'}")
                ok &= same
    print("EQUIV_PEEL_COMPARE " + ("PASS" if ok else "FAIL"))
    return ok


def cmd_coarse(a):
    from cartoagent_lite.thin_tier import thin_params
    tprm = thin_params(a.profile, "peel")            # peel_map_min / peel_link: refuse before the original runs
    src = open(a.thin_embryo).read()
    body = src.split("<<'PYEOF'\n", 1)[1].split("\nPYEOF", 1)[0]
    lines = body.split("\n")
    i_if = next(i for i, l in enumerate(lines) if l.startswith("if PEEL:"))
    i_else = next(i for i in range(i_if + 1, len(lines)) if lines[i].startswith("else:"))
    assert os.environ.get("PEEL"), "set PEEL=<draw tag of record> (and DATASET) as for the thin-tier run"
    ns = {"__name__": "thin_embryo"}
    import cartoagent_lite.thin_tier as tt
    for n, v in tt.legacy_constants(a.profile).items(): setattr(tt, n, v)   # the original reads tt.C1_ABS ...; moved to the profile
    exec(compile("\n".join(lines[:i_else]), a.thin_embryo, "exec"), ns)      # the original, up to the end of its PEEL block
    from cartoagent_lite.thin_tier import peel_coarse
    pdir = f"{ns['CFG']['root']}/peel/{ns['PEEL']}"
    ok = True
    cd, cl, hb = peel_coarse(ns["xy"], ns["lab0"], ns["pitch0"], ns["floor"], f"{pdir}/peel_{ns['DS']}_rows.npz",
                             f"{pdir}/peel_{ns['DS']}_beds.tsv", profile=tprm)
    for k, v in (("coarse_dom", cd), ("coarse_lab", cl), ("hb", hb)):
        same = np.array_equal(v, ns[k])
        print(f"{k}: {'IDENTICAL' if same else 'DIFFER'}")
        ok &= same
    print("EQUIV_PEEL_COARSE " + ("PASS" if ok else "FAIL"))
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--orig", required=True, help="<originals>/peel_loop.py, one of the original scripts (not distributed)")
    r.add_argument("--ds", required=True, choices=("pup", "vhd", "e185"), help="the original's CFG key")
    r.add_argument("--pitch-um", type=float, required=True); r.add_argument("--units-per-um", type=float, required=True)
    r.add_argument("--min-area-um2", type=float, default=None, help="default: the profile's peel.floor_hex18 at 18 um")
    r.add_argument("--fits", required=True, help="frozen draw directory holding r<k>/s<s>.results.tsv (reused, not refitted)")
    r.add_argument("--ref", help="frozen draw directory holding peel_<ds>_* (the outputs of record)")
    r.add_argument("--out", required=True); r.add_argument("--skip-orig", action="store_true")
    c = sub.add_parser("compare")
    c.add_argument("--draws", nargs=2, required=True); c.add_argument("--name", required=True)
    c.add_argument("--ref-tsv", required=True); c.add_argument("--orig"); c.add_argument("--hide", default="")
    c.add_argument("--bar", type=float, default=None, help="default: the profile's peel.bar")
    k = sub.add_parser("coarse")
    k.add_argument("--thin-embryo", required=True)
    for s in (r, c, k):            # the originals ran the pup's frozen A9 values on every dataset: --profile pup_xenium5k replays them
        profiles.add_cli_arg(s)
    a = ap.parse_args()
    sys.exit(0 if {"run": cmd_run, "compare": cmd_compare, "coarse": cmd_coarse}[a.cmd](a) else 1)


if __name__ == "__main__":
    main()
