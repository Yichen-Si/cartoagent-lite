#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 (identity gate for the cartoagent_lite.kit port of earlier analysis code by the same author (not distributed)).
#   Runs where the real inputs live (the cluster); not part of CI.
"""Needs the original scripts (not distributed); kept as the record of how each port was checked.
Equivalence gate: the original domain_kit.sbatch heredoc and cartoagent_lite.kit.build on the same inputs must write the same kit.

The original runs unmodified except for its output directory (one line, `os.makedirs(CFG["out"] ...)`, is prefixed with an
override from $EQUIV_OUT), so it reads the inputs its own CFG block names for --dataset; pass the port the SAME files.
Compared: kit_report.txt and classes.tsv (text), domain_map.npz (every array, dtype and values; .npz bytes differ by zip
timestamps). The original never wrote prof_genes_x_domains.tsv.gz (domain_prof.sbatch did, in a second pass); with
--record-kit the port's profile file is compared with the record's (counts and DOM columns; gene names reported), and the
port's kit with the record's. With --dropmap (halving_dropmap.py of the same checkout) and an embryo dataset, the port's
record_cls is compared with the original class_rows on the record kit (the pup's record classes are LOTO masks, not kit
classes, so the pup has no such comparison).

Usage (a compute node of the cluster where the inputs are, never a login node):
  python3 scripts/equiv_kit.py --original <originals>/domain_kit.sbatch \\
      --dataset vhd --work $S/equiv_kit_vhd --hex .../hex_d12.txt --features .../hex_d12.feature.stats.tsv \\
      --results .../k24_s1/k24.results.tsv .../k24_s2/k24.results.tsv .../k24_s3/k24.results.tsv \\
      --pitch-um 12 --units-per-um 1 --profile pup_xenium5k [--record-kit $S/vhd_embryo/domain_kit] \\
      [--dropmap <originals>/halving_dropmap.py]
  (--profile pup_xenium5k: the original heredoc ran the pup's frozen kit values on every dataset, so that is the identity replay)
Exit 0 and EQUIV_KIT PASS when everything compared is identical.
"""
import argparse
import gzip
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402

from cartoagent_lite import kit, profiles  # noqa: E402

ANCHOR = 'os.makedirs(CFG["out"], exist_ok=True)'


def heredoc(path):
    s = open(path).read()
    body = s.split("<<'PYEOF'\n", 1)[1].rsplit("\nPYEOF", 1)[0]
    assert body.count(ANCHOR) == 1, f"{path}: output anchor not found exactly once"
    return body.replace(ANCHOR, 'CFG["out"] = os.environ["EQUIV_OUT"]; ' + ANCHOR)


def text(p):
    with (gzip.open if p.endswith(".gz") else open)(p, "rt") as fh:
        return fh.read()


def compare_kits(a, b, label, fails):
    for f in ("kit_report.txt", "classes.tsv"):
        pa, pb = f"{a}/{f}", f"{b}/{f}"
        if os.path.exists(pa) != os.path.exists(pb):
            fails.append(f"{label}: {f} present in one kit only")
        elif os.path.exists(pa) and text(pa) != text(pb):
            fails.append(f"{label}: {f} differs")
    za, zb = np.load(f"{a}/domain_map.npz"), np.load(f"{b}/domain_map.npz")
    if sorted(za.files) != sorted(zb.files):
        fails.append(f"{label}: domain_map arrays {sorted(za.files)} vs {sorted(zb.files)}")
    for k in set(za.files) & set(zb.files):
        if za[k].dtype != zb[k].dtype or not np.array_equal(za[k], zb[k]):
            fails.append(f"{label}: domain_map[{k}] differs ({za[k].dtype} vs {zb[k].dtype})")


def units_per_um(a):
    """The port's coordinate units: --units-per-um, else the profile's thin_tier.units_per_um (profiles.units_per_um)."""
    return profiles.units_per_um(a.units_per_um, a.profile)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--original", required=True)
    ap.add_argument("--dataset", required=True, help="the original's CFG key (pup | vhd | e185)")
    ap.add_argument("--work", required=True)
    ap.add_argument("--python", default=sys.executable, help="interpreter for the original (its env: numpy, scipy)")
    ap.add_argument("--hex", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--results", required=True, nargs="+")
    ap.add_argument("--pitch-um", required=True, type=float)
    ap.add_argument("--units-per-um", type=float, default=None,
                    help="raw coordinate units per micrometre (default: the profile's thin_tier.units_per_um)")
    ap.add_argument("--record-kit", help="the kit of record (domain_kit dir) to compare with as well")
    ap.add_argument("--dropmap", help="the original halving_dropmap.py (embryo record classes)")
    profiles.add_cli_arg(ap)        # the port's kit values: the original heredoc ran the pup's frozen values on every dataset,
    a = ap.parse_args(argv)         # so the identity replay is --profile pup_xenium5k (no profile: the port refuses)
    kit.kit_params(a.profile)       # refuse before the original runs
    a.units_per_um = units_per_um(a)  # flag, else the profile's thin_tier.units_per_um (no 1.0 default), before the original
    orig, port = f"{a.work}/original", f"{a.work}/port"
    os.makedirs(orig, exist_ok=True)
    script = f"{a.work}/domain_kit_original.py"
    open(script, "w").write(heredoc(a.original))
    env = dict(os.environ, DATASET=a.dataset, EQUIV_OUT=orig)
    env.pop("CROP", None)
    print(f"running the original ({a.original}) -> {orig}", flush=True)
    subprocess.run([a.python, script], env=env, check=True)
    print(f"running the port -> {port}", flush=True)
    kit.build(a.hex, a.features, a.results, a.pitch_um, port, a.dataset, a.units_per_um,
              log=lambda m: print(f"  port: {m}", flush=True), dataset_profile=a.profile)
    fails = []
    compare_kits(orig, port, "original vs port", fails)
    if a.record_kit:
        compare_kits(a.record_kit, port, "record vs port", fails)
        rp = f"{a.record_kit}/prof_genes_x_domains.tsv.gz"
        if os.path.exists(rp):
            ids_r, prof_r = kit.read_profiles(rp)
            ids_p, prof_p = kit.read_profiles(f"{port}/prof_genes_x_domains.tsv.gz")
            if ids_r != ids_p or not np.array_equal(prof_r, prof_p):
                fails.append("record vs port: prof_genes_x_domains counts differ")
            gr = [l.split("\t", 1)[0] for l in text(rp).splitlines()[1:]]
            gp = [l.split("\t", 1)[0] for l in text(f"{port}/prof_genes_x_domains.tsv.gz").splitlines()[1:]]
            print(f"profile gene names identical: {gr == gp} (record: hex .json dictionary; port: --features)")
        if a.dropmap and a.dataset != "pup":
            sys.path.insert(0, os.path.dirname(os.path.abspath(a.dropmap)))
            os.environ["DS"] = a.dataset
            import halving_dropmap as HD
            z = np.load(f"{a.record_kit}/domain_map.npz")
            n = len(z["dom"])
            if os.path.dirname(HD.R.NPZ) != os.path.abspath(a.record_kit):
                print(f"note: class_rows reads {os.path.dirname(HD.R.NPZ)} (its DS global), not --record-kit")
            want = HD.class_rows(a.dataset, z, n, np.arange(n))
            got = kit.record_cls(a.record_kit, z["dom"], n, np.arange(n))
            if not np.array_equal(want, got):
                fails.append(f"record_cls vs class_rows: {int((want != got).sum())} rows differ")
            else:
                print(f"record_cls == class_rows on {n:,} rows")
    for f in fails:
        print("FAIL", f)
    print("EQUIV_KIT " + ("FAIL" if fails else "PASS"))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
