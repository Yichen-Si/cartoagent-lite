#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file), 2026-10-06. Equivalence harness for the results-table entry of cartoagent_lite.thin_tier
#   (results_inputs + run_results), ported from the thin-tier driver of earlier analysis code by the same author (not distributed).
#   Meant for the cluster, on the real inputs; it runs both and compares their output files.
"""Needs the original scripts (not distributed); kept as the record of how each port was checked.
Run the ORIGINAL thin-tier driver (the python heredoc inside thin_embryo.sbatch) and the cartoagent-lite port on the same inputs, and assert
that every file the original writes is reproduced (gz compared decompressed; summary.json compared as JSON without cartoagent_lite and
fine_results, which name a commit and a path). The original is run against THIS checkout's cartoagent_lite (its sys.path line is redirected), so
that comparison isolates the DRIVER port only: a change to run_arrays / score / soft_candidates moves both sides alike. --ref <frozen
output dir> (the run of record: vhd_a21/, e185_a21/, pup_t18_a21/, or the chop / split dirs) also compares the port's files against the
outputs of record, which is the gate on the library code; pass it whenever one exists. Its output directory is redirected to <work>/orig. The port writes <work>/port, which also holds
the Amendment 23 report files (fragment_pools_extra.tsv, thin_units_extra.tsv with --hex) that the original never wrote.

The original takes its inputs from its own CFG block (DATASET, or ALT_ROOT = a directory holding fits/whole_s1/whole_s1.{results,model}.tsv,
domain_kit/ and peel/<tag>/); pass the port the same files explicitly. CHOP / SPLIT (Amendment 22 tests) are applied to the port's arrays by
chop() / split4() below, which copy the original's lines.

  python scripts/equiv_thin_tier.py --profile pup_xenium5k --original <originals>/thin_embryo.sbatch --dataset vhd --work <scratch>/equiv_vhd \\
      --results .../whole_s1.results.tsv --model .../whole_s1.model.tsv --kit .../domain_kit --lattice-um 12 \\
      [--units-per-um 1] [--peel a9rep --peel-rows .../peel_vhd_rows.npz --peel-beds .../peel_vhd_beds.tsv] [--chop 90,36 | --split 4]
      [--alt-root DIR] [--hex prep/hex_d12.txt] [--ref <scratch>/thin_tier/vhd_a21] [--skip-orig]

--profile (required by the port; generalizable-gates sweep): the dataset profile whose thin_tier values the port runs under. The runs of
record used the registered (pup) constants on every dataset, so --profile pup_xenium5k (or mosta_stereoseq, the same values) reproduces
them; --units-per-um left out = the profile's units_per_um. The ORIGINAL driver's heredoc names no profile: the harness binds --profile to
every thin_tier entry that takes one (PROFILE_SHIM, after the heredoc's sys.path line), so the original arm runs this checkout's code
under the same profile as the port; it also sets the module constants the heredoc reads (tt.C1_ABS ...) from the profile
(thin_tier.legacy_constants). Run against the real heredoc on the cluster 2026-10-28; if it fails, use --skip-orig
--ref <outputs of record>.
"""
import argparse
import gzip
import json
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import numpy as np  # noqa: E402

from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite.thin_tier import PER_HEX, read_kit_report, results_inputs, run_results, thin_params  # noqa: E402

SUMMARY_SKIP = ("cartoagent_lite", "fine_results")


def chop(d, spec, units_per_um):
    """Amendment 22 CHOP="90,36": keep squares of 90 um between 36-um glass lines (both axes), applied after the coarse map."""
    tis, gl = (float(v) * units_per_um for v in spec.split(","))
    q = (d["xy"] - d["xy"].min(0)) % (tis + gl); k = (q[:, 0] < tis) & (q[:, 1] < tis)
    for key in PER_HEX:
        if isinstance(d[key], np.ndarray): d[key] = d[key][k]
    d["coarse_lab"] = d["coarse_lab"][:int(d["coarse_dom"].max()) + 1]
    return d


def split4(d, units_per_um):
    """Amendment 22 SPLIT=4: the four quadrants (split at the median) moved 3 mm apart."""
    c = np.median(d["xy"], 0); off = 3000.0 * units_per_um
    d["xy"] = d["xy"] + np.c_[np.where(d["xy"][:, 0] > c[0], off, 0.0), np.where(d["xy"][:, 1] > c[1], off, 0.0)]
    return d


def source_string(dataset, peel, floor, amend):
    """The original driver's summary.json `source` string, VERBATIM (it says K=192 whatever the fit): this harness compares the
    port with the original byte for byte, so the text must be the original's, not a corrected one (fix round 1 item 11)."""
    return f"{dataset} lattice, coarse = " + (f"A9 peel beds ({peel})" if peel else "embryo domain kit") + \
        f" (K=24, floor {floor}), fine = K=192 seed 1; PREREGISTRATION_thin_tier {amend}"


PROFILE_SHIM = """
import functools as _ft, inspect as _insp
import cartoagent_lite.thin_tier as _tt
for _n, _f in list(vars(_tt).items()):         # equiv harness: the heredoc predates profiles; every thin_tier entry that takes
    _p = _insp.signature(_f).parameters.get("profile") if _insp.isfunction(_f) and _f.__module__ == _tt.__name__ else None
    if _p is not None and _p.kind is _p.KEYWORD_ONLY:  # keyword-only profile: bind this run's (an explicit one still wins)
        setattr(_tt, _n, _ft.partial(_f, profile={profile!r}))
for _n, _v in _tt.legacy_constants({profile!r}).items():   # and the module constants it reads (tt.C1_ABS ...), moved to the profile
    setattr(_tt, _n, _v)
"""


def original_body(sbatch, repo, out, profile=None):
    """The heredoc of thin_embryo.sbatch, importing `repo`'s cartoagent_lite and writing into `out`. profile: the declared dataset
    profile the heredoc's thin_tier calls run under (it names none; without one they refuse); the shim binds it right after the
    heredoc's sys.path line, before its imports."""
    txt = open(sbatch).read()
    m = re.search(r"<<'PYEOF'\n(.*?)\nPYEOF", txt, re.S)
    if not m: raise SystemExit(f"{sbatch}: no <<'PYEOF' heredoc")
    body = m.group(1)
    shim = PROFILE_SHIM.format(profile=profile) if profile is not None else ""
    body, n1 = re.subn(r'sys\.path\.insert\(0, "[^"]*"\)', lambda _: f"sys.path.insert(0, {repo!r})" + shim, body)
    lines = body.split("\n"); at = [i for i, l in enumerate(lines) if l.startswith("out = f\"{CFG['root']}/thin_tier\"")]
    if n1 != 1 or len(at) != 1: raise SystemExit("the original's sys.path / out lines changed: update original_body()")
    lines.insert(at[0] + 1, f"out = {out!r}; os.makedirs(out, exist_ok=True)")
    return "\n".join(lines)


def read_out(path):
    return gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()


def compare(orig, port):
    bad = []
    for f in sorted(os.listdir(orig)):
        if f.endswith("_extra.tsv"): continue        # Amendment 23 report files: written by this checkout's run_arrays, not by the original driver
        a, b = os.path.join(orig, f), os.path.join(port, f)
        if not os.path.exists(b): bad.append(f"{f}: missing from the port"); continue
        if f == "summary.json":
            sa, sb = json.load(open(a)), json.load(open(b))
            for k in sorted(set(sa) | set(sb)):
                if k not in SUMMARY_SKIP and sa.get(k) != sb.get(k): bad.append(f"summary.json[{k}]: {sa.get(k)!r} != {sb.get(k)!r}")
        elif read_out(a) != read_out(b):
            bad.append(f"{f}: content differs")
        else:
            print(f"  same  {f}")
    extra = sorted(f for f in os.listdir(port) if f.endswith("_extra.tsv") or f not in os.listdir(orig))
    print(f"  not compared (Amendment 23 report files / port-only): {extra}")
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--original", help="path to <originals>/thin_embryo.sbatch, one of the original scripts (not distributed) (required unless --skip-orig)")
    ap.add_argument("--dataset", required=True, help="DATASET for the original (pup|vhd|e185); also the port's summary 'dataset'")
    ap.add_argument("--work", required=True)
    ap.add_argument("--results", required=True); ap.add_argument("--model", required=True); ap.add_argument("--kit", required=True)
    ap.add_argument("--lattice-um", type=float, help="default: the kit report's lattice_um (what the original passes)")
    ap.add_argument("--units-per-um", type=float, default=None, help="default: the profile's units_per_um")
    profiles.add_cli_arg(ap)
    ap.add_argument("--peel", default="", help="PEEL tag for the original (a9 | a9rep)")
    ap.add_argument("--peel-rows"); ap.add_argument("--peel-beds")
    ap.add_argument("--chop", default=""); ap.add_argument("--split", default="")
    ap.add_argument("--alt-root", default="")
    ap.add_argument("--amend", default="Amendments 1-15", help="the original's AMEND string (only in the geojson source)")
    ap.add_argument("--hex", help="also give the port molecules (report files only; must not change any compared file)")
    ap.add_argument("--python", default=sys.executable, help="interpreter for the original (needs numpy, scipy, pandas)")
    ap.add_argument("--ref", help="frozen output directory of the run of record: the port must reproduce its files too (gates run_arrays)")
    ap.add_argument("--skip-orig", action="store_true", help="compare against --ref only (no run of the original driver)")
    a = ap.parse_args(argv)
    if a.skip_orig and not a.ref: ap.error("--skip-orig needs --ref")
    if not a.skip_orig and not a.original: ap.error("--original is required (or --skip-orig with --ref)")
    prm = thin_params(a.profile, "phys", *(("units",) if a.units_per_um is None else ()), *(("peel",) if a.peel_rows else ()))   # refuses before any run
    upm = prm["units_per_um"] if a.units_per_um is None else a.units_per_um
    orig, port = os.path.join(a.work, "orig"), os.path.join(a.work, "port")
    os.makedirs(a.work, exist_ok=True)
    env = dict(os.environ, DATASET=a.dataset, PYTHONPATH=REPO)
    for k, v in (("PEEL", a.peel), ("CHOP", a.chop), ("SPLIT", a.split), ("ALT_ROOT", a.alt_root)):
        env.pop(k, None)
        if v: env[k] = v
    for k in ("MODE", "C1_ABS", "OUT_SUFFIX", "AMEND", "ZONE_SUBFLOOR", "OUT_TAG", "PHYS_BARS"): env.pop(k, None)
    if a.amend != "Amendments 1-15": env["AMEND"] = a.amend
    if not a.skip_orig:
        print(f"== original ({a.original}) -> {orig}", flush=True)
        subprocess.run([a.python, "-"], input=original_body(a.original, REPO, orig, a.profile), text=True, env=env, check=True)
    print(f"== port -> {port}", flush=True)
    d = results_inputs(a.results, a.kit, a.peel_rows, a.peel_beds, a.hex, profile=prm)
    if a.chop: d = chop(d, a.chop, upm)
    if a.split == "4": d = split4(d, upm)
    lat = a.lattice_um if a.lattice_um is not None else float(read_kit_report(a.kit)["lattice_um"])
    src = source_string(a.dataset, a.peel, d["floor"], a.amend)
    run_results(d, a.model, port, lat, upm, source=src, dataset=a.dataset, profile=prm)
    bad = [] if a.skip_orig else compare(orig, port)
    if a.ref:
        print(f"== port vs the outputs of record {a.ref}", flush=True)
        bad += [f"vs ref: {b}" for b in compare(a.ref, port)]
    for b in bad: print("  DIFF  " + b)
    print("EQUIVALENT" if not bad else f"NOT EQUIVALENT ({len(bad)} differences)")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
