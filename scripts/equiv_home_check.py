#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 with cartoagent_lite/home_check.py (port of the home check in earlier analysis code by the same author (not distributed)).
"""Needs the original scripts (not distributed); kept as the record of how each port was checked.
Equivalence harness: cartoagent_lite.home_check against the original scripts (not distributed) on real inputs (run on the cluster where the inputs are, inside a job).

  claim     runs the original thin_beds.py and home_check.thin_beds on the same units / assignments /
            peel rows / coarse families; prog and cfam must be equal (and equal --ref-npz, the frozen
            peel/thin_beds_<ds>_<tag>.npz, when given).
  census    compares the original census outputs (--orig-out: attribution_full.npz + theta_mass_beds.tsv; with
            --run-original the sbatch script is first run under bash with DS / BEDSET / THIN_TAG from the environment)
            against home_check.census on the same inputs: theta_mass_beds.tsv byte for byte; bed molecules, hexagons,
            gene counts, theta mass, section totals equal; the port's nominated attribution columns equal the
            original's full ACC at those (bed, factor) cells.
  verdicts  runs home_check.verdicts on the ORIGINAL attribution_full.npz + theta_mass_beds.tsv (and on the port's
            census.npz with --port-npz) and compares with the original pass/pair_verdicts*.tsv as text, both sides in
            current verdict spelling (ECHO-<n> -> NOTPROG-*, 10-22) (with --run-original the pass script is run first).
            The calibration line describes the replayed pre-v1 record; it is not part of the gate. Declared factors, noise candidates and controls are read
            from the original table (they are inputs of the port, not verdict logic); --known-noise only moves the
            calibration status.
  home      home_check.home_table on the original pair_verdicts.tsv files against the original home_verdicts_<tag>.tsv.

The pup's fine beds (peel/fine_beds_pup_a9.npz) are an override of the peel bed array plus two named ids: write the
override as a rows npz (x, y, bed) and pass --extra-beds (bed, name: F_resorption = max bed + 1, F_col10 = + 2).
Coordinates: --pitch-um x --units-per-um gives the claim radius (pitch / 2) and the peel-row join (pitch / 4). The
original census used pitch=18 for E18.5 in half-micrometre units (join 4.5 units); the port joins at 9 units --
equal output unless a peel row sits 4.5-9 units from its hexagon, which this harness would show.

BLAS threads (census bed_mass): the census's theta mass per bed is a BLAS matrix product (mbf.T @ THm, verbatim from the
original), and a multithreaded BLAS sums each cell in an order that depends on its thread count (OpenBLAS 0.3.30 on a
K=192 slide: 1 vs 2 threads, ~10 % of the cells differ in the last bit) and on the node's kernels. Run on one node with
one thread count, the original and the port give the same bits; a stored original (--orig-out without --run-original)
written by another job need not. So this script pins every BLAS to --blas-threads (default 1) BEFORE numpy loads; the
--run-original subprocess inherits the pin. With --run-original bed_mass must be bitwise equal; against a stored original a
last-bit difference (max relative <= MASS_RTOL) is printed as `OK~` with its size and does not fail the gate (every other
array, the attribution cells and theta_mass_beds.tsv stay bitwise / byte for byte). The 2026-10-06 pup census DIFF on
bed_mass alone (055d7a6 passed, b55367f failed, no census code between them changed a value) was this.

Dataset profile (generalizable-gates sweep 2026-10-27): claim, census and verdicts take --profile NAME|PATH (`home` reads no
value: home_table has no threshold) (the profile of the dataset
the originals ran on: pup_xenium5k for the pup; the E18.5 / VHD runs need their own profile, or the pup's values declared for
them); home_check reads every bar from it (rho_min, the triage bars, the floor, ...). --units-per-um defaults to the profile's
home_check.units_per_um (the flag wins). No profile = refusal naming the missing key; there is no pup default. `home --known-noise`
needs --noise-ds (the dataset the list belongs to; it had a silent 'pup' default).

Exit status 0 = all compared outputs equal; 1 = a difference (printed).
"""
import argparse
import glob
import gzip
import os
import subprocess
import sys
import tempfile

BLAS_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
MASS_RTOL = 1e-12                # a stored original's bed_mass: last-bit (summation order) differences only


def _blas_threads(argv):
    """--blas-threads N (or =N; argparse takes it before the subcommand), read from argv before numpy loads; default 1."""
    for i, t in enumerate(argv):
        if t == "--blas-threads" and i + 1 < len(argv):
            return str(int(argv[i + 1]))
        if t.startswith("--blas-threads="):
            return str(int(t.split("=", 1)[1]))
    return "1"


BLAS_THREADS = _blas_threads(sys.argv)
_NUMPY_FIRST = "numpy" in sys.modules    # imported by a caller before this module: the env pin is too late for its BLAS
for _v in BLAS_ENV:                      # before numpy loads: its BLAS sizes its thread pool from these at load time
    os.environ[_v] = BLAS_THREADS

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pandas as pd

from cartoagent_lite import catalog
from cartoagent_lite import home_check as hc
from cartoagent_lite import profiles

BAD = []


def blas_report():
    """One line: the pinned thread count and, when threadpoolctl is installed, what each loaded BLAS reports."""
    try:
        import threadpoolctl
        if _NUMPY_FIRST:
            threadpoolctl.threadpool_limits(int(BLAS_THREADS), user_api="blas")
        info = [f"{d.get('internal_api')} {d.get('version')} threads {d.get('num_threads')}"
                for d in threadpoolctl.threadpool_info() if d.get("user_api") == "blas"]
    except ImportError:
        info = ["threadpoolctl not installed" + ("; numpy was loaded before the pin" if _NUMPY_FIRST else "")]
    print(f"BLAS pinned to {BLAS_THREADS} thread(s): {'; '.join(info)}")


def check(name, ok, detail=""):
    print(f"{'OK  ' if ok else 'DIFF'} {name}" + (f"  {detail}" if detail and not ok else ""))
    if not ok:
        BAD.append(name)


def text(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return fh.read()


def check_mass(name, orig, port, rerun):
    """bed_mass (a BLAS product): bitwise when the original ran in this job (rerun); against a stored original, last-bit
    differences up to MASS_RTOL are reported as OK~ (see the module docstring), anything larger fails."""
    if orig.shape == port.shape and np.array_equal(orig, port):
        return check(name, True)
    if orig.shape != port.shape:
        return check(name, False, f"shape {orig.shape} vs {port.shape}")
    rel = float(np.max(np.abs(orig - port) / np.maximum(np.abs(orig), np.finfo(np.float64).tiny)))
    n = int((orig != port).sum())
    if not rerun and rel <= MASS_RTOL:
        print(f"OK~ {name}  {n:,} of {orig.size:,} cells differ in the last bits (max relative {rel:.2e} <= {MASS_RTOL:g}): "
              f"the stored original's BLAS (another job) summed in another order; rerun with --run-original for the bitwise check")
        return True
    return check(name, False, f"{n:,} cells differ, max relative {rel:.3g}" + ("" if not rerun else " (original rerun in this job)"))


def same_text(name, a, b):
    ta, tb = text(a), text(b)
    if ta == tb:
        return check(name, True)
    la, lb = ta.splitlines(), tb.splitlines()
    i = next((i for i, (x, y) in enumerate(zip(la, lb)) if x != y), min(len(la), len(lb)))
    check(name, False, f"{len(la)} vs {len(lb)} lines; first difference at line {i + 1}:\n  orig {la[i] if i < len(la) else '<end>'}\n"
                       f"  port {lb[i] if i < len(lb) else '<end>'}")


def units_per_um(a):
    """--units-per-um wins; else the profile's home_check.units_per_um (no profile = refusal)."""
    return hc._units_per_um(a.units_per_um, a.profile)


def cmd_claim(a):
    upu = units_per_um(a)
    out = os.path.join(tempfile.mkdtemp(), "orig.npz")
    subprocess.run([sys.executable, a.orig, a.units, a.assignments, a.rows, out] + ([a.families] if a.families else []), check=True)
    o = np.load(out)
    z = np.load(a.rows)
    port = hc.thin_beds(pd.read_csv(a.units, sep="\t"), pd.read_csv(a.assignments, sep="\t"),
                        np.column_stack([z["x"], z["y"]]).astype(float), a.pitch_um * upu,
                        pd.read_csv(a.families, sep="\t") if a.families else None)
    for k in o.files:
        check(f"claim {k} (original script)", np.array_equal(o[k], port[k]), f"{int((o[k] != port[k]).sum())} rows differ")
    if a.ref_npz:
        r = np.load(a.ref_npz)
        for k in r.files:
            check(f"claim {k} (frozen npz)", np.array_equal(r[k], port[k]), f"{int((r[k] != port[k]).sum())} rows differ")


def run_original(script):
    print(f"running original {script} (DS={os.environ.get('DS')}, BEDSET={os.environ.get('BEDSET')}, THIN_TAG={os.environ.get('THIN_TAG')})")
    subprocess.run(["bash", script], check=True)


def port_beds(a, hxy):
    z = np.load(a.peel_rows)
    ii, ok = hc.join_rows(hxy, np.column_stack([z["x"], z["y"]]), a.pitch_um * units_per_um(a) / 4)
    ids = hc.stable_peel_beds(a.peel_beds)
    names = {}
    if a.extra_beds:
        e = pd.read_csv(a.extra_beds, sep="\t")
        names = {int(i): str(n) for i, n in zip(e.bed, e.name)}
        ids += sorted(names)
    tz = np.load(a.thin_beds)
    return hc.bed_masks(len(hxy), ii, ok, z["bed"].astype(np.int64), ids, names, tz["prog"].astype(np.int64),
                        tz["cfam"].astype(np.int64) if "cfam" in tz.files else None)


def controls_of(v):
    if "is_control" not in v.columns:
        return []
    c = v[v.is_control.fillna("").astype(str).isin(["pos", "neg"])]
    return [(int(k), str(b), str(r)) for k, b, r in zip(c.factor, c.bed, c.is_control)]


def cmd_census(a):
    blas_report()
    hc.gates(a.profile, hc.GATES_CENSUS)          # refuse before running the original or touching the hex file
    units_per_um(a)                               # likewise the coordinate units (flag or profile), used by port_beds below
    if a.run_original:
        run_original(a.run_original)
    hxy = hc.hex_xy(a.hex)
    beds = port_beds(a, hxy)
    ctl = []
    pv = sorted(glob.glob(os.path.join(a.orig_out, "pass", "pair_verdicts*.tsv")))
    if pv:                                       # the original's controls, so the nominated columns match its pass
        ctl = controls_of(pd.read_csv(pv[0], sep="\t"))
    c, acc = hc.census(a.hex, a.theta, a.beta, a.features, beds, a.out, ctl, None, a.chunk,
                       attribution="nominated",   # the identity harness replays the pre-v1 census (presence rule v1 needs "all")
                       profile=a.profile)
    same_text("theta_mass_beds.tsv", os.path.join(a.orig_out, "theta_mass_beds.tsv"), os.path.join(a.out, "theta_mass_beds.tsv"))
    z = np.load(os.path.join(a.orig_out, "attribution_full.npz"))
    check("bed names", list(z["beds"]) == c["beds"], f"{list(z['beds'])[:5]} vs {c['beds'][:5]}")
    for k, mine in (("bedtot", c["bedtot"]), ("nhex", c["nhex"]), ("bedgene", c["bedgene"]),
                    ("sect_gene", c["sect_gene"][0]), ("sect_mass", c["sect_mass"][0]), ("sect_tot", c["sect_tot"]),
                    ("n_rows", c["n_rows"])):
        check(f"census {k}", np.array_equal(z[k], mine), f"max |diff| {np.max(np.abs(z[k] - mine)) if z[k].shape == mine.shape else 'shape'}")
    check_mass("census bed_mass", z["bed_mass"], c["bed_mass"], bool(a.run_original))
    full = z["acc"]
    nd = sum(int(not np.array_equal(full[b, :, k], v)) for (b, k), v in acc.items())
    check(f"attribution at {len(acc):,} nominated cells", nd == 0, f"{nd} cells differ")


def current_spelling(path):
    """A pair_verdicts table rewritten in today's spelling (a temp path): verdict codes through catalog.canonical (ECHO-1/2/3
    -> NOTPROG-*, 2026-10-22, #47) and a fail payload's lead `echo-of: ` -> `not the program: `; every other cell as read.
    Both sides of the comparison pass through it, so a pre-rename original and today's port are compared as text.
    (2026-10-28: the pup gate FAILed on the rename alone; mapped, 0 of 4,619 rows differ.)"""
    t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for col in t.columns:
        t[col] = t[col].map(catalog.canonical)
    if "payload" in t.columns:
        t["payload"] = t["payload"].str.replace(r"^echo-of: ", "not the program: ", regex=True)
    out = os.path.join(tempfile.mkdtemp(), os.path.basename(path))
    t.to_csv(out, sep="\t", index=False)
    return out


def cmd_verdicts(a):
    g = hc.gates(a.profile, hc.GATES_VERDICTS)    # refuse before running the original
    if a.run_original:
        run_original(a.run_original)
    ref = sorted(glob.glob(os.path.join(a.orig_out, "pass", "pair_verdicts*.tsv")))
    assert len(ref) == 1, f"expected one original pair_verdicts*.tsv, found {ref}"
    v = pd.read_csv(ref[0], sep="\t")
    declared = {int(k): str(r) for k, r in zip(v.factor, v.declared_reason) if isinstance(r, str)} \
        if "declared_reason" in v.columns else {}
    noise_cand = set(v.factor[v.noise_candidate == 1].astype(int)) if "noise_candidate" in v.columns else set()
    known = {int(f) for f in pd.read_csv(a.known_noise, sep="\t").factor} if a.known_noise else set()
    drop = set(pd.read_csv(a.drop_genes, sep="\t").gene.astype(str)) if a.drop_genes else set()
    tm = pd.read_csv(os.path.join(a.orig_out, "theta_mass_beds.tsv"), sep="\t")
    beta = pd.read_csv(a.beta, sep="\t", index_col=0)
    runs = [("original census", os.path.join(a.orig_out, "attribution_full.npz"), tm)]
    if a.port_npz:
        runs.append(("port census", a.port_npz, pd.read_csv(os.path.join(os.path.dirname(a.port_npz), "theta_mass_beds.tsv"), sep="\t")))
    for name, npz, tm_ in runs:
        c = hc.load_census(npz)
        assert list(beta.index) == c["genes"], "gene order drift beta vs census npz"
        vd, doc = hc.verdicts(c, tm_, beta.to_numpy(np.float64), a.pitch_um, declared, known, noise_cand, controls_of(v), drop,
                              rho_min=None if a.no_rho_check else hc.RHO_MIN,
                              presence_rule="3x",   # the record, exactly: an identity harness never runs the default v1 rule
                              profile=g)
        out = os.path.join(tempfile.mkdtemp(), "pair_verdicts.tsv")
        vd.to_csv(out, sep="\t", index=False, float_format="%.5g")
        same_text(f"pair_verdicts ({name}; codes in current spelling)", current_spelling(ref[0]), current_spelling(out))
        # information, not a gate: this replays the pre-v1 3x rule, and the record's own calibration is what it reproduces
        # (the pup A21 record is MISCALIBRATED itself: 34 known-noise legacy-GENUINE pairs; rule v1 has none)
        print(f"  record calibration (pre-v1 3x rule, legacy GENUINE; information, not a gate): {doc['calibration']}")


def cmd_home(a):
    if a.known_noise and not a.noise_ds:
        raise SystemExit("home --known-noise needs --noise-ds: the dataset (a --ds name) the known-noise list belongs to "
                         "(the old default 'pup' was a silent dataset default)")
    ref = pd.read_csv(a.ref, sep="\t")
    parts = []
    for spec in a.ds:
        ds, verdicts_tsv, units, fam = spec.split(",")
        known = {int(f) for f in pd.read_csv(a.known_noise, sep="\t").factor} if (a.known_noise and ds == a.noise_ds) else set()
        parts.append(hc.home_table(pd.read_csv(verdicts_tsv, sep="\t"), pd.read_csv(units, sep="\t"),
                                   pd.read_csv(fam, sep="\t"), known, ds))
    out = os.path.join(tempfile.mkdtemp(), "home.tsv")
    pd.concat(parts).to_csv(out, sep="\t", index=False)
    same_text("home_verdicts", a.ref, out)
    print(f"  {len(ref)} reference rows")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--blas-threads", type=int, default=1, help="BLAS threads for this process and --run-original (read before "
                    "numpy loads; default 1)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("claim")
    for f in ("--orig", "--units", "--assignments", "--rows"):
        p.add_argument(f, required=True)
    upu = "raw coordinate units per um (default: the profile's home_check.units_per_um; the flag wins)"
    p.add_argument("--families"); p.add_argument("--ref-npz")
    p.add_argument("--pitch-um", type=float, required=True); p.add_argument("--units-per-um", type=float, default=None, help=upu)
    profiles.add_cli_arg(p)
    p = sub.add_parser("census")
    for f in ("--orig-out", "--hex", "--theta", "--beta", "--features", "--peel-rows", "--peel-beds", "--thin-beds", "--out"):
        p.add_argument(f, required=True)
    p.add_argument("--extra-beds"); p.add_argument("--run-original", help="presence_census.sbatch (run under bash first)")
    p.add_argument("--pitch-um", type=float, required=True); p.add_argument("--units-per-um", type=float, default=None, help=upu)
    p.add_argument("--chunk", type=int, required=True, help="the original's CFG chunk (pup 1000, vhd / e185 250)")
    profiles.add_cli_arg(p)
    p = sub.add_parser("verdicts")
    for f in ("--orig-out", "--beta"):
        p.add_argument(f, required=True)
    p.add_argument("--pitch-um", type=float, required=True)
    p.add_argument("--known-noise"); p.add_argument("--drop-genes"); p.add_argument("--port-npz")
    p.add_argument("--run-original", help="presence_pass.sbatch (run under bash first)")
    p.add_argument("--no-rho-check", action="store_true", help="the pup: theta is a projection, its rho was printed, not gated")
    profiles.add_cli_arg(p)
    p = sub.add_parser("home")
    p.add_argument("--ref", required=True, help="original home_verdicts_<tag>.tsv")
    p.add_argument("--ds", nargs="+", required=True, help="ds,pair_verdicts.tsv,thin_units.tsv,coarse_family.tsv.gz (in the reference's order)")
    p.add_argument("--known-noise"); p.add_argument("--noise-ds", default=None,
                                                    help="the --ds name the --known-noise list belongs to (required with it)")
    a = ap.parse_args()
    {"claim": cmd_claim, "census": cmd_census, "verdicts": cmd_verdicts, "home": cmd_home}[a.cmd](a)
    print("EQUIVALENT" if not BAD else f"DIFFERENT: {BAD}")
    sys.exit(1 if BAD else 0)


if __name__ == "__main__":
    main()
