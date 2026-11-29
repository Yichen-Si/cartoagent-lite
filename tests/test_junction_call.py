"""junction_call: synthetic cells take each branch of the call; the table of record is reproduced (skipped if absent)."""
import csv
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite import junction_call as J
from cartoagent_lite import profiles

PROFILE = "pup_xenium5k"        # the dataset these thresholds were calibrated on (generalizable-gates sweep: named, not defaulted)

# optional real-data check: set JUNCTION_CELLS to a cells.tsv.gz of a real run
REAL = os.environ.get("JUNCTION_CELLS")

#        depth  n118 ocax sept col10a1   lineage call       hctype
CELLS = [(100,    1,   1,   2,   0,      False, "",         False),   # F118 share below T118
         (50,     4,   4,   0,   0,      False, "",         False),   # share 0.08 but under the 5-molecule floor
         (200,   10,   0,  10,   0,      True,  J.SEPT,     False),   # MMP-high, cathepsin-poor
         (100,   20,  15,   1,   0,      True,  J.OC,       False),   # cathepsin axis, share 0.20
         (1000,  20,  15,   1,   0,      True,  J.OC_LOW,   False),   # cathepsin axis, share 0.02 < 0.0832
         (10000, 832, 15,   1,   0,      True,  J.OC,       False),   # share exactly at S118_STRICT: >= keeps it
         (100,    0,   0,   0,   5,      False, "",         True),    # Col10a1 5 % with 5 molecules
         (100,    0,   0,   0,   4,      False, "",         False),   # 4 % but under 5 molecules
         (1000,   0,   0,   0,   5,      False, "",         False),   # 5 molecules but 0.5 %
         (0,      0,   0,   0,   0,      False, "",         False)]   # empty cell: depth clipped to 1, no crash


def synthetic():
    th = J.thresholds(PROFILE)
    for depth, n118, ocax, sept, col, lin, call, hc in CELLS:
        q = J.call_cell(depth, n118, ocax, sept, col, **th)
        assert (q["lineage"], q["call"], q["hctype"]) == (lin, call, hc), (depth, n118, ocax, sept, col, q)
    # the CLI on the same cells, through a file
    d = tempfile.mkdtemp(); p = os.path.join(d, "cells.tsv"); o = os.path.join(d, "calls.tsv")
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["tile", "cell"] + list(J.COUNTS))
        w.writerows([["t", f"c{i}"] + list(c[:5]) for i, c in enumerate(CELLS)])
    assert J.main(["call", "--cells", p, "--out", o, "--profile", PROFILE]) == 0
    with open(o) as fh:
        got = list(csv.DictReader(fh, delimiter="\t"))
    assert [g["call"] for g in got] == [c[6] for c in CELLS] and [g["hctype"] for g in got] == [str(c[7]) for c in CELLS]
    with open(p, "w") as fh:
        fh.write("tile\tcell\tdepth\n")
    try:
        J.read(p); raise AssertionError("should refuse a table without the count columns")
    except ValueError:
        pass


def no_profile():
    """Generalizable-gates sweep: with no profile (or one without the junction_call fragment, e.g. mosta_stereoseq) the call
    refuses, naming the missing key; there is no pup default. A profile that declares the thresholds but not the gene sets
    reports the count columns' genes as UNMEASURED."""
    for prof in (None, "none", "mosta_stereoseq"):
        try:
            J.thresholds(prof)
            raise AssertionError(f"junction_call ran without its thresholds under profile {prof!r}")
        except profiles.ProfileRequired as e:
            assert "junction_call.t118" in str(e), e
    try:
        J.call_rows([dict(depth="10", n118="5", ocax="1", sept="1", col10a1="0")])
        raise AssertionError("call_rows ran with no profile")
    except profiles.ProfileRequired:
        pass
    d = tempfile.mkdtemp(); o = os.path.join(d, "calls.tsv")
    try:
        J.main(["call", "--cells", os.path.join(d, "absent.tsv"), "--out", o])
        raise AssertionError("the CLI ran with no --profile")
    except profiles.ProfileRequired as e:
        assert "--profile" in str(e), e
    assert not os.path.exists(o), "a refused run must not write its output"
    assert J.gene_sets(PROFILE)["n118_genes"] == ["Acp5", "Atp6v0d2", "Ctsk", "Mmp9"]
    gd = os.path.join(d, "thresholds_only")                     # thresholds declared, gene sets not
    os.mkdir(gd)
    src = profiles.load(PROFILE).to_dict()[J.MODULE]
    import json
    with open(os.path.join(gd, "junction_call.json"), "w") as fh:
        json.dump({k: src[k] for k in J.THRESHOLD_KEYS}, fh)
    assert all(profiles.is_unmeasured(v) for v in J.gene_sets(gd).values())
    assert J.thresholds(gd) == J.thresholds(PROFILE)


def real():
    if not REAL or not os.path.exists(REAL):
        print(f"note: optional real-table check not run ({'JUNCTION_CELLS unset' if not REAL else REAL + ' absent'})")
        return None
    rows = J.read(REAL)
    calls = J.call_rows(rows, PROFILE)
    agree = J.agreement(rows, calls)
    bad = [(r["tile"], r["cell"], r["call"], q["call"], r["hctype"], q["hctype"]) for r, q in zip(rows, calls)
           if r["call"] != q["call"] or r["hctype"] != str(q["hctype"])]
    assert not bad, f"{len(bad)} cells differ, first: {bad[:5]}"
    assert agree["call"][0] == agree["call"][1] == agree["hctype"][0] == len(rows), agree
    return agree


def main():
    synthetic()
    no_profile()
    agree = real()
    msg = "" if agree is None else "; real table " + ", ".join(f"{k} {a}/{n}" for k, (a, n) in agree.items())
    print("PASS test_junction_call: each branch of lineage / call / hctype on synthetic cells (profile pup_xenium5k), the CLI "
          "round-trip, refusal without count columns, refusal without a profile, UNMEASURED gene sets" + msg)


if __name__ == "__main__":
    main()
