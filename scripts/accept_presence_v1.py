#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-23 (presence rule v1 port). Runs locally (no cluster).
"""Needs the original scripts (not distributed); kept as the record of how each port was checked.
Acceptance of cartoagent_lite.home_check's presence rule v1 against the run the rule was adopted on: the reference file
prereg_pup.tsv.gz written by the original analysis (on the pup census of record; its relcap_* columns are
rule v1). Runs home_check.verdicts(presence_rule="v1") on that census and requires presence_v1 == "program supported" <=>
relcap_present on every pair, the vote and the background check to agree, and p / q / credit to agree to the reference file's
4-significant-digit rounding. Declared = the factors with an on-panel core that the reference null left out.

  python scripts/accept_presence_v1.py --profile pup_xenium5k --npz attribution_full.npz --theta-mass theta_mass_beds.tsv \\
      --beta curated_t18f192.model.tsv --reference prereg_pup.tsv.gz [--pitch-um 18] [--out pair_verdicts_v1.tsv]

--profile (required; the reference run is the pup's, so pup_xenium5k): the home check's values (cartoagent_lite.home_check reads
every bar from it). --pitch-um defaults to the profile's declared lattice (_meta.lattice_um, the pup's 18); the flag wins.

Run of 2026-10-23 after Amendment 3 (BH over the positive-mass pairs only; reference re-scored by the original scripts
from the saved p) (pup, Mac, single core, ~13 min): 24,437 scored pairs (+ 1,323 zero-mass reference pairs, none passing,
not scored by v1 and outside BH; every other reference pair returned), program supported 349 = reference 349 (348 before
Amendment 3: + F4@T96), 0 label / vote / background mismatches, max |p| / |credit| difference 5e-5 (the %.4g rounding),
max |q| difference 1.8e-4 -- the reference q is now BH of the rounded p, so q is checked relative (<= 1e-3) and by side of
0.05; small-core exception kept (16 admitted, expected by chance 0.047).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pandas as pd

from cartoagent_lite import home_check as hc
from cartoagent_lite import profiles


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    for f in ("--npz", "--theta-mass", "--beta", "--reference"):
        ap.add_argument(f, required=True)
    ap.add_argument("--profile", required=True, metavar="NAME|PATH",
                    help="declared dataset profile (the reference is the pup's run: pup_xenium5k)")
    ap.add_argument("--pitch-um", type=float, default=None, help="lattice in um (default: the profile's _meta.lattice_um)")
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    prof = profiles.load(a.profile)
    g = hc.gates(prof, hc.GATES_VERDICTS)          # refuse a profile without the home check's keys before reading any input
    pitch_um = float(prof.get("_meta", "lattice_um")) if a.pitch_um is None else a.pitch_um
    ref = pd.read_csv(a.reference, sep="\t", low_memory=False)
    c = hc.load_census(a.npz)
    tm = pd.read_csv(a.theta_mass, sep="\t")
    beta = pd.read_csv(a.beta, sep="\t", index_col=0)
    assert list(beta.index) == c["genes"], "gene order drift beta vs census"
    A = hc.artifact_a(beta.to_numpy(np.float64), c["genes"], profile=g)
    fi = set(c["features"])
    withcore = {k for k in range(beta.shape[1]) if any(g_ in fi for g_ in A["core_of"][k])}
    declared = {k: "left out of the reference null" for k in sorted(withcore - set(ref.factor.astype(int)))}
    vd, doc = hc.verdicts(c, tm, beta.to_numpy(np.float64), pitch_um, declared=declared, rho_min=None, presence_rule="v1",
                          profile=g)
    doc.pop("_gates", None)
    if a.out:
        vd.to_csv(a.out, sep="\t", index=False, float_format="%.6g")
    assert not vd.duplicated(["factor", "bed"]).any(), "port emits a (factor, bed) pair twice"
    m = ref.merge(vd, on=["factor", "bed"], how="left").merge(tm[["factor", "bed", "mass"]].rename(columns={"mass": "bed_theta_mass"}),
                                                                  on=["factor", "bed"], how="left")
    s = m[m.presence_v1.notna() & (m.presence_v1 != "AMBIENT-DECLARED")]
    bad = []
    # every reference pair of a non-declared factor with mass in the bed must come back from the port, passing or not;
    # zero-mass pairs are outside v1's universe (the reference scored them as p = 1; none passes)
    zero = m.bed_theta_mass.fillna(0) <= 0
    if (zero & m.relcap_pass.astype(bool)).any():
        bad.append("a zero-mass reference pair passes the vote")
    lost = int((m.presence_v1.isna() & ~zero & ~m.factor.astype(int).isin(declared)).sum())
    mine, theirs = s.presence_v1 == "program supported", s.relcap_present.astype(bool)
    n_lab = int((mine != theirs).sum())
    n_vote = int((s.v1_vote.astype(bool) != s.relcap_pass.astype(bool)).sum())
    pp = s[s.relcap_pass.astype(bool)]
    n_bg = int((pp.v1_bg_pass.astype(bool) != pp.relcap_bg.astype(bool)).sum())
    dp = float(np.nanmax(np.abs(pp.v1_null_p - pp.relcap_p))) if len(pp) else 0.0
    dq = float(np.nanmax(np.abs(pp.v1_null_q - pp.relcap_q))) if len(pp) else 0.0
    # Since Amendment 3 the reference q is re-computed (positive-mass BH) from the reference's own %.4g-rounded p, so
    # its error is relative to q (p rounding up to 5e-4 relative, carried through BH's p * n / rank), not a flat 5e-5.
    rq = float(np.nanmax(np.abs(pp.v1_null_q - pp.relcap_q) / np.maximum(pp.relcap_q, 1e-12))) if len(pp) else 0.0
    al = g.v1_alpha                                # the rule's BH bar (the pup's 0.05); the 1e-4 / 1e-3 tolerances below are rounding
    nq = int(((pp.v1_null_q < al) != (pp.relcap_q < al)).sum())
    dc = float(np.nanmax(np.abs(pp.v1_credit - pp.relcap_credit_ev))) if pp.v1_credit.notna().any() else 0.0
    print(f"scored {len(s):,} pairs; program supported: port {int(mine.sum())}, reference {int(ref.relcap_present.sum())}; "
          f"label mismatches {n_lab}; vote mismatches {n_vote}; background mismatches {n_bg} (of {len(pp)} passing); reference "
          f"pairs missing from the port {lost} (zero-mass, not scored: {int(zero.sum())}); max |diff| p {dp:.2g}, q {dq:.2g} (relative {rq:.2g}; q < {al:g} disagreements {nq}), credit {dc:.2g}; small-core {doc['v1']}")
    for what, n in (("label", n_lab), ("vote", n_vote), ("background", n_bg), ("missing pair", lost)):
        if n:
            bad.append(f"{n} {what} mismatches")
    if max(dp, dc) > 1e-4 or rq > 1e-3 or nq:
        bad.append(f"p / q / credit differ beyond the reference's rounding (p {dp:.2g}, q relative {rq:.2g}, q sides {nq}, "
                   f"credit {dc:.2g})")
    if bad:
        raise SystemExit("ACCEPTANCE FAILED: " + "; ".join(bad))
    print("ACCEPTANCE PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
