#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting workstream.
#   Import date: 2026-08-14. Transform: author. Needs numpy.
"""Cross-K container-stability proxy: best-match cos_sqrtP across model sizes.

The prior workflow's `recovery` (median best-match cos_sqrtP across 12
independent same-K refits) is NOT reproducible here — no refits exist. This
computes the spec-H proxy: match factors across the catalog's own K=48/96/192
models on the SAME validated basis (sqrt P(gene|factor), L2, cosine; the sqrt
is load-bearing — plain-P cosine was proven blind). A factor with no
counterpart at other K is the analog of a low-recovery container.

THE PROXY IS NOT RECOVERY. Column names say xk_*; --validate measures how well
xk separates the prior run's verdict classes on t18-f192 (true recovery known)
before the proxy is allowed into any rubric.

Empty-slot artifact carries over: near-uniform factors match each other across
K too — always read xk together with eff_genes (~panel size = empty slot).

Run:
  python3 scripts/factor_xk.py --model t18-f48
  python3 scripts/factor_xk.py --model t18-f192 --validate
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite.catalogs import get_catalog  # noqa: E402

DP = "local/domain_partition"
REF = "data/factor_vetting_reference"


def load_model(path):
    """model.tsv (Feature + one count column per factor) -> (genes, counts M[g,k])."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        fids = [int(c) for c in header[1:]]
        if fids != list(range(len(fids))):
            raise SystemExit(f"{path}: non-contiguous factor columns")
        genes, rows = [], []
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[0])
            rows.append([float(v) for v in parts[1:]])
    return genes, np.array(rows, np.float64)


def sqrt_basis(M):
    """counts -> P(gene|factor) -> sqrt -> L2 columns."""
    P = M / np.maximum(M.sum(0, keepdims=True), 1e-12)
    V = np.sqrt(P)
    return V / np.maximum(np.linalg.norm(V, axis=0, keepdims=True), 1e-12)


def eff_genes(M):
    P = M / np.maximum(M.sum(0, keepdims=True), 1e-12)
    ent = -(P * np.log(np.maximum(P, 1e-300))).sum(0)
    return np.exp(ent)


def best_match(VA, VB):
    """per-factor unconstrained argmax cosine A->B (matching rule of the
    validated recovery metric: no Hungarian, no reciprocity)."""
    S = VA.T @ VB
    return S.max(1), S.argmax(1)


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    return float(np.corrcoef(ra, rb)[0, 1])


def auc(pos, neg):
    """P(random pos > random neg) via rank sum."""
    x = np.concatenate([pos, neg])
    r = np.argsort(np.argsort(x)).astype(float) + 1
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2)
                 / (len(pos) * len(neg)))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--model", required=True, help="e.g. t18-f48")
    ap.add_argument("--others", default="", help="comma list; default = the "
                    "catalog's other models (from the registry)")
    ap.add_argument("--catalog", default=None,
                    help="registry catalog the model family comes from "
                         "(default: the profile's factor_xk.catalog; refused "
                         "if neither is given)")
    ap.add_argument("--catalogs", help="registry override path (DESIGN §3 "
                    "resolution order; default env/repo registry)")
    ap.add_argument("--workdir", default="local/factor_vetting")
    ap.add_argument("--validate", action="store_true",
                    help="join prior f192 recovery+verdicts, report separation")
    ap.add_argument("--validation-out", help="where --validate writes its "
                    "per-factor table (default: the committed reference "
                    "fixture ONLY for the canonical t18-f192 default run; "
                    "any other run writes into --workdir)")
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)
    # every profile value this run needs is read here, before any input is
    # opened (docs/profiles.md rule 3): a missing key refuses at once
    prof = profiles.load(args.profile)
    if args.catalog is None:
        args.catalog = prof.get("factor_xk", "catalog")
    if args.validate:
        empty_frac = prof.get("factor_xk", "empty_slot_frac")
        drift_tol = prof.get("factor_xk", "eff_genes_drift_tol")
        xk_stable = prof.get("factor_xk", "xk_stable_min")
        xk_low = prof.get("factor_xk", "xk_low_max")
        canon_model = prof.get("factor_xk", "canonical_model")
        canon_others = prof.get("factor_xk", "canonical_others")
    os.makedirs(args.workdir, exist_ok=True)

    # the comparison family comes from the registry, not a hardcoded list —
    # comparing a model against another CATALOG's family would present a
    # cross-dataset similarity as container stability. Registry INSERTION
    # order is kept (sorted() would flip the committed xk column order), and
    # the family is restricted to the model's own fit prefix: the `merged`
    # catalog mixes t12-* and t18-* fits, which must not compare.
    try:
        decode_ids = list(get_catalog(args.catalog, args.catalogs)["decode_ids"])
    except KeyError as e:
        raise SystemExit(str(e))
    pref = args.model.split("-")[0]
    fam = [m for m in decode_ids if m.split("-")[0] == pref]
    if args.model not in fam and not args.others:
        raise SystemExit(f"{args.model} is not a model of catalog "
                         f"{args.catalog!r} ({decode_ids}) — pass --catalog or "
                         "--others")
    others = [m for m in (args.others.split(",") if args.others else fam)
              if m and m != args.model]
    if not others:
        # np.min(np.stack([])) below would die inside numpy without saying why
        raise SystemExit(
            "nothing to compare: "
            + (f"--others {args.others!r} resolved to no model other than "
               f"{args.model}" if args.others else
               f"the fit-prefix family of {args.model} in catalog "
               f"{args.catalog!r} is {fam} — only the model itself; pass "
               "--others")
            + ". Cross-K comparison needs at least one other model.")

    genes, M = load_model(f"{DP}/{args.model}-model.tsv")
    V = sqrt_basis(M)
    eg = eff_genes(M)
    cols, out = [], {}
    for om in others:
        og, OM = load_model(f"{DP}/{om}-model.tsv")
        if og != genes:
            raise SystemExit(f"gene rows differ between {args.model} and {om}")
        cos, arg = best_match(V, sqrt_basis(OM))
        tag = om.split("-")[-1]
        if f"xk_{tag}" in out:
            src = "--others" if args.others else f"catalog {args.catalog!r}'s family"
            raise SystemExit(f"duplicate column tag xk_{tag}: two models in "
                             f"{src} share a K suffix — one would silently "
                             "overwrite the other and skew xk_min; pass "
                             "--others with distinct-K models")
        out[f"xk_{tag}"], out[f"xkarg_{tag}"] = cos, arg
        cols += [f"xk_{tag}", f"xkarg_{tag}"]
    xk_min = np.min(np.stack([out[c] for c in cols if c.startswith("xk_")]), 0)

    path = os.path.join(args.workdir, f"xk_{args.model}.tsv")
    with open(path, "w") as fh:
        fh.write("factor\t" + "\t".join(cols) + "\txk_min\teff_genes\n")
        for k in range(M.shape[1]):
            vals = [f"{out[c][k]:.4f}" if c.startswith("xk_") else str(int(out[c][k]))
                    for c in cols]
            fh.write(f"{k}\t" + "\t".join(vals) + f"\t{xk_min[k]:.4f}\t{eg[k]:.0f}\n")
    print(f"WROTE {path}")

    if args.validate:
        rec, verd, ref_eg = {}, {}, {}
        with open(f"{REF}/evidence_bundle.tsv") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ri, ei = hdr.index("recovery"), hdr.index("eff_genes")
            for line in fh:
                p = line.rstrip("\n").split("\t")
                rec[int(p[0])] = float(p[ri])
                ref_eg[int(p[0])] = float(p[ei])
        # same-fit guard: factor ids are meaningful only within one fit — if
        # the catalog republished this model, the join silently pairs
        # unrelated factors and the validation number becomes noise
        drift = [k for k in ref_eg if abs(ref_eg[k] - eg[k]) > drift_tol]
        if drift:
            raise SystemExit(f"eff_genes disagrees with the reference bundle "
                             f"for {len(drift)} factor(s) (e.g. F{drift[0]}: "
                             f"bundle {ref_eg[drift[0]]:.0f} vs model "
                             f"{eg[drift[0]]:.0f}) — this is not the fit the "
                             "prior campaign annotated; the id join is invalid")
        with open(f"{REF}/prior_verdicts_f192.tsv") as fh:
            fh.readline()
            for line in fh:
                p = line.rstrip("\n").split("\t")
                verd[int(p[0])] = p[1]
        ks = sorted(rec)
        r = np.array([rec[k] for k in ks])
        x = np.array([xk_min[k] for k in ks])
        e = np.array([eg[k] for k in ks])
        nonempty = e < empty_frac * len(genes)  # empty slots fake both metrics
        print(f"GATE factor_xk.empty_slot_frac={empty_frac} "
              f"({profiles.provenance_class(prof.provenance('factor_xk', 'empty_slot_frac'))}) "
              f"removed {int((~nonempty).sum())} of {len(ks)} factors from validation",
              file=sys.stderr)
        print(f"validate on {len(ks)} factors ({int(nonempty.sum())} non-empty):")
        print(f"  spearman(xk_min, recovery) = {spearman(x[nonempty], r[nonempty]):.3f}")
        v = np.array([verd[k] for k in ks])
        for a, b in (("RELIABLE-PROGRAM", "NOISE"),
                     ("RELIABLE-PROGRAM", "REAL-BUT-UNSTABLE"),
                     ("REAL-BUT-UNSTABLE", "NOISE")):
            pa = x[(v == a) & nonempty]
            pb = x[(v == b) & nonempty]
            print(f"  {a}({len(pa)}) vs {b}({len(pb)}): AUC {auc(pa, pb):.3f} "
                  f"medians {np.median(pa):.3f}/{np.median(pb):.3f}")
        # band counts per class, printed so docs quote the computed numbers
        # instead of hand-typing them (two of three were wrong once)
        for cls in ("RELIABLE-PROGRAM", "REAL-BUT-UNSTABLE", "NOISE"):
            xv = x[(v == cls) & nonempty]
            print(f"  bands {cls}: {int((xv >= xk_stable).sum())}/{len(xv)} >={xk_stable:.2f}, "
                  f"{int((xv < xk_low).sum())}/{len(xv)} <{xk_low:.2f}")
        # only the canonical run (t18-f192 vs its full default family) may
        # refresh the committed reference fixture — a partial-`--others`
        # validate, OR a custom --catalog/--catalogs/env registry whose family
        # differs, would silently overwrite it with different xk_min values
        # while three docs keep quoting the canonical numbers. The canonical
        # recipe is PINNED, not inferred from whatever registry resolved.
        canonical = (args.model == canon_model and not args.others
                     and sorted(others) == sorted(canon_others))
        vp = args.validation_out or (
            os.path.join(REF, "xk_validation_f192.tsv") if canonical
            else os.path.join(args.workdir, f"xk_validation_{args.model}.tsv"))
        if not canonical and not args.validation_out:
            print(f"non-canonical validate run — writing {vp} instead of the "
                  "committed reference fixture", file=sys.stderr)
        with open(vp, "w") as fh:
            fh.write("factor\txk_min\trecovery\tverdict\teff_genes\n")
            for i, k in enumerate(ks):
                fh.write(f"{k}\t{x[i]:.4f}\t{r[i]:.4f}\t{v[i]}\t{e[i]:.0f}\n")
        print(f"WROTE {vp}")


if __name__ == "__main__":
    main()
