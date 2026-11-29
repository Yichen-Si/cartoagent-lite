#!/usr/bin/env python3
# Provenance: adapted 2026-08-14 from earlier analysis code by the same author (not distributed).
#   The evidence bundle design: schema and column semantics ported; computation
#   re-authored against cartoagent-lite inputs. Transform: adapt. Needs numpy (via cartoagent_lite.domains).
"""Factor evidence bundle for the agentic vetting run — cartoagent-lite port.

Per-factor row from four LOCAL inputs (no browser, no refits):
  hex_{model}.tsv           per-hex posteriors  -> conc, neighbours, class shares
  {model}-model.tsv         gene x K counts     -> mass, eff_genes, lift, model territory
  xk_{model}.tsv            cross-K proxy       -> container stability (factor_xk.py first)
  partition assignments+geojson (Workstream A)  -> 45 labeled tissue-class masks

Deviations from the source bundle, stated where they bite:
  * recovery -> xk_min (cross-K proxy, VALIDATED on f192: spearman 0.907 vs true
    recovery, RP/NOISE AUC 1.000; bands >=0.60 stable / <0.30 low).
  * territory_top20 (measured in-situ counts) -> model_territory_top20 (model
    view: P(g|f) per-10k). The measured-vs-model cross-check (Bpifb1 trap) is
    therefore WEAKENED — lift-vs-territory contradictions within the model can
    still be checked, but not against raw counts. Report caveat required.
  * top_organs (14 hand ROIs) -> class_shares over the 45-class data-driven
    partition (68.6% of exported hex rows vs the original's 34%-coverage ROIs).
  * gp_* focus region -> --focus-classes mask (from the focus registry the
    profile declares, factor_evidence.focus_registry; REQUIRED — no built-in default).

Every size, floor and list length below (hotspot sizes, neighbour list length,
class-share floor, top-gene count, attractor count) and the default model /
partition inputs come from the declared dataset profile, module
factor_evidence (generalizable-gates sweep, docs/profiles.md). Without a
profile the build refuses (ProfileRequired) before reading any input.

Run:
  python3 scripts/factor_evidence.py --profile pup_xenium5k --model t18-f48
"""

import argparse
import gzip
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite.baseline import gate_tsv  # noqa: E402
from cartoagent_lite.domains import load_hex_table  # noqa: E402
from factor_xk import load_model  # noqa: E402

DP = "local/domain_partition"
# bundle format revision: bumped to 2 with the lift-background fix
# (2026-08-16). Consumers use the column's PRESENCE to detect a pre-fix
# bundle whose lift_top20 must not be trusted (review site banners it;
# the prompt emitter refuses it).
BUNDLE_REV = 2


def focus_default(prof):
    """Focus classes come from the per-dataset registry (arms.json) so the
    evidence build and the review site can never disagree about them.
    No hardcoded fallback: a stale copy here is exactly the disagreement
    this function exists to prevent. WHICH registry is the profile's
    factor_evidence.focus_registry (no profile -> ProfileRequired)."""
    path = profiles.load(prof).get("factor_evidence", "focus_registry")
    if os.path.exists(path):
        classes = json.load(open(path)).get("focus_classes")
        if classes:
            return ",".join(classes)
    raise SystemExit(f"focus_classes not found in {path} — run from the repo "
                     "root, or pass --focus-classes explicitly")


def load_alias(path):
    alias = {}
    if not os.path.exists(path):
        print(f"WARNING: {path} missing -- the alias column will be blank; stage it per "
              "docs/factor_vetting.md, Local inputs", file=sys.stderr)
    if os.path.exists(path):
        with open(path) as fh:
            fh.readline()
            for line in fh:
                if line.strip():
                    i, a = line.rstrip("\n").split("\t")[:2]
                    alias[int(i)] = a
    return alias


def hex_class_labels(assignments, geojson):
    """Per-hex final tissue-class label ('' = unassigned), via domain ids.
    Also returns the assignment coordinates so the caller can verify the
    positional join against the hex table (row count alone cannot detect a
    reordered export)."""
    gj = json.load(open(geojson))
    lab_of_dom = {f["properties"]["domain_id"]: f["properties"]["class_token"]
                  for f in gj["features"] if f["properties"]["level"] == "domain"}
    dat = np.loadtxt(gzip.open(assignments, "rt"), skiprows=1, usecols=(0, 1, 3))
    asg_xy, doms = dat[:, :2], dat[:, 2].astype(np.int32)
    labels = sorted(set(lab_of_dom.values()))
    idx_of = {l: i for i, l in enumerate(labels)}
    lut = np.full(max(lab_of_dom) + 1, -1, np.int32)
    for d, l in lab_of_dom.items():
        lut[d] = idx_of[l]
    hexlab = np.where(doms > 0, lut[np.clip(doms, 0, None)], -1)
    return hexlab, labels, asg_xy


def fmt_top(names, vals, k, fmt):
    idx = np.argsort(-vals)[:k]
    return ",".join(fmt(names[i], vals[i]) for i in idx)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--model", help="default: the profile's factor_evidence.default_model")
    ap.add_argument("--hex-tsv")
    ap.add_argument("--assignments",
                    help="default: the profile's factor_evidence.default_assignments")
    ap.add_argument("--geojson", help="default: the profile's factor_evidence.default_geojson")
    ap.add_argument("--xk", help="default local/factor_vetting/xk_<model>.tsv")
    ap.add_argument("--focus-classes", help="default: focus_classes from "
                    "data/factor_vetting/arms.json (required if unset)")
    ap.add_argument("--out", help="default data/factor_vetting/evidence_<model>.tsv")
    ap.add_argument("--accept-drift", metavar="REASON",
                    help="overwrite a committed evidence file this run does not "
                         "reproduce; the cell diff is printed and REASON echoed")
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)

    # every profile value is read here, before any input is opened
    # (docs/profiles.md rule 3): a missing key refuses at once
    prof = profiles.load(args.profile)
    FE = "factor_evidence"
    if args.model is None:
        args.model = prof.get(FE, "default_model")
    if args.assignments is None:
        args.assignments = prof.get(FE, "default_assignments")
    if args.geojson is None:
        args.geojson = prof.get(FE, "default_geojson")
    hot_min = prof.get(FE, "hotspot_min_hex")
    hot_div = prof.get(FE, "global_hotspot_divisor")
    fhot_frac = prof.get(FE, "focus_hotspot_frac")
    n_nb = prof.get(FE, "neighbour_list_len")
    share_floor = prof.get(FE, "class_share_floor")
    share_top = prof.get(FE, "class_share_top")
    n_genes = prof.get(FE, "top_genes")
    n_attr = prof.get(FE, "attractor_top_k")
    focus_classes = args.focus_classes or focus_default(prof)

    hex_tsv = args.hex_tsv or f"{DP}/hex_{args.model}.tsv"
    xk_path = args.xk or f"local/factor_vetting/xk_{args.model}.tsv"
    out = args.out or f"data/factor_vetting/evidence_{args.model}.tsv"
    os.makedirs(os.path.dirname(out), exist_ok=True)

    print(f"Loading {hex_tsv}", file=sys.stderr)
    xy, P, factor_ids, _ = load_hex_table(hex_tsv)
    N, K = P.shape
    genes, M = load_model(f"{DP}/{args.model}-model.tsv")
    genes = np.array(genes)
    if M.shape[1] != K:
        raise SystemExit(f"model has {M.shape[1]} factors, hex table {K}")
    alias = load_alias(f"{DP}/{args.model}-alias.tsv")

    xk = {}
    with open(xk_path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            xk[int(p[0])] = dict(zip(hdr[1:], p[1:]))
    # xk column names depend on the model (f48 -> xk_f96/xk_f192; f96 ->
    # xk_f48/xk_f192): take them from the xk file, never hardcode.
    xk_cols = [c for c in hdr[1:] if c.startswith("xk_") and c != "xk_min"]

    hexlab, labels, asg_xy = hex_class_labels(args.assignments, args.geojson)
    if len(hexlab) != N:
        raise SystemExit("assignments rows != hex rows")
    # positional join guard: same length is not same order — verify coordinates
    # row-for-row (rtol=0: a relative tolerance at large magnitudes would
    # tolerate whole-hex offsets and guard nothing). Flat atol on purpose:
    # both sides are the SAME float32 array — load_hex_table's xy and the
    # %.2f the assignments writer prints of it — so the true round-trip
    # deviation is <=0.005 at the shipped ~1e4 coordinate scale, and this
    # matches a2_tree.py's sibling guard over the same file pair. (An
    # adaptive np.spacing floor was tried in round 1.5 and retired in round
    # 2: at the coordinate scales where it would bite it also admits the
    # documented few-µm near-duplicate row swap — the thing being guarded.)
    # Stays in code (generalizable-gates sweep): an engineering tolerance of
    # this repo's own %.2f writer round-trip, not a dataset property.
    atol = 0.02
    if not np.allclose(xy, asg_xy, rtol=0, atol=atol):
        dev = float(np.abs(xy - asg_xy).max())
        raise SystemExit(f"assignments rows are not positionally aligned with "
                         f"{hex_tsv} (max coordinate deviation {dev:.2f}) — "
                         "the two exports differ in row order")
    focus_names = [c.strip() for c in focus_classes.split(",") if c.strip()]
    missing = [c for c in focus_names if c not in labels]
    if missing:
        raise SystemExit(f"focus classes not in partition: {missing}")
    focus = np.isin(hexlab, [labels.index(c) for c in focus_names])
    print(f"focus mask {focus.sum():,}/{N:,} hexes ({focus_classes})",
          file=sys.stderr)

    Pm = M / np.maximum(M.sum(0, keepdims=True), 1e-12)       # P(gene|factor)
    # lift background is the count-weighted dataset composition M.sum(1)/M.sum()
    # (verified against pmpoint's own TopGene_fc: count-weighted matches the
    # catalog's top-20 sets; the unweighted per-factor mean shipped earlier did
    # not — fixed 2026-08-16, evidence bundles built before then need a rebuild)
    bg = M.sum(1) / max(M.sum(), 1e-12)
    lift = Pm / np.maximum(bg[:, None], 1e-12)
    mass = M.sum(0) / M.sum()
    ent = -(Pm * np.log(np.maximum(Pm, 1e-300))).sum(0)
    effg = np.exp(ent)
    col_mean = P.mean(0)
    focus_mean = P[focus].mean(0)
    n_hot = max(hot_min, N // hot_div)
    n_fhot = max(hot_min, int(focus.sum() * fhot_frac))
    print(f"GATE factor_evidence hotspots: global {n_hot} of {N} hexes "
          f"(max(hotspot_min_hex={hot_min}, N // {hot_div})), focus {n_fhot} of "
          f"{int(focus.sum())} (max({hot_min}, {fhot_frac} x focus))", file=sys.stderr)
    n_hidden = 0  # class shares hidden by the class_share_floor, summed over factors

    # neighbour-attractor citation counts (per model x region, spec rule)
    cit_g = np.zeros(K, int)
    cit_f = np.zeros(K, int)

    rows = []
    for k in range(K):
        # P columns follow the hex table's LEXICAL column order; the model
        # matrix is numeric. Index model-derived arrays by the factor id, not
        # the loop position (the f48 anchor agent caught this misalignment).
        fid = int(factor_ids[k])
        hot = np.argpartition(-P[:, k], n_hot)[:n_hot]
        conc = P[hot, k].sum() / max(P[:, k].sum(), 1e-12)
        enr = P[hot].mean(0) / np.maximum(col_mean, 1e-12)
        enr[k] = -1
        nb_idx = np.argsort(-enr)[:n_nb]
        cit_g[nb_idx] += 1
        nb = ",".join(f"F{int(factor_ids[j])}:{enr[j]:.1f}" for j in nb_idx)

        fh_idx = np.where(focus)[0]
        fhot = fh_idx[np.argpartition(-P[focus, k], n_fhot)[:n_fhot]]
        fenr = P[fhot].mean(0) / np.maximum(focus_mean, 1e-12)
        fenr[k] = -1
        fnb_idx = np.argsort(-fenr)[:n_nb]
        cit_f[fnb_idx] += 1
        fnb = ",".join(f"F{int(factor_ids[j])}:{fenr[j]:.1f}" for j in fnb_idx)
        focus_enrich = P[focus, k].mean() / max(P[~focus, k].mean(), 1e-12)

        tot = max(P[:, k].sum(), 1e-12)
        shares = []
        for li, L in enumerate(labels):
            s = P[hexlab == li, k].sum() / tot
            if s > share_floor:
                shares.append((s, L))
            elif s > 0:
                n_hidden += 1
        un = P[hexlab == -1, k].sum() / tot
        cls = ",".join(f"{L}:{100 * s:.1f}%" for s, L in sorted(shares, reverse=True)[:share_top])
        cls += f",UNASSIGNED:{100 * un:.0f}%"

        x = xk[fid]
        rows.append([
            fid, alias.get(fid, ""),
            f"{mass[fid]:.6f}", *[x[c] for c in xk_cols], x["xk_min"],
            f"{effg[fid]:.0f}", f"{conc:.3f}", f"{focus_enrich:.2f}",
            fmt_top(genes, lift[:, fid], n_genes, lambda g, v: f"{g}:{v:.0f}x"),
            fmt_top(genes, Pm[:, fid], n_genes, lambda g, v: f"{g}:{1e4 * v:.0f}"),
            nb, fnb, cls, BUNDLE_REV,
        ])
    rows.sort(key=lambda r: r[0])
    print(f"GATE factor_evidence.class_share_floor={share_floor} "
          f"({profiles.provenance_class(prof.provenance(FE, 'class_share_floor'))}) hid "
          f"{n_hidden} non-zero factor x class shares from class_shares", file=sys.stderr)

    hdr = ["factor", "alias", "mass_frac", *xk_cols, "xk_min",
           "eff_genes", "conc_top1", "focus_enrich", "lift_top20",
           "model_territory_top20", "neighbours", "focus_neighbours",
           "class_shares", "bundle_rev"]
    # reproduce-before-write: the committed bundle is what the verdicts were
    # judged from — an unexplained mismatch here means the inputs or the code
    # drifted since then, and overwriting would erase the evidence of that.
    gate_tsv(out, hdr, rows, accept=args.accept_drift)
    # Write to a sidecar and self-check THAT, replacing the committed file
    # only after the check passes: the old order (truncating open, then
    # check) destroyed the committed baseline when the self-check aborted —
    # it fired live 2026-08-14, and gate + rerun then judged the wound.
    tmp = out + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in r) + "\n")

    # self-check the WRITTEN file: each row's top territory gene must equal the
    # model column argmax for that row's factor id — an independent re-join
    # that fails if model-derived columns ever drift from row identity again
    # (lexical hex columns vs numeric model columns; caught live 2026-08-14).
    with open(tmp) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            # index by header name, never position: the xk column count is
            # model-dependent, so a fixed offset silently shifts under --others
            f, top = int(p[0]), p[hdr.index("model_territory_top20")].split(",")[0].split(":")[0]
            want = genes[int(np.argmax(Pm[:, f]))]
            if top != want:
                raise SystemExit(f"SELF-CHECK FAIL row F{f}: territory top "
                                 f"{top!r} != model argmax {want!r} — "
                                 f"committed {out} untouched; bad build left "
                                 f"at {tmp}")
    os.replace(tmp, out)
    print(f"WROTE {out} ({len(rows)} factors)")
    print(f"self-check OK: {len(rows)} rows re-joined against model by id")

    att = sorted(range(K), key=lambda j: -int(cit_g[j]))[:n_attr]
    fat = sorted(range(K), key=lambda j: -int(cit_f[j]))[:n_attr]
    ap_ = os.path.join(os.path.dirname(out), f"attractors_{args.model}.tsv")
    with open(ap_, "w") as fh:
        fh.write("factor\tn_cited_global\tn_cited_focus\n")
        for j in range(K):
            fh.write(f"{int(factor_ids[j])}\t{cit_g[j]}\t{cit_f[j]}\n")
    print(f"WROTE {ap_}")
    print("top global attractors: " +
          ", ".join(f"F{int(factor_ids[j])}({cit_g[j]})" for j in att))
    print("top focus attractors:  " +
          ", ".join(f"F{int(factor_ids[j])}({cit_f[j]})" for j in fat))


if __name__ == "__main__":
    main()
