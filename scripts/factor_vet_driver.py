#!/usr/bin/env python3
# Provenance: adapted 2026-08-14 from earlier analysis code by the same author (not distributed).
#   A factor-annotation workflow script: CONTEXT block, anchor/annotator/verifier
#   prompts and JSON schemas ported; f48 lessons/anchors re-grounded on this
#   repo's own evidence; second_best_alias field added per user requirement).
#   Transform: adapt. Stdlib-only.
"""Factor-vetting driver: emit agent prompt files; merge agent JSON results.

  prompts --arm f48      annotate the 48-factor model (production arm)
  prompts --arm f96      de-novo naming arm (needs local/factor_vetting/
                         xk_t18-f96.tsv from `factor_xk.py --model t18-f96`)
  prompts --arm f192val  stratified 48-of-192 re-run on the PRIOR evidence
                         bundle — scores ported-prompt fidelity vs the prior
                         verdicts (agents never see those verdicts)
  merge   --arm <arm>    verifier-final TSVs (+ agreement stats for f192val)

Agents read evidence rows from disk via awk (never inlined); each writes its
JSON to local/factor_vetting/results/ and the driver validates on merge.

`prompts` needs a declared dataset profile (--profile NAME|PATH): the arms a
dataset has, the agent context prose (dataset description, reading rules,
calibration anchors with gene names and factor ids), the attractor list length,
the anchor-set mass floor, the stratified quota and the xk band edges are all
dataset evidence and live in data/profiles/<name>/factor_vet_driver.json and
factor_xk.json (generalizable-gates sweep, docs/profiles.md). Without a profile
`prompts` refuses (ProfileRequired). `merge` reads no gate and needs none.
"""

import argparse
import hashlib
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite import profiles  # noqa: E402

FV = "data/factor_vetting"
REF = "data/factor_vetting_reference"
LV = "local/factor_vetting"
VERDICTS = ["RELIABLE-PROGRAM", "REAL-BUT-UNSTABLE", "NOISE", "UNCERTAIN"]

ANN_SCHEMA = """{ "factors": [ {
  "factor": <int>,
  "current_alias": "<string>",
  "proposed_alias": "<string — name the PROGRAM where possible, not a distant
      reference cell type; at K=48 factors are mostly tissue/regional programs,
      so prefer tissue-level names over cell-type names unless the territory
      genes pin a cell type. Keep the current alias if it is already right.>",
  "second_best_alias": "<string — the genuinely competing alternative identity,
      NOT a softer rewording of proposed_alias. Empty string if nothing
      credible competes.>",
  "verdict": "RELIABLE-PROGRAM" | "REAL-BUT-UNSTABLE" | "NOISE" | "UNCERTAIN",
  "confidence": "high" | "medium" | "low",
  "evidence": "<string — cite SPECIFIC numbers: territory genes with per-10k
      values, neighbour factors with enrichments, xk/recovery, mass. State
      explicitly which lift genes the territory column contradicts.>",
  "focus_role": "<string — role in the focus region if any, from the focus
      columns; else 'none'>",
  "alias_change": <bool — true if proposed_alias differs materially>
} ] }"""

VER_SCHEMA = """{ "reviews": [ {
  "factor": <int>,
  "upheld": <bool — false whenever you find a real evidentiary problem>,
  "issue": "<string — the specific evidentiary error; empty if upheld>",
  "corrected_verdict": "RELIABLE-PROGRAM" | "REAL-BUT-UNSTABLE" | "NOISE" | "UNCERTAIN",
  "corrected_alias": "<string — final alias (= proposed if upheld)>",
  "corrected_second_best": "<string — final second-best (may be empty)>"
} ] }"""


def top_attractors(path, col, k):
    rows = []
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            rows.append((int(p[0]), int(p[col])))
    rows.sort(key=lambda r: -r[1])
    return ", ".join(f"F{f}({n} lists)" for f, n in rows[:k])


def xk_bands(bundle, stable_min, low_max):
    """Count stable/marginal/low factors from the bundle's own xk_min column —
    computed at emit time so the prompt can never assert a stale distribution.
    Band edges come from the profile (factor_xk.xk_stable_min / xk_low_max)."""
    stable = marginal = low = unmeasured = 0
    lows = []
    with open(bundle) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_xk, i_f = hdr.index("xk_min"), hdr.index("factor")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            x = float(p[i_xk]) if p[i_xk] else float("nan")
            if x != x:
                # NaN must not fall through to "marginal" — an unmeasured
                # stability is not a measured middling one (same rule as the
                # review card's band)
                unmeasured += 1
            elif x >= stable_min:
                stable += 1
            elif x < low_max:
                low += 1
                lows.append(f"F{p[i_f]}")
            else:
                marginal += 1
    return stable, marginal, low, lows, unmeasured


def awk_col(bundle, name):
    """1-based awk field index of a named column, read from the file's own
    header — fixed offsets silently shift when the xk column count changes."""
    with open(bundle) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
    return hdr.index(name) + 1


def _exact(v, fmt):
    """A number for an EXECUTABLE selector (awk): the short display form when it
    reads back as exactly v (0.6 -> "0.60", so the pup's prompts keep their
    bytes), else full precision (repr) — a rounded edge would move the band."""
    s = format(v, fmt)
    return s if float(s) == float(v) else repr(float(v))


def _bands(prof):
    """The xk band edges (declared once, in the profile's factor_xk fragment)
    and their two-decimal display form for the prose (s_txt, l_txt). Awk
    selectors use _exact(), never the display form."""
    stable = prof.get("factor_xk", "xk_stable_min")
    low = prof.get("factor_xk", "xk_low_max")
    return stable, low, f"{stable:.2f}", f"{low:.2f}"


def f48_context(prof):
    prof = profiles.load(prof)
    tmpl = prof.get("factor_vet_driver", "context_f48")
    k = prof.get("factor_vet_driver", "attractor_top_k")
    stable, low, s_txt, l_txt = _bands(prof)
    ag = top_attractors(f"{FV}/attractors_t18-f48.tsv", 1, k)
    af = top_attractors(f"{FV}/attractors_t18-f48.tsv", 2, k)
    ns, nm, nl, lows, nu = xk_bands(f"{FV}/evidence_t18-f48.tsv", stable, low)
    band_line = (f"In THIS f48 bundle: {ns}/{ns + nm + nl + nu} factors are xk-stable; "
                 + (f"{nm} marginal; " if nm else "")
                 + (f"{nu} unmeasured (blank xk_min); " if nu else "")
                 + (f"only {' and '.join(lows)} are xk-low." if nl else "none are xk-low."))
    focus = json.load(open(f"{FV}/arms.json"))
    focus_txt = ", ".join(focus.get("focus_classes", []))
    focus_label = focus.get("focus_label", "focus")
    return tmpl.format(FV=FV, ag=ag, af=af, band_line=band_line,
                       focus_label=focus_label, focus_txt=focus_txt,
                       xk_stable=s_txt, xk_low=l_txt)


def write_xmatch_f96():
    """Cross-K orientation table: each f96 factor's best f48 match (VETTED
    verdict+alias) and best f192 match (prior verified alias). The K=96 model
    has NO aliases — this is the naming prior, used openly (not a held-out
    baseline; composition of vetted knowledge is the intended workflow)."""
    xk_path = f"{LV}/xk_t18-f96.tsv"
    if not os.path.exists(xk_path):
        raise SystemExit(f"{xk_path} missing — run `python3 scripts/factor_xk.py "
                         "--model t18-f96` first (it is gitignored, so a "
                         "transferred checkout must regenerate it)")
    v48 = {int(r.split("\t")[0]): (r.split("\t")[1], r.split("\t")[2])
           for r in open(f"{FV}/verdicts_f48.tsv").read().rstrip().split("\n")[1:]}
    v192 = {}
    with open(f"{REF}/prior_verdicts_f192.tsv") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            v192[int(p[0])] = (p[1], p[2] or p[3])
    out = f"{LV}/xmatch_f96.tsv"
    with open(out, "w") as ofh, open(f"{LV}/xk_t18-f96.tsv") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i48, a48 = hdr.index("xk_f48"), hdr.index("xkarg_f48")
        i192, a192 = hdr.index("xk_f192"), hdr.index("xkarg_f192")
        ofh.write("factor\txk_f48\tf48_match\tf48_verdict\tf48_alias\t"
                  "xk_f192\tf192_match\tf192_verdict\tf192_alias\n")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            m48, m192 = int(p[a48]), int(p[a192])
            ofh.write(f"{p[0]}\t{p[i48]}\tF{m48}\t{v48[m48][0]}\t{v48[m48][1]}\t"
                      f"{p[i192]}\tF{m192}\t{v192[m192][0]}\t{v192[m192][1]}\n")
    return out


def f96_context(prof):
    prof = profiles.load(prof)
    tmpl = prof.get("factor_vet_driver", "context_f96")
    k = prof.get("factor_vet_driver", "attractor_top_k")
    stable, low, s_txt, l_txt = _bands(prof)
    ag = top_attractors(f"{FV}/attractors_t18-f96.tsv", 1, k)
    af = top_attractors(f"{FV}/attractors_t18-f96.tsv", 2, k)
    ns, nm, nl, _, nu = xk_bands(f"{FV}/evidence_t18-f96.tsv", stable, low)
    return tmpl.format(FV=FV, LV=LV, ag=ag, af=af, ns=ns, nm=nm, nl=nl,
                       n_total=ns + nm + nl + nu,
                       nu_note=f", {nu} unmeasured" if nu else "",
                       xk_stable=s_txt, xk_low=l_txt)


def f192val_context(prof):
    prof = profiles.load(prof)
    return prof.get("factor_vet_driver", "context_f192val").format(REF=REF)


def stratified_sample(prof):
    """Deterministic sample spanning prior verdict classes; the per-class
    quota is the profile's factor_vet_driver.stratified_quota (pup: 48)."""
    want = profiles.load(prof).get("factor_vet_driver", "stratified_quota")
    by = {}
    with open(f"{REF}/prior_verdicts_f192.tsv") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            by.setdefault(p[1], []).append(int(p[0]))
    picked = []
    for v, n in want.items():
        pool = sorted(by[v])
        step = max(1, len(pool) // n)
        picked += pool[::step][:n]
    if len(picked) != sum(want.values()):
        raise SystemExit(f"stratified sample came up short: {len(picked)} != "
                         f"{sum(want.values())} (a prior-verdict class has too "
                         "few members)")
    return sorted(picked)


def awk_for(ids, bundle):
    cond = " || ".join(f"$1=={i}" for i in ids)
    return f"awk -F'\\t' 'NR==1 || {cond}' {bundle}"


def anchor_prompt(arm, ctx_path, bundle, sel_awk):
    return (NO_PEEK if arm == "f192val" else "") + f"""Read the shared CONTEXT first: {ctx_path}

TASK: Establish the validated ANCHOR SET — the factors whose annotation is trustworthy enough to anchor
interpretation of the rest.

Select the high-mass stable factors:  {sel_awk}
For each, check whether its CURRENT alias is consistent with its territory column and its neighbours.
Flag any whose alias is contradicted by the evidence.

Write your output to {LV}/results/anchor_{arm}.md as: a concise list (factor, current alias, SUPPORTED
or CONTRADICTED by territory evidence, corrected name where contradicted) followed by a 10-line summary
of the major tissue neighbourhoods present (which factor clusters correspond to which tissues) — the
annotators will use this as the map to anchor against. Your final message: 3-line summary only.
"""


NO_PEEK = f"""
STRICT ISOLATION: do NOT read, grep, or open {REF}/prior_verdicts_f192.tsv,
{REF}/ANNOTATION_REPORT.md, {REF}/xk_validation_f192.tsv, or anything under
{FV}/ — this arm measures YOUR independent judgment against a held-out
baseline; touching any prior-verdict artifact invalidates the run. Work ONLY
from the files this prompt names.
"""


def annotate_prompt(arm, ctx_path, bundle, ids, batch, organ=""):
    organ_line = f"Companion context table (read it): {organ}\n" if organ else ""
    return (NO_PEEK if arm == "f192val" else "") + f"""Read the shared CONTEXT first: {ctx_path}
Then the anchor map: {LV}/results/anchor_{arm}.md

TASK: Annotate these {len(ids)} factors: {",".join(str(i) for i in ids)}

Read your rows:  {awk_for(ids, bundle)}
{organ_line}
For EACH factor decide a verdict, a proposed (best) alias, and a second-best alias, following the
CRITICAL LESSONS exactly:
  - read the territory column FIRST; treat lift_top20 as a hypothesis to be checked against it
  - use neighbours and the conditional focus/gp neighbours as the primary reality check
  - do NOT equate low container-stability with noise; NOISE requires BOTH an unstable container AND
    no coherent neighbourhood (attractor-only company does not count as coherent)
  - name the PROGRAM rather than a distant reference cell type where the evidence supports it
  - second_best_alias = a genuinely competing identity, not a softer rewording; empty if none
Cite concrete numbers in the evidence field. Be willing to say UNCERTAIN.

Write STRICT JSON (no markdown fences, no commentary) to {LV}/results/ann_{arm}_b{batch}.json with
exactly this shape:
{ANN_SCHEMA}
Your final message: 3-line summary only (counts per verdict, notable alias changes).
"""


def verify_prompt(arm, ctx_path, bundle, ids, batch, stage_check):
    return (NO_PEEK if arm == "f192val" else "") + f"""Read the shared CONTEXT first: {ctx_path}

TASK: ADVERSARIALLY VERIFY proposed annotations for factors {",".join(str(i) for i in ids)}.
Your job is to REFUTE, not to agree. Default to flagging when the evidence does not clearly support
the claim.

Proposed annotations to verify: read {LV}/results/ann_{arm}_b{batch}.json
Re-read the underlying evidence YOURSELF:  {awk_for(ids, bundle)}

Check each for these specific failure modes:
  a) annotation built on lift genes that the territory column shows are essentially absent
  b) NOISE called merely because container stability is low, when the neighbourhood is coherent
  c) RELIABLE-PROGRAM claimed when the company is attractor-only or biologically unrelated
  d) focus/growth-plate role asserted from the enrichment ratio alone without conditional-neighbour support
  e) proposed alias not actually supported by the territory genes cited
  f) {stage_check}
  g) second_best_alias that is a rewording of the best alias rather than a competing identity
Set upheld=false whenever you find a real evidentiary problem, and give corrected values.

Write STRICT JSON (no markdown fences) to {LV}/results/ver_{arm}_b{batch}.json with exactly this shape:
{VER_SCHEMA}
Your final message: 3-line summary only (n upheld / n corrected, class disagreements).
"""


def synth_prompt(arm, focus_role, unassigned_caveat):
    return f"""TASK: Synthesise the final factor-vetting report for arm {arm}.

Inputs (read all):
  {FV}/verdicts_{arm}.tsv            merged verifier-final verdicts
  {LV}/results/anchor_{arm}.md       anchor map
  docs/factor_vetting.md             the workflow's stated caveats (esp. model-territory degradation)

Produce a markdown report at {LV}/REPORT_{arm}.md with:
1. HEADLINE COUNTS per verdict class, and how many alias changes survived verification.
2. ALIAS CHANGES TABLE — factor | current | best alias | second-best | verdict | one-line evidence.
   Only verifier-upheld material changes, sorted by mass descending.
3. REAL-BUT-UNSTABLE factors — what program each appears to be, where it lives.
4. NOISE — with the evidence (unstable container AND incoherent/attractor-only company).
5. FOCUS-REGION SECTION — every factor with a {focus_role} role, grouped: core cartilage,
   bone/resorption, niche/signalling, cross-tissue programs projecting in.
6. FLAGGED FOR HUMAN REVIEW — annotator-verifier class disagreements, low confidence, open identities.
7. CAVEATS — state plainly: model-view territory (no measured in-situ counts), xk is a validated
   proxy not recovery, {unassigned_caveat} (class shares are
   fractions of the factor's TOTAL mass — UNASSIGNED is one of the buckets), aliases pending human review before
   any upload.
Be rigorous and concise. Do not inflate confidence. Where evidence is thin, say so.
Your final message: 3-line summary only.
"""


def emit_prompts(arm, prof):
    # every profile value is read before anything is written (docs/profiles.md
    # rule 3): a dataset with no profile, or one that does not declare this
    # arm, refuses here with nothing on disk
    prof = profiles.load(prof)
    arms = prof.get("factor_vet_driver", "arms")
    if arm not in arms:
        raise SystemExit(f"arm {arm!r} is not declared by profile {prof.name!r} "
                         f"(factor_vet_driver.arms = {arms}) — the vetting arms "
                         "are dataset evidence; declare the arm in the profile")
    mass_min = prof.get("factor_vet_driver", "anchor_mass_frac_min")
    stage_check = prof.get("factor_vet_driver", "verify_stage_check")
    focus_role = prof.get("factor_vet_driver", "synth_focus_role")
    unassigned_caveat = prof.get("factor_vet_driver", "synth_unassigned_caveat")
    prof.get("factor_vet_driver", "context_" + arm)       # read up front: refuse early
    prof.get("factor_vet_driver", "attractor_top_k")
    stable, _, _, _ = _bands(prof)
    s_txt, m_txt = _exact(stable, ".2f"), _exact(mass_min, "g")   # executable selectors: exact, not rounded
    os.makedirs(f"{LV}/prompts", exist_ok=True)
    os.makedirs(f"{LV}/results", exist_ok=True)
    if arm == "f48":
        ctx, bundle, organ = f48_context(prof), f"{FV}/evidence_t18-f48.tsv", ""
        batches = [list(range(0, 24)), list(range(24, 48))]
        cx, cm = awk_col(bundle, "xk_min"), awk_col(bundle, "mass_frac")
        sel = f"awk -F'\\t' 'NR==1 || (${cx}+0>={s_txt} && ${cm}+0>={m_txt})' {bundle}"
    elif arm == "f96":
        xm = write_xmatch_f96()
        print(f"WROTE {xm}")
        ctx, bundle = f96_context(prof), f"{FV}/evidence_t18-f96.tsv"
        organ = xm  # per-factor cross-K orientation rides the organ slot
        batches = [list(range(i, i + 24)) for i in range(0, 96, 24)]
        cx, cm = awk_col(bundle, "xk_min"), awk_col(bundle, "mass_frac")
        sel = f"awk -F'\\t' 'NR==1 || (${cx}+0>={s_txt} && ${cm}+0>={m_txt})' {bundle}"
    elif arm == "f192val":
        ctx, bundle = f192val_context(prof), f"{REF}/evidence_bundle.tsv"
        organ = f"{REF}/organ_minor_factors.tsv"
        ids = stratified_sample(prof)
        batches = [ids[:24], ids[24:]]
        cl, cm = awk_col(bundle, "label"), awk_col(bundle, "mass_frac")
        sel = f"awk -F'\\t' 'NR==1 || (${cl}==\"RELIABLE\" && ${cm}+0>={m_txt})' {bundle}"
    else:
        raise SystemExit(f"unknown arm {arm}")
    if arm in ("f48", "f96"):
        # the context prose documents the columns BY POSITION — refuse to emit
        # prompts whose numbered column list would lie about the bundle on disk
        # (the xk column pair's order comes from the xk file, and a reordered
        # rebuild must fail here, not mislead the agents)
        # bundle_rev is the staleness marker factor_evidence stamps since the
        # lift-background fix — a pre-fix bundle must refuse here, not feed
        # agents a lift column the errata retired
        want = ["factor", "alias", "mass_frac", "xk_f96", "xk_f192", "xk_min",
                "eff_genes", "conc_top1", "focus_enrich", "lift_top20",
                "model_territory_top20", "neighbours", "focus_neighbours",
                "class_shares", "bundle_rev"]
        with open(bundle) as fh:
            got = fh.readline().rstrip("\n").split("\t")
        if got[:6] == ["factor", "alias", "mass_frac", "xk_f48", "xk_f192",
                       "xk_min"]:
            want[3] = "xk_f48"  # the f96 bundle's other-K pair
        if got != want:
            raise SystemExit(f"{bundle} header does not match the column list "
                             f"documented in the context prose:\n  got  {got}\n"
                             f"  want {want}\nfix the prose or the bundle "
                             "before emitting prompts. If the bundle is the "
                             "committed 14-column one missing bundle_rev, it "
                             "predates the lift-background fix: rebuild it "
                             "with scripts/factor_evidence.py (needs the "
                             "per-hex tables — see docs/factor_vetting.md, Local inputs); "
                             "editing the prose around a stale bundle is the "
                             "wrong remedy")
    # batch manifest: merge validates its results against this, so a missing
    # or truncated agent batch can never silently become "all batches done".
    # The bundle digest pins the evidence CONTENT these prompts were emitted
    # from: after a rebuild, results produced against the old bundle carry
    # the same factor ids, and ids alone would merge them cleanly.
    with open(bundle, "rb") as fh:
        bundle_sha = hashlib.sha256(fh.read()).hexdigest()
    with open(f"{LV}/results/expected_{arm}.json", "w") as fh:
        json.dump({"batches": {str(i + 1): b for i, b in enumerate(batches)},
                   "bundle": bundle, "bundle_sha256": bundle_sha}, fh)
    ctx_path = f"{LV}/prompts/context_{arm}.md"
    open(ctx_path, "w").write(ctx)
    open(f"{LV}/prompts/anchor_{arm}.md", "w").write(
        anchor_prompt(arm, ctx_path, bundle, sel))
    for i, ids in enumerate(batches, 1):
        open(f"{LV}/prompts/annotate_{arm}_b{i}.md", "w").write(
            annotate_prompt(arm, ctx_path, bundle, ids, i, organ))
        open(f"{LV}/prompts/verify_{arm}_b{i}.md", "w").write(
            verify_prompt(arm, ctx_path, bundle, ids, i, stage_check))
    if arm in ("f48", "f96"):
        open(f"{LV}/prompts/synthesize_{arm}.md", "w").write(
            synth_prompt(arm, focus_role, unassigned_caveat))
    print(f"WROTE {LV}/prompts/*_{arm}*.md  (batches: "
          + "; ".join(f"b{i + 1}={len(b)}" for i, b in enumerate(batches)) + ")")


def flat(x):
    """One-line TSV field: tabs, newlines AND carriage returns become spaces —
    a bare \\r written through untranslated splits the row on read."""
    return re.sub(r"[\t\r\n]+", " ", str(x))


def final_fields(a, v):
    """The verifier-override rule, in ONE place (it was previously written three
    times inline): overturned -> verifier's corrected value, falling back to the
    annotator's when the verifier OMITTED the field; upheld -> annotator's.

    corrected_second_best is the one field where "" is a real correction (the
    schema says it may be empty: a rejected rewording is cleared, not replaced),
    so only a MISSING key falls back — `or` would resurrect the rejected value.
    corrected_alias keeps the `or`: an empty alias is never valid (merge aborts
    on it), so blank and missing mean the same thing there."""
    if not v["upheld"]:
        alias = v.get("corrected_alias") or a["proposed_alias"]
        if "corrected_second_best" in v:
            second = v["corrected_second_best"]
        else:
            second = a.get("second_best_alias", "")
    else:
        alias = a["proposed_alias"]
        second = a.get("second_best_alias", "")
    return alias, second


def merge(arm):
    exp_path = f"{LV}/results/expected_{arm}.json"
    if not os.path.exists(exp_path):
        raise SystemExit(f"{exp_path} missing — re-run `prompts --arm {arm}` "
                         "(it writes the batch manifest merge validates against)")
    man = json.load(open(exp_path))
    expected = {int(b): set(ids) for b, ids in man["batches"].items()}
    # staleness the factor-id equality below cannot see: the bundle changed
    # after prompts were emitted, so the results answer an evidence file that
    # no longer exists. Content (the digest) is the ONLY honest signal — an
    # mtime "results older than manifest" check was tried in round 2 and
    # retired in round 3: scp/cp scramble mtimes on the documented transfer
    # flow, and re-emitting prompts over an UNCHANGED bundle regenerates
    # identical prompts, so older results are still valid in that case.
    if "bundle_sha256" not in man:
        raise SystemExit(f"{exp_path} predates the bundle-digest manifest — "
                         f"re-run `prompts --arm {arm}` and redo the batches "
                         "against the fresh prompts")
    with open(man["bundle"], "rb") as fh:
        now_sha = hashlib.sha256(fh.read()).hexdigest()
    if now_sha != man["bundle_sha256"]:
        raise SystemExit(
            f"{man['bundle']} changed since prompts were emitted (sha256 "
            f"{now_sha[:12]} vs manifest {man['bundle_sha256'][:12]}) — these "
            f"results were produced against a different evidence bundle; "
            f"re-run `prompts --arm {arm}` and redo the batches")
    anns, vers = {}, {}
    for b in sorted(expected):
        ann_p, ver_p = (f"{LV}/results/ann_{arm}_b{b}.json",
                        f"{LV}/results/ver_{arm}_b{b}.json")
        for path, store, key in ((ann_p, anns, "factors"), (ver_p, vers, "reviews")):
            if not os.path.exists(path):
                raise SystemExit(f"missing batch result {path} — the {arm} run "
                                 "is incomplete, not finished")
            for item in json.load(open(path))[key]:
                f = int(item["factor"])
                if f in store:
                    raise SystemExit(f"duplicate record for F{f} in {path}")
                store[f] = item
    for name, store in (("annotator", anns), ("verifier", vers)):
        want = set().union(*expected.values())
        if set(store) != want:
            raise SystemExit(f"{name} factor set != manifest: missing "
                             f"{sorted(want - set(store))}, extra "
                             f"{sorted(set(store) - want)}")
    if not anns:
        raise SystemExit(f"no results for arm {arm}")

    # validate EVERY record before writing anything: a late malformed result
    # must refuse the merge, never leave a truncated verdicts table behind
    lines = []
    for f in sorted(anns):
        a, v = anns[f], vers[f]
        if v.get("corrected_verdict") not in VERDICTS:
            raise SystemExit(f"F{f}: bad verdict {v.get('corrected_verdict')!r}")
        if type(v.get("upheld")) is not bool:
            # JSON type drift: the string "false" is truthy and would record a
            # verifier correction as upheld
            raise SystemExit(f"F{f}: verifier 'upheld' must be a JSON boolean, "
                             f"got {v.get('upheld')!r}")
        if v["upheld"] and v["corrected_verdict"] != a["verdict"]:
            raise SystemExit(f"F{f}: upheld=true but corrected_verdict "
                             f"{v['corrected_verdict']!r} != annotator "
                             f"{a['verdict']!r} — an agreement cannot change "
                             "the verdict")
        final_alias, second = final_fields(a, v)
        if not final_alias:
            raise SystemExit(f"F{f}: no alias from verifier or annotator")
        dis = int(a["verdict"] != v["corrected_verdict"])
        row = [f, v["corrected_verdict"], final_alias, second,
               a.get("confidence", ""), int(v["upheld"]), dis,
               v.get("issue", ""), a.get("evidence", ""),
               a.get("current_alias", "")]
        lines.append("\t".join(flat(x) for x in row))

    os.makedirs(FV, exist_ok=True)
    out = f"{FV}/verdicts_{arm}.tsv"
    tmp = out + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("factor\tverdict\tbest_alias\tsecond_best_alias\tconfidence\t"
                 "upheld\tclass_disagreement\tissue\tevidence\tcurrent_alias\n")
        fh.write("\n".join(lines) + "\n")
    os.replace(tmp, out)
    print(f"WROTE {out} ({len(anns)} factors)")

    ap_ = f"{FV}/proposed_alias_{arm}.tsv"
    with open(ap_, "w") as fh:
        fh.write("index\talias\n")
        for f in sorted(anns):
            alias, _ = final_fields(anns[f], vers[f])
            fh.write(f"{f}\t{flat(alias)}\n")
    print(f"WROTE {ap_}")

    counts = {}
    for f in anns:
        cv = vers[f]["corrected_verdict"]
        counts[cv] = counts.get(cv, 0) + 1
    n_dis = sum(1 for f in anns if anns[f]["verdict"] != vers[f]["corrected_verdict"])
    n_over = sum(1 for f in anns if not vers[f]["upheld"])
    print(f"verdicts: {counts}; verifier corrections {n_over}/{len(anns)}; "
          f"class disagreements {n_dis}")

    if arm == "f192val":
        prior = {}
        with open(f"{REF}/prior_verdicts_f192.tsv") as fh:
            fh.readline()
            for line in fh:
                p = line.rstrip("\n").split("\t")
                prior[int(p[0])] = p[1]
        agree = conf = 0
        cells = {}
        for f in anns:
            got = vers[f]["corrected_verdict"]
            exp = prior[f]
            cells[(exp, got)] = cells.get((exp, got), 0) + 1
            agree += got == exp
        print(f"AGREEMENT vs prior verdicts: {agree}/{len(anns)} "
              f"({100 * agree / len(anns):.0f}%)")
        for (e, g), n in sorted(cells.items(), key=lambda kv: -kv[1]):
            mark = "" if e == g else "  <-- MISMATCH"
            print(f"  prior={e:18s} ported={g:18s} n={n}{mark}")
        with open(f"{FV}/agreement_{arm}.tsv", "w") as fh:
            fh.write("factor\tprior\tported\tagree\tbest_alias\n")
            for f in sorted(anns):
                got = vers[f]["corrected_verdict"]
                al, _ = final_fields(anns[f], vers[f])
                fh.write(f"{f}\t{prior[f]}\t{got}\t{int(got == prior[f])}\t{flat(al)}\n")
        print(f"WROTE {FV}/agreement_{arm}.tsv")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["prompts", "merge"])
    ap.add_argument("--arm", required=True, choices=["f48", "f96", "f192val"])
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)
    if args.cmd == "prompts":
        emit_prompts(args.arm, args.profile)
    else:
        merge(args.arm)


if __name__ == "__main__":
    main()
