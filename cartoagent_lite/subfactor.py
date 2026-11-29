#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-18 for the spatial annotation loop (step 10: combine / sub-factorize the
#   fine programs, with the dependent fine domains and labels marked stale). No dataset value, program id or K: the programs,
#   K_child and seeds are always arguments, and the fits run through the injectable fitter cartoagent_lite.peel uses. See
#   PROVENANCE.tsv.
"""subfactor — combine fine programs under one parent label, or refit the hexagons a program set dominates at a child K
(sub-factorize), and mark stale every fine domain and label that depended on the changed programs. It never relabels a
dependent: a stale label keeps its text and the next naming round (step 5) re-tags it. Programs are the fine model's (the
annotview build's `programs`); the domain-seed consensus factors (K_low) are not handled here.

  1 inputs      an annotview build (<view>/<name>.json and labels_<name>.json, read with annotview's loaders: another build
                refuses) and a lineage file <out>/lineage_<name>.json = {"name", "build", "ops": [...]} (created on the first
                op; another name or build refuses). Program ids must be programs of the build, given once each
  2 combine     >= 2 programs and a parent label (a person's choice): one annotview pass sets each program's label to the
                parent (history and prev keep the old names; confidence `combined`, evidence `subfactor C<n>: programs [..]
                -> <label>`). Bookkeeping only: no fit, no hexagon moves. A program already in an earlier combine group refuses,
                and so does a label or note holding '|' (the evidence parts are split on " | ")
  3 subset      sub-factorize: the hexagons dominated by the program set = in tissue (the build's `inn`) and top program
                (the build's `top`, the fine model's argmax) in the set. The hex file must be the build's frame: as many rows
                as the build and every x / y equal to the build's (float32, as annotview stores them), and its meta's n_units
                (when given) that row count, else refused (another hex build). Fewer than MIN_ROWS (the profile's
                subfactor.min_rows) hexagons refuse.
                qc_checks.apply_mask writes the subset as a punkst prep (hex lines in order, meta n_units updated)
  4 fit         fit(hex, meta, features, K_child, seed, prefix) -> results.tsv once per seed (>= 2 distinct seeds; default 1 2
                3), the signature cartoagent_lite.peel's loop uses (peel.punkst_fit from the CLI; a mock in tests), seeds run side by
                side as peel.seed_workers allows. Each results file is read on the subset rows by peel.labels_on (keys and
                coordinates); more than MISSING_MAX (the profile's subfactor.missing_max) of the rows without a result
                refuses. <prefix>.model.tsv must sit
                beside it with factor columns 0..K_child-1 and the same genes in every seed. fit id = a hash of the build,
                programs, K_child, the seed set (sorted: the same seeds in another order are the same fits), the subset's hex
                keys and the features file: one fit id is recorded once (a repeat refuses; punkst_fit reuses an existing
                results.tsv, so a CLI rerun into a new --out replays the fits)
  5 children    the reference seed's (the first seed's) factors are the children <op>.<j>: argmax share of the subset rows,
                top and specific genes (annotview.gene_tables: share and log2 fold on the raw beta), and their partners in
                the other seeds (qc_checks.seed_stability, every child kept: partner, cosine, n_seeds, stable at
                the profile's qc_checks.program_cos_min). Seed agreement = kit.adjusted_rand of the argmax over every seed pair on the rows both
                seeds kept (ari_mean, ari_min). The lineage op records parents -> children with fit id, seeds and K_child
  6 stale       the dependents of the changed programs: the programs themselves (sub-factorize only: their name covers
                what is now split), every fine domain of a changed program (`fine_domains[].program`), and every region
                (each layer) whose evidence lists a changed program in its program mix with a share >= --min-share (default
                0: any listed) or holds a stale fine domain. Factor (K_low) labels do not depend on programs. A labelled
                dependent gets an annotview pass with the SAME label text, confidence `stale` and its previous evidence
                followed by ` | stale: subfactor <op>: <reason>; re-tag` (its cited genes and declared term stay readable to
                the gate and the factor catalog; history kept, no prev: the label did not change). annotview refuses an
                empty label, so an unlabelled dependent is listed in the op's `unlabelled` instead. An item is stale while
                its confidence is `stale`; the next pass that labels it clears it
  7 write       every refusal comes before the first write (sub-factorize: before the subset and the fits; after the fits,
                every results file is checked before any label or lineage write). Then the labels pass, then the lineage.
                --dry-run reports the subset size and the dependents and writes nothing

The children enter an annotview build only when someone builds one with a child model; the parent build and its labels
stay valid (sub-factorizing changes neither the fine model, nor `top`, nor the fine domains).

Dataset profile (docs/profiles.md; user ruling 2026-10-27 "profile, not default"; docs/generalizable_gates.md): MIN_ROWS (50),
MISSING_MAX (1 %) and K_TOP (8 genes per child) are no longer module defaults; they are the profile's subfactor.min_rows,
subfactor.missing_max and subfactor.child_top_genes, and the children's stable label reads qc_checks.program_cos_min /
seeds_min from the same profile. An explicit argument / flag wins. With no profile, sub-factorize refuses (ProfileRequired)
before the subset is written; combine and stale read no dataset value and need no profile. Kept in code, with no number:
the subset definition (in tissue AND top program in the set: hexagons where a program is present but not top are not
refitted; the GATE line on stderr counts what it keeps of the in-tissue rows) and the reference seed (the smallest seed's
factors are the children). The seed list 1 2 3 is a run parameter (CLI default), not a gate.

Usage:
  python -m cartoagent_lite.subfactor combine --view DIR --name NAME --programs 3 7 --label TEXT --pass 4 --out SUBDIR \\
      [--note TEXT] [--min-share 0] [--dry-run]
  python -m cartoagent_lite.subfactor subfactorize --view DIR --name NAME --programs 3 --k 4 [--seeds 1 2 3] --hex hex.txt \\
      --meta hex.json --features features.tsv --pass 4 --out SUBDIR --profile NAME|PATH [--punkst punkst] [--threads 4] \\
      [--min-rows N] [--note TEXT] [--min-share 0] [--dry-run]
  python -m cartoagent_lite.subfactor stale --view DIR --name NAME [--out SUBDIR] [--fail-if-stale]
"""
import argparse
import functools
import hashlib
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from cartoagent_lite import profiles  # noqa: E402

TOOL = "subfactor"
STALE = "stale"                  # confidence of a dependent label awaiting re-tagging
COMBINED = "combined"            # confidence of a program label set by a combine
# MIN_ROWS (50), MISSING_MAX (0.01) and K_TOP (8) moved to the dataset profile's subfactor fragment (min_rows, missing_max,
# child_top_genes; module docstring). subfactor reads none of them from code.
MOD = "subfactor"
SEEDS = (1, 2, 3)                # a run parameter (which RNG seeds), not a gate: the CLI default, always overridable
UNLABELLED = "(unlabelled)"


def _setting(explicit, profile, key):
    """An explicit argument wins; else the profile's subfactor.<key>; neither refuses (ProfileRequired). No built-in default."""
    if explicit is not None:
        return explicit
    return profiles.load(profile).get(MOD, key)


# ---------------------------------------------------------------------------------------------------- 1 inputs ----------
def _decode(s, t):
    from cartoagent_lite.annotview import _unb64
    return _unb64(s, t)


def program_ids(doc, programs, least=1):
    """Sorted int program ids, each a program of the build, given once, at least `least`. Else ValueError."""
    ps = list(programs)
    if any(isinstance(p, bool) for p in ps):
        raise ValueError(f"programs {ps!r}: integers")
    try:
        ints = [int(p) for p in ps]
    except (TypeError, ValueError):
        raise ValueError(f"programs {ps!r}: integers") from None
    errs = []
    if len(ints) < least:
        errs.append(f"{len(ints)} program(s) given, at least {least} needed")
    if len(set(ints)) != len(ints):
        errs.append(f"repeated program(s) {sorted({p for p in ints if ints.count(p) > 1})}")
    bad = sorted({p for p in ints if str(p) not in doc["programs"]})
    if bad:
        errs.append(f"program(s) {bad} are not programs of build {doc['build']!r} (0..{len(doc['programs']) - 1})")
    if errs:
        raise ValueError("; ".join(errs))
    return sorted(ints)


def load_lineage(out_dir, name, build):
    """<out>/lineage_<name>.json, or a fresh {"name", "build", "ops": []}; another name or build refuses."""
    p = os.path.join(out_dir, f"lineage_{name}.json")
    if not os.path.isfile(p):
        return p, dict(name=name, build=build, ops=[])
    with open(p) as fh:
        L = json.load(fh)
    if not isinstance(L, dict) or not isinstance(L.get("ops"), list):
        raise ValueError(f"{p}: not a lineage file ({{'name', 'build', 'ops'}})")
    if L.get("name") != name or L.get("build") != build:
        raise ValueError(f"{p}: lineage of {L.get('name')!r} build {L.get('build')!r}, this data is {name!r} build {build!r}: "
                         f"program ids differ between builds; use another --out")
    return p, L


def _next_id(lin, prefix):
    return f"{prefix}{1 + sum(1 for o in lin['ops'] if str(o.get('op', '')).startswith(prefix))}"


def _cur_label(L, kind, i):
    e = L["labels"].get(kind, {}).get(str(i))
    return e.get("label") if isinstance(e, dict) and str(e.get("label") or "").strip() else None


# ---------------------------------------------------------------------------------------------------- 6 stale -----------
def dependents(doc, programs, include_programs, min_share=0.0):
    """{kind: {id: reason}} of the items depending on `programs` (module docstring, step 6), ids as strings, in id order."""
    ch = {int(p) for p in programs}
    out = {}
    if include_programs:
        out["program"] = {str(p): f"program {p} changed" for p in sorted(ch)}
    dom = {}
    for d in doc["fine_domains"]:
        if int(d["program"]) in ch:
            dom[str(d["id"])] = f"fine domain of program {int(d['program'])}"
    if dom:
        out["domain"] = dict(sorted(dom.items(), key=lambda t: int(t[0])))
    prog_of = {str(d["id"]): int(d["program"]) for d in doc["fine_domains"]}
    for layer, R in doc["regions"].items():
        ent = {}
        for r, e in R.items():
            why = [f"lists program {int(p)} (share {float(s):.3g})" for p, s in e.get("programs", [])
                   if int(p) in ch and float(s) >= min_share]
            why += [f"holds fine domain {int(d)} (program {prog_of[str(d)]})" for d in e.get("fine_domains", []) if str(d) in dom]
            if why:
                ent[str(r)] = "; ".join(why)
        if ent:
            out[f"region_{layer}"] = dict(sorted(ent.items(), key=lambda t: int(t[0])))
    return out


def stale_labels(deps, L, op):
    """(annotview labels dict {kind: {id: entry}} re-merging each labelled dependent with confidence `stale`, {kind: [ids]} of
    the unlabelled dependents)."""
    labels, unl = {}, {}
    for kind, ent in deps.items():
        for i, why in ent.items():
            lab = _cur_label(L, kind, i)
            if lab is None:
                unl.setdefault(kind, []).append(i)
                continue
            prev = str(L["labels"][kind][str(i)].get("evidence") or "")     # its cited genes and declared term stay readable
            ev = " | ".join(p for p in (prev, f"stale: {TOOL} {op}: {why}; re-tag") if p)
            labels.setdefault(kind, {})[i] = dict(label=lab, confidence=STALE, evidence=ev)
    return labels, unl


def stale_items(L):
    """{kind: {id: {label, evidence, pass}}} of the labels whose confidence is `stale` (awaiting re-tagging)."""
    out = {}
    for kind, ent in L["labels"].items():
        for i, e in (ent.items() if isinstance(ent, dict) else ()):
            if isinstance(e, dict) and e.get("confidence") == STALE and e.get("label"):
                out.setdefault(kind, {})[str(i)] = dict(label=e["label"], evidence=e.get("evidence", ""), **{"pass": e.get("pass")})
    return out


def _counts(d):
    return {k: len(v) for k, v in d.items()}


def _apply(view_dir, name, doc, labels, pass_no, rec, lp, lin, log):
    """Merge the labels pass, then append `rec` to the lineage (the refusals already ran)."""
    from cartoagent_lite import annotview as AV
    lin = dict(lin, ops=lin["ops"] + [rec])
    AV._strict(lin)                                  # a non-finite number refuses before the labels are touched
    if labels:
        AV.merge_labels(view_dir, name, dict(name=name, build=doc["build"], labels=labels), pass_no, log=log)
    os.makedirs(os.path.dirname(lp), exist_ok=True)
    AV._dump(lp, lin)
    return lin


def _check_pass(pass_no, min_share):
    if isinstance(pass_no, bool) or not isinstance(pass_no, int) or pass_no < 1:
        raise ValueError(f"pass must be an integer >= 1, got {pass_no!r}")
    if not (isinstance(min_share, (int, float)) and 0 <= float(min_share) <= 1):
        raise ValueError(f"min_share must be a number in [0, 1], got {min_share!r}")


# ---------------------------------------------------------------------------------------------------- 2 combine ---------
def combine(view_dir, name, programs, label, pass_no, out_dir, note="", min_share=0.0, dry_run=False, log=print):
    """Combine >= 2 programs under one parent label (module docstring, step 2) and mark their dependents stale. -> the op."""
    from cartoagent_lite import annotview as AV
    _check_pass(pass_no, min_share)
    if not isinstance(label, str) or not label.strip():
        raise ValueError("combine needs a non-empty parent label")
    if "|" in label or "|" in str(note):
        raise ValueError(f"combine label {label!r} / note {note!r}: '|' separates evidence parts (a note could declare a term)")
    doc = AV._read_doc(view_dir, name)
    ps = program_ids(doc, programs, least=2)
    L = AV._load_labels(os.path.join(view_dir, f"labels_{name}.json"), name, doc["build"])
    lp, lin = load_lineage(out_dir, name, doc["build"])
    taken = {int(p): o["op"] for o in lin["ops"] if o.get("kind") == "combine" for p in o["programs"]}
    clash = sorted(p for p in ps if p in taken)
    if clash:
        raise ValueError(f"program(s) {clash} already combined in {sorted({taken[p] for p in clash})}: one group per program")
    op = _next_id(lin, "C")
    deps = dependents(doc, ps, include_programs=False, min_share=float(min_share))
    labels, unl = stale_labels(deps, L, op)
    ev = f"{TOOL} {op}: programs {ps} -> {label.strip()!r}" + (f" | note: {note}" if note else "")
    labels["program"] = {str(p): dict(label=label.strip(), confidence=COMBINED, evidence=ev) for p in ps}
    rec = dict(op=op, kind="combine", pass_no=pass_no, programs=ps, label=label.strip(), note=str(note),
               previous={str(p): _cur_label(L, "program", p) for p in ps},
               stale=deps, unlabelled=unl)
    log(f"{op}: combine programs {ps} -> {label.strip()!r}; stale {_counts(deps)} (unlabelled {_counts(unl)})")
    if dry_run:
        log(f"SUBFACTOR_COMBINE DRY-RUN {op}: nothing written")
        return rec
    _apply(view_dir, name, doc, labels, pass_no, rec, lp, lin, log)
    log(f"SUBFACTOR_COMBINE name={name} build={doc['build']} op={op} programs={ps} pass={pass_no} -> {lp}")
    return rec


# ---------------------------------------------------------------------------------------------------- 3-5 subfactorize --
def subset_rows(doc, programs, hex_file):
    """(keep (n,) bool, keys, hx, hy) of the hexagons the program set dominates (module docstring, step 3); the hex file must
    be the build's frame."""
    from cartoagent_lite.punkst_io import read_hex_index
    n = int(doc["n"])
    x, y = _decode(doc["x"], "<f4"), _decode(doc["y"], "<f4")
    top, inn = _decode(doc["top"], "<i4"), _decode(doc["inn"], "u1").astype(bool)
    if not (len(x) == len(y) == len(top) == len(inn) == n):
        raise ValueError(f"build {doc['build']!r}: x / y / top / inn lengths differ from n = {n}")
    keys, hx, hy, _ = read_hex_index(hex_file)
    if len(keys) != n:
        raise ValueError(f"{hex_file}: {len(keys):,} rows, build {doc['build']!r} has {n:,}: not the build's hex file")
    off = np.flatnonzero((hx.astype(np.float32) != x) | (hy.astype(np.float32) != y))
    if len(off):
        i = int(off[0])
        raise ValueError(f"{hex_file}: {len(off)} row(s) differ from the build's coordinates (row {i}: ({hx[i]}, {hy[i]}) vs "
                         f"({x[i]}, {y[i]})): not the build's hex file")
    keep = inn & np.isin(top, np.asarray(programs, np.int64))
    return keep, keys, hx, hy


def fit_id(build, programs, k, seeds, keys, features):
    """The id of one child fit: a hash of the build, programs, K_child, seeds, the subset's hex keys and the features file."""
    from cartoagent_lite.annotview import _file_sha
    h = hashlib.sha256(json.dumps([build, list(programs), int(k), sorted(seeds)]).encode())
    h.update("\n".join(keys).encode())
    h.update(_file_sha(features).encode())
    return "sf" + h.hexdigest()[:10]


def read_child(res, k, keys, x, y, pitch, missing_max=None, profile=None):
    """(argmax per subset row, -1 where the fit dropped it; genes; beta (G, k)) of one child fit. missing_max: explicit, else
    the profile's subfactor.missing_max; neither refuses."""
    from cartoagent_lite.annotview import read_model_k
    from cartoagent_lite.peel import labels_on
    from cartoagent_lite.punkst_io import join_tol
    missing_max = _setting(missing_max, profile, "missing_max")
    if not (isinstance(res, str) and os.path.isfile(res)):
        raise ValueError(f"the fitter returned {res!r}: no results file")
    lab = labels_on(res, k, keys, x, y, tol=join_tol(pitch))
    miss = float((lab < 0).mean())
    if miss > missing_max:
        raise ValueError(f"{res}: {miss:.2%} of the {len(lab):,} subset rows have no result (> {missing_max:.0%})")
    if not res.endswith(".results.tsv"):
        raise ValueError(f"{res}: not <prefix>.results.tsv (its model.tsv is read beside it)")
    mod = res[:-len(".results.tsv")] + ".model.tsv"
    if not os.path.isfile(mod):
        raise ValueError(f"{mod}: missing (each child fit needs its model.tsv beside its results.tsv)")
    genes, B = read_model_k(mod, k)
    return lab.astype(np.int64), genes, B, mod


def children(op, labs, models, seeds, k, top_genes=None, profile=None):
    """(child records, ari_mean, ari_min, ari pairs) of a child fit (module docstring, step 5); seed 1 of `seeds` is the
    reference. top_genes: explicit, else the profile's subfactor.child_top_genes; the stable label's cosine / seed bars are
    the profile's qc_checks.program_cos_min / seeds_min (qc_checks.seed_stability); undeclared, each refuses."""
    from cartoagent_lite.annotview import _sig, gene_tables
    from cartoagent_lite.kit import adjusted_rand
    from cartoagent_lite.qc_checks import seed_stability
    top_genes = int(_setting(top_genes, profile, "child_top_genes"))
    pairs = []
    for a, b in combinations(range(len(labs)), 2):
        m = (labs[a] >= 0) & (labs[b] >= 0)
        pairs.append([int(seeds[a]), int(seeds[b]), round(adjusted_rand(labs[a][m], labs[b][m]), 4)])
    st = seed_stability(models, [set(range(k))] * len(models), profile=profile).set_index("program")
    g0, B0 = models[0]
    gt = gene_tables(g0, B0, np.arange(k), top_genes, profile=profile)    # annotview.spec_share_min from the same profile
    ref = labs[0][labs[0] >= 0]
    share = np.bincount(ref, minlength=k) / max(len(ref), 1)
    out = []
    for j in range(k):
        r = st.loc[j]
        part = {str(s): dict(partner=int(r[f"partner_{i}"]), cos=None if np.isnan(r[f"cos_{i}"]) else round(float(r[f"cos_{i}"]), 4))
                for i, s in enumerate(seeds[1:], start=2)}
        out.append(dict(id=f"{op}.{j}", factor=j, share=_sig(share[j]), top=gt[j]["top"], specific=gt[j]["specific"],
                        partners=part, n_seeds=int(r["n_seeds"]), stable=bool(r["stable"])))
    ari = [p[2] for p in pairs]
    return out, round(float(np.mean(ari)), 4), round(float(np.min(ari)), 4), pairs


def _bind_fit_settings(fit, prof):
    """A peel.punkst_fit partial that names neither settings nor profile gets this run's profile's peel.fit_* settings, read
    now (before any work; undeclared -> ProfileRequired). Any other fitter (a mock, a partial that already names them) is
    returned unchanged."""
    from cartoagent_lite.peel import fit_settings, punkst_fit
    if fit is punkst_fit or (isinstance(fit, functools.partial) and fit.func is punkst_fit
                             and not {"settings", "profile"} & set(fit.keywords)):
        return functools.partial(fit, settings=fit_settings(prof))
    return fit


def subfactorize(view_dir, name, programs, k, hex_file, meta, features, out_dir, fit, pass_no, seeds=SEEDS,
                 min_rows=None, note="", min_share=0.0, dry_run=False, log=print, profile=None):
    """Refit the hexagons the program set dominates at K_child = k (module docstring, steps 3-7). fit(hex, meta, features, k,
    seed, prefix) -> results.tsv (peel.punkst_fit or a mock). -> the op record. min_rows: explicit, else the profile's
    subfactor.min_rows; every other dataset value (missing_max, child_top_genes, qc_checks.program_cos_min / seeds_min) is read
    from the profile before the subset is written; any undeclared one refuses (ProfileRequired)."""
    from cartoagent_lite import annotview as AV
    from cartoagent_lite.peel import seed_workers
    from cartoagent_lite.qc_checks import apply_mask
    _check_pass(pass_no, min_share)
    prof = profiles.load(profile)                         # read every dataset value before any work (docs/profiles.md rule 3)
    min_rows_src = "explicit" if min_rows is not None else None
    min_rows = _setting(min_rows, prof, "min_rows")
    min_rows_src = min_rows_src or profiles.provenance_class(prof.provenance(MOD, "min_rows")) or "declared"
    missing_max = _setting(None, prof, "missing_max")
    top_genes = _setting(None, prof, "child_top_genes")
    for module, key in (("qc_checks", "program_cos_min"), ("qc_checks", "seeds_min"), ("annotview", "spec_share_min")):
        prof.get(module, key)                             # the children's stable label and specific genes
    fit = _bind_fit_settings(fit, prof)                   # peel.punkst_fit: its peel.fit_* settings from the same profile
    if isinstance(k, bool) or not isinstance(k, int) or k < 2:
        raise ValueError(f"K_child must be an integer >= 2, got {k!r}")
    seeds = list(seeds)
    if any(isinstance(s, bool) or not isinstance(s, int) for s in seeds) or len(set(seeds)) != len(seeds) or len(seeds) < 2:
        raise ValueError(f"seeds {seeds!r}: at least 2 distinct integers (seed agreement needs two fits)")
    seeds = sorted(seeds)                # canonical order: the reference seed (child indices) never depends on the order given
    if isinstance(min_rows, bool) or not isinstance(min_rows, int) or min_rows < 1:
        raise ValueError(f"min_rows must be an integer >= 1, got {min_rows!r}")
    for f in (hex_file, meta, features):
        if not os.path.isfile(f):
            raise FileNotFoundError(f)
    doc = AV._read_doc(view_dir, name)
    ps = program_ids(doc, programs, least=1)
    L = AV._load_labels(os.path.join(view_dir, f"labels_{name}.json"), name, doc["build"])
    lp, lin = load_lineage(out_dir, name, doc["build"])
    keep, keys, hx, hy = subset_rows(doc, ps, hex_file)
    with open(meta) as fh:
        nu = json.load(fh).get("n_units")
    if nu is not None and int(nu) != len(keep):          # apply_mask would assert after the fit directory exists
        raise ValueError(f"{meta}: n_units {nu}, the hex file has {len(keep):,} rows: not this hex file's meta")
    n_sub = int(keep.sum())
    n_in = int(_decode(doc["inn"], "u1").astype(bool).sum())
    print(f"GATE subfactor subset (in tissue AND top program in {ps}): kept {n_sub:,} of {n_in:,} in-tissue hexagons; "
          f"subfactor.min_rows={min_rows} ({min_rows_src})", file=sys.stderr)
    if n_sub < max(min_rows, k):
        raise ValueError(f"programs {ps}: {n_sub} in-tissue hexagons with their top program in the set (< {max(min_rows, k)}): "
                         f"too few to refit at K_child = {k}")
    idx = np.flatnonzero(keep)
    skeys = [keys[i] for i in idx]
    fid = fit_id(doc["build"], ps, k, seeds, skeys, features)
    seen = [o["op"] for o in lin["ops"] if o.get("fit_id") == fid]
    if seen:
        raise ValueError(f"fit {fid} (programs {ps}, K_child {k}, seeds {seeds}) is already recorded as {seen[0]} in {lp}")
    op = _next_id(lin, "S")
    deps = dependents(doc, ps, include_programs=True, min_share=float(min_share))
    labels, unl = stale_labels(deps, L, op)
    log(f"{op}: sub-factorize programs {ps}: {n_sub:,} hexagons -> K_child {k} x seeds {seeds} (fit {fid}); stale "
        f"{_counts(deps)} (unlabelled {_counts(unl)})")
    if dry_run:
        log(f"SUBFACTOR_SPLIT DRY-RUN {op}: nothing written, nothing fitted")
        return dict(op=op, kind="subfactorize", programs=ps, n_hex=n_sub, k=k, seeds=seeds, fit_id=fid, stale=deps,
                    unlabelled=unl)
    fdir = os.path.join(out_dir, fid)
    os.makedirs(fdir, exist_ok=True)
    hs, ms = os.path.join(fdir, "hex_sub.txt"), os.path.join(fdir, "hex_sub.json")
    if apply_mask(hex_file, meta, keep, hs, ms) != n_sub:
        raise ValueError(f"{hs}: subset written with a row count other than {n_sub}")
    with ThreadPoolExecutor(seed_workers(fit)) as ex:     # seeds side by side when the cores allow; results in seed order
        res = list(ex.map(lambda s: fit(hs, ms, features, k, s, os.path.join(fdir, f"k{k}_s{s}")), seeds))
    sx, sy = hx[idx], hy[idx]
    labs, models, fits = [], [], []
    for s, r in zip(seeds, res):
        lab, genes, B, mod = read_child(r, k, skeys, sx, sy, float(doc["pitch"]), missing_max)
        if models and genes != models[0][0]:
            raise ValueError(f"{mod}: genes differ from seed {seeds[0]}'s model (one features file per child fit)")
        labs.append(lab); models.append((genes, B))
        fits.append(dict(seed=s, results=os.path.abspath(r), model=os.path.abspath(mod), dropped=int((lab < 0).sum())))
    kids, ari_mean, ari_min, pairs = children(op, labs, models, seeds, k, top_genes, prof)
    rec = dict(op=op, kind="subfactorize", pass_no=pass_no, programs=ps, previous={str(p): _cur_label(L, "program", p) for p in ps},
               n_hex=n_sub, k=k, seeds=seeds, reference_seed=seeds[0], fit_id=fid, dir=os.path.abspath(fdir),
               subset=os.path.abspath(hs),
               features=os.path.abspath(features), fits=fits, ari_mean=ari_mean, ari_min=ari_min, ari_pairs=pairs,
               children=kids, note=str(note), stale=deps, unlabelled=unl)
    _apply(view_dir, name, doc, labels, pass_no, rec, lp, lin, log)
    for c in kids:
        log(f"  {c['id']}: share {c['share']:.3f}, seeds {c['n_seeds']}/{len(seeds)}{' stable' if c['stable'] else ''}, "
            f"top {', '.join(g for g, _ in c['top'][:5])}")
    log(f"SUBFACTOR_SPLIT name={name} build={doc['build']} op={op} programs={ps} n_hex={n_sub} k={k} seeds={seeds} fit={fid} "
        f"ari_mean={ari_mean} ari_min={ari_min} stale={_counts(deps)} pass={pass_no} -> {lp}")
    return rec


# ---------------------------------------------------------------------------------------------------- stale report ------
def stale_report(view_dir, name, out_dir=None):
    """{"labels": stale_items, "unlabelled": {kind: [ids]}} — the lineage's unlabelled dependents that still have no label
    (only with out_dir)."""
    from cartoagent_lite import annotview as AV
    doc = AV._read_doc(view_dir, name)
    L = AV._load_labels(os.path.join(view_dir, f"labels_{name}.json"), name, doc["build"])
    unl = {}
    if out_dir is not None:
        _, lin = load_lineage(out_dir, name, doc["build"])
        for o in lin["ops"]:
            for kind, ids in (o.get("unlabelled") or {}).items():
                for i in ids:
                    if _cur_label(L, kind, i) is None and i not in unl.get(kind, []):
                        unl.setdefault(kind, []).append(i)
    return dict(labels=stale_items(L), unlabelled={k: sorted(v, key=int) for k, v in unl.items()})


# ---------------------------------------------------------------------------------------------------- CLI ---------------
def main(argv=None):
    ap = argparse.ArgumentParser(prog="subfactor", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, hlp in (("combine", "combine programs under one parent label"),
                     ("subfactorize", "refit the hexagons a program set dominates at a child K")):
        p = sub.add_parser(cmd, help=hlp)
        for f in ("--view", "--name", "--out"):
            p.add_argument(f, required=True)
        p.add_argument("--programs", type=int, nargs="+", required=True, help="fine program ids of the build")
        p.add_argument("--pass", dest="pass_no", type=int, required=True, help="the pass number its labels carry")
        p.add_argument("--note", default="", help="why (the user's choice, logged in the lineage)")
        p.add_argument("--min-share", type=float, default=0.0, help="a region depends on a program listed at this share or more")
        p.add_argument("--dry-run", action="store_true", help="report the subset and the dependents; write nothing")
        if cmd == "combine":
            p.add_argument("--label", required=True, help="the parent label")
        else:
            p.add_argument("--k", type=int, required=True, help="K_child")
            p.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
            for f in ("--hex", "--meta", "--features"):
                p.add_argument(f, required=True)
            p.add_argument("--min-rows", type=int, default=None, help="refuse a subset with fewer hexagons (default: the "
                                                                       "profile's subfactor.min_rows; the flag wins)")
            p.add_argument("--punkst", default="punkst")
            p.add_argument("--threads", type=int, default=4)
            profiles.add_cli_arg(p)
    s = sub.add_parser("stale", help="list the labels awaiting re-tagging")
    s.add_argument("--view", required=True)
    s.add_argument("--name", required=True)
    s.add_argument("--out", help="the subfactor directory: also list unlabelled dependents still without a label")
    s.add_argument("--fail-if-stale", action="store_true", help="exit 1 when anything is stale")
    a = ap.parse_args(argv)
    if a.cmd == "combine":
        combine(a.view, a.name, a.programs, a.label, a.pass_no, a.out, a.note, a.min_share, a.dry_run)
    elif a.cmd == "subfactorize":
        from cartoagent_lite.peel import punkst_fit
        subfactorize(a.view, a.name, a.programs, a.k, a.hex, a.meta, a.features, a.out,
                     functools.partial(punkst_fit, punkst=a.punkst, threads=a.threads), a.pass_no, a.seeds, a.min_rows, a.note,
                     a.min_share, a.dry_run, profile=a.profile)
    else:
        rep = stale_report(a.view, a.name, a.out)
        for kind, ent in sorted(rep["labels"].items()):
            for i, e in ent.items():
                print(f"STALE {kind} {i} {e['label']!r}: {e['evidence']}")
        for kind, ids in sorted(rep["unlabelled"].items()):
            print(f"UNLABELLED {kind} {', '.join(ids)}")
        n = sum(len(v) for v in rep["labels"].values()) + sum(len(v) for v in rep["unlabelled"].values())
        print(f"SUBFACTOR_STALE name={a.name} stale_labels={_counts(rep['labels'])} unlabelled={_counts(rep['unlabelled'])}")
        return 1 if (a.fail_if_stale and n) else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
