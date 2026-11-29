#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Adapted from earlier prototype code by the same author (not distributed) (the arm swap that ran the coarse, thin and
#   home stages on tree-cut tissue regions in place of the peel's draw of record). The swap is a config key here (`regions`,
#   cartoagent_lite.tissue_domains), not a patched function; every decision is made by cartoagent_lite.tree_regions and tissue_domains. See
#   PROVENANCE.tsv.
"""tree_route — the tree arm beside an existing tissue-domain run (arm A): the same config, the same fine model and arm A's kit,
with the tissue regions cut from a mixture tree (cartoagent_lite.tree_regions) in place of the peel.

  1 config    arm A's raw config with out = <arm A out>_tree (or --out), kit = arm A's <out>/kit when that stage is done
              (tissue_domains copies its KIT_FILES; share_kit false builds the kit from the seeds again), fine = arm A's unless
              a fine-seed run passes another one (out then takes a _fine<seed> suffix). Every path is made absolute; the config
              is written to <out>/config.json, so the stage keys are taken relative to <out>.
  2 sections  tissue_domains.run(until="sections") under that config.
  3 tree      cartoagent_lite.tree_regions.build into <out>/tree/ (the K = k seed fits, their models, the sections stage's ids) under
              the same STAGE.json marker, lock, resume and stale refusal as every other stage. Its key hashes the seeds'
              results and models (paths relative to <out> + content digests), the tree options, the hex file, features,
              lattice, units and k, and the sections stage's key and build id.
  4 regions   the chosen lambda's region files (tree/tree_<lam>_rows.npz, tree/tree_<lam>_beds.tsv) become config `regions`.
  5 stages    tissue_domains.run(until): sections, kit, coarse, thin, home; the peel does not run.

Outputs: <out>/config.json (the tree arm's config), <out>/tree/ (tree_regions' directory + STAGE.json), the tissue_domains stage
directories, and <out>/TREE_ARM.json: arm A's config, the chosen lambda, its classes and cut, the region files, the fine model,
the seed models and the tree options. A tree-arm directory whose TREE_ARM.json names another fine model or another arm A
config refuses (remove it, or give the run its own --out).

Usage:
  python -m cartoagent_lite.tree_route run --config armA.json --models m1 m2 m3 --profile pup_xenium5k [--out DIR] [--lam auto|N]
      [--min-classes N | --target-classes N] [--keep-technical] [--tech-regex R] [--tech-extra g1 g2 ...]
      [--until coarse|thin|home] [--fine-results R --fine-model M --fine-seed S] [--no-share-kit]

--profile NAME|PATH (cartoagent_lite.profiles) declares the dataset's tree values (tree_regions.json, peel.dense_frac); it is a CLI /
run() argument. When arm A's config names a "profile" it must be the same one (refused otherwise); the tree arm's config is
written with it, so every tissue_domains stage of the tree arm reads it. The tree key folds in the profile values the tree
reads (profile_values): a tree built before 2026-10-28 reads as stale on resume. No profile: required values refuse and the
technical-factor detector is UNMEASURED.
"""
import argparse
import hashlib
import json
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from cartoagent_lite import profiles
from cartoagent_lite import tissue_domains as TD
from cartoagent_lite import tree_regions as TR

# The tree options. None = not given: min_classes and tech_regex then come from the declared profile
# (data/profiles/<name>/tree_regions.json via --profile / run(profile=...)); there is no pup default in code. tech_extra
# uses TR.NOT_GIVEN for "not given" (the profile's list): an explicit None there means no extra genes ([]), as before the
# profiles.
TREE_DEFAULTS = dict(lam="auto", min_classes=None, exclude_technical=True, tech_regex=None, tech_extra=TR.NOT_GIVEN,
                     target_classes=None)   # target_classes None stays out of the tree key
UNTIL = ("coarse", "thin", "home")
PATH_KEYS = ("out", "hex", "meta", "features", "fit_features", "kit")


def _abs_raw(raw, base):
    """A raw tissue_domains config with every path made absolute against base (the config file's directory)."""
    def ab(p):
        return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))
    r = json.loads(json.dumps(raw))
    for k in PATH_KEYS:
        if r.get(k):
            r[k] = ab(r[k])
    r["seeds"] = [ab(s) if isinstance(s, str) else {k: ab(v) for k, v in s.items()} for s in r["seeds"]]
    r["fine"] = {k: ab(v) for k, v in r["fine"].items()}
    if r.get("record", "kit") != "kit":
        r["record"] = ab(r["record"])
    if r.get("sections", "auto") not in ("auto", "none"):
        r["sections"] = ab(r["sections"])
    if r.get("noise"):
        r["noise"] = {k: ab(v) for k, v in r["noise"].items() if v}
    if r.get("figures", {}).get("alias"):
        r["figures"]["alias"] = ab(r["figures"]["alias"])
    if r.get("punkst") and os.sep in r["punkst"]:
        r["punkst"] = ab(r["punkst"])
    if r.get("regions"):
        r["regions"] = {k: ab(v) for k, v in r["regions"].items()}
    if isinstance(r.get("profile"), str) and profiles._is_path(r["profile"]):
        r["profile"] = ab(os.path.expanduser(r["profile"]))    # a profile directory relative to arm A's config
    return r


def _profile_ref(prof):
    """How a loaded profile is named in a written config: its name when it is the repo's data/profiles/<name>, else its path."""
    if prof.path and os.path.realpath(prof.path) == os.path.realpath(os.path.join(profiles.PROFILES_DIR, prof.name)):
        return prof.name
    return prof.path


def arm_config(cfg_a_path, out=None, share_kit=True, fine=None, profile=None):
    """The tree arm's raw config (absolute paths) from arm A's config file: out = <A out>_tree (or out), kit = arm A's kit/
    directory when that stage is done under arm A's config (share_kit), fine = arm A's or the given {"results", "model", "seed"}
    (out then takes a _fine<seed> suffix). `regions` is left out: run() fills it in. Asserts the fine results and model exist.
    profile: the run's profile (the CLI's --profile), applied to arm A's config when that config names none (a legacy
    config), so its defaults resolve before it is loaded."""
    cfg_a_path = os.path.abspath(cfg_a_path)
    cfg_a = TD.load_config(cfg_a_path, profile=profile)
    if cfg_a.get("regions"):
        raise TD.PipelineStop(f"{cfg_a_path}: arm A already has `regions`; the tree arm runs beside a peel run")
    with open(cfg_a_path) as fh:
        raw = _abs_raw(json.load(fh), os.path.dirname(cfg_a_path))
    raw.pop("regions", None)
    out = os.path.abspath(out) if out else cfg_a["out"].rstrip(os.sep) + "_tree"
    if fine is not None:
        if not isinstance(fine, dict) or set(fine) != {"results", "model", "seed"}:
            raise ValueError("fine: {'results': <program fit results.tsv>, 'model': <its model.tsv>, 'seed': <its seed>}")
        raw["fine"] = {k: os.path.abspath(fine[k]) for k in ("results", "model")}
        out = f"{out}_fine{fine['seed']}"
    raw["out"] = out
    for k in ("results", "model"):
        p = raw["fine"][k]
        assert os.path.isfile(p) and os.path.getsize(p) > 0, f"fine {k} missing or empty: {p}"
    if share_kit and TD._current(cfg_a, "kit") is not None:
        raw["kit"] = TD.stage_dir(cfg_a, "kit")  # copied as is by the kit stage (KIT_FILES)
    elif not share_kit:
        raw.pop("kit", None)                     # built from the seeds again
    # else: arm A's kit stage is not done under its config; arm A's own `kit` (if any) is kept, else the kit is built (run() logs it)
    return raw


def _opts(opts, profile):
    """The resolved tree options (the tree key hashes them): given options win, None ones come from the profile
    (tree_regions.min_classes / tech_genes / tech_extra). min_classes is required only for lam 'auto' without
    target_classes (ProfileRequired otherwise). tech_extra: TR.NOT_GIVEN = the profile's, an explicit None = [] (no extra
    genes). A tech option neither given nor declared stays None (the technical-factor
    detector is then UNMEASURED in tree_regions.build). On the pup / MOSTA profiles the result equals the options of
    runs made before the profiles (same tree key)."""
    bad = sorted(set(opts) - set(TREE_DEFAULTS))
    if bad:
        raise ValueError(f"tree options: unknown {bad} (allowed {sorted(TREE_DEFAULTS)})")
    prof = profiles.load(profile)
    o = dict(TREE_DEFAULTS, **opts)
    if o["lam"] != "auto":
        o["lam"] = float(o["lam"])
    if o["target_classes"] is None:
        del o["target_classes"]                     # keeps the tree key of runs made before the option existed
    elif o["lam"] != "auto":
        raise ValueError(f"tree options: target_classes needs lam 'auto' (got {o['lam']})")
    else:
        o["target_classes"] = int(o["target_classes"])
    if o["min_classes"] is None:
        mc = prof.get(TR.PROFILE_MODULE, "min_classes", default=profiles.UNMEASURED)
        if profiles.is_unmeasured(mc) and o["lam"] == "auto" and "target_classes" not in o:
            prof.get(TR.PROFILE_MODULE, "min_classes")      # genuinely needed: ProfileRequired names the key
        o["min_classes"] = None if profiles.is_unmeasured(mc) else mc
    if o["min_classes"] is not None:
        o["min_classes"] = int(o["min_classes"])
    o["exclude_technical"] = bool(o["exclude_technical"])
    for key, pkey, unset in (("tech_regex", "tech_genes", None), ("tech_extra", "tech_extra", TR.NOT_GIVEN)):
        if o[key] is unset:
            v = prof.get(TR.PROFILE_MODULE, pkey, default=profiles.UNMEASURED)
            o[key] = None if profiles.is_unmeasured(v) else v
        elif key == "tech_extra" and o[key] is None:
            o[key] = []                             # explicit None: no extra genes (the pre-profile meaning, same tree key)
    if o["tech_regex"] is not None:
        re.compile(o["tech_regex"])
    te = o["tech_extra"]
    if te is not None:
        if isinstance(te, str) or not all(isinstance(g, str) for g in te):
            raise ValueError(f"tree options: tech_extra is a list of gene names, got {te!r}")
        o["tech_extra"] = list(te)
    return o


def profile_values(profile):
    """The declared values tree_regions.build reads from the profile (besides the options _opts resolves): its REQUIRED_KEYS,
    the technical detector's numeric keys (None when undeclared), peel.dense_frac (the in-tissue cut) and the class cut's kit
    gap-rule keys. Folded into the tree
    key, so an edited profile fragment stales a built tree."""
    from cartoagent_lite.peel import peel_params
    prof, s = TR.settings(profile)
    v = {k: s[k] for k in TR.REQUIRED_KEYS}
    for k in TR.TECH_NUM_KEYS:
        x = prof.get(TR.PROFILE_MODULE, k, default=profiles.UNMEASURED)
        v[k] = None if profiles.is_unmeasured(x) else x
    v["peel.dense_frac"] = peel_params(prof)["dense_frac"]
    from cartoagent_lite.kit import kit_params
    kp = kit_params(prof)
    v.update({f"kit.{k}": list(kp[k]) if isinstance(kp[k], tuple) else kp[k]
              for k in ("band", "band_min", "gap_sides_frac", "gap_ratio")})   # the class cut's gap rule
    return v


def tree_key(cfg, models, opts, gates, pre_profile=False):
    """sha256 (16 hex) of the seeds' results and models (paths relative to the config directory + content digests), the tree
    options, the profile values the tree reads (gates = profile_values), the hex file, features, lattice, units and k, and
    the sections stage's key and build id. pre_profile: the document before PR #58 (pre_profile_tree_key)."""
    doc = dict(stage="tree", seeds=TD._fingerprint(cfg, [s["results"] for s in cfg["seeds"]]),
               models=TD._fingerprint(cfg, [os.path.abspath(m) for m in models]), opts=opts,
               own={k: TD._fingerprint(cfg, cfg[k]) for k in ("hex", "features", "lattice_um", "units_per_um", "k")},
               up=[TD.stage_key(cfg, "sections", pre_profile=pre_profile), TD.build_id(cfg, "sections")])
    if not pre_profile:
        doc["profile"] = gates
    return hashlib.sha256(json.dumps(doc, sort_keys=True).encode()).hexdigest()[:16]


def pre_profile_tree_key(cfg, models, opts, gates):
    """The tree key before PR #58 when the profile declares the pre-sweep constants (TD.pre_profile_key; the tree's own
    values: PRE_PROFILE_VALUES tree_route), else None."""
    if json.loads(json.dumps(gates)) != TD._pre_profile_values()["tree_route"] or TD.pre_profile_key(cfg, "sections") is None:
        return None
    return tree_key(cfg, models, opts, gates, pre_profile=True)


def _chosen_files(d):
    """(lam, rows npz, beds tsv, lambda_path row) of the chosen lambda in the tree directory d: tree_report.json's chosen_lam,
    its files tree_<lam_tag>_rows.npz / _beds.tsv and its lambda_path.tsv row; anything missing stops."""
    tr = TR
    with open(os.path.join(d, "tree_report.json")) as fh:
        lam = float(json.load(fh)["chosen_lam"])
    tag = tr.lam_tag(lam)
    rows, beds = (os.path.join(d, f"tree_{tag}_{s}") for s in ("rows.npz", "beds.tsv"))
    for p in (rows, beds):
        if not os.path.isfile(p):
            raise TD.PipelineStop(f"tree: the chosen lambda {lam:g} has no region file {p}")
    import pandas as pd
    lp = os.path.join(d, "lambda_path.tsv")
    t = pd.read_csv(lp, sep="\t")
    m = np.isclose(t.lam.astype(float), lam, rtol=1e-5, atol=0)   # lambda_path writes %.6g
    if m.sum() != 1:
        raise TD.PipelineStop(f"tree: the chosen lambda {lam:g} is on {int(m.sum())} rows of {lp}")
    row = {k: (v.item() if hasattr(v, "item") else v) for k, v in t[m].iloc[0].to_dict().items()}
    return lam, rows, beds, row


def build_tree(cfg, models, opts, log, profile):
    """The sections stage, then cartoagent_lite.tree_regions.build into <out>/tree/ under tissue_domains' marker / lock / resume / stale
    refusal. opts: _opts' resolved options; profile: the declared dataset profile (its required tree_regions values are read
    before the sections stage). -> (rows npz, beds tsv, summary: the tree stage's STAGE.json info)."""
    tr = TR
    TR.settings(profile)                            # refuse a missing profile value before any stage runs
    if len(models) != len(cfg["seeds"]):
        raise ValueError(f"models: {len(models)} seed models for {len(cfg['seeds'])} seed fits (seed 1 first, the seeds' order)")
    for m in models:
        if not (os.path.isfile(m) and os.path.getsize(m) > 0):
            raise TD.PipelineStop(f"seed model missing or empty: {m}")
    TD.run(cfg, until="sections", log=log)
    d = os.path.join(cfg["out"], "tree")
    sec = os.path.join(TD.stage_dir(cfg, "sections"), "sections.npz")

    def body(out):
        summ = tr.build(cfg["hex"], cfg["features"], [s["results"] for s in cfg["seeds"]], [os.path.abspath(m) for m in models],
                        sec, cfg["lattice_um"], out, units_per_um=cfg["units_per_um"], lam=opts["lam"],
                        min_classes=opts["min_classes"], exclude_technical=opts["exclude_technical"],
                        tech_regex=opts["tech_regex"], tech_extra=opts["tech_extra"], k=cfg["k"], log=log,
                        target_classes=opts.get("target_classes"), profile=profile)
        return json.loads(json.dumps(summ, default=str))
    gates = profile_values(profile)
    m = TD._build(cfg, d, "tree", tree_key(cfg, models, opts, gates), "tree", body, log,
                  pre=pre_profile_tree_key(cfg, models, opts, gates))
    _, rows, beds, _ = _chosen_files(d)
    return rows, beds, m["info"]


def _write_cfg(raw):
    os.makedirs(raw["out"], exist_ok=True)
    p = os.path.join(raw["out"], "config.json")
    with open(p, "w") as fh:
        json.dump(raw, fh, indent=1)
    return p


def run(cfg_a_path, models, out=None, until="home", log=TD._log, fine=None, share_kit=True, profile=None, **opts):
    """The tree arm next to arm A (cfg_a_path): arm_config -> build_tree -> config `regions` = the chosen lambda's files ->
    tissue_domains.run(until). opts: TREE_DEFAULTS (lam, min_classes, exclude_technical, tech_regex, tech_extra,
    target_classes). profile: the declared dataset profile (name, path, profiles.Profile or None = the empty profile:
    required values refuse, the technical-factor detector is UNMEASURED). Arm A's config "profile", when set, must be the
    same profile (refused otherwise); the tree arm's config carries it. Writes <out>/TREE_ARM.json.
    Refuses an existing tree-arm directory built for another arm A config or another fine model. -> {stage: marker}."""
    if until not in UNTIL:
        raise ValueError(f"until: one of {UNTIL}")
    profile = profiles.load(profile)
    opts = _opts(opts, profile)
    TR.settings(profile)                            # every required tree_regions value, before any directory is written
    profile_values(profile)                         # and the in-tissue cut (peel.dense_frac)
    models = [os.path.abspath(m) for m in models]
    raw = arm_config(cfg_a_path, out, share_kit, fine, profile=profile)
    if raw.get("profile") is not None:              # arm A names its profile: the tree arm must run under the same one
        pa_prof = profiles.load(raw["profile"])
        if os.path.realpath(pa_prof.path or "") != os.path.realpath(profile.path or ""):
            raise TD.PipelineStop(f"tree arm: profile {_profile_ref(profile)!r} differs from arm A's {raw['profile']!r} "
                                  f"({cfg_a_path}): run the tree arm under arm A's profile")
    raw["profile"] = _profile_ref(profile)          # every tissue_domains stage of the tree arm reads it
    cfg_a = TD.load_config(cfg_a_path, profile=profile)
    tp = os.path.join(raw["out"], "TREE_ARM.json")
    if os.path.exists(tp):
        with open(tp) as fh:
            old = json.load(fh)
        if old.get("fine") != raw["fine"] or old.get("arm_a_config") != os.path.abspath(cfg_a_path):
            raise TD.PipelineStop(f"{raw['out']} is the tree arm of {old.get('arm_a_config')} with fine {old.get('fine')}; this "
                                  f"call is {os.path.abspath(cfg_a_path)} with fine {raw['fine']}: remove the directory or give "
                                  f"the run its own --out")
    cfg = TD.load_config(_write_cfg(raw))
    if share_kit and raw.get("kit") != TD.stage_dir(cfg_a, "kit"):
        log(f"tree arm: arm A's kit ({TD.stage_dir(cfg_a, 'kit')}) is not done under its config: the tree arm "
            + (f"uses arm A's existing kit {raw['kit']}" if raw.get("kit") else "builds its own kit from the seeds"))
    rows, beds, summ = build_tree(cfg, models, opts, log, profile)
    raw["regions"] = {"rows": rows, "beds": beds}
    cfg = TD.load_config(_write_cfg(raw))
    res = TD.run(cfg, until=until, log=log)
    lam, _, _, row = _chosen_files(os.path.join(cfg["out"], "tree"))
    doc = dict(arm_a_config=os.path.abspath(cfg_a_path), config=os.path.join(cfg["out"], "config.json"), chosen_lam=lam,
               classes=int(row["classes"]), cut=row["cut"], status=row["status"], regions=raw["regions"], fine=raw["fine"],
               fine_seed=None if fine is None else fine["seed"], models=models, kit=raw.get("kit"), options=opts,
               until=until, tree_summary=summ)
    with open(tp, "w") as fh:
        json.dump(doc, fh, indent=1, default=lambda v: v.item() if hasattr(v, "item") else str(v))
    log(f"tree arm: lambda {lam:g}, {doc['classes']} classes (cut {doc['cut']}); stages {sorted(res)}")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(prog="tree_route", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="the tree arm beside arm A (skips finished stages)")
    r.add_argument("--config", required=True, help="arm A's tissue_domains config")
    r.add_argument("--models", nargs="+", required=True, help="the K = k seed models, in the seeds' order")
    r.add_argument("--out", help="default <arm A out>_tree")
    r.add_argument("--lam", default="auto", help="'auto' (the coarsest lambda with >= --min-classes) or a grid value")
    r.add_argument("--min-classes", type=int, default=None,
                   help="default: the profile's tree_regions.min_classes (needed only for --lam auto without --target-classes)")
    r.add_argument("--target-classes", type=int, help="auto: the lambda whose class count is nearest this (replaces --min-classes)")
    r.add_argument("--keep-technical", action="store_true", help="keep technical factors in the consensus")
    r.add_argument("--tech-regex", default=None,
                   help="technical gene names (re.search; default: the profile's tree_regions.tech_genes; neither: the "
                        "technical-factor detector is UNMEASURED)")
    r.add_argument("--tech-extra", nargs="*", default=None,
                   help="further technical gene names (default: the profile's tree_regions.tech_extra; the flag alone: none)")
    profiles.add_cli_arg(r)
    r.add_argument("--until", choices=UNTIL, default="home")
    r.add_argument("--fine-results", help="a fine-seed run: that seed's program fit (with --fine-model, --fine-seed)")
    r.add_argument("--fine-model")
    r.add_argument("--fine-seed")
    r.add_argument("--no-share-kit", action="store_true", help="build the kit from the seeds instead of copying arm A's")
    a = ap.parse_args(argv)
    fx = [a.fine_results, a.fine_model, a.fine_seed]
    if any(fx) and not all(fx):
        ap.error("--fine-results, --fine-model and --fine-seed go together")
    fine = dict(results=a.fine_results, model=a.fine_model, seed=a.fine_seed) if all(fx) else None
    try:
        run(a.config, a.models, out=a.out, until=a.until, fine=fine, share_kit=not a.no_share_kit,
            lam=a.lam if a.lam == "auto" else float(a.lam), min_classes=a.min_classes, exclude_technical=not a.keep_technical,
            tech_regex=a.tech_regex, tech_extra=TR.NOT_GIVEN if a.tech_extra is None else a.tech_extra,
            target_classes=a.target_classes, profile=a.profile)
    except TD.PipelineStop as e:
        print(f"TREE_ROUTE STOP: {e}", file=sys.stderr)
        return 3
    raw = arm_config(a.config, a.out, not a.no_share_kit, fine, profile=profiles.load(a.profile))
    with open(os.path.join(raw["out"], "TREE_ARM.json")) as fh:
        doc = json.load(fh)
    print(f"TREE_ROUTE_DONE out={raw['out']} lam={doc['chosen_lam']:g} classes={doc['classes']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
