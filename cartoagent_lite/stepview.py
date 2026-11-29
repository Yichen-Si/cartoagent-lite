#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-16 as owner D of the tree-regions port plan: a static step view over
#   finished tissue_domains runs (the PR #36 peel arm) and tree_route runs (the tree arm). It decides nothing: every number
#   is read from a stage's own files (STAGE.json, kit_report, peel draws, tree_report, home_verdicts, STATUS.json) or
#   computed by cartoagent_lite.kit / tree_regions / qc_checks. See PROVENANCE.tsv.
"""stepview — one static page that shows, per dataset, how far each arm of the tissue-domain pipeline got and how the two
arms' region maps compare.

  1 manifest   load_manifest: datasets, each with its fine model, optional fine-model seeds (one tree-arm home run per seed)
               and up to two arms: "pr36" (a tissue_domains config) and "tree" (a tree_route arm config). Paths are relative
               to the manifest; every problem is listed in one ValueError; unknown keys refuse.
  2 steps      step_status / step_matrix: per arm and step one status (present, not run, external-only, not applicable,
               failed), one number with its unit and the file it came from. The arms line up at the region-map row:
                 pr36  sections, kit, peel, region map, coarse, thin, home
                 tree  sections, tree lambda, harmonize, region map, coarse, thin, home
  3 arms       arm_compare: both arms' region labels on the hex rows (raw frame), ARI, Rand, symmetric best Jaccard and its
               coverage over the rows both arms assign, each beside a noise floor (pr36: draw1 vs draw2 stable beds; tree: the
               chosen lambda vs its finer grid neighbour, none with a reason when that neighbour has no clean cut), the beds
               x classes contingency, kept programs by tier, and the UNDERPOWERED flag from either arm's home/STATUS.json.
               ARI and Rand are None with a reason below 2 shared rows or with one class on a side.
  4 classes    class_popups: per arm and class its hexagons, top fine-model programs (home/region_composition.tsv), the
               tree classes' consensus factors of the K = k domain seeds (classes_<lam>.tsv; k from tree_report.json) and
               top background-subtracted genes.
  5 datasets   cross_dataset: per dataset pair, the fine models' program match on shared genes (every pair with its cosine,
               so the page's slider recomputes the matched count), restricted to seed-stable programs where fine seeds
               exist; "not comparable" (species differ, or no shared gene) is kept apart from "no match" (no pair at or above
               the threshold); and a class x class region alignment (sqrt gene-share cosine, Hungarian partners).
  6 page       build: index.html (a fixed template: no dataset value, no network, no library), data/cross.js (step matrix,
               cross-dataset tables) and one data/<id>.js per dataset, loaded on demand by a <script> tag so the page works
               from file://. A data file over MAX_JS_BYTES refuses, naming it.

Frames: every map is drawn in the hex file's raw coordinates, no rotation, with the manifest's frame label beside it.

Profile: the manifest names a declared dataset profile ("profile", top level and optionally per dataset; docs/profiles.md).
Values the manifest or an arm config does not state come from it (options.cos_min <- qc_checks.program_cos_min, the
seed-stability count <- qc_checks.seeds_min, units_per_um <- stepview.units_per_um); a value absent from both refuses
(profiles.ProfileRequired). GATE lines (what a profile value removed) go to stderr; the written files are unchanged.

Usage:
  python -m cartoagent_lite.stepview build --manifest stepview.json --out DIR [--profile NAME|PATH]
"""
import argparse
import base64
import glob
import json
import math
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

ARMS = ("pr36", "tree")
STEPS = {"pr36": ("sections", "kit", "peel", "region map", "coarse", "thin", "home"),
         "tree": ("sections", "tree lambda", "harmonize", "region map", "coarse", "thin", "home")}
MEET = "region map"                              # the row where the two arms line up
STATUSES = ("present", "not run", "external-only", "not applicable", "failed")
STAGE_OF = {"sections": "sections", "kit": "kit", "peel": "peel", "tree lambda": "tree", "harmonize": "tree",
            "coarse": "coarse", "thin": "thin", "home": "home"}       # region map: peel (pr36) / tree (tree)
# Dataset values come from the declared profile (cartoagent_lite.profiles; docs/profiles.md; user ruling 2026-10-27 "profile, not
# default"). The manifest names it as "profile" (top level, and optionally per dataset; a relative path resolves against the
# manifest's directory); `build --profile` replaces the top-level one. Read from it, only where the manifest / arm config
# does not state the value itself:
#   qc_checks.program_cos_min  options.cos_min (the program-match bar; manifest-level profile)
#   qc_checks.seeds_min        seed-stable programs (per dataset)
#   stepview.units_per_um      a dataset's or an arm config's coordinate units per um (per dataset)
# No profile: a missing value refuses (profiles.ProfileRequired names it). max_points is a display / file-size limit (the
# page subsamples the drawn map only, and says so), not a dataset value.
OPTION_KEYS = ("cos_min", "max_points")
OPTION_DEFAULTS = {"max_points": 200000}
PROFILE_MODULE = "stepview"
DATASET_KEYS = ("id", "label", "species", "platform", "lattice_um", "units_per_um", "frame", "fine_model", "fine_seeds", "arms",
                "external", "profile")
DATASET_REQUIRED = ("id", "label", "species", "platform", "lattice_um", "fine_model", "arms")
FRAME_DEFAULT = "raw coordinates, no rotation"
LAM_UNIT = "um^2 x H^2"                          # the tree's lambda: area x squared Hellinger per region
MAX_JS_BYTES = 20 * 1024 * 1024
ID_RE = re.compile(r"^[A-Za-z0-9_-]+$")


# ---------------------------------------------------------------------------------------------------- 1 manifest --------
def _gate(msg):
    """A gate / profile line on stderr (never into an output file: docs/profiles.md, byte-identity rule)."""
    print(f"GATE {msg}", file=sys.stderr, flush=True)


def _profile(ref):
    """The Profile a manifest / dataset entry carries (`profile`: a profile directory path or None = the empty profile)."""
    from cartoagent_lite import profiles
    return profiles.load(ref)


def _units_per_um(prof, where):
    """The profile's stepview.units_per_um (a number > 0); absent -> profiles.ProfileRequired."""
    v = prof.get(PROFILE_MODULE, "units_per_um")
    if not isinstance(v, (int, float)) or isinstance(v, bool) or v <= 0:
        raise ValueError(f"{where}: profile {prof.name} stepview.units_per_um is a number > 0, got {v!r}")
    from cartoagent_lite.profiles import provenance_class
    _gate(f"stepview.units_per_um={v} ({provenance_class(prof.provenance(PROFILE_MODULE, 'units_per_um'))}) {where}: not "
          f"stated, read from profile {prof.name}")
    return float(v)


def load_manifest(path, profile=None):
    """Normalised manifest dict from a JSON path (relative paths against its directory). Raises ValueError listing every
    problem: unknown or missing keys, wrong types, duplicate ids, missing files. profile: a profile name / path that replaces
    the manifest's top-level "profile" (None: use the manifest's). The manifest and each dataset carry the resolved profile
    directory as `profile` (None = the empty profile); a value the manifest omits and the profile lacks refuses
    (profiles.ProfileRequired)."""
    from cartoagent_lite import profiles
    with open(path) as fh:
        raw = json.load(fh)
    base = os.path.dirname(os.path.abspath(path))
    errs = []
    if isinstance(raw, dict):
        top = profiles.load(profile) if profile is not None else profiles.from_config(raw, path)
    else:
        top = profiles.Profile.none()

    def p(v, where, must_exist=True, isdir=False):
        if not isinstance(v, str) or not v:
            errs.append(f"{where}: a path, got {v!r}")
            return None
        q = v if os.path.isabs(v) else os.path.normpath(os.path.join(base, v))
        if must_exist and not (os.path.isdir(q) if isdir else os.path.isfile(q)):
            errs.append(f"{where}: {q} does not exist")
        return q

    if not isinstance(raw, dict):
        raise ValueError(f"{path}: the manifest is a JSON object")
    unknown = sorted(set(raw) - {"title", "options", "datasets", "comment", "profile"})
    if unknown:
        errs.append(f"unknown keys {unknown}")
    if not isinstance(raw.get("title"), str):
        errs.append("missing required key 'title' (a string)")
    opts = {"cos_min": None, **OPTION_DEFAULTS}     # key order as written before the sweep (cross.js is byte-identical)
    o = raw.get("options", {}) or {}
    if not isinstance(o, dict):
        errs.append("options: an object")
        o = {}
    bad = sorted(set(o) - set(OPTION_KEYS))
    if bad:
        errs.append(f"options: unknown keys {bad} (allowed {sorted(OPTION_KEYS)})")
    if "cos_min" in o:
        if not isinstance(o["cos_min"], (int, float)) or isinstance(o["cos_min"], bool) or not 0 <= o["cos_min"] <= 1:
            errs.append(f"options.cos_min: a number in [0, 1], got {o['cos_min']!r}")
        else:
            opts["cos_min"] = float(o["cos_min"])
    else:                                            # not stated: the profile's program-match bar, or a refusal
        opts["cos_min"] = float(top.get("qc_checks", "program_cos_min"))
        _gate(f"qc_checks.program_cos_min={opts['cos_min']} "
              f"({profiles.provenance_class(top.provenance('qc_checks', 'program_cos_min'))}) options.cos_min not stated, "
              f"read from profile {top.name}")
    if "max_points" in o:
        if not isinstance(o["max_points"], int) or isinstance(o["max_points"], bool) or o["max_points"] < 1:
            errs.append(f"options.max_points: an integer >= 1, got {o['max_points']!r}")
        else:
            opts["max_points"] = o["max_points"]
    dss = raw.get("datasets")
    if not isinstance(dss, list) or not dss:
        errs.append("datasets: a non-empty list")
        dss = []
    out, seen = [], set()
    for i, d in enumerate(dss):
        w = f"datasets[{i}]"
        if not isinstance(d, dict):
            errs.append(f"{w}: an object")
            continue
        w = f"datasets[{i}] ({d.get('id', '?')})"
        unk = sorted(set(d) - set(DATASET_KEYS) - {"comment"})
        if unk:
            errs.append(f"{w}: unknown keys {unk}")
        errs += [f"{w}: missing required key {k!r}" for k in DATASET_REQUIRED if k not in d]
        ds = dict(id=str(d.get("id", "")), label=str(d.get("label", "")), species=str(d.get("species", "")),
                  platform=str(d.get("platform", "")), frame=str(d.get("frame", FRAME_DEFAULT)), base=base)
        if not ID_RE.match(ds["id"]):
            errs.append(f"{w}: id must match {ID_RE.pattern} (it names data/<id>.js)")
        elif ds["id"] in seen:
            errs.append(f"{w}: duplicate id {ds['id']!r}")
        seen.add(ds["id"])
        dprof = top
        if "profile" in d:                           # a dataset's own profile (a name or a path, relative to the manifest)
            dprof = profiles.load(d["profile"], base_dir=base)
        ds["profile"] = dprof.path                   # JSON-safe: the profile directory, None = the empty profile
        for k in ("lattice_um", "units_per_um"):
            if k == "units_per_um" and k not in d:   # not stated: the dataset's profile, or a refusal (no 1.0 default)
                v = _units_per_um(dprof, w)
            else:
                v = d.get(k)
            if v is None:
                ds[k] = None
            elif not isinstance(v, (int, float)) or isinstance(v, bool) or v <= 0:
                errs.append(f"{w}: {k} is a number > 0, got {v!r}")
                ds[k] = None
            else:
                ds[k] = float(v)
        fm = d.get("fine_model")
        if isinstance(fm, dict) and set(fm) == {"results", "model", "label"}:
            ds["fine_model"] = dict(results=p(fm["results"], f"{w}.fine_model.results"),
                                    model=p(fm["model"], f"{w}.fine_model.model"), label=str(fm["label"]))
        elif "fine_model" in d:
            errs.append(f"{w}: fine_model is {{'results', 'model', 'label'}}, got {fm!r}")
        seeds = d.get("fine_seeds")
        ds["fine_seeds"] = None
        if seeds is not None:
            if not isinstance(seeds, list) or len(seeds) < 2 or not all(isinstance(s, dict) and set(s) == {"model", "home"}
                                                                        for s in seeds):
                errs.append(f"{w}: fine_seeds is a list of >= 2 {{'model', 'home'}} (seed 1 first), got {seeds!r}")
            else:
                ds["fine_seeds"] = [dict(model=p(s["model"], f"{w}.fine_seeds[{j}].model"),
                                         home=p(s["home"], f"{w}.fine_seeds[{j}].home", isdir=True)) for j, s in enumerate(seeds)]
                fmm = ds.get("fine_model", {}).get("model")
                s1 = ds["fine_seeds"][0]["model"]
                if fmm and s1 and os.path.realpath(fmm) != os.path.realpath(s1):
                    errs.append(f"{w}: fine_seeds[0].model must be the fine_model's model (seed 1 names the programs)")
        arms = d.get("arms")
        ds["arms"] = {}
        if not isinstance(arms, dict) or not arms or set(arms) - set(ARMS):
            if "arms" in d:
                errs.append(f"{w}: arms is a non-empty object with keys among {list(ARMS)}, got {arms!r}")
        else:
            for a, v in arms.items():
                if not isinstance(v, dict) or set(v) != {"config"}:
                    errs.append(f"{w}: arms.{a} is {{'config': path}}, got {v!r}")
                    continue
                ds["arms"][a] = dict(config=p(v["config"], f"{w}.arms.{a}.config"))
        ext = d.get("external", {}) or {}
        ds["external"] = {}
        if not isinstance(ext, dict):
            errs.append(f"{w}: external is an object {{'<arm>.<step>': 'where it lives'}}")
            ext = {}
        for k, v in ext.items():
            a, _, s = k.partition(".")
            if a not in ARMS or s not in STEPS[a] or not isinstance(v, str):
                errs.append(f"{w}: external key {k!r} is not <arm>.<step> of {dict((x, list(STEPS[x])) for x in ARMS)} "
                            f"with a string value")
                continue
            ds["external"][k] = v
        out.append(ds)
    if errs:
        raise ValueError(f"{path}: " + "; ".join(errs))
    return dict(title=raw["title"], options=opts, datasets=out, path=os.path.abspath(path), base=base, profile=top.path)


def arm_settings(config_path, profile=None):
    """The entries of an arm's config this view reads: out, name, hex, features, fine (paths resolved against the config's
    directory, as tissue_domains.load_config does). Read as JSON, not through load_config, so the view needs neither the
    tree hook nor every input of the run. units_per_um: the config's, else the stepview.units_per_um of the config's own
    "profile" when it names one, else of the dataset profile (profile: name / path / Profile / None); absent refuses."""
    with open(config_path) as fh:
        raw = json.load(fh)
    base = os.path.dirname(os.path.abspath(config_path))
    miss = [k for k in ("name", "out") if k not in raw]
    if miss:
        raise ValueError(f"{config_path}: missing {miss}")

    def path(v):
        return v if os.path.isabs(v) else os.path.normpath(os.path.join(base, v))

    fine = raw.get("fine") or {}
    if "units_per_um" in raw:
        upu = raw["units_per_um"]
    else:                                            # the config's own "profile" first (relative to the config), then the caller's
        from cartoagent_lite import profiles
        prof = profiles.from_config(raw, config_path) if raw.get("profile") is not None else _profile(profile)
        upu = _units_per_um(prof, config_path)
    return dict(config=os.path.abspath(config_path), name=str(raw["name"]), out=path(raw["out"]),
                hex=path(raw["hex"]) if raw.get("hex") else None, features=path(raw["features"]) if raw.get("features") else None,
                fine={k: path(v) for k, v in fine.items()}, lattice_um=float(raw.get("lattice_um", 0) or 0),
                units_per_um=float(upu))


def _arms(ds):
    return {a: arm_settings(v["config"], ds.get("profile")) for a, v in ds["arms"].items()}


# ---------------------------------------------------------------------------------------------------- 2 steps -----------
def _tsv(path):
    import pandas as pd
    return pd.read_csv(path, sep="\t")


def _json(path):
    with open(path) as fh:
        return json.load(fh)


def lam_tag(lam):
    """A lambda as tree_regions writes it in file names."""
    from cartoagent_lite.tree_regions import lam_tag as tag
    return tag(lam)


LAM_RTOL = 1e-5                                  # lambda_path.tsv writes lambda with 6 significant digits


def tree_files(arm_out):
    """{"report", "chosen_lam", "neighbour_lams", "path" (lambda_path.tsv), "row" (its row at the chosen lambda),
    "files": {lam: (rows_npz, beds_tsv, classes_tsv)}, "dir"} of a tree arm's <out>/tree/. Files are found by lam_tag in the
    tree directory itself (the report's absolute paths are not trusted after a move); the chosen lambda's files must exist,
    a neighbour's are listed only when present."""
    d = os.path.join(arm_out, "tree")
    rp = os.path.join(d, "tree_report.json")
    if not os.path.isfile(rp):
        raise ValueError(f"{d}: no tree_report.json")
    rep = _json(rp)
    for k in ("chosen_lam", "neighbour_lams"):
        if k not in rep:
            raise ValueError(f"{rp}: no {k!r}")

    def find(lam):
        t = lam_tag(lam)
        f = (os.path.join(d, f"tree_{t}_rows.npz"), os.path.join(d, f"tree_{t}_beds.tsv"), os.path.join(d, f"classes_{t}.tsv"))
        return f if os.path.isfile(f[0]) and os.path.isfile(f[1]) else None

    chosen = float(rep["chosen_lam"])
    if find(chosen) is None:
        raise ValueError(f"{d}: no tree_{lam_tag(chosen)}_rows.npz / _beds.tsv for the chosen lambda {chosen:g}")
    lp = os.path.join(d, "lambda_path.tsv")
    if not os.path.isfile(lp):
        raise ValueError(f"{d}: no lambda_path.tsv")
    path = _tsv(lp)
    hit = path[np.isclose(path.lam.astype(float), chosen, rtol=LAM_RTOL, atol=0)]
    if len(hit) != 1:
        raise ValueError(f"{lp}: {len(hit)} rows at the chosen lambda {chosen:g}")
    nb = {float(l): find(l) for l in rep["neighbour_lams"]}
    return dict(report=rep, chosen_lam=chosen, neighbour_lams=sorted(nb), path=path, row=hit.iloc[0].to_dict(),
                files={chosen: find(chosen), **{k: v for k, v in nb.items() if v is not None}}, dir=d)


def _lam_status(path, lam):
    """The harmonize status of lambda_path.tsv (a DataFrame) at lam; refuses unless exactly one row matches."""
    hit = path[np.isclose(path.lam.astype(float), lam, rtol=LAM_RTOL, atol=0)]
    if len(hit) != 1:
        raise ValueError(f"lambda_path.tsv: {len(hit)} rows at lambda {lam:g}")
    return str(hit.iloc[0]["status"])


def _stable_beds(beds_tsv):
    """Bed ids that are regions: stable 1, n_hex > 0, not the peel's RESIDUE bed."""
    b = _tsv(beds_tsv)
    for c in ("bed", "stable", "n_hex"):
        if c not in b.columns:
            raise ValueError(f"{beds_tsv}: no {c!r} column")
    keep = (b.stable.astype(int) == 1) & (b.n_hex.astype(int) > 0) & (b.bed.astype(int) >= 0)
    if "top_genes" in b.columns:
        keep &= b.top_genes.astype(str) != "RESIDUE"
    return set(b.bed[keep].astype(int))


def record_files(arm_out, name):
    """(rows_npz, beds_tsv) of a pr36 arm's draw of record."""
    m = _marker(os.path.join(arm_out, "peel"))
    rec = (m or {}).get("info", {}).get("record_draw")
    if not rec:
        raise ValueError(f"{arm_out}/peel: no draw of record (peel STAGE.json info.record_draw)")
    return draw_files(arm_out, name, rec)


def draw_files(arm_out, name, draw):
    d = os.path.join(arm_out, "peel", draw)
    return os.path.join(d, f"peel_{name}_rows.npz"), os.path.join(d, f"peel_{name}_beds.tsv")


def _marker(d):
    from cartoagent_lite.tissue_domains import read_marker
    return read_marker(d)


def _building(d):
    """A .BUILDING.json in d or in one of its draw directories (an unfinished build)."""
    return [p for p in [os.path.join(d, ".BUILDING.json")] + glob.glob(os.path.join(d, "draw*", ".BUILDING.json"))
            if os.path.isfile(p)]


def step_status(arm_out, step, arm="pr36", name=None, external=None):
    """(status, value, unit, source) of one step of one arm. arm_out None (arm absent) or a step not in the arm ->
    "not applicable"; no local marker and an `external` note -> "external-only" (source = the note); an unfinished build
    (.BUILDING.json without STAGE.json), a kit without a cut or a harmonize status other than "cut ..." -> "failed"; no
    directory -> "not run". name = the arm config's `name` (the pr36 region map's peel_<name>_beds.tsv)."""
    if arm_out is None or step not in STEPS[arm]:
        return "not applicable", None, "", ""
    stage = STAGE_OF.get(step) or ("peel" if arm == "pr36" else "tree")
    d = os.path.join(arm_out, stage)
    m = _marker(d) if os.path.isdir(d) else None
    if m is None:
        bld = _building(d) if os.path.isdir(d) else []
        if bld:
            return "failed", None, "unfinished build", bld[0]
        if external:
            return "external-only", None, "", external
        return "not run", None, "", d
    info = m.get("info") or {}
    src = os.path.join(d, "STAGE.json")
    if step == "sections":
        return "present", int(info["n_sections"]), "sections", src
    if step == "kit":
        if info.get("cut") is None:
            return "failed", None, "NO-CLEAN-CUT", src
        cl = os.path.join(d, "classes.tsv")
        n = len(_tsv(cl)) if os.path.isfile(cl) else 0
        return "present", round(float(info["cut"]), 4), f"cut, {n} classes", src
    if step == "peel":
        rec, ss = info["record_draw"], info["stable_share"]
        share = ss[int(rec[-1]) - 1] if isinstance(ss, list) else ss
        return "present", round(100 * float(share), 1), f"% stable ({rec} of record)", src
    if step == MEET:
        if arm == "pr36":
            if name is None:
                raise ValueError("step_status: the pr36 region map needs the arm config's name")
            beds = record_files(arm_out, name)[1]
        else:
            t = tree_files(arm_out)
            beds = t["files"][t["chosen_lam"]][1]
        return "present", len(_stable_beds(beds)), "regions", beds
    if step in ("tree lambda", "harmonize"):
        t = tree_files(arm_out)
        r = t["row"]
        lp = os.path.join(t["dir"], "lambda_path.tsv")
        if step == "tree lambda":
            return "present", t["chosen_lam"], f"{LAM_UNIT}, {int(r['regions'])} regions", os.path.join(t["dir"], "tree_report.json")
        st = str(r["status"])
        if not st.startswith("cut"):
            return "failed", None, st, lp
        return "present", int(r["classes"]), f"classes, cut {float(r['cut']):.3f}", lp
    if step == "coarse":
        return "present", int(info["coarse_domains"]), "coarse domains", src
    if step == "thin":
        return "present", int(info["admitted"]), "admitted units", src
    if step == "home":
        hv = os.path.join(d, "home_verdicts.tsv")
        if not os.path.isfile(hv):
            return "failed", None, "no home_verdicts.tsv", src
        v = _tsv(hv)
        kept = v[v.kept.astype(str).str.lower() == "true"]
        return "present", int(kept.factor.nunique()), "kept programs", hv
    raise ValueError(f"step_status: unknown step {step!r}")


def step_matrix(manifest):
    """Rows (arm, step) in arm order, each with one cell per dataset id: {status, value, unit, source}."""
    arms = {ds["id"]: _arms(ds) for ds in manifest["datasets"]}
    rows = []
    for a in ARMS:
        for s in STEPS[a]:
            cells = {}
            for ds in manifest["datasets"]:
                cfg = arms[ds["id"]].get(a)
                st, v, u, src = step_status(cfg["out"] if cfg else None, s, a, name=cfg["name"] if cfg else None,
                                            external=ds["external"].get(f"{a}.{s}"))
                cells[ds["id"]] = dict(status=st, value=v, unit=u, source=src)
            rows.append(dict(arm=a, step=s, meet=s == MEET, cells=cells))
    return rows


# ---------------------------------------------------------------------------------------------------- 3 arms ------------
def hex_rows(arm_out):
    """(x, y, section) of the hex rows from <out>/sections/sections.npz."""
    p = os.path.join(arm_out, "sections", "sections.npz")
    if not os.path.isfile(p):
        raise ValueError(f"{p}: missing (the sections stage has not run)")
    z = np.load(p)
    return z["x"].astype(np.float64), z["y"].astype(np.float64), z["section"].astype(np.int64)


def rows_labels(npz, hx, hy, stable=None, tol=None):
    """(labels, intissue) of a region rows file on the hex rows: every hex row, in hex-file order (the peel's and the tree's
    format), each within tol raw units of its hex row (pitch / 4, the census's join; default 1e-2). stable: bed ids kept as
    regions (others -> -1; off-tissue rows -> -1 too)."""
    tol = 1e-2 if tol is None else tol   # engineering tolerance (an arm config without lattice_um): it only decides whether the
                                         # rows file IS the hex rows (refuse or not); it changes no label (left in code)
    z = np.load(npz)
    for k in ("x", "y", "bed", "intissue"):
        if k not in z.files:
            raise ValueError(f"{npz}: no {k!r} array")
    if len(z["x"]) != len(hx) or not (np.allclose(z["x"], hx, rtol=0, atol=tol) and np.allclose(z["y"], hy, rtol=0, atol=tol)):
        raise ValueError(f"{npz}: {len(z['x'])} rows, not the {len(hx)} hex rows in hex-file order")
    lab = z["bed"].astype(np.int64)
    it = z["intissue"].astype(bool)
    if stable is not None:
        lab = np.where(np.isin(lab, sorted(stable)) & it, lab, -1)
    return lab, it


def arm_labels(arms, which, hx, hy):
    """Region labels on the hex rows per arm: {arm: dict(lab, intissue, rows, beds, classes, cut, extra)}; extra = the noise
    floor's second labelling (pr36 draw2 vs draw1 stable beds; tree the finer grid neighbour)."""
    out = {}
    if "pr36" in which:
        c = arms["pr36"]
        tol = c["lattice_um"] * c["units_per_um"] / 4 or None   # pitch / 4 raw units
        rows, beds = record_files(c["out"], c["name"])
        lab, it = rows_labels(rows, hx, hy, _stable_beds(beds), tol)
        draws = [rows_labels(r, hx, hy, _stable_beds(b), tol)[0] for r, b in (draw_files(c["out"], c["name"], f"draw{n}") for n in (1, 2))
                 if os.path.isfile(r)]
        km = _marker(os.path.join(c["out"], "kit")) or {}
        out["pr36"] = dict(lab=lab, intissue=it, rows=rows, beds=beds, classes=len(_stable_beds(beds)),
                           cut=(km.get("info") or {}).get("cut"), floor_pair=draws if len(draws) == 2 else None,
                           floor_what="draw1 vs draw2 stable beds")
    if "tree" in which:
        c = arms["tree"]
        tol = c["lattice_um"] * c["units_per_um"] / 4 or None
        t = tree_files(c["out"])
        rows, beds, cls_tsv = t["files"][t["chosen_lam"]]
        lab, it = rows_labels(rows, hx, hy, _stable_beds(beds), tol)
        finer = [l for l in t["neighbour_lams"] if l < t["chosen_lam"] * (1 - LAM_RTOL)]
        pair, what = None, "no finer grid neighbour"
        if finer:
            fl = max(finer)
            st = _lam_status(t["path"], fl)
            if not st.startswith("cut"):
                what = f"the finer neighbour {fl:g} has no classes ({st}): no noise floor"
            elif fl not in t["files"]:
                what = f"the finer neighbour {fl:g} has no region files on disk: no noise floor"
            else:
                fr, fb, _ = t["files"][fl]
                pair = [lab, rows_labels(fr, hx, hy, _stable_beds(fb), tol)[0]]
                what = f"lambda {t['chosen_lam']:g} vs its finer neighbour {fl:g}"
        out["tree"] = dict(lab=lab, intissue=it, rows=rows, beds=beds, classes_tsv=cls_tsv, classes=int(t["row"]["classes"]),
                           cut=float(t["row"]["cut"]) if str(t["row"]["status"]).startswith("cut") else None,
                           chosen_lam=t["chosen_lam"], floor_pair=pair, floor_what=what)
    return out


def agreement(a, b):
    """ARI and Rand over the rows both labellings assign, the symmetric best Jaccard and its coverage over all rows. Fewer
    than 2 rows assigned by both, or one class on either side over them, -> ari and rand None with `reason` (kit.adjusted_rand
    returns 1.0 there, which would read as perfect agreement); sym_match None when either side assigns nothing."""
    from cartoagent_lite.kit import adjusted_rand
    from cartoagent_lite.tree_regions import rand_index, sym_match
    a, b = np.asarray(a), np.asarray(b)
    both = (a >= 0) & (b >= 0)
    n = int(both.sum())
    score, cov = sym_match(a, b)
    out = dict(n_both=n, ari=None, rand=None, sym_match=None if np.isnan(score) else float(score), coverage=float(cov),
               reason=None)
    na, nb = (len(np.unique(v[both])) for v in (a, b))
    if n < 2:
        out["reason"] = f"{n} hexagon(s) assigned by both: no ARI / Rand"
    elif na < 2 or nb < 2:
        out["reason"] = f"one class on a side over the {n:,} hexagons both assign ({na} vs {nb}): no ARI / Rand"
    else:
        out.update(ari=adjusted_rand(a[both], b[both]), rand=rand_index(a[both], b[both]))
    if out["sym_match"] is None:
        out["reason"] = (out["reason"] + "; " if out["reason"] else "") + "a side assigns no hexagon: no sym match"
    return out


def contingency(a, b):
    """Beds (rows) x classes (columns) over the rows both assign: {"rows": ids, "cols": ids, "counts": [[...]]}."""
    both = (a >= 0) & (b >= 0)
    ua, ia = np.unique(a[both], return_inverse=True)
    ub, ib = np.unique(b[both], return_inverse=True)
    C = np.zeros((len(ua), len(ub)), np.int64)
    np.add.at(C, (ia, ib), 1)
    return dict(rows=ua.tolist(), cols=ub.tolist(), counts=C.tolist())


def read_model(path):
    """(genes, B (G, K)) of a punkst model.tsv; K = its integer-named columns."""
    from cartoagent_lite.punkst_io import read_beta
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
    k = sum(1 for c in h[1:] if c.strip().lstrip("-").isdigit())
    if k == 0:
        raise ValueError(f"{path}: no factor columns")
    return read_beta(path, k)


def home_kept(home_dir):
    """{tier: set} kept programs of a home stage directory (qc_checks.kept_programs)."""
    from cartoagent_lite.qc_checks import kept_programs
    return {t: set(int(f) for f in s) for t, s in kept_programs(home_dir).items()}


def calibration(home_dir):
    p = os.path.join(home_dir, "STATUS.json")
    return str(_json(p).get("calibration", "")) if os.path.isfile(p) else None


def _records(df):
    return json.loads(df.to_json(orient="records")) if df is not None else None


def arm_compare(ds, max_points=OPTION_DEFAULTS["max_points"], cos_min=None):
    """Both arms of one dataset side by side (see the module docstring, step 3). With one arm, or an arm without a region
    map, the numbers are None and `reason` says why; the maps of the arms that have one are still returned. cos_min:
    explicit (build passes options.cos_min), else the dataset profile's qc_checks.program_cos_min (absent: refuses)."""
    if cos_min is None:
        cos_min = float(_profile(ds.get("profile")).get("qc_checks", "program_cos_min"))
    arms = _arms(ds)
    have = [a for a in ARMS if a in arms and step_status(arms[a]["out"], MEET, a, name=arms[a]["name"])[0] == "present"]
    res = dict(frame=ds["frame"], arms=have, maps={}, numbers=None, floors={}, contingency=None, kept=None, calibration={},
               underpowered=False, reason=None)
    for a in arms:
        cal = calibration(os.path.join(arms[a]["out"], "home"))
        res["calibration"][a] = cal
        res["underpowered"] |= bool(cal and cal.startswith("UNDERPOWERED"))
    if not have:
        res["reason"] = "no arm has a region map"
        return res
    hx, hy, _ = hex_rows(arms[have[0]]["out"])
    for a in have[1:]:
        x2, y2, _ = hex_rows(arms[a]["out"])
        if len(x2) != len(hx) or not np.allclose(x2, hx) or not np.allclose(y2, hy):
            raise ValueError(f"{ds['id']}: the arms' sections.npz hold different hex rows: not the same slide")
    L = arm_labels(arms, have, hx, hy)
    for a in have:
        res["maps"][a] = dict(encode_map(hx, hy, L[a]["lab"], max_points), classes=L[a]["classes"], cut=L[a]["cut"],
                              source=L[a]["rows"])
        fp = L[a]["floor_pair"]
        res["floors"][a] = dict(what=L[a]["floor_what"], **(agreement(*fp) if fp else {}))
    if len(have) < 2:
        res["reason"] = f"only the {have[0]} arm has a region map"
        return res
    a, b = L["pr36"]["lab"], L["tree"]["lab"]
    res["numbers"] = agreement(a, b)
    res["contingency"] = contingency(a, b)
    homes = {x: os.path.join(arms[x]["out"], "home") for x in ARMS}
    if all(os.path.isfile(os.path.join(h, "home_verdicts.tsv")) for h in homes.values()):
        from cartoagent_lite.qc_checks import compare_kept, program_match
        ka, kb = home_kept(homes["pr36"]), home_kept(homes["tree"])
        ma, mb = arms["pr36"]["fine"].get("model"), arms["tree"]["fine"].get("model")
        if not ma or not mb:
            raise ValueError(f"{ds['id']}: an arm config has no fine.model")
        if os.path.realpath(ma) == os.path.realpath(mb):
            res["kept"] = dict(by="factor id (same fine model)", table=_records(compare_kept(ka, kb, cos_min=cos_min)))
        else:
            pm = program_match(*read_model(ma), *read_model(mb), cos_min=cos_min)
            if pm["n_shared"] == 0:     # nothing compared: no both / a_only / b_only counts (unmeasured, not "no overlap")
                res["kept"] = dict(by=None, table=None, reason="the arms' fine models share no gene: kept programs not compared")
            else:
                res["kept"] = dict(by=f"program_match pairs (cosine >= {cos_min})",
                                   table=_records(compare_kept(ka, kb, pairs=pm["pairs"], cos_min=cos_min)))
    else:
        res["kept"] = dict(by=None, table=None, reason="an arm has no home/home_verdicts.tsv")
    return res


# ---------------------------------------------------------------------------------------------------- 4 classes ---------
def _region_composition(home_dir):
    p = os.path.join(home_dir, "region_composition.tsv")
    if not os.path.isfile(p):
        return {}
    out = {}
    for r in _tsv(p).itertuples():
        if not str(r.region).startswith("P"):
            continue
        tops = []
        for tok in str(r.suggested).split() if isinstance(r.suggested, str) else []:
            f, _, s = tok.partition(":")
            tops.append([int(f), float(s)])
        out[int(str(r.region)[1:])] = tops[:3]
    return out


def class_popups(ds):
    """{arm: {class id (str): {n_hex, fine_factors [[factor, share]], fine_model, consensus_factors and consensus_k (tree:
    the domain seeds' K from tree_report.json settings.k), top_genes}}}.
    Top genes stream the arm's hex file once (tree_regions.class_top_genes); an arm without a region map is left out."""
    from cartoagent_lite.kit import read_features
    from cartoagent_lite.tree_regions import class_top_genes
    arms = _arms(ds)
    have = [a for a in ARMS if a in arms and step_status(arms[a]["out"], MEET, a, name=arms[a]["name"])[0] == "present"]
    if not have:
        return {}
    hx, hy, _ = hex_rows(arms[have[0]]["out"])
    L = arm_labels(arms, have, hx, hy)
    out = {}
    for a in have:
        c = arms[a]
        for k in ("hex", "features"):
            if not c[k] or not os.path.isfile(c[k]):
                raise ValueError(f"{c['config']}: {k} {c[k]} is missing: class genes need the arm's hex file and features")
        lab, it = L[a]["lab"], L[a]["intissue"]
        genes = read_features(c["features"])
        top = class_top_genes(c["hex"], lab, it, genes, n_top=6)
        comp = _region_composition(os.path.join(c["out"], "home"))
        cons, ck = {}, None
        if a == "tree":
            ck = (tree_files(c["out"])["report"].get("settings") or {}).get("k")     # the domain seeds' K (tree_report)
            if os.path.isfile(L[a]["classes_tsv"]):
                ct = _tsv(L[a]["classes_tsv"])
                cons = {int(r["class"]): str(r["top_factors"]) for _, r in ct.iterrows()}
        ids, n = np.unique(lab[lab >= 0], return_counts=True)
        out[a] = {str(int(k)): dict(n_hex=int(m), fine_factors=comp.get(int(k), []), fine_model=ds["fine_model"]["label"],
                                    consensus_factors=cons.get(int(k)) if a == "tree" else None,
                                    consensus_k=int(ck) if ck is not None else None, top_genes=list(top.get(int(k), [])))
                  for k, m in zip(ids, n)}
    return out


# ---------------------------------------------------------------------------------------------------- 5 datasets --------
def _program_col(df):
    for c in ("program", "factor", "a"):
        if c in df.columns:
            return c
    raise ValueError(f"seed_stability: no program id column among {list(df.columns)}")


def stable_programs(ds, cos_min):
    """Seed-1 program ids kept in >= qc_checks.seeds_min fine seeds (qc_checks.seed_stability; seeds_min from the dataset's
    profile, absent: refuses), or None without fine_seeds. The removal is logged on stderr (GATE line)."""
    if not ds["fine_seeds"]:
        return None
    from cartoagent_lite.profiles import provenance_class
    from cartoagent_lite.qc_checks import seed_stability
    prof = _profile(ds.get("profile"))
    seeds_min = prof.get("qc_checks", "seeds_min")
    models = [read_model(s["model"]) for s in ds["fine_seeds"]]
    kept = [set().union(set(), *home_kept(s["home"]).values()) for s in ds["fine_seeds"]]
    st = seed_stability(models, kept, cos_min=cos_min, seeds_min=seeds_min)
    col = _program_col(st)
    out = set(int(v) for v in st.loc[st.stable.astype(bool), col])
    _gate(f"qc_checks.seeds_min={seeds_min} ({provenance_class(prof.provenance('qc_checks', 'seeds_min'))}) dataset "
          f"{ds['id']}: {len(out)} of {len(st)} seed-1 programs seed-stable over {len(models)} seeds at cosine >= {cos_min}; "
          f"{len(st) - len(out)} removed from the cross-dataset pairs")
    return out


def region_profiles(ds):
    """(arm, class ids, genes, class x gene counts) of the dataset's tree arm (else its pr36 arm), or None without a region
    map. Counts over each class's rows (peel.profiles_from_file, one pass over the hex file)."""
    from cartoagent_lite.kit import read_features
    from cartoagent_lite.peel import profiles_from_file
    arms = _arms(ds)
    for a in ("tree", "pr36"):
        if a in arms and step_status(arms[a]["out"], MEET, a, name=arms[a]["name"])[0] == "present":
            c = arms[a]
            hx, hy, _ = hex_rows(c["out"])
            lab = arm_labels(arms, [a], hx, hy)[a]["lab"]
            ids, dom = np.unique(lab, return_inverse=True)
            if ids[0] < 0:
                dom = dom - 1
                ids = ids[1:]
            genes = read_features(c["features"])
            return a, ids.tolist(), genes, profiles_from_file(c["hex"], dom, len(ids), len(genes))
    return None


def region_alignment(pa, pb):
    """Class x class cosine of sqrt gene-share profiles (kit.sqrt_cosine) on the genes both share, with Hungarian partners."""
    from scipy.optimize import linear_sum_assignment
    from cartoagent_lite.kit import sqrt_cosine
    (arm_a, ida, ga, Pa), (arm_b, idb, gb, Pb) = pa, pb
    gi = {g: i for i, g in enumerate(gb)}
    ia = [i for i, g in enumerate(ga) if g in gi]
    if not ia:
        return dict(n_shared=0, arms=[arm_a, arm_b], partners=[])
    ib = [gi[ga[i]] for i in ia]
    shared = ia
    S = sqrt_cosine(np.vstack([Pa[:, ia], Pb[:, ib]]).astype(np.float64))[: len(ida), len(ida):]
    r, c = linear_sum_assignment(-S)
    return dict(n_shared=len(shared), arms=[arm_a, arm_b],
                partners=[[int(ida[i]), int(idb[j]), round(float(S[i, j]), 4)] for i, j in zip(r, c)])


def cross_dataset(manifest):
    """Per dataset pair (see the module docstring, step 5): {"pairs": [{a, b, status, reason, n_shared, pairs, matched,
    stable_filter, regions}]}. status: "not comparable" (species differ / no shared gene), "no match" or "match"."""
    from cartoagent_lite.qc_checks import program_match
    cos_min = manifest["options"]["cos_min"]
    dss = manifest["datasets"]
    models = {d["id"]: read_model(d["fine_model"]["model"]) for d in dss}
    stable = {d["id"]: stable_programs(d, cos_min) for d in dss}
    regions = {d["id"]: region_profiles(d) for d in dss}
    out = []
    for i in range(len(dss)):
        for j in range(i + 1, len(dss)):
            A, B = dss[i], dss[j]
            row = dict(a=A["id"], b=B["id"], status=None, reason=None, n_shared=0, pairs=[], matched=None,  # None = not compared
                       stable_filter={A["id"]: stable[A["id"]] is not None, B["id"]: stable[B["id"]] is not None}, regions=None)
            if A["species"] != B["species"]:
                row.update(status="not comparable", reason=f"species differ ({A['species']} vs {B['species']})")
                out.append(row)
                continue
            pm = program_match(*models[A["id"]], *models[B["id"]], cos_min=cos_min)
            row["n_shared"] = int(pm["n_shared"])
            if row["n_shared"] == 0:
                row.update(status="not comparable", reason="no shared gene")
                out.append(row)
                continue
            sa, sb = stable[A["id"]], stable[B["id"]]
            prs = [[int(p[0]), int(p[1]), round(float(p[2]), 4)] for p in pm["pairs"]
                   if (sa is None or int(p[0]) in sa) and (sb is None or int(p[1]) in sb)]
            row["pairs"] = prs
            row["matched"] = sum(1 for p in prs if p[2] >= cos_min)
            row["status"] = "match" if row["matched"] else "no match"
            if regions[A["id"]] and regions[B["id"]]:
                row["regions"] = region_alignment(regions[A["id"]], regions[B["id"]])
            else:
                row["regions"] = dict(reason="a dataset has no region map")
            out.append(row)
    return dict(cos_min=cos_min, pairs=out)


# ---------------------------------------------------------------------------------------------------- 6 page ------------
def encode_map(x, y, lab, max_points):
    """{n, shown, subsampled, seed, x, y, lab}: base64 float32 / int32 arrays; above max_points a fixed-seed random subset
    (sorted) is shown, and the dict says so."""
    x, y, lab = np.asarray(x), np.asarray(y), np.asarray(lab)
    assert len(x) == len(y) == len(lab), "encode_map: x, y and lab differ in length"
    n = len(x)
    pick = np.arange(n)
    sub = n > max_points
    if sub:
        pick = np.sort(np.random.default_rng(0).choice(n, max_points, replace=False))

    def b64(a, t):
        return base64.b64encode(np.ascontiguousarray(a[pick], dtype=t).tobytes()).decode()

    return dict(n=int(n), shown=int(len(pick)), subsampled=bool(sub), seed=0 if sub else None, x=b64(x, "<f4"), y=b64(y, "<f4"),
                lab=b64(lab, "<i4"))


def _clean(v):
    """JSON-safe: numpy scalars to Python, NaN / inf to None, sets to sorted lists."""
    if isinstance(v, dict):
        return {str(k): _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if isinstance(v, (set, frozenset)):
        return sorted(_clean(x) for x in v)
    if isinstance(v, np.ndarray):
        return _clean(v.tolist())
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        return None
    return v


def _write_js(path, var, key, doc):
    body = json.dumps(_clean(doc), allow_nan=False, separators=(",", ":"))
    js = (f"window.{var}=window.{var}||{{}};window.{var}[{json.dumps(key)}]={body};\n" if key is not None
          else f"window.{var}={body};\n")
    data = js.encode()
    if len(data) > MAX_JS_BYTES:
        raise ValueError(f"{path}: {len(data):,} bytes > {MAX_JS_BYTES:,}: lower options.max_points")
    with open(path, "wb") as fh:
        fh.write(data)
    return path


def build(manifest_path, out_dir, log=print, profile=None):
    """Write <out_dir>/index.html, data/cross.js and data/<id>.js per dataset; returns their paths. profile: replaces the
    manifest's top-level "profile" (None: the manifest's own; neither = the empty profile, which refuses any value the
    manifest does not state)."""
    man = load_manifest(manifest_path, profile)
    os.makedirs(os.path.join(out_dir, "data"), exist_ok=True)
    o = man["options"]
    matrix = step_matrix(man)
    paths = []
    for ds in man["datasets"]:
        cmp_ = arm_compare(ds, max_points=o["max_points"], cos_min=o["cos_min"])
        pops = class_popups(ds)
        doc = dict(id=ds["id"], label=ds["label"], species=ds["species"], platform=ds["platform"], lattice_um=ds["lattice_um"],
                   units_per_um=ds["units_per_um"], frame=ds["frame"], fine_model=ds["fine_model"]["label"], compare=cmp_,
                   popups=pops)
        p = _write_js(os.path.join(out_dir, "data", f"{ds['id']}.js"), "STEPVIEW", ds["id"], doc)
        paths.append(p)
        log(f"stepview: {ds['id']}: arms with a region map {cmp_['arms']}"
            + (f"; ARI {cmp_['numbers']['ari']}" if cmp_["numbers"] else f"; {cmp_['reason']}")
            + ("; UNDERPOWERED" if cmp_["underpowered"] else ""))
    cross = cross_dataset(man)
    idx = dict(title=man["title"], options=o, arms={a: list(STEPS[a]) for a in ARMS}, meet=MEET, statuses=list(STATUSES),
               datasets=[dict(id=d["id"], label=d["label"], species=d["species"], platform=d["platform"]) for d in man["datasets"]],
               matrix=matrix, cross=cross)
    paths.append(_write_js(os.path.join(out_dir, "data", "cross.js"), "STEPVIEW_INDEX", None, idx))
    ip = os.path.join(out_dir, "index.html")
    with open(ip, "w") as fh:
        fh.write(PAGE)
    paths.insert(0, ip)
    log(f"STEPVIEW_DONE datasets={len(man['datasets'])} pairs={len(cross['pairs'])} out={out_dir}")
    return paths


PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Tissue Domain Steps</title>
<style>
:root{--bg:#fbfaf7;--panel:#ffffff;--ink:#1f1e1b;--muted:#6b6a64;--line:#dedcd4;--accent:#2a78d6;
--present:#1baf7a;--notrun:#9a988f;--external:#4a3aa7;--na:#c9c8c0;--failed:#c0262d;--warn:#eda100;--unassigned:#e4e2da}
@media (prefers-color-scheme: dark){:root:not([data-theme="light"]){--bg:#161614;--panel:#1f1f1c;--ink:#ecebe6;--muted:#a5a39b;
--line:#3a3934;--accent:#6aa5ec;--present:#3cc893;--notrun:#7b7a73;--external:#9a8cf0;--na:#4a4943;--failed:#ef5a5f;--warn:#f2b632;
--unassigned:#2e2d29}}
:root[data-theme="dark"]{--bg:#161614;--panel:#1f1f1c;--ink:#ecebe6;--muted:#a5a39b;--line:#3a3934;--accent:#6aa5ec;
--present:#3cc893;--notrun:#7b7a73;--external:#9a8cf0;--na:#4a4943;--failed:#ef5a5f;--warn:#f2b632;--unassigned:#2e2d29}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:1200px;margin:0 auto;padding:16px}
h1{font-size:20px;margin:0 0 8px}h2{font-size:16px;margin:16px 0 8px}
nav{display:flex;flex-wrap:wrap;gap:8px;margin:8px 0 16px}
nav button,select{font:inherit;color:var(--ink);background:var(--panel);border:1px solid var(--line);border-radius:6px;padding:6px 10px}
nav button[aria-pressed="true"]{border-color:var(--accent);box-shadow:inset 0 -2px 0 var(--accent)}
.scroll{overflow-x:auto;max-width:100%}
table{border-collapse:collapse;background:var(--panel)}
th,td{border:1px solid var(--line);padding:4px 8px;text-align:left;vertical-align:top}
th{font-weight:600}
tr.meet td,tr.meet th{border-top:2px solid var(--accent);border-bottom:2px solid var(--accent)}
.st{display:inline-block;font-size:12px;padding:0 6px;border-radius:9px;color:#fff;white-space:nowrap}
.st-present{background:var(--present)}.st-notrun{background:var(--notrun)}.st-external{background:var(--external)}
.st-na{background:var(--na);color:var(--ink)}.st-failed{background:var(--failed)}
.num{font-variant-numeric:tabular-nums}.muted{color:var(--muted)}
.banner{border:2px solid var(--warn);border-radius:6px;padding:8px;margin:8px 0;font-weight:600}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:16px}
.card{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:8px}
canvas{width:100%;height:auto;display:block;background:var(--panel);border:1px solid var(--line);border-radius:4px}
#cont{width:auto;max-width:100%}
.strip{display:flex;flex-wrap:wrap;gap:8px}.strip .card{min-width:150px}
.nc{font-style:italic;color:var(--muted);background:repeating-linear-gradient(45deg,transparent 0 6px,var(--line) 6px 7px)}
.nomatch{color:var(--warn);font-weight:600}.match{color:var(--present);font-weight:600}
#popup{position:fixed;right:16px;bottom:16px;max-width:min(360px,calc(100vw - 32px));background:var(--panel);
border:1px solid var(--accent);border-radius:8px;padding:8px 12px;display:none;box-shadow:0 4px 16px rgba(0,0,0,.2)}
#popup button{float:right;font:inherit;background:none;border:0;color:var(--muted);cursor:pointer}
label{display:inline-flex;align-items:center;gap:8px}
input[type=range]{width:200px;max-width:60vw}
</style>
</head>
<body>
<main>
<h1 id="title">Tissue domain steps</h1>
<p class="muted" id="sub">Loading data/cross.js ...</p>
<nav>
<button data-view="matrix" aria-pressed="true">Step matrix</button>
<button data-view="arms" aria-pressed="false">Arm vs arm</button>
<button data-view="cross" aria-pressed="false">Cross-dataset</button>
</nav>
<section id="v-matrix"></section>
<section id="v-arms" hidden>
<label>Dataset <select id="ds"></select></label>
<div id="arms-body"></div>
</section>
<section id="v-cross" hidden>
<label>Cosine threshold <input type="range" id="cos" min="0" max="1" step="0.01" value="0.8"> <span id="cosv" class="num">0.80</span></label>
<div id="cross-body"></div>
</section>
<div id="popup" role="dialog"><button id="popx" aria-label="close">x</button><div id="popbody"></div></div>
</main>
<script src="data/cross.js"></script>
<script>
(function(){
"use strict";
var IDX = window.STEPVIEW_INDEX;
var $ = function(id){return document.getElementById(id);};
function esc(s){return String(s==null?"":s).replace(/[&<>"]/g,function(c){return {"&":"&amp;","<":"&lt;",">":"&gt;","\"":"&quot;"}[c];});}
function fmt(v){if(v==null)return "";if(typeof v==="number"){if(Number.isInteger(v))return v.toLocaleString();return Math.abs(v)>=1000||Math.abs(v)<0.001?v.toExponential(2):v.toFixed(3);}return String(v);}
if(!IDX){$("sub").textContent="data/cross.js did not load: build the page with python -m cartoagent_lite.stepview build";return;}
$("title").textContent=IDX.title; document.title=IDX.title;
$("sub").textContent=IDX.datasets.length+" datasets; arms "+Object.keys(IDX.arms).join(", ")+"; the arms meet at the "+IDX.meet+" row";
var STC={"present":"st-present","not run":"st-notrun","external-only":"st-external","not applicable":"st-na","failed":"st-failed"};
document.querySelectorAll("nav button").forEach(function(b){b.addEventListener("click",function(){
  document.querySelectorAll("nav button").forEach(function(o){o.setAttribute("aria-pressed",o===b?"true":"false");});
  ["matrix","arms","cross"].forEach(function(v){$("v-"+v).hidden=(v!==b.dataset.view);});
  if(b.dataset.view==="arms")showArms($("ds").value);});});

/* step matrix */
(function(){
  var h='<div class="scroll"><table><thead><tr><th>arm</th><th>step</th>';
  IDX.datasets.forEach(function(d){h+='<th>'+esc(d.label)+'<div class="muted">'+esc(d.species)+', '+esc(d.platform)+'</div></th>';});
  h+='</tr></thead><tbody>';
  IDX.matrix.forEach(function(r){
    h+='<tr'+(r.meet?' class="meet"':'')+'><th>'+esc(r.arm)+'</th><th>'+esc(r.step)+(r.meet?' <span class="muted">(arms meet)</span>':'')+'</th>';
    IDX.datasets.forEach(function(d){var c=r.cells[d.id];
      h+='<td title="'+esc(c.source)+'"><span class="st '+STC[c.status]+'">'+esc(c.status)+'</span> <span class="num">'+esc(fmt(c.value))+'</span> <span class="muted">'+esc(c.unit)+'</span></td>';});
    h+='</tr>';});
  $("v-matrix").innerHTML=h+'</tbody></table></div><p class="muted">Hover a cell for the file its number came from.</p>';
})();

/* arm vs arm */
var sel=$("ds");
IDX.datasets.forEach(function(d){var o=document.createElement("option");o.value=d.id;o.textContent=d.label;sel.appendChild(o);});
sel.addEventListener("change",function(){showArms(sel.value);});
var WANT=null,PENDING={};          /* WANT: the dataset asked for last; PENDING: one script tag per id while it loads */
function fail(id,why){if(WANT===id)$("arms-body").innerHTML='<p class="banner">data/'+esc(id)+'.js '+esc(why)+'</p>';}
function load(id,cb){
  window.STEPVIEW=window.STEPVIEW||{};
  if(window.STEPVIEW[id]){cb(window.STEPVIEW[id]);return;}
  if(PENDING[id]){PENDING[id].push(cb);return;}
  PENDING[id]=[cb];
  var s=document.createElement("script");s.src="data/"+encodeURIComponent(id)+".js";
  s.onload=function(){var cbs=PENDING[id];delete PENDING[id];
    if(!window.STEPVIEW[id]){fail(id,"loaded but does not define this dataset");return;}
    cbs.forEach(function(f){f(window.STEPVIEW[id]);});};
  s.onerror=function(){delete PENDING[id];fail(id,"did not load");};
  document.head.appendChild(s);}
function dec(b64,T){var s=atob(b64),u=new Uint8Array(s.length);for(var i=0;i<s.length;i++)u[i]=s.charCodeAt(i);return new T(u.buffer);}
var PAL=["#2a78d6","#eb6834","#1baf7a","#eda100","#e87ba4","#008300","#4a3aa7","#0fa3b1","#8c564b","#b5bd00","#d62790","#5c8a99"];
function colour(l){return l<0?getComputedStyle(document.documentElement).getPropertyValue("--unassigned"):PAL[(l*7+3)%PAL.length];}
function showArms(id){if(!id)return;WANT=id;$("arms-body").innerHTML='<p class="muted">loading ...</p>';
  load(id,function(D){if(WANT===id)renderArms(D);});}   /* a slower, earlier request never draws over the one asked for last */
function numCard(k,v,f){return '<div class="card"><div class="muted">'+esc(k)+'</div><div class="num">'+esc(fmt(v))+'</div>'+(f!=null?'<div class="muted">floor '+esc(fmt(f))+'</div>':'')+'</div>';}
function renderArms(D){
  var C=D.compare,h='';
  if(C.underpowered)h+='<div class="banner">UNDERPOWERED: a home check has too few positive controls; its verdicts are descriptive ('+esc(JSON.stringify(C.calibration))+')</div>';
  h+='<p class="muted">Frame: '+esc(C.frame)+'; y drawn downward. Fine model: '+esc(D.fine_model)+'. Click a map for the class under the cursor.</p>';
  if(C.reason)h+='<p class="banner">'+esc(C.reason)+'</p>';
  h+='<div class="grid">';
  C.arms.forEach(function(a){var m=C.maps[a];
    h+='<div class="card"><b>'+esc(a)+'</b> <span class="muted">'+esc(m.classes)+' classes, cut '+esc(fmt(m.cut))+(m.subsampled?'; showing '+m.shown.toLocaleString()+' of '+m.n.toLocaleString()+' hexagons (seed '+m.seed+')':'')+'</span><canvas id="cv-'+a+'" width="560" height="420"></canvas></div>';});
  h+='</div>';
  if(C.numbers){var N=C.numbers,F=C.floors;
    h+='<h2>Agreement</h2><div class="strip">'+numCard("ARI",N.ari)+numCard("Rand",N.rand)+numCard("sym match",N.sym_match)+numCard("coverage",N.coverage)+numCard("hexagons in both",N.n_both)+'</div>';
    if(N.reason)h+='<p class="muted">'+esc(N.reason)+'</p>';
    h+='<h2>Noise floors</h2><div class="strip">';
    Object.keys(F).forEach(function(a){var f=F[a];h+='<div class="card"><b>'+esc(a)+'</b><div class="muted">'+esc(f.what)+'</div>'+(f.n_both!=null?'<div class="num">ARI '+esc(fmt(f.ari))+'; Rand '+esc(fmt(f.rand))+'; sym '+esc(fmt(f.sym_match))+'; coverage '+esc(fmt(f.coverage))+'</div>':'')+(f.reason?'<div class="muted">'+esc(f.reason)+'</div>':'')+'</div>';});
    h+='</div><h2>Beds x classes</h2><p class="muted" id="cthover">rows: pr36 beds; columns: tree classes; shade = share of the bed</p><canvas id="cont" width="560" height="360"></canvas>';
  }
  if(C.kept){h+='<h2>Kept programs</h2>';
    if(C.kept.table){h+='<p class="muted">compared by '+esc(C.kept.by)+'</p><div class="scroll"><table><tr>';
      var cols=Object.keys(C.kept.table[0]||{});cols.forEach(function(c){h+='<th>'+esc(c)+'</th>';});h+='</tr>';
      C.kept.table.forEach(function(r){h+='<tr>';cols.forEach(function(c){h+='<td class="num">'+esc(Array.isArray(r[c])?r[c].join(", "):fmt(r[c]))+'</td>';});h+='</tr>';});
      h+='</table></div>';} else h+='<p class="muted">'+esc(C.kept.reason)+'</p>';}
  $("arms-body").innerHTML=h;
  C.arms.forEach(function(a){drawMap($("cv-"+a),C.maps[a],D,a);});
  if(C.contingency)drawCont($("cont"),C.contingency);
}
function bounds(C){var b=[Infinity,-Infinity,Infinity,-Infinity];C.arms.forEach(function(a){var m=C.maps[a],x=dec(m.x,Float32Array),y=dec(m.y,Float32Array);
  for(var i=0;i<x.length;i++){if(x[i]<b[0])b[0]=x[i];if(x[i]>b[1])b[1]=x[i];if(y[i]<b[2])b[2]=y[i];if(y[i]>b[3])b[3]=y[i];}});return b;}
function drawMap(cv,m,D,arm){
  var x=dec(m.x,Float32Array),y=dec(m.y,Float32Array),l=dec(m.lab,Int32Array),b=bounds(D.compare);
  cv.height=Math.round(Math.max(160,Math.min(720,cv.width*(b[3]-b[2]+1e-9)/(b[1]-b[0]+1e-9))));
  var W=cv.width,H=cv.height,s=Math.min((W-8)/Math.max(b[1]-b[0],1e-9),(H-8)/Math.max(b[3]-b[2],1e-9));
  var r=Math.max(1,Math.min(6,Math.sqrt(W*H/Math.max(x.length,1))*0.6)),g=cv.getContext("2d");g.clearRect(0,0,W,H);
  var px=new Float32Array(x.length),py=new Float32Array(x.length);
  for(var i=0;i<x.length;i++){px[i]=4+(x[i]-b[0])*s;py[i]=4+(y[i]-b[2])*s;g.fillStyle=colour(l[i]);g.fillRect(px[i]-r/2,py[i]-r/2,r,r);}
  cv.onclick=function(e){var R=cv.getBoundingClientRect(),cx=(e.clientX-R.left)*W/R.width,cy=(e.clientY-R.top)*H/R.height,bi=-1,bd=Infinity;
    for(var i=0;i<px.length;i++){var d=(px[i]-cx)*(px[i]-cx)+(py[i]-cy)*(py[i]-cy);if(d<bd){bd=d;bi=i;}}
    if(bi>=0)popup(D,arm,l[bi]);};
}
function popup(D,arm,cls){
  var h='<b>'+esc(D.label)+' / '+esc(arm)+' / class '+esc(cls)+'</b>';
  if(cls<0)h+='<p>no region here</p>'; else {var P=(D.popups[arm]||{})[String(cls)];
    if(!P)h+='<p class="muted">no popup for this class</p>'; else {
      h+='<div class="num">'+P.n_hex.toLocaleString()+' hexagons</div>';
      h+='<div>Top programs ('+esc(P.fine_model)+'): '+(P.fine_factors.length?P.fine_factors.map(function(f){return 'F'+f[0]+' '+(100*f[1]).toFixed(0)+'%';}).join(", "):'<span class="muted">none enriched</span>')+'</div>';
      if(P.consensus_factors)h+='<div>'+(P.consensus_k!=null?'K='+esc(P.consensus_k)+' consensus':'Consensus factors')+': '+esc(P.consensus_factors)+'</div>';
      h+='<div>Top genes: '+esc(P.top_genes.join(", "))+'</div>';}}
  $("popbody").innerHTML=h;$("popup").style.display="block";}
$("popx").addEventListener("click",function(){$("popup").style.display="none";});
function drawCont(cv,T){
  var R=T.rows.length,C=T.cols.length,cell=Math.max(4,Math.min(32,Math.floor(1120/Math.max(C,R,1))));
  cv.width=Math.max(C,1)*cell;cv.height=Math.max(R,1)*cell;
  var W=cv.width,H=cv.height,cw=cell,ch=cell,g=cv.getContext("2d");g.clearRect(0,0,W,H);
  var acc=getComputedStyle(document.documentElement).getPropertyValue("--accent").trim();
  for(var i=0;i<R;i++){var tot=T.counts[i].reduce(function(a,b){return a+b;},0);
    for(var j=0;j<C;j++){var v=tot?T.counts[i][j]/tot:0;g.globalAlpha=v;g.fillStyle=acc;g.fillRect(j*cw,i*ch,Math.ceil(cw),Math.ceil(ch));}}
  g.globalAlpha=1;
  cv.onmousemove=function(e){var B=cv.getBoundingClientRect(),j=Math.floor((e.clientX-B.left)*W/B.width/cw),i=Math.floor((e.clientY-B.top)*H/B.height/ch);
    if(i>=0&&i<R&&j>=0&&j<C)$("cthover").textContent="bed "+T.rows[i]+" x class "+T.cols[j]+": "+T.counts[i][j].toLocaleString()+" hexagons";};
}
if(sel.value)sel.dispatchEvent(new Event("change"));

/* cross-dataset */
var cos=$("cos");cos.value=IDX.options.cos_min;$("cosv").textContent=Number(cos.value).toFixed(2);
cos.addEventListener("input",function(){$("cosv").textContent=Number(cos.value).toFixed(2);renderCross();});
function renderCross(){
  var t=Number(cos.value),P=IDX.cross.pairs,h='<h2>Programs</h2><div class="scroll"><table><tr><th>pair</th><th>shared genes</th><th>matched</th><th>status</th><th>seed-stable filter</th></tr>';
  P.forEach(function(p){
    if(p.status==="not comparable"){h+='<tr class="nc"><td>'+esc(p.a)+' / '+esc(p.b)+'</td><td class="num">'+p.n_shared+'</td><td></td><td>not comparable: '+esc(p.reason)+'</td><td></td></tr>';return;}
    var m=p.pairs.filter(function(q){return q[2]>=t;}).length;
    h+='<tr><td>'+esc(p.a)+' / '+esc(p.b)+'</td><td class="num">'+p.n_shared.toLocaleString()+'</td><td class="num">'+m+' of '+p.pairs.length+'</td><td class="'+(m?'match':'nomatch')+'">'+(m?'match':'no match')+'</td><td>'+esc(Object.keys(p.stable_filter).filter(function(k){return p.stable_filter[k];}).join(", ")||"none")+'</td></tr>';});
  h+='</table></div><h2>Tissue regions</h2>';
  P.forEach(function(p){if(!p.regions)return;
    h+='<h3>'+esc(p.a)+' / '+esc(p.b)+'</h3>';
    if(p.regions.reason){h+='<p class="muted">'+esc(p.regions.reason)+'</p>';return;}
    h+='<p class="muted">'+esc(p.regions.arms.join(" vs "))+' classes on '+p.regions.n_shared.toLocaleString()+' shared genes; Hungarian partners</p><div class="scroll"><table><tr><th>'+esc(p.a)+' class</th><th>'+esc(p.b)+' class</th><th>cosine</th></tr>';
    p.regions.partners.forEach(function(r){h+='<tr'+(r[2]<t?' class="muted"':'')+'><td class="num">'+r[0]+'</td><td class="num">'+r[1]+'</td><td class="num">'+r[2].toFixed(3)+'</td></tr>';});
    h+='</table></div>';});
  $("cross-body").innerHTML=h;}
renderCross();
})();
</script>
</body>
</html>
"""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="write index.html, data/cross.js and data/<id>.js")
    b.add_argument("--manifest", required=True, help="stepview manifest JSON (runbooks/tree_regions.md)")
    b.add_argument("--out", required=True, help="output directory")
    from cartoagent_lite import profiles
    profiles.add_cli_arg(b)              # wins over the manifest's top-level "profile"; a dataset's own "profile" still wins
    a = ap.parse_args(argv)
    if a.cmd == "build":
        build(a.manifest, a.out, profile=a.profile)


if __name__ == "__main__":
    main()
