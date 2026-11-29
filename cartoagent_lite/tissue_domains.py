#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-06 as item 7 of the tissue-domains port plan: the stage order and the
#   inputs of each stage follow the drivers it replaces in earlier analysis code by the same author (not distributed) (the K=24
#   fits, the domain kit, the peel loop, the thin tier, the presence census and pass, the home table). No rule is new here: every decision is made
#   by cartoagent_lite.kit / peel / thin_tier / home_check. See PROVENANCE.tsv.
"""tissue_domains — the tissue-domain pipeline, one config per slide: sections -> kit -> peel (two draws, draw of record) ->
coarse -> thin tier -> home check.

  sections  section id per hex row: "auto" (cartoagent_lite.sections.hexagon_sections: tissue apart by > 100 um of glass), "none"
            (one section, the no-section path of every module) or a file of one integer id per hex row. Computed ONCE; every
            later stage takes its ids from sections/sections.npz (the thin tier's rows by nearest hex row within pitch / 4).
  kit       cartoagent_lite.kit.build on the three K = k seed fits: slide-wide domains, the gap-rule cut and the tissue classes. The
            gap rule takes the sections stage's ids: each domain's nearest neighbour is searched in its own section
            (Amendment 23 item 6); the cut is applied and the classes clustered slide-wide. When fewer than 20 domains reach
            the gap rule's band at the area floor the kit descends to 1/2, then 1/4 of the area (floor_descent, kit_report
            floor_rung). NO-CLEAN-CUT is a frozen outcome: the stage completes, the pipeline stops before the peel. A
            descended kit (floor_rung > 0) also stops before the peel unless descended_kit_proceed is set.
  peel      cartoagent_lite.peel.run twice (draw1, draw2; Amendment 9 defaults; residue fits by punkst, or an injected fit), then
            cartoagent_lite.peel.draw_of_record: the draw with the larger stable share is the draw of record.
  coarse    cartoagent_lite.thin_tier.results_inputs on the fine (program) fit with the record draw's beds as tier 1: kit join,
            pitch / 3 dedup, peel -> coarse domains (1.5 pitch components of one stable bed >= the kit floor).
  thin      cartoagent_lite.thin_tier.run_results (soft, sub-floor zone pass, the pup's physical bars, both nulls): fine units,
            fragment pools (PROPOSALS, reported apart) and coarse families.
  home      cartoagent_lite.home_check beds -> census -> verdicts on the record draw's peel rows: each program's own pair (T<f> fine,
            CF<f> coarse); kept = 'program supported' (presence rule v1, config presence_rule "v1") and not on the known-noise
            list; under the default presence_rule "3x" (the pre-v1 record, until the all-pairs census is re-piloted)
            kept = GENUINE.

Fits, the kit's domains, cut value and classes, and the peel's stop rule are SLIDE-WIDE; the kit's nearest-neighbour search, the
peel's in-tissue cut, the thin tier's program means, strata, shift null and satellites, and the census references are judged PER
SECTION (Amendment 22 / 23).

Each stage writes into <out>/<stage>/ and finishes by writing <out>/<stage>/STAGE.json: a key, a summary, an output manifest
(every file the stage wrote: path, size, mtime, blake2b digest) and a build id (the digest of that manifest). A stage whose
STAGE.json carries the current key AND whose manifest still matches its files is skipped (resume); a key that differs refuses
(stale: remove the directory), and so does a missing, resized or rewritten output (damaged: remove the directory). The key hashes
the config entries the stage reads (input paths RELATIVE to the config file's directory plus each input file's CONTENT digest:
a slide restored to another root keeps its keys, a file edited in place changes them even at the same size) and each upstream
stage's key and build id (a rebuilt upstream whose outputs differ stales every consumer). The peel's key also folds in both
draws' build ids, and both draws must carry the current key before the draw of record is chosen. A build that starts writes
.BUILDING.json (its key) first: an unfinished directory left by another config refuses instead of being resumed.
Peel draws have their own markers (peel/drawN/STAGE.json), so two jobs can run the draws in parallel; every stage holds a
lock file (<out>/.<stage>.lock) while it builds, so a second job waits and then skips.

Config (JSON; relative paths are taken from the config file's directory):
  name            dataset name (peel_<name>_* files, kit_report, summary.json)              required
  out             output root                                                               required
  hex, meta       punkst prep hex file and its .json (n_units, n_features, dictionary)      required
  features        the hex build's own feature.stats.tsv (hex index order: kit, census)       required
  fit_features    features file handed to punkst fits (a training subset)                   default = features
  seeds           three K = k domain fits: result paths (or {"results": ...}; a "model" entry is   required
                  accepted and ignored: no stage reads it)
  fine            {"results": ..., "model": ...}: the program fit (K = 192 on the pup)        required
  lattice_um      hexagon lattice pitch in micrometres                                       required
  profile         the declared dataset profile: a name under data/profiles/ (pup_xenium5k,   default: none (every
                  mosta_stereoseq) or a directory (relative to this file). Every default     value below marked
                  below marked [p] is the profile's (pup value in brackets); a value given   [p] must be given)
                  here wins. Each stage key folds in the profile values that stage reads
                  (STAGE_PROFILE_MODULES): a fragment edit stales those stages. docs/profiles.md
  units_per_um    raw coordinate units per micrometre (Stereo-seq: 2)                        [p] thin_tier.units_per_um (1)
  k               topics in the domain model                                                 [p] kit.k_dom (24)
  floor_area_um2  the peel's domain floor as an area (never the kit's: the kit's area floor   [p] peel.floor_hex18 (200
                  is kit.area_floor_hex18; a descended kit hands the peel its own floor)      hexagons at 18 um)
  floor_descent   kit: fewer than kit.band_min domains in the gap rule's band at the area     [p] kit.floor_descent (true)
                  floor -> rebuild at kit.floor_rungs (pup 1/2, then 1/4 of the area; false = the single floor of PR #36).
                  Not in any stage key: a kit built under the other rule is refused when the
                  rule would change it (a NO-CLEAN-CUT kit without floor_rung, or a floor_rung
                  kit under false); move <out>/kit aside to rebuild
  descended_kit_proceed  a descended kit (floor_rung > 0) goes on to the peel at the kit's floor   default false
                  (false: the run stops before the peel until the user rules on the kit's
                  class map: kit/class_sections.tsv, kit/class_seed_ari.tsv). Not in any key
  kit_nn_run_wide  kit: the gap rule's nearest neighbour is searched among all of the run's domains   default false
                  (Amendment 23 item 6 off) instead of within each domain's section. For a run that holds one
                  specimen's serial sections, where the twin in the next section is the legitimate neighbour.
                  Not in any stage key: give the run its own out directory
  record          record classes for the peel's class veto: "kit" or an npz with `cls` per hex row   default "kit"
  sections        "auto" | "none" | file of one id per hex row (-1 = detect that row)        default "auto"
  sections_gap_um, sections_min_mm2   hexagon_sections' glass gap and size floor              [p] sections.hexagon_gap_um,
                                                                                             hexagon_min_mm2 (100, 1.0)
  a23, a24, presence_rule, descended_kit_proceed, kit_nn_run_wide, home.large_domains, thin.n_null: [p] tissue_domains.json
                  (pup values as stated below)
  kit             an existing kit directory (kit_report.txt, domain_map.npz, classes.tsv,     default: build one
                  prof_genes_x_domains.tsv.gz) used as is instead of building one from the seeds
                  (the pup's kit of record came from a purged single seed, not its peel seeds)
  home            {"chunk": 250, "rho_check": true}: census accumulation chunk (the pup's run of
                  record used 1000); rho_check false for a projected theta (the pup)
  presence_rule   "3x" | "v1": the home check's presence rule (cartoagent_lite.home_check). "v1" = presence     default "3x"
                  rule v1 (census attribution for every scored pair, presence_v1 beside the record
                  code, kept = program supported); "3x" = the pre-v1 record. The default stays "3x"
                  until the all-pairs census is re-piloted on the cluster (memory / time unmeasured). The
                  home stage's key folds it in only while "v1", so "3x" keeps every PR #36 key
  noise           {"declared", "known_noise", "noise_candidates", "controls", "drop_genes"}: TSV paths, all optional
  a23             Amendment 23 switches                                                      specific true,
                  "specific" (item 1, home verdicts: GENUINE needs >= 1 of the program's top-50     the others false
                  fold-change genes in the rung-2 PASS band; pre-v1 rescue rule; not part of presence
                  rule v1, ruling pending); set it false for an identity run
                  against Amendment 21 / 22 outputs (all three false = Amendment 22's thin tier and
                  verdicts exactly; the kit's within-section search, item 6, has no switch and is
                  Amendment 22's rule on a one-section slide)
                  "enrichment_remainder" (item 2, thin tier: enrichment and membership against the
                  section minus the candidate / component)
                  "molecules_report" (item 3, report-only thin_units_extra.tsv / fragment_pools_extra.tsv)
  a24             Amendment 24 switches                                                      exact true
                  "exact" (24a, home verdicts, acts only with a23.specific: a specific core gene
                  too rare for rung 2 (NOT_MEASURED) counts as specific PASS evidence at >= 10
                  molecules, raw fold >= 4 and exact Poisson p < 1e-6; pair_verdicts.tsv adds
                  specific_poisson); false = the Amendment 23 verdicts. The home stage's key folds
                  it in only while it acts, so 24a off (or item 1 off) keeps the key of a home stage
                  built before Amendment 24
  thin            {"n_null": 20, "seed": 0}
  regions         {"rows": npz, "beds": tsv}: tissue regions in place of the peel (e.g. cartoagent_lite.tree_regions,   default: none
                  through cartoagent_lite.tree_route). rows = every hex row in hex-file order (x, y, bed, intissue; bed -1 = no
                  region), beds = one row per region class (bed, stable, n_hex). The peel does not run; coarse reads the
                  sections and kit stages and folds the two files (paths + content digests) into its key. Absent: every
                  stage and key is PR #36's. check_regions validates the files (dry-run; run() before coarse)
  punkst, threads punkst binary and its threads per fit; a peel round runs its 3 seed fits at once when the usable
                  cores allow (min(3, cores // threads))                                       default "punkst", 4

CLI:
  python -m cartoagent_lite.tissue_domains dry-run --config slide.json
  python -m cartoagent_lite.tissue_domains run --config slide.json [--until STAGE | --only STAGE] [--draw 1|2] [--threads N]
  python -m cartoagent_lite.tissue_domains fit-seed --config slide.json --seed 1 [--threads 8]
"""
import argparse
import contextlib
import fcntl
import functools
import gzip
import hashlib
import json
import os
import shutil
import sys
import time

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

STAGES = ("sections", "kit", "peel", "coarse", "thin", "home")
DRAWS = (1, 2)
UPSTREAM = {"sections": (), "kit": ("sections",), "peel": ("sections", "kit"), "coarse": ("peel",), "thin": ("coarse",), "home": ("thin",)}
STAGE_KEYS = {                                   # the config entries each stage reads (its key also folds in its upstream keys)
    "sections": ("hex", "sections", "sections_gap_um", "sections_min_mm2", "lattice_um", "units_per_um"),
    "kit": ("name", "hex", "features", "seeds", "lattice_um", "units_per_um", "k"),          # with cfg["kit"]: ("kit",) instead
    "peel": ("name", "meta", "fit_features", "seeds", "floor_area_um2", "record", "k"),
    "coarse": ("fine", "a23.molecules_report"),
    "thin": ("fine", "thin", "a23.enrichment_remainder"),
    "home": ("name", "features", "fine", "noise", "a23.specific", "home"),
}
NOISE_KEYS = {"declared": ("factor", "reason"), "known_noise": ("factor",), "noise_candidates": ("factor",),
              "controls": ("factor", "bed", "role"), "drop_genes": ("gene",)}
A23_KEYS = ("specific", "enrichment_remainder", "molecules_report")
A24_KEYS = ("exact",)
# The switch defaults are the profile's tissue_domains.a23_<item> / a24_exact (pup: item 1 frozen on 2026-10-06, items 2 and 3
# off, 24a on with item 1). (Items 1 on / 2 off is neither run Amendment 23 defines -- item 8's switches-off identity nor the
# frozen "A23 run (switches on)"; the defaults await the user's ruling, and dry-run warns while they give this mixed run:
# a23_run_name)
REQUIRED = ("name", "out", "hex", "meta", "features", "seeds", "fine", "lattice_um")
OPTIONAL = ("fit_features", "units_per_um", "k", "floor_area_um2", "record", "sections", "sections_gap_um", "sections_min_mm2", "kit",
            "noise", "a23", "a24", "thin", "home", "punkst", "threads", "figures", "floor_descent", "descended_kit_proceed", "kit_nn_run_wide",
            "regions", "presence_rule", "profile")
# profile: the declared dataset profile (cartoagent_lite.profiles; a name under data/profiles/ or a path, relative to the config file).
# Every value a config leaves out comes from it (k = kit.k_dom, floor_area_um2 = peel.floor_hex18 as an area, sections_gap_um /
# sections_min_mm2 = sections.hexagon_*, floor_descent = kit.floor_descent, units_per_um = thin_tier.units_per_um, the switches
# = tissue_domains.json) and every stage reads its gates from it; a value neither given nor declared refuses (ProfileRequired).
# Each stage key folds in the profile values that stage reads (STAGE_PROFILE_MODULES, profile_values; fix round 1 of the sweep,
# 2026-10-28): editing a fragment stales the stages that read it, and a config without a profile never gets the pup's keys. This
# moved every PR #36 key once. A stage built before it (its key has no own["profile"]: the values were module constants then)
# stays current while the profile declares exactly those constants (PRE_PROFILE_VALUES, frozen from pup_xenium5k at 047898f;
# units_per_um reaches the stages through the config, which the key already holds): pre_profile_key, user ruling 2026-10-28.
STAGE_PROFILE_MODULES = {                        # the profile fragments each stage's code reads (its own and its callees')
    "sections": ("sections",),                   # hexagon_sections (the gap / min area are config entries; the small-slide share)
    "kit": ("kit",),                             # kit_params
    "peel": ("peel", "kit", "sections"),         # peel_params + fit_settings, kit_params (smoothing, gap rule), section_ids
    "coarse": ("thin_tier", "kit"),              # thin_tier.results_inputs (thin_params "kit" / "peel" groups)
    "thin": ("thin_tier", "sections"),           # thin_tier.run_results, hexagon_sections
    "home": ("home_check", "thin_tier", "sections"),   # run_beds / census / verdicts / region_composition, pool_labels (thin_params)
}
# presence rule v1 (cartoagent_lite.home_check presence_rule): the default is the profile's tissue_domains.presence_rule (the pup: the
# pre-v1 record "3x" until the census with attribution for every scored pair is re-piloted on the cluster; its memory / time are
# unmeasured). "v1" opts in; the home stage's key folds it in only while set, so "3x" keeps every PR #36 key.
FLAG_KEYS = ("floor_descent", "descended_kit_proceed", "kit_nn_run_wide")   # in no stage key (STAGE_KEYS stay PR #36's); defaults:
                                                                             # kit.floor_descent, tissue_domains.<flag>
KIT_FILES = ("kit_report.txt", "domain_map.npz", "classes.tsv", "prof_genes_x_domains.tsv.gz")
PRE_PROFILE_VALUES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "pre_profile_values.json")
LATTICE_TOL = 0.25                               # measured hex pitch vs lattice_um x units_per_um (thin_tier.run_arrays' refusal)


def a23_run_name(a23):
    """The run Amendment 23 defines for these switches, or None. Items 1 (specific) and 2 (enrichment_remainder) decide;
    item 3 (molecules_report) only reports. Item 8: both off = Amendment 22; the frozen "A23 run (switches on)": both on."""
    return {(False, False): "the Amendment 22 identity run (item 8)",
            (True, True): "the frozen A23 run (items 1 and 2 on)"}.get((a23["specific"], a23["enrichment_remainder"]))


def a24_exact(cfg):
    """Amendment 24a acts on the home verdicts: a24.exact on and item 1 (a23.specific) on."""
    return bool(cfg["a24"]["exact"] and cfg["a23"]["specific"])


class PipelineStop(SystemExit):
    """A frozen outcome or an input contract that ends the run (the CLI prints it and exits 3)."""


def _log(msg, t0=[time.time()]):
    print(f"[{time.time() - t0[0]:7.0f}s] {msg}", flush=True)


# ---------------------------------------------------------------------------------------------------- config ------------
def load_config(src, profile=None):
    """Normalized config dict from a JSON path or a dict (relative paths against the file's directory). Raises ValueError
    listing every problem with the keys and their types; files are checked by dry_run. profile: the profile (name, path or
    Profile) to use when the config names none (a caller's --profile, e.g. tree_route on a legacy arm A config); a config's
    own "profile" always wins."""
    if isinstance(src, dict):
        raw, base = dict(src), os.getcwd()
    else:
        with open(src) as fh:
            raw = json.load(fh)
        base = os.path.dirname(os.path.abspath(src))
    errs = []
    unknown = sorted(set(raw) - set(REQUIRED) - set(OPTIONAL) - {"comment"})
    if unknown:
        errs.append(f"unknown keys {unknown}")
    errs += [f"missing required key {k!r}" for k in REQUIRED if k not in raw]
    if errs:
        raise ValueError("; ".join(errs))

    def path(p):
        return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))

    from cartoagent_lite import profiles
    prof = profiles.load(raw["profile"] if raw.get("profile") is not None else profile, base_dir=base)

    def dflt(key, module, pkey):
        """The config's value, else the profile's module.pkey (ProfileRequired names it when neither)."""
        return raw[key] if key in raw else prof.get(module, pkey)

    def floor_um2():
        from cartoagent_lite.peel import peel_params
        return raw["floor_area_um2"] if "floor_area_um2" in raw else peel_params(prof)["floor_um2"]
    c = dict(name=str(raw["name"]), out=path(raw["out"]), hex=path(raw["hex"]), meta=path(raw["meta"]),
             features=path(raw["features"]), lattice_um=float(raw["lattice_um"]),
             units_per_um=float(dflt("units_per_um", "thin_tier", "units_per_um")), k=int(dflt("k", "kit", "k_dom")),
             floor_area_um2=float(floor_um2()), punkst=str(raw.get("punkst", "punkst")),
             threads=int(raw.get("threads", 4)), sections_gap_um=float(dflt("sections_gap_um", "sections", "hexagon_gap_um")),
             sections_min_mm2=float(dflt("sections_min_mm2", "sections", "hexagon_min_mm2")), base=base, profile=prof)
    c["kit"] = path(raw["kit"]) if raw.get("kit") else None
    c["fit_features"] = path(raw["fit_features"]) if raw.get("fit_features") else c["features"]
    if c["punkst"] != "punkst" and os.sep in c["punkst"]:
        c["punkst"] = path(c["punkst"])
    seeds = raw["seeds"]
    if not isinstance(seeds, list) or len(seeds) != 3:
        errs.append("seeds: three K = k fits, seed 1 first (the kit's and the peel's reference)")
        seeds = []
    c["seeds"] = []
    for s in seeds:
        s = {"results": s} if isinstance(s, str) else dict(s)
        if "results" not in s or set(s) - {"results", "model"}:
            errs.append(f"seeds: each entry is a results path or {{'results', 'model'}}, got {sorted(s)}")
            continue
        c["seeds"].append({"results": path(s["results"])})     # "model" is accepted and ignored: no stage reads it
    fine = raw["fine"]
    if not isinstance(fine, dict) or set(fine) != {"results", "model"}:
        errs.append("fine: {'results': <program fit results.tsv>, 'model': <its model.tsv>}")
    else:
        c["fine"] = {k: path(v) for k, v in fine.items()}
    rec = raw.get("record", "kit")
    c["record"] = rec if rec == "kit" else path(rec)
    sec = raw.get("sections", "auto")
    c["sections"] = sec if sec in ("auto", "none") else path(sec)
    reg = raw.get("regions")
    c["regions"] = None                              # in no stage key while absent (STAGE_KEYS stay PR #36's)
    if reg is not None:
        if not isinstance(reg, dict) or set(reg) != {"rows", "beds"} or not all(isinstance(v, str) and v for v in reg.values()):
            errs.append(f"regions: {{'rows': <region rows .npz>, 'beds': <region beds .tsv>}}, both keys "
                        f"(got {sorted(reg) if isinstance(reg, dict) else type(reg).__name__})")
        else:
            c["regions"] = {k: path(reg[k]) for k in ("rows", "beds")}
    noise = raw.get("noise", {}) or {}
    bad = sorted(set(noise) - set(NOISE_KEYS))
    if bad:
        errs.append(f"noise: unknown keys {bad} (allowed {sorted(NOISE_KEYS)})")
    c["noise"] = {k: path(v) for k, v in noise.items() if k in NOISE_KEYS and v}
    a23 = raw.get("a23", {}) or {}
    bad = sorted(set(a23) - set(A23_KEYS))
    if bad:
        errs.append(f"a23: unknown switches {bad} (allowed {list(A23_KEYS)})")
    if any(not isinstance(v, bool) for v in a23.values()):
        errs.append("a23: switches are true / false")
    c["a23"] = {k: bool(a23[k] if k in a23 else prof.get("tissue_domains", f"a23_{k}")) for k in A23_KEYS}
    a24 = raw.get("a24", {}) or {}
    bad = sorted(set(a24) - set(A24_KEYS))
    if bad:
        errs.append(f"a24: unknown switches {bad} (allowed {list(A24_KEYS)})")
    if any(not isinstance(v, bool) for v in a24.values()):
        errs.append("a24: switches are true / false")
    c["a24"] = {k: bool(a24[k] if k in a24 else prof.get("tissue_domains", f"a24_{k}")) for k in A24_KEYS}
    thin = raw.get("thin", {}) or {}
    bad = sorted(set(thin) - {"n_null", "seed"})
    if bad:
        errs.append(f"thin: unknown keys {bad} (allowed n_null, seed)")
    c["thin"] = dict(n_null=int(thin["n_null"] if "n_null" in thin else prof.get("tissue_domains", "thin_n_null")),
                     seed=int(thin.get("seed", 0)))
    home = raw.get("home", {}) or {}
    bad = sorted(set(home) - {"chunk", "rho_check", "large_domains"})
    if bad:
        errs.append(f"home: unknown keys {bad} (allowed chunk, rho_check, large_domains)")
    if not isinstance(home.get("rho_check", True), bool) or not isinstance(home.get("large_domains", True), bool):
        errs.append("home.rho_check and home.large_domains are true / false")
    c["home"] = dict(chunk=int(home.get("chunk", 250)), rho_check=bool(home.get("rho_check", True)),
                     large_domains=bool(home["large_domains"] if "large_domains" in home
                                        else prof.get("tissue_domains", "home_large_domains")))
    pr = raw["presence_rule"] if "presence_rule" in raw else prof.get("tissue_domains", "presence_rule")
    if pr not in ("3x", "v1"):
        errs.append(f"presence_rule: '3x' or 'v1', got {pr!r}")
    c["presence_rule"] = pr
    from cartoagent_lite.td_figures import DEFAULTS as FIG_DEFAULTS, OPS as FIG_OPS
    fig = raw.get("figures", {}) or {}
    bad = sorted(set(fig) - set(FIG_DEFAULTS))
    if bad:
        errs.append(f"figures: unknown keys {bad} (allowed {sorted(FIG_DEFAULTS)})")
    if not isinstance(fig.get("orient", []), list) or set(fig.get("orient", [])) - set(FIG_OPS):
        errs.append(f"figures.orient: a list of {sorted(FIG_OPS)}")
    c["figures"] = dict(fig)                         # report only: no stage reads it, so it is in no stage key
    if fig.get("alias"):
        c["figures"]["alias"] = path(fig["alias"])
    for k in FLAG_KEYS:
        v = raw[k] if k in raw else (prof.get("kit", k) if k == "floor_descent" else prof.get("tissue_domains", k))
        if not isinstance(v, bool):
            errs.append(f"{k} is true / false")
        c[k] = bool(v)
    if c["lattice_um"] <= 0 or c["units_per_um"] <= 0:
        errs.append("lattice_um and units_per_um must be > 0")
    if c["sections_gap_um"] <= 0 or c["sections_min_mm2"] <= 0 or c["home"]["chunk"] < 1:
        errs.append("sections_gap_um, sections_min_mm2 and home.chunk must be > 0")
    if errs:
        raise ValueError("; ".join(errs))
    return c


def _get(cfg, dotted):
    v = cfg
    for part in dotted.split("."):
        v = v[part]
    return v


_DIGESTS = {}                                    # (realpath, size, mtime_ns) -> digest: each file is hashed once per process


def file_digest(path):
    """blake2b (128 bit) of the file's bytes, streamed; cached by (real path, size, mtime) so a multi-GB input is read once per
    process however many keys fold it in."""
    st = os.stat(path)
    ck = (os.path.realpath(path), st.st_size, st.st_mtime_ns)
    if ck not in _DIGESTS:
        h = hashlib.blake2b(digest_size=16)
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 22), b""):
                h.update(chunk)
        _DIGESTS[ck] = h.hexdigest()
    return _DIGESTS[ck]


def _fingerprint(cfg, v):
    """A config value as it enters a key: an absolute path -> its path relative to the config directory (+ the content digest
    for a file)."""
    if isinstance(v, dict):
        return {k: _fingerprint(cfg, x) for k, x in v.items()}
    if isinstance(v, list):
        return [_fingerprint(cfg, x) for x in v]
    if isinstance(v, str) and os.path.isabs(v):
        rel = os.path.relpath(v, cfg["base"])
        return [rel, file_digest(v)] if os.path.isfile(v) else rel
    return v


def upstream(cfg, stage):
    """The stages this one reads: UPSTREAM, except that an existing kit (config `kit`, copied as is) reads no section ids, and
    that coarse reads the sections and kit stages (not the peel) when config `regions` replaces the peel."""
    if stage == "coarse" and cfg.get("regions"):
        return ("sections", "kit")
    return () if stage == "kit" and cfg.get("kit") else UPSTREAM[stage]


def build_id(cfg, stage, draw=None):
    """The build id in the stage's (or peel draw's) STAGE.json, None when it has not finished."""
    m = read_marker(_marker_dir(cfg, stage, draw))
    return None if m is None else m.get("build")


def profile_values(cfg, stage):
    """{module: {key: value}} of the config's profile for the fragments this stage's code reads (STAGE_PROFILE_MODULES; values
    only: a provenance or note edit stales nothing). The empty profile gives {} per module, so a fully specified config
    without a profile never shares the pup's keys."""
    d = cfg["profile"].to_dict()
    return {m: {k: e["value"] for k, e in sorted(d.get(m, {}).items())} for m in STAGE_PROFILE_MODULES[stage]}


@functools.lru_cache(maxsize=None)
def _pre_profile_values():
    with open(PRE_PROFILE_VALUES) as fh:
        return json.load(fh)


def pre_profile_key(cfg, stage, draw=None):
    """The key this stage had before PR #58 (no own["profile"]; an existing kit without seeds.tsv), when the config's profile
    declares the pre-sweep constants for every fragment a stage reads (PRE_PROFILE_VALUES, units_per_um aside); else None."""
    d = cfg["profile"].to_dict()
    pre = _pre_profile_values()["tissue_domains"]
    now = {m: {k: e["value"] for k, e in sorted(d.get(m, {}).items()) if k != "units_per_um"} for m in pre}
    return stage_key(cfg, stage, draw, pre_profile=True) if now == pre else None


def stage_key(cfg, stage, draw=None, pre_profile=False):
    """Hash of the config entries this stage reads (paths relative to the config directory, file content digests), the
    declared profile values it reads (profile_values), plus each upstream stage's key and build id; the peel (draw None) also
    folds in both draws' build ids. pre_profile: the document before PR #58 (pre_profile_key)."""
    if stage == "kit" and cfg.get("kit"):         # an existing kit: its files are the stage's input
        own = {"kit": {f: _fingerprint(cfg, os.path.join(cfg["kit"], f))
                       for f in KIT_FILES + (() if pre_profile else ("seeds.tsv",))   # seeds.tsv when present
                       if os.path.exists(os.path.join(cfg["kit"], f))}}
    else:
        own = {k: _fingerprint(cfg, _get(cfg, k)) for k in STAGE_KEYS[stage]}
    if stage == "coarse" and cfg.get("regions"):  # only while set: without regions the coarse key is PR #36's
        own["regions"] = _fingerprint(cfg, cfg["regions"])
    if stage == "home" and a24_exact(cfg):        # only while 24a acts: 24a off keeps a pre-Amendment-24 home stage's key
        own["a24.exact"] = True
    if stage == "home" and cfg["presence_rule"] == "v1":   # only while set: "3x" keeps PR #36's key
        own["presence_rule"] = "v1"
    if not pre_profile:
        own["profile"] = profile_values(cfg, stage)   # the declared values this stage reads: a profile edit stales it
    up = [[stage_key(cfg, u, pre_profile=pre_profile), build_id(cfg, u)] for u in upstream(cfg, stage)]
    doc = dict(stage=stage, own=own, up=up, draw=draw)
    if stage == "peel" and draw is None:
        doc["draws"] = [build_id(cfg, "peel", n) for n in DRAWS]
    blob = json.dumps(doc, sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()[:16]


# ---------------------------------------------------------------------------------------------------- markers, locks ----
def stage_dir(cfg, stage):
    return os.path.join(cfg["out"], stage)


def _marker_dir(cfg, stage, draw=None):
    return os.path.join(stage_dir(cfg, stage), f"draw{draw}") if draw else stage_dir(cfg, stage)


MARKER_FILES = ("STAGE.json", ".STAGE.json.tmp", ".BUILDING.json")


def output_manifest(d, skip_dirs=()):
    """{relative path: [size, mtime_ns, digest]} of every file under d except the markers and the subdirectories skip_dirs
    (the peel's draws, which carry their own manifests)."""
    man = {}
    for dp, dns, fns in os.walk(d):
        if dp == d:
            dns[:] = [x for x in dns if x not in skip_dirs]
        for f in fns:
            if f in MARKER_FILES:
                continue
            p = os.path.join(dp, f)
            st = os.stat(p)
            man[os.path.relpath(p, d)] = [st.st_size, st.st_mtime_ns, file_digest(p)]
    return dict(sorted(man.items()))


def manifest_build_id(man):
    """The build id: digest of the manifest's names, sizes and content digests (mtimes left out: a byte-identical rebuild or a
    copy keeps it)."""
    blob = json.dumps([[k, v[0], v[2]] for k, v in sorted(man.items())])
    return hashlib.blake2b(blob.encode(), digest_size=16).hexdigest()


def check_manifest(d, m):
    """The problems with stage directory d against its marker's manifest: [] when every recorded output is present with its
    size and content (the digest is recomputed only when the mtime moved, e.g. after a copy that did not keep it)."""
    man = m.get("manifest")
    if man is None or m.get("build") is None:
        return ["STAGE.json has no output manifest"]
    if manifest_build_id(man) != m["build"]:
        return ["the manifest does not match the build id"]
    bad = []
    for rel, (size, mtime, dig) in man.items():
        p = os.path.join(d, rel)
        if not os.path.isfile(p):
            bad.append(f"{rel} missing")
            continue
        st = os.stat(p)
        if st.st_size != size:
            bad.append(f"{rel} is {st.st_size} bytes, built {size}")
        elif st.st_mtime_ns != mtime and file_digest(p) != dig:
            bad.append(f"{rel} content changed")
    return bad


def read_marker(d):
    p = os.path.join(d, "STAGE.json")
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)


def _write_marker(d, doc):
    tmp = os.path.join(d, ".STAGE.json.tmp")
    with open(tmp, "w") as fh:
        json.dump(doc, fh, indent=1, default=str)
    os.replace(tmp, os.path.join(d, "STAGE.json"))


@contextlib.contextmanager
def _lock(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def key_current(cfg, key, stage, draw=None):
    """A stored key is current: this stage's key, or its pre-PR #58 key under the pre-sweep constants (pre_profile_key)."""
    return key == stage_key(cfg, stage, draw) or key == pre_profile_key(cfg, stage, draw)


def _done(cfg, d, key, what, pre=None):
    """Marker of a finished build in d, None when there is none; a marker with another key (pre: the pre-PR #58 key, also
    accepted), or outputs that no longer match its manifest, refuse."""
    m = read_marker(d)
    if m is None:
        return None
    if m["key"] not in (key, pre):
        hint = (" (if only a draw was rebuilt: remove peel/STAGE.json, beds_of_record.tsv and draw_of_record.json instead)"
                if what == "peel" else "")
        raise PipelineStop(f"{what}: {d} was built from a different config or upstream build (key {m['key']}, now {key}); remove "
                           f"the directory to rebuild it and everything after it{hint}")
    bad = check_manifest(d, m)
    if bad:
        raise PipelineStop(f"{what}: {d} is DAMAGED (outputs no longer match STAGE.json: {'; '.join(bad[:5])}"
                           f"{'; ...' if len(bad) > 5 else ''}); remove the directory to rebuild it and everything after it")
    return m


def _build(cfg, d, lockname, key, what, body, log, skip_dirs=(), pre=None):
    with _lock(os.path.join(cfg["out"], f".{lockname}.lock")):
        m = _done(cfg, d, key, what, pre)
        if m is not None:
            log(f"{what}: done ({m['finished']}), skipped")
            return m
        os.makedirs(d, exist_ok=True)
        bp = os.path.join(d, ".BUILDING.json")
        if os.path.exists(bp):                   # an unfinished build: resume it only under the same config
            with open(bp) as fh:
                old = json.load(fh).get("key")
            if old not in (key, pre):
                raise PipelineStop(f"{what}: {d} holds an UNFINISHED build from a different config (key {old}, now {key}); its "
                                   f"partial outputs (e.g. residue fits) would be reused: remove the directory to rebuild it")
            log(f"{what}: resuming an unfinished build (same config)")
        else:
            with open(bp, "w") as fh:
                json.dump(dict(key=key, started=time.strftime("%Y-%m-%d %H:%M:%S")), fh)
        t = time.time()
        log(f"{what}: building in {d}")
        info = body(d) or {}
        man = output_manifest(d, skip_dirs)
        m = dict(stage=what, key=key, finished=time.strftime("%Y-%m-%d %H:%M:%S"), seconds=round(time.time() - t, 1),
                 cartoagent_lite=os.environ.get("CARTOAGENT_LITE_COMMIT", ""), info=info, build=manifest_build_id(man), manifest=man)
        _write_marker(d, m)
        os.remove(bp)
        log(f"{what}: done in {m['seconds']:.0f}s")
        return m


def _descended_floor(cfg, log=None):
    """The peel's floor from the kit: None at rung 0, the kit's integer floor on a descended kit with descended_kit_proceed,
    else stop. Called on EVERY path to the peel (fresh draws, cached draws or record, downstream stages): the flag is in no
    stage key, so a cache must not carry a peel past it."""
    from cartoagent_lite import kit
    rep = kit.read_report(stage_dir(cfg, "kit"))
    _kit_floor_rule_stale(cfg, rep)
    rung = int(rep.get("floor_rung", 0))
    if rung == 0:
        if "floor_area_um2" in rep:              # a kit built at a set area: its integer floor, not the config's area
            if log:
                log(f"peel: kit built at {rep['floor_area_um2']} um^2: peel floor = the kit's {rep['floor']} hexagons")
            return int(rep["floor"])
        return None
    if not cfg["descended_kit_proceed"]:
        raise PipelineStop(f"kit floor descended to rung {rung} ({rep['floor']} hexagons): class map not of record until the "
                           f"user rules (descent amendment); see kit/class_sections.tsv, kit/class_seed_ari.tsv; set "
                           f"descended_kit_proceed to run the peel on it")
    floor_hex = int(rep["floor"])                # the kit's integer, not a second rounding of the area (12 um rung 2: 112.5)
    if log:
        log(f"peel: descended kit (rung {rung}): peel floor = the kit's {floor_hex} hexagons (descended_kit_proceed)")
    return floor_hex


def _require(cfg, stage):
    """The stage's marker when it is done under this config with its outputs intact (the peel: both draws too), else stop."""
    if stage == "peel" and read_marker(stage_dir(cfg, "kit")) is not None:
        _descended_floor(cfg)
    m = read_marker(stage_dir(cfg, stage))
    if m is None:
        raise PipelineStop(f"stage {stage!r} has not run: run it first (or run without --only)")
    if stage == "peel":
        _draws_current(cfg)
    if not key_current(cfg, m["key"], stage):
        raise PipelineStop(f"stage {stage!r} was built from a different config or upstream build; remove {stage_dir(cfg, stage)} "
                           f"and rebuild")
    bad = check_manifest(stage_dir(cfg, stage), m)
    if bad:
        raise PipelineStop(f"stage {stage!r} is DAMAGED ({'; '.join(bad[:5])}); remove {stage_dir(cfg, stage)} and rebuild")
    return m


def _draws_current(cfg):
    """Both peel draws' markers, each checked against its current key and its manifest; stops on a missing, stale or damaged
    draw (the draw of record must never compare a current draw with one built under another config)."""
    out = []
    for n in DRAWS:
        dn = _marker_dir(cfg, "peel", n)
        m = read_marker(dn)
        if m is None:
            raise PipelineStop(f"peel draw{n} has not finished: run it first")
        if not key_current(cfg, m["key"], "peel", n):
            raise PipelineStop(f"peel draw{n}: {dn} is STALE (built from a different config or upstream build, key {m['key']}, "
                               f"now {stage_key(cfg, 'peel', n)}); remove it and rebuild it before the draw of record is chosen")
        bad = check_manifest(dn, m)
        if bad:
            raise PipelineStop(f"peel draw{n}: {dn} is DAMAGED ({'; '.join(bad[:5])}); remove it and rebuild it")
        out.append(m)
    return out


def _current(cfg, stage):
    """The stage's marker when it is done under this config with its outputs intact, else None (no stop)."""
    d = stage_dir(cfg, stage)
    m = read_marker(d)
    return m if m is not None and key_current(cfg, m["key"], stage) and not check_manifest(d, m) else None


# ---------------------------------------------------------------------------------------------------- helpers -----------
def _sections_arg(cfg):
    """Section ids per hex row from the sections stage, or None (config 'none' = every module's no-section path)."""
    if cfg["sections"] == "none":
        return None
    return np.load(os.path.join(stage_dir(cfg, "sections"), "sections.npz"))["section"].astype(np.int64)


def _n_sections_known(cfg):
    """The slide's section count when known without detecting: the sections stage's (done under this config), or a caller
    file that names every row; 1 for 'none'; else None."""
    if cfg["sections"] == "none":
        return 1
    m = _current(cfg, "sections")
    if m is not None:
        return int(m["info"]["n_sections"])
    if cfg["sections"] != "auto" and os.path.exists(cfg["sections"]):
        ids = np.loadtxt(cfg["sections"], dtype=np.int64, ndmin=1)
        if len(ids) and ids.min() >= 0:
            return int(len(np.unique(ids)))
    return None


def _kit_item6_warning(cfg, rep):
    """An existing kit whose kit_report.txt has no nn_sections line: built without Amendment 23 item 6 (Amendment 22, or
    the original domain kit) or on one section. Returns the warning text when the slide holds, or may hold, several sections."""
    if "nn_sections" in rep:
        return None
    n = _n_sections_known(cfg)
    if n == 1:
        return None
    lead = (f"the slide holds {n} sections but" if n else "if the slide holds several sections,")
    return (f"kit: {lead} the existing kit {cfg['kit']} has no nn_sections line: its cut and classes came from the slide-wide "
            f"nearest neighbour (Amendment 22), not the within-section search of Amendment 23 item 6 (NO-CLEAN-CUT or "
            f"classes split by section are possible); rebuild the kit unless this is an identity replay")


def _kit_floor_rule_stale(cfg, rep, where=None):
    """Stop when a kit's report says it was built under the other floor rule than the config's floor_descent and the rule
    would change it: descent on and a NO-CLEAN-CUT kit without floor_rung (built under the single floor, PR #36: the quail
    case), or descent off and a floor_rung line. floor_descent is in no stage key (the registered runs' keys stay as they
    are), so this check is what keeps such a kit from being reused. A rung-0 kit with a cut is the same under both rules."""
    where = where or stage_dir(cfg, "kit")
    fix = (f"move {where} aside to rebuild" if where == stage_dir(cfg, "kit") else
           f"rebuild that kit, or set floor_descent to match it")
    if cfg["floor_descent"] and rep.get("cut", "None") == "None" and "floor_rung" not in rep:
        raise PipelineStop(f"kit: {where} was built under the single-floor rule (NO-CLEAN-CUT, no floor_rung line) but "
                           f"floor_descent is on; {fix} under floor descent")
    if not cfg["floor_descent"] and "floor_rung" in rep:
        raise PipelineStop(f"kit: {where} was built under floor descent (floor_rung {rep['floor_rung']}) but floor_descent is off; "
                           f"{fix} under the single floor")


def _check_kit_stage(cfg):
    """_kit_floor_rule_stale on <out>/kit when it holds a finished kit (a resume skips the kit stage: its key does not carry
    floor_descent)."""
    d = stage_dir(cfg, "kit")
    if read_marker(d) is not None and os.path.exists(os.path.join(d, "kit_report.txt")):
        from cartoagent_lite.kit import read_report
        _kit_floor_rule_stale(cfg, read_report(d))


def _hex_xy(cfg):
    z = np.load(os.path.join(stage_dir(cfg, "sections"), "sections.npz"))
    return np.column_stack([z["x"], z["y"]]).astype(np.float64)


def _hex_rows_xy(cfg):
    """x, y of the hex rows: from the sections stage when it is done under this config, else one pass over the hex file."""
    if _current(cfg, "sections") is not None:
        xy = _hex_xy(cfg)
        return xy[:, 0], xy[:, 1]
    from cartoagent_lite.punkst_io import read_hex_index
    return read_hex_index(cfg["hex"])[1:3]


def _record_draw(cfg):
    """(rows npz, beds tsv) of the tissue regions: config `regions` when set, else the peel's draw of record."""
    if cfg.get("regions"):
        return cfg["regions"]["rows"], cfg["regions"]["beds"]
    m = _require(cfg, "peel")
    d = os.path.join(stage_dir(cfg, "peel"), m["info"]["record_draw"])
    return (os.path.join(d, f"peel_{cfg['name']}_rows.npz"), os.path.join(d, f"peel_{cfg['name']}_beds.tsv"))


def rows_on_hex(cfg, xy):
    """Hex row of every row of xy: the nearest within pitch / 4 raw units (punkst_io.kdtree_join, the census's convention); every
    row must find one, and no two rows one hex row."""
    from cartoagent_lite.punkst_io import kdtree_join
    tol = cfg["lattice_um"] * cfg["units_per_um"] / 4
    hxy = _hex_xy(cfg); xy = np.asarray(xy, np.float64)
    ii, ok, _ = kdtree_join(hxy[:, 0], hxy[:, 1], xy[:, 0], xy[:, 1], tol)
    if not ok.all():
        raise PipelineStop(f"{int((~ok).sum())} rows have no hex row within pitch / 4 ({tol} raw units): the fine fit and "
                           f"the hex file are not the same lattice")
    return ii


def check_regions(cfg):
    """The problems with config `regions` ([] when none): the rows npz has x, y, bed, intissue and one row per hex row, every row
    finds its own hex row within pitch / 4 raw units (row i on hex row i: hex-file order); beds.tsv has bed, stable, n_hex;
    every row bed >= 0 is a beds row (a peel RESIDUE row may carry stable 0: consumers drop it); every stable bed has n_hex > 0
    and rows. Called by dry_run and by run() before the coarse stage builds (a refusal leaves no unfinished coarse
    directory)."""
    import csv
    from cartoagent_lite.punkst_io import kdtree_join
    reg = cfg["regions"]
    errs = []
    z = np.load(reg["rows"])
    miss = [a for a in ("x", "y", "bed", "intissue") if a not in z.files]
    if miss:
        return [f"regions rows {reg['rows']}: missing arrays {miss} (has {sorted(z.files)})"]
    rx, ry, rb = z["x"].astype(np.float64), z["y"].astype(np.float64), z["bed"].astype(np.int64)
    if not (len(rx) == len(ry) == len(rb) == len(z["intissue"])):
        return [f"regions rows {reg['rows']}: x, y, bed, intissue differ in length"]
    hx, hy = _hex_rows_xy(cfg)
    if len(rx) != len(hx):
        errs.append(f"regions rows {reg['rows']}: {len(rx)} rows for {len(hx)} hex rows ({len(hx) - len(rx)} missing): the rows "
                    f"list EVERY hex row in hex-file order (off-tissue rows bed -1); pad a subset onto the hex rows with "
                    f"punkst_io.kdtree_join at pitch / 4")
    else:
        tol = cfg["lattice_um"] * cfg["units_per_um"] / 4
        try:
            ii, ok, _ = kdtree_join(hx, hy, rx, ry, tol)
        except AssertionError as e:
            errs.append(f"regions rows {reg['rows']}: {e} (two region rows on one hex row within pitch / 4)")
        else:
            if not ok.all():
                errs.append(f"regions rows {reg['rows']}: {int((~ok).sum())} rows have no hex row within pitch / 4 ({tol} raw "
                            f"units): not the hex file's lattice")
            elif not (ii == np.arange(len(hx))).all():
                errs.append(f"regions rows {reg['rows']}: {int((ii != np.arange(len(hx))).sum())} rows sit on another row's hex "
                            f"row: the rows are the hex rows in another order (they must be in hex-file order: row i = hex "
                            f"row i)")
    with open(reg["beds"]) as fh:
        bt = list(csv.DictReader(fh, delimiter="\t"))
    cols = set(bt[0]) if bt else set(_header(reg["beds"]))
    miss = [c for c in ("bed", "stable", "n_hex") if c not in cols]
    if miss or not bt:
        return errs + [f"regions beds {reg['beds']}: " + (f"missing columns {miss}" if miss else "no bed rows")]
    beds = {int(float(r["bed"])): r for r in bt}
    present = set(np.unique(rb[rb >= 0]).tolist())
    unknown = sorted(present - set(beds))
    if unknown:
        errs.append(f"regions: {len(unknown)} bed ids in the rows are not rows of {reg['beds']}: {unknown[:10]}")
    for b, r in sorted(beds.items()):
        if b < 0 or float(r["stable"]) != 1:
            continue
        if not float(r["n_hex"]) > 0:
            errs.append(f"regions beds: stable bed {b} has n_hex {r['n_hex']} (a stable bed needs n_hex > 0)")
        elif b not in present:
            errs.append(f"regions beds: stable bed {b} has no row in {reg['rows']}")
    return errs


def measured_pitch(x, y, n=20000, seed=0):
    """Median nearest-neighbour distance of the hex rows (raw units) on a sample of up to n rows."""
    from scipy.spatial import cKDTree
    xy = np.column_stack([x, y]).astype(np.float64)
    pick = np.random.default_rng(seed).choice(len(xy), min(n, len(xy)), replace=False) if len(xy) > n else np.arange(len(xy))
    d = cKDTree(xy).query(xy[pick], k=2)[0][:, 1]
    d = d[d > 0]
    return float(np.median(d)) if len(d) else float("nan")


def check_lattice(cfg, x, y):
    """None, or the error when the hex rows' measured pitch is off lattice_um x units_per_um by > LATTICE_TOL (a wrong
    units_per_um / lattice_um otherwise ends as a frozen NO-CLEAN-CUT, or hours of peel before the thin tier refuses)."""
    want = cfg["lattice_um"] * cfg["units_per_um"]
    got = measured_pitch(x, y)
    if not abs(got / want - 1) <= LATTICE_TOL:
        return (f"hex rows: measured pitch {got:.3f} raw units, but lattice_um {cfg['lattice_um']} x units_per_um "
                f"{cfg['units_per_um']} = {want:.3f} (off by > {LATTICE_TOL:.0%}): set units_per_um / lattice_um for this dataset")
    return None


# ---------------------------------------------------------------------------------------------------- stages ------------
def stage_sections(cfg, d, log):
    from cartoagent_lite.punkst_io import read_hex_index
    from cartoagent_lite.sections import hexagon_sections
    _, x, y, tot = read_hex_index(cfg["hex"])
    err = check_lattice(cfg, x, y)
    if err:
        raise PipelineStop(err)
    src = cfg["sections"]
    if src == "none":
        sec = np.zeros(len(x), np.int64)
    else:                                        # "auto", or the caller's ids (>= 0 win, -1 = detect) through the same detector
        ids = None
        if src != "auto":
            ids = np.loadtxt(src, dtype=np.int64, ndmin=1)
            if len(ids) != len(x) or ids.min() < -1:
                raise PipelineStop(f"sections file {src}: {len(ids)} ids for {len(x)} hex rows; ids >= 0 (or -1 = detect)")
        sec = hexagon_sections(np.column_stack([x, y]) / cfg["units_per_um"], cfg["lattice_um"], ids=ids,
                               gap_um=cfg["sections_gap_um"], min_mm2=cfg["sections_min_mm2"], profile=cfg["profile"])
    np.savez_compressed(os.path.join(d, "sections.npz"), x=x, y=y, section=sec)
    S = int(sec.max()) + 1
    upu = cfg["units_per_um"]
    hex_mm2 = (3 ** 0.5 / 2) * cfg["lattice_um"] ** 2 / 1e6
    with open(os.path.join(d, "sections.tsv"), "w") as fh:
        fh.write("section\tn_hex\tarea_mm2\tmolecules\tx_min_um\tx_max_um\ty_min_um\ty_max_um\n")
        for s in range(S):
            m = sec == s
            fh.write(f"{s}\t{int(m.sum())}\t{m.sum() * hex_mm2:.3f}\t{int(tot[m].sum())}\t{x[m].min() / upu:.1f}\t"
                     f"{x[m].max() / upu:.1f}\t{y[m].min() / upu:.1f}\t{y[m].max() / upu:.1f}\n")
    log(f"sections ({src}): {S} over {len(x):,} hex rows; hexagons per section {np.bincount(sec).tolist()}")
    return dict(n_sections=S, n_hex=int(len(x)), source=src)


def stage_kit(cfg, d, log):
    from cartoagent_lite import kit
    if cfg.get("kit"):                           # an existing kit, used as is (copied, so every later stage reads <out>/kit)
        _kit_floor_rule_stale(cfg, kit.read_report(cfg["kit"]), cfg["kit"])
        if kit.read_report(cfg["kit"]).get("profile") == "composition":
            # ponytail: the pipeline copies and peels gene kits only; wire prof_comp + profile/cut_gene here if needed
            raise PipelineStop(f"{cfg['kit']}: a composition kit runs through `python -m cartoagent_lite.peel run` only; the pipeline "
                               f"would apply its composition cut to gene profiles")
        for f in KIT_FILES + ("seeds.tsv",):                # seeds.tsv: optional (kits built before 10-28 lack it)
            if os.path.exists(os.path.join(cfg["kit"], f)):
                shutil.copy2(os.path.join(cfg["kit"], f), os.path.join(d, f))
        rep = kit.read_report(d)
        cut = None if rep.get("cut", "None") == "None" else float(rep["cut"])
        log(f"kit: existing kit {cfg['kit']} (cut {cut}, {rep.get('n_domains')} domains, floor {rep.get('floor')}"
            + (f", floor_rung {rep['floor_rung']}" if "floor_rung" in rep else "") + ")")
        w = _kit_item6_warning(cfg, rep)
        if w:
            log(f"WARNING {w}")
        if cut is None:
            log("kit: NO-CLEAN-CUT (frozen outcome): no tissue classes; the peel cannot run on this kit")
        return dict(cut=cut, floor=int(rep["floor"]), n_domains=int(rep["n_domains"]), n_hex=int(rep["n_hex"]),
                    source=cfg["kit"], **({"floor_rung": int(rep["floor_rung"])} if "floor_rung" in rep else {}))
    err = check_lattice(cfg, *_hex_rows_xy(cfg))
    if err:
        raise PipelineStop(err)
    sec = None if cfg["kit_nn_run_wide"] else _sections_arg(cfg)   # Amendment 23 item 6 (within each section) unless run-wide
    if cfg["kit_nn_run_wide"]:
        log("kit: kit_nn_run_wide: the gap rule's nearest neighbour is searched among all of the run's domains (item 6 off)")
    r = kit.build(cfg["hex"], cfg["features"], [s["results"] for s in cfg["seeds"]], cfg["lattice_um"], d, cfg["name"],
                  units_per_um=cfg["units_per_um"], k=cfg["k"], log=log, sections=sec, floor_descent=cfg["floor_descent"],
                  dataset_profile=cfg["profile"])
    if r["cut"] is None:
        log("kit: NO-CLEAN-CUT (frozen outcome): no tissue classes; the peel cannot run on this kit"
            + (f" (floor descent exhausted at rung {r['floor_rung']})" if cfg["floor_descent"] else ""))
    elif r["floor_rung"]:
        log(f"kit: floor descended to rung {r['floor_rung']} ({r['floor']} hexagons): the class map is not of record until the "
            f"user rules (kit/class_sections.tsv, kit/class_seed_ari.tsv)")
    return {k: v for k, v in r.items() if k != "out"}


def stage_peel_draw(cfg, d, log, fit):
    from cartoagent_lite import kit, peel
    from cartoagent_lite.punkst_io import join_tol
    kit_m = _require(cfg, "kit")
    if kit_m["info"]["cut"] is None:
        raise PipelineStop("the kit has no clean cut (NO-CLEAN-CUT): no class map, the peel cannot run (frozen outcome)")
    floor_hex = _descended_floor(cfg, log)
    master = peel.pass_master(cfg["hex"])
    sec = _sections_arg(cfg)
    if sec is not None and len(sec) != len(master[0]):
        raise PipelineStop("sections.npz and the hex file differ in rows: rebuild the sections stage")
    rec = peel.record_classes(cfg["record"], *master[:3], kit_dir=stage_dir(cfg, "kit"),
                              tol=join_tol(cfg["lattice_um"] * cfg["units_per_um"]))
    bed, beds, rounds = peel.run(cfg["hex"], cfg["meta"], cfg["fit_features"], [s["results"] for s in cfg["seeds"]],
                                 float(kit_m["info"]["cut"]), rec, d, fit, pitch_um=cfg["lattice_um"],
                                 units_per_um=cfg["units_per_um"], min_area_um2=cfg["floor_area_um2"], name=cfg["name"],
                                 sections=sec, k=cfg["k"], master=master, floor_hex=floor_hex, dataset_profile=cfg["profile"])
    res = beds[-1]["bed"]
    intis = np.load(os.path.join(d, f"peel_{cfg['name']}_rows.npz"))["intissue"]
    stable = (bed >= 0) & (bed != res) & intis
    return dict(rounds=len(rounds), stop=rounds[-1].get("stop", ""), peeled_beds=sum(1 for b in beds if b["bed"] >= 0) - 1,
                stable_share=round(float(stable.sum() / max(intis.sum(), 1)), 4))


def stage_peel_compare(cfg, d, log):
    from cartoagent_lite import peel
    a, b = (os.path.join(d, f"draw{n}") for n in DRAWS)
    rec, rows, summ = peel.draw_of_record(a, b, cfg["name"], dataset_profile=cfg["profile"])
    peel.write_beds_of_record(os.path.join(d, "beds_of_record.tsv"), rows)
    summ = dict(summ, record=os.path.basename(summ["record"]))
    with open(os.path.join(d, "draw_of_record.json"), "w") as fh:
        json.dump(summ, fh, indent=1)
    log(f"peel: draw of record draw{DRAWS[rec]}; stable shares {summ['stable_share']}; draw-dependent share "
        f"{summ['draw_dependent_share']}")
    return dict(record_draw=f"draw{DRAWS[rec]}", stable_share=summ["stable_share"],
                draw_dependent_share=summ["draw_dependent_share"], beds_of_record=summ["beds_of_record"])


COARSE_ARRAYS = ("xy", "P", "lab0", "coarse_dom", "coarse_lab", "factor_ids", "hb", "mol", "sec")
COARSE_SCALARS = ("floor", "pitch0", "dropped", "kit_unmatched", "results", "label_rule")


def stage_coarse(cfg, d, log):
    from cartoagent_lite.thin_tier import results_inputs
    if cfg.get("regions"):                       # checked by run() before this build starts (check_regions)
        log(f"coarse: tissue regions {cfg['regions']['rows']} in place of the peel's draw of record")
    rows, beds = _record_draw(cfg)
    dd = results_inputs(cfg["fine"]["results"], stage_dir(cfg, "kit"), rows, beds,
                        hex_file=cfg["hex"] if cfg["a23"]["molecules_report"] else None, sections=None, log=log,
                        profile=cfg["profile"])
    sec = _sections_arg(cfg)
    if sec is not None:                          # the slide's section ids, carried onto the deduplicated fine rows
        dd["sec"] = sec[rows_on_hex(cfg, dd["xy"])]
    save = {k: dd[k] for k in COARSE_ARRAYS if dd.get(k) is not None}
    save.update({k: np.asarray(dd[k]) for k in COARSE_SCALARS})
    np.savez(os.path.join(d, "coarse_inputs.npz"), **save)
    cd, cl, hb, fid = dd["coarse_dom"], dd["coarse_lab"], dd["hb"], dd["factor_ids"]
    s_all = dd["sec"] if dd["sec"] is not None else np.zeros(len(cd), np.int64)
    with open(os.path.join(d, "coarse_domains.tsv"), "w") as fh:
        fh.write("domain\tbed\tsection\tn_hex\tlabel\n")
        for k in range(int(cd.max()) + 1):
            m = cd == k
            fh.write(f"{k}\t{int(np.unique(hb[m])[0])}\t{int(np.bincount(s_all[m]).argmax())}\t{int(m.sum())}\t{int(fid[cl[k]])}\n")
    return dict(n_hex=int(len(cd)), coarse_domains=int(cd.max()) + 1, hex_in_domain=round(float((cd >= 0).mean()), 4),
                floor=int(dd["floor"]), n_sections=int(len(np.unique(s_all))))


def load_coarse(cfg):
    z = np.load(os.path.join(stage_dir(cfg, "coarse"), "coarse_inputs.npz"))
    d = {k: (z[k] if k in z.files else None) for k in COARSE_ARRAYS}
    d.update({k: z[k].item() for k in COARSE_SCALARS})
    return d


def stage_thin(cfg, d, log):
    from cartoagent_lite.thin_tier import run_results
    dd = load_coarse(cfg)
    summ = run_results(dd, cfg["fine"]["model"], d, cfg["lattice_um"], cfg["units_per_um"], n_null=cfg["thin"]["n_null"],
                       seed=cfg["thin"]["seed"], source=f"tissue_domains:{cfg['name']}", dataset=cfg["name"],
                       enrichment_remainder=cfg["a23"]["enrichment_remainder"], log=log, profile=cfg["profile"])
    return dict(n_sections=summ.get("n_sections"), admitted=summ.get("admitted"), admitted_hex=summ.get("admitted_hex"),
                admitted_by_kind=summ.get("admitted_by_kind"), fragment_pools=summ.get("fragment_pools"),
                coarse_family_domains_without_bed=summ.get("coarse_family_domains_without_bed"))


def stage_home(cfg, d, log):
    from cartoagent_lite import home_check as hc
    thin_d = stage_dir(cfg, "thin")
    rows, beds = _record_draw(cfg)
    fam = os.path.join(thin_d, "coarse_family.tsv.gz")
    with gzip.open(fam, "rt") as fh:                 # no coarse family -> no CF beds (an empty table would claim nothing)
        fam = fam if len(fh.readlines()) > 1 else None
    units = os.path.join(thin_d, "thin_units.tsv")
    large = None
    if cfg["home"]["large_domains"]:             # every coarse domain as its program's large domain (rescued = a coarse family)
        import pandas as pd
        co = load_coarse(cfg)
        lt = hc.large_domains(co["xy"], co["coarse_dom"], co["coarse_lab"], co["factor_ids"],
                              pd.read_csv(fam, sep="\t") if fam else None, cfg["lattice_um"] * cfg["units_per_um"])
        large = os.path.join(d, "large_domains.tsv.gz")
        lt.to_csv(large, sep="\t", index=False)
        log(f"large program domains: {lt.domain.nunique()} domains, {lt.program.nunique()} programs, "
            f"{int(lt.groupby('domain').rescued.first().sum())} rescued")
    hc.run_beds(units, os.path.join(thin_d, "thin_assignments.tsv.gz"), os.path.join(d, "thin_beds.npz"), cfg["lattice_um"],
                cfg["units_per_um"], rows=rows, families=fam, large=large, profile=cfg["profile"])
    sec = "none" if cfg["sections"] == "none" else os.path.join(stage_dir(cfg, "sections"), "sections.npz")
    cen = os.path.join(d, "census")
    noise = cfg["noise"]
    hc.run_census(cfg["hex"], cfg["fine"]["results"], cfg["fine"]["model"], cfg["features"], os.path.join(d, "thin_beds.npz"), cen,
                  cfg["lattice_um"], cfg["units_per_um"], peel_rows=rows, peel_beds=beds, controls=noise.get("controls"),
                  sections=sec, chunk=cfg["home"]["chunk"],
                  attribution="all" if cfg["presence_rule"] == "v1" else "nominated", profile=cfg["profile"])
    st = hc.run_verdicts(os.path.join(cen, "census.npz"), os.path.join(cen, "theta_mass_beds.tsv"), cfg["fine"]["model"], d,
                         cfg["lattice_um"], declared=noise.get("declared"), known_noise=noise.get("known_noise"),
                         noise_candidates=noise.get("noise_candidates"), controls=noise.get("controls"),
                         drop_genes=noise.get("drop_genes"), specific=cfg["a23"]["specific"], units=units, families=fam,
                         ds=cfg["name"], rho_min=hc.RHO_MIN if cfg["home"]["rho_check"] else None, exact=cfg["a24"]["exact"],
                         large=large, presence_rule=cfg["presence_rule"], profile=cfg["profile"])
    import pandas as pd
    hc.region_composition(pd.read_csv(os.path.join(cen, "theta_mass_beds.tsv"), sep="\t"), profile=cfg["profile"]).to_csv(
        os.path.join(d, "region_composition.tsv"), sep="\t", index=False)   # naming aid for tissue regions (report only)
    pools = os.path.join(thin_d, "fragment_pools.tsv")
    if os.path.exists(pools):                        # report only: what each pool is (kind), how firm (borderline), background flag
        from cartoagent_lite.thin_tier import thin_params                 # stage_thin runs at the profile's unit minimum and null bar
        tp = thin_params(cfg["profile"])
        hv = os.path.join(d, "home_verdicts.tsv")
        lab = hc.pool_labels(pd.read_csv(pools, sep="\t"), pd.read_csv(hv, sep="\t") if os.path.exists(hv) else pd.DataFrame(columns=hc.HOME_COLS),
                             pd.read_csv(os.path.join(d, "background_flags.tsv"), sep="\t"), tp["c5_null"], tp["min_size"],
                             profile=cfg["profile"])
        lab.to_csv(os.path.join(d, "fragment_pools_labelled.tsv"), sep="\t", index=False)
    return dict(home_kept=st.get("home_kept"), verdicts=st.get("verdicts"), n_sections=st.get("n_sections"),
                background_flagged=st.get("background_flagged"))


# ---------------------------------------------------------------------------------------------------- run ---------------
def default_fit(cfg):
    from cartoagent_lite.peel import punkst_fit
    return functools.partial(punkst_fit, punkst=cfg["punkst"], threads=cfg["threads"], profile=cfg["profile"])


def run_peel(cfg, draws=DRAWS, fit=None, log=_log):
    fit = fit or default_fit(cfg)
    d = stage_dir(cfg, "peel")
    if read_marker(stage_dir(cfg, "kit")) is not None:
        _descended_floor(cfg)                    # before any cached draw or record is reused
    m = _done(cfg, d, stage_key(cfg, "peel"), "peel", pre_profile_key(cfg, "peel"))
    if m is not None:
        _draws_current(cfg)                      # the draws the record was chosen from must still be intact
        log(f"peel: done ({m['finished']}), skipped")
        return m
    for n in draws:
        _build(cfg, _marker_dir(cfg, "peel", n), f"peel_draw{n}", stage_key(cfg, "peel", n), f"peel draw{n}",
               lambda out: stage_peel_draw(cfg, out, log, fit), log, pre=pre_profile_key(cfg, "peel", n))
    missing = [n for n in DRAWS if read_marker(_marker_dir(cfg, "peel", n)) is None]
    if missing:
        log(f"peel: draw(s) {missing} not done yet; the draw of record is chosen once both draws exist")
        return None
    _draws_current(cfg)                          # both keys current, both manifests intact, before comparing
    return _build(cfg, d, "peel", stage_key(cfg, "peel"), "peel", lambda out: stage_peel_compare(cfg, out, log), log,
                  skip_dirs=tuple(f"draw{n}" for n in DRAWS), pre=pre_profile_key(cfg, "peel"))


BODIES = {"sections": stage_sections, "kit": stage_kit, "coarse": stage_coarse, "thin": stage_thin, "home": stage_home}


def run(cfg, until=None, only=None, draw=None, fit=None, log=_log):
    """Run the stages in order (until = last stage to run; only = that stage alone, its upstream must be done; draw = the one
    peel draw to run). cfg: a load_config result or a config path. Returns {stage: marker} of the stages that finished in this
    call or were already done; fit(hex, meta, features, K, seed, prefix) -> results.tsv replaces punkst for the residue fits."""
    if not isinstance(cfg, dict):
        cfg = load_config(cfg)
    os.makedirs(cfg["out"], exist_ok=True)
    _check_kit_stage(cfg)                        # floor_descent is in no key: a kit built under the other rule refuses here
    if cfg.get("regions") and (only == "peel" or until == "peel" or draw):
        raise PipelineStop(f"regions replace the peel ({cfg['regions']['rows']}): there is no peel stage or draw to run; remove "
                           f"`regions` from the config to run the peel")
    if only:
        todo = [only]
        for u in upstream(cfg, only):
            _require(cfg, u)
    else:
        todo = list(STAGES[: STAGES.index(until) + 1]) if until else list(STAGES)
        if cfg.get("regions"):
            todo = [s for s in todo if s != "peel"]
    out = {}
    for s in todo:
        if s == "peel":
            m = run_peel(cfg, (draw,) if draw else DRAWS, fit, log)
            if m is None:
                break
        else:
            if s == "coarse" and cfg.get("regions"):  # before the build starts: a refused file leaves no unfinished directory
                bad = check_regions(cfg)
                if bad:
                    raise PipelineStop("; ".join(bad))
            m = _build(cfg, stage_dir(cfg, s), s, stage_key(cfg, s), s, lambda d, s=s: BODIES[s](cfg, d, log), log,
                       pre=pre_profile_key(cfg, s))
        out[s] = m
    with open(os.path.join(cfg["out"], "RUN.json"), "w") as fh:
        json.dump({s: (read_marker(stage_dir(cfg, s)) or {}).get("info") for s in STAGES}, fh, indent=1, default=str)
    return out


def status(cfg):
    """{stage: 'done' | 'pending' | 'stale' | 'damaged'} (stale = built from another config or upstream build; damaged =
    outputs no longer match its manifest) for every stage, plus 'peel.draw1' / 'peel.draw2' (a draw can be stale while the peel
    stage itself is still pending)."""
    def one(d, stage, draw=None):
        m = read_marker(d)
        if m is None:
            return "pending"
        if not key_current(cfg, m["key"], stage, draw):
            return "stale"
        return "damaged" if check_manifest(d, m) else "done"
    if cfg.get("regions"):                       # the peel does not run: neither it nor its draws are pending or stale
        st = {s: (f"replaced by regions {cfg['regions']['rows']}" if s == "peel" else one(stage_dir(cfg, s), s))
              for s in STAGES}
        return st
    st = {s: one(stage_dir(cfg, s), s) for s in STAGES}
    for n in DRAWS:
        st[f"peel.draw{n}"] = one(_marker_dir(cfg, "peel", n), "peel", n)
    return st


# ---------------------------------------------------------------------------------------------------- dry run -----------
def _header(path):
    with open(path) as fh:
        return fh.readline().rstrip("\n").split("\t")


def dry_run(src, log=print):
    """Validate the config and its inputs without computing anything. Returns (errors, warnings, cfg or None)."""
    errs, warns = [], []
    from cartoagent_lite import kit as K_
    try:
        cfg = load_config(src)
        kprm = K_.kit_params(cfg["profile"])                # the kit's floor and gap-rule band of this dataset
        prof = cfg["profile"]
        reg_sec = (float(prof.get("sections", "hexagon_gap_um")), float(prof.get("sections", "hexagon_min_mm2")))
    except (ValueError, LookupError, TypeError) as e:          # LookupError: profiles.ProfileRequired (and KeyError)
        return [f"config: {e}"], [], None
    files = [("hex", cfg["hex"]), ("meta", cfg["meta"]), ("features", cfg["features"]), ("fit_features", cfg["fit_features"]),
             ("fine.results", cfg["fine"]["results"]), ("fine.model", cfg["fine"]["model"])]
    for i, s in enumerate(cfg["seeds"], 1):
        files += [(f"seed {i} {k}", v) for k, v in s.items()]
    if cfg["record"] != "kit":
        files.append(("record", cfg["record"]))
    if cfg.get("kit"):
        files += [(f"kit {f}", os.path.join(cfg["kit"], f)) for f in KIT_FILES if f != "classes.tsv"]
    if cfg["sections"] not in ("auto", "none"):
        files.append(("sections", cfg["sections"]))
    files += [(f"noise.{k}", v) for k, v in cfg["noise"].items()]
    if cfg.get("regions"):
        files += [(f"regions.{k}", v) for k, v in cfg["regions"].items()]
    present = {}
    for what, p in files:
        ok = os.path.isfile(p) and os.path.getsize(p) > 0
        present[what] = ok
        if not ok:
            errs.append(f"{what}: missing or empty: {p}")
    n_hex = None
    if present.get("hex"):
        p = _header(cfg["hex"])
        try:
            float(p[1]); float(p[2]); int(p[4])
            assert len(p) >= 5
        except (ValueError, IndexError, AssertionError):
            errs.append(f"hex: first row is not 'key x y n_features n_molecules tokens...': {p[:6]}")
        from cartoagent_lite.punkst_io import read_hex_index
        _, hx, hy, _ = read_hex_index(cfg["hex"])
        n_hex = len(hx)
        err = check_lattice(cfg, hx, hy)
        if err:
            errs.append(err)
        del hx, hy
    if present.get("meta"):
        try:
            with open(cfg["meta"]) as fh:
                meta = json.load(fh)
        except ValueError as e:
            meta = {}
            errs.append(f"meta: not JSON ({e})")
        miss = [k for k in ("n_features", "dictionary", "n_units") if k not in meta]
        if miss and meta:
            errs.append(f"meta: missing {miss}")
        elif present.get("features"):
            nf = sum(1 for l in open(cfg["features"]) if not l.startswith("#"))
            if nf != int(meta["n_features"]):
                warns.append(f"features: {nf} names, meta n_features {meta['n_features']} (the kit and census index hex tokens "
                             f"by the features file; it must be the hex build's own list)")
            if n_hex is not None and int(meta["n_units"]) != n_hex:
                warns.append(f"meta n_units {meta['n_units']} vs {n_hex} hex rows")
    for i, s in enumerate(cfg["seeds"], 1):
        if present.get(f"seed {i} results"):
            h = _header(s["results"])
            if h[3:] != [str(t) for t in range(cfg["k"])]:
                errs.append(f"seed {i}: not a K = {cfg['k']} results.tsv (topic columns {h[3:6]}... {len(h) - 3})")
    if present.get("fine.results") and present.get("fine.model"):
        h = _header(cfg["fine"]["results"])[3:]
        hm = [c.strip() for c in _header(cfg["fine"]["model"])[1:]]
        want = [str(t) for t in range(len(h))]
        if [t.strip() for t in h] != want:                # the thin tier writes ids, the home check reads them back as columns
            errs.append(f"fine.results: topic columns must be the ids 0..K-1 in order (got {h[:4]}... {len(h)} columns)")
        if hm != want:
            errs.append(f"fine.model: program columns must be 0..{len(h) - 1} in order, as in the results (got {hm[:4]}... "
                        f"{len(hm)} columns)")
    if cfg["record"] != "kit" and present.get("record") and n_hex is not None:
        z = np.load(cfg["record"])
        if "cls" not in z.files or len(z["cls"]) != n_hex:
            errs.append(f"record: an npz with one `cls` per hex row ({n_hex}) is required")
    if cfg["sections"] not in ("auto", "none") and present.get("sections") and n_hex is not None:
        ids = np.loadtxt(cfg["sections"], dtype=np.int64, ndmin=1)
        if len(ids) != n_hex or ids.min() < -1:
            errs.append(f"sections: one id per hex row ({n_hex}), ids >= 0 (or -1 = detect that row)")
    if cfg.get("kit") and all(present.get(f"kit {f}") for f in KIT_FILES if f != "classes.tsv"):
        from cartoagent_lite.kit import read_report
        rep_ = read_report(cfg["kit"])
        if abs(float(rep_.get("lattice_um", cfg["lattice_um"])) / cfg["lattice_um"] - 1) > 1e-6:
            errs.append(f"kit: lattice_um {rep_.get('lattice_um')} in {cfg['kit']}, config {cfg['lattice_um']}")
        if n_hex is not None and rep_.get("n_hex") and int(rep_["n_hex"]) > n_hex:
            errs.append(f"kit: {rep_['n_hex']} kit rows, more than the {n_hex} hex rows")
        warns.append(f"kit: the existing kit {cfg['kit']} is used as is (cut {rep_.get('cut')}); the seeds feed the peel only")
        w = _kit_item6_warning(cfg, rep_)
        if w:
            warns.append(w)
    if (cfg["sections_gap_um"], cfg["sections_min_mm2"]) != reg_sec and cfg["sections"] != "none":
        warns.append(f"sections_gap_um {cfg['sections_gap_um']} / sections_min_mm2 {cfg['sections_min_mm2']}: not the registered "
                     f"{reg_sec[0]:g} um / {reg_sec[1]:g} mm2 (Amendment 22; the profile's sections.hexagon_gap_um / hexagon_min_mm2)")
    if cfg["home"] != dict(chunk=250, rho_check=True):
        warns.append(f"home {cfg['home']}: chunk changes float summation order only; rho_check false skips the theta / beta "
                     f"integrity check (a projected theta)")
    for k, p in cfg["noise"].items():
        if present.get(f"noise.{k}"):
            cols = _header(p)
            miss = [c for c in NOISE_KEYS[k] if c not in cols]
            if miss:
                errs.append(f"noise.{k}: needs columns {list(NOISE_KEYS[k])}, has {cols}")
    AREA_FLOOR, FLOOR_RUNGS = kprm["area_floor_um2"], kprm["floor_rungs"]
    if abs(cfg["floor_area_um2"] / AREA_FLOOR - 1) > 1e-3:
        warns.append(f"floor_area_um2 {cfg['floor_area_um2']:.0f} um^2 differs from the kit's {AREA_FLOOR:.0f} um^2: the peel's "
                     f"floor and the coarse domains' (kit) floor will disagree")
    if not cfg["floor_descent"]:
        warns.append("floor_descent false: the frozen single-floor rule (PR #36 behaviour): a slide whose domains do not reach "
                     "the area floor ends NO-CLEAN-CUT")
    if cfg["descended_kit_proceed"]:
        warns.append("descended_kit_proceed true: a descended kit's class map goes to the peel without a ruling")
    floors = [K_.area_floor(cfg["lattice_um"], AREA_FLOOR / r, profile=kprm) for r in FLOOR_RUNGS]
    if cfg.get("regions") and present.get("regions.rows") and present.get("regions.beds") and n_hex is not None:
        bad = check_regions(cfg)
        errs += bad
        if not bad:
            import pandas as pd
            bt = pd.read_csv(cfg["regions"]["beds"], sep="\t")
            bt = bt[(bt.bed >= 0) & (bt.stable == 1)]
            kd = stage_dir(cfg, "kit")
            if read_marker(kd) is not None and os.path.exists(os.path.join(kd, "kit_report.txt")):
                from cartoagent_lite.kit import read_report
                fl, src = int(read_report(kd)["floor"]), "the kit's"
            elif cfg.get("kit") and present.get("kit kit_report.txt"):
                from cartoagent_lite.kit import read_report
                fl, src = int(read_report(cfg["kit"])["floor"]), "the existing kit's"
            else:
                fl, src = floors[0], "rung 0 (the kit has not run)"
            under = int((bt.n_hex < fl).sum())
            warns.append(f"regions replace the peel: a class's coarse domains are its connected pieces >= the kit floor ({src} "
                         f"{fl} hexagons; PR #36 behaviour): {under} of {len(bt)} stable classes are under it in total and give "
                         f"no coarse domain")
    small = ""
    if _current(cfg, "sections") is not None:
        with open(os.path.join(stage_dir(cfg, "sections"), "sections.tsv")) as fh:
            nh = [int(l.split("\t")[1]) for l in list(fh)[1:]]
        if nh:
            small = f" = {floors[0] / min(nh):.1%} of the smallest section ({min(nh)} hexagons)"
    floor_note = (f"kit floor: rung 0 = {floors[0]} hexagons ({AREA_FLOOR:,.0f} um^2){small}; "
                  + (f"if < {kprm['band_min']} domains reach the band, the kit descends to "
                     + ", /".join(f"AREA_FLOOR/{r}" if i == 0 else str(r) for i, r in enumerate(FLOOR_RUNGS[1:]))
                     + f" ({', '.join(str(f) for f in floors[1:])} hexagons)"
                     if cfg["floor_descent"] else "floor descent off"))
    if os.path.exists(os.path.join(stage_dir(cfg, "kit"), "kit_report.txt")) and read_marker(stage_dir(cfg, "kit")) is not None:
        from cartoagent_lite.kit import read_report
        try:
            _kit_floor_rule_stale(cfg, read_report(stage_dir(cfg, "kit")))
        except PipelineStop as e:
            warns.append(f"{e} (run refuses)")
    if cfg.get("kit") and present.get("kit kit_report.txt"):
        from cartoagent_lite.kit import read_report
        try:
            _kit_floor_rule_stale(cfg, read_report(cfg["kit"]), cfg["kit"])
        except PipelineStop as e:
            warns.append(f"{e} (run refuses)")
    if not (shutil.which(cfg["punkst"]) or os.access(cfg["punkst"], os.X_OK)):
        warns.append(f"punkst {cfg['punkst']!r} is not executable here: the peel's residue fits (and fit-seed) need it unless every "
                     f"fit is already on disk")
    parent = os.path.dirname(cfg["out"]) or "."
    if not os.path.isdir(parent):
        errs.append(f"out: parent directory {parent} does not exist")
    a23_run = a23_run_name(cfg["a23"])
    sw = f"specific={cfg['a23']['specific']}, enrichment_remainder={cfg['a23']['enrichment_remainder']}"
    if a23_run is None:
        warns.append(f"Amendment 23 deciding switches {sw}: neither the Amendment 22 identity run (both off, item 8) nor the "
                     f"frozen A23 run (both on). The orchestrator defaults (specific on, enrichment_remainder off) give this run "
                     f"and await the user's ruling; say which switches were on in every report")
    elif "Amendment 22" in a23_run:
        warns.append(f"Amendment 23 deciding switches {sw}: {a23_run}; units and verdicts are Amendment 22's, not 23's")
    st = status(cfg) if os.path.isdir(cfg["out"]) else {s: "pending" for s in STAGES}
    for s_, v in st.items():
        if v in ("stale", "damaged"):
            why = "built from another config or upstream build" if v == "stale" else "outputs no longer match its STAGE.json"
            warns.append(f"{s_} is {v.upper()} ({why}): run refuses until {s_.replace('.', '/')} and every later stage "
                         f"directory is removed")
    if cfg.get("regions"):
        log(f"regions: {cfg['regions']['rows']} / {cfg['regions']['beds']} replace the peel (no peel draws, no descended-kit stop)")
    log(f"config {cfg['name']}: out {cfg['out']}; lattice {cfg['lattice_um']} um at {cfg['units_per_um']} units/um; "
        f"{n_hex if n_hex is not None else '?'} hex rows; sections {cfg['sections']}; record {cfg['record']}")
    log(f"a23: {sw}, molecules_report={cfg['a23']['molecules_report']} (report only) = "
        f"{a23_run or 'not a run Amendment 23 defines'}")
    log(f"a24: exact={cfg['a24']['exact']} = " + ("24a acts on the home verdicts" if a24_exact(cfg) else
        "24a off (" + ("switched off: the Amendment 23 verdicts" if cfg["a23"]["specific"] else "item 1 off, so 24a has nothing to act on") + ")"))
    log("stages: " + "  ".join(f"{s}={v}" for s, v in st.items()))
    log(floor_note)
    for w in warns:
        log(f"WARNING {w}")
    for e in errs:
        log(f"ERROR {e}")
    return errs, warns, cfg


# ---------------------------------------------------------------------------------------------------- CLI ---------------
def main(argv=None):
    ap = argparse.ArgumentParser(prog="tissue_domains", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dry-run", help="validate the config and its inputs; print the stage status")
    d.add_argument("--config", required=True)
    r = sub.add_parser("run", help="run the pipeline (skips finished stages)")
    r.add_argument("--config", required=True)
    g = r.add_mutually_exclusive_group()
    g.add_argument("--until", choices=STAGES, help="last stage to run")
    g.add_argument("--only", choices=STAGES, help="run this stage alone (its upstream stages must be done)")
    r.add_argument("--draw", type=int, choices=DRAWS, help="peel: run this draw only (the draw of record waits for both)")
    r.add_argument("--threads", type=int, help="punkst threads for the residue fits (default: the config's; not part of any stage key)")
    fg = sub.add_parser("figures", help="overview.png (A tissue regions, B program domains, C fine structures, D composite) and "
                                         "zooms.png from a finished run (report only)")
    fg.add_argument("--config", required=True)
    fg.add_argument("--out", help="output directory (default <out>/figures)")
    f = sub.add_parser("fit-seed", help="one K = k whole-slide seed fit with punkst (the config's seed results path, A9 settings)")
    f.add_argument("--config", required=True)
    f.add_argument("--seed", type=int, required=True, choices=(1, 2, 3))
    f.add_argument("--threads", type=int, help="punkst threads (default: the config's)")
    a = ap.parse_args(argv)
    if a.cmd == "dry-run":
        errs, _, _ = dry_run(a.config)
        print("DRY_RUN " + ("FAIL" if errs else "OK"))
        return 2 if errs else 0
    cfg = load_config(a.config)
    if a.cmd == "figures":
        from cartoagent_lite import td_figures
        td_figures.run(cfg, a.out)
        return 0
    if a.cmd == "fit-seed":
        from cartoagent_lite.peel import punkst_fit
        res = cfg["seeds"][a.seed - 1]["results"]
        if not res.endswith(".results.tsv"):
            raise SystemExit(f"seed {a.seed}: results path must end in .results.tsv (punkst writes <prefix>.results.tsv): {res}")
        punkst_fit(cfg["hex"], cfg["meta"], cfg["fit_features"], cfg["k"], a.seed, res[: -len(".results.tsv")],
                   punkst=cfg["punkst"], threads=a.threads or cfg["threads"], profile=cfg["profile"])
        print(f"FIT_SEED_DONE {res}")
        return 0
    if a.draw and a.only not in (None, "peel") or a.draw and a.until and STAGES.index(a.until) < STAGES.index("peel"):
        ap.error("--draw applies to the peel stage")
    if a.threads:
        cfg["threads"] = a.threads
    try:
        run(cfg, until=a.until, only=a.only, draw=a.draw)
    except PipelineStop as e:
        print(f"TISSUE_DOMAINS STOP: {e}", file=sys.stderr)
        return 3
    st = status(cfg)
    print("TISSUE_DOMAINS " + " ".join(f"{s}={v}" for s, v in st.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
