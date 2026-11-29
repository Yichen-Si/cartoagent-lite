#!/usr/bin/env python3
# Provenance: authored 2026-08-10 for cartoagent-lite Phase 4 (DESIGN.md §9).
#   Transform: author. Generalizes the fit-sweep sbatch pattern of
#   runbooks/slurm_fit_sweeps.md, which came from earlier analysis code by the same author (not distributed).
"""Render a concrete punkst fit sbatch from a JSON config.

    python3 scripts/fit_harness/render_sbatch.py configs/<dataset>.json -o out.sbatch

stdlib only. The template is scripts/fit_harness/punkst_fit.sbatch.template; the
renderer's whole job is (a) validating that a config actually pins the things a
punkst fit silently gets wrong, and (b) substituting @@TOKEN@@ placeholders.

Validation is deliberately unforgiving about ``hex_dist``: it is expressed in the
*input file's coordinate units*, not micrometres, and a wrong value produces a
perfectly healthy-looking fit at the wrong spatial scale. There is no default.
``units_per_um`` is the other operand of that conversion and has no default either
— defaulting it to 1.0 would report a made-up hexagon size in PREPCHECK and the prep
manifest. Unknown keys are refused as well — at the top level, inside ``expect``,
and inside ``slurm``: a typo'd ``expect`` key would silently leave that bound wide
open, and a typo'd ``prep_mem`` would silently hand the prep stage the fit's
memory (prefix a key with ``_`` to make it a comment).

Gate values come from the dataset's declared profile (generalizable-gates sweep,
docs/profiles.md): a config names ``"profile"`` (a name under data/profiles/ or a
path relative to the config file) and writes ``{{profile:<module>.<key>}}`` inside
``train_args`` / ``pts2tiles_args`` / ``tiles2hex_args`` elements, ``extra_env``
values or ``post_cmd``; the renderer substitutes the declared value verbatim. A
token the profile does not declare -- or any token in a config with no profile --
is refused by name (never a default), and a token left anywhere else is refused.
The values used are listed on stderr by the CLI with their provenance class.
"""

from __future__ import annotations

import argparse
import copy
import datetime
import json
import math
import os
import re
import shlex
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # repo root, for cartoagent_lite
from cartoagent_lite import profiles  # noqa: E402  (stdlib only)

DEFAULT_TEMPLATE = os.path.join(HERE, "punkst_fit.sbatch.template")
POST_CMD_DELIM = "__CARTOAGENT_LITE_POST_CMD__"
PROFILE_TOKEN = re.compile(r"\{\{profile:([A-Za-z_][A-Za-z0-9_]*)\.([A-Za-z_][A-Za-z0-9_]*)\}\}")

# Keys with no sane default: getting any of them wrong is either an immediate
# crash or -- worse -- a silently mis-scaled model.
REQUIRED_TOP = [
    "dataset_id",
    "input_tsv",
    "out_dir",
    "binary",
    "hex_dist",
    "units_per_um",
    "k",
    "array",
    "threads",
    "skip",
    "columns",
    "slurm",
]
REQUIRED_COLUMNS = ["x", "y", "feature", "int"]
REQUIRED_SLURM = ["job_name", "partition", "time", "mem"]
# Non-underscore ``slurm`` sub-keys the renderer reads. A typo here is not a no-op
# either: every prep_* key falls back to its fit counterpart, so a misspelled
# ``prep_mem`` silently hands the tile build the per-seed FIT memory -- an OOM
# hours in, with a config that plainly reads as having asked for more.
KNOWN_SLURM = set(REQUIRED_SLURM) | {"log_dir", "prep_partition", "prep_time", "prep_mem"}

DEFAULTS = {
    "arm": "whole",
    "tile_size": 500,
    "hex_seed": 1,
    "modules": [],
    "pts2tiles_args": [],
    "tiles2hex_args": [],
    "train_args": [],
    "extra_env": {},
    "post_cmd": "",
    "expect": {},
}
EXPECT_DEFAULTS = {
    # Wide open unless the config states an expectation. A config that does not
    # state one gets no units gate -- which the launch doc calls out, and which
    # the rendered job then reports as gate=NOGATE rather than gate=PASS.
    "hex_min": 1,
    "hex_max": 1000000000,
    "mol_per_hex_min": 0,
    "mol_per_hex_max": 1000000000,
}
# Non-underscore top-level keys the renderer understands. Underscore-prefixed keys
# are comments by convention (``_hex_note`` etc.) and are accepted unread; anything
# else is a typo, and a typo silently reverts whatever it was meant to set.
KNOWN_TOP = set(REQUIRED_TOP) | set(DEFAULTS) | {"description", "profile"}
# Keys whose value reaches the binary as an argv array. A bare string here is not a
# one-element list: it becomes ONE shlex-quoted token (see _as_list).
ARGV_KEYS = ("pts2tiles_args", "tiles2hex_args", "train_args")


class ConfigError(ValueError):
    """Config is unusable; message names the key and why it matters."""


def _as_list(value, key):
    if isinstance(value, str):
        if key in ARGV_KEYS:
            raise ConfigError(
                f"{key}: expected a LIST of argv tokens, got a string. A string is "
                f"shell-quoted as ONE argument, so \"--n-epochs 2\" reaches the "
                f"binary as the single unknown flag '--n-epochs 2'. Write "
                f'["--n-epochs", "2"] -- one list element per argv token.'
            )
        return [value]
    if isinstance(value, (list, tuple)):
        return list(value)
    raise ConfigError(f"{key!r}: expected a string or list, got {type(value).__name__}")


def load_config(path):
    with open(path, "r", encoding="utf-8") as fh:
        try:
            cfg = json.load(fh)
        except json.JSONDecodeError as exc:
            raise ConfigError(f"{path}: not valid JSON ({exc})") from exc
    if not isinstance(cfg, dict):
        raise ConfigError(f"{path}: top level must be a JSON object")
    return cfg


def _positive_number(cfg, key, why):
    """Require key to be a positive FINITE int/float. bool is not a number
    here, and Python's json parses NaN/Infinity: Infinity passes `> 0`, and
    NaN passes it too (every NaN comparison is False), so both would reach
    the template as the strings "inf"/"nan" and break its awk arithmetic."""
    val = cfg[key]
    if isinstance(val, bool) or not isinstance(val, (int, float)) \
            or not math.isfinite(val) or val <= 0:
        raise ConfigError(f"{key}: expected a positive finite number, got {val!r}. {why}")


def validate(cfg):
    """Raise ConfigError on the first problem, naming the key."""
    # hex_dist first and by itself: it is the one that fails silently downstream.
    if "hex_dist" not in cfg or cfg["hex_dist"] in (None, ""):
        raise ConfigError(
            "hex_dist is REQUIRED and has no default. It is the --hex-grid-dist "
            "value in the INPUT FILE'S COORDINATE UNITS, not micrometres: a "
            "500 nm-pitch input needs 36 for an 18 um hexagon, not 18. Refusing "
            "to render a fit whose spatial scale is a guess."
        )
    _positive_number(
        cfg, "hex_dist",
        "It is a hexagon pitch in the input's coordinate units; 0, a negative "
        "value or a quoted string is not one.",
    )

    # units_per_um is the OTHER operand of that same conversion. Defaulting it to
    # 1.0 writes a wrong hex_dist_um into PREPCHECK and prep_manifest.tsv while the
    # fit itself looks perfectly healthy -- the same silent failure, one step later.
    if "units_per_um" not in cfg or cfg["units_per_um"] in (None, ""):
        raise ConfigError(
            "units_per_um is REQUIRED and has no default. It is how many input "
            "coordinate units make one micrometre (Stereo-seq bin1 at a 500 nm "
            "pitch = 2.0), and it is the only thing that turns hex_dist into the "
            "hex_um reported by PREPCHECK and the prep manifest. Refusing to "
            "render a fit that would report a made-up spatial scale."
        )
    _positive_number(
        cfg, "units_per_um",
        "It is a units-per-micrometre scale factor; 0 would make hex_um a "
        "division by zero.",
    )

    missing = [k for k in REQUIRED_TOP if k not in cfg or cfg[k] in (None, "")]
    if missing:
        raise ConfigError("missing required key(s): " + ", ".join(sorted(missing)))

    cols = cfg["columns"]
    if not isinstance(cols, dict):
        raise ConfigError("columns: expected an object with x/y/feature/int")
    miss_c = [c for c in REQUIRED_COLUMNS if c not in cols]
    if miss_c:
        raise ConfigError("columns: missing " + ", ".join(miss_c))
    for c in REQUIRED_COLUMNS:
        # `type(v) is int` on purpose: bool is a subclass of int, so `true` would
        # otherwise pass as column 1.
        if type(cols[c]) is not int or cols[c] < 0:
            raise ConfigError(
                f"columns.{c}: expected a 0-based non-negative integer column "
                f"index, got {cols[c]!r}"
            )
    if len(set(cols[c] for c in REQUIRED_COLUMNS)) != len(REQUIRED_COLUMNS):
        raise ConfigError(
            "columns: indices must be distinct, got "
            + ", ".join(f"{c}={cols[c]}" for c in REQUIRED_COLUMNS)
            + ". Two names on one column means pts2tiles reads the same field "
            "twice and tiles2hex is handed a column of the wrong KIND; the "
            "template's runtime probe only catches x == y."
        )

    slurm = cfg["slurm"]
    if not isinstance(slurm, dict):
        raise ConfigError("slurm: expected an object")
    miss_s = [k for k in REQUIRED_SLURM if k not in slurm or slurm[k] in (None, "")]
    if miss_s:
        raise ConfigError("slurm: missing " + ", ".join(sorted(miss_s)))
    unknown_s = sorted(k for k in slurm if not k.startswith("_") and k not in KNOWN_SLURM)
    if unknown_s:
        raise ConfigError(
            "slurm: unknown key(s) " + ", ".join(unknown_s)
            + " -- known keys are " + ", ".join(sorted(KNOWN_SLURM))
            + ". Every prep_* key falls back to its fit counterpart, so a typo "
            "there silently gives the prep stage the fit's partition/time/memory."
        )

    for k in ("k", "threads", "skip"):
        # `type(v) is int` on purpose, same as the columns check above: bool is
        # a subclass of int, so `"k": true` would otherwise render K=1 and
        # train a one-topic model.
        if type(cfg[k]) is not int:
            raise ConfigError(f"{k}: expected an integer (not a boolean)")

    if POST_CMD_DELIM in str(cfg.get("post_cmd", "")):
        raise ConfigError(f"post_cmd must not contain the heredoc delimiter {POST_CMD_DELIM}")

    # A typo'd key is not a no-op: `expct` or `hex_mim` silently reverts the units
    # gate to wide-open, and the job then reports a gate it never applied.
    unknown = sorted(k for k in cfg if not k.startswith("_") and k not in KNOWN_TOP)
    if unknown:
        raise ConfigError(
            "unknown top-level key(s): " + ", ".join(unknown)
            + " -- known keys are " + ", ".join(sorted(KNOWN_TOP))
            + ". Prefix a key with '_' to make it a comment."
        )

    expect = cfg.get("expect") or {}
    if not isinstance(expect, dict):
        raise ConfigError("expect: expected an object with "
                          + "/".join(sorted(EXPECT_DEFAULTS)))
    bad_expect = sorted(set(expect) - set(EXPECT_DEFAULTS))
    if bad_expect:
        raise ConfigError(
            "expect: unknown key(s) " + ", ".join(bad_expect)
            + " -- known keys are " + ", ".join(sorted(EXPECT_DEFAULTS))
            + ". A typo here leaves that bound wide open and the job still "
            "reports a gate."
        )
    for key in expect:
        if isinstance(expect[key], bool) or not isinstance(expect[key], (int, float)) \
                or not math.isfinite(expect[key]):
            raise ConfigError(f"expect.{key}: expected a finite number, "
                              f"got {expect[key]!r}")

    for key in ARGV_KEYS:
        if key in cfg:
            _as_list(cfg[key], key)

    return cfg


def resolve_profile_tokens(cfg, config_path):
    """Substitute {{profile:<module>.<key>}} tokens with the declared profile values.

    Returns (cfg_copy, used) where used lists (module.key, value, provenance class).
    A token the profile does not declare raises ConfigError carrying the
    ProfileRequired message (it names module.key and the fragment file); a config
    with tokens and no "profile" refuses the same way -- there is no default."""
    if "profile" in cfg and (not isinstance(cfg["profile"], str) or not cfg["profile"].strip()):
        raise ConfigError("profile: expected a profile name or a path string, got %r" % (cfg["profile"],))
    try:
        prof = profiles.from_config(cfg, config_path)
    except profiles.ProfileError as exc:
        raise ConfigError("profile: %s" % exc) from None
    used = []

    def sub(s):
        def one(m):
            mod, key = m.group(1), m.group(2)
            try:
                val = prof.get(mod, key)
            except profiles.ProfileRequired as exc:
                raise ConfigError(str(exc)) from None
            if isinstance(val, bool) or not isinstance(val, (str, int, float)):
                raise ConfigError("profile %s: %s.%s must be a string or a number to render into "
                                  "the sbatch, got %r" % (prof.name, mod, key, val))
            used.append(("%s.%s" % (mod, key), val,
                         profiles.provenance_class(prof.provenance(mod, key))))
            return str(val)
        return PROFILE_TOKEN.sub(one, s)

    out = copy.deepcopy(cfg)
    for key in ARGV_KEYS:
        if isinstance(out.get(key), list):
            out[key] = [sub(a) if isinstance(a, str) else a for a in out[key]]
    if isinstance(out.get("extra_env"), dict):
        out["extra_env"] = {k: sub(v) if isinstance(v, str) else v
                            for k, v in out["extra_env"].items()}
    pc = out.get("post_cmd")
    if isinstance(pc, str):
        out["post_cmd"] = sub(pc)
    elif isinstance(pc, (list, tuple)):
        out["post_cmd"] = [sub(x) if isinstance(x, str) else x for x in pc]
    return out, used


def build_substitutions(cfg, config_path, template_path):
    merged = dict(DEFAULTS)
    merged.update(cfg)
    expect = dict(EXPECT_DEFAULTS)
    expect.update(merged.get("expect") or {})

    slurm = merged["slurm"]
    out_dir = str(merged["out_dir"]).rstrip("/")
    log_dir = slurm.get("log_dir") or (out_dir + "/logs")

    modules = _as_list(merged["modules"], "modules")
    module_block = (
        "\n".join("module load " + m for m in modules)
        if modules
        else ": # no modules configured"
    )

    extra_env = merged["extra_env"] or {}
    if not isinstance(extra_env, dict):
        raise ConfigError("extra_env: expected an object of NAME -> value")
    env_block = (
        "\n".join(
            "export {}={}".format(k, shlex.quote(str(v))) for k, v in sorted(extra_env.items())
        )
        if extra_env
        else ": # no extra_env configured"
    )

    post_cmd = merged["post_cmd"]
    if isinstance(post_cmd, (list, tuple)):
        post_cmd = "\n".join(str(x) for x in post_cmd)
    post_cmd = str(post_cmd)

    def argjoin(key):
        return " ".join(shlex.quote(str(a)) for a in _as_list(merged[key], key))

    return {
        "JOB_NAME": str(slurm["job_name"]),
        "PARTITION": str(slurm["partition"]),
        "TIME": str(slurm["time"]),
        "MEM": str(slurm["mem"]),
        "ARRAY": str(merged["array"]),
        "LOG_DIR": log_dir,
        "PREP_PARTITION": str(slurm.get("prep_partition", slurm["partition"])),
        "PREP_TIME": str(slurm.get("prep_time", slurm["time"])),
        "PREP_MEM": str(slurm.get("prep_mem", slurm["mem"])),
        "CONFIG_PATH": config_path,
        "TEMPLATE_PATH": template_path,
        "RENDER_DATE": datetime.date.today().isoformat(),
        "DATASET_ID": str(merged["dataset_id"]),
        "ARM": str(merged["arm"]),
        "INPUT_TSV": str(merged["input_tsv"]),
        "OUT_DIR": out_dir,
        "BINARY": str(merged["binary"]),
        "HEX_DIST": str(merged["hex_dist"]),
        "UNITS_PER_UM": str(merged["units_per_um"]),
        "K": str(merged["k"]),
        "THREADS": str(merged["threads"]),
        "TILE_SIZE": str(merged["tile_size"]),
        "HEX_SEED": str(merged["hex_seed"]),
        "SKIP": str(merged["skip"]),
        "ICOL_X": str(merged["columns"]["x"]),
        "ICOL_Y": str(merged["columns"]["y"]),
        "ICOL_FEATURE": str(merged["columns"]["feature"]),
        "ICOL_INT": str(merged["columns"]["int"]),
        "PTS2TILES_ARGS": argjoin("pts2tiles_args"),
        "TILES2HEX_ARGS": argjoin("tiles2hex_args"),
        "TRAIN_ARGS": argjoin("train_args"),
        "EXPECT_HEX_MIN": str(expect["hex_min"]),
        "EXPECT_HEX_MAX": str(expect["hex_max"]),
        "EXPECT_MOLHEX_MIN": str(expect["mol_per_hex_min"]),
        "EXPECT_MOLHEX_MAX": str(expect["mol_per_hex_max"]),
        "MODULES": module_block,
        "EXTRA_ENV": env_block,
        "POST_CMD": post_cmd,
    }


def render(config_path, template_path=DEFAULT_TEMPLATE):
    return render_with_profile_report(config_path, template_path)[0]


def render_with_profile_report(config_path, template_path=DEFAULT_TEMPLATE):
    """(text, used): the rendered sbatch and the profile values it substituted."""
    cfg = validate(load_config(config_path))
    cfg, used = resolve_profile_tokens(cfg, config_path)
    # again on the EXPANDED config: a profile value substituted into post_cmd could carry the heredoc delimiter (or anything
    # else validate refuses) past the first check, which saw only the {{profile:...}} token
    cfg = validate(cfg)
    subs = build_substitutions(cfg, config_path, template_path)
    stray = sorted(set(m.group(0) for v in subs.values() for m in PROFILE_TOKEN.finditer(v)))
    if stray:
        raise ConfigError(
            "profile token(s) " + ", ".join(stray) + " sit in a key the renderer does not "
            "resolve tokens in -- only train_args / pts2tiles_args / tiles2hex_args elements, "
            "extra_env values and post_cmd are; write the value there or move the key")
    with open(template_path, "r", encoding="utf-8") as fh:
        text = fh.read()
    for key, val in subs.items():
        text = text.replace("@@" + key + "@@", val)

    leftover = sorted(
        set(
            tok
            for tok in text.split("@@")[1::2]
            if tok and "\n" not in tok and tok.replace("_", "").isalnum() and tok.isupper()
        )
    )
    if leftover:
        raise ConfigError(
            "template placeholder(s) never substituted: "
            + ", ".join("@@%s@@" % t for t in leftover)
            + " -- template and renderer are out of sync"
        )
    return text, used


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="render_sbatch.py",
        description="Render a punkst fit sbatch from a JSON config (stdlib only).",
        epilog="Required config keys: " + ", ".join(REQUIRED_TOP) + ". "
        "hex_dist has no default -- it is in the input's coordinate units, not um.",
    )
    ap.add_argument("config", help="path to the JSON config (see configs/)")
    ap.add_argument("-o", "--out", default="-", help="output path, or - for stdout (default)")
    ap.add_argument("--template", default=DEFAULT_TEMPLATE, help="sbatch template path")
    args = ap.parse_args(argv)

    try:
        text, used = render_with_profile_report(args.config, args.template)
    except (ConfigError, OSError) as exc:
        sys.stderr.write("render_sbatch.py: %s\n" % exc)
        return 2
    for name, val, pclass in used:
        sys.stderr.write("profile value %s=%s (%s)\n" % (name, val, pclass))

    if args.out == "-":
        sys.stdout.write(text)
    else:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.chmod(args.out, 0o755)
        sys.stderr.write("wrote %s\n" % args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
