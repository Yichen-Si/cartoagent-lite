#!/usr/bin/env python3
# Provenance: authored 2026-08-10 for cartoagent-lite Phase 4 (DESIGN.md §8B, §9).
#   Transform: author. Pins the behavior of scripts/fit_harness/render_sbatch.py.
"""Gate B: fit-harness renderer — renders the shipped config, asserts the fields
that a punkst fit silently gets wrong, and pins the refuse-on-missing-key path.

Offline: no cluster, no punkst binary, no network. stdlib only.

Run: python3 tests/test_render_sbatch.py
"""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
HARNESS = os.path.join(REPO_ROOT, "scripts", "fit_harness")
sys.path.insert(0, HARNESS)

import render_sbatch as rs  # noqa: E402

CONFIG = os.path.join(HARNESS, "configs", "mosta_E16.5_E1S3_phase1.json")
CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


def expect_config_error(fn, label, must_mention=None):
    try:
        fn()
    except rs.ConfigError as exc:
        if must_mention and must_mention not in str(exc):
            raise AssertionError(
                "%s: ConfigError raised but message never mentions %r: %s"
                % (label, must_mention, exc)
            )
        return str(exc)
    raise AssertionError("%s: expected ConfigError, none raised" % label)


def write_tmp_config(cfg):
    fd, path = tempfile.mkstemp(suffix=".json")
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh)
    return path


@check
def check_renders_shipped_config():
    """The shipped config renders, and every value that matters survives."""
    cfg = json.load(open(CONFIG, encoding="utf-8"))
    text = rs.render(CONFIG)

    # No placeholder may survive: a leftover @@TOKEN@@ is a silently broken job.
    assert "@@" not in text, "unsubstituted placeholder left in rendered sbatch"

    required_lines = [
        "#SBATCH --job-name=%s" % cfg["slurm"]["job_name"],
        "#SBATCH --partition=%s" % cfg["slurm"]["partition"],
        "#SBATCH --time=%s" % cfg["slurm"]["time"],
        "#SBATCH --mem=%s" % cfg["slurm"]["mem"],
        "#SBATCH --cpus-per-task=%d" % cfg["threads"],
        "#SBATCH --array=%s" % cfg["array"],
    ]
    for line in required_lines:
        assert line in text, "missing sbatch directive: %s" % line

    # The three pipeline steps, in order, all present.
    for sub in ("pts2tiles", "tiles2hex", "topic-model"):
        assert sub in text, "pipeline step missing from rendered sbatch: %s" % sub
    assert text.index("pts2tiles") < text.index("tiles2hex") < text.index("topic-model"), \
        "pipeline steps are out of order in the rendered sbatch"

    # The values that silently ruin a fit if wrong.
    assert 'HEX_DIST="%s"' % cfg["hex_dist"] in text, "HEX_DIST not rendered"
    assert '--hex-grid-dist "$HEX_DIST"' in text, "tiles2hex must use HEX_DIST"
    assert 'UNITS_PER_UM="%s"' % cfg["units_per_um"] in text, "UNITS_PER_UM not rendered"
    assert 'K="%d"' % cfg["k"] in text and '--n-topics "$K"' in text, "K not wired to --n-topics"
    assert 'SKIP="%d"' % cfg["skip"] in text, "SKIP not rendered"
    for name, key in (("ICOL_X", "x"), ("ICOL_Y", "y"),
                      ("ICOL_FEATURE", "feature"), ("ICOL_INT", "int")):
        assert '%s="%d"' % (name, cfg["columns"][key]) in text, "%s not rendered" % name
    assert cfg["input_tsv"] in text, "input path not rendered"
    assert cfg["binary"] in text, "binary path not rendered"
    assert cfg["out_dir"] in text, "out_dir not rendered"

    # Seed discipline: array task id == seed, and the non-swept knobs are pinned.
    assert 'SEED="$TASK_ID"' in text, "array task id must be the LDA seed"
    assert '--seed "$SEED"' in text, "topic-model must receive the seed"
    for var in ("PYTHONHASHSEED", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        assert var in text, "stochastic/threading knob not pinned: %s" % var

    # Train args survive verbatim (the regex is the fiddliest one).
    assert "--exclude-feature-regex" in text and "--transform" in text, "train_args lost"
    assert "--min-count-per-feature" in text, "feature floor lost"

    # Self-adjudication slot is wired and actually emits a SEEDRESULT line.
    assert "POST_CMD" in text, "POST_CMD slot missing"
    assert "SEEDRESULT" in text, "config's POST_CMD should emit a SEEDRESULT line"
    assert "RESULTS_FILE" in text, "shared results file not wired"

    # Prep gate present (the units trap), and the skip count reaches the two
    # artifacts the runbook reads (PREPCHECK line + manifest), not just stdout.
    assert "PREPCHECK" in text and "EXPECT_HEX_MIN" in text, "prep gate missing"
    assert "mol_skipped=$mol_skipped" in text, \
        "PREPCHECK line lost its mol_skipped field"
    assert "total_mol_skipped_rows" in text, \
        "prep manifest lost its total_mol_skipped_rows key"


@check
def check_refuses_missing_hex_dist():
    """hex_dist has no default; its absence must be refused, loudly and by name."""
    cfg = json.load(open(CONFIG, encoding="utf-8"))
    del cfg["hex_dist"]
    path = write_tmp_config(cfg)
    try:
        msg = expect_config_error(lambda: rs.render(path), "missing hex_dist", "hex_dist")
        assert "micrometre" in msg or "um" in msg, \
            "hex_dist refusal should explain the units trap, got: %s" % msg
        # Same for an explicitly-null value, not just a missing key.
        cfg["hex_dist"] = None
        path2 = write_tmp_config(cfg)
        try:
            expect_config_error(lambda: rs.render(path2), "null hex_dist", "hex_dist")
        finally:
            os.unlink(path2)
    finally:
        os.unlink(path)


@check
def check_refuses_other_missing_keys():
    """Every other required key is refused by name, and nested ones too."""
    base = json.load(open(CONFIG, encoding="utf-8"))
    # Derived from REQUIRED_TOP, not a copy of it: a key added to the contract
    # without a refusal path would otherwise go untested.
    for key in rs.REQUIRED_TOP:
        cfg = json.loads(json.dumps(base))
        del cfg[key]
        path = write_tmp_config(cfg)
        try:
            expect_config_error(lambda: rs.render(path), "missing %s" % key, key)
        finally:
            os.unlink(path)

    cfg = json.loads(json.dumps(base))
    del cfg["columns"]["feature"]
    path = write_tmp_config(cfg)
    try:
        expect_config_error(lambda: rs.render(path), "missing columns.feature", "feature")
    finally:
        os.unlink(path)

    cfg = json.loads(json.dumps(base))
    del cfg["slurm"]["mem"]
    path = write_tmp_config(cfg)
    try:
        expect_config_error(lambda: rs.render(path), "missing slurm.mem", "mem")
    finally:
        os.unlink(path)


@check
def check_refuses_missing_units_per_um():
    """units_per_um is the other operand of the same unit conversion as hex_dist.

    A silent 1.0 default writes a wrong hex_dist_um into PREPCHECK and the prep
    manifest while the fit itself looks healthy — the same trap, one step later.
    """
    base = json.load(open(CONFIG, encoding="utf-8"))
    for label, mutate in (
        ("missing units_per_um", lambda c: c.pop("units_per_um")),
        ("null units_per_um", lambda c: c.__setitem__("units_per_um", None)),
        ("zero units_per_um", lambda c: c.__setitem__("units_per_um", 0)),
        ("string units_per_um", lambda c: c.__setitem__("units_per_um", "2.0")),
    ):
        cfg = json.loads(json.dumps(base))
        mutate(cfg)
        path = write_tmp_config(cfg)
        try:
            expect_config_error(lambda: rs.render(path), label, "units_per_um")
        finally:
            os.unlink(path)


@check
def check_refuses_unusable_hex_dist():
    """A present-but-unusable hex_dist (0, negative, quoted, non-finite) is not
    a pinned scale. NaN and Infinity matter because Python's json PARSES them:
    Infinity passes `> 0`, NaN passes every comparison, and both would reach
    the template as awk-breaking "inf"/"nan" strings."""
    base = json.load(open(CONFIG, encoding="utf-8"))
    for label, value in (("zero", 0), ("negative", -36), ("string", "36"),
                         ("NaN", float("nan")), ("Infinity", float("inf"))):
        cfg = json.loads(json.dumps(base))
        cfg["hex_dist"] = value
        path = write_tmp_config(cfg)
        try:
            msg = expect_config_error(
                lambda: rs.render(path), "hex_dist %s" % label, "hex_dist")
            assert "positive finite number" in msg, \
                "hex_dist %s refusal should name the type, got: %s" % (label, msg)
        finally:
            os.unlink(path)


@check
def check_refuses_unknown_keys():
    """A typo'd key is not a no-op: `hex_mim` reverts the units gate to wide-open."""
    base = json.load(open(CONFIG, encoding="utf-8"))

    cfg = json.loads(json.dumps(base))
    cfg["expect"]["hex_mim"] = 250000
    path = write_tmp_config(cfg)
    try:
        expect_config_error(lambda: rs.render(path), "typo'd expect key", "hex_mim")
    finally:
        os.unlink(path)

    cfg = json.loads(json.dumps(base))
    cfg["hex_dst"] = 36
    path = write_tmp_config(cfg)
    try:
        expect_config_error(lambda: rs.render(path), "typo'd top-level key", "hex_dst")
    finally:
        os.unlink(path)

    # `slurm` sub-keys are validated too: every prep_* key falls back to its fit
    # counterpart, so a typo'd `prep_mem` silently gives prep the FIT memory.
    cfg = json.loads(json.dumps(base))
    cfg["slurm"]["prep_meme"] = "700G"
    path = write_tmp_config(cfg)
    try:
        expect_config_error(lambda: rs.render(path), "typo'd slurm key", "prep_meme")
    finally:
        os.unlink(path)

    # Underscore-prefixed keys are comments by convention and must stay accepted.
    cfg = json.loads(json.dumps(base))
    cfg["_some_new_note"] = "free text"
    path = write_tmp_config(cfg)
    try:
        assert "@@" not in rs.render(path), "underscore comment key broke the render"
    finally:
        os.unlink(path)


@check
def check_refuses_string_argv_keys():
    """A string in an argv key becomes ONE shlex-quoted token, not a token list."""
    base = json.load(open(CONFIG, encoding="utf-8"))
    for key in ("pts2tiles_args", "tiles2hex_args", "train_args"):
        cfg = json.loads(json.dumps(base))
        cfg[key] = "--n-epochs 2"
        path = write_tmp_config(cfg)
        try:
            msg = expect_config_error(lambda: rs.render(path), "string %s" % key, key)
            assert "LIST" in msg, \
                "%s refusal should name the expected form, got: %s" % (key, msg)
        finally:
            os.unlink(path)

    # `modules` is the one key a bare string is genuinely right for — still accepted.
    cfg = json.loads(json.dumps(base))
    cfg["modules"] = "gcc/9.2.0"
    path = write_tmp_config(cfg)
    try:
        assert "module load gcc/9.2.0" in rs.render(path), \
            "a bare string is correct for modules and must still render"
    finally:
        os.unlink(path)


@check
def check_refuses_bad_column_indices():
    """Column indices must be distinct non-negative ints, bools excluded.

    The template's runtime probe only compares x against y, and only after
    pts2tiles has already spent its hours; any other collision reaches tiles2hex
    as a column of the wrong KIND (`std::invalid_argument: stod`).
    """
    base = json.load(open(CONFIG, encoding="utf-8"))
    for label, mutate, mention in (
        ("feature duplicates x",
         lambda c: c["columns"].__setitem__("feature", c["columns"]["x"]), "distinct"),
        ("negative index", lambda c: c["columns"].__setitem__("int", -1), "columns.int"),
        ("boolean index", lambda c: c["columns"].__setitem__("x", True), "columns.x"),
        ("float index", lambda c: c["columns"].__setitem__("y", 1.5), "columns.y"),
    ):
        cfg = json.loads(json.dumps(base))
        mutate(cfg)
        path = write_tmp_config(cfg)
        try:
            expect_config_error(lambda: rs.render(path), label, mention)
        finally:
            os.unlink(path)


@check
def check_gate_never_reports_pass_for_a_check_it_skipped():
    """PREPCHECK must distinguish "gate passed" from "gate could not run".

    Substring matching is the trap this check used to fall into: `"gate=NOGATE" in
    text` is satisfied by `gate=NOGATE_MOLPERHEX`, so a template that had lost the
    both-halves-absent token entirely would still have passed. Anchor every token,
    and require each to own a case arm.
    """
    text = rs.render(CONFIG)
    assert re.search(r"gate=NOGATE\b(?!_)", text), \
        "a config stating NO expect bounds at all must set the bare NOGATE token"
    for token in ("NOGATE_HEXCOUNT", "NOGATE_MOLPERHEX", "FAIL_HEXCOUNT",
                  "FAIL_MOLPERHEX", "FAIL_MOLPERHEX_UNKNOWN"):
        assert re.search(r"gate=%s\b" % token, text), \
            "each bound pair is judged on its own; gate token never set: %s" % token
    # ALLOW_PREP_GATE_FAIL covers FAIL_* only. NOGATE* report a check the config
    # never asked for, so their arms must be notes, not deaths.
    assert "ALLOW_PREP_GATE_FAIL" in text, "gate override escape hatch lost"
    assert "gate_fail" in text, "the one place ALLOW_PREP_GATE_FAIL is honoured is gone"
    for arm in ("NOGATE)", "NOGATE_HEXCOUNT)", "NOGATE_MOLPERHEX)"):
        assert arm in text, "gate token has no case arm of its own: %s" % arm
        body = text.split(arm, 1)[1].split(";;", 1)[0]
        assert body.lstrip().startswith("say "), \
            "%s must report a NOTE, not fail: %s" % (arm, body.strip()[:100])
        assert "gate_fail" not in body and "die " not in body, \
            "%s must not be fatal — nothing was asked for, so nothing failed" % arm
    unknown_arm = text.split("FAIL_MOLPERHEX_UNKNOWN)", 1)
    assert len(unknown_arm) == 2, \
        "stated mol bounds with an NA count must have their own fatal arm"
    assert "gate_fail" in unknown_arm[1].split(";;", 1)[0], \
        "FAIL_MOLPERHEX_UNKNOWN is a stated gate that could not run — it must die " \
        "unless ALLOW_PREP_GATE_FAIL=1"


@check
def check_sentinel_bounds_stay_coupled_to_expect_defaults():
    """The template hardcodes the sentinel bounds; EXPECT_DEFAULTS owns them.

    The "did this config state a gate?" test compares the substituted bounds
    against the renderer's defaults. Change EXPECT_DEFAULTS alone and every
    expect-less config starts reporting a gate it never applied.
    """
    text = rs.render(CONFIG)
    sentinel = "\n".join(ln for ln in text.splitlines() if "lo+0==" in ln)
    assert sentinel, \
        "the template no longer compares the bounds against the sentinel defaults"
    for key, val in rs.EXPECT_DEFAULTS.items():
        assert str(val) in sentinel, (
            "EXPECT_DEFAULTS[%r] = %r never appears in the template's sentinel "
            "logic, so an expect-less config would report a stated gate: %s"
            % (key, val, sentinel))


@check
def check_rendered_sbatch_is_valid_bash():
    """`bash -n` the rendered script — a syntax error would only show up on the cluster."""
    bash = shutil.which("bash")
    if not bash:
        print("    (skipped: no bash on PATH)")
        return
    text = rs.render(CONFIG)
    fd, path = tempfile.mkstemp(suffix=".sbatch")
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(text)
    try:
        proc = subprocess.run([bash, "-n", path], capture_output=True, text=True)
        assert proc.returncode == 0, "rendered sbatch fails bash -n:\n%s" % proc.stderr
    finally:
        os.unlink(path)


@check
def check_cli_help_and_write():
    """--help exits 0; -o writes an executable file; a bad config exits nonzero."""
    proc = subprocess.run(
        [sys.executable, os.path.join(HARNESS, "render_sbatch.py"), "--help"],
        capture_output=True, text=True)
    assert proc.returncode == 0, "--help exited %d" % proc.returncode
    assert "hex_dist" in proc.stdout, "--help should name the no-default key"

    out_dir = tempfile.mkdtemp()
    out = os.path.join(out_dir, "rendered.sbatch")
    try:
        proc = subprocess.run(
            [sys.executable, os.path.join(HARNESS, "render_sbatch.py"), CONFIG, "-o", out],
            capture_output=True, text=True)
        assert proc.returncode == 0, "render exited %d: %s" % (proc.returncode, proc.stderr)
        assert os.access(out, os.X_OK), "rendered sbatch is not executable"
        assert open(out, encoding="utf-8").read().startswith("#!/bin/bash"), "missing shebang"

        bad = write_tmp_config({"dataset_id": "x"})
        try:
            proc = subprocess.run(
                [sys.executable, os.path.join(HARNESS, "render_sbatch.py"), bad],
                capture_output=True, text=True)
            assert proc.returncode != 0, "bad config should exit nonzero"
            assert "hex_dist" in proc.stderr, "bad-config stderr should name hex_dist"
        finally:
            os.unlink(bad)
    finally:
        shutil.rmtree(out_dir, ignore_errors=True)


@check
def check_prep_race_and_marker_guards():
    """Regression guards for the 2026-08-10 Codex review (P1 + P2).

    P1: the rendered array directive is the FIT array, so a `stage=prep`
        submission that forgets `--array=0` would start every task and race on
        the shared prep outputs. The guard must cover `prep`, not only `all`.
    P2: a `.done` marker must be bound to the settings that produced it, or a
        reused out_dir trains on stale tiles while the manifest records the new
        input path.
    """
    out_dir = tempfile.mkdtemp(prefix="cartoagent_lite_guard_")
    try:
        dest = os.path.join(out_dir, "rendered.sbatch")
        subprocess.run(
            [sys.executable, os.path.join(HARNESS, "render_sbatch.py"),
             CONFIG, "-o", dest],
            capture_output=True, text=True, check=True)
        body = open(dest).read()

        assert "prep|all)" in body, (
            "the multi-task-array guard must cover stage=prep, not only stage=all")
        assert "SLURM_ARRAY_TASK_COUNT" in body

        for fn_name in ("fingerprint_pts2tiles", "fingerprint_tiles2hex", "marker_ok"):
            assert fn_name in body, "missing marker-fingerprint helper: %s" % fn_name
        assert 'touch "$PREP_DIR/.pts2tiles.done"' not in body, (
            "markers must store a fingerprint, not be touched empty")
        assert 'touch "$PREP_DIR/.tiles2hex.done"' not in body, (
            "markers must store a fingerprint, not be touched empty")
        assert '> "$PREP_DIR/.pts2tiles.done"' in body
        assert '> "$PREP_DIR/.tiles2hex.done"' in body

        # Path/size/columns/skip/tile-size alone let a same-size content edit, a
        # changed *_ARGS or a swapped binary reuse stale tiles.
        fp = body.split("fingerprint_pts2tiles() {", 1)[1].split("\n}", 1)[0]
        for needle in ("head -c 1048576", "PTS2TILES_ARGS[*]", "bin_size", "$BINARY"):
            assert needle in fp, "prep fingerprint no longer covers: %s" % needle
        fp_hex = body.split("fingerprint_tiles2hex() {", 1)[1].split("\n}", 1)[0]
        assert "TILES2HEX_ARGS[*]" in fp_hex, \
            "the tiles2hex fingerprint ignores its own extra args"
    finally:
        shutil.rmtree(out_dir, ignore_errors=True)


@check
def check_profile_tokens_resolve_and_refuse():
    """Gate values come from the declared profile (generalizable-gates sweep).

    The shipped config names its profile (mosta_stereoseq) explicitly; its tokens
    resolve to the declared values. Without a profile, or for a key the profile
    does not declare, the render refuses by name -- never a default."""
    cfg = json.load(open(CONFIG, encoding="utf-8"))
    assert cfg.get("profile") == "mosta_stereoseq", "shipped config must name its profile"
    text, used = rs.render_with_profile_report(CONFIG)
    assert "{{profile:" not in text, "profile token left unresolved"
    assert "--min-count-per-feature 100 --min-count-train 20" in text, "count floors not resolved"
    assert "'^(?:Blank|BLANK|NegCon|NegPrb|mt-|MT-).*$'" in text, "feature regex not resolved"
    assert "export EFFK_FLOOR=144" in text and "export FEATURE_MIN_COUNT=100" in text, \
        "extra_env tokens not resolved"
    assert "m[i]/(s[i]/c[i]) >= 10) k++" in text, "post_cmd ratio token not resolved"
    names = {u[0] for u in used}
    assert {"fit_harness.min_count_per_feature", "fit_harness.effk_floor",
            "fit_harness.effk_instantiation_ratio"} <= names, names

    # no profile: tokens refuse, naming the missing key
    nop = json.loads(json.dumps(cfg))
    del nop["profile"]
    path = write_tmp_config(nop)
    try:
        msg = expect_config_error(lambda: rs.render(path), "tokens without profile",
                                  "fit_harness.")
        assert "no profile was given" in msg, msg
    finally:
        os.unlink(path)

    # a key the profile does not declare refuses by name
    bad = json.loads(json.dumps(cfg))
    bad["train_args"] = bad["train_args"] + ["{{profile:fit_harness.no_such_key}}"]
    path = write_tmp_config(bad)
    try:
        expect_config_error(lambda: rs.render(path), "undeclared key", "fit_harness.no_such_key")
    finally:
        os.unlink(path)

    # a token in a key the renderer does not resolve is refused, not rendered
    stray = json.loads(json.dumps(cfg))
    stray["slurm"]["mem"] = "{{profile:fit_harness.min_count_train}}G"
    path = write_tmp_config(stray)
    try:
        expect_config_error(lambda: rs.render(path), "stray token", "does not")
    finally:
        os.unlink(path)

    # fix round 1 item 13: a profile value that carries the heredoc delimiter into post_cmd is refused after expansion
    pdir = tempfile.mkdtemp(prefix="render_smuggle_")
    try:
        src = os.path.join(rs.profiles.PROFILES_DIR, "mosta_stereoseq")
        for fn in os.listdir(src):
            if fn.endswith(".json"):
                shutil.copy(os.path.join(src, fn), pdir)
        frag = json.load(open(os.path.join(pdir, "fit_harness.json")))
        frag["smuggle"] = {"value": "true\n" + rs.POST_CMD_DELIM + "\necho escaped", "provenance": "DRAFT: test",
                           "source": "tests/test_render_sbatch.py"}
        json.dump(frag, open(os.path.join(pdir, "fit_harness.json"), "w"))
        sm = json.loads(json.dumps(cfg))
        sm["profile"] = pdir
        sm["post_cmd"] = "{{profile:fit_harness.smuggle}}"
        path = write_tmp_config(sm)
        try:
            expect_config_error(lambda: rs.render(path), "delimiter smuggled by a token", "heredoc delimiter")
        finally:
            os.unlink(path)
    finally:
        shutil.rmtree(pdir)

    # an unknown profile name refuses
    unk = json.loads(json.dumps(cfg))
    unk["profile"] = "no_such_profile"
    path = write_tmp_config(unk)
    try:
        expect_config_error(lambda: rs.render(path), "unknown profile", "no_such_profile")
    finally:
        os.unlink(path)


def main():
    failed = 0
    for fn in CHECKS:
        try:
            fn()
        except AssertionError as exc:
            failed += 1
            print("FAIL %s\n     %s" % (fn.__name__, exc))
        else:
            print("ok   %s" % fn.__name__)
    if failed:
        print("\n%d/%d checks FAILED" % (failed, len(CHECKS)))
        return 1
    print("PASS tests/test_render_sbatch.py (%d checks)" % len(CHECKS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
