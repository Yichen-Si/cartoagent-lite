#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Phase-1 (DESIGN.md §8B). Import date: 2026-08-10.
#   Transform: author. Pins behaviors of cartoagent_lite/catalogs.py (registry contract §3).
"""Gate B: catalogs registry — schema validation (including decode entries:
non-empty decode_id, positive non-boolean n_factors), duplicate rejection,
resolution precedence (arg > env > default), cwd independence.

Run: python3 tests/test_catalogs.py
"""

import os
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
FIXTURES = os.path.join(TESTS_DIR, "fixtures")

from cartoagent_lite import catalogs as cat  # noqa: E402

ALPHA = os.path.join(FIXTURES, "catalogs_alpha.json")
BETA = os.path.join(FIXTURES, "catalogs_beta.json")


def expect_valueerror(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError(f"{label}: expected ValueError, none raised")


def check_default_load_and_schema():
    cats = cat.load_catalogs()
    assert isinstance(cats, dict) and len(cats) >= 1, "default registry empty"
    for name, cfg in cats.items():
        assert "catalog_id" in cfg, f"{name}: catalog_id missing"
        assert "s3_base" in cfg or "http_base" in cfg, f"{name}: no s3_base/http_base"
        assert isinstance(cfg["zoom"], int), f"{name}: zoom not int"
        assert isinstance(cfg["decode_ids"], dict) and cfg["decode_ids"], \
            f"{name}: decode_ids missing/empty"
        assert "coordinate_frame" in cfg, f"{name}: coordinate_frame note missing"
    return cats


def check_cwd_independence(reference):
    prev = os.getcwd()
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_cwd_test_")
    try:
        os.chdir(tmp)  # cwd outside the repo
        assert cat.load_catalogs() == reference, \
            "default registry differs when loaded from a cwd outside the repo"
    finally:
        os.chdir(prev)


def check_precedence(reference):
    # explicit arg only
    cats = cat.load_catalogs(ALPHA)
    assert set(cats) == {"alpha"}, f"explicit path: got {set(cats)}"
    # env only
    os.environ[cat.ENV_VAR] = BETA
    try:
        cats = cat.load_catalogs()
        assert set(cats) == {"beta"}, f"env path: got {set(cats)}"
        # explicit arg beats env
        cats = cat.load_catalogs(ALPHA)
        assert set(cats) == {"alpha"}, f"arg-over-env: got {set(cats)}"
    finally:
        del os.environ[cat.ENV_VAR]
    # neither -> repo default again
    assert cat.load_catalogs() == reference, "default not restored after env unset"


def check_get_catalog():
    cfg = cat.get_catalog("alpha", ALPHA)
    assert cfg["catalog_id"] == "cat-alpha"
    assert cfg["zoom"] == 7
    try:
        cat.get_catalog("nonexistent", ALPHA)
    except KeyError:
        pass
    else:
        raise AssertionError("get_catalog: expected KeyError for unknown name")


def check_required_fields():
    expect_valueerror(
        lambda: cat.load_catalogs(os.path.join(FIXTURES, "catalogs_missing_zoom.json")),
        "missing zoom",
    )
    expect_valueerror(
        lambda: cat.load_catalogs(os.path.join(FIXTURES, "catalogs_no_base.json")),
        "missing s3_base/http_base",
    )
    # s3_base-only (alpha) and http_base-only (beta) must both be accepted
    cat.load_catalogs(ALPHA)
    cat.load_catalogs(BETA)


def check_decode_entry_fields():
    expect_valueerror(
        lambda: cat.load_catalogs(os.path.join(FIXTURES, "catalogs_no_decode_id.json")),
        "decode entry without decode_id",
    )
    # bool is a subclass of int: `"n_factors": true` must not pass as 1
    expect_valueerror(
        lambda: cat.load_catalogs(os.path.join(FIXTURES, "catalogs_bool_n_factors.json")),
        "boolean n_factors",
    )


def check_duplicate_key_rejection():
    expect_valueerror(
        lambda: cat.load_catalogs(os.path.join(FIXTURES, "catalogs_dup_key.json")),
        "duplicate catalog name (JSON key)",
    )


def check_duplicate_catalog_id_rejection():
    expect_valueerror(
        lambda: cat.load_catalogs(os.path.join(FIXTURES, "catalogs_dup_id.json")),
        "duplicate catalog_id value",
    )


def main():
    saved_env = os.environ.pop(cat.ENV_VAR, None)
    try:
        reference = check_default_load_and_schema()
        print("  ok: default_load_and_schema")
        check_cwd_independence(reference)
        print("  ok: cwd_independence")
        check_precedence(reference)
        print("  ok: precedence_arg_env_default")
        check_get_catalog()
        print("  ok: get_catalog")
        check_required_fields()
        print("  ok: required_fields")
        check_decode_entry_fields()
        print("  ok: decode_entry_fields")
        check_duplicate_key_rejection()
        print("  ok: duplicate_key_rejection")
        check_duplicate_catalog_id_rejection()
        print("  ok: duplicate_catalog_id_rejection")
    finally:
        if saved_env is not None:
            os.environ[cat.ENV_VAR] = saved_env
    print("PASS tests/test_catalogs.py (8 checks)")


if __name__ == "__main__":
    main()
