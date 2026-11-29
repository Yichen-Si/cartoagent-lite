#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite Phase-1 (DESIGN.md §8B). Import date: 2026-08-10.
#   Transform: author. Pins the pmpoint command construction of cartoagent_lite/pmpoint.py
#   (argv identical to the original in earlier analysis code by the same author (not distributed),
#   except the parameterized binary and per-call zoom).
"""Gate B: exact pmpoint argv construction (no binary needed), binary
resolution precedence (arg > env > PATH default), nonzero-exit propagation.

Run: python3 tests/test_pmpoint_argv.py
"""

import os
import shlex
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import pmpoint as pm  # noqa: E402


def check_export_argv():
    argv = pm.build_export_argv(
        "s3://bucket/base", "/tmp/region.geojson", "/tmp/out.tsv", 18,
    )
    assert argv == [
        "pmpoint", "export",
        "--in", "s3://bucket/base/genes_all.pmtiles",
        "--polygon", "/tmp/region.geojson",
        "--zoom", "18",
        "--out-tsv", "/tmp/out.tsv",
    ], f"export argv mismatch: {argv}"


def check_export_polygon_argv():
    argv = pm.build_export_polygon_argv(
        "s3://bucket/base", "/tmp/region.geojson", "/tmp/out.tsv", 7,
    )
    assert argv == [
        "pmpoint", "export-polygon",
        "--in", "s3://bucket/base/xeniumranger-boundaries.pmtiles",
        "--polygon", "/tmp/region.geojson",
        "--zoom", "7",
        "--out-tsv", "/tmp/out.tsv",
        "--write-vertices",
    ], f"export-polygon argv mismatch: {argv}"


def check_bin_resolution_precedence():
    os.environ[pm.PMPOINT_ENV_VAR] = "/opt/env-pmpoint"
    try:
        # explicit arg beats env
        argv = pm.build_export_argv("s3://b", "r", "o", 1, pmpoint_bin="/x/arg-pmpoint")
        assert argv[0] == "/x/arg-pmpoint", f"arg-over-env: {argv[0]}"
        # env beats default
        argv = pm.build_export_argv("s3://b", "r", "o", 1)
        assert argv[0] == "/opt/env-pmpoint", f"env: {argv[0]}"
    finally:
        del os.environ[pm.PMPOINT_ENV_VAR]
    # neither -> bare name resolved on PATH
    argv = pm.build_export_argv("s3://b", "r", "o", 1)
    assert argv[0] == "pmpoint", f"default: {argv[0]}"


def _write_script(path, body):
    with open(path, "w") as f:
        f.write("#!/bin/sh\n" + body)
    os.chmod(path, 0o755)


def check_nonzero_exit_propagation(tmpdir):
    fail_bin = os.path.join(tmpdir, "fail_pmpoint")
    _write_script(fail_bin, "echo 'simulated failure' >&2\nexit 3\n")
    for fn, label in [
        (pm.run_pmpoint_export, "export"),
        (pm.run_pmpoint_export_polygon, "export-polygon"),
    ]:
        try:
            fn("s3://b/x", "region.geojson", "out.tsv", 18, pmpoint_bin=fail_bin)
        except RuntimeError:
            pass
        else:
            raise AssertionError(f"{label}: nonzero exit did not raise RuntimeError")


def check_missing_binary_names_the_fix(tmpdir):
    """A missing binary must say how to fix it, not surface as a bare FileNotFoundError."""
    import cartoagent_lite.domains as dm
    missing = os.path.join(tmpdir, "no_such_pmpoint")
    for fn in (pm.run_pmpoint_export, pm.run_pmpoint_export_polygon):
        try:
            fn("s3://b/x", "region.geojson", "out.tsv", 18, pmpoint_bin=missing)
        except SystemExit as e:
            assert pm.PMPOINT_ENV_VAR in str(e) and "--pmpoint-bin" in str(e), e
        else:
            raise AssertionError(f"{fn.__name__}: missing binary did not exit")
    try:
        dm.run_export_hex("s3://b/x", "t18-f48", "out.tsv", 18, pmpoint_bin=missing)
    except SystemExit as e:
        assert pm.PMPOINT_ENV_VAR in str(e), e
    else:
        raise AssertionError("domains.run_export_hex: missing binary did not exit")
    # a path that exists but cannot run (a directory) raises PermissionError, not FileNotFoundError
    try:
        pm.run_pmpoint_export("s3://b/x", "region.geojson", "out.tsv", 18, pmpoint_bin=tmpdir)
    except SystemExit as e:
        assert "not executable" in str(e), e
    else:
        raise AssertionError("non-executable binary did not exit")


def check_alias_fallback_and_cache(tmpdir):
    """-alias-ai.tsv 404s, -alias.tsv exists: the fetch falls back, and caches outside the working directory."""
    bindir = os.path.join(tmpdir, "fakebin")
    os.makedirs(bindir)
    # fake curl: fails (22, like a 404 under -f) for -alias-ai.tsv, writes a table for anything else
    _write_script(os.path.join(bindir, "curl"),
                  'url=""; out=""\n'
                  'while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift 2;; -*) shift;; *) url="$1"; shift;; esac; done\n'
                  'case "$url" in *-alias-ai.tsv) exit 22;; esac\n'
                  'printf "index\\talias\\n0\\tNeuron\\n" > "$out"\n')
    work, cache = os.path.join(tmpdir, "cwd"), os.path.join(tmpdir, "cache")
    os.makedirs(work)
    saved = (os.environ.get("PATH"), os.environ.get(pm.CACHE_ENV_VAR), os.getcwd())
    os.environ["PATH"] = bindir + os.pathsep + saved[0]
    os.environ[pm.CACHE_ENV_VAR] = cache
    os.chdir(work)
    try:
        cfg = {"catalog_id": "cat-x", "http_base": "https://example.invalid/base"}
        path = pm.fetch_alias_ai(cfg, "t18-f48")
        assert path == os.path.join(cache, "aliases", "cat-x", "t18-f48-alias.tsv"), path
        assert pm.load_alias_map(path) == {0: "Neuron"}
        assert os.listdir(work) == [], os.listdir(work)          # nothing written under the cwd
        assert not [f for f in os.listdir(os.path.dirname(path)) if f.endswith(".part")]
        assert pm.fetch_alias_ai(cfg, "t18-f48") == path         # second call reuses the cache
        # the CLI's former alias directory, data/<dataset>, is still searched first
        os.makedirs(os.path.join("data", "mycat"))
        with open(os.path.join("data", "mycat", "t18-f96-alias.tsv"), "w") as f:
            f.write("index\talias\n0\tLegacy\n")
        legacy = pm.fetch_alias_ai(cfg, "t18-f96", extra_dirs=[os.path.join("data", "mycat")])
        assert pm.load_alias_map(legacy) == {0: "Legacy"}, legacy
    finally:
        os.chdir(saved[2])
        os.environ["PATH"] = saved[0]
        if saved[1] is None:
            os.environ.pop(pm.CACHE_ENV_VAR, None)
        else:
            os.environ[pm.CACHE_ENV_VAR] = saved[1]


def check_run_uses_built_argv(tmpdir):
    """The run wrapper must execute exactly what the builder constructs."""
    record = os.path.join(tmpdir, "argv_record.txt")
    ok_bin = os.path.join(tmpdir, "record_pmpoint")
    _write_script(
        ok_bin,
        f"printf '%s\\n' \"$@\" > {shlex.quote(record)}\n"
        "echo 'Finished writing 42 total rows' >&2\n"
        "exit 0\n",
    )
    out = pm.run_pmpoint_export(
        "s3://bucket/base", "/tmp/r.geojson", "/tmp/o.tsv", 12, pmpoint_bin=ok_bin,
    )
    assert out == "/tmp/o.tsv", f"run_pmpoint_export return: {out}"
    with open(record) as f:
        recorded = f.read().splitlines()
    expected = pm.build_export_argv(
        "s3://bucket/base", "/tmp/r.geojson", "/tmp/o.tsv", 12, pmpoint_bin=ok_bin,
    )[1:]
    assert recorded == expected, f"recorded {recorded} != expected {expected}"


def check_roi_topology_guard(tmpdir):
    # 2026-08-10 review fix: multi-part / holed geometries must raise, not
    # silently truncate to the first exterior ring (source behavior).
    import json
    def _write(name, geom):
        path = os.path.join(tmpdir, name)
        with open(path, "w") as f:
            json.dump({"type": "FeatureCollection", "features": [
                {"type": "Feature", "properties": {"title": "T1"}, "geometry": geom},
            ]}, f)
        return path

    ring = [[0, 0], [4, 0], [4, 4], [0, 4], [0, 0]]
    hole = [[1, 1], [2, 1], [2, 2], [1, 2], [1, 1]]

    ok = pm.load_roi_geojson(_write("ok.geojson",
        {"type": "MultiPolygon", "coordinates": [[ring]]}))
    assert len(ok) == 1 and ok[0]["coords"] == ring

    for name, geom in [
        ("multi.geojson", {"type": "MultiPolygon", "coordinates": [[ring], [hole]]}),
        ("holed.geojson", {"type": "Polygon", "coordinates": [ring, hole]}),
    ]:
        try:
            pm.load_roi_geojson(_write(name, geom))
        except ValueError:
            pass
        else:
            raise AssertionError(f"{name}: unsupported topology must raise ValueError")


def check_untitled_and_duplicate_titles(tmpdir):
    # the untitled fallback must live OUTSIDE CartoScope's own ROI<n>
    # auto-namespace, and duplicate titles must be warned about — title-keyed
    # consumers (conditional.py counts) merge same-named ROIs into one bucket
    import json
    import io
    import contextlib
    ring = [[0, 0], [4, 0], [4, 4], [0, 4], [0, 0]]
    geom = {"type": "Polygon", "coordinates": [ring]}
    path = os.path.join(tmpdir, "titles.geojson")
    with open(path, "w") as f:
        json.dump({"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {}, "geometry": geom},
            {"type": "Feature", "properties": {"title": "kept"}, "geometry": geom},
            {"type": "Feature", "properties": {"title": "twin"}, "geometry": geom},
            {"type": "Feature", "properties": {"title": "twin"}, "geometry": geom},
        ]}, f)
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        rois = pm.load_roi_geojson(path)
    titles = [r["title"] for r in rois]
    assert titles == ["ROI_untitled_0", "kept", "twin", "twin"], titles
    assert "duplicate ROI title" in err.getvalue(), err.getvalue()


def main():
    saved_env = os.environ.pop(pm.PMPOINT_ENV_VAR, None)
    tmpdir = tempfile.mkdtemp(prefix="cartoagent_lite_pmpoint_test_")
    try:
        check_export_argv()
        print("  ok: export_argv_exact")
        check_export_polygon_argv()
        print("  ok: export_polygon_argv_exact")
        check_bin_resolution_precedence()
        print("  ok: bin_resolution_precedence")
        check_nonzero_exit_propagation(tmpdir)
        print("  ok: nonzero_exit_propagation")
        check_run_uses_built_argv(tmpdir)
        print("  ok: run_uses_built_argv")
        check_missing_binary_names_the_fix(tmpdir)
        print("  ok: missing_binary_names_the_fix")
        check_alias_fallback_and_cache(tmpdir)
        print("  ok: alias_fallback_and_cache")
        check_roi_topology_guard(tmpdir)
        print("  ok: roi_topology_guard")
        check_untitled_and_duplicate_titles(tmpdir)
        print("  ok: untitled_fallback_and_duplicate_title_warning")
    finally:
        if saved_env is not None:
            os.environ[pm.PMPOINT_ENV_VAR] = saved_env
        shutil.rmtree(tmpdir, ignore_errors=True)
    print("PASS tests/test_pmpoint_argv.py (9 checks)")


if __name__ == "__main__":
    main()
