#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite (reproduce-before-write gate).
#   Import date: 2026-08-16. Transform: author. OFFLINE — stdlib only.
"""baseline gate units: absent / reproduced / drift paths; the drift message
names row key, column, old and new cell; header and row-set changes named;
duplicate keys surfaced; accept-drift proceeds; git-tracked baselines are
gated against HEAD when deleted, refused when truncated to empty, and gated
against disk (with a note) when dirty. Each abort case is confirmed to be
REACHABLE (the same rows pass when the committed file matches).
Run: python3 tests/test_baseline.py"""

import os
import shutil
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

from cartoagent_lite.baseline import gate_tsv  # noqa: E402

HDR = ["factor", "alias", "xk_min"]
ROWS = [[0, "Hep", "0.91"], [1, "", "0.10"]]
MATCH = "factor\talias\txk_min\n0\tHep\t0.91\n1\t\t0.10\n"


def _committed(text):
    fh = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
    fh.write(text)
    fh.close()
    return fh.name


def _git_repo_with(text, name="baseline.tsv"):
    """Tempdir git repo with `name` committed at HEAD holding `text`."""
    d = tempfile.mkdtemp(prefix="gate_git_")
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write(text)

    def g(*args):
        subprocess.run(["git", "-C", d, *args], check=True, capture_output=True)
    g("init", "-q")
    g("add", name)
    g("-c", "user.email=t@t", "-c", "user.name=t", "commit", "-qm", "baseline")
    return d, p


def _drift(path, header, rows, accept=None):
    """Run the gate expecting SystemExit; return its message."""
    try:
        gate_tsv(path, header, rows, accept=accept)
    except SystemExit as e:
        return str(e)
    raise AssertionError("gate did not abort")


def test_absent_is_free_to_write():
    # fresh dir, not a shared fixed name: a leftover file in the shared
    # tempdir made this fail stickily (review finding)
    d = tempfile.mkdtemp(prefix="gate_absent_")
    try:
        assert gate_tsv(os.path.join(d, "no_such_baseline.tsv"),
                        HDR, ROWS) == "absent"
    finally:
        shutil.rmtree(d, ignore_errors=True)


def test_deleted_tracked_file_gates_against_head():
    # codex review PR#10: the working tree is not the baseline — deleting a
    # tracked file must gate against HEAD, never return "absent"
    d, p = _git_repo_with("factor\talias\txk_min\n0\tHep\t0.91\n1\t\t0.55\n")
    try:
        os.unlink(p)
        msg = _drift(p, HDR, ROWS)
        assert "'0.55'" in msg and "'0.10'" in msg, msg
    finally:
        shutil.rmtree(d, ignore_errors=True)


def test_deleted_tracked_file_reproduced_from_head():
    d, p = _git_repo_with(MATCH)
    try:
        os.unlink(p)
        assert gate_tsv(p, HDR, ROWS) == "reproduced"
    finally:
        shutil.rmtree(d, ignore_errors=True)


def test_empty_tracked_file_refused_as_interrupted_write():
    # a 0-byte tracked baseline is a truncation wound (interrupted write),
    # not a baseline — refuse with the restore command, do not IndexError
    d, p = _git_repo_with(MATCH)
    try:
        open(p, "w").close()
        msg = _drift(p, HDR, ROWS)
        assert "EMPTY" in msg and "git restore" in msg, msg
    finally:
        shutil.rmtree(d, ignore_errors=True)


def test_dirty_tracked_file_gates_against_disk():
    # HEAD holds an older version, disk holds an uncommitted accepted rebuild:
    # the gate compares against DISK (the last accepted state), with a note —
    # forcing HEAD here would demand a fake re-accept on every rerun-before-commit
    d, p = _git_repo_with("factor\talias\txk_min\n0\tHep\t0.91\n1\t\t0.55\n")
    try:
        with open(p, "w") as fh:
            fh.write(MATCH)
        assert gate_tsv(p, HDR, ROWS) == "reproduced"
    finally:
        shutil.rmtree(d, ignore_errors=True)


def test_empty_untracked_file_is_absent():
    d = tempfile.mkdtemp(prefix="gate_untracked_")
    try:
        p = os.path.join(d, "fresh.tsv")
        open(p, "w").close()
        assert gate_tsv(p, HDR, ROWS) == "absent"
    finally:
        shutil.rmtree(d, ignore_errors=True)


def test_reproduced():
    p = _committed("factor\talias\txk_min\n0\tHep\t0.91\n1\t\t0.10\n")
    try:
        assert gate_tsv(p, HDR, ROWS) == "reproduced"
    finally:
        os.unlink(p)


def test_cell_drift_aborts_named():
    p = _committed("factor\talias\txk_min\n0\tHep\t0.91\n1\t\t0.55\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "'1'" in msg and "xk_min" in msg, msg
        assert "'0.55'" in msg and "'0.10'" in msg, msg
        assert "--accept-drift" in msg, msg
    finally:
        os.unlink(p)


def test_formatting_change_is_drift():
    # same value, different string — consumers read the strings
    p = _committed("factor\talias\txk_min\n0\tHep\t0.910\n1\t\t0.10\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "'0.910'" in msg and "'0.91'" in msg, msg
    finally:
        os.unlink(p)


def test_accept_drift_proceeds():
    p = _committed("factor\talias\txk_min\n0\tHep\t0.91\n1\t\t0.55\n")
    try:
        assert gate_tsv(p, HDR, ROWS, accept="rebuild") == "drift-accepted"
    finally:
        os.unlink(p)


def test_header_change_named():
    p = _committed("factor\talias\trecovery\n0\tHep\t0.91\n1\t\t0.10\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "recovery" in msg and "xk_min" in msg, msg
    finally:
        os.unlink(p)


def test_row_added_and_removed_named():
    p = _committed("factor\talias\txk_min\n0\tHep\t0.91\n2\tMus\t0.80\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "row '2' removed" in msg and "row '1' added" in msg, msg
    finally:
        os.unlink(p)


def test_duplicate_key_surfaced():
    p = _committed("factor\talias\txk_min\n0\tHep\t0.91\n0\tHep\t0.91\n"
                   "1\t\t0.10\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "duplicate key '0'" in msg, msg
    finally:
        os.unlink(p)


def test_row_reorder_never_zero_differences():
    # review round: the keyed diff drops row order, so a reorder used to
    # abort (or accept) reporting "0 differences" and naming nothing
    p = _committed("factor\talias\txk_min\n1\t\t0.10\n0\tHep\t0.91\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "0 differences" not in msg, msg
        assert "row order or line count changed" in msg, msg
    finally:
        os.unlink(p)


def test_extra_trailing_cell_named():
    # review round: dict(zip(header, cells)) silently dropped a cell beyond
    # the header width
    p = _committed("factor\talias\txk_min\n0\tHep\t0.91\tSTOWAWAY\n"
                   "1\t\t0.10\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "4 cells under a 3-column header" in msg, msg
    finally:
        os.unlink(p)


def test_trailing_blank_lines_are_drift():
    # review round: rstrip("\n") ate every trailing newline, so extra blank
    # lines passed as "reproduced" and were silently rewritten
    p = _committed("factor\talias\txk_min\n0\tHep\t0.91\n1\t\t0.10\n\n\n")
    try:
        msg = _drift(p, HDR, ROWS)
        assert "1 cells under a 3-column header" in msg, msg
    finally:
        os.unlink(p)


def test_embedded_tab_or_newline_refused():
    # a cell no TSV writer can round-trip is a producer bug, not drift
    for bad in ["0.9\t1", "0.9\n1"]:
        try:
            gate_tsv("unused.tsv", HDR, [[0, "Hep", bad]])
        except SystemExit as e:
            assert "tab or newline" in str(e), e
        else:
            raise AssertionError(f"cell {bad!r} was not refused")


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS test_baseline")
