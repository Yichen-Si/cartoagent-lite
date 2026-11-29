#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite (prose_sweep port). Import date:
#   2026-08-16. Transform: author. OFFLINE — stdlib only.
"""prose_sweep gate: the embedded self-test (19 controls) must pass, a file
with zero countable sentences must be REFUSED (the anti-unearned-tick rule),
and the verbatim-zone exemption must hold through the public sweep().
Run: python3 tests/test_prose_sweep.py"""

import os
import subprocess
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(TESTS_DIR)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import prose_sweep as ps  # noqa: E402

SCRIPT = os.path.join(REPO, "scripts", "prose_sweep.py")


def test_self_test_passes():
    r = subprocess.run([sys.executable, SCRIPT, "--self-test"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "PASS prose_sweep self-test" in r.stdout, r.stdout


def test_zero_sentences_refused():
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False,
                                     encoding="utf-8") as fh:
        fh.write("| factor | verdict |\n|---|---|\n| 3 | NOISE |\n")
        tmp = fh.name
    try:
        r = subprocess.run([sys.executable, SCRIPT, tmp],
                           capture_output=True, text=True)
    finally:
        os.unlink(tmp)
    assert r.returncode != 0, "a table-only file must not be attested"
    assert "nothing is attested" in (r.stdout + r.stderr), r.stdout + r.stderr


def test_verbatim_zone_via_public_sweep():
    text = ("> It is unstable, said the verifier, in exactly these words.\n\n"
            "It is unstable according to this page's own prose as well.\n")
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False,
                                     encoding="utf-8") as fh:
        fh.write(text)
        tmp = fh.name
    try:
        r = ps.sweep(tmp)
    finally:
        os.unlink(tmp)
    assert len(r["sents"]) == 1, r["sents"]     # the quote was not counted
    assert len(r["bare"]) == 1, r["bare"]       # the repo's own prose was


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS test_prose_sweep")
