#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting round-1 review fixes.
#   Transform: author. Needs numpy+matplotlib (the site module imports them);
#   SKIPs cleanly when they are absent. Must run from the repo root
#   (factor_review_site requires data/factor_vetting/arms.json at import).
"""factor_review_site units: the strict/lenient TSV reader contract.
Run: python3 tests/test_factor_review_site.py"""

import os
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(TESTS_DIR)
sys.path.insert(0, os.path.join(REPO, "scripts"))


def test_tsv_strict_and_lenient():
    cwd = os.getcwd()
    os.chdir(REPO)
    try:
        try:
            import factor_review_site as site
        except ImportError as e:
            print(f"SKIP review-site test: {e}")
            return
        with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
            fh.write("a\tb\tc\n1\t2\t3\nshort\trow\n\n")
            path = fh.name
        try:
            # strict: the short row must refuse with path:line
            try:
                site.tsv(path)
                raise AssertionError("strict tsv accepted a short row")
            except SystemExit as e:
                assert ":3:" in str(e), e
            # lenient: padded to the header, blank line skipped
            rows = site.tsv(path, strict=False)
            assert len(rows) == 2 and rows[1] == {"a": "short", "b": "row", "c": ""}, rows
        finally:
            os.unlink(path)
    finally:
        os.chdir(cwd)


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS tests/test_factor_review_site.py (1 check)")
