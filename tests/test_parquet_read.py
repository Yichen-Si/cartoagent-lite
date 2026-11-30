#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (dataset search). Transform: author. Standard library only;
#   offline. The fixtures were written once with pyarrow (tests/fixtures/cartostore/make_fixture.py).
"""The small Parquet reader: with the standard library alone it reads the made-up index files (written like the real
CartoStore ones: Snappy, dictionary encoding, version 1 pages) to exactly what pyarrow read from them; it reads two
other forms (version 2 pages with gzip; no dictionary, no compression); and a form it does not know (ZSTD) or a
damaged file gives one sentence, never a traceback. pyarrow is not used here even when it is installed.

Run: python3 tests/test_parquet_read.py
"""

import json
import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

from cartoagent_lite import parquet_read as P  # noqa: E402

FIX = os.path.join(TESTS_DIR, "fixtures", "cartostore")


def data(*parts):
    with open(os.path.join(FIX, *parts), "rb") as f:
        return f.read()


def expected(folder):
    with open(os.path.join(FIX, folder, "expected_rows.json"), encoding="utf-8") as f:
        return json.load(f)


def same(a, b):
    """Equal in value and in kind (1 is not 1.0, None is not '')."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return list(a) == list(b) and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    return a == b


def raises(fn, kind):
    try:
        fn()
    except kind as e:
        assert type(e) is kind, type(e)
        return str(e)
    raise AssertionError(f"no {kind.__name__}")


def check_index_files():
    exp = expected("index")
    for name, n_rows, n_cols in (("datasets.parquet", 7, 24), ("collections.parquet", 5, 17)):
        cols, rows = P.read_rows(data("index", name), name, engine="builtin")
        assert cols == exp[name]["columns"] and len(cols) == n_cols, cols
        assert len(rows) == n_rows and all(list(r) == cols for r in rows)
        assert same(rows, exp[name]["rows"]), name
    cols, rows = P.read_rows(data("index", "datasets.parquet"), engine="builtin")
    by_id = {r["id"]: r for r in rows}
    assert by_id["toy-single"]["description"] is None                       # a missing text
    assert by_id["toy-single"]["N"] == {"n_count": 123456.0, "n_genes": 6}  # a struct, a double and an integer
    assert by_id["toy-old"]["N"] is None                                    # a missing struct
    assert by_id["toy-multi-b"]["N"] == {"n_count": 2000.0, "n_genes": None}
    assert by_id["toy-regions"]["size"] is None and by_id["toy-single"]["size"]["xmax"] == "100.00"
    assert by_id["toy-dotplot"]["collections"] == [] and by_id["toy-old"]["collections"] == ["toy-coll-v0", "twin-1"]
    assert "µm" in by_id["toy-single"]["name"] and "–" in by_id["toy-single"]["name"]


def check_other_forms():
    exp = expected("other")
    for name in ("pages_v2.parquet", "plain.parquet"):
        cols, rows = P.read_rows(data("other", name), name, engine="builtin")
        assert cols == exp[name]["columns"] and same(rows, exp[name]["rows"]), name
    assert rows[1] == {"word": None, "flag": False, "n": None, "small": 7, "x": None, "words": [], "pair": None}
    assert rows[2]["words"] is None and rows[2]["pair"] == {"k": None, "n": None} and rows[0]["words"] == ["a", None]
    assert rows[3]["n"] == 2 ** 40 and rows[3]["x"] == 1e300 and rows[3]["flag"] is True


def check_refusal():
    zstd = data("other", "zstd.parquet")
    said = raises(lambda: P.read_rows(zstd, "zstd.parquet", engine="builtin"), P.ParquetUnsupported)
    assert said == "zstd.parquet uses ZSTD compression, which this reader does not know", said
    # with no pyarrow to fall back on, the sentence says what to install
    had = {k: sys.modules.get(k) for k in ("pyarrow", "pyarrow.parquet")}
    sys.modules["pyarrow"] = sys.modules["pyarrow.parquet"] = None   # makes `import pyarrow.parquet` fail
    try:
        said = raises(lambda: P.read_rows(zstd, "zstd.parquet"), P.ParquetUnsupported)
    finally:
        for k, v in had.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v
    assert said == ("zstd.parquet uses ZSTD compression, which this reader does not know: install pyarrow (pip "
                    "install pyarrow) to read it"), said
    assert said.count("\n") == 0 and "Traceback" not in said


def check_damage():
    good = data("index", "datasets.parquet")
    assert raises(lambda: P.read_rows(b"", "x.parquet"), P.ParquetError) == \
        "x.parquet is not a Parquet file (it does not start with PAR1)"
    assert "is not a Parquet file" in raises(lambda: P.read_rows(b"<html>not found</html>" * 4, "x"), P.ParquetError)
    assert raises(lambda: P.read_rows(good[:5000], "x.parquet"), P.ParquetError) == \
        "x.parquet is cut short or damaged (it does not end with PAR1)"
    # every cut and a damaged footer give ParquetError, nothing else
    for cut in range(0, len(good), 97):
        raises(lambda: P.read_rows(good[:cut] + good[-8:], "x", engine="builtin"), P.ParquetError)
    bad = bytearray(good)
    bad[-8:-4] = (10 ** 9).to_bytes(4, "little")
    assert "is cut short or damaged" in raises(lambda: P.read_rows(bytes(bad), "x", engine="builtin"), P.ParquetError)
    for i in range(1, 400, 7):          # bytes of the footer (the list of columns) overwritten
        bad = bytearray(good)
        bad[-8 - i] ^= 0xFF
        try:
            P.read_rows(bytes(bad), "x", engine="builtin")
        except P.ParquetError as e:
            assert "\n" not in str(e)


def check_engine_names():
    assert "engine must be" in raises(lambda: P.read_rows(b"PAR1", engine="fast"), ValueError)


CHECKS = [check_index_files, check_other_forms, check_refusal, check_damage, check_engine_names]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_parquet_read.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
