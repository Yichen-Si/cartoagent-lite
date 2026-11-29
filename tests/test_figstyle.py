#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (the figure style moved from cartoagent). Transform: author.
"""cartoagent_lite.figstyle and cartoagent_lite.tables: label text, gene lists in names, dot sizes, the style and a
plain save; the TSV reader strips a leading '#' and the writer writes 6 significant digits.

Run: python3 tests/test_figstyle.py   (needs numpy, pandas and matplotlib; prints SKIP without them)
"""

import importlib.util
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas", "matplotlib")):
    print("SKIP tests/test_figstyle.py (numpy, pandas or matplotlib not importable)")
    sys.exit(0)

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cartoagent_lite import figstyle as F  # noqa: E402
from cartoagent_lite import tables  # noqa: E402


def check_label_text():
    assert F.label_text(3, "T cell") == "3:T cell" and F.label_text(3, "3") == "3"
    assert F.label_text(3.0, "T", mode="name") == "T" and F.label_text(3, None, mode="K") == "3"
    assert F.label_text(10, "Macrophage", "members:name", members=[10, 37]) == "10, 37 Macrophage"
    assert F.label_text(10, "Macrophage", "name (members)", members="10,37") == "Macrophage (10, 37)"
    assert F.label_text(13, "B cell", "members:name") == "13 B cell"
    assert F.label_text(2, "All other", "members:name", members=[]) == "All other"
    assert F.label_text(1, "T", "members:name", members=[1, 2, 3, 4, 5], max_members=2) == "1, 2, +3 T"
    assert F.label_text(1, "T", "name (members)", members=[1, 2, 3], max_members=0) == "T (+3)"
    assert F.label_text(4, "Podocyte (NPHS1, NPHS2, PODXL)", "K:name", name_genes=2) == "4:Podocyte (NPHS1, NPHS2)"
    assert F.label_text(3, "x (A1, B2)", "K:name") == "3:x (A1, B2)"
    for mode in ("K", "name", "K:name"):
        assert F.label_text(5, "5", mode) == "5", mode
    assert set(F.MEMBER_MODES) <= set(F.LABEL_MODES)


def check_members_and_genes():
    assert F.members_text([10, 37.0, "x"]) == "10, 37, x"
    assert F.members_text("1,2,3", max_members=1) == "1, +2"
    assert F.members_text(None) == ""
    assert F.shorten_genes("Tumour (P2) epithelium (EPCAM, KRT20, CDX2)", 1) == "Tumour (P2) epithelium (EPCAM)"
    assert F.shorten_genes("Mixed (early, late, mid)", 1) == "Mixed (early, late, mid)"
    assert F.shorten_genes("A (CD3E, CD4; FOXP3, IL2RA)", 1) == "A (CD3E; FOXP3)"
    assert F.shorten_genes("A (CD3E, CD4)", None) == "A (CD3E, CD4)"


def check_dot_area():
    f = np.array([0.0, 0.25, 1.0])
    assert np.allclose(F.dot_area_fraction(f, "sqrt"), [0.0, 0.5, 1.0])
    assert np.allclose(F.dot_area_fraction(f, "linear"), f)
    lg = F.dot_area_fraction(f, "log1p", s0=0.01)
    assert lg[0] == 0 and abs(lg[2] - 1) < 1e-12 and 0.5 < lg[1] < 1
    for bad in (lambda: F.dot_area_fraction(f, "cube"), lambda: F.dot_area_fraction(f, "log1p", s0=0)):
        try:
            bad()
            raise AssertionError("accepted")
        except ValueError:
            pass
    assert abs(F.mm(25.4) - 1.0) < 1e-12 and np.allclose(F.mm(25.4, 50.8), (1.0, 2.0))


def check_style_and_save():
    fam = F.style(7)
    assert fam in F.FONTS
    rc = matplotlib.rcParams
    assert rc["figure.dpi"] == 300 and rc["savefig.dpi"] == 300 and rc["font.size"] == 7 and rc["pdf.fonttype"] == 42
    assert F._STYLED[0] == 7
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=F.mm(40, 30))
    ax = fig.add_axes([0.1, 0.1, 0.8, 0.8])
    sc, to_s, vmax = F.dot_matrix(ax, [[1.0, -2.0], [np.nan, 0.5]], [[1.0, 0.5], [0.2, 0.0]], vmax=3, cell_mm=3.0)
    assert len(sc.get_offsets()) == 3 and vmax == 3
    assert abs(float(to_s(1.0)) - (3.0 * 0.95 / 25.4 * 72) ** 2) < 1e-9
    hs = F.size_handles([0.1, 1.0], lambda v: float(to_s(v)))
    assert len(hs) == 2 and hs[1].get_markersize() > hs[0].get_markersize()
    d = tempfile.mkdtemp()
    try:
        paths = F.save_figure(fig, os.path.join(d, "sub", "fig"))
        assert [os.path.basename(p) for p in paths] == ["fig.png", "fig.pdf"]
        with open(paths[0], "rb") as f:
            assert f.read(8) == b"\x89PNG\r\n\x1a\n"
        with open(paths[1], "rb") as f:
            pdf = f.read()
        assert pdf[:5] == b"%PDF-" and b"cartoagent-lite" in pdf
        assert not plt.fignum_exists(fig.number)
        p = os.path.join(d, "t.tsv")
        with open(p, "w") as f:
            f.write("#gene\tx\nA\t1.5\nB\tNA\n")
        t = tables.read_tsv(p)
        assert list(t.columns) == ["gene", "x"] and t.x.isna().iloc[1]
        tables.write_tsv(pd.DataFrame({"v": [1 / 3]}), os.path.join(d, "o", "w.tsv"))
        with open(os.path.join(d, "o", "w.tsv")) as f:
            assert f.read() == "v\n0.333333\n"
    finally:
        shutil.rmtree(d, ignore_errors=True)
    assert F.MISSING_HEX == "#808080"


CHECKS = [check_label_text, check_members_and_genes, check_dot_area, check_style_and_save]


def main():
    for fn in CHECKS:
        fn()
        print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_figstyle.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
