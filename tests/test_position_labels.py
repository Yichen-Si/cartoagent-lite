#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (clusters of squares and cells placed by position, for
#   molecules with no cell id such as Visium HD records). Transform: author; the first cases of check_squares and
#   check_polygons are those of cartoagent's tests/test_molecules.py (test_squares_and_polygons). Offline: made-up
#   squares written as a PMTiles file (tests/pmtiles_toy.py), the toy region Catalog and a stand-in for punkst.
"""cartoagent_lite.position_labels and its use by composition and crosstab: the point-in-square test on a grid of
buckets (against a test of every square), the point-in-polygon test (against matplotlib's), one look-up per
position, the layer <square model>-cell on molecules with no cell id (composition: the shares; crosstab: the
molecules in a square without a cluster), and the stop for a cell model with no outlines.

Run: python3 tests/test_position_labels.py   (needs numpy, pandas and matplotlib)
"""

import contextlib
import io
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import pmtiles_toy as ptoy  # noqa: E402
import regions_toy as toy  # noqa: E402
from cartoagent_lite import composition as C  # noqa: E402
from cartoagent_lite import crosstab as X  # noqa: E402
from cartoagent_lite import pmtiles_read as T  # noqa: E402
from cartoagent_lite import position_labels as PL  # noqa: E402

TMP = tempfile.mkdtemp(prefix="position-labels-test-")
ADDR = "s3://example-bucket/toy-squares/catalog.yaml"
SIDE = 10.0          # µm side of the toy squares
Z = 18


def check_squares():
    sq = [[[x - 1, y - 1], [x + 1, y - 1], [x + 1, y + 1], [x - 1, y + 1]] for x, y in ((1, 1), (3, 1))]
    assert PL.square_half_side(sq) == 1.0
    k, idx = PL.assign_squares([0.5, 2.5, 3.0, 9.0], [0.5, 1.0, 2.0, 9.0], [1, 3], [1, 1], [7, 8], 1.0)
    assert k.tolist() == [7, 8, 8, -1] and idx.tolist() == [0, 1, 1, -1], (k, idx)
    # a slightly turned lattice of 8 µm squares with gaps: the buckets give what a test of every square gives
    rng = np.random.default_rng(3)
    t = np.deg2rad(0.4)
    gi, gj = np.meshgrid(np.arange(30), np.arange(25))
    cx = 8.02 * (gi * np.cos(t) - gj * np.sin(t)).ravel() + 100
    cy = 8.02 * (gi * np.sin(t) + gj * np.cos(t)).ravel() - 50
    keep = rng.random(len(cx)) > 0.1
    cx, cy = cx[keep], cy[keep]
    ck = rng.integers(0, 9, len(cx))
    px, py = rng.uniform(80, 360, 4000), rng.uniform(-70, 170, 4000)
    k, idx = PL.assign_squares(px, py, cx, cy, ck, 4.0)
    d = np.maximum(np.abs(px[:, None] - cx[None, :]), np.abs(py[:, None] - cy[None, :]))
    near = d.argmin(axis=1)
    want = np.where(d.min(axis=1) <= 4.0 + PL.SQUARE_TOL, near, -1)
    assert (idx == want).all() and (k[idx >= 0] == ck[idx[idx >= 0]]).all()
    assert (idx < 0).any() and (idx >= 0).any()
    try:
        PL.assign_squares([1.0], [1.0], [1.0], [1.0], [0], float("nan"))
    except PL.PositionError as e:
        assert str(e).endswith(".") and "\n" not in str(e)
    else:
        raise AssertionError("squares with no size must stop")


def check_polygons():
    rings = [[[0, 0], [2, 0], [2, 2], [0, 2]], [[1, 1], [3, 1], [3, 3], [1, 3]]]
    k, idx, conflict = PL.assign_polygons([0.5, 1.5, 2.5, 5], [0.5, 1.5, 2.5, 5], rings, [4, 5])
    assert k.tolist() == [4, 4, 5, -1] and conflict == 1, (k, conflict)     # (1.5, 1.5) is in both: first kept
    from matplotlib.path import Path as MplPath
    rng = np.random.default_rng(5)
    px, py = rng.uniform(0, 100, 3000), rng.uniform(0, 100, 3000)
    rings, labels = [], []
    for c in range(12):                         # star-shaped cells with staircase-free outlines
        ox, oy = rng.uniform(10, 90, 2)
        a = np.sort(rng.uniform(0, 2 * np.pi, 9))
        r = rng.uniform(3, 9, 9)
        rings.append(np.c_[ox + r * np.cos(a), oy + r * np.sin(a)])
        labels.append(c % 4)
    k, idx, _ = PL.assign_polygons(px, py, rings, labels)
    want = np.full(len(px), -1)
    for g in range(len(rings) - 1, -1, -1):     # the first one listed wins
        want[MplPath(rings[g]).contains_points(np.c_[px, py])] = g
    assert (idx == want).all()
    assert PL.assign_polygons([], [], rings, labels)[0].size == 0


def check_positions():
    polys = {"family": "square", "rings": [np.array([[0, 0], [2, 0], [2, 2], [0, 2], [0, 0]], float),
                                           np.array([[2, 0], [4, 0], [4, 2], [2, 2], [2, 0]], float)],
             "x": np.array([1.0, 3.0]), "y": np.array([1.0, 1.0]), "K": np.array([6, -1]), "ids": ["a", "b"]}
    df = pd.DataFrame({"x": [1.0, 1.0, 3.0, 9.0], "y": [1.0, 1.0, 1.0, 9.0], "count": [1, 2, 1, 1]})
    idx, st = PL.attach(df, "sq-cell", polys)
    assert df["sq-cell_K1"].tolist() == [6, 6, -1, -1] and df["sq-cell_P1"].tolist() == [1, 1, 0, 0]
    assert idx.tolist() == [0, 0, 1, -1]
    assert st["n_positions"] == 3 and st["positions_inside"] == 2 and st["in_cell"] == 3 and st["labeled"] == 2
    assert st["unlabeled_polygon_molecules"] == 1 and st["labeled_count_frac"] == 0.6 and st["n_polygons"] == 2
    assert st["how"].startswith("point in square") and st["layer"] == "sq-cell"


# ---------------------------------------------------------------- a toy Dataset with square bins and no cell ids

def square_tiles(n_x=30, n_y=20):
    """Vector tiles of SIDE µm squares over x 0..n_x*SIDE, y 0..n_y*SIDE: each square whole in every tile it
    touches, its cluster (i + j) % 3, none (NA) in the first column. Returns ({tile: bytes}, {(i, j): K})."""
    feats, labels = {}, {}
    for i in range(n_x):
        for j in range(n_y):
            x0, y0 = i * SIDE, j * SIDE
            labels[(i, j)] = -1 if i == 0 else (i + j) % 3
            a, b, c, d = T.tile_range(Z, (x0, y0, x0 + SIDE, y0 + SIDE))
            for tx, ty in ((u, v) for u in range(a, c + 1) for v in range(b, d + 1)):
                ox, oy, size = T.tile_origin(Z, tx, ty)
                step = size / 4096
                ring = [(round((x - ox) / step), round((oy - y) / step))
                        for x, y in ((x0, y0), (x0 + SIDE, y0), (x0 + SIDE, y0 + SIDE), (x0, y0 + SIDE))]
                attrs = {"barcode": f"s_{i}_{j}", "topK": "NA" if i == 0 else str(labels[(i, j)])}
                feats.setdefault((Z, tx, ty), []).append({"rings": [ring], "attrs": attrs})
    tiles = {k: ptoy.vector_tile([{"name": "squares", "features": v}]) for k, v in feats.items()}
    return tiles, labels


def toy_dataset():
    folder = os.path.join(TMP, "toy-squares")
    shutil.copytree(toy.TOY, folder)
    cat = open(os.path.join(folder, "catalog.yaml")).read().replace("id: toy-regions", "id: toy-squares", 1)
    extra = ("  - id: toyS\n    name: toyS\n    square_id: toyS\n    rgb: toyR-rgb.tsv\n"
             "    pmtiles:\n      boundaries: toyS.pmtiles\n"
             "  - id: toyC\n    name: toyC\n    model_id: toyC\n    cells_id: toyC\n    rgb: toyR-rgb.tsv\n"
             "    pmtiles:\n      cells: toyC-cells.pmtiles\n")
    with open(os.path.join(folder, "catalog.yaml"), "w") as fh:
        fh.write(cat.replace("  basemap:", extra + "  basemap:", 1))
    tiles, labels = square_tiles()
    ptoy.write_archive(os.path.join(folder, "toyS.pmtiles"), tiles, metadata={"vector_layers": [
        {"id": "squares", "fields": {"barcode": "String", "topK": "String"}}]})
    mol = os.path.join(TMP, "molecules.tsv")      # the toy molecules without their cell_id column
    hdr = [h for h in toy.HEADER if h != "cell_id"]
    drop = toy.HEADER.index("cell_id")
    with open(mol, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in toy.molecules():
            fh.write("\t".join(v for i, v in enumerate(r) if i != drop) + "\n")
    return folder, mol, labels


def run(main, argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main(argv)
    return code, out.getvalue(), err.getvalue()


def check_scripts():
    folder, mol, labels = toy_dataset()
    punkst = toy.stand_in(TMP)
    os.environ["FAKE_PUNKST_SOURCE"] = mol
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    common = ["--dataset", ADDR, "--catalog-dir", folder, "--box", "b=0,0,300,200", "--out-dir", out_dir,
              "--work", work, "--punkst", punkst, "--no-plot"]
    code, out, err = run(C.main, ["--models", "toyR,toyS-cell"] + common)
    assert code == 0, err
    assert "toyS-cell [b]: point in square" in out, out
    # what the squares should give: each molecule the cluster of the square that holds it
    m = pd.read_csv(mol, sep="\t")
    m = m[(m["#x"] >= 0) & (m["#x"] <= 300) & (m["y"] >= 0) & (m["y"] <= 200)]
    ij = zip((m["#x"] // SIDE).clip(0, 29).astype(int), (m["y"] // SIDE).clip(0, 19).astype(int))
    k = np.array([labels[t] for t in ij])
    want = pd.Series(m["count"].to_numpy()[k >= 0]).groupby(k[k >= 0]).sum()
    comp = pd.read_csv(os.path.join(out_dir, "toyR_toyS-cell.composition.tsv"), sep="\t")
    got = comp[comp["layer"] == "toyS-cell"].set_index("K")["mass"]
    # squares are stored in whole tile units (0.04 µm): a molecule on a square's side may go either way
    fx, fy = m["#x"].to_numpy() % SIDE, m["y"].to_numpy() % SIDE
    side = (np.minimum(fx, SIDE - fx) < 0.05) | (np.minimum(fy, SIDE - fy) < 0.05)
    slack = m["count"].to_numpy()[side].sum()
    assert 0 < slack < 0.05 * m["count"].sum(), slack
    assert all(abs(got[kk] - v) <= slack for kk, v in want.items()), (got, want, slack)
    assert abs(got.sum() - want.sum()) <= slack
    cov = float(comp[comp["layer"] == "toyS-cell"]["coverage"].iloc[0])
    assert abs(cov - m["count"].to_numpy()[k >= 0].sum() / m["count"].sum()) <= slack / m["count"].sum() + 1e-4, cov
    settings = open(os.path.join(out_dir, "toyR_toyS-cell.composition.settings.txt")).read()
    assert "clusters placed by position, point in square" in settings and "toyS.pmtiles" in settings, settings
    # crosstab: the molecules of the first column lie in a square without a cluster
    code, out, err = run(X.main, ["--a", "toyS-cell", "--b", "toyR"] + common)
    assert code == 0, err
    summ = pd.read_csv(os.path.join(out_dir, "toyS-cell_x_toyR.crosstab.summary.tsv"), sep="\t")
    share = m["count"].to_numpy()[k < 0].sum() / m["count"].sum()
    assert abs(summ["cell_without_cluster"].iloc[0] - share) <= slack / m["count"].sum(), summ
    assert summ["no_cell"].iloc[0] == 0, summ
    # a cell model with no outlines cannot reach molecules that carry no cell id
    code, out, err = run(C.main, ["--models", "toyC-cell"] + common)
    assert code == 2 and "carry no cell id" in err and "toyC" in err and err.count("\n") == 1, err


CHECKS = [check_squares, check_polygons, check_positions, check_scripts]


def main():
    try:
        for check in CHECKS:
            check()
            print(f"  ok: {check.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_position_labels.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
