#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (the Python reader for machines without a working punkst).
#   Transform: author. See PROVENANCE.tsv.
"""cartoagent_lite.molecules: when the molecules are read with punkst and when with Python, the one line that says
why, the stops, and the Python reading itself through composition.molecule_table and region_counts.region_tables
(the same counts as counting the toy molecules directly). No network and no punkst: a shell script stands in for
punkst, and the molecule file is a toy PMTiles archive written here.

Run: python3 tests/test_molecules.py   (needs numpy and pandas)
"""

import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402

import pmtiles_toy as ptoy  # noqa: E402
import regions_toy as toy  # noqa: E402
from cartoagent_lite import composition as C  # noqa: E402
from cartoagent_lite import molecules as M  # noqa: E402
from cartoagent_lite import pmtiles_read as T  # noqa: E402
from cartoagent_lite import punkst_run as pr  # noqa: E402
from cartoagent_lite import region_counts as rc  # noqa: E402

TMP = tempfile.mkdtemp(prefix="cartoagent_lite_molecules_test_")
Z = 18
BOX = (50.0, 60.0, 170.0, 160.0)                                   # a region given as a box
RING = [[230.0, 150.0], [330.0, 160.0], [300.0, 250.0], [240.0, 230.0], [230.0, 150.0]]   # and one as an ROI


def executable(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    os.chmod(path, 0o755)
    return path


def good_punkst(folder):
    """A stand-in that answers --help and the version check as punkst v0.1.5 does."""
    return executable(os.path.join(folder, "punkst"),
                      '#!/bin/sh\ncase "$*" in *--help*) echo "Options: --in --out"; exit 0;; esac\n'
                      'out=""\nwhile [ $# -gt 0 ]; do if [ "$1" = "--out" ]; then out="$2"; fi; shift; done\n'
                      'printf "#x\\ty\\tgene\\tcount\\tprobe_K1\\tprobe_P1\\n1\\t1\\tA\\t1\\t3\\t0.5\\n" > "$out.tsv"\n')


def check_reader():
    """punkst when one works; Python, with one line, when none can be had or the one found cannot be used; a
    wrong path given is a stop; inside cartoagent there is no Python reading."""
    said = []
    binary = good_punkst(os.path.join(TMP, "good"))
    assert M.reader(os.path.join(TMP, "w0"), binary, note=said.append) == binary and not said, said

    keep = (pr.find, pr.ensure, pr.ALLOW_DOWNLOAD)
    try:
        # none found, and the release has no build for this machine
        pr.find = lambda *a, **k: None

        def no_build(*a, **k):
            raise pr.PunkstError(pr.no_build_sentence(key=("windows", "arm64")))
        pr.ensure = no_build
        assert M.reader(os.path.join(TMP, "w1"), note=said.append) is None
        assert len(said) == 1 and said[0].startswith("Reading the molecules with Python, which is slower than "
                                                     "punkst: no punkst was found, and the punkst release"), said
        assert "has no build for Windows arm64" in said[0] and said[0].endswith("."), said
        # none found, and the download fails
        del said[:]

        def no_network(*a, **k):
            raise pr.PunkstError(pr.download_sentence("timed out"))
        pr.ensure = no_network
        assert M.reader(os.path.join(TMP, "w1"), note=said.append) is None
        assert len(said) == 1 and "did not answer (timed out)" in said[0], said
        # inside cartoagent: the stop cartoagent has, no Python reading
        pr.ALLOW_DOWNLOAD = False
        pr.ensure = keep[1]
        try:
            M.reader(os.path.join(TMP, "w1"), note=said.append)
        except pr.PunkstError as e:
            assert "cartoagent does not download punkst" in str(e), e
        else:
            raise AssertionError("no stop inside cartoagent")
    finally:
        pr.find, pr.ensure, pr.ALLOW_DOWNLOAD = keep

    # the one found does not run: Python, and the line says which program
    del said[:]
    broken = executable(os.path.join(TMP, "broken", "punkst"), "#!/bin/sh\nexit 1\n")
    assert M.reader(os.path.join(TMP, "w2"), broken, note=said.append) is None
    assert len(said) == 1 and broken in said[0] and "with Python" in said[0], said
    # a path given that is no program is a stop
    try:
        M.reader(os.path.join(TMP, "w3"), os.path.join(TMP, "no-such-punkst"), note=said.append)
    except pr.PunkstError as e:
        assert "not an executable file" in str(e), e
    else:
        raise AssertionError("a wrong --punkst did not stop")


def toy_archive(folder):
    """A genes_all.pmtiles of the toy molecules (tests/regions_toy.py), without those within 0.2 µm of the outline
    of BOX or RING, and the molecules as arrays (x, y as stored, gene, top label or -1)."""
    size = T.tile_origin(Z, 0, 0)[2]
    step = size / 4096
    tiles, kept = {}, []
    ring = np.array(RING)
    for row in toy.molecules(seed=11)[::4]:
        x, y, gene, k = float(row[0]), float(row[1]), row[2], row[5]
        tx, ty = int((x + T.R) // size), int((T.R - y) // size)
        ox, oy, _ = T.tile_origin(Z, tx, ty)
        u, v = int(round((x - ox) / step)), int(round((oy - y) / step))
        if not (0 <= u < 4096 and 0 <= v < 4096):
            continue
        x, y = ox + u * step, oy - v * step
        near = min(abs(x - BOX[0]), abs(x - BOX[2]), abs(y - BOX[1]), abs(y - BOX[3])) < 0.2
        for (x0, y0), (x1, y1) in zip(ring[:-1], ring[1:]):
            t = max(0.0, min(1.0, ((x - x0) * (x1 - x0) + (y - y0) * (y1 - y0)) / ((x1 - x0) ** 2 + (y1 - y0) ** 2)))
            near = near or ((x - x0 - t * (x1 - x0)) ** 2 + (y - y0 - t * (y1 - y0)) ** 2) ** 0.5 < 0.2
        if near:
            continue
        attrs = {"gene": gene, "count": 1, "cell_id": row[4]}
        if k != "":
            for i in (1, 2, 3):
                attrs[f"{toy.DECODE}_K{i}"] = int(row[4 + i])
                attrs[f"{toy.DECODE}_P{i}"] = ("float", float(row[7 + i]))
        tiles.setdefault((Z, tx, ty), []).append({"type": 1, "close": False, "rings": [[(u, v)]], "attrs": attrs})
        kept.append((x, y, gene, int(k) if k != "" else -1))
    fields = {"gene": "String", "count": "Number", "cell_id": "String"}
    fields.update({f"{toy.DECODE}_{c}{i}": "Number" for c in "KP" for i in (1, 2, 3)})
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "genes_all.pmtiles")
    ptoy.write_archive(path, {k: ptoy.vector_tile([{"name": "mol", "features": f}]) for k, f in tiles.items()},
                       metadata={"vector_layers": [{"id": "mol", "fields": fields}]})
    return path, kept


def in_ring(x, y, ring):
    inside = False
    for (x0, y0), (x1, y1) in zip(ring[:-1], ring[1:]):
        if (y0 > y) != (y1 > y) and x < (x1 - x0) * (y - y0) / (y1 - y0) + x0:
            inside = not inside
    return inside


def check_python_reading():
    """With no punkst (binary None) the scripts' own readers give the counts of the toy molecules: a box and an ROI
    through composition.molecule_table, the ROI through region_counts.region_tables, and export's table."""
    path, kept = toy_archive(os.path.join(TMP, "data"))
    catalog, _ = C._open(toy.ADDR, toy.TOY)
    catalog.link = lambda ref: path
    roi = os.path.join(TMP, "roi.geojson")
    with open(roi, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"title": "patch"},
                   "geometry": {"type": "Polygon", "coordinates": [RING]}}]}, fh)
    in_box = [m for m in kept if BOX[0] < m[0] < BOX[2] and BOX[1] < m[1] < BOX[3]]
    in_roi = [m for m in kept if in_ring(m[0], m[1], RING)]
    assert len(in_box) > 300 and len(in_roi) > 300, (len(in_box), len(in_roi))

    said = []
    table = C.molecule_table(None, catalog, ["toyR"], C.plan([roi], [("left", BOX)]), os.path.join(TMP, "work"),
                             say=said.append)
    assert any("with Python" in s for s in said) and not any("with punkst" in s for s in said), said
    for name, want in (("left", in_box), ("patch", in_roi)):
        got = table[table["roi"] == name]
        assert len(got) == len(want), (name, len(got), len(want))
        assert sorted(got["gene"].astype(str)) == sorted(m[2] for m in want), name
        assert sorted(int(k) for k in got["toyR_K1"]) == sorted(m[3] for m in want), name
    assert abs(float(table["toyR_P1"].max()) - 0.85) < 1e-6        # the posteriors are read too

    tables, _plan, exports = rc.region_tables(None, catalog, "toyR", [roi], os.path.join(TMP, "work2"), pool=False,
                                              n_labels=4)
    counts = tables["patch"]
    for k in range(4):
        assert int(counts[str(k)].sum()) == sum(1 for m in in_roi if m[3] == k), k
    with open(exports["patch"]) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    assert header[:5] == ["#x", "y", "gene", "count", "cell_id"], header

    # export: a box, the log line, and the two stops
    prefix = os.path.join(TMP, "exp", "box")
    log = os.path.join(TMP, "exp", "log.txt")
    assert M.export(None, path, prefix, box=BOX, log=log) == prefix
    with open(prefix + ".tsv") as fh:
        assert len(fh.read().splitlines()) == len(in_box) + 1
    with open(log) as fh:
        assert f"Python reader: {len(in_box)} molecules" in fh.read()
    try:
        M.export(None, os.path.join(TMP, "none.pmtiles"), prefix, box=BOX)
    except pr.PunkstError as e:                  # MoleculesError is one: the scripts print it as one sentence
        assert "could not be read" in str(e), e
    else:
        raise AssertionError("a missing file did not stop")
    try:
        M.export(None, path, prefix, box=BOX, roi_file=roi)
    except ValueError as e:
        assert "not both" in str(e), e
    else:
        raise AssertionError("a box and an ROI file together did not stop")


def main():
    saved = {k: os.environ.pop(k, None) for k in (pr.ENV, pr.OLD_ENV)}
    checks = [check_reader, check_python_reading]
    try:
        for check in checks:
            check()
            print(f"  ok: {check.__name__[6:]}")
    finally:
        for k, v in saved.items():
            if v is not None:
                os.environ[k] = v
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_molecules.py ({len(checks)} checks)")


if __name__ == "__main__":
    main()
