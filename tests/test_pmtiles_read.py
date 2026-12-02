#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (the Python reader of polygon PMTiles). Transform: author.
#   Offline. The archives are written by tests/pmtiles_toy.py into a temporary folder, or are the two-tile fixtures
#   of tests/fixtures/tiles/ (made by scripts/make_tile_fixture.py from a public Dataset) with the tables the
#   pmpoint program wrote for them.
"""The reader of polygon PMTiles: tile numbers both ways, directories (run lengths, leaf directories, a missing
tile), range reads (neighbours share a request, a server that ignores ranges, retries), the vector tile decoder
(holes, several parts, attribute types), the table in pmpoint's form (its region rule, row order, y values, the empty
file), cells and hexagons, a box of an image archive as an array, the script, and one sentence for every stop.

Run: python3 tests/test_pmtiles_read.py
"""

import gzip
import io
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import urllib.error

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402

import pmtiles_toy as toy  # noqa: E402
from cartoagent_lite import bookmark_file as bf  # noqa: E402
from cartoagent_lite import pmtiles_read as T  # noqa: E402

FIX = os.path.join(TESTS_DIR, "fixtures", "tiles")
SCRIPT = os.path.join(ROOT, "cartoagent_lite", "pmtiles_read.py")
TMP = tempfile.mkdtemp(prefix="pmtiles_read_")
T.RETRY_WAIT = 0.0
Z = 18
X0, Y0 = 131080, 131060           # the toy tiles sit here: x from 1223 µm, y up to 1834 µm


def raises(fn, *needles):
    """fn stops with a TilesError of one sentence that holds every needle; returns the sentence."""
    try:
        fn()
    except T.TilesError as e:
        msg = str(e)
        assert all(n in msg for n in needles), (msg, needles)
        assert "\n" not in msg and msg.endswith("."), msg
        return msg
    raise AssertionError(f"no stop; expected one with {needles}")


def read(path, mode="rb"):
    with open(path, mode) as fh:
        return fh.read()


def square(u, v, side=100):
    return [(u, v), (u + side, v), (u + side, v + side), (u, v + side)]


LAYERS = [{"id": "toy", "fields": {"name": "String", "n": "Number", "share": "Number", "lon": "Number",
                                    "lat": "Number", "flag": "Boolean", "note": "String"}}]


def toy_tiles():
    """Three tiles: two neighbours and one a tile further south-west. Polygon a1 lies in both neighbours."""
    west = toy.vector_tile([{"name": "toy", "features": [
        {"id": 1, "attrs": {"name": "a1", "n": 3, "share": ("float", 0.25), "lon": 1.0, "lat": 2.0, "flag": True},
         "rings": [square(4000, 100, 200)]},
        {"id": 2, "attrs": {"name": "hole", "n": ("sint", -4)}, "rings": [square(100, 100, 400),
                                                                           [(200, 200), (200, 300), (300, 300)]]},
        {"id": 3, "attrs": {"name": "a3", "n": ("uint", 7), "share": 0.5, "note": ""},
         "rings": [[(1000, 1000), (1400, 1000), (1200, 1300)]]},
    ]}])
    east = toy.vector_tile([{"name": "toy", "features": [
        {"id": 1, "attrs": {"name": "a1", "n": 3, "share": ("float", 0.25), "lon": 1.0, "lat": 2.0, "flag": True},
         "rings": [square(-96, 100, 200)]},
        {"id": 4, "attrs": {"name": "two parts", "n": -1}, "rings": [square(500, 500), square(900, 900)]},
        {"id": 5, "attrs": {"name": "a5", "n": ("int", -9), "flag": False, "note": "x"},
         "rings": [square(2000, 2000, 50)]},
    ]}])
    south = toy.vector_tile([{"name": "toy", "features": [
        {"id": 6, "attrs": {"name": "a6"}, "rings": [square(10, 10, 20)]}]}])
    return {(Z, X0, Y0): west, (Z, X0 + 1, Y0): east, (Z, X0 - 1, Y0 + 1): south}


def toy_archive(name="toy.pmtiles", **kw):
    path = os.path.join(TMP, name)
    kw.setdefault("metadata", {"vector_layers": LAYERS, "name": "toy"})
    return toy.write_archive(path, kw.pop("tiles", None) or toy_tiles(), **kw)


# ---------------------------------------------------------------- tile numbers and directories

def check_tile_numbers():
    assert [T.zxy_to_id(*t) for t in ((0, 0, 0), (1, 0, 0), (1, 0, 1), (1, 1, 1), (1, 1, 0), (2, 0, 0))] == \
        [0, 1, 2, 3, 4, 5]
    assert T.zxy_to_id(18, 0, 0) == T.zoom_base(18) == (4 ** 18 - 1) // 3
    rng = random.Random(7)
    for z in (1, 2, 5, 12, 18, 20):
        pts = [(rng.randrange(2 ** z), rng.randrange(2 ** z)) for _ in range(200)] + [(0, 0), (2 ** z - 1, 2 ** z - 1)]
        ids = [T.zxy_to_id(z, x, y) for x, y in pts]
        assert all(T.zoom_base(z) <= i < T.zoom_base(z + 1) for i in ids)
        x, y = T.ids_to_xy(z, ids)
        assert list(zip(x.tolist(), y.tolist())) == pts, z
        assert ids == [toy.tile_id(z, a, b) for a, b in pts]
    # every id of a small level is used once
    x, y = T.ids_to_xy(3, np.arange(T.zoom_base(3), T.zoom_base(4)))
    assert len(set(zip(x.tolist(), y.tolist()))) == 64
    # a box to tile numbers: both edges of a tile belong to the tiles on either side
    ox, oy, size = T.tile_origin(Z, X0, Y0)
    assert T.tile_range(Z, (ox + 1, oy - size + 1, ox + size - 1, oy - 1)) == (X0, Y0, X0, Y0)
    assert T.tile_range(Z, (ox - 1, oy - size - 1, ox + size + 1, oy + 1)) == (X0 - 1, Y0 - 1, X0 + 1, Y0 + 1)
    assert abs(size - 152.8740565703525) < 1e-9 and abs(size / 4096 - 0.0373) < 1e-4


def check_directory():
    packed = toy._directory([(5, 1, 10, 0), (6, 3, 20, 10), (40, 1, 7, 100), (41, 0, 9, 107)])
    ids, runs, lens, offs = T.parse_directory(packed)
    assert ids.tolist() == [5, 6, 40, 41] and runs.tolist() == [1, 3, 1, 0]
    assert lens.tolist() == [10, 20, 7, 9] and offs.tolist() == [0, 10, 100, 107]
    raises(lambda: (_ for _ in ()).throw(T.TilesError("x.")), "x")
    for bad in (b"\x05\x01", b"\x81"):
        try:
            T.parse_directory(bad)
        except T.TilesError:
            continue
        raise AssertionError("a cut-off directory was read")


def check_archive():
    path = toy_archive()
    a = T.open_archive(path)
    assert T.open_archive(a) is a
    h = a.header
    assert (h["tile_type"], h["tile_compression"], h["min_zoom"], h["max_zoom"]) == ("mvt", "gzip", Z, Z), h
    assert h["addressed_tiles"] == 3 and all(abs(v - w) < 0.01 for v, w in zip(h["bounds_um"], (0, 0, 1000, 1000)))
    assert a.metadata()["name"] == "toy" and list(a.fields()) == list(LAYERS[0]["fields"])
    assert a.requests == 1, "a small file is read once"
    rows = a.tiles()
    assert rows.shape == (3, 4) and sorted(map(tuple, rows[:, :2].tolist())) == \
        [(X0 - 1, Y0 + 1), (X0, Y0), (X0 + 1, Y0)]
    tiles = toy_tiles()
    assert a.read(rows) == [tiles[(Z, x, y)] for x, y in rows[:, :2].tolist()]
    assert [gzip.decompress(b) for b in a.read(rows, raw=True)] == a.read(rows)
    assert [(x, y) for x, y, _ in a.read_each(rows, batch_bytes=1)] == [tuple(r) for r in rows[:, :2].tolist()]
    # a box: only the tiles it meets, and no row for a tile the archive lacks
    ox, oy, size = T.tile_origin(Z, X0, Y0)
    assert a.tiles(box=(ox + 1, oy - 2, ox + 2, oy - 1))[:, :2].tolist() == [[X0, Y0]]
    assert a.tiles(box=(ox + 1, oy + 5, ox + 2, oy + 9)).shape == (0, 4)          # the tile to the north
    wide = (ox - size, oy - 2 * size, ox + 2 * size, oy)
    assert sorted(map(tuple, a.tiles(box=wide).tolist())) == sorted(map(tuple, rows.tolist()))
    keep, T.PER_TILE_LOOKUPS = T.PER_TILE_LOOKUPS, 0                               # the other way to the same rows
    try:
        assert a.tiles(box=wide).tolist() == rows.tolist()
        assert a.tiles(box=(ox + 1, oy - 2, ox + 2, oy - 1))[:, :2].tolist() == [[X0, Y0]]
    finally:
        T.PER_TILE_LOOKUPS = keep
    raises(lambda: a.tiles(zoom=19), "has no zoom 19; it holds zoom 18 to 18")
    raises(lambda: a.tiles(box=(3, 0, 1, 2)), "A box is four numbers")

    # leaf directories: the same rows through one, two and three levels
    for size_ in (1, 2):
        b = T.open_archive(toy_archive(f"leaf{size_}.pmtiles", leaf_size=size_))
        assert b.header["leaf_directory_bytes"] > 0
        assert b.tiles()[:, :2].tolist() == rows[:, :2].tolist() and b.read(b.tiles()) == a.read(rows)
        assert b.tiles(box=(ox + 1, oy - 2, ox + 2, oy - 1))[:, :2].tolist() == [[X0, Y0]]
        assert b.tiles(box=(ox + 1, oy + 5, ox + 2, oy + 9)).shape == (0, 4)

    # run lengths: tiles with the same bytes that follow each other are one entry
    blank = toy.vector_tile([{"name": "toy", "features": []}])
    run = {(3, x, y): blank for x in range(8) for y in range(8)}
    run[(3, 5, 5)] = toy_tiles()[(Z, X0, Y0)]
    c = T.open_archive(toy_archive("runs.pmtiles", tiles=run))
    assert c.header["addressed_tiles"] == 64 and c.header["tile_entries"] == 3 and c.header["tile_contents"] == 2
    got = c.tiles()
    assert got.shape == (64, 4) and len({tuple(r) for r in got[:, :2].tolist()}) == 64
    assert len({tuple(r) for r in got[:, 2:].tolist()}) == 2
    data = dict(((x, y), d) for x, y, d in c.read_each(got))
    assert data[(5, 5)] == run[(3, 5, 5)] and all(d == blank for k, d in data.items() if k != (5, 5))
    assert len(c.tiles(box=(-T.R + 1, -T.R + 1, T.R - 1, T.R - 1))) == 64
    one = c.tiles(box=T.tile_origin(3, 2, 6)[:1] + (T.tile_origin(3, 2, 6)[1] - 9, T.tile_origin(3, 2, 6)[0] + 9,
                                                    T.tile_origin(3, 2, 6)[1] - 1))
    assert one[:, :2].tolist() == [[2, 6]], one


def check_stops():
    junk = os.path.join(TMP, "junk.pmtiles")
    with open(junk, "wb") as fh:
        fh.write(b"not tiles at all" * 20)
    raises(lambda: T.open_archive(junk), junk, "is not a PMTiles version 3 archive")
    raises(lambda: T.open_archive(toy_archive("v2.pmtiles", version=2)), "is not a PMTiles version 3 archive")
    raises(lambda: T.open_archive(os.path.join(TMP, "none.pmtiles")), "none.pmtiles could not be read (")
    raises(lambda: T.open_archive(toy_archive("zstd.pmtiles", internal_compression=4)),
           "is compressed with zstd, which is not read (only gzip or none)")
    z = T.open_archive(toy_archive("zstd-tiles.pmtiles", tile_compression=4))
    raises(lambda: list(T.polygons(z)), "is compressed with zstd, which is not read (only gzip or none)")
    plain = T.open_archive(toy_archive("plain.pmtiles", internal_compression=1, tile_compression=1,
                                       pack_tiles=False))
    assert len(list(T.polygons(plain))) == 7
    png = toy.png_tile([[(255, 0, 0, 255)] * 2] * 2)
    img = T.open_archive(toy_archive("image.pmtiles", tiles={(Z, X0, Y0): png}, tile_type=2, metadata={}))
    assert img.header["tile_type"] == "png" and img.fields() == {} and img.read(img.tiles()) == [png]
    for fn in (lambda: list(T.polygons(img)), lambda: T.polygon_table(img, os.path.join(TMP, "no.tsv")),
               lambda: list(T.cells(img)), lambda: T.hexagons(img)):
        raises(fn, "image.pmtiles holds png tiles, not polygons")
    broken = dict(toy_tiles())
    broken[(Z, X0, Y0)] = broken[(Z, X0, Y0)][:40]
    d = T.open_archive(toy_archive("broken.pmtiles", tiles=broken))
    raises(lambda: list(T.polygons(d)), "broken.pmtiles is damaged")
    raises(lambda: T.polygon_table(d, os.path.join(TMP, "no.tsv")), "broken.pmtiles is damaged")
    cut = os.path.join(TMP, "cut.pmtiles")
    with open(cut, "wb") as fh:
        fh.write(read(toy_archive())[:-30])
    raises(lambda: T.open_archive(cut).read(T.open_archive(cut).tiles()), "cut.pmtiles is cut short")
    # a header with a zoom level no archive has, and an attribute value of the wrong kind: one sentence each
    deep = bytearray(read(toy_archive()))
    deep[101] = 200
    with open(os.path.join(TMP, "deep.pmtiles"), "wb") as fh:
        fh.write(deep)
    raises(lambda: T.open_archive(os.path.join(TMP, "deep.pmtiles")), "deep.pmtiles is damaged (its header gives zoom")
    odd_value = b"\x1a\x08" + b"\x22\x06" + b"\x22\x04abcd"       # a layer whose value 4 (a whole number) is text
    try:
        T.decode_tile(odd_value)
        raise AssertionError("no stop for a value of the wrong kind")
    except T.TilesError as e:
        assert str(e) == "a vector tile is damaged", e

    def broken_off(u, start=None, length=None):
        import http.client
        raise http.client.IncompleteRead(b"")

    raises(lambda: T.open_archive("https://example.org/half.pmtiles", fetcher=broken_off),
           "https://example.org/half.pmtiles could not be read (IncompleteRead)")


# ---------------------------------------------------------------- reading over the network

def big_tiles(n=40):
    """Tiles that do not pack well, so that the archive is larger than the first read."""
    rng = random.Random(3)
    out = {}
    for i in range(n):
        feats = [{"id": k, "attrs": {"name": "%030x" % rng.getrandbits(120), "n": k},
                  "rings": [square(rng.randrange(3000), rng.randrange(3000), 50)]} for k in range(25)]
        out[(Z, X0 + i % 8, Y0 + i // 8)] = toy.vector_tile([{"name": "toy", "features": feats}])
    return out


def check_network():
    tiles = big_tiles()
    path = toy_archive("big.pmtiles", tiles=tiles)
    blob = read(path)
    assert len(blob) > 2 * T.FIRST_READ, len(blob)
    url = "https://example.invalid/data/big.pmtiles"
    calls = []

    def ranged(u, start=None, length=None):
        assert u == url
        calls.append((start, length))
        return blob if start is None else blob[start:start + length]

    a = T.open_archive(url, fetcher=ranged)
    assert calls == [(0, T.FIRST_READ)] and a.requests == 1 and a.bytes_read == T.FIRST_READ
    rows = a.tiles()
    assert a.read(rows) == [tiles[(Z, x, y)] for x, y in rows[:, :2].tolist()]
    assert a.requests == 2 and calls[1][1] == a.header["tile_data_bytes"], "neighbours in the file share one request"
    # far apart in the file: one request each, and the bytes between them are not read
    keep, T.MERGE_GAP = T.MERGE_GAP, 16
    try:
        del calls[:]
        far = rows[[0, len(rows) // 2, len(rows) - 1]]
        assert a.read(far) == [tiles[(Z, x, y)] for x, y in far[:, :2].tolist()]
        assert sorted(c[1] for c in calls) == sorted(far[:, 3].tolist())
    finally:
        T.MERGE_GAP = keep
    keep, T.MAX_REQUEST = T.MAX_REQUEST, 4000
    try:
        del calls[:]
        assert a.read(rows) == [tiles[(Z, x, y)] for x, y in rows[:, :2].tolist()]
        assert len(calls) > 5 and max(c[1] for c in calls) <= 4000
    finally:
        T.MAX_REQUEST = keep
    assert [d for _, _, d in a.read_each(rows, batch_bytes=3000)] == a.read(rows)
    # s3:// is read as the bucket's https link
    seen = []
    T.open_archive("s3://bucket/data/big.pmtiles",
                   fetcher=lambda u, s=None, n=None: (seen.append(u), blob[s:s + n])[1])
    assert seen == ["https://bucket.s3.amazonaws.com/data/big.pmtiles"]
    assert T.to_https("/tmp/x.pmtiles") == "/tmp/x.pmtiles"

    # a server that ignores byte ranges answers 200 with the whole file every time
    class Whole:
        status = 200

        def read(self):
            return blob

        def close(self):
            pass

    opened = []

    def urlopen(req, timeout=None):
        opened.append(req.get_header("Range"))
        return Whole()

    b = T.open_archive(url, fetcher=bf.http_fetcher(urlopen=urlopen))
    assert opened[0] == f"bytes=0-{T.FIRST_READ - 1}"
    assert b.read(b.tiles()) == a.read(rows) and b.fields() == a.fields()
    small = read(toy_archive())

    class WholeSmall(Whole):
        def read(self):
            return small

    del opened[:]
    s = T.open_archive(url, fetcher=bf.http_fetcher(urlopen=lambda req, timeout=None: (opened.append(1),
                                                                                       WholeSmall())[1]))
    assert len(list(T.polygons(s))) == 7 and len(opened) == 1, "a small file is kept after its first read"

    # errors: no second try for 404; three tries for a failure that may pass; one sentence either way
    tries = []

    def gone(u, start=None, length=None):
        tries.append(1)
        raise bf.FetchError(f"{u} could not be read (HTTP 404).", url=u, status=404)

    msg = raises(lambda: T.open_archive("s3://bucket/data/gone.pmtiles", fetcher=gone))
    assert msg == "s3://bucket/data/gone.pmtiles could not be read (HTTP 404)." and len(tries) == 1, (msg, tries)
    del tries[:]

    def down(req, timeout=None):
        tries.append(1)
        raise urllib.error.URLError("timed out")

    msg = raises(lambda: T.open_archive(url, fetcher=bf.http_fetcher(urlopen=down)))
    assert msg == f"{url} could not be read (timed out)." and len(tries) == 3, (msg, tries)
    del tries[:]

    def flaky(u, start=None, length=None):
        tries.append(1)
        if len(tries) < 3:
            raise bf.FetchError(f"{u} could not be read (HTTP 503).", url=u, status=503)
        return blob[start:start + length]

    assert T.open_archive(url, fetcher=flaky).header["addressed_tiles"] == len(tiles) and len(tries) == 3

    def short(u, start=None, length=None):
        return blob[start:start + length] if start == 0 else blob[start:start + length - 1]

    c = T.open_archive(url, fetcher=short)
    raises(lambda: c.read(c.tiles()), url, "is cut short", "bytes came back")


# ---------------------------------------------------------------- the decoder and the readers

def check_decoder():
    tiles = toy_tiles()
    (layer,) = T.decode_tile(tiles[(Z, X0, Y0)])
    assert layer["name"] == "toy" and layer["extent"] == 4096 and len(layer["features"]) == 3
    fid, kind, tags, geom = layer["features"][1]
    assert (fid, kind) == (2, 3)
    assert T.rings(geom) == [[100, 100, 500, 100, 500, 500, 100, 500, 100, 100],
                             [200, 200, 200, 300, 300, 300, 200, 200]]
    attrs = [{layer["keys"][t[i]]: layer["values"][t[i + 1]] for i in range(0, len(t), 2)}
             for _, _, t, _ in layer["features"]]
    assert attrs[0] == {"name": "a1", "n": 3, "share": 0.25, "lon": 1.0, "lat": 2.0, "flag": True}
    assert attrs[1] == {"name": "hole", "n": -4} and attrs[2] == {"name": "a3", "n": 7, "share": 0.5, "note": ""}
    assert type(attrs[0]["flag"]) is bool and type(attrs[0]["n"]) is int and type(attrs[0]["share"]) is float
    east = T.decode_tile(tiles[(Z, X0 + 1, Y0)])[0]
    assert [east["values"][t[3]] for _, _, t, _ in east["features"]] == [3, -1, -9]
    two = toy.vector_tile([{"name": "b", "features": []}, {"name": "a", "extent": 512, "features": []}])
    assert [(ly["name"], ly["extent"]) for ly in T.decode_tile(two)] == [("a", 512), ("b", 4096)]
    for bad in (tiles[(Z, X0, Y0)][:25], b"\x1a\xff\xff\xff"):
        try:
            T.decode_tile(bad)
        except T.TilesError:
            continue
        raise AssertionError("a damaged tile was read")
    assert T.rings([9, 2, 2, 18, 4, 0, 0, 4]) == [[1, 1, 3, 1, 3, 3]], "a ring the tile does not close stays open"

    a = T.open_archive(toy_archive())
    ps = list(T.polygons(a))
    assert [(p["tile"], p["id"]) for p in ps] == \
        [((X0 - 1, Y0 + 1), 6), ((X0, Y0), 1), ((X0, Y0), 2), ((X0, Y0), 3), ((X0 + 1, Y0), 1), ((X0 + 1, Y0), 4),
         ((X0 + 1, Y0), 5)], "west to east, and south to north in a column"
    hole = ps[2]
    assert len(hole["rings"]) == 2 and hole["attrs"] == {"name": "hole", "n": -4}
    assert T.ring_area(hole["rings"][0]) < 0 < T.ring_area(hole["rings"][1]), "outer ring and hole turn opposite ways"
    ox, oy, size = T.tile_origin(Z, X0, Y0)
    step = size / 4096
    want = np.array([[ox + step * u, oy - step * v] for u, v in square(100, 100, 400) + [(100, 100)]])
    assert np.array_equal(hole["rings"][0], want) and hole["units"][0].tolist()[0] == [100, 100]
    # the polygon stored in two tiles is the same polygon, to a millionth of a micrometre
    assert np.abs(ps[1]["rings"][0] - ps[4]["rings"][0]).max() < 1e-6
    assert [p["id"] for p in T.polygons(a, box=(ox + 1, oy - 2, ox + 2, oy - 1))] == [1, 2, 3]
    assert list(T.polygons(a, box=(ox + 1, oy + 5, ox + 2, oy + 9))) == []


def slow_inside(x, y, ring):
    inside, j = False, len(ring) - 1
    for i in range(len(ring)):
        xi, yi = ring[i]
        xj, yj = ring[j]
        if (yi > y) != (yj > y) and x < (xj - xi) * (y - yi) / (yj - yi) + xi:
            inside = not inside
        j = i
    return inside


def slow_table(tiles, columns, regions=None, vertices=True):
    """pmpoint's table written the slow way, one number at a time (the same rules, not the same code)."""
    out = []
    for (z, tx, ty) in sorted(tiles, key=lambda k: (k[1], -k[2])):
        ox = float((tx << (32 - z)) - (1 << 31)) * math.pi * 6378137.0 / float(1 << 31)
        oy = float((1 << 32) - 1 - (ty << (32 - z)) - (1 << 31)) * math.pi * 6378137.0 / float(1 << 31)
        ex = float(((tx + 1) << (32 - z)) - (1 << 31)) * math.pi * 6378137.0 / float(1 << 31)
        sy = float((1 << 32) - 1 - ((ty + 1) << (32 - z)) - (1 << 31)) * math.pi * 6378137.0 / float(1 << 31)
        step = 2 * 20037508.3428 / float(1 << (z + 12))
        near = None
        if regions is not None:
            near = []
            for r in regions:
                bx0, by0 = min(p[0] for p in r), min(p[1] for p in r)
                bx1, by1 = max([p[0] for p in r] + [2.3e-308]), max([p[1] for p in r] + [2.3e-308])
                if not (ex < bx0 or ox > bx1 or oy < by0 or sy > by1):
                    near.append(r)
            if not near:
                continue
        for layer in T.decode_tile(tiles[(z, tx, ty)]):
            for _, _, tags, geom in layer["features"]:
                rs = T.rings(geom)
                if len(rs) != 1:
                    continue
                pts = [(ox + step * rs[0][i], oy - step * rs[0][i + 1]) for i in range(0, len(rs[0]), 2)]
                if near is not None:
                    lo = (min(p[0] for p in pts), min(p[1] for p in pts))
                    hi = (max(p[0] for p in pts), max(p[1] for p in pts))
                    if not any((slow_inside(*lo, r) and slow_inside(*hi, r)) or any(slow_inside(*p, r) for p in pts)
                               for r in near):
                        continue
                gx = gy = 0.0
                for px, py in pts[:-1]:
                    gx += px
                    gy += py
                cells_ = ["%.3f" % (gx / (len(pts) - 1)), "%.3f" % (gy / (len(pts) - 1))]
                if vertices:
                    cells_.append("[" + ",".join("[%.3f,%.3f]" % p for p in pts[:-1]) + "]")
                attrs = {layer["keys"][tags[i]]: layer["values"][tags[i + 1]] for i in range(0, len(tags), 2)}
                cells_ += [T.pmpoint_text(attrs[c]) if c in attrs else "NA" for c in columns]
                out.append("\t".join(cells_) + "\n")
    if not out:
        return ""
    return "\t".join(["X", "Y"] + (["Vertices"] if vertices else []) + columns) + "\n" + "".join(out)


def check_table():
    tiles = toy_tiles()
    path = toy_archive()
    out = os.path.join(TMP, "t.tsv")
    cols = ["flag", "n", "name", "note", "share"]
    assert T.table_fields(path) == cols, "text order, without lat and lon"
    res = T.polygon_table(path, out)
    text = read(out, "r")
    assert text == slow_table(tiles, cols) and res["rows"] == 5 and res["tiles"] == 3 and res["columns"] == cols
    lines = [ln.split("\t") for ln in text.splitlines()]
    assert lines[0] == ["X", "Y", "Vertices"] + cols
    # row order; no row for the polygon with a hole or the one in two parts; a1 once per tile
    assert [ln[5] for ln in lines[1:]] == ["a6", "a1", "a3", "a1", "a5"]
    assert lines[2][3:] == ["true", "3", "a1", "NA", "0.250000"], lines[2]
    assert lines[3][3:] == ["NA", "7", "a3", "NA", "0.500000"], "an empty text and a missing attribute are NA"
    assert lines[5][3:] == ["false", "-9", "a5", "x", "NA"], lines[5]
    assert lines[2][:3] == lines[4][:3], "the same polygon from both tiles prints the same"
    ox, oy, size = T.tile_origin(Z, X0, Y0)
    first = json.loads(lines[2][2])
    assert len(first) == 4 and abs(first[0][0] - (ox + 4000 * size / 4096)) < 0.0006
    # pmpoint's y: 0.0093 µm south of the true y
    true_y = oy - 100 * size / 4096
    px, py = T.pmpoint_origin(Z, X0, Y0)
    assert abs((oy - py) - 2 * T.R / 2 ** 32) < 1e-7 and abs(oy - py - 0.00933) < 1e-5 and abs(px - ox) < 1e-7
    assert 0.008 < true_y - first[0][1] < 0.0105, (true_y, first[0][1])
    assert T.polygon_table(path, out, vertices=False)["rows"] == 5
    assert read(out, "r") == slow_table(tiles, cols, vertices=False)
    assert read(out, "r").splitlines()[0] == "\t".join(["X", "Y"] + cols)
    # .gz: the same text
    gz = os.path.join(TMP, "t.tsv.gz")
    T.polygon_table(path, gz)
    with gzip.open(gz, "rt") as fh:
        assert fh.read() == text
    for kw in ({"leaf_size": 1}, {"internal_compression": 1}):
        T.polygon_table(toy_archive("again.pmtiles", **kw), out)
        assert read(out, "r") == text

    # regions: a vertex inside, or both corners of the bounding box inside
    s = size / 4096
    def region(u0, v0, u1, v1, tx=X0):
        x0, y1 = T.tile_origin(Z, tx, Y0)[0] + u0 * s, oy - v0 * s
        x1, y0 = T.tile_origin(Z, tx, Y0)[0] + u1 * s, oy - v1 * s
        return [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]

    cases = {
        "one corner of a3": [region(1150, 1250, 1250, 1400)],
        "inside a3, no vertex": [region(1150, 1050, 1250, 1100)],
        "around a5": [region(1900, 1900, 2200, 2200, X0 + 1)],
        "the edge between the tiles": [region(3950, 50, 4250, 350)],
        "two regions": [region(1150, 1250, 1250, 1400), region(1900, 1900, 2200, 2200, X0 + 1)],
        "a triangle": [[(ox + 900 * s, oy - 900 * s), (ox + 1500 * s, oy - 950 * s), (ox + 1200 * s, oy - 1500 * s),
                        (ox + 900 * s, oy - 900 * s)]],
        "far away": [[(5.0, 5.0), (9.0, 5.0), (9.0, 9.0), (5.0, 5.0)]],
    }
    names = {}
    for label, regs in cases.items():
        roi = os.path.join(TMP, "roi.geojson")
        feats = [{"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [r]}}
                 for r in regs]
        with open(roi, "w") as fh:
            json.dump({"type": "FeatureCollection", "features": feats}, fh)
        n = T.polygon_table(path, out, roi_file=roi)["rows"]
        got = read(out, "r")
        assert got == slow_table(tiles, cols, regions=regs), label
        names[label] = [ln.split("\t")[5] for ln in got.splitlines()[1:]]
        assert n == len(names[label])
    assert names == {"one corner of a3": ["a3"], "inside a3, no vertex": [], "around a5": ["a5"],
                     "the edge between the tiles": ["a1", "a1"], "two regions": ["a3", "a5"],
                     "a triangle": ["a3"], "far away": []}, names
    assert os.path.getsize(out) == 0, "nothing found: an empty file, with no header"
    # a box is the region file of that rectangle
    r = region(1150, 1250, 1250, 1400)
    T.polygon_table(path, out, box=(r[0][0], r[0][1], r[2][0], r[2][1]))
    assert read(out, "r") == slow_table(tiles, cols, regions=[r])
    # one Feature, a MultiPolygon, a bare geometry holder; stops
    roi = os.path.join(TMP, "roi.geojson")
    with open(roi, "w") as fh:
        json.dump({"type": "Feature", "geometry": {"type": "MultiPolygon", "coordinates": [
            [cases["around a5"][0]], [cases["one corner of a3"][0]]]}}, fh)
    assert T.polygon_table(path, out, roi_file=roi)["rows"] == 2
    assert [len(x) for x in T.load_roi(roi)] == [5, 5]
    with open(roi, "w") as fh:
        json.dump({"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [r, r]}}, fh)
    raises(lambda: T.polygon_table(path, out, roi_file=roi), "has a region with a hole")
    with open(roi, "w") as fh:
        json.dump({"type": "Feature", "geometry": {"type": "Point", "coordinates": [1, 2]}}, fh)
    raises(lambda: T.polygon_table(path, out, roi_file=roi), "is not a GeoJSON file of Polygon or MultiPolygon")
    with open(roi, "w") as fh:
        fh.write("{")
    raises(lambda: T.polygon_table(path, out, roi_file=roi), "could not be read as GeoJSON")
    raises(lambda: T.polygon_table(path, out, roi_file=os.path.join(TMP, "absent.geojson")), "could not be read")
    raises(lambda: T.polygon_table(path, out, roi_file=roi, box=(0, 0, 1, 1)), "not both")
    raises(lambda: T.polygon_table(path, out, zoom=3), "has no zoom 3")
    raises(lambda: T.polygon_table(path, os.path.join(TMP, "no", "such", "t.tsv")), "could not be written")
    raises(lambda: T.polygon_table(toy_archive("nometa.pmtiles", metadata={}), out), "does not list its attributes")
    pts = {(Z, X0, Y0): toy.vector_tile([{"name": "toy", "features": [
        {"type": 1, "close": False, "rings": [[(5, 5)]], "attrs": {"name": "p"}}]}])}
    raises(lambda: T.polygon_table(toy_archive("points.pmtiles", tiles=pts), out), "holds points or lines")
    assert list(T.polygons(toy_archive("points.pmtiles", tiles=pts))) == []
    opened = {(Z, X0, Y0): toy.vector_tile([{"name": "toy", "features": [
        {"close": False, "rings": [square(5, 5)], "attrs": {"name": "open"}}]}])}
    raises(lambda: T.polygon_table(toy_archive("open.pmtiles", tiles=opened), out), "a polygon that is not closed")
    assert T.pmpoint_text(1e-7) == "0.000000" and T.pmpoint_text(12) == "12" and T.pmpoint_text("") == "NA"


def check_fixtures():
    """Two neighbouring tiles of a public Dataset: the same bytes as the tables the pmpoint program wrote."""
    out = os.path.join(TMP, "f.tsv")
    roi = os.path.join(FIX, "roi.geojson")
    cases = [("cells", "cells.pmpoint.vertices.tsv", {}, 110),
             ("cells", "cells.pmpoint.roi.vertices.tsv", {"roi_file": roi}, 45),
             ("hexagons", "hexagons.pmpoint.tsv", {"vertices": False}, 50),
             ("hexagons", "hexagons.pmpoint.roi.vertices.tsv", {"roi_file": roi}, 8)]
    for name, table, kw, n in cases:
        res = T.polygon_table(os.path.join(FIX, name + ".pmtiles"), out, **kw)
        assert res["rows"] == n, (table, res)
        assert read(out) == read(os.path.join(FIX, table)), f"{table}: not the bytes pmpoint wrote"
    # through the network path, with small batches: the same bytes
    blob = read(os.path.join(FIX, "cells.pmtiles"))
    a = T.open_archive("https://example.invalid/cells.pmtiles",
                       fetcher=lambda u, s=None, n=None: blob if s is None else blob[s:s + n])
    T.polygon_table(a, out)
    assert read(out) == read(os.path.join(FIX, "cells.pmpoint.vertices.tsv"))

    cell_file = os.path.join(FIX, "cells.pmtiles")
    assert T.open_archive(cell_file).fields() == {"cell_id": "String", "topK": "String"}
    assert sorted(T.open_archive(cell_file).metadata()) == ["vector_layers"], "nothing else of the metadata is kept"
    pieces = list(T.polygons(cell_file))
    cs = list(T.cells(cell_file))
    ids = [c["id"] for c in cs]
    assert len(pieces) == 110 and len(cs) == len(set(ids)) == 104, "a cell on the tile edge is given once"
    assert ids == list(dict.fromkeys(p["attrs"]["cell_id"] for p in pieces)), "the first copy, in reading order"
    by_id = {}
    for p in pieces:
        by_id.setdefault(p["attrs"]["cell_id"], []).append(p["rings"][0])
    twice = [v for v in by_id.values() if len(v) > 1]
    assert len(twice) == 6 and all(a.shape == b.shape and np.abs(a - b).max() < 0.04 for a, b in twice), \
        "a cell is stored whole in every tile it touches (the copies differ by at most one tile unit)"
    c0 = cs[0]
    assert set(c0["attrs"]) == {"cell_id", "topK"} and np.array_equal(c0["ring"][0], c0["ring"][-1])
    # true coordinates: the table's y is 0.0093 µm further south, x is the same
    row = read(os.path.join(FIX, "cells.pmpoint.vertices.tsv"), "r").splitlines()[1].split("\t")
    v = np.array(json.loads(row[2]))
    assert row[3] == c0["id"] and v.shape[0] == c0["ring"].shape[0] - 1
    d = c0["ring"][:-1] - v
    assert np.abs(d[:, 0]).max() < 0.0006 and 0.0085 < d[:, 1].mean() < 0.0101, d
    box = (1500.0, 500.0, 1560.0, 560.0)
    inbox = list(T.cells(cell_file, box=box))
    assert 0 < len(inbox) < 104
    assert all(c["ring"][:, 0].max() >= 1500 and c["ring"][:, 0].min() <= 1560 and c["ring"][:, 1].max() >= 500
               and c["ring"][:, 1].min() <= 560 for c in inbox)
    assert {c["id"] for c in inbox} == {c["id"] for c in cs if T._meets(c["ring"], box)}
    raises(lambda: list(T.cells(os.path.join(FIX, "hexagons.pmtiles"))), "has no cell id")

    hex_file = os.path.join(FIX, "hexagons.pmtiles")
    h = T.hexagons(hex_file, pieces=True)
    assert len(h["id"]) == len(set(h["id"].tolist())) == 46 and len(h["pieces"]) == 50, "50 pieces of 46 hexagons"
    assert h["factors"] == [str(k) for k in range(48)] and h["P"].shape == (46, 48) and h["P"].dtype == np.float32
    assert h["topK"].dtype == np.int32 and (np.abs(h["P"].max(axis=1) - h["topP"]) < 2e-4).all()
    assert not np.isnan(h["P"]).any() and (h["P"] == 0).any(), "a posterior the file leaves out is 0"
    assert (np.array([h["factors"].index(str(k)) for k in h["topK"]]) == h["P"].argmax(axis=1)).mean() > 0.95
    assert 0.9 < float(np.median(h["P"].sum(axis=1, dtype=np.float64))) < 1.01
    # the centre is the stored centre: at the hexagon's pieces (a piece at the edge of these two tiles can be a
    # corner of its hexagon), and on a lattice
    for row in range(46):
        rs = np.vstack([r for k, r in h["pieces"] if k == row])
        assert rs[:, 0].min() - 14 < h["x"][row] < rs[:, 0].max() + 14, row
        assert rs[:, 1].min() - 14 < h["y"][row] < rs[:, 1].max() + 14, row
    assert len(set(np.round(h["y"], 3).tolist())) < 20 and "pieces" not in T.hexagons(hex_file)
    # the table has one row per piece; the hexagons are its distinct rows
    table = read(os.path.join(FIX, "hexagons.pmpoint.tsv"), "r").splitlines()
    assert len(table) - 1 == 50 and len({ln.split("\t", 2)[2] for ln in table[1:]}) <= 46
    box = (1400.0, 560.0, 1500.0, 600.0)
    hb = T.hexagons(hex_file, box=box, pieces=True)
    assert 0 < len(hb["id"]) < 46 and set(hb["id"].tolist()) <= set(h["id"].tolist())
    assert all(T._meets(r, box) for _, r in hb["pieces"])
    raises(lambda: T.hexagons(cell_file), "is not a hexagon file")


def check_cell_parts():
    """A cell stored as two pieces that do not touch (a SpaceRanger cell with a lone 2 µm bin) is one cell with two
    parts, largest first; a hole is not a part; a box that meets only the small piece still finds the cell."""
    layers = [{"id": "cells", "fields": {"cell_id": "String", "topK": "String"}}]
    hole = list(reversed(square(420, 420, 60)))                  # the other winding: a hole
    tile = toy.vector_tile([{"name": "cells", "features": [
        {"rings": [square(100, 100, 20), square(200, 100, 200)], "attrs": {"cell_id": "two", "topK": "3"}},
        {"rings": [square(400, 400, 100), hole], "attrs": {"cell_id": "holed", "topK": "1"}},
        {"rings": [square(700, 700, 100)], "attrs": {"cell_id": "one"}}]}])
    path = toy_archive("parts.pmtiles", tiles={(Z, X0, Y0): tile}, metadata={"vector_layers": layers})
    cs = {c["id"]: c for c in T.cells(path)}
    assert list(cs) == ["two", "holed", "one"]
    two = cs["two"]
    assert len(two["parts"]) == 2 and len(two["rings"]) == 2 and two["ring"] is two["parts"][0]
    assert abs(T.ring_area(two["parts"][0])) > 50 * abs(T.ring_area(two["parts"][1])), "largest first"
    assert len(cs["holed"]["parts"]) == 1 and len(cs["holed"]["rings"]) == 2, "a hole is not a part"
    assert len(cs["one"]["parts"]) == 1 and "topK" not in cs["one"]["attrs"]
    small = two["parts"][1]
    box = (small[:, 0].min(), small[:, 1].min(), small[:, 0].max(), small[:, 1].max())
    assert [c["id"] for c in T.cells(path, box=box)] == ["two"], "a box on the small piece finds its cell"
    assert T.outer_rings([]) == []


def check_script():
    cell_file = os.path.join(FIX, "cells.pmtiles")
    out = os.path.join(TMP, "s.tsv")

    def run(*args):
        return subprocess.run([sys.executable, SCRIPT, *args], capture_output=True, text=True, cwd=TMP)

    r = run("show", cell_file)
    assert r.returncode == 0 and r.stderr == "", r
    assert "holds     polygons or points (vector tiles, gzip)" in r.stdout and "zoom      18 to 18" in r.stdout
    assert "fields    cell_id (String), topK (String)" in r.stdout and "micrometres" in r.stdout, r.stdout
    d = json.loads(run("show", cell_file, "--json").stdout)
    assert d["fields"] == {"cell_id": "String", "topK": "String"} and d["layer"] == "xeniumrangerboundaries"
    assert d["max_zoom"] == 18 and abs(d["bounds_um"][0] - 1375.87) < 0.01, d
    r = run("polygons", cell_file, "--out", out, "--roi", os.path.join(FIX, "roi.geojson"))
    assert r.returncode == 0 and r.stdout.startswith("45 polygons from 2 tiles at zoom 18 written to"), r
    assert read(out) == read(os.path.join(FIX, "cells.pmpoint.roi.vertices.tsv"))
    r = run("polygons", os.path.join(FIX, "hexagons.pmtiles"), "--out", out, "--no-vertices")
    assert r.returncode == 0 and read(out) == read(os.path.join(FIX, "hexagons.pmpoint.tsv")), r
    r = run("polygons", cell_file, "--out", out, "--box", "10,10,20,20")
    assert r.returncode == 0 and "the file is empty" in r.stdout and os.path.getsize(out) == 0, r
    main_out = io.StringIO()
    keep, sys.stdout = sys.stdout, main_out
    try:
        assert T.main(["polygons", cell_file, "--out", out, "--box", "1500,500,1560,560"]) == 0
    finally:
        sys.stdout = keep
    n = int(main_out.getvalue().split()[0])
    assert 0 < n < 110 and len(read(out, "r").splitlines()) == n + 1
    for args, needle in ((("show", os.path.join(TMP, "absent.pmtiles")), "could not be read"),
                         (("show", SCRIPT), "is not a PMTiles version 3 archive"),
                         (("polygons", cell_file, "--out", out, "--zoom", "7"), "has no zoom 7; it holds zoom 18 to 18"),
                         (("polygons", cell_file, "--out", out, "--box", "1,2,3"), "A box is four numbers"),
                         (("polygons", cell_file, "--out", out, "--roi", SCRIPT), "could not be read as GeoJSON")):
        r = run(*args)
        assert r.returncode == 2 and r.stdout == "", (args, r)
        assert r.stderr.startswith("error: ") and needle in r.stderr and "Traceback" not in r.stderr, r.stderr
        assert len(r.stderr.strip().splitlines()) == 1, r.stderr


def check_molecules():
    """molecule_table: the points of a point file as punkst's table (`#x y gene count ...`, -1 and 0 where a
    molecule has no label), a box and a region file cut by punkst's rule (a 0.1 µm grid, the outline included,
    only the 500 µm squares the region reaches), and the stops."""
    step = T.tile_origin(Z, 0, 0)[2] / 4096

    def point(u, v, **attrs):
        return {"type": 1, "close": False, "rings": [[(u, v)]], "attrs": attrs}

    west = [point(0, 4095, gene="Aa", count=1, m_K1=3, m_P1=("float", 0.25)),
            point(2048, 2048, gene="Bb", count=2, m_K1="NA"),
            point(4095, 0, gene="Cc", count=1, m_K1=("sint", -1), m_P1=1.0)]
    east = [point(10, 4000, gene="Dd", count=1, m_K1=7, m_P1=("float", 0.5))]
    fields = {"gene": "String", "count": "Number", "m_K1": "Mixed", "m_P1": "Number", "cell_id": "String"}
    path = os.path.join(TMP, "points.pmtiles")
    toy.write_archive(path, {(Z, X0, Y0): toy.vector_tile([{"name": "mol", "features": west}]),
                             (Z, X0 + 1, Y0): toy.vector_tile([{"name": "mol", "features": east}]),
                             (Z - 1, X0 // 2, Y0 // 2): toy.vector_tile([{"name": "mol", "features": east}])},
                      metadata={"vector_layers": [{"id": "mol", "fields": fields}]})
    ox, oy, size = T.tile_origin(Z, X0, Y0)
    out = os.path.join(TMP, "points.tsv")
    res = T.molecule_table(path, out)
    cols = ["gene", "count", "cell_id", "m_K1", "m_P1"]
    assert (res["rows"], res["tiles"], res["zoom"], res["columns"]) == (4, 2, Z, cols), res
    lines = read(out, "r").splitlines()
    assert lines[0] == "#x\ty\tgene\tcount\tcell_id\tm_K1\tm_P1", lines[0]
    assert lines[1] == "%.3f\t%.3f\tAa\t1\t\t3\t2.500000e-01" % (ox, oy - 4095 * step), lines[1]
    assert lines[2].split("\t")[2:] == ["Bb", "2", "", "-1", "0"], lines[2]      # no label: -1 and 0, as punkst
    assert lines[3].split("\t")[2:] == ["Cc", "1", "", "-1", "1"], lines[3]
    assert lines[4] == "%.3f\t%.3f\tDd\t1\t\t7\t5.000000e-01" % (ox + size + 10 * step, oy - 4000 * step), lines[4]
    # boxes: two boxes are their union; a tile no box meets is not read
    bx, by = ox + 2048 * step, oy - 2048 * step
    one = T.molecule_table(path, out, boxes=[(bx - 1, by - 1, bx + 1, by + 1)])
    assert (one["rows"], one["tiles"]) == (1, 1) and read(out, "r").splitlines()[1].split("\t")[2] == "Bb", one
    two = T.molecule_table(path, out + ".gz", boxes=[(bx - 1, by - 1, bx + 1, by + 1),
                                                     (ox + size, oy - size, ox + size + 5, oy)])
    with gzip.open(out + ".gz", "rt") as fh:
        assert [ln.split("\t")[2] for ln in fh.read().splitlines()[1:]] == ["Bb", "Dd"] and two["rows"] == 2
    none = T.molecule_table(path, out, boxes=[(ox + 5, oy - 50, ox + 6, oy - 40)])
    assert none["rows"] == 0 and read(out, "r") == lines[0] + "\n", none      # the header is always written
    # a region file: the molecules inside its rings
    roi = os.path.join(TMP, "points.geojson")
    with open(roi, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {}, "geometry": {
            "type": "Polygon", "coordinates": [[[bx - 2, by - 2], [bx + 2, by - 2], [bx, by + 3],
                                                [bx - 2, by - 2]]]}}]}, fh)
    tri = T.molecule_table(path, out, roi_file=roi)
    assert tri["rows"] == 1 and read(out, "r").splitlines()[1].split("\t")[2] == "Bb", tri
    assert T.molecule_table(path, out, zoom=Z - 1)["rows"] == 1
    raises(lambda: T.molecule_table(path, out, zoom=Z + 1), "has no zoom")
    raises(lambda: T.molecule_table(toy_archive(), out), "not only molecules")
    raises(lambda: T.molecule_table(path, out, boxes=[(1, 1, 0, 0)]), "four numbers")
    raises(lambda: T.molecule_table(path, out, boxes=[(0, 0, 1, 1)], roi_file=roi), "not both")
    raises(lambda: T.molecule_table(path, os.path.join(TMP, "no-such-folder", "x.tsv")), "could not be written")

    # punkst's rule for an outline, on numbers: the square 1100..1400 x 3800..4050 µm
    sq = np.array([[1100, 3800], [1400, 3800], [1400, 4050], [1100, 4050], [1100, 3800]], dtype=float)

    def inside(x, y, ring=sq):
        return bool(T._inside_snapped(np.array([x]), np.array([y]), ring)[0])

    assert inside(1250, 3900) and not inside(1099.9, 3900) and not inside(1250, 4050.1)
    assert inside(1099.96, 3900) and inside(1400.04, 3900)      # within 0.05 µm of an edge: on the outline, kept
    assert inside(1100, 3800) and inside(1400.04, 4050.04)      # a corner
    assert not inside(1099.94, 3900) and not inside(1400.06, 3900)
    slant = np.array([[0, 0], [10, 0], [0, 10], [0, 0]], dtype=float)
    assert inside(5, 5, slant) and inside(2, 2, slant) and not inside(5.1, 5, slant) and not inside(8, 8, slant)
    # an edge on a multiple of 500 µm: a point in the square before it is not looked at, as in punkst
    edge = np.array([[1000, 3800], [1500, 3800], [1500, 4050], [1000, 4050], [1000, 3800]], dtype=float)
    assert not inside(999.96, 3900, edge) and inside(1000.0, 3900, edge) and inside(1500.04, 3900, edge)
    many = T._inside_snapped(np.array([1250.0, 1099.96, 1099.94, 1500.0]), np.array([3900.0] * 4), sq)
    assert many.tolist() == [True, True, False, False], many


def check_image():
    """A box of an image archive as an array: which tiles, joined, cut, row 0 at ymin, alpha kept."""
    rows = [[(10 * r + c, 100, 200, 255) for c in range(4)] for r in range(4)]     # red = 10 * row + column
    rows[0][0] = (255, 0, 0, 128)                                                   # the north-west pixel, half see-through
    path = toy_archive("img.pmtiles", tiles={(Z, X0, Y0): toy.png_tile(rows)}, tile_type=2, metadata={})
    west, north, size = T.tile_origin(Z, X0, Y0)
    px = size / 4
    a, facts = T.image(path, (west, north - size, west + 2 * size, north), px, smooth=False)
    assert a.shape == (4, 8, 4) and a.dtype == np.uint8, a.shape
    assert facts["zoom"] == Z and facts["tiles"] == 1 and facts["tile_px"] == 4 and facts["has_alpha"] is True
    assert abs(facts["um_per_px"] - px) < 1e-9 and facts["modes"] == ["RGBA"], facts
    assert a[3, 0].tolist() == [255, 0, 0, 128], "the north-west pixel is in the LAST row: row 0 is ymin"
    assert a[0, :4, 0].tolist() == [30, 31, 32, 33] and a[2, :4, 0].tolist() == [10, 11, 12, 13]
    assert (a[:, 4:, 3] == 0).all() and (a[:3, :4, 3] == 255).all(), "a tile the archive lacks stays see-through"
    # a part of the tile, enlarged: each stored pixel becomes 2 x 2
    b, _ = T.image(path, (west + px, north - 3 * px, west + 3 * px, north - px), px / 2, smooth=False)
    assert b.shape == (4, 4, 4) and b[:, :, 0].tolist() == [[21, 21, 22, 22]] * 2 + [[11, 11, 12, 12]] * 2, b[:, :, 0]
    c, _ = T.image(path, (west, north - size, west + size, north), px)
    assert c.shape == (4, 4, 4) and c[0, 1, 0] == 31, "smooth resampling at the stored size keeps the pixels"
    raises(lambda: T.image(path, (west - 9 * size, north, west - 8 * size, north + size), px),
           "No tile of img.pmtiles covers this box.")
    raises(lambda: T.image(path, (west, north - size, west + size, north), 0), "micrometres per pixel")
    raises(lambda: T.image(toy_archive("vec.pmtiles"), (west, north - size, west + size, north), px),
           "holds polygons or points, not an image.")
    bad = toy_archive("badimg.pmtiles", tiles={(Z, X0, Y0): b"not a png"}, tile_type=2, metadata={})
    raises(lambda: T.image(bad, (west, north - size, west + size, north), px), "is not a readable image.")
    assert T.image_zoom(T.open_archive(path), 1.0, 4) == Z


def main():
    try:
        for check in (check_tile_numbers, check_directory, check_archive, check_stops, check_network, check_decoder,
                      check_table, check_fixtures, check_cell_parts, check_molecules, check_image, check_script):
            check()
            print(f"  ok {check.__name__}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("test_pmtiles_read: all checks passed")


if __name__ == "__main__":
    main()
