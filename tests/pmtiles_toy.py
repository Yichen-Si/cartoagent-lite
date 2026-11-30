# Provenance: authored for cartoagent-lite 2026-11-30 (the Python reader of polygon PMTiles). Transform: author.
"""A small writer of PMTiles version 3 archives for tests: vector tiles of polygons and PNG tiles. Standard
library only. It is not a general writer: it writes what the tests of `pmtiles_read` and the fixture maker need.

    tile = vector_tile([{"name": "cells", "features": [
        {"id": 7, "attrs": {"cell_id": "a-1", "topK": 3}, "rings": [[(10, 10), (50, 10), (50, 40)]]}]}])
    write_archive(path, {(18, 131072, 131071): tile}, metadata={"vector_layers": [...]})

A ring is a list of (u, v) in tile units without the closing point. An attribute value is a str, bool, int or float
(a double), or a pair (kind, value) with kind one of "float", "double", "int", "uint", "sint", "empty".
"""

import gzip
import json
import struct
import zlib

HILBERT_BASE = lambda z: (4 ** z - 1) // 3   # noqa: E731


def varint(n):
    out = bytearray()
    while True:
        b = n & 127
        n >>= 7
        if n:
            out.append(b | 128)
        else:
            out.append(b)
            return bytes(out)


def _zigzag(n):
    return (n << 1) ^ (n >> 63)


def _field(number, wire, payload):
    if wire == 2:
        return varint(number << 3 | 2) + varint(len(payload)) + payload
    return varint(number << 3 | wire) + payload


def _value(v):
    kind = None
    if isinstance(v, tuple):
        kind, v = v
    if kind == "empty":
        return b""
    if kind == "float":
        return _field(2, 5, struct.pack("<f", v))
    if kind == "double" or (kind is None and isinstance(v, float)):
        return _field(3, 1, struct.pack("<d", v))
    if kind is None and isinstance(v, bool):
        return _field(7, 0, varint(int(v)))
    if kind == "sint":
        return _field(6, 0, varint(_zigzag(v)))
    if kind == "uint":
        return _field(5, 0, varint(v))
    if kind == "int" or (kind is None and isinstance(v, int)):
        return _field(4, 0, varint(v & ((1 << 64) - 1)))
    return _field(1, 2, str(v).encode("utf-8"))


def geometry(rings, close=True):
    """The command numbers of a polygon geometry: per ring a move, a line through the other points, a close."""
    out, x, y = [], 0, 0
    for ring in rings:
        pts = [(int(u), int(v)) for u, v in ring]
        if not pts:
            continue
        out += [1 << 3 | 1, _zigzag(pts[0][0] - x), _zigzag(pts[0][1] - y)]
        x, y = pts[0]
        if len(pts) > 1:
            out.append((len(pts) - 1) << 3 | 2)
            for u, v in pts[1:]:
                out += [_zigzag(u - x), _zigzag(v - y)]
                x, y = u, v
        if close:
            out.append(1 << 3 | 7)
    return out


def vector_tile(layers):
    """The bytes of one vector tile (not packed). A feature: {"rings": [...], "attrs": {...}, "id": int or absent,
    "type": 3 by default (1 is a point), "close": False to leave the rings open}."""
    out = b""
    for layer in layers:
        keys, values, body = [], [], b""
        for f in layer.get("features", []):
            tags = []
            for k, v in (f.get("attrs") or {}).items():
                if k not in keys:
                    keys.append(k)
                packed = _value(v)
                if packed not in values:
                    values.append(packed)
                tags += [keys.index(k), values.index(packed)]
            feat = b""
            if f.get("id") is not None:
                feat += _field(1, 0, varint(f["id"]))
            if tags:
                feat += _field(2, 2, b"".join(varint(t) for t in tags))
            feat += _field(3, 0, varint(f.get("type", 3)))
            geom = geometry(f.get("rings", []), close=f.get("close", True))
            feat += _field(4, 2, b"".join(varint(g) for g in geom))
            body += _field(2, 2, feat)
        msg = _field(15, 0, varint(2)) + _field(1, 2, layer["name"].encode("utf-8")) + body
        msg += b"".join(_field(3, 2, k.encode("utf-8")) for k in keys)
        msg += b"".join(_field(4, 2, v) for v in values)
        msg += _field(5, 0, varint(layer.get("extent", 4096)))
        out += _field(3, 2, msg)
    return out


def png_tile(rgba_rows):
    """A PNG file of 8-bit RGBA pixels: rgba_rows is a list of rows, each a list of (r, g, b, a)."""
    h, w = len(rgba_rows), len(rgba_rows[0])

    def chunk(kind, data):
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data) & 0xFFFFFFFF)

    raw = b"".join(b"\x00" + bytes(v for px in row for v in px) for row in rgba_rows)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 6, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def tile_id(z, x, y):
    d, s = 0, (1 << (z - 1)) if z > 0 else 0
    while s > 0:
        rx = 1 if (x & s) else 0
        ry = 1 if (y & s) else 0
        d += s * s * ((3 * rx) ^ ry)
        if ry == 0:
            if rx == 1:
                x, y = s - 1 - x, s - 1 - y
            x, y = y, x
        s >>= 1
    return HILBERT_BASE(z) + d


def _directory(entries):
    """entries: [(tile id, run length, length, offset)] sorted by id."""
    out = varint(len(entries))
    last = 0
    for tid, _, _, _ in entries:
        out += varint(tid - last)
        last = tid
    out += b"".join(varint(e[1]) for e in entries)
    out += b"".join(varint(e[2]) for e in entries)
    nxt = None
    for i, (_, _, length, off) in enumerate(entries):
        out += varint(0 if (i > 0 and off == nxt) else off + 1)
        nxt = off + length
    return out


def _gz(data):
    return gzip.compress(data, 9, mtime=0)


def lonlat_e7(x_um, y_um):
    """Micrometres as the header writes them: longitude and latitude times 1e7."""
    import math
    r = math.pi * 6378137.0
    lon = x_um / r * 180.0
    lat = math.degrees(2 * math.atan(math.exp(y_um / r * math.pi)) - math.pi / 2)
    return int(round(lon * 1e7)), int(round(lat * 1e7))


def write_archive(path, tiles, metadata=None, tile_type=1, pack_tiles=True, leaf_size=None, version=3,
                  internal_compression=2, tile_compression=None, bounds_um=None):
    """Write a PMTiles archive. tiles: {(z, x, y): bytes}; vector tiles are gzip-packed here unless
    pack_tiles=False (give stored bytes then). Tiles with the same bytes are stored once, and neighbours in tile-id
    order that share bytes become one entry with a run length. leaf_size: put that many entries into each leaf
    directory, with a root directory that points to the leaves. Returns the path."""
    ids = sorted((tile_id(*k), k) for k in tiles)
    blobs, where, entries = b"", {}, []
    for tid, k in ids:
        data = tiles[k]
        if tile_type == 1 and pack_tiles:
            data = _gz(data)
        if data not in where:
            where[data] = (len(blobs), len(data))
            blobs += data
        off, length = where[data]
        if entries and entries[-1][3] == off and entries[-1][0] + entries[-1][1] == tid:
            entries[-1] = (entries[-1][0], entries[-1][1] + 1, length, off)
        else:
            entries.append((tid, 1, length, off))
    pack = _gz if internal_compression == 2 else (lambda b: b)
    leaves = b""
    if leaf_size:
        root_entries = []
        for i in range(0, len(entries), leaf_size):
            leaf = pack(_directory(entries[i:i + leaf_size]))
            root_entries.append((entries[i][0], 0, len(leaf), len(leaves)))
            leaves += leaf
        root = pack(_directory(root_entries))
    else:
        root = pack(_directory(entries))
    meta = pack(json.dumps(metadata if metadata is not None else {}).encode("utf-8"))
    zooms = [k[0] for k in tiles] or [0]
    if tile_compression is None:
        tile_compression = 2 if tile_type == 1 else 1
    root_off = 127
    meta_off = root_off + len(root)
    leaf_off = meta_off + len(meta)
    data_off = leaf_off + len(leaves)
    w, s = lonlat_e7(*(bounds_um[:2] if bounds_um else (0.0, 0.0)))
    e, n = lonlat_e7(*(bounds_um[2:] if bounds_um else (1000.0, 1000.0)))
    head = b"PMTiles" + bytes([version]) + struct.pack(
        "<11Q", root_off, len(root), meta_off, len(meta), leaf_off, len(leaves), data_off, len(blobs),
        len(tiles), len(entries), len(where))
    head += bytes([1, internal_compression, tile_compression, tile_type, min(zooms), max(zooms)])
    head += struct.pack("<4i", w, s, e, n) + bytes([max(zooms)]) + struct.pack("<2i", (w + e) // 2, (s + n) // 2)
    assert len(head) == 127, len(head)
    with open(path, "wb") as fh:
        fh.write(head + root + meta + leaves + blobs)
    return path
