#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (ADR 0022 of cartoagent: punkst is the only outside program;
#   polygon PMTiles are read in Python). Transform: author, except the part "the table pmpoint writes"
#   (pmpoint_origin, pmpoint_step, load_roi, _roi_box, _inside, polygon_table), which repeats the arithmetic and the
#   rules of `pmpoint export-polygon` (github.com/seqscope/pmpoint, Apache-2.0: cmd_export_polygon_pmtiles.cpp,
#   mvt_polygons.cpp, pmt_utils.cpp, polygon.h) so that the table has the same bytes. See PROVENANCE.tsv.
"""pmtiles_read — read the polygon PMTiles of a deployed Dataset (cell outlines, hexagons) and a box of its image
PMTiles (DAPI, H&E) with Python alone.

    python3 pmtiles_read.py show ADDRESS [--json]
    python3 pmtiles_read.py polygons ADDRESS --out FILE.tsv
            [--roi FILE.geojson | --box X0,Y0,X1,Y1] [--zoom Z] [--no-vertices]

ADDRESS is an https link, an s3://bucket/key address (read without an account as
https://bucket.s3.amazonaws.com/key) or a local file. Over https only the bytes that are needed are read, with
urllib range requests, so HTTPS_PROXY and the system certificates apply. Needs the standard library and numpy.

`show` prints what the file holds: polygons or images, the zoom levels, the bounds in micrometres, the number of
tiles and the attribute names. `polygons` writes the table `pmpoint export-polygon` writes for the same region (the
same bytes): one row per stored polygon with its centre X, Y, with `Vertices` unless --no-vertices, and one column
per attribute. A polygon that reaches into several tiles has one row per tile, as in pmpoint's table.

Coordinates. A deployed Dataset stores micrometres as if they were Web-Mercator metres: a tile unit u, v of tile
X, Y at zoom z is  x = -R + X*T + u*T/extent,  y = R - Y*T - v*T/extent  with R = pi * 6378137 and T = 2R / 2**z.
`polygons`, `cells` and `hexagons` give these true values. `polygon_table` gives pmpoint's values instead, which
put every y 0.0093 µm further south: the files made from that table then stay what they were.

In Python:

    a = open_archive(ADDRESS)            # a.header, a.metadata(), a.fields(), a.tiles(zoom, box), a.read(rows)
    for piece in polygons(a, box=(x0, y0, x1, y1)): ...   # every stored polygon piece, tile by tile
    polygon_table(ADDRESS, "cells.tsv", roi_file="region.geojson")
    for cell in cells(ADDRESS, box=...): ...               # one outline per cell id
    hx = hexagons(ADDRESS, box=...)                        # one row per hexagon: centre, topK, topP, posteriors
    molecule_table(ADDRESS, "molecules.tsv", boxes=[...])  # the molecules of a point file, as punkst's table
    rgba, facts = image(ADDRESS, box, scale)               # an image archive (DAPI, H&E): the box as an array

Exit 0 done, 2 a stop with one sentence after 'error: '.
"""

from __future__ import annotations

import argparse
import gzip
import http.client
import json
import math
import os
import re
import struct
import sys
import threading
import time
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np

if __package__ in (None, ""):  # direct script invocation: put the cartoagent-lite folder on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import bookmark_file as bf  # noqa: E402

R = math.pi * 6378137.0          # half the width of the Web-Mercator world, in metres (here: micrometres)
COMPRESSION = {0: "unknown", 1: "none", 2: "gzip", 3: "brotli", 4: "zstd"}
TILE_TYPE = {0: "unknown", 1: "mvt", 2: "png", 3: "jpeg", 4: "webp", 5: "avif"}
HEADER_BYTES = 127
FIRST_READ = 16384               # PMTiles 3 keeps the header and the root directory inside the first 16 KiB
MERGE_GAP = 65536                # two tiles this close in the file are read with one request
MAX_REQUEST = 8 << 20            # the most one request asks for (a single larger tile is still one request)
BATCH_BYTES = 32 << 20           # stored tile bytes held at once when a whole zoom level is read
THREADS = 8
TRIES = 3
RETRY_WAIT = 0.5                 # seconds before the second try; doubled before the third
PER_TILE_LOOKUPS = 4096          # a box of at most this many tiles is looked up tile by tile
MAX_ZOOM = 31                    # a deeper level is a damaged header (tile ids would not fit 64 bits)
MAX_LISTED = 50_000_000          # the most tiles of one zoom level that are listed (a damaged run length)


class TilesError(RuntimeError):
    """A stop with one sentence for the user."""


# ---------------------------------------------------------------- where the bytes come from

def to_https(address):
    """An s3://bucket/key address as the https link that reads it without an account; anything else unchanged."""
    s = str(address)
    if s.startswith("s3://"):
        bucket, _, key = s[5:].partition("/")
        return f"https://{bucket}.s3.amazonaws.com/{key}"
    return s


class _Source:
    """read(start, length) -> bytes of a local file or of a link; counts the requests and the bytes."""

    def __init__(self, address, fetcher=None):
        self.address = str(address)
        self.url = to_https(self.address)
        remote = self.url.startswith(("http://", "https://"))
        self.fetcher = fetcher if fetcher is not None else (bf.http_fetcher() if remote else None)
        self.requests = 0
        self.bytes_read = 0
        self._whole = None       # the whole file, when the first read already returned all of it
        self._lock = threading.Lock()

    def _local(self, start, length):
        try:
            with open(self.url, "rb") as fh:
                fh.seek(start)
                return fh.read(length)
        except OSError as e:
            raise TilesError(f"{self.address} could not be read ({e.strerror or e}).") from None
        except (OverflowError, ValueError, MemoryError):      # an offset or a length no file can have
            raise TilesError(f"{self.address} is damaged (it points outside the file).") from None

    def _remote(self, start, length):
        last = None
        for attempt in range(TRIES):
            if attempt:
                time.sleep(RETRY_WAIT * 2 ** (attempt - 1))
            try:
                return self.fetcher(self.url, start, length)
            except bf.FetchError as e:
                last = e
                if e.status is not None and 400 <= e.status < 500 and e.status not in (408, 429):
                    break        # the answer will not change: no second try
            except http.client.HTTPException as e:      # the answer broke off half way: try again
                last = f"({type(e).__name__})"
        m = str(last)
        why = m[m.rfind("(") + 1:m.rfind(")")] if "(" in m and m.rstrip(".").endswith(")") else m
        raise TilesError(f"{self.address} could not be read ({why}).") from None

    def read(self, start, length):
        if length <= 0:
            return b""
        if self._whole is not None:
            return self._whole[start:start + length]
        data = self._remote(start, length) if self.fetcher is not None else self._local(start, length)
        with self._lock:
            self.requests += 1
            self.bytes_read += len(data)
        return data

    def first(self):
        """The first 16 KiB. A shorter answer is the whole file, which is then kept: a small file needs one read,
        also from a server that ignores byte ranges."""
        data = self.read(0, FIRST_READ)
        if len(data) < FIRST_READ:
            self._whole = data
        return data

    def exactly(self, start, length):
        data = self.read(start, length)
        if len(data) != length:
            raise TilesError(f"{self.address} is cut short ({len(data)} of {length} bytes came back).")
        return data


# ---------------------------------------------------------------- PMTiles version 3

def _varints(buf):
    """Every varint of a bytes object as a uint64 array (the bytes must be whole varints)."""
    a = np.frombuffer(buf, dtype=np.uint8)
    if a.size == 0:
        return np.zeros(0, dtype=np.uint64)
    last = a < 128
    if not last[-1]:
        raise TilesError("a number is cut off")
    if last.all():
        return a.astype(np.uint64)
    starts = np.flatnonzero(np.concatenate(([True], last[:-1])))
    place = np.arange(a.size) - np.repeat(starts, np.diff(np.append(starts, a.size)))
    if int(place.max()) > 9:
        raise TilesError("a number is too long")
    return np.add.reduceat((a & 127).astype(np.uint64) << (7 * place).astype(np.uint64), starts)


def parse_directory(buf):
    """(tile id, run length, length, offset) int64 arrays of one directory (already unpacked). A run length of 0
    marks an entry that points to a leaf directory."""
    v = _varints(buf)
    n = int(v[0]) if v.size else -1
    if n < 0 or v.size != 1 + 4 * n:
        raise TilesError("the entry count does not fit")
    v = v.astype(np.int64)
    ids = np.cumsum(v[1:1 + n])
    runs, lens, raw = v[1 + n:1 + 2 * n], v[1 + 2 * n:1 + 3 * n], v[1 + 3 * n:1 + 4 * n]
    # a stored offset of 0 means "right after the entry before"; any other value is the offset plus one
    anchor = np.maximum.accumulate(np.where(raw != 0, np.arange(n), 0))
    before = np.concatenate(([0], np.cumsum(lens)[:-1])) if n else np.zeros(0, dtype=np.int64)
    offs = raw[anchor] - 1 + before - before[anchor]
    if n and int(offs.min()) < 0:
        raise TilesError("an offset is negative")
    return ids, runs, lens, offs


def zoom_base(zoom):
    """The tile id of tile 0, 0 of a zoom level; the ids of the level are base .. base + 4**zoom - 1."""
    return (4 ** zoom - 1) // 3


def zxy_to_id(zoom, x, y):
    """The PMTiles tile id of one tile: the levels one after another, each along a Hilbert curve."""
    d, s = 0, (1 << (zoom - 1)) if zoom > 0 else 0
    while s > 0:
        rx = 1 if (x & s) else 0
        ry = 1 if (y & s) else 0
        d += s * s * ((3 * rx) ^ ry)
        if ry == 0:
            if rx == 1:
                x, y = s - 1 - x, s - 1 - y
            x, y = y, x
        s >>= 1
    return zoom_base(zoom) + d


def ids_to_xy(zoom, ids):
    """Arrays x, y of the tiles with these ids, all of one zoom level (the inverse of zxy_to_id)."""
    t = np.asarray(ids, dtype=np.int64) - zoom_base(zoom)
    x = np.zeros(t.shape, dtype=np.int64)
    y = np.zeros(t.shape, dtype=np.int64)
    s = 1
    for _ in range(zoom):
        rx = (t >> 1) & 1
        ry = (t ^ rx) & 1
        turn = ry == 0
        flip = turn & (rx == 1)
        x = np.where(flip, s - 1 - x, x)
        y = np.where(flip, s - 1 - y, y)
        x, y = np.where(turn, y, x), np.where(turn, x, y)
        x = x + s * rx
        y = y + s * ry
        t = t >> 2
        s <<= 1
    return x, y


def lonlat_to_um(lon, lat):
    """The header's bounds are written as longitude and latitude; this gives them back in micrometres."""
    lat = min(max(lat, -89.9999), 89.9999)
    return R * lon / 180.0, R / math.pi * math.log(math.tan(math.pi / 4 + math.radians(lat) / 2))


def tile_range(zoom, box):
    """(x0, y0, x1, y1): the tile numbers that meet a box (xmin, ymin, xmax, ymax in µm)."""
    xmin, ymin, xmax, ymax = (float(v) for v in box)
    size = 2 * R / 2 ** zoom
    top = 2 ** zoom - 1

    def number(v):
        return min(max(int(math.floor(v)), 0), top)

    return number((xmin + R) / size), number((R - ymax) / size), number((xmax + R) / size), number((R - ymin) / size)


def tile_origin(zoom, x, y):
    """(x of the west edge, y of the north edge, tile size) in µm."""
    size = 2 * R / 2 ** zoom
    return x * size - R, R - y * size, size


def _check_box(box):
    try:
        b = tuple(float(v) for v in box)
    except (TypeError, ValueError):
        b = ()
    if len(b) != 4 or not all(math.isfinite(v) for v in b) or b[0] >= b[2] or b[1] >= b[3]:
        raise TilesError("A box is four numbers xmin,ymin,xmax,ymax in micrometres with xmin < xmax and ymin < ymax.")
    return b


class Archive:
    """One PMTiles archive. `header` is a dict; `metadata()`, `fields()`, `tiles()` and `read()` do the reading."""

    def __init__(self, address, fetcher=None, threads=THREADS):
        self.source = _Source(address, fetcher)
        self.address = self.source.address
        self.threads = threads
        head = self.source.first()
        if len(head) < HEADER_BYTES or head[:7] != b"PMTiles" or head[7] != 3:
            raise TilesError(f"{self.address} is not a PMTiles version 3 archive.")
        (self._root_off, self._root_len, self._meta_off, self._meta_len, self._leaf_off, self._leaf_len,
         self._data_off, self._data_len, addressed, entries, contents) = struct.unpack("<11Q", head[8:96])
        self.internal_compression = COMPRESSION.get(head[97], str(head[97]))
        self.tile_compression = COMPRESSION.get(head[98], str(head[98]))
        self.tile_type = TILE_TYPE.get(head[99], str(head[99]))
        self.min_zoom, self.max_zoom = head[100], head[101]
        if self.min_zoom > self.max_zoom or self.max_zoom > MAX_ZOOM:
            raise TilesError(f"{self.address} is damaged (its header gives zoom {self.min_zoom} to {self.max_zoom}).")
        w, s, e, n = (v / 1e7 for v in struct.unpack("<4i", head[102:118]))
        self.header = {
            "version": 3, "tile_type": self.tile_type, "tile_compression": self.tile_compression,
            "internal_compression": self.internal_compression, "min_zoom": self.min_zoom, "max_zoom": self.max_zoom,
            "bounds_um": [*lonlat_to_um(w, s), *lonlat_to_um(e, n)], "clustered": bool(head[96]),
            "addressed_tiles": addressed, "tile_entries": entries, "tile_contents": contents,
            "root_directory_bytes": self._root_len, "leaf_directory_bytes": self._leaf_len,
            "metadata_bytes": self._meta_len, "tile_data_bytes": self._data_len,
        }
        self._head = head
        self._meta = None
        self._leaves = {}
        self._root = self._directory(self._part(self._root_off, self._root_len))

    requests = property(lambda self: self.source.requests)
    bytes_read = property(lambda self: self.source.bytes_read)

    def _part(self, off, length):
        if off + length <= len(self._head):
            return self._head[off:off + length]
        return self.source.exactly(off, length)

    def _unpack(self, data, how):
        if how in ("brotli", "zstd"):
            raise TilesError(f"{self.address} is compressed with {how}, which is not read (only gzip or none).")
        if how == "gzip" or (how != "none" and data[:2] == b"\x1f\x8b"):
            try:
                return gzip.decompress(data)
            except (OSError, EOFError, zlib.error):
                raise TilesError(f"{self.address} is damaged (a gzip part does not unpack).") from None
        return data

    def _directory(self, raw):
        try:
            return parse_directory(self._unpack(raw, self.internal_compression))
        except TilesError as e:
            if str(e).startswith(self.address):
                raise
            raise TilesError(f"{self.address} is damaged (in a directory {e}).") from None

    def metadata(self):
        """The archive's own description (a dict; {} when it has none). `vector_layers` is always a list."""
        if self._meta is None:
            raw = self._part(self._meta_off, self._meta_len) if self._meta_len else b""
            try:
                m = json.loads(self._unpack(raw, self.internal_compression).decode("utf-8")) if raw else {}
                if isinstance(m.get("vector_layers"), str):
                    m["vector_layers"] = json.loads(m["vector_layers"])
            except (ValueError, AttributeError):
                raise TilesError(f"{self.address} is damaged (its metadata is not JSON).") from None
            self._meta = m
        return self._meta

    def fields(self):
        """{attribute name: type} of the first vector layer, as the metadata lists them ({} for images)."""
        layers = self.metadata().get("vector_layers") or []
        f = layers[0].get("fields") if layers and isinstance(layers[0], dict) else None
        return dict(f) if isinstance(f, dict) else {}

    def zoom(self, zoom=None):
        """The zoom level to read: the deepest one, or the one asked for when the archive holds it."""
        if zoom is None:
            return self.max_zoom
        z = int(zoom)
        if not self.min_zoom <= z <= self.max_zoom:
            raise TilesError(f"{self.address} has no zoom {z}; it holds zoom {self.min_zoom} to {self.max_zoom}.")
        return z

    def _leaf(self, off, length):
        key = (off, length)
        leaf = self._leaves.get(key)
        if leaf is None:
            leaf = self._leaves[key] = self._directory(self.source.exactly(self._leaf_off + off, length))
        return leaf

    def _find(self, tile_id):
        """(offset, length) of one tile inside the tile data, or None when the archive has no such tile."""
        d = self._root
        for _ in range(5):
            ids, runs, lens, offs = d
            i = int(np.searchsorted(ids, tile_id, side="right")) - 1
            if i < 0:
                return None
            run = int(runs[i])
            if run == 0:
                d = self._leaf(int(offs[i]), int(lens[i]))
                continue
            return (int(offs[i]), int(lens[i])) if tile_id - int(ids[i]) < run else None
        raise TilesError(f"{self.address} is damaged (its directories are nested too deep).")

    def _walk(self, lo, hi):
        """Every tile with lo <= id < hi: arrays id, offset, length, in the order of the ids."""
        parts = []

        def walk(d, depth):
            if depth > 4:
                raise TilesError(f"{self.address} is damaged (its directories are nested too deep).")
            ids, runs, lens, offs = d
            i0 = max(int(np.searchsorted(ids, lo, side="right")) - 1, 0)
            i1 = int(np.searchsorted(ids, hi, side="left"))
            ids, runs, lens, offs = ids[i0:i1], runs[i0:i1], lens[i0:i1], offs[i0:i1]
            leaf = runs == 0
            first = np.maximum(ids, lo)
            count = np.where(leaf, 0, np.minimum(ids + runs, hi) - first)
            keep = count > 0
            if keep.any():
                c = count[keep]
                if int(c.sum()) > MAX_LISTED:
                    raise TilesError(f"{self.address} is damaged (a directory lists more than {MAX_LISTED} tiles "
                                     "at one zoom level).")
                start = np.repeat(first[keep], c)
                step = np.arange(int(c.sum())) - np.repeat(np.cumsum(c) - c, c)
                parts.append((start + step, np.repeat(offs[keep], c), np.repeat(lens[keep], c)))
            leaves = [(int(o), int(n)) for o, n in zip(offs[leaf].tolist(), lens[leaf].tolist())]
            if len(leaves) > 1 and self.source.fetcher is not None:
                with ThreadPoolExecutor(self.threads) as pool:
                    loaded = list(pool.map(lambda a: self._leaf(*a), leaves))
            else:
                loaded = [self._leaf(*a) for a in leaves]
            for d2 in loaded:
                walk(d2, depth + 1)

        walk(self._root, 0)
        if not parts:
            z = np.zeros(0, dtype=np.int64)
            return z, z, z
        ids, offs, lens = (np.concatenate(p) for p in zip(*parts))
        order = np.argsort(ids, kind="stable")
        return ids[order], offs[order], lens[order]

    def tiles(self, zoom=None, box=None):
        """The tiles of one zoom level (default: the deepest) that meet a box (xmin, ymin, xmax, ymax in µm;
        None: all of them): an int64 array with one row x, y, offset, length per tile, in the order of the
        archive's tile ids. A tile the archive does not hold has no row."""
        z = self.zoom(zoom)
        lo = zoom_base(z)
        if box is not None:
            x0, y0, x1, y1 = tile_range(z, _check_box(box))
            if (x1 - x0 + 1) * (y1 - y0 + 1) <= PER_TILE_LOOKUPS:
                found = []
                for x in range(x0, x1 + 1):
                    for y in range(y0, y1 + 1):
                        tid = zxy_to_id(z, x, y)
                        hit = self._find(tid)
                        if hit is not None:
                            found.append((tid, x, y, hit[0], hit[1]))
                found.sort()
                return np.array([r[1:] for r in found], dtype=np.int64).reshape(-1, 4)
        ids, offs, lens = self._walk(lo, lo + 4 ** z)
        x, y = ids_to_xy(z, ids)
        rows = np.stack([x, y, offs, lens], axis=1) if ids.size else np.zeros((0, 4), dtype=np.int64)
        if box is not None:
            rows = rows[(x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)]
        return rows

    def _spans(self, spans):
        """{(offset, length): stored bytes} of tiles; tiles close together in the file share one request."""
        groups, cur = [], None
        for o, n in sorted(set(spans)):
            if cur is not None and o - cur[1] <= MERGE_GAP and max(cur[1], o + n) - cur[0] <= MAX_REQUEST:
                cur[1] = max(cur[1], o + n)
                cur[2].append((o, n))
            else:
                cur = [o, o + n, [(o, n)]]
                groups.append(cur)

        def load(g):
            data = self.source.exactly(self._data_off + g[0], g[1] - g[0])
            return [((o, n), data[o - g[0]:o - g[0] + n]) for o, n in g[2]]

        out = {}
        if len(groups) > 1 and self.source.fetcher is not None:
            with ThreadPoolExecutor(self.threads) as pool:
                for part in pool.map(load, groups):
                    out.update(part)
        else:
            for g in groups:
                out.update(load(g))
        return out

    def _tile_bytes(self, stored, raw):
        if raw or self.tile_type != "mvt":
            return stored
        return self._unpack(stored, self.tile_compression)

    def read(self, rows, raw=False):
        """The tiles of `tiles()` rows as a list of bytes in the same order: vector tiles unpacked (raw=True: as
        stored), image tiles as the image file. Everything is held at once; `read_each` is the one for many."""
        rows = np.asarray(rows, dtype=np.int64).reshape(-1, 4).tolist()
        got = self._spans([(o, n) for _, _, o, n in rows])
        return [self._tile_bytes(got[(o, n)], raw) for _, _, o, n in rows]

    def read_each(self, rows, raw=False, batch_bytes=None):
        """Yield (x, y, bytes) for `tiles()` rows, in their order, while holding at most about `batch_bytes` of
        stored tiles (default BATCH_BYTES): the way to read a whole zoom level with modest memory."""
        rows = np.asarray(rows, dtype=np.int64).reshape(-1, 4).tolist()
        limit = BATCH_BYTES if batch_bytes is None else batch_bytes
        i = 0
        while i < len(rows):
            j, size = i, 0
            while j < len(rows) and (j == i or size + rows[j][3] <= limit):
                size += rows[j][3]
                j += 1
            got = self._spans([(o, n) for _, _, o, n in rows[i:j]])
            for x, y, o, n in rows[i:j]:
                yield x, y, self._tile_bytes(got[(o, n)], raw)
            del got
            i = j


def open_archive(address, fetcher=None):
    """Open a PMTiles archive: an https link, an s3:// address or a local path (an Archive is returned as it is).
    `fetcher(url, start, length) -> bytes` replaces the network read (tests; `bookmark_file.http_fetcher` is the
    default). One read of the first 16 KiB gives the header, the root directory and usually the metadata."""
    if isinstance(address, Archive):
        return address
    return Archive(address, fetcher)


# ---------------------------------------------------------------- vector tiles

def _messages(buf, pos, end):
    """Yield (field number, wire type, value) of one protobuf message; a length-delimited or fixed value comes
    as (start, end) into `buf`."""
    while pos < end:
        key = shift = 0
        while True:
            b = buf[pos]
            pos += 1
            key |= (b & 127) << shift
            if b < 128:
                break
            shift += 7
        wire = key & 7
        if wire == 0 or wire == 2:
            v = shift = 0
            while True:
                b = buf[pos]
                pos += 1
                v |= (b & 127) << shift
                if b < 128:
                    break
                shift += 7
            if wire == 0:
                yield key >> 3, 0, v
            else:
                if pos + v > end:
                    raise IndexError
                yield key >> 3, 2, (pos, pos + v)
                pos += v
        elif wire == 5 or wire == 1:
            size = 4 if wire == 5 else 8
            if pos + size > end:
                raise IndexError
            yield key >> 3, wire, (pos, pos + size)
            pos += size
        else:
            raise IndexError


def _value(buf, start, end):
    """One attribute value of a vector tile: str, float, int or bool (None for an empty value)."""
    out = None
    for f, _, v in _messages(buf, start, end):
        if f == 1:
            out = buf[v[0]:v[1]].decode("utf-8", "replace")
        elif f == 2:
            out = float(struct.unpack_from("<f", buf, v[0])[0])
        elif f == 3:
            out = struct.unpack_from("<d", buf, v[0])[0]
        elif f == 4:
            out = v - (1 << 64) if v >= (1 << 63) else v
        elif f == 5:
            out = v
        elif f == 6:
            out = (v >> 1) ^ -(v & 1)
        elif f == 7:
            out = bool(v)
    return out


def decode_tile(buf):
    """The layers of one unpacked vector tile, in the order of their names: dicts with `name`, `extent`, `keys`,
    `values` and `features`, a list of (feature id or None, geometry type, tags, geometry). Type 3 is a polygon;
    tags are pairs of an index into keys and one into values; `rings` reads a geometry."""
    layers = []
    try:
        for f, wire, v in _messages(buf, 0, len(buf)):
            if f != 3 or wire != 2:
                continue
            name, extent, keys, values, feats = "", 4096, [], [], []
            for lf, lw, lv in _messages(buf, v[0], v[1]):
                if lf == 2 and lw == 2:
                    fid, kind, tags, geom = None, 0, [], []
                    for ff, fw, fv in _messages(buf, lv[0], lv[1]):
                        if ff == 4 and fw == 2:
                            geom = _varints(buf[fv[0]:fv[1]]).tolist()
                        elif ff == 2 and fw == 2:
                            tags = _varints(buf[fv[0]:fv[1]]).tolist()
                        elif ff == 3:
                            kind = fv
                        elif ff == 1:
                            fid = fv
                    feats.append((fid, kind, tags, geom))
                elif lf == 3 and lw == 2:
                    keys.append(buf[lv[0]:lv[1]].decode("utf-8", "replace"))
                elif lf == 4 and lw == 2:
                    values.append(_value(buf, lv[0], lv[1]))
                elif lf == 1 and lw == 2:
                    name = buf[lv[0]:lv[1]].decode("utf-8", "replace")
                elif lf == 5 and lw == 0:
                    extent = lv
            layers.append({"name": name, "extent": extent or 4096, "keys": keys, "values": values,
                           "features": feats})
    except (IndexError, TypeError, struct.error, TilesError):
        raise TilesError("a vector tile is damaged") from None
    layers.sort(key=lambda ly: ly["name"])
    return layers


def rings(geom):
    """The rings of one polygon geometry: a list of flat lists [u0, v0, u1, v1, ...] of whole tile units (v grows to
    the south). A ring that the tile closes repeats its first point as its last."""
    out, ring = [], []
    x = y = 0
    i, n = 0, len(geom)
    try:
        while i < n:
            cmd, count = geom[i] & 7, geom[i] >> 3
            i += 1
            if cmd == 7:                         # close: back to the first point
                if ring:
                    ring += ring[:2]
                continue
            if cmd not in (1, 2):
                raise IndexError
            for _ in range(count):
                a, b = geom[i], geom[i + 1]
                i += 2
                x += (a >> 1) ^ -(a & 1)
                y += (b >> 1) ^ -(b & 1)
                if cmd == 1 and ring:            # a move starts the next ring
                    out.append(ring)
                    ring = []
                ring += (x, y)
    except IndexError:
        raise TilesError("a vector tile is damaged") from None
    if ring:
        out.append(ring)
    return out


def ring_area(ring):
    """The signed area of a closed ring given as an (n, 2) array (the shoelace sum). With y up, as in `polygons`,
    an outer ring of a vector tile is negative and a hole positive."""
    r = np.asarray(ring, dtype=np.float64)
    x, y = r[:-1, 0], r[:-1, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _need_polygons(archive):
    if archive.tile_type != "mvt":
        raise TilesError(f"{archive.address} holds {archive.tile_type} tiles, not polygons.")


def _decode(archive, data):
    try:
        return decode_tile(data)
    except TilesError as e:
        raise TilesError(f"{archive.address} is damaged ({e}).") from None


def _south_first(rows):
    """Tile rows column by column from west to east, and in a column from south to north: the order in which
    pmpoint walks the tiles, used by every reader here so that "the first copy" means the same everywhere."""
    rows = np.asarray(rows, dtype=np.int64).reshape(-1, 4)
    return rows[np.lexsort((-rows[:, 1], rows[:, 0]))]


def polygons(archive, box=None, zoom=None):
    """Yield every polygon piece of the tiles that meet `box` (µm; None: all) at `zoom` (default: the deepest), one
    tile at a time: {"tile": (x, y), "zoom", "layer", "id": feature id or None, "attrs": {name: value},
    "rings": [(n, 2) float arrays in µm, closed], "units": [(n, 2) int arrays in tile units], "extent"}.

    Nothing is merged or left out: a polygon that reaches into several tiles comes once per tile (a cell whole each
    time; a hexagon cut at the tile edge plus a margin), and a piece may lie outside the box."""
    archive = open_archive(archive)
    _need_polygons(archive)
    z = archive.zoom(zoom)
    for x, y, data in archive.read_each(_south_first(archive.tiles(z, box))):
        ox, oy, size = tile_origin(z, x, y)
        for layer in _decode(archive, data):
            step = size / layer["extent"]
            keys, values = layer["keys"], layer["values"]
            for fid, kind, tags, geom in layer["features"]:
                if kind != 3:
                    continue
                try:
                    units = [np.array(r, dtype=np.int64).reshape(-1, 2) for r in rings(geom)]
                    attrs = {keys[tags[i]]: values[tags[i + 1]] for i in range(0, len(tags) - 1, 2)}
                except (TilesError, IndexError, ValueError):
                    raise TilesError(f"{archive.address} is damaged (a vector tile is damaged).") from None
                if not units:
                    continue
                um = []
                for u in units:
                    a = np.empty(u.shape, dtype=np.float64)
                    a[:, 0] = ox + step * u[:, 0]
                    a[:, 1] = oy - step * u[:, 1]
                    um.append(a)
                yield {"tile": (x, y), "zoom": z, "layer": layer["name"], "id": fid, "attrs": attrs, "rings": um,
                       "units": units, "extent": layer["extent"]}


def _meets(ring, box):
    return box is None or not (ring[:, 0].max() < box[0] or ring[:, 0].min() > box[2]
                               or ring[:, 1].max() < box[1] or ring[:, 1].min() > box[3])


CELL_ID_FIELDS = ("cell_id", "barcode")


def outer_rings(rings):
    """The outer rings of one polygon (rings as `polygons` gives them), largest first: the rings of negative area
    (ring_area), or every ring when none is negative. A cell made of pieces that do not touch (a SpaceRanger cell
    with a lone 2 µm bin) has several; a hole is left out."""
    area = [ring_area(r) for r in rings]
    keep = [i for i, a in enumerate(area) if a < 0] or list(range(len(rings)))
    return [rings[i] for i in sorted(keep, key=lambda i: area[i] if area[i] < 0 else -area[i])]


def cells(archive, box=None, zoom=None, id_field=None):
    """Yield one outline per cell: {"id", "ring": its largest outer ring, an (n, 2) float array in µm, closed,
    "parts": its outer rings, largest first (outer_rings), "rings": all its rings as stored, "attrs": every
    attribute, for example its label `topK`}.

    A cell is stored whole in every tile it touches (the copies can differ by one tile unit, 0.04 µm at zoom
    18); the first copy is taken. The id is the attribute `cell_id`,
    else `barcode` (or `id_field`). With a box, the cells whose bounding box meets it. A cell stored as several
    pieces that do not touch is one cell with several parts (pmpoint export-polygon leaves such a cell out)."""
    archive = open_archive(archive)
    _need_polygons(archive)
    names = archive.fields()
    field = id_field or next((f for f in CELL_ID_FIELDS if f in names), None)
    if field is None or (names and field not in names):
        raise TilesError(f"{archive.address} has no cell id (an attribute {' or '.join(CELL_ID_FIELDS)}).")
    box = None if box is None else _check_box(box)
    seen = set()
    for p in polygons(archive, box, zoom):
        cid = p["attrs"].get(field)
        if cid is None or cid in seen or not any(_meets(r, box) for r in p["rings"]):
            continue
        seen.add(cid)
        parts = outer_rings(p["rings"])
        yield {"id": cid, "ring": parts[0], "parts": parts, "rings": p["rings"], "attrs": p["attrs"]}


def hexagons(archive, box=None, zoom=None, pieces=False):
    """The hexagons of a factor model's hexagon file, one row each, as a dict of arrays: `id` (the feature id),
    `x`, `y` (the centre in µm, from the attributes `lon` and `lat`), `topK`, `topP`, `factors` (the names of the
    posterior columns, in number order) and `P` (rows x factors, float32; a posterior the file leaves out, a small
    one, is 0).

    A hexagon is cut at each tile edge and its pieces share one feature id; a hexagon is counted once. With a box,
    the hexagons with a piece whose bounding box meets it. pieces=True adds `pieces`, a list of (row, ring) with the
    ring an (n, 2) float array in µm, closed: what to fill when the hexagons are drawn (every stored piece that
    meets the box, so the cuts do not show)."""
    archive = open_archive(archive)
    _need_polygons(archive)
    names = archive.fields()
    if not {"lon", "lat", "topK"} <= set(names):
        raise TilesError(f"{archive.address} is not a hexagon file of a factor model (it lacks lon, lat or topK).")
    factors = sorted((n for n in names if n.isdigit()), key=int)
    box = None if box is None else _check_box(box)
    row_of, ids, cols, drawn = {}, [], [], []
    for p in polygons(archive, box, zoom):
        a = p["attrs"]
        hit = [r for r in p["rings"] if _meets(r, box)]
        if not hit or a.get("lon") is None or a.get("lat") is None:
            continue
        key = p["id"] if p["id"] is not None else (a["lon"], a["lat"])
        row = row_of.get(key)
        if row is None:
            row = row_of[key] = len(ids)
            ids.append(p["id"] if p["id"] is not None else -1)
            cols.append(np.array([a["lon"], a["lat"], a.get("topK", -1), a.get("topP", "nan")]
                                 + [a.get(f, 0.0) for f in factors], dtype=np.float64))
        if pieces:
            drawn.extend((row, r) for r in hit)
    t = np.vstack(cols) if cols else np.zeros((0, 4 + len(factors)))
    out = {"id": np.array(ids, dtype=np.int64), "x": t[:, 0], "y": t[:, 1], "topK": t[:, 2].astype(np.int32),
           "topP": t[:, 3].astype(np.float32), "factors": factors, "P": t[:, 4:].astype(np.float32)}
    if pieces:
        out["pieces"] = drawn
    return out


# ---------------------------------------------------------------- image tiles

def _need_images(archive):
    if archive.tile_type == "mvt":
        raise TilesError(f"{archive.address} holds polygons or points, not an image.")


def image_zoom(archive, scale, tile_px):
    """The zoom level an image of `scale` µm per pixel is read from: the coarsest level whose own pixels are at
    least as fine, else the deepest level."""
    for z in range(archive.min_zoom, archive.max_zoom + 1):
        if 2 * R / 2 ** z / tile_px <= float(scale) * (1 + 1e-9):
            return z
    return archive.max_zoom


def image(archive, box, scale, smooth=True, zoom=None):
    """The picture of a box of an image archive (DAPI, H&E, a ready factor picture) as an array.

    box: (xmin, ymin, xmax, ymax) in µm; scale: µm per pixel of the array. Returns (rgba, facts): rgba is uint8 of
    shape (H, W, 4) with W = (xmax - xmin) / scale, H likewise, and ROW 0 AT ymin (y runs down the array, the
    orientation of cartoagent_lite.maps; the tiles themselves run north to south). The alpha of the tiles is
    kept; a tile the archive does not hold stays see-through (alpha 0). The tiles of one zoom level are read
    (image_zoom, or `zoom`), joined, and resampled once: smooth=True for a photograph, smooth=False (the nearest
    stored pixel) for a picture whose colours are labels. facts: zoom, tiles, tile_px, um_per_px (of the stored
    pixels), modes (the tiles' own colour forms, 'RGBA' or 'RGB' ...) and has_alpha (some tile carries
    transparency). Needs Pillow (it comes with matplotlib)."""
    try:
        from PIL import Image
    except ImportError:
        raise TilesError("Reading an image needs the Python package Pillow; install it with: python3 -m pip "
                         "install pillow") from None
    import io
    archive = open_archive(archive)
    _need_images(archive)
    xmin, ymin, xmax, ymax = _check_box(box)
    if not float(scale) > 0:
        raise TilesError("The scale of an image is micrometres per pixel, a number above 0.")
    width, height = int(round((xmax - xmin) / scale)), int(round((ymax - ymin) / scale))
    if width < 1 or height < 1:
        raise TilesError("The box is smaller than one pixel at this scale.")
    name = str(archive.address).rsplit("/", 1)[-1]

    def decode(data):
        try:
            return Image.open(io.BytesIO(data))
        except Exception:     # noqa: BLE001 - any tile Pillow cannot open
            raise TilesError(f"{name} holds a tile that is not a readable image.") from None

    probe = archive.tiles(archive.max_zoom, (xmin, ymin, xmax, ymax))
    if not len(probe):
        raise TilesError(f"No tile of {name} covers this box.")
    tile_px = decode(archive.read(probe[:1])[0]).size[0]
    z = archive.zoom(zoom) if zoom is not None else image_zoom(archive, scale, tile_px)
    rows = probe if z == archive.max_zoom else archive.tiles(z, (xmin, ymin, xmax, ymax))
    x0, y0, x1, y1 = tile_range(z, (xmin, ymin, xmax, ymax))
    canvas = np.zeros(((y1 - y0 + 1) * tile_px, (x1 - x0 + 1) * tile_px, 4), dtype=np.uint8)
    modes = set()
    for (tx, ty, _, _), data in zip(np.asarray(rows).tolist(), archive.read(rows)):
        im = decode(data)
        modes.add(im.mode)
        t = np.asarray(im.convert("RGBA"))
        if t.shape[:2] != (tile_px, tile_px):
            raise TilesError(f"{name} holds tiles of different sizes, which is not read.")
        canvas[(ty - y0) * tile_px:(ty - y0 + 1) * tile_px, (tx - x0) * tile_px:(tx - x0 + 1) * tile_px] = t
    west, north, size = tile_origin(z, x0, y0)
    k = tile_px / size
    cut = ((xmin - west) * k, (north - ymax) * k, (xmax - west) * k, (north - ymin) * k)
    out = Image.fromarray(canvas, "RGBA").resize((width, height), Image.LANCZOS if smooth else Image.NEAREST,
                                                 box=cut)
    facts = {"zoom": int(z), "tiles": int(len(rows)), "tile_px": int(tile_px), "um_per_px": size / tile_px,
             "modes": sorted(modes),
             "has_alpha": any(m in ("RGBA", "LA", "PA") or m.endswith("A") for m in modes)}
    return np.asarray(out)[::-1].copy(), facts


# ---------------------------------------------------------------- the table pmpoint writes

PMPOINT_BOUND = 20037508.3428          # pmpoint's rounded half-width of the world (pmt_utils.h)
PMPOINT_DROPPED = ("lat", "lon")       # attributes pmpoint leaves out of the table
_TINY = sys.float_info.min             # pmpoint starts the largest x and y of an ROI at this value, not at -inf


def pmpoint_origin(zoom, x, y):
    """(x of the west edge, y of the north edge) of a tile as pmpoint computes them. Its north edge is one part in
    2**32 of the world (0.0093 µm) south of the true one."""
    shift = 32 - zoom if zoom else 0
    ox = float((int(x) << shift) - (1 << 31)) * math.pi * 6378137.0 / float(1 << 31)
    oy = float((1 << 32) - 1 - (int(y) << shift) - (1 << 31)) * math.pi * 6378137.0 / float(1 << 31)
    return ox, oy


def pmpoint_step(zoom):
    """The size of one tile unit as pmpoint computes it (for tiles of 4096 units)."""
    return 2 * PMPOINT_BOUND / float(1 << (zoom + 12))


def pmpoint_text(value):
    """One attribute value as pmpoint prints it: text as it is, whole numbers plainly, other numbers with six
    decimals, and `NA` for an empty text."""
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return "%f" % value
    return str(value) or "NA"


def table_fields(archive):
    """The attribute columns of the table: the names the metadata lists, in text order, without lat and lon."""
    return sorted(k for k in open_archive(archive).fields() if k not in PMPOINT_DROPPED)


def load_roi(path):
    """The outer rings of a GeoJSON file of regions (a FeatureCollection or one Feature of Polygons and
    MultiPolygons, in µm) as (n, 2) float arrays, read as pmpoint reads them; a hole is a stop."""
    try:
        with open(path, encoding="utf-8") as fh:
            doc = json.load(fh)
    except (OSError, ValueError) as e:
        raise TilesError(f"{path} could not be read as GeoJSON ({getattr(e, 'strerror', None) or e}).") from None
    bad = TilesError(f"{path} is not a GeoJSON file of Polygon or MultiPolygon regions.")
    if isinstance(doc, dict) and "type" not in doc and "geometry" in doc:
        doc = doc["geometry"]
    if not isinstance(doc, dict) or doc.get("type") not in ("FeatureCollection", "Feature"):
        raise bad
    feats = doc.get("features") if doc["type"] == "FeatureCollection" else [doc]
    out = []
    try:
        for f in feats:
            g = f["geometry"]
            kind, coords = g["type"], g["coordinates"]
            if kind not in ("Polygon", "MultiPolygon"):
                raise bad
            for poly in ([coords] if kind == "Polygon" else coords):
                if len(poly) != 1:
                    raise TilesError(f"{path} has a region with a hole, which is not read; give regions without "
                                     f"holes.")
                ring = np.array([[float(p[0]), float(p[1])] for p in poly[0]], dtype=np.float64)
                if ring.shape[0] < 1:
                    raise bad
                out.append(ring)
    except (KeyError, TypeError, ValueError, IndexError):
        raise bad from None
    if not out:
        raise TilesError(f"{path} holds no region.")
    return out


def _roi_box(ring):
    """pmpoint's bounding box of an ROI ring (its largest x and y never fall below a tiny positive number)."""
    return (float(ring[:, 0].min()), float(ring[:, 1].min()),
            max(float(ring[:, 0].max()), _TINY), max(float(ring[:, 1].max()), _TINY))


def _inside(px, py, ring):
    """Which points lie inside an ROI ring: pmpoint's crossing test, with its arithmetic."""
    inside = np.zeros(px.shape, dtype=bool)
    xs, ys = ring[:, 0].tolist(), ring[:, 1].tolist()
    j = len(xs) - 1
    with np.errstate(divide="ignore", invalid="ignore"):
        for i in range(len(xs)):
            xi, yi, xj, yj = xs[i], ys[i], xs[j], ys[j]
            if yi != yj:
                cross = ((yi > py) != (yj > py)) & (px < (xj - xi) * (py - yi) / (yj - yi) + xi)
                inside ^= cross
            j = i
    return inside


_VERTEX_FORMATS = {}


def _vertex_format(n):
    f = _VERTEX_FORMATS.get(n)
    if f is None:
        f = _VERTEX_FORMATS[n] = "[" + ",".join(["[%.3f,%.3f]"] * n) + "]"
    return f


def _tile_rows(archive, zoom, x, y, data, columns, roi, vertices):
    """The lines pmpoint writes for one tile."""
    column_of = {c: i for i, c in enumerate(columns)}
    kept_units, sizes, texts = [], [], []
    for layer in _decode(archive, data):
        keys = [column_of.get(k, -1) for k in layer["keys"]]
        values = [pmpoint_text(v) for v in layer["values"]]
        for _, kind, tags, geom in layer["features"]:
            if kind != 3:
                raise TilesError(f"{archive.address} holds points or lines, not only polygons.")
            try:
                rs = rings(geom)
            except TilesError as e:
                raise TilesError(f"{archive.address} is damaged ({e}).") from None
            if len(rs) != 1:                 # pmpoint leaves out a polygon with a hole or with several parts
                continue
            ring = rs[0]
            if len(ring) < 4 or ring[:2] != ring[-2:]:
                raise TilesError(f"{archive.address} holds a polygon that is not closed.")
            row = ["NA"] * len(columns)
            try:
                for i in range(0, len(tags) - 1, 2):
                    c = keys[tags[i]]
                    if c >= 0:
                        row[c] = values[tags[i + 1]]
            except IndexError:
                raise TilesError(f"{archive.address} is damaged (a vector tile is damaged).") from None
            kept_units.append(ring)
            sizes.append(len(ring) // 2)
            texts.append(row)
    if not sizes:
        return []
    units = np.array([v for ring in kept_units for v in ring], dtype=np.float64).reshape(-1, 2)
    ox, oy = pmpoint_origin(zoom, x, y)
    step = pmpoint_step(zoom)
    gx = ox + step * units[:, 0]
    gy = oy - step * units[:, 1]
    sizes = np.array(sizes, dtype=np.int64)
    starts = np.cumsum(sizes) - sizes
    keep = np.ones(sizes.size, dtype=bool)
    if roi is not None:
        # pmpoint tests a polygon only against the ROI rings whose bounding box meets this tile
        ex, ny = pmpoint_origin(zoom, x + 1, y + 1)
        near = [ring for ring, (bx0, by0, bx1, by1) in roi if not (ex < bx0 or ox > bx1 or oy < by0 or ny > by1)]
        if not near:
            return []
        x0, x1 = np.minimum.reduceat(gx, starts), np.maximum.reduceat(gx, starts)
        y0, y1 = np.minimum.reduceat(gy, starts), np.maximum.reduceat(gy, starts)
        keep[:] = False
        for ring in near:
            # kept: both corners of its bounding box inside the ROI, or any of its vertices inside
            keep |= _inside(x0, y0, ring) & _inside(x1, y1, ring)
            keep |= np.logical_or.reduceat(_inside(gx, gy, ring), starts)
        if not keep.any():
            return []
    # the centre is the mean of the vertices without the closing one, summed one after another as pmpoint does
    # (padding with zeros keeps that order; Python's sum() is not used: it adds differently from Python 3.12 on)
    width = int(sizes.max()) - 1
    place = np.arange(units.shape[0]) - np.repeat(starts, sizes)
    body = place < np.repeat(sizes - 1, sizes)
    which = np.repeat(np.arange(sizes.size), sizes)[body]
    pad = np.zeros((2, sizes.size, width), dtype=np.float64)
    pad[0, which, place[body]] = gx[body]
    pad[1, which, place[body]] = gy[body]
    centre = np.add.accumulate(pad, axis=2)[:, :, -1] / (sizes - 1)
    cx, cy = centre[0].tolist(), centre[1].tolist()
    lines = []
    if vertices:
        flat = np.stack([gx, gy], axis=1).ravel().tolist()
    for k in np.flatnonzero(keep).tolist():
        parts = ["%.3f\t%.3f" % (cx[k], cy[k])]
        if vertices:
            a, n = int(starts[k]), int(sizes[k]) - 1
            parts.append(_vertex_format(n) % tuple(flat[2 * a:2 * (a + n)]))
        parts.extend(texts[k])
        lines.append("\t".join(parts) + "\n")
    return lines


def polygon_table(archive, out_tsv, roi_file=None, box=None, zoom=None, vertices=True):
    """Write the table `pmpoint export-polygon [--polygon ROI] [--write-vertices] --out-tsv` writes, with the same
    bytes, tile by tile (a name ending in .gz is written with gzip; its text is the same, the packed bytes are not).

    One row per stored polygon with one ring: X, Y (the mean of its vertices), `Vertices` (unless vertices=False)
    and one column per attribute except lat and lon; `NA` where a polygon lacks an attribute; coordinates in
    pmpoint's arithmetic with three decimals. With `roi_file` (GeoJSON, µm) or `box` (xmin, ymin, xmax, ymax, the
    same as an ROI file of that rectangle), a polygon is kept when one of its vertices lies inside a region, or both
    corners of its bounding box do. Rows follow the tiles from west to east and, in a column, from south to north.
    When nothing is found the file is empty, with no header.

    Returns {"rows", "tiles", "columns", "zoom", "requests", "bytes_read"}."""
    archive = open_archive(archive)
    _need_polygons(archive)
    z = archive.zoom(zoom)
    if roi_file is not None and box is not None:
        raise TilesError("Give a region file or a box, not both.")
    roi = None
    if roi_file is not None:
        roi = load_roi(roi_file)
    elif box is not None:
        x0, y0, x1, y1 = _check_box(box)
        roi = [np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]], dtype=np.float64)]
    if not archive.fields():
        raise TilesError(f"{archive.address} does not list its attributes (no vector_layers in its metadata).")
    columns = table_fields(archive)
    if roi is None:
        rows = archive.tiles(z)
    else:
        roi = [(ring, _roi_box(ring)) for ring in roi]
        boxes = np.array([b for _, b in roi])
        size = 2 * R / 2 ** z                # one tile more on every side; the exact test is made per tile
        wide = (boxes[:, 0].min() - size, boxes[:, 1].min() - size, boxes[:, 2].max() + size,
                boxes[:, 3].max() + size)
        rows = archive.tiles(z, wide)
    rows = _south_first(rows)
    opener = gzip.open if str(out_tsv).endswith(".gz") else open
    n_rows = n_tiles = 0
    try:
        with opener(out_tsv, "wt", encoding="utf-8", newline="") as out:
            for x, y, data in archive.read_each(rows):
                lines = _tile_rows(archive, z, x, y, data, columns, roi, vertices)
                if not lines:
                    continue
                if n_rows == 0:
                    out.write("\t".join(["X", "Y"] + (["Vertices"] if vertices else []) + columns) + "\n")
                out.writelines(lines)
                n_rows += len(lines)
                n_tiles += 1
    except OSError as e:
        raise TilesError(f"{out_tsv} could not be written ({e.strerror or e}).") from None
    return {"rows": n_rows, "tiles": n_tiles, "columns": columns, "zoom": z, "requests": archive.requests,
            "bytes_read": archive.bytes_read}


# ---------------------------------------------------------------- molecules

LABEL_COLUMN = re.compile(r"(?:_K\d+|^topK)$")       # a label column: -1 where a molecule has no label
POSTERIOR_COLUMN = re.compile(r"(?:_P\d+|^topP)$")   # its posterior: 0 where there is none
FIRST_COLUMNS = ("gene", "count")                    # punkst writes these two before the other attributes
REGION_SCALE = 10                                    # punkst's --extract-region-scale: a region is cut on a 0.1 µm grid
REGION_TILE = 500                                    # the --tile-size the scripts give punkst (punkst_run.TILE_SIZE)


def _snap(values, scale=REGION_SCALE):
    """Coordinates in µm as punkst places them on its region grid: scale times the value, rounded to the nearest
    whole number, a half away from zero (C's llround)."""
    v = np.asarray(values, dtype=np.float64) * scale
    return np.where(v >= 0, np.floor(v + 0.5), np.ceil(v - 0.5))


def _inside_snapped(px, py, ring, scale=REGION_SCALE):
    """Which points lie inside a region ring by punkst's rule (`punkst export-pmtiles --extract-region-geojson`,
    src/region_query.cpp): the ring's corners and the points (as 32-bit numbers) are first placed on a grid of
    1 / scale µm, and a point on the outline is inside. With the default scale a point up to 0.05 µm outside a
    straight edge is therefore kept. punkst looks only at points in the squares of REGION_TILE µm that the ring's
    bounding box reaches, so such a point is not kept where the edge lies on a multiple of REGION_TILE and the
    point in the square before it."""
    qx = _snap(np.asarray(px, dtype=np.float32).astype(np.float64), scale)
    qy = _snap(np.asarray(py, dtype=np.float32).astype(np.float64), scale)
    xs, ys = _snap(ring[:, 0], scale).tolist(), _snap(ring[:, 1], scale).tolist()
    inside = np.zeros(qx.shape, dtype=bool)
    on = np.zeros(qx.shape, dtype=bool)
    j = len(xs) - 1
    for i in range(len(xs)):
        xi, yi, xj, yj = xs[i], ys[i], xs[j], ys[j]
        j = i
        if xi == xj and yi == yj:
            continue
        cross = (qx - xi) * (yj - yi) - (xj - xi) * (qy - yi)      # whole numbers below 2**53: exact
        on |= ((cross == 0) & (qx >= min(xi, xj)) & (qx <= max(xi, xj)) & (qy >= min(yi, yj))
               & (qy <= max(yi, yj)))
        if yi != yj:
            inside ^= ((yi > qy) != (yj > qy)) & ((cross < 0) if yj > yi else (cross > 0))
    side = float(REGION_TILE * scale)
    col, row = np.floor(np.asarray(px, dtype=np.float64) / REGION_TILE), np.floor(np.asarray(py) / REGION_TILE)
    reached = ((col >= min(xs) // side) & (col <= max(xs) // side) & (row >= min(ys) // side)
               & (row <= max(ys) // side))
    return (inside | on) & reached


def _points(geom):
    """The points of one point geometry as a flat list [u0, v0, u1, v1, ...] of whole tile units."""
    out = []
    x = y = 0
    i, n = 0, len(geom)
    try:
        while i < n:
            cmd, count = geom[i] & 7, geom[i] >> 3
            i += 1
            if cmd != 1:
                raise IndexError
            for _ in range(count):
                a, b = geom[i], geom[i + 1]
                i += 2
                x += (a >> 1) ^ -(a & 1)
                y += (b >> 1) ^ -(b & 1)
                out += (x, y)
    except IndexError:
        raise TilesError("a vector tile is damaged") from None
    return out


def molecule_columns(archive):
    """The attribute columns of molecule_table: gene and count first (as punkst writes them), then the other
    names the metadata lists, in text order."""
    names = open_archive(archive).fields()
    return [c for c in FIRST_COLUMNS if c in names] + sorted(k for k in names if k not in FIRST_COLUMNS)


def _molecule_text(column, value):
    """One value as the table holds it. A label column (<model>_K1, topK) holds -1 where the molecule has no
    label (no value, or a text such as NA), and a posterior column 0, as in punkst's table; another column is
    empty where the molecule lacks the attribute."""
    if LABEL_COLUMN.search(column):
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return "-1"
        return str(int(value)) if float(value).is_integer() else "%f" % value
    if value is None:
        return "0" if POSTERIOR_COLUMN.search(column) else ""
    if isinstance(value, float) and not value.is_integer():
        return "%.6e" % value                 # six decimals of the leading digit, as punkst writes a posterior
    if isinstance(value, float):
        return str(int(value))
    return pmpoint_text(value)


def molecule_table(archive, out_tsv, boxes=None, roi_file=None, zoom=None):
    """Write the points of a point PMTiles file (the molecules of a Dataset's genes_all.pmtiles, or the cells of a
    cell model's file) as the table `punkst export-pmtiles` writes, tile by tile (a name ending in .gz is written
    with gzip): `#x`, `y` in µm (three decimals), then one column per attribute (molecule_columns). This is the
    reader for a machine on which punkst cannot run (cartoagent_lite.molecules); it is slower than punkst (about
    25,000 molecules a second).

    `boxes`: a list of (xmin, ymin, xmax, ymax) in µm; `roi_file`: a GeoJSON file of regions without holes
    (load_roi). A point is kept when it lies inside one of the boxes or regions by punkst's own rule
    (_inside_snapped: on a 0.1 µm grid, the outline included), so that the table holds the molecules punkst's
    holds. Neither: every point. The header is always written. Rows follow the tiles from west to east and, in a
    column, from south to north.

    Returns {"rows", "tiles", "columns", "zoom", "requests", "bytes_read"}."""
    archive = open_archive(archive)
    if archive.tile_type != "mvt":
        raise TilesError(f"{archive.address} holds {archive.tile_type} tiles, not molecules.")
    if boxes is not None and roi_file is not None:
        raise TilesError("Give boxes or a region file, not both.")
    z = archive.zoom(zoom)
    if not archive.fields():
        raise TilesError(f"{archive.address} does not list its attributes (no vector_layers in its metadata).")
    columns = molecule_columns(archive)
    rings = bx = None
    if roi_file is not None:
        rings = load_roi(roi_file)
    elif boxes is not None:
        if not len(boxes):
            raise TilesError("Give at least one box.")
        rings = [np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]], dtype=np.float64)
                 for x0, y0, x1, y1 in (_check_box(b) for b in boxes)]
    if rings is not None:
        pad = 1.0 / REGION_SCALE             # a point this far outside a ring can still be kept
        bx = np.array([(r[:, 0].min() - pad, r[:, 1].min() - pad, r[:, 0].max() + pad, r[:, 1].max() + pad)
                       for r in rings])
    if bx is None:
        rows = archive.tiles(z)
    else:
        rows = archive.tiles(z, (bx[:, 0].min(), bx[:, 1].min(), bx[:, 2].max(), bx[:, 3].max()))
        if len(rows):
            size = 2 * R / 2 ** z
            west, north = rows[:, 0] * size - R, R - rows[:, 1] * size
            meets = np.zeros(len(rows), dtype=bool)
            for x0, y0, x1, y1 in bx:
                meets |= (west <= x1) & (west + size >= x0) & (north >= y0) & (north - size <= y1)
            rows = rows[meets]
    rows = _south_first(rows)
    opener = gzip.open if str(out_tsv).endswith(".gz") else open
    damaged = TilesError(f"{archive.address} is damaged (a vector tile is damaged).")
    n_rows = n_tiles = 0
    try:
        with opener(out_tsv, "wt", encoding="utf-8", newline="") as out:
            out.write("\t".join(["#x", "y"] + columns) + "\n")
            for x, y, data in archive.read_each(rows):
                ox, oy, size = tile_origin(z, x, y)
                n_tiles += 1
                for layer in _decode(archive, data):
                    step = size / layer["extent"]
                    values = layer["values"]
                    where = {k: i for i, k in enumerate(layer["keys"])}
                    order = [(c, where.get(c, -1)) for c in columns]
                    uv, tags_of = [], []
                    for _, kind, tags, geom in layer["features"]:
                        if kind != 1:
                            raise TilesError(f"{archive.address} holds polygons or lines, not only molecules.")
                        try:
                            pts = _points(geom)
                        except TilesError:
                            raise damaged from None
                        uv += pts
                        tags_of += [tags] * (len(pts) // 2)
                    if not tags_of:
                        continue
                    a = np.array(uv, dtype=np.float64).reshape(-1, 2)
                    px, py = ox + step * a[:, 0], oy - step * a[:, 1]
                    if bx is None:
                        keep = range(len(px))
                    else:
                        inside = np.zeros(len(px), dtype=bool)
                        for ring, (x0, y0, x1, y1) in zip(rings, bx):
                            near = np.flatnonzero((px >= x0) & (px <= x1) & (py >= y0) & (py <= y1))
                            if len(near):
                                inside[near] |= _inside_snapped(px[near], py[near], ring)
                        keep = np.flatnonzero(inside).tolist()
                    xs, ys = px.tolist(), py.tolist()
                    lines = []
                    try:
                        for i in keep:
                            tags = tags_of[i]
                            d = dict(zip(tags[0::2], tags[1::2]))
                            lines.append("%.3f\t%.3f\t" % (xs[i], ys[i]) + "\t".join(
                                [_molecule_text(c, values[d[k]] if k in d else None) for c, k in order]) + "\n")
                    except IndexError:
                        raise damaged from None
                    out.writelines(lines)
                    n_rows += len(lines)
    except OSError as e:
        raise TilesError(f"{out_tsv} could not be written ({e.strerror or e}).") from None
    return {"rows": n_rows, "tiles": n_tiles, "columns": columns, "zoom": z, "requests": archive.requests,
            "bytes_read": archive.bytes_read}


# ---------------------------------------------------------------- the script

def describe(archive):
    """What `show` reports, as a dict."""
    archive = open_archive(archive)
    h = dict(archive.header)
    layers = archive.metadata().get("vector_layers") or []
    return {"address": archive.address, "holds": "polygons or points" if archive.tile_type == "mvt" else "images",
            **h, "layer": layers[0].get("id") if layers and isinstance(layers[0], dict) else None,
            "fields": archive.fields(), "requests": archive.requests, "bytes_read": archive.bytes_read}


def _show(args, out):
    d = describe(open_archive(args.address))
    if args.json:
        print(json.dumps(d, ensure_ascii=False, indent=1), file=out)
        return
    b = d["bounds_um"]
    kind = "vector tiles" if d["tile_type"] == "mvt" else f"{d['tile_type']} tiles"
    print(f"address   {d['address']}", file=out)
    print(f"holds     {d['holds']} ({kind}, {d['tile_compression']})", file=out)
    print(f"zoom      {d['min_zoom']} to {d['max_zoom']}", file=out)
    print(f"bounds    x {b[0]:.1f} to {b[2]:.1f}, y {b[1]:.1f} to {b[3]:.1f} (micrometres)", file=out)
    print(f"tiles     {d['addressed_tiles']} over all zoom levels, {d['tile_data_bytes']} bytes", file=out)
    if d["tile_type"] == "mvt":
        print(f"layer     {d['layer'] or '(not named in the metadata)'}", file=out)
        names = ", ".join(f"{k} ({v})" for k, v in d["fields"].items()) or "(not listed in the metadata)"
        print(f"fields    {names}", file=out)
    print(f"read      {d['bytes_read']} bytes in {d['requests']} request(s)", file=out)


def _polygons(args, out):
    box = None
    if args.box:
        box = _check_box(args.box.split(","))
    res = polygon_table(args.address, args.out, roi_file=args.roi, box=box, zoom=args.zoom,
                        vertices=not args.no_vertices)
    print(f"{res['rows']} polygons from {res['tiles']} tiles at zoom {res['zoom']} written to {args.out} "
          f"({res['bytes_read']} bytes read in {res['requests']} request(s)).", file=out)
    if not res["rows"]:
        print("No polygon was found there, so the file is empty.", file=out)


def _parser():
    p = argparse.ArgumentParser(prog="pmtiles_read.py", description="Read the polygon PMTiles of a deployed Dataset.")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("show", help="what a PMTiles file holds")
    s.add_argument("address", help="an https link, an s3:// address or a local file")
    s.add_argument("--json", action="store_true", help="print JSON")
    g = sub.add_parser("polygons", help="write the polygons of a region as a table")
    g.add_argument("address", help="an https link, an s3:// address or a local file")
    g.add_argument("--out", required=True, metavar="FILE.tsv", help="the table to write (.gz: packed)")
    where = g.add_mutually_exclusive_group()
    where.add_argument("--roi", metavar="FILE.geojson", help="regions in micrometres (default: everything)")
    where.add_argument("--box", metavar="X0,Y0,X1,Y1", help="a box in micrometres")
    g.add_argument("--zoom", type=int, help="the zoom level (default: the deepest)")
    g.add_argument("--no-vertices", action="store_true", help="leave out the Vertices column")
    return p


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    args = _parser().parse_args(argv)
    try:
        (_show if args.cmd == "show" else _polygons)(args, sys.stdout)
        return 0
    except TilesError as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
