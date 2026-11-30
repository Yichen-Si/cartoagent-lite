# Provenance: written 2026-11-30 for cartoagent-lite from the Apache Parquet format description
#   (parquet.thrift, Encodings.md) and the Snappy format description. No code was copied.
"""A small reader of Parquet files, with the Python standard library alone.

It was written for the two index files of CartoStore (metadb/datasets.parquet and collections.parquet), so that
a session with no pyarrow can search for Datasets. It reads whole files that fit in memory:

    columns, rows = read_rows(data)      # data: the bytes of the file
    # columns: the top-level column names, in the order of the file
    # rows:    one dict per row, in file order; a missing value is None, a list column is a list,
    #          a struct column is a dict

What it knows:
  - compression: none, Snappy, gzip;
  - pages: data pages of version 1 and 2, dictionary pages;
  - encodings: PLAIN, dictionary (PLAIN_DICTIONARY, RLE_DICTIONARY), RLE for booleans and for the levels;
  - values: text, bytes, boolean, 32 and 64 bit integers, float, double;
  - shapes: plain columns, structs (also one in another), and lists of plain values.

Anything else (ZSTD, delta encodings, timestamps, decimals, maps, lists of structs, ...) raises
ParquetUnsupported with one sentence that names the feature. read_rows then reads the file with pyarrow when
pyarrow is installed; when it is not, the sentence says so. A file that is cut short or is no Parquet file raises
ParquetError.

This file has no command line.
"""

import io
import struct
import zlib

__all__ = ["ParquetError", "ParquetUnsupported", "read_rows", "read_rows_builtin", "read_rows_pyarrow"]


class ParquetError(ValueError):
    """The file cannot be read; str(e) is one plain sentence."""


class ParquetUnsupported(ParquetError):
    """The file uses a feature this reader does not know; `.feature` names it."""

    def __init__(self, name, feature, hint=""):
        super().__init__(f"{name} uses {feature}, which this reader does not know{hint}")
        self.name, self.feature = name, feature


# ---------------------------------------------------------------- Thrift compact protocol (the file's metadata)

class _Thrift:
    """Reads Thrift compact structs into {field id: value}; a nested struct is a dict, a list a list."""

    def __init__(self, data, pos=0):
        self.d, self.p = data, pos

    def byte(self):
        b = self.d[self.p]
        self.p += 1
        return b

    def varint(self):
        out = shift = 0
        while True:
            b = self.d[self.p]
            self.p += 1
            out |= (b & 0x7F) << shift
            if not b & 0x80:
                return out
            shift += 7
            if shift > 70:
                raise ParquetError("a number in the file's metadata is too long")

    def zigzag(self):
        n = self.varint()
        return (n >> 1) ^ -(n & 1)

    def value(self, t):
        if t == 1:
            return True
        if t == 2:
            return False
        if t == 3:
            b = self.byte()
            return b - 256 if b > 127 else b
        if t in (4, 5, 6):
            return self.zigzag()
        if t == 7:
            v = struct.unpack_from("<d", self.d, self.p)[0]
            self.p += 8
            return v
        if t == 8:
            n = self.varint()
            if self.p + n > len(self.d):
                raise IndexError("text runs past the end")
            v = bytes(self.d[self.p:self.p + n])
            self.p += n
            return v
        if t in (9, 10):
            h = self.byte()
            n, et = h >> 4, h & 0x0F
            if n == 15:
                n = self.varint()
            if et in (1, 2):   # booleans in a list take one byte each
                return [self.byte() == 1 for _ in range(n)]
            return [self.value(et) for _ in range(n)]
        if t == 11:
            n = self.varint()
            if not n:
                return {}
            h = self.byte()
            return {self._key(self.value(h >> 4)): self.value(h & 0x0F) for _ in range(n)}
        if t == 12:
            return self.struct()
        raise ParquetError(f"the file's metadata holds a value of an unknown kind ({t})")

    @staticmethod
    def _key(k):
        return k if isinstance(k, (str, int, bytes, bool, float)) else repr(k)

    def struct(self):
        out, last = {}, 0
        while True:
            h = self.byte()
            if h == 0:
                return out
            delta, t = h >> 4, h & 0x0F
            fid = last + delta if delta else self.zigzag()
            last = fid
            out[fid] = self.value(t)


# ---------------------------------------------------------------- Snappy

def _snappy(data, name):
    """The bytes a Snappy block unpacks to."""
    n = shift = pos = 0
    while True:
        b = data[pos]
        pos += 1
        n |= (b & 0x7F) << shift
        if not b & 0x80:
            break
        shift += 7
    out = bytearray()
    end = len(data)
    while pos < end:
        tag = data[pos]
        pos += 1
        kind = tag & 3
        if kind == 0:
            ln = tag >> 2
            if ln >= 60:
                nb = ln - 59
                ln = int.from_bytes(data[pos:pos + nb], "little")
                pos += nb
            ln += 1
            if pos + ln > end:
                raise ParquetError(f"{name} is cut short or damaged (a Snappy block ends early)")
            out += data[pos:pos + ln]
            pos += ln
            continue
        if kind == 1:
            ln = ((tag >> 2) & 7) + 4
            off = ((tag >> 5) << 8) | data[pos]
            pos += 1
        elif kind == 2:
            ln = (tag >> 2) + 1
            off = data[pos] | (data[pos + 1] << 8)
            pos += 2
        else:
            ln = (tag >> 2) + 1
            off = int.from_bytes(data[pos:pos + 4], "little")
            pos += 4
        start = len(out) - off
        if off == 0 or start < 0:
            raise ParquetError(f"{name} is cut short or damaged (a Snappy block points before its start)")
        if off >= ln:
            out += out[start:start + ln]
        else:   # the copy overlaps itself: the last `off` bytes repeat
            chunk = bytes(out[start:])
            out += (chunk * (ln // off + 1))[:ln]
    if len(out) != n:
        raise ParquetError(f"{name} is cut short or damaged (a Snappy block has {len(out)} bytes, not {n})")
    return bytes(out)


_CODECS = {0: "none", 1: "Snappy", 2: "gzip", 3: "LZO", 4: "Brotli", 5: "LZ4", 6: "ZSTD", 7: "LZ4"}


def _unpack(data, codec, size, name):
    if codec == 0:
        return bytes(data)
    if codec == 1:
        return _snappy(data, name)
    if codec == 2:
        try:
            return zlib.decompress(data, 31)
        except zlib.error:
            raise ParquetError(f"{name} is cut short or damaged (a gzip block does not unpack)") from None
    raise ParquetUnsupported(name, f"{_CODECS.get(codec, f'codec {codec}')} compression")


# ---------------------------------------------------------------- levels and values

def _hybrid(data, pos, end, width, count):
    """`count` numbers of the run-length / bit-packed hybrid in data[pos:end]. Returns (numbers, next position)."""
    out = []
    if width == 0:
        return [0] * count, pos
    nbytes = (width + 7) // 8
    mask = (1 << width) - 1
    while len(out) < count and pos < end:
        h = shift = 0
        while True:
            b = data[pos]
            pos += 1
            h |= (b & 0x7F) << shift
            if not b & 0x80:
                break
            shift += 7
        if h & 1:   # bit-packed groups of 8 values, the low bits first
            groups = h >> 1
            for _ in range(groups):
                chunk = int.from_bytes(data[pos:pos + width], "little")
                pos += width
                for i in range(8):
                    out.append((chunk >> (i * width)) & mask)
        else:
            n = h >> 1
            v = int.from_bytes(data[pos:pos + nbytes], "little")
            pos += nbytes
            out.extend([v] * n)
    if len(out) < count:
        raise IndexError("levels end early")
    del out[count:]
    return out, pos


def _width(max_level):
    return max_level.bit_length()


_PLAIN = {1: ("<i", 4), 2: ("<q", 8), 4: ("<f", 4), 5: ("<d", 8)}
_TYPES = {0: "BOOLEAN", 1: "INT32", 2: "INT64", 3: "INT96", 4: "FLOAT", 5: "DOUBLE", 6: "BYTE_ARRAY",
          7: "FIXED_LEN_BYTE_ARRAY"}
_ENCODINGS = {0: "PLAIN", 2: "PLAIN_DICTIONARY", 3: "RLE", 4: "BIT_PACKED", 5: "DELTA_BINARY_PACKED",
              6: "DELTA_LENGTH_BYTE_ARRAY", 7: "DELTA_BYTE_ARRAY", 8: "RLE_DICTIONARY", 9: "BYTE_STREAM_SPLIT"}


def _plain(data, pos, ptype, count, text):
    """`count` PLAIN values of a physical type from data[pos:]."""
    if ptype == 6:
        out = []
        for _ in range(count):
            n = struct.unpack_from("<i", data, pos)[0]
            pos += 4
            if n < 0 or pos + n > len(data):
                raise IndexError("a value runs past its page")
            v = data[pos:pos + n]
            pos += n
            out.append(v.decode("utf-8") if text else bytes(v))
        return out
    if ptype == 0:
        return [bool((data[pos + i // 8] >> (i % 8)) & 1) for i in range(count)]
    fmt, size = _PLAIN[ptype]
    return list(struct.unpack_from(f"<{count}{fmt[1]}", data, pos)) if count else []


# ---------------------------------------------------------------- the schema

class _Node:
    def __init__(self, el):
        self.name = el[4].decode("utf-8")
        self.ptype = el.get(1)
        self.rep = el.get(3, 0)            # 0 required, 1 optional, 2 repeated
        self.n_children = el.get(5, 0)
        self.converted = el.get(6)
        self.logical = el.get(10)
        self.children = []
        self.def_level = 0                  # the definition level at which this node is present
        self.max_rep = 0
        self.path = ()
        self.kind = None                    # 'leaf', 'struct' or 'list'
        self.item = None                    # for a list: its leaf


def _logical_key(node):
    return next(iter(node.logical)) if isinstance(node.logical, dict) and node.logical else None


def _is_list(node):
    return node.converted == 3 or _logical_key(node) == 3


def _check_leaf(node, name):
    """Whether the values of a leaf are text; refuses a type this reader would get wrong."""
    col = f"column '{'.'.join(node.path)}'"
    lk, conv, pt = _logical_key(node), node.converted, node.ptype
    if pt in (3, 7) or pt not in _TYPES:
        raise ParquetUnsupported(name, f"the type {_TYPES.get(pt, pt)} ({col})")
    if pt == 6:
        if lk == 1 or (lk is None and conv == 0):
            return True
        if lk is None and conv is None:
            return False
        raise ParquetUnsupported(name, f"a byte column that is neither text nor plain bytes ({col})")
    if pt in (1, 2):
        signed_int = lk == 10 and node.logical[10].get(2, False) is True
        if (lk is None or signed_int) and conv in (None, 15, 16, 17, 18):
            return False
        raise ParquetUnsupported(name, f"dates, times, decimals or unsigned integers ({col})")
    if lk is not None or conv is not None:
        raise ParquetUnsupported(name, f"an annotated {_TYPES[pt]} column ({col})")
    return False


def _schema(elements, name):
    """The root node's children, with levels set; and the leaves by path."""
    pos = 1
    leaves = {}

    def build(parent_def, parent_rep, path, in_list):
        nonlocal pos
        el = elements[pos]
        pos += 1
        node = _Node(el)
        node.path = path + (node.name,)
        col = f"column '{'.'.join(node.path)}'"
        if node.rep == 2:
            raise ParquetUnsupported(name, f"a repeated field outside a list ({col})")
        node.def_level = parent_def + (1 if node.rep == 1 else 0)
        node.max_rep = parent_rep
        if not node.n_children:
            node.kind = "leaf"
            node.text = _check_leaf(node, name)
            node.max_def = node.def_level
            leaves[node.path] = node
            return node
        if _is_list(node):
            if in_list:
                raise ParquetUnsupported(name, f"a list inside a list ({col})")
            if node.n_children != 1:
                raise ParquetUnsupported(name, f"a list of an old form ({col})")
            mid = _Node(elements[pos])
            pos += 1
            if mid.rep != 2 or mid.n_children != 1:
                raise ParquetUnsupported(name, f"a list of an old form ({col})")
            item = _Node(elements[pos])
            pos += 1
            if item.n_children or item.rep == 2:
                raise ParquetUnsupported(name, f"a list of structs or of lists ({col})")
            item.path = node.path + (mid.name, item.name)
            item.kind = "leaf"
            item.text = _check_leaf(item, name)
            item.max_def = node.def_level + 1 + (1 if item.rep == 1 else 0)
            item.max_rep = parent_rep + 1
            node.kind, node.item = "list", item
            leaves[item.path] = item
            return node
        if node.converted in (1, 2) or _logical_key(node) == 2:
            raise ParquetUnsupported(name, f"a map ({col})")
        node.kind = "struct"
        for _ in range(node.n_children):
            node.children.append(build(node.def_level, parent_rep, node.path, in_list))
        return node

    root = elements[0]
    top = [build(0, 0, (), False) for _ in range(root.get(5, 0))]
    if pos != len(elements):
        raise ParquetError(f"{name} is cut short or damaged (its list of columns does not add up)")
    return top, leaves


# ---------------------------------------------------------------- one column of one row group

def _column(data, meta, leaf, n_rows, name):
    """The values of a leaf for the rows of one row group: [(definition level, value or list), ...] per row."""
    col = f"column '{'.'.join(leaf.path)}'"
    ptype, codec, total = meta[1], meta[4], meta[5]
    if ptype != leaf.ptype:
        raise ParquetError(f"{name} is cut short or damaged ({col} has two types)")
    pos = meta[9]
    if meta.get(11) is not None and 0 < meta[11] < pos:
        pos = meta[11]
    dictionary = None
    defs, reps, values = [], [], []
    seen = 0
    while seen < total:
        if pos >= len(data):
            raise IndexError("a column ends early")
        t = _Thrift(data, pos)
        head = t.struct()
        pos = t.p
        ptype_page, usize, csize = head[1], head[2], head[3]
        body = data[pos:pos + csize]
        if len(body) < csize:
            raise IndexError("a page ends early")
        pos += csize
        if ptype_page == 2:   # dictionary page
            dh = head[7]
            if dh.get(2, 0) not in (0, 2):
                raise ParquetUnsupported(name, f"a dictionary in the {_ENCODINGS.get(dh.get(2), dh.get(2))} "
                                               f"encoding ({col})")
            dictionary = _plain(_unpack(body, codec, usize, name), 0, ptype, dh[1], leaf.text)
            continue
        if ptype_page == 1:   # index page: nothing to read
            continue
        if ptype_page == 0:
            dh = head[5]
            n, enc = dh[1], dh[2]
            page = _unpack(body, codec, usize, name)
            p = 0
            r = d = None
            if leaf.max_rep:
                if dh.get(4, 3) != 3:
                    raise ParquetUnsupported(name, f"levels in the BIT_PACKED encoding ({col})")
                ln = struct.unpack_from("<i", page, p)[0]
                r, _ = _hybrid(page, p + 4, p + 4 + ln, _width(leaf.max_rep), n)
                p += 4 + ln
            if leaf.max_def:
                if dh.get(3, 3) != 3:
                    raise ParquetUnsupported(name, f"levels in the BIT_PACKED encoding ({col})")
                ln = struct.unpack_from("<i", page, p)[0]
                d, _ = _hybrid(page, p + 4, p + 4 + ln, _width(leaf.max_def), n)
                p += 4 + ln
        elif ptype_page == 3:
            dh = head[8]
            n, enc = dh[1], dh[4]
            rlen, dlen = dh.get(6, 0), dh.get(5, 0)
            r = d = None
            if leaf.max_rep:
                r, _ = _hybrid(body, 0, rlen, _width(leaf.max_rep), n)
            if leaf.max_def:
                d, _ = _hybrid(body, rlen, rlen + dlen, _width(leaf.max_def), n)
            rest = body[rlen + dlen:]
            page = _unpack(rest, codec, usize - rlen - dlen, name) if dh.get(7, True) else bytes(rest)
            p = 0
        else:
            raise ParquetUnsupported(name, f"a page of an unknown kind ({ptype_page}, {col})")
        if d is None:
            d = [leaf.max_def] * n
        present = sum(1 for x in d if x == leaf.max_def) if leaf.max_def else n
        if enc in (2, 8):
            if dictionary is None:
                raise ParquetError(f"{name} is cut short or damaged ({col} has no dictionary)")
            if present:
                idx, _ = _hybrid(page, p + 1, len(page), page[p], present)
                vals = [dictionary[i] for i in idx]
            else:
                vals = []
        elif enc == 0:
            vals = _plain(page, p, ptype, present, leaf.text)
        elif enc == 3 and ptype == 0:
            vals = [bool(x) for x in _hybrid(page, p + 4, len(page), 1, present)[0]]   # a length comes first
        else:
            raise ParquetUnsupported(name, f"the {_ENCODINGS.get(enc, f'number {enc}')} encoding ({col})")
        defs.extend(d)
        values.extend(vals)
        if leaf.max_rep:
            reps.extend(r)
        seen += n
    # one entry per row
    out = []
    vi = 0
    md = leaf.max_def
    if not leaf.max_rep:
        if len(defs) != n_rows:
            raise ParquetError(f"{name} is cut short or damaged ({col} has {len(defs)} values for {n_rows} rows)")
        for dl in defs:
            if dl == md:
                out.append((dl, values[vi]))
                vi += 1
            else:
                out.append((dl, None))
        return out
    list_def = md - (1 if leaf.rep == 1 else 0) - 1   # the level at which the list is present (it may be empty)
    cur = None
    for dl, rl in zip(defs, reps):
        if rl == 0:
            cur = [min(dl, list_def), [] if dl >= list_def else None]
            out.append(cur)
        elif cur is None:
            raise ParquetError(f"{name} is cut short or damaged ({col} starts inside a row)")
        if dl > list_def:
            if dl == md:
                cur[1].append(values[vi])
                vi += 1
            else:
                cur[1].append(None)
    if len(out) != n_rows:
        raise ParquetError(f"{name} is cut short or damaged ({col} has {len(out)} rows, not {n_rows})")
    return out


def _first_leaf(node):
    while node.kind == "struct":
        node = node.children[0]
    return node.item if node.kind == "list" else node


def _assemble(node, cols, i):
    """The value of a node in row i."""
    if node.kind == "leaf":
        return cols[node.path][i][1]
    if node.kind == "list":
        return cols[node.item.path][i][1]
    if node.rep == 1 and cols[_first_leaf(node).path][i][0] < node.def_level:
        return None
    return {c.name: _assemble(c, cols, i) for c in node.children}


# ---------------------------------------------------------------- the readers

def read_rows_builtin(data, name="This Parquet file"):
    """(columns, rows) of the Parquet file in `data` (bytes), read with the standard library alone."""
    data = bytes(data)
    if len(data) < 12 or data[:4] != b"PAR1":
        if data[:4] == b"PARE" or data[-4:] == b"PARE":
            raise ParquetUnsupported(name, "encryption")
        raise ParquetError(f"{name} is not a Parquet file (it does not start with PAR1)")
    if data[-4:] != b"PAR1":
        raise ParquetError(f"{name} is cut short or damaged (it does not end with PAR1)")
    flen = struct.unpack("<i", data[-8:-4])[0]
    if flen <= 0 or flen > len(data) - 12:
        raise ParquetError(f"{name} is cut short or damaged (its metadata does not fit in the file)")
    try:
        fm = _Thrift(data, len(data) - 8 - flen).struct()
        top, leaves = _schema(fm[2], name)
        columns = [n.name for n in top]
        rows = []
        for rg in fm.get(4) or []:
            n_rows = rg[3]
            cols = {}
            for chunk in rg[1]:
                if chunk.get(1):
                    raise ParquetUnsupported(name, "column data kept in another file")
                meta = chunk.get(3)
                if meta is None:
                    raise ParquetUnsupported(name, "encrypted column metadata")
                path = tuple(p.decode("utf-8") for p in meta[3])
                if path not in leaves:
                    raise ParquetError(f"{name} is cut short or damaged (it has data for a column it does not list)")
                cols[path] = _column(data, meta, leaves[path], n_rows, name)
            if set(cols) != set(leaves):
                raise ParquetError(f"{name} is cut short or damaged (a column has no data)")
            for i in range(n_rows):
                rows.append({n.name: _assemble(n, cols, i) for n in top})
    except ParquetError:
        raise
    except (Exception, RecursionError, MemoryError):   # noqa: BLE001 - damaged bytes fail in many ways
        raise ParquetError(f"{name} is cut short or damaged (its contents do not read as Parquet)") from None
    if fm.get(3) is not None and fm[3] != len(rows):
        raise ParquetError(f"{name} is cut short or damaged (it says {fm[3]} rows and holds {len(rows)})")
    return columns, rows


def read_rows_pyarrow(data, name="This Parquet file"):
    """(columns, rows) read with pyarrow; ImportError when pyarrow is not installed."""
    import pyarrow.parquet as pq
    try:
        table = pq.read_table(io.BytesIO(bytes(data)))
    except Exception as e:   # noqa: BLE001 - pyarrow raises several kinds for a damaged file
        why = str(e).splitlines()[0] if str(e) else type(e).__name__
        raise ParquetError(f"{name} could not be read by pyarrow ({why})") from None
    return list(table.column_names), table.to_pylist()


def read_rows(data, name="This Parquet file", engine=None):
    """(columns, rows) of the Parquet file in `data` (bytes): rows are dicts in file order, keys in the order of
    the file's columns. `name` is what the file is called in an error.

    engine None: this reader; when the file uses a feature it does not know, pyarrow if it is installed.
    engine 'builtin': this reader only. engine 'pyarrow': pyarrow only."""
    if engine == "pyarrow":
        try:
            return read_rows_pyarrow(data, name)
        except ImportError:
            raise ParquetError(f"{name} was to be read with pyarrow, which is not installed") from None
    if engine not in (None, "builtin"):
        raise ValueError(f"engine must be 'builtin' or 'pyarrow', not {engine!r}")
    try:
        return read_rows_builtin(data, name)
    except ParquetUnsupported as e:
        if engine == "builtin":
            raise
        try:
            return read_rows_pyarrow(data, name)
        except ImportError:
            raise ParquetUnsupported(e.name, e.feature, ": install pyarrow (pip install pyarrow) to read it") \
                from None
