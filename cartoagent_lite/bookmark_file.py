# Provenance: authored for cartoagent-lite 2026-11-28 (Bookmark files).
#   Source: (new file, no source counterpart). Transform: author. Standard library only.
"""Bookmark files: CartoScope's offline Bookmark (`format: "cartoscope-bookmark"`, version 1) written, checked and read
with no browser and no account.

A Bookmark file is the JSON that CartoScope's "Save and share current work" > Offline > Download gives, and that the
"Bookmark" button of the catalog page (/datasets) opens again. It names one Dataset and holds the layers
(background, factor, gene), the ROIs and the view. This module:

- WRITE: turns a small settings file (YAML or JSON: the Dataset by its catalog address, the layers, the ROI files, the
  view) into a Bookmark file. Every link and the Dataset block are built from the Dataset's one catalog.yaml, read
  anonymously over https. The file carries one key of ours, `made_with` (what made it: the settings, the ROI and
  table files with their sha256, the writer version); CartoScope ignores it. No time stamp, no random id: the same
  inputs give the same bytes.
- CHECK: compares a Bookmark file (ours, or one downloaded from CartoScope) with what the analysis gives: the same
  Dataset; every background, factor and gene layer in the Dataset's catalog.yaml with the links the Catalog gives;
  every ROI equal to an ROI of the ROI files; factor names and colours as given. Each difference is one plain
  sentence.
- READ: turns a Bookmark file into ROI GeoJSON (CartoScope's format, micrometres), a settings file, names and
  colours tables, and a side file with what settings cannot express.
- SCRIPT: writes the Playwright steps that upload a Bookmark file into CartoScope and download one, with no sign-in.

The site is https://test.cartoscope.app unless $CARTOAGENT_LITE_CARTOSCOPE_SITE or --site says otherwise.

Known limits of the CartoScope build these files were measured on (stated, not worked around): rotation and flip
are not restored from a file; a file whose Dataset was changed by hand is opened without a warning (so the writer
builds the Dataset block and every link from one catalog.yaml, and `check` catches such a file).

Script use (exit 0 done or everything matches; 1 a check found a difference; 2 wrong usage or input):

    python3 bookmark_file.py write SETTINGS [-o OUT.json] [--catalog-dir DIR] [--site URL]
    python3 bookmark_file.py check BOOKMARK.json (--settings SETTINGS | --catalog ADDRESS [--rois FILE ...]
                                   [--names LAYER=TSV ...] [--colors LAYER=TSV ...]) [--tol-um 0.001] [--report PREFIX]
    python3 bookmark_file.py read BOOKMARK.json -o PREFIX
    python3 bookmark_file.py script upload BOOKMARK.json --out-dir DIR [--site URL]
    python3 bookmark_file.py script download --out-dir DIR --save-as NAME.json --title T [--description D]

No file other than the named outputs is written; no cache, no record.
"""

import argparse
import csv
import glob
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import struct
import sys
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

if __package__ in (None, ""):  # direct script invocation: put the cartoagent-lite folder on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import miniyaml  # noqa: E402

SITE_DEFAULT = "https://test.cartoscope.app"          # THE one setting
SITE_ENV = "CARTOAGENT_LITE_CARTOSCOPE_SITE"
WRITER = 1                                            # bumped when the written form changes
GIVEN_ALIAS_SOURCE = "upload"                         # for names given by the analysis
FORMAT, VERSION = "cartoscope-bookmark", 1
EARTH_R = 6378137.0
DEFAULT_CANVAS, DEFAULT_MARGIN = (1200, 800), 0.1
ROI_TOL_UM = 0.001
DEFAULT_ROI_COLOR, DEFAULT_ROI_ZOOM = "#00FFAA", 18
MAX_BYTES, MAX_ASSETS = 50 * 1024 * 1024, 1000
TOOL = "cartoagent-lite"
JS_DIR = Path(__file__).resolve().parent.parent / "js"

MODE_ORDER = ("cells_boundaries", "boundaries", "cells", "raster", "hex_coarse", "hex_fine", "hex", "raw_pixel")
TESTED_MODES = {"RASTER", "HEX"}    # shown modes seen restored from a file; others get a note
ROI_ON_TOP_TYPES = ("roi",)
LAYER_TYPES = {"bg": "background", "factor": "factor", "gene": "gene"}
BOOK_TYPES = ("orientation", "bookmark_metadata")
ALIAS_SOURCES = ("manual", "ai", "yaml", "upload")
URI_RE = re.compile(r"^(s3|https?)://\S+$", re.I)
HEX_RE = re.compile(r"^#[0-9A-Fa-f]{6}$")

BG_RULES = [
    (r"^(h[e&]?e?|hne)(?:[_-].*)?$", "H&E histology staining"),
    (r"^(?=.*dapi)(?=.*mip).*$", "DAPI nuclear staining (maximum intensity projection)"),
    (r"^dapi(?:[-_].*)?$", "DAPI nuclear staining"),
    (r"^(rna|polyt|interior_rna_ome)$", "Interior RNA staining"),
    (r"^(18s|ribo_?18s)$", "18S rRNA staining"),
    (r"^(protein(?:_interior)?|interior_protein_ome)$", "Interior protein staining"),
    (r"^cellbound1$", "Cell boundary staining (Vizgen MERSCOPE, type 1)"),
    (r"^cellbound2$", "Cell boundary staining (Vizgen MERSCOPE, type 2)"),
    (r"^cellbound3$", "Cell boundary staining (Vizgen MERSCOPE, type 3)"),
    (r"^(cellbound\d*|boundary(?:_ome)?)$", "Cell boundary staining"),
    (r"^sge$", "Spatial gene expression density map"),
]
FACTOR_RULES = [
    (r"^t(?P<hw>\d+)-f(?P<nf>\d+)$", "{id}: FICTURE - {nf} factor LDA with {hw}µm hexagons"),
    (r"^t(?P<hw>\d+)_f(?P<nf>\d+)$", "{id}: FICTURE - {nf} factor LDA with {hw}µm hexagons"),
    (r"^t(?P<hw>\d+)_x(?P<mod>[^_]+)$", "{id}: FICTURE - {hw}µm hexagons with model from {mod}"),
    (r"^cartloader$", "cell: CartLoader default clustering"),
    (r"^xeniumranger*$", "cell: Xenium cell segmentation and clustering (Xenium Ranger)"),
    (r"^(spaceranger|spaceranger-cells)$", "cell: Visium HD cell segmentation and clustering (Space Ranger)"),
    (r"^sq-(?P<size>[1-9]\d*)um-bin$", "sq{size}: Visium HD {size}x{size}µm square bins (Space Ranger)"),
    (r"^spaceranger[-_]?sq0*(?P<size>[1-9]\d*)$", "sq{size}: Visium HD {size}x{size}µm square bins (Space Ranger)"),
]

TOP_KEYS = ("title", "description", "dataset", "layers", "rois", "view")
LAYER_KEYS = {
    "background": ("kind", "id", "variant", "opacity", "visible"),
    "factor": ("kind", "id", "mode", "opacity", "visible", "names", "colors"),
    "gene": ("kind", "id", "color", "opacity", "radius", "visible"),
}
ROI_KEYS = ("file", "titles", "title", "color")
VIEW_KEYS = ("fit", "box", "center", "zoom", "canvas", "margin")
GENE_GROUP = "A gene group is not written to a Bookmark file yet; list each gene as its own layer."
HIDE = "Hiding factors is not written to a Bookmark file yet."
NO_MADE_WITH = "This Bookmark was saved in CartoScope, or saved again there: it has no record of what made it."
ORIENT_LIMIT = "CartoScope does not restore rotation or flip from a file on this build."


class BookmarkFileError(ValueError):
    """Something the user can fix; str(e) is one plain sentence."""


class SeveralSamples(BookmarkFileError):
    """The Catalog holds several Samples (a Multi-sample dataset); str(e) is the sentence."""


class FetchError(RuntimeError):
    """A file could not be read over the network. `.url` is its link, `.status` the HTTP status when there was one."""

    def __init__(self, message, url=None, status=None):
        super().__init__(message)
        self.url, self.status = url, status


# ---------------------------------------------------------------- small helpers

def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _plural(n, one, many=None):
    return f"{n} {one if n == 1 else (many or one + 's')}"


def _num(v):
    """A number for a sentence: at most one decimal, no trailing .0."""
    r = round(float(v), 1)
    return str(int(r)) if r == int(r) else f"{r:.1f}"


def _area(a):
    return f"{a / 1e6:.3f} mm²" if a >= 1e6 else f"{_num(a)} µm²"


def _is_num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _and(items):
    items = [str(i) for i in items]
    if len(items) <= 1:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def _hex(r, g, b):
    return f"#{int(r):02X}{int(g):02X}{int(b):02X}"


def _js_round(x):
    return int(math.floor(x + 0.5))


def _color(value, what):
    if not isinstance(value, str) or not HEX_RE.match(value.strip()):
        raise BookmarkFileError(f"{what}: '{value}' is not a colour of the form #RRGGBB.")
    return value.strip().upper()


def _obj(v):
    """An object kept as JSON text (online Bookmarks) or as an object; None when it is neither."""
    if isinstance(v, str):
        try:
            v = json.loads(v)
        except ValueError:
            return None
    return v if isinstance(v, dict) else None


def site(value=None):
    """The CartoScope site: value, else $CARTOAGENT_LITE_CARTOSCOPE_SITE, else SITE_DEFAULT; 'https://host'."""
    v = value if value else os.environ.get(SITE_ENV) or SITE_DEFAULT
    v = str(v).strip().rstrip("/")
    if not re.fullmatch(r"https?://[A-Za-z0-9.-]+(:\d+)?", v):
        raise BookmarkFileError(f"The CartoScope site '{v}' is not of the form https://host.")
    return v


# ---------------------------------------------------------------- the view

def lnglat(x_um, y_um):
    """Map degrees of a point in micrometres (1 µm = 1 m of Web Mercator, R = 6378137)."""
    return math.degrees(x_um / EARTH_R), math.degrees(math.atan(math.sinh(y_um / EARTH_R)))


def um(lng, lat):
    """Micrometres of a point in map degrees."""
    return EARTH_R * math.radians(lng), EARTH_R * math.asinh(math.tan(math.radians(lat)))


def fit_zoom(w, h, canvas=DEFAULT_CANVAS, margin=DEFAULT_MARGIN):
    """The map zoom that fits a w x h µm box in a canvas of W x H px with a margin fraction on each side, 0 to 22."""
    W, H = canvas
    k = []
    if w > 0:
        k.append(W * (1 - 2 * margin) / w)
    if h > 0:
        k.append(H * (1 - 2 * margin) / h)
    if not k:
        return 22.0
    z = math.log2(2 * math.pi * EARTH_R / 512 * min(k))
    return min(22.0, max(0.0, z))


# ---------------------------------------------------------------- fetchers

def _cut(data, start, length, status):
    if start is None:
        return data
    if status == 206:
        return data[:length]
    return data[start:start + length]


def http_fetcher(timeout=60, urlopen=None):
    """fetcher(url, start=None, length=None) -> bytes: an anonymous GET (a range read with start/length)."""
    opener = urlopen or urllib.request.urlopen

    def fetch(url, start=None, length=None):
        headers = {"User-Agent": "cartoagent-lite"}
        if start is not None:
            headers["Range"] = f"bytes={start}-{start + length - 1}"
        req = urllib.request.Request(url, headers=headers)
        try:
            r = opener(req, timeout=timeout)
            try:
                status = getattr(r, "status", None)
                if status is None and hasattr(r, "getcode"):
                    status = r.getcode()
                data = r.read()
            finally:
                if hasattr(r, "close"):
                    r.close()
        except urllib.error.HTTPError as e:
            raise FetchError(f"{url} could not be read (HTTP {e.code}).", url=url, status=e.code) from None
        except (urllib.error.URLError, OSError, ValueError) as e:
            reason = getattr(e, "reason", None) or e
            raise FetchError(f"{url} could not be read ({reason}).", url=url) from None
        if start is not None and status != 206 and len(data) <= length:
            return data
        return _cut(data, start, length, status)

    return fetch


def folder_fetcher(folder, base_url):
    """fetcher that serves <base_url>/<rel> from <folder>/<rel>; a missing file is FetchError(status=404)."""
    root = Path(folder).resolve()
    base = str(base_url).rstrip("/")

    def fetch(url, start=None, length=None):
        if not url.startswith(base + "/"):
            raise FetchError(f"{url} is not in the folder {folder}.", url=url, status=404)
        p = (root / url[len(base) + 1:]).resolve()
        if root not in p.parents or not p.is_file():
            raise FetchError(f"{url} could not be read (no file {p.name} in {folder}).", url=url, status=404)
        data = p.read_bytes()
        return _cut(data, start, length, 200)

    return fetch


# ---------------------------------------------------------------- the Dataset address and its Catalog

@dataclass(frozen=True)
class Address:
    """A Dataset on S3: uri = s3://bucket/folder (no trailing slash), yaml = the catalog file name."""
    uri: str
    bucket: str
    key: str
    yaml: str
    catalog_id: str
    https_folder: str
    catalog_url: str

    @property
    def address(self):
        """s3://bucket/folder/catalog.yaml"""
        return f"{self.uri}/{self.yaml}"


def parse_address(address):
    """Address of s3://bucket/path[/catalog.yaml] or https://bucket.s3.amazonaws.com/path[/catalog.yaml]."""
    if isinstance(address, Address):
        return address
    raw = str(address or "").strip()
    bad = BookmarkFileError(f"The Dataset address '{raw}' is not an s3:// address or its "
                            "https://<bucket>.s3.amazonaws.com form.")
    m = re.match(r"^s3://([^/\s]+)/(\S*)$", raw)
    if m:
        bucket, rest = m.group(1), m.group(2)
    else:
        m = re.match(r"^https://([a-z0-9][a-z0-9.-]*?)\.s3(?:[.-][a-z0-9-]+)?\.amazonaws\.com/(\S*)$", raw, re.I)
        if not m:
            raise bad
        bucket, rest = m.group(1), m.group(2)
    rest = rest.split("?")[0].strip("/")
    parts = [p for p in rest.split("/") if p]
    yaml_name = "catalog.yaml"
    if parts and re.search(r"\.ya?ml$", parts[-1], re.I):
        yaml_name = parts.pop()
    if not parts:
        raise bad
    key = "/".join(parts)
    folder = f"https://{bucket}.s3.amazonaws.com/{key}"
    return Address(uri=f"s3://{bucket}/{key}", bucket=bucket, key=key, yaml=yaml_name, catalog_id=parts[-1],
                   https_folder=folder, catalog_url=f"{folder}/{yaml_name}")


class Catalog:
    """A Dataset's catalog.yaml with the means to read the files it names."""

    def __init__(self, address, data, sha256, fetcher):
        self.address, self.data, self.sha256, self.fetcher = address, data, sha256, fetcher
        self._tables, self._pixel, self._bins = {}, None, None

    @property
    def assets(self):
        return self.data.get("assets") or {}

    def link(self, value):
        """The absolute https link of a file named in the Catalog."""
        v = str(value)
        if re.match(r"^https?://", v, re.I):
            return v
        if v.startswith("s3://"):
            b, _, k = v[5:].partition("/")
            return f"https://{b}.s3.amazonaws.com/{k}"
        return f"{self.address.https_folder}/{v.lstrip('/')}"

    def read(self, value, start=None, length=None):
        return self.fetcher(self.link(value), start, length)

    def table(self, value):
        """Rows (dicts) of a TSV named in the Catalog (plain or .gz)."""
        if value not in self._tables:
            data = self.read(value)
            if str(value).endswith(".gz") or data[:2] == b"\x1f\x8b":
                data = gzip.decompress(data)
            self._tables[value] = _tsv_rows(data.decode("utf-8-sig"))
        return self._tables[value]

    def factors(self):
        return [f for f in (self.assets.get("factors") or []) if isinstance(f, dict) and "id" in f]

    def factor_ids(self):
        return [str(f["id"]) for f in self.factors()]

    def factor(self, layer_id):
        for f in self.factors():
            if str(f["id"]) == str(layer_id):
                return f
        raise BookmarkFileError(f"The Catalog has no factor layer '{layer_id}'; it has: "
                                f"{', '.join(self.factor_ids()) or 'none'}.")

    def basemaps(self):
        b = self.assets.get("basemap")
        return b if isinstance(b, dict) else {}

    def _gene_bins(self):
        if self._bins is None:
            counts = (self.assets.get("sge") or {}).get("counts")
            if not counts:
                raise BookmarkFileError("This Catalog names no gene count table (assets.sge.counts), so a gene "
                                        "layer cannot be written for it.")
            try:
                rows = json.loads(self.read(counts).decode("utf-8"))
            except ValueError:
                raise BookmarkFileError(f"The gene count table {counts} of this Catalog is not JSON.") from None
            bins = {}
            if isinstance(rows, dict):
                rows = [dict(v, gene=k) if isinstance(v, dict) else {"gene": k, "bin": v} for k, v in rows.items()]
            for r in rows if isinstance(rows, list) else []:
                if isinstance(r, dict):
                    g = r.get("gene", r.get("gn"))
                    if g is not None and r.get("bin") is not None:
                        bins[str(g)] = int(r["bin"])
            self._bins = bins
        return self._bins

    def gene_bin(self, gene):
        """(bin, file) of a gene of the panel."""
        bins = self._gene_bins()
        if gene not in bins:
            raise BookmarkFileError(f"Gene {gene} is not on the panel of this Dataset.")
        b = bins[gene]
        name = f"genes_bin{b}.pmtiles"
        for f in (self.assets.get("sge") or {}).get("bins") or []:
            if str(f) == name or str(f).endswith("/" + name):
                return b, str(f)
        raise BookmarkFileError(f"The Catalog puts gene {gene} in bin {b} but names no file {name}.")

    def pixel_fields(self):
        """(field names of genes_all.pmtiles or None when unreadable, bounds in µm or None, note or None)."""
        if self._pixel is not None:
            return self._pixel
        value = (self.assets.get("sge") or {}).get("all")
        if not value:
            self._pixel = (set(), None, None)
            return self._pixel
        note = "The pixel table of this Dataset could not be read, so the RAW_PIXEL mode is taken as offered."
        try:
            h = self.read(value, 0, 127)
        except FetchError as e:
            if e.status in (403, 404):
                self._pixel = (None, None, note)
                return self._pixel
            raise
        if len(h) < 127 or h[:7] != b"PMTiles":
            self._pixel = (None, None, note)
            return self._pixel
        b = struct.unpack("<iiii", h[102:118])
        x0, y0 = um(b[0] / 1e7, b[1] / 1e7)
        x1, y1 = um(b[2] / 1e7, b[3] / 1e7)
        bounds = (x0, y0, x1, y1)
        off, ln = struct.unpack("<QQ", h[24:40])
        fields = None
        if 0 < ln < 64 * 1024 * 1024 and h[97] in (0, 1, 2):
            try:
                meta = self.read(value, off, ln)
                if h[97] == 2 or meta[:2] == b"\x1f\x8b":
                    meta = gzip.decompress(meta)
                m = json.loads(meta.decode("utf-8"))
                vl = m.get("vector_layers")
                if isinstance(vl, str):
                    vl = json.loads(vl)
                fields = {str(k) for layer in (vl or []) if isinstance(layer, dict)
                          for k in (layer.get("fields") or {})}
            except FetchError as e:
                if e.status not in (403, 404):
                    raise
            except (ValueError, OSError, EOFError, AttributeError):
                pass
        self._pixel = (fields, bounds, None if fields is not None else note)
        return self._pixel


def load_catalog(address, fetcher=None, sample_of_multi=False):
    """The Catalog at address (any form parse_address takes), read through fetcher (default: anonymous https).
    A Catalog of several Samples stops with SeveralSamples, and so does one Sample's Catalog whose models were
    fitted on several Samples together; sample_of_multi=True takes the second kind (samples.py reads the Samples
    of a Multi-sample dataset one by one)."""
    addr = parse_address(address)
    fetcher = fetcher or http_fetcher()
    raw = fetcher(addr.catalog_url)
    try:
        data = miniyaml.load(raw.decode("utf-8-sig"))
    except miniyaml.YamlError as e:
        raise BookmarkFileError(f"The catalog.yaml of {addr.address} is not read here: {e}.") from None
    except UnicodeDecodeError:
        raise BookmarkFileError(f"The catalog.yaml of {addr.address} is not text.") from None
    if not isinstance(data, dict) or not isinstance(data.get("assets"), dict):
        raise BookmarkFileError(f"The catalog.yaml of {addr.address} lists no assets, so it is not a Catalog.")
    sge = data["assets"].get("sge")
    has_sample_points = isinstance(sge, dict) and isinstance(sge.get("all"), str) and bool(sge["all"])
    # A single sample can carry annotations from a model trained across samples.
    multi = (data.get("analysis_type") == "multi-sample"
             or (_is_num(data.get("n_samples")) and data["n_samples"] > 1)
             or (isinstance(data.get("samples"), (list, dict)) and len(data["samples"]) > 1)
             or (not sample_of_multi and not has_sample_points
                 and any(isinstance(f, dict) and f.get("analysis_type") == "multi-sample"
                         for f in data["assets"].get("factors") or [])))
    if multi:
        raise SeveralSamples("This Catalog holds several Samples; a Bookmark file is written for one Dataset "
                                "only: give the address of one Sample's catalog.yaml.")
    return Catalog(addr, data, _sha(raw), fetcher)


# ---------------------------------------------------------------- tables

def _tsv_rows(text):
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    return [{(k or "").strip(): (v if v is None else v.strip()) for k, v in r.items()} for r in rows]


def _read_tsv(path, what):
    p = Path(path)
    if not p.is_file():
        raise BookmarkFileError(f"{what} {path} was not found.")
    data = p.read_bytes()
    if str(p).endswith(".gz"):
        data = gzip.decompress(data)
    try:
        return _tsv_rows(data.decode("utf-8-sig")), _sha(p.read_bytes())
    except UnicodeDecodeError:
        raise BookmarkFileError(f"{what} {path} is not a text table.") from None


def _cols(rows):
    if not rows:
        return {}
    return {k.lower(): k for k in rows[0].keys() if k}


def _id_col(cols):
    for c in ("k", "index", "factor", "id"):
        if c in cols:
            return cols[c]
    return cols.get("name")


def _names_from_rows(rows, label):
    cols = _cols(rows)
    idc = _id_col(cols)
    if idc is None:
        raise BookmarkFileError(f"{label} has no factor column (K, index, factor, id or name).")
    namec = cols.get("alias") or (cols.get("name") if cols.get("name") != idc else None)
    if namec is None:
        raise BookmarkFileError(f"{label} has no name column (alias or name).")
    out = {}
    for r in rows:
        if (r.get(cols.get("status", "")) or "").lower() == "rejected":
            continue
        k = (r.get(idc) or "").strip()
        if k:
            out[k] = (r.get(namec) or "").strip()
    return out


def _colors_from_rows(rows, label):
    cols = _cols(rows)
    idc = _id_col(cols)
    if idc is None:
        raise BookmarkFileError(f"{label} has no factor column (K, index, factor, id or name).")
    hexc = cols.get("hex") or cols.get("color")
    rgbc = [cols.get(c) for c in ("r", "g", "b")]
    if hexc is None and None in rgbc:
        raise BookmarkFileError(f"{label} has no colour column (hex, color, or R, G and B).")
    keep = [r for r in rows if (r.get(cols.get("status", "")) or "").lower() != "rejected"
            and (r.get(idc) or "").strip()]
    out = {}
    if hexc is not None:
        for r in keep:
            out[r[idc].strip()] = _color(r.get(hexc) or "", f"Colours table {label}")
        return out
    try:
        vals = [[float(r[c]) for c in rgbc] for r in keep]
    except (TypeError, ValueError):
        raise BookmarkFileError(f"Colours table {label}: R, G and B must be numbers.") from None
    scale = 255.0 if all(v <= 1 for row in vals for v in row) else 1.0
    for r, (a, b, c) in zip(keep, vals):
        out[r[idc].strip()] = _hex(*(min(255, max(0, _js_round(x * scale))) for x in (a, b, c)))
    return out


def read_names(path):
    """{factor id (str): name} of a names table (B.1 of the design: K/index/factor/id, alias or name, status)."""
    rows, _ = _read_tsv(path, "Names table")
    return _names_from_rows(rows, f"Names table {path}")


def read_colors(path):
    """{factor id (str): "#RRGGBB"} of a colours table (hex or color column, else R G B)."""
    rows, _ = _read_tsv(path, "Colours table")
    return _colors_from_rows(rows, str(path))


# ---------------------------------------------------------------- settings

def _unknown(d, keys, where):
    for k in d:
        if k not in keys:
            raise BookmarkFileError(f"The settings file has a key '{k}' that is not read here; the keys of {where} "
                                    f"are {', '.join(keys)}.")


def _opacity(v, label):
    if not _is_num(v) or not 0 <= v <= 1:
        raise BookmarkFileError(f"{label}: opacity must be a number from 0 to 1, not '{v}'.")
    return v


def _bool(v, key, label):
    if not isinstance(v, bool):
        raise BookmarkFileError(f"{label}: {key} must be true or false, not '{v}'.")
    return v


def _numbers(v, n, label):
    if not isinstance(v, list) or len(v) != n or not all(_is_num(x) for x in v):
        raise BookmarkFileError(f"{label} must be a list of {n} numbers, not '{v}'.")
    return list(v)


def _norm_layer(i, raw):
    if not isinstance(raw, dict):
        raise BookmarkFileError(f"Layer {i} of the settings is not a map with kind: and id:.")
    kind = raw.get("kind")
    if kind in ("gene_group", "genes", "gene group") or (kind == "gene" and "genes" in raw):
        raise BookmarkFileError(GENE_GROUP)
    if kind not in LAYER_KEYS:
        raise BookmarkFileError(f"Layer {i} of the settings has the kind '{kind}'; the kinds are background, "
                                "factor, gene.")
    if kind == "factor" and "hide" in raw:
        raise BookmarkFileError(HIDE)
    _unknown(raw, LAYER_KEYS[kind], f"a {kind} layer")
    if raw.get("id") in (None, ""):
        raise BookmarkFileError(f"Layer {i} of the settings ({kind}) needs an id.")
    lid = str(raw["id"])
    label = f"{kind.capitalize()} layer {lid}"
    out = {"kind": kind, "id": lid,
           "opacity": _opacity(raw.get("opacity", 0.8), label),
           "visible": _bool(raw.get("visible", True), "visible", label)}
    if kind == "background":
        v = raw.get("variant")
        if v is not None and not isinstance(v, str):
            raise BookmarkFileError(f"{label}: variant must be dark or light, not '{v}'.")
        out["variant"] = v
    elif kind == "factor":
        m = raw.get("mode")
        if m is not None:
            m = str(m).strip().lower()
            if m in ("cell&bound", "cell_bound", "cells&boundaries"):
                raise BookmarkFileError(f"{label}: the mode '{raw['mode']}' is not accepted; write "
                                        "cells_boundaries.")
        out["mode"] = m
        for k in ("names", "colors"):
            v = raw.get(k)
            if v is not None and not isinstance(v, str):
                raise BookmarkFileError(f"{label}: {k} must be the path of a table.")
            out[k] = v
    else:
        if raw.get("color") in (None, ""):
            raise BookmarkFileError(f"Gene layer {lid} needs a color (#RRGGBB, in quotes: color: \"#FF00FF\").")
        out["color"] = _color(raw["color"], f"Gene layer {lid}")
        r = raw.get("radius", 2.2)
        if not _is_num(r) or r <= 0:
            raise BookmarkFileError(f"{label}: radius must be a number above 0, not '{r}'.")
        out["radius"] = r
    return out


def _norm_roi(i, raw):
    if isinstance(raw, str):
        raw = {"file": raw}
    if not isinstance(raw, dict):
        raise BookmarkFileError(f"ROI entry {i} of the settings is neither a path nor a map with file:.")
    _unknown(raw, ROI_KEYS, "an ROI entry")
    if not raw.get("file") or not isinstance(raw["file"], str):
        raise BookmarkFileError(f"ROI entry {i} of the settings needs a file.")
    titles = raw.get("titles")
    if titles is not None:
        if isinstance(titles, str):
            titles = [titles]
        if not isinstance(titles, list) or not titles:
            raise BookmarkFileError(f"ROI entry {i} of the settings: titles must be a list of titles.")
        titles = [str(t) for t in titles]
    title = raw.get("title")
    if title is not None:
        title = str(title)
    color = raw.get("color")
    if color is not None:
        color = _color(color, f"ROI entry {raw['file']}")
    return {"file": raw["file"], "titles": titles, "title": title, "color": color}


def _norm_view(raw, has_rois):
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        raise BookmarkFileError("The view must be a map: fit:, box:, or center: with zoom:.")
    _unknown(raw, VIEW_KEYS, "the view")
    forms = [k for k in ("fit", "box", "center") if raw.get(k) is not None]
    names = {"fit": "a fit", "box": "a box", "center": "a centre"}
    if len(forms) > 1:
        raise BookmarkFileError(f"The view gives both {names[forms[0]]} and {names[forms[1]]}; give one.")
    out = {}
    if not forms:
        if raw.get("zoom") is not None:
            raise BookmarkFileError("The view gives a zoom but no centre; add center: [x, y].")
        out["fit"] = "rois" if has_rois else "dataset"
    elif forms[0] == "fit":
        if raw["fit"] not in ("rois", "dataset"):
            raise BookmarkFileError(f"The view's fit is '{raw['fit']}'; it can be rois or dataset.")
        out["fit"] = raw["fit"]
    elif forms[0] == "box":
        b = _numbers(raw["box"], 4, "The view box")
        if not (b[0] < b[2] and b[1] < b[3]):
            raise BookmarkFileError("The view box needs xmin < xmax and ymin < ymax.")
        out["box"] = b
    else:
        out["center"] = _numbers(raw["center"], 2, "The view centre")
        z = raw.get("zoom")
        if z is None:
            raise BookmarkFileError("The view gives a centre but no zoom; add zoom: (for example 15).")
        if not _is_num(z) or not 0 <= z <= 30:
            raise BookmarkFileError(f"The view's zoom must be a number from 0 to 30, not '{z}'.")
        out["zoom"] = z
    if forms and forms[0] != "center" and raw.get("zoom") is not None:
        raise BookmarkFileError("The view gives a zoom with a fit or a box; give a zoom only with a centre.")
    if out.get("fit") == "rois" and not has_rois:
        raise BookmarkFileError("The view asks to fit the ROIs, but the settings list no ROI.")
    c = raw.get("canvas", list(DEFAULT_CANVAS))
    c = _numbers(c, 2, "The view canvas")
    if c[0] <= 0 or c[1] <= 0:
        raise BookmarkFileError("The view canvas needs two sizes above 0 (pixels).")
    m = raw.get("margin", DEFAULT_MARGIN)
    if not _is_num(m) or not 0 <= m < 0.5:
        raise BookmarkFileError(f"The view margin must be a number from 0 to below 0.5, not '{m}'.")
    out["canvas"], out["margin"] = c, m
    return out


def normalize_settings(raw, file=None, sha256=None):
    """The settings dict with every default filled in (the rules of load_settings) from a parsed object."""
    if not isinstance(raw, dict):
        raise BookmarkFileError("The settings file is not a map of keys (title:, dataset:, layers: ...).")
    _unknown(raw, TOP_KEYS, "the settings file")
    title = raw.get("title")
    if title is None or (isinstance(title, str) and not title.strip()):
        raise BookmarkFileError("The settings file needs a title.")
    title = str(title).strip()
    if len(title) > 200:
        raise BookmarkFileError(f"The title has {len(title)} characters; CartoScope keeps at most 200.")
    desc = raw.get("description")
    desc = "" if desc is None else str(desc).strip()
    if len(desc) > 5000:
        raise BookmarkFileError(f"The description has {len(desc)} characters; CartoScope keeps at most 5000.")
    ds = raw.get("dataset")
    if ds is not None and not isinstance(ds, str):
        raise BookmarkFileError("The settings' dataset must be the address of the Dataset's catalog.yaml.")
    layers_raw = raw.get("layers") or []
    if not isinstance(layers_raw, list):
        raise BookmarkFileError("The settings' layers must be a list.")
    layers, seen = [], set()
    for i, lr in enumerate(layers_raw, 1):
        lay = _norm_layer(i, lr)
        if (lay["kind"], lay["id"]) in seen:
            raise BookmarkFileError(f"The settings list the {lay['kind']} layer {lay['id']} twice.")
        seen.add((lay["kind"], lay["id"]))
        layers.append(lay)
    rois_raw = raw.get("rois") or []
    if not isinstance(rois_raw, list):
        raise BookmarkFileError("The settings' rois must be a list.")
    rois = [_norm_roi(i, r) for i, r in enumerate(rois_raw, 1)]
    if not layers and not rois:
        raise BookmarkFileError("The settings file lists no layer and no ROI, and CartoScope cannot open an empty "
                                "Bookmark.")
    view = _norm_view(raw.get("view"), bool(rois))
    d = Path(file).resolve().parent if file else Path.cwd()
    return {"title": title, "description": desc, "dataset": ds, "layers": layers, "rois": rois, "view": view,
            "_file": str(Path(file).resolve()) if file else None, "_dir": str(d), "_sha256": sha256, "_raw": raw}


def load_settings(path):
    """The settings of a YAML (or .json) file, normalised: every default filled in; "_file", "_sha256", "_raw"
    (the object as written) and "_dir" (the folder paths in it are relative to) added."""
    p = Path(path)
    if not p.is_file():
        raise BookmarkFileError(f"The settings file {path} was not found.")
    data = p.read_bytes()
    try:
        raw = miniyaml.loads_file(p)
    except miniyaml.YamlError as e:
        raise BookmarkFileError(f"The settings file {p.name}, {e}.") from None
    return normalize_settings(raw, file=p, sha256=_sha(data))


# ---------------------------------------------------------------- ROI files

@dataclass
class Roi:
    title: str
    color: str
    zoom: object
    loading: str
    coordinates: list          # MultiPolygon coordinates, exactly as read (open rings closed)
    file: str                  # the path as written in the settings (or as given)
    sha256: str
    color_given: bool = True   # False when the colour is the default, not read from the file or the settings


def _parts(geom):
    """MultiPolygon coordinates of a Polygon or MultiPolygon geometry, or None for another geometry."""
    if not isinstance(geom, dict):
        return None
    t, c = geom.get("type"), geom.get("coordinates")
    if t == "Polygon" and isinstance(c, list):
        return [c]
    if t == "MultiPolygon" and isinstance(c, list):
        return c
    return None


def _close(parts, label):
    out = []
    for part in parts:
        if not isinstance(part, list) or not part:
            raise BookmarkFileError(f"ROI file {label} holds a polygon with no ring.")
        rings = []
        for ring in part:
            if (not isinstance(ring, list) or len(ring) < 3
                    or not all(isinstance(p, list) and len(p) >= 2 and _is_num(p[0]) and _is_num(p[1])
                               for p in ring)):
                raise BookmarkFileError(f"ROI file {label} holds a ring that is not a list of at least three "
                                        "[x, y] points.")
            if ring[0][:2] != ring[-1][:2]:
                ring = ring + [list(ring[0])]
            rings.append(ring)
        out.append(rings)
    return out


def _file_rois(obj, label, stem):
    """[{title, color, zoom, loading, parts}] of the object of an ROI file."""
    found = []

    def take(item, top=False):
        if isinstance(item, list):
            for x in item:
                take(x)
            return
        if not isinstance(item, dict):
            return
        t = item.get("type")
        if t == "FeatureCollection":
            for x in item.get("features") or []:
                take(x)
            return
        if t == "Feature":
            props = item.get("properties") or {}
            parts = _parts(item.get("geometry"))
            if parts is not None:
                found.append({"title": props.get("title", props.get("name")), "color": props.get("color"),
                              "zoom": props.get("zoomLevel"), "loading": props.get("expectedLoadingOption"),
                              "parts": parts})
            return
        if t in ("Polygon", "MultiPolygon"):
            found.append({"title": None, "color": None, "zoom": None, "loading": None, "parts": _parts(item)})
            return
        g = item.get("geometry")
        if isinstance(g, dict):                          # the CartoScope ROI file: {title, color, ..., geometry}
            inner = g.get("geometry") if g.get("type") == "Feature" else g
            props = (g.get("properties") or {}) if g.get("type") == "Feature" else {}
            parts = _parts(inner)
            if parts is not None:
                found.append({"title": item.get("title", props.get("title", props.get("name"))),
                              "color": item.get("color", props.get("color")),
                              "zoom": item.get("zoomLevel", props.get("zoomLevel")),
                              "loading": item.get("expectedLoadingOption", props.get("expectedLoadingOption")),
                              "parts": parts})

    take(obj, True)
    if not found:
        raise BookmarkFileError(f"ROI file {label} is not an ROI file: it holds no polygon.")
    for r in found:
        r["parts"] = _close(r["parts"], label)
        if r["title"] is not None:
            r["title"] = str(r["title"])
    if len(found) == 1 and not found[0]["title"]:
        found[0]["title"] = stem
    return found


def read_rois(specs, base_dir):
    """Roi list of settings ROI entries (maps with file, titles, title, color; or plain paths), paths relative to
    base_dir; a pattern's files are taken in name order."""
    out, where = [], {}
    for spec in specs or []:
        if isinstance(spec, str):
            spec = {"file": spec}
        spec = {"titles": None, "title": None, "color": None, **spec}
        pat = spec["file"]
        full = pat if os.path.isabs(pat) else os.path.join(str(base_dir), pat)
        files = sorted(glob.glob(full)) if any(c in pat for c in "*?[") else ([full] if os.path.isfile(full) else [])
        if not files:
            raise BookmarkFileError(f"ROI file {pat} was not found (looked beside the settings file).")
        got = []
        for f in files:
            label = pat if len(files) == 1 else os.path.relpath(f, str(base_dir))
            data = Path(f).read_bytes()
            try:
                obj = json.loads(data.decode("utf-8-sig"))
            except (ValueError, UnicodeDecodeError):
                raise BookmarkFileError(f"ROI file {label} is not an ROI file: it is not JSON.") from None
            rec = os.path.basename(f) if os.path.isabs(pat) else (label if len(files) > 1 else pat)
            for r in _file_rois(obj, label, Path(f).name.split(".")[0]):
                if not r["title"]:
                    raise BookmarkFileError(f"An ROI of {label} has no title; give one with title: in the settings.")
                got.append((r, rec, _sha(data)))
        titles_here = [r["title"] for r, _, _ in got]
        for t in titles_here:
            if titles_here.count(t) > 1:
                raise BookmarkFileError(f"Two ROIs are titled '{t}' in {pat}; CartoScope tells ROIs apart by "
                                        "title, so give one of them another title.")
        if spec["titles"]:
            by = {r["title"]: (r, rec, s) for r, rec, s in got}
            missing = [t for t in spec["titles"] if t not in by]
            if missing:
                raise BookmarkFileError(f"ROI file {pat} has no ROI titled '{missing[0]}'; it has: "
                                        f"{', '.join(titles_here)}.")
            got = [by[t] for t in spec["titles"]]
        if spec["title"]:
            if len(got) != 1:
                raise BookmarkFileError(f"The settings give title: for {pat}, which holds {len(got)} ROIs; pick "
                                        "them with titles: instead.")
            got[0][0]["title"] = spec["title"]
        for r, rec, s in got:
            given = spec["color"] or r["color"]
            color = _color(given, f"ROI '{r['title']}' of {rec}") if given else DEFAULT_ROI_COLOR
            if r["title"] in where:
                raise BookmarkFileError(f"Two ROIs are titled '{r['title']}' ({where[r['title']]}, {rec}); "
                                        "CartoScope tells ROIs apart by title, so give one of them another title.")
            where[r["title"]] = rec
            out.append(Roi(title=r["title"], color=color,
                           zoom=r["zoom"] if r["zoom"] is not None else DEFAULT_ROI_ZOOM,
                           loading=r["loading"] or "all", coordinates=r["parts"], file=rec, sha256=s,
                           color_given=bool(given)))
    return out


def _ring_area(ring):
    a = 0.0
    for (x0, y0, *_), (x1, y1, *_) in zip(ring, ring[1:] + ring[:1]):
        a += x0 * y1 - x1 * y0
    return a / 2


def roi_area(parts):
    """Planar area in µm² (outer rings minus holes)."""
    total = 0.0
    for part in parts:
        if part:
            total += abs(_ring_area(part[0])) - sum(abs(_ring_area(r)) for r in part[1:])
    return total


def _vertices(parts):
    n = 0
    for part in parts:
        for ring in part:
            n += len(ring) - (1 if len(ring) > 1 and ring[0][:2] == ring[-1][:2] else 0)
    return n


def _bbox(roi_list):
    xs = [p[0] for r in roi_list for part in r.coordinates for ring in part for p in ring]
    ys = [p[1] for r in roi_list for part in r.coordinates for ring in part for p in ring]
    return min(xs), min(ys), max(xs), max(ys)


# ---------------------------------------------------------------- building the Bookmark

def _bg_title(key):
    for pat, name in BG_RULES:
        if re.search(pat, key, re.I):
            return name
    return key


def _factor_title(f):
    fid, name = str(f["id"]), f.get("name")
    if name and str(name) != fid:
        return str(name)
    for pat, tmpl in FACTOR_RULES:
        m = re.search(pat, str(name or fid), re.I)
        if m:
            return tmpl.format(id=fid, **m.groupdict())
    return fid


def _bg_asset(cat, spec, notes):
    key = spec["id"]
    bm = cat.basemaps()
    if key not in bm:
        raise BookmarkFileError(f"The Catalog has no background '{key}'; it has: {', '.join(map(str, bm)) or 'none'}.")
    v = bm[key]
    cid = cat.address.catalog_id
    if isinstance(v, dict):
        variants = [k for k in ("dark", "light") if v.get(k)]
        if not variants:
            raise BookmarkFileError(f"Background {key} of the Catalog names no dark or light file.")
        show = spec.get("variant") or v.get("default") or variants[0]
        if show not in variants:
            raise BookmarkFileError(f"Background {key} has no variant '{show}'; it has: {', '.join(variants)}.")
        opts = {k: k for k in variants}
        opts.update(catalogId=cid, basemapKey=key)
        tog = {k: k == show for k in variants}
        urls = {k: cat.link(v[k]) for k in variants}
    else:
        if spec.get("variant"):
            raise BookmarkFileError(f"Background {key} has one file, so it takes no variant.")
        opts = {key: key, "catalogId": cid, "basemapKey": key}
        tog = {key: True}
        urls = {key: cat.link(v)}
    return {"title": _bg_title(key), "assetType": "bg", "options": opts, "toggledOptions": tog, "assetUrls": urls,
            "styles": {"color": "#ccc", "radius": 2.2, "opacity": spec.get("opacity", 0.8),
                       "visibility": spec.get("visible", True)}}


def _false(v):
    return v is False or (isinstance(v, str) and v.lower() == "false")


def _factor_modes(cat, f, notes):
    """(modes in order (lower case), RAW_PIXEL id w, hasK2)."""
    pm = {k: v for k, v in (f.get("pmtiles") or {}).items() if not _false(v) and v is not None}
    w = f.get("raw_pixel_col") or f.get("decode_id") or f["id"]
    w = str(w)
    sge_all = (cat.assets.get("sge") or {}).get("all")
    offered = bool(sge_all) and not ("raw_pixel_col" in f and (f["raw_pixel_col"] is None
                                                                 or _false(f["raw_pixel_col"])))
    offered = offered and not _false((f.get("pmtiles") or {}).get("raw_pixel"))
    hask2 = False
    if offered:
        fields, _, note = cat.pixel_fields()
        if fields is None:
            notes.append(note)
        else:
            low = {x.lower() for x in fields}
            offered = w.lower() in low or (w + "_K1").lower() in low
            hask2 = offered and all(f"{w}_{s}".lower() in low for s in ("K2", "P2", "K3", "P3"))
    modes = [k.lower() for k in pm if offered or k.lower() != "raw_pixel"]
    if offered and "raw_pixel" not in modes:
        modes.append("raw_pixel")
    if "cells" in modes and "boundaries" in modes and "cells_boundaries" not in modes:
        modes.append("cells_boundaries")
    return modes, w, hask2


def _mode_id(f, mode, w):
    return {"hex_coarse": f.get("model_id"), "hex_fine": f.get("proj_id"), "hex": f.get("model_id"),
            "raster": f.get("decode_id"), "raw_pixel": w,
            "cells": f.get("cells_id") or f["id"], "boundaries": f.get("cells_id") or f["id"],
            "cells_boundaries": f.get("cells_id") or f["id"]}.get(mode, f["id"])


def _catalog_alias(cat, f):
    if not f.get("alias"):
        return {}
    rows = cat.table(f["alias"])
    cols = _cols(rows)
    idc = next((cols[c] for c in ("index", "name", "k", "factor", "id") if c in cols), None)
    ac = cols.get("alias")
    if idc is None or ac is None:
        return {}
    return {(r.get(idc) or "").strip(): (r.get(ac) or "") for r in rows}


def _top_genes(cat, f):
    if not f.get("de"):
        return {}
    rows = cat.table(f["de"])
    cols = _cols(rows)
    fc, gc = cols.get("factor"), cols.get("gene")
    sc = next((cols[c] for c in ("chisq", "chi2", "chi_sq", "chi-square") if c in cols), cols.get("gene_total"))
    if fc is None or gc is None or sc is None:
        return {}
    by = {}
    for r in rows:
        try:
            v = float(r.get(sc) or 0)
        except ValueError:
            v = 0.0
        by.setdefault((r.get(fc) or "").strip(), []).append((v, r.get(gc)))
    return {k: [g for _, g in sorted(v, key=lambda t: -t[0])[:20]] for k, v in by.items()}


def _weights(cat, f):
    if not f.get("info"):
        return None
    rows = cat.table(f["info"])
    cols = _cols(rows)
    fc, wc = cols.get("factor"), cols.get("weight")
    if fc is None or wc is None:
        return None
    out = {}
    for r in rows:
        try:
            out[(r.get(fc) or "").strip()] = float(r.get(wc))
        except (TypeError, ValueError):
            pass
    return out


def _rgb_rows(cat, f):
    value = f.get("shared_rgb") or f.get("rgb")
    if not value:
        return []
    rows = cat.table(value)
    cols = _cols(rows)
    idc = cols.get("name") or (list(rows[0].keys())[0] if rows else None)
    out = []
    for r in rows:
        try:
            rgb = [float(r[cols[c]]) for c in ("r", "g", "b")]
        except (KeyError, TypeError, ValueError):
            raise BookmarkFileError(f"The colour table {value} of the Catalog has no numeric R, G and B.") from None
        scale = 255.0 if all(v <= 1 for v in rgb) else 1.0
        out.append((str(r[idc]).strip(), {"r": _js_round(rgb[0] * scale), "g": _js_round(rgb[1] * scale),
                                          "b": _js_round(rgb[2] * scale), "a": 1}))
    return out


def _check_ids(given, ids, label, lid):
    bad = [k for k in given if k not in ids]
    if bad:
        if all(re.fullmatch(r"\d+", i) for i in ids) and ids:
            have = f"factors {min(map(int, ids))} to {max(map(int, ids))}"
        else:
            have = f"factors {', '.join(ids)}"
        raise BookmarkFileError(f"{label} has a row for factor {bad[0]}, but layer {lid} has {have}.")


def _factor_asset(cat, spec, names, colors, notes, names_label="The names given", colors_label="The colours given"):
    """(asset, weights or None) for a factor layer; names / colors {factor id: value} or None."""
    f = cat.factor(spec["id"])
    fid = str(f["id"])
    modes, w, hask2 = _factor_modes(cat, f, notes)
    if not modes:
        raise BookmarkFileError(f"Factor layer {fid} offers no mode in this Catalog.")
    want = spec.get("mode")
    show = want or next((m for m in MODE_ORDER if m in modes), modes[0])
    if show not in modes:
        raise BookmarkFileError(f"Factor layer {fid} has no mode '{want}' in this Catalog; it has: "
                                f"{', '.join(sorted(modes))}.")
    pm = f.get("pmtiles") or {}
    opts = {m.upper(): _mode_id(f, m, w) for m in modes}
    rgb = _rgb_rows(cat, f)
    ids = [i for i, _ in rgb]
    if names:
        _check_ids(names, ids, names_label, fid)
    if colors:
        _check_ids(colors, ids, colors_label, fid)
    given_names = bool(names) and any(v for v in names.values())
    alias_source = GIVEN_ALIAS_SOURCE if given_names else "yaml"
    opts["catalogId"] = cat.address.catalog_id
    opts["alias_source"] = alias_source
    opts["hasK2"] = hask2
    if rgb:
        opts["factorToggleStates"] = [True] * len(rgb)
    opts["interactionMode"] = "pinned"
    urls = {}
    for m in modes:
        if m == "raw_pixel":
            urls["RAW_PIXEL"] = cat.link(cat.assets["sge"]["all"])
        elif m == "cells_boundaries":
            urls["CELLS_BOUNDARIES"] = json.dumps({"CELLS": cat.link(pm["cells"]),
                                                   "BOUNDARIES": cat.link(pm["boundaries"])}, separators=(",", ":"))
        else:
            key = next(k for k in pm if k.lower() == m)
            urls[m.upper()] = cat.link(pm[key])
    if f.get("alias_ai"):
        urls["ALIAS_AI"] = cat.link(f["alias_ai"])
    if f.get("de"):
        urls["DE_TSV"] = cat.link(f["de"])
    alias = _catalog_alias(cat, f)
    top = _top_genes(cat, f)
    props = []
    for i, col in rgb:
        if colors and i in colors:
            h = colors[i].lstrip("#")
            col = {"r": int(h[0:2], 16), "g": int(h[2:4], 16), "b": int(h[4:6], 16), "a": 1}
        a = names[i] if names and i in names else alias.get(i, "")
        props.append({"id": i, "color": col, "alias": a, "topN": top.get(i, [])})
    if show.upper() not in TESTED_MODES:
        notes.append(f"Factor layer {fid} is shown in the mode {show.upper()}, which has not been tested from a file.")
    asset = {"title": _factor_title(f), "assetType": "factor", "factorId": fid, "options": opts,
             "toggledOptions": {m.upper(): m == show for m in modes}, "assetUrls": urls}
    if props:
        asset["properties"] = props
    asset["styles"] = {"color": "#ccc", "radius": 2.2, "opacity": spec.get("opacity", 0.8),
                       "visibility": spec.get("visible", True)}
    asset["interactionMode"] = "pinned"
    asset["alias_source"] = alias_source
    asset["hasK2"] = hask2
    wt = _weights(cat, f)
    if wt is not None:
        order = ids or list(wt)
        wt = {k: wt[k] for k in order if k in wt}
    return asset, wt


def _gene_asset(cat, spec):
    g = spec["id"]
    b, file = cat.gene_bin(g)
    return {"title": g, "assetType": "gene", "options": {g: b, "catalogId": cat.address.catalog_id},
            "toggledOptions": {g: True}, "assetUrls": {g: cat.link(file)},
            "styles": {"color": spec["color"], "radius": spec.get("radius", 2.2), "opacity": spec.get("opacity", 0.8),
                       "visibility": spec.get("visible", True)}}


def _roi_asset(roi, catalog_id):
    return {"title": roi.title, "assetType": "roi",
            "options": {"color": roi.color, "expectedLoadingOption": roi.loading, "zoomLevel": roi.zoom,
                        "geometry": {"type": "Feature", "properties": {},
                                     "geometry": {"type": "MultiPolygon", "coordinates": roi.coordinates}},
                        "catalogId": catalog_id, "customTitle": roi.title},
            "toggledOptions": {}, "assetUrls": {},
            "styles": {"color": roi.color, "radius": 2.2, "opacity": 0.8, "visibility": True}}


# Written so that the Layer drawer starts closed: open (CartoScope's choice when the key is absent) it covers the
# left of the map, and a view fitted to the ROIs is then off-centre with part of it hidden (seen on the test site).
EXTRAS = {"openLayerDrawer": False}

_FILLER = {"toggledOptions": {}, "assetUrls": {}, "properties": [],
           "styles": {"color": "", "radius": 0, "opacity": 1, "visibility": True}, "factorToggleStates": []}


def _view_state(view, rois, cat):
    """(viewState dict, (x_um, y_um, zoom)) of a normalised view."""
    if "center" in view:
        x, y = view["center"]
        z = float(view["zoom"])
    else:
        if "box" in view:
            x0, y0, x1, y1 = view["box"]
        elif view.get("fit") == "rois":
            x0, y0, x1, y1 = _bbox(rois)
        else:
            _, bounds, _ = cat.pixel_fields()
            if bounds is None:
                raise BookmarkFileError("The extent of this Dataset could not be read, so give the view as a box "
                                        "or a centre and zoom.")
            x0, y0, x1, y1 = bounds
        x, y = (x0 + x1) / 2, (y0 + y1) / 2
        z = fit_zoom(x1 - x0, y1 - y0, tuple(view.get("canvas", DEFAULT_CANVAS)), view.get("margin", DEFAULT_MARGIN))
    lng, lat = lnglat(x, y)
    return {"lng": round(lng, 12), "lat": round(lat, 12), "zoom": round(z, 6)}, (x, y, z)


def _rel(path):
    """A path as recorded in made_with: as written when relative, the file name when absolute."""
    return os.path.basename(path) if os.path.isabs(path) else path


def _clean_raw(raw):
    """The settings as written, with any absolute file path replaced by its file name (made_with holds no machine
    path)."""
    if not isinstance(raw, dict):
        return raw
    out = dict(raw)
    if isinstance(out.get("layers"), list):
        lays = []
        for lay in out["layers"]:
            if isinstance(lay, dict):
                lay = {k: (_rel(v) if k in ("names", "colors") and isinstance(v, str) else v) for k, v in lay.items()}
            lays.append(lay)
        out["layers"] = lays
    if isinstance(out.get("rois"), list):
        out["rois"] = [_rel(r) if isinstance(r, str) else
                       ({k: (_rel(v) if k == "file" and isinstance(v, str) else v) for k, v in r.items()}
                        if isinstance(r, dict) else r) for r in out["rois"]]
    return out


def _given_sha(items):
    return _sha(json.dumps(sorted(items.items()), ensure_ascii=False).encode("utf-8"))


def _layer_tables(settings, layer, names, colors):
    """(names, colors, tables, given) for one factor layer: the caller's dicts win over the settings' files."""
    lid = layer["id"]
    tables, given = [], []
    nm = cl = None
    nlabel, clabel = "The names given", "The colours given"
    if names and lid in names:
        nm = {str(k): str(v) for k, v in names[lid].items()}
        given.append({"layer": lid, "what": "names", "count": len(nm), "sha256": _given_sha(nm)})
        nlabel = f"The names given for layer {lid}"
    elif layer.get("names"):
        p = layer["names"]
        full = p if os.path.isabs(p) else os.path.join(settings["_dir"], p)
        rows, sha = _read_tsv(full, "Names table")
        nm = _names_from_rows(rows, f"Names table {p}")
        tables.append({"layer": lid, "what": "names", "path": _rel(p), "sha256": sha})
        nlabel = f"Names table {p}"
    if colors and lid in colors:
        cl = {str(k): _color(v, f"The colours given for layer {lid}") for k, v in colors[lid].items()}
        given.append({"layer": lid, "what": "colors", "count": len(cl), "sha256": _given_sha(cl)})
        clabel = f"The colours given for layer {lid}"
    elif layer.get("colors"):
        p = layer["colors"]
        full = p if os.path.isabs(p) else os.path.join(settings["_dir"], p)
        rows, sha = _read_tsv(full, "Colours table")
        cl = _colors_from_rows(rows, p)
        tables.append({"layer": lid, "what": "colors", "path": _rel(p), "sha256": sha})
        clabel = f"Colours table {p}"
    return nm, cl, tables, given, nlabel, clabel


def _dedupe(notes):
    out = []
    for n in notes:
        if n and n not in out:
            out.append(n)
    return out


def _build(settings, catalog, rois, names=None, colors=None, site_url=None):
    """(bookmark, info) where info holds notes, per-layer summaries and the view in µm."""
    notes, assets, weights, tables, given, summary = [], [], {}, [], [], []
    has_factor = False
    for lay in settings["layers"]:
        if lay["kind"] == "background":
            a = _bg_asset(catalog, lay, notes)
            summary.append({"kind": "background", "id": lay["id"], "title": a["title"],
                            "mode": next((k for k, v in a["toggledOptions"].items() if v), None)})
        elif lay["kind"] == "factor":
            has_factor = True
            nm, cl, tb, gv, nl, cll = _layer_tables(settings, lay, names, colors)
            tables += tb
            given += gv
            a, wt = _factor_asset(catalog, lay, nm, cl, notes, nl, cll)
            if wt is not None:
                weights[a["factorId"]] = wt
            summary.append({"kind": "factor", "id": lay["id"], "title": a["title"],
                            "mode": next((k for k, v in a["toggledOptions"].items() if v), None)})
        else:
            a = _gene_asset(catalog, lay)
            summary.append({"kind": "gene", "id": lay["id"], "title": a["title"], "mode": None})
        assets.append(a)
    for r in rois:
        assets.append(_roi_asset(r, catalog.address.catalog_id))
    assets.append({"title": "orientation", "assetType": "orientation",
                   "options": {"bearing": 0, "pitch": 0, "flipHorizontal": False}, **json.loads(json.dumps(_FILLER))})
    meta = {"schemaVersion": 3, "openFactorDrawer": False}
    if has_factor:
        meta["factorWeights"] = weights
    meta["mapDisplay"] = {"overviewMapSize": "full", "scaleBarVisible": True, "scaleBarMode": "auto",
                          "scaleBarValueUm": 100}
    meta["openRoiDrawer"] = False
    assets.append({"title": "bookmark_metadata", "assetType": "bookmark_metadata", "options": meta,
                   **json.loads(json.dumps(_FILLER))})
    vs, (x, y, z) = _view_state(settings["view"], rois, catalog)
    addr = catalog.address
    made_with = {"tool": TOOL, "writer": WRITER, "site": site(site_url),
                 "catalog": {"url": addr.catalog_url, "sha256": catalog.sha256}}
    if settings.get("_file"):
        made_with["settings_file"] = {"name": os.path.basename(settings["_file"]), "sha256": settings["_sha256"]}
    made_with["settings"] = _clean_raw(settings.get("_raw"))
    made_with["dataset"] = addr.address
    if tables:
        made_with["tables"] = tables
    if given:
        made_with["given"] = given
    rf = []
    for r in rois:
        if rf and rf[-1]["path"] == r.file and rf[-1]["sha256"] == r.sha256:
            rf[-1]["titles"].append(r.title)
        else:
            rf.append({"path": r.file, "sha256": r.sha256, "titles": [r.title]})
    made_with["roi_files"] = rf
    bm = {"format": FORMAT, "version": VERSION, "description": settings.get("description", ""), "viewState": vs,
          "assets": assets, "kind": "single", "title": settings["title"],
          "dataset": {"catalogId": addr.catalog_id, "provider": "S3", "yaml": addr.yaml, "bucket": addr.bucket,
                      "uri": addr.uri},
          "extras": dict(EXTRAS), "made_with": made_with}
    info = {"notes": _dedupe(notes), "layers": summary, "view": {"x_um": x, "y_um": y, "zoom": vs["zoom"]}}
    return bm, info


def build(settings, catalog, rois, names=None, colors=None, site=None):
    """The Bookmark object (keys in CartoScope's order, `made_with` last) of normalised settings, a Catalog and
    the Roi list. names / colors: {factor layer id: {factor id: value}}, winning over the settings' tables."""
    return _build(settings, catalog, rois, names, colors, site)[0]


def dumps(bookmark):
    """The exact bytes written: one line of JSON (UTF-8, insertion order) and a newline, as text."""
    return json.dumps(bookmark, ensure_ascii=False, separators=(",", ":")) + "\n"


def _size_check(bm, text):
    n = len(bm["assets"])
    if n > MAX_ASSETS:
        raise BookmarkFileError(f"The Bookmark would hold {n} layers and ROIs; CartoScope opens up to {MAX_ASSETS}.")
    size = len(text.encode("utf-8"))
    if size > MAX_BYTES:
        raise BookmarkFileError(f"The Bookmark would be {size / 1024 / 1024:.0f} MB; CartoScope opens files up to "
                                "50 MB. Use fewer or simpler ROIs.")


def default_out(settings_path):
    """The Bookmark file written when none is named: the settings file's name without .yaml / .yml / .json (and a
    .bookmark before it), with .bookmark.json, beside it."""
    p = Path(settings_path)
    stem = re.sub(r"\.(ya?ml|json)$", "", p.name, flags=re.I)
    stem = re.sub(r"\.bookmark$", "", stem)
    return p.with_name(stem + ".bookmark.json")


def write(settings_path, out=None, dataset=None, fetcher=None, names=None, colors=None, site=None):
    """Write the Bookmark file of a settings file. dataset overrides the settings' dataset; names / colors as in
    build(). Returns {out, sha256, bytes, title, dataset, catalog_id, layers, rois, view, notes}."""
    st = load_settings(settings_path)
    ds = dataset or st["dataset"]
    if not ds:
        raise BookmarkFileError("The settings file needs a dataset: the address of the Dataset's catalog.yaml.")
    cat = load_catalog(ds, fetcher)
    rois = read_rois(st["rois"], st["_dir"])
    bm, info = _build(st, cat, rois, names, colors, site)
    text = dumps(bm)
    _size_check(bm, text)
    out = Path(out) if out else default_out(settings_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    data = text.encode("utf-8")
    out.write_bytes(data)
    return {"out": str(out), "sha256": _sha(data), "bytes": len(data), "title": st["title"],
            "dataset": cat.address.address, "catalog_id": cat.address.catalog_id, "layers": info["layers"],
            "rois": [{"title": r.title, "color": r.color, "parts": len(r.coordinates),
                      "vertices": _vertices(r.coordinates), "area_um2": roi_area(r.coordinates), "file": r.file}
                     for r in rois],
            "view": info["view"], "notes": info["notes"]}


# ---------------------------------------------------------------- reading a Bookmark file

def _load_bookmark(path):
    p = Path(path)
    if not p.is_file():
        raise BookmarkFileError(f"The Bookmark file {path} was not found.")
    data = p.read_bytes()
    try:
        bm = json.loads(data.decode("utf-8-sig"))
    except (ValueError, UnicodeDecodeError):
        raise BookmarkFileError(f"{p.name} is not a CartoScope Bookmark file.") from None
    if not isinstance(bm, dict):
        raise BookmarkFileError(f"{p.name} is not a CartoScope Bookmark file.")
    if "format" in bm and bm["format"] != FORMAT:
        raise BookmarkFileError(f"{p.name} is not a CartoScope Bookmark file.")
    if "format" not in bm and not (isinstance(bm.get("assets"), (list, str)) and "dataset" in bm):
        raise BookmarkFileError(f"{p.name} is not a CartoScope Bookmark file.")
    if isinstance(bm.get("assets"), str):                # an online record may keep the asset list as text
        try:
            bm["assets"] = json.loads(bm["assets"])
        except ValueError:
            pass
    if isinstance(bm.get("dataset"), str):
        try:
            bm["dataset"] = json.loads(bm["dataset"])
        except ValueError:
            pass
    return bm, data


def _assets(bm):
    return [a for a in (bm.get("assets") or []) if isinstance(a, dict)] if isinstance(bm.get("assets"), list) else []


def _a_opts(a):
    return _obj(a.get("options")) or {}


def _a_tog(a):
    return _obj(a.get("toggledOptions")) or {}


def _a_urls(a):
    return _obj(a.get("assetUrls")) or {}


def _a_title(a):
    if a.get("assetType") == "roi":
        return _a_opts(a).get("customTitle") or a.get("title")
    return a.get("title")


def _roi_geom(a):
    g = _a_opts(a).get("geometry")
    if isinstance(g, str):
        try:
            g = json.loads(g)
        except ValueError:
            return None
    if isinstance(g, dict) and g.get("type") == "Feature":
        g = g.get("geometry")
    return _parts(g)


def _bg_key(a):
    o = _a_opts(a)
    if o.get("basemapKey"):
        return str(o["basemapKey"])
    keys = [k for k in o if k not in ("dark", "light", "id", "catalogId", "basemapKey", "rasterAdjustments",
                                      "customTitle")]
    return str(keys[0]) if keys else None


def _gene_names(a):
    return [k for k in _a_opts(a) if k not in ("id", "catalogId", "customTitle")]


def _shown(a):
    return next((k for k, v in _a_tog(a).items() if v is True), None)


def _style(a, key, default=None):
    s = a.get("styles")
    s = _obj(s) if not isinstance(s, dict) else s
    return (s or {}).get(key, default)


WRITTEN_OPTS = {"bg": {"dark", "light", "basemapKey", "catalogId"},
                "factor": {"catalogId", "alias_source", "hasK2", "interactionMode"},
                "gene": {"catalogId"},
                "roi": {"color", "expectedLoadingOption", "zoomLevel", "geometry", "catalogId", "customTitle"}}


def _safe(title):
    return re.sub(r"[^A-Za-z0-9._-]", "_", title) or "_"


def read(bookmark_path, out_prefix):
    """Turn a Bookmark file (CartoScope's download, ours, or an online record saved as JSON) into a settings file,
    ROI files, names and colours tables and a side file. Reads no network."""
    bm, _ = _load_bookmark(bookmark_path)
    if bm.get("kind") == "multi":
        raise BookmarkFileError("This is a multi-sample Bookmark; reading one into settings is not done yet.")
    prefix = str(out_prefix)
    base = os.path.basename(prefix)
    ds = bm.get("dataset") if isinstance(bm.get("dataset"), dict) else {}
    notes, layers, rois, extra_layers, kept_assets = [], [], [], [], []
    names_files, colors_files, tables = {}, {}, {}
    used, untitled = {}, 0
    roi_i = 0
    for a in _assets(bm):
        t = a.get("assetType")
        title = _a_title(a) or ""
        o = _a_opts(a)
        if t == "roi":
            roi_i += 1
            parts = _roi_geom(a)
            if parts is None:
                raise BookmarkFileError(f"ROI {roi_i} ('{title}') of the Bookmark has no geometry, so nothing was "
                                        "written.")
            if not title:
                untitled += 1
                title = f"ROI_untitled_{roi_i}"
                notes.append(f"ROI {roi_i} had no title and is named {title}.")
            color = o.get("color") or _style(a, "color") or DEFAULT_ROI_COLOR
            rois.append({"title": str(title), "color": str(color),
                         "zoom": o.get("zoomLevel", DEFAULT_ROI_ZOOM),
                         "loading": o.get("expectedLoadingOption") or "all", "parts": parts})
            rest = {k: v for k, v in o.items() if k not in WRITTEN_OPTS["roi"]}
            if rest:
                extra_layers.append({"title": title, "assetType": t, "options": rest})
            continue
        if t in BOOK_TYPES:
            kept_assets.append(a)
            continue
        lay = None
        if t == "bg":
            key = _bg_key(a)
            if key is None:
                key = "sge"
                notes.append(f"Background '{title}' names no key; its id in the settings is a guess (sge): check it.")
            lay = {"kind": "background", "id": key}
            tog = _a_tog(a)
            if "dark" in tog and "light" in tog:
                lay["variant"] = "dark" if tog.get("dark") else "light"
        elif t == "factor":
            fid = a.get("factorId")
            if fid is None:
                kept_assets.append(a)
                notes.append(f"Layer '{title}' names no factorId; it is kept in extra.json and left out of the "
                             "settings.")
                continue
            fid = str(fid)
            lay = {"kind": "factor", "id": fid}
            sh = _shown(a)
            if sh:
                lay["mode"] = sh.lower()
            props = a.get("properties") if isinstance(a.get("properties"), list) else []
            props = [p for p in props if isinstance(p, dict) and "id" in p]
            src = a.get("alias_source") or o.get("alias_source")
            if props:
                tables[fid] = props
                if src in ("manual", "upload") and any(p.get("alias") for p in props):
                    names_files[fid] = f"{prefix}.{_safe(fid)}.names.tsv"
                    lay["names"] = f"{base}.{_safe(fid)}.names.tsv"
                colors_files[fid] = f"{prefix}.{_safe(fid)}.colors.tsv"
                lay["colors"] = f"{base}.{_safe(fid)}.colors.tsv"
                notes.append(f"The colours of '{fid}' are in {base}.{_safe(fid)}.colors.tsv; delete the colors: line "
                             "of the settings to use the Catalog's colours.")
            states = a.get("factorToggleStates") or o.get("factorToggleStates")
            if isinstance(states, list) and False in states:
                hidden = [str(props[i]["id"]) if i < len(props) else str(i) for i, s in enumerate(states) if s is False]
                what = f"Factor {hidden[0]} of '{fid}' is" if len(hidden) == 1 else \
                    f"Factors {_and(hidden)} of '{fid}' are"
                notes.append(f"{what} hidden; settings cannot express that yet.")
        elif t == "gene" and len(_gene_names(a)) == 1:
            g = _gene_names(a)[0]
            lay = {"kind": "gene", "id": g}
            col = _style(a, "color")
            if isinstance(col, str) and HEX_RE.match(col):
                lay["color"] = col.upper()
            else:
                lay["color"] = "#FF00FF"
                notes.append(f"Gene layer {g} has no colour of the form #RRGGBB ('{col}'); the settings give #FF00FF.")
        elif t in ("gene", "gene_group"):
            kept_assets.append(a)
            notes.append(f"Layer '{title}' is a gene group; it is kept in extra.json and left out of the settings.")
            continue
        else:
            kept_assets.append(a)
            notes.append(f"Layer '{title}' ({t}) is of a type settings cannot express; it is kept in extra.json and "
                         "left out of the settings.")
            continue
        op = _style(a, "opacity", 0.8)
        lay["opacity"] = op if _is_num(op) else 0.8
        vis = _style(a, "visibility", True)
        lay["visible"] = vis if isinstance(vis, bool) else True
        if lay["kind"] == "gene":
            r = _style(a, "radius", 2.2)
            lay["radius"] = r if _is_num(r) and r > 0 else 2.2
        layers.append(lay)
        modes = {k for k in _a_tog(a)}
        rest = {k: v for k, v in o.items() if k not in WRITTEN_OPTS.get(t, set()) and k not in modes
                and not (k == "factorToggleStates" and isinstance(v, list) and False not in v)}
        top = {k: v for k, v in a.items() if k in ("isFocused", "factorToggleStates")
               and not (k == "factorToggleStates" and isinstance(v, list) and False not in v)}
        if a.get("interactionMode") not in (None, "pinned"):
            top["interactionMode"] = a["interactionMode"]
        if rest or top:
            extra_layers.append({"title": title, "assetType": t, **({"options": rest} if rest else {}), **top})
    seen = {}
    for r in rois:
        seen[r["title"]] = seen.get(r["title"], 0) + 1
    for tt, n in seen.items():
        if n > 1:
            notes.append(f"Two ROIs share the title '{tt}'; give one another title before writing a Bookmark from "
                         "these settings.")
    # orientation and tab state
    for a in kept_assets:
        if a.get("assetType") == "orientation":
            o = _a_opts(a)
            s = _orient_words(o)
            if s:
                notes.append(f"The Bookmark asks for {s}; settings cannot express rotation or flip, and CartoScope "
                             "does not restore them from a file on this build.")
    meta = next((_a_opts(a) for a in kept_assets if a.get("assetType") == "bookmark_metadata"), {})
    if (bm.get("extras") and bm.get("extras") != EXTRAS) or any(meta.get(k) for k in ("openFactorDrawer", "openRoiDrawer", "roiDrawer", "factorDrawer")):
        notes.append("The panel and drawer state of the tab is kept in extra.json.")
    # settings
    uri = ds.get("uri") or ""
    dataset = f"{uri.rstrip('/')}/{ds.get('yaml') or 'catalog.yaml'}" if uri.lower().startswith("s3://") else uri
    title = bm.get("title") if isinstance(bm.get("title"), str) and bm.get("title").strip() else None
    if title is None:
        title = ds.get("catalogId") or "Bookmark"
        notes.append(f"The Bookmark has no title; the settings use '{title}'.")
    settings = {"title": title.strip()[:200]}
    if bm.get("description"):
        settings["description"] = str(bm["description"])
    settings["dataset"] = dataset
    if layers:
        settings["layers"] = layers
    if rois:
        settings["rois"] = [{"file": f"{base}.rois.geojson"}]
    vs = bm.get("viewState") if isinstance(bm.get("viewState"), dict) else None
    view = None
    if vs and all(_is_num(vs.get(k)) for k in ("lng", "lat", "zoom")):
        x, y = um(vs["lng"], vs["lat"])
        view = {"center": [round(x, 3), round(y, 3)], "zoom": round(vs["zoom"], 6)}
        settings["view"] = view
    else:
        notes.append("The Bookmark has no view, so the settings name none: a Bookmark written from them fits the "
                     "ROIs or the whole Dataset.")
    # write
    outs = []
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)

    def put(path, text):
        Path(path).write_text(text, encoding="utf-8")
        outs.append(str(path))

    put(f"{prefix}.settings.yaml", miniyaml.dump(settings))
    roi_files = []
    if rois:
        feats = []
        for r in rois:
            props = {"title": r["title"], "name": r["title"], "color": r["color"]}
            if r["zoom"] != DEFAULT_ROI_ZOOM:
                props["zoomLevel"] = r["zoom"]
            if r["loading"] != "all":
                props["expectedLoadingOption"] = r["loading"]
            feats.append({"type": "Feature", "properties": props,
                          "geometry": {"type": "MultiPolygon", "coordinates": r["parts"]}})
        put(f"{prefix}.rois.geojson", json.dumps({"type": "FeatureCollection", "features": feats},
                                                 ensure_ascii=False) + "\n")
        names_used = set()
        for r in rois:
            nm = _safe(r["title"])
            k, cand = 1, nm
            while cand in names_used:
                k += 1
                cand = f"{nm}_{k}"
            names_used.add(cand)
            path = f"{prefix}.roi.{cand}.geojson"
            doc = {"catalogId": ds.get("catalogId"), "expectedLoadingOption": r["loading"], "zoomLevel": r["zoom"],
                   "title": r["title"], "color": r["color"],
                   "geometry": {"type": "Feature", "properties": {},
                                "geometry": {"type": "MultiPolygon", "coordinates": r["parts"]}}}
            put(path, json.dumps(doc, ensure_ascii=False) + "\n")
            roi_files.append(path)
    for fid, path in colors_files.items():
        lines = ["layer\tK\tname\thex\talias"]
        for p in tables[fid]:
            c = p.get("color") if isinstance(p.get("color"), dict) else {}
            try:
                hx = _hex(c["r"], c["g"], c["b"])
            except (KeyError, TypeError, ValueError):
                hx = ""
            alias = str(p.get("alias") or "").replace("\t", " ").replace("\n", " ")
            lines.append(f"{fid}\t{p['id']}\t{p['id']}\t{hx}\t{alias}")
        put(path, "\n".join(lines) + "\n")
    for fid, path in names_files.items():
        lines = ["K\tname"]
        for p in tables[fid]:
            alias = str(p.get("alias") or "").replace("\t", " ").replace("\n", " ")
            lines.append(f"{p['id']}\t{alias}")
        put(path, "\n".join(lines) + "\n")
    extra = {}
    if "savedAt" in bm:
        extra["savedAt"] = bm["savedAt"]
    if bm.get("extras") and bm.get("extras") != EXTRAS:
        extra["extras"] = bm["extras"]
    if isinstance(ds.get("info"), dict):
        extra["dataset_info"] = ds["info"]
    if isinstance(vs, dict):
        vrest = {k: v for k, v in vs.items() if k not in ("lng", "lat", "zoom")}
        if vrest:
            extra["viewState"] = vrest
    if extra_layers:
        extra["layers"] = extra_layers
    if kept_assets:
        extra["assets"] = kept_assets
    online = {k: v for k, v in bm.items() if k not in ("format", "version", "savedAt", "description", "viewState",
                                                       "assets", "kind", "title", "dataset", "extras", "made_with")}
    if online:
        extra["other_keys"] = online
    if "made_with" in bm:
        extra["made_with"] = bm["made_with"]
    put(f"{prefix}.extra.json", json.dumps(extra, ensure_ascii=False, indent=1) + "\n")
    notes = _dedupe(notes)
    put(f"{prefix}.read.txt", ("\n".join(notes) if notes else
                               "Everything in the Bookmark is in the settings and the ROI files.") + "\n")
    return {"settings": f"{prefix}.settings.yaml", "rois_geojson": f"{prefix}.rois.geojson" if rois else None,
            "roi_files": roi_files, "names": dict(names_files), "colors": dict(colors_files),
            "extra": f"{prefix}.extra.json", "note": f"{prefix}.read.txt", "outputs": outs,
            "summary": {"title": settings["title"], "dataset": dataset,
                        "layers": [f"{x['kind']} {x['id']}" for x in layers],
                        "rois": [r["title"] for r in rois], "view": view},
            "notes": notes}


def _orient_words(o):
    bits = []
    b = o.get("bearing")
    if _is_num(b) and b % 360:
        bits.append(f"a {_num((-b) % 360)}° rotation")
    p = o.get("pitch")
    if _is_num(p) and p:
        bits.append(f"a {_num(p)}° tilt")
    if o.get("flipHorizontal") is True:
        bits.append("a horizontal flip")
    return _and(bits)


# ---------------------------------------------------------------- check

class _Rows:
    def __init__(self):
        self.rows = []

    def add(self, severity, check, sentence, layer="", item="", bookmark="", analysis=""):
        self.rows.append({"severity": severity, "check": check, "layer": str(layer or ""), "item": str(item or ""),
                          "bookmark": "" if bookmark is None else str(bookmark),
                          "analysis": "" if analysis is None else str(analysis), "sentence": sentence})


def _ring_key(ring):
    pts = [list(p[:2]) for p in ring]
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts = pts[:-1]
    if _ring_area(pts + pts[:1]) < 0:
        pts = pts[::-1]
    i = min(range(len(pts)), key=lambda j: (pts[j][0], pts[j][1])) if pts else 0
    return pts[i:] + pts[:i]


def _shape(parts):
    out = []
    for part in parts:
        rings = [_ring_key(r) for r in part]
        if rings:
            rings = [rings[0]] + sorted(rings[1:], key=lambda r: tuple(r[0]) if r else ())
        out.append(rings)
    return sorted(out, key=lambda rs: tuple(rs[0][0]) if rs and rs[0] else ())


def _same_shape(a, b, tol):
    if len(a) != len(b):
        return False
    for pa, pb in zip(a, b):
        if len(pa) != len(pb):
            return False
        for ra, rb in zip(pa, pb):
            if len(ra) != len(rb):
                return False
            for (x0, y0), (x1, y1) in zip(ra, rb):
                if abs(x0 - x1) > tol or abs(y0 - y1) > tol:
                    return False
    return True


def _links(v):
    if isinstance(v, str):
        if v.startswith("{"):
            o = _obj(v)
            if o:
                return [x for x in o.values() if isinstance(x, str)]
        return [v]
    return []


def _check_file(bm, size, R):
    """Comparison 1: what CartoScope's reader would refuse. Returns True when nothing else can be compared."""
    if "format" not in bm:
        R.add("refused", "file", "This is an online Bookmark record, not a Bookmark file; CartoScope's Bookmark upload "
                                 "would refuse it.", item="format")
    v = bm.get("version")
    if "format" in bm:
        if v is None:
            R.add("refused", "file", "The file has no version, so CartoScope would refuse it.", item="version")
        elif not isinstance(v, int) or isinstance(v, bool) or v < 1:
            R.add("refused", "file", f"The file's version is '{v}', not a whole number, so CartoScope would call it "
                                     "damaged.", item="version", bookmark=v)
        elif v > VERSION:
            R.add("refused", "file", f"The file says version {v}; CartoScope opens version {VERSION} only.",
                  item="version", bookmark=v)
    k = bm.get("kind")
    if k == "multi":
        R.add("refused", "file", "This file is a multi-sample Bookmark; this check covers one Dataset only.",
              item="kind", bookmark=k)
        return True
    if "format" in bm and k is None:
        R.add("refused", "file", "The file has no kind, so CartoScope would call it damaged.", item="kind")
    elif k is not None and k != "single":
        R.add("refused", "file", f"The file's kind is '{k}'; CartoScope knows single and multi.", item="kind",
              bookmark=k)
    ds = bm.get("dataset")
    uri = ds.get("uri") if isinstance(ds, dict) else None
    if not isinstance(uri, str) or not URI_RE.match(uri):
        R.add("refused", "file", f"The file does not point to a valid dataset (dataset.uri is '{uri}'), so CartoScope "
                                 "would refuse it.", item="dataset.uri", bookmark=uri)
    if not isinstance(bm.get("assets"), list):
        R.add("refused", "file", "The file has no list of layers (assets), so CartoScope would call it damaged.",
              item="assets")
        return True
    if len(bm["assets"]) > MAX_ASSETS:
        R.add("refused", "file", f"The file holds {len(bm['assets'])} layers and ROIs; CartoScope opens up to "
                                 f"{MAX_ASSETS}.", item="assets", bookmark=len(bm["assets"]))
    if size > MAX_BYTES:
        R.add("refused", "file", f"The file is {size / 1024 / 1024:.0f} MB; CartoScope opens files up to 50 MB.",
              item="size", bookmark=size)
    vs = bm.get("viewState")
    if vs is not None and not isinstance(vs, dict):
        R.add("refused", "file", "The file's viewState is not an object, so CartoScope would call it damaged.",
              item="viewState")
    damaged = "CartoScope would refuse this file as damaged: "
    for i, a in enumerate(bm["assets"], 1):
        if not isinstance(a, dict):
            R.add("refused", "file", damaged + f"asset {i} is not an object.", item=f"asset {i}")
            continue
        t, title = a.get("assetType"), _a_title(a) or f"asset {i}"
        if not isinstance(t, str) or not t:
            R.add("refused", "file", damaged + f"layer '{title}' has no assetType.", layer=title, item="assetType")
            continue
        for key in ("options", "toggledOptions", "assetUrls"):
            if key in a and _obj(a[key]) is None:
                R.add("refused", "file", damaged + f"layer '{title}' has {key} that is not an object.", layer=title,
                      item=key)
        if t in ("bg", "factor", "gene", "gene_group") and "assetUrls" not in a:
            R.add("refused", "file", f"Layer '{title}' has no assetUrls, so CartoScope cannot restore it.",
                  layer=title, item="assetUrls")
        st = a.get("styles")
        if st is not None:
            if not isinstance(st, dict):
                R.add("refused", "file", damaged + f"layer '{title}' has styles that are not an object.", layer=title,
                      item="styles")
            else:
                for key in ("opacity", "radius"):
                    if key in st and not _is_num(st[key]):
                        kind = "text" if isinstance(st[key], str) else type(st[key]).__name__
                        R.add("refused", "file", damaged + f"layer '{title}' has {key} '{st[key]}' as {kind}, not a "
                                                           "number.", layer=title, item=f"styles.{key}",
                              bookmark=st[key])
                if "visibility" in st and not isinstance(st["visibility"], bool):
                    R.add("refused", "file", damaged + f"layer '{title}' has visibility '{st['visibility']}', not "
                                                       "true or false.", layer=title, item="styles.visibility")
                if "color" in st and not isinstance(st["color"], str):
                    R.add("refused", "file", damaged + f"layer '{title}' has a colour that is not text.", layer=title,
                          item="styles.color")
        im = a.get("interactionMode", _a_opts(a).get("interactionMode"))
        if im is not None and im not in ("hover", "pinned"):
            R.add("refused", "file", damaged + f"layer '{title}' has interactionMode '{im}'.", layer=title,
                  item="interactionMode")
        src = a.get("alias_source", _a_opts(a).get("alias_source"))
        if src is not None and src not in ALIAS_SOURCES:
            R.add("refused", "file", damaged + f"layer '{title}' has alias_source '{src}'.", layer=title,
                  item="alias_source")
        props = a.get("properties")
        if props is not None:
            if not isinstance(props, list):
                R.add("refused", "file", damaged + f"layer '{title}' has properties that are not a list.",
                      layer=title, item="properties")
            else:
                for p in props:
                    ok = isinstance(p, dict) and (isinstance(p.get("id"), str) or _is_num(p.get("id")))
                    c = p.get("color") if isinstance(p, dict) else None
                    ok = ok and (c is None or (isinstance(c, dict) and all(_is_num(c.get(x)) for x in "rgba")))
                    ok = ok and isinstance(p.get("alias", ""), str) and isinstance(p.get("topN", []), list)
                    if not ok:
                        R.add("refused", "file", damaged + f"layer '{title}' has a factor entry CartoScope does not "
                                                           "read.", layer=title, item="properties")
                        break
        if t == "roi" and _roi_geom(a) is None:
            R.add("refused", "file", f"ROI '{title}' has no polygon geometry, so CartoScope cannot draw it.",
                  layer=title, item="geometry")
    return False


def _layer_id(a):
    t = a.get("assetType")
    if t == "bg":
        return ("background", _bg_key(a))
    if t == "factor":
        return ("factor", str(a.get("factorId")) if a.get("factorId") is not None else None)
    if t == "gene":
        g = _gene_names(a)
        return ("gene", g[0] if len(g) == 1 else (a.get("title") or "/".join(g)))
    if t == "gene_group":
        return ("gene group", a.get("title"))
    return (t, a.get("title"))


def _kind_word(kind):
    return {"background": "Background", "factor": "Factor layer", "gene": "Gene layer"}.get(kind, f"Layer ({kind})")


def check(bookmark_path, settings_path=None, dataset=None, rois=(), names=None, colors=None, fetcher=None,
          tol_um=ROI_TOL_UM, report=None):
    """Compare a Bookmark file with the analysis: a settings file, or a Dataset address with ROI files, names and
    colours. With both, dataset overrides the settings' dataset, as in write(). Returns {ok, rows, differs, notes,
    skipped, report}."""
    if settings_path is None and dataset is None:
        raise BookmarkFileError("Give the check a settings file or a Dataset address.")
    if settings_path is not None and rois:
        raise BookmarkFileError("With a settings file the ROI files come from the settings; give ROI files only with "
                                "a Dataset address.")
    bm, data = _load_bookmark(bookmark_path)
    R = _Rows()
    skipped = []
    stop = _check_file(bm, len(data), R)
    st = exp = None
    names = names or {}
    colors = colors or {}
    if not stop:
        if settings_path is not None:
            st = load_settings(settings_path)
            ds = dataset or st["dataset"]
            if not ds:
                raise BookmarkFileError("The settings file needs a dataset: the address of the Dataset's catalog.yaml.")
            cat = load_catalog(ds, fetcher)
            an_rois = read_rois(st["rois"], st["_dir"])
            exp, _ = _build(st, cat, an_rois, names, colors)
        else:
            cat = load_catalog(dataset, fetcher)
            an_rois = read_rois([{"file": p} for p in rois], os.getcwd()) if rois else None
            skipped.append("No settings file was given, so the view, the list of layers, the shown modes and the gene "
                           "colours were not compared.")
            if an_rois is None:
                skipped.append("No ROI file was given, so the ROIs were not compared.")
        _compare(bm, cat, st, exp, an_rois, names, colors, tol_um, R)
    rows = R.rows
    bad = sum(1 for r in rows if r["severity"] in ("differs", "refused"))
    out = None
    if report:
        out = f"{report}.check.tsv"
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        cols = ("severity", "check", "layer", "item", "bookmark", "analysis", "sentence")
        clean = lambda s: str(s).replace("\t", " ").replace("\r", " ").replace("\n", " ")  # noqa: E731
        lines = ["\t".join(cols)] + ["\t".join(clean(r[c]) for c in cols) for r in rows]
        Path(out).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {"ok": bad == 0, "rows": rows, "differs": bad, "notes": sum(1 for r in rows if r["severity"] == "note"),
            "skipped": skipped, "report": out}


def _expected_tables(st, lid, names, colors):
    """(names, colors, names label, colours label) the analysis gives one factor layer."""
    if st is not None:
        lay = next((x for x in st["layers"] if x["kind"] == "factor" and x["id"] == lid), None)
        if lay is not None:
            nm, cl, _, _, nl, cll = _layer_tables(st, lay, names, colors)
            return nm, cl
    nm = {str(k): str(v) for k, v in names[lid].items()} if lid in names else None
    cl = {str(k): _color(v, f"The colours given for layer {lid}") for k, v in colors[lid].items()} \
        if lid in colors else None
    return nm, cl


def _compare(bm, cat, st, exp, an_rois, names, colors, tol, R):
    ds = bm.get("dataset") if isinstance(bm.get("dataset"), dict) else {}
    assets = _assets(bm)
    # 2. the same Dataset
    baddr = None
    uri = ds.get("uri")
    if isinstance(uri, str):
        try:
            baddr = parse_address(uri.rstrip("/") + "/" + (ds.get("yaml") or "catalog.yaml"))
        except BookmarkFileError:
            baddr = None
    if baddr is None:
        R.add("differs", "dataset", f"The Bookmark opens {uri}, which is not an s3:// Dataset; the analysis uses "
                                    f"{cat.address.address}.", item="uri", bookmark=uri, analysis=cat.address.uri)
    elif (baddr.uri, baddr.yaml) != (cat.address.uri, cat.address.yaml):
        R.add("differs", "dataset", f"The Bookmark opens {baddr.address}, but the analysis uses {cat.address.address}.",
              item="uri", bookmark=baddr.uri, analysis=cat.address.uri)
    # 3. the dataset block
    if baddr is not None:
        cid = ds.get("catalogId")
        if cid != baddr.catalog_id:
            R.add("differs", "dataset", f"The Bookmark names the Dataset '{cid}', but its address ends in "
                                        f"'{baddr.catalog_id}'.", item="catalogId", bookmark=cid,
                  analysis=baddr.catalog_id)
        prov = ds.get("provider")
        if prov is None:
            R.add("differs", "dataset", "The Bookmark gives no provider, so CartoScope cannot build the catalog link.",
                  item="provider", analysis="S3")
        elif prov != "S3":
            R.add("differs", "dataset", f"The Bookmark gives the provider '{prov}'; an s3:// address needs 'S3'.",
                  item="provider", bookmark=prov, analysis="S3")
        b = ds.get("bucket")
        if not b:
            R.add("differs", "dataset", "The Bookmark gives no bucket, so CartoScope cannot fetch catalog.yaml.",
                  item="bucket", analysis=baddr.bucket)
        elif b != baddr.bucket:
            R.add("differs", "dataset", f"The Bookmark gives the bucket '{b}', but its address is in bucket "
                                        f"'{baddr.bucket}'.", item="bucket", bookmark=b, analysis=baddr.bucket)
    # 4. every layer from the Dataset the Bookmark names
    bcid = ds.get("catalogId")
    folder = (baddr.https_folder if baddr else None)
    for a in assets:
        t = a.get("assetType")
        if t in BOOK_TYPES:
            continue
        title = _a_title(a)
        oc = _a_opts(a).get("catalogId")
        if oc is not None and bcid is not None and oc != bcid:
            R.add("differs", "dataset", f"Layer '{title}' was saved from Dataset '{oc}', not from '{bcid}'; CartoScope "
                                        "does not check this and would draw the wrong data.", layer=title,
                  item="catalogId", bookmark=oc, analysis=bcid)
            continue
        if folder:
            outside = [x for v in _a_urls(a).values() for x in _links(v) if not x.startswith(folder + "/")]
            if outside:
                R.add("differs", "dataset", f"Layer '{title}' links to a file outside the folder of Dataset '{bcid}' "
                                            f"({outside[0]}); CartoScope does not check this and would draw the wrong "
                                            "data.", layer=title, item="assetUrls", bookmark=outside[0],
                      analysis=folder)
    # 5-9 every layer against the Catalog
    for a in assets:
        t = a.get("assetType")
        title = _a_title(a)
        if t == "bg":
            _cmp_bg(a, cat, R)
        elif t == "factor":
            _cmp_factor(a, cat, st, names, colors, R)
        elif t in ("gene", "gene_group"):
            _cmp_gene(a, cat, R)
        elif t not in ("roi",) + BOOK_TYPES:
            R.add("note", "file", f"Layer '{title}' is of a type this check does not know ({t}); it was not compared.",
                  layer=title, item="assetType", bookmark=t)
    # 8 (second half) the factor weights kept in bookmark_metadata, against the Catalog's info tables
    meta = next((_a_opts(a) for a in assets if a.get("assetType") == "bookmark_metadata"), {})
    fw = meta.get("factorWeights") if isinstance(meta.get("factorWeights"), dict) else {}
    for fid, got in fw.items():
        if fid not in cat.factor_ids() or not isinstance(got, dict):
            continue
        want = _weights(cat, cat.factor(fid)) or {}
        bad = [k for k, v in got.items() if k in want and (not _is_num(v) or abs(v - want[k]) > 1e-9)]
        if bad:
            R.add("note", "catalog-tables", f"The weights of {'factor' if len(bad) == 1 else 'factors'} "
                                            f"{_and(bad[:10])}{' ...' if len(bad) > 10 else ''} of '{fid}' differ from "
                                            "the Catalog's table; CartoScope orders the factors by them.",
                  layer=fid, item="factorWeights", bookmark=",".join(bad))
    # 10 ROIs
    if an_rois is not None:
        _cmp_rois(assets, an_rois, st is not None, tol, R)
    # 11 with settings
    if st is not None:
        _cmp_settings(bm, assets, exp, st, R)
    # 12 orientation
    for a in assets:
        if a.get("assetType") == "orientation":
            s = _orient_words(_a_opts(a))
            if s:
                R.add("note", "orientation", f"The Bookmark asks for {s}; {ORIENT_LIMIT}", item="orientation",
                      bookmark=json.dumps(_a_opts(a)))
    # 13 hidden factors
    for a in assets:
        if a.get("assetType") != "factor":
            continue
        states = a.get("factorToggleStates")
        if not isinstance(states, list):
            states = _a_opts(a).get("factorToggleStates")
        if isinstance(states, list) and False in states:
            props = a.get("properties") if isinstance(a.get("properties"), list) else []
            hidden = [str(props[i].get("id")) if i < len(props) and isinstance(props[i], dict) else str(i)
                      for i, s in enumerate(states) if s is False]
            fid = a.get("factorId")
            what = f"Factor {hidden[0]} of '{fid}' is" if len(hidden) == 1 else f"Factors {_and(hidden)} of '{fid}' are"
            if st is not None:
                R.add("differs", "hidden", f"{what} hidden in the Bookmark; the settings show every factor (settings "
                                           "cannot hide factors yet).", layer=fid, item="factorToggleStates",
                      bookmark=",".join(hidden))
            else:
                R.add("note", "hidden", f"{what} hidden in the Bookmark.", layer=fid, item="factorToggleStates",
                      bookmark=",".join(hidden))
    # 14 made_with
    mw = bm.get("made_with")
    if not isinstance(mw, dict):
        R.add("note", "made_with", NO_MADE_WITH, item="made_with")
    else:
        c = mw.get("catalog") if isinstance(mw.get("catalog"), dict) else {}
        if c.get("sha256") and c.get("url") == cat.address.catalog_url and c["sha256"] != cat.sha256:
            R.add("note", "made_with", "catalog.yaml of the Dataset changed after the Bookmark was written.",
                  item="catalog.yaml", bookmark=c["sha256"], analysis=cat.sha256)
        if st is not None:
            sf = mw.get("settings_file") if isinstance(mw.get("settings_file"), dict) else {}
            if sf.get("sha256") and st.get("_sha256") and sf["sha256"] != st["_sha256"]:
                now_name = os.path.basename(st.get("_file") or "")
                if sf.get("name") and now_name and sf["name"] != now_name:
                    s = f"The Bookmark was written from {sf['name']}, not from {now_name}."
                else:
                    s = f"The settings file {sf.get('name')} changed after the Bookmark was written."
                R.add("note", "made_with", s, item=sf.get("name"), bookmark=sf["sha256"], analysis=st["_sha256"])
            now = {r.file: r.sha256 for r in (an_rois or [])}
            for rf in mw.get("roi_files") or []:
                if isinstance(rf, dict) and rf.get("path") in now and rf.get("sha256") != now[rf["path"]]:
                    R.add("note", "made_with", f"ROI file {rf['path']} changed after the Bookmark was written.",
                          item=rf["path"], bookmark=rf.get("sha256"), analysis=now[rf["path"]])
            for tb in mw.get("tables") or []:
                if not isinstance(tb, dict) or not tb.get("path"):
                    continue
                p = tb["path"]
                full = p if os.path.isabs(p) else os.path.join(st["_dir"], p)
                if os.path.isfile(full):
                    s = _sha(Path(full).read_bytes())
                    if s != tb.get("sha256"):
                        R.add("note", "made_with", f"Table {p} changed after the Bookmark was written.", item=p,
                              bookmark=tb.get("sha256"), analysis=s)


def _cmp_bg(a, cat, R):
    title = _a_title(a)
    key = _bg_key(a)
    bms = cat.basemaps()
    urls = _a_urls(a)
    if key not in bms:
        key = None
        for k, v in bms.items():
            want = {cat.link(x) for x in (v.values() if isinstance(v, dict) else [v]) if isinstance(x, str)
                    and x not in ("dark", "light")}
            if any(u in want for u in urls.values()):
                key = k
                break
    if key is None:
        R.add("differs", "background", f"Background '{title}' is not in the Catalog.", layer=title, item="basemapKey",
              bookmark=_bg_key(a))
        return
    try:
        e = _bg_asset(cat, {"id": key, "variant": None}, [])
    except BookmarkFileError as err:
        R.add("differs", "background", str(err), layer=title)
        return
    for k, link in e["assetUrls"].items():
        got = urls.get(k)
        if got is None:
            R.add("differs", "background", f"Background '{key}' has no link for '{k}'; the Catalog gives {link}.",
                  layer=title, item=k, analysis=link)
        elif got != link:
            R.add("differs", "background", f"Background '{key}' links to {got}; the Catalog gives {link}.",
                  layer=title, item=k, bookmark=got, analysis=link)
    for k in urls:
        if k not in e["assetUrls"]:
            R.add("differs", "background", f"Background '{key}' has a link '{k}' that the Catalog does not give.",
                  layer=title, item=k, bookmark=urls[k])


def _cmp_factor(a, cat, st, names, colors, R):
    title = _a_title(a)
    fid = a.get("factorId")
    if fid is None:
        R.add("differs", "factor", f"Factor layer '{title}' names no factorId, so it was not compared.", layer=title,
              item="factorId")
        return
    fid = str(fid)
    if fid not in cat.factor_ids():
        R.add("differs", "factor", f"Factor layer '{fid}' is not in the Catalog.", layer=fid, item="factorId",
              bookmark=fid)
        return
    nm, cl = _expected_tables(st, fid, names, colors)
    shown = _shown(a)
    tmp = []
    e, wt = _factor_asset(cat, {"id": fid, "mode": None}, nm, cl, tmp)
    eo, eu, et = e["options"], e["assetUrls"], e["toggledOptions"]
    o, u, t = _a_opts(a), _a_urls(a), _a_tog(a)
    for m in t:
        if m not in et:
            R.add("differs", "factor", f"Factor layer '{fid}' has the mode {m}, which the Catalog does not offer.",
                  layer=fid, item=m, bookmark=u.get(m))
    for m in et:
        if m not in t:
            R.add("note", "factor", f"Factor layer '{fid}' lacks the {m} mode that CartoScope would offer.", layer=fid,
                  item=m, analysis=eu.get(m))
            continue
        if o.get(m) != eo.get(m):
            R.add("differs", "factor", f"Factor layer '{fid}', mode {m}, reads '{o.get(m)}'; the Catalog gives "
                                       f"'{eo.get(m)}'.", layer=fid, item=m, bookmark=o.get(m), analysis=eo.get(m))
        gu, wu = u.get(m), eu.get(m)
        same = (_obj(gu) == _obj(wu)) if m == "CELLS_BOUNDARIES" else gu == wu
        if not same:
            R.add("differs", "factor", f"Factor layer '{fid}', mode {m}, links to {gu}; the Catalog gives {wu}.",
                  layer=fid, item=m, bookmark=gu, analysis=wu)
    for k in ("ALIAS_AI", "DE_TSV"):
        if k in eu and k not in u:
            R.add("note", "factor", f"Factor layer '{fid}' has no {k} link; the Catalog gives {eu[k]}.", layer=fid,
                  item=k, analysis=eu[k])
        elif k in u and u.get(k) != eu.get(k):
            R.add("differs", "factor", f"Factor layer '{fid}' links {k} to {u[k]}; the Catalog gives "
                                       f"{eu.get(k) or 'none'}.", layer=fid, item=k, bookmark=u[k], analysis=eu.get(k))
    hk = a.get("hasK2", o.get("hasK2"))
    if hk is not None and hk != e["hasK2"] and cat.pixel_fields()[0] is not None:
        R.add("note", "factor", f"Factor layer '{fid}' says hasK2 is {str(hk).lower()}; the Catalog's pixel table "
                                f"gives {str(e['hasK2']).lower()}.", layer=fid, item="hasK2", bookmark=hk,
              analysis=e["hasK2"])
    # 7. names and colours
    props = a.get("properties")
    eprops = e.get("properties") or []
    given = bool(nm) or bool(cl)
    if not isinstance(props, list) or not props:
        if given:
            R.add("differs", "names", f"Factor layer '{fid}' carries no colours or names, but the analysis gives its "
                                      "own; CartoScope will show the Catalog's.", layer=fid, item="properties")
        else:
            R.add("note", "names", f"Factor layer '{fid}' carries no colours or names, so CartoScope shows the "
                                   "Catalog's.", layer=fid, item="properties")
    else:
        bp = {str(p.get("id")): p for p in props if isinstance(p, dict)}
        ep = {p["id"]: p for p in eprops}
        if len(bp) != len(ep):
            R.add("differs", "names", f"The Bookmark has {len(bp)} factors for '{fid}'; the Catalog has {len(ep)}.",
                  layer=fid, item="properties", bookmark=len(bp), analysis=len(ep))
        elif set(bp) != set(ep):
            R.add("differs", "names", f"The factor ids of '{fid}' in the Bookmark are not the Catalog's.", layer=fid,
                  item="properties")
        for i, p in ep.items():
            if i not in bp:
                continue
            q = bp[i]
            c = q.get("color") if isinstance(q.get("color"), dict) else None
            ec = p["color"]
            want = _hex(ec["r"], ec["g"], ec["b"])
            got = _hex(c["r"], c["g"], c["b"]) if c and all(_is_num(c.get(x)) for x in "rgb") else None
            if got != want:
                R.add("differs", "colours", f"Factor {i} of '{fid}' is {got or 'without colour'} in the Bookmark and "
                                            f"{want} in the analysis.", layer=fid, item=i, bookmark=got, analysis=want)
            ga, wa = str(q.get("alias") or ""), str(p.get("alias") or "")
            if ga != wa:
                if not ga:
                    s = f"Factor {i} of '{fid}' has no name in the Bookmark; the analysis names it '{wa}'."
                elif not wa:
                    s = f"Factor {i} of '{fid}' is named '{ga}' in the Bookmark; the analysis gives it no name."
                else:
                    s = f"Factor {i} of '{fid}' is named '{ga}' in the Bookmark and '{wa}' in the analysis."
                R.add("differs", "names", s, layer=fid, item=i, bookmark=ga, analysis=wa)
        src = a.get("alias_source", o.get("alias_source"))
        if nm and any(nm.values()) and src in ("yaml", "ai", None):
            R.add("note", "names", f"The names of '{fid}' are stored with alias_source '{src}', so CartoScope may show "
                                   "the Catalog's names instead.", layer=fid, item="alias_source", bookmark=src,
                  analysis=GIVEN_ALIAS_SOURCE)
        # 8. derived copies
        top_bad = [i for i, p in ep.items() if i in bp and isinstance(bp[i].get("topN"), list)
                   and bp[i]["topN"] and bp[i]["topN"] != p["topN"]]
        if top_bad:
            R.add("note", "catalog-tables", f"The top genes of {'factor' if len(top_bad) == 1 else 'factors'} "
                                            f"{_and(top_bad[:10])}{' ...' if len(top_bad) > 10 else ''} of '{fid}' "
                                            "differ from the Catalog's table; the Catalog may have been rebuilt.",
                  layer=fid, item="topN", bookmark=",".join(top_bad))
    return wt


def _cmp_gene(a, cat, R):
    title = _a_title(a)
    o, u = _a_opts(a), _a_urls(a)
    for g in _gene_names(a):
        try:
            b, file = cat.gene_bin(g)
        except BookmarkFileError as err:
            R.add("differs", "gene", str(err) if "panel" in str(err) else str(err), layer=title, item=g,
                  bookmark=o.get(g))
            continue
        if o.get(g) != b:
            R.add("differs", "gene", f"Gene layer '{g}' reads bin {o.get(g)}; the Catalog puts {g} in bin {b}.",
                  layer=title, item=g, bookmark=o.get(g), analysis=b)
        link = cat.link(file)
        if u.get(g) != link:
            R.add("differs", "gene", f"Gene layer '{g}' links to {u.get(g)}; the Catalog gives {link}.", layer=title,
                  item=g, bookmark=u.get(g), analysis=link)


def _cmp_rois(assets, an_rois, with_settings, tol, R):
    bk = []
    for a in assets:
        if a.get("assetType") != "roi":
            continue
        parts = _roi_geom(a)
        if parts is None:
            continue
        o = _a_opts(a)
        col = o.get("color") or _style(a, "color")
        t1, t2 = a.get("title"), o.get("customTitle")
        if t1 and t2 and t1 != t2:
            R.add("differs", "roi", f"An ROI of the Bookmark carries two titles, '{t1}' and '{t2}'; CartoScope writes "
                                    "the same title in both places.", layer=t2, item="title", bookmark=t1, analysis=t2)
        c1, c2 = o.get("color"), _style(a, "color")
        if isinstance(c1, str) and isinstance(c2, str) and c1.upper() != c2.upper():
            R.add("differs", "roi", f"ROI '{_a_title(a)}' carries two colours, {c1} for the shape and {c2} for its "
                                    "mark in the layer list; CartoScope writes the same colour in both places.",
                  layer=_a_title(a), item="color", bookmark=c2, analysis=c1)
        bk.append({"title": _a_title(a) or "", "color": str(col).upper() if isinstance(col, str) else None,
                   "parts": parts, "shape": _shape(parts)})
    titles = [b["title"] for b in bk]
    for tt in sorted({x for x in titles if titles.count(x) > 1}):
        R.add("refused", "roi", f"Two ROIs in the Bookmark share the title '{tt}'; CartoScope may mix them up.",
              layer=tt, item="title")
    an = [{"roi": r, "shape": _shape(r.coordinates), "used": False} for r in an_rois]
    by_title = {}
    for x in an:
        by_title.setdefault(x["roi"].title, x)
    pending = []
    done_titles = set()
    for b in bk:
        x = by_title.get(b["title"])
        if x is None or b["title"] in done_titles:
            pending.append(b)
            continue
        done_titles.add(b["title"])
        x["used"] = True
        r = x["roi"]
        if _same_shape(b["shape"], x["shape"], tol):
            if (with_settings or r.color_given) and b["color"] != r.color.upper():
                R.add("differs", "roi", f"ROI '{b['title']}' is {b['color']} in the Bookmark and {r.color} in its "
                                        "file.", layer=b["title"], item="color", bookmark=b["color"],
                      analysis=r.color)
        else:
            ab, aa = roi_area(b["parts"]), roi_area(r.coordinates)
            vb, va = _vertices(b["parts"]), _vertices(r.coordinates)
            R.add("differs", "roi", f"ROI '{b['title']}' has the title of an ROI of {r.file} but another shape "
                                    f"({_area(ab)} against {_area(aa)}, {vb} points against {va}).",
                  layer=b["title"], item="geometry", bookmark=f"{_area(ab)}, {vb} points",
                  analysis=f"{_area(aa)}, {va} points")
    for b in pending:
        x = next((x for x in an if not x["used"] and _same_shape(b["shape"], x["shape"], tol)), None)
        if x is not None:
            x["used"] = True
            R.add("differs", "roi", f"ROI '{b['title']}' of the Bookmark has the shape of '{x['roi'].title}' in "
                                    f"{x['roi'].file} but another title.", layer=b["title"], item="title",
                  bookmark=b["title"], analysis=x["roi"].title)
        else:
            R.add("differs", "roi", f"ROI '{b['title']}' of the Bookmark matches no ROI of the given files.",
                  layer=b["title"], item="geometry")
    for x in an:
        if not x["used"]:
            R.add("differs", "roi", f"ROI '{x['roi'].title}' of {x['roi'].file} is not in the Bookmark.",
                  layer=x["roi"].title, item="missing", analysis=x["roi"].file)


def _cmp_settings(bm, assets, exp, st, R):
    eassets = [a for a in exp["assets"] if a["assetType"] in LAYER_TYPES]
    bassets = [a for a in assets if a.get("assetType") not in ("roi",) + BOOK_TYPES]
    eids = [_layer_id(a) for a in eassets]
    bids = [_layer_id(a) for a in bassets]
    for a, i in zip(bassets, bids):
        if i not in eids:
            R.add("differs", "layers", f"Layer '{_a_title(a)}' is in the Bookmark but not in the settings.",
                  layer=_a_title(a), item=i[0], bookmark=i[1])
    for a, i in zip(eassets, eids):
        if i not in bids:
            R.add("differs", "layers", f"{_kind_word(i[0])} {i[1]} of the settings is missing from the Bookmark.",
                  layer=i[1], item=i[0], analysis=i[1])
    common_b = [i for i in bids if i in eids]
    common_e = [i for i in eids if i in bids]
    if common_b != common_e:
        R.add("differs", "layers", "The layers are stacked in another order in the Bookmark (bottom first: "
                                   f"{', '.join(str(i[1]) for i in common_b)}) than in the settings "
                                   f"({', '.join(str(i[1]) for i in common_e)}), so another layer is on top.",
              item="order", bookmark=", ".join(str(i[1]) for i in common_b),
              analysis=", ".join(str(i[1]) for i in common_e))
    for a, i in zip(bassets, bids):
        if i not in eids:
            continue
        e = eassets[eids.index(i)]
        name = i[1]
        if i[0] == "factor":
            got, want = _shown(a), _shown(e)
            if got != want:
                R.add("differs", "mode", f"Factor layer '{name}' shows {got or 'no mode'}; the settings ask for {want}.",
                      layer=name, item="mode", bookmark=got, analysis=want)
        if i[0] == "background":
            tog = _a_tog(a)
            if "dark" in tog and "light" in tog:
                got, want = _shown(a), _shown(e)
                if got != want:
                    R.add("differs", "mode", f"Background '{name}' shows the {got} variant; the settings ask for "
                                             f"{want}.", layer=name, item="variant", bookmark=got, analysis=want)
        if i[0] == "gene":
            got, want = _style(a, "color"), e["styles"]["color"]
            if not isinstance(got, str) or got.upper() != want.upper():
                R.add("differs", "style", f"Gene layer '{name}' is {got}; the settings give {want}.", layer=name,
                      item="color", bookmark=got, analysis=want)
            gr, wr = _style(a, "radius"), e["styles"]["radius"]
            if not _is_num(gr) or abs(gr - wr) > 1e-6:
                R.add("note", "style", f"Gene layer '{name}' has radius {gr}; the settings give {wr}.", layer=name,
                      item="radius", bookmark=gr, analysis=wr)
        go, wo = _style(a, "opacity"), e["styles"]["opacity"]
        if not _is_num(go) or abs(go - wo) > 1e-6:
            R.add("differs", "style", f"Layer '{_a_title(a)}' has opacity {go}; the settings give {wo}.", layer=name,
                  item="opacity", bookmark=go, analysis=wo)
        gv, wv = _style(a, "visibility", True), e["styles"]["visibility"]
        if gv != wv:
            s = (f"Layer '{_a_title(a)}' is hidden; the settings show it." if wv else
                 f"Layer '{_a_title(a)}' is shown; the settings hide it.")
            R.add("differs", "style", s, layer=name, item="visibility", bookmark=gv, analysis=wv)
    vs = bm.get("viewState")
    ev = exp["viewState"]
    if not isinstance(vs, dict) or not all(_is_num(vs.get(k)) for k in ("lng", "lat", "zoom")):
        R.add("note", "view", "The Bookmark has no view; CartoScope will keep the map where it is.", item="viewState")
    else:
        bx, by = um(vs["lng"], vs["lat"])
        ex, ey = um(ev["lng"], ev["lat"])
        if math.hypot(bx - ex, by - ey) > 1 or abs(vs["zoom"] - ev["zoom"]) > 0.01:
            R.add("differs", "view", f"The Bookmark opens at ({_num(bx)}, {_num(by)}) µm, zoom {_num_z(vs['zoom'])}; "
                                     f"the settings ask for ({_num(ex)}, {_num(ey)}) µm, zoom {_num_z(ev['zoom'])}.",
                  item="viewState", bookmark=f"{bx:.3f},{by:.3f},{vs['zoom']}", analysis=f"{ex:.3f},{ey:.3f},{ev['zoom']}")
    if bm.get("title") != exp["title"]:
        R.add("note", "title", f"The Bookmark is titled '{bm.get('title')}'; the settings give '{exp['title']}'.",
              item="title", bookmark=bm.get("title"), analysis=exp["title"])
    if (bm.get("description") or "") != (exp.get("description") or ""):
        R.add("note", "title", "The Bookmark's description differs from the settings'.", item="description",
              bookmark=bm.get("description"), analysis=exp.get("description"))


def _num_z(z):
    return f"{z:.2f}".rstrip("0").rstrip(".")


# ---------------------------------------------------------------- the browser scripts

def render_script(kind, cfg, js_dir=None):
    """The text of lite/js/playwright_bookmark_<kind>.js with its one __CFG__ token replaced by cfg (as JSON)."""
    if kind not in ("upload", "download"):
        raise BookmarkFileError(f"A browser script is upload or download, not '{kind}'.")
    path = Path(js_dir or JS_DIR) / f"playwright_bookmark_{kind}.js"
    text = path.read_text(encoding="utf-8")
    if text.count("__CFG__") != 1:
        raise BookmarkFileError(f"The template {path.name} must hold the token __CFG__ exactly once.")
    return text.replace("__CFG__", json.dumps(cfg, indent=2, ensure_ascii=False))


def _expect(bm):
    assets = _assets(bm)
    rois = [a for a in assets if a.get("assetType") == "roi"]
    vs = bm.get("viewState") if isinstance(bm.get("viewState"), dict) else None
    return {"layers": sum(1 for a in assets if a.get("assetType") not in ("roi",) + BOOK_TYPES),
            "geneLayers": sum(1 for a in assets if a.get("assetType") in ("gene", "gene_group")),
            "factorLayers": sum(1 for a in assets if a.get("assetType") == "factor"),
            "rois": len(rois), "roiTitles": [_a_title(a) for a in rois],
            "view": ({k: vs[k] for k in ("lng", "lat", "zoom")}
                     if vs and all(_is_num(vs.get(k)) for k in ("lng", "lat", "zoom")) else None)}


def script(kind, out_dir, bookmark=None, save_as=None, title=None, description=None, site=None, js_dir=None):
    """Write the browser script for kind 'upload' (needs bookmark: the file is copied into out_dir) or 'download'
    (needs title). Returns {script, bookmark or save_as, site, expect}."""
    url = globals()["site"](site)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    jsd = Path(js_dir or JS_DIR)
    if kind == "upload":
        if not bookmark:
            raise BookmarkFileError("The upload script needs a Bookmark file.")
        bm, _ = _load_bookmark(bookmark)
        copy = out / Path(bookmark).name
        if Path(bookmark).resolve() != copy.resolve():
            shutil.copyfile(bookmark, copy)
        helpers = {}
        for name in ("cartoscope_fiber.js", "cartoscope_ui.js"):
            dst = out / name
            shutil.copyfile(jsd / name, dst)
            helpers[name] = str(dst.resolve())
        ds = bm.get("dataset") if isinstance(bm.get("dataset"), dict) else {}
        exp = _expect(bm)
        cfg = {"site": url, "file": str(copy.resolve()), "catalogId": ds.get("catalogId"), "expect": exp,
               "uiJs": helpers["cartoscope_ui.js"], "fiberJs": helpers["cartoscope_fiber.js"], "timeoutMs": 60000}
        path = out / "bookmark_upload.js"
        path.write_text(render_script("upload", cfg, jsd), encoding="utf-8")
        return {"script": str(path), "bookmark": str(copy.resolve()), "site": url, "expect": exp}
    if kind == "download":
        if not title or not str(title).strip():
            raise BookmarkFileError("The download script needs a title for the Bookmark.")
        if save_as:
            target = Path(save_as) if os.path.isabs(save_as) else out / save_as
        else:
            target = out / (re.sub(r"[^A-Za-z0-9._-]+", "-", str(title).strip()).strip("-") + ".bookmark.json")
        cfg = {"site": url, "title": str(title).strip(), "description": (str(description).strip() if description else "") or str(title).strip(),
               "saveAs": str(target.resolve())}
        path = out / "bookmark_download.js"
        path.write_text(render_script("download", cfg, jsd), encoding="utf-8")
        return {"script": str(path), "save_as": str(target.resolve()), "site": url, "expect": None}
    raise BookmarkFileError(f"A browser script is upload or download, not '{kind}'.")


# ---------------------------------------------------------------- command line

def _pairs(values, flag):
    out = {}
    for v in values or []:
        if "=" not in v:
            raise BookmarkFileError(f"{flag} takes LAYER=TABLE, not '{v}'.")
        k, p = v.split("=", 1)
        out[k.strip()] = p.strip()
    return out


def _print_write(r):
    for lay in r["layers"]:
        mode = f" ({lay['mode']})" if lay.get("mode") else ""
        print(f"layer   {lay['kind']} {lay['id']}{mode}: {lay['title']}")
    for roi in r["rois"]:
        print(f"roi     {roi['title']}: {roi['color']}, {_plural(roi['parts'], 'part')}, {_area(roi['area_um2'])}")
    v = r["view"]
    print(f"view    centre ({_num(v['x_um'])}, {_num(v['y_um'])}) µm, zoom {_num_z(v['zoom'])}")
    for n in r["notes"]:
        print(f"note: {n}")
    print(f"wrote {r['out']} ({r['bytes']} bytes, sha256 {r['sha256']})")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="bookmark_file.py", description="CartoScope Bookmark files: write one from a "
                                 "settings file, check one against the analysis, read one back, or write the browser "
                                 "steps to upload or download one. No account and no browser are needed except for "
                                 "the browser steps.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    w = sub.add_parser("write", help="write a Bookmark file from a settings file")
    w.add_argument("settings", help="the settings file (YAML, or .json)")
    w.add_argument("-o", "--out", help="the Bookmark file (default: the settings file's name with .bookmark.json)")
    w.add_argument("--catalog-dir", help="read the Dataset's files from this local copy of its folder; the links in "
                                         "the file are still built from the address")
    w.add_argument("--site", help=f"the CartoScope site (default ${SITE_ENV}, else {SITE_DEFAULT})")
    c = sub.add_parser("check", help="check a Bookmark file against the analysis")
    c.add_argument("bookmark", help="the Bookmark file")
    g = c.add_mutually_exclusive_group(required=True)
    g.add_argument("--settings", help="the settings file the Bookmark should follow")
    g.add_argument("--catalog", help="the Dataset address, or its CartoStore id (for a Bookmark with no settings)")
    c.add_argument("--rois", nargs="+", default=[], help="ROI files the Bookmark's ROIs should equal (with --catalog)")
    c.add_argument("--names", action="append", default=[], help="LAYER=TSV: the names of a factor layer")
    c.add_argument("--colors", action="append", default=[], help="LAYER=TSV: the colours of a factor layer")
    c.add_argument("--tol-um", type=float, default=ROI_TOL_UM, help="largest coordinate difference of equal ROIs, "
                                                                    "in µm (default 0.001)")
    c.add_argument("--report", help="also write PREFIX.check.tsv")
    c.add_argument("--catalog-dir", help="read the Dataset's files from this local copy of its folder")
    r = sub.add_parser("read", help="read a Bookmark file into settings, ROI files and tables")
    r.add_argument("bookmark", help="the Bookmark file")
    r.add_argument("-o", "--out", required=True, help="the prefix of the files written (PREFIX.settings.yaml ...)")
    s = sub.add_parser("script", help="write the browser steps to upload or download a Bookmark file")
    ss = s.add_subparsers(dest="kind", required=True)
    su = ss.add_parser("upload", help="open a Bookmark file in CartoScope (no account)")
    su.add_argument("bookmark", help="the Bookmark file (copied into --out-dir)")
    su.add_argument("--out-dir", required=True, help="where the script goes (for the Playwright MCP runner: a folder "
                                                     "under .playwright-mcp/)")
    su.add_argument("--site", help=f"the CartoScope site (default ${SITE_ENV}, else {SITE_DEFAULT})")
    sd = ss.add_parser("download", help="save the open session as a Bookmark file (no account)")
    sd.add_argument("--out-dir", required=True, help="where the script goes")
    sd.add_argument("--save-as", required=True, help="the file the download is saved to (relative: in --out-dir)")
    sd.add_argument("--title", required=True, help="the Bookmark's title")
    sd.add_argument("--description", help="the Bookmark's description (default: the title; CartoScope does not "
                                          "download without one)")
    sd.add_argument("--site", help=f"the CartoScope site (default ${SITE_ENV}, else {SITE_DEFAULT})")
    a = ap.parse_args(argv)
    from cartoagent_lite import cartostore   # here, not at the top: cartostore reads the index with http_fetcher

    def address(value):
        """The Dataset address of a settings' dataset or of --catalog: an id, a CartoScope dataset link or a name
        of data/catalogs.json is looked up (one line says what it became); an address is taken as it is."""
        return cartostore.resolve_for_script(value) if value else value

    try:
        if a.cmd == "write":
            fetcher = None
            ds = address(load_settings(a.settings)["dataset"])
            if a.catalog_dir:
                if not ds:
                    raise BookmarkFileError("The settings file needs a dataset: the address of the Dataset's "
                                            "catalog.yaml.")
                fetcher = folder_fetcher(a.catalog_dir, parse_address(ds).https_folder)
            _print_write(write(a.settings, out=a.out, dataset=ds, fetcher=fetcher, site=a.site))
            return 0
        if a.cmd == "check":
            fetcher = None
            a.catalog = address(a.catalog)
            ds = a.catalog or (address(load_settings(a.settings)["dataset"]) if a.settings else None)
            if a.catalog_dir:
                fetcher = folder_fetcher(a.catalog_dir, parse_address(ds).https_folder)
            if a.settings and a.rois:
                raise BookmarkFileError("--rois goes with --catalog; with --settings the ROI files come from the "
                                        "settings.")
            names = {k: read_names(p) for k, p in _pairs(a.names, "--names").items()}
            colors = {k: read_colors(p) for k, p in _pairs(a.colors, "--colors").items()}
            res = check(a.bookmark, settings_path=a.settings, dataset=ds, rois=a.rois, names=names,
                        colors=colors, fetcher=fetcher, tol_um=a.tol_um, report=a.report)
            for row in res["rows"]:
                print(f"{row['severity']}: {row['sentence']}")
            for sk in res["skipped"]:
                print(f"not compared: {sk}")
            if res["report"]:
                print(f"wrote {res['report']}")
            print("The Bookmark matches the analysis." if res["ok"] else
                  f"The Bookmark differs from the analysis in {res['differs']} place(s).")
            return 0 if res["ok"] else 1
        if a.cmd == "read":
            res = read(a.bookmark, a.out)
            sm = res["summary"]
            print(f"title   {sm['title']}")
            print(f"dataset {sm['dataset']}")
            for lay in sm["layers"]:
                print(f"layer   {lay}")
            for t in sm["rois"]:
                print(f"roi     {t}")
            if sm["view"]:
                v = sm["view"]
                print(f"view    centre ({_num(v['center'][0])}, {_num(v['center'][1])}) µm, zoom {_num_z(v['zoom'])}")
            for o in res["outputs"]:
                print(f"wrote {o}")
            for n in res["notes"]:
                print(f"note: {n}")
            return 0
        if a.cmd == "script":
            if a.kind == "upload":
                res = script("upload", a.out_dir, bookmark=a.bookmark, site=a.site)
            else:
                res = script("download", a.out_dir, save_as=a.save_as, title=a.title, description=a.description,
                             site=a.site)
            print(f"wrote {res['script']}")
            print(f"run it with: browser_run_code_unsafe({{ filename: {json.dumps(res['script'])} }})")
            return 0
    except (BookmarkFileError, miniyaml.YamlError, cartostore.StoreError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    except FetchError as e:
        print(f"error: {e} Run it again; if it fails again, check the network.", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    sys.exit(main())
