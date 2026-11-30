# Provenance: moved 2026-11-30 from cartoagent/cartostore.py (search, lookup, parent_multisample, catalog_url,
#   find_collection, collection_id, collection_members, lookup_uri, close_matches and their helpers) and
#   cartoagent/dataset.py (to_s3, cartoscope_uri_to_url, parse_cartoscope_link) (seqscope/cartoagent, Apache-2.0) at
#   90c0a46. Rewritten over lists of dicts (no pandas); Index, load_index, resolve_dataset and the registry names
#   are new. See PROVENANCE.tsv.
"""cartostore — the CartoStore index of Datasets: search it, look an id up, and turn what a user gave (an id, an
address, a CartoScope link) into the address of a Catalog. Standard library only; this file has no command line
(the script is datasets.py).

The index is two Parquet files in one folder (default https://cartostore.s3.amazonaws.com/metadb/):

datasets.parquet, one row per Dataset (a Sample of a Multi-sample dataset is a Dataset too):
  id, name, tissue, disease, platform, organism, source, description, batch, updated, provider, bucket,
  uri (the s3:// Catalog folder), yaml (the catalog file in it), collection (the Collection it was deployed in),
  collections / collection_names (every Collection that lists it), size {xmin ..}, N {n_count, n_genes},
  factors / backgrounds (JSON text of display names).
collections.parquet, one row per Collection (independent Datasets) or Multi-sample dataset (Samples of one joint
fit); a Multi-sample dataset's row has `multisample` = the s3:// address of its multi-catalog.yaml, a Collection's
row has it empty:
  collection (the id; copied to `id` here), multisample, name, description, N_datasets, updated,
  organism / tissue / platform / disease / source (display; 'Multiple' when mixed) and *_info (lists),
  datasets (member Dataset ids).

    index = load_index()                      # reads the two files once per process, with urllib
    index.search("kidney", platform="xenium") # rows (dicts) in file order
    resolve_dataset("some-dataset-id")        # Resolved(address='s3://.../catalog.yaml', id=..., how='id')

Nothing is kept on disk: each run reads about 125 KB. Errors are StoreError, one sentence each.
"""

from __future__ import annotations

import difflib
import os
import re
import sys
import urllib.parse
from collections import namedtuple
from pathlib import Path

if __package__ in (None, ""):  # direct script invocation: put the cartoagent-lite folder on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import parquet_read  # noqa: E402

INDEX_URL = "https://cartostore.s3.amazonaws.com/metadb/"
INDEX_ENV = "CARTOAGENT_LITE_INDEX"
INDEX_FILES = ("datasets.parquet", "collections.parquet")
SEARCH_FIELDS = ("id", "name", "tissue", "disease", "platform", "organism", "description")
FILTERS = ("tissue", "platform", "organism", "disease")

Resolved = namedtuple("Resolved", "address id how")


class StoreError(ValueError):
    """Something the user can fix; str(e) is one plain sentence."""


class AmbiguousName(StoreError):
    """Several rows fit a name; `.choices` holds their ids."""

    def __init__(self, message, choices=()):
        super().__init__(message)
        self.choices = list(choices)


# ---------------------------------------------------------------- small helpers

def _text(v):
    return "" if v is None or (isinstance(v, float) and v != v) else str(v)


def _items(v):
    """A list-valued cell (list, tuple, array, None) as a list of str."""
    if v is None or isinstance(v, float):
        return []
    if isinstance(v, str):
        return [v] if v else []
    return [str(x) for x in v]


def is_remote(ref):
    return str(ref).startswith(("s3://", "http://", "https://"))


def to_s3(url):
    """https://<bucket>.s3[.<region>].amazonaws.com/<key> -> s3://<bucket>/<key>; others unchanged."""
    m = re.match(r"https?://([^./]+)\.s3[.-](?:[a-z0-9-]+\.)?amazonaws\.com/(.*)", str(url))
    return f"s3://{m.group(1)}/{m.group(2)}" if m else str(url)


def to_https(url):
    """s3://<bucket>/<key> -> https://<bucket>.s3.amazonaws.com/<key>; others unchanged."""
    url = str(url)
    if not url.startswith("s3://"):
        return url
    bucket, _, key = url[5:].partition("/")
    return f"https://{bucket}.s3.amazonaws.com/{key}"


def _join(base, name):
    base = str(base)
    if is_remote(base):
        return base.rstrip("/") + "/" + str(name)
    return str(Path(base) / name)


def _norm_name(v):
    """Display name or id for matching: lower case, '+' and '_' as spaces, runs of spaces collapsed."""
    return re.sub(r"\s+", " ", _text(v).replace("+", " ").replace("_", " ")).strip().lower()


_VERSION_TAG_RE = re.compile(r"\s*[\(\[]\s*(v\d+[\w.]*|old|draft|test|legacy)\s*[\)\]]\s*$|\s+v\d+$|-v\d+$")


def _base_name(v):
    """A normalized name without a trailing version tag ('... (v0)', '... v2', '...-v2')."""
    return _VERSION_TAG_RE.sub("", _norm_name(v)).strip()


# ---------------------------------------------------------------- CartoScope links

CARTOSCOPE_HOST_RE = re.compile(r"(^|\.)carto-?scope\.(app|org)$", re.I)


def _unquote_all(s, rounds=3):
    """Percent-decode until stable (links are sometimes encoded twice)."""
    for _ in range(rounds):
        s2 = urllib.parse.unquote(s)
        if s2 == s:
            break
        s = s2
    return s


def link_uri_to_address(uri):
    """A CartoScope `uri=` value (percent-encoded or plain) -> the s3:// address of the Catalog folder:
    's3/bucket/key' (CartoScope's own form) and 's3://bucket/key' -> s3://bucket/key; an S3 https link -> s3://."""
    s = _unquote_all(str(uri).strip()).strip()
    m = re.match(r"^s3:?/+(.*)$", s)
    if m:
        s = "s3://" + m.group(1)
    elif not re.match(r"^https?://", s):
        raise StoreError(f"The CartoScope link's uri '{uri}' is neither s3/<bucket>/<key> nor an s3:// or https:// "
                         "address.")
    return to_s3(s).rstrip("/")


def _raw_query_value(query, key):
    """The first non-empty `key=` value of a raw query string, NOT decoded: a literal '+' in an S3 key stays '+'."""
    for part in query.split("&"):
        k, sep, v = part.partition("=")
        if sep and urllib.parse.unquote(k).strip() == key and v.strip():
            return v.strip()
    return None


def parse_link(ref):
    """None when `ref` is not a CartoScope link, else a dict with `kind`:
      'uri'      a dataset link (`/dataset?uri=...`): `address` = the Catalog folder (s3://);
      'gallery'  a gallery link (`/datasets?collections=<name>` and/or `platform=<p>`): `collection`, `platform`;
      'bookmark' a Bookmark link (`?bookmark=<id>` and nothing that names a Dataset): `bookmark`;
      'other'    a CartoScope link that names none of these.
    A link is CartoScope's when its host is *.cartoscope.app or *.carto-scope.org, or when it is an http(s) link
    whose path ends in /dataset or /datasets and carries uri=, collections= or platform=."""
    s = str(ref).strip()
    if not re.match(r"^https?://", s, re.I):
        return None
    u = urllib.parse.urlparse(s)
    host = (u.hostname or "").lower()
    q = urllib.parse.parse_qs(u.query, keep_blank_values=False)
    known = {"uri", "collections", "collection", "platform", "bookmark"}
    ours = bool(CARTOSCOPE_HOST_RE.search(host)) or (
        u.path.rstrip("/").endswith(("/dataset", "/datasets")) and bool(known & set(q)))
    if not ours:
        return None

    def one(*keys):
        for k in keys:
            v = [x.strip() for x in q.get(k, []) if x.strip()]
            if v:
                return v[0]
        return None

    out = {"host": host, "link": s}
    uri = _raw_query_value(u.query, "uri")
    coll, plat = one("collections", "collection"), one("platform")
    if uri:
        return dict(out, kind="uri", address=link_uri_to_address(uri))
    if coll or plat:
        return dict(out, kind="gallery", collection=coll, platform=plat)
    if one("bookmark"):
        return dict(out, kind="bookmark", bookmark=one("bookmark"))
    return dict(out, kind="other")


# ---------------------------------------------------------------- the index

class Index:
    """The two tables of the CartoStore index, as lists of dicts, with the questions asked of them.

    datasets_rows / collections_rows: the rows of datasets.parquet / collections.parquet, or a function with no
    argument that returns (columns, rows) and is called when the table is first needed. `note` is called with one
    sentence when something worth telling the user happened (a near-duplicate name that was not used);
    `collections_hint` ends the 'no Collection named' sentence."""

    def __init__(self, datasets_rows, collections_rows, datasets_columns=None, collections_columns=None, note=None,
                 collections_hint="List them with the `collections` command of datasets.py"):
        self._src = {"datasets": (datasets_rows, datasets_columns), "collections": (collections_rows,
                                                                                    collections_columns)}
        self._tables = {}
        self.note = note
        self.collections_hint = collections_hint

    def _table(self, which):
        if which not in self._tables:
            rows, cols = self._src[which]
            if callable(rows):
                cols, rows = rows()
            rows = list(rows)
            if cols is None:
                cols = list(rows[0]) if rows else []
            self._tables[which] = (list(cols), rows)
        return self._tables[which]

    @property
    def dataset_columns(self):
        """Column names of datasets(): the file's, then `parent`."""
        cols = self._table("datasets")[0]
        return cols + ([] if "parent" in cols else ["parent"])

    @property
    def collection_columns(self):
        """Column names of collections(): the file's, then `id`."""
        cols = self._table("collections")[0]
        return cols + ([] if "id" in cols else ["id"])

    # ---- the tables

    def collections(self):
        """All rows of collections.parquet: Collections and Multi-sample datasets (non-empty `multisample`), with
        `id` = `collection`."""
        out = []
        for r in self._table("collections")[1]:
            r = dict(r)
            r["id"] = r.get("collection")
            r["multisample"] = _text(r.get("multisample"))
            out.append(r)
        return out

    def multisample_datasets(self):
        """Rows of collections.parquet that are Multi-sample datasets (rows with a multi-catalog.yaml address)."""
        return [r for r in self.collections() if r["multisample"] != ""]

    def datasets(self):
        """All Datasets (one row each), with `parent`: the Multi-sample dataset a Sample belongs to, else ''."""
        rows = self._table("datasets")[1]
        multi = {r["id"] for r in self.multisample_datasets()}
        out = []
        for r in rows:
            r = dict(r)
            c = _text(r.get("collection"))
            r["parent"] = c if c in multi else ""
            out.append(r)
        return out

    # ---- search and lookup

    def search(self, text=None, tissue=None, platform=None, organism=None, disease=None, collection=None,
               multisample=None, limit=None):
        """Datasets matching every given filter (case-insensitive substrings). `text`: each word must occur in
        one of SEARCH_FIELDS. `collection`: a Collection or Multi-sample dataset the Dataset belongs to, by id or
        by display name (find_collection; AmbiguousName when the name fits several).
        `multisample`: True = only Samples of Multi-sample datasets, False = only the others."""
        if collection:
            collection = self.collection_id(collection)
        words = [w.lower() for w in (text or "").split()]
        filters = [(f, v.lower()) for f, v in zip(FILTERS, (tissue, platform, organism, disease)) if v]
        out = []
        for r in self.datasets():
            if any(not any(w in _text(r[f]).lower() for f in SEARCH_FIELDS if f in r) for w in words):
                continue
            if any(v not in _text(r.get(f)).lower() for f, v in filters):
                continue
            if collection and not (collection == _text(r.get("collection"))
                                   or collection in _items(r.get("collections"))):
                continue
            if multisample is not None and (r["parent"] != "") != bool(multisample):
                continue
            out.append(r)
        return out[:limit] if limit else out

    def lookup(self, id_):
        """('dataset' | 'multisample' | 'collection', row dict) for an id, or None."""
        id_ = str(id_).strip()
        for r in self.datasets():
            if r.get("id") == id_:
                return "dataset", r
        for r in self.collections():
            if r.get("id") == id_:
                return ("multisample" if r["multisample"] else "collection"), r
        return None

    def parent_multisample(self, row):
        """{id, multi_catalog, sample} of the Multi-sample dataset a Dataset row is a Sample of, or None.
        `sample` is its key in multi-catalog.yaml when the id follows '<multi id>-<key>', else its id."""
        parent = _text((row or {}).get("parent")) or _text((row or {}).get("collection"))
        if not parent:
            return None
        for m in self.multisample_datasets():
            if m["id"] == parent:
                rid = _text(row.get("id"))
                key = rid[len(parent) + 1:] if rid.startswith(parent + "-") else rid
                return {"id": parent, "multi_catalog": to_s3(m["multisample"]), "sample": key}
        return None

    def catalog_url(self, id_):
        """Catalog address of a Dataset or Multi-sample dataset id, or None (also for a Collection)."""
        hit = self.lookup(id_)
        if hit is None:
            return None
        kind, row = hit
        if kind == "dataset":
            return _join(str(row["uri"]).rstrip("/"), row.get("yaml") or "catalog.yaml")
        return to_s3(row["multisample"]) if kind == "multisample" else None

    def find_collection(self, name):
        """collections row (dict, with `id`) of the Collection or Multi-sample dataset named `name`: its display
        name or id, compared exactly with case, '+' and spacing ignored (a CartoScope gallery link carries the name
        as `collections=mouse+brain+collection+...`).

        Exactly one exact match is returned (a near-duplicate such as '<name> (v0)' is noted, not used). Several
        exact matches, or none but near-duplicates or names containing it, raise AmbiguousName with the candidate
        ids; nothing close raises StoreError."""
        want = _norm_name(name)
        if not want:
            raise StoreError("empty Collection name")
        rows = self.collections()
        names = [_norm_name(r.get("name")) for r in rows]
        ids = [_norm_name(r.get("id")) for r in rows]
        exact = [i for i in range(len(rows)) if want in (names[i], ids[i])]
        base = _base_name(want)
        near = [i for i in range(len(rows)) if i not in exact and base and
                (base in (_base_name(names[i]), _base_name(ids[i])) or want in names[i] or want in ids[i])]

        def label(i):
            return f"{rows[i]['id']} ({_text(rows[i].get('name')).strip()})"

        if len(exact) == 1:
            if near and self.note:
                self.note(f"Collection '{name}': exact match {rows[exact[0]]['id']}; near-duplicates not used: "
                          + ", ".join(label(i) for i in near))
            return rows[exact[0]]
        if len(exact) > 1:
            raise AmbiguousName(f"Collection name '{name}' matches {len(exact)} rows of the CartoStore index: "
                                + "; ".join(label(i) for i in exact) + ". Pick one by id",
                                choices=[str(rows[i]["id"]) for i in exact])
        if near:
            raise AmbiguousName(f"no Collection is named exactly '{name}'; close names: "
                                + "; ".join(label(i) for i in near) + ". Pick one by id",
                                choices=[str(rows[i]["id"]) for i in near])
        close = difflib.get_close_matches(want, names + ids, n=5, cutoff=0.6)
        hint = sorted({label(i) for i in range(len(rows)) if names[i] in close or ids[i] in close})
        raise StoreError(f"no Collection named '{name}' in the CartoStore index"
                         + (f" (close: {'; '.join(hint)})" if hint else "")
                         + ". " + self.collections_hint)

    def collection_id(self, name_or_id):
        """The id of a Collection or Multi-sample dataset given by id (as is) or by display name."""
        v = str(name_or_id).strip()
        if v in {r["id"] for r in self.collections()}:
            return v
        return str(self.find_collection(v)["id"])

    def collection_members(self, row, platform=None):
        """Member Dataset ids of a collections row, optionally only those whose platform contains `platform`."""
        members = _items(row.get("datasets"))
        if not platform:
            return members
        plat = {r.get("id"): _text(r.get("platform")) for r in self.datasets()}
        return [m for m in members if platform.lower() in plat.get(m, "").lower()]

    def lookup_uri(self, uri):
        """('dataset' | 'multisample', row) whose Catalog folder is `uri` (s3:// or https://, a folder or its
        catalog file): a Dataset row by `uri`, else a Multi-sample dataset row whose multi-catalog.yaml lies in it;
        or None."""
        want = to_s3(str(uri)).split("?", 1)[0].rstrip("/")
        if want.endswith((".yaml", ".yml")):
            want = want.rsplit("/", 1)[0]
        for r in self.datasets():
            if to_s3(_text(r.get("uri"))).rstrip("/") == want:
                return "dataset", r
        for r in self.multisample_datasets():
            if to_s3(r["multisample"]).rsplit("/", 1)[0] == want:
                return "multisample", r
        return None

    def close_matches(self, id_, n=5):
        """Ids from the index that resemble `id_` (substring hits first, then difflib)."""
        try:
            ids = [r.get("id") for r in self.datasets()] + [r.get("id") for r in self.collections()]
        except StoreError:
            return []
        ids = [i for i in ids if isinstance(i, str)]
        low = str(id_).lower()
        sub = [i for i in ids if low and low in i.lower()]
        return list(dict.fromkeys(sub[:n] + difflib.get_close_matches(str(id_), ids, n=n, cutoff=0.6)))[:n]


# ---------------------------------------------------------------- reading the index

def index_source(value=None):
    """Where the index is read from: `value` (the --index option), else $CARTOAGENT_LITE_INDEX, else INDEX_URL.
    A folder of this machine works too."""
    return (value or os.environ.get(INDEX_ENV) or INDEX_URL).strip()


def read_table(data, name):
    """(columns, rows) of one index file given as bytes; a file that cannot be read is a StoreError."""
    try:
        return parquet_read.read_rows(data, name)
    except parquet_read.ParquetError as e:
        raise StoreError(f"{e}.") from None


def _read_index_file(source, name, fetcher):
    ref = _join(source, name)
    if not is_remote(ref):
        p = Path(ref)
        if not p.is_file():
            raise StoreError(f"The CartoStore index file {ref} was not found: give --index the folder that holds "
                             f"{' and '.join(INDEX_FILES)}.")
        return p.read_bytes()
    from cartoagent_lite import bookmark_file as bf
    url = to_https(ref)
    try:
        return (fetcher or bf.http_fetcher())(url)
    except bf.FetchError as e:
        if e.status:
            reason = f"HTTP {e.status}"
        else:
            m = re.search(r"\(([^()]*)\)\.?$", str(e))
            reason = m.group(1) if m else str(e)
        host = urllib.parse.urlparse(url).hostname or "its host"
        raise StoreError(f"The CartoStore index ({url}) could not be read ({reason}): allow the host {host}, or "
                         "give the Dataset's s3:// address.") from None


_LOADED = {}   # index source -> Index (one read per process)


def load_index(source=None, fetcher=None, note=None):
    """The Index of `source` (index_source). Each file is read when it is first needed, once per process; with a
    `fetcher` (fetcher(url) -> bytes) nothing is remembered."""
    src = index_source(source)

    def table(name):
        return lambda: read_table(_read_index_file(src, name, fetcher), f"The CartoStore index file {name}")

    if fetcher is not None:
        return Index(table(INDEX_FILES[0]), table(INDEX_FILES[1]), note=note)
    if src not in _LOADED:
        _LOADED[src] = Index(table(INDEX_FILES[0]), table(INDEX_FILES[1]))
    _LOADED[src].note = note
    return _LOADED[src]


# ---------------------------------------------------------------- what the user gave -> a Catalog address

_S3_HTTPS_RE = re.compile(r"^https://[a-z0-9][a-z0-9.-]*?\.s3(?:[.-][a-z0-9-]+)?\.amazonaws\.com/\S+$", re.I)


def is_address(ref):
    """True for s3://bucket/... and https://<bucket>.s3.amazonaws.com/... (a Catalog file or its folder)."""
    s = str(ref or "").strip()
    return bool(re.match(r"^s3://[^/\s]+/\S+$", s) or _S3_HTTPS_RE.match(s))


def sample_ids(index, row):
    """[(Sample key, Dataset id), ...] of a Multi-sample dataset's collections row."""
    mid = _text(row.get("id"))
    out = []
    for m in _items(row.get("datasets")):
        out.append((m[len(mid) + 1:] if m.startswith(mid + "-") else m, m))
    return out


def resolve_dataset(ref, index=None, registry=None, multisample=False):
    """Resolved(address, id, how) of what a user gave for a Dataset. The first that fits:
      1. an s3:// address or its https://<bucket>.s3.amazonaws.com form: returned as it is (how 'address');
      2. a CartoScope dataset link (`?uri=`): the address in it (how 'link');
      3. a name in data/catalogs.json (catalogs.load_catalogs): <s3_base>/catalog.yaml (how 'registry');
      4. a CartoStore Dataset id: <uri>/<yaml> of its index row (how 'id');
      5. a Multi-sample dataset id: StoreError that lists the ids of its Samples (with multisample=True: the
         address of its multi-catalog.yaml, how 'multisample');
      6. a Collection id: StoreError that lists its members;
      7. anything else: StoreError with close ids.
    1 to 3 read nothing from the network. `index`: an Index (default load_index()); `registry`: the dict of
    catalogs.load_catalogs(), or a path to such a file."""
    raw = str(ref or "").strip()
    if not raw:
        raise StoreError("Give a Dataset: its s3:// address, its CartoStore id or its CartoScope dataset link.")
    if is_address(raw):
        return Resolved(raw, None, "address")
    link = parse_link(raw)
    if link is not None:
        if link["kind"] == "uri":
            return Resolved(link["address"], None, "link")
        if link["kind"] == "gallery":
            raise StoreError(f"{raw} is a CartoScope gallery link, which names many Datasets: search it with "
                             "datasets.py search, then give one Dataset's id.")
        if link["kind"] == "bookmark":
            raise StoreError(f"{raw} is a CartoScope Bookmark link (a saved view), not a Dataset: give the dataset "
                             "link (/dataset?uri=...) or the Dataset's id.")
        raise StoreError(f"The CartoScope link {raw} names no Dataset: copy the dataset link from the Dataset's "
                         "card, or give the Dataset's id.")
    if re.match(r"^[a-z][a-z0-9+.-]*://", raw, re.I):
        raise StoreError(f"'{raw}' is not an s3:// address, its https://<bucket>.s3.amazonaws.com form or a "
                         "CartoScope dataset link.")
    if not isinstance(registry, dict):
        from cartoagent_lite import catalogs
        try:
            registry = catalogs.load_catalogs(registry)
        except (OSError, ValueError):
            registry = {}
    if raw in registry:
        cfg = registry[raw]
        base = cfg.get("s3_base") or to_s3(cfg.get("http_base") or "")
        return Resolved(base.rstrip("/") + "/catalog.yaml", cfg.get("catalog_id"), "registry")
    index = index or load_index()
    hit = index.lookup(raw)
    if hit is None:
        close = index.close_matches(raw)
        raise StoreError(f"'{raw}' is not a Catalog address, a name in data/catalogs.json or a CartoStore id"
                         + (f" (close: {', '.join(close)})" if close else "") + ".")
    kind, row = hit
    if kind == "dataset":
        return Resolved(index.catalog_url(raw), raw, "id")
    if kind == "multisample":
        if multisample:
            return Resolved(to_s3(row["multisample"]), raw, "multisample")
        pairs = sample_ids(index, row)
        raise StoreError(f"{raw} holds the Samples {', '.join(k for k, _ in pairs)}: give one of the ids "
                         f"{', '.join(i for _, i in pairs)}.")
    members = _items(row.get("datasets"))
    raise StoreError(f"{raw} is a Collection of {len(members)} separate Datasets: give one of the ids "
                     f"{', '.join(members)}.")


def resolve_for_script(ref, index_value=None, out=None):
    """The address a lite script reads for --dataset REF, and one line `dataset REF = ADDRESS` on stdout when REF
    was not an address already. An address is returned unchanged, with no line and no network."""
    res = resolve_dataset(ref, index=None if index_value is None else load_index(index_value))
    if res.how != "address":
        print(f"dataset {str(ref).strip()} = {res.address}", file=out or sys.stdout, flush=True)
    return res.address
