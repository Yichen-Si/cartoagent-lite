#!/usr/bin/env python3
# Provenance: moved 2026-11-30 from cartoagent/commands/datasets.py (the search, collections and show tables and
#   their wording) and cartoagent/dataset.py (LDA_ID_RE, canonical_model_id, model_family, the K of an id)
#   (seqscope/cartoagent, Apache-2.0) at 90c0a46. Reading the Catalog for `show` (models, layers, genes) is new.
#   See PROVENANCE.tsv.
"""datasets — find a Dataset in CartoStore and see what it holds. Standard library only.

    python3 datasets.py search [WORDS] [--tissue T] [--platform P] [--organism O] [--disease D]
            [--collection ID|NAME] [--multisample | --no-multisample] [--limit 20] [--index DIR|URL] [--json]
    python3 datasets.py collections [--multisample | --no-multisample] [--index DIR|URL] [--json]
    python3 datasets.py show REF [--genes G1,G2] [--index DIR|URL] [--catalog-dir DIR] [--json]

`search` lists the Datasets whose index row holds every word and fits every filter; `collections` lists the
Collections and the Multi-sample datasets; `show` takes one Dataset (an id, an s3:// address, a CartoScope dataset
link or a name of data/catalogs.json), prints its index row and its Catalog address, and reads the Catalog: the
models with their family, K, layers and hexagon file, or, for a Multi-sample dataset, its Samples. The layers follow
cartoagent's rule: `<id>` for a model that was decoded per pixel, `<id>-cell` for a model of cells or square bins with
a file of cells or boundaries. The hexagon file is named with its Catalog key: `hex`, else `hex_coarse` (older
Catalogs; hexagons that do not overlap); the file under `hex_fine` (hexagons that overlap) is never used.

What is read: the two index files (https://cartostore.s3.amazonaws.com/metadb/, about 125 KB; `show` of an s3://
address skips them); for `show` the Catalog file; with --genes the Catalog's gene count table; and the small
colour table of a model whose K the Catalog does not say. Nothing is written and nothing is kept between runs.

Exit 0 done, 2 a stop with one sentence after 'error: '.
"""

from __future__ import annotations

import argparse
import difflib
import json
import os
import re
import sys

if __package__ in (None, ""):  # direct script invocation: put the cartoagent-lite folder on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite import cartostore as cs  # noqa: E402

SEARCH_COLUMNS = ("id", "platform", "tissue", "disease", "organism", "parent")
COLLECTION_COLUMNS = ("id", "kind", "N_datasets", "platform", "tissue", "name")
CATALOG_NAMES = ("catalog.yaml", "multi-catalog.yaml")


class DatasetsError(ValueError):
    """Something the user can fix; str(e) is one plain sentence."""


# ---------------------------------------------------------------- model ids and families

LDA_ID_RE = re.compile(r"^t\d+-f\d+$")
# families whose labels belong to polygons (segmented cells, square bins): layer '<id>-cell'
CELL_LIKE = ("cell", "square")


def canonical_model_id(model):
    """t12_f48 / t12-f48 / t12-f48-pixel / t12_f48_pixel -> t12-f48."""
    if model is None:
        return None
    m = str(model).strip().replace("_", "-")
    return m[:-len("-pixel")] if m.endswith("-pixel") else m


def model_family(mid, cat_entry=None, is_cell=False):
    """'lda' (t{w}-f{n}: pixel-level LDA programs), 'cell' (clusters of segmented cells: an entry with cells_id or
    kind 'cell'), 'square' (clusters of fixed-size square bins: an entry with square_id or kind 'square') or
    'external' (anything else, such as labels projected from a single-cell reference)."""
    e = cat_entry or {}
    if e.get("square_id") or e.get("kind") == "square":
        return "square"
    if is_cell or e.get("cells_id") or e.get("kind") == "cell":
        return "cell"
    mid = canonical_model_id(mid) or ""
    if mid.endswith("-cell"):
        return "cell"
    return "lda" if LDA_ID_RE.match(mid) else "external"


def k_from_id(mid):
    """The K of a model id of the form t{w}-f{K}, else None."""
    m = re.fullmatch(r"t\d+-f(\d+)(?:-.*)?", mid or "")
    return int(m.group(1)) if m else None


# ---------------------------------------------------------------- the hexagon file of a model

# Newer Catalogs list a model's hexagon file under pmtiles.hex. Older ones list two: hex_coarse (hexagons that do not
# overlap) and hex_fine (hexagons that overlap). The rule (2026-11-30): 'hex' when the Catalog lists it, else
# 'hex_coarse'; 'hex_fine' is never used.
HEXAGON_KEYS = ("hex", "hex_coarse")
OVERLAPPING_KEY = "hex_fine"


def _pmtiles(entry):
    pm = entry.get("pmtiles") if isinstance(entry, dict) else None
    return pm if isinstance(pm, dict) else {}


def hexagon_file(entry):
    """(key, file) of a model's hexagon file, from the model's entry of assets.factors: the file under 'hex' when the
    Catalog lists one, else the file under 'hex_coarse', else (None, None). The file under 'hex_fine' (hexagons that
    overlap) is never returned; hexagon_stop says why a model has none."""
    pm = _pmtiles(entry)
    for key in HEXAGON_KEYS:
        v = pm.get(key)
        if isinstance(v, str) and v.strip():
            return key, v
    return None, None


def hexagon_stop(entry, model):
    """The sentence for a model whose hexagon file is the one with overlapping hexagons only ('hex_fine'), else
    None."""
    if hexagon_file(entry)[0] is None and isinstance(_pmtiles(entry).get(OVERLAPPING_KEY), str):
        return (f"The only hexagon file of model {model} in the Catalog (hex_fine) has hexagons that overlap, so it is "
                "not used.")
    return None


# ---------------------------------------------------------------- reading a Catalog

def _factor_entries(data):
    f = (data.get("assets") or {}).get("factors") or []
    if isinstance(f, dict):   # a multi-catalog.yaml keys them by id
        return [dict(v if isinstance(v, dict) else {}, id=k) for k, v in f.items()]
    return [e for e in f if isinstance(e, dict)]


def is_multi(data):
    """True for the parsed content of a multi-catalog.yaml."""
    return isinstance(data.get("samples"), dict) or (data.get("analysis_type") == "multi-sample"
                                                     and not isinstance((data.get("assets") or {}).get("factors"),
                                                                        list))


def read_catalog(address, fetcher):
    """(Address, parsed content) of the Catalog at `address`. A folder with no catalog.yaml is tried as a
    Multi-sample dataset (multi-catalog.yaml)."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import miniyaml
    addr = bf.parse_address(address)
    named = bool(re.search(r"\.ya?ml(\?.*)?$", str(address).strip(), re.I))
    try:
        raw = fetcher(addr.catalog_url)
    except bf.FetchError as e:
        if named or e.status not in (403, 404):
            raise
        addr = bf.parse_address(addr.uri + "/multi-catalog.yaml")
        try:
            raw = fetcher(addr.catalog_url)
        except bf.FetchError:
            raise DatasetsError(f"{bf.parse_address(address).uri} holds no catalog.yaml and no multi-catalog.yaml: "
                                "check the address.") from None
    try:
        data = miniyaml.load(raw.decode("utf-8-sig"))
    except miniyaml.YamlError as e:
        raise DatasetsError(f"The {addr.yaml} of {addr.uri} is not read here: {e}.") from None
    except UnicodeDecodeError:
        raise DatasetsError(f"The {addr.yaml} of {addr.uri} is not text.") from None
    if not isinstance(data, dict) or not isinstance(data.get("assets"), dict):
        raise DatasetsError(f"The {addr.yaml} of {addr.uri} lists no assets, so it is not a Catalog.")
    return addr, data


def _link(addr, value):
    v = str(value)
    if re.match(r"^https?://", v, re.I):
        return v
    if v.startswith("s3://"):
        return cs.to_https(v)
    return f"{addr.https_folder}/{v.lstrip('/')}"


def _table_rows(addr, value, fetcher):
    """The number of data rows of a small TSV named in the Catalog."""
    import gzip
    data = fetcher(_link(addr, value))
    if str(value).endswith(".gz") or data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    lines = [ln for ln in data.decode("utf-8-sig").splitlines() if ln.strip()]
    return max(0, len(lines) - 1)


def models(addr, data, fetcher):
    """One dict per model of a catalog.yaml: id, family, K (None when it cannot be told), k_from ('catalog', 'id'
    or 'colour table'), layers (empty when the Catalog names nothing to read the model per molecule from)."""
    from cartoagent_lite import bookmark_file as bf
    out, seen = [], set()
    for e in _factor_entries(data):
        mid = canonical_model_id(e.get("id") or e.get("model_id"))
        if not mid or mid in seen:
            continue
        seen.add(mid)
        fam = model_family(mid, e)
        k, k_from = None, None
        n = e.get("n_factors")
        if isinstance(n, int) and not isinstance(n, bool) and n > 0:
            k, k_from = n, "catalog"
        elif k_from_id(mid):
            k, k_from = k_from_id(mid), "id"
        elif e.get("rgb"):
            try:
                k, k_from = _table_rows(addr, e["rgb"], fetcher) or None, "colour table"
            except (bf.FetchError, OSError, UnicodeDecodeError, EOFError):
                k, k_from = None, None
        # cartoagent's rule (Dataset._model_layers): `<id>` when the model was decoded per pixel (decode_id);
        # `<id>-cell` for a cell model with a cells or boundaries file, for a square model with boundaries
        layers = [mid] if e.get("decode_id") else []
        pm = e.get("pmtiles") if isinstance(e.get("pmtiles"), dict) else {}
        cells = pm.get("boundaries") if fam == "square" else (pm.get("cells") or pm.get("boundaries"))
        if fam in CELL_LIKE and cells:
            layers.append(mid + "-cell")
        out.append({"id": mid, "family": fam, "K": k, "k_from": k_from, "layers": layers, **hexagon_info(e, mid)})
    return out


def hexagon_info(entry, model):
    """What `show` says of a model's hexagon file: {'hexagons': {'key', 'file'} or None, 'hexagons_not_used':
    'hex_fine' when that is the only one (hexagons that overlap), else None}."""
    key, name = hexagon_file(entry)
    return {"hexagons": {"key": key, "file": name} if key else None,
            "hexagons_not_used": OVERLAPPING_KEY if hexagon_stop(entry, model) else None}


def hexagon_cell(m):
    """The 'hexagons' cell of the show table from hexagon_info: '<key>: <file>', the note on a file of overlapping
    hexagons, or '-'."""
    if m.get("hexagons"):
        return f"{m['hexagons']['key']}: {m['hexagons']['file']}"
    if m.get("hexagons_not_used"):
        return f"- ({m['hexagons_not_used']} only: overlapping hexagons, not used)"
    return "-"


def multi_samples(data):
    """[{key, id}, ...] of a multi-catalog.yaml: the Sample key and the Dataset id (the name of its folder)."""
    out = []
    samples = data.get("samples")
    if isinstance(samples, dict):
        for key, v in samples.items():
            parts = [p for p in str(v or "").split("/") if p]
            if parts and re.search(r"\.ya?ml$", parts[-1], re.I):
                parts.pop()
            out.append({"key": str(key), "id": parts[-1] if parts else str(key)})
    elif isinstance(samples, list):
        out = [{"key": str(s), "id": str(s)} for s in samples]
    return out


def sample_addresses(addr, data):
    """[{key, id, address}, ...] of a multi-catalog.yaml at `addr`: multi_samples plus the address of each Sample's
    own catalog.yaml (the file gives it relative to its own folder, or as a full address)."""
    samples = data.get("samples")
    out = []
    for s in multi_samples(data):
        v = str(samples.get(s["key"]) or "").strip() if isinstance(samples, dict) else ""
        if not v:
            v = f"{s['id']}/catalog.yaml"
        if not re.search(r"\.ya?ml$", v, re.I):
            v = v.rstrip("/") + "/catalog.yaml"
        full = v if re.match(r"^(s3|https?)://", v, re.I) else f"{addr.uri}/{v.lstrip('/')}"
        out.append(dict(s, address=full))
    return out


def gene_counts(addr, data, fetcher):
    """{gene: molecule count or None} of the panel, from the Catalog's gene count table."""
    counts = ((data.get("assets") or {}).get("sge") or {}).get("counts")
    if not counts:
        raise DatasetsError("This Catalog names no gene count table (assets.sge.counts), so the panel cannot be "
                            "read.")
    try:
        rows = json.loads(fetcher(_link(addr, counts)).decode("utf-8"))
    except ValueError:
        raise DatasetsError(f"The gene count table {counts} of this Catalog is not JSON.") from None
    if isinstance(rows, dict):
        rows = [dict(v, gene=k) if isinstance(v, dict) else {"gene": k} for k, v in rows.items()]
    out = {}
    for r in rows if isinstance(rows, list) else []:
        if isinstance(r, dict):
            g = r.get("gene", r.get("gn"))
            if g is not None:
                c = r.get("count")
                out[str(g)] = c if isinstance(c, (int, float)) and not isinstance(c, bool) else None
    return out


def check_genes(genes, panel):
    """One dict per asked gene: gene, on_panel, count, close (spellings on the panel when it is not)."""
    low = {}
    for g in panel:
        low.setdefault(g.lower(), []).append(g)
    out = []
    for g in genes:
        if g in panel:
            out.append({"gene": g, "on_panel": True, "count": panel[g], "close": []})
            continue
        close = list(low.get(g.lower(), []))
        close += [c for c in difflib.get_close_matches(g, list(panel), n=3, cutoff=0.6) if c not in close]
        out.append({"gene": g, "on_panel": False, "count": None, "close": close[:3]})
    return out


# ---------------------------------------------------------------- the three commands

def _table(rows, cols, out):
    if not rows:
        return
    w = {c: min(72, max(len(c), *(len(str(r.get(c) or "")) for r in rows))) for c in cols}
    print("  ".join(f"{c:<{w[c]}}" for c in cols).rstrip(), file=out)
    for r in rows:
        print("  ".join(f"{str(r.get(c) or '-')[:w[c]]:<{w[c]}}" for c in cols).rstrip(), file=out)


def _note(msg):
    print(f"note: {msg}", file=sys.stderr, flush=True)


def _index(args):
    return cs.load_index(args.index, note=_note)


def _gallery(ref):
    """(collection, platform) of a CartoScope gallery link, or None when `ref` is not a link."""
    link = cs.parse_link(ref) if ref else None
    if link is None:
        return None
    if link["kind"] != "gallery":
        raise DatasetsError(f"{ref} is not a CartoScope gallery link (.../datasets?collections=NAME or "
                            "?platform=P); open a dataset link with the show command.")
    return link.get("collection"), link.get("platform")


def run_search(args, out):
    text, collection, platform = list(args.words), args.collection, args.platform
    links = [t for t in text if _gallery(t) is not None]
    gal = [_gallery(t) for t in links] + ([_gallery(collection)] if _gallery(collection) else [])
    text = [t for t in text if t not in links]
    if gal:
        if len(gal) > 1:
            raise DatasetsError("Give one CartoScope gallery link.")
        collection = gal[0][0]
        platform = platform or gal[0][1]
    index = _index(args)
    coll_id = index.collection_id(collection) if collection else None
    rows = index.search(" ".join(text) or None, tissue=args.tissue, platform=platform, organism=args.organism,
                        disease=args.disease, collection=coll_id, multisample=args.multisample)
    total = len(rows)
    if args.limit:
        rows = rows[:args.limit]
    res = {"n_matches": total, "rows": rows, "collection": coll_id, "platform": platform}
    if args.json:
        return res
    _table(rows, SEARCH_COLUMNS, out)
    where = (f" in {coll_id}" if coll_id else "") + (f" on platform '{platform}'" if platform else "")
    print(f"{total} Dataset(s){where}" + (f"; showing {len(rows)} (--limit 0 for all)" if total > len(rows) else ""),
          file=out)
    return res


def run_collections(args, out):
    rows = _index(args).collections()
    if args.multisample is not None:
        rows = [r for r in rows if (r["multisample"] != "") == args.multisample]
    for r in rows:
        r["kind"] = "multisample" if r.get("multisample") else "collection"
    res = {"rows": rows}
    if args.json:
        return res
    _table(rows, COLLECTION_COLUMNS, out)
    n_multi = sum(r["kind"] == "multisample" for r in rows)
    print(f"{len(rows) - n_multi} Collection(s), {n_multi} Multi-sample dataset(s)", file=out)
    return res


def _find(args):
    """(kind, id, row, address, parent) of REF: kind 'dataset', 'multisample', 'collection' or None when only the
    address is known."""
    ref = args.ref.strip()
    if cs.is_address(ref):
        return None, None, None, ref, None
    link = cs.parse_link(ref)
    if link is not None and link["kind"] == "uri":
        try:
            index = _index(args)
            hit = index.lookup_uri(link["address"])
        except cs.StoreError:
            hit = None
        if hit is None:
            return None, None, None, link["address"], None
        ref = str(hit[1]["id"])
    elif link is not None and link["kind"] == "gallery" and link.get("collection"):
        ref = _index(args).collection_id(link["collection"])
    elif link is None and not re.match(r"^[a-z][a-z0-9+.-]*://", ref, re.I):
        res = None
        try:
            from cartoagent_lite import catalogs
            if ref in catalogs.load_catalogs():
                res = cs.resolve_dataset(ref)
        except (OSError, ValueError):
            res = None
        if res is not None:
            return None, res.id, None, res.address, None
    index = _index(args)
    hit = index.lookup(ref)
    if hit is None:
        cs.resolve_dataset(ref, index=index)   # raises the sentence for what REF is not
        raise DatasetsError(f"'{ref}' is not in the CartoStore index.")
    kind, row = hit
    return kind, ref, row, index.catalog_url(ref), (index.parent_multisample(row) if kind == "dataset" else None)


def run_show(args, out):
    from cartoagent_lite import bookmark_file as bf
    kind, id_, row, address, parent = _find(args)
    res = {"id": id_, "kind": kind, "catalog": address, "row": row}
    say = (lambda *a: None) if args.json else (lambda s="": print(s, file=out))
    if kind is not None:
        label = {"dataset": "Dataset", "multisample": "Multi-sample dataset", "collection": "Collection"}[kind]
        say(f"{label}  {id_}")
        say(f"name      {row.get('name') or '-'}")
        if kind == "dataset":
            res["parent"] = parent
            say(f"platform  {row.get('platform') or '-'}   tissue {row.get('tissue') or '-'}   "
                f"disease {row.get('disease') or '-'}   organism {row.get('organism') or '-'}")
            n = row.get("N") or {}
            n_genes = n.get("n_genes")
            say(f"size      {'?' if n_genes is None else n_genes} genes, {int(float(n.get('n_count') or 0)):,} "
                "molecules")
            if parent:
                say(f"sample    '{parent['sample']}' of Multi-sample dataset {parent['id']}")
        else:
            res["members"] = row.get("datasets") or []
            say(f"members   {', '.join(res['members']) or '-'}")
        if row.get("description"):
            say(f"about     {row['description']}")
    if kind == "collection":
        say("catalog   - (a Collection has no Catalog; show one of its members)")
        return res
    genes = [g.strip() for g in (args.genes or "").split(",") if g.strip()]
    base = bf.parse_address(address)
    fetcher = bf.folder_fetcher(args.catalog_dir, base.https_folder) if args.catalog_dir else bf.http_fetcher()
    addr, data = read_catalog(address, fetcher)
    res["catalog"] = addr.address
    say(f"catalog   {addr.address}")
    if is_multi(data):
        res["kind"] = "multisample"
        res["samples"] = multi_samples(data)
        res["shared_models"] = [canonical_model_id(e.get("id")) for e in _factor_entries(data) if e.get("id")]
        say()
        w = max([6] + [len(s["key"]) for s in res["samples"]])
        say(f"{'sample':<{w}}  dataset id")
        for s in res["samples"]:
            say(f"{s['key']:<{w}}  {s['id']}")
        say(f"models fitted on all Samples together: {', '.join(res['shared_models']) or '-'}")
        say("This is a Multi-sample dataset: pick one Sample and show it by its dataset id.")
        if genes:
            say("The genes were not looked up: show one Sample to see its panel.")
        return res
    res["models"] = models(addr, data, fetcher)
    say()
    rows = [{"model": m["id"], "family": m["family"], "K": m["K"] if m["K"] else "?",
             "layers": ", ".join(m["layers"]) or "-", "hexagons": hexagon_cell(m)} for m in res["models"]]
    if rows and not args.json:
        _table(rows, ("model", "family", "K", "layers", "hexagons"), out)
    elif not rows:
        say("This Catalog lists no model.")
    if genes:
        res["genes"] = check_genes(genes, gene_counts(addr, data, fetcher))
        say()
        for g in res["genes"]:
            if g["on_panel"]:
                c = g["count"]
                say(f"gene {g['gene']}: on the panel" + (f", {int(c):,} molecules" if c is not None else ""))
            else:
                say(f"gene {g['gene']}: NOT on the panel"
                    + (f" (close spellings: {', '.join(g['close'])})" if g["close"] else ""))
    return res


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="datasets.py",
        description="Find a Dataset in CartoStore and see what it holds: its Samples, models, K, layers and genes. "
                    "Reads the CartoStore index and the Dataset's Catalog anonymously over https; writes nothing.")
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(q):
        q.add_argument("--index", metavar="DIR|URL",
                       help=f"where the index is: a folder or a link that holds {' and '.join(cs.INDEX_FILES)} "
                            f"(default ${cs.INDEX_ENV}, else {cs.INDEX_URL})")
        q.add_argument("--json", action="store_true", help="print the result as one JSON object")

    s = sub.add_parser("search", help="find Datasets by words and filters",
                       description="Datasets whose index row holds every word and fits every filter (parts of "
                                   "words count; upper and lower case are the same). A Sample of a Multi-sample "
                                   "dataset shows its parent.")
    s.add_argument("words", nargs="*", help="words to find in id, name, tissue, disease, platform, organism or "
                                            "description; a CartoScope gallery link (.../datasets?collections=NAME "
                                            "or ?platform=P) sets --collection and --platform instead")
    for f in cs.FILTERS:
        s.add_argument(f"--{f}", help=f"{f} contains this")
    s.add_argument("--collection", metavar="ID|NAME",
                   help="member of this Collection or Multi-sample dataset: its id, its display name (exact; case "
                        "and spacing do not count) or a CartoScope gallery link")
    s.add_argument("--multisample", action=argparse.BooleanOptionalAction, default=None,
                   help="only Samples of Multi-sample datasets (--no-multisample: only the others)")
    s.add_argument("--limit", type=int, default=20, help="at most this many rows (default 20; 0 = all)")
    common(s)
    c = sub.add_parser("collections", help="list Collections and Multi-sample datasets",
                       description="List Collections (sets of separate Datasets) and Multi-sample datasets (Samples "
                                   "of one joint fit).")
    c.add_argument("--multisample", action=argparse.BooleanOptionalAction, default=None,
                   help="only Multi-sample datasets (--no-multisample: only Collections)")
    common(c)
    h = sub.add_parser("show", help="one Dataset: its index row, its Catalog address, its models or Samples",
                       description="Show one Dataset: the index row, the Catalog address, and from the Catalog the "
                                   "models with family, K, layers and hexagon file (with its Catalog key). A "
                                   "Multi-sample dataset shows its Samples; a "
                                   "Collection shows its members.")
    h.add_argument("ref", metavar="REF", help="a CartoStore id, an s3:// address (or its "
                                              "https://<bucket>.s3.amazonaws.com form), a CartoScope dataset link, "
                                              "or a name of data/catalogs.json")
    h.add_argument("--genes", metavar="G1,G2", help="say for each gene whether it is on the panel, with its count")
    h.add_argument("--catalog-dir", metavar="DIR",
                   help="read the Dataset's files from a local copy of its folder instead of the network")
    common(h)
    return p


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    from cartoagent_lite import bookmark_file as bf
    args = _parser().parse_args(argv)
    out = sys.stdout
    try:
        if args.cmd == "search":
            if args.limit < 0:
                raise DatasetsError("--limit is 0 (all) or a positive number.")
            res = run_search(args, out)
        elif args.cmd == "collections":
            res = run_collections(args, out)
        else:
            res = run_show(args, out)
        if args.json:
            print(json.dumps(res, ensure_ascii=False, indent=1), file=out)
        return 0
    except bf.FetchError as e:
        host = re.sub(r"^https?://([^/]+)/.*$", r"\1", e.url or "") or "the Dataset's host"
        m = re.search(r"\(([^()]*)\)\.?$", str(e))   # the reason the fetcher gave, in brackets at the end
        why = m.group(1) if m else (f"HTTP {e.status}" if e.status else str(e))
        msg = (f"{e.url} could not be read ({why}): check the address; if it is right, the network settings of "
               f"this session must allow {host}.")
    except (cs.StoreError, DatasetsError, bf.BookmarkFileError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
