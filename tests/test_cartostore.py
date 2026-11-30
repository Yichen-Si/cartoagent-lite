#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (dataset search), after cartoagent's tests/test_cartostore.py
#   and tests/test_dataset_links.py. Transform: author. Standard library only; offline (a made-up index).
"""The CartoStore index in lite: search filters, lookup, Catalog addresses, Collection names (exact, a '(v0)'
near-duplicate, two rows with one name), CartoScope links, every branch of resolve_dataset, and the one sentence
when the index cannot be read.

Run: python3 tests/test_cartostore.py
"""

import contextlib
import io
import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

from cartoagent_lite import bookmark_file as bf  # noqa: E402
from cartoagent_lite import cartostore as cs  # noqa: E402

INDEX = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")
SINGLE = "s3://toy-bucket/data/toy-single/catalog.yaml"


def raises(fn, kind=cs.StoreError):
    try:
        fn()
    except kind as e:
        assert "\n" not in str(e), str(e)
        return e
    raise AssertionError(f"no {kind.__name__}")


def ids(rows):
    return [r["id"] for r in rows]


def index(notes=None):
    return cs.load_index(INDEX, note=None if notes is None else notes.append)


def check_source():
    old = os.environ.pop(cs.INDEX_ENV, None)
    try:
        assert cs.index_source() == cs.INDEX_URL == "https://cartostore.s3.amazonaws.com/metadb/"
        os.environ[cs.INDEX_ENV] = "/somewhere"
        assert cs.index_source() == "/somewhere" and cs.index_source("/given") == "/given"
    finally:
        os.environ.pop(cs.INDEX_ENV, None)
        if old is not None:
            os.environ[cs.INDEX_ENV] = old
    assert cs.load_index(INDEX) is cs.load_index(INDEX), "one read per process"


def check_search():
    ix = index()
    assert ids(ix.search()) == ["toy-single", "toy-multi-a", "toy-multi-b", "toy-old", "toy-dotplot", "toy-regions",
                                "toy-bookmark"]
    assert ids(ix.search("kidney")) == ["toy-single", "toy-old", "toy-bookmark"]
    assert ids(ix.search("toy BRAIN")) == ["toy-multi-a", "toy-multi-b"]          # every word, any case
    assert ids(ix.search("an OLDER copy")) == ["toy-old"]                         # the description counts
    assert ids(ix.search(disease="igan")) == ["toy-single", "toy-bookmark"]
    assert ids(ix.search(tissue="brain", organism="mouse", platform="seq")) == ["toy-multi-a", "toy-multi-b"]
    assert ids(ix.search(multisample=True)) == ["toy-multi-a", "toy-multi-b"]
    assert "toy-multi-a" not in ids(ix.search(multisample=False)) and len(ix.search(multisample=False)) == 5
    assert ids(ix.search(collection="toy-multi")) == ["toy-multi-a", "toy-multi-b"]
    assert ids(ix.search(collection="twin-1")) == ["toy-old"]                     # listed in `collections` only
    assert ids(ix.search(collection="toy kidney collection")) == ["toy-single", "toy-dotplot", "toy-regions",
                                                                  "toy-bookmark"]
    assert ids(ix.search("kidney", limit=1)) == ["toy-single"]
    assert ix.search("nothing-like-this") == []
    rows = ix.search("toy-multi-a")
    assert rows[0]["parent"] == "toy-multi" and ix.search("toy-single")[0]["parent"] == ""
    assert ix.dataset_columns[-1] == "parent" and ix.collection_columns[-1] == "id"
    rows[0]["parent"] = "changed"                                                 # rows are copies
    assert ix.search("toy-multi-a")[0]["parent"] == "toy-multi"


def check_lookup():
    ix = index()
    kind, row = ix.lookup("toy-multi")
    assert kind == "multisample" and row["datasets"] == ["toy-multi-a", "toy-multi-b"]
    assert ix.lookup("toy-coll")[0] == "collection" and ix.lookup("toy-coll")[1]["multisample"] == ""
    assert ix.lookup(" toy-single ")[0] == "dataset" and ix.lookup("nope") is None
    assert ix.catalog_url("toy-single") == SINGLE
    assert ix.catalog_url("toy-multi") == "s3://toy-bucket/data/toy-multi/multi-catalog.yaml"
    assert ix.catalog_url("toy-coll") is None and ix.catalog_url("nope") is None
    assert ids(ix.multisample_datasets()) == ["toy-multi"]
    assert ix.parent_multisample(ix.lookup("toy-multi-b")[1]) == {
        "id": "toy-multi", "multi_catalog": "s3://toy-bucket/data/toy-multi/multi-catalog.yaml", "sample": "b"}
    assert ix.parent_multisample(ix.lookup("toy-single")[1]) is None
    assert ix.close_matches("toy-mult")[:2] == ["toy-multi-a", "toy-multi-b"]
    assert ix.close_matches("zzzz") == []
    assert ix.lookup_uri("https://toy-bucket.s3.amazonaws.com/data/toy-single/catalog.yaml")[1]["id"] == "toy-single"
    assert ix.lookup_uri("s3://toy-bucket/data/toy-multi/") == ("multisample", ix.lookup("toy-multi")[1])
    assert ix.lookup_uri("s3://toy-bucket/data/nowhere") is None
    assert ix.collection_members(ix.lookup("toy-coll")[1]) == ["toy-single", "toy-dotplot", "toy-regions",
                                                              "toy-bookmark"]
    assert ix.collection_members(ix.lookup("toy-coll")[1], "xenium") == ["toy-single", "toy-bookmark"]


def check_collection_names():
    notes = []
    ix = index(notes)
    assert ix.find_collection("toy+kidney+COLLECTION")["id"] == "toy-coll"        # exact; the (v0) twin is noted
    assert notes == ["Collection 'toy+kidney+COLLECTION': exact match toy-coll; near-duplicates not used: "
                     "toy-coll-v0 (Toy Kidney Collection (v0))"], notes
    assert ix.find_collection("Toy Kidney Collection (v0)")["id"] == "toy-coll-v0"
    assert ix.collection_id("toy-coll-v0") == "toy-coll-v0" and ix.collection_id("toy brain samples") == "toy-multi"
    e = raises(lambda: ix.find_collection("twin name"), cs.AmbiguousName)          # two rows, one name
    assert e.choices == ["twin-1", "twin-2"] and "matches 2 rows" in str(e)
    e = raises(lambda: ix.find_collection("Toy Kidney"), cs.AmbiguousName)         # only part of a name
    assert e.choices == ["toy-coll-v0", "toy-coll"] and "no Collection is named exactly 'Toy Kidney'" in str(e)
    e = raises(lambda: ix.find_collection("toy brain sample"), cs.AmbiguousName)   # one close name still asks
    assert e.choices == ["toy-multi"]
    e = raises(lambda: ix.find_collection("nothing like this at all"))
    assert str(e) == ("no Collection named 'nothing like this at all' in the CartoStore index. List them with the "
                      "`collections` command of datasets.py")
    assert str(raises(lambda: ix.find_collection("  "))) == "empty Collection name"
    cs.load_index(INDEX)   # takes the note function off the shared index again


def check_links():
    assert cs.parse_link("toy-single") is None and cs.parse_link("s3://b/k") is None
    assert cs.parse_link("https://example.org/page") is None
    link = cs.parse_link("https://main.cartoscope.app/dataset?uri=s3%2Ftoy-bucket%2Fdata%2Ftoy-single")
    assert link["kind"] == "uri" and link["address"] == "s3://toy-bucket/data/toy-single"
    link = cs.parse_link("https://x.example.org/dataset?uri=https://toy-bucket.s3.us-east-2.amazonaws.com/data/a+b/")
    assert link["address"] == "s3://toy-bucket/data/a+b"                           # a '+' in a key stays a '+'
    link = cs.parse_link("https://main.cartoscope.app/datasets?collections=toy+kidney+collection&platform=Xenium-V1")
    assert (link["kind"], link["collection"], link["platform"]) == ("gallery", "toy kidney collection", "Xenium-V1")
    assert cs.parse_link("https://main.cartoscope.app/?bookmark=abc")["kind"] == "bookmark"
    assert cs.parse_link("https://main.cartoscope.app/about")["kind"] == "other"
    assert "is neither" in str(raises(lambda: cs.parse_link("https://main.cartoscope.app/dataset?uri=gs/x/y")))
    assert cs.to_s3("https://b.s3.amazonaws.com/k/x") == "s3://b/k/x" and cs.to_https("s3://b/k") == \
        "https://b.s3.amazonaws.com/k"


def check_resolve():
    ix = index()

    class NoIndex:
        def __getattr__(self, name):
            raise AssertionError("the index was asked although the Dataset was given by its address")

    # 1. an address: as it is, the index is not read
    for a in (SINGLE, "s3://toy-bucket/data/toy-single", "https://toy-bucket.s3.amazonaws.com/data/toy-single/"):
        assert cs.resolve_dataset(f" {a} ", index=NoIndex()) == cs.Resolved(a, None, "address")
    # 2. a CartoScope dataset link
    r = cs.resolve_dataset("https://main.cartoscope.app/dataset?uri=s3%2Ftoy-bucket%2Fdata%2Ftoy-single",
                           index=NoIndex())
    assert r == cs.Resolved("s3://toy-bucket/data/toy-single", None, "link")
    # 3. a name of the catalogs file
    reg = {"mine": {"catalog_id": "my-dataset", "s3_base": "s3://my-bucket/a/my-dataset/"},
           "web": {"catalog_id": "w", "http_base": "https://my-bucket.s3.amazonaws.com/a/w"}}
    assert cs.resolve_dataset("mine", index=NoIndex(), registry=reg) == \
        cs.Resolved("s3://my-bucket/a/my-dataset/catalog.yaml", "my-dataset", "registry")
    assert cs.resolve_dataset("web", index=NoIndex(), registry=reg).address == "s3://my-bucket/a/w/catalog.yaml"
    default = cs.resolve_dataset("t18", index=NoIndex())                           # data/catalogs.json
    assert default.how == "registry" and default.address.startswith("s3://") and default.address.endswith(
        "/catalog.yaml")
    # 4. a Dataset id
    assert cs.resolve_dataset("toy-single", index=ix, registry={}) == cs.Resolved(SINGLE, "toy-single", "id")
    assert cs.resolve_dataset("toy-multi-a", index=ix, registry={}).address == \
        "s3://toy-bucket/data/toy-multi/toy-multi-a/catalog.yaml"
    # 5. a Multi-sample dataset id
    assert str(raises(lambda: cs.resolve_dataset("toy-multi", index=ix, registry={}))) == \
        "toy-multi holds the Samples a, b: give one of the ids toy-multi-a, toy-multi-b."
    assert cs.resolve_dataset("toy-multi", index=ix, registry={}, multisample=True) == \
        cs.Resolved("s3://toy-bucket/data/toy-multi/multi-catalog.yaml", "toy-multi", "multisample")
    # 6. a Collection id
    assert str(raises(lambda: cs.resolve_dataset("toy-coll", index=ix, registry={}))) == \
        ("toy-coll is a Collection of 4 separate Datasets: give one of the ids toy-single, toy-dotplot, "
         "toy-regions, toy-bookmark.")
    # 7. anything else
    assert str(raises(lambda: cs.resolve_dataset("toy-singel", index=ix, registry={}))) == \
        "'toy-singel' is not a Catalog address, a name in data/catalogs.json or a CartoStore id (close: toy-single)."
    assert str(raises(lambda: cs.resolve_dataset("qqqq", index=ix, registry={}))) == \
        "'qqqq' is not a Catalog address, a name in data/catalogs.json or a CartoStore id."
    assert "gallery link" in str(raises(lambda: cs.resolve_dataset(
        "https://main.cartoscope.app/datasets?platform=Xenium-V1", index=NoIndex())))
    assert "Bookmark link" in str(raises(lambda: cs.resolve_dataset("https://main.cartoscope.app/?bookmark=abc",
                                                                    index=NoIndex())))
    assert "is not an s3:// address" in str(raises(lambda: cs.resolve_dataset("https://example.org/x/catalog.yaml",
                                                                             index=NoIndex())))
    assert "Give a Dataset" in str(raises(lambda: cs.resolve_dataset("  ", index=NoIndex())))


def check_for_script():
    old = os.environ.get(cs.INDEX_ENV)
    os.environ[cs.INDEX_ENV] = INDEX
    try:
        out = io.StringIO()
        assert cs.resolve_for_script("toy-single", out=out) == SINGLE
        assert out.getvalue() == f"dataset toy-single = {SINGLE}\n"
        out = io.StringIO()
        assert cs.resolve_for_script(SINGLE, out=out) == SINGLE and out.getvalue() == ""
    finally:
        os.environ.pop(cs.INDEX_ENV, None)
        if old is not None:
            os.environ[cs.INDEX_ENV] = old


def check_unreadable():
    def refused(url, start=None, length=None):
        raise bf.FetchError(f"{url} could not be read (Tunnel connection failed: 403 Forbidden).", url=url)

    def missing(url, start=None, length=None):
        raise bf.FetchError(f"{url} could not be read (HTTP 404).", url=url, status=404)

    ix = cs.load_index(fetcher=refused)
    assert str(raises(lambda: ix.search("kidney"))) == (
        "The CartoStore index (https://cartostore.s3.amazonaws.com/metadb/datasets.parquet) could not be read "
        "(Tunnel connection failed: 403 Forbidden): allow the host cartostore.s3.amazonaws.com, or give the "
        "Dataset's s3:// address.")
    ix = cs.load_index("s3://other-bucket/metadb", fetcher=missing)
    assert str(raises(lambda: ix.collections())) == (
        "The CartoStore index (https://other-bucket.s3.amazonaws.com/metadb/collections.parquet) could not be read "
        "(HTTP 404): allow the host other-bucket.s3.amazonaws.com, or give the Dataset's s3:// address.")
    assert ix.close_matches("anything") == []                                      # never an error of its own
    # an address is resolved although the index cannot be read
    assert cs.resolve_dataset(SINGLE, index=ix).address == SINGLE
    assert "could not be read" in str(raises(lambda: cs.resolve_dataset("toy-single", index=ix, registry={})))
    # a folder without the files, a file that is no Parquet file, a form the reader does not know
    e = raises(lambda: cs.load_index(os.path.join(INDEX, "nowhere")).datasets())
    assert "was not found: give --index the folder that holds datasets.parquet and collections.parquet." in str(e)
    served = {"datasets.parquet": b"<html>sign in</html>"}
    ix = cs.load_index(fetcher=lambda url, start=None, length=None: served[url.rsplit("/", 1)[1]])
    assert str(raises(lambda: ix.datasets())) == ("The CartoStore index file datasets.parquet is not a Parquet file "
                                                  "(it does not start with PAR1).")
    with open(os.path.join(INDEX, "..", "other", "zstd.parquet"), "rb") as f:
        served["datasets.parquet"] = f.read()
    had = {k: sys.modules.get(k) for k in ("pyarrow", "pyarrow.parquet")}
    sys.modules["pyarrow"] = sys.modules["pyarrow.parquet"] = None   # as on a machine with no pyarrow
    try:
        ix = cs.load_index(fetcher=lambda url, start=None, length=None: served[url.rsplit("/", 1)[1]])
        said = str(raises(lambda: ix.datasets()))
    finally:
        for k, v in had.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v
    assert said == ("The CartoStore index file datasets.parquet uses ZSTD compression, which this reader does not "
                    "know: install pyarrow (pip install pyarrow) to read it."), said


CHECKS = [check_source, check_search, check_lookup, check_collection_names, check_links, check_resolve,
          check_for_script, check_unreadable]


def main():
    with contextlib.redirect_stderr(sys.stdout):
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
    print(f"PASS tests/test_cartostore.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
