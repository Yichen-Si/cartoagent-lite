#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (dataset search). Transform: author. Needs pyarrow (to write
#   the Parquet files; the tests that read them need the standard library only).
"""Write the made-up CartoStore index the dataset tests read, and the made-up Dataset folders beside it.

index/datasets.parquet, index/collections.parquet
    The columns and types of the real index files (text, lists of text, the structs `size` and `N`), written as the
    real ones are: by pyarrow, Snappy compression, dictionary encoding (RLE_DICTIONARY data pages over a PLAIN
    dictionary page), data pages of version 1, format version 2.6, one row group.
    Datasets: toy-single; toy-multi-a and toy-multi-b (the Samples of the Multi-sample dataset toy-multi); toy-old
    (in a Collection whose name is a '(v0)' near-duplicate); toy-dotplot, toy-regions and toy-bookmark, whose
    addresses are the Dataset folders that the dot plot, region and Bookmark tests already read.
    Collections: toy-coll and its near-duplicate toy-coll-v0, the Multi-sample dataset toy-multi, and twin-1 and
    twin-2, which share one display name. Some descriptions are missing; one `N` struct is missing, one has a
    missing number, one list is empty.
index/expected_rows.json
    What pyarrow reads back from the two files ({file: {columns, rows}}): the test compares the built-in reader
    with it.
other/zstd.parquet, other/pages_v2.parquet, other/plain.parquet
    Three small files of other forms: ZSTD compression (the built-in reader refuses it), data pages of version 2
    with gzip, and no dictionary with no compression (it reads both). other/expected_rows.json as above.
toy-bucket/data/...
    catalog.yaml of toy-single (with its gene count table and one colour table), multi-catalog.yaml of toy-multi
    and the catalog.yaml of its two Samples; catalog.yaml of toy-hexagons (no index row), one model for each way a
    Catalog lists the hexagon file: 'hex' only, 'hex_coarse' + 'hex_fine', all three, 'hex_fine' only, none.

Run: python3 tests/fixtures/cartostore/make_fixture.py   (rewrites everything; needs pyarrow)
"""

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BUCKET = "s3://toy-bucket/data"
IGAN = ("s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/"
        "xenium-human-kidney-igan-bull2024-20260615-sc")


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def dataset(id_, collection, name, tissue, disease, platform, organism, uri, colls, coll_names, n=(1000.0, 12),
            description=None, size=True):
    return {
        "batch": "2026_01", "collection": collection, "id": id_, "name": name, "tissue": tissue, "disease": disease,
        "platform": platform, "organism": organism, "source": "made up", "uri": uri, "yaml": "catalog.yaml",
        "updated": "2026-01-02 03:04:05", "collections": colls, "collection_names": coll_names,
        "size": ({"approx_area": "5000.00", "height": "50.00", "width": "100.00", "xmax": "100.00", "xmin": "0.00",
                  "ymax": "50.00", "ymin": "0.00"} if size else None),
        "N": None if n is None else {"n_count": n[0], "n_genes": n[1]},
        "factors": '[\n  {\n    "display_name": "FICTURE - 3 factors",\n    "alias": false\n  }\n]',
        "backgrounds": '[\n  {\n    "display_name": "Spatial gene expression density map"\n  }\n]',
        "thumbnail": "thumbnail.png", "thumbnail_sm": "thumbnail_sm.webp", "description": description,
        "link": "link", "provider": "S3", "bucket": uri[5:].split("/")[0],
    }


DATASETS = [
    dataset("toy-single", "toy-coll", "Toy kidney section with IgA nephropathy – µm scale", "kidney", "IgAN",
            "Xenium-V1", "Human (Homo sapiens)", f"{BUCKET}/toy-single", ["toy-coll"], ["Toy Kidney Collection"],
            n=(123456.0, 6)),
    dataset("toy-multi-a", "toy-multi", "Toy brain, Sample a", "brain", "normal", "Seq-Scope",
            "Mouse (Mus musculus)", f"{BUCKET}/toy-multi/toy-multi-a", ["toy-multi"], ["Toy Brain Samples"],
            description="Made up: Sample a of two."),
    dataset("toy-multi-b", "toy-multi", "Toy brain, Sample b", "brain", "normal", "Seq-Scope",
            "Mouse (Mus musculus)", f"{BUCKET}/toy-multi/toy-multi-b", ["toy-multi"], ["Toy Brain Samples"],
            description="Made up: Sample b of two.", n=(2000.0, None)),
    dataset("toy-old", "toy-coll-v0", "Toy kidney section, first version", "kidney", "normal", "Xenium-V1",
            "Human (Homo sapiens)", f"{BUCKET}/toy-old", ["toy-coll-v0", "twin-1"],
            ["Toy Kidney Collection (v0)", "Twin Name"], n=None, description="Made up: an older copy."),
    dataset("toy-dotplot", "toy-coll", "The folder the dot plot tests read", "none", "normal", "made-up",
            "none", "s3://example-bucket/toy", [], [], description="Made up."),
    dataset("toy-regions", "toy-coll", "The folder the region tests read", "none", "normal", "made-up",
            "none", "s3://example-bucket/toy-regions", ["toy-coll"], ["Toy Kidney Collection"], size=False),
    dataset("toy-bookmark", "toy-coll", "The folder the Bookmark tests read", "kidney", "IgAN", "Xenium-V1",
            "Human (Homo sapiens)", IGAN, ["toy-coll"], ["Toy Kidney Collection"], description="Made up."),
]


def collection(id_, name, members, multisample=None, description="Made up.", platform="Xenium-V1", tissue="kidney"):
    return {
        "collection": id_, "multisample": multisample, "name": name, "description": description,
        "N_datasets": str(len(members)), "updated": "2026-01-02 03:04:05",
        "organism_info": ["Human (Homo sapiens)"], "organism": "Human (Homo sapiens)",
        "tissue_info": [tissue], "tissue": tissue, "platform_info": [platform], "platform": platform,
        "disease_info": ["IgAN", "normal"], "disease": "Multiple", "source_info": ["made up"], "source": "made up",
        "datasets": members,
    }


COLLECTIONS = [
    collection("toy-coll-v0", "Toy Kidney Collection (v0)", ["toy-old"]),
    collection("toy-coll", "Toy Kidney Collection", ["toy-single", "toy-dotplot", "toy-regions", "toy-bookmark"],
               description=None),
    collection("toy-multi", "Toy Brain Samples", ["toy-multi-a", "toy-multi-b"],
               multisample=f"{BUCKET}/toy-multi/multi-catalog.yaml", platform="Seq-Scope", tissue="brain"),
    collection("twin-1", "Twin Name", ["toy-old"]),
    collection("twin-2", "Twin  name", []),
]

SINGLE_CATALOG = """id: toy-single
title: toy-single
assets:
  sge:
    all: genes_all.pmtiles
    counts: genes_bin_counts.json
  factors:
  - id: t12-f3
    name: t12-f3
    model_id: t12-f3
    decode_id: t12-f3-pixel
    rgb: t12-f3-rgb.tsv
  - id: refmap
    name: refmap
    model_id: refmap
    decode_id: refmap-pixel
    rgb: refmap-rgb.tsv
  - id: seg
    name: seg
    cells_id: seg
    decode_id: seg
    rgb: seg-rgb.tsv
    n_factors: 5
    pmtiles:
      cells: seg-cells.pmtiles
      boundaries: seg-boundaries.pmtiles
  - id: sq016
    name: sq016
    square_id: sq016
    pmtiles:
      boundaries: sq016-boundaries.pmtiles
  - id: plat
    name: plat
    cells_id: plat
    rgb: plat-rgb.tsv
    pmtiles:
      cells: plat-cells.pmtiles
  - id: nocells
    name: nocells
    cells_id: nocells
"""

MULTI_CATALOG = """id: toy-multi
analysis_type: multi-sample
n_samples: 2
samples:
  a: toy-multi-a/catalog.yaml
  b: toy-multi-b/catalog.yaml
assets:
  sge:
    counts: genes_bin_counts.json
  factors:
    t12-f3:
      rgb: t12-f3-rgb.tsv
    refmap:
      rgb: refmap-rgb.tsv
"""

SAMPLE_CATALOG = """id: toy-multi-{k}
title: toy-multi-{k}
assets:
  sge:
    all: genes_all.pmtiles
    counts: genes_bin_counts.json
  factors:
  - id: t12-f3
    name: t12-f3
    model_id: t12-f3
    decode_id: t12-f3-pixel
    rgb: t12-f3-rgb.tsv
    analysis_type: multi-sample
"""

HEXAGONS_CATALOG = """id: toy-hexagons
title: toy-hexagons
assets:
  sge:
    all: genes_all.pmtiles
  factors:
  - id: t12-f4
    model_id: t12-f4
    decode_id: t12-f4-pixel
    pmtiles:
      hex: t12-f4.pmtiles
      raster: t12-f4-raster.pmtiles
  - id: t18-f5
    model_id: t18-f5
    decode_id: t18-f5-p18-a4-r5
    pmtiles:
      hex_coarse: t18-f5.pmtiles
      hex_fine: t18-f5-p18-a4.pmtiles
      raster: t18-f5-p18-a4-r5-pixel-raster.pmtiles
  - id: t18-f6
    model_id: t18-f6
    decode_id: t18-f6-p18-a4-r5
    pmtiles:
      hex_fine: t18-f6-p18-a4.pmtiles
      hex_coarse: t18-f6-coarse.pmtiles
      hex: t18-f6.pmtiles
  - id: t18-f7
    model_id: t18-f7
    decode_id: t18-f7-p18-a4-r5
    pmtiles:
      hex_fine: t18-f7-p18-a4.pmtiles
  - id: t18-f8
    model_id: t18-f8
    decode_id: t18-f8-p18-a4-r5
    pmtiles:
      raster: t18-f8-raster.pmtiles
"""

GENES = [("NPHS1", 120, 1), ("NPHS2", 80, 1), ("UMOD", 900, 2), ("LRP2", 400, 2), ("PTPRC", 15, 3), ("ALB", 0, 3)]


def main():
    import pyarrow as pa
    import pyarrow.parquet as pq
    text, texts = pa.string(), pa.list_(pa.string())
    d_schema = pa.schema(
        [(c, text) for c in ("batch", "collection", "id", "name", "tissue", "disease", "platform", "organism",
                             "source", "uri", "yaml", "updated")]
        + [("collections", texts), ("collection_names", texts),
           ("size", pa.struct([(k, text) for k in ("approx_area", "height", "width", "xmax", "xmin", "ymax",
                                                   "ymin")])),
           ("N", pa.struct([("n_count", pa.float64()), ("n_genes", pa.int64())]))]
        + [(c, text) for c in ("factors", "backgrounds", "thumbnail", "thumbnail_sm", "description", "link",
                               "provider", "bucket")])
    c_schema = pa.schema(
        [(c, text) for c in ("collection", "multisample", "name", "description", "N_datasets", "updated")]
        + [("organism_info", texts), ("organism", text), ("tissue_info", texts), ("tissue", text),
           ("platform_info", texts), ("platform", text), ("disease_info", texts), ("disease", text),
           ("source_info", texts), ("source", text), ("datasets", texts)])
    # the settings of the real files: Snappy, dictionary encoding, version 1 data pages, format version 2.6
    real = dict(compression="snappy", use_dictionary=True, data_page_version="1.0", version="2.6",
                write_statistics=True)
    index = os.path.join(HERE, "index")
    os.makedirs(index, exist_ok=True)
    expected = {}
    for name, rows, schema in (("datasets.parquet", DATASETS, d_schema), ("collections.parquet", COLLECTIONS,
                                                                           c_schema)):
        path = os.path.join(index, name)
        pq.write_table(pa.Table.from_pylist(rows, schema=schema), path, **real)
        t = pq.read_table(path)
        expected[name] = {"columns": t.column_names, "rows": t.to_pylist()}
    write(os.path.join(index, "expected_rows.json"), json.dumps(expected, ensure_ascii=False, indent=1) + "\n")

    other = os.path.join(HERE, "other")
    os.makedirs(other, exist_ok=True)
    small = pa.table({
        "word": pa.array(["a", None, "µm", ""], text),
        "flag": pa.array([True, False, None, True], pa.bool_()),
        "n": pa.array([1, None, -3, 2 ** 40], pa.int64()),
        "small": pa.array([None, 7, -7, 0], pa.int32()),
        "x": pa.array([0.5, None, -2.25, 1e300], pa.float64()),
        "words": pa.array([["a", None], [], None, ["b"]], texts),
        "pair": pa.array([{"k": "v", "n": 1}, None, {"k": None, "n": None}, {"k": "", "n": 0}],
                         pa.struct([("k", text), ("n", pa.int64())])),
    })
    expected = {}
    for name, kw in (("zstd.parquet", dict(compression="zstd")),
                     ("pages_v2.parquet", dict(compression="gzip", data_page_version="2.0")),
                     ("plain.parquet", dict(compression="none", use_dictionary=False))):
        path = os.path.join(other, name)
        pq.write_table(small, path, **kw)
        t = pq.read_table(path)
        expected[name] = {"columns": t.column_names, "rows": t.to_pylist()}
    write(os.path.join(other, "expected_rows.json"), json.dumps(expected, ensure_ascii=False, indent=1) + "\n")

    data = os.path.join(HERE, "toy-bucket", "data")
    single = os.path.join(data, "toy-single")
    write(os.path.join(single, "catalog.yaml"), SINGLE_CATALOG)
    write(os.path.join(single, "genes_bin_counts.json"),
          json.dumps([{"gene": g, "count": c, "bin": b} for g, c, b in GENES]) + "\n")
    write(os.path.join(single, "refmap-rgb.tsv"),
          "Name\tColor_index\tR\tG\tB\n" + "".join(f"{i}\t{i}\t0.{i}\t0.5\t0.5\n" for i in range(4)))
    multi = os.path.join(data, "toy-multi")
    write(os.path.join(multi, "multi-catalog.yaml"), MULTI_CATALOG)
    for k in "ab":
        write(os.path.join(multi, f"toy-multi-{k}", "catalog.yaml"), SAMPLE_CATALOG.format(k=k))
    write(os.path.join(data, "toy-hexagons", "catalog.yaml"), HEXAGONS_CATALOG)
    print(f"wrote {HERE}")


if __name__ == "__main__":
    main()
