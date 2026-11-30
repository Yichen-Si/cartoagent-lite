# Provenance: extracted 2026-08-10 from earlier analysis code by the same author (not distributed).
#   Transform: adapt (transform-minimal).
#   Changes vs the original: module-level script wrapped into build_roi_json() /
#   convert() / main() so the module is importable; catalog_id and zoom may now
#   come from the cartoagent_lite.catalogs registry (--dataset/--catalogs) with
#   explicit --catalog-id/--zoom overriding (bare --catalog-id invocations
#   behave exactly as before, incl. the zoom-18 fallback); inner output file
#   handle renamed out_f (the original shadowed the reader handle f — behavior
#   identical); --catalog-id help text corrected (the original misdescribed it as a
#   column name). Conversion logic unchanged except the ring-closure /
#   short-vertex-list / duplicate-id guards the sibling reader of the same
#   producer already carried (see the fix rows in PROVENANCE.tsv).
"""Convert the rows of a polygon table (`pmtiles_read.py polygons`, the table `pmpoint export-polygon` wrote)
into CartoScope-native ROI JSON files.

Writes one .geojson file per ROI id in CartoScope's per-ROI upload format:
{catalogId, expectedLoadingOption, zoomLevel, title, color,
 geometry: Feature wrapping a MultiPolygon with coordinates [[vertices]]}.

Usage:
  # Explicit catalog id (zoom defaults to 18):
  python3 -m cartoagent_lite.roi_convert --tsv boundaries.tsv --outdir rois/ \\
    --catalog-id <catalog-id>

  # Catalog id + zoom from the registry:
  python3 -m cartoagent_lite.roi_convert --tsv boundaries.tsv --outdir rois/ \\
    --dataset <catalog-name>
"""

import argparse
import datetime
import gzip
import json
import os
import sys

if __package__ in (None, ""):  # direct script invocation: put repo root on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite.catalogs import get_catalog
from cartoagent_lite.roi_annotate import polygon_area


def flexopen(filename, mode='rt'):
    """Open a file with gzip support."""
    if filename.endswith('.gz'):
        return gzip.open(filename, mode)
    else:
        return open(filename, mode)


def custom_log(message):
    timestamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] {message}", file=sys.stderr)


def build_roi_json(catalog_id, title, vertices, color, zoom):
    """Build CartoScope's native single-ROI JSON (the per-file upload format)."""
    return {
        "catalogId": catalog_id,
        "expectedLoadingOption": "all",
        "zoomLevel": zoom,
        "title": title,
        "color": color,
        "geometry": {
            "type": "Feature",
            "properties": {},
            "geometry": {
                "type": "MultiPolygon",
                "coordinates": [[vertices]],
            },
        },
    }


def convert(tsv_path, outdir, catalog_id, prefix="roi_", col_id="cell_id",
            col_vertices="Vertices", color="#BBBBBB", zoom=18):
    """Convert TSV rows into CartoScope ROI .geojson files, one file per ROI id.

    Same guarantees as the sibling reader of this producer
    (xr_boundaries.parse_boundaries_tsv), which the original script lacked: rings
    are closed (valid GeoJSON), rows with fewer than 3 vertices are skipped and
    counted (they cannot form a LinearRing — `[]` serializes as an invalid
    `[[[]]]` that can fail a whole upload batch, and 1-2 vertex rows serialize
    as a ring with no area), and duplicate ids keep the largest polygon instead
    of letting the last boundary fragment overwrite the file.

    Returns the number of files written.
    """
    ## create output directory if it doesn't exist
    os.makedirs(outdir, exist_ok=True)

    nrows = 0
    skipped = 0
    best = {}
    with flexopen(tsv_path) as f:
        header = f.readline().rstrip().split("\t")
        col_id_idx = header.index(col_id)
        col_vertices_idx = header.index(col_vertices)
        row_num = 1
        for line in f:
            row_num += 1
            toks = line.rstrip().split("\t")
            try:
                # TSV field contains JSON text, so parse from string.
                vertices = json.loads(toks[col_vertices_idx])
            except json.JSONDecodeError as e:
                raise ValueError(
                    f"Invalid JSON in column '{col_vertices}' at line {row_num}: {e.msg}"
                ) from e
            ## fewer than 3 DISTINCT vertices cannot form a LinearRing, and the
            ## raw length is the wrong floor when input may arrive closed:
            ## [A, B, A] is 3 rows but 2 positions, and a 1-vertex row written
            ## closed "closes" against itself — both slip a len() check and get
            ## emitted as <4-position rings (RFC 7946 requires 4)
            try:
                distinct = len({tuple(v) for v in vertices})
            except TypeError as e:
                raise ValueError(
                    f"Column '{col_vertices}' at line {row_num} is not a list "
                    f"of [x, y] pairs: {e}"
                ) from e
            if distinct < 3:
                skipped += 1
                continue
            ## close the ring (first == last) for valid GeoJSON
            if vertices[0] != vertices[-1]:
                vertices.append(vertices[0])
            nrows += 1
            ## the table can hold several boundary fragments per id; keep the largest
            roi_id = toks[col_id_idx]
            area = polygon_area(vertices)
            if roi_id not in best or area > best[roi_id][1]:
                best[roi_id] = (vertices, area)

    if skipped:
        print(
            f"Warning: skipped {skipped} row(s) with fewer than 3 distinct vertices in "
            f"'{col_vertices}' (cannot form a LinearRing)",
            file=sys.stderr,
        )
    if len(best) < nrows:
        print(
            f"  Deduplicated: {nrows} → {len(best)} ROIs "
            f"({nrows - len(best)} duplicate {col_id}s removed, largest kept)",
            file=sys.stderr,
        )

    nfiles = 0
    for roi_id, (vertices, _area) in best.items():
        ## construct json output
        out_json = build_roi_json(catalog_id, prefix + roi_id, vertices, color, zoom)
        ## write output file
        out_path = os.path.join(outdir, f"{prefix}{roi_id}.geojson")
        with open(out_path, "w") as out_f:
            json.dump(out_json, out_f)
        nfiles += 1
        if nfiles % 100 == 0:
            custom_log(f"Processed {nfiles} cells...")
    return nfiles


def main():
    parser = argparse.ArgumentParser(
        prog="roi_convert", description="Convert polygons to ROIs")
    parser.add_argument("--tsv", type=str, required=True, help="Input polygon table (pmtiles_read.py polygons)")
    parser.add_argument("--outdir", type=str, required=True, help="Output directory for ROI files")
    parser.add_argument("--prefix", type=str, default="roi_", help="Prefix for output ROI files")
    parser.add_argument("--col-id", type=str, default="cell_id", help="Column name for ROI ID")
    parser.add_argument("--col-vertices", type=str, default="Vertices", help="Column name for polygon vertices")
    parser.add_argument("--color", type=str, default="#BBBBBB", help="Color for ROIs in hex format (e.g., #RRGGBB)")
    parser.add_argument("--catalog-id", type=str, default=None,
                        help="Catalog ID to embed in each ROI file (default: from --dataset via the registry)")
    parser.add_argument("--dataset", type=str, default=None,
                        help="Catalog name in the registry supplying catalog_id and zoom")
    parser.add_argument("--catalogs", type=str, default=None,
                        help="Path to catalogs.json (default: CARTOAGENT_LITE_CATALOGS env, then repo data/catalogs.json)")
    parser.add_argument("--zoom", type=int, default=None,
                        help="Zoom level for ROI file (default: catalog zoom if --dataset given, else 18)")

    args = parser.parse_args()

    catalog_id = args.catalog_id
    zoom = args.zoom
    if args.dataset:
        try:
            cfg = get_catalog(args.dataset, args.catalogs)
        except (KeyError, ValueError, OSError) as e:
            parser.error(str(e))
        if catalog_id is None:
            catalog_id = cfg["catalog_id"]
        if zoom is None:
            zoom = cfg["zoom"]
    if catalog_id is None:
        parser.error("--catalog-id is required (or supply --dataset to take it from the registry)")
    if zoom is None:
        zoom = 18

    convert(
        args.tsv, args.outdir, catalog_id,
        prefix=args.prefix, col_id=args.col_id, col_vertices=args.col_vertices,
        color=args.color, zoom=zoom,
    )


if __name__ == "__main__":
    main()
