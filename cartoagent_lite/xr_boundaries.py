# Provenance: extracted 2026-08-10 from earlier analysis code by the same author (not distributed).
#   Transform: adapt (transform-minimal).
#   Changes vs the original: imports repointed to
#   cartoagent_lite.roi_annotate (pmpoint.py until 2026-11-30) + cartoagent_lite.catalogs (registry); CLI gains --catalogs /
#   --zoom / --pmpoint-bin; --dataset choices= replaced by post-parse
#   validation; zoom now flows from the catalog (with --zoom override) into
#   run_pmpoint_export_polygon and cell_to_cartoscope_roi (the original pinned 18
#   via a default argument). Ring auto-closure and duplicate-cell_id
#   dedup-by-largest preserved exactly; the --within-roi / --exclude-rois
#   filters keep the original's geometry math but fail loud where the original
#   silently no-op'd the filter (see the fix rows in PROVENANCE.tsv).
#   2026-11-30: the cell outlines are read with cartoagent_lite.pmtiles_read (Python) instead of
#   `pmpoint export-polygon`; the table has the same bytes, so the ROI files are the same. --pmpoint-bin is
#   still accepted and ignored with a note.
"""
Extract Xenium Ranger cell segmentation boundaries and convert to CartoScope ROIs.

Reads the pre-segmented cell boundaries of a deployed Dataset from its pmtiles file over https
(cartoagent_lite.pmtiles_read, Python and numpy; no outside program), then converts them into
CartoScope-uploadable GeoJSON ROI files.

Supports spatial filtering:
  --within-roi : keep only XR cells whose centroid falls inside a named parent ROI
  --exclude-rois : remove XR cells that overlap with already-drawn manual ROIs

Factor annotation is handled separately by cartoagent_lite.roi_annotate — this module
focuses solely on boundary extraction, spatial filtering, and GeoJSON
conversion.

Workflow:
  1. Specify a region (GeoJSON polygon or bounding box coordinates)
  2. pmtiles_read.polygon_table writes all XR cell boundaries in that region as a table
     (the same table `pmpoint export-polygon --write-vertices` writes)
  3. Filter: keep cells within parent ROI, exclude cells overlapping existing ROIs
  4. Output: individual .geojson files for CartoScope upload, or a FeatureCollection

Usage:
  # Basic: extract XR boundaries in a region
  python3 -m cartoagent_lite.xr_boundaries \\
    --region-geojson region.geojson \\
    --dataset <catalog-name> \\
    --output xr_boundaries.geojson

  # Within a named ROI, excluding existing manual ROIs:
  python3 -m cartoagent_lite.xr_boundaries \\
    --region-geojson region.geojson \\
    --dataset <catalog-name> \\
    --within-roi parent_roi.geojson \\
    --exclude-rois roi_geometries_all.geojson \\
    --output xr_novel_cells.geojson

  # Bounding box coordinates (EPSG:3857):
  python3 -m cartoagent_lite.xr_boundaries \\
    --bbox <xmin>,<ymin>,<xmax>,<ymax> \\
    --dataset <catalog-name> \\
    --output xr_boundaries.geojson

  # Individual CartoScope-uploadable files:
  python3 -m cartoagent_lite.xr_boundaries \\
    --region-geojson region.geojson \\
    --dataset <catalog-name> \\
    --output-dir xr_rois/ \\
    --prefix XR_ --color "#FF6600"
"""

import argparse
import gzip
import json
import os
import sys
import tempfile
from collections import defaultdict

if __package__ in (None, ""):  # direct script invocation: put repo root on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite.catalogs import load_catalogs
from cartoagent_lite.roi_annotate import (
    load_roi_geojson,
    point_in_polygon,
    polygon_area,
)


# ── Boundary export ─────────────────────────────────────────────────────────

class ExportError(RuntimeError):
    """A stop with one sentence for the user (the boundary file could not be read or written)."""


BOUNDARIES_FILE = "xeniumranger-boundaries.pmtiles"


def dataset_base(dataset_cfg):
    """Where the Dataset's files are: its http_base, else its s3_base (read over https without an account)."""
    base = dataset_cfg.get("http_base") or dataset_cfg.get("s3_base")
    if not base:
        raise SystemExit(f"Catalog '{dataset_cfg.get('catalog_id', '?')}' has no http_base or s3_base, "
                         "so its cell outlines cannot be read.")
    return base.rstrip("/")


def export_boundaries(base, region_geojson_path, output_tsv_path, zoom):
    """Write the cell outlines of `{base}/xeniumranger-boundaries.pmtiles` inside the region file as a table:
    X, Y, Vertices, cell_id, topK, one row per stored outline (the bytes `pmpoint export-polygon --polygon REGION
    --zoom Z --write-vertices` writes). A name ending in .gz is written with gzip. Returns the counts of
    pmtiles_read.polygon_table; a read that fails is an ExportError with one sentence."""
    from cartoagent_lite import pmtiles_read   # numpy is needed only here
    try:
        res = pmtiles_read.polygon_table(f"{base}/{BOUNDARIES_FILE}", output_tsv_path,
                                         roi_file=region_geojson_path, zoom=zoom, vertices=True)
    except pmtiles_read.TilesError as e:
        raise ExportError(str(e)) from None
    print(f"  {res['rows']} outlines from {res['tiles']} tiles at zoom {res['zoom']} "
          f"({res['bytes_read']} bytes read in {res['requests']} request(s))", file=sys.stderr)
    return res


# ── Boundary parsing ────────────────────────────────────────────────────────

def parse_boundaries_tsv(tsv_path):
    """Parse the boundary table (export_boundaries, or `pmpoint export-polygon --write-vertices`) into cell
    boundary records. An empty file (nothing in the region) gives no cells.

    Returns list of dicts: {cell_id, centroid_x, centroid_y, vertices, topK, area}
    """
    cells = []
    opener = gzip.open if tsv_path.endswith(".gz") else open
    with opener(tsv_path, "rt") as f:
        first = f.readline()
        if not first.strip():
            return cells
        header = first.strip().split("\t")
        x_idx = header.index("X")
        y_idx = header.index("Y")
        cell_id_idx = header.index("cell_id")
        vertices_idx = header.index("Vertices")
        topk_idx = header.index("topK") if "topK" in header else None

        skipped = 0
        for line in f:
            parts = line.rstrip("\n").split("\t")
            vertices = json.loads(parts[vertices_idx])
            # Fewer than 3 DISTINCT vertices cannot form a LinearRing: []
            # serializes as Polygon [[]] and a 1-2 position ring has no area —
            # invalid GeoJSON that can fail a whole upload batch. The raw length
            # is the wrong floor for input that may arrive closed: [A, B, A] is
            # 3 rows but 2 positions, and a 1-vertex row written closed "closes"
            # against itself. Skip, count, warn.
            try:
                distinct = len({tuple(v) for v in vertices})
            except TypeError as e:
                raise ValueError(
                    f"cell {parts[cell_id_idx]!r}: Vertices is not a list of "
                    f"[x, y] pairs: {e}"
                ) from e
            if distinct < 3:
                skipped += 1
                continue
            # Ensure ring is closed (first == last) for valid GeoJSON
            if vertices[0] != vertices[-1]:
                vertices.append(vertices[0])
            cells.append({
                "cell_id": parts[cell_id_idx],
                "centroid_x": float(parts[x_idx]),
                "centroid_y": float(parts[y_idx]),
                "vertices": vertices,
                "topK": int(parts[topk_idx]) if topk_idx is not None and parts[topk_idx] != "NA" else None,
                "area": polygon_area(vertices),
            })

    if skipped:
        print(
            f"Warning: skipped {skipped} cell(s) with fewer than 3 distinct "
            "boundary vertices (cannot form a LinearRing)",
            file=sys.stderr,
        )

    # Deduplicate: keep largest polygon per cell_id
    # (a cell that reaches into several tiles has one row per tile)
    n_before = len(cells)
    best = {}
    for cell in cells:
        cid = cell["cell_id"]
        if cid not in best or cell["area"] > best[cid]["area"]:
            best[cid] = cell
    cells = list(best.values())
    if len(cells) < n_before:
        print(
            f"  Deduplicated: {n_before} → {len(cells)} cells "
            f"({n_before - len(cells)} duplicate cell_ids removed)",
            file=sys.stderr,
        )

    return cells


# ── Spatial filtering ───────────────────────────────────────────────────────

def filter_cells_within_roi(cells, within_geojson_path):
    """Keep only cells whose centroid falls inside the parent ROI polygon(s).

    The within-ROI GeoJSON can be a FeatureCollection (every feature counts —
    a cell inside any of them is kept), a single Feature, or a bare geometry.
    Supports hole-free Polygon and MultiPolygon geometries; a polygon carrying
    interior rings (holes) raises rather than test the exterior ring alone.
    """
    with open(within_geojson_path) as f:
        data = json.load(f)

    if data.get("type") == "FeatureCollection":
        # Reading features[0] alone silently ignored the rest of the parent ROI
        # (and IndexError'd on an empty collection).
        if not data["features"]:
            raise ValueError(
                f"--within-roi {within_geojson_path}: FeatureCollection has no "
                "features, so there is no parent ROI to filter against."
            )
        geoms = [feat["geometry"] for feat in data["features"]]
    elif data.get("type") == "Feature":
        geoms = [data["geometry"]]
    else:
        geoms = [data]

    rings = []
    for geom in geoms:
        if geom["type"] == "MultiPolygon":
            polys = geom["coordinates"]
        elif geom["type"] == "Polygon":
            polys = [geom["coordinates"]]
        else:
            # Returning every cell here was a silent no-op of the filter the
            # user asked for.
            raise ValueError(
                f"--within-roi {within_geojson_path}: unsupported geometry type "
                f"'{geom['type']}' (supported: Polygon, MultiPolygon) — the "
                "within-ROI filter cannot be applied."
            )
        for poly in polys:
            # Rings after the first are interior rings (holes): a cell inside a
            # hole is OUTSIDE the parent ROI, but testing poly[0] alone would
            # silently keep it as "within".
            if len(poly) > 1:
                raise ValueError(
                    f"--within-roi {within_geojson_path}: polygon has "
                    f"{len(poly) - 1} interior ring(s) (holes). This filter "
                    "tests the exterior ring only, so cells inside a hole would "
                    "be kept as 'within'. Exterior-minus-holes is not "
                    "implemented — supply hole-free polygon(s)."
                )
            rings.append(poly[0])

    kept = []
    for cell in cells:
        cx, cy = cell["centroid_x"], cell["centroid_y"]
        for ring in rings:
            if point_in_polygon(cx, cy, ring):
                kept.append(cell)
                break

    print(
        f"  Within-ROI filter: {len(kept)}/{len(cells)} cells retained",
        file=sys.stderr,
    )
    return kept


PROFILE_MODULE = "xr_boundaries"


def exclude_distance(profile=None):
    """The declared profile's xr_boundaries.exclude_distance (dataset coordinate units). No profile / no key ->
    profiles.ProfileRequired: the overlap filter has no default distance (the former 15.0 was set on the P1 pup)."""
    from cartoagent_lite import profiles
    return float(profiles.load(profile).get(PROFILE_MODULE, "exclude_distance"))


def filter_cells_exclude_existing(cells, exclude_geojson_path, distance_threshold=None, profile=None):
    """Remove cells that overlap with existing manual ROIs.

    A cell is considered overlapping if its centroid is within
    distance_threshold dataset coordinate units (µm on Xenium) of any existing
    ROI centroid. Uses grid-based spatial index for efficiency.

    distance_threshold: explicit, else the profile's
    xr_boundaries.exclude_distance; neither refuses (profiles.ProfileRequired).
    The pup profile's 15 units matches the pup concordance analysis
    (92.9% match rate at this threshold, centroid distance median 1.76).
    """
    if distance_threshold is None:
        distance_threshold = exclude_distance(profile)
    existing_rois = load_roi_geojson(exclude_geojson_path)
    if not existing_rois:
        # The filter was asked for explicitly; keeping every cell would look
        # like "nothing overlapped" instead of "nothing was compared".
        raise SystemExit(
            f"--exclude-rois {exclude_geojson_path} yielded 0 usable ROIs, so no "
            "cell could be excluded. Check the file (supported: Polygon / "
            "single-ring MultiPolygon features)."
        )

    grid_size = distance_threshold * 2
    roi_grid = defaultdict(list)
    for roi in existing_rois:
        cx, cy = roi["centroid"]
        gx, gy = int(cx / grid_size), int(cy / grid_size)
        roi_grid[(gx, gy)].append((cx, cy))

    kept = []
    excluded = 0
    for cell in cells:
        cx, cy = cell["centroid_x"], cell["centroid_y"]
        gx, gy = int(cx / grid_size), int(cy / grid_size)

        is_overlap = False
        for dgx in range(-1, 2):
            for dgy in range(-1, 2):
                for rcx, rcy in roi_grid.get((gx + dgx, gy + dgy), []):
                    dist = ((cx - rcx) ** 2 + (cy - rcy) ** 2) ** 0.5
                    if dist < distance_threshold:
                        is_overlap = True
                        break
                if is_overlap:
                    break
            if is_overlap:
                break

        if is_overlap:
            excluded += 1
        else:
            kept.append(cell)

    print(
        f"  Exclude-ROIs filter: {len(kept)}/{len(cells)} cells retained "
        f"({excluded} excluded, {len(existing_rois)} existing ROIs, "
        f"threshold={distance_threshold} units)",
        file=sys.stderr,
    )
    return kept


# ── GeoJSON conversion ──────────────────────────────────────────────────────

def write_empty_result(output, output_dir):
    """A zero-cell run still writes its artifact: downstream must be able to
    tell 'ran, found nothing' (empty FeatureCollection / empty dir) from
    'never ran' (absent path) — exiting 0 with no output conflates the two."""
    if output:
        with open(output, "w") as f:
            json.dump({"type": "FeatureCollection", "features": []}, f)
        print(f"Wrote empty FeatureCollection to {output}", file=sys.stderr)
    else:
        os.makedirs(output_dir, exist_ok=True)
        print(f"Wrote 0 ROI files to {output_dir}/", file=sys.stderr)


def cells_to_feature_collection(cells):
    """Convert cell boundaries to a GeoJSON FeatureCollection."""
    features = []
    for cell in cells:
        props = {
            "title": cell["cell_id"],
            "cell_id": cell["cell_id"],
            "centroid_x": cell["centroid_x"],
            "centroid_y": cell["centroid_y"],
            "area": cell["area"],
        }
        if cell["topK"] is not None:
            props["topK"] = cell["topK"]

        features.append({
            "type": "Feature",
            "properties": props,
            "geometry": {
                "type": "Polygon",
                "coordinates": [cell["vertices"]],
            },
        })

    return {"type": "FeatureCollection", "features": features}


def cell_to_cartoscope_roi(cell, catalog_id, prefix="XR_", color="#BBBBBB", *, zoom):
    """Convert a single cell to CartoScope's native per-ROI upload format. zoom: the catalog's pmtiles zoom (required; the
    former default 18 was the pup catalog's)."""
    return {
        "catalogId": catalog_id,
        "expectedLoadingOption": "all",
        "zoomLevel": zoom,
        "title": f"{prefix}{cell['cell_id']}",
        "color": color,
        "geometry": {
            "type": "Feature",
            "properties": {},
            "geometry": {
                "type": "MultiPolygon",
                "coordinates": [[cell["vertices"]]],
            },
        },
    }


# ── Region helpers ──────────────────────────────────────────────────────────

def bbox_to_geojson(xmin, ymin, xmax, ymax):
    """Create a bounding box GeoJSON polygon."""
    return {
        "type": "FeatureCollection",
        "features": [{
            "type": "Feature",
            "properties": {"name": "extraction_region"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[
                    [xmin, ymin], [xmax, ymin], [xmax, ymax],
                    [xmin, ymax], [xmin, ymin],
                ]],
            },
        }],
    }


# ── CLI ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Extract XR cell segmentation boundaries as CartoScope ROIs",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # Region specification (one required)
    region = parser.add_mutually_exclusive_group(required=True)
    region.add_argument(
        "--region-geojson",
        help="GeoJSON file defining the extraction region",
    )
    region.add_argument(
        "--bbox",
        help="Bounding box as xmin,ymin,xmax,ymax (EPSG:3857 coords)",
    )

    parser.add_argument(
        "--dataset", required=True,
        help="Catalog name from the registry (see --catalogs)",
    )
    parser.add_argument(
        "--catalogs", default=None,
        help="Path to catalogs.json (default: CARTOAGENT_LITE_CATALOGS env, then repo data/catalogs.json)",
    )
    parser.add_argument(
        "--zoom", type=int, default=None,
        help="Override the catalog's zoom level",
    )
    parser.add_argument(
        "--pmpoint-bin", default=None,
        help="no longer used: the outlines are read in Python (accepted for one release, then removed)",
    )

    # Output (one required)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument(
        "--output",
        help="Output GeoJSON FeatureCollection path",
    )
    output.add_argument(
        "--output-dir",
        help="Output directory for individual CartoScope ROI files",
    )

    parser.add_argument(
        "--boundary-cache", default=None,
        help="Cache path for boundary extraction (reuse across runs)",
    )

    # Spatial filtering
    parser.add_argument(
        "--within-roi",
        help="GeoJSON polygon(s) — keep only XR cells whose centroid is inside "
             "(every feature of a FeatureCollection counts)",
    )
    parser.add_argument(
        "--exclude-rois",
        help="GeoJSON FeatureCollection of existing ROIs — exclude overlapping XR cells",
    )
    parser.add_argument(
        "--exclude-distance", type=float, default=None,
        help="Centroid distance threshold for overlap exclusion, dataset coordinate units (default: the profile's "
             "xr_boundaries.exclude_distance; needed only with --exclude-rois)",
    )
    from cartoagent_lite import profiles
    profiles.add_cli_arg(parser)

    # ROI formatting
    parser.add_argument(
        "--prefix", default="XR_",
        help="Prefix for ROI titles (default: XR_)",
    )
    parser.add_argument(
        "--color", default="#BBBBBB",
        help="ROI color in hex (default: #BBBBBB)",
    )

    args = parser.parse_args()

    catalogs = load_catalogs(args.catalogs)
    if args.dataset not in catalogs:
        parser.error(
            f"Dataset '{args.dataset}' not in registry. "
            f"Available: {', '.join(sorted(catalogs))}"
        )
    dataset_cfg = catalogs[args.dataset]
    zoom = args.zoom if args.zoom is not None else dataset_cfg["zoom"]
    if args.pmpoint_bin:
        print("Note: --pmpoint-bin is no longer used; the cell outlines are read in Python.", file=sys.stderr)
    # Read the profile value before any extraction (a missing one refuses now, not after the export). Only the
    # overlap filter needs it: a run without --exclude-rois needs no profile.
    dist = None
    if args.exclude_rois:
        dist = args.exclude_distance if args.exclude_distance is not None else exclude_distance(args.profile)

    # Track temp files for cleanup
    tmp_files = []

    # 1. Prepare region GeoJSON
    if args.bbox:
        parts = [float(x) for x in args.bbox.split(",")]
        if len(parts) != 4:
            parser.error("--bbox must be xmin,ymin,xmax,ymax")
        region_geojson = bbox_to_geojson(*parts)
        tmp = tempfile.NamedTemporaryFile(
            mode="w", suffix=".geojson", delete=False,
        )
        json.dump(region_geojson, tmp)
        tmp.close()
        region_path = tmp.name
        tmp_files.append(region_path)
    else:
        region_path = args.region_geojson

    try:
        # 2. Extract XR boundaries
        if args.boundary_cache and os.path.exists(args.boundary_cache):
            print(f"Using cached boundaries: {args.boundary_cache}", file=sys.stderr)
            boundary_path = args.boundary_cache
        else:
            if args.boundary_cache:
                boundary_path = args.boundary_cache
            else:
                tmp = tempfile.NamedTemporaryFile(
                    suffix=".tsv.gz", delete=False,
                )
                tmp.close()
                boundary_path = tmp.name
                tmp_files.append(boundary_path)
            print(f"Extracting XR boundaries from {args.dataset} dataset...", file=sys.stderr)
            part = boundary_path + ".part" + (".gz" if boundary_path.endswith(".gz") else "")
            try:
                export_boundaries(dataset_base(dataset_cfg), region_path, part, zoom)
                os.replace(part, boundary_path)
            except ExportError as e:
                raise SystemExit(f"error: {e}") from None
            finally:
                if os.path.exists(part):
                    os.unlink(part)

        # 3. Parse boundaries
        print("Parsing cell boundaries...", file=sys.stderr)
        cells = parse_boundaries_tsv(boundary_path)
        print(f"  {len(cells)} cells extracted", file=sys.stderr)

        if not cells:
            print("No cells found in region.", file=sys.stderr)
            write_empty_result(args.output, args.output_dir)
            return

        # 3b. Spatial filtering
        if args.within_roi:
            cells = filter_cells_within_roi(cells, args.within_roi)
        if args.exclude_rois:
            cells = filter_cells_exclude_existing(
                cells, args.exclude_rois, distance_threshold=dist,
            )

        if not cells:
            print("No cells remaining after filtering.", file=sys.stderr)
            write_empty_result(args.output, args.output_dir)
            return

        print(f"  {len(cells)} cells after filtering", file=sys.stderr)

        # 4. Write output
        if args.output:
            fc = cells_to_feature_collection(cells)
            with open(args.output, "w") as f:
                json.dump(fc, f)
            size_kb = os.path.getsize(args.output) / 1024
            print(
                f"Wrote {len(cells)} cells to {args.output} ({size_kb:.1f} KB)",
                file=sys.stderr,
            )
        else:
            os.makedirs(args.output_dir, exist_ok=True)
            for cell in cells:
                roi = cell_to_cartoscope_roi(
                    cell, dataset_cfg["catalog_id"],
                    prefix=args.prefix, color=args.color, zoom=zoom,
                )
                path = os.path.join(
                    args.output_dir, f"{args.prefix}{cell['cell_id']}.geojson",
                )
                with open(path, "w") as f:
                    json.dump(roi, f)
            print(
                f"Wrote {len(cells)} ROI files to {args.output_dir}/",
                file=sys.stderr,
            )

        print("Done!", file=sys.stderr)

    finally:
        for path in tmp_files:
            try:
                os.unlink(path)
            except OSError:
                pass


if __name__ == "__main__":
    main()
