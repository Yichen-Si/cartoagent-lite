# Provenance: extracted 2026-08-10 from earlier analysis code by the same author (not distributed).
#   Transform: adapt (transform-minimal).
#   Changes vs the original: DATASETS/ZOOM module globals replaced by the
#   cartoagent_lite.catalogs registry; zoom is per-call (catalog value
#   with --zoom override); CLI --dataset choices= replaced by post-parse
#   validation (registry is resolved at runtime); docstring/help genericized.
#   Core logic (geometry, ROI assignment, alias handling, output formatting) unchanged.
#   2026-11-30: renamed from pmpoint.py. The molecules are read with punkst (cartoagent_lite.punkst_run), or
#   with cartoagent_lite.pmtiles_read where punkst gives no labels; pmpoint is no longer called, and the alias
#   table is fetched with urllib, not curl. See PROVENANCE.tsv.
"""
roi_annotate — per-ROI factor composition and gene counts of a deployed Dataset.

Each molecule of a Dataset's genes_all.pmtiles carries, for every factor model
published for that catalog, the factor it is assigned to (K1 column) and the
posterior probability (P1 column). This script counts factor assignments per ROI
directly — the numbers of CartoScope's Factor View, computed headlessly.

Datasets and factor models come from the catalogs registry
(cartoagent_lite.catalogs): explicit --catalogs path > CARTOAGENT_LITE_CATALOGS env >
repo-default data/catalogs.json.

Workflow:
  1. Export ROI GeoJSON from CartoScope (cartoscope-roi-geojson skill) or
     build the polygons headlessly
  2. Read the molecules within the ROI bounding box (export_molecules: punkst,
     found as cartoagent_lite.punkst_run says; Python where punkst gives no labels)
  3. Assign molecules to ROIs via point-in-polygon
  4. Count factor assignments per ROI (from the K1 column)
  5. Output factor composition + gene enrichment per ROI

Usage:
  # Single factor model:
  python3 cartoagent_lite/roi_annotate.py \\
    --roi-geojson rois.geojson \\
    --dataset <catalog-name> \\
    --factor-model <model-id> \\
    --output annotations.tsv

  # Compare two factorizations on the same ROIs:
  python3 cartoagent_lite/roi_annotate.py \\
    --roi-geojson rois.geojson \\
    --dataset <catalog-name> \\
    --factor-model <model-id-1> <model-id-2> \\
    --output annotations_multi.tsv
"""

import argparse
import gzip
import json
import os
import shutil
import sys
import tempfile
from collections import Counter, defaultdict

if __package__ in (None, ""):  # direct script invocation: put repo root on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite.catalogs import load_catalogs

# ── Geometry helpers ─────────────────────────────────────────────────────────

def point_in_polygon(px, py, polygon):
    """Ray-casting point-in-polygon test."""
    n = len(polygon)
    inside = False
    j = n - 1
    for i in range(n):
        xi, yi = polygon[i]
        xj, yj = polygon[j]
        if ((yi > py) != (yj > py)) and (
            px < (xj - xi) * (py - yi) / (yj - yi) + xi
        ):
            inside = not inside
        j = i
    return inside


def polygon_centroid(coords):
    """Mean of the ring's vertices — NOT the area centroid.

    A closed ring repeats its first vertex last, and that duplicate is included
    here, so it carries double weight. Kept exactly as-is on purpose: the
    15-unit threshold in xr_boundaries.filter_cells_exclude_existing compares
    these ROI centroids against the cell table's own (true) cell centroids, and that
    threshold was calibrated against this implementation (92.9% match rate,
    centroid-distance median 1.76). Changing the formula re-opens the
    calibration.
    """
    xs = [p[0] for p in coords]
    ys = [p[1] for p in coords]
    return sum(xs) / len(xs), sum(ys) / len(ys)


def polygon_area(coords):
    area = 0
    for i in range(len(coords) - 1):
        area += coords[i][0] * coords[i + 1][1] - coords[i + 1][0] * coords[i][1]
    return abs(area) / 2


# ── I/O ──────────────────────────────────────────────────────────────────────

def load_roi_geojson(path):
    """Load ROI polygons from GeoJSON FeatureCollection."""
    with open(path) as f:
        data = json.load(f)

    rois = []
    skipped_types = Counter()
    for feat in data["features"]:
        props = feat.get("properties", {})
        geom = feat["geometry"]
        # Membership math below supports exactly one exterior ring. The source
        # pipeline silently truncated multi-part/holed geometries to the first
        # exterior ring (wrong counts); cartoagent-lite fails loud instead.
        if geom["type"] == "MultiPolygon":
            polys = geom["coordinates"]
            if len(polys) != 1 or len(polys[0]) != 1:
                raise ValueError(
                    f"ROI '{props.get('title', props.get('id', '?'))}': MultiPolygon "
                    f"with {len(polys)} part(s), {sum(len(p) for p in polys)} ring(s) — "
                    "only a single exterior ring is supported. Split parts into "
                    "separate features; holes are not supported."
                )
            coords = polys[0][0]
        elif geom["type"] == "Polygon":
            rings = geom["coordinates"]
            if len(rings) != 1:
                raise ValueError(
                    f"ROI '{props.get('title', props.get('id', '?'))}': Polygon with "
                    f"{len(rings)} rings (interior holes?) — only a single exterior "
                    "ring is supported."
                )
            coords = rings[0]
        else:
            # Silently dropping features makes a short ROI list look complete.
            skipped_types[geom["type"]] += 1
            continue

        # untitled features get a name OUTSIDE CartoScope's own ROI<n>
        # auto-namespace: a fallback ROI<n> can collide with a real ROI<n> in
        # the same file, and title-keyed consumers (conditional.py counts)
        # would merge the two into one bucket
        title = props.get("title", props.get("id", f"ROI_untitled_{len(rois)}"))
        cx, cy = polygon_centroid(coords)
        rois.append({
            "title": title,
            "coords": coords,
            "centroid": (cx, cy),
            "area": polygon_area(coords),
            "color": props.get("color", "#BBBBBB"),
            "bio_name": props.get("bio_name"),
            "cell_type": props.get("cell_type"),
        })

    if skipped_types:
        print(
            f"Warning: skipped {sum(skipped_types.values())} feature(s) with "
            f"unsupported geometry type(s): {', '.join(sorted(skipped_types))} "
            "(only Polygon / single-ring MultiPolygon are ROIs)",
            file=sys.stderr,
        )
    counts = {}
    for r in rois:
        counts[r["title"]] = counts.get(r["title"], 0) + 1
    dups = {t: n for t, n in counts.items() if n > 1}
    if dups:
        print(
            f"Warning: duplicate ROI title(s) {dups} — consumers key on title "
            "(conditional.py sums gene counts per title), so same-named ROIs "
            "merge into one bucket downstream",
            file=sys.stderr,
        )
    return rois


def create_region_polygon(rois, margin=100):
    """Bounding-box GeoJSON encompassing all ROIs (EPSG:3857 coords)."""
    all_x, all_y = [], []
    for roi in rois:
        for p in roi["coords"]:
            all_x.append(p[0])
            all_y.append(p[1])

    return {
        "type": "FeatureCollection",
        "features": [{
            "type": "Feature",
            "properties": {"name": "extraction_region"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[
                    [min(all_x) - margin, min(all_y) - margin],
                    [max(all_x) + margin, min(all_y) - margin],
                    [max(all_x) + margin, max(all_y) + margin],
                    [min(all_x) - margin, max(all_y) + margin],
                    [min(all_x) - margin, min(all_y) - margin],
                ]],
            },
        }],
    }


def load_alias_map(alias_tsv_path):
    """Load factor alias map (index -> alias name)."""
    aliases = {}
    with open(alias_tsv_path) as f:
        f.readline()  # header
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2 and parts[1]:
                aliases[int(parts[0])] = parts[1]
    return aliases


def find_alias_file(model_id, search_dirs=None):
    """Search for an alias file matching model_id in common locations and patterns."""
    if search_dirs is None:
        search_dirs = ["data", f"data/{model_id.split('-')[0]}"]

    patterns = [
        f"{model_id}-alias-ai.tsv",
        f"{model_id}-alias.tsv",
        f"{model_id}_alias_current.tsv",
    ]
    # Also match catalog-style names like *_factor-{model_id}_alias_*.tsv
    import glob as globmod
    for d in search_dirs:
        if not os.path.isdir(d):
            continue
        for pat in patterns:
            path = os.path.join(d, pat)
            if os.path.exists(path) and os.path.getsize(path) > 0:
                return path
        # Glob for catalog-style naming
        for hit in globmod.glob(os.path.join(d, f"*factor-{model_id}_alias*.tsv")):
            if os.path.getsize(hit) > 0:
                return hit
    return None


CACHE_ENV_VAR = "CARTOAGENT_LITE_CACHE"
# Served alias objects, tried in order: the AI-annotated table, then the plain one. For the t18 catalog the
# first returns 404 and the second exists (checked 2026-10-05).
ALIAS_OBJECTS = ("{model}-alias-ai.tsv", "{model}-alias.tsv")


def alias_cache_dir(dataset_cfg):
    """Per-user download cache, keyed by catalog id because model ids collide across catalogs. Never under the
    working directory: an installed plugin runs from whatever project the session is in."""
    root = os.environ.get(CACHE_ENV_VAR) or os.path.join(os.path.expanduser("~"), ".cache", "cartoagent_lite")
    return os.path.join(root, "aliases", dataset_cfg.get("catalog_id") or "unknown")


def fetch_alias_ai(dataset_cfg, model_id, cache_dir=None, extra_dirs=(), fetcher=None):
    """Find alias file locally or download it (over https with urllib, so HTTPS_PROXY and the system certificates
    apply). `cache_dir` defaults to alias_cache_dir(dataset_cfg); `extra_dirs` are searched first;
    `fetcher(url) -> bytes` replaces the network read (tests)."""
    cache_dir = cache_dir or alias_cache_dir(dataset_cfg)
    # First check local files (multiple naming conventions)
    search_dirs = [*extra_dirs, cache_dir, "data", f"data/{model_id.split('-')[0]}"]
    local = find_alias_file(model_id, search_dirs=search_dirs)
    if local:
        return local

    # Download from S3
    if not dataset_cfg.get("http_base"):
        print(
            f"Warning: catalog '{dataset_cfg.get('catalog_id', '?')}' has no http_base; "
            "cannot download alias file (aliases will be unavailable).",
            file=sys.stderr,
        )
        return None
    os.makedirs(cache_dir, exist_ok=True)
    if fetcher is None:
        from cartoagent_lite import bookmark_file
        fetcher = bookmark_file.http_fetcher()
    tried = []
    for pattern in ALIAS_OBJECTS:
        name = pattern.format(model=model_id)
        url = f"{dataset_cfg['http_base']}/{name}"
        local_path = os.path.join(cache_dir, name)
        print(f"Downloading alias file: {url}", file=sys.stderr)
        # download to a unique temp file beside the target and rename, so neither a failed transfer nor a
        # concurrent download of the same model ever leaves a partial file in the cache
        fd, part = tempfile.mkstemp(dir=cache_dir, prefix=name + ".", suffix=".part")
        os.close(fd)
        try:
            data = fetcher(url)
        except (RuntimeError, ValueError):   # bookmark_file.FetchError (not there, no answer); not a web link
            data = b""
        if data:
            with open(part, "wb") as fh:
                fh.write(data)
            os.replace(part, local_path)
            return local_path
        os.remove(part)
        tried.append(url)
    print(f"Warning: no alias file at {' or '.join(tried)} (aliases will be unavailable)", file=sys.stderr)
    return None


# ── Reading the molecules ────────────────────────────────────────────────────

GENES_ALL_FILE = "genes_all.pmtiles"
COORD_DIGITS = 3     # decimals of x and y asked of punkst (its own choice is 2; a tile unit at zoom 18 is 0.037 µm)
PROB_DIGITS = 6      # decimals of the posteriors asked of punkst (its own choice is 4)
NO_LABEL = ("", "NA", "-1")   # a molecule without a label: punkst writes -1 or nothing, older tables NA
X_NAMES, Y_NAMES, GENE_NAMES = ("X", "x", "#x"), ("Y", "y"), ("gene", "feature", "Feature")


class ExportError(RuntimeError):
    """A stop with one sentence for the user (the molecules could not be read or written)."""


def _say(msg):
    print(msg, file=sys.stderr)


def molecules_source(dataset_cfg):
    """The link of the Dataset's genes_all.pmtiles: under its http_base, else its s3_base (read over https without
    an account)."""
    base = dataset_cfg.get("http_base") or dataset_cfg.get("s3_base")
    if not base:
        raise SystemExit(f"Catalog '{dataset_cfg.get('catalog_id', '?')}' has no http_base or s3_base, "
                         "so its molecules cannot be read.")
    return f"{base.rstrip('/')}/{GENES_ALL_FILE}"


def region_boxes(region_geojson):
    """[(xmin, ymin, xmax, ymax)] of a FeatureCollection of polygons: one bounding box per feature."""
    boxes = []
    for feat in region_geojson["features"]:
        ring = feat["geometry"]["coordinates"][0]
        xs, ys = [p[0] for p in ring], [p[1] for p in ring]
        boxes.append((min(xs), min(ys), max(xs), max(ys)))
    return boxes


def table_columns(header, path="the molecule table"):
    """(index of x, of y, of the gene) in the header of a molecule table. punkst writes `#x y gene`, the Python
    reader `x y gene`, a table kept from an earlier version `X Y gene`: all three are read."""
    out = []
    for names in (X_NAMES, Y_NAMES, GENE_NAMES):
        hit = [header.index(n) for n in names if n in header]
        if not hit:
            raise ValueError(f"{path} has no column {names[0]} (its header starts: {', '.join(header[:6])}).")
        out.append(hit[0])
    return tuple(out)


def label_counts(table_path, decode_ids):
    """(molecules, {decode id: molecules with a label}) of a molecule table, for the decode ids whose `_K1` column
    the table has. An empty file is (0, {})."""
    opener = gzip.open if str(table_path).endswith(".gz") else open
    with opener(table_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        cols = {d: header.index(f"{d}_K1") for d in decode_ids if f"{d}_K1" in header}
        n, lab = 0, {d: 0 for d in cols}
        for line in f:
            n += 1
            parts = line.rstrip("\n").split("\t")
            for d, i in cols.items():
                if parts[i] not in NO_LABEL:
                    lab[d] += 1
    return n, lab


def _punkst_table(binary, source, boxes, out_path, zoom, decode_ids, say):
    """Run `punkst export-pmtiles` for the boxes and move its table to out_path. Returns the number of molecules,
    or a sentence (str) that says why punkst's table cannot be used."""
    from cartoagent_lite import punkst_run as pr
    from cartoagent_lite import region_counts as rc
    have = pr.options(binary, "export-pmtiles")
    if zoom is not None and "--zoom" not in have:
        return "this punkst cannot read a chosen zoom level"
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_molecules_")
    try:
        region = os.path.join(tmp, "region.geojson")
        with open(region, "w") as fh:
            json.dump({"type": "FeatureCollection", "features": [
                {"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [[
                    [x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]]}} for x0, y0, x1, y1 in boxes]}, fh)
        prefix = os.path.join(tmp, "molecules")
        pr.export_pmtiles(binary, source, prefix, roi_file=region, zoom=zoom,
                          coord_digits=COORD_DIGITS if "--coord-digits" in have else None,
                          prob_digits=PROB_DIGITS if "--prob-digits" in have else None)
        table = prefix + ".tsv"
        n, lab = label_counts(table, decode_ids)
        _, low, _ = rc.label_check({d: (float(k), float(n)) for d, k in lab.items()})
        if low:
            return ("punkst gave a label to only " + ", ".join(f"{v:.1%} ({d})" for d, v in low.items())
                    + " of the molecules")
        opener = gzip.open if str(out_path).endswith(".gz") else open
        with open(table, "rb") as src, opener(out_path, "wb") as dst:
            shutil.copyfileobj(src, dst, 1 << 20)
        return n
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def export_molecules(dataset_cfg, boxes, out_path, zoom=None, decode_ids=(), punkst=None, work="work", say=_say):
    """Write the molecules of the Dataset's genes_all.pmtiles inside `boxes` ([(xmin, ymin, xmax, ymax)] in µm) to
    out_path (a name ending in .gz is written with gzip): x, y, gene and, per factor model, its `_K1` and `_P1`
    columns. Returns {"reader": "punkst" or "python", "rows": molecules written}.

    The table comes from `punkst export-pmtiles` (punkst is found as cartoagent_lite.punkst_run says: `punkst`,
    $CARTOAGENT_PUNKST, an earlier download in <work>/punkst, PATH, a download of the release build). The tiles
    are read in Python instead (cartoagent_lite.pmtiles_read.molecule_table, slower) in three cases, each said in
    one line: the file stores the labels of a model in `decode_ids` as numbers and text, which punkst writes as an
    empty column; punkst's table came back with few labels; no punkst can be had on this machine.

    zoom: the level to read (None: the deepest). A read that fails is an ExportError with one sentence."""
    try:
        from cartoagent_lite import pmtiles_read
        from cartoagent_lite import punkst_run as pr
        from cartoagent_lite import region_counts  # noqa: F401  (the label check; needs numpy and pandas)
    except ImportError as e:
        raise ExportError(f"Reading the molecules needs the Python packages numpy and pandas ({e}).") from None
    source = molecules_source(dataset_cfg)
    try:
        archive = pmtiles_read.open_archive(source)
        fields = archive.fields()
        level = archive.zoom(zoom)
    except pmtiles_read.TilesError as e:
        raise ExportError(str(e)) from None
    ask_zoom = None if level == archive.max_zoom else level
    mixed = [d for d in decode_ids if fields.get(f"{d}_K1") not in (None, "Number")]
    why = None
    if mixed:
        why = (f"the file stores the labels of {', '.join(mixed)} as numbers and text, which punkst writes as an "
               "empty column")
    else:
        try:
            binary = pr.find(punkst, work)
        except pr.PunkstError as e:
            raise ExportError(str(e)) from None
        try:
            binary = pr.require(binary or pr.ensure(work, punkst, note=say), ("export-pmtiles",))
        except pr.PunkstError as e:
            why = str(e).rstrip(".")
        else:
            say(f"Reading the molecules of {source} with punkst ({binary})")
            try:
                got = _punkst_table(binary, source, boxes, out_path, ask_zoom, list(decode_ids), say)
            except pr.PunkstError as e:
                raise ExportError(str(e)) from None
            except OSError as e:
                raise ExportError(f"{out_path} could not be written ({e.strerror or e}).") from None
            if not isinstance(got, str):
                say(f"  {got} molecules")
                return {"reader": "punkst", "rows": got}
            why = got
    say(f"Reading the tiles of {source} in Python, which is slower: {why}.")
    try:
        res = pmtiles_read.molecule_table(archive, out_path, boxes=boxes, zoom=level)
    except pmtiles_read.TilesError as e:
        raise ExportError(str(e)) from None
    say(f"  {res['rows']} molecules from {res['tiles']} tiles at zoom {res['zoom']}")
    return {"reader": "python", "rows": res["rows"]}


# ── Core: transcript → ROI assignment ────────────────────────────────────────

def assign_transcripts_to_rois(transcript_tsv, rois, factor_models):
    """Assign each transcript to its containing ROI.

    Uses the factor assignment columns of the molecule table directly.
    Supports multiple factor models simultaneously.

    Parameters
    ----------
    transcript_tsv : path to the molecule table (export_molecules)
    rois : list of ROI dicts from load_roi_geojson
    factor_models : list of dicts with 'model_id' and 'decode_id' keys

    Returns
    -------
    results : dict with keys per factor model, each containing:
        roi_factors: {roi_title: Counter({factor_id: count})}
        roi_factor_posterior: {roi_title: {factor_id: sum_posterior}}
    roi_genes : {roi_title: Counter({gene: count})}
    """
    # Build spatial index
    grid_size = 50
    roi_grid = defaultdict(list)
    for i, roi in enumerate(rois):
        xs = [p[0] for p in roi["coords"]]
        ys = [p[1] for p in roi["coords"]]
        for gx in range(int(min(xs) / grid_size) - 1, int(max(xs) / grid_size) + 2):
            for gy in range(int(min(ys) / grid_size) - 1, int(max(ys) / grid_size) + 2):
                roi_grid[(gx, gy)].append(i)

    # Initialize per-model accumulators
    results = {}
    for fm in factor_models:
        mid = fm["model_id"]
        results[mid] = {
            "roi_factors": {roi["title"]: Counter() for roi in rois},
            "roi_factor_posterior": {roi["title"]: defaultdict(float) for roi in rois},
        }
    roi_genes = {roi["title"]: Counter() for roi in rois}

    n_assigned = 0
    n_total = 0

    opener = gzip.open if transcript_tsv.endswith(".gz") else open
    with opener(transcript_tsv, "rt") as f:
        header = f.readline().strip().split("\t")
        empty = header in ([], [""])      # no molecule in the region: an empty table, every count 0
        x_idx, y_idx, gene_idx = (0, 0, 0) if empty else table_columns(header, transcript_tsv)

        # Resolve column indices for each factor model
        model_cols = {}
        for fm in factor_models:
            k1_col = f"{fm['decode_id']}_K1"
            p1_col = f"{fm['decode_id']}_P1"
            if empty:
                continue
            if k1_col not in header or p1_col not in header:
                # Continuing here yielded an all-NA / 0.0 composition at exit 0
                # for a model the user explicitly asked for — an analytical
                # hazard, not a warning.
                present = sorted(c for c in header if c.endswith("_K1"))
                raise ValueError(
                    f"Model '{fm['model_id']}': columns {k1_col}/{p1_col} are not in "
                    f"the transcript header, so its composition would be empty. "
                    f"Decode layers present: {', '.join(present) if present else 'none'}. "
                    "Request one of those models, or read the molecules of a "
                    "pmtiles build that carries this one."
                )
            model_cols[fm["model_id"]] = (header.index(k1_col), header.index(p1_col))

        # Transcripts with NA K1/P1 leave the factor denominators but stay in
        # total_transcripts — count them so the gap is visible.
        n_no_factor = Counter()

        for line in f:
            n_total += 1
            parts = line.rstrip("\n").split("\t")
            px, py = float(parts[x_idx]), float(parts[y_idx])
            gx, gy = int(px / grid_size), int(py / grid_size)

            for roi_idx in roi_grid.get((gx, gy), []):
                roi = rois[roi_idx]
                if point_in_polygon(px, py, roi["coords"]):
                    title = roi["title"]
                    roi_genes[title][parts[gene_idx]] += 1

                    for mid, (k1_idx, p1_idx) in model_cols.items():
                        k1_val = parts[k1_idx]
                        p1_val = parts[p1_idx]
                        if k1_val not in NO_LABEL and p1_val not in ("", "NA"):
                            fid = int(k1_val)
                            results[mid]["roi_factors"][title][fid] += 1
                            results[mid]["roi_factor_posterior"][title][fid] += float(p1_val)
                        else:
                            n_no_factor[mid] += 1

                    n_assigned += 1
                    break

    print(f"Assigned {n_assigned}/{n_total} transcripts to {len(rois)} ROIs", file=sys.stderr)
    for mid in sorted(n_no_factor):
        print(
            f"  model {mid}: {n_no_factor[mid]} transcripts lacked factor assignment "
            "(excluded from composition denominators)",
            file=sys.stderr,
        )
    return results, roi_genes


# ── Output formatting ────────────────────────────────────────────────────────

def write_output(
    output_path, rois, model_results, roi_genes, alias_maps,
    n_top_factors=5, n_top_genes=10,
):
    """Write per-ROI annotations to TSV.

    For multi-model runs, factor composition columns are suffixed with model_id.
    """
    model_ids = sorted(model_results.keys())
    is_multi = len(model_ids) > 1

    with open(output_path, "w") as f:
        # Header
        cols = ["roi", "total_transcripts", "n_unique_genes"]
        for mid in model_ids:
            suffix = f"_{mid}" if is_multi else ""
            cols.extend([
                f"top_factor{suffix}",
                f"top_factor_count{suffix}",
                f"top_factor_pct{suffix}",
                f"factor_composition{suffix}",
            ])
        cols.append("top_genes")
        f.write("\t".join(cols) + "\n")

        # Rows
        for roi in rois:
            title = roi["title"]
            gene_counts = roi_genes[title]
            total = sum(gene_counts.values())
            n_unique = len(gene_counts)

            row = [title, str(total), str(n_unique)]

            for mid in model_ids:
                factor_counts = model_results[mid]["roi_factors"][title]
                amap = alias_maps.get(mid, {})

                if factor_counts:
                    top_factors = factor_counts.most_common(n_top_factors)
                    factor_total = sum(factor_counts.values())
                    top_fid, top_fcount = top_factors[0]
                    top_pct = 100 * top_fcount / factor_total

                    parts = []
                    for fid, cnt in top_factors:
                        pct = 100 * cnt / factor_total
                        alias = amap.get(fid, "")
                        label = f"F{fid}({alias})" if alias else f"F{fid}"
                        parts.append(f"{label}={pct:.1f}%")
                    factor_str = " | ".join(parts)
                else:
                    top_fid, top_fcount, top_pct = "NA", 0, 0.0
                    factor_str = ""

                row.extend([str(top_fid), str(top_fcount), f"{top_pct:.1f}", factor_str])

            # Top genes (shared across models — same underlying transcripts)
            top_genes = gene_counts.most_common(n_top_genes)
            gene_str = ", ".join(f"{g}({c})" for g, c in top_genes)
            row.append(gene_str)

            f.write("\t".join(row) + "\n")


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    # Best-effort epilog: list factor models from the default-resolved registry.
    # (--catalogs is parsed later; an overlay registry's models won't show here.)
    try:
        _catalogs = load_catalogs()
        all_models = []
        for ds in _catalogs.values():
            all_models.extend(ds["decode_ids"].keys())
        epilog = f"Available factor models: {', '.join(sorted(set(all_models)))}"
    except Exception:
        epilog = None

    parser = argparse.ArgumentParser(
        description="ROI annotation: per-ROI factor composition + gene enrichment",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=epilog,
    )
    parser.add_argument(
        "--roi-geojson", required=True,
        help="GeoJSON FeatureCollection with ROI polygons",
    )
    parser.add_argument(
        "--dataset", required=True,
        help="Catalog name from the registry (see --catalogs)",
    )
    parser.add_argument(
        "--factor-model", nargs="+", required=True,
        help="Factor model(s) to score (see epilog for available models)",
    )
    parser.add_argument(
        "--output", required=True,
        help="Output TSV path",
    )
    parser.add_argument(
        "--catalogs", default=None,
        help="Path to catalogs.json (default: CARTOAGENT_LITE_CATALOGS env, then repo data/catalogs.json)",
    )
    parser.add_argument(
        "--punkst", default=None, metavar="PATH",
        help="the punkst program (default: $CARTOAGENT_PUNKST, an earlier download in the working folder, "
             "PATH, else the release build is downloaded)",
    )
    parser.add_argument(
        "--work", default="work", metavar="DIR",
        help="the working folder, where a downloaded punkst is kept (default: work)",
    )
    parser.add_argument(
        "--pmpoint-bin", default=None,
        help="no longer used and ignored: the molecules are read with punkst",
    )
    parser.add_argument(
        "--zoom", type=int, default=None,
        help="Override the catalog's zoom level",
    )
    parser.add_argument(
        "--transcript-cache", default=None,
        help="Cache path for extracted transcripts (reuse across runs)",
    )
    parser.add_argument(
        "--alias-dir", default=None,
        help="Directory with alias TSV files, downloaded into it if missing "
             "(default: $CARTOAGENT_LITE_CACHE or ~/.cache/cartoagent_lite, under aliases/<catalog_id>)",
    )
    parser.add_argument(
        "--margin", type=float, default=100,
        help="Margin around ROI bounding box in µm (dataset coordinate units, default: 100)",
    )
    parser.add_argument(
        "--n-top-factors", type=int, default=5,
        help="Top factors to report per ROI (default: 5)",
    )
    parser.add_argument(
        "--n-top-genes", type=int, default=10,
        help="Top genes to report per ROI (default: 10)",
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
        print("Note: --pmpoint-bin is no longer used; the molecules are read with punkst.", file=sys.stderr)

    # Validate factor models
    factor_models = []
    for fm_id in args.factor_model:
        if fm_id not in dataset_cfg["decode_ids"]:
            avail = ", ".join(dataset_cfg["decode_ids"].keys())
            parser.error(f"Model '{fm_id}' not in dataset '{args.dataset}'. Available: {avail}")
        fm = dataset_cfg["decode_ids"][fm_id]
        factor_models.append({"model_id": fm_id, "decode_id": fm["decode_id"]})

    # 1. Load ROIs
    print(f"Loading ROIs from {args.roi_geojson}...", file=sys.stderr)
    rois = load_roi_geojson(args.roi_geojson)
    print(f"  {len(rois)} ROIs loaded", file=sys.stderr)

    # 2. Extract transcripts
    region_geojson = create_region_polygon(rois, margin=args.margin)

    ephemeral_transcript = None
    try:
        if args.transcript_cache and os.path.exists(args.transcript_cache):
            print(f"Using cached transcripts: {args.transcript_cache}", file=sys.stderr)
            transcript_path = args.transcript_cache
        else:
            if args.transcript_cache:
                transcript_path = args.transcript_cache
            else:
                with tempfile.NamedTemporaryFile(suffix=".tsv.gz", delete=False) as tmp:
                    transcript_path = tmp.name
                ephemeral_transcript = transcript_path
            print(f"Extracting transcripts from {args.dataset} dataset...", file=sys.stderr)
            try:
                export_molecules(
                    dataset_cfg, region_boxes(region_geojson), transcript_path, zoom=zoom,
                    decode_ids=[fm["decode_id"] for fm in factor_models],
                    punkst=args.punkst, work=args.work,
                )
            except ExportError as e:
                if args.transcript_cache and os.path.exists(args.transcript_cache):
                    os.unlink(args.transcript_cache)      # never leave a part-written table to be reused
                raise SystemExit(f"error: {e}")

        # 3. Assign transcripts to ROIs
        print(
            f"Assigning transcripts → ROIs for model(s): "
            f"{', '.join(fm['model_id'] for fm in factor_models)}...",
            file=sys.stderr,
        )
        model_results, roi_genes = assign_transcripts_to_rois(
            transcript_path, rois, factor_models,
        )

        # 4. Load aliases
        alias_maps = {}
        for fm in factor_models:
            # data/<dataset> was the CLI's alias directory before the cache moved; keep finding files there
            alias_path = fetch_alias_ai(dataset_cfg, fm["model_id"], cache_dir=args.alias_dir,
                                        extra_dirs=[f"data/{args.dataset}"])
            if alias_path:
                alias_maps[fm["model_id"]] = load_alias_map(alias_path)

        # 5. Write output
        print(f"Writing annotations to {args.output}...", file=sys.stderr)
        write_output(
            args.output, rois, model_results, roi_genes, alias_maps,
            n_top_factors=args.n_top_factors, n_top_genes=args.n_top_genes,
        )
        print("Done!", file=sys.stderr)

    finally:
        # A transcript dump can be GBs; never leak the ephemeral one (explicit
        # --transcript-cache paths are the user's to keep).
        if ephemeral_transcript and os.path.exists(ephemeral_transcript):
            os.unlink(ephemeral_transcript)


if __name__ == "__main__":
    main()
