---
name: cartoscope-xr-segmentation
description: >
  Extract Xenium Ranger (XR) pre-segmented cell boundaries from S3-hosted pmtiles
  and turn them into CartoScope ROIs, using the headless cartoagent-lite CLI
  (cartoagent_lite/xr_boundaries.py) for extraction, ring closure, deduplication and
  spatial filtering — keep only cells inside a named parent ROI, drop cells
  overlapping existing ROIs. The browser is needed only to read the parent/
  existing ROI geometry and to upload the result. Trigger phrases:
  "/cartoscope-xr-segmentation", "extract XR boundaries", "XR segmentation",
  "import xenium ranger cells", "pre-segmented cells", "cell boundaries to ROIs",
  "extract cells within this ROI", "fill in the missing cells".
---

<!-- provenance: rewritten thin 2026-08-10 from earlier analysis code by the same author (not distributed).
     Extraction/filtering was already a script and is now cartoagent_lite/xr_boundaries.py
     (import record: PROVENANCE.tsv); the skill's inline fiber DFS and
     upload loops are replaced by _cartoRoiIo calls; dataset-specific validation
     numbers moved to the worked-example appendix (DESIGN §5). -->

# CartoScope XR segmentation → ROIs

A batch change in the user's browser: rules in skill `cartoscope-roi-geojson` (Rules for the user's browser).

> **Paths.** `cartoagent_lite/`, `js/`, `scripts/`, `docs/`, `runbooks/` and `skills/` below are relative to the
> cartoagent-lite root: the folder that holds `cartoagent_lite/`, two folders above this skill's folder
> (`<this skill's folder>/../..`), for the installed plugin and for a checkout alike. Your coding agent says where
> this skill's folder is: Claude Code as the skill's base directory when it loads the skill, Codex as the path of
> this `SKILL.md` in its list of skills. Set `LITE` once to that root and run modules as
> `python3 "$LITE/cartoagent_lite/<module>.py"`:
>
> ```bash
> LITE=<that folder>
> test -f "$LITE/cartoagent_lite/roi_annotate.py" || echo "LITE is not the cartoagent-lite folder"
> ```

Xenium Ranger's cell-segmentation boundaries live in a pmtiles object on S3.
Extraction, filtering and CartoScope-native conversion are **already headless** —
`cartoagent_lite/xr_boundaries.py` reads the cell outlines over https with Python
(`cartoagent_lite/pmtiles_read.py`) and does the rest. Only two steps touch the
browser: reading the ROI geometry you filter against, and uploading.

Factor annotation of the resulting cells is a separate step
(`cartoagent_lite/roi_annotate.py`, or `skills/cartoscope-annotate-roi`) — not this skill.

## Prerequisites

- Python 3 with numpy. No other program is needed. The script reads the Dataset's
  files over https: no AWS credentials, but internet. `--pmpoint-bin` is no longer
  used; it is accepted and ignored with a note.
- Run `cartoagent_lite/` scripts by path; nothing to install.
- A catalogs registry entry for the dataset (`data/catalogs.json`, or the
  project's overlay via `--catalogs` / `CARTOAGENT_LITE_CATALOGS`). `--dataset` takes
  the **registry key**, not a catalog id; `--zoom` overrides the registry zoom.
- A CartoScope tab (Playwright MCP) only for steps 1 and 4.

## Step 1 — get the ROI geometry you will filter against (browser, one call)

Download every ROI in the session once and reuse it for both filters. Follow
`skills/cartoscope-roi-geojson`, Get ROIs out: inject
`js/cartoscope_fiber.js` → `js/cartoscope_ui.js` → `js/cartoscope_roi_io.js`, set
`window._cartoCatalog`, then

```javascript
() => window._cartoRoiIo
  .downloadRoisGeojson({ catalogId: '<catalog-id>', padTo: 410000 })
  .then(fc => JSON.stringify(fc))
```

Parse the temp file with the ONE recipe in that skill's `reference/lite.md` (it is the authoritative
statement of the harness quirks — do not restate it here). Then, in Python:

- write the **whole** FeatureCollection to `existing_rois.geojson` → this is
  `--exclude-rois`;
- write the single feature whose `properties.title` is the parent to
  `parent_roi.geojson` → this is `--region-geojson` **and** `--within-roi`.

Coordinates are already in the registry's frame (EPSG:3857 metres), the same
frame the CLI expects — no reprojection anywhere in this workflow.

## Step 2 — extract (headless)

Within a parent ROI, excluding cells that duplicate existing ROIs, emitting
CartoScope-native per-ROI files:

```bash
python3 "$LITE"/cartoagent_lite/xr_boundaries.py \
  --region-geojson parent_roi.geojson \
  --dataset <registry-key> \
  --within-roi parent_roi.geojson \
  --exclude-rois existing_rois.geojson \
  --boundary-cache xr_boundaries_<region>.tsv.gz \
  --output-dir xr_rois_<region>/ \
  --prefix "XR_" --color "#FFFF00"
```

Variants:

```bash
# A whole rectangle instead of a polygon (xmin,ymin,xmax,ymax in the catalog frame)
python3 "$LITE"/cartoagent_lite/xr_boundaries.py --bbox <xmin,ymin,xmax,ymax> --dataset <key> \
  --output xr_cells.geojson

# One FeatureCollection instead of per-ROI files (properties: cell_id, centroid, area)
python3 "$LITE"/cartoagent_lite/xr_boundaries.py --region-geojson region.geojson --dataset <key> \
  --output xr_cells.geojson
```

Handled for you by the CLI — do not re-implement:

| Behaviour | Detail |
|---|---|
| Ring closure | the stored outlines are not ring-closed; unclosed rings make CartoScope log "First and last Position of a LinearRing must be the same" |
| Duplicate `cell_id` | a cell at a tile edge is read once per tile; the largest polygon per cell wins |
| Empty region | no cell there: an empty FeatureCollection, or an empty folder with `--output-dir` |
| Empty geometry | skipped and counted rather than serialised as an invalid polygon |
| `--within-roi` | centroid-inside test, Polygon and MultiPolygon |
| `--exclude-rois` | centroid distance < `--exclude-distance` (default: the profile's `xr_boundaries.exclude_distance`, 15.0 catalog units on the pup, TUNED; `--profile NAME|PATH`; neither given: refuses with `ProfileRequired`), grid-indexed |

**Always pass `--boundary-cache`.** The S3 fetch dominates the runtime; a cached
run is effectively instant, so re-filtering with different `--within-roi` /
`--exclude-distance` settings costs nothing. Cache per region, not per run.

## Step 3 — sanity-check before uploading

Count the output files, eyeball a couple of geometries, and decide the batch
plan. Uploading is the slow part (~5 s/ROI wall clock) and is the only step that
mutates the session, so get the count right first:
100 ≈ 8 min, 200 ≈ 17 min, 500 ≈ 42 min. Report the estimate to the user before
starting.

## Step 4 — upload (browser)

Use `skills/cartoscope-roi-geojson`, Put ROIs in, unchanged: the per-ROI files this CLI
writes are already CartoScope-native. Stage them into `window._roiUploadData`
with a staging file + `addScriptTag` (never inline — the 3 KB evaluate limit),
then

```javascript
() => window._cartoRoiIo.uploadRois([window._roiUploadData[<i>]], { catalogId: '<catalog-id>' })
```

- **One ROI per call.** Batch mode is BROKEN on this build: the file input is
  consumed per upload and the loop reuses a node queried once per call, so a
  20-file call was measured landing **1** ROI while resolving
  `{uploaded: 20, errors: []}` — a false success. Index the staged array in the
  glue, one call per ROI, and check the count as you go.
- The ROI panel must be open (the `.geojson` file input only exists then).
- Verify with `_cartoFiber.findShapeArray().length`, then **download a Bookmark file**
  (skill `cartoscope-bookmark`; an online bookmark only when the user asks for a link,
  approved on its own, always Unlisted) — uploads are session state.

## Gotchas

| Symptom | Cause | Fix |
|---|---|---|
| Region has visibly fewer XR cells than real cells | **XR segmentation fails in dense tissue** — the original analysis measured most of its unmatched cells in one dense zone | fall back to `skills/cartoscope-burst-draw` for those areas; do not lower `--exclude-distance` to compensate |
| Second run re-downloads from S3 | `--boundary-cache` omitted or a different path | reuse one cache path per region |
| Everything filtered out | `--within-roi` polygon is not the region you extracted, or the exclusion radius is too large | check both point at the same parent; `--exclude-distance` defaults to 15.0 catalog units |
| CartoScope logs LinearRing warnings | ring closure was bypassed (hand-built GeoJSON) | let the CLI emit the files |
| Upload silently does nothing | a generic file-input selector hit the alias-TSV input | `_cartoRoiIo` pins `input[type="file"][accept*=".geojson"]` — do not override |
| "Mismatch dataset id from loaded ROI" | wrong `--dataset` key, or an array payload | one object per file; take `catalog_id`/`zoom` from the registry |
| `--dataset` rejected | it takes the **registry key** (e.g. the short catalog name), not the catalog id | see `data/catalogs.json` |

## Limitations

- Both browser steps are `js/cartoscope_roi_io.js`, which the sandbox build's
  "Upload by group" + Manage panel supersede once shipped
  (`docs/sandbox_upload.md`); do not extend it.
- XR boundaries are one segmentation opinion. Concordance with hand-drawn ROIs is
  good but not perfect (appendix) — treat unmatched cells as a question, not an
  error.

---

## Appendix — worked example (one dataset's measurements)

Dataset-specific numbers, kept out of the procedure above per DESIGN §5.
Validation in the original analysis on the P1 mouse-pup catalog (registry key `t18`, zoom 18;
`t12` shares the same XR boundaries and differs only in LDA factorisation):

- 817 manual ROIs vs 7,348 XR cells → **92.9 % matched** (759/817) within a
  15-unit centroid distance; median centroid distance 1.76 units; median IoU 0.616.
- 58 unmatched, 52 of them hypertrophic chondrocytes in the dense hypertrophic
  zone — the "dense tissue" gotcha above, and the reason burst-draw exists.
- Upload throughput measured on this dataset: 91 ROIs in 448 s (4.9 s/ROI) with
  closed rings; an earlier 203-ROI run with unclosed rings ran ~4.4 s/ROI but
  logged ring errors throughout.
