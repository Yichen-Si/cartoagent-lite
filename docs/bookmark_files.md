# Bookmark files

A **Bookmark file** is CartoScope's offline Bookmark: the JSON file that "Save and share current work" > Offline >
Download gives, and that the **Bookmark** button of the catalog page (`/datasets`) opens again. It names one Dataset
and holds the layers, the ROIs and the view. No account is needed and nothing is stored on a server.

`cartoagent_lite/bookmark_file.py` (standard library only; YAML through `cartoagent_lite/miniyaml.py`) does four
things:

| Step | What | Network |
|---|---|---|
| `write` | a settings file becomes a Bookmark file | reads the Dataset's public `catalog.yaml` and a few of its tables |
| `check` | a Bookmark file (ours or CartoScope's) is compared with the analysis | the same reads |
| `read` | a Bookmark file becomes ROI files, a settings file, names and colours tables and a side file | none |
| `script upload` / `script download` | the Playwright steps to open a file in CartoScope or save one, with no sign-in | the browser only |

The site is `https://test.cartoscope.app`. One setting changes it: `CARTOAGENT_LITE_CARTOSCOPE_SITE`, or `--site`.
The skill is `skills/cartoscope-bookmark/` (commands in its `reference/lite.md`, settings keys in
`reference/settings.md`). The file format was read off the test site on 2026-11-28, with no account.

## The settings file

The example `data/examples/igan_infiltrates.bookmark.yaml` uses the public IgAN kidney Dataset (Xenium):

```yaml
title: IgAN kidney, immune infiltrates
description: PTPRC over the 48-factor map, with two infiltrate regions.
dataset: s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260615-sc/catalog.yaml

layers:                      # bottom layer first; ROIs always go on top
  - kind: background
    id: sge
    variant: dark
  - kind: factor
    id: t12-f48
    mode: raster
    names: igan_infiltrates/t12-f48.names.tsv
    colors: igan_infiltrates/t12-f48.colors.tsv
  - kind: gene
    id: PTPRC
    color: "#FF00FF"

rois:
  - file: igan_infiltrates/infiltrates.geojson
    titles: [infiltrate 1, infiltrate 2]
    color: "#FFD400"

view:
  fit: rois
```

The same Catalog is at `https://cartostore.s3.amazonaws.com/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260615-sc/catalog.yaml`.
The two rectangles of `infiltrates.geojson` (400 x 300 µm each) are placed by hand near the middle of the tissue as
stand-ins; replace them with the regions of an analysis. The names table renames factors 13, 17 and 23 with the
Catalog's own AI names for them (TCell, BCell, PlasmaCell), and the colours table recolours the same three.

```bash
python3 cartoagent_lite/bookmark_file.py write data/examples/igan_infiltrates.bookmark.yaml
python3 cartoagent_lite/bookmark_file.py check data/examples/igan_infiltrates.bookmark.json \
    --settings data/examples/igan_infiltrates.bookmark.yaml
```

Every key, default and refusal: `skills/cartoscope-bookmark/reference/settings.md`.

## What the writer writes

- One line of JSON (UTF-8, `ensure_ascii=False`, no spaces) and a newline, as CartoScope writes it. Top-level keys in
  CartoScope's order: `format` (`cartoscope-bookmark`), `version` (1), `description`, `viewState`, `assets`, `kind`
  (`single`), `title`, `dataset`, `extras` (`{"openLayerDrawer": false}` only: with the Layer drawer open, which is
  what CartoScope does when the key is absent, the left of the map is covered and a fitted view is off-centre), then
  ours, `made_with`. No `savedAt`, no random ids, no other tab state.
- `dataset`: `catalogId` (the last folder name of the address, which is what CartoScope uses, not the `id` inside
  `catalog.yaml`), `provider` `S3`, `yaml`, `bucket`, `uri` (`s3://bucket/folder`).
- `assets`: the layers bottom first, then the ROIs, then `orientation` (bearing 0, pitch 0, no flip) and
  `bookmark_metadata` (the factor weights of the info table). Each layer carries `options.catalogId`.
  - background (`bg`): the dark and light files of a two-file background (the shown one switched on), or the one
    file; links from `assets.basemap`.
  - factor: one option and one link per mode the Catalog gives (HEX, HEX_COARSE, HEX_FINE, RASTER, RAW_PIXEL,
    CELLS, BOUNDARIES, CELLS_BOUNDARIES), worked out as CartoScope does; RAW_PIXEL and `hasK2` from the field names
    of `genes_all.pmtiles`, read with two range reads; `properties` with every factor of the rgb table, its colour,
    its name (the names table, else the Catalog's `alias` table, else none) and its 20 top genes from the DE table;
    `alias_source` `upload` when the analysis gives names, else `yaml`.
  - gene: the bin of `genes_bin_counts.json` and the link of its `genes_bin<N>.pmtiles`; colour, opacity, radius.
  - ROI: the MultiPolygon in micrometres, copied exactly as the ROI file has it; colour in `options` and `styles`;
    the title in `title` and `customTitle`.
- Links are always `https://<bucket>.s3.amazonaws.com/<path>`, built from the address.
- `viewState`: `lng = degrees(x / R)`, `lat = degrees(atan(sinh(y / R)))` with R = 6378137 (CartoScope draws 1 µm as
  1 m of Web Mercator); a fit uses `zoom = log2(2πR / 512 · min(W(1−2m)/w, H(1−2m)/h))` for a W x H map (1200 x 800
  unless the settings say otherwise) and a margin m (0.1).

`made_with` records what made the file, so that `check` can say whether the inputs changed:

```json
"made_with": {"tool": "cartoagent-lite", "writer": 1, "site": "https://test.cartoscope.app",
  "catalog": {"url": "https://cartostore.s3.amazonaws.com/<path>/catalog.yaml", "sha256": "..."},
  "settings_file": {"name": "igan_infiltrates.bookmark.yaml", "sha256": "..."},
  "settings": {"...": "the settings as written"},
  "dataset": "s3://<bucket>/<path>/catalog.yaml",
  "tables": [{"layer": "t12-f48", "what": "names", "path": "igan_infiltrates/t12-f48.names.tsv", "sha256": "..."}],
  "roi_files": [{"path": "igan_infiltrates/infiltrates.geojson", "sha256": "...", "titles": ["infiltrate 1", "infiltrate 2"]}]}
```

`writer` changes when the written form changes. Paths are as written in the settings (a path that was absolute is
kept as its file name only); there is no time, user name, machine path or command line. Names or colours passed by a
calling program (not from a file) are listed under `given` with a count and a sha256. CartoScope ignores the key and
drops it when it saves the session again. The same settings, ROI and table files, Catalog files and site give the
same bytes.

## What the check compares

Severity: **refused** (CartoScope would refuse the file or drop a layer), **differs** (the file does not reproduce
the analysis), **note** (worth knowing; never fails the check). In order:

1. what CartoScope's reader would refuse: version, kind (a multi-sample file stops the check), the Dataset address,
   value types, more than 1000 layers and ROIs or 50 MB;
2. the Dataset address against the analysis;
3. `catalogId` (the last folder name), `provider`, `bucket`;
4. every layer's and ROI's `options.catalogId` against `dataset.catalogId`, and every link inside the Dataset's
   folder: this catches a file whose Dataset was changed by hand, which CartoScope opens without a word;
5. backgrounds: in the Catalog, links equal;
6. factor layers: in the Catalog, the id and link of each mode equal (a mode the Catalog offers and the file lacks
   is a note);
7. factor names and colours: as the analysis gives them, else as the Catalog gives them (names given while
   `alias_source` is `yaml` or `ai` add a note);
8. top genes against the DE table and factor weights against the info table (notes);
9. gene layers: on the panel, bin and link equal;
10. ROIs: matched by title, then by shape; equal when they have the same parts, rings and points and every
    coordinate agrees within 0.001 µm, whatever point a ring starts at and whichever way it runs; the colour too
    (an ROI whose two title fields or two colour fields disagree is a difference: CartoScope writes them equal);
11. with a settings file only: layers in one side and not the other, the order they are stacked in, the shown
    mode and background variant, gene colour, opacity, visibility, radius (note), the view (1 µm, 0.01 zoom), title and
    description (note);
12. rotation, tilt or flip (note: not restored from a file on this build);
13. factors switched off: with a settings file a difference (settings show every factor; they cannot hide factors
    yet), otherwise a note;
14. `made_with`: absent (note: saved in CartoScope), or a settings, ROI, table or `catalog.yaml` file changed since
    (note).

Areas in sentences are planar µm² (mm² from 10⁶ µm²), computed here; CartoScope's ROI panel shows 0.99777 times the
planar area (the earth radius of its area routine differs from its map's).

## What the reader writes

`read FILE -o PREFIX` writes `PREFIX.settings.yaml` (write it again to get the same layers, ROIs and view),
`PREFIX.rois.geojson`, one CartoScope ROI file per ROI (`PREFIX.roi.<title>.geojson`), `PREFIX.<layer>.colors.tsv`
(columns `layer K name hex alias`) and, for names typed or uploaded in CartoScope, `PREFIX.<layer>.names.tsv`,
`PREFIX.extra.json` (the time saved, tab state, rotation, hidden factors, layer options settings cannot express,
whole assets of a kind settings do not know) and `PREFIX.read.txt` (one sentence per group kept aside). It accepts
CartoScope's download, our file, and an online Bookmark record saved as JSON (options kept as text).

## Limits

Of the CartoScope build the format was read on (stated in the skill, not worked around):

- rotation and flip are not restored from a file;
- a file whose Dataset was changed by hand is opened without a warning;
- a session opened from a launch link has no layers and cannot be saved until one is added;
- the reader opens files up to 50 MB and 1000 layers and ROIs.

- a download needs a title and a description;
- the page counts as loaded several seconds before the layers and the view of a file are applied.

Of this first version (each refused or reported, never guessed): gene groups, hidden factors, Multi-sample datasets,
Datasets outside S3 and online Bookmarks are not written.

Seen restored from a written file on https://test.cartoscope.app on 2026-11-28 (not signed in; the public IgAN
kidney Dataset above, model `t12-f24`): the Dataset, the view to the last digit, the `sge` (dark) and `dapi`
backgrounds, the factor layer in RASTER and in HEX, the PTPRC gene layer with its colour (also hidden), ROIs with
titles and colours (one with a hole), and a names and a colours table for three factors, which the Factor drawer
shows under "Alias (Upload)" and on its swatches and UMAP. A file downloaded from each restored session checked
clean against its settings, and `read` then `write` of it checked clean too. Not settled: whether the RASTER map
itself takes the given colours, and given colours in HEX. Not tried: the cell, boundary, two-size hexagon and
single-pixel modes (the writer prints a note for them), a Multi-sample dataset (this Dataset has one Sample).
