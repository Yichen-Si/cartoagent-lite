# The Bookmark settings file

A small YAML file (or JSON, when its name ends in `.json`, with the same keys) that the writer turns into a
Bookmark file. Paths in it are relative to the file itself. The YAML reader takes block maps and lists, plain and
quoted values, `#` comments and one-line lists `[a, b]`; it refuses anchors, `|` and `>` texts and tabs, naming the
line. Write a colour in quotes (`color: "#FF00FF"`): an unquoted `#` starts a comment.

## Keys

| Key | Required | Default | Rule |
|---|---|---|---|
| `title` | yes | | 1 to 200 characters |
| `description` | no | `""` | at most 5000 characters |
| `dataset` | yes | | the address of the Dataset's `catalog.yaml`: `s3://<bucket>/<path>[/catalog.yaml]` or its `https://<bucket>.s3.amazonaws.com/...` form |
| `layers` | no | `[]` | list, bottom layer first; at least one layer or one ROI |
| layer `kind` | yes | | `background`, `factor` or `gene` |
| layer `id` | yes | | background: a key of `assets.basemap`; factor: the id of an entry of `assets.factors` (exact text); gene: a gene of the panel (exact case) |
| layer `opacity` | no | `0.8` | a number from 0 to 1 |
| layer `visible` | no | `true` | `true` or `false` |
| background `variant` | no | the Catalog's `default` | `dark` or `light`, only for a background with both files |
| factor `mode` | no | the first the Catalog gives of cells_boundaries, boundaries, cells, raster, hex_coarse, hex_fine, hex, raw_pixel | any letter case; `cell&bound` is not accepted (write `cells_boundaries`) |
| factor `names` | no | the Catalog's names (its `alias` table, if any) | a names table (below) |
| factor `colors` | no | the Catalog's colours (its rgb table) | a colours table (below) |
| gene `color` | yes | | `#RRGGBB` (CartoScope would pick a random one, so it must be given) |
| gene `radius` | no | `2.2` | a number above 0 |
| `rois` | no | `[]` | list; an entry is a path, or a map with the keys below |
| roi `file` | yes | | a path or a `*` pattern, relative to the settings file; a pattern's files are taken in name order |
| roi `titles` | no | every ROI of the file(s), in file order | only these, in this order |
| roi `title` | no | | a new title, only when the entry gives exactly one ROI |
| roi `color` | no | the colour in the file, else `#00FFAA` | `#RRGGBB` |
| `view` | no | `fit: rois` when there are ROIs, else `fit: dataset` | exactly one of `fit: rois`, `fit: dataset`, `box: [xmin, ymin, xmax, ymax]`, `center: [x, y]` with `zoom: z` |
| view `canvas`, `margin` | no | `[1200, 800]`, `0.1` | the map size in pixels and the margin a fit or a box assumes |

Coordinates are the Catalog's micrometres. `fit: dataset` uses the extent in the header of the Dataset's
`genes_all.pmtiles`.

## ROI files

The writer reads CartoScope's ROI file (`{catalogId, title, color, zoomLevel, expectedLoadingOption, geometry}`), a
list of those, a GeoJSON Feature or FeatureCollection, or a bare Polygon or MultiPolygon, in micrometres. The title
is the file's `title`, else the feature's `title`, else its `name`, else the file name (only when the file holds one
ROI). Coordinates are copied as they are; a Polygon becomes a one-part MultiPolygon and an open ring is closed. Two
ROIs with one title are refused (CartoScope tells ROIs apart by title), and features that share a title are not
joined.

## Names and colours tables

Tab-separated, one header line, columns found by name in any letter case:

- the factor: the first of `K`, `index`, `factor`, `id`; when none is there, `name`;
- the name: `alias`; when there is none, `name` (unless `name` is the factor column);
- the colour: `hex` or `color` (`#RRGGBB`); when there is none, `R`, `G`, `B` (0 to 1 when no value is above 1,
  else 0 to 255);
- a row whose `status` is `rejected` is skipped; other columns are ignored; an empty name means "no name".

A factor with no row keeps the Catalog's name and colour. So a cartoagent Names table, the `colors.tsv` the reader
writes, a cartloader rgb table and a cartloader alias table all work as they are. Names given this way are written
with `alias_source: "upload"`, the setting under which CartoScope shows a Bookmark's own names.

## What the writer refuses

Nothing is written; the message says what to change.

| Case | Message (example) |
|---|---|
| a key that is not read | "The settings file has a key 'colour' that is not read here; the keys of a gene layer are kind, id, color, opacity, radius, visible." |
| no title, no dataset, no gene colour | "The settings file needs a title." / "Gene layer <GENE> needs a color (#RRGGBB ...)." |
| nothing to show | "The settings file lists no layer and no ROI, and CartoScope cannot open an empty Bookmark." |
| an address that is not on S3 | "The Dataset address '...' is not an s3:// address or its https://<bucket>.s3.amazonaws.com form." |
| a Multi-sample dataset | "This Catalog holds several Samples; a Bookmark file is written for one Dataset only: give the address of one Sample's catalog.yaml." |
| a layer the Catalog lacks | "The Catalog has no factor layer '<model>'; it has: ..." (the same for a background) |
| a mode the Catalog does not give | "Factor layer <model> has no mode 'cells' in this Catalog; it has: hex, raster, raw_pixel." |
| a gene not on the panel | "Gene <GENE> is not on the panel of this Dataset." |
| one layer twice | "The settings list the factor layer <model> twice." |
| `variant` on a one-file background | "Background dapi has one file, so it takes no variant." |
| hidden factors, gene groups | "Hiding factors is not written to a Bookmark file yet." / "A gene group is not written to a Bookmark file yet; list each gene as its own layer." |
| an ROI file missing or not an ROI file | "ROI file rois/x.geojson was not found (looked beside the settings file)." / "... is not an ROI file: it holds no polygon." |
| a title asked for that is not there | "ROI file rois/x.geojson has no ROI titled '...'; it has: ..." |
| two ROIs with one title, an ROI with no title | "Two ROIs are titled '...' (a.geojson, b.geojson); CartoScope tells ROIs apart by title, so give one of them another title." / "An ROI of rois/x.geojson has no title; give one with title: in the settings." |
| the view | "The view gives both a box and a centre; give one." / "The view box needs xmin < xmax and ymin < ymax." / "The view asks to fit the ROIs, but the settings list no ROI." / "The extent of this Dataset could not be read, so give the view as a box or a centre and zoom." |
| a names or colours table | "Names table x.tsv has a row for factor <K>, but layer <model> has factors 0 to <n>." / "Colours table x.tsv: 'red' is not a colour of the form #RRGGBB." |
| too large | "The Bookmark would be 61 MB; CartoScope opens files up to 50 MB. Use fewer or simpler ROIs." / "The Bookmark would hold 1204 layers and ROIs; CartoScope opens up to 1000." |

Notes, printed but not refusals: a shown mode other than RASTER and HEX ("has not been tested from a file"), and
"The pixel table of this Dataset could not be read, so the RAW_PIXEL mode is taken as offered."
