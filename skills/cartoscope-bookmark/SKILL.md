---
name: cartoscope-bookmark
description: >
  Keep a CartoScope view as a Bookmark file: write one from a settings file with no browser, check one against
  the analysis, read one back into ROI files and settings, and upload or download it in CartoScope with no
  account. Use for "make a bookmark", "bookmark file", "is this bookmark reproducible", "open this bookmark",
  "download the bookmark", "restore the session".
---

<!-- This file is kept in cartoagent-lite (skills/cartoscope-bookmark/; lite/skills/cartoscope-bookmark/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# CartoScope Bookmark files

A **Bookmark file** is the JSON file CartoScope downloads ("Save and share current work" > Offline > Download) and
opens again (the **Bookmark** button of the catalog page). It names one Dataset and holds the layers (background,
factor, gene), the ROIs and the view. It needs no account, nothing is stored on a server, and it can be written,
checked and read with no browser at all.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Write, check and read: anywhere (a laptop, a server or a hosted chat box; they read the
Dataset's public `catalog.yaml` over https). Upload and download: a browser driven with Playwright, or the user's own
clicks.

## Files first

A Bookmark is first a file. Use an online Bookmark (a link) only when the user asks for a link (last section).

1. **Write.** Put what the view should show in a small **settings file** (YAML): the Dataset by the address of its
   `catalog.yaml`, the layers, the ROI files and the view. The writer turns it into a Bookmark file. It builds the
   Dataset block and every link from that one `catalog.yaml`, and adds one key of its own, `made_with` (the settings,
   the ROI and table files with their sha256, the writer version), which CartoScope ignores. The same inputs give
   the same bytes: no time stamp, no random id.
2. **Check.** Run the check on the file against the same settings right after writing it. It must report no
   difference.
3. **Hand over or upload.** Give the user the file and the steps of "In CartoScope" below, or open it yourself with
   the upload script (no sign-in).
4. **Download and read.** When the user changed the view in CartoScope (drew or renamed ROIs, changed layers), have
   them download the session as a file, check it, and read it back: the reader writes the ROIs as ROI files
   (CartoScope's format, micrometres), a settings file that writes the same Bookmark again, names and colours tables,
   and a side file with what settings cannot express (tab state, rotation, hidden factors), plus one note per group.

Check every file that came from elsewhere before using it: a downloaded file, a file a colleague sent, a file
written by hand.

## The settings file

```yaml
title: <title shown in CartoScope>
description: <one line>
dataset: s3://<bucket>/<path>/catalog.yaml
layers:                       # bottom layer first; ROIs always go on top
  - kind: background
    id: sge                   # a key of assets.basemap in catalog.yaml
  - kind: factor
    id: <model>               # the id of an entry of assets.factors
    mode: raster              # one of the modes the Catalog gives for it
    names: <model>.names.tsv  # optional: names given by the analysis
  - kind: gene
    id: <GENE>
    color: "#FF00FF"          # required for a gene (in quotes)
rois:
  - file: <rois>.geojson      # CartoScope ROI files or GeoJSON, micrometres; relative to this file
view:
  fit: rois                   # or fit: dataset | box: [xmin, ymin, xmax, ymax] | center: [x, y] with zoom: z
```

Every key, its default and what the writer refuses are in [reference/settings.md](reference/settings.md). A worked
example on a public Dataset is `data/examples/igan_infiltrates.bookmark.yaml` in the cartoagent-lite folder (two
regions over a gene and a factor layer, with a names and a colours table).

## What the check compares ("reproducible")

A Bookmark is reproducible from the analysis when the check finds no difference. It compares, and says each
difference in one sentence:

- what CartoScope's file reader would refuse (version, kind, Dataset address, value types, 50 MB, 1000 layers);
- the Dataset: the address, its id, bucket and provider, and that every layer and ROI comes from that Dataset (its
  `catalogId` and the folder of its links);
- each background, factor and gene layer: present in the Dataset's `catalog.yaml`, with the ids and links the
  Catalog gives (the gene's bin too);
- the factor names and colours: as the analysis gives them (a names or colours table), else as the Catalog gives;
- each ROI: equal to an ROI of the given ROI files (title, then shape to 0.001 µm, ignoring where a ring starts and
  its direction), and its colour;
- with a settings file also: the list of layers and the order they are stacked in, the shown mode, gene colours,
  opacity, visibility, factors switched off (settings show every factor), the view, the title;
- notes only: rotation or flip, a file with no `made_with` (saved again in CartoScope), a settings, ROI or table
  file changed since the file was written, top genes or factor weights that differ from the Catalog's tables.

With a Dataset address and ROI files in place of settings (a Bookmark drawn in CartoScope), the comparisons that
need settings are skipped and the result says so. Notes never make the check fail.

## In CartoScope (no account)

Give the user these steps as they are:

> **Open a Bookmark file in CartoScope (no account).** 1. Open `<site>/datasets`. 2. Top right, click **Bookmark**
> (between "URL" and the library menu). 3. Choose the `.bookmark.json` file. 4. Click **Preview**, then **Open
> bookmark**. The Dataset opens with the layers, the regions and the view of the file.
>
> **Save what you see as a Bookmark file (no account).** 1. Click **Save and share current work** (the bookmark
> icon). 2. Type a title and a description (CartoScope asks for both). 3. With no account the type is Offline;
> click **Download**. Send me the file, or tell me where it is.

`<site>` is the test site, https://test.cartoscope.app, unless the commands page says how it was set to another.
The upload and download scripts do the same steps with Playwright, never sign in and never save anything online;
the only thing sent to the site is the file chosen in the page. The upload script uses the current tab when it is
empty and a new tab otherwise, and says which; run the download script in the tab that holds the session. After every scripted upload,
download the session again and check that file against the same settings: only notes are expected.

## Known limits of the test site

Stated as they are; do not work around them.

- **Rotation and flip are not restored from a file.** A file with a rotation or a flip opens unrotated; the writer
  always writes none, and the check and the reader note any it finds.
- **A file whose Dataset was changed by hand is opened without a warning**: CartoScope shows the other Dataset's
  name while it draws the layers from the old links. That is why the writer builds the Dataset block and every link
  from one `catalog.yaml`, and why the check is run on every file that came from elsewhere (it reports such a file).
- A session opened from a launch link starts with no layers, and CartoScope cannot save it until a layer is added.
- `made_with` is dropped when CartoScope saves the session again; its absence means the file was saved there.
- The extent shown depends on the user's window: a fitted view assumes a 1200 x 800 map with a 10% margin. The
  writer asks for the Layer drawer to start closed (`extras.openLayerDrawer: false`): open, it covers the left of
  the map and the fitted regions are off-centre. A drawer opened later covers part of the view in the same way.
- The page counts as loaded several seconds before the layers and the view of the file are applied; the upload
  script waits for them, and a person should too before judging what came up.
- A download needs a title and a description ("Title and description are mandatory to create a bookmark.").
- Limits of the reader: 50 MB and 1000 layers and ROIs per file.
- A file keeps ROI renames (an online Bookmark restore did not).
- Seen restored from a written file on the test site (2026-11-28, a public single-Sample Xenium Dataset): the
  Dataset, the view to the last digit, a two-file and a one-file background (such as DAPI), a factor layer in the
  RASTER and in the HEX mode, a gene layer with its colour, a hidden layer, layer opacity, ROIs with their titles and
  colours (an ROI with a hole too), and names and colours given by the analysis: the Factor drawer shows the names
  under "Alias (Upload)" and the colours on its swatches and its UMAP. A file downloaded from each restored session
  checked clean against the settings (notes only).
- Not settled: whether a RASTER layer on the map takes the given colours (it looked as it does with the Catalog's;
  a raster is drawn in advance), and the given colours in the HEX mode.
- Not tested from a file yet (the writer writes them and says so in a note): the factor modes for cells and cell
  boundaries, the two hexagon sizes of a model that has both, and the single-pixel mode.
- Not written yet (the writer refuses them): gene groups, hidden factors, Multi-sample datasets, Datasets outside S3.

## Online Bookmarks (signed in)

An online Bookmark (a link) needs an account and is saved only when the user asks for a link; the commands page says
how. Never sign in for the user; approve each online Bookmark on its own; always Unlisted, never Public.
