---
name: spatial-maps
description: >
  Draw pixel-aligned spatial maps: factors and genes for an ROI or a box, with outline, scale bar and legend;
  with the installed command also cell clusters, cell polygons, hexagons, molecules, image rasters (DAPI, H&E),
  whole Samples, panels and the interactive map. Use for "show me a map of X", "draw factor / gene / cell type X",
  "where is X on the tissue", "DAPI", "H&E", "make a panel", "interactive map".
---

<!-- This file is kept in cartoagent-lite (skills/spatial-maps/; lite/skills/spatial-maps/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Spatial maps

A map shows where something is on the tissue: the factors of a model, or a few genes, drawn pixel by pixel for a
region of one Sample. Coordinates are the Catalog's micrometres, the ones CartoScope shows. Every map of the same
box at the same micrometres per pixel has the same size and the same bounds, so maps of different things lie on
top of each other pixel for pixel. Each map comes with a small file that says where it sits on the tissue, a
legend table, and a scale bar.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** A factor map or a gene map of a region runs anywhere that can read the Dataset over https and
run punkst: punkst reads the molecules of the box and draws them. A Linux x86_64 session (glibc 2.28 or newer)
fetches the punkst release by itself; elsewhere punkst must be installed. Only the tiles the box needs are read:
a field of a few hundred micrometres takes seconds.

## What can be drawn

| Map | No install (the scripts) | The installed command |
|---|---|---|
| the factors of a model, for an ROI or a box | yes | yes |
| a few chosen factors, the others in one muted colour | yes | yes |
| up to 4 genes, one colour each | yes | yes |
| ROI outline, scale bar, legend table, the map with its legend as one picture | yes | yes |
| an image of the tissue (DAPI, H&E) and cell boundaries, as layers of one picture | yes | yes |
| several layers in one picture: image, factors, genes, cell boundaries, ROI outline | yes | yes |
| a whole Sample | not yet | yes |
| the most frequent label of each pixel, a region cut out by a polygon | not yet | yes |
| a map turned to match CartoScope (y up) or by an angle | not yet | yes |
| single molecules as points | not yet | yes |
| several maps as one panel with shared legends | not yet | yes |
| hexagons, cells filled by cluster | not yet | yes |
| a live map with pan and zoom | no | yes, in JupyterLab |

When the user asks for a map of a "not yet" row and only the scripts are there, say so in one sentence and offer
what can be drawn (a factor or gene map of the same region). Do not draw the missing kind with code of your own.

## 0 · What to draw

| The user asks | Draw |
|---|---|
| "show me this region", "what is here" | the factor map of one model |
| "where is this factor / cell type" | that factor in its colour, every other factor in one muted dark colour |
| "where is this gene", "draw these genes" | a gene map, with every molecule in grey under it so the tissue shows |
| "over DAPI", "on the H&E", "with the cell boundaries", two things in one picture | several layers in one picture (section 6) |
| a structure they name but no region | first find or define the region: skill `define-regions` |
| "which Dataset", "which model" | skill `find-datasets` |

Start with the plain map. Add something (a second factor, another colour, a finer scale) only when the user asks
or the plain map cannot be read.

## 1 · The region

- An ROI file (CartoScope GeoJSON in micrometres): one map per region, padded a little so the surroundings show,
  with the outline drawn on it.
- A box in micrometres, read off CartoScope or an earlier map: one map. ROIs given with a box are only outlined.
- A box whose edges are not multiples of the micrometres per pixel is widened outward to them, so that maps of
  other boxes share one pixel grid. The run says which box was drawn.
- Maps are drawn with y running down the image, as the tools write them. CartoScope shows y up. Say so when the
  user compares a map with CartoScope.

## 2 · The factors or the genes

- Print the model's factors with their names and top genes (commands page) and choose from that table. Never
  choose a factor from memory of what a cell type "should" be called, and never from its number alone.
- Names that nobody reviewed are draft names. The run says when the names are drafts: say so with the map.
- A gene map shows at most 4 genes. More colours cannot be told apart: draw several maps.
- Check that a gene is on the panel before promising a map of it; the run stops with the nearest names when it is
  not.

## 3 · Scale

- Micrometres per pixel: leave the default for a factor map (it follows the Sample's molecule density). Gene
  molecules are sparse: a gene map reads better about twice as coarse.
- A field of a few hundred micrometres is the size these maps are made for. A box of several millimetres at the
  default scale is a very large image that shows little: use a coarser scale, or draw a smaller field.

## 4 · How a pixel gets its colour

- In a factor map each molecule takes the blend of its most probable factors' colours, and a pixel shows the
  average colour of its molecules. A pixel with molecules of two factors is a blend that belongs to neither. Say
  "posterior-blended" in a caption.
- Black means no molecule. When only chosen factors are drawn and the others are left out, black also means
  "another factor": give the others a muted colour so that the two can be told apart.
- In a gene map each molecule of a chosen gene is one coloured pixel; the grey under it is every molecule of the
  box. It is transcript density, not a stain: it outlines tissue and lumens but is not DAPI or H&E.

## 5 · Look before reporting

Open every image and look at it. Check: the structure is in the frame and the outline is where expected; the
colours can be told apart and match the legend; the map is dense enough to read (else change the scale); black
areas are understood. Never describe a map you did not see.

## 6 · Several layers in one picture

One picture can stack layers on one pixel grid. The layers are listed bottom to top, and they are drawn in exactly
that order. The six usual stacks:

| Wanted | Layers, bottom to top |
|---|---|
| DAPI with factors | `dapi`, `factors:<model>` |
| DAPI with transcripts | `dapi`, `genes:<GENE1>+<GENE2>` |
| DAPI with cell boundaries | `dapi`, `cells` |
| cell boundaries with factors | `factors:<model>`, `cells` |
| cell boundaries with transcripts | `cells`, `genes:<GENE1>+<GENE2>` |
| three layers | `dapi`, `cells`, `genes:<GENE1>+<GENE2>` |

- A layer is an image by its name in the Catalog (`dapi`, `hne`, another stain), `factors:<model>`,
  `genes:<GENE1>+<GENE2>`, `cells` (cell boundaries) or `roi` (the outline of the ROI file).
- Also: `hexagons:<model>` (the model's hexagons, each filled with the colour of its top factor; no punkst) and
  `cells,fill=cluster` (cells filled with the colour of their cluster). Both take `only=` like the factor layer.
- The view of a Bookmark (a Bookmark file or its settings file) can be drawn as one still picture: its layers,
  colours, ROIs and area. The reference page gives the command.
- An image keeps the colours of its tiles. A stain such as DAPI is see-through and may sit anywhere in the list.
  H&E is solid: it can only be the first layer.
- To put a few factors in focus, name them in the factor layer (`only=<K>+<K>`): they keep their colours and all
  others get one muted colour.
- Auto mode is on by default. It chooses what was not set: opacity, line and dot styles, the brightness of a dim
  stain, gene colours, and another colour for a factor whose colour is too close to a stain (never the stain's
  colour). The legend shows the colours used. With auto off the colours are the user's, and a clash is only
  written in the caption file.
- Everything the user named is drawn, however crowded: any number of genes, every layer. Do not leave out or
  reorder what was named; ask when a choice is the user's (which factors, which genes).
- The figure holds the picture, its legend and a scale bar, and no caption text. The caption is a separate
  Markdown file beside it: the layers bottom to top, the scale, and what could mislead (a colour that was changed
  or that clashes, molecules without factor labels, a crowded layer).

After drawing: open the figure, read the caption file, change one setting, draw again.

| Seen in the figure or the caption | Change |
|---|---|
| the image is hidden under the factor map | name a few factors (`only=`), or lower the factor layer's `opacity=` |
| the nuclei are faint | raise the image's `brightness=` |
| a gene's dots run together | a smaller `size=`, or a smaller box |
| the cell boundaries read as a mesh | a smaller box |
| two colours are close (the caption says which) | set `colors=` or `color=` on that layer |

Give the caption file's text with the figure when you show it; do not write the caption into the image.

## Report back

- each image with its path and one line on what it shows;
- the Dataset, the model, the region (the ROI file or the box) and the micrometres per pixel;
- which factors or genes were drawn and in which colours, and whether the names are drafts;
- the scale-bar length;
- for a gene map with the grey background: that the grey is transcript density, not a stain;
- for several layers in one picture: the layers bottom to top and the notes of the caption file.

To find or define the region first, use the skill `define-regions`; for the marker genes of the factors on the
map, the skill `marker-dotplot`; to explore the region in CartoScope, the skill `cartoscope-bookmark`.

## Choose the input for a punkst analysis

Use the map and marker-dotplot modules. They choose a PMTiles analysis route when the selected punkst supports it and the requested output can be generated from it.
Use published catalog summary tables when they answer the whole-sample question.
For a one-off ROI calculation, prefer a punkst command that accepts the vector PMTiles
and the ROI. Use the archive's highest zoom and the catalog's model prefix and full factor
count for molecular analyses. Set the worker count on operations that support it.

For repeated molecule analyses and for embedding or polygon exports, follow
the [Punkst input and export recipes](reference/lite.md).
