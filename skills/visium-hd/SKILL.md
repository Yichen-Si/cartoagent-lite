---
name: visium-hd
description: >
  Work with Visium HD / SpaceRanger Datasets: what a molecule record is (one gene in one 2 µm bin), square-bin
  models and SpaceRanger cells as layers, the H&E image, maps of 2 µm bins, pixel-mode vs single-molecule decodes,
  and coverage. Use for "Visium HD", "SpaceRanger", "2 µm bins", "square bins", "H&E", "jitter", "pixel mode vs
  single-molecule mode", "why is coverage below 1".
---

<!-- This file is kept in cartoagent-lite (skills/visium-hd/; lite/skills/visium-hd/ in a cartoagent checkout). A
     copy elsewhere is made by a build step: do not edit a copy. -->

# Visium HD / SpaceRanger Datasets

A Visium HD Dataset holds RNA captured on a grid of 2 µm bins, imported by cartloader from a SpaceRanger run. Most
of what works on any Dataset works here (maps, composition, crosstabs, marker genes, tests between regions). This
skill says what is different: what one row of the molecule file is, how SpaceRanger's squares and cells become
layers, the H&E image, why maps of bins need care, how to compare two decodes of one fit, and how to read coverage.
The analyses themselves are in their own skills (`spatial-maps`, `compare-annotations`, `compare-conditions`,
`marker-dotplot`, `define-regions`); read this one next to them.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read the Dataset over https and run punkst. A Tissue section holds hundreds of
millions of records: work on regions (an ROI or a box of a few hundred µm to a few mm), not whole Samples. A region of
1 mm takes seconds.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| find Visium HD Datasets and list their models, square-bin models and SpaceRanger cells | yes | yes |
| factor and gene maps of a region, drawn at the bin size | yes | yes |
| the H&E image under factors, squares filled by cluster or cell outlines, in one picture | yes | yes |
| composition of regions by factors, square bins and SpaceRanger cells, with the coverage of each | yes | yes |
| crosstab, Sankey and marker shares of square bins or cells against factors | yes | yes |
| marker dot plots of factor, square-bin and cell models | yes | yes |
| genes that differ between two regions within the factors of a factor model | yes | yes |
| two decodes of one fit that the Dataset publishes as two models | yes | yes |
| maps of jittered molecules (each record spread around its bin centre) | not yet | yes |
| the H&E as an image file at native resolution, and a check of its registration | not yet | yes |
| the check that the molecule file keeps every record and label | not yet | yes |
| square pseudo-cells as single-cell data | not yet | yes |
| a second decode kept only in a local Run directory | not yet | yes, with a server and local data |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer what the
scripts do.

## 1 · What a record is

- cartloader writes one row per bin and gene, with a count (the UMI count, mostly 1). A row is a *record*, not a
  molecule. Every sum here weights by the count, so masses, shares and totals are UMI counts; a count of rows counts
  records.
- In most Datasets every record of a bin sits at the bin centre: tens of records share one position, on a 2 µm
  lattice that is slightly turned against the µm axes. Some Datasets were imported with each record moved to a
  place of its own inside its bin. A factor map at 0.5 µm per pixel shows which: a regular grid of dots means bin
  centres.
- A molecule file can keep only the most probable factor of each record, or the three most probable. The Dataset's
  description of the file says which.

## 2 · Square bins and SpaceRanger cells as layers

A Visium HD Dataset usually carries, besides the factor models:

- **Square-bin models** (ids such as `<name>-sq008`, `<name>-sq016`): SpaceRanger's clusters of 8 µm or 16 µm square
  bins. Read them as cell types mixed at the edges of the squares.
- **The SpaceRanger cell model**: SpaceRanger's cells from the H&E and their clusters.

Each gives a layer `<model>-cell`. Visium HD records carry no cell id, so the cluster reaches each record **by
position**: each bin position takes the cluster of the square that holds it, or of the cell outline that holds it.
A position in no square or cell, or in one without a cluster (squares off the tissue), has no label: it is missing,
never a class. A cell model that has no file of outlines cannot be placed on the records.

- **Coverage.** Squares cover nearly all of the tissue; cells less (the bins between cells), often 70 to 97 % of the
  count. Give the coverage next to every share.
- **Cluster numbers** are the Catalog's (counted from 0), not SpaceRanger's "Cluster N". In a Multi-sample dataset
  SpaceRanger clustered each Sample on its own: cluster K of one Sample is not cluster K of another, so never pool
  them. Cluster names are drafts until the user approves them.
- A square or cell layer has one label per record: weighted and hard counts give the same shares for it.
- Genes that differ between regions are tested within the factors of a factor model, not within squares or cells.

## 3 · The H&E image

- The H&E is an image layer of the Dataset (`hne`), stored as tiles in zoom levels; each level halves the µm per
  pixel of the one below. The top level can be enlarged from the scan: compare its µm per pixel with the scan's own
  (about 0.27 µm for SpaceRanger images); the level below is about native.
- Draw it in the same frame as the factor, square or cell layers, so that they line up pixel for pixel. Look at it:
  the tissue sharp, no seams, white where the slide is empty.
- How well the image is registered to the records was not measured by the import. Before reading details of a map
  against the H&E, check structures you can see in both (nuclei-dense bands, lumens, vessel walls).

## 4 · Maps of 2 µm bins

- At 0.5 µm per pixel a factor map of bin-centre records paints one dot per bin, with the labels of the bin's records
  blended. At 2 µm per pixel (the bin size) the map fills, with a few empty pixels where the turned lattice misses
  one; at 4 µm it is solid but coarse.
- A jittered molecule map spreads each record's UMIs as points around the bin centre and gives each pixel the most
  common label of its points. The jitter is a way of drawing, not data: write "molecules jittered ±J µm around their
  bin centre" in the caption, and keep the same jitter and seed for maps that must line up.
- A picture of squares filled by their cluster shows SpaceRanger's own view; a factor layer drawn over it at half
  opacity shows where the factors split a square.

## 5 · Pixel-mode and single-molecule decodes

One fitted model can be decoded two ways:

- **single-molecule mode**: each record gets its own three most probable factors. Soft: on 2 µm bins with many
  factors the top probability is often about 0.5, and one bin holds several top labels.
- **pixel mode**: probabilities per pixel on a fixed grid (for example 0.5 µm); each record takes the label of its
  pixel. On 2 µm bins this is close to one hard label per bin.

Compare them **only when the Dataset holds both** for the same Sample (two models, each with its own layer), and check
first that they are decodes of one fit: the same K, and a near one-to-one match of their factors (skill
`compare-models`). Then:

- Agreement is the diagonal of the crosstab (the same factor in both) over the total. Weighted and hard crosstabs
  give different diagonals: say which. At large K partial agreement is expected: read the off-diagonal pairs
  (neighbouring factors that trade mass) before calling it disagreement.
- Compare shares of the labelled mass, not masses.
- When the other mode exists only as a separate Dataset, its records are not in this molecule file: there is no
  crosstab of records. Say so, and offer composition of the same ROI file in each Dataset (only when both show the same
  bounds, that is the same SpaceRanger run).

## 6 · Coverage

Coverage is the labelled mass over the total count. A single-molecule decode with many factors spreads probability
beyond the three most probable factors, so its weighted coverage is below 1 (about 0.9 at K near 200) because of that
cut, not because records are unlabelled; a file that keeps only the top factor gives a weighted coverage equal to
the mean top probability. Hard counts count every record with a top label, so their coverage shows the truly
unlabelled share. Say which next to every coverage of a single-molecule decode. Pixel mode is about 1.

When most records of a region come back without a label of a model, the labels were lost when the molecule file was
read, not in the data: the commands page says what to do. Never report shares from such a region.

## 7 · Read the result

- Open every image and look at it. Factor maps: structures visible, no bin-sized blocks or dot grids unless you chose
  them. H&E: sharp, white background, in line with the factor map of the same frame.
- Give the coverage of every layer, the cut note for single-molecule decodes, and the way of counting.
- Square and cell clusters, and factor names from the Dataset, are drafts written by an AI or a clustering, not
  reviewed: say so.
- Shares and crosstabs describe; they are not tests. One region is an anecdote; several regions of one Sample are one
  Sample.
- No caption text in a figure: the caption file beside it holds the caption.
