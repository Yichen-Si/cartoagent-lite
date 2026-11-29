---
name: marker-dotplot
description: >
  Draw the marker-gene dot plot of a layer, for the whole Sample or inside ROIs. Runs anywhere. Use for "dot plot
  of marker genes", "marker genes for each factor", "genes by label".
---

<!-- This file is kept in cartoagent-lite (skills/marker-dotplot/; lite/skills/marker-dotplot/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Marker dot plot

One figure that shows which genes mark which label of a layer: every label is a row, every gene a column, and
each dot says how much of the gene the label holds and how strongly the gene is enriched there. The labels are
the factors of a model, the clusters of segmented cells, or labels brought from elsewhere.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere with network access to CartoStore (the public bucket the Dataset is deployed in): a
laptop, a server or a hosted chat box. For the whole Sample it reads a few small tables; no map file and no model
fit. Inside ROIs it also reads the molecules of the regions with punkst (a Linux x86_64 session fetches punkst by
itself; elsewhere punkst must be installed).

What every part of the figure and every column of its table means is in [reference/dots.md](reference/dots.md).
Read it before describing a dot plot to the user.

This skill draws the figure. It does not name the labels and does not decide what a label is.

## 0 · What to settle first

- **The Dataset and the model.** The Dataset is given by its Catalog address; the model (layer) by its id as the
  Catalog writes it. When the user named no model and the Dataset has several, list them and ask.
- **Which genes.** Either the user's own list, or the top marker genes of each label from the Dataset's published
  marker table. Say in the answer which of the two it was. Do not pick genes from memory of what a cell type
  "should" express.
- **Which labels.** Every label by default. A few chosen labels plus one row for all the others is the usual
  form when the question is about one structure.
- **Which scope.** The whole Sample, or the molecules inside ROIs (ROI files from the skill `define-regions`, or
  drawn in CartoScope). Inside ROIs the default rows are the labels that hold a fair share of the regions'
  molecules, largest first, and the genes are the ones the whole-Sample plot would pick for those labels, so the
  two figures can be read side by side.

## 1 · Draw

Run the draw command of the commands page. Read what it prints: the tables it read, the notes, the files it
wrote and the caption.

## 2 · Look at the figure

Open the image and look at it yourself before saying anything about it. Check that every label has its row,
that the genes read left to right in the order asked, and that no name is cut off. With many labels the figure
is wide: fewer genes per label, or chosen labels, read better.

## 3 · What the dots mean

- **Size** is the share of the gene's counts that the label holds, among all labels of the layer (inside ROIs:
  among the molecules inside the regions). A gene found in one label only is one large dot; a gene spread over
  many labels is a row of small dots.
- **Colour** is the enrichment of the gene in the label against all other labels of the same layer (inside
  ROIs: inside the regions), as log2. Red is enriched, blue is depleted.
- It is **never** the fraction of cells or pixels that express the gene, and never a comparison between two
  layers or two Datasets. Do not describe it in those words.
- Never use another measure in this figure (counts per million, colours scaled per gene, a share of all counts)
  and never draw it with plotting code of your own.

## 4 · Change the look, not the numbers

The run writes the table behind the plot. To change sizes, fonts, the order or the choice of genes, redraw from
that table with the redraw command of the commands page; nothing is computed again.

## Report back

Give the path of the image, then the caption the run wrote, in its words: which count table the sizes come from
(or which regions), how the genes and the rows were chosen, and whether the names are reviewed names or drafts. Names that nobody reviewed are
called draft names in the title or the caption. Say what you saw in the figure and what the table shows; when
you could not view the image, say so and report only the table.
