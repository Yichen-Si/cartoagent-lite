---
name: compare-annotations
description: >
  Compare annotation layers of one Sample in regions: pixel programs, cell clusters; crosstabs with
  agreement, composition, label groups, marker shares, Sankey flows. Use for "segmentation vs pixel
  factors", "compare cell types with programs", "what does segmentation miss", "crosstab", "Sankey",
  "label groups".
---

<!-- This file is kept in cartoagent-lite (skills/compare-annotations/; lite/skills/compare-annotations/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Compare annotation layers

One Sample often carries several sets of labels for the same molecules: the factors of a pixel model, the clusters
of segmented cells, the same cluster profiles decoded per pixel, labels projected from a reference. Each is a
**layer**. This skill puts two layers side by side on the same molecules of the same regions: which label of one
goes with which label of the other, how well the two agree, what each leaves without a label, where the molecules of
known marker genes go, and the same comparisons with the labels merged into a few named groups.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read the Dataset over https and run punkst: the molecules inside each region
are read with punkst from the Dataset's molecule file, and the cluster of each cell from the cell model's file of
cells. A region of a few hundred micrometres takes seconds to a minute. Reading a whole Sample is not done by the
scripts.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| crosstab of two layers in regions (a pixel model against the clusters of segmented cells, or two pixel models), with the agreement of the two layers and a heatmap | yes | yes |
| how much of a region, and of each factor, lies in no cell | yes | yes |
| composition of the same regions by each layer, with the coverage | yes | yes |
| label groups: the labels of both layers merged into a few named groups, for the composition and the crosstab | yes | yes |
| marker shares: where the molecules of marker genes go, label by label | yes | yes |
| Sankey flows between the labels of two layers | yes | yes |
| a test of each pair of labels (p-values from punkst) | not yet | yes |
| the marker ceiling (the most one label per cell can reach) | not yet | yes |
| Sankey flows across three layers, the dot-style crosstab, several regions as one, whole Samples, one colour table for all layers | not yet | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer what
the scripts do. Do not compute a missing part, and no p-value, with code of your own: a test of your own would treat
every molecule as an independent observation, and its p-values would be far too small.

## 0 · What to settle first

- **The layers.** A pixel model (its factors), the clusters of segmented cells (each molecule takes the cluster of
  its cell), or the cluster profiles decoded per pixel. The cluster profiles decoded per pixel against the clusters
  of the cells themselves isolates segmentation: the profiles are the same, so every disagreement comes from where
  the cell outlines are. Do not drop a layer because it looks bad; ask which layers belong in the comparison.
- **The regions.** ROI files in µm (skill `define-regions` finds or writes them), or a box. Use the same regions
  for every layer. Say how they were chosen, and by whose labels: regions picked with one layer's labels favour
  that layer.
- **The way of counting.** Weighted (the default: each molecule is shared among its up to three most probable
  labels of each layer) or hard (each molecule counts once, for its most probable label). The clusters of cells
  are always one label per molecule. The settings file of each run states which was used.

## 1 · The crosstab

Rows are the labels of layer A, columns the labels of layer B. For each pair the table gives the mass of the
molecules that carry both labels (`joint`), the share of the row (`frac_of_a`) and of the column (`frac_of_b`), and
`log2oe`, the log2 of the observed mass over the mass expected if the two layers were unrelated. Only molecules
labelled in both layers count; `both_coverage` says what share of the region that is.

The summary gives, per region, two numbers for the agreement of the two layers over those molecules: NMI (0 =
unrelated, 1 = one layer determines the other) and ARI (0 = chance, 1 = the same partition). With weighted counts
ARI is an approximation: quote it from a run with hard counts, or say so.

## 2 · Molecules in no cell

A layer of cell clusters has no label for a molecule that lies outside every cell, or in a cell that has no
cluster. With such a layer the crosstab holds these molecules as rows of their own, `no cell` and `cell without a
cluster`, and the summary gives their share of the region. Their row says which factors of the pixel model the
molecules outside cells belong to, and what share of each factor lies outside cells: this is what segmentation
misses in that region.

A large `cell without a cluster` share is usually a reading problem, not biology: the commands page says how to
see it and what to do.

## 3 · Label groups

Many labels make a crosstab hard to read, and two layers rarely name their labels alike. A groups table merges the
labels of each layer into a few named groups (immune, tubule, vessel, ...), the same groups for both layers, so the
two can be compared group by group. A molecule's labels that fall in one group are added up; molecules with no label
stay without one.

- **The groups are the user's decision.** Draft the table from the label names and, better, from each label's marker
  genes (skill `characterize-programs`); show it and wait for the user's word before you read any number.
- **Map labels by number, not by a name pattern, when the names were written by an AI**: such names are wrong often
  enough that a pattern puts a label in the wrong group. Read the table of every label with its group (the commands
  page says how) before you use it.
- A label that holds two biologies gets a group of its own; never force it into one to fit an expectation. One
  catch-all group (`other`, marked as background) takes what no group claims.
- Report the groups table with the numbers: every share of a group rests on which labels went into it.

## 4 · Marker shares

For a few marker genes of one cell type (a gene set), the share of their molecules that each label of a layer
receives inside the regions: a label that should own these molecules but receives few of them is a sign of a wrong
call, a mixed label, or molecules the layer leaves without a label (`No call`).

- **Fix the gene sets and their matching labels before you read any share**: propose the genes and, for each layer,
  the labels that should own them; show them to the user and wait. Never choose them after seeing the numbers. Give
  each layer the same kind of matching labels, or say why not.
- Quote the share in the matching labels with the coverage (the share of the set's molecules that have a label of
  the layer), and the same share of the labelled molecules when the coverage is below 1.
- A few hundred molecules give a rough share; say how many molecules each share rests on.
- Molecules of one gene set are not independent observations: the shares describe, they are not tests.

## 5 · Sankey flows

The crosstab as flows: the labels of one layer on the left, those of the other on the right, a band as wide as the
molecules that carry both. It shows at a glance which labels split and which merge. Draw it from the crosstab of one
region; with label groups first when there are many labels. With a layer of cell clusters, the molecules in no cell
and in a cell without a cluster are nodes of their own, so both columns hold the same molecules.

## 6 · Read the result

- **Quote the coverage first**: the molecules of the region, the share labelled in both layers, and the share in
  no cell. Shares of the labelled molecules mean little when a third of the region has no label in one layer.
- **Factors that split a cluster:** a row whose share spreads over several columns. **Clusters that share a
  factor:** a column fed by several rows (read the column shares).
- **A cluster that is mostly another type's factor** in a region may be misassigned there. Check with that
  cluster's own marker genes in the region (skill `marker-dotplot`) before saying so.
- **`log2oe` is the enrichment, the shares are the size.** A large share with `log2oe` near 0 is only an abundant
  label. A high `log2oe` on a few molecules is noise.
- **Names.** Published names are often written by an AI and not reviewed (the caption file says so). Two layers
  can carry the same name for different things. Describe a label by its marker genes when the name matters.

## 7 · What not to conclude

- The numbers describe; none is a test and none carries a p-value.
- One region is an anecdote: run every comparable region and give the range.
- A low agreement does not say which layer is wrong. The molecules of marker genes, drawn as they are (skill
  `spatial-maps`), are the evidence that no layer controls.
- Missing is not a class: molecules with no label are left out of the shares, not counted as "other".
- Do not compare the shares of two layers whose coverage differs much without saying so.

## 8 · Show it

- The heatmap, one per region: layer A in rows, layer B in columns, the heaviest rows first and each column under
  the row that holds most of it; the rows for molecules with no cell cluster are set apart at the bottom. It has no
  caption inside it: give the text of its caption file with it.
- The bars of the marker shares, one block per layer; the Sankey of one region. Neither has a caption inside it:
  give the text of its caption file with it.
- A map of each region with each layer shows where the labels lie (skill `spatial-maps`).
- Open every figure and look at it before you describe it.

## Ask the user when

- it is unclear which layers and methods belong in the comparison;
- the regions were chosen with one layer's labels;
- a large share of a region has no cell cluster;
- a result would call a cluster misassigned, or a layer wrong;
- the label groups, the gene sets or their matching labels are to be chosen.

## Report back

- the Dataset, the two layers, the regions and how they were chosen, and the way of counting (from the settings
  file);
- per region: the molecules, the share labelled in both layers, the share in no cell and in a cell without a
  cluster, NMI and ARI;
- the pairs that carry most mass, the rows that split and the columns that are shared, with their shares;
- the heatmap with its caption text; with groups, the groups table; with marker shares, the gene sets, their matching
  labels and each share with its molecules and coverage;
- that the numbers describe one Sample and are not tests, and whether the names are drafts.

To find or draw the regions, use the skill `define-regions`; for the composition of regions, the skill
`compare-conditions`; for the marker genes of a label, the skill `marker-dotplot`; for maps, the skill
`spatial-maps`; to match the factors of two models by their genes, the skill `compare-models`; to find the Dataset
and its layers, the skill `find-datasets`.
