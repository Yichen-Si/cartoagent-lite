---
name: compare-conditions
description: >
  Compare two regions of one Sample, or the Samples of a Multi-sample dataset: composition of regions; with
  the installed command also DE within factors or cell types, factor abundance, volcano plots. Use for "what
  differs between X and Y", "disease vs control", "DE", "volcano", "region A vs B", "differential abundance",
  "donor effect".
---

<!-- This file is kept in cartoagent-lite (skills/compare-conditions/; lite/skills/compare-conditions/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Compare conditions

Two regions of one Sample (a lesion and a control region, two structures), or the Samples of a Multi-sample
dataset (disease and control), differ in two ways: in what they are made of, and in what each factor expresses.
This skill starts with the first: the composition of each region, as the share of molecules each factor of a model
has there, with the counts each share rests on.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read the Dataset over https and run punkst: the molecules inside each region
are read with punkst from the Dataset's molecule file. A region of a few hundred micrometres takes seconds to a
minute. Reading a whole Sample is not done by the scripts.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| composition of regions (ROIs or boxes) by the factors of one or several pixel models, with a bar figure | yes | yes |
| composition by cell clusters, by gene sets or by label groups, and of a whole Sample | not yet | yes |
| genes that differ between two regions within each factor, with a volcano plot | not yet | yes |
| a quick screen of the genes of region A against region B | not yet | yes |
| abundance of factors across Samples, with one Sample as one observation | not yet | yes |
| genes that differ between Samples within each factor, or within one cell type | not yet | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer the
composition. Do not compute a missing part, and no p-value, with code of your own: a test of your own would treat
every molecule as an independent observation, and its p-values would be far too small.

## 0 · What to settle first

- **One Sample or several.** Regions of one Sample are compared here. Samples of a Multi-sample dataset share one
  model, so a factor means the same in each; run each Sample's regions with that Sample's Catalog address.
  Independent Datasets do not share factors: match their factors first (skill `compare-models`).
- **The regions.** ROI files in µm (skill `define-regions` finds or writes them), or a box. Give each region a
  name that says what it is.
- **The reference.** What the region of interest is compared with: another structure, or a control region of the
  same size in ordinary tissue. Say how the control was chosen. A control that holds other anatomy (cortex against
  medulla) shows the anatomy, not the condition.
- **The model.** A pixel model (a factor model). Several models can be read at once; each gets its own bars.

## 1 · Composition of the regions

Read the molecules inside each region and add them up per factor. Two ways to count, stated in the settings file
of each run:

- **weighted** (the default, as the installed command does): each molecule is shared among its up to three most
  probable factors by their probabilities;
- **hard**: each molecule counts once, for its most probable factor.

The table has one row per region, model and factor: the mass of the factor, its share of the labelled molecules
(`fraction`), the molecules of the region (`total_count`), the labelled mass, their ratio (`coverage`), and the
molecules whose most probable factor it is (`n_molecules`).

## 2 · Read the result

- **Report each share with its counts**: the molecules of the region and the coverage. A share of a region with a
  few hundred molecules is rough. A coverage well below 1 means many molecules carry no label there: say so, and
  do not compare shares of regions whose coverage differs much.
- **Name what changes**: factors that appear, vanish, or change about two-fold with a share of about 2 % or more
  in one region. Give both shares, not only the ratio.
- **Grey segment.** The figure draws the largest factors and lumps the rest; the table holds every factor. When
  the grey segment is large, draw more factors.
- **Names.** Published factor names are often written by an AI and not reviewed (the caption file says so).
  Describe a factor by its marker genes when the name matters (skill `marker-dotplot`).

## 3 · What not to conclude

- Shares describe; they are not tests and carry no p-value.
- Two regions of one Sample are not two conditions: say "in this region of this Sample", not "in disease".
- One Sample per condition supports a description, not a claim about a disease or a population.
- A difference in composition does not show that any factor changed what it expresses. That question needs the
  test within each factor (the installed command).
- Whole Samples differ in the anatomy they hold; compare matched regions.

## 4 · Show it

- The bar figure: one bar per region (stacked), or one group of bars per factor (grouped; easier to read when
  two or three regions are compared factor by factor). It has no caption inside it: give the text of its caption
  file with it.
- A map of each region with the same model shows where the factors lie (skill `spatial-maps`).
- Open every figure and look at it before you describe it.

## Ask the user when

- the reference is unclear, or no control region was chosen;
- the regions come from Samples of different models or Datasets;
- there is one Sample per condition and the user wants a claim about the condition;
- a result contradicts what the user expects.

## Report back

- the Dataset, the model, the regions and how the control was chosen, and the way of counting (from the settings
  file);
- per region: the molecules, the coverage and the largest factors with their shares;
- the factors that differ, with both shares;
- the figure with its caption text;
- that the shares describe one Sample and are not tests, and whether the names are drafts.

To find or draw the regions, use the skill `define-regions`; for the marker genes of a factor, the skill
`marker-dotplot`; for maps, the skill `spatial-maps`; to find the Dataset and its models, the skill `find-datasets`.
