---
name: compare-conditions
description: >
  Compare two regions of one Sample: composition, genes that differ within factors, volcano plots; with the
  installed command also the Samples of a Multi-sample dataset, cell types, factor abundance. Use for "what
  differs between X and Y", "disease vs control", "DE", "volcano", "region A vs B", "differential abundance",
  "donor effect".
---

<!-- This file is kept in cartoagent-lite (skills/compare-conditions/; lite/skills/compare-conditions/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Compare conditions

Two regions of one Sample (a lesion and a control region, two structures), or the Samples of a Multi-sample
dataset (disease and control), differ in two ways: in what they are made of, and in what each factor expresses.
This skill does both for two regions of one Sample: the composition of each region, as the share of molecules each
factor of a model has there, and the genes that differ between the two regions within each factor, tested by
punkst.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read the Dataset over https and run punkst: the molecules inside each region
are read with punkst from the Dataset's molecule file. A region of a few hundred micrometres takes seconds to a
minute; the test within factors reads both regions and takes a minute or more. Reading a whole Sample is not done by
the scripts.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| composition of regions (ROIs or boxes) by the factors of one or several pixel models, or by the clusters of segmented cells, with a bar figure | yes | yes |
| composition by gene sets or by label groups, and of a whole Sample | not yet | yes |
| genes that differ between two regions (one ROI or a set of ROIs each) within each factor, with a volcano figure | yes | yes |
| a quick screen of the genes of region A against region B within each factor | yes | yes |
| genes that differ between two regions with no model (all molecules together) | not yet | yes |
| abundance of factors across Samples, with one Sample as one observation | not yet | yes |
| genes that differ between Samples within each factor, or within one cell type | not yet | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer what the
scripts do. Do not compute a missing part, and no p-value, with code of your own: a test of your own would treat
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
- **The model.** A pixel model (a factor model), or the clusters of segmented cells. Several can be read at once;
  each gets its own bars. To compare a pixel model with the cell clusters label by label, use the skill
  `compare-annotations`.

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

## 3 · Genes that differ within each factor

Composition says how much of each factor a region holds. The next question is whether a factor expresses other
genes in region A than in region B. Two ways answer it, and they are not equal:

| Way | What it asks | What counts as an observation | Use it for |
|---|---|---|---|
| the test within factors | does the gene's share of the factor's molecules differ between A and B? | grid units of 20 µm per factor, with robust standard errors | the result to report |
| the quick screen | the same, by a chi-square test on the two regions' gene counts per factor | every molecule, as if independent | choosing genes and factors to look at; never the reported test |

Molecules of one cell and of neighbouring cells are not independent, so the screen's p-values are far too small.
Run the test for any claim. Run the screen when a fast first look is wanted, and say that it is a screen.

**The test.** One table row per factor and gene tested, for the contrast A against B:

- `beta` is the change on a log scale. **beta > 0 means higher in B**; the column `direction` names the higher
  region. Always quote `direction`: the screen uses the opposite sign (`fold_change` > 1 means higher in A).
- `fdr` is the false discovery rate over all factors and genes tested. Report genes by `fdr`, not by p.
- `low_n` marks a factor with too few grid units in one region (fewer than 10 unless changed). One or two units
  still give very small p-values: do not report `low_n` rows.
- `absent_in` names a region where the gene has almost no molecule of that factor. Its `beta` is then a bound set
  by a pseudocount, and many genes of a factor share the same value: report it as "not seen in A", not as a size.
- `count_a`, `count_b`, `n_units_a`, `n_units_b`: give them with every gene you report.
- The abundance table gives each factor's count in A and B and the ratio of its shares. Its p-value is a
  chi-square on molecules: read the ratio, not the p-value.

**Read the result.**

- Look at the factors that hold many molecules in both regions first. A factor that is rare in one region has
  little to test.
- A gene that is higher in nearly every factor is a shift of the whole region (more of one cell type nearby,
  another depth of the section), not a change within a cell type.
- A hit within a factor can be a neighbour's marker: molecules of a nearby cell type that the model put into this
  factor. Check the gene against the factor's own markers (skill `marker-dotplot`) before you call it a change of
  that cell type.
- The settings file names every threshold used: the grid unit, the minimum counts, the false discovery rate of the
  figure, and for the screen the fold change and p-value cuts. Report them. Never tune a threshold until a result
  appears.

## 4 · What not to conclude

- Shares describe; they are not tests and carry no p-value.
- Two regions of one Sample are not two conditions: say "in this region of this Sample", not "in disease". The
  test within factors says that the two regions differ; it does not say why.
- One Sample per condition supports a description, not a claim about a disease or a population.
- A difference in composition does not show that any factor changed what it expresses. That question needs the
  test within each factor.
- The quick screen finds candidates. Its p-values are not evidence.
- Whole Samples differ in the anatomy they hold; compare matched regions.

## 5 · Show it

- The bar figure: one bar per region (stacked), or one group of bars per factor (grouped; easier to read when
  two or three regions are compared factor by factor). It has no caption inside it: give the text of its caption
  file with it.
- The volcano figure: one panel per factor, the change against the p-value, the genes that pass coloured by the
  region where they are higher. Choose the factors the question is about; otherwise it shows the few factors with
  most molecules. Its caption is a file beside it.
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
- for genes: which way was used (the test or the screen), the thresholds from the settings file, and per gene the
  factor, the direction, `beta`, `fdr`, the counts in both regions and whether it is absent from one;
- each figure with its caption text;
- that the shares describe one Sample and are not tests, that two regions of one Sample are not two conditions,
  and whether the names are drafts.

To find or draw the regions, use the skill `define-regions`; for the marker genes of a factor, the skill
`marker-dotplot`; for maps, the skill `spatial-maps`; to find the Dataset and its models, the skill `find-datasets`.
