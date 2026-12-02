---
name: compare-models
description: >
  Find which factors of one model match those of another: different K, other Datasets or platforms, programs
  vs cell clusters; similarity heatmap, matched colours, agreement in space, choosing K; with the installed
  command also serial sections. Use for "do these models find the same programs", "match factors across
  models", "is program X reproduced in Dataset Y", "similarity heatmap", "which K", "serial section".
---

<!-- This file is kept in cartoagent-lite (skills/compare-models/; lite/skills/compare-models/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Compare models

Two models of the same tissue (two values of K, a fit of one Sample and a joint fit, two Datasets or platforms, a
factor model and the clusters of segmented cells) each split the genes into their own factors. This skill says
which factor of model A has the same gene profile as which factor of model B, and draws it as a heatmap.

Factor numbers belong to one model: factor numbers of two models have nothing to do with each other, even on the
same tissue. A match rests on evidence (gene profiles, places, marker genes), never on a number or a name.
Similarities describe; they are not tests and carry no p-value.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read the Datasets over https: only the small model tables they publish are
read (the gene-by-factor table, the names and the colours). No punkst, no map file. It takes seconds. The
agreement in space also reads the molecules inside the regions given, with punkst (seconds to a minute per region).
Choosing K also reads each model's hexagon file, without punkst (under a minute for a Sample of some ten thousand
hexagons).

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| the similarity of every factor pair, the one-to-one pairs, their margins and top genes | yes | yes |
| the similarity heatmap, with a caption file | yes | yes |
| colour model B like model A, and draw both maps of one box | yes | yes |
| agreement in space: where the factors of two models of one Dataset lie on the same molecules, in regions | yes | yes |
| agreement in space for models of two Datasets of the same tissue, and with a test of each pair | not yet | yes |
| choosing K among the published models: near-empty factors, coherence, near-duplicate pairs, the two K rules | yes | yes |
| choosing K with repeated fits of one K, artefact genes, or each step to a larger K judged on segmented cells | not yet | yes |
| serial sections: two Samples put in one frame | no | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence: the scripts do not
judge a larger K on segmented cells, for example. Offer what the scripts do: the report on the published models,
the gene-profile comparison, and the agreement in space when both models belong to one Dataset.
Do not compute the missing part with code of your own.

## 0 · What to settle first

- **The two models.** Each is a Dataset (its Catalog address) and a model id as the Catalog writes it. Model A is
  the rows, model B the columns. Put the model the user knows best, or the smaller K, as A.
- **The goal.** One-to-one correspondence ("which factor is which"), how a coarse model splits into a finer one,
  or whether one named program is present in the other model. The tables answer all three; the reading differs.
- **The genes.** Shared (the genes of both tables; the default within one Dataset), panel (shared and on both gene
  panels: use it across Datasets and platforms and for profiles from single-cell references), or a file the user
  gives. Report how many genes were used.

## 1 · Read the result

- **Status** of each pair in the matched table: `matched` (a one-to-one pair at or above the minimum similarity),
  `weak` (a one-to-one pair below it: forced by the one-to-one rule, **not a correspondence**), `unmatched_a` /
  `unmatched_b` (left over from the larger model, listed with their most similar partner).
- **Confidence.** A pair is clear when both factors are each other's best (`mutual_best`) and the margin to the
  runner-up is large (about 0.2 or more). A margin near 0 is ambiguous: report both partners. A negative margin
  means A's best partner was given to another factor: A really maps to its runner-up (many to one).
- **Many to one.** Between different K, several fine factors often share one coarse partner. Read the rows (A to
  B) and the columns (B to A) of the table of every pair, not only the one-to-one pairs.
- **Names.** Published names are often written by an AI and not reviewed; both models can be wrong the same way.
  Describe a match by its top genes and shared top genes, not by its names.
- **Sanity checks.** Few genes (a small panel) make every similarity rest on those genes. Similarities that are
  high everywhere do not tell factors apart. A nearly empty factor with a flat profile pairs with another such
  factor at a similarity near 1. One model of a Multi-sample dataset compared across its Samples gives 1 for every
  pair: it is the same table.

## 2 · What not to conclude

- A high gene-profile similarity does not show that two factors lie in the same places: say "the same genes", not
  "the same cells". Only the agreement in space shows where.
- A factor without a match is not proven absent from the other model: it may be split, merged, or below the
  minimum similarity. Check its runner-up first.
- A match does not rename a factor. Names stay drafts until the user approves them.
- The defaults (cosine on the plain distributions, minimum similarity 0.5, colour score 0.3) were set on one kidney
  study. They are a starting point. The settings file of each run states the values used: quote it.

## 3 · Agreement in space

Two models of one Dataset label the same molecules. Inside regions (ROI files or boxes; skill `define-regions`),
the mass of the molecules that carry a factor of A and a factor of B says where the factors of the two models lie
on the same molecules. For each pair the tables gain the shared mass, the share of A's factor that lies on B's
factor and the reverse, and the log2 of observed over expected; the matched table says, for each gene-profile
pair, whether it is also the pair that shares most molecules. A second heatmap shows the share of each A factor's
mass on each B factor.

- A gene-profile pair that is also the pair sharing most molecules is the same program in both models, in these
  regions.
- A pair that the genes match but the molecules do not: the factors use the same genes in different places. Report
  both partners.
- A factor with no mass in the regions cannot be judged there (`empty_factor`): choose regions that hold it.
- The shares are those of the regions read, not of the Sample. Say which regions.

## 4 · Which K

A Dataset often publishes several factor models, one per K. The report on the published models reads each model's
gene table and its hexagon file (the top factor of every hexagon) and writes one row per model, one row per factor,
a plain figure and a settings file. The models must lie on the same hexagons (one hexagon width).

- **Rule of thumb first.** The fits saturate, so a larger K is almost always the better fit. What a larger K costs
  is near-empty factors: factors that are the top factor of almost no hexagon. Prefer the largest K, and check its
  near-empty factors: how many there are, which ones (the table per factor), and how many factors stay in use.
- **Then the measures.** Coherence is the share of hexagons whose top factor is the most frequent one among their
  nearest hexagons; it falls as K grows. A scattered factor is one whose hexagons seldom agree with their
  neighbours: a thin structure, or single cells spread through the tissue, read as scattered too, so look at a map
  of the factor before calling it noise. A near-duplicate pair is two factors of one model with almost the same
  gene profile.
- **Then the two rules.** Both stop at the first K where too many factors are near-empty or scattered, and take the
  largest K that passes. The region rule (the K for tissue regions) also asks for coherence close to the best and
  for few near-duplicate pairs. The programs rule (the K for programs) asks only for coherence, with a looser
  tolerance. Coherence falls with K, so both rules lean to a small K. When they disagree with the rule of thumb,
  report both and say which condition failed.
- The values behind near-empty, scattered and the two rules were set on one or two other studies. The settings file
  states the values used: quote it.
- The report suggests. The user chooses K, and a factor is dropped or renamed only on the user's word.

## 5 · Check that it holds

Run once more with another transform (clr or sqrt) or metric. Report whether the clear pairs stay. When they do
not, show both results and let the user decide; do not pick silently.

## 6 · Show it

- The heatmap: model A in rows, model B in columns, the one-to-one pairs on the diagonal and boxed. It has no
  caption inside it: give the text of its caption file with it.
- The same colours in both models: colour model B like model A (a matched factor takes its partner's colour; one
  that is close to an A factor takes a shade of that colour; the rest get new colours far from those in use), then
  draw both factor maps of one box (skill `spatial-maps`). Open both maps and check that matched factors share
  their colours.
- Open every figure and look at it before you describe it.

## Ask the user when

- The goal is unclear: one-to-one, the split of a coarse model, or one program.
- The rule of thumb and the two K rules point to different K.
- Few genes are shared, or the pairs change with the transform or the metric.
- A match would rename a factor.

## Report back

- the two models, the genes rule and the number of genes, the metric, the transform and the minimum similarity
  (from the settings file);
- the clear pairs with their similarity and shared top genes, the ambiguous ones with both partners, the weak and
  unmatched factors;
- the heatmap with its caption text, and the maps with matched colours when they were drawn;
- that the similarities describe and are not tests, and whether the names are drafts;
- for a choice of K: per model the number of factors, the near-empty ones and those in use, coherence, the
  near-duplicate pairs and what each rule says, with the values from the settings file; the choice is the user's.

To draw the maps, use the skill `spatial-maps`; for the marker genes of a factor, the skill `marker-dotplot`; to find
the Datasets and their models, the skill `find-datasets`.
