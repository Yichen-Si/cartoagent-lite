---
name: section-identification
description: >
  Find the Tissue sections on a slide or chip: split and rejoin torn pieces, number them, review the figure
  with the user, pin the grouping, and map ids to a section catalog. Runs anywhere; with cartoagent it also
  writes one ROI per section. Use for "how many sections are on this slide", "detect / number the sections",
  "one ROI per section", "section catalog", "the section merge looks wrong", "pin the section grouping".
---

<!-- This file is kept in cartoagent-lite (skills/section-identification/; lite/skills/section-identification/
     in a cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Section identification

One slide or chip can hold several Tissue sections (serial sections, or several specimens). This skill finds
them, rejoins the pieces of torn sections, has the user check the result on a figure, keeps the user's grouping as
a test, and maps the detected ids to the reference numbers of the mounting record.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere: a laptop, a server or a hosted chat box. The input is a count raster or a hexagon
file; no model fit is needed.

The procedure, its failure modes and the reason behind each rule are in
[reference/procedure.md](reference/procedure.md). Read it before the first run on a new slide.

Two id tiers. **Detection ids** (S01, S02 ..., row bands by centroid y, then x) are the same on the same mask
but change when the detected set changes. **Reference ids** come from a reviewed mapping (step 5) and are the
lasting ones. Never give a detection id as a reference id, and never invent a reference id for tissue the
mounting record does not number.

## 0 · Before running

- Every detection value is a value of the dataset; none has a built-in default. A run with a value missing stops
  and names it (`sections.<key>`). Ask the user where the values should come from. Never make up a value to get
  past the stop. The commands page says where the values are kept.
- Write the completion criteria (reference, "Completion criteria") down before the first run.
- Pick the input by how it fails (reference, "Mask failure modes"): a count raster of molecules or cells; an
  image-derived tissue outline plus nuclei or cell counts, which does better when a thin layer of molecules lies
  between the sections; or the hexagon centres of a model.

## 1 · Detect

Run the detect command of the commands page.

- Count raster: look at the histogram of the non-empty bins before choosing the count floor (reference, "The
  count floor"). One group means there is no background to remove: do not set a floor. With a background group,
  the automatic floor sits in the valley below the highest-count group and refuses when it cannot stand behind
  one; then read the valley off the histogram and give the floor yourself.
- Hexagon file: every hexagon is tissue. Sections much larger than the median are split where thin strands
  join them, and some sections are listed for review without being changed (reference, "Point-lattice path").
- Read the printed line `components -> sections (merge threshold ... um)`. A threshold of 0 means nothing was
  merged on distance. A threshold above 0 can still merge a slide that has no torn section, so the figure is
  the check.

## 2 · Stop: look at the figure, then the user grades it

Open the review figure and look at it yourself before saying anything about the sections. Then show it to the
user and ask them to grade it. Never show final labels alone. The figure fills each section in one colour and
outlines and numbers every piece found before the merge, so a merge reads as several outlines in one colour.
Write the answer down in the user's terms: the **printed component numbers** that belong together.

On a hexagon file, also go through every listed review flag with the user: `possible_fragment` (a torn piece, or
a real small section), `possible_touching_pair` (two sections joined, or one large section), `split_check_not_run`
(a slide of at most two sections, where no such check runs).

If the grouping is wrong, change values, not the grouping: rerun step 1 with other merge values, another minimum
area or another floor (each maps to a failure mode in the reference). Fit the values across every reviewed slide,
never one slide at a time: a rule that fixed one slide has broken another before.

## 3 · Pin

Write the user's grouping to a groups file: one line per section that has more than one component, the component
numbers separated by commas. Run the pin command with the same merge values as step 1. It passes only when
**every pair of components** agrees with the review. A matching section count is not a pass: two groupings can
share a count. Keep the fixture (`sections.npz`) and the groups file with the analysis, and keep the pin command
among its checks.

## 4 · Map

Write `mapping.tsv` with the columns `detection`, `ref_id`, `status`, `confidence`, `notes`. `status` is `mapped`,
`over-split` (an extra piece of a reference section), `debris` or `unlabeled`. Exactly one row per `ref_id` is
`mapped`. The user maps from the review figure and the mounting record. For many sections a vision model may
draft the mapping (reference, "Vision drafts of a mapping"); it stays a draft until the user confirms it.

## 5 · Catalog

Run the catalog command. It stops on a detection that is unmapped, unknown or mapped twice, on a `ref_id` with no
or several `mapped` rows, and on a missing column. Fix the mapping, not the code.

## Report back

Give the counts (components -> sections -> reference sections, with the excluded rows), the input used, the merge
threshold, the count floor and how it was set, the review flags and what the user decided, the pin result as
agreeing pairs over all pairs, and the coordinate frame the centroids and boxes are in. Later steps (tables,
crops, figures) read the files this skill wrote. None of them finds the sections again.
