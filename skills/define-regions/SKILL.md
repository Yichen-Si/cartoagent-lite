---
name: define-regions
description: >
  Define regions of interest (ROIs) as CartoScope GeoJSON in µm: find structures or hot spots where chosen
  factors dominate, review them on a figure, write the ROI files. Runs anywhere for detection. Use for
  "find the glomeruli / follicles / infiltrates", "where are the X", "use my drawn region", "make an ROI / box",
  "control region", or before any per-region composition, markers or DE.
---

<!-- This file is kept in cartoagent-lite (skills/define-regions/; lite/skills/define-regions/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Define regions

An ROI is a region of one Sample, in the Catalog's micrometres (the coordinates CartoScope shows), kept as a
CartoScope ROI file: punkst and CartoScope read it as it is. This skill finds compact structures or hot spots of
chosen factors (immune infiltrates, follicles, glomeruli, tumour nests), writes them as ROI files with a table and a
review figure, and says how they were chosen. Later steps (a dot plot inside the regions, a composition, a
Bookmark file to explore them) read those files.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it, and says which other routes (boxes,
circles, polygons, rings, ROIs drawn in CartoScope, fixed-size windows) it has.

**Where it runs.** Detection runs anywhere that can read the Dataset over https and run punkst: punkst reads the
molecules of the Sample. A Linux x86_64 session (glibc 2.28 or newer) fetches the punkst release by itself;
elsewhere punkst must be installed. The whole Sample is read once (hundreds of MB for a large Sample, about a minute).

How detection works, step by step, and which value to change for which symptom:
[reference/regions.md](reference/regions.md). Read it before the first run on a new Dataset.

## 0 · Detect, or draw?

| The user describes | Route |
|---|---|
| compact, round structures | detect, circle shape |
| compact, irregular structures (infiltrates, nests, hot spots of a program) | detect, blob shape |
| coarse zones (cortex vs medulla), a diffuse program, a gradient, a "lesion" with no compact marker | **do not detect**: ask for an ROI drawn in CartoScope, or make a box or polygon from coordinates read off a map and confirm them with the user |
| a region the user drew | read the user's ROI file (commands page), then show where it lands |
| a control region | a ring around the structure, or a box of the same size in comparable tissue away from it; ask which |
| "affected vs unaffected", "disease vs control" | **ask first**: two Samples, or two regions of one section? |

## 1 · Choose the factors

- Print the model's factors with their names and top genes (commands page) and choose from that table. Never
  choose a factor from memory of what a cell type "should" be called, and never from its number alone.
- Say which factors you took and why (their names and top genes). Names that nobody reviewed are draft names:
  say so.
- When the user's structure has several kinds of cells (an infiltrate of T cells, B cells and plasma cells), take
  the factors of the kinds that make up the structure. Factors of cells that are only found inside it (for
  example macrophages in an infiltrate) are reported afterwards as what the regions hold, not used to find them,
  unless the user asks.
- Marker genes may pick the factors instead (each gene votes for the factor that holds most of its model weight);
  read the table of the vote before trusting it.

## 2 · Detect

Run the detect command of the commands page with the factors and the shape. Only the factors must be given: every
other value has a starting value for the shape, and the run prints every value it used. Read what it prints: the
factors, the values, how many candidates each filter dropped, and one line per region.

## 3 · Stop: look at the figure

Open the review figure and look at it yourself before saying anything about the regions. Every outline should sit
on a dense patch of the target factors' colours; none should sit on tissue the user did not mean.

Then tune by looking (reference, "Tune by looking"): for example many tiny hits beside the large patches call for
a larger minimum target mass. **Tune to find the structures the user describes, not a count.** When the
detections contradict what the user expects, report the numbers and the figure and ask; never move values until
the count agrees. Every value changed after looking is named in the answer, with what was seen.

## 4 · Keep the regions

- **An ROI file is the identity of a region.** Region ids (`<name>_01`, `<name>_02`) are numbered by score and
  change when a value changes. Refer to a region by its file, and copy a chosen one under a name of its own.
- The file of all regions together means their union to punkst; the one-region files are the form a CartoScope ROI
  upload takes.
- Small regions (a few thousand molecules) give unstable compositions and tests: say so, or pool them.

## Report back

- which factors were taken and why, with their names (draft names said as such);
- every value used, and which ones were changed after looking at the figure, and why;
- the review figure and the table of regions (centre, size, score, molecules);
- the folder of files written;
- one sentence that the regions were detected from the factor map, not drawn by hand: wherever they are shown
  (figure, caption, Bookmark description), say how they were chosen.

For the marker genes inside the regions use the skill `marker-dotplot`; to explore them in CartoScope, write a
Bookmark file with the skill `cartoscope-bookmark`.
