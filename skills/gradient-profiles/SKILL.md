---
name: gradient-profiles
description: >
  Show how programs, cell types or genes change along a tissue axis or with the distance to a structure: along an
  epithelium or villus, from a lesion outward, across layers, around islets or follicles; zones along the axis for
  tests. Use for "gradient", "profile along", "transition from A to B", "distance from the lesion / surface /
  structure", "zones along", "depth profile".
---

<!-- This file is kept in cartoagent-lite (skills/gradient-profiles/; lite/skills/gradient-profiles/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Gradient profiles

Show how the labels of a layer (factors of a pixel model, clusters of segmented cells) and chosen genes change along
a line drawn through the tissue: from unaffected to affected tissue along an epithelium, from a lesion core outward,
along a villus or from cortex to medulla, or across layers (the distance from a surface). The line is the axis. Each
molecule near the axis gets a position along it and a distance from it; the molecules are summed in bins along the
axis. The result is a set of curves, a table of where each label's mass sits along the axis, and zones along the axis
as ROI files for tests between them.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it. The geometry (the sign of the
distance, the ends of the band, bends, zones) is in [reference/axis-geometry.md](reference/axis-geometry.md).

**Where it runs.** Anywhere that can read the Dataset over https. The profile reads the molecules of the box around
the axis's band with punkst: a band a millimetre long takes seconds to a minute. Tracing candidate axes through the
hexagons of chosen factors reads the hexagon file the Dataset publishes, with Python alone.

A profile only sums: shares, densities and where a label's mass sits along the axis. It does not test. A difference
between two parts of the axis is tested on the zones, with the tests of skill `compare-conditions`.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| labels along an axis drawn by hand: band, one-sided window, mask to a compartment, bins, soft or hard weights | yes | yes |
| the table of where each label's mass sits along the axis (mean, 10/50/90 % points, peaks) | yes | yes |
| gene curves along the axis | yes | yes |
| the table by position and distance from the axis (layering) | yes | yes |
| a figure of lines or stacked shares, one panel per layer, with a caption file | yes | yes |
| zones along the axis as ROI files, for composition and tests between zones | yes | yes |
| candidate axes traced through the hexagons of chosen factors, and the one the user picks | yes | yes |
| the heatmap of one label by position and distance; label groups and colour tables in the profile figure | not yet | yes |
| zones cut to the ROIs given; candidate axes for several tissue sections in one run | not yet | yes |
| a curved band (cornea, epidermis, cortex): relative depth and position along the arc from a centre | not yet | yes |
| genes and the distance to many small structures (islets, glomeruli, follicles), with trend tests and a shuffled null; their meta-analysis across Samples and donors | not yet | yes |
| keeping the axis, the choices and a Record of each run in a Runbook | no | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer what the
scripts do. Do not compute a missing part with code of your own.

## 1 · When a profile is the right display

| Question | Display |
|---|---|
| How does the composition change from A to B along this structure? | the labels along the axis (lines; stacked for shares) |
| Is a label layered (basal against surface), and does that change along the structure? | the table by position and distance from the axis |
| Which genes rise or fall along the axis? | gene curves |
| Layers of a curved band seen from a centre | a curved band (installed command) |
| Does a gene in the surrounding tissue change with the distance to many small structures? | the distance to structures (installed command) |
| Is part A different from part B, and in which genes? | zones along the axis, then the tests of skill `compare-conditions` (section 5) |
| Two separate regions with no path between them | not a profile: skill `compare-conditions` |

## 2 · Draw the axis

**By hand** (a structure you can see):
1. Map the region first (skill `spatial-maps`), with the programs that mark the structure. Images are drawn y-down
   (row 0 = the smallest y). Read coordinates in micrometres from the map's sidecar, not by eye from pixel rows.
2. Place vertices along the structure (its midline, or its basal or surface edge when depth matters) in the
   direction you want the position to run: start at the reference end (for example the unaffected end). Keep
   vertices further apart than the band's half-width and bends gentle, or the band folds (a note says so).
3. Save the vertices as a GeoJSON LineString (or give them as a list of numbers). The profile writes the axis file
   either way.

**From a factor mask** (a long structure that one or a few factors outline, such as a cartilage, an epithelium or
a vessel): trace the candidate centre lines through the hexagons whose most probable factor is one of the chosen
factors, one per piece of the mask at each link distance. Show the user the figure of the candidates and let them
pick the link distance and the chains, in axis order. The link distances and the smallest piece have no default:
they are choices for each tissue. The picked chains become one axis file, with a figure; it can be reversed.

**Either way:** run the profile once, draw the band's ROI file on a map and **look at it** before trusting any
curve. Check which side has d > 0 when the side matters: d > 0 is on the left of the direction of travel as
CartoScope shows the tissue (y up), so on the right in a y-down image
([reference/axis-geometry.md](reference/axis-geometry.md), section 2).

## 3 · Run and draw

- **Window.** A symmetric band (half-width in µm), or a one-sided or offset window from DMIN to DMAX.
- **Mask.** Keep the molecules whose most probable label of a layer is one of the chosen labels (for example the
  epithelial programs), so the shares describe that compartment, not whatever else falls in the band. Without a
  mask a thin structure in a wide band is diluted by its neighbours. Report the mask. Zone files cannot carry it.
- **Weights.** Soft by default: a molecule adds count × probability to each of its three most probable labels, as
  the composition of regions does. Hard: its count to its most probable label only.
- **Bins.** Choose the bin width so a bin holds hundreds of molecules. The figure blanks bins below a molecule
  floor (a display guard) and smoothing is for display only (a rolling mean over a few bins; blank bins stay
  blank). Put zone positions on multiples of the bin width, so zones and bins line up.
- **Which display.** Lines for a few labels you name; stacked shares when the whole compartment is the point; gene
  curves per 1000 molecules of the bin. Several layers on one axis (programs and cell clusters) go in one figure, one
  panel each.
- Open every image and look at it before reporting it. The caption goes in the markdown file beside the image,
  never into the figure.

## 4 · Read and report

- The profile table: per bin, layer and label the mass, the fraction (of the bin's labelled mass), the count per
  1000 molecules, the molecules whose most probable label it is, and the coverage (labelled mass / molecules). Quote
  a fraction with its bin range and its coverage; missing is never a label.
- The summary: per label its share and where its mass sits along the axis (mean, 10/50/90 % points, the bin of its
  largest mass and of its largest fraction). Good for ordering labels along the gradient ("one label peaks near
  640 µm, another near 1040 µm"). These are positions, not tests.
- Per-zone shares: add up the mass over the bins of each zone, or run the composition of the zone files.
- Several layers on one axis: where they disagree on the position of a transition is often the finding (skill
  `compare-annotations`).
- **Honest reporting.** One axis on one tissue section is one observation: say so, and never call a curve a trend
  across Samples. The axis is a choice: keep its file, say who drew it and how, and check that the conclusion holds
  with a moved vertex, another band width or another bin width. Label names are DRAFT until the user approves them.

## 5 · Tests on zones

Zones cut the band between consecutive positions along the axis into ROI files: one file with all zones, one file
per zone, and a table of the zones (position range, area, molecules). Then use skill `compare-conditions`:

- the composition of every zone (one region per zone);
- the genes that differ between two zones, within each factor (one zone file on each side), with its volcano
  figure. Read the direction as that skill says.
- The mask is not in the zone files: a test within each factor already restricts the comparison to a compartment;
  say whether the zone result matches the masked profile.
- Zone tests compare two pieces of one tissue section; they say nothing about other Samples.

## 6 · Distance to structures, curved bands, many Samples (installed command)

- **Distance to structures** asks whether a gene in a host tissue changes with the distance to many small
  structures of one Sample at once (islets in acinar tissue, glomeruli in cortex, follicles in lymph node). Its
  structure thresholds have no default: ask the user, and look at the map of the structures first, since wrong
  structures make every test wrong. The trend is per doubling of the distance; a shuffled-structure null shows when
  neighbouring units are not independent.
- **Across Samples and donors**, the donor is the unit: a claim across donors needs the meta-analysis table, and a
  gene significant in one donor only is a single-donor result.
- **A curved band** gives a relative depth (0 = outer surface, 1 = inner) and a position along the arc from a
  centre. Draw the band's outline on a map and check the inner and outer boundaries before reading a depth profile.

## Ask the user when

- Which structure the axis follows, where it starts (the reference end), and the band or window.
- Which link distance and which chains to pick after tracing candidate axes.
- Whether to mask to a compartment, and with which labels; where the zone positions go.
- Every tuned value of the distance to structures, and which Samples belong to which donor.

## Pitfalls

- A fraction curve says nothing about how many molecules a bin holds: show the molecule count or keep the floor.
- Coverage differs between layers (cell clusters miss the molecules outside cells): fractions are of the labelled
  mass; quote coverage next to them.
- A profile that crosses a fold, a tear or the tissue edge shows the gap, not biology: look at the band on the map.
- Smoothing makes curves look cleaner than the data: state it in the caption.
