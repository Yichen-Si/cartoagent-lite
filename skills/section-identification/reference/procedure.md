# Section identification: procedure and failure modes

Condensed from the cartoagent-lite section-identification runbook. The procedure was built on two platforms (a point
cloud matched to a hand-numbered mounting image, and a regular bin grid whose merge rule was fitted to a human review
of every chip) and converged on the same shape. The command for each step is in the commands page (`cartoagent.md`
or `lite.md`, next to this file).

## Two id tiers

1. **Detection ids** (`S01, S02, ...`) come from geometry alone: row bands by centroid y (a new band where
   consecutive centroids jump by more than `detect_row_gap_um`), then x within a band. A rerun on the same mask gives
   the same ids; adding one section shifts every later id. The review figure draws with row 0 at the bottom, so
   `S01` is the leftmost section of the lowest band. Bands chain on consecutive gaps, so a diagonal run of sections
   with small y steps forms one band.
2. **Reference ids** are curated once against the mounting record (the catalog step). Every row carries its
   centroid and bbox so ids can be re-matched after a re-detection.

## Completion criteria

Write them down before running.

- Every slide segmented, with a review figure the user has graded.
- The merge reproduces the user's grouping on **every pair of components** of every reviewed slide.
- The fixture (`sections.npz`) and the groups file are kept with the analysis, and the pin step is among its checks.
- Every detection has exactly one mapping row (a reference id, `debris` or `unlabeled`), and the catalog is built
  from that mapping.
- The coordinate frame is named (the commands page says which it is), with the transform to the reference image's
  orientation and its direction.

## Steps

| Step | What | Function (`sections` module of either package) |
|---|---|---|
| 1 mask | threshold, opening (speckle), closing (pinholes), hole fill | `tissue_mask` |
| 2 split | 4-connected components; optional erode/regrow seeds; or extent split by comparable cores | `label_components`, `label_by_extent` |
| 3 merge | single linkage under a per-slide gap threshold, refused by the guards below | `merge_by_gap` |
| 4 number | row bands, then x | `number` |
| 5 review | sections filled, every pre-merge component outlined and numbered | `review_figure` |
| 6 pin | the reviewed grouping as ground truth, scored over all component pairs | `pin` |
| 7 catalog | detection ids -> reference ids, over-splits merged into one row | `build_catalog` |

One place merges: detection and the pin step call the same merge function, and every later step (figures,
metrics, crops, ROIs) reads the detection outputs. Never find the sections again downstream: a figure that merged
while a table did not once showed one section count beside tables built on another.

## Mask failure modes

Pick the input by how it fails.

| Input | Fails when | Seen as |
|---|---|---|
| transcript density | the tissue cut is permissive and a diffuse low-level lawn bridges the sections | one slide-sized component at any floor |
| rasterised cell centroids | opening on sparse support shreds thin appendages off sections | too many sections; small satellites just off a much larger parent |
| extent + cores (`--cores`) | none seen so far | outline from the image mask, separation from nuclei; split only at cores of comparable size (`detect_core_ratio`) |
| hexagon centres | cell centroids or a wrong pitch given as a lattice | refused: not a regular lattice |

Components are 4-connected: diagonal-only contact is a sampling artefact. Erode/regrow seeding (`detect_erode_px`)
separates touching sections but also deletes small ones, so it is usually off. `detect_min_area_um2` drops
components **before** the merge: a real fragment below it is dropped, not attached; lower it if the review shows
lost satellites.

## The count floor

Read the histogram first.

| Histogram of non-empty bins | Means | Do |
|---|---|---|
| one group | nothing to remove (an export already cut to the tissue looks like this) | do not count-mask: a floor only cuts real low-count tissue |
| two groups | lawn (or specks) and tissue | floor in the valley between them |
| three groups | specks, the bare-chip lawn, tissue | floor in the valley directly below the highest-count group, whatever the groups below weigh; a two-class split (Otsu) or a cut between the two heaviest groups lets chip area back in |

`--min-count-auto` reads that valley (a kernel density in log space) and refuses, rather than guess, when no second
group qualifies, when the dip is too shallow, or when a small high-count group sits above a larger one (a small
section above the lawn and a cluster of hot bins above real tissue give the same histogram). Without it, give the
floor with `--min-count`. Known limits: tissue of two densities gets its floor under the dense one, and a hot
cluster large enough to qualify is read as tissue. Both look like "tissue above background", so look at the source
raster with the mask outline drawn on it (the commands page says how): a floor can trim genuinely low-count tissue
at an edge. Prefer the two-signal path when an image exists.

## Merge: rejoin the pieces of one section

Raw components over-split: a thin neck lost to binning, a pinched-off lobe, a section torn at mounting.

- **Threshold from the slide's own gap valley** (`detect_merge_gap_um` < 0): sort each component's nearest-neighbour
  gap and cut at the largest multiplicative jump. Within- and between-section scales differ between slides by a
  factor, so no global distance works. The jump must reach `detect_merge_min_jump`; below it nothing merges on
  distance, otherwise a slide of two or three whole sections reads their mutual gap as the threshold.
- **Diameter cap** (`detect_merge_diameter_um`): single linkage is transitive and once chained three sections
  through two short hops.
- **Area ceiling** (`detect_merge_max_area_mult` x the median section): blocks a union of two sections; fragment
  unions are exempt, since a torn chip's largest true section can itself exceed it.
- **Fragment rules** (`detect_merge_size_frac`, `detect_merge_frag_reach_um`, `detect_merge_touch_um`), off unless
  set per slide: on a slide mounted with torn sections, satellites can sit farther from their body than true
  neighbours sit from each other. A size ratio separates them: a fragment pair may reach farther, and two
  section-sized pieces merge only when touching. "Fragment" is judged on the two groups being joined, so a satellite
  attached to one body cannot carry it into another; pieces of one section torn in four can then rejoin only by
  touch. Never turn these on globally: genuinely small, close neighbours would merge.
- **Absorb** (`detect_merge_absorb_frac`, opt-in per run): after the guarded merge, every section under that share of
  the largest joins the nearest larger section at any distance. For a slide known to carry one or a few large
  sections whose satellites survive alone; never on a slide with small real sections.

Fit the values on at least two reviewed slides, since each slide brackets a value from one side only. Report the
window that works, not one value: a value mid-window is robust, one at an edge is a knife. A rule that fixed one
slide has broken another before; test every candidate on every reviewed slide.

## Point-lattice path

Hexagon centres run through the same steps on a point-count raster (any hexagon is tissue), every hexagon is then
given its section, and touching serial sections are split on the lattice itself:

- only sections over `split_mult` x the slide's median section are opened (the trigger is load-bearing: a lower one
  cut single sections with a real neck, so a fused pair of about twice the median is flagged, not split);
- a core point's disc of `split_disc_pitch` pitches holds at least `split_occ` of the section's 95th-percentile disc
  count; cores are lattice-adjacency components;
- a section splits only into cores of comparable size (`split_core_ratio` of the largest, and at least
  `detect_min_area_um2`); every point goes to its nearest core. Shapes in broad contact with no glass stay one
  section: pin those.

The input is refused unless at least `lattice_share` of the points sit on a hexagonal or square lattice at the
measured pitch (cell centroids fail on purpose: make a count raster of them).

Review flags (`sections_review.tsv`; nothing is changed):

- `possible_fragment`: at most `flag_frag_frac` of the nearest neighbour's points within `flag_reach_um` (serial
  sections vary smoothly in size; the same geometry was a real fragment on one slide and a real small section on
  another);
- `possible_touching_pair`: at least `flag_pair_mult` x the points of its nearest peer (the fused pair the split
  trigger does not open);
- `split_check_not_run`: every section of a slide with at most two sections, where no touching-pair check runs.

To act on a fragment: pin the grouping, or rerun with `--merge-frag-reach-um` and `--merge-size-frac` together
(the size rule gates the reach).

## Review figure, pin and fixture

The review figure shows the merge **decision**: final labels alone cannot be checked (a section can be seen to be
large, not that it swallowed three components). The user groups the numbers printed on the figure; the fixture is
keyed on those numbers. A fixture keyed on raw label order gives the right count with the wrong identities, which
is why the pin step scores every pair of components and one wrong merge fails the slide. Ground truth that is not
kept with the analysis cannot fail a check: once a fitted rule silently stopped being applied, and the grouping
existed only in a chat. The pin step replays the merge from gaps and areas, so the real areas travel with the
fixture.

## Vision drafts of a mapping

For many sections a vision model can draft `mapping.tsv` for the user to check:

- **Composite**: the detection figure rotated into the reference orientation, side by side with the mounting image
  at equal height; silhouettes without labels, the transform applied to image and centroids together, then upright
  labels at the transformed centroids.
- **Prompt**: the region, the expected reference range and the column layout; "each reference section has exactly
  one number"; "numbers increase top to bottom within each column"; "adjacent fragments of one tissue piece may share
  a number (mark the smaller as over-split)"; hints for unnumbered tissue (mark it unlabeled). Ask for
  `detection | ref | confidence | notes` for every detection.
- **Run more than one model and keep the comparison.** Models have failed in specific ways: reversed numbering
  within columns, swapped columns, a missed interleaved layout, a column shifted by one or two. Clustering
  detections into columns by x and naming the columns in the prompt may help (untested).
- **The prior is not the answer.** The ranges shown to the model can be wrong; keep the draft run record as it was,
  and strip prior-relative notes ("outside expected range") from the catalog.

## Frames and what the catalog does not establish

- Name the frame of the centroids, boxes and outlines (the commands page says which it is), and any transform to
  the reference image's orientation with its direction.
- A reference id identifies a section; it is not a physical z coordinate. Consecutive cuts, thickness and skipped
  cuts need their own evidence. A slide-wide orientation transform does not register neighbouring sections to each
  other.
