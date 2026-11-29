# Runbook — identify and label the tissue sections on a slide or chip

**When to use.** A slide or chip carries many discrete tissue sections and downstream work needs one
row per section: per-section metrics, crops, a section-to-specimen map, serial-order claims. Code:
`cartoagent_lite/sections.py`. Tests: `tests/test_sections.py`.

The procedure was built on two platforms and converged on the same shape. A Xenium Prime slide was
done first: point-cloud density, then a vision model matched detections to a hand-numbered mounting
image. Stereo-seq chips came second: a regular bin grid, with the merge rule fitted to a human review
of every chip. Both are folded in here.

## The shape: two id tiers

1. **Detection ids** (`S01, S02, …`) come from geometry alone: row bands by centroid y, then x
   within a band. A re-run on the same mask gives the same ids. Add one section and every later id
   shifts, so they are not stable against a change in the detected set.
2. **Reference ids** are the persistent ones, curated once against the mounting record. The catalog
   (step 7) maps detection → reference, and every row carries its centroid and bbox so ids can be
   re-matched after a re-detection.

Never cite a detection id as if it were a reference id. Never give unnumbered tissue an invented
reference id.

## Completion criteria (write these before running anything)

- Every slide segmented, with a review figure the reviewer has graded.
- The merge rule reproduces the reviewer's grouping on **every pair of components** on every
  reviewed slide (a count match is not enough, see step 6).
- The ground truth is committed as a fixture + groups file, and `pin` runs in your project's
  checks.
- Every detection has exactly one mapping row (reference id, `debris` or `unlabeled`), and the
  catalog is built from that mapping.
- The coordinate frame is named: the native frame of the bboxes, and the transform to the reference
  image's orientation.

## Steps

**Dataset profile (`docs/profiles.md`).** `detect`, `points` and `pin` take `--profile NAME|PATH`; every default number
this runbook quotes (min-count 5 per bin, min area 30,000 µm², merge jump 1.5×, diameter cap 1200 µm, area ceiling 1.4×,
touch 50 µm, the 25 µm point bin, the split 3× / 5.5-pitch / 0.9 / 0.5, the flags 0.25 / 1.8 / 200 µm, lattice share 0.8,
the count-valley 200 bins / σ 2 / 5 % / 0.5 depth, the hexagon split 100 µm / 1 mm² / 10 %) is a key of the profile's
`sections.json`. They were TUNED on four hand-reviewed Stereo-seq chips (`mosta_stereoseq`) and are INHERITED on the pup
(`pup_xenium5k`); the hexagon split is RULING on the pup (Amendment 23 item 4), the 10 % small-slide share DRAFT. A flag
on the command line wins; with **no profile** and no flag the command refuses (`ProfileRequired` naming
`sections.<key>`) before it reads the input.

```bash
# 1-5: mask, components, merge, number, review figure.
#   Single-signal path: any count raster (MID per bin, rasterised molecules or factor density).
python3 -m cartoagent_lite.sections detect --npz slide.npz --density mid --um-per-bin 25 --out-dir out/ --title slideA --profile mosta_stereoseq
#   Two-signal path: image-derived extent (covered fraction per bin) + nuclei/cell-centroid counts.
python3 -m cartoagent_lite.sections detect --npz slide.npz --extent tissuecut --cores cells --um-per-bin 25 --out-dir out/ --profile mosta_stereoseq
#   -> out/components.tsv  pre-merge components, ids as printed on the figure, + their section
#      out/sections.tsv    sections S01.., geometry in um, + member components
#      out/sections.npz    rasters + the pin fixture (gaps, areas, um_per_bin, n)
#      out/review.png      merged fills + pre-merge outlines

# 6: after the reviewer grades review.png, write their grouping and pin it
printf '2,3\n7,8,9\n' > reviewed_groups.txt      # one multi-component section per line; others stand alone
python3 -m cartoagent_lite.sections pin --fixture out/sections.npz --groups reviewed_groups.txt --profile mosta_stereoseq [the same --merge-* flags as detect]

# 7: map detections to reference ids, then build the catalog
python3 -m cartoagent_lite.sections catalog --sections out/sections.tsv --mapping mapping.tsv --out catalog.tsv
```

### Point-lattice input (a punkst hex file)

When the slide is a regular point lattice rather than a raster (punkst hexagon centres, or any hexagonal or square
grid), use `points`:

Two functions take a hexagon lattice, and they are not interchangeable. `point_sections` (this command) is the
serial-section catalog tool: the `DetectParams` merge, the touching-pair split, review flags and row-major ids that feed
the review gate, `pin` and `catalog`. `hexagon_sections` (step 1–2, "Hexagon lattices") is the tissue_domains pipeline's
detector: a fixed glass rule, caller ids, a size fold, and a section order that the per-section null draws consume, so
its output must not change. On the same points the two give different ids in a different order. A caller must not
switch one for the other.

```bash
python3 -m cartoagent_lite.sections points --points hex.txt --pitch-um 18 --units-per-um 1 --out-dir out/ --title slideA --profile pup_xenium5k
#   punkst hex files have no header: x and y are columns 1 and 2 (the defaults); a TSV with a header takes names,
#   --x-col x --y-col y (names and indices cannot be mixed)
#   -> out/sections.txt         one section id per input row, 0..S-1 (S01 is id 0)
#      out/sections.tsv         section_id + geometry in um, as detect writes it, plus n_points: `catalog` reads it
#      out/sections_review.tsv  flags for gate 2 (below); report only
#      out/sections.npz         the merge fixture: `pin` replays the MERGE step; the lattice split is not replayed.
#                               Rasters are POST-split, ids 1..S = sections.txt + 1, at a bin <= pitch / 2 (one lattice
#                               point per bin, so assign_points reproduces sections.txt; other points take their nearest
#                               lattice point's section), in a shifted frame: bin = floor((native um - origin_um) / um_per_bin)
#      out/review.png           pre-merge components outlined, sections filled as the points say (a bin two sections share
#                               shows the higher id), so a split reads as one outline in two colours
```

`point_sections` refuses input that is not a lattice at `--pitch-um`: at least 80 % of points must have a nearest
neighbour within 5 % of it, and the directions of the neighbour vectors within 1.05 pitch must line up with a hexagonal
or a square lattice: their 6th angular harmonic (the mean of exp(6i·angle)) at least 0.9 with the 4th under 0.5 is
hexagonal, the 4th at least 0.9 with the 6th under 0.5 is square, and anything else is refused. Directions, unlike a
neighbour count, do not change with missing sites (holes, tissue edges) or with rotation. The type also sets the area
one point stands for (sqrt(3)/2 pitch² or pitch²). Cell centroids fail this on purpose, because the lattice adjacency below
cuts single sections apart on irregular points. Rasterise them and use `detect`. A wrong `--pitch-um` or
`--units-per-um` fails the same way.

Steps 1-4 run on a point-count raster at max(25 um, pitch) bins with `min_count` 1, so any point is tissue and
`--min-count` is refused. The other `DetectParams` apply, and their pixel values are in those bins. Every point then
gets its section, and **touching serial sections are split on the points' own lattice**:

- **Which sections are opened.** A section over 3x the slide's median section. This trigger is load-bearing. On a
  reviewed slide, lowering it to 1.5x or removing it cut single sections that have a real neck (34 -> 36 and -> 44
  sections). So a fused pair, about 2x the median, is not opened; it is flagged instead.
- **What makes a core.** A point is a core when its 5.5-pitch disc holds at least 90 % of the section's 95th-percentile
  disc count. The occupancy is relative, so an over-sized disc still finds the centres. Cores are adjacency components
  at 1.05 pitch.
- **When it splits.** Only into cores of comparable size: at least 0.5x the largest and at least `min_area_um2`. Every
  point then goes to its nearest core. A lobe far smaller than its section stays with it.
- **What it separates.** Sections across glass that are joined by strands narrower than the disc, such as stray points
  or tissue bridges. There is no binning or smoothing in this step, because a 25 um raster's closing or any blur
  bridges a one-row gap. Blunt sections in broad contact with no glass, such as two tips overlapping into a neck about
  100 um wide, stay one section: pin those.

On two reviewed serial-section slides (one Stereo-seq, one Xenium, different lattices) the disc radius was flat over
4.5-6.5 pitches. At 3.5 pitches one touching row was lost, and a split on a smoothed 5 um raster recovered one touching
row fewer.

`sections_review.tsv` flags each section against its nearest neighbour within 200 um, edge to edge. Nothing is changed.

- **`possible_fragment`**: the section has at most 0.25x that neighbour's points. This is the series-continuity rule:
  serial sections vary smoothly in size, so a far smaller neighbour is a candidate torn piece. The same geometry was a
  real fragment on one reviewed slide and a real small section on another. Measured against the slide median instead
  of the neighbour, it flagged every small early-stage section on a mixed-stage slide.
- **`possible_touching_pair`**: the section has at least 1.8x the points of its nearest neighbour, counting only
  neighbours that are not its own fragments. This is the fused pair the 3x trigger does not open.
- **`split_check_not_run`**: the slide has at most 2 sections, so every section gets this flag (no neighbour, no gap).
  The 3x trigger needs a slide median and opens nothing here, and the pair rule may have no peer to compare against.
  Two serial sections fused by a strand would otherwise come back as one unflagged section. There is no split rule for
  this case, because opening every section cut real necks (above). Check each section by eye; pin a split if it is a pair.

On the reviewed slides, 6 flags over about 210 sections held 3 real cases. To act on a fragment, either pin a sections
file in your project, or re-run `points` with `--merge-frag-reach-um R --merge-size-frac F`. Both are needed:
the size rule gates the reach.

Every `DetectParams` field is a `detect` flag (`--min-area-um2`, `--merge-diameter-um`, …); `pin`
takes only the `--merge-*` ones, since it replays the merge alone. Per-slide overrides belong in the
your project's config, next to the reason for them.

### 1–2 · Mask and components: pick the mask source by its failure mode

| Mask source | Fails when | Seen as |
|---|---|---|
| Transcript density (`--density`) | the matrix-derived tissue cut is permissive: a diffuse low-level lawn bridges every section | one slide-sized component at any threshold (3 sections found instead of ~20) |
| Rasterised cell centroids (`--density` on a cell-count raster) | opening on a sparse point support shreds thin appendages off sections | too many sections; sub-0.14 mm² satellites sitting 56–177 µm off a 12× larger parent |
| Extent + cores (`--extent … --cores …`) | — so far | resolves both: outline from the image mask, separation from nuclei, split only at comparable cores (`core_ratio`) |

Check that a mask does not simply discard tissue: report the fraction of all counts that fall inside
any section. On one chip the extent + cores mask kept 91 % against 78 % for centroids.

#### The count floor (`--min-count`): read the histogram first

The default floor (5 per bin at 25 µm) is a starting value, not a rule. Plot log10(counts) per
non-empty bin before choosing one; the shape decides what a count mask can do:

| Histogram | Means | Do |
|---|---|---|
| one group | no background group to remove; an export already cut to the tissue outline looks like this (check its provenance, the histogram alone does not prove it) | do **not** count-mask; a floor only cuts real low-count tissue (it removed 41 % of one such section) |
| two groups | lawn (or specks) and tissue | floor in the valley between them |
| three groups | isolated specks (1–10), the bare-chip lawn, tissue | floor in the valley directly **below the highest-count group** (tissue), whatever the groups below it weigh, as long as the floor keeps >= 5 % of the non-empty bins (below that it refuses, see next); a two-class split (Otsu) landed inside the lawn's shoulder, and a cut between the two heaviest groups lands between specks and lawn when they outweigh tissue — both let chip area back in |

`--min-count-auto` reads that valley off the raster (`count_valley`, a kernel density in log
space that treats integer gaps and groups at either end of the range correctly) and refuses a
raster with no qualifying second group instead of masking it. A group qualifies with >= 5 % of the
non-empty bins **or** of the molecules. Peaks split only by a shallow dip are one group. An empty
raster, or one holding inf / NaN, raises. A float raster keeps a float floor.

It also refuses (prints `ambiguous: a small high-count group ... sits above a larger group`) when
the floor under the top-count group would keep under 5 % of the non-empty bins (that group qualified
**only** on molecules) and a group with >= 5 % of the bins sits below it. Bins are split between
neighbouring qualifying groups at the low point between them, so a stray tail value of the tissue
that forms its own small peak still counts with the tissue. A small section above the chip lawn and
a small cluster of very hot hexagons above real tissue give that same histogram; read as tissue, the
hot cluster put the floor above almost all of the real tissue (it kept 0.5 % of one test slide).
Read the histogram and pass `--min-count`.

Known limits — both look like "tissue above background" in the histogram, so check the mask
against the image:

- tissue with two densities (a sparse tissue and a dense organ, two qualifying groups) gets its
  floor under the **dense** group;
- a hot cluster holding >= 5 % of the bins is read as tissue: 5 % of bins at 15,000 counts above
  50 % tissue at 1,500 puts the floor above all of the real tissue, without a refusal.

A valley floor can still trim tissue that is genuinely low-count at the outline (skin at a
section's edge, for one). `review.png` shows only what the mask kept, so it cannot show this:
plot the source raster with the mask outline drawn on it and look at what lies just outside. Prefer
the two-signal path whenever an image exists.

Components are 4-connected. Diagonal-only contact is a sampling artefact at a boundary, and
8-connectivity fuses neighbours. Erode/regrow seeding (`--erode-px`) separates touching sections,
but it also deletes genuinely small ones, so it is off by default.

`--min-area-um2` drops components **before** the merge. A real fragment below the floor is dropped,
not attached. If the review shows lost satellites, lower it. A per-point consumer that must not lose
anything (thin edge structures trimmed by the opening, dropped specks) maps its points through
`assign_points`, which gives every point its nearest section instead of label 0.

**Hexagon lattices (the thin tier's sections).** `hexagon_sections(xy_um, pitch_um, ids=None, gap_um=100,
min_mm2=1)` is the point-cloud entry the thin tier calls (`cartoagent_lite/thin_tier.py`, Amendment 22). The
density raster is the single-signal path built from the hexagons themselves: the count of hexagon centres
per bin at `um_per_bin` = the lattice pitch, so an unbroken lattice leaves no empty bin. Tissue is a bin
holding at least one hexagon (`min_count` 1). There is no opening, because opening shreds thin ribbons (see
the mask table). A closing DISK of odd diameter at least `gap_um / pitch + 1` bins bridges glass up to
about `gap_um` in every direction, and a fixed merge threshold of `gap_um + pitch` (bin centre to bin
centre, Euclidean: the glass plus one hexagon) rejoins whatever the closing left apart. The adapter closes
with a disk itself and hands `identify` the closed mask: `tissue_mask`'s square reaches about 1.4 times
farther along its diagonal, so glass at 45 degrees was bridged up to about 150 µm (the Stereo-seq path keeps
the square). The diameter cap, the area ceiling and the gap-valley
threshold are all off. On a hexagon lattice a section means tissue not separated by more than `gap_um` of
glass, transitively, at any size. Those Stereo-seq defaults were fitted to chips of many similar sections
and do not apply here. Components under `min_mm2` are dropped before the merge. Their hexagons reach the
nearest section through `assign_points`, which also keeps the gap matrix down to the large pieces. A
detected section whose hexagon area is under `min_mm2` then folds into the section of its nearest hexagon.
Caller ids (`>= 0`) win: those hexagons are never merged or folded. When no free piece reaches `min_mm2`
but a caller section does, the free hexagons join their nearest hexagon in such a caller section and
detection is skipped (lowering the floor would make every speck a component, and the gap matrix grows with
the square of their count). One tissue section returns all zeros,
so a one-section slide reproduces the thin tier's `sections=None` output byte for byte.

### 3 · Merge: rejoin the pieces of one section

Raw components over-split. A thin neck lost to downsampling, a lobe the tissue cut pinched off, or a
section torn at mounting each arrive as several components. The rule is single linkage under a
per-slide gap threshold, then two guards on each union:

- **Threshold from the slide's own gap valley.** Sort each component's nearest-neighbour gap and cut
  at the largest *multiplicative* jump. The within-section and between-section scales differ between
  slides by a factor. On one chip sections sat ≥ 660 µm apart; on another the interquartile range was
  75–177 µm. A global 200 µm threshold, applied alone before the guards, reproduced the first and
  collapsed the second from 21 sections to 8. The jump must reach `--merge-min-jump` (1.5×; the reviewed
  chips' jumps were 2.04–3.77×). Below that there is no valley and nothing merges on distance:
  otherwise a slide of two or three whole sections reads their mutual gap as the threshold and merges
  them all.
- **Diameter cap** (`--merge-diameter-um 1200`). Single linkage is transitive. Hops of 79 and 135 µm
  once joined three sections whose extreme pair was 2,225 µm apart. Legitimate multi-piece
  sections reached 690 µm.
- **Merged-area ceiling** (`--merge-max-area-mult 1.4` × median section area). On two of the three
  reviewed chips without fragment overrides, true sections sat within 1.12× of their median (1.18× on the
  third).
  The over-merge it blocks was 1.74×. Fragment unions are exempt, and a torn chip needs that: its
  largest true section is itself 1.74×.

Two further rules are off by default and set per slide: `--merge-size-frac` and
`--merge-frag-reach-um`. On a slide mounted with torn sections, satellites can sit further from their
body than true neighbours sit from each other (satellites at 90–177 µm, closest true neighbours at
168 µm). No distance separates the two cases, but a size ratio does: a fragment pair may reach
further, and two section-sized pieces merge only when touching. "Fragment" is judged on the two groups
being joined, so a satellite already attached to one body cannot carry it into another. The price: pieces
of one torn section that pair up first (a 2×2 tear) can count as section-sized halves and then rejoin only by
touch. The review figure shows the split; raise `--merge-size-frac` or use `--merge-absorb-frac` for that slide. Do not turn this
on globally. A slide with genuinely small, close neighbours would wrongly merge them.

**Absorbing satellites of a large section** (`--merge-absorb-frac`, off by default). A whole-embryo
section can keep its satellites as sections of their own. Their opposite-side gap trips the diameter
cap, so the unmerged specks drag the median section down to speck size, and the area ceiling then
refuses every union with the body. When a run is known to carry one or a few large sections, set
`--merge-absorb-frac 0.05`: after merging, every section under 5 % of the largest joins the nearest
section at or above that size, at any distance. Each one joins directly, never through another small
section; pieces the guarded merge already joined travel together. It stays off by default because
size alone cannot tell a speck from a small real section, such as the small strips on a barnyard
chip. A review of a size-relative exemption to the guards found exactly that, and found it let
pieces chain onto a section through a speck. So no guard is relaxed; the absorb step runs after
them.

**Fitting the rule.** Fit on at least two reviewed slides, because each one brackets a parameter
from one side only. Report the window, not the value: a parameter sitting mid-window is robust,
and one at an edge is a knife. A pure relative-size rule looked right on one slide and failed on the
next. It fixed one slide's over-merge and split another's 27 sections into 42. The bad pair scored
*below* the good ones, so no threshold existed. Test a candidate rule on every reviewed slide before
adopting it.

A slide with no split sections can still show a jump of 1.5× or more, and then something below the
threshold merges. The review figure is the check. Before the minimum jump existed, mending the tear
in `tests/test_sections.py`'s synthetic slide merged its two rows. The test now asserts the six sections
stay apart.

**One place merges.** `identify` is the only detection-side caller of the merge, and `pin` replays
the same function. In the original analysis, figures once merged while metrics did not. A deck then
showed "60 sections" in its figure titles beside tables built on 27. Make every consumer (figures,
metrics, crops) read `sections.npz`/`sections.tsv`.

### 4 · Number

Sort by centroid y and start a new band wherever consecutive centroids jump by more than
`--row-gap-um`. Within a band, sort by x. Ids follow the array frame (row 0 first). The review
figure draws with `origin="lower"`, so the first band is at the bottom and `S01` is its leftmost
section. Bands chain on consecutive gaps, so a diagonal run of sections with small y steps forms one
band.

### 5 · Review figure: show the decision, not the result

`review.png` fills each section in one colour, with a bold `S## · area` label above it. Every
**pre-merge** component is outlined in black, with its own small number at its innermost point. A merge reads as several outlines inside
one colour, which is the judgement the reviewer is asked for. A figure of final labels alone cannot
be checked: you can see that a section is large, but not that it swallowed three components. In the
original analysis the reviewer caught an over-merge by eye on this figure, and hand-grouped 60 components
into the 27 sections that became the fitted ground truth.

Open the figure for the reviewer, and keep every graded figure as the record of what was confirmed
and when. The figure is gitignored if the project ignores PNGs, so give it a ledger row.

### 6 · Pin: committed ground truth, scored pairwise

The reviewer groups the **numbers printed on the figure**. The printed numbers are the component ids in
`components.tsv`, and `sections.npz` is keyed on them. A fixture keyed on raw label order gives the
right *count* with the wrong identities: 27 sections at 94.24 % pairwise. `pin` therefore compares
every pair of components: "same section" vs "different section", reviewed against merged. One wrong
merge fails the slide.

Commit `sections.npz` (the component and section label rasters, gaps, areas and threshold; no
expression) and the groups file in your project. Run `pin` in its checks. The tripwire
exists because a fitted rule once stopped being applied: a compute host ran a copy of the code that
predated the merge commit. For two days the numbers quietly reverted, and the grouping existed only
in a chat transcript, so nothing could catch it. Ground truth that is not committed cannot fail a
test.

`pin` replays the merge on gaps + areas without the raster. Real areas must travel with the fixture.
Areas derived from a one-pixel stand-in would make every area rule vacuous.

### 7 · Map to reference ids and build the catalog

`mapping.tsv` has one row per detection:

| column | values |
|---|---|
| `detection` | `S01` … from `sections.tsv` |
| `ref_id` | the reference number; empty for `debris` / `unlabeled` |
| `status` | `mapped`, `over-split` (extra pieces of a `ref_id`: exactly one row per `ref_id` is `mapped`), `debris`, `unlabeled` |
| `confidence`, `notes` | free; carried into the catalog |

`catalog` merges over-splits into one row: bbox union, summed area, area-weighted centroid,
`source_detections` listed. Excluded rows go to `catalog.excluded.tsv`. It raises on: an unmapped, unknown or
twice-mapped detection; a `ref_id` with no or several `mapped` rows; a `ref_id` on a `debris` or `unlabeled` row;
a missing column; and an empty section table.

**Who writes the mapping.** For a handful of sections, the reviewer writes it from the review figure
beside the mounting record. For many sections, a vision model can draft it for a reviewer to check:

- **Composite.** Put the detection figure, rotated into the reference orientation, side by side with
  the mounting image at equal height (1,500 px). Render the detection silhouettes without labels,
  apply the platform transform to image and centroids together, and then draw upright labels at the
  transformed centroids.
- **Prompt.** State the region, the expected reference range and the column layout. Include:
  "each reference section has exactly one number, no A/B sub-sections"; "numbers increase top to
  bottom within each column"; "adjacent fragments of one tissue piece may share a number (mark the
  smaller as over-split)"; and per-slide hints for unnumbered tissue ("two large unnumbered pieces
  between columns X and Y: mark unlabeled"). Ask for `S_label | ref | confidence | notes` for every
  detection.
- **Run more than one model and keep the comparison as a run record.** In the 2026-04 run, Gemini
  3.1 Pro made one error, a cascade from calling two boundary blobs halves of one section. A Claude
  Opus 4.6 run on the same composites failed in specific ways: it reversed numbering within every
  column, swapped columns, missed an interleaved two-column layout, and shifted a column by one or
  two. The proposed mitigation is untested: cluster detections into columns by x and label the
  columns in the prompt. Expect your own model ranking to differ, and keep the comparison.
- **The prior is not the answer.** The ranges you show the model are a prior, and they can be wrong.
  Several were wrong in the original analysis, and the disagreement exposed them. Keep the mapping run
  record as it was, and strip prior-relative notes ("outside expected range") from the catalog,
  which states the current answer.

## Frames and what the catalog does not establish

- Bboxes and centroids are in the platform-native µm frame of the raster. Record the transform to the
  reference image's orientation in your project, with its direction (native → reference or
  the reverse), and name it wherever a position is quoted.
- A reference id identifies a section; the id is not a physical z-coordinate. Consecutive-cut status,
  section thickness and skipped cuts need their own evidence (mounting notes, the operator's record).
  Keep cutting direction and anatomical axis separate.
- A slide-wide orientation transform does not register neighbouring sections to each other.
