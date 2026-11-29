# Regions: how detection works, and tuning by looking

The detect command of the commands page runs these steps; every step is a value it prints and writes into the
table of regions. Option names are the same in both commands pages, except where a page says otherwise.

## Detection, step by step

1. **Target factors** from `--factors`, or from `--marker-genes`: each gene votes for the factor that holds the
   largest share of its model weight, and a voted factor is kept when it holds at least `--pick-min-share`
   (starting value 0.1) of the markers' weight. The vote is written as a table; read it.
2. **Target mass** of each molecule: the sum of the posterior of its top three labels that are target factors.
3. **Grid.** Total and target mass are summed on a `--grid` (4 µm) grid and smoothed (`--sigma` µm); the target
   share of a cell is smoothed target / smoothed total.
4. **Mask.** Cells whose target share is at least `--min-frac` and whose smoothed density is at least
   `--min-density` (0.05 molecules per µm²) make the mask; its connected parts (corners count) are the candidates,
   and parts smaller than a circle of half `--min-radius` are dropped.
5. **Shape.** circle: an equal-area circle per part, overlapping circles merged. blob: the outline of the part's
   grid cells, closed by one cell and simplified by half a cell, holes filled, overlapping outlines merged. Then
   each region grows by `--pad` µm.
6. **Filters.** A region is kept when its equal-area radius (without the pad) lies within `--min-radius` and
   `--max-radius`, and its target mass (the molecules inside the region) is at least `--min-mass`.
7. **Score** = the share of the molecules inside the region that belong to the target factors. Regions are
   numbered by descending score.

Starting values of the two shapes (not tuned on any Dataset; change them by looking):

| Shape | `--sigma` | `--min-frac` | `--min-radius` | `--max-radius` | `--min-mass` |
|---|---|---|---|---|---|
| circle (compact, round structures) | 8 | 0.5 | 40 | 200 | 500 |
| blob (irregular: infiltrates, nests) | 12 | 0.3 | 25 | none | 1000 |

The two tools trace blob outlines in slightly different ways, so the same request can give outlines that differ by
a few per cent of their area; the regions found are the same.

## Tune by looking

| Symptom on the review figure | Value |
|---|---|
| faint or small structures missed | lower `--min-frac`, `--min-mass` or `--min-radius` |
| neighbours merged | lower `--sigma` (structures that touch merge anyway) |
| ragged or fragmented outlines | raise `--sigma` |
| many tiny hits, or fragments beside the large patches | raise `--min-mass` (for example 2000 for immune infiltrates) |
| outline too tight (a capsule or rim outside it) | `--pad <µm>` |
| a large structure at the edge of a box missing | widen the box: regions whose centre lies outside the box are dropped |
| the wrong structure picked by marker genes | read the table of the vote; give `--factors` instead |
| many small spots of cells that only sit inside the structure | leave those factors out of the target; report them as what the regions hold |

Change one value at a time, look again, and name every change in the answer with what was seen. A count that
contradicts the user's expectation is a result to show (numbers and figure), not a reason to move values until it
agrees.

## Reading the table of regions

- `cx`, `cy`: the centre (µm); `radius`: the equal-area radius (µm), with the pad; `area`: µm².
- `score`: the share of the molecules inside that belong to the target factors; `target_mass`: their posterior sum;
  `n_molecules`: every molecule inside.
- `factors` (or `genes`), `min_frac`, `sigma`: the values the region was found with.
- Molecules per µm² (`n_molecules / area`) can differ several-fold between regions; say so when regions are
  compared.
