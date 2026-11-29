# Section identification: the cartoagent-lite scripts

No install is needed: the steps are scripts run with `python3` (numpy, scipy and matplotlib must be importable).
They write plain files into one results folder and keep no record of how a result was made.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/sections.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/sections.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/sections.py" <subcommand> --help` lists every option of a step.

## Values: the dataset profile

Every detection value is a key of a dataset profile's `sections.json` (`detect_<field>`, `point_bin_um`,
`split_*`, `flag_*`, `lattice_share`, `count_valley_*`; the format is in `$LITE/docs/profiles.md`). Name the profile
with `--profile NAME|PATH`: a name under `$LITE/data/profiles/` or a profile folder. Two profiles come with
cartoagent-lite: `mosta_stereoseq` (detection values tuned on four hand-reviewed Stereo-seq chips) and
`pup_xenium5k` (detection values inherited from it; the split values were tuned on one Stereo-seq and one Xenium
slide). A flag given on the command line wins over the profile. With no profile and no flag the script stops
before it reads the input and names the missing `sections.<key>`.

## Input

A 2-D count raster in an `.npz` file (`[y, x]`, one array per signal) and its micrometres per bin. One signal:
molecule or factor density. Two signals, which do better when a thin layer of molecules lies between the sections:
an image-derived tissue outline as a covered fraction per bin (`--extent`), plus nuclei or cell-centroid counts
(`--cores`). Or a punkst hexagon file (`points`, below).

## 1 · Detect

```bash
python3 "$LITE/cartoagent_lite/sections.py" detect --npz slide.npz --density mid \
    --um-per-bin 25 --out-dir out/ --title <slide> --profile <profile>
# two-signal path: --extent <key> --cores <key> in place of --density
```

Give the count floor with `--min-count`, or let `--min-count-auto` read it off the histogram (it stops with the
reason when it cannot; then read the valley yourself and pass `--min-count`). To see what the floor trimmed, draw
the source raster with the mask outline yourself: `review.png` shows only what was kept.

A punkst hexagon file goes through `points`:

```bash
python3 "$LITE/cartoagent_lite/sections.py" points --points hex.txt --pitch-um 18 \
    --units-per-um 1 --out-dir out/ --title <slide> --profile <profile>
```

It writes `sections.txt` (one section id per input row), `sections.tsv`, `sections.npz` (the merge fixture),
`review.png` and `sections_review.tsv` (the review flags; it also prints one `REVIEW` line per flag). It refuses
anything that is not a regular hexagonal or square lattice at `--pitch-um`: cell centroids, a wrong pitch or wrong
units (`--units-per-um`). For cell centroids, make a count raster and use `detect`.

## 2 · Review

Open `out/review.png`; on the point path also go through `out/sections_review.tsv`. To change the grouping, rerun
with other values: `--merge-gap-um`, `--merge-diameter-um`, `--merge-max-area-mult`, `--min-area-um2`; for a slide
mounted with torn sections `--merge-frag-reach-um` with `--merge-size-frac`; for a run known to hold one or a few
large sections whose satellites stay separate `--merge-absorb-frac 0.05` (never on a slide with small real
sections).

## 3 · Pin

```bash
printf '2,3\n7,8,9\n' > reviewed_groups.txt          # one section of several components per line
python3 "$LITE/cartoagent_lite/sections.py" pin --fixture out/sections.npz \
    --groups reviewed_groups.txt --profile <profile>   # and the same --merge-* flags as detect
```

Exit 0 means every pair of components agrees with the review; exit 1 lists the pairs that do not. `pin` replays the
merge step only (not the point path's lattice split).

## 5 · Catalog

```bash
python3 "$LITE/cartoagent_lite/sections.py" catalog --sections out/sections.tsv \
    --mapping mapping.tsv --out catalog.tsv
```

It writes `catalog.tsv` and `catalog.excluded.tsv`.

## Files and frame

`detect` writes into `--out-dir`: `components.tsv`, `sections.tsv`, `sections.npz` and `review.png`; `points` the
files listed above. Centroids and boxes of `detect` are in the raster's own frame (micrometres from its first bin,
at pixel centres); those of `points` are in the input's micrometres.

A per-point reader maps its points with `sections.assign_points(sec, x, y, um_per_bin)`, which never returns 0. For
`points` output, first subtract the saved `origin_um` from x and y (its rasters start at that origin, not at 0) and
subtract 1 to get the `sections.txt` id (its saved raster is the one after the split, and gives every input point
its `sections.txt` id).

## More

The long form of the procedure, with every failure it has hit: `$LITE/runbooks/section_identification.md`.
