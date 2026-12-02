# Gradient profiles: the cartoagent-lite scripts

No install is needed: the scripts run with `python3`. They need the Python packages numpy, pandas and matplotlib
(when one is missing they stop and say so; install them with `python3 -m pip install numpy pandas matplotlib`), and
`axis_trace.py` also scipy. `axis_profile.py` reads the molecules of the box around the band with the program
punkst; `axis_trace.py` reads the Dataset's hexagon file with Python alone. The scripts write plain files into one
results folder and keep no record of how a result was made.

- `axis_profile.py`: the labels and genes along an axis, the summary, the band and zone ROI files, a plain figure
  with its caption file and a settings file.
- `axis_trace.py options` and `axis_trace.py pick`: candidate axes through the hexagons of chosen factors, and the
  picked one as an axis file.

What the scripts do not do yet is listed under *Not done by the scripts yet*.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/axis_profile.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/axis_profile.py" || echo "LITE is not the cartoagent-lite folder"
```

Every script lists its options with `--help`. `--catalog-dir DIR` reads the Dataset's small files from a local copy
of its folder instead of the network.

## punkst

`axis_profile.py` looks for punkst in this order: `--punkst PATH`; the variable `CARTOAGENT_PUNKST`; an earlier
download in the working folder (`<work>/punkst/bin/punkst`); `punkst` on `PATH`; when there is none, it downloads the
punkst release build for this machine into `<work>/punkst/` and uses it only when it matches the release's checksums;
when no working punkst can be had (the release has no build for this machine, the download fails, or the punkst
found is older than v0.1.5), it reads the molecules of the band with Python instead: slower, the same numbers, and
one line of the log says so and why. The skill `spatial-maps` (its `reference/lite.md`, section *punkst*) has the
details.

## 1 · An axis drawn by hand

Draw a map of the region first (skill `spatial-maps`), read the vertices in µm from the map's sidecar, and save them
as a GeoJSON LineString, for example `axis.geojson`:

```json
{"type": "Feature", "properties": {"name": "axis"},
 "geometry": {"type": "LineString", "coordinates": [[<x0>, <y0>], [<x1>, <y1>], [<x2>, <y2>]]}}
```

Or give the vertices directly with `--axis X0,Y0,X1,Y1,..` (µm; position 0 is the first vertex).

## 2 · An axis traced through a factor mask

```bash
python3 "$LITE/cartoagent_lite/axis_trace.py" options --dataset s3://<bucket>/<path>/catalog.yaml \
    --model <model> --factors <K>,<K> --links <L1>,<L2>,<L3> --min-points <N> \
    --rois <one section>.geojson --out-dir results/axis --name <name>
```

- The mask: the hexagons of `--model` whose most probable factor is one of `--factors`; with `--min-posterior P`,
  those whose probabilities over `--factors` add up to P or more. `--rois` keeps the hexagons inside the ROI files
  (give one tissue section at a time).
- `--links` (µm) and `--min-points` have no default: they are choices for each tissue. Ask the user, or try a few
  link distances and look. Pieces below `--min-points` are counted on the screen, never dropped silently.
- `--max-chains N` chains are drawn per panel (default 10); the table lists all.
- It writes `<name>.options.tsv` (section link_um chain n_points length_um x0 y0 x1 y1), the figure
  `<name>.options.png` (one panel per link distance, y up as CartoScope shows the tissue; each chain starts at an
  open circle and carries its number), and `<name>.options.npz` and `<name>.options.json` for `pick`.

Show the user the figure and the options, and let them pick the link distance and the chains in axis order. Then:

```bash
python3 "$LITE/cartoagent_lite/axis_trace.py" pick --options results/axis/<name> --link <L> --chains <I>,<J> \
    --out results/axis/<name>.axis.geojson
```

`pick` writes one LineString (its properties hold the length, the chains and the straight bridges between them) and
`<name>.axis.png` (the chosen chains and the written axis, from the square at position 0, with an arrow in the
direction of travel). `--reverse` runs the axis the other way.

## 3 · The profile

```bash
python3 "$LITE/cartoagent_lite/axis_profile.py" --dataset s3://<bucket>/<path>/catalog.yaml \
    --models <model>,<cell model>-cell --axis-file axis.geojson --band 150 \
    --bin 25 --depth-bin 25 --genes <G1>,<G2> --zones 0,<S1>,<S2>,end --smooth 3 \
    --out-dir results/profile --work work --name <name>
```

- `--models`: the layers to profile, one panel each: factor models, and `<cell model>-cell` for the clusters of
  segmented cells (each molecule takes the cluster of the cell it lies in; a molecule in no cell has no label).
- `--axis-file FILE` (one LineString) or `--axis X0,Y0,X1,Y1,..`.
- The window: `--band B` keeps the molecules within B µm of the axis (default 100); `--depth-range DMIN,DMAX` keeps
  DMIN ≤ d ≤ DMAX instead (write `--depth-range=-50,100` when DMIN is negative). d > 0 is on the left of the
  direction of travel as CartoScope shows the tissue.
- `--mask LAYER:K,K` keeps the molecules whose most probable label of LAYER is one of K (repeatable; all must hold).
  The layer of a mask is read even when it is not in `--models`. Report the mask: the zone files cannot carry it.
- `--rois FILE ..` keeps only the molecules inside the ROI files (the band and zone files are not cut to them).
- `--bin` is the bin width along the axis in µm (default 25); `--depth-bin` adds bins by distance from the axis
  (the table `<name>.profile2d.tsv`).
- `--hard` counts each molecule for its most probable label only; the default adds count × probability to each of
  its three most probable labels.
- `--genes G,G` adds gene counts per bin (`<name>.profile.genes.tsv`) and a gene figure. A gene with no molecule
  near the axis gets a note: check that it is on the panel.
- `--zones S0,S1,..,end` writes the band between consecutive positions (µm; `end` = the axis length) as ROI files.
- `--peak-min-count N`: in the summary, the bin of a label's largest fraction is looked for among bins with at least
  N molecules (default 100; a near-empty bin can have any fraction).
- The figure: `--keep [LAYER:]K,K` names the labels to draw (repeatable; default the `--top` heaviest of each layer,
  8); the rest is one grey dashed line. `--stacked` draws stacked shares instead of lines. `--smooth N` is a rolling
  mean over N bins, for display only (default 1); `--min-count N` blanks bins with fewer molecules (default 100; a
  grey band). `--label-mode` (`K`, `name`, `K:name`), `--font-size`, `--dpi`, `--no-plot`.
- `--allow-partial-labels` goes on when most molecules came back without a label (say so in the report).
- `--out-dir` (default `results/profile`) holds the results, `--work` (default `work`) punkst's tables and the
  downloaded punkst; `--name` (default `axis`) is the first part of the file names; `--punkst PATH` as above.

### What it writes

- `<name>.profile.tsv`: one row per bin, layer and label (zero rows included): layer bin s_start s_mid s_end K name
  color mass fraction per1k n_molecules coverage bin_molecules bin_count labeled_mass weight sample dataset.
- `<name>.profile.summary.tsv`: per layer and label: mass share mean_s s_q10 s_q50 s_q90 peak_mass_s peak_mass
  peak_fraction_s peak_fraction.
- `<name>.profile2d.tsv` (`--depth-bin`): the same by position bin and distance bin (dbin d_start d_mid d_end); only
  cells that hold molecules.
- `<name>.profile.genes.tsv` (`--genes`): bin s_start s_mid s_end gene count per1k bin_count.
- `<name>.profile.axis.geojson` (the axis) and `<name>.profile.band.geojson` (the band as a CartoScope ROI). Draw the
  band on a map before reading any curve: `maps.py factors ... --roi results/profile/<name>.profile.band.geojson`
  (skill `spatial-maps`).
- With `--zones`: `<name>.zones.rois.geojson` (all zones, one ROI each), `<name>.zone01.geojson` .. (one zone per
  file) and `<name>.zones.tsv` (zone s_start s_end d_min d_max area_um2 n_molecules count file).
- `<name>.profile.png` and `.pdf` (one panel per layer; no caption text in it) with `<name>.profile.caption.md`, and
  with `--genes` `<name>.profile.genes.png`, `.pdf` and `.caption.md`.
- `<name>.profile.settings.txt`: every value used (axis, window, bins, weights, mask, genes, zones, the box read, the
  molecules kept at each step, punkst, what the figure shows).

The installed command writes the same rows and numbers for the same axis, window and layers (it names the Dataset
by its Catalog id in `dataset`, as these tables do), and its band and zone outlines are the same.

## 4 · Tests on zones

The zone files go to the scripts of skill `compare-conditions`:

```bash
python3 "$LITE/cartoagent_lite/composition.py" --dataset s3://<bucket>/<path>/catalog.yaml --models <model> \
    --rois results/profile/<name>.zones.rois.geojson --out-dir results/zones --work work
python3 "$LITE/cartoagent_lite/region_de.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --a results/profile/<name>.zone01.geojson --b results/profile/<name>.zone03.geojson \
    --out-dir results/zones --work work
```

Read them as that skill says (direction, false discovery rate, the low-count flag). The mask is not in the zone files.

## Not done by the scripts yet

- The heatmap of one label by position and distance (the table `<name>.profile2d.tsv` is written), label groups and
  colour tables in the profile figure.
- Zone files cut to the ROIs given, and candidate axes for several tissue sections in one run (give one section's
  ROI instead).
- A curved band around a centre (relative depth, position along the arc).
- Genes and the distance to many small structures, their trend tests and shuffled null, and the meta-analysis across
  Samples and donors.
- Keeping the axis and the choices in a Runbook with a Record of each run.

These need the installed command. Do not compute them with code of your own.
