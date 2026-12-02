# Visium HD / SpaceRanger Datasets: the cartoagent-lite scripts

No install is needed: the scripts run with `python3`. They need the Python packages numpy, pandas and matplotlib
(when one is missing they stop and say so; install them with `python3 -m pip install numpy pandas matplotlib`) and
the program punkst, which reads the records inside a region and draws factor maps. The outlines of squares and cells
and the H&E tiles are read in Python. The scripts write plain files into one results folder and working files into
another, and keep no record of how a result was made.

Nothing here is special to Visium HD except the layers `<square model>-cell` and the cells, which the scripts place
on the records by position (SKILL.md, section 2). The other skills' commands pages have every option.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/composition.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/composition.py" || echo "LITE is not the cartoagent-lite folder"
```

## punkst

The scripts look for punkst in this order: `--punkst PATH`; the variable `CARTOAGENT_PUNKST`; an earlier download in
the working folder; `punkst` on `PATH`; else they download the punkst release build for this machine. The skill
`spatial-maps` (its `reference/lite.md`, section *punkst*) has the details.

Many Visium HD Datasets store a factor label as numbers in some tiles and as text in others. The released punkst
then writes the label column empty for whole tiles, and a script stops with "Most molecules read from ... have no
label of the model". The records are all there; only the labels were lost on reading. Tell the user, and ask for a
punkst build that has the fix (given with `--punkst PATH` or `CARTOAGENT_PUNKST`). Do not go on with
`--allow-partial-labels` for shares you will report.

## 1 · Find a Dataset and its layers

```bash
python3 "$LITE/cartoagent_lite/datasets.py" search --platform visium
python3 "$LITE/cartoagent_lite/datasets.py" show <dataset id>
```

`show` lists each model with its family: `lda` (factor models, layer `<model>`), `square` (square bins, layer
`<model>-cell`) and `cell` (SpaceRanger cells, layer `<model>-cell`). `show` gives the Catalog address
(`s3://.../catalog.yaml`); the scripts take it or the id. Skill `find-datasets` has the rest.

The H&E file: its zoom levels and bounds in µm (the file is `hne.pmtiles` in the Dataset's folder; the https form of
the Catalog address with `catalog.yaml` replaced):

```bash
python3 "$LITE/cartoagent_lite/pmtiles_read.py" show https://<bucket>.s3.amazonaws.com/<path>/hne.pmtiles
```

µm per pixel at zoom z = 2 × 20037508.34 / 2^z / (pixels per tile side). The Dataset's file of records,
`genes_all.pmtiles`, read the same way, lists the label columns: `_K1` and `_P1` only (the top factor) or `_K1` to
`_K3`.

## 2 · Maps

A factor map at the bin size, and a few genes (skill `spatial-maps`):

```bash
python3 "$LITE/cartoagent_lite/maps.py" factors --dataset <address> --model <factor model> \
    --box <x0>,<y0>,<x1>,<y1> --scale 2 --out-dir results/maps --work work
python3 "$LITE/cartoagent_lite/maps.py" genes --dataset <address> --genes <G1>,<G2> \
    --box <x0>,<y0>,<x1>,<y1> --scale 2 --out-dir results/maps --work work
```

Without `--scale` the script picks 0.5 µm per pixel from the record density, which paints one dot per bin when the
records sit on bin centres. `--scale 2` is the bin size; `--scale 4` fills every pixel.

## 3 · The H&E with other layers

`overlay.py` stacks layers, bottom first (skill `spatial-maps`):

```bash
python3 "$LITE/cartoagent_lite/overlay.py" --dataset <address> --box <x0>,<y0>,<x1>,<y1> \
    --layer hne --out-dir results/overlay --work work --name hne
python3 "$LITE/cartoagent_lite/overlay.py" --dataset <address> --box <x0>,<y0>,<x1>,<y1> \
    --layer hne --layer "cells:<square model>,fill=cluster,opacity=0.5" \
    --layer "factors:<factor model>,pixel=2,opacity=0.6" --out-dir results/overlay --work work --name hne_layers
python3 "$LITE/cartoagent_lite/overlay.py" --dataset <address> --box <x0>,<y0>,<x1>,<y1> \
    --layer hne --layer "cells:<cell model>" --out-dir results/overlay --work work --name hne_cells
```

- `cells:<model>` takes the outlines of one Catalog entry: a square-bin model or the SpaceRanger cells. `fill=cluster`
  fills each with its cluster's colour.
- `pixel=2` draws the factors at the bin size; without it they are drawn at the picture's scale.
- The caption file beside the picture lists every layer and setting. The picture is not a check of registration.

## 4 · Composition, crosstab, Sankey and marker shares

The layer `<square model>-cell` or `<cell model>-cell` works wherever a layer does (skill `compare-annotations`):

```bash
python3 "$LITE/cartoagent_lite/composition.py" --dataset <address> \
    --models <factor model>,<cell model>-cell,<square model>-cell \
    --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" --out-dir results/composition --work work
python3 "$LITE/cartoagent_lite/crosstab.py" --dataset <address> --a <square model>-cell --b <factor model> \
    --rois <regions>.geojson --out-dir results/crosstab --work work
python3 "$LITE/cartoagent_lite/sankey.py" results/crosstab/<square model>-cell_x_<factor model>.crosstab.tsv \
    --out-dir results/sankey
python3 "$LITE/cartoagent_lite/marker_shares.py" --dataset <address> \
    --models <factor model>,<square model>-cell --gene-set "<set name>=<G1>,<G2>,<G3>" \
    --rois <regions>.geojson --out-dir results/marker-shares --work work
```

- The script prints one line per square or cell layer and region: how the clusters were placed ("point in square",
  "point in polygon"), how many positions lie inside one, and how many records got a cluster. The settings file
  repeats it. A cell layer leaves the records between cells without a label: that is the coverage of that layer.
- With a cell or square layer as `--a`, the crosstab has the rows `no cell` (records in no square or cell) and `cell
  without a cluster` (in one that has no cluster, such as squares off the tissue).
- A cell model with no file of outlines (the Catalog names only its file of cells) stops with one sentence: its
  clusters cannot be placed on records that carry no cell id.

## 5 · Marker genes and labels

```bash
python3 "$LITE/cartoagent_lite/programs.py" --dataset <address> --model <square model> --out-dir results/programs
python3 "$LITE/cartoagent_lite/dotplot.py" --dataset <address> --model <square model> --out-dir results/dotplot
```

The square-bin and cell models publish a count table per cluster and a marker table, so the dot plot and the label
table work as for a factor model (skills `characterize-programs` and `marker-dotplot`).

## 6 · Two decodes of one fit, and two regions

Two decodes published as two models (section 5 of SKILL.md):

```bash
python3 "$LITE/cartoagent_lite/crosstab.py" --dataset <address> --a <model, pixel mode> --b <model, single-molecule mode> \
    --rois <regions>.geojson --out-dir results/crosstab --work work
python3 "$LITE/cartoagent_lite/crosstab.py" --dataset <address> --a <model, pixel mode> --b <model, single-molecule mode> \
    --rois <regions>.geojson --hard --out-dir results/crosstab --work work --name decodes_hard
```

Genes that differ between two regions within the factors of a factor model (skill `compare-conditions`):

```bash
python3 "$LITE/cartoagent_lite/region_de.py" --dataset <address> --model <factor model> \
    --a-box <x0>,<y0>,<x1>,<y1> --a-name A --b-box <x0>,<y0>,<x1>,<y1> --b-name B --out-dir results/de --work work
```

## Not done by the scripts yet

Maps of jittered molecules, the H&E as an image file at native resolution and its registration check, the check that
the molecule file keeps every record and label, square pseudo-cells as single-cell data, decodes kept only in a local
Run directory, and whole Samples. These are the installed command's; with the scripts only, say so in one sentence.
