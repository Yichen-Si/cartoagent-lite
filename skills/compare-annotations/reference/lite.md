# Compare annotation layers: the cartoagent-lite scripts

No install is needed: two scripts run with `python3`. They need the Python packages numpy, pandas and matplotlib
(when one is missing they stop and say so; install them with `python3 -m pip install numpy pandas matplotlib`) and
the program punkst, which reads the molecules inside the regions and the cells around them. They write plain files
into one results folder and keep no record of how a result was made.

The scripts do the crosstab of two layers in regions, with the agreement of the two layers and a heatmap, and the
composition of the same regions by each layer. What they do not do yet is listed under *Not done by the scripts
yet*.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/crosstab.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/crosstab.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/crosstab.py" --help` lists every option.

## punkst

The scripts look for punkst in this order: `--punkst PATH`; the variable `CARTOAGENT_PUNKST`; an earlier download
in the working folder (`<work>/punkst/bin/punkst`); `punkst` on `PATH`; when there is none, they download the
punkst release build for this machine into `<work>/punkst/` and use it only when it matches the release's
checksums; when the release has no build for this machine, they stop with one sentence. The skill `spatial-maps`
(its `reference/lite.md`, section *punkst*) has the details.

## The layers

`python3 "$LITE/cartoagent_lite/datasets.py" show s3://<bucket>/<path>/catalog.yaml` lists the layers of each model
(skill `find-datasets`):

- `<model>`: a model decoded per pixel. The Dataset's molecule file carries, for each molecule, the up to three
  most probable factors of its pixel and their probabilities. A cell model that was decoded per pixel has this
  layer too: its cluster profiles without the cell outlines.
- `<cell model>-cell`: the clusters of segmented cells. The molecule file gives each molecule's cell id. The
  cluster of each cell is read with punkst from the cell model's file of cells (one point per cell, its column
  `topK`), for the box of the region plus 60 µm, and joined to the molecules on the cell id.

## Crosstab of two layers

```bash
python3 "$LITE/cartoagent_lite/crosstab.py" --dataset s3://<bucket>/<path>/catalog.yaml \
    --a <cell model>-cell --b <model> \
    --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" \
    --out-dir results/crosstab --work work
```

Layer `--a` is the rows, layer `--b` the columns. Two pixel models work the same way (`--a <model A> --b <model
B>`). Every ROI of every file given to `--rois` is one region, named by its title. `--box` adds a box in µm as one
more region; repeat it for more boxes. Two regions with one name are refused.

The script reads `catalog.yaml` and the layers' names and colours over https and prints one `read <link>` line per
file, then runs punkst once per region for the molecules and once per region for the cells. A region read before
is not read again (the working folder keeps its tables).

| Option | Default | Meaning |
|---|---|---|
| `--dataset` | | the Catalog address of one Sample, or a CartoStore id |
| `--a`, `--b` | | the row layer and the column layer |
| `--rois FILE ..` | | ROI files (CartoScope GeoJSON, µm) |
| `--box NAME=x0,y0,x1,y1` | | a box in µm as a region; repeatable; without `NAME=` it is called `box` |
| `--hard` | weighted | count each molecule once, for its most probable label in each layer. The default shares each molecule among its up to three most probable labels of each layer by their probabilities, as the installed command does |
| `--value` | `frac_of_a` | what the heatmap shows: `frac_of_a` (the share of each row), `frac_of_b` (the share of each column) or `log2oe` |
| `--min-share` | 0.005 | a label below this share of the joint mass is not drawn; the table keeps it |
| `--label-mode` | `K:name` | labels on the heatmap: `K:name`, `name` or `K` |
| `--no-plot` | | no figure |
| `--allow-partial-labels` | | go on when most molecules of a region came back without a label of a pixel model; say so in the report |
| `--fill-cell-labels` | | read in Python the clusters of the cells that punkst returned without one (see below) |
| `--font-size`, `--cell-mm`, `--dpi` | 6.5, 3.2, 300 | font size in pt, heatmap cell in mm, PNG resolution |
| `--out-dir DIR` | `results/crosstab` | the results folder |
| `--work DIR` | `work` | the working folder (punkst's tables) |
| `--name NAME` | `<layer A>_x_<layer B>` | first part of the file names |
| `--punkst PATH` | | the punkst program |

`--catalog-dir DIR` reads the Dataset's small files from a local copy of its folder instead of the network.
`--value` and `--min-share` change only the figure. The defaults of `--min-share` and of the drawing of `log2oe`
(from 5 molecules, limited to ±4) are the installed command's; they were set on one kidney study.

Result files in `--out-dir`:

| File | What |
|---|---|
| `<name>.crosstab.tsv` | one row per region and pair of labels: `roi layer_a K_a name_a layer_b K_b name_b joint expected log2oe frac_of_a frac_of_b log10p total both_coverage color_a color_b` |
| `<name>.crosstab.summary.tsv` | one row per region: `molecules`, `labelled_in_both`, `no_cell`, `cell_without_cluster` (shares of the region's molecules), `nmi`, `ari` |
| `<name>.<region>.crosstab.png`, `.pdf` | the heatmap of one region, with no caption text in the figure |
| `<name>.<region>.crosstab.caption.md` | the caption: what a cell is, the order, what was left out, the molecules in no cell, the agreement, and whether the names are drafts |
| `<name>.crosstab.settings.txt` | the values used: the way of counting, the regions with their tables, where the cell clusters came from and how many molecules got one, the agreement per region |

`joint` is the summed weight of the molecules labelled in both layers. `expected` = row sum × column sum / `total`;
`log2oe` = log2((`joint` + 0.5) / (`expected` + 0.5)); `frac_of_a` = `joint` / row sum; `frac_of_b` = `joint` /
column sum. For the same regions and layers the installed command writes the same numbers in these columns.
`log10p` is empty: the test is punkst's and is run by the installed command only.

**Rows for molecules with no cell cluster.** With a `-cell` layer the table also holds, after each region's rows,
the molecules that have a label of the other layer and none of the cell layer: `K` = -1, `no cell` (outside every
cell) and `K` = -2, `cell without a cluster`. For these rows `joint` is their summed weight by the other layer's
label; the share on the cell layer's side is within that row (what the molecules outside cells are made of); the
share on the other side is of all the region's molecules of that label (how much of a factor lies outside cells);
`expected` and `log2oe` are empty. They are not part of `total`, of the other rows' shares or of NMI and ARI. The
installed command gives the same shares, with hard counts, in its table of what segmentation misses.

**Cells that come back without a cluster.** punkst writes the cluster column empty for every cell of a tile in
which one cell has no cluster. The script then prints a note with the number of such cells, and their molecules go
to the row `cell without a cluster`. When that row is large, run again with `--fill-cell-labels`: the script reads
those cells' clusters in Python from the same file (slower) and the settings file says how many it filled. The
installed command does not fill them, so its numbers for such a region are those of a run without the option.

## Composition of the same regions

The script of the skill `compare-conditions` takes a `-cell` layer like a pixel model:

```bash
python3 "$LITE/cartoagent_lite/composition.py" --dataset s3://<bucket>/<path>/catalog.yaml \
    --models <model>,<cell model>-cell --rois <regions>.geojson --out-dir results/composition --work work
```

Each layer gets its own bars. `coverage` is the share of the region's molecules that the layer labels: for a
`-cell` layer it leaves out the molecules in no cell and in a cell without a cluster. Its options and files are on
the commands page of the skill `compare-conditions` (`reference/lite.md`).

## Not done by the scripts yet

The test of each pair of labels (p-values); marker shares of gene sets and the marker ceiling; label groups; Sankey
flows; the dot-style crosstab; several regions put together as one; whole Samples; cell counts and cells per mm²;
one colour table for all layers; square-bin models and Datasets whose molecules carry no cell ids. They are done by
the installed command only. Say so in one sentence when asked, and compute no p-value with code of your own.
