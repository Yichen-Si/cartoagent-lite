# Compare models: the cartoagent-lite scripts

No install is needed: two scripts run with `python3`. They need the Python packages numpy, pandas and matplotlib;
when one is missing they stop and say so, and they are installed with `python3 -m pip install numpy pandas
matplotlib`. They write plain files into one results folder and keep no record of how a result was made. No punkst
is run, except for the agreement in space (`--spatial`), which reads the molecules of the regions with punkst.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/compare_models.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/compare_models.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/compare_models.py" --help` lists every option.

## Compare two models

A model is written `<Dataset>:<model>`: the Dataset's Catalog address (or its CartoStore id), a colon, the model id
as the Catalog writes it. Put the whole value in quotes: some shells change text after a colon.

```bash
python3 "$LITE/cartoagent_lite/compare_models.py" \
    --a "s3://<bucket>/<path>/catalog.yaml:<model A>" --b "s3://<bucket>/<path>/catalog.yaml:<model B>" \
    --out-dir results/compare-models
```

Models of two Datasets: give each its own address. For a Multi-sample dataset give the `catalog.yaml` of one Sample.
The script reads each Dataset's `catalog.yaml` and the model's gene-by-factor table (`model`, or `post` for a model
of segmented cells), its names and its colours, anonymously over https, and prints one `read <link>` line per file.

| Option | Default | Meaning |
|---|---|---|
| `--a`, `--b` | | model A (rows) and model B (columns), each `<Dataset>:<model>` |
| `--genes` | `shared` | `shared` (both tables), `panel` (shared and on both gene panels), or a file with one gene per line |
| `--metric` | `cosine` | `cosine`, `pearson` or `spearman` |
| `--transform` | `none` | `none`, `sqrt`, `log`, `clr` or `enrich`, applied to each factor's gene distribution first |
| `--min-similarity` | 0.5 | one-to-one pairs below it are `weak` |
| `--top-genes` | 8 | top genes per factor in the matched table |
| `--no-plot` | | no heatmap |
| `--label-mode` | `K:name` | factor labels on the heatmap: `K:name`, `name` or `K` |
| `--font-size`, `--cell-mm`, `--dpi` | 6.5, 2.4, 300 | font size in pt, heatmap cell in mm, PNG resolution |
| `--out-dir DIR` | `results/compare-models` | the results folder |
| `--name NAME` | `<model A>_vs_<model B>` | first part of the file names |

`--catalog-dir-a DIR` and `--catalog-dir-b DIR` read a Dataset from a local copy of its folder instead of the
network. The defaults of `--metric`, `--transform` and `--min-similarity` are the ones cartoagent has; they were set
on one kidney study.

Result files in `--out-dir`:

| File | What |
|---|---|
| `<name>.compare-models.tsv` | every pair: `K_a name_a K_b name_b similarity rank_in_a rank_in_b mutual_best`, the colours, the models, the metric, the transform and `n_genes` |
| `<name>.compare-models.matched.tsv` | the one-to-one pairs, then the unmatched factors: `status`, `similarity`, `mutual_best`, the ranks, `second_b`, `second_sim`, `margin`, `top_genes_a`, `top_genes_b`, `shared_top_genes` |
| `<name>.similarity.png`, `.pdf` | the heatmap, with no caption text in it |
| `<name>.similarity.caption.md` | the caption: what a cell, a box, the order and the strips mean, and whether the names are drafts |
| `<name>.settings.txt` | the values used and where the defaults came from |

The one-to-one pairs are those with the largest summed similarity. The heatmap rows are ordered by average-linkage
clustering of their similarities; the installed command orders them with another program, so its row order can
differ, while the tables are the same.

## Agreement in space

For two models of one Dataset, both decoded per pixel, add `--spatial` and the regions:

```bash
python3 "$LITE/cartoagent_lite/compare_models.py" \
    --a "s3://<bucket>/<path>/catalog.yaml:<model A>" --b "s3://<bucket>/<path>/catalog.yaml:<model B>" \
    --spatial --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" \
    --out-dir results/compare-models --work work
```

| Option | Default | Meaning |
|---|---|---|
| `--spatial` | | also read the molecules inside the regions, with both models' labels on each molecule |
| `--rois FILE ..` | | ROI files (CartoScope GeoJSON, µm); every ROI is one region |
| `--box NAME=x0,y0,x1,y1` | | a box in µm as one more region; repeatable |
| `--allow-partial-labels` | | go on when most molecules of a region came back without a label; say so in the report |
| `--work DIR` | `work` | the working folder (punkst's molecule tables) |
| `--punkst PATH` | | the punkst program (the order in which it is looked for: skill `spatial-maps`, `reference/lite.md`, section *punkst*) |

The joint mass of a pair of factors is the sum over the molecules of count × P_a × P_b, over the up to three most
probable factors of each model, as in the installed command. It adds to the results:

| File | What |
|---|---|
| `<name>.spatial.crosstab.tsv` | per region and pair of factors: `joint expected log2oe frac_of_a frac_of_b total` (the layout of the crosstab of the skill `compare-annotations`) |
| `<name>.compare-models.tsv` | gains, summed over the regions: `spatial_joint`, `spatial_frac_of_a` (the share of A's factor that lies on molecules of B's factor), `spatial_frac_of_b`, `spatial_log2oe`, `spatial_mass_a`, `spatial_mass_b` |
| `<name>.compare-models.matched.tsv` | gains the same columns and `spatial_best_b` (the B factor that shares most of A's mass), `spatial_best_frac_of_a`, `spatial_agrees` (the gene-profile partner is that factor), `empty_factor` (a factor with no mass in the regions) |
| `<name>.spatial.png`, `.pdf`, `<name>.spatial.caption.md` | a heatmap of `spatial_frac_of_a`, with its caption |
| `<name>.settings.txt` | gains the regions, the molecules read and how many gene-profile pairs are also the pair that shares most molecules |

The shares are those of the regions read. Models of two Datasets do not label the same molecules: the script
refuses `--spatial` for them.

## Colour model B like model A

```bash
python3 "$LITE/cartoagent_lite/match_colors.py" results/compare-models/<name>.compare-models.tsv \
    --out-dir results/colors
```

| Option | Default | Meaning |
|---|---|---|
| `--min-score` | 0.3 | below it a factor gets a new colour instead of its partner's or a shade of it |
| `--reverse` | | colour model A like model B instead |
| `--include-ref` | | also write model A's own rows (one file for both models) |
| `--ref-colors TSV` | the table's colours | model A's colours from a table (K and hex) |
| `--score` | `similarity` | `spatial_frac` reads a table made with `--spatial` (the agreement in space) |
| `--out-dir DIR`, `--name NAME` | `results/colors`, `<B>_like_<A>` | where the files go and their first part |

It writes `<name>.colors.tsv` (`layer K name hex ref_layer ref_K ref_name score how`; `how` is `matched`, `shade`
or `new`) and `<name>.colors.settings.txt`.

## Draw both models with the same colours

Draw model A as it is and model B with the colour table, on the same box (skill `spatial-maps`, its commands page
`reference/lite.md`):

```bash
python3 "$LITE/cartoagent_lite/maps.py" factors --dataset s3://<bucket>/<path>/catalog.yaml --model <model A> \
    --box <x0>,<y0>,<x1>,<y1> --name box --out-dir results/maps
python3 "$LITE/cartoagent_lite/maps.py" factors --dataset s3://<bucket>/<path>/catalog.yaml --model <model B> \
    --box <x0>,<y0>,<x1>,<y1> --name box_matched --out-dir results/maps \
    --color-table results/colors/<name>.colors.tsv
```

The maps need punkst (skill `spatial-maps`, *Where it runs*). A factor that the colour table lacks keeps the
Dataset's colour.

## Not done by the scripts yet

Agreement in space for models of two Datasets of the same tissue, and the test of each pair of factors; choosing K
among the published models; serial sections. They are done by the installed command only. Say so in one sentence
when asked.
