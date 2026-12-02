# Compare models: the cartoagent-lite scripts

No install is needed: three scripts run with `python3`. They need the Python packages numpy, pandas and matplotlib;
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

## Which K: the report on the published models

```bash
python3 "$LITE/cartoagent_lite/k_report.py" --dataset s3://<bucket>/<path>/catalog.yaml --out-dir results/k-report
```

It reads every factor model of the Dataset that has a hexagon file: the model's gene-by-factor table and the
hexagon file (the centre and the top factor of each hexagon), anonymously over https. No punkst, no molecules, no
cells. It prints the table, the rule of thumb, how many factors of the largest K are near-empty, and what each of
the two rules takes.

| Option | Default | Meaning |
|---|---|---|
| `--dataset` | | the Dataset's Catalog address, or its CartoStore id |
| `--models M1,M2,..` | `auto` | the models to report; `auto` is every factor model with a hexagon file. Models of several hexagon widths stop the script: give those of one width |
| `--box x0,y0,x1,y1` | | only the hexagons whose centre is in this box (µm) |
| `--near-empty-share` | 0.001 | a factor is near-empty when it is the top factor of a smaller share of the hexagons |
| `--incoh` | 0.2 | a factor is scattered when a smaller share of its hexagons agree with their neighbours |
| `--neighbours` | 6 | the nearest hexagons a hexagon is compared with |
| `--distinct-max` | 0.8 | two factors of one model at or above this cosine are a near-duplicate pair |
| `--noise-max-share` | 0.25 | both rules stop at the first K with more near-empty or scattered factors than the larger of 1 and this × K |
| `--twin-max-share` | 0.1 | region rule: at most the larger of 1 and this × K near-duplicate pairs |
| `--low-coh-tol` | 0.05 | region rule: coherence within this of the best model's |
| `--fine-coh-tol` | 0.1 | programs rule: coherence within this of the best model's |
| `--no-plot`, `--font-size`, `--dpi` | , 6.5, 300 | no figure; font size in pt; PNG resolution |
| `--out-dir DIR`, `--name NAME` | `results/k-report`, `k-report` | where the files go and their first part |

`--catalog-dir DIR` reads the Dataset from a local copy of its folder. The defaults of the values are starting
values set on one or two other studies, not on this Dataset.

| File | What |
|---|---|
| `<name>.tsv` | one row per model, smallest K first: `model k hexagons near_empty in_use scattered noise_layers coherence max_similarity near_duplicate_pairs region_rule programs_rule`. `noise_layers` counts the factors that are near-empty or scattered; a rule cell is `ok` or the conditions that failed |
| `<name>.factors.tsv` | one row per factor: `model factor name hexagon_share coherence near_empty scattered near_duplicate_of` |
| `<name>.png`, `.pdf` | left, the factors of each model, in use and near-empty; right, coherence. No caption text in it |
| `<name>.caption.md` | the caption, with the rule of thumb and what each rule takes |
| `<name>.settings.txt` | the values used, the rules in words, and where the defaults came from |

The rules are those of `ksuggest.py` (the K suggestion from repeated fits, skill `spatial-annotation`), here with one
published model per K, so without the stability of repeated fits. The installed command applies the same rules.

## Not done by the scripts yet

Agreement in space for models of two Datasets of the same tissue, and the test of each pair of factors; choosing K
with repeated fits of one K, with artefact genes, or with each step to a larger K judged on segmented cells; serial
sections. They are done by the installed command only. Say so in one sentence when asked.
