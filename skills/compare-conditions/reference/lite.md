# Compare conditions: the cartoagent-lite script

No install is needed: four scripts run with `python3`. They need the Python packages numpy, pandas and matplotlib
(when one is missing a script stops and says so; install them with `python3 -m pip install numpy pandas
matplotlib`) and the program punkst, which reads the molecules inside the regions and runs the tests (`samples.py`
needs no punkst). They write plain files into one results folder and keep no record of how a result was made.

- `composition.py`: the composition of regions by the factors of pixel models or by the clusters of segmented
  cells.
- `region_de.py`: the genes that differ between two regions within each factor (punkst's test, with a volcano
  figure), and the quick screen of region A against region B.
- `samples.py`: the Samples of a Multi-sample dataset from small published tables: a first Sample sheet, the
  share of each factor in every Sample compared between groups of Samples, and the profile of every Sample.
- `sample_de.py`: the genes that differ between two groups of Samples within each factor, with one region per
  Sample (punkst's test).

What they do not do yet is listed under *Not done by the scripts yet*.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/composition.py` and
`cartoagent_lite/region_de.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/composition.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/composition.py" --help` and `python3 "$LITE/cartoagent_lite/region_de.py" --help`
list every option; so do `sample_de.py --help` and `samples.py sheet --help`, `samples.py abundance --help` and
`samples.py profile --help`.

## punkst

The scripts that need punkst look for it in this order: `--punkst PATH`; the variable `CARTOAGENT_PUNKST`; an earlier download
in the working folder (`<work>/punkst/bin/punkst`); `punkst` on `PATH`; when there is none, they download the punkst
release build for this machine into `<work>/punkst/` and use it only when it matches the release's checksums;
when no working punkst can be had (the release has no build for this machine, the download fails, or the punkst
found is older than v0.1.5), `composition.py` reads the molecules of the regions with Python instead (slower, the
same numbers; one line of the log says so and why), and `region_de.py` and `sample_de.py`, whose tests are punkst's,
stop with one sentence. The skill `spatial-maps` (its `reference/lite.md`, section *punkst*) has the details.

## Composition of regions

```bash
python3 "$LITE/cartoagent_lite/composition.py" --dataset s3://<bucket>/<path>/catalog.yaml --models <model> \
    --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" \
    --out-dir results/composition --work work
```

Every ROI of every file given to `--rois` is one region, named by its title. `--box` adds a box in µm as one more
region, for example a control region of the same size; repeat it for more boxes. Two regions with one name are
refused. `--models <model A>,<model B>` reads several models from the same molecules; each gets its own block of
bars. A model decoded per pixel is read from the Dataset's molecule file, which carries its labels. The clusters of
segmented cells are the layer `<cell model>-cell`: each molecule takes the cluster of its cell, read with punkst
from the cell model's file of cells; a molecule in no cell has no label, which shows as a `coverage` below 1 (the
skill `compare-annotations`, its `reference/lite.md`, says more). The script says so in one sentence for a model
that has neither.

The script reads `catalog.yaml` and the model's names and colours over https and prints one `read <link>` line per
file, then runs punkst once per region. A region read before is not read again (the working folder keeps its
molecule table).

| Option | Default | Meaning |
|---|---|---|
| `--dataset` | | the Catalog address of one Sample, or a CartoStore id |
| `--models` | | one or several layers, separated by commas: pixel models, and `<cell model>-cell` for the clusters of cells |
| `--rois FILE ..` | | ROI files (CartoScope GeoJSON, µm) |
| `--box NAME=x0,y0,x1,y1` | | a box in µm as a region; repeatable; without `NAME=` it is called `box` |
| `--hard` | weighted | count each molecule once, for its most probable factor. The default shares each molecule among its up to three most probable factors by their probabilities, as the installed command does |
| `--bars` | `stacked` | `stacked`: one bar per region; `grouped`: one group of bars per factor |
| `--top` | 10 | factors drawn per model; the rest is one grey segment (0 = all) |
| `--min-fraction` | 0.01 | a factor below this share in every region is not drawn on its own |
| `--groups FILE` | | merge the labels into label groups first (a groups table; skill `compare-annotations`); one row per group, with its members |
| `--label-mode` | `K:name` | factor labels in the key: `K:name`, `name` or `K` (`name` with `--groups`) |
| `--no-plot` | | no figure |
| `--allow-partial-labels` | | go on when most molecules of a region came back without a label; say so in the report |
| `--font-size`, `--dpi` | 6.5, 300 | font size in pt, PNG resolution |
| `--out-dir DIR` | `results/composition` | the results folder |
| `--work DIR` | `work` | the working folder (punkst's molecule tables) |
| `--name NAME` | the models, joined by `_` | first part of the file names |
| `--punkst PATH` | | the punkst program |

`--catalog-dir DIR` reads the Dataset's small files from a local copy of its folder instead of the network.
`--top` and `--min-fraction` change only the figure: the table holds every factor.

Result files in `--out-dir`:

| File | What |
|---|---|
| `<name>.composition.tsv` | one row per region, model and factor: `roi layer K name color mass n_molecules fraction coverage total_count labeled_mass` |
| `<name>.composition.summary.tsv` | one row per region and model: the three largest factors as `K:name=pct%`, the labelled and unlabelled shares, the molecules and the genes seen |
| `<name>.composition.png`, `.pdf` | the bars, with no caption text in the figure; a stacked bar carries the region's molecule count |
| `<name>.composition.caption.md` | the caption: what a bar and a segment are, how molecules were counted, the molecules per region, and whether the names are drafts |
| `<name>.composition.settings.txt` | the values used: the way of counting, the regions with their molecule tables and labelled shares, `--top` and `--min-fraction` |

`fraction` = `mass` / `labeled_mass` is the share that is drawn. `coverage` = `labeled_mass` / `total_count`.
`n_molecules` counts the molecules whose most probable factor is K. For the same regions and model the installed
command writes the same numbers in these columns.

A region with no molecule gets a note and no rows. When most molecules of a region come back without a label, the
script stops: punkst v0.1.5 or newer is needed. Tell the user, or pass
`--allow-partial-labels` and say in the report that the labels are partial.

## Genes that differ between two regions, within each factor

```bash
python3 "$LITE/cartoagent_lite/region_de.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --a <regions of interest>.geojson --a-name <name A> \
    --b-box "<x0>,<y0>,<x1>,<y1>" --b-name <name B> \
    --factors <K>,<K> --out-dir results/region-de --work work
```

Region A is every ROI of the files given to `--a`, taken together, plus every `--a-box`; region B the same with
`--b` and `--b-box`. `--a-title` (and `--b-title`) keeps only the ROIs with these titles, so two ROIs of one file
can be A and B. A region is named by `--a-name` / `--b-name`, else by the title of its one ROI, else `A` / `B`.

punkst (it must have the sub-command `conditional-de-region-pixel`; the script checks and says so in one sentence)
reads the molecules of both regions from the Dataset's molecule file, bins them into grid units per factor and
tests each gene within each factor. **beta > 0 means higher in B.**

| Option | Default | Meaning |
|---|---|---|
| `--model` | | the factor model to test within (a model decoded per pixel) |
| `--a FILE ..`, `--b FILE ..` | | ROI files of region A and of region B |
| `--a-title`, `--b-title` | all | only the ROIs with these titles |
| `--a-box`, `--b-box` | | a box `x0,y0,x1,y1` in µm; repeatable |
| `--a-name`, `--b-name` | see above | the names of the two regions in the tables |
| `--grid-size` | 20 | the grid unit in µm; the units are the observations of the test |
| `--min-count` | 10 | the least count of a factor in a grid unit |
| `--min-gene-total` | 30 | the least count of a gene in a factor, both regions together |
| `--min-prob` | punkst's, 0.01 | the least probability for a molecule to count in a factor |
| `--min-units` | 10 | `low_n` is set when a factor has fewer grid units than this in one region |
| `--max-pval` | keep all | drop table rows with p above this, after the false discovery rate was computed over all rows |
| `--threads` | 4 | threads punkst uses |
| `--factors K,K` | the 4 with most molecules | the factors drawn, one panel each |
| `--max-factors` | 4 | panels drawn when `--factors` is not given |
| `--fdr` | 0.05 | a gene is coloured below this false discovery rate |
| `--keep-low-n` | | also colour genes of factors flagged `low_n` |
| `--label-top` | 5 | genes named per side of a panel |
| `--genes G,G` | | genes to name in every panel that has them |
| `--label-mode` | `K:name` | panel titles: `K:name`, `name` or `K` |
| `--no-plot` | | no figure |

`--font-size`, `--dpi`, `--out-dir` (default `results/region-de`), `--work`, `--name` (default
`<model>.<A>_vs_<B>`), `--punkst`, `--dataset` and `--catalog-dir` are as for the composition script. The defaults
above are the installed command's values; the settings file states every one used.

| File | What |
|---|---|
| `<name>.region-de.tsv` | one row per factor and gene tested: `contrast K name gene beta se log10p fdr count_a count_b direction absent_in pi_a pi_b total_count n_units_a factor_count_a n_units_b factor_count_b low_n` |
| `<name>.region-de.abundance.tsv` | one row per factor: its count in A and B, `fc` (the share in B over the share in A), `n_units_a`, `n_units_b`, `low_n`, `direction` |
| `<name>.region-de.volcano.png`, `.pdf` | one panel per factor: `beta` against -log10 p; blue: higher in A, red: higher in B, grey: not significant or `low_n`; no caption text in the figure |
| `<name>.region-de.volcano.caption.md` | the caption: the regions, the direction, the thresholds, the genes that pass per factor, and whether the names are drafts |
| `<name>.region-de.settings.txt` | every threshold used, the regions, the genes tested, the row counts and where punkst's own tables are |

For the same regions, model and thresholds the installed command writes the same table. The installed command's
`plot de` reads this table too.

## The quick screen of region A against region B

```bash
python3 "$LITE/cartoagent_lite/region_de.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --a <regions of interest>.geojson --a-name <name A> --b <control>.geojson --b-name <name B> \
    --screen --out-dir results/region-de --work work
```

`--screen` runs the screen instead of the test: the molecules of each region are read with punkst and added up by
gene and factor, and punkst's `de-chisq` compares the two tables within each factor. **fold_change > 1 means higher
in A**, the opposite sign of the test. Every molecule counts as an independent observation, so the p-values are far
too small: use the screen to choose genes and factors, and the test to report them.

| Option | Default | Meaning |
|---|---|---|
| `--screen` | | run the quick screen instead of the test |
| `--min-fc` | 1.5 | the fold change a gene must reach, either way |
| `--max-pval` | 0.001 | punkst's p-value cut |
| `--min-count` | 10 | the least count of a gene in a factor |
| `--min-gene-total` | 20 | the least count of a gene over all factors |
| `--min-factor-total` | 100 | `low_n` is set when a factor's total in one region is below this |
| `--rank-by` | `log10p` | rank the genes of a factor and direction by p, or by fold change (`fc`) |
| `--top` | 20 | rows kept per factor and direction (0 = all) |
| `--factors K,K` | all | only these factors in the table |
| `--hard` | weighted | count each molecule once, for its most probable factor |
| `--allow-partial-labels` | | go on when most molecules of a region came back without a label; say so in the report |

Result files: `<name>.screen.tsv` (`layer K name rank gene fold_change log10p chi2 count gene_total frac_in_K
label_a label_b count_a count_b factor_total_a factor_total_b direction low_n`), the two count tables
`<name>.<A>.counts.tsv` and `<name>.<B>.counts.tsv` (genes by factors), and `<name>.screen.settings.txt` with every
threshold used. The screen draws no figure.

## The Samples of a Multi-sample dataset

`samples.py` has three commands. Each takes `--dataset MULTI`: the CartoStore id of a Multi-sample dataset, or the
address of its `multi-catalog.yaml` (find one with the skill `find-datasets`). It reads only small tables, with no
punkst, in seconds. `--catalog-dir DIR` reads the Dataset's files from a local copy of its folder instead of the
network.

### A first Sample sheet

```bash
python3 "$LITE/cartoagent_lite/samples.py" sheet --dataset <multi-sample dataset id> --out results/samples/sheet.tsv
```

`--out FILE` is the sheet to write: one row per Sample with the columns `sample`, `condition` (the disease field of
the CartoStore index, empty when the index has none), `name`, `dataset_id` and `basis`. `--index DIR|URL` reads the
index from another place. The sheet is a draft. Show it to the user, correct it, and write in `basis` where each
value came from. Any tab-separated file with a `sample` column and one column per field is a Sample sheet; a row
names a Sample by its key or its Dataset id; an empty cell, `TODO`, `TBD` and `?` mean "not given".

### Factors across Samples

```bash
python3 "$LITE/cartoagent_lite/samples.py" abundance --dataset <multi-sample dataset id> --model <model> \
    --sheet results/samples/sheet.tsv --group-by condition --order <control>,<disease> --out-dir results/samples
```

| Option | Default | Meaning |
|---|---|---|
| `--model` | required | a model fitted on all Samples together; the script stops for a model fitted on each Sample alone |
| `--sheet` | required | the Sample sheet |
| `--group-by` | `condition` | the column of the sheet that gives the groups; Samples with no value are left out, with a note |
| `--order` | as they appear | the groups in order, separated by commas: contrasts are A_vs_B with A earlier; Samples of other groups are left out |
| `--pair-by` | none | a column naming paired Samples (a donor): adds the fold change within each pair |
| `--replicates-by` | none | a column naming the unit the Samples are replicates of (a donor): adds the ICC of each factor by unit and a class per factor |
| `--covariate` | none | factors whose summed share is a covariate of the ICC (with `--replicates-by`) |
| `--descriptive` | off | fold changes and flags only, no test; needed when two groups have one Sample each |
| `--q-max`, `--min-log2fc` | 0.05, 1 | what a contrast needs to count for `pattern` |
| `--min-share`, `--min-fold` | 0.02, 2 | with `--descriptive`: what flags a factor |
| `--icc-min`, `--icc-p` | 0.5, 0.05 | what makes a factor consistent within units |
| `--section-fold`, `--covariate-r`, `--replicate-min-pct` | 5, 0.8, 0.1 | the other classes of `--replicates-by`; each value was chosen on one study |
| `--n-perm`, `--icc-perm`, `--seed` | 20000, 5000, 0 | shuffles of the rank-sum test, permutations of the ICC, the random seed |
| `--factors` | by q | the factors to draw, in this order |
| `--top` | 12 | without `--factors`: how many factors to draw (smallest q first, then the largest fold) |
| `--contrast` | first vs last group | the contrast that ranks the factors |
| `--stats` | off | print the contrast's log2 fold and q above each panel |
| `--pairs` | off | join the two Samples of each pair with a line |
| `--ncol`, `--log-y`, `--label-mode`, `--font-size`, `--dpi` | 4, off, `K:name`, 6.5, 300 | panels per row, a log axis, panel titles, text size, resolution |
| `--no-plot` | off | write the tables only |
| `--name`, `--out-dir` | the model, `results/samples` | the first part of the file names, the results folder |

Result files: `<name>.abundance.tsv` (`K name contrast group_a group_b n_a n_b mean_pct_a mean_pct_b median_pct_a
median_pct_b log2fc min_p_design p q test pattern`; **log2fc above 0 means higher in B**), `<name>.abundance.shares.tsv`
(one row per Sample and factor), with the options above `.pairs.tsv` and `.replicates.tsv`, the figure
`<name>.abundance.png` and `.pdf` (one dot per Sample; its caption is `<name>.abundance.caption.md`), and
`<name>.abundance.settings.txt`. The defaults are the installed command's values; the settings file states every
one used, the Samples used and left out, and the smallest p the design can give. For the same Samples, model and
Sample sheet the installed command writes the same numbers.

### The profile of every Sample

```bash
python3 "$LITE/cartoagent_lite/samples.py" profile --dataset <multi-sample dataset id> --model <model> \
    --out-dir results/samples
```

Result files: `<name>.profile.shares.tsv` (Sample by factor, in %), `<name>.profile.samples.tsv` (per Sample: its
molecules, its largest factors, the Sample most like it and their correlation), `.similarity.tsv`, `.markers.tsv`,
`.enriched.tsv`, `.sex.tsv`, a bar figure (`<name>.profile.png`, one bar per Sample, with its caption file) and
`<name>.profile.settings.txt`. The last line printed names the Sample least like any other.

| Option | Default | Meaning |
|---|---|---|
| `--source` | `post` | the gene profile of a Sample: its count table summed over factors (`post`), or the raw panel counts (`raw`) |
| `--markers` | a pan-tissue panel | marker genes of the markers table, separated by commas |
| `--top` | 20 | genes listed per Sample in the enriched table |
| `--min-per10k` | 2 | least counts per 10,000 of an enriched gene (chosen on one study) |
| `--male-y-cpm`, `--female-y-cpm` | 5, 0.5 | Y-gene counts per million for the sex call (chosen on one study) |
| `--y-relative` | none | a relative sex call for panels with a probe background; it has no default because it differs by platform |
| `--top-factors` | 12 | factors drawn before the rest becomes one grey segment |

### Genes within each factor, across Samples

```bash
python3 "$LITE/cartoagent_lite/sample_de.py" --dataset <multi-sample dataset id> --model <model> \
    --sheet results/samples/sheet.tsv --a <control> --b <disease> \
    --roi <sample 1>=<region 1>.geojson <sample 2>=<region 2>.geojson --box "<sample 3>=<x0>,<y0>,<x1>,<y1>" \
    --out-dir results/sample-de --work work
```

`--a` and `--b` are two values of the `--group-by` column (default `condition`). Every Sample compared needs one
region: `--roi SAMPLE=FILE` (all ROIs of the file together) or `--box SAMPLE=xmin,ymin,xmax,ymax`. Samples of the
two groups with no region are left out, with a note. The script runs `punkst multi-conditional-de-pixel`; whole
Samples are not read. Thresholds and figure options are those of `region_de.py` above (`--grid-size`,
`--min-count`, `--min-gene-total`, `--min-prob`, `--max-pval`, `--min-units`, `--factors`, `--max-factors`, `--fdr`,
`--keep-low-n`, `--label-top`, `--genes`), with `--threads`, `--punkst`, `--work` and `--name` as there.

Result files: `<name>.sample-de.tsv` (the columns of `region_de.py`; **beta > 0 means higher in B**; the units of a
group's Samples are added up for `low_n`), `<name>.sample-de.abundance.tsv`, `<name>.sample-de.contrast.tsv` (the
design given to punkst: one row per Sample), the volcano figure with its caption file, and
`<name>.sample-de.settings.txt`, which lists each Sample's region and its number of grid units. The observations of
this test are grid units, not Samples: the settings file and the caption say so, and so must the report.

## Not done by the scripts yet

The composition of a whole Sample (label groups: `--groups`, and marker shares of gene sets: `marker_shares.py`, are
on the commands page of the skill `compare-annotations`); one region against the whole
Sample; the genes that differ between two regions with no model; the test across Samples over spatial blocks, or
from composition tables of regions; the genes that differ between whole Samples or within one cell type; the dot
plot of the genes that differ. They are done by
the installed command only. Say so in one sentence when asked, and compute no p-value with code of your own.
