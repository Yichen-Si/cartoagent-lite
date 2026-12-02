# Characterize programs: the cartoagent-lite scripts

No install is needed: the scripts run with `python3`. They need the Python packages numpy and pandas, and
matplotlib for the figures (when one is missing they stop and say so; install them with `python3 -m pip install
numpy pandas matplotlib`). `programs.py` and `hosts.py` read only small tables and the hexagon file the Dataset
publishes. `coloc.py`, the maps, the composition and the crosstab read the molecules inside regions with the
program punkst. The scripts write plain files into one results folder and keep no record of how a result was made.

What the scripts do not do yet is listed under *Not done by the scripts yet*.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/programs.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/programs.py" || echo "LITE is not the cartoagent-lite folder"
```

Every script lists its options with `--help`. `--catalog-dir DIR` reads the Dataset's files from a local copy of
its folder instead of the network.

## punkst

The scripts that read molecules look for punkst in this order: `--punkst PATH`; the variable `CARTOAGENT_PUNKST`;
an earlier download in the working folder (`<work>/punkst/bin/punkst`); `punkst` on `PATH`; when there is none, they
download the punkst release build for this machine into `<work>/punkst/` and use it only when it matches the
release's checksums. When no working punkst can be had (the release has no build for this machine, the download
fails, or the punkst found is older than v0.1.5), the scripts that only count the molecules of regions (`coloc.py`,
`composition.py`, `crosstab.py`) read them with Python instead: slower, the same numbers, and one line of the log
says so and why. `maps.py` and `dotplot.py --rois` need punkst itself and stop with one sentence. The skill
`spatial-maps` (its `reference/lite.md`, section *punkst*) has the details.

## 1 · Every label, and the marker genes of some

```bash
python3 "$LITE/cartoagent_lite/programs.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --out-dir results/programs
python3 "$LITE/cartoagent_lite/programs.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --labels <K>,<K> --top 15 --out-dir results/programs
```

It reads the model's published marker table, its gene-by-label count table and its names, and prints one line per
label: number, name, share, first genes.

| Option | Default | Meaning |
|---|---|---|
| `--dataset` | | the Catalog address of one Sample, or a CartoStore id |
| `--model` | | the model (a factor model, or a cell model that publishes a marker table) |
| `--labels K,K` | all | the labels of the marker table and of the printed lines |
| `--top N` | 15 | marker genes per label |
| `--rank-by` | `log10p` | `log10p`: by p-value; `fc`: by fold change, which helps rare labels |
| `--min-fc`, `--max-pval` | 1.5, 0.001 | a marker row needs at least this fold change and at most this p-value (the installed command's defaults) |
| `--out-dir DIR` | `results/programs` | the results folder |
| `--name NAME` | the model | first part of the file names |

| File | What |
|---|---|
| `<name>.labels.tsv` | one row per label: `K name share n_markers top_genes`. `share` = the label's share of all counts of the count table; `n_markers` = its marker rows that pass the cutoffs; `top_genes` = its first `--top` genes, each with its fold change |
| `<name>.markers.tsv` | one row per label and marker gene: `layer K name rank gene fold_change log10p chi2 count gene_total frac_in_K share_of_gene`. `count` and `frac_in_K` are empty (the published table has no counts per label). `share_of_gene` = the label's share of the gene's counts in the count table |
| `<name>.programs.settings.txt` | the values used, the tables read, and whether the names are drafts |

The first eleven columns of the marker table are those the installed command writes for a published table, with
the same rows and numbers.

Is a gene on the panel (skill `find-datasets`):

```bash
python3 "$LITE/cartoagent_lite/datasets.py" show s3://<bucket>/<path>/catalog.yaml --genes <GENE>,<GENE>
```

One label against all others as a dot plot (skill `marker-dotplot`, whose `reference/lite.md` has the options).
Give the label's genes yourself, from `<name>.markers.tsv`: without `--genes` the plot picks genes for every label
of the model.

```bash
python3 "$LITE/cartoagent_lite/dotplot.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --rows <K>,others --genes '<GENE>,<GENE>,<GENE>' --out-dir results/marker-dotplot
python3 "$LITE/cartoagent_lite/dotplot.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --rows <K>,others --genes '<GENE>,<GENE>,<GENE>' --rois <regions>.geojson \
    --out-dir results/marker-dotplot --work work
```

The second runs punkst's marker test on the molecules inside the regions.

## 2 · Where, and in which cells

A map of the label alone in a box or a region (skill `spatial-maps`):

```bash
python3 "$LITE/cartoagent_lite/maps.py" factors --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --roi <regions>.geojson --factors <K> --others '#404040' --name <name> --out-dir results/maps --work work
```

Its share of regions (skill `compare-conditions`) and the cell clusters that carry it (skill
`compare-annotations`):

```bash
python3 "$LITE/cartoagent_lite/composition.py" --dataset s3://<bucket>/<path>/catalog.yaml --models <model> \
    --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" --out-dir results/composition --work work
python3 "$LITE/cartoagent_lite/crosstab.py" --dataset s3://<bucket>/<path>/catalog.yaml \
    --a <cell model>-cell --b <model> --value frac_of_b --rois <regions>.geojson \
    --out-dir results/crosstab --work work
```

With two pixel models as `--a` and `--b`, the crosstab shows how one model splits the label of the other. The
label's share of the whole Sample is the column `share` of `<name>.labels.tsv` above.

## 3 · Hosts, and the labels that carry a gene

```bash
python3 "$LITE/cartoagent_lite/hosts.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --labels <K>,<K> --group <name>=<K>,<K> --genes <GENE>,<GENE> --out-dir results/hosts
```

No punkst. `--labels` reads the model's hexagon file (the whole Sample: a few seconds to a minute); `--genes` reads
the published count table. Give one of them or both.

| Option | Default | Meaning |
|---|---|---|
| `--labels K,K` | | the factors whose hosts to report |
| `--genes G1,G2` | | the genes whose host factors to report; a gene that is not in the table is named and left out |
| `--group NAME=K,K` | | a compartment: the hexagons whose lead factor is one of these (repeatable; the first group that lists a lead wins; every other hexagon is `other`) |
| `--high` | 0.3 | a hexagon counts in `n_hex_high` from this probability (the value of earlier reports; the installed command's default) |
| `--box xmin,ymin,xmax,ymax` | the whole Sample | only the hexagons whose centre is in this box (µm) |
| `--top N` | 5 | hosts printed per factor or gene; the tables hold all |
| `--out-dir DIR`, `--name NAME` | `results/hosts`, the model | the results folder and the first part of the file names |

| File | What |
|---|---|
| `<name>.hosts.tsv` | per factor and lead: `factor name roi n_hex share lead lead_name fraction hex_fraction enrichment lead_hexes rank` |
| `<name>.hosts.groups.tsv` | with `--group`, per factor and compartment: `compartment leads n_hex mean_posterior enrichment_vs_other n_hex_high signal_share` |
| `<name>.gene_hosts.tsv` | per gene and factor with counts: `gene per10k gene_count factor name count fraction rank` |
| `<name>.hosts.settings.txt` | the files read and the values used |

The numbers are those of the installed command for the same model. The count table of `--genes` is the published
pixel count table when the Dataset has one (overlapping pixels count a molecule more than once there: read the
shares, not the counts), else the model's own table; the settings file says which.

## 4 · Neighbours

```bash
python3 "$LITE/cartoagent_lite/coloc.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --rois <regions>.geojson --focus <K> --out-dir results/coloc --work work
```

It reads the molecules of each region with punkst once, then counts twice, with soft and with hard labels. Every
ROI of every file given to `--rois` is one region; `--box NAME=x0,y0,x1,y1` adds a box. A region wants to be several
windows wide: with the default window of 250 µm, at least about 750 µm across for a reliable interval. A layer of
cell clusters (`<cell model>-cell`) works like a pixel model, with one label per molecule.

| Option | Default | Meaning |
|---|---|---|
| `--model LAYER` | | a model decoded per pixel, or `<cell model>-cell` |
| `--rois FILE ..`, `--box NAME=x0,y0,x1,y1` | | the regions |
| `--labels` | `all` | the labels kept apart. Keep `all`: a shorter list merges the others into one label `other`, which changes the null |
| `--focus K` | | also write the calls for this label |
| `--radii R,R` | `7,15,30` | disk radii in µm; the rings between them are counted too |
| `--radius UM` | 15 | the disk of the figure and of the calls |
| `--ring A-B` | the ring that starts at `--radius` | the ring of the ring calls |
| `--band BAND` | the disk of `--radius` | the band of the figure, for example `ring:15-30` |
| `--self` | | add one row per label next to itself to the pairs tables (the contacts tables always hold them) |
| `--window-um`, `--pixel-um` | 250, 2 | window and pixel side in µm |
| `--boot`, `--seed` | 1000, 1 | resamples of the windows for the interval, and their seed |
| `--min-o`, `--min-e`, `--min-windows` | 20, 10, 3 | a row is `supported` with at least this many pairs seen, pairs expected and windows |
| `--min-points`, `--min-window-tokens`, `--min-window-area`, `--min-ci-windows` | 10, 20, 0.1, 8 | a window counts for a pair when both labels have this many pixels in it; a window is used with this many tokens and this share of its area inside the region; an interval is called reliable from this many windows |
| `--report-min-share` | 0 | leave labels below this share of a region out of the tables (they stay in the null) |
| `--call-min-windows`, `--min-log2-fold`, `--call-min-share`, `--replication-share`, `--min-testable` | 8, 0.5, 0.002, 2/3, 3 | the call rules: windows and share of the region a pair needs to be testable, the fold a clear call needs, and the share and number of testable regions for "replicated" |
| `--min-share` | 0.01 | a label below this share of the regions is not drawn (the tables keep it) |
| `--label-mode` | `K:name` | labels of the figure: `K:name`, `name` or `K` |
| `--no-plot`, `--font-size`, `--dpi` | | no figure; font size in pt (6.5); PNG resolution (300) |
| `--allow-partial-labels` | | as for `crosstab.py` (skill `compare-annotations`) |
| `--out-dir DIR`, `--work DIR`, `--name NAME`, `--punkst PATH` | `results/coloc`, `work`, the layer | folders, first part of the file names, the punkst program |

The gates and the call rules are the installed command's defaults, chosen in the earlier analyses they come from.

| File | What |
|---|---|
| `<name>.soft.pairs.tsv`, `<name>.hard.pairs.tsv` | one row per region, pair of labels and disk or ring: `roi a b name_a name_b radius band r_in r_out obs exp fold log2fold ci_lo ci_hi n_windows windows_used supported ci_reliable share_a share_b mode expect layer` |
| `<name>.soft.contacts.tsv`, `<name>.hard.contacts.tsv` | the directed table, a label with itself included: also `row_total`, `row_share` (the share of label a's neighbours that are label b) and `null` |
| `<name>.neighbours.png`, `.pdf` | the plain figure of the soft table for one band, all regions together, with no caption text in it |
| `<name>.neighbours.caption.md` | the caption: the band, the nulls, the labels not drawn, the cells that rest on few pairs, whether the names are drafts |
| `<name>.calls.tsv`, `<name>.replication.tsv` | with `--focus`: per partner and region the fold, the interval, the hard-label fold, the ring, `status` and `call`; per partner the regions with a clear call out of the testable ones, disk and ring |
| `<name>.coloc.settings.txt` | every value used, the regions with their windows, the regions left out |

`radius` is `15` for a disk and `ring:15-30` for a ring. `fold` = `obs` / `exp`. For the same regions, layer and
options the installed command writes the same rows and numbers; its tables also carry the columns `sample` and
`dataset`.

A region with no molecule, with fewer than four labels or with no usable window is left out with a note. The shell
figure is the same command with `--band ring:15-30` and another `--name`.

## Not done by the scripts yet

- The map, the composition or the crosstab of a whole Sample (the scripts read regions).
- A label against its most similar labels, and stand-in markers for a gene the panel lacks, from a
  whole-transcriptome reference.
- The grid figure of the calls, and the other forms of the neighbours figure (two bands side by side, the median
  over regions, marks for cells with few pairs, the heatmap).
- Hosts inside ROI outlines (a box works), and for every Sample of a Multi-sample dataset in one run.
- The vetting row of a factor, the projection onto a reference of cell types, the scope over Samples.
- Approving names and the Names table. The scripts never store a name: report the draft name with its evidence.

Say so in one sentence when the user asks for one of these, and do not replace it with code of your own.
