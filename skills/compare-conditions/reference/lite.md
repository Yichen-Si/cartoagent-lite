# Compare conditions: the cartoagent-lite script

No install is needed: one script run with `python3`. It needs the Python packages numpy, pandas and matplotlib
(when one is missing it stops and says so; install them with `python3 -m pip install numpy pandas matplotlib`) and
the program punkst, which reads the molecules inside the regions. It writes plain files into one results folder and
keeps no record of how a result was made.

Today the script does one thing: the composition of regions by the factors of pixel models. What it does not do yet
is listed under *Not done by the script yet*.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/composition.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/composition.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/composition.py" --help` lists every option.

## punkst

The script looks for punkst in this order: `--punkst PATH`; the variable `CARTOAGENT_PUNKST`; an earlier download
in the working folder (`<work>/punkst/bin/punkst`); `punkst` on `PATH`; when there is none, it downloads the punkst
release build for this machine into `<work>/punkst/` and uses it only when it matches the release's checksums;
when the release has no build for this machine, it stops with one sentence. The skill `spatial-maps` (its
`reference/lite.md`, section *punkst*) has the details.

## Composition of regions

```bash
python3 "$LITE/cartoagent_lite/composition.py" --dataset s3://<bucket>/<path>/catalog.yaml --models <model> \
    --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" \
    --out-dir results/composition --work work
```

Every ROI of every file given to `--rois` is one region, named by its title. `--box` adds a box in µm as one more
region, for example a control region of the same size; repeat it for more boxes. Two regions with one name are
refused. `--models <model A>,<model B>` reads several models from the same molecules; each gets its own block of
bars. Only models decoded per pixel can be read (the Dataset's molecule file carries their labels); the script
says so in one sentence for another model.

The script reads `catalog.yaml` and the model's names and colours over https and prints one `read <link>` line per
file, then runs punkst once per region. A region read before is not read again (the working folder keeps its
molecule table).

| Option | Default | Meaning |
|---|---|---|
| `--dataset` | | the Catalog address of one Sample, or a CartoStore id |
| `--models` | | one or several pixel models, separated by commas |
| `--rois FILE ..` | | ROI files (CartoScope GeoJSON, µm) |
| `--box NAME=x0,y0,x1,y1` | | a box in µm as a region; repeatable; without `NAME=` it is called `box` |
| `--hard` | weighted | count each molecule once, for its most probable factor. The default shares each molecule among its up to three most probable factors by their probabilities, as the installed command does |
| `--bars` | `stacked` | `stacked`: one bar per region; `grouped`: one group of bars per factor |
| `--top` | 10 | factors drawn per model; the rest is one grey segment (0 = all) |
| `--min-fraction` | 0.01 | a factor below this share in every region is not drawn on its own |
| `--label-mode` | `K:name` | factor labels in the key: `K:name`, `name` or `K` |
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
script stops: punkst lost the labels of some tiles when it exported them. Try a region elsewhere, or pass
`--allow-partial-labels` and say in the report that the labels are partial.

## Not done by the script yet

Composition by cell clusters, by gene sets or by label groups, and the composition of a whole Sample; the genes
that differ between two regions within each factor and the volcano plot; the quick screen of region A against
region B; the abundance of factors across Samples; the genes that differ between Samples. They are done by the
installed command only. Say so in one sentence when asked, and compute no p-value with code of your own.
