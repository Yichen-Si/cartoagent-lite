# Marker dot plot: the cartoagent-lite script

No install is needed: the dot plot is one script run with `python3`. It needs the Python packages numpy, pandas
and matplotlib; when one is missing it stops and says so, and they are installed with
`python3 -m pip install numpy pandas matplotlib`. It writes plain files into one results folder and keeps no record
of how a result was made.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/dotplot.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/dotplot.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/dotplot.py" --help` lists every option.

## Draw, from a deployed Dataset

```bash
python3 "$LITE/cartoagent_lite/dotplot.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --out-dir results/marker-dotplot
```

It reads the Dataset's `catalog.yaml` and four small tables of the model, anonymously over https: the
gene-by-label count table, the marker table, the colours and, when there are any, the names. It prints one
`read <link>` line per file. It never reads a map file.

| Option | Default | Meaning |
|---|---|---|
| `--dataset ADDRESS` | | the Catalog address: `s3://<bucket>/<path>[/catalog.yaml]` or its `https://<bucket>.s3.amazonaws.com/...` form |
| `--model ID` | the only model, else it stops and lists them | the model (layer) id as the Catalog writes it |
| `--table model\|post` | `model`, else `post` | which published count table to use (see `dots.md`) |
| `--names TSV`, `--colors TSV` | the Dataset's | names or colours of the labels; `--names none` shows numbers only |
| `--top N` | 2 | marker genes per label, picked from the marker table |
| `--genes`, `--genes-tsv` | | the genes to show, instead of `--top` (next section) |
| `--rows` | every label | the labels to show (next section) |
| `--label-mode` | `members:name` | row text: `members:name` (the label's number, a space, its name), `K:name` (number:name), `name`, `K` |
| `--title TEXT` | none | a small title at the top left |
| `--cell-mm`, `--font-size`, `--vlim`, `--dpi` | 2.9, 6.5, 6, 300 | mm per row and column, font size in pt, colour limit, PNG resolution |
| `--out-dir DIR` | `results/marker-dotplot` | the results folder |
| `--name NAME` | the model id | first part of the file names |

`--catalog-dir DIR` reads the Dataset's files from a local copy of its folder instead of the network.

## Choose genes and labels

- `--top N`: for each label, in the order of the labels, the N genes with the smallest p-value in the published
  marker table that an earlier label had not taken. The number above each group of genes is the label they were
  picked for. A label with fewer genes left gets a note.
- `--genes '<Heading>:<GENE>,<GENE>;<Heading>:<GENE>'`: your own genes, in order, grouped under headings (a part
  without `<Heading>:` has no heading). Write `\n` inside a heading for a line break.
- `--genes-tsv FILE`: the same from a table with the columns `gene` and `theme`.
- `--rows <K>,<K>,others`: only these labels, in this order; `others` adds one row that holds every other label.

## Draw, inside ROIs

```bash
python3 "$LITE/cartoagent_lite/dotplot.py" --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --rois results/<what>/<name>.rois.geojson --out-dir results/<what> --work work
```

It reads the same small tables, then the molecules inside the ROIs with punkst (one export of the regions' union,
each molecule once), counts each molecule once for its top label, runs the punkst marker test (de-chisq, one
against the rest) on that count table for the colours, and draws one block: every ROI pooled. It finds punkst as
the skill `define-regions` says (`--punkst PATH`, `CARTOAGENT_PUNKST`, an earlier download in `--work`, `PATH`,
else the checked release build for this machine is downloaded) and stops with one sentence when there is none.

| Option | Default | Meaning |
|---|---|---|
| `--rois FILE [FILE ...]` | | ROI files (CartoScope GeoJSON, µm): one file of several ROIs, or one file per ROI |
| `--each` | one pooled block | one block per ROI instead (each ROI is read on its own) |
| `--min-share S` | 0.02 | without `--rows`: the labels that hold at least this share of the regions' molecules, largest first, and one row for all the others |
| `--work DIR` | `work` | punkst's region exports and marker tests (keep it out of the results) |
| `--punkst PATH` | see above | the punkst program |

- Rows: `--rows` as for the whole Sample, or the `--min-share` rule; the value used is printed and is in the caption.
- Genes: `--genes` as above, or `--top N` genes per shown label from the Dataset's published marker table (the genes
  the whole-Sample plot would show), taken in the order of the rows so the dots run down the diagonal.
- Dot size: the share of the gene's molecules inside the regions that the label holds. Colour: log2 enrichment
  against the other labels inside the regions; the legend says "inside the regions".
- `--name` defaults to `<model>.<first part of the ROI file name>`. The counts are written as `<name>.counts.tsv`
  (with `--each` also `<name>.<roi>.counts.tsv` per ROI). A region with few molecules gives empty cells; a gene
  missing from a block gets a note.

## From tables on disk

```bash
python3 "$LITE/cartoagent_lite/dotplot.py" --counts <counts.tsv> --markers <markers.tsv> \
    --names <names.tsv> --colors <colours.tsv> --model <model> --out-dir results/marker-dotplot
```

`--counts`: a gene-by-label count table (first column the gene, one column per label, named 0, 1, 2, ...).
`--markers`: a marker table in the published layout (`gene factor Chi2 pval FoldChange gene_total log10pval`) or
`K gene fold_change` with an optional `log10p`. Without a marker table, give the genes. `--model` here only names
the layer.

## Redraw

```bash
python3 "$LITE/cartoagent_lite/dotplot.py" --tidy results/marker-dotplot/<model>.dotplot.tsv \
    --cell-mm 3.2 --font-size 7 --out-dir results/marker-dotplot/redraw
```

Nothing is computed again: the figure is drawn from the table. `--genes` or `--genes-tsv` picks and orders genes
of the table; `--title`, `--cell-mm`, `--font-size`, `--vlim` and `--dpi` change the look. Give another
`--out-dir` (or `--name`) to keep the first figure.

## Files written

All in `--out-dir`:

| File | What |
|---|---|
| `<name>.dotplot.png`, `<name>.dotplot.pdf` | the figure |
| `<name>.dotplot.tsv` | the table behind the plot: one row per label and gene, every number (`dots.md`); `--tidy` redraws it |
| `<name>.dotplot.genes.tsv` | how the genes were chosen: `gene theme label rank fold_change log10p` (genes given: `gene theme`) |
| `<name>.dotplot.caption.md` | the caption, plain text |
| `<name>.counts.tsv` | inside ROIs only: the gene-by-label molecule counts of the regions (`<name>.<roi>.counts.tsv` with `--each`) |

A redraw writes only the PNG and the PDF.

## When it stops

Exit 2 and one sentence after `error: `:

- **"The Dataset could not be read: ... did not answer (...)."** A file of the Dataset did not come. Check the
  address. If it is right, the session has no network access to the bucket's host (the sentence names it): tell
  the user which setting of their tool allows it. Do not copy the tables from elsewhere.
- **"The Catalog has no factor layer ...; it has: ..."** or **"Give the model with --model; this Dataset has:
  ..."**: pick the model from the list, or ask the user.
- **"This Catalog holds several Samples; ..."**: give the address of one Sample's `catalog.yaml`.
- **"Model ... publishes no gene-by-label count table ..."**: this model cannot be drawn from published tables.
- **"Model ... publishes no marker table, so give the genes ..."**: pass `--genes` or `--genes-tsv`.
- **"The count table of ... has no label columns named 0, 1, 2, ..."**: the table is not a gene-by-label table.
- **"The dot plot needs the Python packages ..."**: install them with the line it gives.
- **"Reading the molecules of a Dataset needs punkst, and none was found; ..."** (inside ROIs): the sentence says
  why and what to do; tell the user.
- **"No label holds ... of the molecules inside the regions; ..."**: lower `--min-share` or give `--rows`.
- Any other sentence names the option to change (`--genes`, `--rows`, `--label-mode`).

Genes given that the count table lacks are left out with a note, and the caption names them.

## Limits

One model per figure; one Sample per Catalog. For the whole Sample the counts are the published tables, not
molecules read from the map; inside ROIs they are the molecules punkst reads, and the genes are picked from the
whole-Sample marker table.
