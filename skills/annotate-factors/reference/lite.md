# Annotate factors: the cartoagent-lite scripts

No install is needed: the script runs with `python3`. It needs the Python packages numpy and pandas (when one is
missing it stops and says so; install them with `python3 -m pip install numpy pandas`). It needs no punkst and reads
no molecules: only the small tables the Dataset publishes for the model. It writes plain files into one results
folder and keeps no record of how a result was made.

- `annotate_labels.py evidence`: the evidence of every label, the prompt(s) and a settings file.
- `annotate_labels.py apply`: the checks of the answer, the tables and the names table with draft rows.
- `annotate_labels.py candidates`: the prompt for a list of candidate labels, and taking in its answer.

What the script does not do yet is listed under *Not done by the script yet*.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/annotate_labels.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/annotate_labels.py" || echo "LITE is not the cartoagent-lite folder"
```

Each part lists its options with `--help`. `<address>` is the address of the Dataset's `catalog.yaml`
(`s3://bucket/path/catalog.yaml`) or a CartoStore id. `--catalog-dir DIR` reads the Dataset's small files from a
local copy of its folder instead of the network. The Catalog of a whole Multi-sample dataset stops the script: give the
address of one Sample's `catalog.yaml`. When the model was fitted on all Samples together, the two tables are the
fit's, so the names hold for every Sample; the settings file says `joint fit: yes`.

## 1 · Prepare

The models of a Dataset, with their kind:

```bash
python3 "$LITE/cartoagent_lite/datasets.py" show <address>
```

It prints no names of labels. Ask the user for the organism and the tissue.

Candidate labels (optional). The first command writes `<file>.prompt.md` and `<file>.schema.json` beside the file
named with `--out`. Answer the prompt into the file it names, then run the command at the end of the prompt (the
second one here):

```bash
python3 "$LITE/cartoagent_lite/annotate_labels.py" candidates --organism human --tissue "<tissue (condition)>" \
   --mode either --out results/annotate/candidates.json
python3 "$LITE/cartoagent_lite/annotate_labels.py" candidates --organism human --tissue "<tissue (condition)>" \
   --mode either --ingest results/annotate/candidates.raw.json --out results/annotate/candidates.json
```

Use the same `--mode` as for the evidence.

## 2 · Evidence

```bash
python3 "$LITE/cartoagent_lite/annotate_labels.py" evidence --dataset <address> --model <model> \
   --organism human --tissue "<tissue (condition)>" --out-dir results/annotate --work-dir work/annotate
```

| Option | What it does |
|---|---|
| `--model` | a model of the Dataset: a factor model, a cell-cluster model, a square-bin model, or an external model that publishes its tables |
| `--organism`, `--tissue` | go into the prompt. Ask the user; never guess |
| `--mode` | `cell_type`, `program` or `either`. Default: `cell_type` for cell and square-bin clusters, else `either` |
| `--candidates FILE ..` | candidate files (from `candidates --ingest`); `--closed`: labels only from them, or Unresolved |
| `--batch-size N` | labels per prompt. Default 0: one prompt. About 40 for a large model |
| `--top-n` | marker genes taken from each of the two rankings (default 10, cartloader's) |
| `--primary-rank`, `--secondary-rank` | the two ranking columns of the marker table (default `Chi2`, `FoldChange`) |
| `--min-markers` | a label with fewer marker genes is not sent (default 5, cartloader's) |
| `--no-specificity` | leave the per-gene specificity out of the prompt |
| `--out-dir`, `--name` | the results folder (default `results/annotate`) and the first part of the file names (default: the model) |
| `--work-dir` | where the copies of the Dataset's tables go (default `work/annotate`) |

It writes, with `<out>` = `<out-dir>/<name>`: `<out>.evidence.json`, `<out>.evidence.tsv`, `<out>.prompt.md` (or
`<out>.batchNN.prompt.md`), `<out>.schema.json`, `<out>.names.json` (the names in use: do not open it before the
answer is written) and `<out>.evidence.settings.txt`.

The gene-by-label table is the Catalog's `model` table for a factor model and its `post` table (the cluster
pseudobulk) for cell and square-bin clusters. The marker table is the Catalog's `de` table; when the Dataset
publishes none, the markers are computed from the counts with cartloader's rule (fold change at least 1.5, p at most
0.001), and the settings file says so. These cutoffs are cartloader's and are not options.

## 3 · Annotate

Read `<out>.prompt.md` and write `<out>.annotations.json` (per batch: `<out>.batchNN.annotations.json`). The last
lines of the prompt give the file to write and the command to run next.

## 4 · Check the answer

```bash
python3 "$LITE/cartoagent_lite/annotate_labels.py" apply results/annotate/<name>.annotations.json
```

With batches, list every batch file in one command.

| Option | What it does |
|---|---|
| `--names-out FILE` | the names table to write or update (default `<out>.names.tsv`) |
| `--annotator NAME` | who wrote the answer, for the settings file (for example "Codex agent") |
| `--allow-errors` | write the review tables although the answer has errors. The names table is never written from an answer with errors |

It writes `<out>.validation.tsv`, `<out>.annotations.tsv`, `<out>.alias.tsv`, `<out>.review.tsv`, `<out>.diff.tsv`,
the names table and `<out>.apply.settings.txt`. With errors it exits 2 after writing the validation table; the one
sentence on stderr names the first error.

The names table is a plain tab-separated file: `K name status evidence_top_genes evidence_source note`. Running
`apply` again replaces the draft rows and keeps every row whose status is `approved` or `rejected`.

## 5 · Approval

When the user approves a name in their own words, change `draft` to `approved` in that row of the names table with
your file-editing tool, and write who approved it and when into its `note`. For a rejected name write `rejected`.
Change only the rows the user named.

The names table can be given to the scripts that take a names file (for example the dot plot of skill
`marker-dotplot`). They show every row, drafts too: when a row is still a draft, say "draft names" in the caption
file of the figure.

## The same results as the installed command

For the same Dataset, model, organism, tissue and options, the prompt holds the same text as the installed
command's prompt up to its last block (the installed command adds its own evidence and rules there), and the
evidence table, the annotations, alias, review and diff tables hold the same rows and numbers. The names table has
the installed command's columns, so the installed command can read it.

## Not done by the script yet

These need the installed command; say so in one sentence and do not replace them with code of your own:

- a Multi-sample dataset as a whole: where each label is found across the Samples, and its markers per Sample;
- spatial evidence in the prompt: shares inside regions, the cells that carry a label, its neighbours;
- vetting checks and a single-cell reference;
- a model that publishes no gene-by-label table;
- the adversarial check by a second pass;
- the review page, the report page and probes;
- the history of naming passes, Records, rounds and a release of the names; an unattended run through an API.

For one label, the scripts of skill `characterize-programs` give the spatial side: maps, markers inside regions,
hosts and neighbours.
