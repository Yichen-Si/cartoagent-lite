# Find and open Datasets: the cartoagent-lite script

No install is needed: one script, run with `python3`, that needs nothing but Python (3.9 or newer). It reads the
CartoStore index and the Dataset's Catalog over https, prints what it found, and writes no file.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/datasets.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/datasets.py" || echo "LITE is not the cartoagent-lite folder"
```

Each command takes `--help`, and `--json` prints the result as one JSON object in place of the table.

## What it reads, and the host to allow

Every read is an anonymous https GET to `cartostore.s3.amazonaws.com` (or to the bucket of the address you give):

- the index: `https://cartostore.s3.amazonaws.com/metadb/datasets.parquet` and `collections.parquet` (about
  125 KB together), once per command. The script reads these two Parquet files itself; no pyarrow is needed;
- for `show`: the Dataset's `catalog.yaml` (or `multi-catalog.yaml`); with `--genes` its table of gene counts; and
  the small colour table of a model whose K the Catalog does not say.

Nothing is kept between runs. When the session's network settings do not allow the host, the script stops with one
sentence that names it: add `cartostore.s3.amazonaws.com` to the hosts the session may reach, or give the Dataset
by its `s3://` address (an address needs no index). The proxy in `HTTPS_PROXY` and the certificates in
`SSL_CERT_FILE` are used as they are.

`--index DIR|URL` reads the index from another folder or link that holds the two files (a copy on disk, or
another store); the variable `CARTOAGENT_LITE_INDEX` does the same for every command.

## 1 · Search

```bash
python3 "$LITE/cartoagent_lite/datasets.py" search <words> --tissue <tissue> --platform <platform> \
    --organism <organism> --disease <disease>
python3 "$LITE/cartoagent_lite/datasets.py" search --collection <collection id or "display name"> --limit 0
python3 "$LITE/cartoagent_lite/datasets.py" search --multisample
python3 "$LITE/cartoagent_lite/datasets.py" collections
python3 "$LITE/cartoagent_lite/datasets.py" collections --no-multisample
```

- Every part is optional. `search` prints one row per Dataset (id, platform, tissue, disease, organism, parent)
  and the number found; it shows 20 rows unless `--limit` says otherwise (`--limit 0`: all).
- `search --multisample` keeps only Samples of Multi-sample datasets, `--no-multisample` only the others.
- `collections` lists the Collections and the Multi-sample datasets (`kind`); `--multisample` keeps only the
  Multi-sample datasets, `--no-multisample` only the Collections.
- A gallery link from CartoScope can stand in for the words or for `--collection`: put it in quotes.
- A Collection name that fits several rows stops with the ids to choose from. A line starting with `note:` says
  that a near-duplicate name was not used.

## 2 and 3 · Describe one Dataset

```bash
python3 "$LITE/cartoagent_lite/datasets.py" show <dataset id>
python3 "$LITE/cartoagent_lite/datasets.py" show s3://<bucket>/<path>/catalog.yaml --genes <GENE1>,<GENE2>
python3 "$LITE/cartoagent_lite/datasets.py" show "https://<site>/dataset?uri=<...>"
```

`show` takes a CartoStore id, an `s3://` address (or its `https://<bucket>.s3.amazonaws.com/...` form), a CartoScope
dataset link in quotes, or a name of `$LITE/data/catalogs.json`. It prints:

- the row of the index (name, platform, tissue, disease, organism, genes and molecules, the Multi-sample dataset
  it is a Sample of) and the line `catalog`, the Catalog address. Given an address, it prints no index row and
  reads no index;
- for one Dataset, a row per model: `model`, `family`, `K`, `layers` and `hexagons`. K comes from the Catalog,
  else from an id of the form `t<w>-f<K>`, else from the number of rows of the model's colour table; `?` when none
  of these says. `layers` lists `<model>` when the model was decoded per pixel and `<model>-cell` when the Catalog
  names its file of cells or boundaries; `-` means the Catalog names nothing to read the model per molecule from.
  `hexagons` names the model's hexagon file with its Catalog key: `hex: <file>`, or `hex_coarse: <file>` in an
  older Catalog that lists no `hex`. A file listed only as `hex_fine` has hexagons that overlap and is not used;
  the row says so;
- for a Multi-sample dataset, its Samples (the key and the dataset id of each) and the models fitted on all
  Samples together. Then it stops: run `show` again with the dataset id of the Sample the user picked;
- for a Collection, its members;
- with `--genes`, one line per gene: on the panel with its number of molecules, or NOT on the panel with close
  spellings.

`--catalog-dir DIR` reads the Dataset's files from a copy of its folder on disk instead of the network.

`show` does not print factor names or top genes. The factors list of skill `define-regions` does, for one model.

## Giving a Dataset to the other scripts

Hand the next step the Catalog address that `show` printed. These scripts also take a CartoStore id, a dataset
link or a name of `data/catalogs.json` where they take an address, look it up in the index, and print one line
`dataset <what you gave> = <address>` before they start:

- `regions.py detect --dataset`
- `dotplot.py --dataset`
- `bookmark_file.py`: the `dataset:` line of a settings file, and `check --catalog`

The id of a Multi-sample dataset or of a Collection stops them with the ids to choose from. The other scripts
(`roi_annotate.py`, `conditional.py`, `domains.py`) take a name of `data/catalogs.json`, which also holds the zoom and
the decode ids they need; the variable `CARTOAGENT_LITE_CATALOGS` names a file of your own.

## Not here

Opening a folder of results on this machine, the checks of a public copy, an Alias for a Dataset in a kept
analysis, and choosing K from fit statistics need the installed `cartoagent` command.
