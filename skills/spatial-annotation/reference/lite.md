# Spatial annotation: the cartoagent-lite scripts

No install is needed: the scripts run with `python3` (numpy, pandas and scipy). They work on local files: the
hexagon file of the slide, its model fits and a finished region run. **They need a server and local data.** The one
exception is the short route for a deployed Dataset (*From a deployed Dataset, no fit*, below), which reads the
Dataset over https and runs anywhere. Every step after the build of the annotation view is Python alone; only
sub-factorize runs punkst again.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/catalog.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/catalog.py" || echo "LITE is not the cartoagent-lite folder"
python3 "$LITE/cartoagent_lite/catalog.py" --help
```

`runbooks/` and `docs/` below are folders of `$LITE`. The runbook writes each command as `python -m
cartoagent_lite.<module>`, which works from inside `$LITE`; `python3 "$LITE/cartoagent_lite/<module>.py"` is the
same command from anywhere. Each script lists its options with `--help`.

**Every command with its options, its outputs and every known failure is in `runbooks/annotation_loop.md`.** Read
it before the first round on a new slide. The schematic is `docs/annotation_loop.svg`. The formats of the marker
catalog, the anatomy file, the packets and the proposals are in `docs/catalog_format.md`. This page says which
script does which step of `SKILL.md`.

## Words

`SKILL.md` is shared with the installed cartoagent command, so it uses words that fit both. In the scripts:

| In `SKILL.md` | In the scripts |
|---|---|
| marker reference | the marker catalog (`--catalog markers.tsv`) |
| anatomy reference | the anatomy file (`--anatomy anatomy.tsv`) |
| labels file | `labels_<name>.json` in the annotation view folder |
| the build | the annotation view made by `annotview.py build`; its hash fixes what every id means |
| factor, program | `factor` = a factor of the coarse (K_low) model, `program` = a factor of the fine (K_fine) model; two kinds of label |
| review page | `annotview.py serve` |
| status of every name | the factor catalog (`factor_catalog.py build`) |
| the proposed change of the marker reference | `catalog_diff_<name>.json` |
| a release folder | `release_v<N>/` |
| stale | a label whose confidence is `stale` |

## Phase 1: setup (once per slide)

| Step | Script (section of the runbook) |
|---|---|
| 1 the models (K_low and K_fine, several seeds) | punkst, in the user's project; `runbooks/multispecies_ficture.md` |
| 2 quality checks, K_low, K_fine, λ | `qc_checks.py mask`, `qc_checks.py artefact`, `ksuggest.py --sweep`, the tree arm's `lambda_path.tsv` |
| 3 tissue regions from K_low | `tree_route.py run` (or the peel, skill `tissue-domains`); it ends with the home check |
| build the annotation view | `annotview.py build`, then `catalog.py check` and `anatomy_gate.py check` |
| 4 round 0 | `catalog.py evidence --round 0`, your proposals, `catalog.py merge --pass 1`, `factor_catalog.py round --round 0` |

**Dataset profile (every step).** Every script in these tables takes `--profile NAME|PATH` (a tree arm reads arm
A's config `"profile"` and must match it). The tolerances of the K suggestion, the specific-gene share floor, the
number of terms listed per item, the tree's technical-gene list, the quality-check bars and the number of passes
after which the gate recommends a revisit are keys of `data/profiles/<name>/` (`docs/profiles.md`). The two
profiles that ship hold the values of the two slides they were set on, marked DRAFT or INHERITED; a new slide
declares its own. **No profile:** each script refuses (`ProfileRequired`, naming the key) before it reads an input,
and a gene-dependent detector (technical factors, the artefact check, the nuclear contrast) reports UNMEASURED,
never "found none". Show the user which profile a run used.

**K and λ.** Show the user `ksuggest.tsv` (every K's `low` / `fine` reason), the suggestion or `None`, and the
tolerances, including `--noise-max-share` (near-empty factors as a share of K) and `--twin-max-share` (look-alike
pairs per factor). Never pick K yourself and never retune a tolerance after reading the table. Log the choice with
the rule text from `ksuggest.json`. When the program fit drops technical genes, its K_fine comes from a second
sweep on the program gene list: read only that sweep's `fine` column (one sweep has one gene list).

**Inputs.** `CATALOG_OK` and `ANATOMY_OK ... sections match build` are required. Give `catalog.py evidence` one
universe per model: `--universe` is the program fit's `model.tsv`, `--region-universe` the region fit's when the
program fit dropped technical genes (without it, `--universe` serves both).

## Phase 2: the loop (round i = 1, 2, ...)

| Step | Script |
|---|---|
| 5 tag fine domains, propose region labels | `catalog.py evidence --round i --verdicts RUN/home/pair_verdicts.tsv --kinds region domain`, your `region_<layer>` and `domain` proposals, `catalog.py merge` |
| 6 anatomy gate | `anatomy_gate.py run --pass N` (`--dry-run` first; `--adjacency` for the expected neighbours) |
| 7 review | `annotview.py serve`; the user's notes merged with `annotview.py merge` |
| 8 home and abroad | `factor_catalog.py build --verdicts RUN/home/pair_verdicts.tsv` |
| 9 (re)name factors | `catalog.py evidence --round i --kinds factor program` again, your `factor` and `program` proposals, `catalog.py merge` |
| 10 combine or sub-factorize | `subfactor.py combine` or `subfactor.py subfactorize` (`--dry-run` first), then `subfactor.py stale` |
| 11 status | `factor_catalog.py build --lineage sf/ --markers markers.tsv` |
| 12 stop? | `factor_catalog.py round --round i --lineage sf/`, then `factor_catalog.py stop --budget B` |
| 13 release | `factor_catalog.py release --version N --lineage sf/` (`--allow-open` for an open release) |

An independent naming pass is merged with `catalog.py merge --independent`.

The pass ledger of the runbook: round 0 names are pass 1; then per round the tags, the gate, the renames and any
combine or sub-factorize take the next four passes, and the round is recorded at the end.

## The review page and CartoScope

- `annotview.py serve --out annot/` serves `http://127.0.0.1:8765/annotate.html` on this machine only. The user's
  typed labels save to `notes_<name>.json`; merge them as a pass of their own.
- `hex_outline.py --view annot/ --name <name> --layer tree` writes one GeoJSON outline per region in the build's
  own coordinates. Apply the Dataset's CartoScope frame transform first; then write a Bookmark file that lists
  the outlines (skill `cartoscope-bookmark`), or upload them with skill `cartoscope-roi-geojson` (one ROI per
  call) when the user asks. ROIs a person draws in CartoScope come back as GeoJSON for the page's ROI overlay and
  the anatomy file's `rois`.

## From a deployed Dataset, no fit

`region_names.py` writes, for the regions of a quick partition, the files the loop reads. It needs numpy, pandas
and scipy (matplotlib for the map) and no punkst. Results go to one folder, working files to another.

```bash
# 1. the quick partition (skill tissue-domains), with the size floor the user gives
python3 "$LITE/cartoagent_lite/partition.py" --dataset <address or id> --model <model> --min-hex <N> \
    --out-dir results/tissue-domains
# 2. the inputs
python3 "$LITE/cartoagent_lite/region_names.py" inputs --partition results/tissue-domains/partition_<model> \
    --dataset <address or id> --out-dir results/spatial-annotation --work work --name <name>
# 3. your proposals for the regions (the naming pass of SKILL.md), merged as pass 2
python3 "$LITE/cartoagent_lite/catalog.py" merge --view results/spatial-annotation/<name>.view --name <name> \
    --packets results/spatial-annotation/<name>.packets.regions.json --proposals <your proposals>.json --pass 2
# 4. the names table and the map with the names in its legend
python3 "$LITE/cartoagent_lite/region_names.py" names --view results/spatial-annotation/<name>.view --name <name>
```

Options of `region_names.py inputs`:

| Option | What it does |
|---|---|
| `--model` | the model whose factors give the make-up and the genes (default: the model of the partition) |
| `--fine-model` | a second model on the same hexagons, shown as the loop's programs |
| `--domains` | every domain of the partition as a second layer, `domain`, beside the classes (layer `class`) |
| `--genes model` | (default) region genes from the factors' published gene tables, weighted by the region's factor make-up. No molecule is read: seconds, no punkst. They say the make-up again in genes |
| `--genes molecules` | region genes from the molecules inside the partition's outlines, read with punkst (`--punkst`, `--work`; with Python where no working punkst can be had): measured, and slow, since every molecule of the regions is downloaded. Use it when the user asks |
| `--markers` | the user's marker reference; its hits are added to the packets (`--top-terms` per item, default 5) |
| `--spec-share-min` | a gene is listed as specific to a factor only with at least this share of it (default: half of an even share over the genes of the model) |
| `--no-dataset-names` | do not take the Dataset's own factor names as pass 1; name the factors yourself from `<name>.packets.factors.json` and merge them as pass 1 |
| `--round` | the round written into the region packets (default 1) |
| `--catalog-dir` | read the Dataset from a local copy of its folder |

What it writes into `--out-dir`: `<name>.view/` (the annotation view: the page, the labels file, `genes.txt` and
`no_home_check.pair_verdicts.tsv`), `<name>.composition.<model>.tsv`, `<name>.markers.tsv`,
`<name>.packets.factors.json`, `<name>.packets.regions.json`, `<name>.names.tsv` and `<name>.settings.txt` (every
value used). `region_names.py names` writes `<name>.names.tsv` again from the labels, and per layer
`<name>.names.<layer>.png` with its caption in `<name>.names.<layer>.caption.md` and the colour and name of each
region in `<name>.names.<layer>.legend.tsv` (above 30 regions the legend is in that table only). In the names table the
status is `draft` or `unnamed`, never approved. The id of a region of layer `class` is the number of its class
(C07 is 7); `<name>.names.tsv` lists both.

Run `inputs` again with the same options to write the region packets again after factor names changed: the labels
are kept, since the regions are the same.

**The later steps on this view.** These were run as they are on such a view. In place of `--profile` give the one
value each needs, chosen by the user:

| Step | Command on the view |
|---|---|
| check the two reference files | `catalog.py check --catalog markers.tsv --universe <name>.view/genes.txt`; `anatomy_gate.py check` (the anatomy file has one row, section 0) |
| packets with the hits of a marker reference | `region_names.py inputs --markers markers.tsv`, or `catalog.py evidence --universe <name>.view/genes.txt --verdicts <name>.view/no_home_check.pair_verdicts.tsv --top 5` (with `--fine-model`: `--universe <name>.view/genes.programs.txt --region-universe <name>.view/genes.txt`) |
| the anatomy gate | `anatomy_gate.py run --persist 2` (`--dry-run` first, `--adjacency` for the expected neighbours) |
| the review page | `annotview.py serve --out <name>.view`; the page needs this local server, it does not open from the file alone |
| status, rounds, stop rule | `factor_catalog.py build --verdicts <name>.view/no_home_check.pair_verdicts.tsv`, `round`, `stop`: every light is grey and every factor name from the Dataset is provisional |
| release | `factor_catalog.py release --allow-open --profile <folder>`: it has no option for the gate's number of passes, so the user writes a profile folder with that one value (`anatomy_gate.json`, `docs/profiles.md`). The release is open: with no home check nothing is resolved |
| combine | `subfactor.py combine` |
| outlines as ROIs | `hex_outline.py --layer class`: the coordinates are the Dataset's µm already, so no transform is needed |

**What still needs local fits** (not on this route): `annotview.py build` itself (it reads the hexagon file with
molecule counts, the sections, the seed fits and the region run), the home check and its lights, fine domains,
`subfactor.py subfactorize`, and the suggestion of model sizes (`ksuggest.py`).

## Not done by the scripts yet

- For a deployed Dataset with no new fit: the home check, fine domains and sections. The short route above names the
  regions of a quick partition with none of them.
- Approved names and a names table that other scripts read. The names stay labels in `labels_<name>.json`; the
  script of skill `annotate-factors` writes a names table for one layer, with draft rows.
