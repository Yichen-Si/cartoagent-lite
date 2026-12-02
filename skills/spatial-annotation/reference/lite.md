# Spatial annotation: the cartoagent-lite scripts

No install is needed: the scripts run with `python3` (numpy, pandas and scipy). They work on local files: the
hexagon file of the slide, its model fits and a finished region run. **They need a server and local data**, and do
not read a deployed Dataset over https. Every step after the build of the annotation view is Python alone; only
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

## Not done by the scripts yet

- Regions from a deployed Dataset with no new fit. `domains.py` writes a quick partition of a Dataset's published
  hexagons, but `annotview.py build` reads a region run, not that partition. The installed command does this.
- Approved names and a names table that other scripts read. The names stay labels in `labels_<name>.json`; the
  script of skill `annotate-factors` writes a names table for one layer, with draft rows.
