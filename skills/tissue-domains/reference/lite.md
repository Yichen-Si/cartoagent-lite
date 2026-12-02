# Tissue domains: the cartoagent-lite scripts

No install is needed: the scripts run with `python3`.

- **Quick route, anywhere:** `partition.py` reads the hexagon file of a published factor model over https and
  writes the domains, the classes, the groups under the floor, a map with its caption file and a settings file.
  It needs the Python packages numpy, pandas, scipy and matplotlib (when one is missing it stops and says so;
  install them with `python3 -m pip install numpy pandas scipy matplotlib`). No punkst.
- **Full route, on a server with local data:** `tissue_domains.py` runs the pipeline from one config: sections,
  kit, peel (two draws), coarse, thin tier, home check, figures. It needs the Sample's prep and fits as local
  files, punkst for the seed fits, and numpy and scipy. It cannot run in a hosted session. Run it on compute nodes,
  never on a login node.

The scripts write plain files and keep no record of how a result was made.

## Where the scripts are

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/partition.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=/path/to/cartoagent-lite
```

`<dataset>` is a CartoStore id or the address of a Sample's `catalog.yaml` (`s3://` or `https://`; skill
`find-datasets`). `<model>` is a factor model the Dataset lists.

## Quick route: `partition.py`

```bash
python3 "$LITE/cartoagent_lite/partition.py" --dataset <dataset> --model <model> --min-hex <N> \
    --out-dir results/tissue-domains
```

The size floor has no default: give `--min-hex` (hexagons) or `--min-area-um2` (µm²), as the user chooses; without
one the script stops and asks for it.

It prints the number of hexagons, the size floor in hexagons, the domains and classes, a table of the classes with
their leading factors, and the leading factors of the area under the floor. Files in `--out-dir` (`<name>` is
`partition_<model>` unless `--name` is given):

| File | What it holds |
|---|---|
| `<name>.geojson` | CartoScope ROIs: one per class (`DOM.<CLASS>`) and one per domain (`DOM.<CLASS>/D###`) |
| `<name>.assignments.tsv.gz` | one row per hexagon: its centre, its own top factor, the smoothed label, the domain (0 = under the floor), the connected group, the class, and the probability of every factor |
| `<name>.classes.tsv` | one row per class: domains, hexagons, area (hexagons times the area of one hexagon), cohesion (the weakest similarity that still holds the class together), member domains, leading factors |
| `<name>.subfloor.tsv` | the groups under the floor, largest first: hexagons, the leading factor and its share, and a mass column per factor of `--factors` |
| `<name>.metrics.json` | the printed numbers and the values used |
| `<name>.map.png`, `<name>.map.caption.md` | the map, coloured by class (under the floor in light grey), and its caption |
| `<name>.settings.txt` | every value used, in words |

Options:

| Option | Meaning |
|---|---|
| `--dataset`, `--model` | the Dataset and the factor model (required) |
| `--catalog-dir` | read the Dataset from a local copy of its folder |
| `--box xmin,ymin,xmax,ymax` | only the hexagons whose centre is in this box (µm) |
| `--roi FILE` | only the hexagons whose centre is inside the ROIs of this GeoJSON file (repeatable) |
| `--smooth` | rounds of the majority vote over the six nearest hexagons (default 10) |
| `--min-area-um2` | the size floor of a domain as an area (no default; one study used 46,580 µm², 166 hexagons of 18 µm) |
| `--min-hex` | the size floor in hexagons, instead of an area (no default; give one of the two) |
| `--alpha` | the radius of the outline's alpha shape in µm (default 90) |
| `--link-factor` | hexagons of one label closer than this times the spacing are one domain (default 1.6) |
| `--cos-cut` | domains merge into one class while their cosine similarity is at least this (default 0.90) |
| `--labels` | a labels file: `class_token<TAB>label` lines; two tokens with one label merge; labels are drafts |
| `--factors` | factors (numbers, comma-separated) to add a mass column for in the table of groups under the floor |
| `--no-plot`, `--dpi` | no map; the map's resolution |
| `--out-dir`, `--name` | the results folder and the first part of the file names |

The other defaults are starting values set on one study (a mouse pup on 18 µm hexagons). Ask the user for the
floor. On a small Sample, or on narrower hexagons, a floor of that study (46,580 µm²) leaves most of the tissue
under it: start lower (a few dozen hexagons), then look at the map and the groups under the floor. The values used
are in `<name>.settings.txt`.

The steps in the words of `SKILL.md`: "partition" is one run; "the groups under the floor" is
`<name>.subfloor.tsv` and the lines printed under "Under the floor"; "label the classes" is a second run with
`--labels`. Domains of one size are numbered in the order of their first hexagon, so two runs give the same
numbers.

### Not done by the scripts yet (quick route)

The class tree as a page, ROI sets at mixed granularity, molecules per hexagon in the sub-floor table, an
orientation other than y down, and a Record of the run. The installed command does these.

`domains.py` (the older script of the partition, by registered catalog name and declared dataset profile) reads
one row per stored piece of a hexagon, so a hexagon on a tile edge counts more than once there; `partition.py`
counts each hexagon once. Use `partition.py` for a deployed Dataset.

## Full route: `tissue_domains.py`

The procedure, the stage outputs, the sizing and every known failure are in `runbooks/tissue_domains.md` (tree
regions: `runbooks/tree_regions.md`). Read it before the first run on a new slide.

**Inputs per slide:** the punkst prep (the hexagon file, its `.json`, the hexagon build's own
`feature.stats.tsv`), the fine program fit (`results.tsv` and `model.tsv`), the lattice pitch in µm and the
coordinate units per µm. The known-noise, declared and controls lists are TSV files from the user's project, never
constants.

**Dataset profile.** Every gate value (the K of the domain model, the Jaccard bar, the bars of the thin tier, the
area floor, the band of the gap rule, the section split, the presence rule) is a key of the declared dataset
profile the config names (`"profile": "<name>"`; `data/profiles/<name>/`; key map in `runbooks/tissue_domains.md`
and `docs/profiles.md`). A config with no profile refuses for every value it does not state, and names the key. A
new Dataset declares its own profile first: never borrow another Dataset's silently.

**1 · Config and dry run.** Write the config from `scripts/tissue_domains/example_config.json`, then:

```bash
python3 "$LITE/cartoagent_lite/tissue_domains.py" dry-run --config slide.json
```

`DRY_RUN OK` is required. Read every WARNING to the user (a features count that differs from the meta, a floor
area that differs from the kit's, switches off their defaults).

**2 · Seed fits** (one array task per seed; existing results are reused):

```bash
sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="$LITE" "$LITE/scripts/tissue_domains/k24_fit.sbatch"
```

Without a queue, one seed at a time: `python3 "$LITE/cartoagent_lite/tissue_domains.py" fit-seed --config
slide.json --seed 1`.

**3 · Sections, kit and peel** (the two draws as two jobs):

```bash
for d in 1 2; do sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="$LITE",DRAW=$d "$LITE/scripts/tissue_domains/peel.sbatch"; done
```

- *Sections.* Read `out/sections/sections.tsv` (count, area and extent per section) with the user. If the
  grouping is wrong, stop; build a section file with skill `section-identification` and set `sections` to it.
- *The kit cut.* `cut None` in `out/kit/kit_report.txt` is NO-CLEAN-CUT; the run stops before the peel. When too
  few domains reach the band, the kit first descends to a half, then a quarter of the area floor (`floor_rung`); a
  descended kit also stops before the peel: show `kit/class_sections.tsv` and `kit/class_seed_ari.tsv`, and set
  `descended_kit_proceed` only on the user's ruling.

**4 · Thin tier, then the home check:**

```bash
sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="$LITE" "$LITE/scripts/tissue_domains/thin.sbatch"
sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="$LITE" "$LITE/scripts/tissue_domains/census.sbatch"
```

Each template sits at its measured size for the study it was written on. Pass the per-dataset values the template
header lists on the `sbatch` line, and read `sacct` MaxRSS, Elapsed and TotalCPU after the first run of a new
Dataset. Without a queue: `python3 "$LITE/cartoagent_lite/tissue_domains.py" run --config slide.json` runs every
stage that is not finished.

**5 · Figures:**

```bash
python3 "$LITE/cartoagent_lite/tissue_domains.py" figures --config slide.json
```

It writes `figures/overview.png` and `figures/zooms.png`. Set `figures.orient` so the section reads in its usual
orientation, `figures.alias` for program names and `figures.model_label` for the fine model.

**Tree regions in place of the peel:** `python3 "$LITE/cartoagent_lite/tree_route.py" run --config slide.json`
beside an existing run (the same config, fine model and kit).

**Switches.** The config's `a23` and `a24` switches and `presence_rule` change what the home check requires; their
meaning and defaults are in `runbooks/tissue_domains.md`. Say in every report which were on.

**Resume and changes.** A finished stage is skipped only when its key is current and its outputs still match the
manifest in `STAGE.json`. A stage built from another config, from an input whose content changed, or on an
upstream stage rebuilt since refuses to run (`stale`); one whose outputs were deleted or rewritten refuses as
`DAMAGED`. `dry-run` prints the state of every stage. Do not delete any directory on your own. `punkst` and
`threads` never rebuild anything, and moving the whole slide directory (config plus inputs, relative paths) keeps
every key.

**Where the tables of `SKILL.md` are:** the region composition is `home/region_composition.tsv`, the
background-flagged programs `home/background_flags.tsv`, the calibration `home/STATUS.json`, Small program domains
`thin/thin_units.tsv`, fragment pools `thin/fragment_pools.tsv`, Tissue classes `kit/classes.tsv`.

For a Dataset with outputs of record, also give the result of its identity gate (`scripts/equiv_*.py`;
`runbooks/tissue_domains.md`, "Identity gates"). Without that gate the run is a port run, not a reproduction.
