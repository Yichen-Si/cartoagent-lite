# cartoagent-lite

cartoagent-lite is a set of skills for coding agents (a plugin for Claude Code, and for OpenAI Codex: *Use with
Codex* below) for analysing spatial-omics Datasets deployed in
[CartoStore](https://github.com/seqscope/cartostore) and shown in
[CartoScope](https://main.cartoscope.app/summary/) (closed-source; public issue tracker at
[seqscope/cartoscope-issue-only](https://github.com/seqscope/cartoscope-issue-only)). It needs no install and no
command line of your own: each skill runs the scripts it needs. It works with the tools of the same family,
[cartloader](https://github.com/seqscope/cartloader), [punkst](https://github.com/Yichen-Si/punkst) (FICTURE 2), and it is the base that
[cartoagent](https://github.com/seqscope/cartoagent) builds on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/diagrams/cartoagent_lite_system_dark.svg">
  <img alt="System map: FICTURE output flows through punkst and cartloader into a CartoScope deployment backed by CartoStore/S3. Below, a dashed divider separates the headless zone (https reads, punkst, cartoagent_lite/, scripts/) from the irreducible browser zone (freehand drawing, bookmarks, live-session state, persistence writes) served by js/ + skills/." src="docs/diagrams/cartoagent_lite_system.svg">
</picture>

## What it can do

One line per skill (the skill folders are in `skills/`):

| Skill | What it does |
|---|---|
| `section-identification` | Finds the tissue sections on a slide or chip, rejoins torn pieces, numbers them, shows the result on a review figure, keeps the reviewer's grouping as a test, and maps ids to a section catalog. |
| `tissue-domains` | The tissue-domain map of one Sample. Quick route, anywhere: domains and classes from the hexagons of a published factor model (`partition.py`). Full route, on a server: the three-layer map from one config: peel-and-refit beds, thin-tier fine units and coarse families, each kept by the gene home check. |
| `spatial-annotation` | Runs the naming loop for tissue regions, the fine domains inside them and the factors behind both, round by round, with every name resting on cited genes and an anatomy reference. Shared with cartoagent, whose commands call the loop's checks (lights, marker overlap, gate verdicts, stop rule). |
| `cartoscope-roi-geojson` | Gets the ROIs of a live CartoScope session out as GeoJSON, puts ROI files in, renames or deletes ROIs, and holds the rules for working in the user's own browser (each batch confirmed once; an online Bookmark approved on its own, always Unlisted; never sign in for the user). Shared with cartoagent. |
| `cartoscope-annotate-roi` | Reads an ROI's factor composition and gene enrichment from a live CartoScope session (one ROI or a batch). |
| `find-datasets` | Finds a Dataset in CartoStore by words, tissue, platform, organism or disease, opens one by id, address or CartoScope link, and lists its Samples, its models with family, K and layers, and whether given genes are on the panel. Shared with cartoagent. |
| `define-regions` | Finds compact structures or hot spots where chosen factors dominate (immune infiltrates, follicles, glomeruli), writes them as CartoScope ROI files with a table and a review figure, and the settings of a Bookmark file to explore them. |
| `spatial-maps` | Draws a pixel map of the factors of one model, or of up to 4 genes, for an ROI or a box of a deployed Dataset, with the ROI outline, a scale bar and a legend; and stacks several layers in one picture (DAPI or H&E, factors, genes, cell boundaries, ROI outlines). Shared with cartoagent, which draws more kinds of map. |
| `marker-dotplot` | Draws the marker-gene dot plot of one model of a deployed Dataset (labels in rows, genes in columns), for the whole Sample from the small tables the Dataset publishes or inside ROIs from the molecules punkst reads, with its table and caption. |
| `compare-models` | Finds which factors of one model match those of another (models of one Dataset or of two), from the model tables the Datasets publish: every pair's similarity, the one-to-one pairs, a heatmap with its caption, and a colour table that gives the second model the first one's colours; for two models of one Dataset also where their factors lie on the same molecules; and a report on the published models for choosing K (near-empty factors first). Shared with cartoagent, which also judges a larger K on segmented cells. |
| `compare-conditions` | Says what regions are made of: the share of molecules each factor of one or several pixel models, or each cluster of segmented cells, has inside each ROI or box of a deployed Dataset, with the counts each share rests on, a bar figure and its caption. Tests which genes differ between two regions within each factor (punkst), with a volcano figure, and runs a quick screen of region A against region B. Shared with cartoagent, which also compares Samples. |
| `compare-annotations` | Puts two layers of one Sample side by side on the same molecules of the same regions (a pixel model against the clusters of segmented cells, or two pixel models): the crosstab, the agreement of the two layers, how much lies in no cell, a heatmap per region with its caption; label groups (the labels of both layers merged into a few named groups), marker shares (where the molecules of marker genes go) and Sankey flows between two layers. Shared with cartoagent, which also has the test and the marker ceiling. |
| `characterize-programs` | Works out what one or a few labels of a model are, or which label carries a named biology: every label with its size and published marker genes, the labels that carry a gene, the factors that host a factor's signal (hexagons), and whether two labels sit next to each other region by region (soft and hard labels, disk and ring, calls for one label, a plain figure with its caption). Every name is a draft. Shared with cartoagent, which also keeps approved names. |
| `gradient-profiles` | Shows how labels (programs, cell clusters) and genes change along an axis drawn through the tissue: the shares per bin along the axis, where each label's mass sits, gene curves, zones along the axis as ROI files for tests between them, and candidate axes traced through the hexagons of chosen factors. A plain figure with its caption. Shared with cartoagent, which also has curved bands and the distance to structures. |
| `annotate-factors` | Names every label of one model at once (factors, cell clusters, external labels): the evidence per label from the published tables, one prompt the agent answers (cartloader's joint scheme), checks of the answer, and a names table whose rows are drafts until the user approves them. Shared with cartoagent, which also has spatial evidence, vetting, an adversarial check and a review page. |
| `visium-hd` | What is different on a Visium HD / SpaceRanger Dataset: a row of the molecule file is one gene in one 2 µm bin; SpaceRanger's square bins and cells are layers placed on the records by position (for composition, crosstabs, Sankey flows and marker shares); maps at the bin size; the H&E under other layers; two decodes of one fit; coverage. Shared with cartoagent, which also draws jittered molecule maps, crops the H&E and writes square pseudo-cells. |
| `cartoscope-bookmark` | Keeps a CartoScope view as a Bookmark file: writes one from a settings file with no browser, checks one against the analysis, reads one back into ROI files and settings, and uploads or downloads it in CartoScope with no account. |
| `cartoscope-burst-draw` | Turns each polygon you draw in CartoScope into a named, numbered ROI, checks the positions with reference ROIs and corrects a drift afterwards. Shared with cartoagent. |
| `cartoscope-xr-segmentation` | Turns Xenium Ranger cell boundaries into CartoScope ROIs, keeping only cells inside a chosen ROI. |

The factor-analysis work the skills support (fit sweeps, factor annotation, validation, export to a collaborator):

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/diagrams/cartoagent_lite_factor_workflow_dark.svg">
  <img alt="Workflow: self-adjudicating punkst fit sweeps (local node, SLURM, or any scheduler) choose K; cartloader deploys to CartoScope; Stage 0-7 factor annotation combines headless evidence (punkst, pseudobulk, bulk DE) with browser ops via skills/ (ROI, bookmarks, burst draw); curated factors pass causal validation (LOTO + matched null) and ship as a collaborator export with a coordinate-frame manifest." src="docs/diagrams/cartoagent_lite_factor_workflow.svg">
</picture>

The spatial annotation loop: factor names label regions, an anatomy gate turns labels the section cannot hold into
`unknown`, region labels feed back into the factor names, and a stop rule decides when the catalogs are released.
cartoagent-lite builds the evidence packets, checks and bookkeeping; the naming is done by an agent or a person, and
web, literature or model knowledge reach the code only as a marker catalog file and a proposals file. The code makes no
network call and no LLM call. Procedure: `skills/spatial-annotation/SKILL.md` and `runbooks/annotation_loop.md`; file
formats: `docs/catalog_format.md`.

<img alt="Spatial annotation loop: fits and a label-free setup (QC, K_low, K_fine, lambda), with one feature list per fit (the full gene list for the region fit, technical genes excluded for the program fit) that is also the catalog universe for that model's items, lead to tissue regions and round-0 factor names from genes. Each round then proposes region labels from factor names, passes them through an anatomy gate against a per-section reference (fail: unknown, re-propose; persistent failures: revisit lambda / K), records the region catalog, reads each factor's home and abroad verdicts, renames factors citing distinguishing genes, combines or sub-factorizes programs, updates the factor catalog, and stops when stable or at the budget, releasing catalogs, the unresolved list and provenance. Sources (web, literature, LLM) feed the naming steps; annotview and CartoScope show the catalogs." src="docs/annotation_loop.svg">

## Install as a plugin

The repository is its own plugin marketplace (`.claude-plugin/`), so the skills load in any project as
`cartoagent-lite:<skill>`:

```bash
claude plugin marketplace add seqscope/cartoagent-lite
claude plugin install cartoagent-lite@cartoagent-lite
claude plugin update cartoagent-lite          # picks up new commits on main; restart or /reload-plugins
```

The marketplace is read from GitHub over https. To try a branch before it merges, add
`seqscope/cartoagent-lite#<branch>` instead.

- `plugin.json` sets no `version` on purpose: the installed version is the commit, and `plugin update` follows
  `main`. A pinned version string would keep every user on the cached copy until someone edited it.
- Install from GitHub, not from a working checkout: a local-path marketplace also copies the checkout's ignored
  files (`local/`, with hex tables of 0.1–0.5 GB, and `__pycache__`) into the plugin cache.
- The install copies the repository into the plugin cache. Each skill finds `cartoagent_lite/`, `js/`, `docs/` and
  `runbooks/` two folders above its own folder, so the commands work from any folder and in any coding agent.
  Configure an installed copy with the environment variables below: files you add inside the cache are not kept
  across updates.

## Use with Codex

The same skills work in OpenAI Codex (the CLI, the IDE extension and Codex cloud). Codex reads three things of this
repository: `AGENTS.md` (the ground rules, read at the start of every session), the skills in `.agents/skills/` (one
link per skill folder in `skills/`), and, for an install as a plugin, `.codex-plugin/plugin.json` with
`.agents/plugins/marketplace.json`. Pick one of the four ways below; with two of them at once Codex lists every
skill twice.

**1. In a clone (the simplest).** Start Codex in the clone, or in any folder below it:

```bash
git clone https://github.com/seqscope/cartoagent-lite.git
cd cartoagent-lite
python3 -m pip install numpy scipy pandas matplotlib
codex
```

Type `/skills` to see the 19 skills, or ask "Which cartoagent-lite skills do you have?". Codex shows them as
`cartoagent-lite:<skill>`. Write your results into `local/` of the clone (git ignores it) or start Codex in a project
folder of your own with way 2 or 4.

**2. For every folder of one user.** Codex also reads `$HOME/.agents/skills`. Link the skills of a clone there. Use
links, not copies: a skill runs the scripts of the clone it belongs to (`cartoagent_lite/`, two folders above the
skill's folder), and a copied skill folder has no scripts.

```bash
git clone https://github.com/seqscope/cartoagent-lite.git "$HOME/cartoagent-lite"
mkdir -p "$HOME/.agents/skills"
for d in "$HOME/cartoagent-lite"/skills/*/; do ln -sfn "${d%/}" "$HOME/.agents/skills/$(basename "$d")"; done
```

`git -C "$HOME/cartoagent-lite" pull` updates them all. To remove them:
`for d in "$HOME/cartoagent-lite"/skills/*/; do rm "$HOME/.agents/skills/$(basename "$d")"; done`. `AGENTS.md` is not
read this way; its rules are also in the skills.

**3. Codex cloud.** Choose a repository that holds these files (this one, or your fork) for the cloud environment;
Codex checks it out, reads `AGENTS.md`, and skills stored in the repository are available in cloud tasks. In the
environment's configuration:

- install script: `python3 -m pip install numpy scipy pandas matplotlib`;
- public internet access: either turn on **Enable all public internet access**, or leave it off, allow the
  **Package managers** preset (it holds `pypi.org`, `github.com` and `release-assets.githubusercontent.com`, the
  two hosts the punkst release build is downloaded from) and add `cartostore.s3.amazonaws.com` under **Additional
  allowed domains** (the data, read over https without an account). Without access to that host no Dataset can
  be read. In the older Codex Cloud settings the same is: agent internet access on, domain allowlist *Common
  dependencies* plus `cartostore.s3.amazonaws.com` and `release-assets.githubusercontent.com`, methods `GET`,
  `HEAD` and `OPTIONS`.

The punkst release has a Linux x86_64 build (glibc 2.17 or newer). The skills that drive CartoScope in a browser
(`cartoscope-roi-geojson`, `cartoscope-annotate-roi`, `cartoscope-burst-draw`, and the uploads of
`cartoscope-bookmark` and `cartoscope-xr-segmentation`) need the user's own signed-in browser and are not for the
cloud.

**4. As a plugin.** The repository is its own Codex marketplace, as it is for Claude Code:

```bash
codex plugin marketplace add seqscope/cartoagent-lite
codex plugin add cartoagent-lite@cartoagent-lite
codex plugin marketplace upgrade cartoagent-lite      # later: take new commits
```

Then start a new session (`/plugins` in Codex lists the plugin and can also install it). The plugin is copied to
`~/.codex/plugins/cache/cartoagent-lite/cartoagent-lite/`, and the skills run the scripts of that copy from any
folder. `codex plugin remove cartoagent-lite@cartoagent-lite` and `codex plugin marketplace remove cartoagent-lite`
undo it. As with Claude Code, add the marketplace from GitHub rather than from a working checkout: a local path is
copied with its ignored files.

What was checked, and what was not (2026-12-02, Codex CLI 0.173.0 on macOS, without signing in):

- checked: in a copy of this repository Codex lists the 19 skills from `.agents/skills/` and puts `AGENTS.md` into
  its instructions; with links in `$HOME/.agents/skills` it lists them in an empty folder; `codex plugin marketplace
  add <a local copy>` followed by `codex plugin add cartoagent-lite@cartoagent-lite` installs the plugin, and the
  19 skills are then listed in an empty folder. These checks read what Codex would send to the model
  (`codex debug prompt-input`); no session was run.
- not checked: a real session (whether the model picks the right skill and runs the scripts), the install from
  GitHub (`codex plugin marketplace add seqscope/cartoagent-lite`), the plugin browser of the ChatGPT desktop app,
  Codex cloud, and a workspace where an administrator manages plugins (there an administrator imports the
  marketplace under Admin > Plugins, and may have switched off marketplaces that users add).
- On Windows a clone may hold the links of `.agents/skills/` as small text files (git's `core.symlinks`); use the
  plugin there.

## Where each skill runs

| Runs | Skills |
|---|---|
| Anywhere: a laptop, a server or a hosted chat box | `find-datasets` (it reads the CartoStore index and the Dataset's `catalog.yaml` over https, with Python alone); `section-identification` (the input is a count raster or a hexagon file; no model fit is needed); `cartoscope-bookmark` to write, check and read Bookmark files (it reads the Dataset's public `catalog.yaml` over https); `marker-dotplot` (it reads a few published tables of the Dataset over https; inside ROIs also the regions' molecules with punkst); `compare-models` (it reads the published model tables over https, no punkst); `define-regions`, `spatial-maps`, `compare-conditions` and `compare-annotations` (punkst reads the molecules of the Sample, of the box or of the regions over https: a Linux x86_64 session downloads the checked punkst release by itself, elsewhere punkst must be installed; section *punkst* below); `characterize-programs` (the labels, the genes and the hosts with Python alone; maps, regions and neighbours read the molecules of regions with punkst); `gradient-profiles` (punkst reads the molecules of the box around the axis; candidate axes read the hexagon file with Python and scipy); `annotate-factors` (it reads two published tables of the model over https, with Python alone); `visium-hd` (the scripts of the skills above, on a Visium HD Dataset) |
| In a browser on the user's machine with CartoScope open, driven with Playwright or Claude in Chrome (not in a hosted session) | `cartoscope-roi-geojson`, `cartoscope-annotate-roi`, `cartoscope-bookmark` (to upload or download a file, no account), `cartoscope-burst-draw`; `cartoscope-xr-segmentation` needs the browser only to read the parent ROI and to upload the result (the extraction reads the cell outlines over https with Python) |
| On a server, with the data as local files | `tissue-domains`, full route (its quick route, `partition.py`, runs anywhere; compute nodes, never a login node; SLURM templates in `scripts/tissue_domains/`; a `punkst` binary); the fit harness (`scripts/fit_harness/`); `spatial-annotation` (needs the punkst fits of the slide as local files; its short route for a deployed Dataset, `region_names.py` on a quick partition, runs anywhere) |

## Python packages

The core modules (dataset registry, CartoScope and ROI tools) use only the Python standard library
(Python 3.11 or later). The analysis modules (sections, tissue domains, the annotation loop and their figures) need
numpy, scipy, pandas and matplotlib; the marker dot plot (`dotplot`, with `figstyle` and `tables`) and the region
detection (`regions`, `region_counts`; `punkst_run` uses the standard library only) and the maps (`maps`) need
numpy, pandas and matplotlib only; the reader of polygon PMTiles (`pmtiles_read`, and so the XR boundary extraction
`xr_boundaries`) needs numpy only; the per-ROI counts (`roi_annotate`, `conditional`) need numpy and pandas when
they read the molecules:

```bash
pip install -e ".[analysis]"      # from a checkout; or put the checkout on PYTHONPATH
```

punkst is the only program outside Python that a script may need (section *punkst*); `tests/test_only_punkst.py`
fails when a script or a skill starts another one. Tests are plain scripts:
`python3 tests/test_<name>.py` (exit 0 = pass); a test that needs numpy or scipy prints SKIP without them.

## The architectural rule

**Use the browser only where nothing else can do the job: freehand drawing, live-session state, bookmarks and (for now)
saving changes. Compute everything else headlessly.**

Preference orders, stop at the first that works (full table: `docs/DESIGN.md` §2):

- **Reads**: local file or cache → published S3/CartoStore object (https) → browser extraction.
- **Computation**: local library → punkst, or Python, against pmtiles → browser only where no headless equivalent exists.
- **Writes**: documented API (none today; AppSync is a candidate, see `docs/appsync_graphql.md`) → CartoScope's bulk
  Manage panel (delete, rename) → file-input upload (**one ROI per `uploadRois` call**: batch calls report success
  falsely) → React internals (last resort).
- **Interactive geometry**: freehand drawing stays in the browser; computed polygons are built headlessly and uploaded.
- Never click by pixel coordinates.

Which CartoScope layer is which inference level, and what each one supports: `docs/inference_levels.md`.

## Worked examples

Each row's full record is in this repository.

| Example | Outcome | Record |
|---|---|---|
| Conditional parity | The browser's Compare > Conditional grid reproduced headlessly (hard argmax over `{decode_id}_K1`). The browser capture files it was scored against are not distributed, so the study cannot be re-run from a fresh clone; the document is the record | `docs/conditional_parity.md` · `scripts/parity_conditional.py` |
| MOSTA fit launch | A second dataset (Stereo-seq E16.5 whole embryo) through the fit harness, prep and fit staged | `docs/mosta_launch.md` · `scripts/fit_harness/` |
| Factor vetting | Annotate, then adversarially verify, 192 factors of the t18-f192 model; the verdicts gate all later domain work | `docs/factor_vetting.md` · `scripts/factor_vet_driver.py` |
| Domain partition | Interactive loop: morphology on the factor argmax map → user-labelled domains → ROI upload and bookmark | `docs/domain_partition.md` · `scripts/partition_payloads.py` |
| AppSync bookmark read | Captured GraphQL shapes; the bookmark read replayed headlessly as a guest | `docs/appsync_findings.md` · `cartoagent_lite/appsync.py` |
| Sandbox bulk ROIs | Bulk upload, delete and rename through the Manage panel (now in production), replacing most file-input automation | `docs/sandbox_upload.md` |
| Per-cell ROI verification | A dozen segmented cells whose automated reading needs a human eye, uploaded as titled ROIs, verdicts merged back by cell id | `runbooks/percell_roi_verification.md` · `cartoagent_lite/percell_rois.py` |
| Section identification | Sections on multi-section Xenium Prime and Stereo-seq slides found, rejoined, reviewed, pinned and mapped to reference ids | `runbooks/section_identification.md` · `cartoagent_lite/sections.py` |
| Tissue domains | Three-layer domain map of a punkst slide from one config, fitted slide-wide and judged per section (P1 pup, VisiumHD E17 and Stereo-seq E18.5) | `runbooks/tissue_domains.md` · `cartoagent_lite/tissue_domains.py` · `scripts/tissue_domains/` |

## Layout

| Path | What |
|---|---|
| `skills/` | The skills: thin procedures over `js/` and `cartoagent_lite/`. `section-identification`, `cartoscope-bookmark`, `marker-dotplot`, `define-regions`, `spatial-maps`, `find-datasets`, `compare-models`, `compare-conditions`, `compare-annotations`, `characterize-programs`, `gradient-profiles`, `annotate-factors`, `spatial-annotation` and `visium-hd` keep their commands in `reference/lite.md`; cartoagent copies these skill folders and adds its own commands page |
| `cartoagent_lite/` | The Python package: dataset search (`datasets`, over the CartoStore index in `cartostore`, read with `parquet_read`, a small Parquet reader that needs no pyarrow), dataset registry, per-ROI factor and gene counts (`roi_annotate`), headless Conditional, AppSync bookmark read, Bookmark files (`bookmark_file`, with `miniyaml`, a small YAML reader and writer), ROI converters, XR boundary extraction, section identification, the marker dot plot (`dotplot`, with the figure style `figstyle` and the TSV reader `tables`), region detection (`regions`, the counts inside ROIs `region_counts`, and `punkst_run`, which finds or downloads punkst and runs it), factor and gene maps of an ROI or a box (`maps`), several layers in one picture and the view of a Bookmark as a still picture (`overlay`), a Python reader of polygon and image PMTiles (`pmtiles_read`: cell outlines, hexagons and a box of a DAPI or H&E image, with no outside program), punkst readers, the domain kit, peel, thin tier, home check and the `tissue_domains` orchestrator, and the spatial annotation loop (`annotview`, `ksuggest`, `catalog`, `anatomy_gate`, `subfactor`, `factor_catalog`; `region_names` writes the loop's inputs for the regions of a quick partition of a deployed Dataset, with no fit) |
| `js/` | CartoScope browser modules injected through Playwright: one fiber walk, one data-grid reader, ROI input and output, UI helpers, multi-step flows, burst draw, and the Bookmark file upload and download scripts |
| `scripts/` | Runnable drivers: `parity_conditional.py`, `compare_roi_annotation.py` (today's per-ROI counts against pmpoint's, where a pmpoint is given), `fit_harness/` (punkst sbatch template, renderer, per-dataset configs), `tissue_domains/` (SLURM templates and an example config), factor-vetting scripts, and `equiv_*.py`, the checks of the tissue-domain ports against the original scripts (not distributed) |
| `runbooks/` | Procedures: punkst deploy, cartloader Docker, multi-species runs, factor annotation stages, SLURM sweeps, collaborator export, per-cell ROI verification, section identification, tissue domains, tree regions, the annotation view, the annotation loop, public dataset downloads |
| `docs/` | Design rules (`DESIGN.md`), tested builds (`COMPAT.md`), dataset profiles (`profiles.md`), file formats, the AppSync and parity studies, the MOSTA launch record; `docs/diagrams/` holds the README schematics and their generator |
| `data/examples/` | A Bookmark settings file for a public Dataset, with its ROI, names and colours files (`docs/bookmark_files.md`) |
| `data/catalogs.json` | Default dataset registry; overlay with `--catalogs` or `CARTOAGENT_LITE_CATALOGS` |
| `data/profiles/` | Dataset profiles: every tuned value with where it came from (`docs/profiles.md`) |
| `data/domain_partition_ssot/`, `data/factor_vetting*/` | Records of the domain-partition and factor-vetting examples (public Xenium Prime mouse pup, t18 models). Large files are release assets (checksums in `data/domain_partition_ssot/release_assets.sha256`) |
| `tests/` | Behaviour tests, each a runnable script |
| `AGENTS.md`, `.agents/skills/`, `.codex-plugin/`, `.agents/plugins/` | For OpenAI Codex: the instructions it reads, one link per skill (`scripts/link-skills.sh` makes them), and the plugin manifest and marketplace beside Claude Code's `.claude-plugin/` |
| `PROVENANCE.tsv` | Import record (destination, transform, date) |
| `LICENSE` | MIT |

## Environment variables

Everything runs unconfigured except where a path or a tenant identifier is involved. None is needed to import
`cartoagent_lite`.

| Variable | What | Default |
|---|---|---|
| `CARTOAGENT_LITE_CATALOGS` | dataset registry path (also `--catalogs`) | `data/catalogs.json` beside the package |
| `CARTOAGENT_PUNKST` | the `punkst` program (also `--punkst`); cartoagent reads the same name. The older name `CARTOAGENT_LITE_PUNKST` is still read after it | an earlier download, `PATH`, else a download (section *punkst*) |
| `CARTOAGENT_LITE_PUNKST_RELEASE` | the web folder of the punkst release to download | the release named in section *punkst* |
| `CARTOAGENT_LITE_APPSYNC_ENDPOINT` | CartoScope AppSync GraphQL URL | none: `cartoagent_lite.appsync` refuses to run without it |
| `CARTOAGENT_LITE_COGNITO_IDENTITY_POOL` | Cognito Identity Pool id for the guest read | same |
| `CARTOAGENT_LITE_CAPTURE_DIR` | folder with the original capture files (not distributed), for `scripts/parity_conditional.py` (also `--capture-dir`) | none: the script names it when missing |
| `CARTOAGENT_LITE_STAGE` | which stage of a rendered fit sbatch runs: `prep`, `fit` or `all`; a prep stage inside a multi-task array is refused | `all` |
| `CARTOAGENT_LITE_CACHE` | download cache for alias tables (`aliases/<catalog_id>/` under it) | `~/.cache/cartoagent_lite` |
| `CARTOAGENT_LITE_TMPDIR` | scratch folder the fit harness passes to punkst as `--temp-dir`; point it at fast local disk | `<out_dir>/tmp` |
| `CARTOAGENT_LITE_CARTOSCOPE_SITE` | the CartoScope site of Bookmark files (also `--site`) | `https://test.cartoscope.app` |
| `CARTOAGENT_LITE` | the cartoagent-lite folder, for the `scripts/tissue_domains/*.sbatch` templates | none: the templates stop without it |

The two AppSync values may instead live in an untracked `local/appsync.json`
(`{"endpoint": …, "identity_pool_id": …}`). They are tenant identifiers, not secrets, and are kept out of the
repository (`docs/appsync_graphql.md`, Rules).

## Bookmark files

A Bookmark file is the JSON that CartoScope downloads ("Save and share current work" > Offline > Download) and opens
again (the **Bookmark** button of the catalog page), with no account. `cartoagent_lite/bookmark_file.py` writes one
from a small settings file (the Dataset by the address of its `catalog.yaml`, the layers, the ROI files, the view)
with no browser, checks a file (ours or CartoScope's) against the analysis, and reads one back into ROI files and
settings:

```bash
python3 cartoagent_lite/bookmark_file.py write data/examples/igan_infiltrates.bookmark.yaml
python3 cartoagent_lite/bookmark_file.py check data/examples/igan_infiltrates.bookmark.json --settings data/examples/igan_infiltrates.bookmark.yaml
python3 cartoagent_lite/bookmark_file.py read downloaded.json -o back/session
```

The site is https://test.cartoscope.app for now; one setting changes it (`CARTOAGENT_LITE_CARTOSCOPE_SITE` or
`--site`). Two limits of that build are stated, not worked around: rotation and flip are not restored from a file,
and a file whose Dataset was changed by hand opens without a warning (the writer builds every link from one
`catalog.yaml`, and `check` reports such a file). Details: `docs/bookmark_files.md`; the skill is
`cartoscope-bookmark`.

## Marker dot plot

`cartoagent_lite/dotplot.py` draws the marker dot plot of one model of a deployed Dataset from the small tables the
Dataset publishes (the gene-by-label count table, the marker table, the colours and the names), read anonymously
over https; no map file, no model fit:

```bash
python3 cartoagent_lite/dotplot.py --dataset s3://<bucket>/<path>/catalog.yaml --model <model>
```

Every label is a row and every gene a column (by default the two top marker genes of each label). Dot size is the
share of the gene's counts that the label holds (count in the label / count in all labels of the model); dot colour
is the log2 enrichment of the gene in the label against all other labels of the model (the fold change of the
published marker test where it has the pair, else the ratio of rates of the count table). It is never the fraction
of cells or pixels that express the gene. It writes the figure (PNG, PDF), the table behind it, how the genes were
chosen and a caption into `results/marker-dotplot/`. cartoagent draws its dot plots with this same code. The skill
is `marker-dotplot`. With `--rois FILE ...` it draws the same plot from the molecules inside ROIs, read with punkst
(sizes and colours computed inside the regions).

## Compare models

`cartoagent_lite/compare_models.py` says which factors of model A match those of model B, from the model tables the
Datasets publish (no punkst); the two models may come from one Dataset or from two:

```bash
python3 cartoagent_lite/compare_models.py --a s3://<bucket>/<path>/catalog.yaml:<model A> \
    --b s3://<bucket>/<path>/catalog.yaml:<model B> --out-dir results/compare-models
python3 cartoagent_lite/match_colors.py results/compare-models/<A>_vs_<B>.compare-models.tsv --out-dir results/colors
```

It writes the similarity of every pair, the one-to-one pairs with their margins and top genes, a heatmap (PNG, PDF)
with a caption file, and a settings file with the values used. `match_colors.py` writes a colour table for model B in
which each matched factor takes model A's colour; `maps.py factors --color-table` draws with it. cartoagent's
`compare-models` and `colors match` use this same code (with scipy's matching; numpy here). The skill is
`compare-models`.

`cartoagent_lite/k_report.py` helps to choose K among the factor models a Dataset publishes. Rule of thumb: the fits
saturate, so prefer the larger K and check its near-empty factors. Per model it reports the number of factors, how
many are near-empty (the top factor of almost no hexagon), coherence, near-duplicate factor pairs and what the two
K rules of `ksuggest.py` say, with a table per model and per factor, a plain figure, its caption file and a settings
file. It reads the model tables and the hexagon files; no punkst.

```bash
python3 cartoagent_lite/k_report.py --dataset s3://<bucket>/<path>/catalog.yaml --out-dir results/k-report
```

cartoagent's `models qc` applies the same rules with this same code.

For two models of one Dataset, `--spatial --rois <regions>.geojson` (or `--box`) also reads the molecules inside the
regions with punkst, both models' labels on each molecule, and says where the factors of the two models lie on the
same molecules: a crosstab table, spatial columns in the two tables and a second heatmap. cartoagent's
`compare-models --spatial` adds up with this same code.

## Composition of regions

`cartoagent_lite/composition.py` says what regions are made of: for each ROI of the ROI files and each box, the
share of molecules each factor of a model has there. The molecules inside each region are read with punkst, with
the labels of every model asked for:

```bash
python3 cartoagent_lite/composition.py --dataset s3://<bucket>/<path>/catalog.yaml --models <model> \
    --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" --out-dir results/composition --work work
```

By default a molecule is shared among its up to three most probable factors by their probabilities (`--hard`
counts it once, for the most probable one). It writes the table (per region, model and factor: mass, share,
molecules, coverage), a summary line per region, a bar figure (`--bars stacked` or `grouped`; PNG, PDF) with a
caption file, and a settings file with the values used. `--models <model>,<cell model>-cell` also reads the clusters
of segmented cells (each molecule takes the cluster of its cell). Where the molecules carry no cell id (Visium HD), a
square-bin model's or a cell model's layer `<model>-cell` is placed by position instead: each molecule takes the
cluster of the square or cell outline that holds it (`cartoagent_lite/position_labels.py`, outlines read in Python;
cartoagent places them with the same code). `--groups` merges the labels into label groups
(below). Whole Samples are not read yet. cartoagent's `composition` adds up its molecule table with this same code. The skill is
`compare-conditions`.

## Genes that differ between two regions

`cartoagent_lite/region_de.py` tests, within each factor of a model, which genes differ between region A and region
B of one Sample (each one ROI or several taken together, or boxes):

```bash
python3 cartoagent_lite/region_de.py --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --a <regions>.geojson --a-name <name A> --b-box "<x0>,<y0>,<x1>,<y1>" --b-name <name B> \
    --out-dir results/region-de --work work
```

The test is punkst's (`conditional-de-region-pixel`: grid units of 20 µm per factor are the observations). It
writes the table per factor and gene (beta > 0: higher in B; the false discovery rate over all rows; `low_n` and
`absent_in` flags), the abundance of each factor in the two regions, a volcano figure with one panel per factor
(`--factors`, else the factors with most molecules) and its caption file, and a settings file with every threshold
used. `--screen` runs the quick screen instead: punkst `de-chisq` on the two regions' gene counts per factor
(fold_change > 1: higher in A); its p-values treat every molecule as independent, so it finds candidates only.
cartoagent's `de region`, `plot de` and `markers --compare` use this same code. The skill is `compare-conditions`.

## Two layers on the same molecules

`cartoagent_lite/crosstab.py` says which label of one layer goes with which label of another, inside each ROI or
box: a pixel model against the clusters of segmented cells, or two pixel models.

```bash
python3 cartoagent_lite/crosstab.py --dataset s3://<bucket>/<path>/catalog.yaml --a <cell model>-cell --b <model> \
    --rois <regions>.geojson --box "control=<x0>,<y0>,<x1>,<y1>" --out-dir results/crosstab --work work
```

The molecule file gives each molecule's cell id; the cluster of each cell is read with punkst from the cell model's
file of cells (the column `topK`) and joined on the cell id. It writes the crosstab table (joint mass, expected,
log2 observed over expected, the share of each row and column), with rows of their own for the molecules in no cell
and in a cell without a cluster; a summary per region with the agreement of the two layers (NMI, ARI); a heatmap
per region (PNG, PDF) with a caption file; and a settings file with the values used. The p-values of each pair are
punkst's and are run by cartoagent only. cartoagent's `crosstab`, `plot crosstab` and its cell-label join use this
same code. The skill is `compare-annotations`.

## Label groups, marker shares and Sankey flows

A groups table merges the many labels of each layer into a few named groups (immune, tubule, ...), the same for both
layers. `cartoagent_lite/groups.py <groups>.tsv --dataset ... --models <layer>,<layer>` checks one: it gives every
label its group and writes the table of them. `--groups <groups>.tsv` on `composition.py`, `crosstab.py` and
`marker_shares.py` then reports groups instead of labels, with the members of each group.

`cartoagent_lite/marker_shares.py` says where the molecules of marker genes go: for each gene set (given in a small
table of set, genes and the labels that should own them, or on the command line), the share of its molecules that
each label of a layer receives inside each ROI or box, with the share in the matching labels, a bar figure and its
caption file. `cartoagent_lite/sankey.py` draws a crosstab table as flows, the labels of one layer on the left and
those of the other on the right, one figure per region; it needs no punkst. cartoagent's `groups`, `--groups`,
`composition --gene-sets` and `sankey` use this same code. The skill is `compare-annotations`.

## What a label is, and what it sits next to

`cartoagent_lite/programs.py --dataset ... --model <model>` lists every label of a model with its share of the
counts and its top marker genes, and writes the marker genes of chosen labels, from the small tables the Dataset
publishes. `cartoagent_lite/hosts.py` says where a factor's signal sits: which other factors lead the hexagons that
hold it (from the model's hexagon file), and which factors carry the counts of given genes. Neither needs punkst.

`cartoagent_lite/coloc.py --dataset ... --model <model> --rois <regions>.geojson [--focus K]` asks whether two
labels sit next to each other more often than chance, region by region: labels in different 2 µm pixels within a
distance are counted against a null fitted inside windows, with soft and with hard labels, for disks and rings. It
writes the tables, a plain dot figure of all labels with its caption file, a settings file with every value used
and, with `--focus`, the calls for one label. cartoagent's `coloc`, `coloc calls`, `plot neighbours`, `hosts` and
`markers` (published table) use this same code. The skill is `characterize-programs`.

## Gradients along an axis

`cartoagent_lite/axis_profile.py --dataset ... --models <model>[,<cell model>-cell] --axis-file <axis>.geojson`
places the molecules near a line drawn through the tissue along it (position from the first vertex, distance from
the line, > 0 on the left of the direction of travel as CartoScope shows the tissue) and sums the labels and chosen
genes per bin: the profile tables, where each label's mass sits along the axis, the axis and its band as ROI files
to draw on a map, `--zones` as one ROI file per zone for `region_de.py` and `composition.py`, a plain figure with its
caption file and a settings file. The band and zone outlines are drawn with numpy (no shapely).
`cartoagent_lite/axis_trace.py options | pick` traces candidate axes through the hexagons of chosen factors and
writes the picked one as an axis file. cartoagent's `profile axis`, `profile axis-options`, `profile axis-pick` and
`plot profile` (its table helpers) use this same code. The skill is `gradient-profiles`.

## Naming all labels of a model

`cartoagent_lite/annotate_labels.py evidence --dataset ... --model <model> --organism <organism> --tissue "<tissue>"`
reads the model's published gene-by-label and marker tables and writes the evidence of every label (marker genes,
abundance, marker support, specificity) with the prompt an agent answers: cartloader's scheme for naming all labels
jointly (`annotate_scheme.py`, its prompt joint.v2). `annotate_labels.py apply <answer>.json` checks the answer
against the evidence (`annotate_review.py`) and writes the review and diff tables and a names table whose new rows
have the status `draft`; approved rows are never overwritten. `annotate_labels.py candidates` makes a list of
candidate labels for a tissue. No punkst, no molecules, no API call. cartoagent's `annotate evidence` and `annotate
apply` use this same code. The skill is `annotate-factors`. (The naming loop over regions and domains of a
tissue-domain run is `catalog.py`, `factor_catalog.py` and `annotview.py`, skill `spatial-annotation`.)

## The quick tissue-domain map

`cartoagent_lite/partition.py --dataset ... --model <model> --min-hex <N>` reads the hexagon file of a published
factor model (each hexagon once; no punkst) and cuts it into domains (connected hexagons with one leading factor
after a majority vote, above a size floor that the user gives, `--min-hex` or `--min-area-um2`) and classes (domains with a similar factor make-up). It writes the CartoScope
ROI file, a table per hexagon, the classes, the groups under the floor, a plain map with its caption file and a
settings file. The steps are those of `domains.py`; cartoagent's `domains partition` and `domains subfloor` use
this same code. The classes are not tested for stability: the three-layer map with its checks is the pipeline
(`tissue_domains.py`, on a server). The skill is `tissue-domains`.

## The Samples of a Multi-sample dataset

`cartoagent_lite/samples.py` compares the Samples of a Multi-sample dataset from small published tables, with no
punkst, in seconds. One Sample is one observation.

```bash
python3 cartoagent_lite/samples.py sheet --dataset <multi-sample dataset id> --out results/samples/sheet.tsv
python3 cartoagent_lite/samples.py abundance --dataset <multi-sample dataset id> --model <model> \
    --sheet results/samples/sheet.tsv --order <control>,<disease>
python3 cartoagent_lite/samples.py profile --dataset <multi-sample dataset id> --model <model>
```

`sheet` writes a first Sample sheet (one row per Sample; the condition is the disease field of the CartoStore
index): a draft to check. `abundance` gives, for each factor of a model fitted on all Samples together, its share
of every Sample's molecules, and compares the groups of the Sample sheet: the fold of the group medians, a
rank-sum permutation p, a false discovery rate over the factors, the smallest p the design can give, a figure with
one dot per Sample, its caption file and a settings file. `profile` shows how much of each factor each Sample has
and which Sample is most like it, to spot an odd one. `cartoagent_lite/sample_de.py` tests which genes differ
between two groups of Samples within each factor, with one region per Sample (punkst's
`multi-conditional-de-pixel`); its observations are grid units, not Samples. The tests written in Python are in one
file, `cartoagent_lite/stat_tests.py` (numpy only). cartoagent's `da samples`, `samples profile`, `plot da` and
`de samples` use this same code. The skill is `compare-conditions`.

## Regions

`cartoagent_lite/regions.py` finds compact structures or hot spots where chosen factors dominate, with numpy alone
(no scipy, no shapely): punkst reads every molecule of the Sample once, the target factors' share is smoothed on a
4 µm grid, and the dense patches become CartoScope ROI files, a table, a review figure and, with `--bookmark`, the
settings of a Bookmark file:

```bash
python3 cartoagent_lite/regions.py detect --dataset s3://<bucket>/<path>/catalog.yaml --model <model> --factors-list
python3 cartoagent_lite/regions.py detect --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --factors <K,K> --shape blob --name <name> --out-dir results/<what> --bookmark
```

The factors must be given; every other value has a starting value for the shape, and the run prints every value it
used. punkst reads the molecules (section *punkst*). cartoagent detects with this same code and passes its own
outline step. The skill is `define-regions`.

## Maps

`cartoagent_lite/maps.py` draws a pixel map of a region of a deployed Dataset: the factors of one model, or up to 4
genes. The region is an ROI file or a box in the Catalog's µm. punkst reads only the tiles the box needs and draws
the map; the script adds the ROI outline and a scale bar, and writes the map, a small file that says where it sits
on the tissue (`<png>.json`), a legend table, and the map with its legend as one picture.

```bash
python3 cartoagent_lite/maps.py factors \
    --dataset s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260615-sc/catalog.yaml \
    --model t12-f48 --box 900,4000,1100,4200 --factors 13 --others '#404040' --name factor13
python3 cartoagent_lite/maps.py genes \
    --dataset s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260615-sc/catalog.yaml \
    --genes PTPRC,CD3E --roi data/examples/igan_infiltrates/infiltrates.geojson --scale 2 --density-background
```

The first shows where factor 13 of the 48-factor model is in a 200 µm box, every other factor in dark grey. The
second draws two genes over every molecule in grey, one map per region of the ROI file. Results go to
`results/maps/`, working files to `work/`. cartoagent's `draw factors` and `draw genes` use the same pixel grid,
outline, scale bar and punkst commands, so the same box and scale give the same image in both. Not drawn here yet:
a whole Sample, hexagons, single molecules, panels and turned maps. The skill is `spatial-maps`.

`cartoagent_lite/overlay.py` stacks several layers in one picture: an image of the tissue (DAPI, H&E), factors,
genes, cell boundaries and ROI outlines. `--layer` is given once per layer, the bottom layer first.

```bash
python3 cartoagent_lite/overlay.py \
    --dataset s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260615-sc/catalog.yaml \
    --box 900,4000,1100,4200 --layer dapi --layer cells --layer genes:PTPRC+CD3E --name dapi-cells-genes
```

This draws the DAPI image, the cell boundaries over it and two genes as dots on top. Images keep the colours of
their tiles; punkst draws the factors and the genes; cell boundaries are read in Python. Auto mode (the default)
chooses opacity, line and dot styles and gene colours, and changes a factor colour that is too close to a stain.
It writes the stack (`<name>.overlay.png`, with `<png>.json`), a figure with the legend and a scale bar, a legend
table, and the caption as a separate Markdown file (`<name>.overlay.caption.md`).

Two more layers need no punkst: `hexagons:<model>` (the model's hexagons, each filled with the colour of its top
factor) and `cells,fill=cluster` (cells filled with the colour of their cluster). `--from` draws the view of a
Bookmark, as a Bookmark file or its settings file: the layers, colours, ROIs and area that CartoScope would show.

```bash
python3 cartoagent_lite/overlay.py --from data/examples/igan_infiltrates.bookmark.yaml --name infiltrates
```

## Cell outlines and hexagons

`cartoagent_lite/pmtiles_read.py` reads the polygon files of a deployed Dataset (cell outlines, the hexagons of a
factor model) with Python and numpy alone, over https, and only the tiles a region needs.

```bash
python3 cartoagent_lite/pmtiles_read.py show \
    s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260615-sc/xeniumranger-boundaries.pmtiles
python3 cartoagent_lite/pmtiles_read.py polygons \
    s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260615-sc/xeniumranger-boundaries.pmtiles \
    --box 700,3700,1200,4200 --out cells.tsv
```

The first prints what the file holds: its zoom levels, its bounds in µm and its attribute names. The second writes
one row per cell outline that touches the box, with its vertices. The table has the same bytes as the one
`pmpoint export-polygon --write-vertices` writes (`tests/test_pmtiles_vs_pmpoint.py` compares the two where pmpoint
is installed). In Python, `cells()` gives one outline per cell and `hexagons()` one row per hexagon.
`xr_boundaries.py` (skill `cartoscope-xr-segmentation`) reads the cell outlines with it, and `domains.py` (the domain
partition, `docs/domain_partition.md`) the hexagon table.

## Molecules inside ROIs

`roi_annotate.py` (the factor composition and the gene counts of each ROI) and `conditional.py` (the genes each
factor accounts for inside an ROI; skill `cartoscope-annotate-roi`) read the molecules of the Dataset's
`genes_all.pmtiles` around the ROIs with punkst and count them in Python.

punkst v0.1.5 or newer is used. Where no working punkst can be had (the release has no build for this machine, the
download fails, or the punkst found is older or does not run), the scripts that only need the molecules of a small
region read them with Python instead (`cartoagent_lite/molecules.py`, `pmtiles_read.molecule_table`): `roi_annotate.py`,
`conditional.py`, `composition.py`, `crosstab.py`, `marker_shares.py`, `coloc.py`, `axis_profile.py` and
`region_names.py --genes molecules`. One line of the log says that the slower Python reader is used and why. It
keeps the molecules punkst keeps (punkst cuts a region on a 0.1 µm grid and counts a molecule on the outline as
inside; the Python reader follows the same rule), so the results are the same. A path given with `--punkst` that is
not a program is still a stop. The scripts that need punkst to draw a map or to run a test (`maps.py`, `overlay.py`,
`regions.py`, `region_de.py`, `sample_de.py`, `dotplot.py --rois`) stop with one sentence, as before.

No script calls pmpoint any more. The old option `--pmpoint-bin` is accepted and ignored with a note, and a molecule
table kept with `--transcript-cache` by an earlier version is still read. The counts are those of the pmpoint days
except for molecules within 0.01 µm of an ROI outline: pmpoint wrote every y 0.0093 µm too far south.
`scripts/compare_roi_annotation.py` prints the differences per ROI where a pmpoint is given.

## punkst

punkst is the one program outside Python that the scripts may need: it reads the molecules of a Dataset over https
and draws maps. The skills `define-regions`, `spatial-maps` and `marker-dotplot` (inside ROIs) need it, and
`cartoscope-annotate-roi` uses it for its counts inside ROIs. A script
looks for it in this order (`cartoagent_lite/punkst_run.py`):

1. the option `--punkst PATH`;
2. the variable `CARTOAGENT_PUNKST` (cartoagent reads the same name; the older `CARTOAGENT_LITE_PUNKST` is still
   read after it);
3. an earlier download of this release in the working folder, `<work>/punkst/bin/punkst`;
4. `punkst` on `PATH`;
5. a download: the release build for this machine, fetched into `<work>/punkst/` and used only when it matches the
   release's `SHA256SUMS` (`<work>/punkst/RELEASE.txt` then says which release and file it is);
6. when the release has no build for this machine, a script that needs punkst to draw or to test stops with one
   sentence (install punkst and set `CARTOAGENT_PUNKST` to it), and a script that only counts the molecules of
   regions reads them with Python (*Molecules inside ROIs*, above).

The download is [punkst v0.1.5](https://github.com/Yichen-Si/punkst/releases/tag/v0.1.5) (2026-12-02). It reads
files over https behind a proxy (it uses the certificate bundle named by `SSL_CERT_FILE` or `CURL_CA_BUNDLE`, and
says why a read failed; since v0.1.4). punkst v0.1.5 or newer is needed: a script stops with one sentence when the
punkst it found is older. It has builds for Linux x86_64 (glibc 2.17 or newer) and for
macOS (arm64 and x86_64); on Windows punkst must be installed. A
release that adds files named `punkst-<version>-macos-arm64.tar.gz` or `punkst-<version>-windows-x86_64.zip` is
used with no change of the code. To use another release, set `CARTOAGENT_LITE_PUNKST_RELEASE` to the web folder of
its files (the release's download address, such as
`https://github.com/Yichen-Si/punkst/releases/download/<tag>`).

punkst has no version option, so a script asks the punkst it found for the sub-commands it needs and stops with
one sentence when one is missing ("too old"). Inside cartoagent nothing is ever downloaded: cartoagent looks for
punkst in `CARTOAGENT_PUNKST`, then in its checkout (`extern/punkst/bin/punkst`), then on `PATH`, and stops when
there is none.

## How it relates to cartoagent

[cartoagent](https://github.com/seqscope/cartoagent) is the installed package, for a laptop or an HPC server. It holds
cartoagent-lite as a git submodule and adds model fits, pipelines, Runbooks, notebooks and reports. A skill both
packages have is kept once, here; cartoagent copies it and adds its own commands page.

## Licence and author

MIT (`LICENSE`), the same licence as cartoagent. Primary author: ChangHee Lee.
