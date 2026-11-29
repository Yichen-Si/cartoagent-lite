# Runbook — tree regions in place of the peel

**When to use.** A slide already has a finished tissue-domain run (`runbooks/tissue_domains.md`, the PR #36
pipeline, called **arm A** or the **pr36 arm** here; the step view's manifest and pages name this arm `pr36`
after the pull request that introduced the pipeline). You want a second set of tissue regions cut from a
mixture tree of the same domain-seed fits (the kit's K = `k` seeds, default 24), carried through the same
coarse, thin and home stages with the same fine model, so the two region maps can be compared step by step. Code: `cartoagent_lite/tree_regions.py` (the tree,
the λ path and the class cut), `cartoagent_lite/tree_route.py` (the tree arm beside arm A), `cartoagent_lite/qc_checks.py`
(mask, gene and seed checks) and `cartoagent_lite/stepview.py` (the static step view). Tests: `tests/test_tree_regions.py`,
`tests/test_tree_route.py`, `tests/test_qc_checks.py` and `tests/test_stepview.py`, all synthetic.

## The two arms, and where they meet

| Step | pr36 arm (`tissue_domains run`) | tree arm (`tree_route run`) |
|---|---|---|
| 1 | sections | sections (the same rule, recomputed in the tree arm's own `out`) |
| 2 | kit: domains, gap-rule cut, classes | tree λ: per-section Ward tree on the domain seeds' consensus, pruned along the λ grid |
| 3 | peel: two draws, draw of record | harmonize: regions across sections into classes at the class cut |
| 4 | **region map**: the record draw's stable beds | **region map**: the chosen λ's classes (`tree/tree_<lam>_rows.npz`, `_beds.tsv`) |
| 5 | coarse | coarse |
| 6 | thin | thin |
| 7 | home | home |

The arms meet at the region map. From there on the code is the same: the tree arm hands its region files to
`tissue_domains` through the config key `regions` (`{"rows": npz, "beds": tsv}`), and the peel does not
run. The tree arm also copies arm A's kit (`kit` = arm A's `kit/` directory), so the coarse stage joins the
same kit rows in both arms.

## Settings

Every value in this table is the **pup's** (`pup_xenium5k`) value of a declared-profile key (`data/profiles/<name>/`,
`docs/profiles.md`; the Where column names it); `mosta_stereoseq` declares the same values as INHERITED (not
validated on MOSTA). `tree_route` / `tree_regions` take `--profile NAME|PATH`; arm A's config must name its `"profile"` too (its config is
loaded first, and a config without one refuses every default it leaves out), and it must be the same profile; **no profile**: the tree refuses (`ProfileRequired` naming the key) and the technical-factor
detector reports UNMEASURED (no gene names), never "none found". A flag given on the command line wins. The tree key
folds in the profile values the tree reads (`tree_route.profile_values`), so a tree built before 2026-10-28 reads as stale.

| Setting | Value | Where |
|---|---|---|
| Hexagon lattice | the lattice the domain-seed fits were run on | `lattice_um`, `units_per_um` in the arm config |
| Domain seeds | K = `k` (default the profile's `kit.k_dom`, pup 24), seeds 1–3 (the kit's seeds; seed 1 is the reference the other seeds are aligned to) | config `seeds` and `k`, `tree_route --models` (the seed models, in the seeds' order) |
| Fine model | the arm's own fine fit, unchanged; fitting it is out of scope here | config `fine`; extra seeds for seed stability only |
| Seed alignment | each seed's factors matched to seed 1's; every match's profile cosine and posterior r is written to `tree_report.json`, factors under 0.8 are logged, and a seed whose median is under 0.6 is refused (for example `--models` in another order than the seeds) | profile `tree_regions.align_min` (0.8), `align_refuse` (0.6), INHERITED |
| λ grid | `numpy.logspace(1, 7, 19)`, in µm² × squared Hellinger per region. Where a section becomes one region depends on its area and heterogeneity: read `lambda_path.tsv` (`regions`) | profile `tree_regions.lams_logspace` ([1, 7, 19], INHERITED) |
| λ choice | the coarsest λ that gives ≥ `--min-classes` classes with a clean cut. The default 40 is a starting value, not derived from the slide: set it to the number of classes the slide should resolve. A slide with fewer tissues needs a lower value, and `choose_lambda` refuses rather than picking a cut below it. Or aim at a region count: `--target-classes N` takes the clean-cut λ whose class count is nearest N on a log scale (a tie goes to the coarser λ), searching only the coarse branch: from the λ with the most classes toward coarser λ, up to the λ with the fewest classes on that side (small wiggles in between are kept). Finer than that peak, the class cut merges the many small regions back into fewer classes; far coarse, leftover pieces can become their own classes and the count climbs again. The same count there is a different, unstable kind of cut. Grid steps are about 2.2-fold in λ, so the count lands near N, not on it; `lambda_path.tsv` lists what every λ gives, and the log prints the target and the count reached | `--lam auto` with `--min-classes` (default the profile's `tree_regions.min_classes`, pup 40, INHERITED) or `--target-classes N`; a numeric `--lam` must be on the grid |
| Class cut | the higher of the own-section gap cut (PR #36's rule) and the cross-section gap cut; when only one finds a cut, that one. `lambda_path.tsv` records which rule set the cut (`rule`), both cuts and both band counts | `tree_regions.class_cut` (the gap rule's profile `kit.band`, `band_min`, `gap_ratio`, `gap_sides_frac`) |
| Region minimum | 2,500 µm² (smaller regions get no class) | profile `tree_regions.min_region_um2` (INHERITED) |
| Sections in the tree | sections with < 50 in-tissue rows are skipped and listed in `tree_report.json` (in tissue: profile `peel.dense_frac`) | profile `tree_regions.min_section_rows` (INHERITED) |
| Technical factors | a domain-seed factor is excluded from the consensus when ≥ 6 of its top 10 genes match `--tech-regex` (default `^(Rp[ls]|RP[LS]|mt-|MT-)`) or are named in `--tech-extra` (default the reference artefact gene `Gm42418`, a mouse symbol), AND one section holds ≥ half of its usage and the factor is concentrated there 1.5-fold (that section's usage share ≥ 1.5 × its row share, or the usage elsewhere ≤ the rows elsewhere / 1.5), so a factor used evenly by two sections is kept. Every factor with enough technical genes is listed in `tree_report.json` `technical_candidates` with its per-section usage | `--keep-technical` turns it off; `--tech-regex`, `--tech-extra` on both CLIs; profile `tree_regions.tech_genes`, `tech_extra`, `tech_top` (10), `tech_min_hits` (6), `tech_section_share` (0.5), `tech_section_enrich` (1.5), INHERITED. Neither regex nor genes declared or given: UNMEASURED (`technical_status` in `tree_report.json`) |
| Tissue mask | a count floor you choose at the slide's count valley (the dip in the molecules-per-hexagon histogram; `sections.count_valley` on the molecules-per-hexagon array — the rule behind `sections detect --min-count-auto` — suggests one, which you still confirm against the histogram), dilated by 2 hexagons on the hexagon graph, largest connected piece | `qc_checks mask --floor N --profile P` (hops: profile `qc_checks.mask_dilate_hex` 2; largest piece: `mask_largest_piece`) |
| Candidate blacklist | genes whose per-hex share co-varies with the reference artefact gene at r ≥ the floor (0.2, raised to the largest positive r of the `--controls` genes + 0.1 when controls are given (anti-correlated controls don't count); the run's floor is the `r_floor` column), beats the proliferation set by ≥ 0.1, and is richer off tissue than on it; **report-only until a person rules on it**. `assessable` False (e.g. no bare chip on a tissue-cut slide) means not tested, not cleared; `lawn_only` marks lawn-rich genes that don't track the reference. The defaults are mouse symbols (`Gm42418`; Mki67, Top2a, Cenpf): on another species pass `--reference` and `--proliferation` | `qc_checks artefact --query …` (no default query list); `--controls`, `--r-art-min`, `--r-margin`, `--smooth-um`, `--min-class-hex`, `--lawn-min-counts`; profile `qc_checks.artefact_*` (reference / proliferation genes INHERITED on the pup, DECLARED on MOSTA; r bars DRAFT on MOSTA). No gene list declared or given: the check reports UNMEASURED, never "no candidate" |
| Nuclear pile-up (optional) | anchor Malat1, contrast Actb (mouse symbols: `--anchor`, `--contrast` elsewhere), shift search ±30 µm in 3 µm steps, given a DAPI array | `qc_checks nuclear`; profile `qc_checks.nuclear_*` (INHERITED); no contrast gene: UNMEASURED |
| Seed stability | a kept program is stable when it is kept in ≥ 2 of 3 fine-model seeds at partner cosine ≥ 0.8 | `qc_checks seeds`, the step view's `fine_seeds`; profile `qc_checks.seeds_min` (2), `program_cos_min` (0.8), INHERITED |
| Cross-dataset program match | cosine ≥ 0.8 on shared genes (the page's slider starts there) | manifest `options.cos_min` |

A ruled blacklist enters a new fit through a training feature subset
(`qc_checks features --regex R --drop g1 g2 … --out fit_features.tsv`, then config `fit_features`). Never
edit the hex build's own `features` file: the kit and the census index genes by it.

## Public datasets

The method was exercised on public data from these sources: CNGB MOSTA (Stereo-seq mouse embryo sections),
the public CartoStore catalog, and 10x Genomics public datasets. Fetch each from its source and prepare it
with the punkst prep of `runbooks/multispecies_ficture.md`.

## Running the tree arm beside existing pr36 outputs

Run this on the machine that holds arm A's finished run, or after copying there, with the same relative
layout, arm A's config `armA.json`, its `out` directory (with `kit/`), the hex file and features, the domain
seeds' results and their **models**, and the fine fit: `tree_route` opens arm A's config and needs every one
of these files on the local filesystem. (The step view's `external` key is only for showing a step whose
outputs live elsewhere; it does not let the tree arm run without them.) Use the same config, the same fine
model and the shared kit.

1. Check arm A: `python -m cartoagent_lite.tissue_domains dry-run --config armA.json`. Its kit stage must be done
   (otherwise the tree arm builds its own kit and logs it).
2. Run the tree arm:
   ```
   python -m cartoagent_lite.tree_route run --config armA.json --models k24_s1.model.tsv k24_s2.model.tsv k24_s3.model.tsv \
       --profile pup_xenium5k [--lam auto] [--min-classes N | --target-classes N] [--until home]
   ```
   This writes `<arm A out>_tree/`: `config.json` (the tree arm's config, with `regions` filled in), `tree/`
   (the tree directory and its `STAGE.json`), the usual stage directories, and `TREE_ARM.json`. It ends at home.
   A second call skips every finished stage. A changed input refuses, as in `tissue_domains`.
3. For seed stability, run the same command once more per extra fine-model seed. Keep the same `--models`
   and λ, and swap the fine fit: `--fine-results <seed s results> --fine-model <seed s model> --fine-seed s`.
   Each run writes its own `<arm A out>_tree_fine<s>/`. List seed 1 (the arm's own fine model and its
   `home/`) and each extra seed's model and `home/` in the manifest's `fine_seeds`.
4. Write a step-view manifest (below) and build the page:
   ```
   python -m cartoagent_lite.stepview build --manifest stepview.json --out stepview/
   ```
   Open `stepview/index.html` straight from disk. It needs no server and no network.

Read the tree arm's `tree/tree_report.json` before reading anything downstream. It records the chosen λ and
which rule set its cut (`cut_rule`), the excluded technical factors and every candidate's per-section usage,
the seed alignment with each match's cosine and r, and the skipped sections.

## The step-view manifest

```json
{"title": "…",
 "options": {"cos_min": 0.8, "max_points": 200000},
 "datasets": [{"id": "…", "label": "…", "species": "…", "platform": "…",
               "lattice_um": 18, "units_per_um": 1,
               "frame": "raw coordinates, no rotation",
               "fine_model": {"results": "…results.tsv", "model": "…model.tsv", "label": "fine K=<K> seed 1"},
               "fine_seeds": [{"model": "…seed1.model.tsv", "home": "…_tree/home"},
                              {"model": "…seed2.model.tsv", "home": "…_tree_fine2/home"}],
               "arms": {"pr36": {"config": "armA.json"}, "tree": {"config": "…_tree/config.json"}},
               "external": {"pr36.home": "where it lives, if not on this machine"}}]}
```

- Paths are relative to the manifest. `id` names `data/<id>.js` (letters, digits, `_` and `-`).
- `fine_seeds` is optional. When present it is ≥ 2 entries with seed 1 first, and seed 1's model must be
  `fine_model.model`: seed 1 names the programs.
- `arms` holds one or both arms. The view reads each arm config as JSON (`out`, `name`, `hex`, `features`,
  `fine`). It needs the hex file and features only for class genes and region profiles.
- `external` keys are `<arm>.<step>` with a step of that arm. Use it for a step whose outputs are held
  elsewhere. Unknown keys refuse, and every manifest problem is reported in one error.

## Reading the step view

- **Step matrix.** One row per (arm, step), one column per dataset. Each cell shows a status, one number with
  its unit, and (on hover) the file the number came from.
  - Statuses: `present`, `not run` (no directory), `external-only` (listed in `external`, nothing local),
    `not applicable` (no such arm, or a step the arm does not have) and `failed`. A step is `failed` when it has
    `.BUILDING.json` but no `STAGE.json`, when the kit has no cut (NO-CLEAN-CUT), or when the harmonize status
    is not `cut …`.
  - Numbers: sections → sections; kit → cut and classes; peel → the record draw's stable share; region map →
    regions; tree λ → the chosen λ and its regions; harmonize → classes and cut; coarse → coarse domains;
    thin → admitted units; home → kept programs.
- **Arm vs arm** (one dataset).
  - The maps: both region maps on the hex rows, in raw coordinates, with the frame label; above
    `max_points` a fixed-seed subset is drawn and the panel says so.
  - The agreement numbers, each with a noise floor beside it. Numbers: ARI and Rand over the hexagons both
    arms assign, the symmetric best Jaccard and its coverage. Floors: pr36 = draw1 vs draw2 stable beds; tree =
    the chosen λ vs its finer grid neighbour. An arm difference at or under its floor is not a difference
    between the arms. ARI and Rand are blank, with the reason shown, when fewer than 2 hexagons are assigned
    by both or one side holds a single class there; the tree floor is absent, with the reason, when the finer
    neighbour has no clean cut.
  - The beds × classes contingency.
  - Kept programs by tier: by factor id when both arms share the fine model, else through program-match
    pairs.
  - An UNDERPOWERED banner when either arm's `home/STATUS.json` calibration says so. Those verdicts are
    descriptive.
- **Class popup.** Click a map. The popup shows the class's hexagons, its top fine-model programs (from
  `home/region_composition.tsv`, model named), the tree class's consensus factors (labelled with the domain
  seeds' K from `tree_report.json`), and its top
  background-subtracted genes.
- **Cross-dataset.**
  - Program matrix: per dataset pair, the shared-gene count and the matched pairs at the slider's cosine.
    It counts seed-stable programs only, for a dataset with `fine_seeds`.
  - "Not comparable" (species differ, or no shared gene) is styled apart from "no match" (no pair at or
    above the threshold). They mean different things.
  - The region table pairs classes by sqrt gene-share cosine on shared genes (Hungarian partners).

## The annotation view

`cartoagent_lite/annotview.py` builds one static page per output directory for naming the tree arm's regions and the
fine domains inside them. Each dataset gets one JSON file, loaded when picked. Test: `tests/test_annotview.py`
(synthetic).

1. Build one dataset (repeat with another `--name` into the same `--out` to add datasets; `manifest.json`
   lists them):
   ```
   python -m cartoagent_lite.annotview build --run-dir <arm A out>_tree --tree-rows <arm A out>_tree/tree/tree_<lam>_rows.npz \
       --hex hex.txt --meta hex.json --seed-results k24_s1.results.tsv k24_s2.results.tsv k24_s3.results.tsv \
       --seed-models k24_s1.model.tsv k24_s2.model.tsv k24_s3.model.tsv --fine-results fine.results.tsv \
       --fine-model fine.model.tsv --out annot/ --name <name> --profile pup_xenium5k [--label "<picker text>"] \
       [--peel-rows <draw>/peel_<name>_rows.npz --peel-beds <draw>/peel_<name>_beds.tsv] \
       [--layer <layer>=<rows.npz>[,<beds.tsv>] ...] [--allu-order alluorder.json] [--k-top 12]
   ```
   `--layer` adds another region layer of the same hex build (another λ cut's `tree_<lam>_rows.npz`, another
   method's rows file), repeatable; with a beds file only its stable, non-RESIDUE beds are regions, as for the
   peel. Each layer gets its own evidence and its own label kind `region_<layer>`. Layers keep their order:
   `tree`, the `--layer` layers as given, then `peel`; that is the alluvial's column order (step 5). A layer
   name of digits only refuses: the page's JSON would list it ahead of `tree`. A beds file
   with a `round` column (`cartoagent_lite.peel` writes one) also gives the layer its rounds, for the rounds view.
   Adding or removing a layer changes `build` (below), so add the layers before labelling; a labels file of the
   old build must be moved aside and its labels merged back with `merge`.
   It writes `<name>.json`, `labels_<name>.json`, `annotate.html` and `manifest.json` into `--out`. The run
   directory must hold `sections/sections.npz`, `thin/thin_units.tsv`, `thin/thin_assignments.tsv.gz` and
   `home/home_verdicts.tsv`, and `tree_report.json` must sit beside the `--tree-rows` file. The technical
   factors are the report's `excluded_factors`, never recomputed, so the page's composition is the one the
   regions were cut on, whatever `--tech-regex` or `--keep-technical` the tree arm ran with. Without
   `home/large_domains.tsv.gz` there are no rescued domains, and the log says so. Every rows file, results
   file, assignment and large-domain row is joined to the hex rows by coordinate. The build refuses when fewer
   than 99 % of them land on a hex row. Every check runs before the first file is written, so a refused build
   leaves the directory as it was.
2. Open it. The page fetches its own JSON files, so serve the directory:
   `python -m cartoagent_lite.annotview serve --out annot/ [--port 8765]`, then open `http://127.0.0.1:8765/annotate.html`.
   This server also saves your notes into `annot/notes_<name>.json` (loopback only; a non-loopback `--host`
   refuses). A plain `python3 -m http.server` shows the page too, but then notes stay in the browser. The page
   needs no other network access and no library.
   Deep links: `#<name>` opens a dataset, `#<name>:<hexagon row>` opens it with that hexagon selected, and
   `@<view>` picks the view (`both`, `regions`, `fine`, `prog`, `label`), as in `#<name>:1234@fine`.
3. Navigate and click. A trackpad pinch or mouse wheel zooms at the cursor, two-finger scroll or drag pans, double-click zooms in, ⤢ fits. The left panel
   (whole map: regions grouped by label, layer notes) and the right panel (the selection) fold from the header.
   *Click selects* sets what a click picks: the fine domain under the cursor when there is one, else the region
   (default; in the *regions only* view always the region), the region, or the fine domain; Shift-click always picks the region, and the selection panel has buttons to
   switch. A region mostly covered by fine domains is selectable this way. Hexagons with no region (grey)
   say why. The right panel shows the hexagon's fine domain, if it has one, and its region with the evidence:
   - the region's hexagons and sections, its region-specific genes (sqrt share minus the in-tissue
     background, detected and enriched genes only), its top consensus factors with their specific genes, and
     its fine-program mix;
   - for a fine domain, its kind: `small` is a thin unit of a program kept in the fine tier, and `rescued` is
     a rescued large domain of a program kept in the large tier. A non-rescued large domain is part of a region.
     It is never shown as a fine domain.
   Above the evidence, the annotation card shows the selected region, fine domain or program (or a factor
   or program picked with *annotate*): its label history, one row per merged pass with that pass's evidence
   as the reasoning, any independent checks apart from the passes, and your notes (a label and a comment). Notes save as you type, into the browser and, under `annotview serve`, into
   `notes_<name>.json`; the line under them says where they went. *Export my notes* writes a file too.
4. Merge a label file, the exported notes or the notes file itself as a pass:
   ```
   python -m cartoagent_lite.annotview merge --out annot/ --name <name> --labels notes_<name>.json --pass 1
   ```
   `--independent` records the file as an independent check (an annotator that saw none of the passes): it is
   kept under `checks` and the current label does not change.
5. Compare layers. With two or more layers, *Compare with* (header) picks a layer B to set against the
   *Regions* layer A. The map then shows region borders only: blue where only A has a border, orange where only
   B has one, the ink colour where both do. A map click selects the A region; its footprint is filled by B's
   classes, and the selection panel shows its B partners (hexagons, share of the A region, share of the B
   class, mutual or one-way best match), an alluvial of where it goes and what else feeds those B classes, and
   its fine-program composition beside its top partners' (each on its own footprint, so a difference mixes
   program content with moved borders). The *Compare A vs B* card (left) gives the adjusted Rand index over the
   hexagons in a region in both, the share in a region in only one, the mutual best pairs, a nesting line (classes
   lying at least 95 % inside one class of the other layer: a finer cut nested in a coarser one scores high on
   its side), and a contingency heatmap (rows A, columns B, the 150 largest classes per side; hover a cell for
   its counts, click it to select that overlap). When A or B has rounds, the card also draws them: one bar per
   round, one segment per kept bed, ×n for the unstable attempts dropped. A bed the peel merged into another
   (its rows moved to the surviving bed) is a pale sliver with no hexagons of its own; its tooltip names the
   surviving bed, a click selects that bed, and the count under the bar adds it as `+n`. Overlap is not correctness: a clean
   split of one A region into two B regions shows as two partners, not as an error.
   Below the map, the whole-map alluvial has one column per ticked layer (a class = a bar, a ribbon = the
   hexagons two neighbouring columns share; only hexagons in a region in every ticked layer count). *Order*
   chooses the vertical order of the classes: by size, by barycentre sweeps (an initial forward sweep from the
   size order, then eight alternating sweeps; the fewest crossings kept), or, when a precomputed ordering is
   listed, that ordering alone or as the start of the eight alternating sweeps. The caption gives the weighted crossing score (two hexagon groups that swap order between neighbouring
   columns cross; each crossing counts the product of their sizes) beside the size order's. *Colour each class
   by its best match in the first column* colours every class like the first-column class it overlaps most.
   Ribbons under 0.05 % of the counted hexagons are not drawn and the caption states their share. The crossing
   score, the best-match colouring and the precomputed ordering follow wompwomp (Rich, Oakes & Pachter,
   "Optimizing alluvial plots", arXiv:2509.03761; github.com/pachterlab/wompwomp, MIT License); the page
   reimplements them and needs no R.
   Every class number or bar in both alluvials, a B class in the partner table, a heatmap cell, a bed in the
   rounds view and a fine domain listed in a region's evidence select that item as a map click would (highlight,
   evidence, annotation card); a class of a layer other than A shows that layer's evidence and annotates under
   its own `region_<layer>`. The next map click returns to layer A.
6. A precomputed alluvial ordering (for example wompwomp's TSP or NeighborNet ordering, run outside the page)
   is a file `{"layers": [layer, ...], "order": {layer: [region id, ...]}, "method": "<text>"}`:
   ```
   python -m cartoagent_lite.annotview order --out annot/ --name <name> --file alluorder.json
   ```
   (or `--allu-order` at build). It must name at least two layers of the build, in the build's layer order (the
   page's columns always follow it; a subset such as `["tree", "peel"]` is fine), and only their region ids,
   without repeats; it is written as `alluorder_<name>.json` and listed in the manifest entry, and the page
   reads it only then. The page uses it when the ticked layers are exactly its `layers`; with other layers
   ticked, the precomputed choices fall back and the caption says so. Classes it leaves out follow by size. A
   listed file that is not valid JSON leaves the page working, with a warning in the status line. A rebuild
   keeps the listing only while the file still checks against the new build.
7. ROIs. The *ROI overlay* card loads any GeoJSON file of Polygon / MultiPolygon features in the page's frame
   (raw hexagon coordinates), draws the outlines over the map and lists, per ROI, its hexagons and the
   *Regions* layer region holding most of them (click a row to highlight it). To export a layer's regions as
   ROIs:
   ```
   python -m cartoagent_lite.hex_outline --view annot/ --name <name> --layer tree [--simplify 1.0]
   ```
   It writes `annot/rois_<name>_<layer>.geojson` (exact outlines on the hexagon lattice, fitted per section; one
   feature per region, titled `<layer>_<id>`) and, with `--simplify k`, a Douglas-Peucker copy at k pitches,
   `rois_<name>_<layer>_s<k>.geojson`. Loading the exact file back gives every region's hexagons to its own ROI.
   Both stay in the raw frame: a CartoScope ROI needs the dataset's CartoScope frame, and that transform is a
   separate step.

**Label file.** `labels_<name>.json` is `{"name", "build", "labels": {kind: {id: entry}}}`. The kinds are
`region_tree` (and `region_peel` with a peel layer, `region_<layer>` per `--layer`), `factor` (domain-seed consensus factor), `program`
(fine program) and `domain` (fine domain). An entry holds `label`, `confidence`, `evidence`, `pass`, `prev`
(the label it replaced), `history` (every merged pass, oldest first: `pass`, `label`, `confidence`,
`evidence`), and `checks` (independent checks, same fields). A file to merge is the page's export
(`{"name", "build", "labels": {kind: {id: "label"}}, "notes"}`), a notes file, or a bare `{kind: {id:
"label" | {"label", "confidence", "evidence"}}}`. `merge` refuses unknown kinds, unknown ids, empty labels and
another name or build, and then writes nothing. A dataset name may not be `manifest` or start with `labels_`,
`notes_` or `alluorder_`: `<name>.json` would overwrite the manifest or another dataset's labels, notes or
ordering file.

**Notes file.** `notes_<name>.json` is `{"name", "build", "notes": {kind: {id: {"label", "comment", "t"}}}}`,
`t` the time of the edit in ISO 8601 with a time (`Z` or an offset; none means UTC). The server merges each save
per entry, the later `t` winning as a UTC time, so two open tabs do not undo each other; it refuses another build,
unknown kinds or ids, a `t` that is not a date and time, and malformed entries, and answers only requests whose
`Host` is a loopback name with its port (a page that rebinds its domain to 127.0.0.1 gets 403). The page merges
the file with its browser copy the same way when it opens.

`build` is a hash of the region layers, the fine domains, the top program per hexagon, the excluded technical
factors and the contents of seed 1's model and the fine model, which fix what a factor or program id means. A
rebuild with the same inputs keeps the labels. A rebuild that changes any of these refuses while the old
labels file holds a label, a pass history or an independent check, because the ids would then point at other regions, factors or programs. Nothing is
written then: the old `<name>.json` still resolves the old labels. Move the labels file aside as a record and
rebuild.

**Labels are provisional evidence.** A label typed on the page or merged from a pass records what a person or
a reviewer read from the evidence at the time. It is not a call that a region is a tissue or that a fine domain is a cell type. A home calibration of `UNDERPOWERED` or `MISCALIBRATED` is
shown as a warning in the header. Under `UNDERPOWERED` the kept programs, and so the fine domains, are
descriptive. `MISCALIBRATED` is worse: a negative control was called 'program supported' (GENUINE on a pre-v1 run), so the labels that chose the
kept programs, and the fine domains built from them, cannot be relied on.

## Known behaviour

- **A tree class under the kit's area floor makes no coarse domain.** The coarse stage keeps components of one
  region at or above the kit floor (PR #36 behaviour). A fine tree cut can therefore have more classes than
  coarse domains. `tissue_domains dry-run` warns about it.
- The tree arm recomputes its sections and copies arm A's kit into its own `out`. A rebuilt arm A kit
  changes the copied kit's key, so the tree arm's kit stage and everything after it go stale and refuse.
  Remove the tree arm's directory and rerun it.
- The tree stage's key covers its options (`tech_regex`, `tech_extra` among them), so a tree-arm directory
  built before an option changed goes stale and refuses. Remove it and rerun.
- `lambda_path.tsv` writes λ with six significant digits; file names carry λ with no decimals
  (`tree_regions.lam_tag`). Find files by the tag, not by string-matching the TSV.

## Failure catalogue

| Symptom | Cause | Fix |
|---|---|---|
| `choose_lambda` ValueError listing every λ row | no λ reaches `--min-classes` with a clean cut | read the rows. Lower `--min-classes` only with a reason, or pick a grid λ with `--lam` |
| harmonize `too many regions (N)` at a fine λ | more regions than the profile's `tree_regions.maxreg` (pup 15,000) to class | expected at the fine end of the grid. The chosen λ must not be such a row |
| harmonize `no clean cut` | fewer than `kit.band_min` (pup 20) regions reach the gap rule's band, or no admissible gap | a coarser λ, or the slide holds too few regions for a class cut |
| a seed refused: hex rows "have no result row (> 1%)" | the seed fit and the hex file are not the same lattice | refit on this hex build |
| `regions` refusal naming a missing row count | an in-tissue-only rows file | region rows cover every hex row, in hex-file order |
| `--only peel` refused | regions replace the peel | run without `--only peel`, or drop `regions` |
| a technical factor survives | the regex does not match the platform's gene names, or its usage is spread evenly over the sections | pass `--tech-regex` / `--tech-extra` (both CLIs). Check `excluded_factors` and `technical_candidates` in `tree_report.json` |
| a seed refused: "its factors do not match seed 1's" | `--models` not in the order of the seeds' results, or a model from another fit | give the models in the seeds' order. `seed_alignment` in `tree_report.json` lists every match's cosine and r |
| `regions` refusal: rows "in another order" | a rows file with every hex row, but permuted | write the rows in hex-file order (row i = hex row i) |
| mask refused: "one count group" | the counts show no valley | no mask. Run on the whole slide and say so |
| step view: `failed` with `unfinished build` | a stage died mid-build | read its log. Remove that directory and rerun the arm |
| step view: data file over 20 MB refuses | too many map points | lower `options.max_points`. The subset is recorded on the page |

## What this does not establish

- That a tree class is a tissue. Classes are regions harmonized across sections at a profile-similarity cut.
  A person names them, with the popup's programs and genes beside them.
- That one arm is right. Agreement above both noise floors says the arms find the same partition. Agreement
  under them says nothing about which arm is better.
- That a candidate blacklist gene is an artefact. The correlation check proposes. A gene enters `drop` only
  after a person rules on it.
- That a matched program across datasets is the same biology. A cosine on shared genes can match programs
  that differ outside the shared panel. A "not comparable" pair was not tested at all.
- Seed stability beyond the fine-model seeds that were run. A program kept in 2 of 3 seeds may still be
  missing from a fourth.
