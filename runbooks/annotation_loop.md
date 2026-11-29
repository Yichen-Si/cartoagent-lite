# Runbook — the spatial annotation loop

**When to use.** A slide has its fits and a finished region run (the tree arm of `runbooks/tree_regions.md`, or the peel
of `runbooks/tissue_domains.md`), and you want names: for the tissue regions, for the fine domains inside them, and for
the factors and programs the names rest on. The loop alternates two passes until the names stop moving: factor names
label regions, an anatomy check rejects labels the section cannot hold, region labels feed back into the factor names,
and a stop rule decides when to release. The schematic is `docs/annotation_loop.svg`; the agent's side of it is
`skills/spatial-annotation/SKILL.md`; the file formats are `docs/catalog_format.md`.

Code: `cartoagent_lite/ksuggest.py` (step 2), `cartoagent_lite/catalog.py` (steps 4, 5, 9), `cartoagent_lite/anatomy_gate.py` (step 6),
`cartoagent_lite/subfactor.py` (step 10), `cartoagent_lite/factor_catalog.py` (steps 8, 11–13), on top of `cartoagent_lite/annotview.py`
(the labels file every step writes through), `cartoagent_lite/home_check.py` (the verdicts step 8 reads) and
`cartoagent_lite/hex_outline.py` (regions as ROIs). Tests: one per module, all synthetic (below).

**cartoagent-lite never calls a network or a model.** Web, literature and LLM knowledge reach the loop only as the marker
catalog file and as the proposals file an agent writes. Every name is a label in annotview's labels file: provisional
evidence with a history, never a call that a region is a tissue.

## Inputs

| Input | From | Used by |
|---|---|---|
| hex file, its `.json`, features | the punkst prep | every fit, `annotview build`, `subfactor subfactorize` |
| K_low fits (the domain seeds, ≥ 2 seeds) and K_fine fits (≥ 1 seed; more for seed stability) | punkst | regions, annotview, the home check |
| a K sweep (several K × ≥ 2 seeds each) | punkst | `ksuggest` |
| the region run | `tree_route run` (or `tissue_domains run`) | `annotview build`; its `home/pair_verdicts.tsv` from round 1 |
| marker catalog | your project (`docs/catalog_format.md`) | `catalog`, `anatomy_gate`, `factor_catalog --markers` |
| anatomy file, one row per section | your project (`docs/catalog_format.md`) | `anatomy_gate` |
| a round budget | the user | `factor_catalog stop` / `release` |

Below, `RUN` is the region run directory (for the tree arm `<arm A out>_tree`), `annot/` the annotview directory, `<name>`
the dataset name in it, and `sf/` the subfactor directory. Create `sf/` (empty) before round 0: `factor_catalog round`
and `release` require `--lineage sf/` so that subfactor work is never left out, and an empty directory means no
subfactor op yet (a directory that does not exist refuses: a typo is not "no op").

## Passes and rounds

Two counters, never inferred from each other.

- **Pass** (`--pass`): every write into `labels_<name>.json` carries one (`catalog merge`, `anatomy_gate run`,
  `subfactor`). Use a new, higher pass for every write: the anatomy gate counts *distinct passes* to decide that a term
  keeps failing.
- **Round** (`factor_catalog round --round N`): a snapshot of every label after a full turn of the loop. The stop rule
  compares the last two snapshots.

A ledger that works: round 0 names = pass 1; then per iteration *i* (*i* ≥ 1) region and domain tags, the gate, the
renames and any subfactor op take the next four passes, and round *i* is recorded at the end.

| Iteration | Tags (5) | Gate (6) | Renames (9) | Subfactor (10) | Round recorded |
|---|---|---|---|---|---|
| 0 | — | — | pass 1 (round-0 names, step 4) | — | 0 |
| 1 | pass 2 | pass 3 | pass 4 | pass 5 | 1 |
| 2 | pass 6 | pass 7 | pass 8 | pass 9 | 2 |

In the commands below, P is the iteration's first pass (2, 6, 10, … in this ledger).

## Phase 1 — setup (once per dataset, label-free)

### 1 · Dataset and fits

Fit K_low and K_fine with several seeds on one hex prep (`runbooks/multispecies_ficture.md`, `runbooks/slurm_fit_sweeps.md`).
Nothing in the loop fits the main models.

**Dataset profile (every command below; `docs/profiles.md`).** Every command in this runbook that applies a gate takes
`--profile NAME|PATH` (`pup_xenium5k` for the P1 pup, `mosta_stereoseq` for MOSTA; a new dataset declares its own
`data/profiles/<name>/`); the tree arm also reads arm A's config `"profile"`. The numbers quoted below (`--hops 2`,
`--noise-max-share 0.25`, `--distinct-max 0.8`, `--twin-max-share 0.1`, the sub-factorize minimum of 50 hexagons, the
anatomy gate's 2 passes) are the pup's profile values (`qc_checks.mask_dilate_hex`, `ksuggest.noise_max_share` /
`distinct_max` / `twin_max_share`, `subfactor.min_rows`, `anatomy_gate.persist_passes`; DRAFT or INHERITED; MOSTA the same,
INHERITED). A flag given wins. **No profile** and no flag: the command refuses (`ProfileRequired` naming the key)
before it reads its input; a gene-dependent check reports UNMEASURED.

### 2 · QC, K_low, K_fine, λ — tools suggest, the user chooses

```
python -m cartoagent_lite.qc_checks mask --hex hex.txt --pitch-um 18 --floor N --out mask.npz --profile pup_xenium5k
python -m cartoagent_lite.qc_checks artefact --hex hex.txt --features features.tsv --mask mask.npz --pitch-um 18 --query g1 g2 ... \
    --profile pup_xenium5k
python -m cartoagent_lite.ksuggest --sweep sweep.tsv --out ksuggest.tsv [--artefact g1 g2 ...] --profile pup_xenium5k \
    [--noise-max-share X] [--distinct-max X] [--twin-max-share X]
```

`ksuggest` reads no name, label or verdict. It prints a suggested K_low (stable, coherent regions, few look-alike factor
pairs) and K_fine (matched programs across seeds), or `None` with every K's reason; `ksuggest_factors.tsv` lists the
noise layers per factor. Both rules are shares of K, because near-empty factors and near-duplicate pairs grow with K:
the walk up the K list stops at the first K whose noise layers exceed max(1, `--noise-max-share` × K), and K_low admits
a K while its look-alike pairs (cosine >= `--distinct-max`) stay at or under max(1, `--twin-max-share` × K). So one
noise layer or one look-alike pair never rejects a K, even at the smallest K. Both share settings must be finite and in
[0, 1]. The tolerances are set before reading the table. One sweep has one gene list: when the program fit drops
technical genes, run a second sweep on the program gene list and read only its `fine` column for K_fine (the first
sweep, on the region fit's list, gives K_low). The user picks each K; write the pick, the tolerances and
the rule `ksuggest.json` printed into the project's log. λ is chosen on the tree arm's `lambda_path.tsv` (`--lam`,
`--min-classes`, `--target-classes`, `runbooks/tree_regions.md`, "Settings"). Candidate blacklist genes are report-only
until a person rules on them.

### 3 · Tissue regions from K_low

```
python -m cartoagent_lite.tree_route run --config armA.json --models k_s1.model.tsv k_s2.model.tsv k_s3.model.tsv \
    --profile pup_xenium5k [--lam auto] [--target-classes N] [--until home]
```

(or the peel of `tissue_domains run`). It ends with the home stage: `RUN/home/pair_verdicts.tsv` and
`home_verdicts.tsv` are the home-and-abroad evidence of step 8.

### Build the annotation view

```
python -m cartoagent_lite.annotview build --run-dir RUN --tree-rows RUN/tree/tree_<lam>_rows.npz --hex hex.txt --meta hex.json \
    --seed-results k_s1.results.tsv k_s2.results.tsv k_s3.results.tsv \
    --seed-models k_s1.model.tsv k_s2.model.tsv k_s3.model.tsv \
    --fine-results fine.results.tsv --fine-model fine.model.tsv --out annot/ --name <name> [--peel-rows ... --peel-beds ...]
python -m cartoagent_lite.catalog check --catalog markers.tsv --universe fine.model.tsv
python -m cartoagent_lite.anatomy_gate check --anatomy anatomy.tsv --catalog markers.tsv --view annot/ --name <name>
```

The build fixes what every id means (its `build` hash). Every later step refuses another build's labels, packets or
lineage. Both checks must print `CATALOG_OK` / `ANATOMY_OK ... sections match build`; read the untestable terms (no
positive marker on the panel) to the user. `catalog check` counts them on the `--universe` list only; when the region fit
has a longer gene list, run it a second time with `--universe regions.model.tsv` for the terms regions can test.

### 4 · Round 0: name factors and programs from genes

```
python -m cartoagent_lite.catalog evidence --view annot/ --name <name> --catalog markers.tsv --universe fine.model.tsv \
    [--region-universe regions.model.tsv] --round 0 --out packets_r0.json [--stage S]
# one universe per model: --universe = the program fit's genes; --region-universe = the region fit's (full list) when the
# program fit dropped technical genes. Each packet's overlap and gene check use its own model's universe
# the agent pass reads packets_r0.json and writes names_r0.json (skills/spatial-annotation/SKILL.md, step 4)
python -m cartoagent_lite.catalog merge --view annot/ --name <name> --packets packets_r0.json --proposals names_r0.json --pass 1
python -m cartoagent_lite.factor_catalog round --view annot/ --name <name> --round 0 --out fc/ --lineage sf/
```

Round-0 packets hold factors and programs only: no region, domain, label or verdict. A proposal for a region or a domain
refuses here. A name citing no gene is merged as `provisional`.

## Phase 2 — the loop (iteration *i* = 1, 2, …)

### 5 · Tag fine domains and propose region labels

```
python -m cartoagent_lite.catalog evidence --view annot/ --name <name> --catalog markers.tsv --universe fine.model.tsv \
    [--region-universe regions.model.tsv] --round i --verdicts RUN/home/pair_verdicts.tsv --kinds region domain \
    --out packets_ri_regions.json
# agent pass: region_<layer> and domain proposals -> tags_ri.json
python -m cartoagent_lite.catalog merge --view annot/ --name <name> --packets packets_ri_regions.json --proposals tags_ri.json --pass P
```

Region packets carry the region's specific genes, its consensus-factor and fine-program mix with their current names, its
fine domains and `rejected` (the terms the anatomy gate already contradicted for it). Labels may name a tissue region, an
interface (declare the `term` the gate should judge, else it stays `unresolved`) or `unknown`. `--kinds region domain`
leaves factor and program packets out, so this merge cannot rename a factor (rule 4 of the skill).

### 6 · Anatomy gate

```
python -m cartoagent_lite.anatomy_gate run --view annot/ --name <name> --anatomy anatomy.tsv --catalog markers.tsv --pass P+1 \
    --out gate_pP+1.json [--adjacency] [--dry-run]
```

A region label or fine-domain tag whose term (or a catalog ancestor) is listed absent in every section it covers becomes
`unknown`, with an independent check recorded; the next iteration proposes it again. Everything else is "not
contradicted", with warnings for partial absence, not in field, a stage outside the term's window and (with
`--adjacency`, regions only) no expected neighbour touching. Read every `WARN` line to the user. A `RECOMMEND revisit
lambda / K` line means a term failed in two or more passes, or a region failed in two or more passes under different
terms: show it to the user. The count is per label term, not per absent structure: two sibling terms that each fail
once because the same ancestor is absent raise no recommendation, so read the `rejected` reasons too. Revisiting λ or K is their choice; log it ("Revisiting λ or K", below).

### 7 · Region catalog

The region catalog is `annot/labels_<name>.json` (kinds `region_<layer>` and `domain`), viewed on the page:

```
python -m cartoagent_lite.annotview serve --out annot/      # http://127.0.0.1:8765/annotate.html
```

A person's corrections typed on the page are merged as a pass: `python -m cartoagent_lite.annotview merge --out annot/ --name
<name> --labels annot/notes_<name>.json --pass Q`, Q a pass of its own above every pass before it. A label a person
sets after the gate is not gated until the next iteration's step 6. Compare λ cuts, peel
vs tree and seeds with the page's compare mode and alluvial (`runbooks/tree_regions.md`, "The annotation view").
Regions marked **send to CartoScope** on the page become ROIs in a CartoScope bookmark (`runbooks/annotview_localhost.md`).

### 8 · Home and abroad

```
python -m cartoagent_lite.factor_catalog build --view annot/ --name <name> --out fc/ --verdicts RUN/home/pair_verdicts.tsv \
    [--lineage sf/] [--markers markers.tsv]
```

Per program: home rows (its own tiers T / CF / L), abroad rows (every other scored bed, with residency and enrichment),
and a light per presence label (rule v1): program supported green, genes only amber, no qualifying core evidence /
AMBIENT-DECLARED red, unassessable or no verdict grey (NOT_MEASURED, every K_low factor and subfactor child). Abroad rows
are locations; one counts as a second site only when program supported. A pre-v1 table (no `presence_v1`) keeps its
record-code lights (GENUINE green, MIDDLE / INCONCLUSIVE amber, NOTPROG-* (legacy ECHO-n) / EYES red; EYES: rung 2
failed and its fail type tied); GENUINE there is the v1 vote at 3x only, not 'program supported'. The page shows the
same lights beside each program.

### 9 · (Re)name factors and programs

```
python -m cartoagent_lite.catalog evidence --view annot/ --name <name> --catalog markers.tsv --universe fine.model.tsv \
    [--region-universe regions.model.tsv] --round i --verdicts RUN/home/pair_verdicts.tsv --kinds factor program \
    --out packets_ri_names.json
# agent pass: factor and program proposals -> names_ri.json
python -m cartoagent_lite.catalog merge --view annot/ --name <name> --packets packets_ri_names.json --proposals names_ri.json \
    --pass P+2
```

Build these packets after the gate, so they carry the region labels as they now stand: each factor and program lists
`regions`, every region whose mix holds it with the region's current label. A program's name covers its home and its
abroad and cites distinguishing genes from its `evidence_genes`.

### 10 · Combine or sub-factorize (when a name needs it)

```
python -m cartoagent_lite.subfactor combine --view annot/ --name <name> --programs 3 7 --label TEXT --pass P+3 --out sf/ [--dry-run]
python -m cartoagent_lite.subfactor subfactorize --view annot/ --name <name> --programs 3 --k 4 --seeds 1 2 3 --hex hex.txt \
    --meta hex.json --features features.tsv --pass P+3 --out sf/ [--dry-run]
python -m cartoagent_lite.subfactor stale --view annot/ --name <name> --out sf/
```

Run `--dry-run` first and show the subset size and the dependents. Combine is bookkeeping (one label over several
programs). Sub-factorize refits the hexagons the programs dominate at K_child; its children are recorded in
`sf/lineage_<name>.json`, and every dependent label (the split programs, their fine domains, regions listing them) is
kept with confidence `stale`. The next iteration's step 5 re-tags them. The children enter a build only when someone
builds one with a child model.

### 11 · Factor catalog

The `factor_catalog build` of step 8, rerun after step 10 with `--lineage sf/ --markers markers.tsv`, writes
`fc/factor_catalog_<name>.json` (per factor: fit, status `supported` / `provisional` with reasons, light, home, abroad,
lineage) and `fc/catalog_diff_<name>.json` (proposed changes to the marker catalog: new terms, renames, unsupported
names, markers to add, conflicts with negative markers). The diff is a proposal; nobody edits `markers.tsv` without the
user.

### 12 · Stop?

```
python -m cartoagent_lite.factor_catalog round --view annot/ --name <name> --round i --out fc/ --lineage sf/
python -m cartoagent_lite.factor_catalog stop --out fc/ --name <name> --budget B [--fail-if-continue]
```

Stop when no label changed between the last two rounds and nothing is stale, or when the round number has reached the
budget. Rounds are numbered 0, 1, 2, … with no gap (another number refuses), so budget B allows round 0 plus B
iterations. The line names which, or why it continues. Continue: next iteration, from step 5.

### 13 · Release

```
python -m cartoagent_lite.factor_catalog release --view annot/ --name <name> --out fc/ --version 1 --budget B \
    --verdicts RUN/home/pair_verdicts.tsv --lineage sf/ --markers markers.tsv [--allow-open]
```

`fc/release_v1/` holds `region_catalog.json`, `labels_<name>.json` (with history), `factor_catalog.json`,
`catalog_diff.json`, `unresolved.tsv` and `provenance.json` (inputs with sha256, parameters, rounds, the stop decision).
It refuses with no round recorded, while the stop rule says continue (`--allow-open` records an open release), when the
labels, the stale or unlabelled items or the lineage directory differ from the last round's snapshot, and over an
existing version.

## CartoScope

The loop runs headless; CartoScope is where a person looks at the regions on the dataset itself.

```
python -m cartoagent_lite.hex_outline --view annot/ --name <name> --layer tree [--simplify 1.0]
```

writes `annot/rois_<name>_tree.geojson`: one exact outline per region on the hexagon lattice, in the build's raw frame.
A CartoScope ROI needs the dataset's CartoScope frame, so apply that transform before upload. Upload through the
`cartoscope-roi-geojson` skill (one ROI per call); bookmarks through `cartoscope-bookmark`. ROIs drawn in CartoScope come
back as GeoJSON for the page's ROI overlay and for the anatomy file's `rois` column.

## Revisiting λ or K

A new λ cut or a new K changes the build. `annotview build` then refuses while the old labels file holds labels: move
`labels_<name>.json` (and `fc/`, `sf/`) aside as the record, rebuild, and start again at step 4 with the old names as
evidence for the agent, not as merged labels (old ids point at other regions). Write the reason and the new setting into
the project's log. The stop rule treats a build change between rounds as "continue".

## The synthetic exercise of each step

There is no single synthetic dataset that runs the whole loop. Each step is exercised end to end, CLI included, by its
module's test on synthetic data (term names `term_*`, genes `g<i>`, hand-written builds and fits generated in code):

| Step | Test |
|---|---|
| 2 QC, K, λ | `tests/test_qc_checks.py`, `tests/test_ksuggest.py`, `tests/test_tree_regions.py` |
| 3 regions | `tests/test_tree_regions.py`, `tests/test_tree_route.py`, `tests/test_peel.py` |
| annotation view, merge, notes | `tests/test_annotview.py` |
| 4, 5, 9 evidence and merge | `tests/test_catalog.py` |
| 6 anatomy gate | `tests/test_anatomy_gate.py` |
| 8 verdicts | `tests/test_home_check.py`, `tests/test_factor_catalog.py` |
| 10 combine / sub-factorize | `tests/test_subfactor.py` |
| 11–13 catalog, stop, release | `tests/test_factor_catalog.py` |
| ROIs | `tests/test_hex_outline.py` |

Run them from the repository root, one per call: `python3 tests/test_catalog.py` and so on. Each prints one `PASS` line,
or `SKIP` without numpy / scipy / pandas.

## Failure catalogue

| Symptom | Cause | Fix |
|---|---|---|
| `catalog evidence`: genes of the build's program model "are not in the universe" | `--universe` is not the fine model's `model.tsv` | pass the fine model the build was made with |
| `catalog evidence`: genes of the build's region model "are not in the universe" | the region fit kept genes the program fit dropped, and only `--universe` was given | add `--region-universe` with the region model's `model.tsv` |
| `catalog evidence`: "round >= 1 adds home and abroad" | no `--verdicts` | `RUN/home/pair_verdicts.tsv` |
| `catalog merge`: "kind 'region_tree' has no packet in round 0" | region labels proposed from round-0 packets | regions start at round 1 |
| `catalog merge`: "cited gene(s) ... are not in its evidence_genes" | the agent cited a gene the packet did not show | re-run the agent pass on the packet; never widen the evidence by hand |
| `catalog merge` / `anatomy_gate`: another build | a packets, labels or lineage file of an older build | rebuild the packets; move old labels aside ("Revisiting λ or K") |
| `anatomy_gate`: "build sections ... have no anatomy row" | a section holding a region is missing from the anatomy file | add a row; a row may list nothing |
| many `unresolved` labels in the gate report | free-text labels with no declared `term` | have the agent declare the term, or accept that the gate cannot judge them |
| `subfactor`: "N in-tissue hexagons with their top program in the set (< 50)" | the program set dominates too few hexagons | combine instead, or leave the name provisional |
| `factor_catalog release`: "labels changed since round N" | a merge after the last round | record a round, then rerun `stop` |
| `factor_catalog release`: "stale ... differ from round N's snapshot" | a subfactor op after the last round (labels kept their text) | re-tag in step 5, record a round, rerun `stop` |
| `factor_catalog round` / `release`: "no such lineage directory" | `sf/` was never created, or a typo | `mkdir sf/` (empty = no subfactor op), or fix the path |
| `factor_catalog round`: "the next round is N" | a skipped or repeated round number | record round N |
| `factor_catalog stop`: "lineage directory changed" | one round recorded with another `--lineage` | give the same `--lineage sf/` every round, record the next round |
| `catalog merge`: "confidence ... is reserved" / "'\|' in [...]" | the agent wrote `stale` / `combined` / `anatomy_gate...`, or a `\|` in term, note or sources | fix the proposals file |
| `factor_catalog stop` keeps continuing on stale items | a subfactor op left dependents `stale` | re-tag them in step 5 |

## What this does not establish

- That a named region is that tissue. A label records what a reader concluded from the evidence shown; the gate only
  removes labels the anatomy reference rules out.
- That a `supported` name is right. It cites genes the factor actually distinguishes by; it says nothing about what those
  genes mean beyond the catalog and the sources the agent cited.
- That a green ('program supported') light makes a name true. The light is about place (the program's own genes are where it is), the status
  about the name. They are reported side by side and never folded into each other.
- That the loop converged to the best names. "Stable" means no label moved over one round, under one catalog, one
  anatomy file and one build.
