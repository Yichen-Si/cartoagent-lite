---
name: spatial-annotation
description: >
  Run the spatial annotation loop on a punkst (FICTURE 2) slide: name tissue regions, the fine domains inside them and
  the factors behind both, round by round, with the names resting on cited genes and an anatomy reference. Label-free
  setup (QC, K_low / K_fine suggestion, lambda), round-0 factor names from genes only, then per round: propose region and
  domain labels, anatomy gate, region catalog, home and abroad lights, rename factors, combine or sub-factorize, factor
  catalog, stop rule, release. cartoagent-lite builds the evidence packets and checks; the naming passes (web, literature, LLM)
  are this skill's agent procedure, evidence packets in, labels out. Trigger phrases: "annotation loop", "spatial
  annotation", "name the regions", "name the factors", "label the tissue regions", "round 0 names", "evidence packets",
  "marker catalog", "anatomy gate", "home and abroad", "rename factors", "sub-factorize", "combine programs", "factor
  catalog", "region catalog", "stop rule", "release the catalogs".
---

<!-- provenance: authored 2026-10-18 with cartoagent_lite/ksuggest.py, catalog.py, anatomy_gate.py, subfactor.py and
     factor_catalog.py (the spatial annotation loop, steps 1-13), on top of cartoagent_lite/annotview.py and home_check.py (see
     PROVENANCE.tsv). Procedure and failure catalogue: runbooks/annotation_loop.md; file formats: docs/catalog_format.md;
     schematic: docs/annotation_loop.svg. -->

# Spatial annotation

> **Paths.** `cartoagent_lite/`, `js/`, `scripts/`, `docs/`, `runbooks/` and `skills/` below are relative to the
> cartoagent-lite root: `${CLAUDE_PLUGIN_ROOT}` when this skill is loaded from the installed plugin, the
> repository root in a checkout. Run modules as `python3 "${CLAUDE_PLUGIN_ROOT}/cartoagent_lite/<module>.py"`;
> in a checkout, first `export CLAUDE_PLUGIN_ROOT="$(git rev-parse --show-toplevel)"`.

Every command, its outputs and every known failure are in `runbooks/annotation_loop.md`. Read it before the first
round on a new slide. The schematic is `docs/annotation_loop.svg`; the catalog, anatomy, packet and proposal formats are
`docs/catalog_format.md`. This skill gives the order of operations, who does each step, the rules a name must keep and
the points where you stop for the user.

## What the loop claims

A name is a label in annotview's `labels_<name>.json`: what a reader concluded from the evidence shown, with its history.
It is never a call that a region is a tissue or that a program is a cell type. Two things are reported beside each
factor name and never folded into each other: its **status** (`supported` when it cites distinguishing genes, else
`provisional` with reasons) and its **light** (where the program's own genes are, from the home check). A region label
that passed the anatomy gate is "not contradicted", never "confirmed".

**cartoagent-lite calls no network and no LLM.** Web, literature and model knowledge enter only as two files: the marker
catalog the user's project supplies, and the proposals file you write in a naming pass. The code checks and records
them; it never names anything.

## Anti-circularity rules (1–3 enforced by the code, 4 by the code when packets are built with the runbook's `--kinds`, 5 by this procedure)

1. **Round 0 is genes only.** Factor and program names come from their top and specific genes and the catalog. Round-0
   packets carry no region, domain, label or verdict, and a region or domain proposal is refused.
2. **Names cite genes.** Every proposal lists the genes it rests on, all from that item's `evidence_genes`; a gene you
   were not shown refuses the whole merge. A name citing no gene is merged as `provisional`. In the factor catalog a name
   is `supported` only when at least one cited gene is among the item's specific (distinguishing) genes.
3. **The anatomy gate rejects absent structures.** A region label or fine-domain tag whose term (or a catalog ancestor)
   is listed absent in every section it covers becomes `unknown` and is proposed again next round. Its packet lists the
   rejected terms (`rejected`); do not re-propose one of them, or a sibling under the same absent parent, without new
   evidence.
4. **A region label does not rename its own factor in the same breath.** Region labels from step 5 reach the factor names
   only through step 9's packets, after the gate, and a factor name still has to cite the factor's own genes. Step 5's
   packets are built with `--kinds region domain` and step 9's with `--kinds factor program`, so a merge refuses the
   other kinds.
5. **Nothing changes K, λ or the catalog on its own.** `ksuggest` suggests, the gate's `RECOMMEND revisit lambda / K`
   is a report line, and `catalog_diff` is a proposal. The user decides each; you log the decision.

## Phase 1 — setup (once per dataset)

| Step | Who | Command (runbook section) |
|---|---|---|
| 1 Dataset + fits (K_low, K_fine, several seeds) | the user's project | punkst; `runbooks/multispecies_ficture.md` |
| 2 QC, K_low, K_fine, λ | tools suggest, **the user chooses** | `qc_checks.py mask / artefact`, `ksuggest.py --sweep`, the tree arm's `lambda_path.tsv` |
| 3 Tissue regions from K_low | tool | `tree_route.py run` (or the peel, `skills/tissue-domains`); ends with the home check |
| build the annotation view | tool | `annotview.py build`, then `catalog.py check` and `anatomy_gate.py check` |
| 4 Round 0: name factors from genes | **agent pass**, then tool | `catalog.py evidence --round 0`, your proposals, `catalog.py merge --pass 1`, `factor_catalog.py round --round 0` |

**Dataset profile (every step).** Every tool in the table takes `--profile NAME|PATH` (a tree arm reads arm A's
config `"profile"` and must match it): the K-gate tolerances (`--noise-max-share` 0.25, `--twin-max-share` 0.1, the
low / fine stability and coherence tolerances 0.05 / 0.10, `distinct_max` and the matched cosine 0.8, tiny share 0.001),
the specific-gene share floor 1e-4 (`annotview.spec_share_min`), the catalog's top-5 terms (`catalog.top_terms`), the
tree's technical-gene regex and list, the QC mask / artefact / seed bars and the anatomy gate's 2 passes are the
**pup's** values (`pup_xenium5k`, DRAFT or INHERITED) of keys in `data/profiles/<name>/` (`ksuggest.json`,
`annotview.json`, `catalog.json`, `tree_regions.json`, `qc_checks.json`, `anatomy_gate.json`; `docs/profiles.md`).
`mosta_stereoseq` declares the same values as INHERITED. **No profile:** each tool refuses (`ProfileRequired` naming the
key) before it reads an input, and a gene-dependent detector (technical factors, the artefact check, the nuclear
contrast) reports UNMEASURED, never "found none". Show the user which profile a run used.

**Gate: K and λ.** Show the user `ksuggest.tsv` (every K's `low` / `fine` reason), the suggestion or `None`, and the
tolerances, including `--noise-max-share` (near-empty factors as a share of K) and `--twin-max-share` (look-alike pairs
per factor). Never pick K yourself and never retune a tolerance after reading the table. Log the choice with the rule text
from `ksuggest.json`. When the program fit drops technical genes, its K_fine comes from a second sweep on the program
gene list: read only that sweep's `fine` column (one sweep has one gene list).

**Gate: inputs.** `CATALOG_OK` and `ANATOMY_OK ... sections match build` are required. Give `catalog.py evidence` one
universe per model: `--universe` is the program fit's `model.tsv`, `--region-universe` the region fit's when the program
fit dropped technical genes (without it, `--universe` serves both). Read the untestable terms (no
positive marker on the panel) to the user. Write neither file yourself unless the user asks you to draft one; a draft is
theirs to correct before it is used.

## Phase 2 — the loop (iteration i = 1, 2, …)

| Step | Who | Command |
|---|---|---|
| 5 Tag fine domains, propose region labels | **agent pass**, then tool | `catalog.py evidence --round i --verdicts RUN/home/pair_verdicts.tsv --kinds region domain`, your `region_<layer>` and `domain` proposals, `catalog.py merge` |
| 6 Anatomy gate | tool | `anatomy_gate.py run --pass …` (optionally `--adjacency`, `--dry-run` first) |
| 7 Region catalog | human review | `annotview.py serve`; the user's notes merged with `annotview.py merge` |
| 8 Home and abroad | tool | `factor_catalog.py build --verdicts …` (lights per program) |
| 9 (Re)name factors | **agent pass**, then tool | `catalog.py evidence --round i --kinds factor program` again (each factor and program now lists the regions holding it, with their gated labels), your `factor` and `program` proposals, `catalog.py merge` |
| 10 Combine / sub-factorize | **the user decides**, tool runs | `subfactor.py combine` or `subfactorize` (`--dry-run` first), `subfactor.py stale` |
| 11 Factor catalog | tool, then human review | `factor_catalog.py build --lineage … --markers …` |
| 12 Stop? | tool | `factor_catalog.py round --round i --lineage sf/`, `factor_catalog.py stop --budget B` |
| 13 Release | tool, on the user's go | `factor_catalog.py release --version N --lineage sf/` |

Passes go up with every write into the labels file (the runbook's pass ledger); rounds are recorded once per iteration.
The gate counts distinct passes, so never reuse a pass number.

**Gate: the anatomy gate.** Report every `CONTRADICTED` and `WARN` line. A `RECOMMEND revisit lambda / K` line goes to
the user as a question; revisiting means a new build, so the old labels file is moved aside as a record
(runbook, "Revisiting λ or K").

**Gate: sub-factorize.** Propose it when a program's home and abroad read as two things (a name that cannot cover both
without becoming vague). Show the dry run (subset size, dependents) and let the user choose the programs, K_child and
seeds. Combine is the user's call too: it puts one parent label over several programs.

## The naming pass (steps 4, 5, 9): evidence packets in, labels out

You are the naming agent, or you hand the packet to one. Per pass:

1. Read the packet file `catalog.py evidence` wrote. Name only the kinds it holds (round 0: `factor`, `program`; later:
   also `region_<layer>` and `domain`). Skip items marked `technical`, or name them `unknown`.
2. For each item, start from its genes (`top`, `specific`) and its catalog hits (`term`, `score`, `genes`, `neg_genes`,
   `in_window`, `location`). From round 1 read also: for a factor or program the regions holding it (`regions`, with
   their current labels), and for a program its home and abroad rows and lights; for a region its specific genes, its
   consensus-factor and program mix with their current names, its fine domains; for a domain its program and region; for
   both the terms the gate already rejected (`rejected`).
3. Consult sources as needed: the literature, curated databases, the web, model knowledge. They inform the name; they
   never add a gene to the citation. Record what you used in `sources`.
4. Write one proposal per item you name: `label`, `genes` (from `evidence_genes` only, at least one distinguishing gene
   when you can), `term` (the catalog term when the label is free text, an interface, or a synonym the catalog lacks),
   `confidence`, `note`, `sources`. `unknown` is a good answer when the evidence does not decide. A program name covers
   its home and its abroad; a region name may be a tissue, an interface between two, or `unknown`.
5. Save `{"name", "build", "round", "proposals": {...}}` with the packet's name, build and round, and merge it with
   `catalog.py merge`. Read the `provisional (no cited gene)` count back to the user.

An independent naming pass (an annotator who saw none of the earlier passes) is merged with `--independent`: it is kept
under `checks` and the current labels do not change.

## annotview and CartoScope

- **annotview** (`annotview.py serve --out annot/`, `http://127.0.0.1:8765/annotate.html`) is the region catalog's face:
  regions by label, each item's label history and independent checks, the home lights beside each program, compare mode
  across λ cuts, peel vs tree, seeds and datasets. The user's typed labels save to `notes_<name>.json`; merge them as a
  pass of their own.
- **CartoScope**: `hex_outline.py --view annot/ --name <name> --layer tree` writes one GeoJSON outline per region in the
  build's raw frame. Apply the dataset's CartoScope frame transform first, then upload with the `cartoscope-roi-geojson`
  skill (one ROI per call), or skip the upload and write a Bookmark file that lists the outlines (skill
  `cartoscope-bookmark`; an online bookmark only when the user asks for a link, approved on its own, always Unlisted). ROIs a person draws in CartoScope come back as
  GeoJSON for the page's ROI overlay and the anatomy file's `rois`.

## Stop rule and release

Stop when no label changed between the last two rounds and nothing is stale, or when the round number reaches the
user's budget; `factor_catalog.py stop` names which, or why it continues (changed labels, stale items after a subfactor
op, a first round, a build change). Release only when the user says so: `release_v<N>/` holds the region catalog, the
labels with history, the factor catalog, the proposed catalog diff, `unresolved.tsv` and `provenance.json`. A release
while the rule says continue needs `--allow-open`, which is recorded, and the user's explicit go.

## Report back

State per round: the pass numbers used; items proposed, merged and left provisional per kind; the gate's counts
(contradicted, not contradicted, unresolved, warnings) and any `RECOMMEND` line; programs per light (green, amber, red,
grey); factor names supported vs provisional; subfactor ops and what went stale; the stop decision and its reason. For
the setup: the K and λ the user chose with the logged rule, and the catalog and anatomy files with their sha256 (from the
packets or the gate report). At release: the version, the unresolved count by reason, and the cartoagent-lite commit. Call
every name you quote provisional or supported, and never call a region confirmed.
