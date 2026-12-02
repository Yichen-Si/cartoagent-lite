---
name: spatial-annotation
description: >
  Run the naming loop over the tissue regions and fine domains of one slide and the factors behind them: round-0
  factor names from genes, region labels, the anatomy gate, the review page, the stop rule and a release. Use for
  "name the tissue regions", "label the regions", "name the domains", "annotation loop", "anatomy gate",
  "stop rule", "release the labels".
---

<!-- This file is kept in cartoagent-lite (skills/spatial-annotation/; lite/skills/spatial-annotation/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy.
     provenance: authored 2026-10-18 by ChangHee Lee with the modules catalog, anatomy_gate, subfactor and
     factor_catalog (the spatial annotation loop, steps 1-13), on top of annotview and home_check (see
     PROVENANCE.tsv). Since 2026-12-02 it is the one skill for this task in both packages: the commands moved to
     reference/, and cartoagent's skill annotate-regions was folded in. -->

# Spatial annotation

This skill names **tissue regions, the fine domains inside them and the factors behind both**, round by round,
until the names stop moving. Factor names label regions, an anatomy check removes region labels a Tissue section
cannot hold, the region labels feed back into the factor names, and a stop rule decides when to release.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it, the file formats and the known
failures. Read the commands page before the first round on a new slide.

**Where it runs.** The scripts need a server and local data: the model fits of the slide and a finished region
run made from them (skill `tissue-domains`). Every step after that is Python on local files, with no outside
program; only sub-factorize runs punkst again. One short route runs anywhere, also in a hosted session: the
regions of a quick partition of a deployed Dataset are named with no fit (*From a deployed Dataset, no fit*, below).

To name every label of one layer once, in one joint request, use skill `annotate-factors`. This skill is the loop
around regions.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| check the marker reference and the anatomy reference | yes | yes |
| round 0: evidence packets of the factors, the merge of your proposals | yes, on a region run | yes |
| regions and fine domains from a finished region run (tree or peel) | yes | yes |
| regions from a deployed Dataset with no new fit (a quick partition) | yes, the short route below | yes |
| evidence packets of regions and domains, the merge of your proposals | yes | yes |
| the anatomy gate, with the check of expected neighbours | yes | yes |
| the local review page: map, evidence, label history, lights, compare mode | yes | yes |
| home and abroad lights per program | yes | yes |
| combine programs under one label; sub-factorize (a local refit) | yes | yes |
| the status of every name (supported or provisional), the proposed change of the marker reference | yes | yes |
| rounds, the stop rule, a release folder | yes | yes |
| a suggestion of the two model sizes from repeated fits | yes | no (skill `compare-models` judges published models) |
| approved names, a names table that other commands read, Records in a Runbook | no | yes |

The two sides keep the same rules and give the same verdicts, lights and stop decisions (the installed command
calls the scripts' code for them). They keep the labels in different files, so a loop started with one is finished
with the same one.

## What the loop claims

A name is a label in a labels file: what a reader concluded from the evidence shown, with its history. It is
never a call that a region is a tissue or that a program is a cell type. Every name is a **draft** until the user
approves it.

- A factor name carries two things, never folded into one: its **status** (`supported` when it cites genes that
  distinguish the factor, else `provisional` with reasons) and its **light** (where the program's own genes are,
  from the home check: green program supported, amber genes only, red no qualifying core evidence, grey not
  measured).
- A region label that passed the anatomy gate is **not contradicted**, never confirmed.
- "Stable" at the stop rule means no label moved over one round, under one marker reference, one anatomy reference
  and one build. It is not the best set of names.
- **The tools call no network and no LLM.** Web, literature and model knowledge enter only as two files: the marker
  reference the user's project supplies, and the proposals file you write in a naming pass. The code checks and
  records them; it never names anything.

## Anti-circularity rules

Rules 1 to 3 are enforced by the code, rule 4 by the code when the packets are built for the kinds the commands
page gives, rule 5 by this procedure.

1. **Round 0 is genes only.** Factor and program names come from their top and specific genes and the marker
   reference. Round-0 packets carry no region, domain, label or verdict, and a region or domain proposal is refused.
2. **Names cite shown genes.** Every proposal lists the genes it rests on, all from that item's `evidence_genes`;
   a gene you were not shown refuses the whole merge. A name citing no gene is merged as `provisional`. A name is
   `supported` only when at least one cited gene is among the item's specific (distinguishing) genes.
3. **The anatomy gate rejects absent structures; it never confirms.** A region label or fine-domain tag whose term
   (or a parent term) is listed absent in every section it covers becomes `unknown` and is proposed again next
   round. Its packet lists the rejected terms (`rejected`); do not re-propose one of them, or a sibling under the
   same absent parent, without new evidence.
4. **A region label does not rename its own factor in the same pass.** Tag regions and domains from packets built
   for regions and domains only. Rename factors only from packets built afterwards, after the gate, for factors
   only. A merge then refuses the other kinds, and a factor name still has to cite the factor's own genes.
5. **Nothing changes the model size, the smoothing or the marker reference on its own.** A suggested K is a
   suggestion, the gate's `RECOMMEND revisit lambda / K` is a report line, and the proposed change of the marker
   reference is a proposal. Combine and sub-factorize run only on the user's decision. The user decides each; you
   log the decision.

## Phase 1: setup (once per slide)

| Step | Who | What |
|---|---|---|
| 1 the models | the user's project | a coarse model for regions and a fine model for programs |
| 2 quality checks and the choice of the models | tools suggest, **the user chooses** | never pick a model size yourself, and never change a tolerance after reading the table |
| 3 tissue regions | tool | a finished region run, or a quick partition; it fixes what every region id means |
| the two reference files | **the user** | the marker reference and the anatomy reference (one row per Tissue section); check both |
| the round budget | **the user** | ask for it before round 0 |
| 4 round 0: name factors from genes | **you**, then the tool | build the packets, write your proposals, merge them, record round 0 |

**Inputs.** Both checks of the reference files must pass. Read the untestable terms (no positive marker on the
panel) to the user: they are never a hit, which is "not measured", not "tested and absent". Write neither file
yourself unless the user asks you to draft one; a draft is theirs to correct before it is used.

## From a deployed Dataset, no fit

A short route for a public Dataset, when the user wants names for its regions and has no fits of their own.

1. Make a quick partition of the Dataset (skill `tissue-domains`, quick route). The user gives the size floor. Its
   classes are the regions; its domains can be a second layer.
2. Build the inputs from the partition and a model the user chooses: the annotation view of these regions, the
   factor make-up of each region, each region's genes, the evidence packets and a names table.
3. Read the region packets and write one proposal per region, as in the naming pass below. Merge them.
4. Write the names table and the map with the names in its legend. Look at the map, then show both to the user.

The later steps run on this view as they are: the hits of a marker reference, the anatomy gate with the check of
expected neighbours (the user gives both reference files), the review page, the status of every name, rounds, the
stop rule, a release, combine, and region outlines as ROI files.

Say these limits to the user:

- The regions are areas where one factor leads, grouped by similarity. They are not tested over repeated fits, and
  a structure under the size floor is in no region.
- By default a region's genes are worked out from its factor make-up and the factors' published gene tables. They
  say the make-up again in genes; they are not a second line of evidence, and for a small region they can differ
  from what is measured there. The molecules inside the outlines can be counted instead when the user asks; that
  is measured, and slower. Offer it before a small region's name is relied on.
- No home check was run, so every light is grey: not measured. Fine domains, sub-factorize and the suggestion of
  model sizes need local fits and are not part of this route.
- The factor names at the start are the Dataset's own. When an AI wrote them they are drafts that cite no gene, so
  they are provisional; round 0 can be done from the factor packets instead.
- The whole frame is one Tissue section, number 0.
- Every name is a draft. The scripts never mark a name approved; approval is the user's word.

## Phase 2: the loop (round i = 1, 2, ...)

| Step | Who | What |
|---|---|---|
| 5 tag fine domains, propose region labels | **you**, then the tool | packets for regions and domains only; your proposals; merge |
| 6 anatomy gate | tool | a dry run first; then the run; the check of expected neighbours when the user wants it |
| 7 review | the user | the local review page; the user's notes are merged as a pass of their own |
| 8 home and abroad | tool | the lights per program, from the home check of the region run |
| 9 (re)name factors | **you**, then the tool | packets for factors only, built **after** the gate: each factor lists the regions holding it, with their gated labels; your proposals; merge |
| 10 combine or sub-factorize | **the user decides**, tool runs | a dry run first; dependent labels become stale and are tagged again next round |
| 11 status | tool | every name as supported or provisional with reasons, its light, and the proposed change of the marker reference |
| 12 stop? | tool | record the round, then ask the stop rule |
| 13 release | tool, on the user's go | a versioned folder |

**Passes and rounds** are two counters. Every write into the labels file carries a pass number; use a new, higher
one for every write, because the gate counts distinct passes to decide that a term keeps failing. A round is
recorded once per turn of the loop, numbered 0, 1, 2, ... with no gap. The commands page has a ledger that works.

**The anatomy gate.** Report every `CONTRADICTED` and `WARN` line. A `RECOMMEND revisit lambda / K` line goes to
the user as a question; revisiting means new regions, so the old labels file is moved aside as a record and the
loop starts again at round 0, with the old names as evidence for you, not as merged labels.

**Sub-factorize.** Propose it when a program's home and abroad read as two things (a name that cannot cover both
without becoming vague). Show the dry run (how many hexagons, which labels depend on it) and let the user choose
the programs, the child model size and the seeds. Combine is the user's call too: it puts one parent label over
several programs.

## The naming pass (steps 4, 5, 9): evidence packets in, labels out

You are the annotator, or you hand the packets to one. Per pass:

1. Read the packets file whole. Name only the kinds it holds. Do not open an existing table of names first: you
   would copy it. Skip items marked `technical`, or name them `unknown`.
2. For each item start from its genes (`top`, `specific`, a region's own genes) and its marker reference hits
   (`term`, `score`, `genes`, `neg_genes`, `in_window`, `location`). From round 1 read also: for a factor or
   program the regions holding it with their current labels, and its home and abroad rows with their lights; for
   a region its factor mix with the current names and its fine domains; for a domain its program and region; for
   both the terms the gate already rejected (`rejected`).
3. Consult sources as needed: the literature, curated databases, the web, model knowledge. They inform the name;
   they never add a gene to the citation. Record what you used in `sources`.
4. Write one proposal per item you name: `label`, `genes` (from `evidence_genes` only, at least one distinguishing
   gene when you can), `term` (the reference term, when the label is free text, an interface or a synonym the
   reference lacks), `confidence`, `note`, `sources`. `unknown` is a good answer when the evidence does not
   decide. A program name covers its home and its abroad; a region name may be a tissue, an interface between
   two, or `unknown`.
5. Save `{"name", "build", "round", "proposals": {...}}` with the packets' name, build and round, merge it, and
   read the count of provisional names (no cited gene) back to the user.

An independent naming pass (an annotator who saw none of the earlier passes) is merged as an independent check: it
is kept beside the label and never changes it.

## The review page and CartoScope

- **The review page** is a local page served on this machine only: regions by label, each item's evidence, label
  history and independent checks, the home lights beside each program, a compare mode between region layers and
  an alluvial across them. Overlap between two layers is not correctness. Labels the user types on the page are
  saved as notes; merge them as a pass of their own. A label set after the gate is not gated until the next
  round. Look at the page, or a screenshot of it, before you report on it.
- **CartoScope.** A region's outline can be written as an ROI file and shown on the Dataset itself: a Bookmark
  file first (skill `cartoscope-bookmark`); an upload into a live session only when the user asks (skill
  `cartoscope-roi-geojson`); an online bookmark only when the user asks for a link, approved on its own, always
  Unlisted. Nothing is uploaded by the loop itself.

## Stop rule and release

Stop when no label changed between the last two rounds and nothing is stale, or when the round number reaches the
user's budget. The stop command names which, or why the loop continues (changed labels, stale items after a
combine or sub-factorize, a first round, a changed build). Release only when the user says so. A release is a
local folder: the region labels, the labels with their history, the status of every factor name, the proposed
change of the marker reference, the unresolved items and the provenance. A release while the rule says continue
needs the open-release option, which is recorded, and the user's explicit go. Draft names stay draft in a release.

## Report each round

State: the pass numbers used; items proposed, merged and left provisional per kind; the gate's counts
(contradicted, not contradicted, unresolved, warnings) and any `RECOMMEND` line; programs per light (green, amber,
red, grey); factor names supported and provisional; any combine or sub-factorize and what went stale; the stop
decision and its reason; the path of the review page. For the setup: the models the user chose and why, and the
two reference files with their sha256 (from the packets or the gate report). At a release: the version and the
unresolved count by reason. Call every name you quote draft, supported or provisional, never confirmed, and take
numbers from the files, not from memory.

## Ask the user when

- The marker reference, the anatomy reference or the round budget is missing.
- A model size, a smoothing or a tolerance has to be chosen.
- The gate prints `RECOMMEND revisit lambda / K`, or a program's home and abroad read as two things.
- Two programs should be read as one (combine), or a release is wanted while the rule says continue.
- Any name should become approved.

## What this does not establish

- That a named region is that tissue. The gate only removes labels the anatomy reference rules out.
- That a supported name is right: it cites genes the factor distinguishes by, nothing more.
- That a green light makes a name true: the light is about place, the status about the name.
- That the loop converged to the best names.
