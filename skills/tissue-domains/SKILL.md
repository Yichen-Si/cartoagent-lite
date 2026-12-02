---
name: tissue-domains
description: >
  Map the tissue domains of one Sample in three layers: Tissue regions, and Large and Small program domains, each
  program checked by the home check; a quick route with no new fit, from the hexagons a Dataset publishes, and a
  full route with seed fits on a server. Use for "tissue domains", "domain map", "partition the tissue", "tissue
  regions", "thin structures under the floor", "home check".
---

<!-- This file is kept in cartoagent-lite (skills/tissue-domains/; lite/skills/tissue-domains/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy.
     Provenance: the full route was authored 2026-10-06 by ChangHee Lee with the tissue-domain pipeline of
     cartoagent-lite; rewritten 2026-12-02 as the one skill both packages share, with the quick route and the
     report rules of cartoagent's skill of the same name. Import record: PROVENANCE.tsv. -->

# Tissue domains

A domain map answers four questions about one Sample: where each tissue is, which programs dominate contiguous
areas, which thin structures lie inside or between those areas, and whether each program carries its own genes
there. There are two routes. The quick route cuts the hexagons of a factor model the Dataset already publishes into
domains and classes; it takes minutes and needs no new fit. The full route fits a small-K domain model several
times and gives all three layers with their checks; it takes hours and needs a server.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** The quick route runs anywhere that can read the Dataset over https (it reads the model's
hexagon file with Python; no punkst). The full route needs a server and local data: the Sample's molecules on
hexagons as local files, the fine model's fit, and punkst for the seed fits. It cannot run in a hosted session, and
never on the login node of a cluster.

Every value of the steps (floors, bands, bars, K) was set on one study. It is an option or a declared setting, never
a silent default: say which values a run used. Every name stays a draft until the user approves it.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| quick route: domains and classes from a published model's hexagons, as CartoScope ROIs, with a map and its caption file | yes | yes |
| the groups under the size floor, ranked (the sub-floor sweep) | yes, written with every partition | yes |
| class labels from the user (drafts), merged classes | yes | yes |
| the quick route inside ROIs or a box | yes | yes (ROIs) |
| the class tree as a page, and ROI sets at mixed granularity (a coarse cut with some classes opened up) | not yet | yes |
| molecules per hexagon in the sub-floor table | not yet | yes, from a local prep |
| full route: Tissue sections, Tissue regions (peel or tree), Large and Small program domains, fragment pools, the home check, figures | yes, on a server with local data | yes, on a server or a laptop with local fits |
| the full route from a deployed Dataset (the prep of the Sample's molecules is made for you) | no: the prep and the fits are yours | yes |
| values from a Parameter file, stops that ask the user, a Record of each run | no (a declared dataset profile and one config) | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer what the
scripts do. Do not compute a missing part with code of your own.

## The three-layer contract

| Layer | What it is | Drawn from | Kept when |
|---|---|---|---|
| **Tissue regions** | areas of similar overall gene make-up that return across seed fits; every in-tissue hexagon ends in exactly one region, and what no stable region takes is "unassigned tissue". Regions belong to slide-wide **Tissue classes** | a small-K domain model, fitted with several seeds (peel: the residue is refitted round by round, in two draws; or tree: a per-section tree cut by a penalty) | the region returns across seeds; of the two peel draws, the draw of record is the one with the larger stable share; a region that needed more than one attempt or does not return in the other draw is "draw-dependent" |
| **Large program domains** | contiguous areas at or above the area floor where one program of the fine model dominates; "rescued" ones belong to programs that their Tissue region's average hides | the fine model (the high-K fit being named) | the home check: the program's own pair (the program, its domains) is 'program supported' and the program is not on the known-noise list |
| **Small program domains** | thin or small coherent structures of one program under the floor (a sheath, an epithelium, a vessel wall, a nerve) | the fine model | admitted by coherence, a shape test, a distinct gene profile, ownership and two nulls; then kept by the home check as above |

- **Regions and program domains are not nested.** One Tissue region can hold several Large program domains, and one
  Large program domain can cross region borders. No domain is 100 % one program: one program dominates it.
- **Fragment pools are proposals.** Pieces of one program too small to be a Small program domain are pooled over the
  Sample. A pool is never a domain, never enters the home check and never counts as a layer. Serial sections need an
  alignment before "the same place" means anything.
- **Nothing is dropped silently.** A unit or rescued domain that is not kept stays in the tables with its label.
  Never report one as a structure.
- **Slide-wide fits, per-section judgements.** The seed fits, the domains, the class cut and the classes are
  slide-wide, so one tissue is one Tissue class on every Tissue section. The in-tissue cut, every enrichment, the
  nulls and the references of the home check are per section. One section gives exactly the no-section result.
- **The quick route gives only part of the contract.** Its domains are Large program domains of the model used, and
  its classes group them by the similarity of their factor make-up. The classes are not Tissue regions (no seed
  stability), and there are no Small program domains and no home check. Say so in every report built on it.

## 1 · Choose the route and the models with the user

| | Quick route | Full route |
|---|---|---|
| needs | a published factor model with a hexagon file | the Sample's molecules on hexagons as local files, seed fits of a small-K domain model, the fine model |
| time | minutes | hours per Sample; a cluster for large Samples |
| gives | classes and domains as one CartoScope ROI file, a map, the groups under the floor | Tissue sections, Tissue regions and classes, Large and Small program domains, fragment pools, home-check labels, region composition, figures |

- The fine model is the factor model whose programs are being named. For the quick route the model sets the
  granularity: a lower-K model gives tissue-scale domains, a higher-K one program-scale patches.
- The size floor of the quick route and the K of the domain model of the full route have no default: ask.
- Where the values come from (the user's own choice, or another study's) is the user's call. Never make up a value
  to get past a stop, and never borrow another Dataset's values silently.

## 2 · The quick route

1. **Partition** with the chosen model and values. Open the map and look at it yourself, then show it to the user.
   The printed numbers (coverage, the share under the floor, boundary density, the number of domains) advise; they
   do not pick a run. Change the model, the smoothing and the floor as the user directs; the user decides from the
   maps.
2. **Read the groups under the floor, always.** A size floor can leave out every instance of a small tissue. A
   program whose mass under the floor sits in a few groups needs a follow-up (overlap with ROIs, the composition
   of the neighbourhood, marker counts) before any count or conclusion built on the partition is trusted. A group
   under the floor is a candidate, never a finding.
3. **Label the classes with the user.** Show one table of the classes (their leading factors, with the model's draft
   names) beside the map; look closer only at the unclear classes. Write the user's labels into a labels file and
   run the partition again with it. Two classes given one label merge. The labels are drafts until the user
   approves them.
4. **CartoScope, only when asked.** The ROI file is uploaded through skill `cartoscope-roi-geojson` and kept in a
   Bookmark through `cartoscope-bookmark`, with the approvals those skills ask for.

## 3 · The full route

1. **Inputs and a dry run.** The prep of the Sample, the fine model's fit and the seed fits are named in one
   config. The dry run must pass before anything runs; read every warning to the user and record the answer.
2. **Seed fits** of the domain model (several seeds; the peel needs at least two).
3. **Tissue sections.** Look at the section review figure and its table with the user. A wrong grouping is fixed
   with skill `section-identification` (a pinned grouping), never by tuning the detection to one slide.
4. **Kit, then peel or tree.** The kit cuts the domains of the first seed into Tissue classes with a gap rule; the
   peel (two draws) or the tree turns them into Tissue regions.
5. **Thin tier, then the home check.** Small program domains and fragment pools, then the label of every pair.
6. **Figures**: the overview (regions, Large program domains with rescued ones outlined, Small program domains, a
   composite) and the zoom windows. Look at both (below).

Stops that are results or need the user's ruling:

| Stop | What to do |
|---|---|
| a value is missing | it is named; ask the user where the value comes from |
| the Tissue sections need review | show the review figure and the table; the user accepts, pins a grouping, or says there is one section |
| NO-CLEAN-CUT | a completed result, not an error: the gap rule found no clean cut between Tissue classes, so there are no Tissue regions and the later stages do not run. Report it with the gap lines of the kit report. Never set a cut by hand or borrow another Dataset's |
| a descended kit | too few domains reached the gap rule's band at the area floor, so the kit cut at a lower floor. Show the kit report and the two class tables it wrote (classes by section, classes by seed). Go on only on the user's ruling |
| a stale or damaged stage | say which stage and why. Never delete a stage directory yourself; remove it and everything after it only on the user's word |

## 4 · Names in reports

Use the plain names in anything a person reads, and say what each layer is the first time it appears. The code's
terms stay in file names and tables.

| In the code and files | Name in reports |
|---|---|
| peel bed `P<b>`, tree class | Tissue region |
| RESIDUE bed; `draw_dependent` | unassigned tissue; draw-dependent region |
| kit class | Tissue class |
| coarse domain, bed `L<f>`; coarse family `CF<f>` (`rescued`) | Large program domain; rescued Large program domain |
| thin unit `T<f>` | Small program domain (with its kind) |
| kind `satellite` / `background` | flagged by the nulls; not a structure |
| `kept`; `presence_v1` | program supported; the rule's own words for the other labels |
| fragment pool `kind`: `structure_fragments` / `dispersed` | structure fragments / dispersed cells of program X (proposals) |
| `background_flag` | background-flagged program (rare-gene catch-all) |
| `DOM.<LABEL>` / `DOM.<LABEL>/D###` of the quick route | class / domain of the partition |

## 5 · The naming loop

Program names are built, not given. A fine model arrives with guesses from top genes; this skill is the
localization and test step of the loop.

1. **Guess** from the genes (the names a Dataset publishes are AI-generated drafts; skill `characterize-programs`).
2. **Localize**: Large or Small program domains, structure fragments, dispersed cells, or nowhere coherent; which
   Tissue regions hold it (the region composition table of the home check).
3. **Test**: is the program's own pair 'program supported', and is the program background-flagged?
4. **Revise** the draft names: a cell type that sits as dispersed cells, a program that lines a known structure, a
   name withdrawn when its tissue is absent or the program is background. Region names, read from program names,
   are revised with them.
5. **Repeat** on the next Tissue section, Sample or Dataset: a name that holds across them is a finding.

Name Tissue regions by tissue, from their composition in the fine programs, never from their top genes by raw
count: ubiquitous genes lead nearly every region. The user gives the tissue name; keep the suggestion beside it.
The loop over regions, domains and factors with its gate and stop rule is skill `spatial-annotation`.

## 6 · Honest labels

- Write the home check's labels as they are: **program supported**; **genes only**, always naming the passing
  genes; **no qualifying core evidence** (never 'absent'); **unassessable** (no measurable core gene, or no program
  mass in the bed). A program on the declared list reads AMBIENT-DECLARED: it was declared ambient before any test
  and has no presence label. The descriptive record codes (GENUINE, MIDDLE, INCONCLUSIVE, NOTPROG-...) never mean
  'program supported' and stay out of figures.
- Every name you quote says its standing: provisional (named from its genes) or supported (localized, and its own
  pair 'program supported'). A figure that shows draft names says "draft names" in its caption file.
- Read the calibration of the home check before reporting any label. Without a controls file it is UNDERPOWERED,
  and every label is descriptive: say so. MISCALIBRATED (a control misbehaved) means the kept programs cannot be
  relied on.
- A background-flagged program gets no biological name ("background (rare-gene catch-all)") until the user rules.
  The flag removes nothing.
- Spill-over from a neighbouring home has no confirmed case: call it a "boundary-pattern candidate".
- A Tissue region is not an anatomical label, a Small program domain is a claim about its program only when its
  own pair is program supported, and an admitted fragment pool is a proposal whatever its null ratio.
- A quick partition is a description of one model's map: no test stands behind its classes.

## 7 · Look at the figures

Open every image and look at it yourself before reporting it: the map of each partition, the section review
figure, the overview and the zooms. Check the orientation against how the user sees the Sample in CartoScope,
that unassigned tissue or the area under the floor is not most of the Sample, that the zoom windows land on real
anatomy, and that draft names are said to be drafts. Report what you saw, not what the figure was meant to show.

## Done when

Quick route:

- the model and values were chosen by the user from the maps, and are written down with their reasons;
- the groups under the floor were read, and every program they flag got its follow-up or is reported as open;
- class labels are drafts unless the user approved them.

Full route:

- the dry run passed, and every warning was read to the user and answered;
- the Tissue sections were reviewed by the user (or set by a file, or said to be one);
- the kit has a cut, or NO-CLEAN-CUT is reported as the outcome with no override; a descended kit was ruled on by
  the user before the peel ran on it; on the tree route the penalty, the rule that set its cut and the excluded
  technical factors are reported;
- peel route: both draws are done, the draw of record is chosen and the draw-dependent share is reported;
- Small program domains kept, rescued Large program domains kept and fragment pools are reported as three separate
  numbers, the pools labelled proposals;
- the calibration is reported; the figures were drawn and looked at;
- on a cluster: every job's memory and time were read back; the first run on a new Dataset is a pilot.

## Report back

Quick route: the model and values, the printed numbers, the classes (with draft labels) and domains, the
candidates under the floor and their follow-ups, the files written, and one sentence that the classes are not
Tissue regions.

Full route: the Tissue sections (count, source); the kit's cut, floor and number of domains and classes (or
NO-CLEAN-CUT); per draw the stable share, the draw of record and the draw-dependent share (tree route: the penalty,
the classes, the cut rule); the number of Large program domains; Small program domains admitted and kept; rescued
domains kept; fragment pools reported and admitted, labelled proposals, with their kind and how many are
borderline; the background-flagged programs; the calibration; the suggested composition of each Tissue region for
naming; the figure paths; and the values used, with where each came from.

## Ask the user when

- choosing the route, the fine model, the domain model's K, or a value;
- the Tissue sections, a descended kit, the tree's penalty or a stale stage stop the run;
- naming a Tissue class, region or program, or approving any name;
- before a long cluster run, or anything uploaded to CartoScope.
