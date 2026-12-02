---
name: annotate-factors
description: >
  Name every label of one layer at once (LDA factors, cell clusters or external labels): evidence per label, the
  agent's annotations, checks, DRAFT names in a names table; approval only on the user's word. Use for "name all
  factors", "re-annotate", "name the clusters", "name the new fit", "are these names right". One factor in depth:
  characterize-programs.
---

<!-- This file is kept in cartoagent-lite (skills/annotate-factors/; lite/skills/annotate-factors/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Annotate factors

Name **every label of one layer jointly**: the factors of a pixel model, the clusters of segmented cells or of
square bins, or the labels of a model that came from elsewhere. The work has four parts. The evidence is read from
the Dataset: per label its marker genes, its abundance, how many markers support it and how specific each marker
is. The annotator (you, the agent of this session) reads one prompt that holds all labels and writes one answer
file. The answer is checked against the evidence. The names go into a names table as drafts, and stay drafts until
the user approves them.

The evidence, the prompt and the checks follow cartloader's scheme for naming all labels at once (its prompt
"joint.v2"), with the agent in place of an API call. No API key is needed and nothing leaves the machine.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read the Dataset over https. The evidence comes from two small tables the
Dataset publishes for the model (its gene-by-label counts and its marker table): no molecules are read, and it takes
seconds.

This is the breadth pass. For one label in depth (maps, markers inside regions, which cells carry it, what it sits
next to) use skill `characterize-programs`.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| the evidence of every label from the published tables, and the prompt (factor models, cell clusters, square-bin clusters, external models with published tables) | yes | yes |
| candidate labels for the tissue, as suggestions or as a closed list | yes | yes |
| several prompts for a large model, each listing the other labels for contrast | yes | yes |
| checks of the answer: every label once, the answer's form, no gene that was not shown for the label | yes | yes |
| the review table and the table of differences against the names in use | yes | yes |
| a names table whose new rows are drafts; approved and rejected rows are never overwritten | yes | yes |
| where each label is found across the Samples of a Multi-sample dataset, and its markers per Sample | not yet | yes |
| spatial evidence in the prompt: shares inside the user's regions, the cells that carry a label, its neighbours | not yet | yes |
| vetting checks (stability across the Dataset's other models, empty labels, concentration) and a single-cell reference | not yet | yes |
| a model with no published tables (profiles counted from the molecules) | not yet | yes |
| the adversarial check: a second pass told to refute each name | not yet | yes |
| the review page with one card per label, the report page, probes in a region the user draws | not yet | yes |
| the history of every naming pass, a Record of each run, rounds and a release of the names | no | yes |
| an unattended run through an API, on the user's request and with the user's key | no | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer what the
scripts do. Do not compute a missing part with code of your own.

## 1 · Prepare

1. List the models of the Dataset (skill `find-datasets`). **Do not print or open the names in use yet**: you would
   anchor on them.
2. Pick the layer. Its kind sets how to read the labels and the default mode:

   | Kind of model | Read its labels as | Default mode |
   |---|---|---|
   | factors of a pixel model | transcriptional programs learned without segmentation; a factor may coincide with a cell type, or be a state, niche, subcellular or disease program | either |
   | clusters of segmented cells or of square bins | cell types; mixed clusters are common (spill-over, doublets, a square over several cells) | cell type |
   | labels from elsewhere | cell types or programs, depending on the source: **ask the user when unclear** | either |

3. **Organism and tissue: ask the user; never guess.** The tissue line should say the condition too, for example
   "kidney (IgA nephropathy)". Both go into the prompt.
4. **Candidate labels** (optional; the default is an open list). A candidate list is made once per organism, tissue
   and mode: a prompt asks for 80 to 200 labels with 5 to 10 canonical markers each; you answer it, and the answer
   is checked and saved. Candidates are suggestions unless the user asks for a closed list (labels only from the
   list, or Unresolved).
5. **A large model** (more than about 40 labels): ask for batches. Each prompt then lists the other labels with
   their top genes, for contrast.
6. **A Multi-sample dataset** whose model was fitted on all Samples together: the labels mean the same in every
   Sample, so name them once, through any one Sample. Clusters made per Sample are named per Sample.

## 2 · Evidence

Build the evidence. It writes, with one common first part of the file name:

- the evidence file (everything, and the list of prompts) and the evidence table, one row per label: `abundance`
  and `share` (the label's share of all counts), `de_support` and `n_de` (how many marker rows it has),
  `marker_genes` (the top genes by chi-square and by fold change, interleaved) and `specificity` (per marker:
  exclusive, highest, top3 or shared);
- the prompt, or one per batch, and the form the answer must have;
- the names in use, in a file of their own. The prompt leaves them out on purpose;
- a settings file with the values used.

A label with fewer than 5 marker genes is not sent; it is recorded as Unresolved.

## 3 · Annotate (you are the annotator)

**Do not open the file of the names in use, the Dataset's own name tables or an earlier names table before you have
written the answer.**

Read the whole prompt, in parts when it is long. Write the answer file it names: a summary of the Dataset and one
object per listed label. With batches, answer one batch at a time and keep one label style across them. The rules
are in the prompt. The ones that decide most calls:

- **Every listed label exactly once**, by its id. Two labels with one identity get labels that say what separates
  them (state, program, subtype, Sample of origin).
- **Unresolved** only when the markers support no coherent identity (kind `unresolved`, low confidence). A trace
  label with a coherent identity gets that label with low confidence.
- **Specificity decides identity**: exclusive and highest genes define the label; shared genes are context.
- **Never cite a gene that is not shown for that label.** The check rejects a key gene that is off the panel or was
  not shown for the label.
- **Panel limits.** When the defining marker of a type is not on the panel, say so in the rationale and lower the
  confidence. Watch look-alike symbols.
- **Kind of model.** For a pixel model name a cell type only when one type is clearly marked; for clusters say when
  a cluster is mixed.
- A value that cannot be right (a share, a marker): check it against the Dataset before naming, and tell the user.

## 4 · Check the answer

Run the check on the answer file (all batch files together). It stops on errors: a label missing or answered
twice, an invented gene, a key gene not shown for the label. Correct the answer and run it again. An answer written
against an older evidence file can fail: annotate again from the new prompt rather than editing genes until they
pass.

It writes cartloader's two tables (annotations and aliases), and:

- the **validation table**: every error, warning and flag (low confidence, Unresolved, a long alias);
- the **review table**: per label the answer (label, alias, kind, compartment, confidence, key genes, alternatives,
  rationale) beside the name in use and the evidence;
- the **diff table**: the new name against the name in use and against the Dataset's AI name, as `same`, `similar`
  or `different`. This is a triage by shared words, not a judgement;
- the **names table**: `K name status evidence_top_genes evidence_source note`. Every new row has the status
  `draft`. A row the user approved or rejected is never changed: a differing proposal goes into its note.

`status` in the annotations table: `assigned`, `ambiguous` (low confidence) or `unfitted` (Unresolved, or not sent).

## 5 · Show the user

Read the diff table row by row and write the change table for the user,
`K | current | AI name | new | confidence | why`, grouped as:

- **renamed**: a different identity;
- **refined**: the same identity, made more specific (subtype, state, compartment);
- **now unresolved**: a name the evidence no longer supports;
- **AI name wrong**: the Dataset's AI name is contradicted by the genes.

Lead with the changes that touch the user's figures or stated messages. Give the paths of the tables. Never upload
them.

## 6 · Approval

- The draft rows are proposals. **Ask the user** to approve, rename or reject each one.
- For a rename, change the label in the answer file and run the check again.
- Approve only the rows the user approved in their own words. Never approve a row because it looks right.
- A figure drawn with draft names must say "draft names" in its caption file.

## Report

- Layer, kind of model and mode, organism and tissue, candidates (files; open or closed), who annotated.
- Counts: assigned, low confidence, unresolved; the result of the check.
- The change table, then the open questions: low-confidence calls, mixed clusters, external models whose reading the
  user should confirm.
- Paths of the diff table and the names table. Cite every number from a table, never from memory.

## Ask the user when

- The organism or the tissue is not known.
- The source of an external model is unclear, or the mode is not obvious from the kind of model.
- A name in use would change, or a row is to be approved.

## Pitfalls

- Opening the names in use before annotating: the answer then copies them.
- Treating a name that agrees with the Dataset's AI name as confirmed. Agreement is not approval.
- Naming a cell type from one marker, or from a marker the label shares with many others.
- Softening or dropping a hedge when you summarise a rationale for the user.
- Approving rows because they look right. Only the user approves.
