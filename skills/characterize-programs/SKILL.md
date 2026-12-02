---
name: characterize-programs
description: >
  Work out what one or a few labels of a layer are (a factor, a cell cluster, an external label), or which label
  carries a named biology: marker genes, size and location, which cells carry it, its neighbours, and a DRAFT
  name. Use for "what is factor K", "what is cluster X", "is this name right", "which factor is the immune / X
  program", "where is factor K", "top genes of K", "is A next to B". A whole layer: annotate-factors.
---

<!-- This file is kept in cartoagent-lite (skills/characterize-programs/; lite/skills/characterize-programs/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Characterize programs

Work out what one or a few labels of a layer are, or which label carries a biology the user names. A label is a
factor of a pixel model (a transcriptional program), a cluster of segmented cells, or a label brought from
elsewhere. The evidence is, in this order: the label's marker genes, its size, where it lies, which cells carry it,
what it sits next to. The result is a description with a DRAFT name.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read the Dataset over https. The genes, the size of each label, the factors
that carry a gene and the hosts of a factor come from small tables and the hexagon file the Dataset publishes: no
punkst. Maps, the composition and crosstab of regions and the neighbours read the molecules inside regions with
punkst: a region of a few hundred micrometres takes seconds to a minute. Whole Samples are not read by the scripts.

A label means something only inside one model of one Dataset: label 7 of one model has nothing to do with label 7
of a model with another number of factors. The names a Dataset publishes are often written by an AI, one label at a
time, and are often wrong. Read the genes, and call every name a DRAFT until the user approves it.

## What can be done

| Task | No install (the scripts) | The installed command |
|---|---|---|
| every label of a model with its size and top marker genes, from the published tables | yes | yes |
| the marker genes of chosen labels, with the share of each gene the label holds | yes | yes |
| whether a gene is on the panel; which labels carry a gene's counts | yes | yes |
| one label against all others as a marker dot plot, for the whole Sample or inside regions (skill `marker-dotplot`) | yes | yes |
| a map of the label in a region (skill `spatial-maps`); its share of regions (skill `compare-conditions`) | yes | yes |
| which cell clusters carry it in regions, or how another model splits it (skill `compare-annotations`) | yes | yes |
| hosts: which factors lead the hexagons that hold a factor's signal | yes | yes |
| neighbours: do two labels sit next to each other, region by region, with soft and hard labels, disk and ring, calls for one label and a plain figure of all labels | yes | yes |
| the map, composition or crosstab of a whole Sample | not yet | yes |
| a label against its most similar labels; stand-in markers for a gene the panel lacks | not yet | yes |
| the grid figure of the calls, and the other forms of the neighbours figure | not yet | yes |
| the vetting row of a factor, a reference cell type, per-Sample scope in a Multi-sample dataset | not yet | yes |
| approving a name and keeping it in a Names table | no | yes |

When the user asks for a "not yet" row and only the scripts are there, say so in one sentence and offer what the
scripts do. Do not compute a missing part with code of your own.

## 0 · Read the label by the kind of its model

| Kind of model | Read its labels as | Typical trap |
|---|---|---|
| factors of a pixel model | transcriptional programs: a cell type, a state, a subcellular or niche program | one factor holding two neighbouring compartments; a name for a cell type the panel cannot confirm |
| clusters of segmented cells (or of square bins) | cell types; mixed clusters are common | a cluster that inherits a neighbour's transcripts through the cell outlines |
| labels from elsewhere | cell types or programs, depending on the source | ask the user what the source is |

## 1 · From a named biology to labels

1. List every label with its top genes and size. Choose the candidates by genes, never by name.
2. Check which canonical markers are on the panel. A marker that is not measured cannot support a name.
3. For a few marker genes, see which labels carry their counts.
4. **Two or more candidates, or none clearly:** show them with genes and size, and ask which to use.

## 2 · Genes

- Read past the top five. A canonical marker at rank 12 matters when the label holds most of that gene (the share
  of the gene's counts the label holds).
- The published marker table comes from the fit on the whole data. A region can differ: draw the dot plot inside
  two or three regions (skill `marker-dotplot`), with the label against all others in its layer.
- Ranking by fold change instead of p-value helps rare labels, whose p-values are weak.
- A label below about 0.5% of the Sample is often noise or a mix: describe it by genes and mark it "unclear". A
  label with no marker row is "empty".

## 3 · Where, and in which cells

- Draw the label alone on a map of a region (skill `spatial-maps`). Is it compact (a structure), a lining or an
  edge, diffuse, scattered? Look at every image.
- "Is the label specific to structure X?": compare its share inside all X regions with its share of the Sample
  (skill `compare-conditions`; skill `define-regions` finds the regions). Tight outlines leave out capsules and
  borders: repeat with a wider region.
- Which cell clusters carry it: the crosstab of the cell clusters against the model in regions (skill
  `compare-annotations`). Read the share of the label per cluster (`frac_of_b` when the model is layer B). Several
  clusters = a shared program (a state, a niche). When the top cluster itself splits over several programs
  (`frac_of_a`), its name does not transfer to the label. Quote `both_coverage` with every crosstab.
- How another model splits or merges it: the crosstab of the two models in the same regions; all matches by genes
  are in skill `compare-models`.
- One region is an anecdote: check the same label in two or three structures. Shared top genes = one program.

## 4 · Where the signal lives (hosts)

A hot spot shows a factor's peak; hosts show where most of it is. For factor K, each hexagon's lead factor is taken
with K left out, and K's signal is added up by that lead. Per lead the table gives `fraction` (the share of K's
signal on hexagons that lead leads), `hex_fraction` (how common that lead is) and `enrichment` (their ratio; 1 = no
more than the lead's own frequency). With named groups of factors it also gives K's mean level in the hexagons each
group leads. Hexagons hold neighbouring cells: say co-location, never "the same cells". No number here is a test.

## 5 · Does it sit next to another label? (neighbours)

For "do A and B sit next to each other", "do they co-localize", "what is in the neighbourhood of K". Pairs of
labels in **different** 2 µm pixels within a distance are counted, region by region, against a null fitted inside
windows; the same pixel is never counted. The pairs table gives, per region, pair and distance: `fold` (pairs seen
over pairs expected), a 95% interval from resampling the windows, the windows used and whether the row is
`supported`. The distances are disks (within 7, 15, 30 µm) and the rings between them.

- **The null.** Each label keeps its own number of neighbours, and its own clumping is left out. Keep every label
  apart: merging the others into one label is another null and changes the expected counts.
- **Soft labels share probability between labels**, so part of a disk signal can be the decoder mixing two labels,
  not two programs side by side. The ring (no pixel pair in common with the disk) and the run with hard labels
  answer that: quote both with every claim, and do not call a pair the hard run contradicts.
- **Choose the regions by a rule that does not use partner B**: by the focus label alone, by anatomy or by a third
  label. Regions picked where A and B are both present make the result true by construction. Say the rule.
- A region too small for 8 windows gives estimates only: say how many regions were testable.
- A fold is relative to the label's other neighbours: below 1 means "less than its share", not repulsion.
- **Calls for one label**: clear, testable, estimate only, not estimated. Replicated = clear in at least two
  thirds of at least three testable regions, and clear in the opposite direction in none.
- **The figure of all labels** is one dot plot with the same labels on rows and columns. Dot size = the share of
  the row label's neighbours that are the column label (so A next to B and B next to A differ). Dot colour = log2
  fold of the pair, the same both ways. The diagonal is a label next to itself, measured against another null: it
  says how much the label clumps and is not comparable with the other cells. A big pale dot is a common neighbour
  that is there because it is common; a small dark red dot is a rare neighbour that is there more often than
  chance. The figure holds no caption: give the text of its caption file with it.
- Before you claim a neighbourhood from the figure, compare the disk with the ring and soft with hard labels, then
  read the calls for that label. Show a map of the two labels in one region next to it (skill `spatial-maps`).
- The gates and the call rules were chosen in earlier analyses; the settings file states the values used.

## 6 · Cell type or program? The shared-core test

Decide the kind of name from the **genes the label keeps in every context where it appears** (its shared core: the
top genes common to its published markers and its markers in two or three structures), never from how widely it
spreads and never from its size.

| Shared core | Name it as |
|---|---|
| a lineage marker set that only one cell type expresses (canonical, on the panel) | a cell type |
| a function any lineage can run (a stress, signalling, metabolic, proliferation or secretion module) | a program ("GENE1+ GENE2+ program", or a functional name) |
| only ambient or background genes, or a single gene | no name: genes only, marked "unclear"; it is not a program either |

The one-line test: **could a different lineage run this?** If yes, it is a program, even when the published name is
a cell type and the label sits mostly in that cell type's territory.

**The asymmetry of error.** A program name that turns out to be a cell type is mild imprecision; a cell-type name
on what is really a cross-lineage program hides biology. Under real uncertainty prefer the program name and say
why. This does not apply to the third row.

Rules for the draft name:

1. **Cell-type name** ("B cell"): only when the top genes are canonical for that type, the markers are on the
   panel, and the crosstab against a layer of cell clusters agrees.
2. **Type plus genes** ("Macrophage (CD163+ LYVE1+)"): a subtype supported by specific genes.
3. **Genes only** ("GENE1+ GENE2+"): mixed evidence, a program spread over several cell types, or one seen in
   several contexts. Add "(X-like)" when location and cell mix suggest a type the panel cannot confirm.
4. **Two biologies in one label**: name both and add a note.
5. **Published name**: keep it only when the genes support it. Flag every such name the genes contradict.

## 7 · Report and ask

Per label: the top genes with their source (published, or which region) and the markers the panel lacks; its size;
where it lies (the map, its share inside the structures against the whole Sample); which clusters carry it (with
the coverage); how other models split it; its hosts and neighbours when measured (soft and hard, disk and ring);
the shared-core call with the genes it rests on; the DRAFT name with your confidence; questions for the user. Keep
every hedge and every negative call as found: a label read as noise or "unclear" stays so in the summary. Quote
every number from a table.

## Ask the user when

- several labels qualify for a named biology, or none does;
- a name would change: every DRAFT is approved or renamed by the user, never by you;
- the source of labels brought from elsewhere is unknown;
- the regions for the neighbours are to be chosen;
- bounds of a zone or structure that you read off a map go into a figure.

## Pitfalls

- Legends and tables show the published name. Until names are approved, write "AI-generated name (DRAFT)" in
  captions, or show the labels by number.
- Detected circles can sit off-centre on irregular structures: look at the map before reading "share inside X".
- Lead with effect sizes (shares, folds, `log2oe`): with this many molecules every p-value is tiny.
- A program whose top genes look like ambient RNA needs a check against the Dataset's own background, not
  against a gene list from another tissue.

To name every label of a layer at once, or to vet a layer's names, use the skill `annotate-factors`; for the dot
plot, the skill `marker-dotplot`; for maps, the skill `spatial-maps`; for regions, the skill `define-regions`; for
the composition of regions, the skill `compare-conditions`; for crosstabs, the skill `compare-annotations`; to find
the Dataset, its models and its panel, the skill `find-datasets`.
