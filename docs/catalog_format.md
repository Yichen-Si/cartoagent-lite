# Catalog, anatomy and proposal files of the spatial annotation loop

The loop (`skills/spatial-annotation/SKILL.md`, `runbooks/annotation_loop.md`) reads two files the user's project
writes, the **marker catalog** and the **anatomy file**, and exchanges two files with the naming agent: the **evidence
packets** it reads and the **proposals** it writes back. cartoagent-lite ships none of their content: no term, no marker gene,
no structure list. Every example below is synthetic (`term_*`, `g<i>`). The labels file these flow into is annotview's
`labels_<name>.json` (`runbooks/tree_regions.md`, "Label file").

The code is the specification: `cartoagent_lite/catalog.py` (catalog, universe, packets, proposals) and
`cartoagent_lite/anatomy_gate.py` (anatomy file). Where this page and a module docstring differ, the docstring is right and this
page is the bug.

## The marker catalog

One row per term. Read by `catalog check / evidence / merge`, `anatomy_gate` (terms, synonyms, parents, stage windows,
adjacency) and `factor_catalog --markers` (the starting catalog the proposed diff is written against; it is never edited).

**TSV.** A header row, then one row per term; tab-separated; list cells separated by `;`; lines starting with `#` and
blank lines are skipped.

```
term	parent	synonyms	positive	negative	stage_min	stage_max	location	adjacent	sources
term_a			g0;g1				outer layer		catalog v1
term_a1	term_a	term_a_one	g2	g7	2	4		term_b	note 3
term_b			g3;g4						catalog v1
term_c			g5
```

**JSON.** `{"terms": [{...}, ...]}` or a bare list of the same objects. Lists may be JSON lists or `;`-separated
strings; `"stage": [min, max]` may replace `stage_min` / `stage_max` (not both in one term).

```json
{"terms": [{"term": "term_a", "positive": ["g0", "g1"], "location": "outer layer"},
           {"term": "term_a1", "parent": "term_a", "synonyms": ["term_a_one"], "positive": ["g2"],
            "negative": ["g7"], "stage": [2, 4], "adjacent": ["term_b"]}]}
```

| Field | Required | Meaning |
|---|---|---|
| `term` | yes | the name a label resolves to; unique, case-insensitive |
| `parent` | no | another term; the gate reads ancestry (an absent parent contradicts its children) |
| `synonyms` | no | other names of the term; a label equal to a synonym resolves to the term |
| `positive` | yes, ≥ 1 | marker genes expected in the term's factors and regions |
| `negative` | no | genes that argue against the term (subtracted in the overlap score) |
| `stage_min`, `stage_max` | no | a numeric window in the catalog's own stage scale; either end may be open |
| `location` | no | free text, carried into the packets (every catalog hit's `location`) |
| `adjacent` | no | terms expected to touch this one; read both ways by the gate's adjacency check |
| `sources` | no | where the row came from (citation, database release, an agent pass); free text |

Refused, all errors reported together: an unknown column or key; an empty term; a duplicate term, or a synonym naming
another term (case-insensitive); an unknown parent; a parent cycle; an `adjacent` name that is no term or synonym, or the
term itself; no positive marker; a gene both positive and negative; a marker holding a comma or a space (a cell separated
with `,` instead of `;`); a stage that is not a finite number; `stage_min > stage_max`; a JSON term with both `stage` and
`stage_min` / `stage_max`.

Check a catalog, and how many of its markers the panel carries:

```
python -m cartoagent_lite.catalog check --catalog markers.tsv --universe fine.model.tsv
```

`CATALOG_OK` lists the terms with no positive marker on the panel: they are untestable and never reported as hits.
They are counted on the `--universe` list only; when the region fit has a longer list, run `check` again with the
region model's `model.tsv` as `--universe`.

### The universe

The genes a factor's genes were drawn from: the first column of a punkst `model.tsv` (header `Feature ...`), or a list
with one gene per line (optional header `gene`). Duplicates refuse, including two genes equal up to case: catalog
matching is case-insensitive.

One universe per model. `--universe` is the program model's (K_fine) `model.tsv`: program and domain packets.
`--region-universe` is the region model's (K_low) `model.tsv`: factor and region packets. The region fit usually keeps
the full gene list while the program fit may drop technical genes, so the two lists can differ. Without
`--region-universe`, `--universe` serves both models. Each packet's overlap is computed on its own model's universe, and
`catalog evidence` refuses when any gene the annotview build lists for a model is not in that model's universe (the
universe is then not the panel that model was fitted on). Region genes are ranked on the hex build's feature list, not on
the region model's, so `annotview build` refuses a region model (K_low seed model) whose gene list differs from the hex
build's features: the region fit must use the full feature list.

## The anatomy file

One row per section of the annotview build: what the person who knows the specimen says about that section. Read by
`anatomy_gate check / run`.

**TSV.** Same reading as the catalog. Structure lists are `;`-separated; `adjacent` cells hold pairs `a|b`, several
separated by `;`.

```
section	plane	stage	present	absent	not_in_field	not_identified	adjacent	rois	note
0	transverse	3	term_b	term_a	term_c			roi_0.geojson	synthetic
1	transverse	6	term_a1			term_b	term_a1|term_c
```

With the catalog above: section 0 rejects any label resolving to `term_a`
or its child `term_a1` on a region lying only in section 0; section 1 says nothing against `term_b` (not identified is not
absent).

**JSON.** `{"sections": [{...}, ...]}` or a bare list; `adjacent` as `[["a", "b"], ...]` or `["a|b", ...]`.

| Field | Required | Meaning |
|---|---|---|
| `section` | yes | an integer: the build's section id (`sections/sections.npz`, the `sec` array of `<name>.json`) |
| `plane` | no | free text (transverse, sagittal, oblique ...), carried into the report |
| `stage` | no | a number in the catalog's stage scale; a term whose window excludes it gets a warning |
| `present` | no | structures seen in this section |
| `absent` | no | structures that cannot be in this section. **The only list that rejects a label** |
| `not_in_field` | no | structures outside the imaged field. Warns, never rejects |
| `not_identified` | no | structures looked for and not found. No evidence of absence |
| `adjacent` | no | pairs of structures expected to touch in this section |
| `rois` | no | file names of ROIs drawn for this section, carried, not read |
| `note` | no | free text, carried, not read |

Every structure must resolve to a catalog term or synonym (case-insensitive). Every section that holds a region or a fine
domain needs a row (a row may list nothing: a section left out would pass every label unchecked), and every row must name a section of
the build. Refused, all errors reported together: an unknown field; a section that is not an integer or appears twice;
a stage that is not a number; a structure the catalog does not know; a structure in two lists of one section; a structure
absent or not in field while one of its children is present; an adjacency cell that is not a pair, or pairs a structure
with itself.

```
python -m cartoagent_lite.anatomy_gate check --anatomy anatomy.tsv --catalog markers.tsv --view annot/ --name <name>
```

How a label is judged (region labels and fine-domain tags; factor and program names are not gated): a label resolves to
a term by its whole text (term or synonym), else by the `term:` its proposal declared; no substring search. It is
**contradicted** when the term or a catalog ancestor is listed `absent` in every section its region (or fine domain)
covers. Then the label becomes `unknown`, the old label stays in `prev` and `history`, and the next round proposes again.
Everything else is **not contradicted**, never "confirmed". A term contradicted in two or more distinct passes, or a
region contradicted in two or more passes under two or more terms, earns a `RECOMMEND revisit lambda / K` line in the
report; nothing is changed automatically.

## Evidence packets (what the agent reads)

Written by `catalog evidence` from an annotview build; never edited by hand.

```
{"name", "build", "round", "catalog": {path, sha256, terms}, "universe": {source, n, sha256},
 "region_universe": {source, n, sha256} or null (null: "universe" served both models),
 "settings": {top, stage, kinds, match, query}, "rules": [...],
 "items": {kind: {id: item}}}
```

| Kind | In round | Item fields |
|---|---|---|
| `factor` (domain-seed consensus factor, K_low) | 0 and later | `top`, `specific` (gene, value), `catalog` (hits), `evidence_genes`, `technical` when excluded; from round 1 `label` and `regions` (every `[layer, region, share, label]` whose mix lists it) |
| `program` (fine program, K_fine) | 0 and later | as `factor`; from round 1 also `home_tiers` (the build's home verdicts with lights), `home`, `abroad` (pair_verdicts.tsv rows: bed, verdict, light, enrichment, residency; plus `presence`, the rule-v1 label, when the table has `presence_v1` — the light is then derived from it, and `verdict` stays the pre-v1 record code; abroad rows are locations, a second site needs 'program supported') |
| `region_<layer>` | 1 and later | `hex`, `sections`, `genes` (region-specific), `comp` (consensus factors with share and current label), `programs` (fine-program mix with labels), `fine_domains`, `catalog`, `label`, `rejected` (`{term, pass}` the anatomy gate contradicted), `evidence_genes` |
| `domain` (fine domain) | 1 and later | `kind` (small / rescued), `unit`, `program`, `program_label`, `hex`, `sections`, `region` per layer, `label`, `rejected`, `evidence_genes` |

`--kinds` writes packets for some kinds only (`region domain` for step 5, `factor program` for step 9); a proposal for
any other kind then has no packet and the merge refuses it. A build home tier whose verdict differs from
`pair_verdicts.tsv` refuses (two home-check runs).

A catalog hit is `{term, parent, score, p_pos, h, K, n, N, genes, p_neg, neg_genes, off_panel, in_window, location}`: a one-sided
hypergeometric tail of the positive markers in the item's genes, minus the same evidence for the negative markers
(`score = -log10 p_pos + log10 p_neg`), the top 5 terms by default (`--top`). `in_window` is `false` when `--stage` falls
outside the term's window: reported, never dropped.

Round 0 has no region, no domain, no current label and no home verdict: factor names come from genes alone.

## Proposals (what the agent writes)

```json
{"name": "<name>", "build": "<build>", "round": 0,
 "proposals": {"program": {"3": {"label": "term_a", "genes": ["g0", "g2"], "term": "term_a",
                                 "confidence": "proposed", "note": "g0 top-1", "sources": ["catalog v1"]}},
               "factor":  {"1": {"label": "unknown", "genes": []}}}}
```

| Field | Meaning |
|---|---|
| `label` | the proposed name; required, non-empty. `unknown` is a valid label |
| `genes` | the genes the name rests on; each must be in that item's `evidence_genes` |
| `term` | the catalog term the name means, when the label is free text (the gate and the diff read it) |
| `confidence` | free text; default `proposed`; forced to `provisional` when no gene is cited; `stale`, `combined` and `anatomy_gate...` are the tools' and refuse |
| `note` | free text, kept in the evidence |
| `sources` | where the reasoning came from (literature, database, web page, model); a list or a `;` string |

`name`, `build` and `round` must equal the packets'. Refused, all errors reported together: a kind or id with no
packet; a field outside the six; an empty label; a cited gene outside the item's `evidence_genes` (the agent was not
shown it); a reserved confidence; a `|` in `term`, `note` or a source (the evidence parts are split on ` | `, so a note
could otherwise declare the term the gate judges). The pass is merged through `annotview.merge_labels`, so history and `prev` are kept; the cited genes, term,
sources and note become the label's evidence text (`genes: g0, g2 | term: term_a | sources: ... | note: ... | round 0`).

A name is only **supported** in the factor catalog (`factor_catalog build`) when it is not `unknown`, not `stale` or
`provisional`, cites genes that are all among the item's top or specific genes, and at least one cited gene is among its
specific (distinguishing) genes.
