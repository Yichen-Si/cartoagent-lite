# Gates must generalise: a design principle for cartoagent-lite (DRAFT, 2026-10-27)

cartoagent-lite serves many platforms (Stereo-seq/MOSTA, Visium HD, Xenium 5K and v1, Vizgen MERSCOPE), section sizes, depths
and conditions. A gate is any step that removes data, refuses a run or turns a measurement into a verdict. This document
states what every gate must satisfy and audits the gates of one procedure against it.

Why it exists: the MOSTA cross-section matching study of the original analysis (10-27) stacked 14 gates
and many constants; one gate (the lambda cut) was tuned on data. The region-signature gate (lift >= 3, a draft value
never tested on controls) removed 21-43 % of each section's area, much of it real low-contrast tissue (mesenchyme,
muscle, cartilage at 1.5-2x lift), and 25 of the 29 key-side exclusions trace to it. Whether it explains the
INADEQUATE verdict is NOT established: 38 other unmapped regions do not nest, 64 further calls lack a key partner, and
removing a gate changes the region population, backgrounds and test family. Three region
gates had been added one failure at a time; a later matching-space mask covers part of their job. Several values are
gene lists or absolute counts that are absent, or mean something else, on a targeted panel or at another depth.

## The principle (revised after a Codex gpt-6-astra opposite review, 10-27)

A gate is any step that silently excludes data, explicitly refuses a run, filters a diagnostic, makes a recommendation,
stops an iteration, or turns a measurement into a label or verdict. These are different kinds and are audited as such.

Every gate states, in its code and its docs:

1. **Estimand and failure mode.** What it decides, and the failure it prevents: an observed case or a demonstrated
   (e.g. mathematical) failure path, not a hypothetical.
2. **Assumptions and scope.** Platform, depth, size, tissue and condition it was set on, and where it has not been
   checked. Separate questions stay separate: correspondence evidence, adequate measurement, biological specificity and
   resolution are four requirements, not one test.
3. **Threshold provenance**, one of:
   - mathematical or engineering constraint (a majority boundary with ties defined, a coordinate tolerance, a resource
     limit with its measurement);
   - an operational requirement stated as such (a minimum useful recall), never lowered to fit a weak null;
   - calibration and validation in the intended domain (labelled positives and negatives, known-noise controls), with
     the domain named and recalibration required elsewhere;
   - a statistical test with a justified null (what is randomised, what is held fixed), its hypothesis unit, family,
     directionality, selection conditioning and error-control claim.
   An unexplained number is not admissible. Moving a value into a manifest, expressing it relative to the dataset, or
   deriving it from the current dataset does not by itself validate it: a quantile can discard good data from a uniformly
   good dataset and keep inadequate data from a uniformly poor one, and every null still contains choices.
4. **Platform terms are inputs, not code.** Gene names, gene regexes and panel assumptions are a dataset manifest entry
   with their evidence. The audit separates (a) excluding an absent gene (harmless no-op), (b) a detector that needs an
   absent gene (UNMEASURED: must report that, never "found none"), (c) a mask that removes measured, informative genes
   (harmful).
5. **Unmeasured is not negative.** Absent genes, measured zeros, insufficient counts, empty null pools and
   non-significant results are distinguished in the output.
6. **Equivalence across tiers and arms** is stated explicitly: identical algorithm, identical threshold, or equivalent
   error guarantee after calibration. Asymmetric gates between arms are named (rule 13a).
7. **Removal is reported** per gate on the common original support (not only sequentially), so overlapping filters do
   not hide earlier exclusions.
8. **Redundancy is shown, not assumed,** before a complementary protection is removed.

Every region class is ordinary unless rule 1 names a failure for it. Blood is a tissue compartment: a blood-to-blood
correspondence is valid (user ruling 2026-10-27); an observed false blood match is fixed at its mechanism, never by
reinstating a categorical blood exclusion. At fine granularity none may be expected; insufficient evidence for a finer
blood correspondence is reported as uncertainty about that finer claim.

## Audit: the original MOSTA matching procedure (lambda 10000)

Value source: TUNED (on data) / NULL (data-internal null) / DECLARED (dataset input) / INHERITED (a default of this repo
or of the original analysis, not calibrated) / DRAFT (set by the author, never tuned) / RULING (user decision) / CONVENTION.
Dimension flags: P = platform-specific (gene names), D = depth-dependent absolute count, S = size-dependent absolute
count, C = condition- or section-specific assumption.

| # | gate | constant (value) | lives in | source | P | D | S | C | data-internal replacement |
|---|---|---|---|---|---|---|---|---|---|
| G1 | tissue footprint | in-tissue hexagons (MOSTA spot footprint) | original analysis default | RULING | | | | C | platform tissue mask is a declared input |
| G2 | speck pass | component < 30 hex pooled; link 2.1 pitch; depth < 0.5x body median AND artefact gene lift >= 3 | original analysis default | DRAFT | P | | S | | component depth vs the section's own depth distribution; no gene list |
| G3a | fit gene mask | 10-gene Gm42418 class + Blank/NegCon/NegPrb/mt- | original analysis default | INHERITED (evidence: Gm42418 10.3 % of molecules, 79 % of model mass in factors it led, unmasked MOSTA fit) | P | | | C | control probes = DECLARED; the rest a manifest entry with that evidence, or a data-internal technical-factor test |
| G3b | count floors | gene >= 100 molecules; hex >= 20 molecules in vocabulary | original analysis default, punkst args | INHERITED | | D | | | quantiles of the dataset's own gene / hex depth distributions |
| G3c | model size | K=192 if hex rows >= 50,000 else 48; K=24 seeds | original analysis default | RULING (10-23) | | | S | | (a modelling choice, not a gate; keep, state) |
| G4 | seed agreement | refuse a seed with median matched cosine / posterior r < 0.6; log < 0.8 | cartoagent-lite tree_regions ALIGN_REFUSE / ALIGN_MIN | INHERITED | | | | | seed-agreement null (agreement of seed pairs on shuffled factors) |
| G5 | tree technical-factor drop | >= 6 of top 10 genes match ^(Rp[ls]|mt-) or Gm42418, and >= 0.5 of use in one section at >= 1.5x its row share | cartoagent-lite tree_regions TECH_* | INHERITED | P | | S | C | no gene regex: a factor is technical if its spatial structure is no better than a spatial shuffle of its own theta |
| G6 | lambda cut | lambda* = 10000: finest grid lambda where both tuning sections have reproduced area >= 0.5 (best Jaccard >= 0.5 vs seeds 4-6) and <= 15 % of regions < 200 hex; signature coverage reported, not a constraint | original analysis (pre-registered) | TUNED (constants 0.5 / 0.5 / 0.15 are DRAFT) | | | S | | |
| G6b | tree starting cut | coarsest lambda with >= 40 classes; gap cut not tried above 15,000 regions | cartoagent-lite tree_regions MIN_CLASSES, MAXREG | INHERITED | | | S | | |
| G7 | region floor | >= 200 hexagons | original analysis default | INHERITED (18 um lattice, 200-hex domain floor) | | | S | | express in physical area via the DECLARED lattice |
| G8 | region tissue signature | >= 2 genes at lift >= 3 in the top 50 by relevance (raw molecules, masked genes included), minus a ribo/mito/Hb/artefact noise list | original analysis default; marker floor 50 molecules | DRAFT | P | D | | | none needed if the matcher has a null-calibrated acceptance (G12) |
| G9 | blood class | Hb share >= 0.30, or non-Hb erythroid >= 0.002, or >= 2 erythroid genes at lift >= 3 | original analysis default | DRAFT | P | | | | retired by the blood ruling: blood is an ordinary region |
| G10 | artefact class | an artefact-set gene at lift >= 3 | original analysis default | DRAFT | P | | | | retired if G3a / G5 are data-internal |
| G11 | matching gene space | drop blood-like genes, Hb, Il31ra, Gm19951 before comparing | original analysis default | DRAFT | P | | | | blood part retired by the ruling; artefact part = manifest entry |
| G12 | tier-2 matcher | reciprocal best match, cosine > 0, no score floor | original analysis default | (missing) | | | | | the key's own test: permutation null + BH FDR + reciprocal |
| G13a | key mapping | tier-2 region -> joint region if plurality >= 0.50, else unmapped | original analysis default | INHERITED | | | | | overlap-weighted correspondence, no plurality cut |
| G13b | key pair | null = random re-pairing of FACTOR correspondences (5,000 draws), match if score > q95 of the max-over-partners null, BH FDR <= 0.05 over directional rows per section pair, reciprocal; significance needed in the retained direction only; MAPPED_MIN 0.30 vacuous for the joint key (identity edges) | original analysis default | NULL + CONVENTION | | | S | | the null tests factor alignment, not tissue identity (Codex 1) |
| G14 | verdict | unadjudicable <= 0.35; recall bar 0.70; >= 20 key pairs / adjudicable; null margin 0.10; key ratio 0.5-2 | original analysis (pre-registered) | DRAFT (pre-registered) | | | S | | derive the bar from the null and the key's reach, not a fixed fraction |

Read the table this way: of 14 gates one is TUNED (G6, with DRAFT constants); only G13b's core is a data-internal null,
and that null tests factor-coordinate alignment, not biological correspondence. Every P flag breaks on a targeted panel (Xenium v1, Vizgen): the genes are absent and the gate
either never fires (G5, G10) or fires on everything / nothing for reasons unrelated to tissue.

## Gates the first audit missed (Codex 10-27, verified at the cited lines)

- The original matcher's arm F drops factors by entropy relative to the shared gene universe (exp(H) > 0.5 x genes) or
  absolute mass < 1000; its arms G and F use different assessability rules (asymmetric arms); it refuses a gene
  universe of <= 50.
- The original region-marker step sets lift to 0 below 50 molecules (a size- and depth-dependent censor inside G8).
- G8 has a composition ceiling: the background includes the region, so a region holding fraction f of the section's
  molecules cannot reach lift above 1/f; any region above one third of the molecules can never pass lift 3.
- The original fit's gene mask omits AY036118 while the original seed QC's includes it (fit vs seed vocabulary differ).
- kit.py:176-193 band [0.50, 0.999], BAND_MIN 20, >= 5 % each side, gap ratio 5x; kit.py:118 a hidden 20-row floor
  inside the physical area floor; tree_regions.py MIN_REGION_UM2 2500, MIN_SECTION_ROWS 50; peel.py:258 an extra
  in-tissue cut at 0.0678 x the section mean after the declared footprint.
- tree_regions technical_factors also passes a factor through a depletion route (enrichment can be 1.125, not 1.5).
- The speck rule pools every component < 30 hexagons into one profile and judges it on display strings; with artefact
  genes absent it never fires (an unmeasured detector, not "no specks").

## What a replacement must not assume (Codex 1-2, accepted)

The proposal to replace the region gates with the key's permutation test alone is withdrawn. That null re-pairs factor
coordinates; it does not test tissue identity, ignores the magnitude of the shared signal (cosine of two tiny residuals
is 1) and does not propagate molecule-sampling uncertainty. Fewer regions do not simply reduce its power: the BH family
and the partner pool shrink, and the excess background (mean over the section's regions) changes. A replacement must
state the hypothesis unit, family, directionality, reciprocity policy and selection conditioning, and keep the four
requirements apart: correspondence evidence, adequate measurement, biological specificity, resolution. A spatial-shuffle
null cannot identify technical factors (a patterned artefact passes, a diffuse real program fails). A matching-space mask
does not undo an upstream fit: the joint key reuses posteriors fitted with the genes in.

## Open specification questions (Codex 9; decisions needed before any implementation)

"Same gate" across tiers (algorithm vs threshold vs guarantee); the unit and family of "every correspondence"; what a
spatial shuffle preserves; what "technical" means (assay failure, nonspecific, spatially incoherent, section-imbalanced);
how unmeasured differs from negative; what a correct partial overlap is and the recall denominator under overlap
weighting; per-gate removal on common support vs sequential.

## Repository-wide sweep (2026-10-27): docs/gate_audit_1027.tsv

Ten finders read every cartoagent-lite module, script, harness config and skill in full; an adversarial verifier per group
re-opened each cited line (66 corrected, 35 rejected, 59 added). 391 gate/threshold rows remain: 58 high, 154 medium,
179 low severity; by role 109 verdict/label, 95 filter, 63 refusal, 51 model choice, 47 UI default, 26 descriptive.
Of the 57 high-severity gates that filter, refuse or label: 17 platform-specific, 26 depth-dependent absolute counts,
29 size-dependent absolute counts, 30 condition-specific (the pup or MOSTA E16.5 they were set on). Recurrent families:
- the pup-derived area floor (200 hex at 18 um = 56,120 um2) and the kit's 20-domain band / floor descent -> NO-CLEAN-CUT;
- fixed K (24 seeds, K=192/48) and MIN_CLASSES 40;
- stability and coherence bars (peel BAR 0.70, thin-tier C1-C4, gap ratio 5x, cos cuts 0.8 / 0.9);
- absolute molecule floors (min-count-train 20, gene >= 100, presence floor 0.05 mol/hex, rare-probe 0.005, NOT_MEASURED
  < 20 molecules, DENSE_FRAC 0.0678 x mean);
- gene names in method code (TECH regex Rp/mt + Gm42418, the Gm\d+ fit mask, qc_checks Gm42418 / Mki67 / Malat1,
  junction_call's F118 constants, factor_vet_driver's pup prose);
- presence rule fixed lines (3x, residency 1 % / enrichment 2x, V1 line 1.5-3, specific = top-50 fold change).
