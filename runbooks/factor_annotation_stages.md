<!-- provenance: copied 2026-08-10 from earlier analysis code by the same author (not distributed).
     Faithful import; the STATUS banner below is added per cartoagent-lite DESIGN §5
     (factor-plane documents are imported as case studies, not validated general
     runbooks). -->

> **STATUS — case study, not a validated general runbook (DESIGN §5).**
> This workflow has one demonstrated consumer: it was built on and validated against a
> single dataset — Xenium Prime P1 mouse pup sagittal FFPE, factor model `t18-f192`
> (192 LDA factors, 18 µm hexagons). All factor IDs (F0, F44, F102, …), K values,
> percentages and thresholds below are measurements from that dataset, not defaults.
> The claim that the stage structure generalizes is **pending the Phase-4
> second-dataset run** (DESIGN §9; MOSTA Stereo-seq is the candidate), after which this
> banner is lifted.

# Dynamic factor-annotation workflow

The generalised form of what was built ad hoc across 2026-07-22 → 07-28. Written so a session can
run it without re-deriving the method, and so each stage names the north-star item it serves.
The evidence for each rule was recorded in the original analysis.

The user's own framing (2026-07-28): *"the bidirectional, highly reproducible, high mass factors
serve as a firm ground of transcriptional programs, then we can anchor the low-confidence factors
by the procedure we have laid out, and the input is large scale, organ-level regional annotation.
We could also iterate to refine."*

---

## Stage 0 — Declare what is not a cell type before anything else

Non-negotiable, because everything downstream is compositional.

- **Ambient set.** Factors whose territory is the section's background — here F0 (`H19`/`Igf2`
  imprinted, 3.29%) and F3 (`AmbientBroadNuclearTranscript`, 2.67%, eff_genes 1466). 6% of mass.
  Exclude from composition vectors and from any neighbour analysis. They otherwise resurface as
  multi-region "programs" on generic collagen.
- **Effective K.** Empty slots (F186–F191 here, uniform over all genes — their `recovery` 0.645 is
  an artifact of uniform vectors matching each other) plus non-empty noise. Effective K ≈ 153 of 192.
- **Plane coverage.** Which organs are actually *in* the section. Here: no thymus, no heart — the
  parasagittal plane misses the mediastinum. Establish this before interpreting any
  localisation as anomalous.

## Stage 1 — Firm ground: which factors can anchor others

Two notions of stability that **come apart** and must both be reported:

| notion | question | measure | cartilage example |
|---|---|---|---|
| recovery vs a reference | is the program present? | best cos_√P to a reference model, per re-fit | **0.952 every run** |
| cross-run consensus | is it carved the same way? | mutual-nearest-neighbour components across re-fits | **absent from all 24 core components** |

Additional gates:
- **Bidirectional argmax containment** — the factor's top genes have this factor as their argmax,
  and vice versa. Caveat the user raised (2026-07-27): *a gene need not be argmax in a factor to
  belong to it* — `Ccn2` participates in several programs. So use this to promote, never to demote.
- **Mass.** Above the ~0.05% cliff. But **rare ≠ unreliable** and **`recovery` ≠ validity**
  — F183 has recovery 0.074 yet localises Brain 32.7% + Eye 12.0% with coherent company.
- **Container vs content.** A stable container can hold unspecific content (F64: recovery 0.811,
  single-themed neighbourhood, content is COP9/14-3-3 housekeeping). Stability earns trust in the
  container, not the label.

Output: the anchor set. Everything later is interpreted relative to it.

## Stage 2 — Regional reference: data-driven domains, not hand-drawn ROIs

Hand-drawn ROIs covered 34% of hexagons and contained no muscle, tendon, dermis or non-GP
cartilage — which made the whole program-vs-cell-type question uninterpretable.

1. Low-K fit (K=24 here) → dominant factor per hexagon.
2. **Iterated 6-NN majority vote** (hex-lattice morphological opening/closing). Decisive: ARI
   0.44 → 0.62, saturating at 5–10 iterations, with homogeneity *rising* alongside completeness.
3. Connected components ≥ 200 hexagons = domains. Here 265, covering 72.6%.
4. **Cluster domains into tissue classes once**, average-linkage (UPGMA) on their own background
   profiles, cut calibrated on known pairs — same-tissue ≥ 0.978, cross-tissue ≤ 0.839, a clean gap.
   Skipping this step manufactures cross-tissue verdicts from tissue that is merely fragmented
   (liver 67/66/15, muscle 1/8).
5. Export GeoJSON for human review in CartoScope; rename `DOM<id>` in place.

⚠ **The 200-hexagon floor at 18 µm is a hard limit on what can be asked.** Sebaceous glands,
peripheral nerves, tracheal rings and the ear pinna fall below it.

### ★ 2b. Hand-drawn ROIs are COMPLEMENTARY to the data-driven map, not superseded by it

The original analysis retired the 14 hand-drawn ROIs because they covered 34% of hexagons and contained no muscle,
adipose, nerve or epidermis. That is true and it is only half the story. **Each method fixes the
other's characteristic failure:**

| | finds | misses |
|---|---|---|
| **data-driven domains** | tissues nobody drew — muscle, brown adipose, pancreas, nerve, epidermis | **merges organs it cannot separate at low K** |
| **hand-drawn ROIs** | *a priori* anatomical distinctions, including ones the data merges | anything the annotator did not draw |

Two under-resolutions found only by overlaying the two (2026-07-28):

- **C5 "gut/pancreas" merges THREE organs.** `DOM41` alone is 27,422 hexagons spanning
  `Intestine 3: 32%, Kidney: 31%`. Its genes read gut/pancreas (`Apoa4, Apoa1, Amy2a5`) but its
  factor list carries F92, whose own genes are `Pax8, Lhx1, Aqp2` — kidney. At K=24 the kidney never
  got its own domain.
- **C8 "cartilage" merges limb growth plate, cranial and costal cartilage.** `DOM22` (6,187 hexagons,
  **38% of the class**) sits in the head — cranial/nasal, not a growth plate. `DOM543`/`DOM218` are
  the limb GPs; `DOM513` is costal.

**Practice:** after Stage 2, overlay any existing manual annotation on the domain map and check for
*merges*. Where a manual region splits a data-driven class, run a **sub-tissue analysis** with the
manual boundary as the seed — same interaction metric as Stage 4, one scale down. Where the manual
region is merely a subset of a larger correct domain (low IoU, high purity), the
data-driven map wins and the ROI is the incomplete one. **Low IoU alone does not say which is
right — check whether the ROI splits the class or is contained by it.**

This also gives the naming logic a second scale. Limb GP, cranial synchondrosis and costal cartilage
all run the same endochondral program (`Sox9 → Col10a1 → Ihh`) while carrying different positional
identity (limb `Hoxa/Hoxd 9–13`, `Pitx1`, `Tbx4/5`; cranial neural crest `Otx2/Msx/Alx/Barx`). That
is the Stage 6 shared-core-plus-accessories structure applied *within* a tissue: **one program,
several positional territories** — which is a different claim from "one cell type in several places"
and should be named as such.

## Stage 3 — Scope: where does the factor's mass live

Global territory (top-N hexagons) → tissue classes → is it one class, several of the same tissue,
or several divergent ones. Report `abs_top_share` (top class ÷ **whole** territory) alongside
`top_share`, or a factor gets certified on a small retained minority.

**This stage decides a tissue qualifier, nothing more.** It does not decide cell-type-vs-program and
it cannot see a niche program.

## Stage 4 — Conditional: does the factor do identifiable work *here*

For each region, restrict **first**, then localise (a global hotspot answers the wrong
question for a niche program):

1. Local hotspot = top 5% of the region by that factor.
2. **Conditional company** against the region's **own** empirically-derived background (the factors
   appearing in ≥30% of that region's company lists). Necessary but **not sufficient** — at 16
   regions this saturates, since each background is only 4–7 factors.
3. **Tissue-specific accessories** — the factor × region interaction:
   `I(g) = log2[local hotspot / region background] − log2[factor's global territory / whole section]`
   with a **mandatory precondition** of local enrichment (`A/B ≥ 2`, `A ≥ 5`) before ranking by `I`.
   Without it the top hits are the region's own content.
4. **Permutation null**: rigidly translate the observed hotspot's point cloud within the region and
   re-count. Preserves hotspot size *and shape*, varies only placement. Two nulls that fail —
   iid hexagons (too permissive; tissue is autocorrelated) and circular field shift (degenerate,
   produces no hotspot at all).

## Stage 5 — ★ The causal test: tissue-only vs whole-pup

The north-star experiment, generalised from GP to every tissue class.

**Three arms per tissue T**, all with identical K so the factor budget is held fixed and the only
difference is what data the model sees:

| arm | training data | tests |
|---|---|---|
| `T-only` | hexagons of tissue T | can T's programs be found from T alone? |
| `whole` | the whole pup | the reference |
| `T-matched` | whole pup subsampled to T's molecule count | **required** — separates "needs outside signal" from "needs more molecules" |

The third arm is not optional: the user caught this confound on 2026-07-23 — *"aren't we effectively
doing a apple-to-orange comparison … what is the effect of the input data size to the resolution of
ficture components?"*

**Readout.** For every program with a presence in T under `whole`, its best cos_√P match in `T-only`
and in `T-matched`. A program that is recovered in `T-matched` but **not** in `T-only` is
**outside-anchored** — the thesis. A program lost in both is merely under-powered.

**Anchor table (= Panel E).** For each outside-anchored program: home tissue, its manifestation in
T, and the accessory genes it recruits there. This is the deliverable the whole effort exists for.

## Stage 6 — Naming

Decide on the **content of the shared core** across the factor's contexts, never on spatial scope,
never on magnitude:

| shared core across contexts | verdict |
|---|---|
| a **lineage marker set** no other cell can express — `Ctsk/Acp5/Atp6v0d2`, `Tcf7/Ptprc` | **cell type** |
| a **function any lineage can run** — `Ccn2` mechanotransduction, `Relb/Nfkb2` NFκB, V-ATPase acid secretion | **program** |
| only ambient `H19/Igf2/Col1a2` or one gene | **strip the name** — not a program either |

One-line test: **could a different lineage run this?** If yes, program. F84 ships as `Hepatocyte`
but its hepatocyte-ness is oxidative metabolism, and osteoclasts run the same module for acid
secretion — program.

**Asymmetry of error**: a program name that turns out to be a cell type is mild imprecision;
a cell-type name that is really a cross-tissue program *hides biology*. Under genuine uncertainty
prefer the program name — but **this prior does not apply to the strip-the-name class**, where it
actively misfires.

## Stage 7 — Iterate

Annotations refine domains; refined domains refine annotations. Not yet closed once.
Re-enter at Stage 2 with named domains, and record what changed.

---

## ★ THE POINT OF ALL OF IT — agentic curation of factors

Every stage above exists to produce **columns in a per-factor table that an agent can act on without a
human adjudicating each case**. A methods-paper panel is a by-product; the durable artifact is the
curation system. Judge any proposed experiment by which column it fills.

| column | filled by | what an agent does with it |
|---|---|---|
| `mass`, `eff_genes`, `conc_top1` | Stage 0 | triage; exclude ambient |
| `recovery`, `consensus_support` | Stage 1 | trust the container |
| **`expected_recovery_at_mass`** | **cliff series** | **the missing piece — see below** |
| **`recovery_residual`** = observed − expected | **cliff series** | separates *genuinely unstable* from *merely small* |
| `home_tissue`, `tissue_classes_present` | Stages 2–3 | scope qualifier |
| `conditional_signature` per region | Stage 4 | does it work *here* |
| **`anchor_tissue`** | **Stage 5 / LOTO** | **which outside tissue makes it interpretable** |
| `naming_verdict` ∈ {cell type, program, strip} | Stage 6 | the alias itself |
| `evidence_refs` | all | why, auditable |

### Why the cliff curve is the load-bearing one

The annotation report of the original analysis sorts 192 factors into RELIABLE-PROGRAM / REAL-BUT-UNSTABLE /
UNCERTAIN / NOISE. Those bins are **hand-drawn**, and the original analysis records that the first attempt at a
principled multi-axis version *failed its own test*. Its conclusion was "measure, don't predict" —
but what got measured was one curve on one dataset at one size.

The nested subsample series turns that into a **calibration**: for a program of mass M, what recovery
*should* be expected? Then

```
recovery_residual = observed_recovery − expected_recovery(mass)
```

is the quantity the verdict should actually key on. A factor at 0.02% mass recovering 0.11 is
**performing to expectation**, not unreliable — today it gets labelled NOISE. A factor at 1% mass
recovering 0.45 is genuinely broken and today gets labelled RELIABLE. **The current labels confuse
"small" with "unstable" in both directions**, and no amount of re-reading gene lists fixes that; it
needs the curve.

This is also what makes the loop *agentic* rather than advisory: a residual is a number an agent can
threshold, escalate on, and re-check after a re-fit — where "does this gene list look coherent?"
is not.

### Why LOTO is a curation output, not just a panel

The anchor table (factor → the outside tissue whose removal degrades it → its local manifestation) is
simultaneously Panel E and a **column**. Once populated, an agent can answer "why does this minor
factor appear here?" from the table instead of re-deriving it — which is the difference between a
one-off analysis and a system that survives the next dataset.

### Rules for the agent loop itself

1. **Score known-good and known-noise controls in every batch.** Every metric failure in this project
   (three ratio traps, the saturating company metric, the degenerate permutation null) was caught by
   this and by nothing else. An agent without controls in-batch cannot detect its own broken metric.
2. **A verdict must cite its evidence row.** No label without `evidence_refs`.
3. **Under-determined ≠ negative.** Any arm or factor failing a pre-declared degeneracy gate is
   reported `UNDER-DETERMINED`, never "absent" — this is what an earlier retraction was about.
4. **Record failed metrics in the document.** They are more useful than the successes; three of them
   are now standing method rules.
5. **State which north-star item a thread serves before starting it**. The 2026-07-18 →
   07-28 arc drifted from the thesis to method-building without any single step being wrong.

---

## Agentic execution notes

- Every stage is a batch job over the same three inputs (per-hexagon loadings, per-hexagon counts,
  domain assignment), so stages parallelise across factors and regions.
- **Always score a reference set of known-good and known-noise factors alongside the candidates.**
  Every metric failure in this project was caught that way and by nothing else.
- Record failed metrics in the document rather than replacing them silently — the three
  ratio-denominator failures are more useful written down than the successes.
