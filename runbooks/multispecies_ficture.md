<!-- provenance: copied 2026-08-10 from earlier analysis code by the same author (not distributed).
     The original was written dataset-free (itself an exemplar from a separate Stereo-seq
     project) and is imported faithfully; its worked examples stay where the original put
     them. In the preamble below, "This repo" refers to the original analysis (whose data is
     Xenium Prime), not to cartoagent-lite. -->

<!-- Exemplar imported from a separate Stereo-seq project. Kept generic on purpose:
     no dataset, sample or infrastructure specifics, only tool behaviour. -->

> **Why this is here.** This repo's data is Xenium Prime; the runbook below came out of a
> Stereo-seq run. It is included because the parts that bit hardest are properties of
> **cartloader and FICTURE2**, not of the platform or the biology — in particular §1, which
> applies to any cartloader run over a reference containing more than one species, and §3,
> which applies to any chip carrying multiple tissue sections.
>
> Nothing here describes that project's samples or results.

# Running FICTURE2 / cartloader on a multi-species Stereo-seq experiment

An operational runbook, written from a four-chip Stereo-seq run in which two species were
present on the same chips. It is organised around the failures rather than the happy path,
because on this pipeline **almost nothing fails loudly**: the expensive mistakes returned
exit code 0, wrote plausible outputs, and were only caught by an independent check.

Scope: SAW `count` → cartloader ingest → FICTURE2 → pmtiles → a served catalog. Nothing here
is specific to a biological question; it is all properties of the tools.

---

## 1. The one that will bite you: cartloader keys features by gene NAME

This is the single most consequential thing in the document.

`sge_convert` builds its feature universe from **`gene_name`**, falling back to `gene_id`
where no name exists. For `bgi_stereoseq` this is hardcoded, and the code says why:

> *Gene symbol, not the Ensembl id in geneID: symbols are what CartoScope displays and what
> the exclude-feature regexes (`Gm[0-9]`, `mt-`, `Rps`, `Rpl`) are written against.*

That is correct for one species. For two it **sums orthologous genes into one feature**.

Measured on a human (GENCODE) + quail (NCBI RefSeq) barnyard:

| | count |
|---|---|
| gene_ids in the GEF | 74,787 (all unique) |
| unique gene_names | 61,151 |
| **keys shared between species** | **13,116** |
| share of counts on shared keys | **70%** (whole-chip), 56–72% (single-species crops) |

The mechanism has a second wrinkle worth knowing: **NCBI RefSeq GTFs frequently carry no
`gene_name` attribute at all**, so those features key on `gene_id`. The universe ends up
*mixed*: one species appears as symbols (`TSPAN6`), the other as ids (`LOC146757432`). A
collision then happens whenever one species' `gene_name` equals the other's `gene_id`.

### Consequences, in the order you will meet them

**A feature list built on `gene_id` matches nothing.** You get:

```
ERROR: no feature survived the filters (universe: multi.union_features.tsv, 60971 features)
```

**The other species' list "works", and that is worse.** If a species' `gene_id` *is* its
universe key, an id-based list matches, the run completes, writes pmtiles, and looks
verified — while most of its features silently carry both species' counts. A check for "no
`ENSG` ids in the model" passes and means nothing, because the other species' features never
appear as `ENSG`; they appear as symbols.

**It cannot be repaired afterwards.** `transcripts.unsorted.tsv` stores the feature as a bare
string per row:

```
X        Y        gene    count
280.00   6446.50  AHI1    1
```

By that point both species' rows read `AHI1`. The sum is all that remains. No post-hoc
renaming recovers the split.

### The fix: ingest on `gene_id`, then rename before modelling

Three phases, because the rename has exactly one place it can go:

```
A   run_together --skip ficture,cells,cartload,images \
        --colname-transcript-feature geneID          # ingest only, ids stay unambiguous
B   prefix_features.py --out-dir $OUT                # ids -> "<species>.<symbol>"
C   run_together ...                                 # make skips ingest via mk/sge.<chip>.done
```

`--colname-transcript-feature` is plumbed through to `--csv-colname-feature-name`. Verify
with `--dry-run` that the emitted `sge_convert` line carries it, and that skipping the later
stages really does leave an ingest-only plan — both are one-line checks and both have been
wrong.

Phase B must **abort if nothing maps**. An all-unmapped rename is precisely the case where
ingest silently fell back to `gene_name`, and a silent no-op there costs you the entire run.

Prefixing to `human.SOX2` / `quail.LOC146757432` buys three things beyond correctness:
species is visible in every factor's top-gene list; the FICTURE feature filter becomes a
prefix match instead of a 60k-line list; and a downstream reader cannot mistake one for the
other. **Remember to prefix the include-list too** — an unprefixed list against prefixed
features reproduces the silent zero.

### Better, if you are building a new reference

Prefix at reference-build time so separation is structural rather than engineered: tag both
`gene_id` and `gene_name` with a species prefix in the concatenated GTF. Then no collision
can exist anywhere downstream and none of the above applies. It is only unavailable when, as
here, the counts already exist and re-running alignment is prohibitive.

### Best, when the question allows it

A **single-species reference per species** makes the whole class of problem vanish: one
species in the index means one species in the GEF, and no shared key is possible. If you can
afford the extra alignment, this is the clean answer and everything above is mitigation.

---

## 2. Multi-species references: assert what you are relying on

A barnyard reference is separable **only if `gene_id` namespaces are disjoint**, because the
GEF keys expression by `gene_id` alone — there is no species column. If two species share an
id, the aligner's output merges them and every downstream species call is wrong with no
error anywhere.

One build passed **by accident of source conventions**: GENCODE uses versioned accessions
(`ENSG00000000003.16`), RefSeq uses bare symbols (`ARMC4`). Two RefSeq annotations would
collide outright, and the *names* of those very two already collide 12,750 times.

**Do:** extract `gene_id` per species prefix and abort the build on any intersection. It
costs seconds and it runs before a multi-hour index build.

**Also assert the built index contains every declared species** — read `STAR/chrName.txt`
from the index itself, never a done-marker. And assert the converse for single-species arms:
*no* contigs outside the expected prefix, so a barnyard index cannot be passed off as
single-species. The truth table should accept only on the diagonal.

Two diagnostic traps around this:

- **Diagnosing with the wrong key looks like catastrophe.** Comparing GEF `geneID` against
  GTF `gene_name` reported "99% of MID mass unclassifiable" — entirely an artefact. The tell
  was in the unmatched examples: they were `ENSG…` strings sitting right there under their
  ids. *Look at what failed to match before concluding anything from a match rate.*
- **Species attribution must use `gene_id`, never `gene_name`.** See §1 for why.

---

## 3. Segmenting a chip into sections

A chip carrying many sections needs them separated before any per-section metric means
anything. Three masks are available and each fails differently:

| mask source | failure |
|---|---|
| matrix tissue cut (MID density) | a diffuse background "lawn" **fuses** sections — on one chip 43% of bins carried ≥1 MID and every section merged into a single blob at *any* threshold |
| nuclei/cellbin centroids | binary opening on a sparse point support **shreds** thin appendages off sections |
| vendor tissue-cut image mask | correct outlines, but **fuses sections that touch** |

No single threshold fixes both directions, and the measurement shows why: on one chip real
neighbouring sections were ≥846 µm apart while fragments sat 56–177 µm off their parent; on
another, real neighbours were only ~200 µm apart. **The distributions overlap between chips**,
so any global distance or area cut that repairs one breaks the other.

### The recipe that worked

1. **Extent** from the vendor's image-derived tissue mask — no lawn, no shredding, and
   insensitive to its own threshold anywhere between 0.1 and 0.5 coverage.
2. **Separation** from connected components of the nuclei mask, which stop at section
   boundaries where the image mask does not.
3. Split an extent component **only where it holds two or more cores of comparable size** —
   a *scale-free ratio*, because absolute scale is exactly what differs between chips. A
   detached appendage is a few percent of its parent; two touching sections are within a
   factor of a few. A component with no core survives whole, so a small real section is not
   deleted for being too small to seed, and the split resolves strictly inside the component
   so a core cannot claim tissue from a neighbour.
4. **Rejoin** components of one section that the grid still separated, by single-linkage on
   edge-to-edge gap, with the threshold **read off each chip**: sort the per-component
   nearest-neighbour gaps and cut at the largest *multiplicative* jump. Multiplicative
   because the within- and between-section scales differ by a factor, not a constant.
   Single-linkage because a section broken into a chain of six pieces rejoins without any
   pairwise distance spanning the whole section.

Validated against a hand-curated grouping of one chip: **1770/1770 pairwise agreement**, all
groups identical, not merely the same count. Per-chip thresholds came out 430 / 205 / 58 /
50 µm — a five-fold spread, which is the argument against a global constant.

### Checks that caught real errors

- **Report the fraction of signal inside sections.** It rose 78% → 91% and 67% → 77% when the
  mask improved. A segmentation that "looks cleaner" while discarding tissue is worse.
- **A section can carry tissue and nuclei and zero transcripts.** Emit a third
  `undetermined` class rather than forcing a binary call; folding it into the majority
  invents a section and biases whatever you compute from the class.
- **Validate the count against an independent source.** A collaborator's own count of
  sections mounted was ~half what detection reported, which is how the over-segmentation was
  discovered at all. Detection agreeing with itself is not evidence.
- **Watch which ids you are comparing.** Detection order and the plotted, reordered ids are
  different numbering. An early analysis paired them wrongly and produced a plausible,
  entirely artefactual statistic.

---

## 4. Species attribution per section

Attribute on the **exon-restricted** fraction, not total counts. Gene models of one species
frequently swallow unspliced reads of the other: those loci read ~0% exonic and can be the
large majority of a no-second-species chip's apparent cross-species signal. Exon restriction
removes that annotation artefact without touching the reference, leaving the conserved-CDS
floor that genuinely has to be subtracted.

**Chips lacking the second species are the cross-mapping floor** — but verify that they
really lack it. One designated negative control turned out to carry two sections of the other
species, found by per-section attribution and later confirmed independently. Taking its
chip-level average as the floor would have folded real signal into the floor, silently.

**Derive the floor from sections attributed to the expected species, not from a chip
average.** A chip average assumes the annotation is complete; segmentation can check it.

Report the margin, not just the call. A cut at 0.5 sitting in an empty gap 0.5 wide is a
different claim from one sitting on a knife edge, and plotting it makes that checkable.

One check that does **not** discriminate, recorded so it is not retried: the exonic fraction
*of the cross-species signal itself* is ~0.87–0.90 in both classes. It confirms the floor is
conserved-CDS rather than intronic artefact, and says nothing about tissue vs artefact. Gene
*identity* does — a hotspot is a handful of conserved housekeepers; real tissue is thousands
of genes, and its top list matches a known-positive section's rather than the same chip's
background.

---

## 5. Runtime: measure per stage, do not trust a projection

A runtime estimator projected ~33 h for a sweep that measured **~95 min** — 20× hot. The
cause is instructive: its dominant anchor was a *fixed per-cohort cost* taken from a
30-section cohort, and it never scaled down to a 2-section one. It also had **no model at all
for the tiling stage**, which turned out to be the largest measured cost.

**Do:** anchor on the `mk/*.done` marker mtimes of a real run. They give per-stage wall clock
for free and they are the same markers that make a resume work.

Measured shape for one cohort (2 chips, one hex width, four factor counts):

| stage | wall | scaling driver |
|---|---|---|
| ingest (`gef2gem` → `sge_convert`) | 55 min | per chip × UMI |
| FICTURE2 multi (prepare + train) | 71 min | cohort data volume × widths |
| FICTURE2 cells | 15 min | cohort |
| `run_cartload2` (pmtiles + catalog) | 127 min | per chip × model |

Name the driver per stage rather than scaling the total. Widths and factor counts do not
scale the same way: `multi_prepare` is per (cohort, width), so more factor counts are nearly
free while another width is not.

---

## 6. Operational discipline

These are generic, and every one of them cost time here.

**Never write to a path a running job is executing.** Bash reads a script incrementally and
holds a byte offset; rewriting it mid-run lands the interpreter mid-token. Pushing a file is
editing it — remote copy, `cp`, and editors are all the same thing. Write `<name>_v2.sh` and
point the launcher at that.

**A missing session is indistinguishable from a finished one.** Completion must test a
positive done-marker, never the absence of a process. A watcher must cover *every* terminal
state — success, failure, stall, vanished — or silence looks like progress.

**`bash -n` validates syntax, not runtime.** `local a="$1" b="$DIR/$a"` parses cleanly and
aborts under `set -u`, because all right-hand sides expand before any assignment. Test the
runtime path. Also: if your tooling shell is zsh, remember it does **not** word-split
unquoted expansions — a loop over `$FLAGS` behaves differently there than in the bash script
you are testing, and can report a false failure on correct code.

**Read the tool's own tally.** A slide generator silently dropped three slides whose numbers
were not integers, and dropped a figure from any slide that also carried a table, reporting
neither. Its "Generated N slides with M images" line was the only signal. Whatever your
generator prints as a count, compare it against what the source declares.

**Nested quoting through layers is a silent no-op.** A five-stage chain inlined through
`SSM → sudo → bash -lc → tmux` returned success, created no session and wrote no log. Push a
script file and hand the launcher a single path.

**Working directory is invisible until it is wrong.** Every path passed to `saw count` is
absolute, but snakemake creates its workdir *relative to the cwd* — a run launched from an
inherited cwd died 28 s in with `PermissionError: '.snakemake_ubuntu'`, after ~40 min of data
staging. Anchor the cwd inside the script, per job, since `--nolock` means two concurrent
jobs sharing a workdir have nothing stopping them colliding.

**Move failed builds aside, do not delete them.** A superseded build is the comparison that
tells you what the fix bought.

**Assertions must be "planned OR already done."** A dry-run gate that required a stage in the
plan failed a healthy *resume*, because make legitimately omits stages whose markers exist.

---

## 7. cartloader specifics worth knowing up front

- **A conda env clone does not build the compiled submodules.** They are discovered one
  failed run at a time unless you enumerate them:
  `grep -rhoE 'submodules/[A-Za-z0-9_.-]+/[A-Za-z0-9_./-]+' --include='*.py' cartloader/`
- **A passing `--dry-run` validates the plan, not the toolchain.** A dry-run only *writes*
  the Makefile; missing binaries surface only at execution.
- **`--skip images` may be mandatory.** The image stage defaults to a `geotiff2pmtiles`
  binary that is not a declared submodule and has no public repository. The basemap is built
  separately with the gdal method — and the exact invocation, including georeference bounds
  that do not exist until the model has produced its coordinate space, should be **lifted
  from the generated Makefile** rather than reconstructed from documentation.
- **Cell-layer inputs must match the spatial extent of the matrix.** If you crop the bin-level
  matrix, drop the cell layer rather than pairing a whole-chip cell file with a cropped
  matrix; `run_together` returns the bin-only plan when the role is absent.
- **Namespace your markers per run.** Fixed `done`/`failed` names under a shared working
  directory mean a second configuration overwrites the first one's verdict — and the verdict
  is what a driver reads to decide success.

---

## 8. Pre-launch checklist

1. `gene_id` namespaces disjoint across species — asserted, not assumed.
2. Built index contains every declared species, and *only* those, read from `chrName.txt`.
3. Decide the feature key **before ingest**. If multi-species: ingest on `gene_id` and rename,
   or prefix at reference-build time. Renaming after ingest is impossible.
4. Any feature list intersects the universe by a non-zero count — assert before launching.
5. Section segmentation validated against something outside the detector.
6. Per-stage runtime anchored on marker mtimes from a real run, not a projection.
7. Every long job: positive done-marker, a watcher covering all terminal states, and a
   versioned script path so a mid-run edit is impossible.

---

*Written from a Stereo-seq run on SAW 8.2.2 + cartloader (`feature_run_together`) + FICTURE2.
Version numbers matter: the feature-key behaviour in §1 is a property of a specific
`sge_helper` platform table and should be re-checked against the version you run.*
