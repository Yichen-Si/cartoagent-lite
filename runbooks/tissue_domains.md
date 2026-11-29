# Runbook — the tissue-domain map of a punkst slide

**When to use.** A slide has a punkst (FICTURE 2) program fit, and the work needs tissue domains: where each
tissue is (coarse), which thin structures sit inside or between tissues (fine), and whether each structure's
program carries its own genes there. Code: `cartoagent_lite/tissue_domains.py` (orchestrator) over `cartoagent_lite/kit.py`,
`peel.py`, `thin_tier.py` and `home_check.py`. Templates: `scripts/tissue_domains/`. Tests:
`tests/test_tissue_domains.py` (end to end, synthetic) plus each module's own test.

Tree regions in place of the peel: `runbooks/tree_regions.md`.

**Dataset profile (generalizable-gates sweep 2026-10-28; `docs/profiles.md`).** Every number and gene list below that
acts as a gate is a key of the declared dataset profile named by the config's `"profile"` (`data/profiles/<name>/`).
The numbers this runbook quotes are the **pup's** (`pup_xenium5k`); `mosta_stereoseq` declares the same values as
INHERITED (not validated on MOSTA) except `units_per_um` 2.0 (DECLARED). **No profile:** `load_config` refuses
(`ProfileRequired` naming `module.key`) for any value the config does not state, and every stage refuses before it
writes. Key map (pup value, provenance class):

| Quoted here | Profile key | pup |
|---|---|---|
| K = 24, 6-NN majority ×10 | `kit.k_dom`, `kit.smooth_iters` (`peel.k` per residue round) | 24, 10 (TUNED) |
| union Jaccard ≥ 0.70; stop after 3 empty rounds, residue < 2 %, round 12 | `peel.bar`, `peel.empty`, `peel.min_share`, `peel.maxr` | 0.70, 3, 0.02, 12 (INHERITED) |
| in-tissue 0.0678 × section mean | `peel.dense_frac` | 0.0678 (INHERITED) |
| area floor 200 hexagons at 18 µm (56,120 µm²) | `kit.area_floor_hex18` (kit), `peel.floor_hex18` (peel); never below `kit.area_floor_min_hex` | 200, 200 (INHERITED); 20 (DRAFT) |
| gap rule: band [0.50, 0.999], ≥ 20 domains, gap ≥ 5× median, ≥ 5 % a side; descent 1/2, 1/4 | `kit.band`, `kit.band_min`, `kit.gap_ratio`, `kit.gap_sides_frac`, `kit.floor_rungs` | INHERITED; rungs (1, 2, 4) DRAFT |
| residue fits: min-count-train 20, minibatch 500, epochs max(2, round(1.2M / n)) | `peel.fit_min_count_train`, `peel.fit_minibatch`, `peel.fit_min_epochs`, `peel.fit_unit_epochs` | INHERITED |
| sections: glass gap 100 µm, ≥ 1 mm², else pieces ≥ 10 % of the largest | `sections.hexagon_gap_um`, `sections.hexagon_min_mm2`, `sections.hexagon_small_slide_share` | 100, 1.0 (RULING); 0.10 (DRAFT) |
| thin tier C1–C5, unit minimum 20, fragments 15 %, nulls 20 %, shift 1–3 mm, physical bars 72 / 252 µm | `thin_tier.*` (`c1_abs` 0.15, `c1_enr` 4, `c3_*`, `c4_cos` 0.6, `min_size` 20, `frag_share` 0.15, `c5_null` 0.20, `shift_um`, `phys_*`) | DRAFT; `phys_*` RULING (Amendment 20) |
| presence rule v1: line min(3×, region line ≥ 1.5×), 95th percentile, credit ≥ 50 %, floor 0.05 × (pitch/18)² | `home_check.v1_cap`, `v1_lo`, `v1_q`, `v1_credit`, `floor_mol_per_hex` | RULING; floor DRAFT |
| nomination residency ≥ 1 %, enrichment ≥ 2× | `home_check.res_bar`, `home_check.enr_bar` | INHERITED |
| background flag: bottom 10 %, > half, ≥ max(3, 4 × even share) | `home_check.bg_rare_q`, `bg_own`, `bg_min`, `bg_fold` | TUNED (pup) |
| borderline pool: null ratio 0.10–0.30 or < 30 hexagons | `home_check.pool_band` × `c5_null`, `pool_min_size_mult` × `min_size` | TUNED (pup) |
| A23 item 1 top 50, A24a ≥ 10 molecules / fold ≥ 4 / p < 1e-6 | `home_check.spec_rank`, `exact_nmin`, `exact_fold`, `exact_alpha` | DRAFT |
| ρ ≥ 0.90 | `home_check.rho_min` | INHERITED |
| config defaults: `a23`, `a24`, `presence_rule`, `descended_kit_proceed`, `kit_nn_run_wide`, `home.large_domains`, `thin.n_null` | `tissue_domains.*` | see the config table |

The rules were registered and frozen in the original analysis (peel Amendment 9, thin-tier Amendments 1–23,
the embryo domain kit) on three sections: the Xenium P1 pup (18 µm), a VisiumHD E17 embryo
(12 µm) and a Stereo-seq E18.5 embryo (18 µm at 2 units per µm). The orchestrator decides nothing itself. It
runs the modules in order and carries the section ids between them.

## The shape: three layers, one proposal table

1. **Tissue regions** (peel beds), the coarse layer, from the small-K fit. Round 0 segments three whole-slide K=24 seed fits (6-NN majority ×10,
   components at 1.6 pitch, the reference domains at the area floor). It classes them at the domain kit's
   cut and peels every class whose union Jaccard against both other seeds is ≥ 0.70. The in-tissue residue
   is refitted alone (K=24, three seeds), with one ring of peeled rows as context (rim), and the loop
   repeats. Same-tissue beds merge only within one kit class (merge + class veto). A round without a
   certified gap cut opens no bed (gate). The loop stops after 3 empty rounds, a residue under 2 %, or
   round 12. The terminal residue is one RESIDUE bed. Two draws are mandatory. The draw of record is the
   one with the larger stable share. A bed is draw-dependent when it needed more than one attempt or
   returns < 0.70 in the other draw.
2. **Small program domains** (fine units), the thin tier, from the fine model. Per-program membership components outside coarse domains of that
   program, under or at the floor, passing coherence (C1), third-program (C2), shape (C3, thin ≤ 72 µm or a
   compact sub-floor body, the pup's physical bars on every lattice), distinctness (C4), ownership, the
   zone pass and both nulls (stratified permutation, 1–3 mm shift; C5 flags `satellite` / `background`).
3. **Large program domains**, from the fine model: every coarse domain (the fine model's argmax domains at the area floor) as its program's territory, tested per program as bed `L<f>` (kept when its own pair is program supported) (`home/large_domains.tsv.gz`, `home.large_domains`). **Rescued** large domains are the coarse families: domains of a program their peel bed's average hides (Amendment 18 §3), added after the peel.

**Home check.** Fine units (pooled per program as bed T<f>) and coarse families (CF<f>) are claimed onto
the record draw's peel rows, within pitch / 2 with the majority winning on conflicts. A census over the
hex token file then attributes every molecule to programs by θ × β. The pair label is **presence rule v1**
(adopted 2026-10-23; `cartoagent_lite.home_check --presence-rule v1`): core-gene bands at the
line min(3×, region line) (the region line = the 95th-percentile fold of genes of similar section abundance in
the bed, never below 1.5×) and the areal floor 0.05 × (pitch / 18)² mol / hex, the vote, then the null,
background and credit checks → **program supported** / **genes only** (the passing genes named) / **no
qualifying core evidence** / **unassessable** (`presence_v1`, with `evidence_genes` and `small_core`). The
record codes (rung 2 at the fixed 3× line, rung 1 owned mass, compose: GENUINE, MIDDLE, INCONCLUSIVE,
NOTPROG-BORROWED / -TAIL / -UNLOCALIZED, AMBIENT-DECLARED; ECHO-1/2/3 before 2026-10-22) are printed beside
it in `verdict`, never overwritten; GENUINE is the v1 vote at 3× only, never "program supported". **Kept** =
the own pair is program supported and the program is not on the known-noise list. Nomination (residency ≥ 1 %
or enrichment ≥ 2×) is triage (`nominated_by`), not a gate: v1 scores every pair with factor mass in the bed.
Without positive controls the calibration is DESCRIPTIVE, and `STATUS.json` says so.

The orchestrator's `presence_rule` defaults to `"3x"` (the pre-v1 record: nominated pairs, kept = GENUINE)
until the all-pairs census is re-piloted on the cluster (see the census sizing note below); set `"presence_rule": "v1"`
to run rule v1. The home stage's key folds it in only while `"v1"`, so a pre-v1 run's keys are unchanged.

**Fragment pools are proposals.** A fragment is a membership component of 15 % of the unit minimum up to
the minimum, on unowned hexagons, passing C1/C2/C4. A program's fragments are pooled over the slide, and a
pool is "admitted" when it reaches the unit minimum with both nulls under 20 % in every draw. Admitted
pools are still not units: they never enter the home check and are reported apart
(`thin/fragment_pools.tsv`, `fragment_assignments.tsv.gz`, `fragment_pools_extra.tsv`). There is no
cross-section recurrence rule. The home stage labels every pool (`home/fragment_pools_labelled.tsv`, report
only, see the next section): `kind`, `borderline` and `background_flag`.

**Background flag (report only).** `home/background_flags.tsv`: a program that owns (> half the model mass
of) many of the panel's rarest genes (bottom 10 % by model total) collects counts no program explains, such
as probes for tissues that are not in the section. Flagged at ≥ max(3, 4 × the even share). On the pup this
flags F105 (66 owned) and F97 (39), then the programs named after absent tissues (F139, F151, F137, …); the positive
controls own 0–2. The flag removes nothing. A flagged program is dropped only by a ruling, once it is shown
to be a catch-all rather than real.

## Names: how to call each layer in reports and figures

**Two models, three layers.** The map is built from two factorizations of the same slide:

- the **small-K fit** (K=24, three seeds, refitted round by round on the residue: the peel) draws the
  **tissue regions**. A region is defined by its whole mixture of genes, not by any one program.
- the **fine model** (the high-K FICTURE 2 fit the project annotates, e.g. t18-f192 with 192 programs)
  draws the **large** and **small program domains**. Both are one program's territory; they differ only in
  size (at or above the area floor, or below it: thin layers, sheaths, fronts, compact bodies).

Tissue regions and large program domains are not nested levels of one hierarchy: one region can hold
several large program domains (a skeletal region holding resting-zone matrix and perichondrium), and one
large program domain can cross region borders (skeletal muscle through the body). No domain is 100 % one
program: one program dominates it.

**Program names are built, not given.** A new factorization arrives with provisional guesses only: each
program's top genes suggest a cell type, state or process, and many guesses are wrong (a placenta name in
a newborn, a germ-cell name on a catch-all). The names firm up in a loop, and this pipeline is the
localization and confirmation part of it:

1. **Guess** from the factorization: top genes by specificity give a provisional name.
2. **Localize**: where does the program sit? Large or small program domains, structure fragments,
   dispersed cells, or nowhere coherent; which tissue regions hold it (`region_composition.tsv`).
3. **Test**: is its own pair 'program supported' under presence rule v1 (core genes pass the region line by
   vote, beat abundance-matched random cores, survive the rare-probe background, ≥ 50 % credited to it), and
   is it a background catch-all (`background_flags.tsv`)? ('Specific genes' is A23 item 1, not v1.)
4. **Revise** the name in the project's alias table: a cell type that sits as dispersed cells, a program
   that lines a known structure, a name withdrawn when the tissue is absent or the program is background.
   Region names, which are read from program names, are revised with them.
5. **Repeat** on the next section, slide or dataset: a name that holds across them is a finding.

So every name carries its standing. A report says whether a name is provisional (named from its gene list) or
supported (localized, and its own pair 'program supported' under rule v1), and never presents a provisional
name as an identity.

The internal terms are the code's. Reports, figures and legends use the plain names, and say what each
layer is the first time it appears.

| In the code and files | Name in reports | What it is | Drawn by |
|---|---|---|---|
| peel bed `P<b>` (`peel/`) | **tissue region** | a region of similar overall gene make-up, stable across seed fits | small-K peel |
| RESIDUE bed, unstable beds | **unassigned tissue** / draw-dependent region | tissue no stable region took; a region that did not return in the other draw | small-K peel |
| kit class (`kit/classes.tsv`) | **tissue class** | the slide-wide class a region belongs to; one tissue is one class on every section | small-K seed fits |
| coarse domain → bed `L<f>` (`large_domains.tsv.gz`) | **large program domain** | an area at or above the area floor where one fine program dominates | fine model |
| coarse family `CF<f>` (`rescued = 1`) | **rescued** large program domain | a large domain of a program its tissue region's average hides, added after the peel | fine model |
| fine unit `T<f>` (`thin_units.tsv`) | **small program domain** | below the area floor: a thin layer, sheath, front, nerve or compact body where one program is concentrated | fine model |
| home check / `kept` | **program supported** | its own core genes pass the region line by vote, beat abundance-matched random cores, survive the rare-probe background and are ≥ 50 % credited to it (rule v1); other pairs read genes only — name them / no qualifying core evidence / unassessable | fine model + molecules |
| fragment pool, `kind = structure_fragments` | **structure fragments** of program X | pieces too small or too cut to stand alone, of a program with a program-supported (kept) domain on the slide | fine model |
| fragment pool, `kind = dispersed` | **dispersed cells** of program X | scattered cells of a program with no program-supported domain or structure: a cell type or state | fine model |
| `borderline` | borderline | null ratio within 0.10–0.30 (half to 1.5 × the 0.20 bar) or under 30 hexagons. On the pup this caught 10 of the 11 pools whose admission changed when the slide was split into quadrants | — |
| `background_flag` | background-flagged program | see above; never named as a tissue or cell type | fine model |

**Naming rules.**

1. **Tissue regions are named by tissue** (liver, limb muscle, gut). Their borders come from the peel; the
   name comes from their composition in the fine model's programs, which the census already measures:
   `home/region_composition.tsv` gives each region's enriched programs with their shares (e.g.
   `2:0.41 9:0.18`), to be read with the project's alias table. A person gives the tissue name and keeps
   the suggestion beside it. Never name a region from its top genes by raw count: ubiquitous genes (H19,
   Igf2, collagens) lead nearly every region. A tissue class keeps one name on every section. The residue
   is "unassigned tissue".
2. **Program domains and pools carry the program's name** from your project's
   alias table of record (its current, revisable state; see the loop above), with the layer: "24 · Nerve, small program domain", "18 · Perichondrium, structure
   fragments". A figure states the fine model once (e.g. "programs from FICTURE t18-f192: 192 programs,
   18 µm"); tables carry the full id (`t18-f192:24`).
3. **A program's name says what it is.** A cell type gets a cell-type name, a state a state name (S-phase),
   a shared program a program name (matrix resorption). A name for a tissue absent from the section
   (placenta, germ cells in a newborn) is wrong whatever the genes suggest. A background-flagged program
   gets no biological name: "background (rare-gene catch-all)" until a ruling.
4. **Verdict codes stay out of figures.** Write the rule-v1 label: "program supported" (flag small-core
   where the exception applied), "genes only — name them" (always name the passing genes, from the table's
   `evidence_genes`, e.g. 'genes only: Tnfsf11'), "no qualifying core evidence" (assessable, nothing passes
   after background correction; never 'absent'), "unassessable" (no measurable core gene or no factor mass).
   Home and away are locations, not verdicts: a second site must be program supported by the same test. Echo
   (spill-over from an adjacent home) has no confirmed case until the spatial gradient test runs: write
   "boundary-pattern candidate". `python -m cartoagent_lite.echo_view screen --verdicts home/pair_verdicts.tsv`
   counts the pairs a plain enrichment screen (≥ 2×, a comparison baseline, not a gate) would accept, by these
   labels. `echo_view pair --bed B --factor F [--vs F2] [--png out.png]` shows one pair's core-gene bands and
   pass lines and, for a pair that is not program supported, the genes that carry its mass. A pre-v1 table
   (no `presence_v1`) refuses; `--pre-v1-words` renders the retired pre-v1 words only to reproduce a frozen
   pre-v1 figure.
5. **Pools are reported apart from program domains**, with their kind and, when set, borderline. A
   background-flagged pool is not presented as biology.

## Completion criteria (write these before running anything)

- `dry-run` prints `DRY_RUN OK`, and every warning is read and answered.
- The sections in `sections/sections.tsv` match the slide (reviewed by the user, or a file from the
  section-identification skill).
- The kit has a cut, or NO-CLEAN-CUT is reported as the outcome, with no override. A kit whose floor
  descended (`kit_report.txt` `floor_rung` > 0) is reported with `kit/class_sections.tsv` and
  `kit/class_seed_ari.tsv` and ruled on by the user before the peel runs on it.
- Both peel draws are done and the draw of record is chosen. The draw-dependent share is reported.
- Thin and home stages are done. Fine units kept, coarse families kept and fragment pools are reported
  as three separate numbers, and the pools are labelled proposals.
- Every job's MaxRSS, Elapsed and TotalCPU are read back and fall within the efficiency rule (≥ 50 % of
  memory, CPU and wall). The first run of a new dataset is a pilot.
- For a dataset with outputs of record, the identity gates (section "Identity gates" below) pass before
  anything is called a reproduction.
- Outputs are backed up off purgeable scratch. Your project owns its backup manifest.

## Config

One JSON per slide. Relative paths resolve against the file's directory. Template:
`scripts/tissue_domains/example_config.json`.

| Key | Meaning | Default |
|---|---|---|
| `name` | dataset name: `peel_<name>_*` files, `kit_report.txt`, `summary.json` | required |
| `out` | output root; one directory per stage under it | required |
| `hex`, `meta` | punkst prep hex file (`key x y n_features n_molecules "g c"…`) and its `.json` (`n_units`, `n_features`, `dictionary`) | required |
| `features` | the hex build's **own** `feature.stats.tsv`, in hex token index order (kit profiles, census) | required |
| `fit_features` | features file passed to punkst fits (a training subset is allowed here) | `features` |
| `seeds` | three K=24 fits, seed 1 first: results paths (or `{"results"}`; a `"model"` entry is accepted and ignored, no stage reads it) | required |
| `fine` | the program fit: `{"results", "model"}` | required |
| `profile` | the declared dataset profile: a name under `data/profiles/` (`pup_xenium5k`, `mosta_stereoseq`) or a directory (relative to the config). Every default marked [p] below is the profile's (pup value shown); a value in the config wins. In no stage key (editing a fragment does not stale a stage). `docs/profiles.md` | none: every [p] value must then be given, and the stages refuse |
| `lattice_um`, `units_per_um` | lattice pitch in µm; raw coordinate units per µm (Stereo-seq 2) | required; [p] `thin_tier.units_per_um` (pup 1, MOSTA 2) |
| `k` | domain-model topics | [p] `kit.k_dom` (24) |
| `floor_area_um2` | the peel's domain floor as an area. It never feeds the kit (the kit's area floor is `kit.area_floor_hex18`, and a key change would stale every registered kit); a descended kit hands the peel its own integer floor instead | [p] `peel.floor_hex18` hexagons at 18 µm (200: 56,120 µm², the kit's) |
| `floor_descent` | kit: when fewer than `kit.band_min` (20) domains reach the gap rule's band at the area floor, rebuild at `kit.floor_rungs` (1/2, then 1/4 of the area) (`false` = the single floor of PR #36; dry-run warns). In no stage key: a kit built under the other rule refuses where the rule would change it (a NO-CLEAN-CUT kit without `floor_rung` under `true`; a `floor_rung` kit under `false`); move `<out>/kit` aside to rebuild | [p] `kit.floor_descent` (`true`) |
| `descended_kit_proceed` | let a descended kit (`floor_rung` > 0) go on to the peel, at the kit's integer floor (dry-run warns). In no stage key | [p] `tissue_domains.descended_kit_proceed` (`false`: the run stops before the peel) |
| `record` | record classes for the class veto: `"kit"` or an npz with `cls` per hex row (the pup's LOTO masks) | `"kit"` |
| `sections` | `"auto"` (tissue apart by > 100 µm of glass), `"none"`, or a file of one integer id per hex row (ids ≥ 0 win; −1 = detect that row) | `"auto"` |
| `sections_gap_um`, `sections_min_mm2` | `hexagon_sections`' glass gap and size floor (registered 100 µm / 1 mm², Amendment 23 item 4; when no piece reaches the floor and no caller section does, pieces ≥ 10 % of the largest piece are sections and smaller specks fold in: Amendment 23 item 7, a default not ruled on, to revisit on a tiny-sample dataset: `sections.hexagon_small_slide_share`) | [p] `sections.hexagon_gap_um`, `hexagon_min_mm2` (100, 1.0) |
| `kit` | an existing kit directory used as is instead of building one from the seeds (a replay of the pup: its kit of record came from a purged single seed, not its peel seeds; pair it with `record` = the LOTO npz) | build |
| `noise` | TSVs: `declared` (factor, reason), `known_noise` (factor), `noise_candidates` (factor), `controls` (factor, bed, role pos/neg), `drop_genes` (gene) | none |
| `a23` | Amendment 23 switches. `specific` (item 1, frozen: GENUINE needs ≥ 1 core gene in the program's top 50 by β fold change in the rung-2 PASS band, else INCONCLUSIVE; `pair_verdicts.tsv` adds `specific_testable` / `specific_pass`); `enrichment_remainder` (item 2: a candidate's enrichment, and each membership component's, against its section minus itself); `molecules_report` (item 3: report-only `thin_units_extra.tsv` / `fragment_pools_extra.tsv`). An identity run against Amendment 21 / 22 outputs sets `specific` false (all three false = Amendment 22's thin tier and verdicts). The frozen "A23 run (switches on)" sets `specific` and `enrichment_remainder` true; the defaults (item 1 on, item 2 off) are neither run and await the user's ruling (dry-run warns). Item 6, the kit's within-section nearest neighbour, has no switch: on one section it is Amendment 22's rule byte for byte. A23 item 1 and A24a (next row) predate presence rule v1 and are not part of it; whether they remain an extra condition on 'program supported' awaits a ruling (they act on the record `verdict` only) | [p] `tissue_domains.a23_<item>` (`specific` true, the others false) |
| `a24` | Amendment 24 switches. `exact` (24a, frozen; acts only with `a23.specific`): a core gene specific to the program (top 50 by β fold change) that rung 2 marks NOT_MEASURED counts as specific PASS evidence for item 1 when the bed holds ≥ 10 of its molecules at a raw fold ≥ 4 over its sections' rate and a one-sided exact Poisson test of the count against the section-rate expectation (the gene's per-hexagon section rate × the bed's hexagons = count / raw fold) gives p < 1e-6 (`pair_verdicts.tsv` adds `specific_poisson`, listed apart from `specific_pass`, and their p values `specific_poisson_p`; the rung-2 verdict itself is unchanged). `exact` false = the Amendment 23 verdicts (identity against the A23 run). The home stage's key folds 24a in only while it acts, so a home stage built before Amendment 24 stays current under 24a off. Pre-v1 rescue rule, like A23 item 1: not part of presence rule v1, ruling pending | [p] `tissue_domains.a24_exact` (true) |
| `presence_rule` | `"3x"` (the pre-v1 record: nominated pairs, fixed 3× line, kept = GENUINE) or `"v1"` (presence rule v1: census attribution for every scored pair, `presence_v1` beside the record code, kept = program supported). Folded into the home key only while `"v1"`. The pup default stays `"3x"` until the all-pairs census is re-piloted (sizing note below) | [p] `tissue_domains.presence_rule` (`"3x"`) |
| `thin` | `n_null` (draws of each null), `seed` | [p] `tissue_domains.thin_n_null` (20), 0 |
| `home` | `chunk` (census accumulation chunk: float summation order only; the pup's run of record used 1000), `rho_check` (Spearman(θ mass, β mass) ≥ 0.90 or stop; `false` for a projected θ such as the pup's) | 250, true |
| `figures` | report only, in no stage key: `alias` (TSV index, alias: the project's program names), `orient` (raster operations in order: `rot90`, `rot90cw`, `transpose`, `flip_lr`, `flip_ud`; e.g. `["rot90cw"]` puts the pup anterior-left, dorsal-up), `title`, `model_label` (e.g. "FICTURE t18-f192 (192 programs, 18 µm)"), `zoom_mm`, `max_zooms`, `min_programs` | no names, as digitised, the config name, "the fine model", 3.0, 4, 5 |
| `punkst`, `threads` | binary and threads for the seed and residue fits (runtime only) | `punkst`, 4 |

## Steps

Run every step on a compute node or through the templates (`sbatch --export=ALL,CONFIG=…,CARTOAGENT_LITE=<checkout>`).
Each stage writes `<out>/<stage>/` and ends with `STAGE.json`, which holds the stage key, the cartoagent-lite
commit, a summary, an output manifest (every file the stage wrote: path, size, mtime, blake2b digest) and a
build id (the digest of that manifest). `<out>/RUN.json` collects the summaries.

| Step | Command | Writes |
|---|---|---|
| 0 validate | `python3 cartoagent_lite/tissue_domains.py dry-run --config slide.json` | nothing; prints stage status (each peel draw too) and checks the hex rows' measured pitch against `lattice_um` × `units_per_um` |
| 1 seeds | `k24_fit.sbatch` (array 1–3) = `tissue_domains fit-seed --seed N` | the config's seed `results.tsv` + `model.tsv` |
| 2 sections | first peel job (or `run --until sections`) | `sections/sections.npz` (x, y, section per hex row), `sections.tsv` |
| 3 kit | first peel job (or `run --until kit`). If fewer than 20 domains reach the gap rule's band at the area floor, the kit lowers the floor to 1/2, then 1/4 of the area (the preregistration's 200/100/50 ladder), runs the frozen gap rule once, and records `floor_rung`. A ratio or sides failure never descends. A descended kit stops before the peel unless `descended_kit_proceed` is set (standalone `cartoagent_lite.peel run`: `--descended-kit-proceed`, which takes the kit's integer floor and refuses a disagreeing `--min-area-um2`) | `kit/kit_report.txt`, `domain_map.npz`, `classes.tsv`, `prof_genes_x_domains.tsv.gz`; a descended kit with a cut adds `class_sections.tsv`, `class_seed_ari.tsv` (report only) |
| 4 peel | `peel.sbatch` with `DRAW=1` and `DRAW=2` | `peel/draw{1,2}/peel_<name>_{rows.npz,beds.tsv,rounds.tsv,record.tsv}` + `r<k>/s<s>` residue fits; `peel/beds_of_record.tsv`, `draw_of_record.json` |
| 5 coarse | `thin.sbatch` (`run --only coarse`, then `--only thin`: each refuses without its upstream stage) | `coarse/coarse_inputs.npz` (the thin tier's arrays), `coarse_domains.tsv` |
| 6 thin | same job | `thin/thin_units.tsv`, `thin_assignments.tsv.gz`, `candidates.tsv`, `null_*.tsv`, `fragment_pools*.tsv`, `fragment_assignments.tsv.gz`, `coarse_family.tsv.gz`, `thin_units.geojson`, `summary.json` |
| 7 home | `census.sbatch` (`run --only home`) | `home/thin_beds.npz`, `home/census/{census.npz,theta_mass_beds.tsv}`, `home/pair_verdicts.tsv`, `home_verdicts.tsv`, `STATUS.json` |

**Resume.** A stage skips only when its `STAGE.json` carries the current key AND every file in its
manifest is still there with its size and content (the digest is recomputed only for a file whose mtime
moved, so a copy that keeps mtimes is checked by `stat` alone). The key hashes the config entries the stage
reads, each input path relative to the config file's directory plus the input file's content digest
(blake2b, streamed; hashed once per process), and each upstream stage's key and build id. So:
a slide restored to another root keeps its keys; an input edited in place changes them, even at the same
size; an upstream stage rebuilt with outputs that differ (a lost peel re-run, punkst fits that do not
reproduce bit for bit, or a fresh `.npz` timestamp) stales every stage after it. The peel's key also holds
both draws' build ids, and both draws must carry the current key with intact outputs before the draw of
record is chosen: a draw built under another config is never compared with a current one. A stage whose key
differs refuses with "built from a different config or upstream build", and `dry-run` lists it as `stale`
(each peel draw separately, `peel.draw1` / `peel.draw2`). A stage whose outputs no longer match its
manifest (deleted, truncated or rewritten) refuses as `DAMAGED`, and `dry-run` lists it as `damaged`.
In both cases remove that directory and every later one to rebuild (when only a draw was rebuilt, removing
`peel/STAGE.json`, `beds_of_record.tsv` and `draw_of_record.json` is enough for the peel itself).
Markers written before content digests and build ids (cartoagent-lite before `fix/pr36-orchestrator`) read as
`stale`: their keys used file sizes.
Each stage takes a lock (`<out>/.<stage>.lock`), so two peel jobs share the sections and kit stages
safely: one builds them while the other waits and then skips. Inside a draw directory, punkst residue
fits whose `results.tsv` exists are reused, and punkst writes under `<prefix>.partial` until it exits, so
a fit killed by its time limit leaves nothing to reuse. A build writes `.BUILDING.json` (its key) when it
starts: an unfinished directory from another config refuses ("UNFINISHED build") instead of resuming
with the old fits; the same config resumes it.

### Figures (after the home stage; report only)

`python -m cartoagent_lite.tissue_domains figures --config cfg.json [--out DIR]` reads the finished run and writes
`<out>/figures/overview.png` and, when a window qualifies, `zooms.png`. It changes no output and takes seconds.

- **overview.png**: **A** tissue regions, coloured so that neighbouring regions differ (the colours carry no
  meaning), with closed dark borders; the unassigned tissue, which no stable region took, hatched grey; regions
  ≥ 1 % of tissue labelled, and the legend lists each region's main fine programs with their share of molecules
  (`region_composition.tsv`). **B** large program domains (at or above the area floor, program supported), rescued ones
  (a program its region's average hides, added after the peel) outlined red. **C** small program domains (below
  the floor, program supported). (On a pre-v1 home table the titles say "kept by the pre-v1 home check".) **D** composite (regions grey, unassigned hatched, large domains orange, small domains
  blue) with the zoom windows Z1–Z4.
- **Ids, not program numbers, on the map.** Every element has its own id numbered by area, like clusters:
  R1… regions, L1… large and S1… small program domains (one id per program and size; all of a program's domains
  of that size share it). No element is 100 % one program, so legends read "L1 · top program 2 · SkeletalMuscleCell,
  41 % of molecules; program mass 8× enriched" (never "mostly": the top program often holds well under half) (the share of the element's attributed molecules from the census, and the
  program's theta-mass enrichment in the bed; the core-gene evidence is the v1 label, not this number). The eight largest of each layer are coloured; the rest share one neutral.
- **zooms.png**: up to `max_zooms` square windows of `zoom_mm`, chosen greedily where the most distinct program-supported (kept)
  programs (large and small domains counted apart, ≥ 8 pixels each) meet, never overlapping; a window needs
  ≥ `min_programs`. Regions appear as a faint hint of their colour with dark borders and R labels; large domains
  as a tint with an outline in their colour (red when rescued) and L labels; small domains solid with S labels.
- The title states the fine model once (`model_label`); program names come from `alias` and are the current
  state of the naming loop, so the figure says they are provisional until localized and program supported.
- One slide is drawn whole: on a multi-section slide every section appears in place.

## Sizing (measured, from the port plan)

| Job | Header | Per dataset | Source |
|---|---|---|---|
| `k24_fit` | `-c 8 --mem=3G -t 0:08:00` | pup 1.92G MaxRSS / 3:54; VisiumHD, E18.5 ran within 512M (not otherwise measured) | original run, job 53941495 |
| `peel` (one draw) | `-c 4 --mem=6G -t 4:48:00` | VisiumHD `-c 3 -t 7:30`; E18.5 `-c 4 -t 12:00`; PEAK_RSS 2.2 / 3.5 / 2.8 GiB + punkst ≤ 1.9G | original peel run, A7 at -c 4 |
| `thin` | `-c 1 --mem=3500M -t 0:20:00` | MaxRSS VisiumHD 1.08 GB (`--mem=1700M`), E18.5 2.33 GB; elapsed 7:22 / 8:45, TotalCPU = elapsed | original thin-tier run, jobs 52243220/1 and 54535164/5 |
| `census` | `-c 2 --mem=3840M -t 0:50:00` (first port run) | pup 2.50 GiB / 12:29; VisiumHD 4608M, 28:48 (`-t 1:45:00`); E18.5 8G, 40:09 (`-t 2:30:00`) | original census run, jobs 53882151/48/49 |

Not measured: the kit inside the first peel job (the original kit job asked 8G as an unmeasured first
request) and the ported census, which streams the hex file twice (and runs the beds and verdict steps,
a separate job before) but keeps attribution only for nominated pairs: its first run gets ~4× the
original elapsed, then `-t` folds back to 2× the measured value. Two draws double the peel's cost.
Under presence rule v1 (`census --attribution all`, `presence_rule: "v1"`) the attribution covers every
scored pair (the credit check), not only the nominated ones: memory and time grow with the number of pairs,
so re-pilot the census (sacct MaxRSS / Elapsed / TotalCPU) and refold `--mem` / `-t` / `-c` before any fleet.
The verdict step under v1 also runs the null (1,000 draws per factor, 100,000 where a pass hits the p floor):
the pup's 24,437 pairs took ~7 min on one Mac core; measure it on the cluster before sizing that job.

## Sections and multi-section slides

What is slide-wide: the seed fits, the kit's components, the cut value and the classes, the peel's residue
fits, classes, residue share and stop rule, and the home check's residency. What is per section: the kit's
nearest-neighbour search (Amendment 23 item 6), the peel's in-tissue cut (0.0678 × the section's mean
molecules per row), the thin tier's program means (every enrichment), permutation strata, shift null
(inside the section) and "a coarse domain elsewhere" (satellites), and the census references (gene share,
density, enrichment). One section reproduces the no-section path exactly (tested output for output).

**The gap rule on serial sections (Amendment 23 item 6, ruled "Within-section NN").** The kit's cut comes
from each domain's nearest-neighbour cosine. Pooled over the slide, a tissue present in several sections
gave every domain a cross-section twin, so the "domains alone in their tissue" population the rule needs
could vanish (NO-CLEAN-CUT), or, with a batch shift between sections, the cut fell between sections and
gave each section its own classes. The kit now searches each domain's nearest neighbour among the domains
of its own section only (a domain's section = the majority section of its rows; a domain alone in its
section has no neighbour and scores −1, below the band). The cut found that way is applied slide-wide:
classes are still clustered over every domain, so one tissue is one class, and one peel bed, across
sections. `kit_report.txt` adds `nn_sections` when there are several; with one section it is byte for byte
the original. Tested on synthetic slides of two copies of one section: exact copies give the one-section
cut and classes (slide-wide: NO-CLEAN-CUT); copies under a per-gene batch shift give the one-section class
count and partition (slide-wide: a cut between the copies and twice the classes). The kit stage therefore
reads the sections stage (`--only kit` needs it; an existing kit given as `kit` does not). An existing kit
whose `kit_report.txt` has no `nn_sections` line was built with the slide-wide rule (Amendment 22, or
the original kit job); on a slide of several sections dry-run and the kit stage warn, and it should be rebuilt
unless the run is an identity replay. The peel's per-round gap cut is NOT a diagnostic only: classes are
always cut at the kit's cut, but from round 1 on a round whose own gap rule certifies no cut opens no new
bed (the gate, `peel.run(gate=True)`, bed −3 in the bed records), and that per-round rule stays slide-wide
(see the risks below).

Known risks, open for rulings:
- **The Amendment 23 defaults:** with no `a23` block the orchestrator runs item 1 on and item 2 off. That is
  neither run the amendment defines (item 8: switches off = Amendment 22; the frozen "A23 run (switches
  on)": items 1 and 2 on). Dry-run warns while the defaults give this mixed run; the defaults await the
  user's ruling.
- **The peel gate on several sections:** the per-round gap rule that gates new beds in rounds ≥ 1
  (`peel.py`, `gap_cut(prof)` on the residue domains) is slide-wide; item 6 covers only the kit's rule.
  When residue domains have near-identical twins in another section, it can return no cut, block every
  new bed, and send the rest of the tissue to the RESIDUE bed after 3 empty rounds. Seen for exact copies;
  independent noise without a batch shift still certified a cut (about 0.995, against 0.94 on one section;
  5 synthetic seeds), so the gate passed. Passing section ids
  to it would need a ruling.
- **Descended kits and batch-split classes:** floor descent unblocks the cut on a slide of small pieces, but
  it does not make the classes tissue classes. The quail Stereo-seq slide (HH12.5, 3 chips tiled into one
  virtual slide, 9 sections of 0.36–0.51 mm², 12 µm) has 70 % of its hexagons under the 450-hexagon floor
  and ends NO-CLEAN-CUT under the single floor; it descends to rung 1 (225) on all three seeds and cuts.
  But at every floor tried (200 to 292) and in both nearest-neighbour modes, no class spans two chips
  (one exception: seed 2 with within-section NN collapses to 2 classes, one holding 97 % of the tissue).
  Inside a chip, classes do span sections. It is not depth (section 8, at 1,371 molecules per hexagon,
  groups with its own chip at ~2,550, not with ~2,000). The K=24 topic labels do not split by chip (ARI of
  label against chip 0.008–0.014): the chip effect enters at the kit's whole-transcriptome profile cosine.
  Rescaling each gene by its chip mean (a diagnostic) makes classes span chips but collapses them to one
  dominant class plus single-domain classes, not reproducible across seeds (class ARI 0.36–0.54). At 225
  hexagons the 38 domains carry 4 of the 24 topics; the fine structures are in the 48 % of tissue below the
  floor. Read `kit/class_sections.tsv` (domains per class per section) and `kit/class_seed_ari.tsv`
  (each other seed as the kit's reference) before ruling; telling batch from tissue needs its own
  preregistration (a class definition on topic composition, or a declared batch input validated on
  held-out multi-chip data), not a floor.
- **Item 6 on slides of small pieces:** a domain alone in its section scores −1, below the search band,
  but still counts towards the band's 5 % low side. When most "alone in its tissue" domains sit on
  separate single-domain pieces, the gap between same-tissue and alone domains is never inside the band:
  the rule cuts inside the same-tissue population (extra classes) or returns NO-CLEAN-CUT. On synthetic
  slides of 24 true classes (30 seeds): one section, and a big section with 3 alone domains plus 9
  single-domain pieces, both gave 24 classes 30 of 30; a big section with no alone domains plus 12
  single-domain pieces gave 25–29 classes on 11 seeds and NO-CLEAN-CUT on 19. Leaving such domains out
  of the search instead of scoring them −1 does not fix it; the limit is in the frozen rule. On the quail
  slide (9 small sections, descended kit) the class map is not reproducible across seeds with the
  within-section search (class ARI 0.02–0.42); the slide-wide search reproduces it (0.98–0.99) but the
  map is still split by chip (see "Descended kits" above), so neither mode is a fix there.
- **Constants fitted on ~700k-row single sections:** the epochs rule max(2, round(1.2M / n)), MIN_SHARE 2 %
  and K=24 apply to the whole slide.
- **`sections: auto`** finds glass gaps over 100 µm. Pinched or torn sections need the
  section-identification skill and a file; a partial file (−1 = detect) pins only the rows it names.
- **The home check's density floor** is the pup's absolute 0.05 molecules per hexagon, scaled for lattice
  area only, not for depth. On a much shallower slide, core genes fall under it sooner and 'program supported'
  becomes 'genes only' or 'unassessable' more often (GENUINE becomes MIDDLE / INCONCLUSIVE in the record codes). `STATUS.json` reports `molecules_per_hex` beside the floor;
  a depth-scaled floor would need its own amendment.
- **Fragment pools** carry `sections_with` / `n_sections`, but recurrence across sections is not a rule.
  Serial sections need registration first.
- **RESIDUE counts as a return in the draw comparison:** `peel.ret_split` treats the other draw's RESIDUE
  bed like any bed, so a stable bed holding most of the other draw's (small) residue returns 1.0 there and
  can be called reproducible and draw-independent (review of cartoagent-lite PR #36, finding 7). This is the A9
  original's arithmetic, ported as is; excluding the residue changes the outputs of record and awaits the
  user's ruling.

## Identity gates (datasets with outputs of record)

A port run is not a reproduction until these pass on a compute node, comparing decompressed content and
leaving out timing, path and commit keys:
`scripts/equiv_kit.py` (kit rebuilt from the k24 seeds: domain map, classes, cut), `scripts/equiv_punkst_io.py`
(the readers and joins every stage uses: `peel`, `thin_tier`, `home_check` and the orchestrator read results /
model files and join rows through `cartoagent_lite.punkst_io`), `scripts/equiv_peel.py run|compare|coarse` (residue fits reused
from the frozen draws; draw of record and draw-dependent shares; `coarse` = `thin_tier.peel_coarse`, the
coarse stage's adapter), `scripts/equiv_thin_tier.py --ref <frozen A21 / A22 output dir>` (without `--ref`
it compares the original DRIVER run against this checkout's library, so a library change moves both
sides alike; `--ref` is the gate on `run_arrays` / `score`) and `scripts/equiv_home_check.py
claim|census|verdicts|home` (`verdicts --no-rho-check` on the pup). Each script's docstring gives its
invocation. The orchestrator calls these functions with their defaults except where the config says
otherwise (`home.chunk`: pass 1000 to replay the pup's census byte for byte). It reads sections from one
place, and with `sections: none` it hands every module its no-section path. A pup replay sets `kit` (the
kit of record) and `record` (the LOTO npz), `home.rho_check: false`. Every T1 identity replay (Amendment 23 Tests) sets
`a23.specific: false`: the orchestrator turns item 1 on by default, and with it on the verdicts are Amendment 23's, not
the A21 / A22 outputs of record. A replay of the A23 run's verdicts sets `a24.exact: false` (24a is on by default with item 1).
`equiv_home_check.py` pins every BLAS to `--blas-threads` (default 1) before numpy loads, and `--run-original` inherits
the pin: the census's `bed_mass` is a BLAS product (`mbf.T @ THm`, verbatim from the original) whose last bits depend on the
thread count and the node, so it is bitwise only when the original ran in the same job. Against a stored `--orig-out` a
last-bit difference (relative <= 1e-12) prints `OK~` and does not fail; every other array, the attribution cells and
`theta_mass_beds.tsv` stay exact.

## Failure catalogue

| Symptom | Cause | Action |
|---|---|---|
| `kit … NO-CLEAN-CUT`, run stops before the peel | Fewer than 20 domains in [0.50, 0.999] even at rung 2 (a band failure descends first: `floor descent: …` log lines), or no gap ≥ 5× the median (never descends: `floor_rung 0`) | Frozen outcome. A NO-CLEAN-CUT still there at rung 2 is final. Report the gap lines. Do not set a cut. On several sections see "The gap rule on serial sections (Amendment 23 item 6)" and the item-6 risk for slides of small pieces above; a cut that still fails, or classes that split by section, needs a ruling from the user |
| `kit floor descended to rung k (F hexagons): class map not of record until the user rules` | Fewer than 20 domains reached the band at the area floor; the kit cut at 1/2 or 1/4 of the area | Show the user `kit/kit_report.txt`, `class_sections.tsv` (do classes span sections? chips?) and `class_seed_ari.tsv`. Set `descended_kit_proceed` only on their ruling; see the risk "Descended kits and batch-split classes" |
| `kit: … was built under the single-floor rule` / `… under floor descent` | The kit stage (or the config's `kit`) was built under the other `floor_descent` setting, which is in no key | Move `<out>/kit` aside (and the stages after it) on the user's word to rebuild under the current rule, or set `floor_descent` to match the kit for a replay |
| `measured pitch … off by > 25 %` (dry-run, sections or kit) | Wrong `lattice_um` / `units_per_um` (a Stereo-seq slide without `units_per_um: 2`) | Fix the units. Never let it run: a pitch too small links nothing and ends as a false NO-CLEAN-CUT |
| Kit: zero domains at the floor | Wrong `lattice_um` / `units_per_um` (floor too large), or a pilot cropped by rows | Fix the units. Pilots crop spatially (`kit.py --crop`), never by row count: punkst orders rows by random key |
| `equiv_home_check census`: `DIFF census bed_mass` alone, everything else OK | The original's and the port's BLAS summed in different orders (another thread count or node: a stored `--orig-out` from another job, or a harness older than the BLAS pin) | Rerun with `--run-original` in one job (bitwise); the current harness prints a stored original's last-bit difference as `OK~` |
| Seed fit wrote only `model.tsv` | punkst run without `--transform` | `fit-seed` always passes it. Rerun the seed |
| `gene index … >= F` in the kit | `features` is a training subset (VisiumHD `features_shared.tsv`) | `features` = the hex build's own stats file. Put the subset in `fit_features` |
| `rows without a result` assertion in the peel | A seed fit dropped ≥ 1 % of hex rows | The seed was fitted on another hex file. Refit it from this prep |
| `peel mapping share … under 0.90` | Fine fit and peel rows on different lattices or coordinate frames | One prep for every fit |
| `rows have no hex row within pitch / 4` | Fine fit not on the hex file's lattice | Same |
| `built from a different config or upstream build` | A config entry or input file a stage reads changed after it ran, or a stage before it was rebuilt with other outputs | Show the user which stage is stale. Remove it and the stages after it on their word |
| `DAMAGED (outputs no longer match STAGE.json …)` | A file the stage wrote was deleted, truncated or rewritten after it finished (a scratch purge, a partial copy) | Show the user the listed files. Restore them byte for byte (from standby) or remove the directory and the stages after it on their word |
| `peel drawN … is STALE` | One draw was built under another config (or before an upstream rebuild) | Remove that draw directory on the user's word and rerun it; the draw of record waits for both |
| `UNFINISHED build from a different config` | A job died mid-stage (e.g. a peel draw at its time limit) and the config changed since | Remove that directory on the user's word; resuming would reuse fits made under the old config |
| `Spearman(theta mass, beta column mass) … < 0.9` | Fine results and model from different fits (seed, K, run) | Point `fine` at one fit's results and model; a projected θ (the pup) sets `home.rho_check: false` |
| Census `theta rows left over` | Fine results not co-ordered with the hex file | The fine fit must come from this hex file (punkst keeps row order) |
| `more than 0.1% of mass has no theta` | The fit dropped many non-trivial hexagons | Check the fit's filters before trusting any verdict |
| All verdicts DESCRIPTIVE | No `controls` TSV | Expected on a new dataset. Report as descriptive |

## What the map does not establish

The beds are domains of the K=24 model's argmax, stable across its seeds. They are not anatomical
labels: naming them is your project's step. A fine unit is a coherent program structure that
passed the nulls. It becomes a claim about its program only when its own pair is program supported (kept). An admitted fragment
pool is a proposal, whatever its null ratio.
