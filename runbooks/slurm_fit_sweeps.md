<!-- provenance: authored 2026-08-10 (transform: author) from earlier analysis code by the same author (not distributed).
     Skeleton code below is authored; the quoted commands, flags and gotchas are the
     original's, verbatim where possible. -->

> **STATUS — case study, not a validated general runbook (DESIGN §5).**
> These patterns have one demonstrated consumer: the negative-control / LOTO campaign on
> a single dataset — Xenium Prime P1 mouse pup sagittal FFPE, model `t18-f192` (192 LDA
> factors, 18 µm hexagons) — run on one SLURM cluster. Marker panels, factor
> IDs, thresholds and every number in the "Case-study numbers" section are measurements
> from that campaign, not defaults. The claim that the patterns generalize is **pending
> the Phase-4 second-dataset run** (DESIGN §9), after which this banner is lifted.

# SLURM fit sweeps — self-adjudicating arrays, the punkst pipeline, and the LOTO/matched-null harness

Three reusable patterns for running many FICTURE/punkst LDA fits on a SLURM cluster and
getting *verdicts* back, not just models:

1. **Self-adjudicating array jobs** — each array task scores its own fit and appends one
   greppable `SEEDRESULT … verdict=X` line to a shared results file.
2. **The canonical punkst pipeline invocation** — `pts2tiles → tiles2hex → lda4hex`
   (invoked as `topic-model` in v0.1.2), with its three independent stochastic layers.
3. **The LOTO / matched-null contrast harness** — leave-one-tissue-out vs a depth-matched
   random-removal null, 8 seeds per arm, pre-registered.

## 1. Self-adjudicating array jobs (`SEEDRESULT`)

Principles, all load-bearing in the original analysis:

- **Array task id = seed.** `--array=4-13` extends a prior hand-run set (seeds 1–3)
  without renumbering; the header comment records that prior so the results file reads
  as one series.
- **State what varies.** The script's comment block declares the sweep is *identical to
  the reference arm in every respect except `--seed`* — that sentence is the experiment.
- **Pin every stochastic knob you are not sweeping**: `PYTHONHASHSEED=$SEED` plus all
  BLAS/OpenMP thread counts (`OMP/MKL/OPENBLAS/NUMEXPR/VECLIB`) fixed to the allocation.
- **Each task adjudicates itself** from its own outputs — no post-hoc notebook pass. The
  verdict logic is per-experiment; the *pattern* is that it reduces to one line.
- **Emit the verdict line twice**: `echo` to the task's own stdout log AND `>>` to one
  shared results file. The shared file is the one-command tally; the per-task log is the
  recovery path if the shared file is lost or an append is clobbered. Single short
  appends in O_APPEND mode do not interleave in practice (< PIPE_BUF); use `flock` if
  paranoid.
- **Score by specificity (lift), never raw weight.** Raw-weight argmax is dominated by
  abundant genes and misassigns markers; the original analysis's crude-check false alarm came from
  exactly this.

Skeleton (generalized from the original seed-sweep script):

```bash
#!/bin/bash
#SBATCH --job-name=fit_seedsweep
#SBATCH --partition=<partition>
#SBATCH --time=<hh:mm:ss>
#SBATCH --cpus-per-task=<T>
#SBATCH --mem=<M>G
#SBATCH --array=1-12                       # array task id = seed
#SBATCH --output=<BASE>/logs/seed_%A_%a.out
#SBATCH --error=<BASE>/logs/seed_%A_%a.err
# <What this sweep varies: NOTHING but --seed. What it extends: seeds already run.
#  How each task adjudicates: which markers, which comparison, what SPLIT/LUMP mean.>
set -euo pipefail
BASE=<BASE>
IN=$BASE/shared/hex_input.tsv.gz           # inputs built ONCE, shared by every task
SEED=$SLURM_ARRAY_TASK_ID
OUT=$BASE/sweep/seed${SEED}
mkdir -p "$OUT"

export PYTHONHASHSEED=$SEED OMP_NUM_THREADS=<T> MKL_NUM_THREADS=<T> \
       OPENBLAS_NUM_THREADS=<T> NUMEXPR_NUM_THREADS=<T> VECLIB_MAXIMUM_THREADS=<T>

echo "[$(date)] START seed=$SEED host=$(hostname)"
<fit command> --input "$IN" --output "$OUT/model" --seed "$SEED" <fixed flags>

# --- adjudication: this task scores its own fit --------------------------------
bash "$BASE/lift_analysis.sh" "$OUT/model.model_matrix.tsv.gz" "$OUT/lift_check"
M="$OUT/lift_check/marker_top3factor.tsv"
[ -s "$M" ] || { echo "SEEDRESULT seed=$SEED verdict=UNMEASURED reason=no_marker_table" \
                 | tee -a "$BASE/sweep/results.txt"; exit 1; }
# NOTE the `|| true`: under `set -euo pipefail` a grep that finds nothing returns 1,
# pipefail propagates it, and `A=$(top X)` would ABORT the task — killing it before
# it can emit its own verdict line, so the seed vanishes from the denominator
# instead of showing up as a failure. Capture, then check.
top() { grep -P "^$1\t" "$M" | cut -f2 | cut -d: -f1; }
A=$(top <markerA>) || true
B=$(top <markerB>) || true
if [ -z "$A" ] || [ -z "$B" ]; then
  V=UNMEASURED                              # a marker is absent: say so, never LUMP
elif [ "$A" != "$B" ]; then V=SPLIT
else V=LUMP
fi
LINE="SEEDRESULT seed=$SEED <markerA>=f${A:-NA} <markerB>=f${B:-NA} verdict=$V"
echo "$LINE"                                # copy 1: this task's own log
echo "$LINE" >> "$BASE/sweep/results.txt"   # copy 2: the shared tally file
echo "[$(date)] DONE seed=$SEED verdict=$V"
```

`UNMEASURED` is not a third outcome, it is the absence of one: a missing marker means the
adjudicator could not run, and folding that into `LUMP` would report an answer nobody
measured. Every task must emit exactly one `SEEDRESULT` line whatever happens, or the rate
below is computed against a denominator that silently shrank.

Reading the sweep afterwards is one command each:

```bash
grep -h SEEDRESULT <BASE>/sweep/results.txt | sort -t= -k2 -n   # the series
grep -hc SEEDRESULT <BASE>/sweep/results.txt                     # the DENOMINATOR
grep -c 'verdict=SPLIT' <BASE>/sweep/results.txt                 # the rate
grep -c 'verdict=UNMEASURED' <BASE>/sweep/results.txt            # tasks that could not adjudicate
grep -h SEEDRESULT <BASE>/logs/seed_*.out                        # recovery path
```

Check the denominator against the array size *first*: if it is short, seeds died before
adjudicating and every rate above is over the wrong base.

The original adjudication helper is worth imitating: awk-only, so
it runs on a login node; computes column-normalized per-factor gene probabilities
`P[g,f]`, lift `P[g,f] / mean_f' P[g,f']`, per-factor top-15 gene lists, and per-marker
top-3 factors — everything the verdict needs, from the `model_matrix` alone.

Beyond the binary verdict, classify configurations label-independently: reduce each run
to a *set partition* of a marker panel (so factor renumbering cannot confound) and
compare runs by mean cosine of Hungarian-matched factors.

## 2. Canonical punkst (FICTURE2) pipeline invocation

**No compilation needed.** punkst ships prebuilt Linux tarballs for HPC clusters on
GitHub Releases (v0.1.2 at import time):

```bash
curl -sSL -o punkst_v3.tar.gz \
  https://github.com/Yichen-Si/punkst/releases/download/v0.1.2/punkst-0.1.2-linux-x86_64-v3-glibc2.28.tar.gz
tar xzf punkst_v3.tar.gz && punkst-0.1.2-linux-x86_64-v3-glibc2.28/bin/punkst --help
```

⚠ **Match the prebuilt binary to the WEAKEST node you may land on.** The original analysis's first
sweep lost 7/12 runs to `SIGILL` (rc=132): the `x86_64-v4` (AVX-512) tarball was chosen
from the *transfer node's* `/proc/cpuinfo`, but the compute nodes were heterogeneous —
non-AVX-512 nodes crashed instantly. `x86_64-v3` (AVX2) ran everywhere. SIGILL kills the
process outright rather than corrupting output, but re-run everything on one binary so
no result depends on a vectorization difference. Check glibc too (`ldd --version` vs the
tarball's `glibc2.28` suffix).

The three steps (validated end-to-end in the original analysis; the LDA step is listed as `lda4hex`
in the subcommand help and invoked as `topic-model` in v0.1.2):

```bash
PK=<path>/bin/punkst

# 1. points -> tiles   (reads .gz DIRECTLY — no decompression of the transcripts file)
$PK pts2tiles --in-tsv transcripts.tsv.gz --icol-x 0 --icol-y 1 --icol-feature 2 --icol-int 3 \
    --skip 1 --tile-size 500 --out-prefix tiles --temp-dir tmp --threads 16
#    -> tiles.tsv (4 cols), tiles.index (BINARY), tiles.features.tsv, tiles.coord_range.tsv

# 2. tiles -> hexagons
$PK tiles2hex --in-tsv tiles.tsv --in-index tiles.index --feature-dict tiles.features.tsv \
    --icol-x 0 --icol-y 1 --icol-feature 2 --icol-int 3 \
    --hex-grid-dist 18 --out hex_18.txt --randomize --seed 1 --temp-dir tmp --threads 16
#    -> hex_18.txt, hex_18.json, hex_18.feature.stats.tsv, hex_18.count_hist.tsv

# 3. hexagons -> LDA model
$PK topic-model --in-data hex_18.txt --in-meta hex_18.json --features tiles.features.tsv \
    --n-topics 192 --n-epochs 2 --sort-topics \
    --min-count-per-feature 100 --min-count-train 20 \
    --exclude-feature-regex '^(?:Gm\d+|(?:Blank|BLANK|NegCon|NegPrb|mt-|MT-).*)$' \
    --out-prefix h18.k192 --transform --threads 16 --seed 1
#    -> h18.k192.model.tsv, .results.tsv, .pseudobulk.tsv
```

The fit filters above are the pup's recipe; in a fit-harness config they are tokens of the declared dataset profile
(`{{profile:fit_harness.min_count_per_feature}}` 100, `min_count_train` 20, `exclude_feature_regex`; all INHERITED on the
pup, `docs/profiles.md`). MOSTA declares its own regex without `Gm\d+` (DECLARED, dropped 2026-08-10). A token with no
profile, or an undeclared key, refuses by name; a config with literal values renders as before.

The `model.tsv` comes out as `Feature` + factor columns `0…K-1` — the same format as a
CartoScope-deployed model export, so downstream analysis scripts apply unchanged.

**Gotchas paid for already** (the original analysis's words: all self-inflicted, recorded so they
aren't repeated):

- `--feature-dict` is **required** for `tiles2hex` when the feature column holds gene
  *names*; omitting it throws `ERROR: Error parsing line:` on a perfectly valid row.
- It is `--hex-grid-dist`, **not** `--hex-size`.
- `--out hex_18.txt` is a **filename**, not a prefix (`--out hex_18` yields a file
  literally named `hex_18`).
- Don't glob `tiles*.tsv` — it matches `tiles.coord_range.tsv` / `tiles.features.tsv`
  first.
- Check whether the feature filters actually bite on *your* panel before treating them
  as a confound between runs (on the original analysis's curated 5,010-gene Xenium panel the regex
  removed 0 genes and the count floor removed 1 — a no-op; on an open-ended panel they
  will not be).

### The three independent stochastic layers

| layer | knob | isolates |
|---|---|---|
| hexagon anchoring | `tiles2hex --randomize --seed` | whether *where the grid falls* changes the programs |
| LDA initialization | `topic-model --seed` | classic local-optimum variation |
| per-document init | `topic-model --reproducible-init` (**off by default**) | whether residual non-determinism is removable |

Sweep design implication: **build hexagons once and share them** across all array tasks
so the sweep varies *only* the LDA seed; a separate arm varies the hexagon seed with the
LDA seed fixed. If hexagon anchoring dominates, that is a different (and more
interesting) finding than "LDA is random."

`--reproducible-init` ("Enable deterministic per-document random initialization
(slower)") means the engine ships a determinism control that is off by default — so a
seed sweep is naturally a **2×N design**: a default arm (does the engine show seed
fragility out of the box?) and a deterministic arm (does the flag eliminate it, at what
cost?). If the default arm is fragile and the flag fixes it, the recommendation for
published models writes itself.

**Measured (2026-10-09, punkst `0fcf084`, one K = 192 fit, ~760k hexagons, 12 threads; hexagons, features and every
other flag identical):**

| pair of fits | same `--seed`? | `--reproducible-init` | programs matched one-to-one (Hungarian on beta cosine) |
|---|---|---|---|
| replay | yes | off | median cosine 0.65; 12 % of programs at ≥ 0.95 |
| seed change | no | off | median cosine 0.65; 16 % at ≥ 0.95 |
| replay | yes | **on** | **identical** (max abs beta difference 2.6e-9; 192 / 192 at cosine 1.000) |

So the default arm is fragile and the flag fixes it, multithreaded, with no slowdown seen (32 min with the flag, 41 min
without, on a shared node). Without the flag `--seed` does not identify a model: a same-seed replay differs as much as
a seed change, so the "between-seed" spread of a default-arm sweep is mostly per-document initialisation noise.

**Recommendation.**
- Fit **of record** (any model others build on, cite or refit, including pipeline refits inside a run): pass
  `--reproducible-init`, and record seed and flag in the provenance.
  In the fit harness that is `"train_args": ["--reproducible-init"]` in the config; the template passes
  `train_args` straight to `topic-model`, so no template change is needed.
- Seed **sweep**: keep the 2×N design and name the arm a claim rests on. A noise model measured on the default arm
  includes the initialisation noise, so a comparison against an existing default-arm campaign stays like-for-like.

## 3. The LOTO / matched-null contrast harness

**Question**: does removing tissue T from the training data degrade factor F *beyond
what the removed mass accounts for*? (If yes, F is anchored by signal outside its home
territory.)

**Design** — two arms × 8 seeds, plus a fixed reference:

| arm | training data |
|---|---|
| `loto_T` | whole section minus the hexagons of tissue class T |
| `loto_random` | whole section minus a **depth-matched random hexagon set of identical size** |
| `whole` (reference) | the whole section (fit once per seed, or reuse an existing sweep) |

Invariants that make the contrast readable — each was needed:

- **Identical trained-document counts by construction** (the random set matches the
  removed set in hexagon count and total molecule depth). Removing a tissue changes mass
  and composition *together*; the matched null is what separates them.
- **Identical feature support forced across all arms** (same gene list into every fit),
  and optimizer update counts equalized across arms.
- **Identical K** — the factor budget is held fixed so the only difference is the data.
- **8 seeds per arm**, because the readout is a median over seeds compared against seed
  spread.

**Readout.** For each factor: best-match `cos_√P` against the reference model, per seed;
then `Δ = median(loto_T) − median(loto_random)`. A hit must clear ALL of:

1. top rank genome-wide (all K factors scored, not just candidates);
2. `|Δ|` a stated multiple of the per-arm seed IQR — a large Δ with a huge IQR is an
   *unstable* factor, not a tissue-dependent one; reading it as a hit is the trap;
3. `|Δ|` exceeding the share-model (mass-accounting) prediction, with a p-value on the
   excess.

The genome-wide median Δ (with MAD) is the built-in null check: if the removal is truly
specific it sits at ≈0.

**Pre-registration discipline.** Write the analysis plan — arms, seeds, readout,
verdict thresholds, and **degeneracy gates** — to a file on disk *before any results are
seen*. The gates matter as much as the
hypotheses:

- **Empty-slot degeneracy**: a fit whose data cannot support K topics leaves
  uninstantiated slots that are literally flat columns; best-match cosine against them
  saturates at exactly 1.0000 and the arm reads as a *perfect* score. Gate on effective
  K (topics actually instantiated); an arm that fails the gate is reported
  **UNDER-DETERMINED — never "programs absent."** This is why tissue-only arms at full
  K produced no usable number in the original analysis, and why the north-star claim rests on LOTO.
- **Controls in every batch**: known-stable factors must come out flat, and the
  genome-wide null must be tight, or the metric is broken. Every metric failure in the
  original analysis was caught by in-batch controls and by nothing else.
- **Record failed designs**: the share-model *residual* could not detect the original analysis's
  effect (residual spread ~10–20× the matched-null spread); *the design that delivers
  is the matched null, not a residual against a calibration curve.* A tissue-only arm
  needs K reduced to the tissue's own complexity or a degeneracy-safe readout.

Skeleton:

```bash
# prep (once): removal masks from the domain/tissue-class assignment
#   hexes(T)          -> arm_loto_T.remove.txt
#   random set R with |R| = |hexes(T)| and depth(R) ≈ depth(hexes(T))
#                     -> arm_loto_random.remove.txt
#   write arm_manifest.tsv: arm, removed_hexagons, removed_molecules, K, feature_list_sha

#SBATCH --array=0-15                        # 2 arms x 8 seeds
ARMS=(loto_T loto_random)
ARM=${ARMS[$((SLURM_ARRAY_TASK_ID / 8))]}
SEED=$((SLURM_ARRAY_TASK_ID % 8 + 1))
filter_hex "$IN" "masks/arm_${ARM}.remove.txt" > "$OUT/input.tsv"   # your subset step
$PK topic-model ... --seed "$SEED" --out-prefix "$OUT/${ARM}_s${SEED}"
# self-adjudicate (pattern 1): effective-K gate computed in-task
EK=$(count_effective_topics "$OUT/${ARM}_s${SEED}.model.tsv")
echo "LOTORESULT arm=$ARM seed=$SEED effK=$EK gate=$([ "$EK" -ge <floor> ] && echo PASS || echo DEGENERATE)" \
  | tee -a "$BASE/loto/results.txt"

# collect (once, after the array): per-factor best-match cos_sqrtP vs reference,
# medians per arm, Δ, seed IQR, genome-wide median/MAD, share-model prediction,
# verdict per the PRE-REGISTERED thresholds only.
```

## Case-study numbers (Xenium P1 pup, t18-f192) — what grounds the patterns

- **FICTURE1 13-seed sweep** (pattern 1's origin): clean-split rate 2/13 (~15%); the 13
  runs produced 11 distinct configurations (no small set of attractors) while global
  run-vs-run similarity stayed ~0.88 — a canonical biological boundary can silently
  vanish while the model as a whole looks fine. Two apparent "Ihh-only splits" were
  off-target gut factors, caught only because the verdict recorded *which* factor each
  marker landed on, not just SPLIT/LUMP.
- **FICTURE2 (punkst) sweep** (pattern 2): 12/12 clean splits across both arms — the
  fragility was the old engine's. ~7 min 49 s per whole-pup K=192 fit (523.7M
  transcripts, 710,365 hexagons, 16 threads) vs ~6.5 h for FICTURE1 (~50×), which is
  what makes properly powered sweeps affordable.
- **LOTO north-star result** (pattern 3): 49 fits, 0 failures. Removing lymphoid class
  C14 degrades F102 by Δ −0.1905 — rank 1 of 192, 2.5–5× seed IQR, genome-wide median
  −0.0012 (MAD 0.0109); the share model predicts only −0.0443 of it, excess −0.146 at
  p = 0.0011. Controls F44/F118/F49/F50: +0.030/−0.001/+0.004/+0.000. The runner-up Δ
  (F129) had seed IQR 0.60 — the unstable-not-anchored trap, dodged by rule 2.
- **Degeneracy gate in action**: the tissue-only (`endo_only`/`endo_matched`) arms
  saturated at cos = 1.0000 in all 8 seeds (effective K 5–10 of 192) and were reported
  UNDER-DETERMINED; the matched-null contrast (MAD 0.011) detects the effect at >17σ
  where the share-model residual (MAD 0.075–0.22) cannot see it at all.

---

## Generalized implementation: `scripts/fit_harness/`

Patterns 1 and 2 above are prose; `scripts/fit_harness/` is the runnable version, written
for the Phase-4 second-dataset run (DESIGN §9) and dataset-agnostic by construction.

| file | role |
|---|---|
| `punkst_fit.sbatch.template` | generic array-capable sbatch: `pts2tiles` → `tiles2hex` → `topic-model`, with a per-task `POST_CMD` slot for `SEEDRESULT` self-adjudication |
| `render_sbatch.py` | stdlib-only renderer, config JSON → concrete sbatch; validates required keys |
| `configs/*.json` | one config per dataset — **the only place dataset values live** |
| `../tests/test_render_sbatch.py` | offline gate: renders, asserts, `bash -n`, refuse-on-missing-key |

A second dataset is a second **config**, not a second script:

```bash
python3 scripts/fit_harness/render_sbatch.py \
        scripts/fit_harness/configs/<dataset>.json -o /tmp/fit.sbatch
bash -n /tmp/fit.sbatch
# The rendered file's own header carries this two-submission form verbatim, with the
# config's values already filled in — read it there rather than retyping from here.
# The log dir must exist FIRST: sbatch does not create --output/--error directories,
# and a missing one fails the job at launch with no log to say why.
mkdir -p <out_dir>/logs
# stage 1 (once): prep — builds tiles + hexagons, shared by every seed AND every later
# arm. Its resource profile is NOT the fit's (longer walltime, more memory), and it must
# be --array=0: the rendered directive is the FIT array, and prep in a multi-task array
# races on the shared outputs (the harness refuses).
P=$(sbatch --parsable --array=0 \
           --partition=<prep_partition> --time=<prep_time> --mem=<prep_mem> \
           --export=ALL,CARTOAGENT_LITE_STAGE=prep /tmp/fit.sbatch)
# stage 2: the seed array, gated on prep, with the rendered fit resources
sbatch --dependency=afterok:$P --export=ALL,CARTOAGENT_LITE_STAGE=fit /tmp/fit.sbatch
```

What the harness adds beyond the patterns above, each because the original analysis or the
cross-dataset plan paid for it:

- **Prep/fit stage split with `.done` markers.** Hexagons and the feature dictionary are
  built once and shared — pattern 2's rule, enforced mechanically. Stages are idempotent,
  so a walltime kill resumes instead of restarting. `CARTOAGENT_LITE_STAGE=all` inside a
  multi-task array is refused rather than allowed to race.
- **A hard hexagon-geometry gate before any fit** (`PREPCHECK … gate=`). `--hex-grid-dist`
  is in the *input file's coordinate units*, not µm; a wrong value yields a perfectly
  healthy-looking model at the wrong spatial scale. The renderer has **no default** for it
  and refuses to render without one; the job then checks the realized hexagon count and
  mean molecules/hexagon against a stated expectation and stops before fitting if either
  misses — each pair independently, and a pair left at its sentinel default is reported as
  `gate=NOGATE_*` because that check did not run.
- **A feature-filter bite report.** "Check whether the feature filters actually bite on
  *your* panel" becomes a number in the log (`n_regex_hit`, `n_below_mincount`) — a no-op
  on a curated 5k panel, emphatically not on whole-transcriptome input.
- **A frozen feature-dictionary sha256** in `prep/prep_manifest.tsv`, so later arms can
  assert they trained on identical feature support.
- **A binary smoke check** that aborts on rc ≥ 128 before the allocation is spent — the
  SIGILL/weakest-node failure mode, caught in seconds rather than hours.

Worked example and launch procedure: `docs/mosta_launch.md`.
