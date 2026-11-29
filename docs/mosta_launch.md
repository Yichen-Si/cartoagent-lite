<!-- provenance: authored 2026-08-10 (transform: author) from earlier analysis code by the same author (not distributed).
     Live confirmations on the cluster 2026-08-10: both punkst v3 and v4 binaries present
     under <scratch>/; GEM header block = 6 '#' lines + column header 'geneID x y MIDCount';
     <scratch> 542T free. -->

# MOSTA Stereo-seq E16.5_E1S3 — Phase-1 launch procedure

Phase 1 of the cross-dataset plan: build the punkst input for MOSTA section **E16.5_E1S3**
once, then fit **K = 192** at **8 seeds** on the whole section. That fit is the reference
`whole` arm the Phase-3 LOTO contrast is scored against.

Everything below is driven by two files in this repo:

| file | role |
|---|---|
| `scripts/fit_harness/punkst_fit.sbatch.template` | generic, dataset-agnostic harness |
| `scripts/fit_harness/configs/mosta_E16.5_E1S3_phase1.json` | this dataset's values (data) |

The template is generic on purpose — a second dataset means a second config, not a second
script. The pattern it implements is documented in `runbooks/slurm_fit_sweeps.md`.

---

## 0. What Phase 1 is, and what it is NOT

**Phase 1 covers**: `pts2tiles` → `tiles2hex` → `topic-model` on the whole section, K = 192,
seeds 1–8, plus the two in-job gates (hexagon-geometry gate before fitting, effective-K
degeneracy gate after each fit).

**Phase 1 does NOT cover** — do not let a passing Phase 1 be read as any of these:

- **The LOTO arms.** `loto_thymus` and `loto_random` are **Phase 3**. They need removal
  masks built from MOSTA's *own published annotation* (Phase 2 — deliberately not our
  K = 24 domain pipeline, so the LOTO cannot be called circular), a depth-matched random
  hexagon set of identical size, and the same frozen feature dictionary. None of that is
  in this config.
- **The candidate-factor pre-declaration.** The plan requires: *"Pre-declare the candidate
  target factor from the `whole` fit by the concentration criterion, before running
  the LOTO arms."* That is an analysis step on Phase-1 output, done and written down
  **before** Phase 3 is submitted. This job does not do it.
- **Pre-registration.** The plan is explicit: pre-register before looking at results (the
  pup did, and three of its predictions failed). Phase 3's pre-registration
  file is written before Phase 3 runs, not before Phase 1.
- **Any claim that F102 recurs.** It will not; it is P1-pup-specific and demonstrably absent
  from embryo data. The transferable claim is the *method* claim.

---

## 1. Pre-flight checks

Placeholders: `<cluster>` is the SSH host of your SLURM cluster, `<scratch>` your scratch
folder there, `<backup>` backed-up storage, and `<checkout>` your cartoagent-lite checkout.

Run all of these before rendering. Each one has burned a real run somewhere in the original
analysis.

```bash
R="ssh"      # any way to run one command on the cluster; single-line reads only

# (a) BINARY EXISTS AND MATCHES THE WEAKEST NODE CLASS.
#     v4 = AVX-512 and SIGILLs (rc 132) on the cluster's non-AVX-512 compute nodes — that cost the
#     original analysis 7 of 12 runs. The config pins v3 (AVX2), which ran everywhere.
$R <cluster> "ls -l <scratch>/punkst-0.1.2-linux-x86_64-v3-glibc2.28/bin/punkst"
$R <cluster> "ldd <scratch>/punkst-0.1.2-linux-x86_64-v3-glibc2.28/bin/punkst 2>&1 | grep -c 'not found'"
#     -> 0. If nonzero, add the needed module to the config's "modules" list (e.g.
#        ["gcc/14.2.0"]) and re-render. The job also smoke-runs `punkst --help` on its
#        allocated node and aborts on rc >= 128, so a SIGILL costs seconds, not hours.

# (b) INPUT SIZE SANITY. Expect 4,053,007,636 bytes and a clean gzip.
#     Downloading it (or any other MOSTA section): runbooks/public_dataset_downloads.md —
#     CNGB throttles per connection; a segmented downloader must accept only HTTP 206.
$R <cluster> "stat -c %s <scratch>/mosta/E16.5_E1S3_GEM_bin1.tsv.gz"
$R <cluster> "gzip -t <scratch>/mosta/E16.5_E1S3_GEM_bin1.tsv.gz && echo GZ_OK"

# (c) COLUMN FORMAT / --skip. Confirmed 2026-08-10: 6 '#' lines then the header
#     'geneID  x  y  MIDCount' -> skip = 7, columns feature=0 x=1 y=2 int=3.
#     NOTE this differs from the primary pup run (x=0 y=1 feature=2 int=3).
$R <cluster> "zcat <scratch>/mosta/E16.5_E1S3_GEM_bin1.tsv.gz | head -8 | tr '\n' '|'"

# (d) DISK. <scratch> had 542T free (78% used) on 2026-08-10; the run needs headroom for
#     tiles.tsv (~750M rows, 4 columns, uncompressed — budget 20-40 GB), the temp dir, the
#     hexagon file, and 8 model/results/pseudobulk triplets.
$R <cluster> "df -h <scratch> | tail -1"

# (e) SCRATCH PURGE. <scratch> purges ~30 days after last ACCESS and is never backed up.
#     Phase 1's outputs are the reference arm for Phase 3 — if Phase 3 will not follow
#     within the window, plan the standby copy now (models + prep_manifest.tsv; NOT tiles.*,
#     which is regenerable bulk).
```

---

## 2. Render and push

```bash
cd <checkout>
python3 scripts/fit_harness/render_sbatch.py \
    scripts/fit_harness/configs/mosta_E16.5_E1S3_phase1.json \
    -o /tmp/mosta_phase1.sbatch
bash -n /tmp/mosta_phase1.sbatch && echo SYNTAX_OK

scp /tmp/mosta_phase1.sbatch \
    <cluster>:<scratch>/mosta/phase1_k192/mosta_phase1.sbatch
```

The rendered file carries its config path, template path and render date in its header —
never hand-edit it on the cluster; change the config and re-render, so the sbatch that ran
is always reproducible from a committed config.

Create the log directory first — SLURM does **not** create it and silently fails the
submission if it is missing:

```bash
$R <cluster> "mkdir -p <scratch>/mosta/phase1_k192/logs && echo LOGDIR_OK"
```

---

## 3. Submit — two stages, in this order

Prep and fit have different resource profiles, and a `stage=all` run inside an array would
have all 8 tasks race on the shared prep outputs (the harness refuses that outright).

```bash
# stage 1 — build tiles + hexagons ONCE (shared by every seed).
$R <cluster> "cd <scratch>/mosta/phase1_k192 && sbatch --parsable --array=0 \
  --partition=short --time=11:00:00 --mem=160G \
  --export=ALL,CARTOAGENT_LITE_STAGE=prep mosta_phase1.sbatch"
#   -> prints the prep job id, call it PREPJOB

# stage 2 — the 8-seed fit array, gated on prep succeeding.
$R <cluster> "cd <scratch>/mosta/phase1_k192 && sbatch --parsable \
  --dependency=afterok:PREPJOB --export=ALL,CARTOAGENT_LITE_STAGE=fit mosta_phase1.sbatch"
```

Both stages are **idempotent**: completed steps leave `.done` markers under `prep/` and are
skipped on resubmission. If prep hits the 11 h `short` wall, resubmit the identical command
with `--partition=medium --time=1-00:00:00` — it resumes at the step that was killed rather
than restarting. (`short` is the right first choice: 12 h cap, far better queue throughput
than `medium`, and every runtime estimate here is well inside it.)

One caveat after pulling a NEWER template over an existing `out_dir`: the marker fingerprint
gained fields in the round-1.5 hardening (pts2tiles 8 → 12; the tiles2hex marker embeds it,
10 → 15 — that is the one the fit stage checks), so markers written by an older render
stop the job with a schema message instead of resuming. The message names the one-line
marker refresh to run if — and only if — the input and settings are truly unchanged; it is
not the multi-hour "delete prep/ and rebuild" case.

---

## 4. Status and verdict — commands for a later session

```bash
B=<scratch>/mosta/phase1_k192

$R <cluster> "squeue -u $USER -o '%.10i %.12j %.8T %.10M %R' | tail -12"   # in flight
$R <cluster> "sacct -j PREPJOB --format=JobID,State,Elapsed,MaxRSS,ExitCode | head"

# THE units gate — read this before believing any fit. gate must be PASS (NOGATE* = did not run).
$R <cluster> "grep PREPCHECK $B/results.txt | tail -1"

# The 8 self-adjudicated fits (one line per seed, appended by each task).
$R <cluster> "grep -c SEEDRESULT $B/results.txt"
$R <cluster> "grep SEEDRESULT $B/results.txt | sort -t= -k4 -n | tr '\n' '|'"
$R <cluster> "grep -c 'gate=DEGENERATE' $B/results.txt"    # must be 0

# Recovery path if the shared results file is lost/clobbered: every verdict also went to
# its own task log.
$R <cluster> "grep -h SEEDRESULT $B/logs/*.out | wc -l"

# Frozen feature dictionary — Phase 3 must reuse THIS file; record the sha now.
$R <cluster> "cat $B/prep/prep_manifest.tsv | tr '\n' '|'"
```

**How to read the two gates.**

- `PREPCHECK ... gate=PASS` means the hexagon geometry is what the config expects
  (n_hex within [250k, 1.4M]; mol/hex within [400, 3000]). Each bound pair is judged on its
  own, so read the token, not just the word: `FAIL_HEXCOUNT`, `FAIL_MOLPERHEX`, or
  `FAIL_MOLPERHEX_UNKNOWN` (the config DID state mol-per-hex bounds but `mol_per_hex` came
  out NA — a stated gate that could not run) stops the job **before** fitting, which is the
  entire point: a wrong `--hex-grid-dist` produces a perfectly healthy-looking model at the
  wrong spatial scale. `NOGATE_HEXCOUNT`, `NOGATE_MOLPERHEX` and `NOGATE` (both pairs) mean
  the bounds are the sentinel defaults, so **that check did not run — not a failure, not a
  pass**; they are notes. Only set `ALLOW_PREP_GATE_FAIL=1` when the *expectation* is what is
  wrong, and write down why — it downgrades `FAIL_*` only and has no effect on `NOGATE*`.
- `SEEDRESULT ... gate=PASS` means the fit instantiated at least 144 of 192 topics. A
  `DEGENERATE` arm is reported **UNDER-DETERMINED, never "programs absent"** — flat,
  uninstantiated topic columns make best-match cosine saturate at exactly 1.0000 and the arm
  reads as a *perfect* score. In the original analysis the degenerate arms instantiated 5–10
  topics of 192.

---

## 5. Where outputs land

```
<scratch>/mosta/phase1_k192/
├── mosta_phase1.sbatch          # the pushed, rendered script
├── results.txt                  # PREPCHECK + 8x SEEDRESULT — the one-command tally
├── logs/mosta_k192_<jobid>_<task>.{out,err}
├── prep/                        # built ONCE, shared by every seed and every later arm
│   ├── tiles.tsv, tiles.index, tiles.features.tsv, tiles.coord_range.tsv
│   ├── hex_d36.txt, hex_d36.json, hex_d36.feature.stats.tsv, hex_d36.count_hist.tsv
│   ├── prep_manifest.tsv        # n_hex, mol/hex, FEATURE DICT SHA256, hex seed, job id
│   └── .pts2tiles.done, .tiles2hex.done
├── tmp/                         # punkst --temp-dir (safe to delete after prep)
└── fits/whole_s<1..8>/
    └── whole_s<N>.{model.tsv,results.tsv,pseudobulk.tsv}
```

`model.tsv` is `Feature` + factor columns `0…K-1` — the same shape as a CartoScope-deployed
model export, so analysis scripts written for a deployed model apply unchanged. `results.tsv` (from
`--transform`) holds the per-hexagon topic loadings that Phase 2/3 need for the concentration
criterion.

---

## 6. The plan's own caveats — carry these forward, do not quietly drop them

- **The thymus gate is a marker gate, not a tissue-mass gate.** It rests on **two markers
  totalling 1,352 counts** (`Khdc1a`, `Tcrg-C2`; `Tcrg-C2` is the more specific). Both put
  100% of their signal in the top 1% of 100 µm grid cells with half their mass in 25–32
  cells (≈ 0.25–0.32 mm²) — beautifully concentrated. But the *tissue's* mass and its
  per-factor share cannot be known until after a fit. **Budget for the thymus falling below
  the mass-share cliff even though its concentration is ideal.**
- **`Khdc1a` is not thymus-exclusive in the literature.** The reassurance is weaker than it
  looks: each marker is ~100× concentrated in its top grid cells, but **their spatial overlap
  was not measured** — two markers can each be sharply concentrated in *different* places.
  Concentration is not agreement; nothing here shows they mark the same tissue.
- **If no factor in the `whole` fit is thymus-anchored with F102-like concentration, that is
  a publishable negative about when the effect appears.** Report it; do not fish.
- **Licence.** CNGBdb "Public Data" — permissive in practice, less crisply documented than
  10x's CC BY 4.0. If a journal demands an explicit licence, the fallback is the 10x Xenium
  Whole Mouse Pup Preview (CC BY 4.0, thymus explicitly listed, but only 379 genes → K ≈
  48–96, and it does not break the platform axis).
- **The primary dataset is a public 10x dataset** (Xenium Prime FFPE Neonatal Mouse, exact
  9-digit transcript match). The methods section must cite it as such.

---

## 7. Decisions on this run — status

1. **The exclude-feature regex on a whole-transcriptome panel — RESOLVED 2026-08-10.** The
   config does **not** ship the primary run's regex byte-identically; it drops the `Gm\d+`
   alternative. What it ships, verbatim from `configs/mosta_E16.5_E1S3_phase1.json`
   `train_args`:

   ```
   --exclude-feature-regex ^(?:Blank|BLANK|NegCon|NegPrb|mt-|MT-).*$
   ```

   The decision and its full rationale are recorded in that config's `_train_note`
   (orchestrator decision, 2026-08-10): on the pup's curated 5,010-gene panel the whole regex
   removed **0** genes, so copying its literal text onto ~28k whole-transcriptome genes would
   have *created* a processing difference rather than preserving one — `Gm[0-9]+` matched 356
   of 1,596 genes (22.3 %) in a 3M-line sample of the actual file. Confirmed on the full file
   after prep: **`n_regex_hit=13`** (the mitochondrial genes only, §9), which is what the
   retained alternatives are supposed to catch.

   The one live residual: `--min-count-per-feature 100` removed **7,796** features
   (`n_below_mincount`), which is the filter that actually reshapes this panel — the regex
   question is closed; the count floor is item 4.
2. **Phase-1 seed count.** The plan prescribes **K = 192** for Phase 1 and **8 seeds per arm**
   for Phase 3; it does not state a Phase-1 seed count. This config runs 8 so the Phase-1
   `whole` fit is directly reusable as the Phase-3 reference arm. Confirm, or drop to 1 seed
   for a cheaper geometry check first.
3. **`--reproducible-init`.** Off, matching the primary campaign (which passed 12/12 clean
   splits without it). It removes *within-seed* non-determinism, not between-seed variation —
   and between-seed variation is the noise model the LOTO readout is scored against. Turning
   it on would break like-for-like with the pup. Flagging because the original analysis explicitly
   frames it as a 2×N design question.
4. **`--min-count-per-feature 100` semantics.** It applies **only with `--features`** and
   filters the features file — inverted from older notes of the original analysis. The config does
   pass `--features`, so it bites. Same decision surface as (1).
5. **Standby backup timing — DONE.** The copy is made and verified byte-exact (§9's `backup`
   row: `<backup>/mosta_phase1_k192/`, `fits` and `prep`
   matching scratch to the byte, `_backup_done.txt` present), so the ~30-day scratch purge no
   longer threatens the models or `prep_manifest.tsv`.

---

## 8. Reusing the harness for a third dataset

Copy the config, change the values, re-render. The keys that have **no defaults** — because
each is a silent-failure mode, not a preference — are `hex_dist`, `units_per_um`, `input_tsv`,
`out_dir`, `binary`, `k`, `array`, `threads`, `skip`, `columns`, `slurm`, `dataset_id`. The
renderer refuses to emit anything without them, and refuses `hex_dist` and `units_per_um` in
particular with errors that name the units trap — they are the two operands of the same
conversion, and a defaulted `units_per_um` would write a made-up `hex_um` into PREPCHECK
(`hex_dist_um` is a prep-manifest key) and the prep manifest. Unknown keys are refused too —
top-level and `expect` keys are validated, and `slurm` sub-keys now as well (a typo'd
`expect` key would silently leave that bound wide open); prefix a top-level key with `_` to
make it a comment, but note `expect` accepts **no** comment keys, `_`-prefixed or otherwise.

---

## 9. Phase-1 RESULT (run 2026-08-10)

**Status: COMPLETE, all gates PASS.** This is the reusable `whole` reference arm.

| | |
|---|---|
| jobs | prep `50277115` → fit array `50277117` (seeds 1–8) |
| prep | 2m15s (resumed; the 6h11m `pts2tiles` stage was preserved from the first attempt) |
| fits | 33–36 min each at 16 threads |
| outputs | `<scratch>/mosta/phase1_k192/{prep,fits}/` |
| backup | `<backup>/mosta_phase1_k192/` — **verified byte-exact**: `fits` 8,028,808,905 B and `prep` 2,538,155,405 B match scratch exactly. `tiles.tsv` excluded (11.3 GB, deterministically rebuildable from the public input); `_backup_done.txt` marker present |

> **Verify a backup by summing file bytes, not `du -sh`.** `du` differs across
> filesystems by directory-inode accounting (~4 KB/dir), and the tmux relay can
> silently truncate multi-line output — together they made a complete 10.5 GB copy
> read as "2.6 GB, incomplete". The check that settles it:
> `find <dir> -type f -printf '%s\n' | paste -sd+ | bc` on both sides.

### Geometry gate

```
PREPCHECK dataset=mosta_E16.5_E1S3 hex_dist=36 units_per_um=2.0 hex_um=18 n_hex=693499
          total_mol=750208952 mol_per_hex=1081.8 n_features=28633 n_regex_hit=13
          n_below_mincount=7796 expect_hex=[250000,1400000]
          expect_mol_per_hex=[400,3000] gate=PASS
```

- `hex_um=18` — matches the primary dataset's hexagon, which is the whole point of
  `--hex-grid-dist 36` on a 500 nm pitch. The 9 µm mistake would have shown ~4× the hexagons.
- `total_mol=750,208,952` reproduces the Phase-0 scan's count exactly.
- **`n_regex_hit=13`** — the exclude-regex decision is *confirmed on the full file*: only the
  ~13 mitochondrial genes matched. Had the pup recipe's `Gm\d+` alternative been carried
  over, this would have been in the thousands (356 of 1,596 in a 3M-line sample = 22.3%).

### Effective-K degeneracy gate — 8/8 PASS

| seed | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| effK (of 192, floor 144) | 175 | 169 | 167 | 162 | 153 | 169 | 168 | 161 |

No arm is under-determined, so a later cosine-based contrast cannot be confounded by the
flat-column saturation that made the original analysis's tissue-only arms uninterpretable.
(For scale: the primary dataset's own effective K was ≈153 of 192 after declaring the
ambient set — MOSTA sits in the same regime, at a comparable hexagon size.)

### ⚠ Do not over-read this

Phase 1 establishes only that the second dataset **fits cleanly at matched hexagon
geometry**. It is not the causal test. Phase 2 (MOSTA's own published annotation),
the concentration-criterion pre-declaration of a candidate factor, Phase-3
pre-registration, and the LOTO arms all remain undone — see §0.

### Reproduction caveat

`--reproducible-init` is deliberately OFF (between-seed variation is the noise model the
LOTO Δ is scored against). With it off, **re-running a seed will not reproduce its model** — which is why these fits
are backed up rather than treated as regenerable. Measured later (runbook `slurm_fit_sweeps.md` §2, 2026-10-09): the
cause is the flag, not threading. With `--reproducible-init` two 12-thread same-seed fits came out identical. Without
it a same-seed replay differed as much as a seed change.
