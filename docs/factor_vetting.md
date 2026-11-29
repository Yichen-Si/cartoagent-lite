# Factor vetting — agentic annotate-then-adversarially-verify (cartoagent-lite port)

Vets FICTURE factor aliases BEFORE any domain/hierarchy work consumes them:
per factor, a container-stability measure, a signal-vs-noise verdict, and a
best + second-best annotation with evidence — then an adversarial verifier
whose corrections are final. Ported 2026-08-14 from the original t18-f192
run (192 factors, 18 agents; spec extracted from the live workflow script and
its annotation report — import record: PROVENANCE.tsv).

## Why this precedes domain annotation

The A2 hierarchy interface displays factor tables per tissue node with the
CURRENT aliases. Those aliases are hypotheses ("many are auto-generated and
wrong" — prior run corrected 142/192, verified only 11 verbatim). Vetting them
first prevents label-driven misreads of every downstream surface.

## Pipeline (4 phases, verifier-final, one round, no auto-iteration)

1. **Anchor** (1 agent): validate the high-mass stable set; flag aliases
   contradicted by territory; emit the tissue-neighbourhood map annotators
   orient against. Anchors are frozen for the run.
2. **Annotate** (1 agent / 24 factors): verdict + best alias + second-best
   alias + confidence + evidence with specific numbers, per the trap lessons.
3. **Verify** (1 adversarial agent per batch): instructed to REFUTE; re-reads
   the raw evidence itself; named failure-mode checks; its corrected values
   are final; annotator-vs-verifier class disagreements escalate to human
   review, never silently resolved.
4. **Synthesize** (1 agent): human-readable report. Machine-readable verdicts
   come from the driver's `merge` (JSON → TSV), never parsed from markdown —
   the prior run's markdown-only output had to be re-parsed after the fact
   (`scripts/factor_prior_verdicts.py`).

A second automated round is deliberately absent: it would see round-1 labels
and rationalize them. Iterate only with human input.

## Verdict rubric (4 classes, unchanged shape)

| verdict | criterion |
|---|---|
| RELIABLE-PROGRAM | stable container (xk band) + coherent territory + coherent neighbourhood |
| REAL-BUT-UNSTABLE | unstable container BUT coherent territory and neighbourhood — real biology, rescue class |
| UNCERTAIN | not demonstrably noise, not resolvable from these columns (licensed answer) |
| NOISE | unstable container AND incoherent/attractor-only neighbourhood — BOTH failures required |

Mass and organ/class profile are never discriminators (both failed
empirically in the original analysis). Neighbour composition is the
primary discriminator; attractor company does not count as coherence.

## Container stability: xk (cross-K proxy) — NOT recovery

The original metric (`recovery` = median best-match cos_√P across 12
independent same-K refits) needs refits that do not exist here. The port
substitutes **xk**: best-match cos_√P of the factor against the catalog's own
other-K models (48/96/192), same √-then-L2 basis (the √ is load-bearing;
plain-P cosine was proven blind). `xk_min` = worst of the two matches.

**Validated before use** (`factor_xk.py --validate`, on the 192 prior-labeled
f192 factors, 186 non-empty): spearman(xk_min, true recovery) = **0.907**;
RP vs NOISE **AUC 1.000** (medians 0.891 / 0.065); RP vs RBU AUC 0.993;
RBU vs NOISE AUC 0.791 — the proxy separates stable from unstable containers
exactly as recovery did, and (exactly as recovery did NOT) leaves RBU-vs-NOISE
to neighbourhood coherence. Bands from that calibration: **≥0.60 XK-STABLE**
(116/121 prior RP; above the RBU max 0.585), **<0.30 XK-LOW** (all 33
non-empty NOISE + 11/18 RBU), else XK-MARGINAL (band counts are printed by
`factor_xk.py --validate` — quote those, not memory; an earlier revision of
this paragraph hand-typed 118 and 13 here). Empty-slot artifact carries
over: near-uniform factors match across K — read xk with `eff_genes`
(≈ panel size 5010 ⇒ empty slot; the prior run's fake-recovery-0.645 analog).

## Evidence bundle (`scripts/factor_evidence.py` → `data/factor_vetting/evidence_<model>.tsv`)

14 columns; deviations from the original bundle stated where they bite:

| col | original-run analog | port status |
|---|---|---|
| factor, alias, mass_frac | same | mass from model column sums |
| xk_f96, xk_f192, xk_min | recovery + label | **proxy, validated above** (the xk pair's order comes from the xk file's own header — index by name, never position; `bundle_rev` trails the row since the lift fix) |
| eff_genes, conc_top1 | same | exact |
| focus_enrich | gp_enrich | focus = the classes named in `arms.json:focus_classes` (REQUIRED — no built-in default; this dataset uses CARTILAGE,HYPERTROPHIC-CARTILAGE,BONE,ENDOCHONDRAL-FRONT) |
| lift_top20 | same | exact (model lift) — **the shipped bundles' column predates the background fix; see Known issues before trusting it** |
| model_territory_top20 | territory_top20 (measured counts) | **MODEL VIEW — the in-situ measured check is unavailable**; the lift-vs-territory contradiction test is within-model only. Every alias inherits this caveat; report must say so |
| neighbours, focus_neighbours | neighbours, gp_neighbours | exact mechanics (hotspot top-1% global / top-5% in focus, min 50; enrichment vs matching background); attractor baselines re-derived per model × region (`attractors_<model>.tsv`) |
| class_shares | top_organs (14 hand ROIs, 34% coverage) | 45-class data-driven partition, 68.6% of exported hex rows (69.8% of distinct hexagons — the export duplicates many hexes at few-µm offsets across the whole layer) — an upgrade |

Class shares are fractions of the factor's TOTAL hexagon mass; UNASSIGNED is
one of the buckets. To read a share as a fraction of *classified* mass, divide
by (1 − UNASSIGNED).

A factor's territory census is incomplete without the sub-floor sweep: the
UNASSIGNED bucket holds every domain the partition's size floor dropped, and
those can be exactly the structures the factor is anchored on — the pup's F55
read 3.5% kidney by class census while its densest structures were sub-floor
kidney domains (the nephrogenic rim, 92% pure). Before trusting a
`class_shares` reading, run `scripts/subfloor_sweep.py` on the same partition
— see "After the partition: the sub-floor sweep" in docs/domain_partition.md.

K=48 note: at coarse K neighbour enrichments run lower than at fine K
(reliable-factor top-neighbour median 4.6× at f48, range 1.0–19.6×, vs 9.4×
at f96; muscle F1's 1.0× is the arm minimum, not the typical case). The f192
"≤3× = no company" absolute rule does not transfer; coherence is judged on
the biological identity of the company at this model's observed scale, not
against a fixed fold.

## Matched universes and bases

Every cross-model number above rides on a choice of universe (which items
enter the comparison) and basis (what space they are compared in), and either
choice can carry a conclusion on its own. Three live instances in this
workflow: class shares are fractions of a factor's TOTAL hexagon mass, so
reading one as a share of *classified* mass without dividing by
(1 − UNASSIGNED) changes the number while looking like the same statistic;
the f192 "≤3× = no company" rule does not transfer to f48 because neighbour
enrichments compress at coarse K — a threshold calibrated in one universe
misreads in the other; and xk lives on √-then-L2 vectors because plain-P
cosine was proven blind — same factors, different basis, opposite
sensitivity.

Three rules follow. **Name the universe and basis next to every cross-model
comparison** — "same factors" is not enough when weighting, masking, or
scale differs between the two sides. **When a headline contrast could ride
on the universe choice, compute it on both universes and show both.** The
original analysis carries the scar behind the second rule: a cross-group
comparison, recomputed on the matched universe, reversed its conclusion —
and nothing in the mismatched version looked wrong from inside.

**Name a universe filter by its verified mechanism, never by its assumed
effect.** A filter inherited from a reused artifact arrives with the
producer's selection baked in, and the cheap description is usually wrong: a
second scar of the original analysis was a membership filter disclosed on day one as a
size cut when it was an enrichment test — it removed the *uniform* items,
not the dim ones, a different population with a different meaning. The
mislabel, not the reuse, is what misled readers, and it survived every
review that took the label at its word; it fell only when someone recomputed
what the filter actually kept. Corollary for this repo: when an evidence
column or a card set is restricted by an upstream table (an alias file, a
hotspot rule, a committed verdict list), the doc states what that
restriction *selects for*, verified against the data, not what it is assumed
to threshold.

## Second-best annotation

Added to the annotator schema (`second_best_alias`) per user requirement
2026-08-14 — the original run encoded alternatives as parenthetical UNRESOLVED
qualifiers inside one alias string. Rule: a genuinely competing identity, not
a softer rewording; empty when nothing credible competes.

## Run protocol

Every number of this protocol that gates (the xk bands 0.60 / 0.30, the 0.9 empty-slot share, the hotspot floors, the
0.005 anchor / class-share floors, the stratified quota, the arms and their prose) is a key of the pup profile
(`data/profiles/pup_xenium5k/factor_xk.json`, `factor_evidence.json`, `factor_vet_driver.json`, ...; `docs/profiles.md`).
These scripts need `--profile pup_xenium5k`; with no profile they refuse (`ProfileRequired`). MOSTA declares no vetting
arms, catalog or partition (pass them explicitly or the run refuses). `merge` needs no profile.

```
python3 scripts/factor_xk.py --model t18-f48 --profile pup_xenium5k
python3 scripts/factor_xk.py --model t18-f96 --profile pup_xenium5k   # the f96 arm needs its xk table too
python3 scripts/factor_xk.py --model t18-f192 --validate --profile pup_xenium5k
python3 scripts/factor_evidence.py --model t18-f48 --profile pup_xenium5k
python3 scripts/factor_evidence.py --model t18-f96 --profile pup_xenium5k
python3 scripts/factor_vet_driver.py prompts --arm f48 --profile pup_xenium5k        # prompts/ + results/expected_f48.json (the batch manifest merge validates against)
python3 scripts/factor_vet_driver.py prompts --arm f96 --profile pup_xenium5k
python3 scripts/factor_vet_driver.py prompts --arm f192val --profile pup_xenium5k    # stratified 48-factor validation arm
# ... agent fan-out reads the prompt files, writes local/factor_vetting/results/*.json ...
python3 scripts/factor_vet_driver.py merge --arm f48          # verifier-final TSVs
python3 scripts/factor_vet_driver.py merge --arm f96
python3 scripts/factor_vet_driver.py merge --arm f192val      # + agreement vs prior verdicts
```

`merge` refuses to run without the manifest `prompts` writes, and everything
under `local/` is gitignored — a transferred checkout must re-run `prompts`
(and re-stage or re-run the agent results) before `merge` is possible.

The **f192val arm** re-runs the ported prompts on a stratified 48-factor
sample of the prior run's factors using the prior run's OWN evidence bundle
(true recovery, measured territories) and scores verdict agreement against
`data/factor_vetting_reference/prior_verdicts_f192.tsv`. It validates the
ported prompt/rubric mechanics, isolated from the evidence degradations.

**Result (run 2026-08-14): 43/48 (89.6%) verdict agreement** — RP 22/22,
NOISE 12/12 exact; all 5 misses have UNCERTAIN on one side
(`data/factor_vetting/agreement_f192val.tsv`). Caveat: the arm's isolation
from the prior-verdict files is enforced by prompt instruction (`NO_PEEK`),
not mechanically — the held-out files sit in the same repo the agents run in,
so the number is an honest measurement only to the extent the instruction was
followed; nothing recorded whether it was.

Agent mechanics (unchanged from the original): agents read their rows from disk via
awk, never inline tables; one verifier per annotator batch, pipelined;
verifier values final; disagreements → human-review section; evidence tables
committed next to results.

## Decompose the misses — a residue is a claim

Any list of disagreements, misses, or exceptions this workflow reports gets a
per-item mechanism, with "open" as a licensed class — never a silent residue.
One shared mechanism covering every item is a complete decomposition; a
summary statistic over an undecomposed list is not, because it hides exactly
the items that would change the verdict. The f192val arm is the minimal
worked example: 43/48 verdicts agreed, and the 5 misses share one recorded
mechanism — each has UNCERTAIN on one side (`agreement_f192val.tsv`, read
per row) — so the residue is 0 of 5 open, and that closure, not the 89.6%,
is what shows the rubric transfers. State the residue explicitly ("N of M
remain open") so a reader can tell an exhausted decomposition from an
abandoned one, and give every item classified "open" the observation that
would close it.

## Local inputs (gitignored) and how to rebuild them

The scripts read their inputs from `local/` (`DP = local/domain_partition` in `a2_tree.py`,
`factor_evidence.py` and `factor_xk.py`), which git ignores. Stage it first, from the repo root:

```bash
( set -e   # a subshell: stops at the first failure without closing an interactive shell
mkdir -p local/domain_partition local/factor_vetting
cp data/domain_partition_ssot/*.tsv local/domain_partition/  # reviewed labels + class names
# the reviewed partition itself (5.5 MB) is a release asset. Download to a temporary directory and
# move it into place only after the pinned checksums pass, so a bad download never sits where scripts read
SUMS="$PWD/data/domain_partition_ssot/release_assets.sha256"
T=$(mktemp -d)
gh release download partition-t18-f48-s10-m200 -R seqscope/cartoagent-lite -D "$T"
(cd "$T" && shasum -a 256 -c "$SUMS")      # sha256sum -c on Linux
mv "$T"/partition_t18-f48_s10_m200* local/domain_partition/
B=$(python3 -c "from cartoagent_lite.catalogs import get_catalog; print(get_catalog('t18')['http_base'])")
for m in t18-f48 t18-f96 t18-f192; do
  for s in info model alias; do curl -fsS "$B/$m-$s.tsv" -o "local/domain_partition/$m-$s.tsv"; done
done )
```

`factor_xk.py` compares the `<model>-model.tsv` tables, so the f96 `prompts` step needs all three.
`factor_evidence.py`, `a2_tree.py` and `factor_probe.py` read the `<model>-alias.tsv` tables, which
fill the evidence bundles' alias column. The tables served on 2026-10-05 match the committed bundles
exactly (48/48, 96/96, 192/192). `cartoagent_lite/pmpoint.py` downloads the same table for itself, trying
`<model>-alias-ai.tsv` first (404 for t18) and then `<model>-alias.tsv`, into `$CARTOAGENT_LITE_CACHE`
(default `~/.cache/cartoagent_lite`) rather than the working directory.

The per-hex posterior tables (`local/domain_partition/hex_<model>.tsv`, 0.1–0.5 GB each) feed the
evidence rebuild (`scripts/factor_evidence.py`), the review-site maps and the probe compositions.
They never enter git. Re-export them with the producer that owns them, `cartoagent_lite/domains.py`
(pmpoint S3 range reads, no credentials):

```bash
( set -e   # stops at the first refused or failed export
export CARTOAGENT_LITE_PMPOINT=/path/to/pmpoint
for m in t18-f48 t18-f96 t18-f192; do
  # a scratch workdir: domains.py also refits the default partition, and in local/domain_partition
  # that refit would overwrite the reviewed partition_t18-f48_s10_m200.* staged above
  python3 cartoagent_lite/domains.py --catalog t18 --model "$m" --workdir local/hex_export --profile pup_xenium5k --no-render
  # the finished table and its sidecar by name; a glob would also catch an interrupted .tmp
  mv "local/hex_export/hex_$m.tsv" "local/hex_export/hex_$m.tsv.source" local/domain_partition/
done )
```

It creates the directory, exports to a temporary file, and writes the `.source` sidecar (line 1
catalog id, line 2 export zoom, both read from the registry) only after the export succeeds, so a
failed export can never leave an old table under a new stamp. It also refits the default partition
into its workdir, hence the scratch directory: the refit is written under the same filenames as the
reviewed partition, without its labels. It exports only when `local/hex_export/hex_<model>.tsv` is
absent, so after the `mv` a rerun exports again; a table left in the workdir is reused, refused if
its sidecar names another catalog or zoom. `factor_probe`'s cross-catalog guard trusts the sidecar.
When copying tables between machines, copy the sidecars with them (`hex_<model>.tsv*`); without them
the guard is inert.

Other local-only files: `local/appsync.json` (needed only for probe bookmark reads; see
`docs/appsync_findings.md`), `local/factor_vetting/review_bookmarks.tsv` (optional; without it the
cards fall back to the per-model base bookmarks in `arms.json`) and `local/factor_vetting/probes/`
(optional probe evidence). The f96 arm's `prompts` needs `local/factor_vetting/xk_t18-f96.tsv`
(`python3 scripts/factor_xk.py --model t18-f96`). `merge` needs `local/factor_vetting/results/`:
the batch manifest `expected_<arm>.json` that `prompts` writes, and the agents' `ann_<arm>_b<N>.json`
and `ver_<arm>_b<N>.json`. It also checks them against the committed evidence bundle, so a fresh
checkout that has staged the tables above can re-run `prompts` and the agent fan-out, but
cannot re-merge an old run without them.

The per-model atlases (`fig_atlas_<model>.png`, 4–8 MB each) are not tracked.
`scripts/factor_vet_figs.py --atlas <model>` regenerates one into `local/a2/figs/`, and the copies
that were tracked until this change stay recoverable from `a52b6c8`, where both exist:
`git show a52b6c8:data/factor_vetting/figs/fig_atlas_t18-f96.png > fig_atlas_t18-f96.png`
(t18-f48 likewise).

## Outputs

- `data/factor_vetting/verdicts_<arm>.tsv` — factor, verdict, best_alias,
  second_best_alias, confidence, upheld, class_disagreement, issue, evidence,
  current_alias (verifier-final; the inherited f192 arm adds an 11th column,
  `provenance`)
- `data/factor_vetting/proposed_alias_<arm>.tsv` — 2-column (index, alias)
  upload-shaped; feeds the standing alias lifecycle (proposed → accepted →
  uploaded) after HUMAN review. Never auto-upload.
- `data/factor_vetting/REPORT_<arm>.md` — synthesis narrative (committed).

## Ingesting inherited annotations (user paradigm statement 2026-08-15)

The workflow starts from three possible states per model: **no vetted work**
(f96 — agentic de-novo run), **partial** (f48 — auto-generated aliases vetted
by the agentic run), and **inherited manual vetting** (f192 — the original t18-f192
run). Inherited work is not held aside as frozen reference: it
is **ingested** into the same pipeline so every factor flows through the same
cards, checks, human review, and alias lifecycle.

**The per-dataset registry is `data/factor_vetting/arms.json`** — dataset
name, focus label + classes (read by both `factor_evidence.py` and the review
site, so display and computation cannot disagree), one entry per arm with its
model id and vetting state (`de-novo` | `inherited`), the figure captions,
and the `cartoscope` block (app URL, dataset uri, per-model `base_bookmarks`,
`domain_bookmarks`) that every card's CartoScope links render from.
The site generator is a generic workflow template: pointing this repo's
pipeline at a new spatial dataset means writing a new `arms.json` (and its
evidence inputs), not editing the generator.

`scripts/factor_ingest_prior.py` converts
`data/factor_vetting_reference/prior_verdicts_f192.tsv` +
`agreement_f192val.tsv` → `data/factor_vetting/verdicts_f192.tsv` in the
workflow schema plus a `provenance` column
(`inherited` / `inherited+audit-agree` / `inherited+audit-disagree`).
Ingestion rules: the inherited verdict and alias are carried unchanged
(nothing re-adjudicates at ingest); `confidence` is the literal string
"inherited" — inventing a level would fake precision; the evidence field is
an ingestion record, not a quoted agent sentence, and the review site labels
it accordingly. The 48-factor ported-workflow audit orders the queue:
disagreements (5, all on the UNCERTAIN boundary) enter tier 0, inherited
rows with no recovered alias (12) tier 1, unaudited inherited rows tier 2,
audit-agreed rows tier 3/4. The evidence bundle for f192 is rebuilt from the
staged hex/model tables exactly as for the de-novo arms, so the cards' three
checks show this repo's numbers next to the inherited verdict.

## Review loop (user spec 2026-08-14 — CartoScope-supportive, two modes)

Per factor, the review site card shows: global spatial distribution, global
feature composition (territory vs lift, lift-only flagged), the agentic
verdict + confidence + verifier issue, and a CartoScope panel. The loop:

- **Remote** (tailnet): cards link the per-model BASE bookmark from
  `arms.json` (`cartoscope.base_bookmarks`) with the instruction to
  double-click the factor in the Factor drawer to solo it — no per-factor
  bookmark prep is required. An optional upgrade: UI-save per-factor
  bookmarks (SGE background + solo factor) and map them in
  `local/factor_vetting/review_bookmarks.tsv` (full id → bookmark uuid);
  the generator prefers those when the file exists (PR #5's write gate
  untouched either way). To interrogate locally, draw ROI(s) and
  UI-save a bookmark named `CARTOAGENT_LITE_REVIEW_PROBE_<model>-<fid>[_note]`;
  `scripts/factor_probe.py --scan` (session-scoped polling and/or chat-ping)
  guest-reads it and computes per ROI: full local factor composition
  (mean posterior + argmax share over hexes inside) and the TARGET factor's
  conditional gene decomposition (validated cartoagent_lite.conditional path).
  Results land in `local/factor_vetting/probes/probe_results.tsv` (a
  re-probed bookmark replaces its previous rows) and render
  as a "Local probes" section on the card; failed probes land in
  `probes/failed.tsv` (with the error) and the scan exits non-zero so a
  partial scan is never silent.
- **Live** (at the machine): no bookmarks — the Playwright driver composes
  the transient solo-factor view and fiber-reads drawn ROIs straight into
  `factor_probe.py --geojson`.

Probes NEVER mutate agentic verdicts: they feed human review; a single-factor
re-adjudication agent runs only on explicit user request, with the probe
evidence attached and the trigger recorded.

Validated end-to-end 2026-08-14 (synthetic liver box, target t18-f48-015
Hepatocyte): 8,118 hexes, target rank #1 locally, conditional genes
Afp/Apoa1/Fgg/Fga/C3 — the loop's read side needs no login anywhere.

## Known issues / errata (2026-08-16 review round)

- **`lift_top20` background bug (fixed in code, shipped data predates it).**
  `factor_evidence.py` computed lift against the unweighted per-factor mean
  instead of the count-weighted dataset composition. Verified against
  pmpoint's own `TopGene_fc`: count-weighted matches the catalog's lists;
  the shipped version does not (f192 check, matched to each factor's
  `TopGene_fc` list length of 1–20 genes: 165/192 vs 32/192 set match). The
  `lift_top20` columns of ALL THREE committed bundles —
  `evidence_t18-f48.tsv`, `evidence_t18-f96.tsv`, AND `evidence_t18-f192.tsv`
  (its lift column reproduces 192/192 from the old background) — and any
  annotation reasoning that leaned on lift (the lessons rank territory first,
  so the blast radius is bounded but not zero) need a rebuild + re-review
  before further use. Rebuilt bundles carry a `bundle_rev` column; the review
  site banners the lift panel of any bundle without it, and the prompt
  emitter refuses such bundles outright. The f48/f96 REPORTs carry the same
  erratum note (f192 has no REPORT — the card banner is its caveat).
- **Band-count and baseline corrections** in this doc (116/121, 11/18;
  neighbour-compression baseline) were recomputed from the committed TSVs;
  earlier hand-typed values were wrong.
- **Coverage denominators**: "68%" counts exported hex rows; the export
  duplicates many hexagons at few-µm coordinate offsets (~17% of rows at a
  5 µm merge radius; distributed across the whole layer, not tile-seam
  bounded), so distinct-hexagon coverage is 69.8% (see
  docs/domain_partition.md for the measurement).
