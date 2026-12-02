<!-- provenance: authored 2026-08-10 (transform: author) for cartoagent-lite Phase 2.
     Ground truth: the original capture files (not distributed):
     data/archive_cartoscope_extraction/conditional_tsv/batch_conditional_*.tsv (browser
     Compare>Conditional grids read out of MUI apiRef)
     + data/roi_geometries_combined_all.geojson (ROI polygons), under the capture folder. Study code:
     scripts/parity_conditional.py; library under test: cartoagent_lite/conditional.py. -->

# Conditional parity — headless reconstruction vs the browser grid

**Verdict: DESIGN §9 Phase-2 gate ("K1/P1 parity on the fixture set") is MET for the
Conditional reconstruction.** The browser's `roi1Count` is reproduced by a **hard
argmax attribution over `{decode_id}_K1`** — count the transcripts inside the ROI whose
top-1 factor is the selected factor, grouped by gene. The **posterior-weighted
(`_P1`) variant is refuted.**

## 1. The two candidate rules

CartoScope's Compare > Conditional grid shows, for a chosen factor basis and factor id,
one row per gene with `roi1Count` / `roi2Count` (plus fold-enrichment and p-value
columns this study does not touch). A `pmpoint export` carries, per transcript,
`{decode_id}_K1` (top-1 factor) and `{decode_id}_P1` (its posterior), so two rules were
scored against the same browser numbers:

| Rule | Definition | Result |
|---|---|---|
| **argmax** (`count`) | `#{transcripts in ROI : K1 == factor, gene == g}` | **2086 / 2090 browser-reported gene rows exact (99.809 %)** |
| posterior (`posterior_sum`) | `Σ P1` over those same transcripts | 441 / 2090 rows equal (21.100 %), max abs diff **4.000** — refuted |

The posterior rule agrees only where `P1 ≈ 1.0` (confident single-transcript rows), which
is why its hit rate is non-zero; it never reproduces a multi-transcript gene row.
`cartoagent_lite.conditional` emits both columns, so this comparison is re-runnable from one
export.

## 2. Cases

Deterministic selection (`select_rois`): the first 6 ROIs of each browser TSV that have
geometry in the combined ROI GeoJSON, then **every** (ROI, factor) group those ROIs
carry — no cherry-picking of groups.

- 24 ROIs, 4 browser extraction batches, **151 (ROI, factor) groups**, 66 distinct
  factors, 2090 browser-reported gene rows, 4540 browser-counted transcripts.
- Group size spans the required range on its own: `browser_sum` **min 1, median 7,
  max 389**.
- pmpoint export for the whole study: **12 325 transcripts, 264 KB gz, ~3 s** (24 small
  per-ROI bboxes, not one enclosing bbox — see `roi_filter_geojson`).

### Per-case table (representative; full table in `local/parity/parity_results.tsv`)

| Case | ROI | Factor | Browser genes | Recon genes | Browser sum | Recon sum | Max abs diff | Rel diff | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| high count | ROI1104 | 44 | 216 | 216 | 389 | 389 | 0 | 0.0000 | exact |
| high count | ROI1106 | 44 | 193 | 193 | 345 | 345 | 0 | 0.0000 | exact |
| high count | ROI1104 | 113 | 145 | 145 | 244 | 244 | 0 | 0.0000 | exact |
| low count | ROI1105 | 70 | 1 | 1 | 1 | 1 | 0 | 0.0000 | exact |
| low count | ROI1106 | 176 | 1 | 1 | 1 | 1 | 0 | 0.0000 | exact |
| low count | ROI637 | 84 | 1 | 1 | 1 | 1 | 0 | 0.0000 | exact |
| browser top-N cap | ROI1101 | 44 | 20 | 82 | 52 | 52 | 0 | 0.0000 | exact_truncated |
| browser top-N cap | ROI497 | 113 | 15 | 128 | 73 | 73 | 0 | 0.0000 | exact_truncated |
| browser top-N cap | ROI498 | 113 | 15 | 297 | 241 | 241 | 0 | 0.0000 | exact_truncated |
| boundary flip | ROI1103 | 44 | 159 | 159 | 293 | 292 | 1 | 0.0034 | mismatch |
| boundary flip | ROI705 | 4 | 15 | 55 | 36 | 34 | 1 | 0.0556 | mismatch |
| boundary flip | ROI707 | 96 | 10 | 10 | 13 | 12 | 1 | 0.0769 | mismatch |
| factor absent | 19 ROIs | every factor the browser did not list | — | — | 0 | 0 | 0 | 0 | exact (3514 agreements) |

(`Browser genes` / `Recon genes` = number of gene rows; `Browser sum` / `Recon sum` =
transcripts, summed over the genes the browser reported. Columns are verbatim from
`local/parity/parity_results.tsv`.)

Aggregate: **110 exact · 38 exact_truncated · 3 mismatch** (151 groups); 148/151 groups
have `rel_diff_sum == 0`.

### Empty case (factor absent)

For **19 of the 24 ROIs** the set of factors the browser produced a grid for is
**exactly** the set of factors the reconstruction attributes ≥1 transcript to — i.e.
every one of the remaining factors is empty in both. That is **3514 factor-level empty
results in agreement** (192 factors × 19 ROIs, minus the non-empty ones). The other 5
ROIs (ROI498–ROI502) are not counter-examples: that extraction batch queried only part
of each ROI's factor list, so its silence on a factor is not an observation.

The converse also holds: **no browser-listed factor came back empty** — the smallest
reconstruction total among browser-listed factors is ≥1 in all 24 ROIs (column
`min_recon_total_among_browser_listed` in `local/parity/parity_empty_case.tsv`).

Requesting an empty factor explicitly through the library returns an **explicit empty
result, not a missing key** (`counts[roi][fid] == {}`), verified in the study
(`empty-case probes`) and offline in `tests/test_conditional.py`.

## 3. Tolerance, and what the 4 disagreements are

**Stated tolerance: exact integer equality, with the documented exception of transcripts
lying within 0.01 coordinate units of the ROI boundary.**

All 4 disagreeing gene rows (out of 2090) are single-transcript flips, and every one is
a transcript sitting essentially *on* the polygon edge. `scripts/parity_conditional.py`
measures the distance from the ROI ring to the transcript that flipped:

| ROI | Factor | Gene | Browser | Recon | Distance of the flipped transcript from the ROI boundary |
|---|---|---|---|---|---|
| ROI1103 | 44 | Gab1 | 1 | 0 | 0.000994 |
| ROI705 | 4 | Col1a2 | 7 | 6 | 0.001280 |
| ROI705 | 4 | Col6a2 | 2 | 1 | 0.005390 |
| ROI707 | 96 | Thbs4 | 2 | 1 | 0.006313 |

Max 0.0063 units against bbox diagonals of 13.7 / 15.1 / 16.6 units for those three ROIs
— **0.038–0.046 % of the ROI's own size**. The flips are a point-in-polygon *boundary
convention* difference (CartoScope's in-browser test vs the ray casting in
`cartoagent_lite.roi_annotate.point_in_polygon`), not a different attribution rule: the direction is
not systematic (3 transcripts the browser includes and we exclude; the same ROI1103 group
also has a recon-only `Raf1` 0.004364 *inside* the ring that the browser did not count),
and every disagreement is ±1 transcript.

No mechanism was found that would make this scale: 148/151 groups agree to the
transcript, including the two largest groups in the study (389 and 345 transcripts over
216 and 193 genes).

## 4. Batch-TSV format surprises (they change how a comparison must be scored)

1. **Two header variants.** `roi · factor_id · gene · roi1Count` in three batches;
   `roi · factor · gene · count` in `batch_conditional_ROI637-699.tsv`. The original
   skill's own note ("subagents may choose different column names") is real —
   `load_browser_tsv` accepts both.
2. **A top-N cap that is per group, not per file.** `SKILL.md` Phase 5 Step 2 extracts
   with `.slice(0, 15)`; other batches did not slice, and *within* one file
   (`batch_conditional_ROI7xx.tsv`, max group 171) some groups still stop at exactly 15.
   `batch_conditional_ROI1101-1313.tsv` additionally contains a **20**-row group.
   Scoring therefore compares over the genes the browser *reported* and reports
   recon-only genes separately. Independent check: in **38/38** truncated groups the
   browser's rows are a valid top-N of the reconstruction (no dropped gene outranks a
   kept one) — so the truncation is a slice, not a half-populated grid. (The script now
   scores this over all groups with recon-only genes, including the 2 boundary-flip
   mismatches; the recorded run predates that widening.)
3. **`roi1Count == 0` rows exist** (79 of them, in `batch_conditional_ROI7xx.tsv`): the
   grid is the union of genes over ROI1 **and** ROI2, so genes present only in the
   reference ROI appear with a zero ROI1 count. They are all in ROI791–ROI799, which
   have **no geometry** in the combined GeoJSON, so this case could not be scored —
   the reconstruction naturally produces no row for them (`min_count=0` emits the
   empty group explicitly).
4. **ROI-name drift.** `batch_conditional_ROI7xx.tsv` contains a typo ROI (`FOI761`) and
   38 ROIs absent from `data/roi_geometries_combined_all.geojson`; the ROI name map of
   the original analysis renames them (ROI791→PD082 …) but the renamed
   ROIs are not in the combined export either. Selection skips any ROI without geometry.
5. **The browser's factor list per ROI is not the full factor set** — the batch
   extraction queried each ROI's top factors from Factor View, and one batch
   (ROI497–ROI599) queried fewer than the ROI actually contains. Absence of a factor in
   a browser TSV is not, by itself, evidence of an empty grid; §2 says which ROIs it can
   be treated as such for.

## 5. Reproduce

```bash
cd cartoagent-lite    # your checkout

# offline behaviour fixtures (no outside program, no network)
python3 tests/test_conditional.py

# the parity study (reads the molecules from public S3; the 2026-08-10 run used pmpoint: ~3 s, ~264 KB export)
python3 scripts/parity_conditional.py \
    --capture-dir <capture-dir> \
    --dataset t18 --factor-model t18-f192
#   -> local/parity/{parity_results,parity_mismatches,parity_empty_case}.tsv
#   add --refresh to read the molecules again instead of reusing the kept table

# one ROI pair through the shipped CLI (44/113 present, 191 empty)
python3 cartoagent_lite/conditional.py \
    --roi-geojson local/parity/parity_rois.geojson --roi ROI1103 ROI1104 \
    --dataset t18 --factor-model t18-f192 --factor 44 113 191 \
    --min-count 0 --output local/parity/cli_demo.tsv
#   -> ROI1103 F44 = 293, F113 = 74; ROI1104 F44 = 389, F113 = 244; F191 = empty rows
```

The capture files are not in this repository, so the study cannot be re-run from a fresh clone; the results in sections 1-4 are the record.
`<capture-dir>` may also be set with `CARTOAGENT_LITE_CAPTURE_DIR`.

Pinned inputs: the original capture files (not distributed), captured 2026-08; catalog `t18`
(`data/catalogs.json`), factor model `t18-f192` → decode layer `t18-f192-p18-a6`, zoom 18.
Outputs land in `local/` (gitignored). Numbers above are from the 2026-08-10 run;
`local/parity/summary.txt` holds that run's console output.

## 6. What this does and does not retire

- **Retires**: driving the browser for per-factor gene attribution. The
  `annotate-roi` Phase-5 pipeline (pre-load both ROIs → Compare → Conditional → per-factor
  dropdown → apiRef read → empty-grid retry, ~2 s per factor, plus the "grid never
  populates, reload the page" failure mode) is replaced by one read of the molecules plus local
  counting, for every factor at once. DESIGN §2's table row for Compare>Conditional can
  move from "grid extraction is the interim" to headless.
- **Does not retire**: the Conditional grid's `foldEnrichment` / `pValue` columns and the
  ROI-enrichment FC/p columns — those are still browser-only (DESIGN §2), and this study
  says nothing about them.
- **Not covered**: `roi2Count` (the reference-ROI column) was never captured in the batch
  TSVs, so it has no ground truth here. It is the same computation on the second ROI —
  reconstructing it needs no new rule, only a second ROI in the same call.

## 7. Since 2026-11-30 the molecules are read with punkst

Sections 1 to 6 are the record of the 2026-08-10 study, whose molecule table came from `pmpoint export`.
`conditional.py` and `roi_annotate.py` no longer call pmpoint. They read the molecules with punkst (v0.1.5 or
newer; from 2026-11-30 to 2026-12-02 a Python reader stood in for an older punkst on the `t18`, `t12` and `merged`
Datasets of `data/catalogs.json`, and the numbers below were made with it; since 2026-12-02 a Python reader is
used only where no working punkst can be had, and it keeps the molecules punkst keeps).

The counting rule did not change. The coordinates did, a little: pmpoint wrote every y 0.0093 µm too far south, and
today's tables hold the true y with three decimals. A molecule that close to an ROI outline can change side.

Measured on 2026-11-30 with `scripts/compare_roi_annotation.py`, pmpoint's table against today's, five ROIs per
Dataset (inside one tile, over a tile corner, with one side on a tile edge, the size of one cell, and 320 µm wide):

| Dataset, model | Read with | Molecules in the five ROIs (pmpoint / today) | Molecules inside in one table only | Their largest distance from the outline | Largest difference of one conditional count | Largest change of a factor's share |
|---|---|---|---|---|---|---|
| public mouse pup `t18`, `t18-f48` | Python | 208,534 / 208,536 | 40 | 0.0096 µm | 1 | 0.03 % |
| public mouse pup `t18`, `t18-f96` | Python | 208,534 / 208,536 | 40 | 0.0096 µm | 1 | 0.03 % |
| public IgAN kidney, `t12-f48` | punkst | 58,236 / 58,239 | 7 | 0.0095 µm | 1 | 0.03 % |

Every molecule that is inside an ROI in one table only lies within 0.01 µm of its outline; no other count differs,
and the top factor of every ROI is the same. The largest difference of a gene count is 2 (IgAN, the widest ROI).

Not measured: the browser parity of sections 1 to 4 with today's tables (the capture files are not distributed).
The four disagreements of section 3 are molecules 0.001 to 0.006 µm from an outline, which is less than pmpoint's
y offset, so the true y may remove them or move them; that is a guess until the study is run again.
