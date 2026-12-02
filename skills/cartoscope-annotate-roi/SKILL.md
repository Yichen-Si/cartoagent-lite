---
name: cartoscope-annotate-roi
description: >
  Extract an ROI's factor composition and gene enrichment from a live CartoScope
  session, orchestrating the cartoagent-lite js/ modules over a Playwright-driven tab.
  Two modes: (A) Create — the user drew a polygon, create + name + analyze it;
  (B) Existing — analyze an ROI that already exists. Also covers batch mode
  (dozens of ROIs via one browser loop plus sub-agent Conditional extraction).
  Interpretation of the numbers against a factor dictionary belongs to the
  user's project, not this skill. Trigger phrases: "/cartoscope-annotate-roi",
  "annotate this ROI", "what factors are in this ROI", "analyze ROI", "extract
  factor composition", "conditional extraction", "batch annotate ROIs".
  Requires a CartoScope browser tab via Playwright MCP.
---

<!-- provenance: decomposed 2026-08-10 from earlier analysis code by the same author (not distributed).
     Multi-step browser flows -> js/cartoscope_flows.js; rename -> _cartoRoiIo;
     project-specific factor dictionaries / alias tables / growth-plate biology /
     classification thresholds NOT ported (DESIGN §3/§5). -->

# CartoScope Annotate ROI — factor & gene extraction

A batch change in the user's browser: rules in skill `cartoscope-roi-geojson` (Rules for the user's browser).

> **Paths.** `cartoagent_lite/`, `js/`, `scripts/`, `docs/`, `runbooks/` and `skills/` below are relative to the
> cartoagent-lite root: the folder that holds `cartoagent_lite/`, two folders above this skill's folder
> (`<this skill's folder>/../..`), for the installed plugin and for a checkout alike. Your coding agent says where
> this skill's folder is: Claude Code as the skill's base directory when it loads the skill, Codex as the path of
> this `SKILL.md` in its list of skills. Set `LITE` once to that root and run modules as
> `python3 "$LITE/cartoagent_lite/<module>.py"`:
>
> ```bash
> LITE=<that folder>
> test -f "$LITE/cartoagent_lite/roi_annotate.py" || echo "LITE is not the cartoagent-lite folder"
> ```

Thin orchestration over the cartoagent-lite JS modules. Library semantics (traversal
guards, selectors, retry logic, timings) live in `js/` — never inline them here.

## Headless first — do not open a browser you do not need

| Want | Use | Why |
|---|---|---|
| Per-ROI factor composition + top genes, for geometry you can export | `python3 "$LITE"/cartoagent_lite/roi_annotate.py --roi-geojson … --dataset … --factor-model … --output …` | Headless, no session, no timing. Emits `roi, total_transcripts, n_unique_genes, top_factor*, factor_composition, top_genes` |
| ROI geometry to feed it | `skills/cartoscope-roi-geojson`, Get ROIs out (download), or `cartoagent_lite/xr_boundaries.py` | One browser call, then everything else offline |
| **Compare > Conditional** per-factor gene attribution, for exportable geometry | `python3 "$LITE"/cartoagent_lite/conditional.py --roi-geojson … --dataset … --factor-model … --factor … --output …` | Headless parity reached (hard argmax over `{decode}_K1`; see `docs/conditional_parity.md`) — no session state, no SGE dance, no retry logic |
| Enrichment **FC / p-value** columns | this skill | No headless parity yet (DESIGN §2) |
| Freshly drawn, un-exported polygons | this skill | Interactive geometry is browser-bound |

So: export the geometry once, run `cartoagent_lite/roi_annotate.py` for composition and
`cartoagent_lite/conditional.py` for per-factor attribution, and come back here only for
the two columns they cannot give you — or when the polygons only exist in the
live session.

Both scripts read the molecules with punkst. They find it in this order: `--punkst PATH`, the variable
`CARTOAGENT_PUNKST`, an earlier download in the working folder (`--work`, default `work`), `PATH`; otherwise they
download the release build for this machine. Where no working punkst can be had (no build for this machine, a
failed download, or a punkst older than v0.1.5), they read the molecules with Python instead: slower, the same
counts, and one line of the log says so and why. They need numpy. The old option
`--pmpoint-bin` is accepted and ignored with a note.

## Session setup

1. Resolve the dataset from the catalogs registry (`data/catalogs.json`, or the
   user's project overlay via `--catalogs` / `CARTOAGENT_LITE_CATALOGS`): you need
   `catalog_id`, `zoom`, and the decode/factor-set name you annotate against
   (called `<factor-set>` below — it is also the ROI panel's layer name).
2. Inject the modules with Playwright `addScriptTag({path})`, in this order:
   `js/cartoscope_fiber.js` → `js/cartoscope_ui.js` → `js/cartoscope_roi_io.js`
   (only if renaming) → `js/cartoscope_flows.js`.
3. Declare the session's dataset (glue, one `browser_evaluate`):

   ```javascript
   () => { window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }; return 'set'; }
   ```

4. Check readiness and apply the two safe fixes in one call:

   ```javascript
   () => window._cartoFlows
     .prepareSession({ layerName: '<factor-set>' })
     .then(r => JSON.stringify(r))
   ```

   Read `notes[]`. Two things it deliberately cannot do: confirm the factor
   layer's eye toggle is ON (look at the map, then `_cartoUi.toggleLayerEye`),
   and preload the reference ROI (that is Phase 5). If the dataset is not loaded
   at all, open the Bookmark file or link (skill `cartoscope-bookmark`) — but see the
   anti-loop rule under Batch mode before you reach for it.

Re-inject after any page reload; script tags and window state do not survive it.

**Playwright-MCP harness quirks** (3 KB evaluate limit, 400 K result spill, the
temp-file parse recipe) are documented ONCE in
`skills/cartoscope-roi-geojson/reference/lite.md`. Read that section; do not restate it.

## Interaction rules

- **Never** `browser_click` / coordinate clicks on CartoScope UI: MUI overlays
  intercept pointer events and Playwright's actionability check times out (180 s+).
  Everything goes through `browser_evaluate` glue over the flows.
- **Never** screenshot to read a table. `apiRef` returns every row, numerically,
  already sorted — DOM scraping sees ~50 virtualized rows as strings.
- At most **one** orientation screenshot per session.
- Budget: ~8-10 tool calls for Mode B, ~10-12 for Mode A.

## Mode A — create the drawn polygon, then analyze

The polygon is already drawn on the map. One call creates, names, verifies and
loads it (it also restores the drawer if it had to open it):

```javascript
() => window._cartoFlows
  .createRoiFromPolygon({ name: '<ROI-NAME>' })
  .then(r => JSON.stringify(r))
```

`verified:false` means the title is not in the fiber shape array — fix with the
rename flow below rather than re-creating. A rejected promise means the name
never stuck and **Create was not clicked** (nothing was misnamed).

Naming is the user's project convention (prefix + zero-padded sequence, read
off its own ROI name map). Enumerate what already exists with:

```javascript
() => window._cartoFlows.listRoiTitles({}).then(r => JSON.stringify(r))
```

## Mode B — analyze an existing ROI

Selecting the ROI is mandatory and separate from opening the panel: the
"show marker genes" button switches view without changing the combobox
selection, so skipping it extracts the WRONG ROI's data.

```javascript
() => window._cartoFlows.selectRoi('<ROI>', {}).then(r => JSON.stringify(r))
```

## Gene View + Factor View + centroid (both modes, one call)

```javascript
() => window._cartoFlows
  .extractRoiViews({ layerName: '<factor-set>', roiTitle: '<ROI>' })
  .then(r => JSON.stringify(r))
```

Returns `{geneView, factorView, centroid, roiTitle}` — all rows, numeric,
`geneView` sorted by `roiCount` desc, `factorView` additionally filtered to
`roiCount > 0`, `centroid` = `{x, y, n_vertices}` in the registry's coordinate
frame (µm), or `null` when the title is not in the shape array.

Zero-count factors are noise (high FC with 0 counts is a statistical artifact) —
already dropped. Keep every remaining factor, including 1-2% minority ones: the
diagnostic contrast usually lives there, not in the dominant factor.

## Cross-reference — the user's project, not this skill

Joining factor IDs to aliases, marker-gene rankings, curated dictionaries or
prior alias proposals is **project data**. This skill deliberately ships no
factor dictionary. In the user's project, do that step against its own
reference tables (factor-info TSV, alias TSV, provisional-alias log) with its own
script, and feed the join the `factorView` rows from above. Fetch published
aliases from S3 (`cartoagent_lite/roi_annotate.py` does this) rather than freezing a dict.

## Compare > Conditional — per-factor transcript attribution

The most informative extraction, and the most fragile — **prefer
`cartoagent_lite/conditional.py`** whenever the ROI geometry can be exported (same
numbers, none of the state below). Use the browser path for geometry that only
exists in the live session, or to spot-check the headless output.

Three rules, all enforced by the library — read the errors, do not work around
them:

1. **SGE first.** CartoScope computes an ROI's SGE only when that ROI is viewed
   in the single-ROI tab. Enter Compare without it and the Conditional grid is
   empty **for the rest of the session** (page reload to recover).
2. **The factor basis defaults to the wrong factor set** and is re-forced on
   every entry.
3. **ROI1 must differ from ROI2** — same ROI in both slots collapses Compare
   (the factor dropdown vanishes).

```javascript
() => window._cartoFlows
  .preloadRoiSge(['<reference>', '<target>'], {})
  .then(r => JSON.stringify(r))
```

The reference ROI only needs loading once per session; each new target needs it.
Then enter Conditional (idempotent — safe to re-run):

```javascript
() => window._cartoFlows
  .enterConditional({ roi1: '<target>', roi2: '<reference>', factorSet: '<factor-set>' })
  .then(r => JSON.stringify(r))
```

Then extract **every** non-zero factor id from `factorView` in one call:

```javascript
() => window._cartoFlows
  .extractConditionalByFactor([<ids>], { roi1: '<target>', roi2: '<reference>' })
  .then(r => JSON.stringify(r))
```

Returns `{byFactor, retry}`; ~2 s per factor (12 factors ≈ 25 s). Empty factors
trigger one automatic ROI1-toggle retry; `retry.stillEmpty` after that means the
session is degraded — reload the bookmark and redo the preload. If only one ROI
exists in the session, skip this phase and say so in the report; the composition
above still stands.

## Rename

Renames live in the write module, not here — and are session-only, so afterwards
**download a Bookmark file** (skill `cartoscope-bookmark`; it keeps renames); an online
bookmark only when the user asks for a link, approved on its own, always Unlisted. `renameRois` drives the Manage
panel, so it takes **no `catalogId`** and requires the Manage tab to be open already
(it will not open it):

```javascript
() => _cartoFlows.ensureRoiPanel({ tab: 'Manage' })
  .then(() => window._cartoRoiIo.renameRois([{ from: '<old>', to: '<new>' }]))
  .then(r => JSON.stringify(r))
```

## Report shape

Factors first, genes last. Per ROI: total transcripts, factor count, centroid;
then the full non-zero factor table (rank, id, count, %, FC); then per-factor
interpretation; then identity synthesis from the factor COMBINATION (which
factors are present *and* which diagnostic ones are absent); then any alias
disagreements; then gene-level notes only if the factors did not explain them.

The biological interpretation layer — what each factor means, which combinations
imply which cell type, alias skepticism — is the user's project knowledge
base. This skill produces the numbers and the skeleton.

## Batch mode — many ROIs

**Do not reload the bookmark because enumeration came back empty.** That was the
standing failure loop of the original analysis (empty → "not initialized" → reload → still
empty). `listRoiTitles` already falls back fiber → combobox internally and only
fails after both; reload only if the dataset itself is not loaded.

1. Enumerate (above), diff against the project's ROI name map, take the new ones.
2. Extract composition for 30-50 per call (~2-3 s/ROI; per-ROI failures are
   recorded, not thrown):

   ```javascript
   () => window._cartoFlows
     .batchFactorViews([<titles>], { layerName: '<factor-set>' })
     .then(r => JSON.stringify(r))
   ```

3. **Persist each batch immediately** to a project file (e.g. one TSV of
   `roi, factor_id, count, fold_enrichment`). Re-extraction costs the same wall
   clock again, and this file is the input to step 5. A batch run also leaves
   every visited ROI SGE-loaded — Conditional can start straight away.
4. Classify / name the ROIs with the project's own rules (thresholds and prefixes
   are project data — not ported).
5. Conditional for all of them via **sequential sub-agents**:
   - All sub-agents share ONE Playwright page. Parallel agents corrupt each
     other's data (one switches ROI1 while another extracts). Never
     `run_in_background`. The win is context, not speed: each agent's ~50 KB of
     JSON dies with it and returns a ~100-byte summary.
   - 15-20 ROIs per agent (>100 ROIs: 20). An ROI with 10 factors ≈ 20 s, so a
     batch of 15 ≈ 5 min plus ~30 s agent overhead.
   - Give each agent: the injected-module setup, ROI2 (fixed reference),
     `<factor-set>`, its ROI list with factor ids, the exact output columns and
     append path, and the two hard rules — never set ROI1 = ROI2, and never
     "correct" an odd-looking ROI title (unusual prefixes are real names).
   - After all batches: cross-check that every expected ROI appears, no
     duplicates, header present.

## Gotchas

| Symptom | Cause | Fix |
|---|---|---|
| Factor View empty / "Please select a factor layer" | the ROI panel's own layer picker defaults to empty and resets on rapid ROI switches | pass `layerName` — the flows re-assert it every call |
| Extraction silently returns nothing | an unscoped tab click landed in the sidebar/Factor panel | flows scope tab clicks structurally from the ROI combobox; if it still throws on ambiguity, pass `opts.root` |
| Conditional grid empty for every factor | SGE was never computed for one of the ROIs | `preloadRoiSge` first; if already degraded, reload the bookmark |
| Conditional dropdown disappeared | ROI1 was set equal to ROI2 | re-select a distinct ROI1 from the Conditional tab |
| Wrong ROI's data | the combobox selection was never changed | always `selectRoi` before extracting |
| `selectRoi` rejects with "a longer title starting with the same characters" | prefix collision (e.g. `ROI7` vs `ROI70`) | pass the full exact title |
| Renames vanish after restore | titles are session state | re-apply, then download a Bookmark file (skill `cartoscope-bookmark`), which keeps them |
| `browser_evaluate` "not well-serializable" | payload > ~3 KB inline | stage via `addScriptTag` (roi-geojson skill, quirk #1) |

## Limitations

- With Conditional now reconstructible headlessly, the FC/p-value columns and
  live un-exported geometry are the only remaining reasons to open a browser
  here; if those columns ever get a headless equivalent this skill shrinks to
  create/select/rename orchestration.
- All flows are `@status: consolidated-unvalidated` — the first live run should
  flip the matching rows in `docs/COMPAT.md` §3.
