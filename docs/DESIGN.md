# cartoagent-lite — Design

Design rules for cartoagent-lite: general carto-family and factor-analysis operations,
adapted from earlier analysis code by the same author (not distributed).
Written 2026-08-10 as the spec for Phase 1 and the map for later phases; a second-opinion
review ran on it before any code landed.

## 1. Purpose and the two planes

**Ops plane** — mechanics of the tool family, dataset-agnostic:

- cartloader / punkst: build a CartoScope deployment from FICTURE output (Docker or CLI)
- CartoStore/S3: read published artifacts headlessly (aliases, factor summaries, pseudobulk,
  bulk DE, pmtiles)
- punkst and Python tile reads (pmpoint until 2026-11-30): per-ROI factor & gene composition, cell-boundary extraction — the headless
  equivalent of CartoScope's Factor View
- CartoScope browser: ROI GeoJSON round-trip, bulk upload/delete/rename, alias round-trip,
  burst-draw with affine correction, MUI-grid data extraction

**Factor-analysis plane** — the agentic curation workflow that consumes the ops plane:

- Stage 0–7 dynamic factor annotation (per-factor curation table an agent can act on)
- Self-adjudicating SLURM fit sweeps (`SEEDRESULT … verdict=` pattern)
- Causal validation harnesses: leave-one-tissue-out (LOTO) with matched-null contrast
- Collaborator export packages with coordinate-frame manifests

The planes ship together because the curation workflow is the flagship consumer of the ops
library, and its method rules (score controls alongside candidates; ratios need absolute
floors; measure-don't-predict) apply to both.

## 2. Architectural rule and preference orders

The browser boundary rule (README) exists because the original analysis converged on it
empirically: every computation the browser UI performs has either a headless equivalent
(Factor View ≡ the molecules of the pmtiles, counted per ROI) or is reconstructible from pmtiles columns
(per-transcript `{decode}_K1/_P1` already carry factor attribution — Compare>Conditional is
reconstructible headlessly, an un-taken shortcut the extraction should take).

Reads, computation, persistence, and interactive geometry are different operation classes —
one linear ladder cannot rank them (review finding, 2026-08-10). Per-class preference
orders, stop at the first that works:

- **Artifact reads**: existing local artifact/cache → published S3/CartoStore object
  (https) → supported query API (only once mapped AND approved, §6) → browser extraction.
- **Computation**: local library → punkst, or Python, over the pmtiles → browser only where no headless parity
  exists yet (today: FC/p-value columns of the enrichment grids).
- **Persistence (writes)**: supported/documented API (none today; AppSync is a *candidate*,
  not a rung, until `docs/appsync_graphql.md` §Promotion gate passes) → production bulk UI
  (Manage panel, shipped 2026-08-10) → DOM/file-input automation → React-internals dispatch
  (RETIRED 2026-08-11, see §4 — not a rung).
- **Interactive geometry**: freehand drawing is inherently browser; **generated/computed
  polygons are created headlessly and uploaded** — never synthesized by simulating draws.
  Everything drawn is exported to a durable format in the same session.

Approved browser boundaries (explicit, else the rule reads narrower than the design):
polygon out / polygon-ROI-alias in, **bookmark save/restore**, **live-session state reads**
(fiber/apiRef: un-bookmarked geometry, MUI grids), and freehand drawing.

Current operations and their elimination paths:

| Operation | Class | Path |
|---|---|---|
| Alias / factor-summary / pseudobulk / bulk-DE read | read | published S3 object — done, headless |
| Per-ROI factor & gene composition | compute | `cartoagent_lite/roi_annotate.py` (molecules read with punkst; pmpoint until 2026-11-30) — done, headless |
| XR cell boundaries | compute | `cartoagent_lite/pmtiles_read.py` (Python; pmpoint export-polygon until 2026-11-30, same table) — done, headless |
| Compare>Conditional | compute | **K1/P1 reconstruction — validated headless 2026-08-10 with pmpoint's table; the molecules are read with punkst since 2026-11-30** (`cartoagent_lite/conditional.py`; 99.809 % of browser-reported gene rows exact, `docs/conditional_parity.md`). The browser is no longer required |
| ROI enrichment FC/p columns | compute | browser grids (apiRef) — no headless parity yet |
| ROI geometry read (live, un-bookmarked) | read | fiber DFS — stays browser by nature |
| ROI export/download (bookmarked) | read | fiber DFS today → sandbox Export (untested format) |
| ROI upload / delete / rename | write | the sandbox bulk UI **has shipped**: delete/rename drive its Manage panel (COMPAT §3); upload is still file-input, one ROI per call → AppSync if gated in |
| Alias upload | write | file-input today → AppSync if gated in |
| Bookmark create/restore | write | browser today → AppSync if gated in |
| Freehand / burst draw | interactive | stays browser; affine correction is headless post-processing |

## 3. Layout

```
cartoagent-lite/
├── README.md
├── LICENSE
├── docs/
│   ├── DESIGN.md                  # this file
│   ├── appsync_graphql.md         # §6 — capture protocol + rules + promotion gate
│   ├── appsync_findings.md        # §6 — live-captured GraphQL shapes (read replayed)
│   ├── conditional_parity.md      # §2 — Compare>Conditional headless parity study
│   ├── mosta_launch.md            # §9 — second-dataset (MOSTA) launch record
│   └── sandbox_upload.md          # §7 — sandbox bulk path
├── cartoagent_lite/                      # Python package, core stdlib-only (numpy/scipy optional), no install required
│   ├── __init__.py
│   ├── catalogs.py                # loads data/catalogs.json; the ONLY dataset registry
│   ├── roi_annotate.py            # per-ROI factor and gene counts (molecules read with punkst)
│   ├── conditional.py             # headless Compare>Conditional (K1 argmax reconstruction)
│   ├── appsync.py                 # bookmark id → ROI GeoJSON, guest SigV4 read (NOT promoted)
│   ├── roi_convert.py             # polygon TSV/GeoJSON → CartoScope-native ROI JSON
│   └── xr_boundaries.py           # XR cell-boundary extraction (rescued, see §5)
├── js/
│   ├── cartoscope_fiber.js        # ONE fiber DFS + ONE apiRef walk (+ retired dispatch)
│   ├── cartoscope_roi_io.js       # upload loop, GeoJSON download, delete, rename
│   ├── cartoscope_ui.js           # content-based selectors: tabs, comboboxes, layer select
│   ├── cartoscope_flows.js        # multi-step flows composed over fiber + ui
│   └── cartoscope_burst.js        # burst-draw listener + Draw lng/lat → spatial µm
├── scripts/                       # runnable drivers (not importable library code)
│   ├── parity_conditional.py      # scores conditional.py against browser extractions
│   └── fit_harness/               # punkst fit sbatch template + renderer + configs/
├── runbooks/
│   ├── punkst_deploy_cartoscope.md
│   ├── cartloader_docker.md
│   ├── multispecies_ficture.md
│   ├── factor_annotation_stages.md   # Stage 0–7 agentic curation
│   ├── slurm_fit_sweeps.md           # SEEDRESULT + LOTO/matched-null patterns
│   └── collaborator_export.md        # coordinate-frame MANIFEST discipline
├── skills/                           # thin skills over cartoagent_lite/ + js/ (validates §4)
│   ├── cartoscope-roi-geojson/       # exemplar (Phase 1)
│   ├── cartoscope-annotate-roi/      # Phase 3
│   ├── cartoscope-bookmark/          # Phase 3
│   ├── cartoscope-burst-draw/        # Phase 3
│   └── cartoscope-xr-segmentation/   # Phase 3
├── tests/
│   ├── fixtures/                  # behavioral cases from the original analysis (§8)
│   └── test_*.py                  # `python3 tests/test_x.py` runnable; numpy/scipy-backed ones SKIP without them
├── data/
│   ├── catalogs.json              # repo-default dataset registry (overridable, see below)
│   └── domain_partition_ssot/, factor_vetting*/   # application run records (worked examples, one public dataset); large files are release assets
├── PROVENANCE.tsv                 # machine-readable import manifest (§5)
└── docs/COMPAT.md                 # tested CartoScope build, React/MUI assumptions, tool versions
```

Design choices, deliberate:

- **stdlib-only Python core, no packaging ceremony.** The analysis modules need numpy/scipy: `domains`
  behind a `HAVE_DEPS` guard (its test skips without them), `thin_tier` unconditionally (no test yet).
  The scripts run with `python3 x.py`
  and start no program but punkst (`tests/test_only_punkst.py`); keep that. `cartoagent_lite/` is importable by path
  (`sys.path` or `PYTHONPATH`), or installed from the checkout with `pip install -e .`
  (`pyproject.toml`; `.[analysis]` adds numpy, scipy, pandas and matplotlib).
- **Registry = one resolved source of truth per invocation, not one universal file.**
  Resolution order: explicit `--catalogs <path>` arg → `CARTOAGENT_LITE_CATALOGS` env →
  repo-default `data/catalogs.json`. Other projects overlay their own file; they never
  edit this repo's. Required fields per catalog: `catalog_id`, `s3_base`/`http_base`,
  `zoom`, `decode_ids` (each entry `{decode_id, n_factors}`, `n_factors` a positive int),
  coordinate frame note *(informational — not validated by `validate_catalog`)*. No
  credentials in the registry, ever.
  Browser-side config (`window._cartoCatalog`) is set explicitly per session from the same
  resolved registry and operations reject a `catalogId` mismatch.
- **JS modules are injectable, not bundled.** Consumed via Playwright `addScriptTag({path})`
  or pasted; each defines `window._carto*` namespaced functions and returns Promises.
- **Skills are a host-specific adapter layer** (Claude Code, and Codex through `.agents/skills/`). They are orchestration
  prose — when to call what, call budgets, gotchas — and never define library semantics;
  anything a skill needs twice belongs in `js/`/`cartoagent_lite/`. They ship as the `cartoagent-lite` plugin
  (`.claude-plugin/`; `.codex-plugin/` for Codex), and repo paths in a skill resolve against the folder two above
  the skill's own. One exemplar skill ships in
  Phase 1 to prove the shape; the 2,200-line `annotate-roi` monolith migrates in Phase 3.
  Playwright-MCP harness quirks (>~3 KB `browser_evaluate` serialization limit, the >400 K
  padding/temp-file result route) are documented ONCE, in the exemplar skill — they are
  harness properties, not library behavior.

## 4. JS consolidation rules

The fiber DFS was copy-pasted ≥5× in the original analysis with four different guard variants
(`depth ≤ 80` vs `≤ 200`; title-length checks `>10`/`>3`/`>0`/`>=1`). Consolidation:

All traversal constants below are **versioned fallbacks calibrated against one CartoScope
build (recorded in `docs/COMPAT.md`), not API contracts** (review finding). Every function:
throws a descriptive error on no-match rather than returning undefined; takes the constants
as overridable options; and its header says which variants it was consolidated from
(§5).

- `findShapeArray()` — React-18 `__reactContainer$` DFS for the array whose `[0]` has
  `.geometry && .title`. Defaults: depth cap 200 (superset of observed), ≤ 40 `st.next`
  hops, title check `length ≥ 1`. The five original variants used four different guards —
  the consolidation records why each default was chosen and errors loudly on zero/multiple
  candidate arrays instead of silently picking one.
- `gridApi(matcher)` — walk `__reactFiber$` on `.MuiDataGrid-root` up `.return` to
  `memoizedProps.apiRef.current`; identify grids by **first-row column shape**
  (`roiCount` = ROI enrichment, `roi1Count` = Conditional, `alias`+`topN` = factor
  overview, `gene`+`gn` = gene overview), never by DOM index. Empty/loading grids are a defined state: matcher returns
  a typed "grid present but empty" result so callers can wait-and-retry instead of
  misidentifying.
- `uploadRois(rois, opts)` — Blob→File→DataTransfer→`change` loop, 2.5 s dispatch interval
  (measured, overridable), selector **must** be `input[type="file"][accept*=".geojson"]`
  (generic selector can hit the alias TSV input and fail silently). One ROI per file — the
  handler reads `files[0]`.
- Delete/rename ship as `roi_io` functions and now drive the **shipped sandbox Manage
  panel**, verifying against the panel before resolving. The React state-hook dispatch they
  used to ride is RETIRED (2026-08-11) with no consumer — it stays in
  `js/cartoscope_fiber.js` as a documented fallback, still off the public namespace, and is
  not to be called from skills or new code.
- No pixel-coordinate constraints anywhere. Element selection is by role/label/content only.
  (The original analysis recorded two off-by-one failures from pixel gating.)
- Every function parameterized by `catalogId` / `zoomLevel` via `window._cartoCatalog`
  (§3 registry contract), never inlined.
- JS validation in Phase 1 = `node --check` + fixture-free consolidation review; **live
  browser validation is explicitly pending** and happens the first time a live session
  runs each path (tracked in `docs/COMPAT.md` as a checklist). The modules carry a
  `@status: consolidated-unvalidated` tag until then.

## 5. Provenance map (Phase-1 extraction)

Each imported file has a row in `PROVENANCE.tsv` (destination, transform, date). The code was
adapted from earlier analysis code by the same author (not distributed).

The manifest is machine-readable; file headers are the human-readable echo. Columns: `dest_path · dest_symbol(or "file") · source_path ·
source_sha · source_symbol_or_lines ·
transform(copy|adapt|consolidate|author|fix|verbatim|capture|measure) ·
import_date · notes`. Consolidated JS symbols get one row per source variant with the
guard-choice rationale in `notes`. `catalogs.json` (which cannot carry a comment header)
is covered by its manifest row alone.

License: **MIT** (decided 2026-08; `LICENSE` at repo root), the same licence as cartoagent since 2026-11-30.
The repository is public under the MIT licence.

Import rules:

- Runbook imports keep content but **strip dataset-specific values into a
  "worked example" appendix** clearly separated from the general procedure.
- Every imported file carries a provenance header of one form,
  `# Provenance: <verb> <YYYY-MM-DD> from earlier analysis code by the same author (not distributed).`
  (`<!-- provenance: ... -->` in Markdown), AND its `PROVENANCE.tsv` row.
- **Python extraction is transform-minimal**: split the registry out, repoint imports,
  parameterize paths — no logic rewrites. Behavior preservation rides on minimal diffs
  plus the §8 fixtures, not on re-verification of rewritten logic.
- The factor-plane documents (`factor_annotation_stages.md`, `slurm_fit_sweeps.md`) are
  imported as **case studies, not validated general runbooks** (review finding:
  one demonstrated consumer). Each opens with a status banner saying so; the
  generalization claim waits for the Phase-4 second-dataset run.
- Known errata are fixed at import, not copied: the frozen `FACTOR_ALIASES` dict of the
  original code is NOT imported (aliases are always fetched from the published TSV); the
  superseded DOM scraper is NOT imported.

## 6. AppSync GraphQL — the headless-write investigation

**What is known** (observed in the original analysis, survey 2026-08-09):
CartoScope calls `*.appsync-api.us-east-1.amazonaws.com/graphql` for "dynamic queries (ROI
operations, bookmarks)". Measured since (2026-08-11): ROI *upload* is client-side page state —
an uploaded ROI exists only in the page — and the only operations that reach AppSync are
bookmark save and read, whose shapes are mapped in `docs/appsync_findings.md`. Writes are
therefore gated on maintainer sign-off per `docs/appsync_graphql.md` §Promotion gate, not on
further reverse-engineering.

**Phase-2 capture protocol** (documented now, executed against a live session):

1. Open CartoScope with a small bookmark; start network capture (Playwright
   `read_network_requests` or DevTools HAR).
2. Perform one of each write: save bookmark, upload one ROI, rename one ROI, delete one
   ROI, upload alias TSV.
3. For each captured `/graphql` POST record: operation name, query/mutation body, variables
   shape, and **auth mode** (`x-api-key` header vs Cognito `Authorization` JWT).
4. Decision gate: API-key auth → trivially headless (key ships in the JS bundle — check
   `main.*.js` for `da2-` prefixed strings). Cognito JWT → headless requires the user's
   token (fine for personal automation; document token lifetime and refresh).
5. Replay each mutation with `curl` against a throwaway bookmark; verify in the UI.

**Rules**: no captured keys/tokens/tenant IDs are ever committed — findings document
*shapes*, secrets live in an untracked `local/` dir; this is the user's collaborators'
platform (run by the CartoScope maintainers), so replay experiments stay on throwaway
bookmarks/test datasets and anything beyond read/replay of one's own session data gets
coordinated with the CartoScope maintainers before it becomes a shipped operation.

## 7. Sandbox bulk path — planned obsolescence

The CartoScope sandbox build ships **Upload by group** (tested: 50 files, instant) and a
**Manage panel** (multi-select Merge/Export/Delete). Per the original analysis's own assessment
these replace the `addScriptTag` upload loop and fiber-based rename. Consequences:

- `js/cartoscope_roi_io.js` is written as the *current* path, flagged as
  sandbox-superseded in its header; do not extend it beyond consolidation.
- `docs/sandbox_upload.md` documents the sandbox workflow (consumes existing
  `roi_geojson_native/*.geojson` files unchanged) + open questions (FeatureCollection
  support, Export format, 500+ ROI performance, bookmark group persistence,
  **bookmarks do not transfer across domains** — test.cartoscope.app bookmarks fail on
  the sandbox).

## 8. Extraction gates

Two extraction-time gate families (review finding: string absence ≠ behavior
preservation), plus one operational family (C) that outlives extraction.

**A. Hardcoding purge — scoped to `cartoagent_lite/ js/ data/ skills/tests/` (docs and
worked-example appendices exempt), exact commands:**

```
grep -rn "xenium-prime-mouse-pup" cartoagent_lite/ js/ skills/ tests/        # → only fixtures may hit
grep -rn "t18-f192" cartoagent_lite/ js/ skills/                              # → 0 outside catalogs.json
grep -rnE "r\.[xy] *[<>]" js/                                          # → 0 (pixel gating)
grep -rn "reactContainer" js/ | grep -v cartoscope_fiber.js            # → 0 (one DFS)
grep -rn "FACTOR_ALIASES" cartoagent_lite/                                    # → 0 (frozen dicts)
grep -rnE "^ *ZOOM *= *[0-9]" cartoagent_lite/                                # → 0 (catalog field)
```

**B. Behavior fixtures — `tests/`, each runnable as `python3 tests/test_x.py` (stdlib-only at Phase 1; numpy/scipy-backed tests added since SKIP without them, and CI installs both):**

- `test_catalogs.py` — schema required-fields check, duplicate-ID rejection, resolution
  precedence (arg > env > default), loading from a cwd outside the repo.
- `test_roi_annotate.py` — where the molecules come from (punkst, or Python), the table forms, the ROI reader
  (no binary needed: build-and-compare), nonzero-exit propagation.
- `test_roi_convert.py` — tiny fixture polygon → CartoScope-native JSON round-trip:
  field set, MultiPolygon nesting depth, coordinate passthrough precision; plus the
  edge-case fixture (ring closure, empty-vertices skip, duplicate-id dedup-by-largest,
  files-written count) — parity with the sibling reader in `xr_boundaries.py`.
- `test_xr_boundaries.py` — fixture vertex stream → ring auto-closure, duplicate-`cell_id`
  dedup-by-largest, empty-geometry handling (the exact behaviors the rescue commit fixed).
- JS: `node --check js/*.js` + the `@status: consolidated-unvalidated` discipline (§4);
  live parity is a Phase-2 gate, not claimed in Phase 1.

Python import smoke, exact: `python3 -c "import sys; sys.path.insert(0,'.');
import cartoagent_lite.catalogs, cartoagent_lite.roi_annotate, cartoagent_lite.roi_convert, cartoagent_lite.xr_boundaries"`
+ `--help` exit-0 for each CLI.

**C. Reproduce-before-write (operational, every phase):** a script that
regenerates a committed artifact must first rebuild what the committed file
holds and compare cell-for-cell, aborting on unexplained drift
(`cartoagent_lite.baseline.gate_tsv`; first consumer `scripts/factor_evidence.py`,
whose committed evidence bundles are what the verdicts were judged from).
The baseline is the git-committed content, not merely the on-disk file:
deleting the file gates against HEAD, an uncommitted on-disk rebuild is
gated with a printed note, and a tracked file found empty on disk is
refused as an interrupted write — so neither a delete nor a truncation
bypasses the comparison.
The lift_top20 incident is the worked case: the shipped bundles carry a
column that was wrong from birth, the fix landed in code, and committed
baseline and current code diverged with nothing saying so — the exact
divergence this gate makes loud at rerun time. The R10 rebuild resolved that
incident the way this gate expects change to happen: all three bundles were
regenerated deliberately, under a named review finding, and now carry
`bundle_rev` — so a faithful rerun reproduces them and the gate passes
silently. Intended change always passes
`--accept-drift`, which prints the same cell diff and proceeds. The gate is
a different guard from the written-file self-check: the self-check catches
one build's internal scramble; the gate catches replacement of a baseline
other work already consumed.

The gate preserves; it does not endorse. A baseline that reproduces exactly
can still be a fossilized shortcut — the original analysis watched a
convenience-built table harden into the cited baseline precisely *because*
downstream gates kept faithfully reproducing it, and reproduction read as
vindication. Two consequences. A gated baseline whose construction is later
found compromised is retired through a named `--accept-drift` rebuild, never
defended on the grounds that it reproduces. And when a baseline is pinned
around a known compromise, the pin is recorded together with its retirement
condition (what rebuild, from which inputs, would supersede it), so the
shortcut stays a listed debt instead of quietly becoming the standard.

The gate has a sibling for artifacts that are produced, then restored
around: producer-pinned freshness. gate_tsv rebuilds a committed TSV from
inputs; a gitignored artifact (a figure, a rendered bundle) cannot be
rebuilt at check time, so its producer writes a `.sha256` sidecar in the
same breath as the save, and every consumer verifies the file against the
STAMP — never against whatever a later `aws s3 sync` left on disk (sync
copies on any size difference, and the original analysis shipped a stale figure
under a green check exactly that way). Adopt when a cartoagent-lite build starts
consuming restored `local/` artifacts it did not just produce.

## 9. Phases

Phase 1 opens with its own Phase-0 step: write `PROVENANCE.tsv` rows and `tests/fixtures/`
**as each item is extracted**, never after the fact.

| Phase | Content | Gate |
|---|---|---|
| **1** | Scaffold, DESIGN, pinned provenance manifest, catalogs registry, Python extraction (incl. `xr_boundaries.py` rescue) + `tests/`, JS consolidation, runbook/case-study imports, AppSync/sandbox docs, COMPAT.md, exemplar skill | §8 gates A+B + second-opinion review |
| 2 | **Conditional-via-pmpoint reconstruction first** (independent of AppSync; several small fixtures — multi-factor, multi-ROI, empty-ROI — with stated numeric tolerances, not one browser extraction); then AppSync live capture + replay; sandbox production recheck | K1/P1 parity on the fixture set; mutations mapped OR ruled out |
| 3 | Skill migration (annotate-roi decomposed onto the library; bookmark, burst-draw, xr-segmentation) | skills ≤ ~300 lines each, zero inline JS bodies; live-validation checklist in COMPAT.md complete |
| 4 | Factor-plane parameterized harness (Stage 0–7 driver + LOTO/matched-null generalized off the pup dataset); case-study banners lifted | runs end-to-end on a second dataset (MOSTA candidate) |

**Status:** Phase 2 gate met 2026-08-10 (conditional parity); Phase 3 skills landed
2026-08-11, COMPAT §3 gate partially met; Phase 4 fit harness rendered and launched on a
second dataset (MOSTA — `docs/mosta_launch.md` §9).

**Documented departures from the 2026-08-10 review** (both deliberate):

1. *Reviewer:* defer the browser write-layer (`roi_io`) until the sandbox/AppSync decisions.
   *Here:* consolidated in Phase 1 anyway — it is the only write path that works **today**,
   the sandbox is provisional and its bookmark/domain gaps are untested,
   and the read side (fiber DFS) is needed regardless. Mitigation: `@status` tags, dispatch
   kept internal, no feature extension beyond consolidation.
2. *Reviewer:* defer the exemplar skill until the JS API stabilizes. *Here:* shipped in
   Phase 1 — it is the validation vehicle for the JS module shape and the designated home
   of the harness quirks; it is prose, cheap to revise, and updating it IS how the API
   stabilizes.

## 10. Non-goals

- Not a fork or vendoring of cartloader/punkst/pmpoint themselves — this repo *operates*
  them. Upstream fixes go upstream (per the user's third-party-package rule).
- No GUI, no server, no npm packaging.
- No dataset data in-repo beyond the registry (catalogs.json holds URLs/IDs, not data).
