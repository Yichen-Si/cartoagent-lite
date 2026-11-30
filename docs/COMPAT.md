<!-- provenance: authored 2026-08-10 (transform: author). Facts extracted from
     earlier analysis code by the same author (not distributed): MapLibre-not-Mapbox, Mapbox Draw plugin, coordinate transform, React fiber
     keys, MUI DataGrid, pmpoint binary, image tags, punkst tarball; sandbox URL from
     this repo's docs/sandbox_upload.md. Checklist per DESIGN §4. -->

# COMPAT — tested builds, tool versions, live-validation status

Everything in `js/` (and the browser-touching runbooks) is calibrated against **one
CartoScope build**. Per DESIGN §4, traversal constants and selectors are **versioned
fallbacks, not API contracts** — this file records the build they were calibrated
against and tracks which paths have actually been re-validated live from this repo.

## 1. CartoScope build assumptions

**Calibration target: production `test.cartoscope.app`, as observed in the original analysis
up to 2026-08.**

| Assumption | Detail | Breaks if |
|---|---|---|
| React 18 | Fiber traversal enters via `__reactContainer$*` on the root and `__reactFiber$*` on elements; `memoizedProps` / hook-state shapes as consolidated in `js/cartoscope_fiber.js` | React major upgrade, key rename, production build changes internals |
| MUI DataGrid | Grids (ROI enrichment, Conditional, factor overview, gene overview) are `.MuiDataGrid-root`; data reached via fiber walk to `apiRef.current`; grids identified by **first-row column shape** (`roiCount` / `roi1Count` / `alias`+`topN` / `gene`+`gn`), never DOM index | MUI major upgrade, column renames |
| MapLibre GL — **not** Mapbox GL | The map object is MapLibre (`window._csMap` in the original skill's usage); do not assume Mapbox-GL-only APIs | Renderer swap |
| Mapbox Draw plugin | Freehand drawing rides the Mapbox Draw plugin (`draw.selectionchange`, fires with empty `e.features` on deselect); Draw returns **lng/lat**, CartoScope stores spatial µm — a coordinate transform is required; named CSS colors accepted, hex preferred | Draw plugin replacement |
| ROI upload input | `input[type="file"][accept*=".geojson"]` — a generic file-input selector can hit the alias-TSV input and fail silently | Upload UI rework |
| Client-side ROI enrichment | ROI enrichment/Conditional **and ROI upload** are client-side page state computed from pmtiles — an uploaded ROI exists only in the page. The only thing that reaches AppSync GraphQL is bookmark save/read, and that path is **mapped** (`docs/appsync_findings.md`; read replayed headlessly, 582/582 identical) | Server-side ROI API appears |

**★ 2026-08-10 (EDT) live observation: the sandbox toolbar HAS SHIPPED to production.**
`test.cartoscope.app` now shows `Create | Upload | Manage | ROI Stats | Comparison` — the
sandbox layout. Consequences: the `.geojson` file input exists only after opening the
Upload control (roi_io's guard fires correctly but the old always-present-input assumption
is gone); `_cartoFlows.ensureRoiPanel`'s "Create new ROI" open-marker was stale on this
build (fixed 2026-08-11 — see §3: markers resolve aria-then-text);
`docs/sandbox_upload.md` now describes the PRODUCTION UI (the sandbox URL still
resolves, with an identical toolbar). `findTab('Gene'/'Factor')` is ambiguous on this build
(layer rail + type-filter chips share names) — pass `opts.root` (e.g. the ROI drawer
element); `_cartoFlows`' own flows disambiguate internally and need nothing from the caller.

**★★ 2026-08-11: a CLOSED drawer stays MOUNTED and slides off-screen.** With the ROI drawer
visibly shut, its `Manage` button still reported `offsetParent` set, `visibility: visible`
and a 71 px-wide rect — at x = 1376 in a 1200 px viewport. So `offsetParent`,
`getBoundingClientRect()` and computed `visibility` ALL answer "visible" for a panel the
user cannot see or click, and any presence-based open-probe reads a closed drawer as open.
Decide reachability with `_cartoUi.isInteractable` (centre-point hit test), which also
catches a covering modal backdrop. The drawer additionally *animates*: a single check one
settle later races it — poll. The new toolbar's `Create` / `Manage` / `Upload` buttons carry
**no aria-label at all** (only `ROI Stats` and `Comparison` do), so aria-only lookups must
fall back to exact button text.

**★★★ 2026-09-04: three measured facts about this build (per-cell verification upload).**
(a) **Bookmark restore keys ROIs by title** — every restored ROI gets id
`roi-bookmark-<title>`, so a bookmark carrying two ROIs with one title (post-104rois:
`ROI099` ×2, `ROI049` ×2 among 105) restores them under ONE React key, and the layer
list then duplicates their rows on every re-render: 2 rows on a fresh load → 3 after
one upload → 3 after typing `ROI0` in "Search layers…" → 4 after clearing it, while the
fiber array held 2 records throughout and the saved bookmark holds exactly 2. Storage
is never affected; the session becomes unreadable. Read `_cartoRoiIo.duplicateTitles()`
(or `cartoagent_lite.appsync`'s warning) before uploading onto a bookmark; `uploadRois` now
refuses such a session. Filed as feedback FR-011. (b) **The ROI toolbar's Upload
mounts a multi-file input** (`input[type=file][accept=".json,.geojson"][multiple]`) with
no dialog, and adds each file as an individual layer — no group is created (FR-004
addendum); Playwright `setInputFiles` with 37 files landed 37/37 in 20.2 s on a
zero-ROI session (first ROI 0.12 s). (c) **A zero-ROI session** is the "Copy link to
launch dataset (excludes current edits)" URL (`/dataset?uri=s3%2Fcartostore%2F…`); it
opens a "Launch CartoScope Single-Sample Session" dialog whose confirm button is
**Load** (map ready ~3 s later); `findShapeArray` throws "no shape array" there until
the first ROI exists — treat that as zero, not as an error. Noise: every
`[ROI Process] Tile i/n` console line is followed by a `POST /log-error/` 404
(≈21,000 per session) — not an ROI failure. (d) **Layer stack = add order.** The map
draws layers in the order they were added (latest on top; the sidebar lists them
latest-first), and the "Add to top / Add to bottom" radio of the Load dialogs did not
change that in either setting (a background raster added last with "bottom" checked
landed on top of the ROIs) — so build a session bottom-up (backgrounds → factor sets →
gene layers → ROIs last) or use the per-layer Edit popover's "Bring to Front / Send to
Back". Load-dialog mechanics: the Factor-set and Background pick-lists toggle on their
**circle-plus icon**, not on the label text; the Gene dialog is a MUI DataGrid (5,010
rows, 50 per page, virtualised — filter with `gridApi(...).api.setFilterModel` instead
of paging) whose Individual mode adds a layer on the gene cell's click and whose Group
mode collects ticked rows as chips that need the panel's own **Add** before **Done**;
the Edit popover exposes Opacity (0–1) and Radius (0–6, default 2.2 — far too large at
zoom 20; 0.6 reads as molecules) as `input[type=range]` that take a native-setter +
`input` event. The layer drawer starts CLOSED on a launch session ("Toggle Layer
drawer."); the eye tooltip flips `Hide Layer` ↔ `Show Layer`, the only readable
visibility state. (e) **Session-script facts** (from the end-to-end runs of
`js/playwright_percell_verify_setup.js`): MUI popovers (Edit Layer, bulk "Change
appearance", the Load menu) close when a Playwright `run_code` call ends — every
popover-driven sequence must live inside ONE call; the layer-list header checkbox is
labelled `Select all` until every listed row is selected and `Deselect all` after, and
the bulk buttons' disabled state is NOT a selection signal (measured enabled with nothing
selected); the bulk popover's ranges apply live but React ignores a set to the value it
already shows (set neighbour value, then the target); the Xenium Ranger factor-set row
has modes CELLS / BOUNDARIES / RAW_PIXEL / RASTER / CELL&BOUND, and BOUNDARIES and
CELL&BOUND draw the cells as OPAQUE fills (`fill-opacity` 1) that the popover's Opacity
slider does not reach — over DAPI use CELLS (radius 0.6) and let the reviewer flip the
mode; ROI fills upload at `fill-opacity` 0.8 (red outline) — set them to 0.3 in bulk or the
nuclei and molecules inside the outline are hidden; an ROI upload keeps the map's bearing
and pitch, so a `jumpTo` should pin `bearing: 0, pitch: 0` (a 60° pitch was found after
an upload session and turned the ROI fills into wedges). The Unlisted radio's tooltip
("Private bookmark accessible only via link.") covers the bookmark dialog's Create
button — move the mouse away first. A bookmark restores its ROIs, view and layers
(gene groups with radius/opacity, hidden factor layer) but lazily: ROI array at ~4 s,
map layers as each ROI's data loads, gene layers last (all 37 ROIs "Fully Loaded" at
~44 s on the 37-ROI bookmark).

**Sandbox build.** `https://test-sandbox.d2ahqo1achm75q.amplifyapp.com/dataset` ships bulk
*Upload by group* and a *Manage* panel (see `docs/sandbox_upload.md`) that superseded parts of
`js/cartoscope_roi_io.js` — the toolbar of which has since SHIPPED to production (★ above).
Known gap: **bookmarks do not transfer across domains** (test.cartoscope.app bookmarks fail
on the sandbox), so a sandbox session cannot reuse a production bookmark id.

## 2. Tool versions the runbooks were validated against

| Tool | Version / build | Status |
|---|---|---|
| cartloader (Docker) | `hyunminkang/cartloader:20260620a` (= `latest`, built 2026-06-20; older tags `20260320a`, `20260326b`; a rumored `20260327a` was **never published**) | Image existence + tag list verified on Docker Hub 2026-07; flag/feature presence in `20260620a` **expected but not run-verified** — use the verification one-liners in `runbooks/cartloader_docker.md` |
| punkst (FICTURE2) | v0.1.2, **prebuilt Linux tarball** from GitHub Releases (`punkst-0.1.2-linux-x86_64-{v3,v4}-glibc2.28`) — no build needed on HPC | Pipeline run-validated end-to-end (in the original analysis). ⚠ match the tarball to the **weakest** compute node: v4 (AVX-512) SIGILLs on non-AVX-512 nodes; v3 (AVX2) runs everywhere |
| `punkst deploy-cartoscope` | per canonical docs <https://yichen-si.github.io/punkst/workflows/deploy_carto/> | Summary captured from upstream docs, **not run-verified** in the original analysis; canonical page is authoritative |
| pmpoint | **not used since 2026-11-30**: cell outlines and hexagons are read in Python (`pmtiles_read.py`), molecules with punkst (`roi_annotate.py`); `--pmpoint-bin` is accepted and ignored. The record below is of the builds the earlier results were made with. Earlier: dev-branch build, **no release tag recorded** in the original analysis | Working (original analysis: S3 reads via curl, no creds; ROI concordance measured). **Pinned 2026-08-15**: a fresh build of `seqscope/pmpoint` main @ `85f9f7f` (htslib `4f08744e`, qgenlib `c72cf8e3`) on a second machine re-exported `hex_t18-f48.tsv` (745,745 hex rows, wholesale-downloaded pmtiles) and the a2_tree anchor (via `scripts/a2_tree.py`, PR #6 branch) reproduced all 305 shipped domains (and their 45 class unions) exactly — `export-polygon` output is concordant with the origin build |

## 3. Live-validation checklist (`js/` modules)

Per DESIGN §4: Phase-1 JS validation is `node --check` + consolidation review only.
**Live browser validation is per FUNCTION, and this table is the record**: a function is
validated where its row says VALIDATED (with date + CartoScope build); the remaining rows
are pending, and pending means untried, not known-broken. Validation happens the first time
a consuming session runs the path — flip the row then. A module header claims
`@status: live-validated <date>` only once **every** function it exports has a VALIDATED
row; a partly-validated module points here instead of making a blanket claim.

| Module | Function | Covers | Live validation |
|---|---|---|---|
| `js/cartoscope_fiber.js` | `findShapeArray` | React-18 container DFS → live ROI/shape array (geometry + title) | **VALIDATED 2026-08-10** (new-toolbar build; 582/582 ROIs of the session-26 bookmark, geometry present) |
| `js/cartoscope_fiber.js` | `gridApi` | MUI DataGrid fiber walk → `apiRef.current`, grid identified by first-row column shape; typed empty-grid result | **VALIDATED 2026-08-10** (`geneOverview` 5,010 rows = full panel; `roiEnrichment` 303 rows w/ FC/χ²/p; absent-preset error correctly lists the shapes actually present) |
| `js/cartoscope_fiber.js` | `findMapDraw` | locate the MapLibre GL map + Draw-plugin instances by duck-typing (CartoScope is MapLibre, **not** Mapbox — they are not globals) | **VALIDATED 2026-08-10** (map + draw both located) |
| `js/cartoscope_roi_io.js` | `uploadRois` | Blob→File→DataTransfer→`change` upload loop (one ROI per file, geojson-scoped input selector, 2.5 s interval, input re-queried per dispatch, fiber-verified result) | **VALIDATED 2026-08-10 for a SINGLE-ROI call only; batch mode NOT yet re-validated live.** The measured batch failure (PR #3: a 20-file call landing 1 ROI while resolving `{uploaded: 20, errors: []}`) came from reusing a node queried ONCE while CartoScope CONSUMES the input per upload — from the second file on the loop fed a detached input. 2026-08-17: the input is re-queried per dispatch and the result is verified against the live shape array (per-title count delta), so `uploaded` now counts observed ROIs and shortfalls land in `missing` — a false success is no longer expressible. **Until a live batch run confirms, still prefer one ROI per call** (see `docs/domain_partition.md` "Live-measured upload traps"). Upload does NOT hit AppSync — it is client-side state until a bookmark save |
| `js/cartoscope_roi_io.js` | `duplicateTitles` | `{title: count}` of titles occurring more than once in the live shape array (`{}` on a zero-ROI session) — the pre-flight for any upload onto a bookmark (§1 ★★★ a) | **VALIDATED 2026-09-04** (post-104rois: `{ROI049: 2, ROI099: 2}`, matching the headless `cartoagent_lite.appsync` count of the same bookmark; zero-ROI launch session: `{}`) |
| (Playwright, not a `js/` export) | `page.setInputFiles(files[])` on the Upload input | the multi-file path of `runbooks/percell_roi_verification.md` step 4 — replaces the one-ROI DataTransfer loop for agent-run uploads | **VALIDATED 2026-09-04**: 37 files → 37 ROIs, 20.2 s total (0.55 s/ROI), titles/colours preserved, unique `roi-<uuid>` ids; `uploadRois`' DataTransfer loop remains the fallback where `setInputFiles` is unavailable |
| `js/cartoscope_roi_io.js` | `downloadRoisGeojson` | bulk export of live ROI polygons → GeoJSON FeatureCollection | **pending** |
| `js/cartoscope_roi_io.js` | `deleteRois` | bulk delete by exact title via the **Manage panel**, verified against the panel before resolving; **precondition: the Manage tab is already open** (`_cartoFlows.ensureRoiPanel({tab: 'Manage'})`) — it refuses rather than navigating the UI itself | **FIXED + VALIDATED 2026-08-11.** Rewritten onto the Manage panel after the dispatch version reported `{deleted:2, kept:582}` while both ROIs remained. Live: 582 → 584 (2 uploads) → 582, both titles gone from the panel AND `findShapeArray` back to 582, so **both stores now agree**. Negative controls passed: an unknown title REJECTS (no silent no-op); deleting `CARTOAGENT_LITE_TEST_C2` left `CARTOAGENT_LITE_TEST_D` untouched; duplicate titles refuse rather than guess (hit for real on leftover state) |
| `js/cartoscope_roi_io.js` | `renameRois` | rename via the **Manage panel** ("Rename selected ROI"), verified in the panel; selection cleared after each pair; **same precondition: the Manage tab is already open** (`_cartoFlows.ensureRoiPanel({tab: 'Manage'})`) | **REWRITTEN + VALIDATED 2026-08-11** (`CARTOAGENT_LITE_TEST_C` → `_C2`, `{ok:1, verified:true}`). Replaces the layer-row settings-popover path, which relied on a DOM-order button index and the same split-store state. An unverified rename is reported as a FAILURE — a bookmark saved over a rename that never landed would persist the stale name |
| `js/cartoscope_ui.js` | `findTab` / `clickTab` | content-based tab selection (no pixel coordinates) | **findTab VALIDATED 2026-08-10** ('ROI' resolves; 'Gene'/'Factor' throw the designed ambiguity error on the new build — callers must scope by root). **clickTab VALIDATED 2026-08-11**, exercised through `_cartoFlows.ensureRoiPanel({tab: 'Manage'})` in the delete/rename validation above |
| `js/cartoscope_ui.js` | `isInteractable` | centre-point hit test (`elementFromPoint`): on-screen AND topmost at its own centre — the reachability signal where `offsetParent`, rect and `visibility` all answer "visible" for a panel the user cannot click | **VALIDATED 2026-08-11** — the mechanism of the `ensureRoiPanel` fix: it called the closed drawer's Manage button (71 px rect at x = 1376 in a 1200 px viewport) unreachable, then reachable once the panel landed at x = 932; also catches a covering modal backdrop |
| `js/cartoscope_ui.js` | `findComboboxes` / `listComboboxOptions` / `selectComboboxOption` | combobox open + option select by text (options list is not virtualized; `opts.exact` for numeric factor IDs so "1" cannot match "113") | **findComboboxes VALIDATED 2026-08-10** (4 found); list/select pending |
| `js/cartoscope_ui.js` | `selectLayer` / `findLayerRow` / `toggleLayerEye` | layer select + eye-toggle (bookmark-init style checks) | **pending** |
| `js/cartoscope_ui.js` | `findButtonByLabel` / `dismissBackdrop` | accessible-name button lookup; MuiBackdrop popover dismissal | **findButtonByLabel VALIDATED 2026-08-10** ('Upload'); dismissBackdrop pending |
| `js/cartoscope_ui.js` | `waitFullyLoaded` | poll ROI "Fully Loaded" status; typed timeout result (never proceeds silently) | **pending** |
| `js/cartoscope_ui.js` | `setReactInput` | native-setter text input for controlled React inputs (`execCommand` fallback dropped as unreliable) | **pending** |
| `js/cartoscope_burst.js` | `install` / `uninstall` / `status` | burst-draw listener on `draw.selectionchange` (completed+deselected polygon → transform → named ROI → upload); idempotent stop | **pending** |
| `js/cartoscope_burst.js` | `makeLnglatToSpatial` / `transformDrawGeom` | Draw lng/lat → spatial-µm MultiPolygon using the caller's `cal` (no constants ship) | **pending** |
| `js/cartoscope_burst.js` | `measureReferenceDrift` / `fitDriftAffine` | per-reference drift vs non-bookmark `s-roi-*` sources; per-axis affine least-squares fit | **pending** |
| `js/cartoscope_flows.js` | `ensureRoiPanel` | probe-then-toggle the ROI drawer, deciding open-state by **hit-test** (`_cartoUi.isInteractable`), then polling through the slide animation | **FIXED + VALIDATED 2026-08-11.** Two faults, not one: (a) the `Create new ROI` marker is gone — NO button on this build carries that aria-label, and the new toolbar's `Create`/`Manage` have no aria-label at all, so markers now resolve aria-then-text across builds; (b) ★ **presence is not openness** — this build keeps the drawer MOUNTED and slides it off-screen, so with the drawer visibly shut its Manage button still reported `offsetParent` set, `visibility: visible` and a 71 px rect at x = 1376 in a 1200 px viewport. Live: the old probe said "open" for a closed drawer; the hit-test said closed, toggled, and polled until the panel landed at x = 932 |
| `js/cartoscope_flows.js` | `listRoiTitles` | ROI enumeration, fiber → combobox fallback internally (the anti-bookmark-reload loop) | **VALIDATED 2026-08-10** (method=fiber, 582 titles) |
| `js/cartoscope_flows.js` | `selectRoi` | single-ROI combobox select + "Fully Loaded" wait; exact-then-verified-substring match (`ROI7` must not select `ROI70`) | **pending** |
| `js/cartoscope_flows.js` | `preloadRoiSge` | per-ROI SGE computation via the single-ROI tab — the precondition for Compare>Conditional; rejects on load timeout | **pending** |
| `js/cartoscope_flows.js` | `createRoiFromPolygon` | drawn polygon → Create → Confirm → name (verified before finalize) → Create → loaded → fiber-verified; drawer restored | **pending** |
| `js/cartoscope_flows.js` | `extractRoiViews` / `roiCentroid` | Gene View + Factor View via apiRef (row-id shape disambiguates the two `roiCount` grids) + panel-layer re-assert + centroid from fiber geometry | **pending** |
| `js/cartoscope_flows.js` | `enterConditional` | Compare → ROI1/ROI2 (document order) → Conditional → factor basis FORCED; refuses without a recorded SGE preload; rejects ROI1 === ROI2 | **pending — STALE on the 2026-09-05 build:** the Compare button is `Comparison` (aria `Compare two ROIs.`), the panel has Table\|Plot and Gene\|Factor toggles, and the button lands outside a 1280-px viewport with two drawers open; markers/geometry need a re-derivation (FR-014 records the user-side symptom) |
| `js/cartoscope_flows.js` | `extractConditionalByFactor` | per-factor grid extraction (exact numeric option match) + the ROI1-toggle retry for empty grids | **pending — STALE on the 2026-09-05 build:** the Compare button is `Comparison` (aria `Compare two ROIs.`), the panel has Table\|Plot and Gene\|Factor toggles, and the button lands outside a 1280-px viewport with two drawers open; markers/geometry need a re-derivation (FR-014 records the user-side symptom) |
| `js/cartoscope_flows.js` | `batchFactorViews` | many-ROI Factor View loop with per-ROI error capture and layer re-assert | **pending** |
| `js/cartoscope_flows.js` | `prepareSession` | session-start checklist + two idempotent fixes (open drawer, select panel layer); eye-toggle state explicitly not machine-readable | **pending** |

## 4. Headless parity status (browser computations replaced by a library path)

DESIGN §2 ranks *computation* as: local library → punkst, or Python, over the pmtiles → browser only where no
headless parity exists. This table records which browser computations have a **measured**
headless equivalent, so a consuming session knows what it may stop driving the UI for.

| Browser computation | Headless path | Parity evidence | Status |
|---|---|---|---|
| Compare > Conditional — per-gene `roi1Count` for a factor inside an ROI | `cartoagent_lite/conditional.py` (argmax over `{decode_id}_K1` of the molecule table; read with pmpoint when validated, with punkst since 2026-11-30) | `docs/conditional_parity.md`: 2086/2090 browser-reported gene rows exact (99.809 %) over 24 ROIs × 151 (ROI, factor) groups; 4 disagreements, all single-transcript flips ≤ 0.0063 coordinate units from the ROI boundary; P1-weighted variant refuted (21.100 %) | **validated 2026-08-10** — browser no longer required |
| Compare > Conditional — `roi2Count` | same call, second ROI | none: `roi2Count` was never captured in the batch extractions of the original analysis | untested (no ground truth) |
| Compare > Conditional — `foldEnrichment` / `pValue` columns | — | — | **browser-only** |
| ROI enrichment grid — FC / p-value columns | — | — | **browser-only** (DESIGN §2) |
| Factor View — per-ROI factor composition | `cartoagent_lite/roi_annotate.py` (`pmpoint.py` until 2026-11-30) | the original analysis (concordance measured there), not re-measured from this repo | inherited |
| ROI geometry read for a **bookmarked** session (fiber DFS `findShapeArray`) | `cartoagent_lite/appsync.py` `get_bookmark` + `bookmark_to_geojson` — guest SigV4, no browser, no login | `docs/appsync_findings.md`: 582/582 ROIs float-for-float identical to the `createBookmark` body the frontend itself sent; 5,682 vertices; same order | **validated 2026-08-11**, but ⚠ **not promoted** — gate item 4 (maintainer sign-off) is open. **Live un-bookmarked state still needs the fiber reader**: an unsaved ROI exists only in the page |

Boundary-convention note for anyone reproducing exact counts: CartoScope's in-browser
point-in-polygon and `cartoagent_lite.roi_annotate.point_in_polygon` (ray casting) disagree for
transcripts lying within ~0.006 coordinate units of an ROI ring (single-cell ROIs are
~10–15 units across, so that is <0.07 % of an ROI's width — 0.038–0.046 % of its bbox
diagonal, see `docs/conditional_parity.md` §3) — ±1 transcript, measured, and not
systematic in direction.
