# Runbook — per-cell calls → CartoScope ROIs → human verdicts → back into the analysis

**When to use.** An analysis on segmented cells (Xenium Ranger tier, hand cells, any polygon set) has produced
per-cell calls and a reading that hinges on what is physically inside or beside those cells — a spillover
claim, a merged-cell suspicion, an unexpected co-expression. The viewer is the only instrument that shows the
segmentation, the neighbours and the molecules together; this runbook links the analysis table to a handful of
ROIs the user can look at, and brings the verdicts back onto the table by cell id.

**Design points (from the 2026-09-03 chondroclast check).**
- **A dozen ROIs, not the cohort.** The reviewer's attention is the limit (upload itself is cheap now: 0.55 s per
  ROI through the multi-file input). Select the cells that decide the question (the strongest cases of the effect
  under suspicion) plus two or three "clean" cells of each class as references, and say why each was chosen
  (`reason`).
- **Titles encode the call**, so the reviewer sees the claim before the cell: `OCB_spill_01` = osteoclast-type,
  bone-embedded, selected for its matrix RNA; `OCH_clean_01` = osteoclast-type among hypertrophic chondrocytes,
  a clean reference; `SCL_hyp_01` = septoclast-like on hypertrophic ground. Prefix → colour is fixed
  (`DEFAULT_COLORS` in `cartoagent_lite/percell_rois.py`).
- **The group is a title prefix and a clean session.** This CartoScope build has no ROI groups (the Upload
  control adds each file as its own layer; feedback FR-004), so `build --group <token>` prefixes every title with
  `<token>/` — the layer-list search box filters on it — and the set is uploaded into a session that holds
  nothing else (the "Copy link to launch dataset" URL). Keep the token short (`pv0904`), the layer rows are narrow.
- **Never upload onto a bookmark that carries duplicate titles.** Bookmark restore ids ROIs as
  `roi-bookmark-<title>`; two ROIs with one title share a React key and the layer list duplicates their rows on
  every re-render (measured: 2 → 3 after one upload → 4 after a search-box filter; the saved bookmark still holds 2).
  `_cartoRoiIo.duplicateTitles()` must return `{}` first, and `uploadRois` refuses otherwise (COMPAT §1 ★★★, FR-011).
- **The polygon shown is the cell's largest fragment**; fragment count is in the sheet (a multi-fragment cell is
  itself a segmentation flag).
- **Verdicts have a vocabulary** — `spillover` (foreign molecules inside the outline from a neighbour, the outline
  itself plausible), `merged-cell` (the outline covers two cells), `real-expression` (the molecules belong to this
  cell), `mis-assigned` (the outline is a different cell type that passed the call — for a foreign-dominated profile, the
  cell is the neighbour, not the caller's type), `clean` (a reference cell with nothing foreign in it), `unclear` — plus free text
  in `note`. `merge` rejects anything else.

## Steps

1. **Analysis side:** write a GeoJSON FeatureCollection with one feature per cell — `properties.cell` (the id
   the analysis table uses), the calls and metrics you want on the sheet (`call`, `envclass`, `side`, `band`,
   `cls`, `depth`, `ocax`, `sept`, `col10a1`, `ob`, `area`, `n_frag`, `solidity`), geometry = the cell's
   fragments as a MultiPolygon in the dataset's micrometre frame (the same frame as `pmpoint export-polygon`).
2. **Select** (`selection.tsv`: `cell`, `title`, `reason`, optional `color`) — by rule, recorded in the
   analysis results (e.g. top-3 by the suspected foreign share per class + 2 clean references per class).
3. **Build** (registry name of the dataset, e.g. `t18`; the group token becomes the title prefix):
   ```
   python3 -m cartoagent_lite.percell_rois build --geojson percell_rois.geojson.gz --select selection.tsv \
       --dataset t18 --outdir verify/ --group pv0904
   ```
   → `verify/per_roi/NN_<title>.geojson` (one file per ROI — what the upload takes), `verify/rois_native.json`,
   `verify/stage_rois.js` (the DataTransfer fallback's staging file), `verify/verification_sheet.tsv`.
4. **Session — the agent runs ONE script** (`js/playwright_percell_verify_setup.js`; validated 2026-09-04 on the
   production build). Copy it and `verify/per_roi/` under your project's `.playwright-mcp/` (Playwright reads
   only there), edit its `CFG` block (launch URL, catalog id, ROI dir + file list, first ROI title, layers, bookmark
   title/description) — moving a ROI set to another dataset also means rewriting every ROI file's `catalogId` to that
   dataset's id (CartoScope rejects a mismatch with "Mismatch dataset id") and using that dataset's Load-dialog layer names
   (sm-test: the catalog `name:` verbatim, e.g. `t18-f192-half-um`; v2: `t18-f192: FICTURE - 192 factor LDA with 18µm hexagons`) —
   and run it with the Playwright MCP tool `browser_run_code_unsafe({ filename })`. It:
   - opens the **zero-ROI launch URL** (top-nav link icon "Copy link to launch dataset (excludes current edits)" →
     clipboard; it opens a "Launch CartoScope Single-Sample Session" dialog whose confirm button is **Load**), waits
     for the toolbar, the dataset id and the map, and refuses a session that already has ROIs;
   - opens the layer drawer and adds the layers that go UNDER the ROIs **bottom-up, because draw order = add
     order** (latest on top; the "Add to top/bottom" radio does nothing measurable): DAPI → the factor set (hidden)
     → the Xenium Ranger cell layer in CELLS mode, radius 0.6 (centroid dots by cluster; its BOUNDARIES and
     CELL&BOUND modes fill the cells opaquely and hide the DAPI — the reviewer flips the row's mode combobox when
     outlines are wanted); every add is verified against the layer list;
   - opens the ROI drawer, clicks its **Upload** (this build mounts `input[type=file][accept=".json,.geojson"][multiple]`
     on that click) and hands it every `per_roi/` file in one `setInputFiles`, then polls the fiber ROI array until it
     is stable and checks `N` and the absence of duplicate titles; sets the ROI fill opacity to 0.3 in bulk (Type chip
     `ROI` → Select all → "Change opacity and radius for selected"; the upload's 0.8 hides the nuclei and molecules
     inside the outline);
   - adds the gene layers ON TOP as groups (`Col10a1`; `Col1a1+Ibsp`; `Ctsk+Acp5`; `F42x`; radius 0.6 — the default 2.2
     swamps a cell at zoom 20), so the molecules stay visible over the ROI fill, each with its pinned `color` (asserted on the map paint);
   - a factor layer with `factorSubset` is switched to RAW_PIXEL and its solo set is built in the Factor drawer — one
     double-click per tile (the tile grid's `p.MuiTypography-t14_B`, never the header count "Number of Factor Layers: N"
     nor the factor table's cells: on a dataset with 4 factor layers a bare text match for factor 4 hit the header), each
     verified on the map paint (a ONE-factor solo is painted as a `case`/`in` expression, two or more as a `match` of
     (label, opacity) pairs; with two factor layers in one mode the NEWEST layer is read) and retried up to 3× — asserted,
     then the layer is hidden; several factor layers are fine (sm-test, 2026-09-05: both decodes of one model);
   - after the bookmark, reopens it in a second page and reports the restore (`restore`: gene colours, factor mode / visibility / solo set, ROI count);
   - frames the first ROI at zoom 20 (`map.jumpTo`; 1 µm = 1 m of EPSG:3857) and saves an **unlisted** bookmark
     (title + description typed, Create), reading the URL from the clipboard;
   - returns the URL, the per-step timings, the layer list and the map's draw stack. Statuses stay `Loading`
     until someone presses "Load all ROI data"; the bookmark does not need it.
   If it throws, the message names the step; fix `CFG` or the page state and re-run — it always starts from the
   launch URL, so a re-run is a fresh session. The DataTransfer loop (`_cartoRoiIo.uploadRois`, one ROI per call)
   remains the fallback where `setInputFiles` is unavailable (skill `cartoscope-roi-geojson`, Put ROIs in).
5. **Record:** append the bookmark to the project's ledger WITH the URL, put the URL in the results file next to the
   ROI set (mark the previous bookmark superseded, never delete the row), commit.
6. **Review** at the bookmark (it restores lazily: ROIs at ~5 s, all statuses and the gene layers at ~40 s): the
   layers are preset (DAPI, Xenium Ranger centroid dots, ROI fills at 30 % with a red outline, the osteoclast pair vs
   the osteoblast-matrix pair, `Col10a1` and the F42x set as dots on top in pinned colours; the factor layer is there but hidden, in RAW_PIXEL
   with its solo set stored — show it, open the Factor drawer from the row, double-click any tile twice to apply the set).
   Walk the ROIs with the ROI drawer's dropdown or a layer row's "Align Center" (it pans, it does not zoom); the
   search box with the group token narrows the layer list. Fill `verdict` and `note` in the sheet.
7. **Merge** the verdicts onto the analysis table by cell id and re-read the result with them:
   ```
   python3 -m cartoagent_lite.percell_rois merge --sheet verify/verification_sheet.tsv --cells cells.tsv --out cells_verified.tsv
   ```
   The verdict column outranks the automated reading for those cells; the results file cites the bookmark.

Self-check: `python3 -m cartoagent_lite.percell_rois selftest`.

## Measurement log

| date | session | ROIs | upload | bookmark reload | notes |
|---|---|---|---|---|---|
| 2026-09-04 | `post-104rois` bookmark (105 ROIs, `ROI099`/`ROI049` twice) | 37 | ~30 s, first path (multi-file input) | `<bookmark-id>`: 142 ROIs stable 0.9 s after the array appears (43 Fully Loaded / 99 Loading) | layer rows of the duplicate titles multiplied on every re-render → superseded |
| 2026-09-04 | zero-ROI launch session | 37 | first ROI 0.12 s, all 37 at 20.2 s (0.55 s/ROI) | — | exploratory run of the layer presets |
| 2026-09-04 | zero-ROI launch session, `js/playwright_percell_verify_setup.js` end-to-end | 37 | 37/37 at 48.2 s (1.3 s/ROI; the same files landed in 20.2 s two runs earlier) | `<bookmark-id>`: toolbar 4.1 s, ROI array 4.9 s, stable 6.0 s, all 37 Fully Loaded + gene layers 42 s | whole script 3 min 23 s: session 11 s, 3 under-layers 31 s, upload + census 56 s, bulk opacity + 3 gene groups 88 s, frame + bookmark 17 s; = the review bookmark of the original per-cell check |
| 2026-09-05 | zero-ROI launch session, same script + a fourth gene group (Mmp13+Mmp14+Pdgfrb, the per-cell septoclast axis), first ROI changed to the review order's first pick | 37 | 37/37 at 26.8 s | `<bookmark-id>`: fresh-load restore 15.8 s, 37 ROIs, no duplicate titles, 8 gene layers | four gene groups took 121 s of the 204 s run; a group is ~30 s (filter → tick per gene → name → Add → Done) |
| 2026-09-05 | same script + pinned group colours (HEX field `fill()`), t18-f192 RAW_PIXEL + Factor-drawer solo set 42/48/118/49/113/44/50/18/4 then hidden, F42x group (11 genes) replacing Mmp13+Mmp14+Pdgfrb, fresh-load restore check in a second page | 37 | 37/37 at 30.2 s | `<bookmark-id>`: restore 18.4 s, 37 ROIs, 16 gene layers with the pinned colours, RAW_PIXEL hidden, solo set NOT applied by the restore (FR-013) | 304 s end to end: under-layers incl. the solo set 55 s, upload + census 38 s, bulk opacity + 4 groups 185 s (the 11-gene group ≈ 80 s), frame + bookmark 7 s, restore check 19 s |

## Refinements requested (user, 2026-09-05, first pick of the 37-ROI review) — BUILT the same day (`<bookmark-id>`)
1. **Pin gene-group colours.** Groups take CartoScope's colour by insertion order, so adding the septoclast-axis group as a fourth row
   recoloured the three groups the reviewer knew from the earlier bookmark. The setup must set each group's colour explicitly (same gene set → same
   colour in every bookmark of a series). Built: `color` per gene group → Edit Layer → swatch → HEX field, `fill()` (typing char by char
   lands on `#000000`); asserted on the map paint; persists in the bookmark.
2. **Factor layer preselected, not hidden.** Load t18-f192 with a declared visible subset — septoclast F42, osteoclast F48 + F118, osteoblast F49,
   hypertrophic F113 (+ F44 / F50), sheath F18 + F4 — every other factor off, so the reviewer toggles the row between the molecule groups and the
   factor assignment (FR-006 is the deep-link form of the same wish). Built as `mode: 'RAW_PIXEL'` + `factorSubset` (the drawer's
   double-click solo set, bound through the ROW's own drawer button — the drawer's asset combobox re-targets a layer row) and saved hidden.
   CartoScope stores the set but does not apply it on restore (FR-013): the reviewer shows the row, opens the drawer from the row,
   double-clicks any tile twice. The drawer is a modal that `aria-hide`s the layer list while open — close it before the next layer.
3. **The "septoclast axis" group is mislabelled.** Mmp13 and Mmp14 are F118 core genes (shared with the osteoclasts) and Pdgfrb is the F42 gene
   panel E removes; the group shows two dots on the first pick and isolates no septoclast signal. Candidate replacement = the discriminant's
   F42x set. Built with the frozen core (`sweep/core_members.tsv`, F42 minus Pdgfrb: Abcc9 Gjc1 Gucy1a1 Heyl Itga1 Kcnj8 Mcam Notch3 S1pr3
   Trpc3 Vstm4) in green `#66FF66`; the user may still swap the MMP pair back in.

## Alias upload into a review bookmark (validated 2026-09-06)

The annotation of record (the alias table to upload) can be pushed into a bookmark session so the
reviewer sees the current names: `js/playwright_alias_upload.js`. Facts that make it safe and that the script encodes:

- **Aliases are per-factor-asset session state, persisted only by a bookmark save** (`docs/appsync_findings.md`: the bookmark write carries
  `alias` / `alias_source` per asset). An upload never changes what other viewers see; the old bookmark is untouched; the new URL supersedes it.
- On a **restored** session the layer row's own "display this factor asset in the factor drawer" button binds the drawer only after the row is
  **shown** (a hidden row's button is inert; the drawer stays on the last asset). Bind, act, then hide the row again.
- Factor drawer ▸ **Alias** menu: `Reset to Curated Alias` (disabled until an upload), `Upload Alias`, `Export Alias`, `Clear Alias`
  (Export/Clear disabled on assets without an alias file, e.g. the Xenium Ranger layers). Export first = the backup (the runner saves downloads
  into `.playwright-mcp/`). Upload opens a real file chooser (`accept=".tsv,text/tab-separated-values"`, single file); under the Playwright MCP
  it is intercepted — feed it with `browser_file_upload({ paths })`, then verify in a new `run_code` call: the drawer's Overview grid
  (`_cartoFiber.gridApi('factorOverview')`, 192 rows, `alias` column) must equal the file for every index before the bookmark is saved.
- One alias file serves every decode of the same model (identical factor numbering); upload it to each t18-f192 layer in turn.

**How to drive it under the MCP runner (validated end to end 2026-09-14, bookmark `<bookmark-id>` → a new bookmark; the 2026-09-06 run had been three
hand-driven legs, which a Codex review caught).** The script is one file that keeps its place in `window.__aliasUpload` on the page
and does the next step on every call — five tool calls for two layers:
1. `browser_run_code_unsafe({ filename })` — restores the bookmark, shows/binds layer 1, exports the backup, clicks Upload Alias; the call
   returns with **"Modal state: File chooser"** (its return value is not shown — the state was saved to the page before the click).
2. `browser_file_upload({ paths: [aliasFile] })`.
3. `browser_run_code_unsafe` again — verifies layer 1 (192/192), hides its row, does layer 2's leg up to the chooser.
4. `browser_file_upload` again.
5. `browser_run_code_unsafe` again — verifies layer 2, saves the unlisted bookmark, re-opens it on a second page and reads both grids
   against the file; returns the report (URL, timings, per-layer before/after, the fresh-load check). A further call returns the same report
   (and redoes only the fresh-load check if it had failed); reload the page to start over.
Facts the file encodes so the calls do not have to: the runner reads files only under its allowed roots (this repo is outside them — copy
the file to your project's `.playwright-mcp/` and run it from there); every click on a layer row is polled for its effect and re-clicked
once (the list re-renders after a Hide/Show and a click on a stale element is lost — the second layer's Show click was lost that way on the
first runner-driven run); after an upload the factor drawer is **docked** (no backdrop, Escape does nothing) and closes only through the
toolbar's "Toggle Factor drawer" button, though binding another layer works with it open; **the bookmark Save button is disabled unless the
browser is signed in to CartoScope** (guest Cognito identity → greyed bookmark icon; sign in through the account icon's "Login with Google"
in the same profile, which round-trips without a prompt when the Google session exists) — the script refuses with that message rather than
timing out on the disabled button.
