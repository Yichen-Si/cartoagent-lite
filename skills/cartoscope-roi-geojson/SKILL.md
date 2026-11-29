---
name: cartoscope-roi-geojson
description: >
  Download or upload CartoScope ROI geometry as GeoJSON, orchestrating the cartoagent-lite
  js/ modules over a Playwright-driven CartoScope tab. Two modes:
  (A) Download — extract every ROI polygon from the live session into a GeoJSON
  FeatureCollection; (B) Upload — bulk-load previously saved ROIs into a session via
  programmatic file-input injection. Trigger phrases: "/cartoscope-roi-geojson",
  "download geojson", "upload geojson", "export ROI geometries", "import ROIs",
  "get all ROI polygons", "bulk download geojson", "bulk upload ROIs",
  "restore ROIs from file", "export ROI shapes". Requires a CartoScope browser tab
  via Playwright MCP.
---

<!-- provenance: rewritten thin 2026-08-10 from earlier analysis code by the same author (not distributed).
     All JS bodies moved to js/cartoscope_{fiber,roi_io,ui}.js; this file is
     orchestration prose + <=5-line glue only (DESIGN §3/§4). -->

# CartoScope ROI GeoJSON — Download & Upload

> **Paths.** `cartoagent_lite/`, `js/`, `scripts/`, `docs/`, `runbooks/` and `skills/` below are relative to the
> cartoagent-lite root: `${CLAUDE_PLUGIN_ROOT}` when this skill is loaded from the installed plugin, the
> repository root in a checkout. Run modules as `python3 "${CLAUDE_PLUGIN_ROOT}/cartoagent_lite/<module>.py"`;
> in a checkout, first `export CLAUDE_PLUGIN_ROOT="$(git rev-parse --show-toplevel)"`.

Thin orchestration over the cartoagent-lite JS modules. Library semantics (traversal
guards, selectors, validation) live in `js/` — never inline them here.

## Session setup (both modes)

1. Resolve the dataset from the catalogs registry (`data/catalogs.json`, or the
   user's project overlay via `--catalogs` / `CARTOAGENT_LITE_CATALOGS`). You need
   `catalog_id` and `zoom`.
2. Inject the modules into the CartoScope tab, in this order (Playwright
   `addScriptTag` with a `path` under the cartoagent-lite checkout's `js/` directory):

   - `js/cartoscope_fiber.js`
   - `js/cartoscope_ui.js`
   - `js/cartoscope_roi_io.js`
   - `js/cartoscope_flows.js` — required for `ensureRoiPanel`, the precondition of
     `deleteRois` / `renameRois`

3. Declare the session's dataset (glue, one `browser_evaluate`):

   ```javascript
   () => { window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }; return 'set'; }
   ```

`uploadRois` and `downloadRoisGeojson` also take `catalogId` in their opts and throw
on any mismatch with `window._cartoCatalog` (double-entry check) — they address S3
objects and embed a dataset id. `deleteRois` / `renameRois` take **no** `catalogId`:
they act on whatever session is loaded. Re-inject the modules after any page reload —
script tags and window state do not survive navigation.

## Playwright-MCP harness quirks (authoritative statement — documented ONCE, here)

These are harness properties, not library behavior. Other skills reference this
section instead of restating it.

1. **`browser_evaluate` function bodies over ~3 KB fail** with
   `"Passed function is not well-serializable!"` (threshold is low — even ~5 ROIs
   of inline JSON). NEVER embed data literals in an evaluated function. Stage data
   by writing a JS file (`window._roiUploadData = [...];`) and injecting it with
   `addScriptTag({path})`; evaluated glue then references the window variable.
2. **Results over ~400 K characters spill to a temp file** instead of returning
   inline. This is desirable for large extractions — inline JSON cannot be
   reliably re-embedded in bash heredocs or Python strings — so downloads
   deliberately force the spill with `padTo: 410000` (the library appends a
   throwaway `_pad` field). Parse the temp file with the ONE recipe below; it
   handles both plain and double-encoded (JSON-string-in-JSON) results:

   ```python
   import json
   raw = json.load(open(TEMP_FILE_PATH))          # path reported by the tool result
   text = raw[0]['text']
   seg = text.split('### Result\n', 1)[1].split('\n### ')[0].strip()
   val = json.loads(seg)
   if isinstance(val, str):                       # double-encoded variant
       val = json.loads(val)
   val.pop('_pad', None)                          # drop the padding field
   ```

3. If a result unexpectedly comes back inline anyway, save it to a file
   immediately — never paste large JSON through shell heredocs.

## Mode A: Download

**Prerequisites**: CartoScope tab with the dataset and ROIs loaded (bookmark or
drawn this session). The ROI panel does NOT need to be open — extraction reads
React state directly.

1. Session setup (above), then one `browser_evaluate` of glue:

   ```javascript
   () => window._cartoRoiIo
     .downloadRoisGeojson({ catalogId: '<catalog-id>', padTo: 410000 })
     .then(fc => JSON.stringify(fc))
   ```

2. Parse the temp file with the recipe above → a GeoJSON FeatureCollection.
   Feature properties: `id`, `title`, `color`, `status`. Coordinates are map
   spatial units (µm), NOT lon/lat.
3. Save with `json.dump` to the project's GeoJSON path. When accumulating across
   several bookmarks, skip features whose per-ROI file already exists (dedupe by
   title) rather than re-saving.
4. Enrichment (biological name maps etc.) is consumer-project logic — join on
   `properties.title` after download; not part of this skill.

**Failure modes**: `findShapeArray` throws "no shape array" when ROIs are not
loaded yet (wait for the map, retry) and throws on MULTIPLE candidate arrays
rather than guessing — follow the error's guidance (tighten `predicate` /
`minLength`) if the build changed.

## Mode B: Upload

**Prerequisites**: CartoScope tab with the CORRECT dataset fully loaded (title
and zoom visible — a bookmark is not required, but a half-loaded page fails with
"Invalid dataset"); a session WITHOUT duplicate ROI titles —
`window._cartoRoiIo.duplicateTitles()` must return `{}` (this build restores
bookmarked ROIs as `roi-bookmark-<title>`, so same-titled ROIs share a React key
and every upload multiplies their layer rows; COMPAT §1 ★★★, feedback FR-011) — the
zero-ROI launch URL ("Copy link to launch dataset", confirm **Load**) is the clean
base; ROI panel open (top-nav "ROI") with the toolbar's **Upload** clicked once —
this build mounts the `.geojson` file input only then (`accept=".json,.geojson"`,
`multiple`); ROIs available as CartoScope-native single-ROI JSON (from
`cartoagent_lite/roi_convert.py` / `cartoagent_lite/percell_rois.py`, or previously saved
per-ROI files).

1. Convert if needed: FeatureCollection → native per-ROI objects with
   `cartoagent_lite/roi_convert.py` (fields: `catalogId`, `expectedLoadingOption`,
   `zoomLevel`, `title`, `color`, nested `geometry`). Take `catalogId`/`zoomLevel`
   from the registry — never hand-type them.
2. Stage the payload (quirk #1): write a staging file from Python —

   ```python
   import json
   with open(STAGE_JS_PATH, 'w') as f:
       f.write('window._roiUploadData = ' + json.dumps(native_rois) + ';')
   ```

   then `addScriptTag({ path: STAGE_JS_PATH })`.
3. **Primary path (validated 2026-09-04): hand the per-ROI files to the input in
   ONE call** from Playwright (`browser_run_code_unsafe`; the files must live where
   Playwright may read, e.g. the project's `.playwright-mcp/`):

   ```javascript
   async (page) => {
     await page.locator('input[type="file"][accept*=".geojson"]').setInputFiles([...paths]);
     await page.waitForFunction(n => window._cartoFiber.findShapeArray().length >= n, paths.length, { timeout: 240000 });
   }
   ```

   37 files landed 37/37 in 20.2 s (0.55 s/ROI; the first ROI after 0.12 s), titles
   and colours preserved, unique `roi-<uuid>` ids. `runbooks/percell_roi_verification.md`
   step 4 wraps this in a one-shot session script (launch → layers → upload → bookmark).

   **Fallback (no `setInputFiles`, e.g. console-only sessions): the library's
   DataTransfer loop, one ROI per call**, indexing the staged array from the caller:

   ```javascript
   () => window._cartoRoiIo.uploadRois([window._roiUploadData[<i>]], { catalogId: '<catalog-id>' })
   ```

   Each call resolves for that single ROI with
   `{uploaded, attempted, errors, elapsedS, perRoiS}` — loop `<i>` in the caller
   and check the count as you go (see "Batching" below for why a batch call of the
   loop cannot be trusted). `uploadRois` rejects when the live session already holds
   duplicate titles (`opts.allowDuplicateTitles` overrides).
4. Verify the session count (glue):

   ```javascript
   () => window._cartoFiber.findShapeArray().length
   ```

5. **Download a Bookmark file** (skill `cartoscope-bookmark`; an online bookmark only
   when the user is signed in and asks for a link) — uploads are session state and are
   lost without one. To skip the browser for this step, write the Bookmark file from a
   settings file that lists the same ROI files.

### Batching, timing, and expectation-setting

- **Multi-file input (primary): ~0.55 s/ROI** measured 2026-09-04 (37 ROIs in
  20.2 s, all statuses `Loading` until someone presses "Load all ROI data"; the
  bookmark does not need that). Estimate `N × 0.6 s` and verify the fiber count
  once at the end.
- **DataTransfer loop (fallback): one ROI per `uploadRois` call.** Default dispatch
  interval 2.5 s (`opts.intervalMs`); actual throughput ~5 s/ROI because
  CartoScope's synchronous tile fetch + SGE computation runs in the change handler
  (50 ≈ 4 min, 100 ≈ 8 min). Batch mode of the loop is BROKEN on this build: the
  file input is CONSUMED by each upload, and a node queried ONCE feeds a detached
  input from the second file on — a 20-file call was measured landing **1** ROI
  while resolving `{uploaded: 20, errors: []}`. Loop in the caller, one ROI per
  call, and verify the fiber count between calls.
- Compare the measured rate against these expectations; if it deviates >20%,
  update this section.

## Also available in `_cartoRoiIo` — Manage-panel writes (NO catalogId)

Both drive the **shipped** Manage panel and verify against it before resolving. Both
take **no `catalogId`**, and both have a hard PRECONDITION: the ROI drawer's Manage
tab must already be open —

```javascript
await _cartoFlows.ensureRoiPanel({ tab: 'Manage' });   // requires js/cartoscope_flows.js
```

Neither function will open it: navigating the UI from inside a destructive call is how
you delete in the wrong session.

- `deleteRois(titles, opts)` — delete by EXACT title → `{deleted, notFound, confirmed}`.
  Resolves only once every requested title is gone from the panel AND the row count
  dropped by exactly the number selected. Rejects when no title matches (a silent no-op
  hides caller bugs); duplicate titles refuse rather than guess.
- `renameRois(pairs, opts)` — sequential rename `{from, to}` → `{results, summary}`;
  an unverified rename is reported as a FAILURE. Renames are session-only, so download a
  Bookmark file afterward (skill `cartoscope-bookmark`; it keeps renames).

## Gotchas (operational)

| Symptom | Cause | Fix |
|---------|-------|-----|
| "Mismatch dataset id from loaded ROI" | ROI `catalogId` ≠ loaded dataset — or the payload was an ARRAY (`catalogId` undefined on arrays) | Use registry `catalog_id`; one OBJECT per file. `uploadRois` pre-validates both and rejects before dispatching |
| catalogId mismatch thrown by the library | `opts.catalogId` ≠ `window._cartoCatalog.catalogId` | You are pointed at the wrong session or set the wrong catalog — resolve from the registry, re-run setup |
| "Invalid dataset" | Dataset not fully loaded when the handler ran | Wait until title + zoom show, then retry |
| "no input[type=file]..." error | ROI panel not open, or the toolbar's **Upload** not clicked yet (this build mounts the input on that click) | Click "ROI" in the top nav, then the ROI toolbar's Upload, retry |
| `uploadRois` rejects with "duplicate ROI titles" / layer rows multiply after an upload | The base session restored two ROIs with one title (`roi-bookmark-<title>` id collision, COMPAT §1 ★★★) | Start from the zero-ROI launch URL, or rename one of each pair in Manage and re-bookmark; `_cartoRoiIo.duplicateTitles()` shows the pairs |
| Upload silently does nothing | A generic file-input selector hit the alias-TSV input | Library pins `input[type="file"][accept*=".geojson"]` — do not override |
| Extraction returns 0 / throws no-match | ROIs not loaded yet, or bookmark switched mid-flow | Wait for load; re-extract after any bookmark switch |
| Renames vanish after restore | ROI titles are session-only | Re-apply via `renameRois`, then download a Bookmark file (skill `cartoscope-bookmark`), which keeps them |
| Uploaded ROIs have new internal ids | CartoScope assigns fresh `roi-{uuid}` on upload | Expected — identify ROIs by `title`, not id |

## Limitations

- Upload is one-ROI-per-FILE by design (one CartoScope-native object per file);
  the shipped Upload input takes many files at once (`multiple`), the library's
  DataTransfer fallback still feeds one file per call, per the batching note above.
- Uploaded ROIs are individual layers: this build creates NO group (the
  "Upload by group" dialog of `docs/sandbox_upload.md` did not ship in that form;
  feedback FR-004). A group is a title prefix (`cartoagent_lite.percell_rois build --group`)
  plus the layer-list search box.
