---
name: cartoscope-roi-geojson
description: >
  Get the ROIs of a live CartoScope session out as GeoJSON, put ROI files in, rename or delete ROIs, in a browser
  driven with Playwright; with the rules for the user's own browser. Use for "download the ROIs I drew", "upload
  these ROIs", "rename / delete ROIs", "open this in CartoScope", "Playwright", "Claude in Chrome".
---

<!-- This file is kept in cartoagent-lite (skills/cartoscope-roi-geojson/; lite/skills/cartoscope-roi-geojson/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# CartoScope ROIs in the browser: out, in, rename, delete

CartoScope keeps its state in one browser tab: the Dataset, the layers, the ROIs and the view. Nothing in that tab
is kept until it is saved as a Bookmark (skill `cartoscope-bookmark`). This skill gets the ROIs of the tab out as a
GeoJSON file, puts ROI files in, and renames or deletes ROIs, with small browser modules loaded into the page. The
modules hold the page logic (the React walk, the selectors, the checks); the steps below only call them.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page says which module files to load, how to find the Dataset's
id and zoom, how to read a large result, and which commands make or read the ROI files.

**Where it runs.** A browser on the user's machine with CartoScope open, driven with Playwright (an MCP server) or
Claude in Chrome. Not in a hosted session: it has no browser of the user's. Anything that needs no live session
(ROIs from a Bookmark file, composition, maps) is done without a browser.

## Rules for the user's browser

These are rules, not defaults. Say them to the user the first time you drive the browser in a session. Other
browser skills (`cartoscope-burst-draw`, `cartoscope-bookmark`) follow the same rules.

- Reads need no approval: opening a link or a Bookmark file, reading the page, reading ROIs, and downloading the
  ROIs as GeoJSON or the session as a Bookmark file.
- **Upload, rename, delete, burst draw and names upload are confirmed once per batch** (site, Dataset, count,
  titles). Show what will happen and the list of titles (or old and new names); wait for a yes, then run the whole
  batch. A new or changed batch is a new confirmation.
- **An online Bookmark is saved only when the user asks for a link, only after approving that one Bookmark, and is
  always Unlisted, never Public**. One approval is one save; never save in a loop or retry a save without asking
  (skill `cartoscope-bookmark`).
- **Never sign in for the user**, and never type, read or store credentials. When the browser tool keeps a
  profile of its own, the user signs in there once, themselves, if an online Bookmark is wanted.
- **Local data only through its public copy**; never serve local files to CartoScope. CartoScope opens only
  Datasets in a public bucket.
- Nothing leaves the machine except what CartoScope itself does in the user's tab. Downloads go to local files.

## Session setup

1. **Open the Dataset.** Its launch link opens a new session with no ROIs, through a dialog whose button is
   **Load**; a Bookmark link or a Bookmark file opens a saved session. A large Dataset takes 10 to 30 s or more:
   do not judge the first snapshot. A 404 for the Bookmark link in the console while it loads is expected.
2. **Load the browser modules** into the tab, in this order: fiber, ui, roi_io, flows (the commands page names the
   files). `flows` is needed for `ensureRoiPanel`, which rename and delete need. Load them again after every
   navigation or reload: script tags and page state do not survive it.
3. **Declare the Dataset** (one call):

   ```javascript
   () => { window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }; return 'set'; }
   ```

   `uploadRois` and `downloadRoisGeojson` also take `catalogId` and refuse to run when it differs from this: a check
   that you are in the session you think you are in. `deleteRois` and `renameRois` take no `catalogId`: they act on
   whatever session is open.

## Get ROIs out (a read)

The ROI drawer need not be open: the module reads the page state directly.

```javascript
() => window._cartoRoiIo
  .downloadRoisGeojson({ catalogId: '<catalog-id>', padTo: 410000 })
  .then(fc => JSON.stringify(fc))
```

The result is a GeoJSON FeatureCollection. `padTo: 410000` makes the result large enough that the browser tool
writes it to a file instead of returning it into the conversation; the commands page says how to read that file.
Feature properties: `id`, `title`, `color`, `status`. Coordinates are the Dataset's micrometres, not longitude and
latitude. Keep the file; join any names of your own on `properties.title`.

If it throws "no shape array", the ROIs are not loaded yet (wait and retry) or the session has none. It throws on
more than one candidate array rather than guess; follow the error's advice if the page changed.

## Put ROIs in (a batch: confirm once)

Before the upload:

- the right Dataset is fully loaded (its title and the zoom show): an upload into a half-loaded page fails with
  "Invalid dataset";
- the session has no duplicate ROI titles: `window._cartoRoiIo.duplicateTitles()` returns `{}`. A restored
  Bookmark keys ROIs by title, so two ROIs with one title share one key and every upload multiplies their layer
  rows. The launch link (no ROIs) is the clean base;
- the ROI drawer is open and its **Upload** button was clicked once: the file input exists only after that click;
- each ROI is its own file holding one CartoScope ROI object (`catalogId`, `expectedLoadingOption`, `zoomLevel`,
  `title`, `color`, `geometry`), never an array. Take `catalogId` and `zoomLevel` from the Dataset, never type them.
  The commands page names what writes these files.

Then:

1. **Confirm** the batch with the user: site, Dataset, count, titles.
2. **Upload all files in one call** (Playwright; the files must lie where the Playwright tool may read them):

   ```javascript
   async (page) => {
     await page.locator('input[type="file"][accept*=".geojson"]').setInputFiles([...paths]);
     await page.waitForFunction(n => window._cartoFiber.findShapeArray().length >= n, paths.length, { timeout: 240000 });
   }
   ```

   Measured: 37 files gave 37 ROIs in 20 s (about 0.6 s per ROI), titles and colours kept.
3. **No `setInputFiles`** (Claude in Chrome, or a console-only session): the user picks the files in the Upload
   dialog; or load the ROIs as a staged array (commands page) and upload **one ROI per call**, counting as you go:

   ```javascript
   () => window._cartoRoiIo.uploadRois([window._roiUploadData[<i>]], { catalogId: '<catalog-id>' })
   ```

   Each call resolves with `{uploaded, attempted, errors, elapsedS, perRoiS}`; about 5 s per ROI (50 ROIs, about
   4 min). Never pass several ROIs in one call: a 20-file call once landed 1 ROI while reporting 20.
4. **Check the count**:

   ```javascript
   () => window._cartoFiber.findShapeArray().length
   ```

5. **Keep it.** An upload is tab state only. Download the session as a Bookmark file (skill `cartoscope-bookmark`),
   or write the Bookmark file from a settings file that names the same ROI files, with no browser.

Uploaded ROIs get new internal ids (`roi-<uuid>`): identify them by title. There are no ROI groups: a group is a
title prefix (`<group>/<title>`), which the layer list's search box filters on. Keep the prefix short.

## Rename and delete (a batch: confirm once)

Both drive CartoScope's Manage panel, check their effect there, and refuse rather than guess (no title matches,
duplicate titles). Neither opens the panel itself (navigating from inside a destructive call is how you delete in
the wrong session), so open it first, in the same call. Exact titles only.

```javascript
() => window._cartoFlows.ensureRoiPanel({ tab: 'Manage' })
  .then(() => window._cartoRoiIo.renameRois([{ from: '<old>', to: '<new>' }]))
  .then(r => JSON.stringify(r))
```

- `renameRois(pairs)` renames in order and returns `{results, summary}`; a rename it cannot see in the panel is a
  failure.
- `deleteRois(['<title>', ...])` returns `{deleted, notFound, confirmed}`. It resolves only when every title is gone
  and the row count dropped by exactly that number; it rejects when no title matches.

Renames and deletions are tab state: download a Bookmark file afterwards (it keeps renames).

## Problems

| Symptom | Cause | Fix |
|---|---|---|
| "Mismatch dataset id from loaded ROI" | the file's `catalogId` is another Dataset's, or the file holds an array | write the files again for this Dataset; one object per file |
| `catalogId` mismatch thrown by the module | `window._cartoCatalog` names another Dataset than the call | you are in another session than you think: check the page, set `_cartoCatalog` again |
| "Invalid dataset" | the Dataset was not fully loaded | wait until the title and zoom show, then retry |
| no `input[type=file]` | the ROI drawer is closed, or Upload was not clicked | open the ROI drawer, click Upload, retry |
| "duplicate ROI titles", or layer rows multiply after an upload | the session restored two ROIs with one title | start from the launch link, or rename one of each pair; `duplicateTitles()` lists them |
| an upload silently does nothing | a generic file-input selector hit the names (alias) input | select the input by `accept*=".geojson"`, as above |
| the download returns nothing or throws | ROIs not loaded yet, or the session changed mid-way | wait for the load; download again after any change of session |
| renames gone after a restore | an online Bookmark restore was seen to lose renames | rename again, then download a Bookmark file, which keeps them |
| hundreds of `POST /log-error/` 404 in the console | CartoScope's own logging, one per tile of each ROI | not an ROI failure |

## Limits

- The modules depend on CartoScope's page internals, which are not an API. The commands page says where the
  checks of each function on a live site are recorded; record a first live use there.
- One ROI per file by design. The Upload input takes many files at once; the one-ROI-per-call route is the
  fallback.
