---
name: cartoscope-bookmark
description: >
  Save, restore, or initialize a CartoScope session from a bookmark, over the
  cartoagent-lite js/ modules and a Playwright-driven tab. Three modes: (A) Save —
  create a bookmark preserving the current view, layers and ROIs; (B) Restore —
  navigate to a saved bookmark mid-session; (C) Initialize — session start from a
  bookmark URL with the full readiness checklist (dataset loaded, factor layer
  present and visible, ROI panel layer selected, reference ROI SGE-preloaded).
  Run Mode C before cartoscope-annotate-roi. Trigger phrases:
  "/cartoscope-bookmark", "save bookmark", "restore bookmark", "load bookmark",
  "initialize cartoscope", "set up cartoscope", "load this bookmark".
  Requires a CartoScope browser tab via Playwright MCP.
---

<!-- provenance: merged + rewritten thin 2026-08-10 from earlier analysis code by the same author (not distributed).
     Four files -> one; all JS bodies replaced by <=5-line
     glue over js/cartoscope_{ui,flows}.js; ledger path and dataset values
     parameterized (DESIGN §3/§5). -->

# CartoScope Bookmark — save, restore, initialize

> **Paths.** `cartoagent_lite/`, `js/`, `scripts/`, `docs/`, `runbooks/` and `skills/` below are relative to the
> cartoagent-lite root: `${CLAUDE_PLUGIN_ROOT}` when this skill is loaded from the installed plugin, the
> repository root in a checkout. Run modules as `python3 "${CLAUDE_PLUGIN_ROOT}/cartoagent_lite/<module>.py"`;
> in a checkout, first `export CLAUDE_PLUGIN_ROOT="$(git rev-parse --show-toplevel)"`.

Bookmarks are CartoScope's only session persistence. They capture view, zoom,
rotation, layers, ROIs and the factor model. They do **not** capture drawn-but-
uncreated polygons, and they do **not** capture ROI renames.

| Mode | Trigger |
|---|---|
| **A: Save** | "save bookmark", "back this up", after any upload/burst-draw/rename |
| **B: Restore** | "restore/load bookmark" mid-session |
| **C: Initialize** | session start, "set up CartoScope", a bookmark URL arrives |

Default: a bookmark URL at session start → Mode C. If ambiguous, ask.

## The ledger (parameterized — this repo hardcodes no path)

Every bookmark goes in the user's project bookmark ledger, **with its full
URL**. A bookmark without a URL is useless. Resolve `<ledger>` once per session
from the project (it names the file; a common choice is a TSV under the project's
`data/`) and use it for the rest of the session.

Suggested columns: `bookmark_id, title, description, date, session, url`.
Suggested titles: `pre-session{N}`, `pre-annotation-{date}`, `post-{N}rois-{date}`.

```bash
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ID" "$TITLE" "$DESC" "$DATE" "$SESSION" "$URL" >> "$LEDGER"
```

## Session setup (Modes B and C)

Resolve the dataset from the catalogs registry (`data/catalogs.json` or the
project's overlay): `catalog_id`, `zoom`, and the factor-set / decode name used
as the layer (`<factor-set>` below). Inject with Playwright `addScriptTag`:
`js/cartoscope_fiber.js` → `js/cartoscope_ui.js` → `js/cartoscope_roi_io.js` →
`js/cartoscope_flows.js`, then

```javascript
() => { window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }; return 'set'; }
```

Re-inject after every navigation — script tags do not survive a page load.
Harness quirks (3 KB evaluate limit, 400 K result spill) are documented once in
`skills/cartoscope-roi-geojson/SKILL.md`.

## Mode A: Save

1. Click the bookmark button — tooltip *"Save and share current work (view,
   layers)."* This one is safe to click through Playwright by accessible name.
2. Fill the dialog with **real Playwright `browser_type`, not JS**. The
   description field does not respond to React synthetic events, so
   `_cartoUi.setReactInput` (fine for ROI names) does **not** work here:
   - click the **Bookmark Title** textbox → type the title
   - click the **Description** textbox → type a one-line state description
   - confirm **Unlisted** is selected — never create public bookmarks unless the
     user explicitly asks
   - click **Create**
   Both title and description are required; Create fails silently if either is
   empty.
3. **Capture the URL — mandatory, never skip.** Format
   `https://<host>/dataset?bookmark={UUID}`. On success CartoScope alerts
   "Bookmark created successfully! URL copied to clipboard". In order of
   preference: ask the user to paste the clipboard immediately; read the
   clipboard via Playwright if available; recover the UUID from the network log.
4. Append the row to `<ledger>` and report title + URL + "unlisted" to the user.

## Mode B: Restore

1. Find the bookmark in `<ledger>` (if the user names a title/date, match it; if
   ambiguous, list candidates and ask).
2. `browser_navigate` to the URL.
3. **Wait — do not judge the first snapshot.** Large bookmarks (hundreds of ROIs
   plus factor layers) take 10-30 s+; `navigate` returns long before the dataset
   is ready, and until then the page shows an empty Dataset ID and `--` zoom. A
   404 for the bookmark URL in the console during loading is a **red herring**.
   Poll instead of screenshotting:

   ```javascript
   () => window._cartoUi
     .waitFullyLoaded({ text: '<catalog-id>', contains: true, loadedTimeoutMs: 60000 })
     .then(r => JSON.stringify(r))
   ```

4. Report the restored state. **ROI renames are gone** — titles revert to their
   stored values; re-map them from the project's ROI name map, or re-apply with
   `_cartoRoiIo.renameRois` (open the Manage tab first —
   `_cartoFlows.ensureRoiPanel({ tab: 'Manage' })`; it will not navigate there itself)
   and save a fresh bookmark.

## Mode C: Initialize

Mode B's steps 1-3, then the readiness checklist. One call covers most of it and
applies only two idempotent fixes (open the ROI drawer if closed; select the ROI
panel's factor layer if unset), reporting both:

```javascript
() => window._cartoFlows
  .prepareSession({ layerName: '<factor-set>' })
  .then(r => JSON.stringify(r))
```

### Readiness checklist — 8 items, and what answers each

| # | Item | Answered by |
|---|---|---|
| 1 | Dataset loaded (title shows, zoom is not `--`) | Mode B step 3 poll + `mapReady` |
| 2 | ROIs present | `roiCount > 0` |
| 3 | Factor layer row exists in the sidebar | `layerRowPresent` |
| 4 | That row is on the right factor model | `layerModelMatches` |
| 5 | Factor layer **visible** (eye ON) | **not machine-readable** — look for factor dots on the map in your one orientation screenshot; flip with `_cartoUi.toggleLayerEye('Factor View')` |
| 6 | ROI panel open | `roiPanelOpened` |
| 7 | ROI panel's own "Select layer" set to the factor set | `panelLayerStatus` (`placeholder-not-found` = already set) |
| 8 | Reference ROI SGE-preloaded | the preload call below |

Item 3 failing means the layer was never added: use the sidebar's **Load Layers →
Factor Set Layer**, then re-check item 4 and switch the model dropdown if needed.
Item 7 is separate from item 3/4 — the ROI panel's Factor View has its own layer
picker that defaults to empty every session; unset, Factor View returns
"Please select a factor layer to view" instead of data.

### Item 8: preload a reference ROI (do this at init, not later)

CartoScope computes an ROI's SGE only when that ROI is viewed in the single-ROI
tab. Compare > Conditional entered without it returns an empty grid **for the
whole session** (only a page reload recovers). Load one reference ROI now — it
stays cached, so later annotations only preload their own target:

```javascript
() => window._cartoFlows
  .preloadRoiSge(['<reference-roi>'], {})
  .then(r => JSON.stringify(r))
```

Pick any ROI (the first enumerated one is fine — `_cartoFlows.listRoiTitles({})`)
and **record its name**: it is the fixed `roi2` for every Conditional extraction
this session.

### Report and log

Report: dataset loaded, ROI count, factor layer present/visible/model, panel
layer set, reference ROI + its load status, and a single **ready: yes/no**. Log
the bookmark to `<ledger>` if it is not already there.

## Gotchas

| Symptom | Cause | Fix |
|---|---|---|
| Page looks empty right after navigating | dataset still loading (10-30 s+) | poll (Mode B step 3); do not conclude the bookmark is stale |
| 404 for the bookmark URL in the console | expected during load | ignore it |
| Description won't fill via JS | that field ignores React synthetic events | use Playwright `browser_type` |
| Create does nothing | title or description empty | both are required |
| Bookmark fails to load after 60 s+ | network/server, not expiry — the original analysis found bookmark IDs persistent | retry; if the project's notes say IDs expired, trust the project and ask for a current URL |
| Bookmark URL fails on a different CartoScope host | **bookmarks do not transfer across domains** (e.g. test → sandbox) | load the dataset directly on that host instead |
| ROIs came back with generic names | renames are session-only | re-map from the project's name map |
| Factor View empty after a clean init | item 7 (panel layer) or item 5 (eye) | re-run `prepareSession`; check the map for factor dots |

## Limitations

- **Restore IS available headlessly** for the ROI geometry a bookmark carries:
  `python3 "${CLAUDE_PLUGIN_ROOT}"/cartoagent_lite/appsync.py <bookmark-id>` reads it as a Cognito guest over
  SigV4 — no browser, no login — and was measured 582/582 ROIs float-for-float
  identical to the payload the frontend itself sent (`docs/appsync_findings.md`).
  It needs `CARTOAGENT_LITE_APPSYNC_ENDPOINT` + `CARTOAGENT_LITE_COGNITO_IDENTITY_POOL`, or an
  untracked `local/appsync.json` carrying both (see the module docstring).
  Use it whenever you only need the geometry; the browser is for actually *viewing*
  the restored session, and live un-bookmarked ROIs still exist only in the page.
  Its Feature `properties` are `title` / `name` / `color` only — no `status`, which
  the browser path (`_cartoRoiIo.downloadRoisGeojson`) does carry.
  ⚠ Not promoted: `docs/appsync_graphql.md` gate item 4 (maintainer sign-off) is open.
- **Create stays browser-bound.** The mutation shapes are captured
  (`docs/appsync_findings.md`) but writes need a User Pool JWT and are gated on the
  same item 4, so nothing headless is implemented.
- Per-function live-validation status for the flows used here is in
  `docs/COMPAT.md` §3 — check the row for the flow you call, and flip it on first
  live use.
