# CartoScope Bookmark files: the cartoagent-lite scripts

No install is needed: the steps are one script run with `python3` (standard library only). It writes plain files
and keeps no record of how a result was made, no cache and nothing else.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/bookmark_file.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/bookmark_file.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/bookmark_file.py" <subcommand> --help` lists every option of a step.

The site is https://test.cartoscope.app; to use another, set `CARTOAGENT_LITE_CARTOSCOPE_SITE` or pass `--site`.

## Write

```bash
python3 "$LITE/cartoagent_lite/bookmark_file.py" write view.bookmark.yaml
python3 "$LITE/cartoagent_lite/bookmark_file.py" write view.bookmark.yaml -o out/view.bookmark.json
```

The default output is the settings file's name with `.bookmark.json`, beside it. It prints one line per layer, one
per ROI (title, colour, parts, area), the view, each note, then `wrote OUT (N bytes, sha256 ...)`.
`--catalog-dir DIR` reads the Dataset's files from a local copy of its folder (the links in the file are still built
from the address). The settings keys are in [settings.md](settings.md); a worked example is
`$LITE/data/examples/igan_infiltrates.bookmark.yaml`. For regions found by detection, the detect step of the skill
`define-regions` writes this settings file beside the ROI files when asked (its commands page names the option).

## Check

```bash
python3 "$LITE/cartoagent_lite/bookmark_file.py" check view.bookmark.json --settings view.bookmark.yaml
python3 "$LITE/cartoagent_lite/bookmark_file.py" check downloaded.json --catalog s3://<bucket>/<path>/catalog.yaml \
    --rois rois/a.geojson rois/b.geojson --names <model>=names.tsv --report out/downloaded
```

Each row is printed as `differs: <sentence>`, `refused: <sentence>` or `note: <sentence>`, then one closing line:
"The Bookmark matches the analysis." or "The Bookmark differs from the analysis in N place(s)." `--report PREFIX`
also writes `PREFIX.check.tsv` (columns severity, check, layer, item, bookmark, analysis, sentence). `--tol-um`
sets how far two ROI coordinates may differ and still be equal (default 0.001 µm). `--colors <model>=colors.tsv`
gives the colours the analysis uses. With `--settings` the ROI files, names and colours come from the settings.

## Read

```bash
python3 "$LITE/cartoagent_lite/bookmark_file.py" read downloaded.json -o back/session
```

Writes `back/session.settings.yaml`, `back/session.rois.geojson` (every ROI, the file the settings name),
`back/session.roi.<title>.geojson` (one CartoScope ROI file per ROI, the form an ROI upload takes),
`back/session.<model>.colors.tsv` and, when names were typed or uploaded in CartoScope,
`back/session.<model>.names.tsv`, `back/session.extra.json` (what settings cannot express) and
`back/session.read.txt` (one sentence per group kept aside). `write` of the settings file gives the same layers, ROIs
and view; run `check` on the result.

## Draw as a still picture

A Bookmark can be drawn as a still image with no browser: `$LITE/cartoagent_lite/overlay.py` takes a Bookmark file
or its settings file and draws its layers, colours, ROIs and view. It writes a figure and a caption file that
lists what the picture does not show (rotation, a gene group). The skill `spatial-maps` (`reference/lite.md`,
section 4, "The view of a Bookmark") has the command.

## Exit codes

`0` done, or the check found no difference (notes allowed); `1` the check found a `differs` or `refused` row; `2`
wrong usage, an input the user can fix (the sentence on stderr after `error: `), or a file that could not be read
over the network (run it again).

## Start a session from a Bookmark file (Playwright, no sign-in)

The Playwright runner reads files only under `.playwright-mcp/` of the folder it runs in, so write the script there:

```bash
python3 "$LITE/cartoagent_lite/bookmark_file.py" script upload view.bookmark.json --out-dir .playwright-mcp/bookmark
```

It copies the Bookmark file and `cartoscope_fiber.js`, `cartoscope_ui.js` into that folder and writes
`bookmark_upload.js`; run it with `browser_run_code_unsafe({ filename: ".playwright-mcp/bookmark/bookmark_upload.js" })`.
It opens `<site>/datasets` (in the current tab when that tab is empty, else in a new tab), clicks **Bookmark**
("Upload an offline bookmark file"), chooses the file, stops with the page's words if CartoScope refuses the file,
then **Preview** and **Open bookmark**, waits until the Dataset is loaded and the ROIs, the layers and the view of
the file are there (they arrive some seconds after the page counts as loaded; it waits up to 30 s), and returns
`{ok, tab, url, preview, toasts, found, expect}`: `found` is what came up (ROI count and titles, background, gene
and factor layers on the map, centre and zoom), `expect` what the file asks for, `tab` which tab holds the session
(when it is a new tab, select it with `browser_tabs` before the next step). `ok` is false when a toast says layers
or the view were not restored, the ROI count differs, a gene or factor layer is missing, or the view is off.

Then, for an ROI-level workflow (the annotate-roi skill), go through the readiness checklist in that tab. Inject
`js/cartoscope_fiber.js` → `js/cartoscope_ui.js` → `js/cartoscope_roi_io.js` → `js/cartoscope_flows.js` with
`addScriptTag` (again after every page load), set
`window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }`, then:

```javascript
() => window._cartoFlows
  .prepareSession({ layerName: '<factor-set>' })
  .then(r => JSON.stringify(r))
```

| # | Item | Answered by |
|---|---|---|
| 1 | Dataset loaded (title shows, zoom is not `--`) | the upload script's `loaded` + `mapReady` |
| 2 | ROIs present | `roiCount > 0` |
| 3 | Factor layer row exists in the sidebar | `layerRowPresent` |
| 4 | That row is on the right factor model | `layerModelMatches` |
| 5 | Factor layer **visible** (eye ON) | not machine-readable: look for factor colours on the map in one screenshot; flip with `_cartoUi.toggleLayerEye('Factor View')` |
| 6 | ROI panel open | `roiPanelOpened` |
| 7 | ROI panel's own "Select layer" set to the factor set | `panelLayerStatus` (`placeholder-not-found` = already set) |
| 8 | Reference ROI SGE-preloaded | `_cartoFlows.preloadRoiSge(['<reference-roi>'], {})` |

Item 8: CartoScope computes an ROI's SGE only when the ROI is viewed in the single-ROI tab, and Compare > Conditional
entered without it returns an empty grid for the whole session. Preload one reference ROI at the start and record
its title: it is the fixed `roi2` of every Conditional extraction of the session. Report the checklist and one
**ready: yes/no**.

## Save the session as a Bookmark file (Playwright, no sign-in)

```bash
python3 "$LITE/cartoagent_lite/bookmark_file.py" script download --out-dir .playwright-mcp/bookmark \
    --save-as session.bookmark.json --title "<title>" --description "<one line>"
```

Run `bookmark_download.js` in the tab that holds the session. It clicks **Save and share current work**, types the
title and description (real typing: the fields ignore values set from a script; CartoScope downloads nothing
without a description, so the title is typed there when `--description` is left out), clicks **Download** and saves
the file to `--save-as` (relative: in `--out-dir`). When no file comes it stops with the page's own message. It stops when the session has no layer ("No layers available"), and
it never clicks Create: when the dialog offers a choice of type (a signed-in browser; that form of the dialog has
not been seen yet) it picks Offline and goes on only if a Download button is there. Then run `check` on the file.

## Signed-in: online Bookmarks

Only when the user asks for a link, in the user's own signed-in browser; never sign in for the user, and save each
online Bookmark only after the user approved its title and description.

- **Save**: click **Save and share current work**, type the **Bookmark Title** and **Description** with real
  typing (both are required; Create does nothing if either is empty), keep **Unlisted** (always Unlisted, never
  Public), click **Create**. CartoScope copies the link to the clipboard ("Bookmark created successfully! URL
  copied to clipboard"): ask the user to paste it, read the clipboard, or find the id in the network log. Record
  each link with its title, description and date in the project's own list of bookmarks (the project names the
  file; a common choice is a TSV with the columns `bookmark_id, title, description, date, session, url`).
- **Restore**: navigate to the link (`<site>/dataset?bookmark=<id>`) and wait, do not judge the first snapshot:
  large Bookmarks take 10 to 30 s, and a 404 for the bookmark link in the console during loading is expected. Poll
  with `window._cartoUi.waitFullyLoaded({ text: '<catalog-id>', contains: true, loadedTimeoutMs: 60000 })`.
- What a restore keeps: an online Bookmark restore was seen to lose ROI renames (re-apply them with
  `_cartoRoiIo.renameRois` in the Manage tab); a Bookmark file keeps them. Whether an online restore keeps rotation
  was not measured on the test site; a file restore does not keep it.
- Online Bookmarks do not move between CartoScope sites (test, main, sandbox): load the Dataset on that site, or
  open the Bookmark file there.
- Reading an online Bookmark with no browser: `$LITE/cartoagent_lite/appsync.py <bookmark-id>` reads its ROI geometry
  as a guest (it needs `CARTOAGENT_LITE_APPSYNC_ENDPOINT` and `CARTOAGENT_LITE_COGNITO_IDENTITY_POOL`; see the module
  and `$LITE/docs/appsync_findings.md`). Writing one with no browser is not possible: it needs a signed-in user.
