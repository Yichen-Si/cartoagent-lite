# CartoScope ROIs in the browser: the cartoagent-lite files

No install is needed. The browser modules are plain JavaScript files loaded into the CartoScope tab; the ROI files
are written and read with `python3` (standard library only).

## Where the files are

Set `LITE` once to the cartoagent-lite folder, the one that holds `js/cartoscope_roi_io.js`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace).

```bash
LITE=<that folder>
test -f "$LITE/js/cartoscope_roi_io.js" || echo "LITE is not the cartoagent-lite folder"
```

## The browser modules

Load them with Playwright's `addScriptTag({ path })`, in this order:

| Module | File |
|---|---|
| fiber | `$LITE/js/cartoscope_fiber.js` |
| ui | `$LITE/js/cartoscope_ui.js` |
| roi_io | `$LITE/js/cartoscope_roi_io.js` |
| flows | `$LITE/js/cartoscope_flows.js` |
| burst (skill `cartoscope-burst-draw` only) | `$LITE/js/cartoscope_burst.js` |

What was checked on a live site, function by function, and the facts of the CartoScope build they were written
for: `$LITE/docs/COMPAT.md`. Record a first live use there.

## The Dataset's id and zoom

`catalogId` is the Dataset's id (CartoScope shows it under the title). `zoomLevel` is the `zoomLevel` (or `zoom`) of
the Dataset's `catalog.yaml`, else 18. For a Dataset in the registry, both are in `$LITE/data/catalogs.json`
(`catalog_id`, `zoom`); a project can add its own registry with `--catalogs FILE` or `CARTOAGENT_LITE_CATALOGS`.
Copy them from there, never type them by hand.

## Limits of the Playwright tool

These are properties of the tool that drives the browser, not of CartoScope.

1. **Evaluated code over about 3 KB fails** ("Passed function is not well-serializable!"), which is only a handful
   of ROIs of inline JSON. Never put data in an evaluated function. Write the data to a JS file and load it with
   `addScriptTag({ path })`; the evaluated call then names the window variable.
2. **A result over about 400,000 characters is written to a file** instead of being returned. The download step
   forces this on purpose (`padTo: 410000`) so that a large ROI set never passes through the conversation. Read the
   file with this recipe; it handles a plain and a double-encoded result:

   ```python
   import json
   raw = json.load(open(TEMP_FILE_PATH))          # the path the tool result names
   text = raw[0]['text']
   seg = text.split('### Result\n', 1)[1].split('\n### ')[0].strip()
   val = json.loads(seg)
   if isinstance(val, str):                       # double-encoded
       val = json.loads(val)
   val.pop('_pad', None)                          # drop the padding field
   json.dump(val, open('rois.geojson', 'w'))
   ```

3. If a large result comes back inline anyway, save it to a file at once; never paste it into a shell command.
4. Files given to `setInputFiles` or `addScriptTag` must lie where the tool may read them, usually
   `.playwright-mcp/` in the folder it was started in.
5. Script tags and `window` state do not survive a navigation or reload: load the modules and set
   `window._cartoCatalog` again.

Claude in Chrome cannot load local files into the page (no `addScriptTag({ path })`, no `setInputFiles`): the
user picks the ROI files in CartoScope's own Upload dialog.

## ROI files for an upload

One CartoScope ROI object per file, never an array. These write them:

- `python3 "$LITE/cartoagent_lite/regions.py" detect ...`: regions found by detection (skill `define-regions`);
- `python3 "$LITE/cartoagent_lite/percell_rois.py" build ...`: one ROI per selected cell, with a review sheet;
- `python3 "$LITE/cartoagent_lite/roi_convert.py" --tsv ... --outdir ...`: polygons of a polygon table
  (`pmtiles_read.py polygons`).

For the one-ROI-per-call route, stage the objects as a window variable from Python, then load the file with
`addScriptTag({ path })`:

```python
import json
with open(STAGE_JS_PATH, 'w') as f:
    f.write('window._roiUploadData = ' + json.dumps(native_rois) + ';')
```

A whole review session in one script (launch, layers, upload, Bookmark): `$LITE/runbooks/percell_roi_verification.md`,
step 4.
