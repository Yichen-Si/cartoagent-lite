# CartoScope burst draw: the cartoagent-lite files

No install is needed: the burst module is a plain JavaScript file loaded into the CartoScope tab.

## Where the files are

Set `LITE` once to the cartoagent-lite folder, the one that holds `js/cartoscope_burst.js`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace).

```bash
LITE=<that folder>
test -f "$LITE/js/cartoscope_burst.js" || echo "LITE is not the cartoagent-lite folder"
```

Load with Playwright's `addScriptTag({ path })`, in this order: `$LITE/js/cartoscope_fiber.js`,
`$LITE/js/cartoscope_ui.js`, `$LITE/js/cartoscope_roi_io.js`, `$LITE/js/cartoscope_flows.js`, then
`$LITE/js/cartoscope_burst.js`. The Dataset's id and zoom, the limits of the Playwright tool and the ROI file
writers are in the commands page of skill `cartoscope-roi-geojson` (`reference/lite.md`).

## The calibration

This module turns longitude and latitude into micrometres with a linear transform,
`spatial = (lnglat + off) / scale`, and ships no constants: `cal = {scale, offX, offY}` is required by `install`
and by `measureReferenceDrift`, and `install` throws without it. The linear transform does not match CartoScope's
own (Web Mercator), so burst ROIs drift with the distance from where `cal` was measured: all six steps of the skill
are needed, unless the Dataset's fits are already known.

- **A Dataset with known values.** Use its `cal`, `fitDx` and `fitDy`, and check them with 3 fresh references in
  the new region (step 3).
- **A new Dataset.** Measure `cal` near the area to be drawn, then fit the drift (step 3).

A worked example of one Dataset's values, and how they were measured: `$LITE/docs/burst_draw_example.md`. Never
copy such values into `js/`.

## Where checks are recorded

`$LITE/docs/COMPAT.md`, section 3: the burst module and the flows are marked pending until a first live use; change
their rows then.
