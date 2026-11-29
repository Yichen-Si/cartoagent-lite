---
name: cartoscope-burst-draw
description: >
  Rapidly create CartoScope ROIs by drawing: completing a polygon (deselecting
  it) registers it as a named, numbered ROI with no confirmation click, via the
  cartoagent-lite js/cartoscope_burst.js listener. Covers parameter setup, next-number
  detection, the burst session itself, and the affine post-correction workflow
  that removes burst-draw's systematic position drift (place reference ROIs →
  calibrate → correct offline → delete originals → re-upload). Trigger phrases:
  "/cartoscope-burst-draw", "burst draw", "rapid draw mode", "draw ROIs quickly",
  "auto-create ROIs as I draw", "stop burst draw", "post-correct burst draw",
  "correct shifted ROIs". Requires a CartoScope browser tab via Playwright MCP.
---

<!-- provenance: rewritten thin 2026-08-10 from earlier analysis code by the same author (not distributed).
     All JS bodies live in js/cartoscope_burst.js (+ _cartoFiber/_cartoRoiIo/
     _cartoFlows); this file is procedure prose + <=5-line glue. The original
     solved calibration constants are dataset OUTPUTS and sit in the clearly
     marked worked-example appendix (DESIGN §5 import rule / §8A appendix
     exemption), never in js/. -->

# CartoScope Burst Draw

> **Paths.** `cartoagent_lite/`, `js/`, `scripts/`, `docs/`, `runbooks/` and `skills/` below are relative to the
> cartoagent-lite root: `${CLAUDE_PLUGIN_ROOT}` when this skill is loaded from the installed plugin, the
> repository root in a checkout. Run modules as `python3 "${CLAUDE_PLUGIN_ROOT}/cartoagent_lite/<module>.py"`;
> in a checkout, first `export CLAUDE_PLUGIN_ROOT="$(git rev-parse --show-toplevel)"`.

Installs a `draw.selectionchange` listener on the map's Draw control. Each
polygon you finish and deselect is transformed to spatial coordinates, named
`prefix + zero-padded counter`, and uploaded as an ROI — no Create/Confirm clicks.

**Freehand drawing is inherently browser-bound** (DESIGN §2). Computed or
generated polygons are NOT drawn — build them headlessly and upload them
(`cartoagent_lite/roi_convert.py` + `skills/cartoscope-roi-geojson` Mode B).

## Session setup

1. Resolve the dataset from the catalogs registry: `catalog_id` and `zoom`.
2. Inject with Playwright `addScriptTag`, in this order:
   `js/cartoscope_fiber.js` → `js/cartoscope_ui.js` → `js/cartoscope_roi_io.js`
   → `js/cartoscope_burst.js` (and `js/cartoscope_flows.js` for enumeration).
3. Declare the dataset — `zoomLevel` is required here, every uploaded ROI is
   stamped with it:

   ```javascript
   () => { window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }; return 'set'; }
   ```

4. **Open the ROI panel and leave it open.** The `.geojson` file input exists in
   the DOM only while it is open; without it every upload fails on the FIRST
   polygon (`status().errors` is a **count**, so it goes above 0; `uninstall()`
   returns the array with the messages).

Harness quirks (3 KB evaluate limit, 400 K result spill and its parse recipe) are
documented once in `skills/cartoscope-roi-geojson/SKILL.md`.

## Parameters

| Parameter | Default | Notes |
|---|---|---|
| `prefix` | `ROI` | Combined with the counter → `ROI980`, `PrC001` |
| `nextNum` | detect (below) | Required by the library — there is no default |
| `color` | `#FF4444` | Hex or a CSS named color (both accepted); hex preferred |
| `max` | unlimited | Auto-uninstalls after N ROIs |
| `padWidth` | 3 | Zero-padding width |
| `cal` | **required** | `{scale, offX, offY}` — a dataset calibration OUTPUT, see below |

Confirm the parameters back to the user in one line before installing.

## Step 1 — next free ROI number (two sources, take the higher)

Never use only the browser: it sees just the ROIs in the currently loaded
bookmark, so numbers already used in other sessions get silently reused —
exactly the collision seen in the original analysis.

- **Source A — the user's project ROI name map (primary).** The project owns
  this file and its column/title convention; read it and take the max number for
  the prefix. This skill deliberately does not name the path.
- **Source B — the live session (secondary).** Titles from the fiber, parsed with
  the project's pattern:

  ```javascript
  () => window._cartoFlows.listRoiTitles({}).then(r => JSON.stringify(r))
  ```

`nextNum = max(A, B) + 1`. For a fresh prefix, `nextNum = 1` unless the user says
otherwise.

## Step 2 — install

```javascript
() => JSON.stringify(window._cartoBurst.install({
  catalogId: '<catalog-id>', cal: <cal>, nextNum: <n>,
  prefix: '<prefix>', color: '<color>', max: <max> }))
```

Then tell the user: the next name, the color, how to draw (`p` for the polygon
tool, click vertices, close the shape, click away to deselect → the ROI appears),
how to stop, and — importantly — to place **~5 reference ROIs** with the standard
Create button in a **different color**, spread across the burst region (not
clustered). Those are what Step 4 calibrates from.

Progress and stop:

```javascript
() => JSON.stringify(window._cartoBurst.status())
```

```javascript
() => JSON.stringify(window._cartoBurst.uninstall())
```

`uninstall()` reports the count and any per-ROI errors, and clears the canvas.
Re-installing after a Playwright reconnect: re-inject the modules (window state
dies with the connection), re-detect `nextNum` from source B, install again.

## Step 3 — why post-correction is needed

Burst-draw ROIs land with a **systematic, position-dependent offset** in both
axes. Standard Create stores the polygon's original lng/lat, so it has no drift;
burst-draw cannot, because upload-by-file forces a round trip through spatial
coordinates, and the linear lng/lat↔spatial approximation does not match
CartoScope's internal (Web-Mercator-like) transform. The mismatch grows with
distance from wherever the transform was calibrated, and is well modelled as a
first-order affine in position.

Model forms (the library's contract; no constants ship with it):

```
forward transform : spatial = (lnglat + off) / scale        # cal = {scale, offX, offY}
drift, per axis   : drift(sx, sy) = a + b_sx*sx + c_sy*sy   # least squares
correction        : corrected = spatial − drift(sx, sy)     # applied offline
```

`cal` and the two drift fits are **calibration outputs per dataset**, not library
constants. Once measured for a dataset they are reusable — the original analysis found two
calibrations 400 µm apart agreeing to 4+ significant figures, and validated the
correction to < 0.001 µm residual while extrapolating 200+ µm beyond the
reference points. Re-place reference ROIs to *verify* in a new region, and
re-calibrate from scratch for a new dataset.

**Time estimate — report it before starting.** Extract + correct + delete is
~1-2 min regardless of N. Re-upload is ~5 s/ROI wall clock (the dispatch interval
is 2.5 s; CartoScope's synchronous tile fetch + SGE computation adds the rest):
50 ≈ 4 min, 100 ≈ 8 min, 170 ≈ 14 min, 500 ≈ 42 min.

## Step 4 — post-correction workflow

### 4a. Calibrate (skip if you already have the dataset's fits)

Reference ROIs must have been created **in this browser session** with standard
Create — bookmark-restored ROIs render from a different MapLibre source and carry
no measurable drift. The default predicate matches CartoScope's auto-assigned
`#NNNNN` titles; pass `refPredicate` if the user named them.

Both calls are synchronous. Inspect the per-reference drift first (it names the
matched MapLibre source per reference, so a bad match is visible):

```javascript
() => JSON.stringify(window._cartoBurst.measureReferenceDrift({ cal: <cal> }))
```

then fit, in one call:

```javascript
() => JSON.stringify(window._cartoBurst.fitDriftAffine(
  window._cartoBurst.measureReferenceDrift({ cal: <cal> })))
```

Returns `{fitDx, fitDy, nRefs}`. Minimum 3 references (exactly determined); 5+
spanning the burst extent recommended. Collinear or coincident references throw
rather than returning silent NaNs.

### 4b. Extract the burst ROIs

Download the session's ROI geometry as GeoJSON with
`skills/cartoscope-roi-geojson` Mode A, then keep the features whose titles
belong to this burst run (prefix + number ≥ the run's start number). Their
coordinates are already spatial units.

### 4c. Apply the correction offline

Pure arithmetic on the vertices — no browser. Emit CartoScope-native single-ROI
objects (the `cartoagent_lite/roi_convert.py` field set: `catalogId`,
`expectedLoadingOption`, `zoomLevel`, `title`, `color`, nested `geometry`), taking
`catalogId`/`zoomLevel` from the registry:

```python
def correct(pt, fx, fy):                       # fx/fy = fitDx/fitDy from 4a
    sx, sy = pt[0], pt[1]
    return [sx - (fx['a'] + fx['b_sx']*sx + fx['c_sy']*sy),
            sy - (fy['a'] + fy['b_sx']*sx + fy['c_sy']*sy)]

def correct_geom(g, fx, fy):                   # Polygon or MultiPolygon
    depth3 = g['type'] == 'MultiPolygon'
    rings = g['coordinates'] if not depth3 else [r for p in g['coordinates'] for r in p]
    out = [[correct(pt, fx, fy) for pt in ring] for ring in rings]
    return {'type': 'MultiPolygon', 'coordinates': [out]}
```

(If a project ends up doing this more than once, promote it to `cartoagent_lite/`.)

### 4d. Delete the originals and the reference ROIs

Exact titles only — compute the list from 4b plus the reference titles:

`deleteRois` drives the shipped Manage panel: **no `catalogId`**, and the Manage tab
must already be open (it will not open it — navigating the UI from inside a
destructive call is how you delete in the wrong session). Requires
`js/cartoscope_flows.js`:

```javascript
() => _cartoFlows.ensureRoiPanel({ tab: 'Manage' })
  .then(() => window._cartoRoiIo.deleteRois([<titles>]))
  .then(r => JSON.stringify(r))      // → {deleted, notFound, confirmed}
```

It rejects if none of the titles match (a silent no-op would hide a mistake),
reports `notFound` for partial matches, and resolves only once the panel confirms
every title is gone.

### 4e. Re-upload the corrected ROIs

Stage the payload and run `_cartoRoiIo.uploadRois` exactly as in
`skills/cartoscope-roi-geojson` Mode B (staging file + `addScriptTag`) — **one ROI
per `uploadRois` call, batch calls false-succeed**. Batch mode is BROKEN on this
build: the file input is consumed per upload and the loop reuses a node queried
once per call, so a 20-file call was measured landing 1 ROI while resolving
`{uploaded: 20, errors: []}`. Loop in the caller, verify the count, then **download a
Bookmark file** (skill `cartoscope-bookmark`; an online bookmark only when the user is
signed in and asks for a link) — uploads are session state.

## Gotchas

| Symptom | Cause | Fix |
|---|---|---|
| First polygon uploads nothing, `status().errors` above 0 (it is a count — `uninstall()` returns the array) | ROI panel closed → no `.geojson` file input | reopen the ROI panel, re-install |
| "Mismatch dataset id from local computer" | array payload (`catalogId` is undefined on arrays) or wrong catalog | one OBJECT per file — `uploadRois` pre-validates both |
| `install` throws on `cal` | `{scale, offX, offY}` missing — there are no defaults by design | calibrate (4a) or reuse the dataset's known-good values |
| `install` throws on `zoomLevel` | `window._cartoCatalog.zoomLevel` unset | set it from the registry |
| `measureReferenceDrift` throws "no non-bookmark s-roi-* sources" | references came from a bookmark restore | re-create them with Create in this session |
| Nothing registers after a pause | Playwright reconnect dropped window state | re-inject modules, re-detect `nextNum`, re-install |
| A stale half-drawn polygon from last session | cleared by `install()` (`deleteAll`), and the lock swallows the resulting event | expected, safe |
| ROIs drift more the further from the reference cluster | references clustered instead of spanning | re-place spanning the whole burst extent |

## Limitations

- `js/cartoscope_burst.js` and the flows are
  `@status: consolidated-unvalidated` — flip the matching rows in
  `docs/COMPAT.md` §3 on first live use.
- Drift correction is only as good as the references' spatial span; the residual
  claim below is a measurement from the original analysis on one dataset, not a guarantee.

---

## Appendix — worked example (one dataset's solved constants)

**These are calibration OUTPUTS, not library constants.** They are reproduced
here, in this clearly separated appendix, under the DESIGN §5 worked-example rule
(and the §8A grep exemption for such appendices) so that a returning session on
the same dataset can skip 4a. Do not copy them into `js/`, and do not use them on
another dataset or after a catalog rebuild without re-verifying with fresh
reference ROIs.

Dataset: `xenium-prime-mouse-pup-ffpe-v2-20251221` (registry key `t18`, zoom 18).

```
cal   = { scale: 9.0e-6, offX: 0.000034, offY: 0.0002425 }
fitDx = { a: 3.7757,  b_sx: -0.001872,   c_sy:  0.0000002 }   # X drift ≈ f(sx)
fitDy = { a: 26.966,  b_sx: -0.0000004,  c_sy: -0.001874  }   # Y drift ≈ f(sy)
```

Provenance of the numbers: `cal` was calibrated near spatial Y ≈ 14400, X ≈ 2000;
the drift fits came from ~5 reference ROIs over spatial X ≈ 1600-1900,
Y ≈ 13400-13800, and reproduced 400 µm away to 4+ significant figures. Observed
raw drift magnitudes: X ≈ 0.3-0.8 µm, Y ≈ 1.1-1.7 µm. Residual after correction:
< 0.001 µm. The dataset's existing ROIs all use `zoomLevel: 18`.
