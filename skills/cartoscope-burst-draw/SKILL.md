---
name: cartoscope-burst-draw
description: >
  Let the user draw many ROIs in CartoScope quickly: each finished polygon becomes a named, numbered ROI with no
  Create click; check the positions with reference ROIs. Use for "burst draw", "draw ROIs quickly", "auto-create
  ROIs as I draw", "stop burst draw", "correct shifted ROIs".
---

<!-- This file is kept in cartoagent-lite (skills/cartoscope-burst-draw/; lite/skills/cartoscope-burst-draw/ in a
     cartoagent checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# CartoScope burst draw

A batch change: confirm prefix, first number, colour and maximum count once; rules in skill `cartoscope-roi-geojson`.

Burst draw listens to the map's drawing tool. Each polygon the user finishes and deselects is turned into the
Dataset's micrometres, named `prefix + zero-padded number` (`ROI001`, `GL017`) and uploaded as an ROI, with no
Create or Confirm click. It is for many hand-drawn regions in a row, for example cells that segmentation missed in
dense tissue. Polygons a program can compute (cells, detected structures, hexagon labels) are never drawn: write
them as ROI files and upload them (skill `cartoscope-roi-geojson`).

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page says which module files to load, whether the module needs a
calibration (`cal`), and which steps it can skip.

**Where it runs.** A browser on the user's machine with CartoScope open, driven with Playwright or
Claude in Chrome. Freehand drawing needs the user's own browser; nothing of it runs in a hosted session.

## Session setup

1. Session setup as in skill `cartoscope-roi-geojson`, with the burst module loaded last, after fiber, ui,
   roi_io and flows.
2. Declare the Dataset; `zoomLevel` is required here, because every uploaded ROI is stamped with it:

   ```javascript
   () => { window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }; return 'set'; }
   ```

3. **Open the ROI drawer, click Upload once, and leave the drawer open.** The file input the uploads use exists
   only then; with the drawer closed every polygon fails (`status().errors` goes above 0).

## Parameters

| Parameter | Default | Notes |
|---|---|---|
| `prefix` | `ROI` | with the number: `ROI980`, `PrC001` |
| `nextNum` | none | the first number; read it as in step 1 |
| `color` | `#FF4444` | hex preferred; a CSS colour name also works |
| `max` | no limit | stops by itself after this many ROIs |
| `padWidth` | 3 | zero-padding of the number |
| `cal` | see the commands page | `{scale, offX, offY}`: a linear calibration measured on one Dataset, never a constant |

Confirm the parameters with the user in one line before installing.

## Step 1: the next free number

Take the larger of two sources; never the browser alone, which sees only the ROIs of the loaded session, so
numbers used in other sessions would be reused.

- **The project's own ROI files** for this prefix (primary): read them and take the largest number.
- **The live session** (secondary):

  ```javascript
  () => window._cartoFlows.listRoiTitles({}).then(r => JSON.stringify(r))
  ```

`nextNum` is the larger plus 1; 1 for a new prefix unless the user says otherwise.

## Step 2: install, watch, stop

```javascript
() => JSON.stringify(window._cartoBurst.install({
  catalogId: '<catalog-id>', cal: <cal>, nextNum: <n>,
  prefix: '<prefix>', color: '<color>', max: <max> }))
```

Then tell the user: the next name, the colour, how to draw (press `p` for the polygon tool, click the vertices,
close the shape, click away to deselect: the ROI appears) and how to stop. Ask them to place **3 to 5 reference
ROIs** with CartoScope's own **Create**, in another colour, spread over the area being drawn (not clustered and not
on one line): step 3 checks the positions with them.

Progress, and stop:

```javascript
() => JSON.stringify(window._cartoBurst.status())
```

```javascript
() => JSON.stringify(window._cartoBurst.uninstall())
```

`status().errors` is a count; `uninstall()` returns the count, the error messages, and clears the canvas. After a
reconnect, load the modules again (page state dies with the connection), read the next number again from the
session and install again.

## Step 3: check the positions with the reference ROIs

Mapbox Draw returns longitude and latitude; CartoScope stores ROIs in micrometres. When the module's transform does
not match CartoScope's, burst ROIs land with an offset that grows with the position, well described per axis by
`drift = a + b_sx * x + c_sy * y`. The reference ROIs measure it.

The references must have been made with Create **in this session**: ROIs restored from a Bookmark render from
another map source and carry no measurable drift. The default match is CartoScope's own `#NNNNN` titles; pass
`refPredicate` if the user named them. Look at each reference first (it names the map source it matched), then fit:

```javascript
() => JSON.stringify(window._cartoBurst.measureReferenceDrift({ cal: <cal> }))
```

```javascript
() => JSON.stringify(window._cartoBurst.fitDriftAffine(
  window._cartoBurst.measureReferenceDrift({ cal: <cal> })))
```

The fit returns `{fitDx, fitDy, nRefs}`; it needs at least 3 references and throws on references that lie on one
line or on one point. The commands page says what a good result looks like for its module and whether steps 4 to 6
are needed. A fit measured on one Dataset can be reused there; check it with fresh references in a new region, and
fit again for another Dataset.

**Time, said before starting:** download, correction and deletion take 1 to 2 minutes whatever the count; the
upload of step 6 about 5 s per ROI (50 ROIs, about 4 min; 100, about 8 min).

## Step 4: download and correct the burst ROIs

Download the session's ROIs (skill `cartoscope-roi-geojson`, Get ROIs out) and keep the features of this run (the
prefix, numbers from the start number on). Their coordinates are already micrometres. Subtract the fitted drift
from every vertex, with no browser, and write one CartoScope ROI object per ROI (`catalogId`,
`expectedLoadingOption`, `zoomLevel`, `title`, `color`, nested `geometry`):

```python
def correct(pt, fx, fy):                       # fx, fy = fitDx, fitDy of step 3
    sx, sy = pt[0], pt[1]
    return [sx - (fx['a'] + fx['b_sx']*sx + fx['c_sy']*sy),
            sy - (fy['a'] + fy['b_sx']*sx + fy['c_sy']*sy)]

def correct_geom(g, fx, fy):                   # Polygon or MultiPolygon
    rings = g['coordinates'] if g['type'] == 'Polygon' else [r for p in g['coordinates'] for r in p]
    return {'type': 'MultiPolygon', 'coordinates': [[[correct(pt, fx, fy) for pt in ring] for ring in rings]]}
```

## Step 5: delete the originals and the references (a batch: confirm it)

Exact titles only: the run's titles from step 4 and the reference titles. The Manage panel must be open first:

```javascript
() => window._cartoFlows.ensureRoiPanel({ tab: 'Manage' })
  .then(() => window._cartoRoiIo.deleteRois([<titles>]))
  .then(r => JSON.stringify(r))
```

It returns `{deleted, notFound, confirmed}`, rejects when no title matches, and resolves only when the panel shows
every title gone. When no correction is needed, delete the references alone, so that they are not kept with the
session.

## Step 6: upload the corrected ROIs (a batch: confirm it)

Upload as in skill `cartoscope-roi-geojson` (Put ROIs in). With the one-ROI-per-call route, really one ROI per
call: a batch call once landed 1 ROI of 20 while reporting 20. Check the count, then download a Bookmark file
(skill `cartoscope-bookmark`): uploads are tab state only.

## Problems

| Symptom | Cause | Fix |
|---|---|---|
| the first polygon uploads nothing, `status().errors` above 0 | the ROI drawer is closed: no file input | open it, click Upload, install again |
| "Mismatch dataset id" | an array payload, or another Dataset's `catalogId` | set `_cartoCatalog` from this Dataset; one object per file |
| `install` throws on `cal` | the module needs a calibration and none was given | see the commands page |
| `install` throws on `zoomLevel` | `window._cartoCatalog.zoomLevel` is not set | set it (session setup) |
| `measureReferenceDrift` finds no source | the references came from a Bookmark | draw them with Create in this session |
| nothing registers after a pause | a reconnect dropped the page state | load the modules, read the next number, install again |
| a half-drawn polygon from an earlier session | `install()` clears the canvas, and the event it fires is ignored | expected, safe |
| ROIs drift more far from the references | the references were clustered | place them over the whole area drawn |

## Limits

- The burst module and the flows have not been checked on a live site yet (the commands page says where checks are
  recorded): record the first live use.
- A correction is only as good as the spread of the references.
