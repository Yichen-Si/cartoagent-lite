# CartoScope sandbox bulk-ROI path

<!-- provenance: adapted 2026-08-10 from earlier analysis code by the same author (not distributed). Features tested 2026-03-17; generalized. -->

The sandbox build (`https://test-sandbox.d2ahqo1achm75q.amplifyapp.com/dataset`) reorganizes
the ROI toolbar to `Create | Upload | Manage | ROI Stats | Comparison` and ships two features
that **obsolete most of the Playwright write layer** once they reach production:

## Upload by group (bulk upload)

Upload → *Upload by group* opens a dialog: pick many per-ROI `.geojson` files at once
(tested 5 and 50 — both instant), review/edit names + colors, *Done* commits all. Input is
the **same CartoScope-native single-ROI GeoJSON** this repo's `cartoagent_lite/roi_convert.py`
emits — no conversion:

```json
{
  "catalogId": "<catalog-id>",
  "expectedLoadingOption": "all",
  "zoomLevel": <catalog zoom>,
  "title": "<ROI name>",
  "color": "#RRGGBB",
  "geometry": { "type": "Feature", "properties": {},
                "geometry": { "type": "MultiPolygon", "coordinates": [[[[x,y], ...]]] } }
}
```

- `title` and per-ROI `color` are preserved exactly; group color picker overrides selected
  rows only. All ROIs load "Full" immediately; per-ROI and per-group area (µm²) computed.
- Each upload creates a **group**, which appears as a sidebar layer (hide/reorder/delete) —
  organize by cell type or region and toggle for figure composition.

## Manage panel (bulk actions)

Table of all ROIs/groups with multi-select: View (1), Compare (2), Load All, **Merge (≥2)**,
**Export (≥1, GeoJSON)**, **Delete (≥1)**. Plus status filter and name search.

## What this replaces vs. what it doesn't

| Replaced (do not extend) | Still browser/JS-bound |
|---|---|
| `addScriptTag`/DataTransfer upload loop (`js/cartoscope_roi_io.js` upload) | reading un-bookmarked live state (fiber DFS) |
| one-ROI-at-a-time upload | drawing / burst-draw |
| post-upload rename via React fiber (names ride `title`) | MUI-grid data extraction (apiRef) |
| fiber-dispatch bulk delete | alias TSV upload (unless AppSync pans out) |

## Gotchas and open questions

- **Bookmarks do not transfer across domains** — `test.cartoscope.app` bookmark IDs fail on
  the sandbox; load the dataset manually (catalog or direct `?uri=` URL).
- Untested: combined `FeatureCollection` files in group upload (per-ROI files are the safe
  path); Export's exact output format; Merge semantics; 500+ ROI performance; whether
  bookmarks preserve group structure; Conditional tab parity.
- Sandbox is provisional — re-verify the toolbar layout when it hits production, and only
  then flip skills from `js/cartoscope_roi_io.js` to this path.
- **★ Production recheck 2026-08-10 (EDT): SHIPPED.** `test.cartoscope.app` now shows
  `Create | Upload | Manage | ROI Stats | Comparison` — this document now describes the
  PRODUCTION UI. The sandbox URL still resolves with an identical toolbar (the two builds
  have converged). Untested items in the list above remain untested; the Upload-by-group
  dialog itself was not exercised in the recheck session (write actions were gated).
