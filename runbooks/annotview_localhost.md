# Annotation viewer on localhost, with regions sent to CartoScope bookmarks

For a collaborator's own agent: serve the region annotation page from the public-data release on this machine, let the
person mark regions "send to CartoScope", and turn each queued region into a CartoScope ROI saved in a bookmark whose
URL then shows on the page. Nothing leaves the machine except the browser session the person is already signed in to.

## 1. Get the pages and serve them

```bash
gh release download public-data-20261018 -R seqscope/cartoagent-lite -p 'cartoagent-lite-public-data-20261018.tar.gz'
mkdir carto-public && tar -xzf cartoagent-lite-public-data-20261018.tar.gz -C carto-public --strip-components 1   # pages/ figures/ rois/ tables/
python -m cartoagent_lite.annotview serve --out carto-public/pages      # http://127.0.0.1:8765/annotate.html
```

The release is a draft while cartoagent-lite #44/#45 are open, so downloading it needs repository access.

The server binds to loopback only. Notes typed on the page go to `pages/notes_<name>.json`. The hand-off queue for each
data set goes to `pages/handoff_<name>.json`, and its outlines go to `pages/handoff/<name>.<layer>.<region>.geojson`.

## 2. The person queues regions

Click a hexagon, then click **send to CartoScope** beside the region heading. The server writes the region's outline,
simplified to within 1 hexagon pitch, and adds a `queued` entry. Re-sending a region rewrites the outline and keeps a
bookmark that was already recorded. The same step from the shell:

```bash
python -m cartoagent_lite.annotview handoff --out carto-public/pages --name pup --layer tree --region 42
```

An entry is `too_big` when its file is over 400 KB, which is one bookmark's limit. Split it with
`scripts/partition_payloads.py` before uploading.

## 3. The agent works through the queue

For each `queued` entry in `handoff_<name>.json`:

1. **Frame.** The outline is in the page's raw hexagon frame. Xenium and Visium HD pages are in µm, and Stereo-seq
   pages (`e185`, `E115`, `e165m2`) are in 0.5 µm units. CartoScope ROIs are in the dataset's map units. Before the first
   upload for a dataset, check the frame once:
   - upload one small region;
   - confirm in the app that it sits on the region's factor colours;
   - write down the scale and offset that make it fit.

   Do not batch-upload a dataset whose frame has not been checked.

   **Checked offline (2026-10-19)** by comparing each page's hexagon extent with the bounds in the header of the
   CartoStore deployment's `genes_all.pmtiles` (`https://cartostore.s3.amazonaws.com/data/batch=…/genes_all.pmtiles`,
   bytes 102–117; Web Mercator degrees ×1e7, back to metres = µm):

   | page | CartoStore deployment | page → CartoScope |
   |---|---|---|
   | `pup` | `2025_12/mouse-embryo-pup-collection/xenium-prime-mouse-pup-ffpe-v2-20251221` | identity (extents agree within 8 µm) |
   | `vhd` | `2026_05/visiumhd-public-dataset-collection/visium-hd-11mm-mouse-embryo-20260513-sm-jitter-f384` | identity (within 4 µm) |
   | `e185` | `2026_01/stereoseq-public-dataset-collection/stereoseq-demo-mouse-embryo-e18-d05103c4d4-20260103` | × 0.5 (within 4 µm after scaling) |
   | `e165m2` | none found: neither E1S3 deployment (`…stereoseq-e16-mouse-embryo-e1s3-20251228`, `…stereoseq-e16-e1s3-si2024-20241223`) has a matching extent | unknown |
   | `E115` | no mouse E11.5 in CartoStore | not uploadable |

   For pup there is also a vertex test: of 25,217 vertices from 2,516 ROIs downloaded from CartoScope, 99.1 % lie within
   one pitch of a tissue hexagon, against 12.7 % with y flipped. Extents cannot see an offset of a few µm, and a lattice
   test cannot see one below a pitch. The first upload per dataset is still a visual check.

   **pup, checked live (2026-10-19):** `pup.tree.42` (*Col10a1 · Mmp13*) was uploaded unchanged into a pup session. In
   CartoScope's own ROI gene stats the top genes were *Col10a1* (log2FC 6.20, 17,968 counts) and *Mmp13* (5.29, 16,892),
   then *Panx3*, *Sp7*, *Dlx5* and *Ibsp*.
2. **Convert.** Wrap each Feature as a CartoScope single-ROI object, with `catalogId` and `zoomLevel` taken from the
   catalog registry (`cartoagent_lite.catalogs`):
   ```python
   from cartoagent_lite.roi_convert import build_roi_json
   roi = build_roi_json(catalog_id, f["properties"]["title"], None, "#FFFFFF", zoom)
   s = 0.5 if name == "e185" else 1.0                                              # the table above
   roi["geometry"]["geometry"]["coordinates"] = [[[[x * s, y * s] for x, y in ring] for ring in poly]
                                                 for poly in f["geometry"]["coordinates"]]  # the whole MultiPolygon
   ```
3. **Upload** with the `cartoscope-roi-geojson` skill (Put ROIs in: a clean session, then the Upload input).
4. **Save** a bookmark with the `cartoscope-bookmark` skill (Mode A). Read the URL from the clipboard or the network
   log.
5. **Record** the URL:
   ```bash
   python -m cartoagent_lite.annotview handoff-done --out carto-public/pages --name pup --id pup.tree.42 \
       --bookmark https://test.cartoscope.app/...
   ```
   After a reload, the page shows a **CartoScope bookmark** link in place of the button.

## Limits

- The raw-to-CartoScope frame transform is not part of cartoagent-lite yet (`hex_outline` says so too). Step 3.1 is a manual
  check per dataset.
- No write client exists for bookmarks, so the browser does the upload and the save.
- Release pages built before build ids have no `build`, and their queue carries `build: null`.
