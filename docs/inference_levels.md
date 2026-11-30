# Which CartoScope layer is which inference level

One FICTURE model is shown at five levels. Each is a different object, computed differently, and licenses a different kind of
claim. Tissue-level claims (domains, thin structures, beds, coherence) sit on the hexagon layer and nowhere else; program
reading inside a cell sits on the per-molecule decode; neither substitutes for the other. (Issue #20.)

| level | object | CartoScope | headless source | licenses |
|---|---|---|---|---|
| 1 · model | gene × factor posterior counts (a column sums to the factor's PostUMI) and the alias file | Factors panel, Overview | Factors ▸ Export ▸ Model / Summary; Overview ▸ Alias ▸ Export | naming, gene modules, factor–factor cosine (`thin_tier.load_betas`) |
| 2 · hexagon layer | one posterior vector per hexagon (the `lda4hex` projection at the fit's pitch, 18 µm on the pup) | **HEX_COARSE** (`{model}.pmtiles`: the file the catalog lists as `hex`, else as `hex_coarse`; never `hex_fine`, whose hexagons overlap) | `pmtiles_read.py polygons {model}.pmtiles` (the table `pmpoint export-polygon` wrote) → X, Y, topK, topP + the full posterior columns → `cartoagent_lite.domains.load_hex_table` (the domain kit's and the thin tier's input) | every tissue-level claim: domains, thin units, beds, coherence, presence sweeps |
| 3 · pixel decode | one label per molecule (`{model}-p{pitch}-a{anchor}_K1` on `genes_all.pmtiles`) | **RAW_PIXEL / RASTER** | the molecule table of `genes_all.pmtiles` with the `_K1` column (`roi_annotate.export_molecules`: punkst, or Python) | reading which program a cell's molecules carry; never a tissue-level object |
| 4 · gene layers | molecules of one gene | gene search | the molecule table, one gene's rows | marker checks, stains-by-transcript |
| 5 · segmentation | Xenium Ranger cell outlines | XR cell layer | `cartoagent_lite.xr_boundaries` | the per-cell verification loop (`percell_rois`) |

**Why the split is not optional.** Two decodes of the identical model agree on 67–71 % of growth-plate molecules but on
99.2–99.7 % of 18 µm hexagons. A per-molecule label blends the gene with its neighbourhood
prior: in one reviewed cell 56 of 230 molecules labelled with the resorption program were housekeeping transcripts inheriting
the neighbours' prior. The hexagon posterior is the object a reviewer sees in HEX_COARSE and the object the kits compute on;
keeping them the same removes a whole class of reviewer questions.

**The two hexagon streams on the analysis side.** Only the `punkst lda4hex --projection-only` output aligns hexagon for hexagon
with the deployed `{model}.pmtiles`; the `topic-model --transform` stream is filtered, not 1:1, and must not be joined to the
deployment by row. Any headless tissue-level input is therefore the deployment export (row 2) or the `lda4hex` projection, and
the two are expected to be identical up to the deployment's molecule universe (pup v2: 521,837,879 molecules in the pmtiles vs
523,674,865 in the hexagon census, a 0.35 % offset that is deployment-specific).

**Identity check (issue #20 scope 2; recipe).** For one dataset (t18-f192, pup v2): export the hexagon layer (row 2),
join it to the analysis `lda4hex` table on centroids (nearest within a third of the pitch), and report the proportion
max-abs-diff, topK agreement and molecule totals. Inputs live apart: the deployment's `{model}.pmtiles` is the CartoStore
catalog asset (bucket and uri from the AppSync `dataset` record, `docs/appsync_findings.md`), the analysis table is on the
cluster's scratch. The expected result is identity up to tile rounding of the posteriors and the 0.35 % universe offset.

**Rows are not hexagons one-for-one.** The whole-layer export of the pup's `t18-f192.pmtiles` has 745,745 rows for 597,716
distinct centres: 179,215 near-duplicate pairs (288,464 rows within 6 µm of another, median offset 4.1 µm). The mechanism is not
identified — the domain-path notes (`docs/domain_partition.md`, `cartoagent_lite.domains.median_pitch`) record that these rows occur across
the whole layer and are **not** confined to tile edges. `load_hex_table` returns every row, and `cartoagent_lite.domains` builds its lattice, smoothing
neighbourhoods and counts on the rows as exported (`--min-hex` and `n_hex` are ROW counts; `docs/domain_partition.md` lists the
consequences — it does not deduplicate). `thin_tier` dedups at pitch/3 before building its lattice (clean at 17.99 µm after that);
the kit adapter of the original analysis drops near-coincident centres at 0.6 × pitch before writing its assignments, which is what
`thin_tier --keep-index` (PR #27) exists for. Any new headless consumer must deduplicate before treating rows as hexagons, or say
that its counts are rows. Measured 2026-09-13 in the original analysis.

**Identity check result (2026-09-13).** Top-factor agreement 98.7 % on 552,949 shared hexagons; proportion max-abs-diff median 0.006;
the deployment omits 157,416 near-empty projection hexagons (median 4 molecules, 0.5 % of the section's molecules). The 08-11 export
was made without a polygon and equals the fixed build's row for row, so the tile-corner caveat below did not touch it.

**Export caveat.** `pmpoint export-polygon` (both the March and the main builds) drops the two off-diagonal zoom-18 tiles
when the polygon's bounding box straddles a tile corner (seqscope/pmpoint#15; fix in PR #16, `Rectangle::intersects_rectangle`
by interval overlap). For a whole-section export that is the bounding box's two off-diagonal corner tiles, which hold tissue
only if the polygon was drawn tight to it. Until the fix is merged, export with the rectangle flags (`--xmin/--xmax/--ymin/
--ymax`, exact) or with a build carrying the fix; an identity check against the `lda4hex` table is also the test of whether an
older export lost a corner.
