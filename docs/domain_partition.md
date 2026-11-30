# Domain partition (Workstream A)

Agentic routine to partition a CartoStore dataset into contiguous regional
domains for focus: pick a FICTURE model granularity, run morphology on the
factor argmax map, label the resulting domains with the user in the loop,
upload as ROIs, save a bookmark.

**This is an interactive loop, not a batch pipeline.** Every knob is a runtime
parameter the user chooses per iteration; the design decisions below fix
*defaults and conventions*, not values. The cycle:

```
choose params → run cartoagent_lite.domains → inspect metrics + local PNG
      ↑                                        ↓ (optionally: upload candidate to an
      └──────── adjust and re-run ←──────────── unsaved CartoScope session, reload
                                                to discard between candidates)
→ satisfied → label classes (batch table review) → re-run with --labels
→ upload DOM ROIs to a clean session → save a dedicated bookmark (user present)
```

## Design decisions (review 2026-08-11, grilled with the user)

| Decision | Resolution |
|---|---|
| Dep policy | `cartoagent_lite/domains.py` is the ONLY cartoagent_lite module allowed numpy/scipy (guarded import; clear SystemExit naming a working env). Everything else stays stdlib. |
| Input | Per-hexagon factor layer `{model}.pmtiles`: the file the Dataset's catalog.yaml lists as `hex`, else as `hex_coarse` (older catalogs; `hex_fine`, whose hexagons overlap, is never used; a `hex_coarse` file is said in the log), read over https with `cartoagent_lite/pmtiles_read.py` (Python and numpy, no outside program; until 2026-11-30 with `pmpoint export-polygon`, which writes the same bytes): X, Y + full posterior columns + topK/topP. Ships with every CartoStore catalog — no punkst scratch outputs. A posterior the file leaves out (it is small) is `NA` in the table and read as 0. |
| Granularity dial | The catalog's own models (e.g. t18-f48/f96/f192). Prior art's K=24/48 were dedicated punkst re-fits (scratch-only) — a general catalog substitutes its coarse models. |
| Selection | Sweep model × smoothing × min-hex as the user directs; metrics (fragment fraction, boundary density, n_domains, coverage) are an ADVISOR; the user confirms visually. No auto-picker. |
| Structure | Two-level: UPGMA tissue classes over member domains; both uploaded. |
| Titles | Class `DOM.<LABEL>`; member `DOM.<LABEL>/D###` (D### globally unique per run, size-ranked). Hierarchy SSOT = the partition GeoJSON/TSV — the Bookmark Asset schema has NO parent/group field. The reviewed t18-f48 run is published as release `partition-t18-f48-s10-m200` (fetch + checksum check: `docs/factor_vetting.md` → Local inputs; hashes pinned in `data/domain_partition_ssot/release_assets.sha256`). No run tag in titles; run identity = bookmark + release assets. |
| Labeling | Batch table + local map render; drill-down only on ambiguous classes; members inherit class labels. Evidence = factor composition (posteriors) + aliases + `{model}-info.tsv` genes; one subsampled molecule export as direct verification when needed. |
| Label priority | Existing labeled geometry outranks fresh proposals: hand-drawn anchors > prior reviewed data-driven labels > fresh LLM evidence (`scripts/anchor_concordance.py` votes anchors onto classes; `scripts/class_evidence.py` builds the fresh-evidence columns, optionally in a different basis model than the partition). |
| Upload target | Dedicated partition bookmark on a clean session — 350 ROIs (305 domains + 45 classes). The binding limit is the 400 KB DynamoDB bookmark ITEM, not an ROI count: build the upload payloads with `scripts/partition_payloads.py --target-kb` (pup: 252 KB at 32.8 µm tolerance). The 582-ROI working bookmark stays untouched. Save is login-gated — user present. |
| First run | t18 catalog only (f48/f96/f192). t12-f384/merged arms deferred until the t12↔t18 frame-identity check is done. |

## Pipeline (ported from the original analysis)

argmax per hexagon (the `topK` column — authoritative at rounding ties) →
iterated 6-NN majority vote (hex-lattice opening/closing) → connected
components (link ≤ 1.6× inferred hex pitch) → min-size filter (fragments
dropped, reported as `fragment_frac`) → alpha-shape polygons per domain
(Delaunay, circumradius < alpha) → UPGMA classes (cos_√P ≥ 0.90 on domain
profiles).

Validated upstream on the Xenium P1 pup against 14 hand-drawn organ ROIs,
ARI-selected there at K=24. The smoothing (10 iterations), min-hex (200) and
alpha (90 µm) values are today's *defaults*; K is not a knob here — it comes
from whichever of the catalog's models you pick (f48/f96/f192).

Known deviations from the original analysis (import record: PROVENANCE.tsv):

- **UPGMA profiles are mean factor posteriors** (√ → L2 → cosine), not
  per-domain gene profiles. Upgrade path if class grouping disappoints:
  gene-profile UPGMA from a molecule export.
- **Holes**: a ring-shaped domain emits its hole as a separate stacked
  polygon, not an interior ring (the original analysis behaved identically for all 265
  reviewed pup domains).
- Hex pitch is inferred (median 1-NN), not assumed 18 — t12 (12 µm) models
  work unchanged. **The inferred number is not the lattice constant**: the
  export emits many hexagons twice with a few-µm coordinate offset, distributed
  across the whole layer (98.3% of 200 µm cells contain a near-duplicate row;
  ~39% of rows have a near-coincident partner among their 6 nearest rows; the
  offsets are axis-aligned few-µm steps with no periodicity at any plausible
  tile pitch — mechanism not identified, **not** confined to tile edges). So the
  median 1-NN over rows reads 13.35 µm where the true t18 lattice is 18.00 µm.
  The partition is bit-reproducible on re-export (COMPAT §2), but the
  duplication's effect on the smoothing neighbourhoods and final domains has NOT
  been measured: on average only 3.0 of a row's 6 neighbours sit at the true
  18 µm lattice distance. Consequences to carry into any reading of the numbers:
  - Every hex COUNT here — `--min-hex`, the metrics' `n_hex`, median/max domain
    hex, the 745,745 exported total — is a ROW count, ~20% above the distinct-
    hexagon count.
  - Any pitch-relative statement should reference the true lattice, not the
    printed `hex_pitch`. As shipped the connected-components link radius is
    1.6 × the INFERRED pitch = 21.4 µm = 1.19 TRUE lattice pitches — 19%
    clearance over a single hop, and unguarded.
  - Cause, found 2026-11-30 with `cartoagent_lite/pmtiles_read.py`: the table has
    one row per stored piece of a hexagon. The hexagon file cuts a hexagon at the
    tile edge (plus 3 µm) and keeps each piece in its own tile, and a row's X, Y is
    the centre of its piece. The pup t18-f48 file holds 553,080 hexagons in 745,745
    pieces (35% more rows than hexagons, not ~20%). `pmtiles_read.hexagons()` gives
    one row per hexagon, with its true centre. The partition still reads one row per
    piece, so its results stay what they were.

## Running

```bash
# whole-dataset partition (exports the hex layer on first run, then cached). Not into
# local/domain_partition: the default refit shares the reviewed release asset's filenames
# (partition_t18-f48_s10_m200.*) and would overwrite it there.
python3 -m cartoagent_lite.domains \
  --catalog t18 --model t18-f48 --workdir local/hex_export \
  --profile pup_xenium5k --smooth 10 --min-hex 200
# --smooth / --min-hex / --alpha / --link-factor / --cos-cut default to the profile's domains.* keys
# (pup 10 / 200 / 90 / 1.6 / 0.90, data/profiles/pup_xenium5k/domains.json); no profile and no flag: ProfileRequired

# iterate: change --smooth/--min-hex/--model; outputs are parameter-stamped
# (partition_<model>_s<smooth>_m<minhex>.{geojson,_assignments.tsv.gz,_map.png})

# labeling-loop re-entry: after class labels are agreed, write a TSV
# (class_token<TAB>label, e.g. "C01\tLIVER") and re-run with --labels file.tsv
# → titles become DOM.LIVER / DOM.LIVER/D012 in the GeoJSON.
```

Outputs per run: two-level GeoJSON (upload-ready titles), per-hex assignment
table, metrics JSON on stdout, class-colored PNG.

## CartoScope preview / upload

- Build the upload files from the GeoJSON first:

  ```bash
  python3 scripts/partition_payloads.py \
    --geojson local/domain_partition/partition_t18-f48_s10_m200.geojson \
    --catalog-id <catalog_id> --target-kb 300 --out local/upload_payloads.js
  ```

  (`--geojson` takes ONE file — a shell glob is rejected by argparse as soon as
  two partitions exist in the workdir.)

  It Douglas-Peucker-simplifies every ring, escalating tolerance until the
  payload fits `--target-kb` (default 300 KB — deliberate headroom under
  DynamoDB's 400 KB item limit) — pup: 350 payloads, 252 KB at 32.8 µm (with the
  39-char pup catalog id). A 400 KB target would instead have produced 373 KB at
  12.8 µm, which is why the tool refuses `--target-kb >= 400` outright. The
  payload-JSON byte count is a measured PROXY for the item, not a proof: the
  observed bracket is a 483,567 B request body that SUCCEEDED and ~2 MB that
  failed. It aborts rather than write a payload that is oversized, missing a
  feature (or any MultiPolygon part of one), or carrying duplicate titles.
- Fast preview during iteration = the local PNG. Real-overlay checkpoint =
  upload the candidate's class polygons to an UNSAVED clean session using the
  page-side driver pattern from the traps below (re-arm the input, dispatch ONE
  file, wait for the fiber to grow — ~2.5 s dispatch interval, ~5 s/ROI
  end-to-end), then discard before the next candidate — avoids the
  duplicate-title trap. A raw multi-file `js/cartoscope_roi_io.js` `uploadRois`
  call is NOT the checkpoint: it lands only its first file while reporting
  success.
- Final upload: clean session on the catalog → DOM ROIs → save bookmark
  (Create dialog; `window.openBookmarkDialog`) with the user present.

Live-measured upload traps (2026-08-13, pup 350-ROI run):

- **The file input is CONSUMED by every successful upload** (the dropzone
  swaps to "N file uploaded / Upload More Files"): a multi-file `uploadRois`
  call lands ONLY its first file and dispatches the rest into a detached
  input — while still resolving `{uploaded: N, errors: []}`. The working
  pattern is a page-side driver: per file, re-arm the input by clicking the
  Upload TAB (not "Upload More Files" — risks a native file chooser), dispatch
  one file, and wait for `findShapeArray().length` to grow before the next
  (~5 s/ROI wall clock — 2.5 s dispatch interval + ~2.5 s tile fetch/SGE, see
  `js/cartoscope_roi_io.js` DEFAULTS; fiber-verified, retry once). This is the handoff's
  "input consumed per upload" trap biting at batch level.
- **Multi-ring MultiPolygons upload FINE** (6-ring probe landed). An earlier
  in-session "rejected" conclusion was an artifact of the consumed-input bug
  (the multi-ring file was the second dispatch of its batch). Native domain +
  class MultiPolygons are the deliverable; no per-ring splitting needed.
- **`page.reload()` drops the `?uri=` query string** and the restored session
  loses its dataset identity for the upload handler: every upload then fails
  console-side with `Error loading uploaded ROI: Invalid dataset.` To discard
  unsaved ROI state, `page.goto(full ?uri= URL)` — never bare reload.
- **Verify landings via fiber (`findShapeArray().length`), not the panel**:
  the Upload tab's "N file(s) uploaded" text counts dispatches, not successes.
- `waitFullyLoaded`'s "Fully Loaded" indicator text was never observed in this
  build's clean-session load — do not gate on it; probe with one real upload
  and check the fiber instead.

## Group operations on the uploaded partition (live-validated 2026-08-13)

The layer list supports bulk operations on a SEARCH-FILTERED set — this is how
the title-prefix hierarchy becomes usable as groups:

1. Type a prefix in "Search layers" — `DOM.MUSCLE/` (trailing slash) matches
   only the members; `DOM.MUSCLE` includes the class polygon; `DOM.` matches
   the whole partition.
2. Tick the toolbar's leftmost checkbox — selects every filtered row.
3. Click the eye-off icon → "Hid N selected layers." (measured: 38 MUSCLE
   members in one action). The plain eye restores ("Showed N selected
   layers."); the palette and trash icons act on the same selection (bulk
   recolor / bulk remove).

The Manage panel offers the same select-all-on-filter for delete/rename/export.
Visibility changes are session-local until a bookmark save.

## After the partition: the sub-floor sweep (mandatory follow-up)

A domain-size floor does not merely blur labels — it can drop entire instances of
exactly the tissue a factor is anchored on, leaving them invisible to every class-based
census and removal. Worked example (pup Xenium 5K, 2026-08-26): 27% of hexagons were
unassigned (domains under the 200-hex floor); ranking sub-floor domains by per-factor
mass found a chain of organized-lymphoid structures dominated by the anchored factor
F102 (one 166-hexagon domain at 79% purity holding a fifth of the official lymphoid
home's F102 mass, two more adjacent to the official lymphoid domains) and the kidney's
nephrogenic rim at 92% purity for the intermediate-mesoderm factor. Run
`scripts/subfloor_sweep.py` after every partition; any factor whose unassigned mass
concentrates in few sub-floor domains gets a follow-up (ROI overlap, neighbourhood
census, marker counts) before its census or any removal built on the partition is
trusted.

## Tier 2: thin structures (`cartoagent_lite.thin_tier`, 2026-09-04)

The area floor is the right tool for blobs and the wrong one for ribbons: a sheath, epithelium, vessel wall, nerve or bone
collar is 1–3 hexagons wide and breaks into 20–200-hexagon pieces, so the floor discards it and the smoothing hands its
hexagons to whichever neighbour wins locally. The earlier sub-floor census could not promote these because it asked for
more than 90 % single-program purity, which a one-hexagon-wide structure straddling two tissues rarely reaches. Tier 2 keeps the coarse map exactly as it is and adds `thin` units by an
organ-agnostic rule (registered and frozen in the original analysis; p = lattice pitch):

| test | rule (registered form, Amendments 1–22; Amendment 15 = parameterizations and two corrections, registered constants unchanged, CLI and library default `soft`; Amendments 17 + 19 + 20 = the sub-floor zone pass, on by default since the 2026-10-01 freeze; Amendment 20 = width on the component's own graph, one structure one unit, physical bars on the embryos; Amendments 21–22 = the zone-pass twin retry, sections and fragment pools) |
|---|---|
| sections / fragment pools (A21–22) | a section is a tissue piece separated from the others by more than 100 µm of glass, found by `cartoagent_lite.sections.hexagon_sections` (`sections="auto"`; runbook `section_identification.md`, "Hexagon lattices") or given by the caller (`sections=` ids, e.g. a provider's sample labels); a piece under 1 mm² joins its nearest larger section. Per section: each program's mean (every enrichment — C1, the zone pass, fragments — is against the unit's own section), the permutation strata (coarse membership × section), the shift null (each section translated onto itself by a length in [L/3, L], L = min(3 mm, 0.5 √area), ≥ 300 µm) and satellites (a coarse domain of the program in the unit's own section). One section reproduces Amendment 21 exactly. Fragments: membership components of 15 % of the unit minimum up to the minimum on unowned hexagons, passing C1 / C2 / C4; pooled per program over the slide and admitted when the pool reaches the unit minimum and every null draw's pool stays under C5_NULL (20 %) of it; reported apart, never in `thin_units.tsv`. ⚠ The detection rule changed from the registered text (Amendment 22 item 1 names the removed `cartoagent_lite.domains.section_ids`: 10 µm raster, 50 µm closing, 8-connected); one section on the pup is verified, VisiumHD / E18.5 await the identity check before the preregistration is amended |
| candidates | `--candidates soft` (the default since Amendment 15; Amendment 5, the registered rule): per-program MEMBERSHIP components — hexagons with posterior ≥ C1 floor and ≥ 4× the program's section mean, excluding coarse domains labelled with that program, size ≥ 20, no upper cap. A structure whose program is a mixture on its own hexagons (a sheath, a one-cell epithelium) never becomes an argmax component. `--candidates argmax` (runs 1–4): connected components of the labels after 2 majority rounds, 20 ≤ size < floor. |
| C1 coherence | mean posterior of the unit's program ≥ 0.15 (`--c1-abs`, a per-call value since Amendment 15; Amendment 6 lowered it to 0.10 for the ependyma, Amendment 11 restored 0.15 for the tier after the two-floor comparison — at 0.10 the diffuse programs' fields become a haze whose chance chains pass the nulls, C5 then removes 35 programs including the ventricular zone) AND ≥ 4× the program's section-wide mean (ubiquity-normalised, Amendment 1) |
| C2 third program | not the label of either of the two most-contacted flanking coarse domains (a candidate with no labelled flanking domain — pup, Amendment 15: 802 of 2,447 units, 27 % of admitted hexagons — passes C2 and C4 vacuously: the registered rule, counted as `admitted_flankless` and split by `admitted_by_flank_source`; `--flankless surround`, Amendment 15, unregistered, uses the adjacent unassigned surround's majority label instead); a candidate whose program is a flank's label is flagged by `attach_domain` in candidates.tsv (a fragment of that domain; never a unit), not a unit |
| C3 shape (soft) | THIN at any size: geodesic width = lattice sites / (shortest-path length in pitches + 1) on the component's own 1.6 p graph ≤ 4 hexagons (Amendment 20; the 6-NN graph before it missed 15.9 % of the pup's links, where 39.5 % of centres keep a near-duplicate within 0.9 p, and overstated widths) — a w-wide ribbon ≈ w, a closed ring ≈ 2w, a compact body ≈ 0.6–0.9 √n, so compact blobs up to ~45 hexagons can route as `thin`; below the floor only: a compact body (extent ≥ 14 p) or ≥ 50 % of hexagons within one pitch of a coarse boundary. Both constants are lattice counts; `--c3-width-um` / `--c3-extent-um` / `--min-area-um2` divide a physical bar by the measured pitch and snap it to a whole count within 0.1 % (Amendment 15 registered rounding, which moved 72 µm to 5 hexagons at the pup's measured 17.998 µm; real numbers plus snapping since the 2026-10-01 review). The embryo runs of record pass the pup's 72 / 252 µm and 20 hexagons at 18 µm (Amendment 20); summary.json `effective_um` states the bars in micrometres. The argmax mode keeps its registered clause (extent ≥ 14 p and extent/(p·√size) ≥ 1.4, or the band) — note that statistic is satisfied by a disc (1.49), so it never tested thinness; the size cap did the work (Amendment 7). |
| C4 distinct | model-beta cosine to every flanking program < 0.6 (removes sibling-program slivers) |
| ownership | shared hexagons between admitted membership units go as blocks to the unit with the higher ENRICHMENT (the rarer, more specific program); a unit left with < 20 hexagons or < half its candidate body is dropped as `overlap` (Amendment 9 — per-hexagon claims fragmented 57 % of units). `size_pre`, `pieces` written per unit |
| zone | from a SECOND membership pass at 0.10 (Amendment 11): a body at or above the floor, not thin, ≥ 50 % on a coarse boundary, passing C2/C4, with enrichment ≥ 50× (the ependyma F120: 165×; bulk programs 4–10×) is admitted as kind `zone`; main-pass bodies at or above the floor that are not thin are rejected. The pass runs at every `--c1-abs` (Amendment 15; before it, it was gated on 0.10 < C1 floor, so a floor at or below 0.10 switched it off silently — the 0.10 / 0.05 rungs of every pre-Amendment-15 `sensitivity_c1_abs_admitted_hex` ladder exclude zones; the ladder is now split by kind) |
| sub-floor zone pass | Amendments 17 + 19 (`--zone-subfloor`, default on; `--no-zone-subfloor` = the Amendment 1–16 rule): the 0.10 / ≥ 50× field also yields bodies below the floor (through the sub-floor C3 routes) and thin bodies at any size — a minority program concentrated in a small mixed-hexagon structure (the pup resorption front: F118 averaging 0.11 per hexagon, 104×). One structure, one unit (Amendment 20): a zone-pass body that passes C1–C4 but shares a hexagon with an admitted main-pass unit of its program is that unit's `twin` (flagged in candidates.tsv with C3 kept as the shape verdict; counted as `twins`), never a second unit, whatever its kind. Amendment 19 had matched any main-pass candidate (a rejected core erased its structure; in the nulls a scrambled core failing C1 did too) and exempted kind `zone` (a boundary halo still became a second unit carrying the whole body's statistics). Amendment 21: a twin whose every main-pass partner loses the ownership step is retried once on the free hexagons (same half-body and minimum-size rule; `twins_retried`), so a structure is never erased with its core; width links are rounded to 0.001 pitch, so a clean lattice gives Amendment 7's hop-count widths exactly. Units carry `pass` (main / zone) in thin_units.tsv and the geojson; summary.json splits `admitted_by_pass`. |
| C5 background | with `--null N`: a program whose null-max admitted hexagons (larger of the two nulls) reach ≥ 20 % of its observed admitted hexagons has its units flagged `background`; scored per (program, pass) — the main pass and the zone pass are different candidate fields (Amendment 12); a flagged unit whose program labels a coarse domain elsewhere on the section is written as `satellite` (a non-adjacent piece of a domain-scale program), the rest as `background` (Amendment 13; no constant, gates untouched) |
| nulls | (i) labels / posterior rows permuted within coarse strata over the whole section; (ii) the whole label / posterior field translated by a random 1–3 mm vector (micrometres; `--units-per-um` scales it for a dataset in other units — Amendment 15; before it the length was drawn in dataset units, so every Stereo-seq E18.5 record of the original analysis made before it was shifted 0.5–1.5 mm); in soft mode the scrambled field supplies the CANDIDATES and C1 is measured on the true field (Amendment 7). Gates: admitted hexagons under each null < 10 % of observed, evaluated on the C5-retained set (`G2_retained`, `G2b_retained`) with the total-set ratios beside them, and C5 must retain ≥ 50 % (`c5_retained_share`; Amendment 8). |

```
python3 -m cartoagent_lite.thin_tier --hex-tsv hex_t18-f192.tsv \
    --assignments partition_t18-f192_s10_m200_assignments.tsv.gz --model-tsv t18-f192-model.tsv \
    --floor 200 --out-dir thin/ --alias t18-f192-alias.tsv --null 20 --profile pup_xenium5k
    # every bar (C1 0.15, C3, C4, unit minimum, nulls, physical bars) and --units-per-um come from the profile's thin_tier.*
    # keys (pup units 1, mosta_stereoseq 2); no profile: ProfileRequired naming thin_tier.<key>
python -m cartoagent_lite.thin_tier selftest     # synthetic lattice: interface ribbon, sibling sliver, mixture ribbon, compact bodies, shifted-field null
```

Outputs: `thin_units.tsv` (program, size, extent, coherence, enrichment, width, kind `thin` / `compact` / `interface` /
`zone` / `satellite` / `background` — `ribbon` in argmax runs — flanks, max cosine), `candidates.tsv` (every candidate with its C1–C4 verdicts and
attach domain), `thin_assignments.tsv.gz`, `thin_units.geojson` (level `thin`, titles `THIN.<alias>/T###`), `summary.json`
(constants and the values used, kinds, the 0.15 / 0.10 / 0.05 floor ladder and its split by kind, `admitted_flankless`, null ratios,
and since Amendment 22 `n_sections`, `section_hex`, `section_mm2` and `fragment_pools`), `fragment_pools.tsv` (soft mode: per program
the fragments, hexagons, sections holding a fragment, both null maxima, admitted, whether the program also has admitted units) and
`fragment_assignments.tsv.gz` (admitted pools only), and with `--null N` `null_summary.tsv`, `null_by_program.tsv`
and the first draw of each null as a candidates dump. Section detection: `runbooks/section_identification.md`, "Hexagon lattices". `run_arrays()` is the array entry for cluster drivers whose coarse map and
fine model come from different files. The pmtiles hexagon export carries near-duplicate centres, so the module deduplicates
within p/3 before building the lattice. Constants are never tuned per dataset: a dataset that needs different ones is a finding.

Coarse families (`cartoagent_lite.domains.coarse_families`, Amendment 18): a coarse domain whose mean share of a
program reaches the C1 floor while its containing bed's (over every row of the bed) does not is reported as that program's family — a
small tissue the bed-averaged profile hides (the pup perichondrium inside the bone bed). Each domain must lie in one bed (refused
otherwise). Amendment 18's share rule as a FINE-tier representation was evaluated and not adopted (its untested
C2 / C4 passes on 29–47 % of admitted area are in the Amendment 19 errata; code at cartoagent-lite bc15a94) and is not in this module.

Measured recovery on the pup (argmax and membership rules), the 12 µm comparison and the embryo sections were recorded in the
original analysis.

## Status

- 2026-08-11: module + synthetic tests landed; smoke-validated end-to-end on
  the pup growth-plate window.
- 2026-08-12/13: whole-pup f48/f96/f192 sweep (f48 won: coverage 68.6% of the
  745,745 exported hex ROWS — 69.8% of distinct hexagons after dedup —
  boundary density 0.124); 50 classes labeled via anchor concordance + batch
  table + 13-question one-by-one visual review (5 merges → 45 final classes);
  350 ROIs uploaded (fiber-verified driver, zero errors) and SAVED:
  **bookmark `<bookmark-id>`**
  (https://test.cartoscope.app/dataset?bookmark=<bookmark-id>,
  UNLISTED, 350 ROIs round-trip verified on fresh load). Workstream A pup run
  COMPLETE.
- Workstream B (scout agent) consumes this module's argmax/domain interfaces
  as its candidate detector — design after A stabilizes.
- 2026-09-04: Tier 2 (`cartoagent_lite.thin_tier`) registered at Amendments 5–12 (membership candidates,
  floor 0.15, geodesic-width C3, enrichment ownership, enrichment-led zone pass at 0.10 / ≥ 50×,
  C5 per (program, pass)). Pup run 11 passes every gate but the G6 trabecular clause (17 % vs ≤ 15 %, missed in every membership run at 17–18 %): total-set nulls 0.070 / 0.031, C5 retention
  79.5 %, retained-set nulls 0.018 / 0.029, 2,034 units / 101,968 hex (17.1 % of the section);
  ventricular zone + glia limitans (F91) and the ependymal zone (F120) kept. Embryo sections under the
  same constants (out-of-sample) were recorded in the original analysis.
  Amendment 13 (same evening): the C5 flag is partitioned into `satellite` / `background` by whether the program labels a
  coarse domain on the section; pre-declared pup split 325 / 88 units confirmed on run 12 (an exact reproduction of run 11);
  embryos 44 / 67 (VisiumHD, the choroid-plexus program → satellite) and 29 / 4 (Stereo-seq).
- 2026-09-12/14: Amendment 14 (`--min-area-um2`, PR #26), `--keep-index` (PR #27), the review guards (PR #18: kit identity by
  coordinates, floor and model), then Amendment 15 after the deep review: the shift null in micrometres (`--units-per-um`; the
  Stereo-seq E18.5 record had been shifted 0.5–1.5 mm, then re-run), the zone pass independent of `--c1-abs` (the ladder
  re-read by kind), `--c1-abs` per call, `--c3-width-um` / `--c3-extent-um`, `--flankless surround` as an unregistered option, soft
  candidates as the CLI default. No registered constant moved; the pup admission reproduces (unit, program and size).
- Amendment 14 (2026-09-12; merged as PR #26): the candidate minimum `MIN_SIZE = 20` is a hexagon count, registered at 18 µm
  (≈ 5,600 µm²). At 12 µm a 50 µm midline disc is 14–16 hexagons and never becomes a candidate; at 18 µm the same disc is
  6–11. `--min-area-um2` derives the minimum from the measured pitch (rounded up, so the admitted count never falls under the area asked) and `--min-size` sets it directly; defaults are
  unchanged, so runs 1–12 reproduce, and summary.json records the value used. Evidence: a positive-control factor of
  the original analysis was admitted on 6 of 9 sections at 12 µm, the three misses being discs of 14, 16 and 15
  hexagons, and on 0 of 75 sections of a second dataset whose disc was 5–19 hexagons.
  The minimum acts twice — at candidate formation and in the post-overlap drop (a unit left under it after overlap
  resolution is dropped) — and is a per-call value threaded through the scoring functions; the module constant is never
  rebound, so concurrent or sequential library calls with different minima cannot see each other's.
- 2026-09-26 → 10-03: Amendments 16–20 and the final pipeline: the A9 peel beds as
  the coarse layer (16), the sub-floor zone pass (17), share representation evaluated and removed + coarse families (18), the
  twin rule and thin zone bodies at any size (19, after the first 2026-10-01 review), then (20, after the second review: Codex
  gpt-6.1-sol + 9 agents) width on each component's own 1.6 p graph, one structure one unit against admitted main units of any
  kind, and the pup's physical bars on the embryo lattices. Sub-floor zone pass on by default.
