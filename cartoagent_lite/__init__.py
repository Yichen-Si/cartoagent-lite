# Provenance: cartoagent-lite Phase-1 extraction (DESIGN.md §5).
#   Source: (new file, no source counterpart).
#   Import date: 2026-08-10. Transform: author.
"""cartoagent_lite — stdlib-only Python library for carto-family operations.

Importable by path (sys.path / PYTHONPATH); no installation required.

Modules:
  catalogs      — dataset catalog registry loader (the ONLY dataset registry)
  profiles      — declared dataset profiles: every dataset-specific gate value with its provenance; ProfileRequired
                  refusal and the UNMEASURED sentinel (docs/profiles.md)
  roi_annotate  — per-ROI factor/gene annotation (molecules read with punkst)
  conditional   — headless Compare>Conditional: per-gene factor attribution in an ROI
  roi_convert   — polygon TSV -> CartoScope-native ROI JSON files
  bookmark_file — CartoScope Bookmark files: write one from a settings file, check one against the analysis, read one back,
                  and the Playwright upload / download scripts (no account)
  miniyaml      — a small YAML reader and writer (block maps and lists, one-line lists) for settings and catalog.yaml
  xr_boundaries — XR cell-boundary extraction with spatial filtering
  percell_rois  — per-cell analysis calls -> a dozen CartoScope ROIs for manual verdicts, merged back by cell id
  sections      — tissue sections on a multi-section slide (numpy/scipy)
  figstyle      — the figure style and the small drawing helpers several plots share (matplotlib/numpy)
  tables        — the TSV reader and writer (pandas)
  dotplot       — the marker dot plot: numbers, table checks, drawing, and a script that draws it from a Dataset's
                  published tables (numpy/pandas/matplotlib)
  punkst_io     — punkst results / model / hex-file readers and the coordinate joins between them (numpy/scipy)
  kit           — the tier-1 domain kit: K=24 domains, the gap-rule cut (nearest neighbour within each section), tissue classes
                  (numpy/scipy)
  peel          — the peel-and-refit domain map (Amendment 9), two draws, the draw of record (numpy/scipy)
  thin_tier     — fine units, fragment pools and coarse families under the coarse layer (numpy/scipy)
  home_check    — the gene home check of fine units and coarse families, with Amendment 23's specific-gene rule (numpy/scipy/pandas)
  tissue_domains — the pipeline over them: sections -> kit -> peel -> coarse -> thin -> home, one config per slide (numpy/scipy/pandas)
  tree_regions  — tissue regions from a per-section connectivity-constrained Ward tree on the domain seeds' consensus mixture,
                  pruned along a lambda path and harmonized into slide-wide classes (peel-format region files) (numpy/scipy)
  tree_route    — the tree arm beside a tissue_domains run: its config, fine model and kit, with tree_regions' regions in place of
                  the peel through the `regions` config key (numpy/scipy/pandas)
  qc_checks     — tissue mask, candidate blacklist, nuclear pile-up, and seed / arm program comparisons (numpy/scipy/pandas)
  stepview      — static step view over tissue_domains and tree-arm runs: step matrix, arm-vs-arm agreement with noise floors,
                  class popups, cross-dataset program / region match (numpy/scipy/pandas)
"""
