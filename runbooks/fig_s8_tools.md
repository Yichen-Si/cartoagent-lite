# Runbook — the tools behind the CartoScope paper's Fig S8 (P1 pup results)

Fig S8* of the CartoScope paper shows three results of the tissue-region loop on the P1
pup (Xenium Prime 5K, t18-f192). This page says which cartoagent-lite tool reproduces each panel, from which inputs, and
what the tool cannot tell you. Every number in the figure has its source in the paper's own fact sheets, which are not in this repository.

## S8a — enriched programs by presence label (program supported / genes only / no qualifying core evidence)

| panel | tool | input |
|---|---|---|
| A, one bed, two "enriched" programs | `python -m cartoagent_lite.echo_view pair --verdicts home/pair_verdicts.tsv --bed T103 --factor 120 --vs 103 --png pair.png` | a rule-v1 home check's `pair_verdicts.tsv` (`tissue_domains run --only home` with `"presence_rule": "v1"`, or `home_check verdicts --presence-rule v1`). Regenerate after the v1 re-score: the panel titles carry the v1 labels of F120@T103 and F103@T103 (read from the table, not typed) and each gene's pass line is drawn |
| B, what a plain screen would accept | `python -m cartoagent_lite.echo_view screen --verdicts home/pair_verdicts.tsv --enrich 2` | the same table, one per section. Recount by v1 label (program supported / genes only / no qualifying core evidence / unassessable); the confirmed / unclear / not-the-program totals are retired (the totals live in the figS8 facts sheets, not here) |
| C, FICTURE2 run times | `sacct -X -j <ids> --format=JobID,JobName%40,Elapsed,AllocCPUS` | the fit, peel and census jobs (`runbooks/slurm_fit_sweeps.md`) |

The labels come from `cartoagent_lite.home_check` under presence rule v1 (core-gene line min(3x, region line), vote, null,
background and credit checks; the record codes are kept beside them). Figure words: program supported, genes only — name
them, no qualifying core evidence, unassessable (`runbooks/tissue_domains.md` rule 4). A pre-v1 table refuses the v1
words; `--pre-v1-words` renders the retired words only to reproduce a frozen pre-v1 figure. Without positive controls the
calibration is descriptive, so the counts are not error rates.

## S8b — septoclast-like cells and osteoclasts at the junction

| panel | tool | input |
|---|---|---|
| A–B, per-cell calls and the F42 − F48 gene score | the per-cell tier of the anchored-program screen in the original analysis (preregistered; not distributed) | Xenium Ranger cells joined to the molecules; the t18-f192 model |
| per-cell vetting | `skills/cartoscope-annotate-roi`, `runbooks/percell_roi_verification.md` | a CartoScope session with the per-cell ROIs |
| C–D, scRNA-seq | the scRNA-seq validation of the original analysis (not distributed) | Gao 2023 (PRJNA792884), Sivaraj 2022 (GSE154076) |

The per-cell call itself (lineage by F118-core share, then the cathepsin vs MMP axis, the strict share and the HC flag): `python -m cartoagent_lite.junction_call call --cells cells.tsv.gz --out calls.tsv --profile pup_xenium5k` recomputes it from the per-cell table's count columns. The hand-cell-calibrated thresholds (TUNED on 1,841 pup hand cells: `junction_call.t118`, `floor118`, `t_r`, `s118_strict`, `t_hc`, `hc_min`, `r_oc_pseudocount`) and the gene sets behind each count column (DECLARED: `n118_genes`, `ocax_genes`, `sept_genes`, `hc_genes`) live in `data/profiles/pup_xenium5k/junction_call.json`, not in the module. No profile: the call refuses (`ProfileRequired` naming `junction_call.<key>`); MOSTA declares no junction_call fragment (no F118 there). Building the counts and the calibration stay in the original analysis (not distributed).

## S8c — the RANKL–NF-κB program (F102)

| panel | tool | input |
|---|---|---|
| A, the lymphoid home (remove a tissue, refit) | the leave-one-tissue-out apply-back of the original analysis (not distributed) | punkst refits with and without the tissue |
| B, F102 by bed | `python -m cartoagent_lite.echo_view pair --verdicts <sweep>/pair_verdicts_all.tsv --bed coj_all_r1 --factor 102` | the junction sweep's pair verdicts, re-scored under rule v1 (a pre-v1 sweep table refuses). Title "F102 at the growth-plate front: genes only — <every evidence gene in the table's `evidence_genes`>", rendered from the column, never hand-typed (a review note of the original analysis reads 'genes only, including Tnfsf11', so Tnfsf11 alone may be an incomplete list). Regen pending the v1 sweep table |
| C, *Tnfsf11* per cell | the per-cell table of S8b (`rankl` column) | as S8b |
| D, the microniche field check | cartoagent-lite PR #21 (`cartoagent_lite/microniche/PROCEDURE.md`); `skills/cartoscope-roi-geojson`, `skills/cartoscope-bookmark` | a CartoScope session (stains, molecules), `pmpoint` exports |

A human reads every field check. The agent prepares the stains, molecules and z-stack, and records the verdict
(clean, merged, mis-assigned). Proximity in the plane is not ownership: read the membrane stain first.

## From the page to CartoScope

Regions or cells named on the annotation page go to CartoScope as ROIs and bookmarks through the hand-off queue
(`runbooks/annotview_localhost.md`). Check the frame once per dataset; the pup and E17 pages are in CartoScope's frame.
