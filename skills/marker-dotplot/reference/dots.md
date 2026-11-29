# What the dots and the table of a marker dot plot mean

## The two measures

For a gene g and a label k of one layer, with c_gk the count of g in k, c_g = the sum of c_gk over every label of
the layer (shown or not), N_k the counts of label k over all genes and N the counts of the whole layer:

- **Size** = `share_within_method` = c_gk / c_g: of all the counts of gene g, the share that label k holds. The
  shares of one gene add up to 1 over the labels of the layer. The dot area grows with the square root of the
  share, so small shares stay visible.
- **Colour** = `log2_enrichment`: log2 enrichment of g in k against all other labels of the same layer.
  - Where the marker table reports the pair (g, k): log2 of the fold change of the marker test (punkst de-chisq,
    one label against all the others). `enrichment_source` = `punkst_fold_change`.
  - Elsewhere: the ratio of rates of the count table,
    log2[((c_gk + 0.5) / (N_k + 0.5)) / ((c_g - c_gk + 0.5) / (N - N_k + 0.5))], a description, not a test.
    `enrichment_source` = `pseudobulk_rate_ratio`.
  - The colour scale is blue (depleted), white, red (enriched), clipped at ±6: beyond it the end colours.

| Encoding | Rule |
|---|---|
| size | share of the gene's counts held by the label, c_gk / c_g over every label of the layer; area ~ sqrt(share); legend 5/10/20/50/100 % |
| colour | log₂ enrichment against the other labels of the same layer in the same scope: the punkst de-chisq fold change where the marker table has it, else the rate ratio of the count table with pseudocount 0.5; RdBu_r clipped at ±6 |
| layout | one block per layer with a bold header and a colour chip per row; the genes under bracketed headings on top; italic gene names below; rows ordered so the headings form a diagonal |
| scope | one gene-by-label count table per layer and scope; nothing is scaled across layers |

## Which count table

The sizes and the ratios come from one gene-by-label count table; what it counts is what the caption names.

- A Dataset's published tables (whole Sample):
  - `model` (pixel-level factor models, and cell models projected onto them): the gene-by-label counts of the
    model fit. The published marker table was computed on this table, so sizes and colours agree. These are the
    fit's counts, close to but not the same as the molecule counts.
  - `post` of a model of segmented cells: the molecules summed over the cells of each cluster.
  - `post` of a pixel-level model (only when asked for): pixel decodes overlap, so it counts a molecule more than
    once. The caption says so.
- Counts of molecules read from the map, for the whole Sample or for regions, where the tool can make them.

## The legends

The size legend shows dots of 5, 10, 20, 50 and 100 % of the gene's counts. The colour bar runs from −6 to +6
(log2), with `<−6` and `>6` at its ends. The legend titles name the counts: "Share of the gene's counts held by the
label" for published tables.

## The columns of the table (`<name>.dotplot.tsv`)

| Column | What |
|---|---|
| `block`, `label`, `colour` | the block title, the row text and its colour chip |
| `gene`, `theme` | the gene and the heading above it |
| `share_within_method` | the dot size: c_gk / c_g |
| `log2_enrichment` | the dot colour, before clipping |
| `layer`, `K`, `members` | the layer id, the row's label number (`-2` for the row of all other labels) and the labels a row sums |
| `count` | c_gk: the gene's count in the row's labels |
| `gene_total` | c_g: the gene's count in the whole layer |
| `label_total` | N_k: all counts of the row's labels |
| `method_total` | N: all counts of the layer |
| `per_10k` | 10,000 x c_gk / N_k: the gene's counts per 10,000 counts of the label |
| `enrichment_source` | `punkst_fold_change` or `pseudobulk_rate_ratio`; empty when the gene is not in the count table |
| `log2_fold_change_punkst`, `log2_rate_ratio_pseudobulk` | both colour values, where each exists |

## Reading rules

- A share below about 0.5 % draws a dot too small to tell from no dot: read the table for those.
- A depleted gene (blue) can still hold a large share in a large label: size and colour answer different
  questions.
- A row that sums several labels (all other labels, or a group) always takes the ratio of rates, never a fold
  change.
- A gene not in the count table has no dot in that block.

## What the figure cannot show

- The fraction of cells or pixels that express a gene: no published table has it.
- A region: the published tables are for the whole Sample.
- A comparison between two layers or two Datasets: each block's numbers come from its own table, so dots of two
  blocks are not on one scale.
