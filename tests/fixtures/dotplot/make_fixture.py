#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (the marker dot plot). Transform: author. Stdlib only.
"""Write the synthetic Dataset folders the dot plot tests read (published layouts exactly, made-up numbers).

toy/      one Sample. Factor entries: toyA (model, post, de, rgb, info, alias_ai), toyB (post, de, rgb, cells_id: a
          model of segmented cells), toyC (rgb only: no count table).
several/  a Catalog of several Samples.

toyA-model.tsv: `Feature 0 1 2 3`, 12 genes, three clear markers per label; toyA-bulk-de.tsv: `gene factor Chi2 pval
FoldChange gene_total log10pval`, computed here from the model table (the odds ratio and the 2x2 chi-square of one
label against the rest, kept when FoldChange >= 1.5 and p <= 1e-3, as the published tables are).

Run: python3 tests/fixtures/dotplot/make_fixture.py   (rewrites both folders)
"""

import gzip
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TOY = os.path.join(HERE, "toy")
SEVERAL = os.path.join(HERE, "several")


def write(path, text, gz=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    data = text.encode("utf-8")
    if gz:
        data = gzip.compress(data, mtime=0)
    with open(path, "wb") as f:
        f.write(data)


def tsv(header, rows):
    return "\t".join(header) + "\n" + "".join("\t".join(str(v) for v in r) + "\n" for r in rows)


def counts_table(n_labels, prefix, marker=(400.0, 300.0, 200.0), base=20.0):
    """{gene: [count per label]}: three markers per label (much higher in their label), a little background."""
    out = {}
    for k in range(n_labels):
        for i, m in enumerate(marker):
            g = f"{prefix}{chr(65 + k)}{i + 1}"
            out[g] = [round(base + 3.0 * j + 0.125 * i + (m if j == k else 0.0), 3) for j in range(n_labels)]
    return out


def log10p_of_chi2(chi2):
    """-log10 of the upper tail of a chi-square with 1 degree of freedom (asymptotic when it underflows)."""
    x = math.sqrt(chi2 / 2.0)
    p = math.erfc(x)
    if p > 0:
        return p, -math.log10(p)
    return 0.0, (x * x) / math.log(10) + math.log10(x * math.sqrt(math.pi))


def de_rows(counts):
    genes = list(counts)
    n = len(next(iter(counts.values())))
    nk = [sum(counts[g][k] for g in genes) for k in range(n)]
    N = sum(nk)
    rows = []
    for k in range(n):
        recs = []
        for g in genes:
            c, cg = counts[g][k], sum(counts[g])
            a, b, cc, d = c, nk[k] - c, cg - c, N - nk[k] - cg + c
            fc = (a / b) / (cc / d)
            chi2 = N * (a * d - b * cc) ** 2 / ((a + b) * (cc + d) * (a + cc) * (b + d))
            p, lp = log10p_of_chi2(chi2)
            if fc >= 1.5 and p <= 1e-3:
                recs.append((g, k, f"{chi2:.2f}", f"{p:.2e}", f"{fc:.2f}", f"{cg:.1f}", f"{lp:.2f}"))
        rows += sorted(recs, key=lambda r: -float(r[6]))
    return rows


def rgb_rows(n):
    cols = [(1.0, 0.39608, 0.39608), (0.92941, 0.93333, 0.0), (0.4, 0.8, 0.2), (0.2, 0.4, 1.0)]
    return [(k, k, *(f"{v:.5f}" for v in cols[k % len(cols)])) for k in range(n)]


CATALOG = """id: toy-dataset
title: toy-dataset
assets:
  sge:
    all: genes_all.pmtiles
    counts: genes_bin_counts.json
  factors:
  - id: toyA
    name: toyA
    model_id: toyA
    de: toyA-bulk-de.tsv
    info: toyA-info.tsv
    model: toyA-model.tsv
    post: toyA-pixel-pseudobulk.tsv.gz
    rgb: toyA-rgb.tsv
    alias_ai: toyA-alias-ai.tsv
  - id: toyB
    name: toyB
    de: toyB-bulk-de.tsv
    post: toyB-pseudobulk.tsv.gz
    rgb: toyB-rgb.tsv
    cells_id: toyB-cells
  - id: toyC
    name: toyC
    rgb: toyC-rgb.tsv
"""

SEVERAL_CATALOG = """id: toy-several
title: toy-several
analysis_type: multi-sample
n_samples: 2
assets:
  factors:
  - id: toyA
    name: toyA
    model: toyA-model.tsv
"""


def main():
    a = counts_table(4, "G")
    write(os.path.join(TOY, "catalog.yaml"), CATALOG)
    write(os.path.join(TOY, "toyA-model.tsv"), tsv(["Feature", "0", "1", "2", "3"],
                                                   [(g, *(f"{v:.3f}" for v in vs)) for g, vs in a.items()]))
    pixel = {g: [round(v * 1.2, 3) for v in vs] for g, vs in a.items()}      # pixels overlap: more counts
    write(os.path.join(TOY, "toyA-pixel-pseudobulk.tsv.gz"),
          tsv(["Feature", "0", "1", "2", "3"], [(g, *(f"{v:.3f}" for v in vs)) for g, vs in pixel.items()]), gz=True)
    write(os.path.join(TOY, "toyA-bulk-de.tsv"),
          tsv(["gene", "factor", "Chi2", "pval", "FoldChange", "gene_total", "log10pval"], de_rows(a)))
    write(os.path.join(TOY, "toyA-rgb.tsv"), tsv(["Name", "Color_index", "R", "G", "B"], rgb_rows(4)))
    write(os.path.join(TOY, "toyA-alias-ai.tsv"),
          tsv(["index", "alias"], [(0, "AlphaCell"), (1, "BetaCell"), (2, "GammaCell"), (3, "DeltaCell")]))
    write(os.path.join(TOY, "toyA-info.tsv"), tsv(["Factor", "RGB", "Weight", "PostUMI", "TopGene_pval"],
                                                  [(k, "0,0,0", 0.25, 1000, f"G{chr(65 + k)}1") for k in range(4)]))
    b = counts_table(3, "C", marker=(500.0, 250.0, 120.0), base=10.0)
    write(os.path.join(TOY, "toyB-pseudobulk.tsv.gz"),
          tsv(["gene", "0", "1", "2"], [(g, *(f"{v:g}" for v in vs)) for g, vs in b.items()]), gz=True)
    write(os.path.join(TOY, "toyB-bulk-de.tsv"),
          tsv(["gene", "factor", "Chi2", "pval", "FoldChange", "gene_total", "log10pval"], de_rows(b)))
    write(os.path.join(TOY, "toyB-rgb.tsv"), tsv(["Name", "Color_index", "R", "G", "B"], rgb_rows(3)))
    write(os.path.join(TOY, "toyC-rgb.tsv"), tsv(["Name", "Color_index", "R", "G", "B"], rgb_rows(2)))
    write(os.path.join(SEVERAL, "catalog.yaml"), SEVERAL_CATALOG)
    write(os.path.join(SEVERAL, "toyA-model.tsv"), tsv(["Feature", "0", "1", "2", "3"],
                                                       [(g, *(f"{v:.3f}" for v in vs)) for g, vs in a.items()]))
    print(f"wrote {TOY} and {SEVERAL}")


if __name__ == "__main__":
    main()
