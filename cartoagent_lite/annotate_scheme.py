# Provenance: moved 2026-12-02 from seqscope/cartoagent cartoagent/annotate/scheme.py (MIT) at 4659b1c, which ported
#   cartloader's cartloader/scripts/annotate_factors_with_llm.py (prompt joint.v2) and
#   generate_candidate_labels_with_llm.py (prompt candidates.v1) line by line (at 7ac3c1c, checked identical at
#   a8ca14b), partly through miniagent/annotate.py. Transform: adapt (the one error is SchemeError; the check
#   against a local cartloader checkout stays in cartoagent). cartoagent now takes this code from here through
#   cartoagent/lite.py. See PROVENANCE.tsv.
"""annotate_scheme — cartloader's scheme for naming every label of a model at once: the evidence per label, the prompt
an annotator answers, the schema of the answer and what is done with it.

It is cartloader's annotate_factors_with_llm.py (prompt joint.v2) and generate_candidate_labels_with_llm.py (prompt
candidates.v1), ported line by line (PROMPT_SOURCE). This module reads no Dataset and writes no file:
  - reading a gene-by-label table (model matrix or pseudobulk), a marker table and a colour table;
  - the statistics: a 2x2 chi-square with 0.5 added to every cell and the odds-ratio fold change (de_stats,
    compute_de);
  - marker genes: the top genes by Chi2 and by FoldChange, interleaved;
  - the evidence per label: abundance and marker-support bins, per-gene specificity, and for several Samples where a
    label is found and its markers per Sample (build_profiles);
  - candidate labels (load_candidates), batches with a digest of the other labels (make_batches);
  - the prompt: JOINT_PROMPT, EVIDENCE_NOTES_*, response_schema, prompt_context, build_request, prompt_text;
  - what is done with an answer: normalize_alias, suffixes for duplicates, the confidence values 0.9 / 0.6 / 0.3,
    to_annotations and the alias table;
  - the prompt for a candidate list (CANDIDATE_PROMPT, CANDIDATES_SCHEMA) and what is done with its answer.

For the same inputs, build_request(..., ext=None) returns exactly cartloader's (name, system, user, schema, ids);
cartoagent's tests check this byte for byte against files made from cartloader.

The chi-square here is cartloader's evidence statistic: it ranks genes and sorts labels into bins for the prompt. It
is not a test whose result is reported. compute_de repeats `punkst de-chisq` on purpose: the evidence must equal
cartloader's to the last digit.

Additions to a prompt (evidence cartloader does not have) go through build_request's `ext`, which keeps them apart
from cartloader's text: a block after the evidence notes (under EXT_HEADING), one trailing EXT_KEY key per label
line, and a trailer after cartloader's last line (under EXT_RULES_HEADING). Without them the text is cartloader's.
"""

import gzip
import json
import logging
import math
import os
import re
from pathlib import Path
from string import Template
from types import SimpleNamespace

import numpy as np
import pandas as pd

log = logging.getLogger("cartoagent")

CARTLOADER_SCRIPT = "cartloader/scripts/annotate_factors_with_llm.py"
CARTLOADER_CANDIDATES_SCRIPT = "cartloader/scripts/generate_candidate_labels_with_llm.py"
PROMPT_VERSION = "joint.v2"
CANDIDATE_PROMPT_VERSION = "candidates.v1"
PROMPT_SOURCE = {
    "file": CARTLOADER_SCRIPT,
    "candidates_file": CARTLOADER_CANDIDATES_SCRIPT,
    "prompt": "JOINT_PROMPT, EVIDENCE_NOTES_*, response_schema(), CANDIDATE_PROMPT (verbatim)",
    "prompt_version": PROMPT_VERSION,
    "candidate_prompt_version": CANDIDATE_PROMPT_VERSION,
    "cartloader_commit": "7ac3c1c",
    "checked_identical": {"cartloader_commit": "a8ca14b", "date": "2026-11-04"},
    "ported_via": "miniagent/annotate.py (section 'cartloader port')",
}
EXT_KEY = "cartoagent"
EXT_HEADING = "Additional evidence (cartoagent; not part of cartloader's scheme)"
EXT_RULES_HEADING = "Additional instructions (cartoagent; not part of cartloader's scheme)"


class SchemeError(ValueError):
    """An option cannot be used as given; str(e) is one sentence."""


# =====================================================================================================
# cartloader port (annotate_factors_with_llm.py, joint.v2). Keep in step with the script; the tests
# compare every function below with the original.
# =====================================================================================================

GENE_COLUMN_ALIASES = ("gene", "feature", "gene_id", "geneid")
PSEUDOCOUNT = 0.5
CHI2_PVAL_MAX = 1e-3
UNRESOLVED = "Unresolved"
CONFIDENCE_LEVELS = {"high": 0.9, "medium": 0.6, "low": 0.3}
MODE_DESCRIPTIONS = {
    "cell_type": "cell types (including cell states/subtypes)",
    "program": "transcriptional programs (pathways, cell-cycle phases, stress/response and differentiation programs)",
    "either": "whichever best describes a factor: a cell type/state or a transcriptional program",
}
COMPARTMENTS = ("epithelial", "immune", "stromal", "vascular", "neural", "program", "other", "malignant")
KINDS = ("cell_type", "program", "unresolved")

JOINT_PROMPT = """# SYSTEM
You are an expert in single-cell and spatial transcriptomics and in ${organism} tissue biology. You annotate the latent factors of a factor model (topic model) fitted to spatial transcriptomics. Each factor is a gene program: it may correspond to a cell type or cell state, or to a transcriptional program shared by several cell types. You annotate all factors of a dataset together, using the contrasts between factors to decide what each one is.

# USER
Organism: ${organism}
Tissue context(s) of the dataset: ${tissue_summary}
Annotation mode: ${mode_description}

How to read the evidence
- marker_genes: the factor's most characteristic genes, most characteristic first. They interleave the top genes by chi-square significance and the top genes by fold enrichment against all other factors, so the list mixes abundant markers with highly specific rare ones.
${evidence_notes}
Candidate labels (${candidate_rule}). Format: label [kind]: canonical markers
${candidates_block}

Factors to annotate in this request (JSON, one per line):
${factors_block}
${digest_block}
Instructions
1. Annotate every factor listed under "Factors to annotate" exactly once, using its id.
2. ${label_rule}
3. Compare factors with each other. When two factors share a biological identity, give them labels that state what distinguishes them (state, program, subtype or sample of origin), not identical labels.
4. A factor can be a program rather than a cell type (e.g. cell cycle, interferon response, hypoxia, stress). Choose the kind that best explains its marker genes.
5. If the marker genes do not support any coherent identity, use the label "Unresolved" with kind "unresolved" and low confidence. Do not guess.
6. confidence: "high" when several specific markers agree, "medium" when the call is likely but partly ambiguous, "low" otherwise.
7. alias: UpperCamelCase display name without spaces, at most 40 characters. Spell words out rather than abbreviating them (OvarianCarcinomaSERPINA5+ not OvCaSERPINA5, NaiveCentralMemoryT not NaiveCMT); keep gene symbols as written and only standard abbreviations (NK, DC, CD8, ECM).
8. alternatives: other interpretations the marker genes also support, best first, at most 3, each with its own kind, confidence and the marker genes that support it. List one whenever a second reading is genuinely plausible: the factor read as a transcriptional program instead of a cell type or vice versa (e.g. proliferating T cells vs a G2/M cell-cycle program), two cell types that share the factor, or a cell state vs its parent type. Leave the list empty when the call is unambiguous.
9. compartment of the label: "epithelial", "immune", "stromal" (fibroblasts, smooth muscle, pericytes, adipocytes, mesenchyme), "vascular" (blood and lymphatic endothelium), "neural" (neurons, glia), "malignant" (tumour cells), "program" (a program not tied to one compartment) or "other".
10. key_genes: the 3-6 marker genes that most support the label.
11. rationale: at most 200 characters naming the genes that drove the call.
12. in_candidate_set: true only if label is copied exactly from the candidate labels.
13. dataset_summary: 3-6 sentences on what these factors show about the dataset as a whole: the compartments and major populations represented, notable programs, sample- or tissue-specific factors, and factors that look technical or unresolved.

Return only the JSON object required by the schema.
"""

EVIDENCE_NOTES_SUMMARY = (
    "- abundance: the factor's share of all counts (\"major\" >= 0.5 %, \"minor\", \"trace\" < 0.1 %). "
    "de_support: how many genes are significantly enriched in the factor (\"strong\" > 150, \"moderate\", "
    "\"weak\" <= 30). A trace factor with weak support and marker genes that share no coherent biology is "
    "usually noise or a very rare population: say so with low confidence rather than forcing a label."
)
EVIDENCE_NOTES_MULTI = (
    "- found_in / distribution: which Samples hold the factor. \"specific\" = essentially one Sample, "
    "\"restricted\" = Samples of one or two tissue contexts, \"shared\" = many. A factor specific to one tumour "
    "Sample often represents that tumour's malignant cells or a Sample-specific program (occasionally a technical "
    "artefact); a factor shared across many tissues usually represents immune, stromal or vascular cells or a "
    "general program. Sample names are given with their tissue context."
)
EVIDENCE_NOTES_SAMPLE_MARKERS = (
    "- markers_by_sample: the factor's top genes recomputed within each Sample that holds it. Differences "
    "between Samples show tissue-specific variants of a shared factor; the label must still fit all of them."
)
EVIDENCE_NOTES_SPECIFICITY = (
    "- marker_specificity: for each marker gene, \"exclusive\" (at least half of its expression is in this factor), "
    "\"highest\" (this factor expresses it most), \"top3\" (among its three highest factors) or \"shared\" "
    "(other factors express it more). Exclusive and highest genes define the factor; shared genes are context."
)


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def read_gene_by_factor(path):
    """Gene x factor matrix (model matrix or pixel pseudobulk): first column genes, one column per factor."""
    with open_text(path) as fh:
        df = pd.read_csv(fh, sep="\t")
    df = df.set_index(df.columns[0])
    df.index = df.index.astype(str)
    df.columns = [str(c) for c in df.columns]
    return df.astype(float)


def read_rgb(path):
    """Factor colours from a cartloader rgb.tsv (Name, [Color_index,] R, G, B in 0-1 or 0-255) -> {factor: '#rrggbb'}."""
    with open_text(path) as fh:
        df = pd.read_csv(fh, sep="\t", dtype={"Name": str})
    missing = {"Name", "R", "G", "B"} - set(df.columns)
    if missing:
        raise ValueError(f"RGB TSV {path} is missing columns {sorted(missing)}; has {list(df.columns)}")
    rgb = df[["R", "G", "B"]].astype(float)
    if (rgb.to_numpy() > 1).any():
        rgb = rgb / 255.0
    rgb = (rgb.clip(0, 1) * 255).round().astype(int)
    return {str(n): "#%02x%02x%02x" % tuple(v) for n, v in zip(df["Name"], rgb.to_numpy())}


def read_de(path):
    with open_text(path) as fh:
        df = pd.read_csv(fh, sep="\t")
    if "gene" not in df.columns:
        lower2col = {str(c).lower(): c for c in df.columns}
        for alias in GENE_COLUMN_ALIASES:
            if alias in lower2col:
                df = df.rename(columns={lower2col[alias]: "gene"})
                break
    missing = {"gene", "factor"} - set(df.columns)
    if missing:
        raise ValueError(f"DE TSV {path} is missing columns {sorted(missing)}; has {list(df.columns)}")
    df["gene"] = df["gene"].astype(str)
    df["factor"] = df["factor"].astype(str)
    return df


def factor_sort_key(f):
    return (0, int(f), "") if f.lstrip("-").isdigit() else (1, 0, f)


def _chi2_sf_1df(x):
    return math.erfc(math.sqrt(max(x, 0.0) / 2.0))


def _chi2_threshold(p):
    lo, hi = 0.0, 1000.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if _chi2_sf_1df(mid) > p else (lo, mid)
    return hi


def de_stats(values):
    """Chi2 and odds-ratio fold change of every row (gene) in every column (factor) against all other columns."""
    gene_total = values.sum(axis=1, keepdims=True)
    factor_total = values.sum(axis=0, keepdims=True)
    grand_total = values.sum()
    a = values + PSEUDOCOUNT
    b = (gene_total - values) + PSEUDOCOUNT
    c = (factor_total - values) + PSEUDOCOUNT
    d = (grand_total - factor_total - gene_total + values) + PSEUDOCOUNT
    n = a + b + c + d
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2 = n * (a * d - b * c) ** 2 / ((a + b) * (c + d) * (a + c) * (b + d))
        fold_change = (a * d) / (b * c)
    return chi2, fold_change, gene_total


def compute_de(matrix, min_fold_change=1.5, max_pval=CHI2_PVAL_MAX, min_count=1.0):
    values = matrix.to_numpy(dtype=float)
    chi2, fold_change, gene_total = de_stats(values)
    keep = (fold_change >= min_fold_change) & (chi2 > _chi2_threshold(max_pval)) & (values >= min_count)
    gi, fi = np.nonzero(keep)
    de = pd.DataFrame({
        "gene": matrix.index.to_numpy()[gi],
        "factor": np.asarray(matrix.columns)[fi].astype(str),
        "Chi2": chi2[gi, fi],
        "pval": [_chi2_sf_1df(x) for x in chi2[gi, fi]],
        "FoldChange": fold_change[gi, fi],
        "gene_total": gene_total[gi, 0],
    })
    order = pd.Categorical(de["factor"], categories=[str(c) for c in matrix.columns], ordered=True)
    return de.assign(_o=order).sort_values(["_o", "Chi2"], ascending=[True, False]).drop(columns="_o")


def marker_genes(de, primary="Chi2", secondary="FoldChange", top_n=10, factors=None):
    """Top N by primary and top N by secondary, interleaved P1, S1, P2, S2, ... without duplicates."""
    for col in (primary, secondary):
        if col not in de.columns:
            raise ValueError(f"Ranking column {col!r} not in DE table; has {list(de.columns)}")
    grouped = {str(f): sub for f, sub in de.groupby("factor", sort=False)}
    out = {}
    for f in factors if factors is not None else sorted(grouped, key=factor_sort_key):
        sub = grouped.get(str(f))
        if sub is None:
            out[str(f)] = []
            continue
        prim = sub.sort_values(primary, ascending=False, kind="stable")["gene"].astype(str).head(top_n).tolist()
        sec = sub.sort_values(secondary, ascending=False, kind="stable")["gene"].astype(str).head(top_n).tolist()
        merged = []
        for i in range(top_n):
            for lst in (prim, sec):
                if i < len(lst) and lst[i] not in merged:
                    merged.append(lst[i])
        out[str(f)] = merged
    return out


def factor_summaries(de, factors, matrix=None, trace=0.001, minor=0.005, weak=30, moderate=150):
    n_de = de.groupby("factor").size()
    totals = matrix.sum(axis=0) if matrix is not None else None
    share = (totals / totals.sum()) if matrix is not None else None
    out = {}
    for f in factors:
        n = int(n_de.get(f, 0))
        d = {"de_support": "weak" if n <= weak else "moderate" if n <= moderate else "strong", "n_de": n}
        if share is not None:
            s = float(share[f])
            d["abundance"] = "trace" if s < trace else "minor" if s < minor else "major"
            d["share"] = s
            d["total"] = float(totals[f])
        out[f] = d
    return out


def specificity_categories(matrix, genes_by_factor, exclusive=0.5):
    freq = matrix / matrix.sum(axis=0).replace(0, np.nan)
    share = freq.div(freq.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    rank = freq.rank(axis=1, ascending=False, method="min")
    out = {}
    for f, genes in genes_by_factor.items():
        cats = {}
        for g in genes:
            if g not in share.index or f not in share.columns:
                cats[g] = "shared"
                continue
            s, r = float(share.at[g, f]), float(rank.at[g, f])
            cats[g] = "exclusive" if s >= exclusive else "highest" if r <= 1 else "top3" if r <= 3 else "shared"
        out[f] = cats
    return out


def align_sample_matrices(samples, raw, factors):
    """cartloader read_sample_pseudobulks after reading: each sample's matrix aligned to the factor columns."""
    matrices = {}
    for s in samples:
        pb = raw[s["name"]]
        missing = [f for f in factors if f not in pb.columns]
        if missing:
            log.warning("%s: %d factor column(s) missing from its pseudobulk (treated as 0)", s["name"], len(missing))
        matrices[s["name"]] = pb.reindex(columns=factors, fill_value=0.0)
    return matrices


def read_sample_pseudobulks(samples, factors):
    """cartloader read_sample_pseudobulks: each sample's pixel pseudobulk (s["pseudobulk"], a local path), aligned
    to the factor columns of the model."""
    return align_sample_matrices(samples, {s["name"]: read_gene_by_factor(s["pseudobulk"]) for s in samples}, factors)


def factor_distributions(samples, matrices, present_share=0.1, specific_share=0.8):
    """Where each factor lives: share of each sample's pixel pseudobulk, normalised across samples."""
    weights = pd.DataFrame({name: pb.sum(axis=0) / pb.to_numpy().sum() for name, pb in matrices.items()})
    tissue_of = {s["name"]: s["tissue"] for s in samples}
    norm = weights.div(weights.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    out = {}
    for f, row in norm.iterrows():
        ranked = row.sort_values(ascending=False)
        holders = [s for s, w in ranked.items() if w >= present_share]
        tissues = list(dict.fromkeys(tissue_of[s] for s in holders))
        if ranked.iloc[0] <= 0:
            cat = "absent"
        elif ranked.iloc[0] >= specific_share:
            cat = "specific"
        elif len(tissues) <= 2:
            cat = "restricted"
        else:
            cat = "shared"
        out[str(f)] = {"category": cat, "samples": holders, "tissues": tissues}
    return out


def per_sample_markers(matrices, dists, top_n=4, max_samples=3):
    wanted = {}
    for f, d in dists.items():
        for s in d["samples"][:max_samples]:
            wanted.setdefault(s, set()).add(f)
    found = {}
    for name, pb in matrices.items():
        if name not in wanted:
            continue
        mk = marker_genes(compute_de(pb), top_n=top_n)
        for f in wanted[name]:
            if mk.get(f):
                found.setdefault(f, {})[name] = mk[f]
    return {f: {s: d[s] for s in dists[f]["samples"] if s in d} for f, d in found.items()}


def build_profiles(matrix, de, samples=(), sample_matrices=None, tissue=None, top_n=10, primary="Chi2",
                   secondary="FoldChange", no_specificity=False, no_sample_markers=False):
    """cartloader build_profiles with the inputs already read: `matrix` (read_gene_by_factor or None),
    `de` (read_de or None: compute_de(matrix)), `samples` [{name, tissue}] and `sample_matrices`
    {name: matrix} for a multi-sample run ([] for a single sample, then `tissue`).
    Returns cartloader's namespace (profiles, tissues, genes, matrix, sample_totals) plus `de`."""
    de = de if de is not None else compute_de(matrix)
    factors = [str(c) for c in matrix.columns] if matrix is not None else sorted(de["factor"].unique(),
                                                                                 key=factor_sort_key)
    markers = marker_genes(de, primary, secondary, top_n, factors)
    dists, by_sample, sample_totals = {}, {}, None
    if samples:
        matrices = align_sample_matrices(samples, sample_matrices, factors)
        sample_totals = pd.DataFrame({name: pb.sum(axis=0) for name, pb in matrices.items()})  # factor x sample
        dists = factor_distributions(samples, matrices)
        if not no_sample_markers:
            by_sample = per_sample_markers(matrices, dists)
        tissues = list(dict.fromkeys(s["tissue"] for s in samples))
    else:
        tissues = [tissue]
    spec = specificity_categories(matrix, markers) if (matrix is not None and not no_specificity) else {}
    summaries = factor_summaries(de, factors, matrix)
    profiles = []
    for f in factors:
        ev = dict(summaries.get(f, {}))
        if f in dists:
            d = dists[f]
            ev.update({"distribution": d["category"], "found_in_samples": d["samples"], "found_in_tissues": d["tissues"]})
        if f in spec:
            ev["marker_specificity"] = spec[f]
        if by_sample.get(f):
            ev["markers_by_sample"] = by_sample[f]
        profiles.append({"factor": f, "marker_genes": markers.get(f, []), "evidence": ev})
    genes = set(matrix.index) if matrix is not None else set(de["gene"])
    return SimpleNamespace(profiles=profiles, tissues=tissues, genes=genes, matrix=matrix, sample_totals=sample_totals,
                           de=de)


def load_candidates(paths, panel_genes):
    """Union of candidate-set JSON files by label, markers restricted to genes measured in this dataset."""
    merged = {}
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            for c in json.load(fh)["candidates"]:
                if c["label"] in merged:
                    m = merged[c["label"]]
                    m["tissues"] = list(dict.fromkeys(m["tissues"] + c.get("tissues", [])))
                    m["canonical_markers"] = list(dict.fromkeys(m["canonical_markers"] + c["canonical_markers"]))[:12]
                else:
                    merged[c["label"]] = {**c, "tissues": list(c.get("tissues", []))}
    for c in merged.values():
        c["canonical_markers"] = [g for g in c["canonical_markers"] if g in panel_genes] or c["canonical_markers"]
    return list(merged.values())


def render(template, **values):
    system, user = template.split("# USER", 1)
    system = system.replace("# SYSTEM", "", 1).strip()
    return Template(system).substitute(values), Template(user.strip()).substitute(values)


def factor_line(p, sample_tissue, extra=None):
    """cartloader factor_line; `extra` (cartoagent) is appended as one trailing EXT_KEY key."""
    ev = p["evidence"]
    d = {"id": p["factor"], "marker_genes": p["marker_genes"]}
    for k in ("abundance", "de_support"):
        if k in ev:
            d[k] = ev[k]
    if "distribution" in ev:
        d["distribution"] = ev["distribution"]
        d["found_in"] = [f"{s} ({sample_tissue.get(s, '?')})" for s in ev.get("found_in_samples", [])]
    if "marker_specificity" in ev:
        d["marker_specificity"] = ev["marker_specificity"]
    if "markers_by_sample" in ev:
        d["markers_by_sample"] = ev["markers_by_sample"]
    if extra:
        d[EXT_KEY] = extra
    return json.dumps(d, ensure_ascii=False)


def digest_line(p):
    ev = p["evidence"]
    tags = [ev[k] for k in ("abundance", "de_support") if k in ev]
    if "distribution" in ev:
        tags.append(f"{ev['distribution']}: {', '.join(ev.get('found_in_samples', [])[:3])}")
    return f"- {p['factor']}: {', '.join(p['marker_genes'][:6])}" + (f" [{'; '.join(tags)}]" if tags else "")


def make_batches(profiles, size):
    """Group factors by their strongest sample (then id) so a batch holds related factors. size <= 0: one batch."""
    if size <= 0 or size >= len(profiles):
        return [profiles] if profiles else []

    def key(p):
        samples = p["evidence"].get("found_in_samples") or [""]
        return (samples[0], len(samples))
    ordered = sorted(profiles, key=key) if any("found_in_samples" in p["evidence"] for p in profiles) else profiles
    return [ordered[i:i + size] for i in range(0, len(ordered), size)]


def response_schema(labels=None):
    label = {"type": "string"} if labels is None else {"type": "string", "enum": labels + [UNRESOLVED]}
    confidence = {"type": "string", "enum": ["high", "medium", "low"]}
    genes = {"type": "array", "items": {"type": "string"}}
    alternative = {
        "type": "object",
        "properties": {"label": label, "kind": {"type": "string", "enum": ["cell_type", "program"]},
                       "confidence": confidence, "genes": genes},
        "required": ["label", "kind", "confidence", "genes"],
        "additionalProperties": False,
    }
    item = {
        "type": "object",
        "properties": {
            "factor": {"type": "string"},
            "label": label,
            "alias": {"type": "string"},
            "kind": {"type": "string", "enum": ["cell_type", "program", "unresolved"]},
            "compartment": {"type": "string", "enum": list(COMPARTMENTS)},
            "confidence": confidence,
            "key_genes": genes,
            "alternatives": {"type": "array", "items": alternative},
            "rationale": {"type": "string"},
            "in_candidate_set": {"type": "boolean"},
        },
        "required": ["factor", "label", "alias", "kind", "compartment", "confidence", "key_genes", "alternatives",
                     "rationale", "in_candidate_set"],
        "additionalProperties": False,
    }
    return {"type": "object",
            "properties": {"dataset_summary": {"type": "string"}, "annotations": {"type": "array", "items": item}},
            "required": ["dataset_summary", "annotations"], "additionalProperties": False}


def prompt_context(usable, samples, tissues, candidates, organism, mode, closed):
    notes = []
    if any("de_support" in p["evidence"] for p in usable):
        notes.append(EVIDENCE_NOTES_SUMMARY)
    if samples:
        notes.append(EVIDENCE_NOTES_MULTI)
    if any("marker_specificity" in p["evidence"] for p in usable):
        notes.append(EVIDENCE_NOTES_SPECIFICITY)
    if any("markers_by_sample" in p["evidence"] for p in usable):
        notes.append(EVIDENCE_NOTES_SAMPLE_MARKERS)
    labels = [c["label"] for c in candidates]
    cand_block = ("\n".join(f"- {c['label']} [{c['kind']}]: {', '.join(c['canonical_markers'][:8])}" for c in candidates)
                  if candidates else "(none provided)")
    if closed:
        if not candidates:
            raise SchemeError("--closed requires --candidates")
        candidate_rule, label_rule = "a closed list", "Choose label only from the candidate labels (or Unresolved)."
    else:
        candidate_rule = "suggestions, not a closed list"
        label_rule = ("Use a candidate label when it fits. When none fits well, write a new, more accurate label in "
                      "the same style and set in_candidate_set to false.")
    tissue_summary = "; ".join(tissues)
    if samples and len(tissues) > 1:
        tissue_summary += " (Samples: " + "; ".join(f"{s['name']} = {s['tissue']}" for s in samples) + ")"
    elif samples:
        tissue_summary += " (Samples: " + ", ".join(s["name"] for s in samples) + ")"
    return {"organism": organism, "tissue_summary": tissue_summary, "mode_description": MODE_DESCRIPTIONS[mode],
            "evidence_notes": "\n".join(notes), "candidate_rule": candidate_rule, "candidates_block": cand_block,
            "label_rule": label_rule, "schema": response_schema(labels if closed else None),
            "sample_tissue": {s["name"]: s["tissue"] for s in samples}, "usable": usable}


def build_request(ctx, batch, name, ext=None):
    """(name, system, user, schema, factor ids) for one batch; factors outside the batch are listed for contrast.
    ext=None: exactly cartloader's request. ext (cartoagent) = {"notes": block appended to the evidence notes,
    "factors": {id: dict for the trailing EXT_KEY key}, "trailer": text appended after the last line}."""
    ids = {p["factor"] for p in batch}
    others = [p for p in ctx["usable"] if p["factor"] not in ids]
    digest = ""
    if others:
        digest = ("\nOther factors in the same dataset, for contrast only (do not annotate these):\n"
                  + "\n".join(digest_line(p) for p in others) + "\n")
    ext = ext or {}
    extra = ext.get("factors") or {}
    system, user = render(
        JOINT_PROMPT, organism=ctx["organism"], tissue_summary=ctx["tissue_summary"],
        mode_description=ctx["mode_description"], evidence_notes=ctx["evidence_notes"] + ext.get("notes", ""),
        candidate_rule=ctx["candidate_rule"], candidates_block=ctx["candidates_block"], label_rule=ctx["label_rule"],
        factors_block="\n".join(factor_line(p, ctx["sample_tissue"], extra.get(p["factor"])) for p in batch),
        digest_block=digest)
    return (name, system, user + ext.get("trailer", ""), ctx["schema"], [p["factor"] for p in batch])


def prompt_text(system, user):
    """A request as cartloader's --dry-run writes it (<stem>.llm/batchNN.prompt.txt)."""
    return f"# SYSTEM\n{system}\n\n# USER\n{user}\n"


def normalize_alias(raw):
    if not raw:
        return "Unknown"
    s = raw.strip().strip("`\"'").splitlines()[0].strip()
    if " " in s:
        s = "".join(p[:1].upper() + p[1:] for p in re.split(r"\s+", s) if p)
    s = re.sub(r"[^A-Za-z0-9+\-/]", "", s)
    return s or "Unknown"


def suffix_duplicates(pairs):
    counts = {}
    for _, a in pairs:
        counts[a] = counts.get(a, 0) + 1
    seen, out = {}, []
    for f, a in pairs:
        if counts[a] > 1:
            seen[a] = seen.get(a, 0) + 1
            a = f"{a}_{seen[a]}"
        out.append((f, a))
    return out


def is_unresolved(a):
    return a["label"] == UNRESOLVED or a["kind"] == "unresolved"


def to_annotations(profiles, usable, raw, candidate_labels, pending=None):
    usable_ids = {p["factor"] for p in usable}
    rows = []
    for p in profiles:
        f, ev = p["factor"], p["evidence"]
        base = {"factor": f, "marker_genes": ",".join(p["marker_genes"]), "abundance": ev.get("abundance", ""),
                "share": round(ev["share"], 6) if "share" in ev else "", "de_support": ev.get("de_support", ""),
                "n_de": ev.get("n_de", ""), "distribution": ev.get("distribution", ""),
                "found_in": ",".join(ev.get("found_in_samples", []))}
        a = raw.get(f)
        if a is None:
            why = (pending if pending and f in usable_ids else
                   "too few marker genes" if f not in usable_ids else "not returned by the model")
            rows.append({**base, "status": "pending" if pending and f in usable_ids else "unfitted", "label": "",
                         "alias": UNRESOLVED, "kind": "", "compartment": "", "confidence": "", "key_genes": "",
                         "alternatives": "", "rationale": why, "in_candidate_set": ""})
            continue
        unresolved = is_unresolved(a)
        status = "unfitted" if unresolved else ("ambiguous" if a["confidence"] == "low" else "assigned")
        alts = "; ".join(f"{x['label']} [{x['kind']}, {x['confidence']}]" for x in a.get("alternatives", []))
        rows.append({**base, "status": status, "label": "" if unresolved else a["label"],
                     "alias": UNRESOLVED if unresolved else normalize_alias(a["alias"]),
                     "kind": "" if unresolved else a["kind"],
                     "compartment": "" if unresolved else a.get("compartment", ""),
                     "confidence": CONFIDENCE_LEVELS[a["confidence"]], "key_genes": ",".join(a.get("key_genes", [])),
                     "alternatives": alts, "rationale": a["rationale"],
                     "in_candidate_set": (a["label"] in candidate_labels) if candidate_labels else ""})
    cols = ["factor", "status", "alias", "label", "kind", "compartment", "confidence", "key_genes", "alternatives",
            "rationale", "in_candidate_set", "abundance", "share", "de_support", "n_de", "distribution", "found_in",
            "marker_genes"]
    return pd.DataFrame(rows)[cols]


def alias_table(table):
    """cartloader's alias TSV: index<TAB>alias in table order, repeated aliases suffixed _1, _2, ..."""
    return pd.DataFrame(suffix_duplicates(list(zip(table["factor"], table["alias"]))), columns=["index", "alias"])


# ---- generate_candidate_labels_with_llm.py (candidates.v1), verbatim

CANDIDATE_PROMPT = """# SYSTEM
You are an expert in single-cell and spatial transcriptomics and in ${organism} tissue biology. You build reference label lists that a classifier will later use to annotate latent factors (topics) learned from spatial transcriptomics of a tissue. Labels must be biologically precise, mutually distinguishable, and useful at the resolution such factors usually resolve.

# USER
Build a Candidate Set for this tissue.

Organism: ${organism}
Tissue context: ${tissue_context}
Annotation mode: ${mode_description}

What to include:
${mode_guidance}
- Aim for ${min_candidates}-${max_candidates} candidates. Cover the tissue thoroughly; prefer distinct, well-supported entities over near-duplicates.
- If the tissue is a tumour, include malignant/tumour cell states typical of this cancer (lineage, differentiation, proliferative, EMT-like, hypoxic, stress, oncofetal / cancer-testis antigen programs) as well as the non-malignant compartments.
- Include a small number of non-biological or low-information labels that latent factors often capture (e.g. low-count background / ambient signal, mitochondrial or ribosomal content), so they are not forced onto real cell types.

For every candidate give:
- label: UpperCamelCase, at most 40 characters, no spaces (e.g. AlveolarType2Cell, CD8TExhausted, G2MCellCycleProgram).
- alias: a terse display form of the label, at most 24 characters (may equal label).
- kind: "cell_type" or "program".
- description: one sentence stating what the entity is AND what distinguishes it from the most similar other candidates in this list.
- canonical_markers: 5-10 characteristic genes, most specific first, as official ${organism} gene symbols (${symbol_case}). Prefer genes that are specific to this entity within this tissue over ubiquitous ones.

Return only the JSON object required by the schema.
"""
_CELL_TYPE_GUIDANCE = (
    "- Cell types and cell states expected in this tissue (epithelial, stromal, vascular, immune, neural, "
    "tissue-specific), at the resolution latent factors usually resolve (major types plus well-known subtypes/states)."
)
_PROGRAM_GUIDANCE = (
    "- Transcriptional programs that commonly appear as latent factors: cell-cycle phases, proliferation, "
    "hypoxia/glycolysis, interferon and inflammatory responses, stress and immediate-early responses, EMT, "
    "ribosome biogenesis/translation, RNA processing, metabolic programs, tissue-specific differentiation or "
    "secretory programs."
)
MODE_GUIDANCE = {"cell_type": _CELL_TYPE_GUIDANCE, "program": _PROGRAM_GUIDANCE,
                 "either": _CELL_TYPE_GUIDANCE + "\n" + _PROGRAM_GUIDANCE}
CANDIDATES_SCHEMA = {
    "type": "object",
    "properties": {"candidates": {"type": "array", "items": {
        "type": "object",
        "properties": {
            "label": {"type": "string"},
            "alias": {"type": "string"},
            "kind": {"type": "string", "enum": ["cell_type", "program"]},
            "description": {"type": "string"},
            "canonical_markers": {"type": "array", "items": {"type": "string"}},
        },
        "required": ["label", "alias", "kind", "description", "canonical_markers"],
        "additionalProperties": False,
    }}},
    "required": ["candidates"],
    "additionalProperties": False,
}
# annotate_factors_with_llm.generate_candidates passes these to generate()
CANDIDATE_MIN, CANDIDATE_MAX = 80, 200
EFFORT_ORDER = ("low", "medium", "high", "xhigh", "max")


def symbol_case(organism):
    o = organism.lower()
    if o in ("human", "homo sapiens", "hs"):
        return "HGNC, upper case, e.g. EPCAM"
    if o in ("mouse", "mus musculus", "mm", "rat"):
        return "MGI, capitalised, e.g. Epcam"
    return "official symbols in the organism's convention"


def normalize_tissue(t):
    return re.sub(r"\s+", " ", t.strip().lower())


def _safe(name):
    return re.sub(r"[^A-Za-z0-9._-]+", "-", name).strip("-") or "unknown"


def cache_key(organism, tissue, mode):
    """cartloader cache_key: what identifies a candidate list."""
    return {"organism": organism.strip().lower(), "tissue_context": normalize_tissue(tissue),
            "annotation_mode": mode, "prompt_version": CANDIDATE_PROMPT_VERSION}


def cache_path(cache_dir, key, model, effort):
    """cartloader cache_path: <cache_dir>/<model>/<effort>/candidates/<organism>/<mode>/<tissue>__<version>.json
    (the layout jevanno's cache shares)."""
    slug = re.sub(r"[^a-z0-9]+", "-", key["tissue_context"]).strip("-")
    return os.path.join(cache_dir, _safe(model), _safe(effort), "candidates", key["organism"],
                        key["annotation_mode"], f"{slug}__{key['prompt_version']}.json")


def candidate_request(organism, tissue, mode, min_candidates=CANDIDATE_MIN, max_candidates=CANDIDATE_MAX):
    """(system, user) of generate_candidate_labels_with_llm.generate for one tissue."""
    return render(CANDIDATE_PROMPT, organism=organism, tissue_context=tissue,
                  min_candidates=min_candidates, max_candidates=max_candidates,
                  mode_description=MODE_DESCRIPTIONS[mode], mode_guidance=MODE_GUIDANCE[mode],
                  symbol_case=symbol_case(organism))


def candidate_postprocess(data, tissue, mode):
    """generate()'s post-processing of the answer: normalised labels, duplicates and 'Unknown' dropped,
    kind forced to the mode unless it is 'either'."""
    seen, cands = set(), []
    for it in data["candidates"]:
        label = normalize_alias(it["label"])
        if label in seen or label == "Unknown":
            continue
        seen.add(label)
        cands.append({"label": label, "alias": normalize_alias(it.get("alias") or label),
                      "description": it["description"].strip(),
                      "canonical_markers": [g.strip() for g in it["canonical_markers"] if g.strip()],
                      "kind": it["kind"] if mode == "either" else mode,
                      "tissues": [normalize_tissue(tissue)], "source": "tissue"})
    return cands
