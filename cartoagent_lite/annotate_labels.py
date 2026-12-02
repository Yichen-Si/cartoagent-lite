#!/usr/bin/env python3
# Provenance: FAMILY_NOTES, layer_description, ext_notes, output_trailer, ext_for_request, requests (the loop of
#   build_evidence), evidence_table and json_default are moved 2026-12-02 from seqscope/cartoagent
#   cartoagent/annotate/evidence.py (MIT) at 4659b1c, which adapted miniagent/annotate.py. Transform: adapt (the
#   command to run next and the extra rules are arguments). cartoagent now takes them from here through
#   cartoagent/lite.py. Reading a deployed Dataset (read_inputs, current_names, build), the plain names table
#   (names_rows, merge_names), the settings files and the script are new. See PROVENANCE.tsv.
"""annotate_labels — name every label of one model at once: the evidence, the prompt, the checks and DRAFT names.

    python3 cartoagent_lite/annotate_labels.py evidence --dataset ADDRESS --model MODEL --organism human
        --tissue "TISSUE (CONDITION)" [--mode cell_type|program|either] [--candidates FILE ..] [--closed]
        [--batch-size N] [--out-dir DIR] [--work-dir DIR]
    python3 cartoagent_lite/annotate_labels.py apply OUT.annotations.json [OUT.batch02.annotations.json ..]
        [--names-out FILE] [--annotator NAME] [--allow-errors]
    python3 cartoagent_lite/annotate_labels.py candidates --organism human --tissue "TISSUE" [--mode M]
        [--ingest RAW.json] --out FILE.json

No punkst and no molecules: `evidence` reads the two small tables a Dataset publishes for the model, its
gene-by-label counts and its marker table (when there is none, the markers are computed from the counts). It follows
cartloader's scheme for naming all labels jointly (annotate_scheme.py, prompt joint.v2): per label the marker genes,
its abundance, how many markers support it, and how specific each marker is. It writes

  <out>.evidence.json   everything below, and the batches      <out>.evidence.tsv   one row per label
  <out>.prompt.md       the prompt the annotator answers (or one <out>.batchNN.prompt.md per batch)
  <out>.schema.json     the JSON schema of the answer
  <out>.names.json      the names in use (the Dataset's own). Do not open it before the answer is written.
  <out>.evidence.settings.txt   the values used

The annotator (the agent of the session) reads the prompt and writes <out>.annotations.json. `apply` checks the
answer against the evidence (every label once, the schema, no gene that was not shown for the label) and writes

  <out>.validation.tsv  every error, warning and flag
  <out>.annotations.tsv, <out>.alias.tsv   cartloader's two tables
  <out>.review.tsv      the answer beside the name in use      <out>.diff.tsv   new name against the name in use
  <out>.names.tsv       the names table: K name status evidence_top_genes evidence_source note. Every new row
                        has the status `draft`. A row whose status is `approved` or `rejected` is never changed:
                        a different proposal goes into its note.
  <out>.apply.settings.txt

Only the user approves a name: they change `draft` to `approved` in the names table themselves, or say so.

One Dataset per run. For a Sample of a Multi-sample dataset whose model was fitted on all Samples together, the
tables read are the fit's: the evidence is that of the whole fit, without where each label is found across the
Samples. Exit 0 done; 2 wrong usage, a stop, or errors in the answer (one sentence on stderr after
`error: `).
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.util
import json
import re
import shlex
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

    from cartoagent_lite import annotate_review as V
    from cartoagent_lite import annotate_scheme as S

SCHEMA_VERSION = 2             # layout of the evidence JSON
MAX_PANEL_LIST = 1000          # the gene panel is listed in the prompt when it has at most this many genes
DEFAULT_MODE = {"lda": "either", "cell": "cell_type", "square": "cell_type", "external": "either"}
NAMES_COLUMNS = ("K", "name", "status", "evidence_top_genes", "evidence_source", "note")
KEPT_STATUSES = ("approved", "rejected")

FAMILY_NOTES = {
    "lda": ("- family: {model} is a pixel-level LDA model{shape} learned without cell segmentation and decoded "
            "per molecule. Its factors are transcriptional programs: a factor may coincide "
            "with a cell type, but it can also be a subcellular, cell-state or disease program. Name a cell type only "
            "when the markers clearly mark one cell type; otherwise name the program or state."),
    "cell": ("- family: {model} labels are Leiden clusters of segmented cells, i.e. cell types; their profiles are "
             "the clusters' pseudobulk. Read \"factor\" as \"cluster\". Mixed clusters are common (spill-over from "
             "neighbouring cells, doublets, a whole compartment in one cluster): say so in the label rather than "
             "picking one type."),
    "square": ("- family: {model} labels are clusters of fixed-size square bins (e.g. SpaceRanger 16 or 8 µm squares), "
               "i.e. cell types; their profiles are the clusters' pseudobulk. Read \"factor\" as \"cluster\". A square "
               "often spans parts of several cells, so clusters that mix neighbouring cell types are expected: say so "
               "in the label rather than picking one type."),
    "external": ("- family: {model} is an external model (for example single-cell clusters or another dataset's "
                 "profiles projected onto these data). Its labels can be cell types or programs depending on how it "
                 "was made: check the source, and ask the user when it is unclear. Read each label with that in mind."),
}


class AnnotateError(ValueError):
    """An input or option is unusable; str(e) is one sentence."""


# =====================================================================================================
# The parts of the prompt that are not cartloader's (moved from cartoagent; cartoagent calls them)
# =====================================================================================================

def layer_description(family, kind="decode"):
    """What the labels of a layer are, by model family; kind 'cell' = every molecule carries its cell's cluster."""
    if family == "cell":
        if kind == "cell":
            return ("Leiden clusters of segmented cells (cell types); every molecule of a cell carries its cell's "
                    "cluster, molecules outside cells are unlabelled")
        return "Leiden clusters of segmented cells (cell types), their cluster profiles decoded per pixel"
    if family == "square":
        return ("clusters of fixed-size square bins (cell types, mixtures at bin boundaries); every molecule "
                "carries its square's cluster")
    if family == "lda":
        return "transcriptional programs of a pixel-level LDA model, learned without segmentation, decoded per molecule"
    return "labels of an external model (cell types or programs, depending on the source) decoded per molecule"


def ext_notes(evi, add):
    """The block under annotate_scheme.EXT_HEADING: family note, layer and sources, gene panel, then the notes of
    the additions (add = {"notes": [text], ...})."""
    model = evi["model_id"]
    m = re.fullmatch(r"t(\d+)-f(\d+)", str(model))
    shape = f" ({m.group(1)} um hexagons, {m.group(2)} factors)" if m else ""
    lines = [FAMILY_NOTES.get(evi["family"], FAMILY_NOTES["external"]).format(model=model, shape=shape)]
    prof = Path(evi["sources"]["model"]).name if evi["sources"]["model"] else "none"
    de = evi["sources"]["de"]
    de = Path(de).name if de and Path(de).exists() else de
    lines.append(f"- layer: dataset {evi['dataset']}, layer {evi['layer']} ({evi['layer_description']}; "
                 f"{evi['n_labels']} labels). Profiles: {prof}; DE: {de}.")
    if evi["sources"].get("evidence_source"):
        lines.append(f"- evidence_source: {evi['sources']['evidence_source']}.")
    if evi["samples"]:
        lines.append("- per-sample profiles (distribution, markers_by_sample): " + "; ".join(
            f"{s}: {v['what']}" for s, v in evi["sources"]["samples"].items()) + ".")
    genes = evi["panel_genes"]
    if len(genes) <= MAX_PANEL_LIST:
        lines.append(f"- gene panel ({len(genes)} genes in the profiles; genes absent from this list cannot appear in "
                     f"any evidence): {', '.join(genes)}")
    else:
        lines.append(f"- gene panel: {len(genes)} genes (whole transcriptome or a large panel; not listed).")
    nm = evi.get("not_measured") or {}
    if nm.get("factors"):
        lines.append(f"- NOT MEASURED HERE: {nm['n_not_measured']} of the {nm['n_model_genes']} genes in these "
                     "profiles are not measured in this Dataset (not on its gene panel). They describe the data "
                     "the profiles were made from, not this tissue. The marker genes concerned, per factor, are "
                     "listed below: you may read them as a hint to the identity, but never put one in a label or "
                     "an alias, and do not cite it as seen in these data. "
                     + "; ".join(f"{f}: {', '.join(g)}" for f, g in nm["factors"].items()))
    if add["notes"]:
        lines.append(f"- cartoagent: a trailing \"{S.EXT_KEY}\" key on a factor line holds evidence computed by "
                     "cartoagent:")
        lines += add["notes"]
    return f"\n\n{S.EXT_HEADING}\n" + "\n".join(lines) + "\n"


def output_trailer(evi, stem, out, name, n_batches, apply_command, rules=()):
    """The block under annotate_scheme.EXT_RULES_HEADING: the extra numbered rules, where to write the answer, the
    command to run next (`apply_command` and the answer files) and the schema."""
    ann = f"{stem}.annotations.json"
    if n_batches == 1:
        nxt = f"    {apply_command} {ann}"
    else:
        allf = " ".join(f"{out}.batch{i:02d}.annotations.json" for i in range(1, n_batches + 1))
        nxt = (f"This is {name} of {n_batches}; the other batches have their own prompt files. When every batch "
               f"has its file, run:\n    {apply_command} {allf}")
    rules = "".join(r.rstrip("\n") + "\n" for r in rules)
    return (f"\n\n{S.EXT_RULES_HEADING}\n{rules}Output: write only the JSON object required by the schema below to "
            f"`{ann}` (UTF-8). Then run:\n{nxt}\n\nResponse schema (JSON Schema):\n```json\n"
            f"{json.dumps(evi['schema'], indent=1)}\n```")


def ext_for_request(evi, add, stem, out, name, n_batches, apply_command, rules=()):
    return {"notes": ext_notes(evi, add), "factors": add["factors"],
            "trailer": output_trailer(evi, stem, out, name, n_batches, apply_command, rules)}


def requests(evi, ctx, usable, batch_size, out, add=None, apply_command="", rules=()):
    """The batches of an evidence dict: [{name, factors, prompt, annotations, text}], one prompt per batch
    (<out>.prompt.md, or <out>.batchNN.prompt.md). add=None: cartloader's text alone; else the additions
    {"factors": {id: values}, "notes": [text]} and the trailer are fenced in (ext_for_request)."""
    reqs = []
    batches = S.make_batches(usable, batch_size)
    for i, b in enumerate(batches, 1):
        name = f"batch{i:02d}"
        stem = str(out) if len(batches) == 1 else f"{out}.{name}"
        ext = (ext_for_request(evi, add, stem, out, name, len(batches), apply_command, rules)
               if add is not None else None)
        req = S.build_request(ctx, b, name, ext)
        reqs.append({"name": name, "factors": req[4], "prompt": f"{stem}.prompt.md",
                     "annotations": f"{stem}.annotations.json", "text": S.prompt_text(req[1], req[2])})
    return reqs


def _flat(v):
    if isinstance(v, (list, tuple)):
        return ",".join(map(str, v))
    if isinstance(v, dict):
        return json.dumps(v, ensure_ascii=False)
    return v


def evidence_table(evi):
    """One row per label: cartloader's evidence plus the additions (no names). An addition's dict value becomes one
    column per item (<key>_<item>), a list a comma list."""
    rows = []
    usable = set(evi["usable"])
    for p in evi["profiles"]:
        f, ev = p["factor"], p["evidence"]
        r = {"factor": f, "usable": f in usable, "abundance": ev.get("abundance", ""),
             "share": round(ev["share"], 6) if "share" in ev else "", "de_support": ev.get("de_support", ""),
             "n_de": ev.get("n_de", ""), "distribution": ev.get("distribution", ""),
             "found_in": ",".join(ev.get("found_in_samples", [])), "marker_genes": ",".join(p["marker_genes"]),
             "specificity": ",".join(f"{g}:{c}" for g, c in ev.get("marker_specificity", {}).items()),
             "markers_by_sample": "; ".join(f"{s}: {','.join(g)}" for s, g in ev.get("markers_by_sample", {}).items())}
        miss = ((evi.get("not_measured") or {}).get("factors") or {}).get(str(f))
        if miss:
            r["not_measured"] = ",".join(miss)
        for key, v in (evi.get("ext") or {}).get(f, {}).items():
            if isinstance(v, dict):
                for sub, x in v.items():
                    r[f"{key}_{sub}"] = _flat(x)
            else:
                r[key] = _flat(v)
        rows.append(r)
    return pd.DataFrame(rows)


def json_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (set, frozenset)):
        return sorted(o)
    return str(o)


# =====================================================================================================
# A deployed Dataset: its tables, its names
# =====================================================================================================

def _first(entry, keys):
    return next((k for k in keys if entry.get(k)), None)


def _fetch(catalog, value, work):
    """A file named in the Catalog, copied into `work` under its own name. Returns (path, link)."""
    link = catalog.link(value)
    p = Path(work) / Path(str(value).split("?")[0]).name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(catalog.read(value))
    return p, link


def read_inputs(catalog, model, family, work):
    """The two tables cartloader reads for a model, from its Catalog entry: the gene-by-label table (`model` of a
    factor model; the cluster pseudobulk `post` of a cell or square-bin model) and the marker table (`de`); a
    `shared_` table of a Sample of a joint fit comes first. Returns {matrix, de, model, de_path, model_link,
    de_link, model_key, de_key} (de None when no marker table is published: it is computed from the counts)."""
    entry = catalog.factor(model)
    mkeys = ("shared_post", "post") if family in ("cell", "square") else ("model",)
    mkey, dkey = _first(entry, mkeys), _first(entry, ("shared_de", "de"))
    if mkey is None:
        raise AnnotateError(f"Model {model} publishes no gene-by-label table (no `{mkeys[-1]}` entry in the "
                            "Catalog), so there is no evidence to read; the installed cartoagent command can "
                            "count it from the molecules.")
    mpath, mlink = _fetch(catalog, entry[mkey], work)
    try:
        matrix = S.read_gene_by_factor(mpath)
    except (ValueError, KeyError, IndexError, OSError) as e:
        raise AnnotateError(f"The gene-by-label table {mlink} cannot be read ({e}).") from None
    de = dpath = dlink = None
    if dkey:
        dpath, dlink = _fetch(catalog, entry[dkey], work)
        try:
            de = S.read_de(dpath)
        except (ValueError, KeyError, OSError) as e:
            raise AnnotateError(f"The marker table {dlink} cannot be read ({e}).") from None
    return {"matrix": matrix, "de": de, "model": mpath, "de_path": dpath, "model_link": mlink, "de_link": dlink,
            "model_key": mkey, "de_key": dkey}


def current_names(catalog, model, factors):
    """{label id: {current, source, status, alias, alias_ai}}: the Dataset's own names. `alias` is its reviewed
    names table (source catalog_alias, status published), `alias_ai` the one written by an AI (status draft); a
    label with neither keeps its number (source K)."""
    from cartoagent_lite import dotplot as dp
    entry = catalog.factor(model)
    got = {k: (dp._alias_names(catalog.table(entry[k])) if entry.get(k) else {}) for k in ("alias", "alias_ai")}
    out = {}
    for f in factors:
        k = int(f) if str(f).lstrip("-").isdigit() else None
        manual, ai = str(got["alias"].get(k, "") or ""), str(got["alias_ai"].get(k, "") or "")
        cur, src, status = (manual, "catalog_alias", "published") if manual else (
            (ai, "alias_ai", "draft") if ai else (str(f), "K", None))
        out[str(f)] = {"current": cur, "source": src, "status": status, "alias": manual, "alias_ai": ai}
    return out


def build(catalog, dataset, model, out, organism, tissue, work, mode=None, candidates=(), closed=False, top_n=10,
          primary_rank="Chi2", secondary_rank="FoldChange", min_markers=5, no_specificity=False, batch_size=0,
          apply_command=""):
    """The evidence of every label of `model` (a dict that write() writes, with `names` and each batch's `text`)."""
    from cartoagent_lite import datasets as D
    mid = model[:-5] if str(model).endswith("-cell") else str(model)
    entry = catalog.factor(mid)
    family = D.model_family(mid, entry)
    if mode is not None and mode not in S.MODE_DESCRIPTIONS:
        raise AnnotateError(f"--mode must be one of {', '.join(S.MODE_DESCRIPTIONS)}.")
    mode_source = "--mode" if mode else f"family default ({family})"
    mode = mode or DEFAULT_MODE[family]
    src = read_inputs(catalog, mid, family, work)
    try:
        bundle = S.build_profiles(src["matrix"], src["de"], [], {}, tissue=tissue, top_n=top_n, primary=primary_rank,
                                  secondary=secondary_rank, no_specificity=no_specificity)
    except ValueError as e:
        raise AnnotateError(f"The evidence cannot be built from the tables of {mid} ({e}).") from None
    factors = [p["factor"] for p in bundle.profiles]
    missing = [c for c in candidates if not Path(c).is_file()]
    if missing:
        raise AnnotateError(f"The candidate file {missing[0]} was not found.")
    try:
        cands = S.load_candidates([str(c) for c in candidates], bundle.genes) if candidates else []
    except (ValueError, KeyError) as e:
        raise AnnotateError(f"The candidate labels cannot be read ({e}); the file must be the one "
                            "`annotate_labels.py candidates --ingest` writes.") from None
    usable = [p for p in bundle.profiles if len(p["marker_genes"]) >= min_markers]
    if not usable:
        raise AnnotateError(f"No label of {mid} has {min_markers} marker genes, so there is nothing to name.")
    try:
        ctx = S.prompt_context(usable, [], bundle.tissues, cands, organism, mode, closed)
    except S.SchemeError as e:
        raise AnnotateError(f"{e}.") from None
    colors = {}
    if entry.get("rgb"):
        try:
            colors = S.read_rgb(_fetch(catalog, entry["rgb"], work)[0])
        except (ValueError, KeyError, OSError):
            colors = {}
    kind = "cell" if str(model).endswith("-cell") else "decode"
    evi = {
        "schema_version": SCHEMA_VERSION, "created": dt.datetime.now().isoformat(timespec="seconds"),
        "dataset": catalog.address.catalog_id, "dataset_id": catalog.address.catalog_id, "catalog": dataset,
        "sample": None, "samples": [], "layer": str(model), "layer_kind": kind, "model": mid, "model_id": mid,
        "family": family, "layer_description": layer_description(family, kind), "n_labels": len(factors),
        "organism": organism, "organism_source": "--organism", "tissues": bundle.tissues,
        "tissue_summary": ctx["tissue_summary"], "mode": mode, "mode_source": mode_source, "closed": bool(closed),
        "candidate_files": [str(c) for c in candidates], "candidates": cands, "schema": ctx["schema"],
        "sources": {"model": str(src["model"]), "model_link": src["model_link"], "model_key": src["model_key"],
                    "de": str(src["de_path"]) if src["de_path"] else "computed from the gene-by-label table "
                                                                      "(compute_de)",
                    "de_link": src["de_link"], "de_key": src["de_key"], "evidence_source": None, "samples": {},
                    "per_sample_ids": None},
        "params": {"top_n": top_n, "primary_rank": primary_rank, "secondary_rank": secondary_rank,
                   "min_markers": min_markers, "no_specificity": no_specificity, "no_sample_markers": True,
                   "batch_size": batch_size, "extensions": True, "multi_sample": False, "sample_source": None,
                   "sample_kind": None},
        "panel_genes": sorted(map(str, bundle.genes)), "not_measured": {}, "profiles": bundle.profiles,
        "usable": [p["factor"] for p in usable], "ext": {}, "ext_keys": [], "colors": colors,
        "prompt_source": dict(S.PROMPT_SOURCE), "made_by": "cartoagent-lite annotate_labels.py",
        "joint_fit": entry.get("analysis_type") == "multi-sample",
    }
    add = {"factors": {f: {} for f in factors}, "notes": [], "keys": []}
    evi["batches"] = requests(evi, ctx, usable, batch_size, out, add, apply_command)
    evi["names"] = current_names(catalog, mid, factors)
    evi["out"] = str(out)
    return evi


def write(evi, out):
    """<out>.evidence.json (no names), <out>.names.json, <out>.evidence.tsv, <out>.schema.json and one prompt per
    batch. Returns the paths."""
    from cartoagent_lite.tables import write_tsv
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    paths = []
    names = evi.pop("names", {})
    for b in evi["batches"]:
        Path(b["prompt"]).write_text(b.pop("text"), encoding="utf-8")
        paths.append(b["prompt"])
    p = Path(f"{out}.evidence.json")
    p.write_text(json.dumps(evi, indent=1, default=json_default, ensure_ascii=False) + "\n", encoding="utf-8")
    paths.insert(0, str(p))
    paths.append(str(write_tsv(evidence_table(evi), f"{out}.evidence.tsv")))
    Path(f"{out}.schema.json").write_text(json.dumps(evi["schema"], indent=1) + "\n", encoding="utf-8")
    Path(f"{out}.names.json").write_text(json.dumps(names, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return paths + [f"{out}.schema.json", f"{out}.names.json"]


# =====================================================================================================
# The plain names table (every new row is a draft)
# =====================================================================================================

def _cell(v):
    return "" if v is None else str(v).replace("\t", " ").replace("\n", " ").strip()


def read_names_table(path):
    """Rows (dicts of text) of a names table; [] when the file does not exist."""
    p = Path(path)
    if not p.is_file():
        return []
    lines = [ln for ln in p.read_text(encoding="utf-8-sig").splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    cols = lines[0].split("\t")
    if "K" not in cols or "name" not in cols:
        raise AnnotateError(f"The names table {path} needs the columns K and name in its first line.")
    rows = [dict(zip(cols, ln.split("\t") + [""] * len(cols))) for ln in lines[1:]]
    bad = next((r["K"] for r in rows if not re.fullmatch(r"\d+", r["K"].strip())), None)
    if bad is not None:
        raise AnnotateError(f"The names table {path} has the K value '{bad}', which is not a whole number.")
    return rows


def merge_names(path, proposals, today=None):
    """Write the proposals {K: {name, evidence_top_genes, evidence_source, note}} into the names table at `path` as
    rows with the status draft. A row that is approved or rejected stays as it is (a different proposal is added to
    its note); every other row is replaced; rows of other K are kept. Returns {added, updated, kept}."""
    rows = {int(r["K"]): r for r in read_names_table(path)}
    extra = [c for r in rows.values() for c in r if c not in NAMES_COLUMNS]
    res = {"added": [], "updated": [], "kept": []}
    date = today or dt.date.today().isoformat()
    for k, v in sorted(proposals.items()):
        old = rows.get(int(k))
        if old is not None and old.get("status", "").strip().lower() in KEPT_STATUSES:
            res["kept"].append(int(k))
            if str(v["name"]).strip() != old["name"].strip():
                old["note"] = "; ".join(x for x in (old.get("note", "").strip(),
                                                    f"proposed {date}: {v['name']}") if x)
            continue
        res["updated" if old is not None else "added"].append(int(k))
        rows[int(k)] = {**(old or {}), "K": str(int(k)), "status": "draft", **{c: v.get(c, "") for c in
                                                                              NAMES_COLUMNS if c in v}}
    cols = list(NAMES_COLUMNS) + list(dict.fromkeys(extra))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\t".join(cols) + "\n" + "".join(
        "\t".join(_cell(rows[k].get(c, "")) for c in cols) + "\n" for k in sorted(rows)), encoding="utf-8")
    return res


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# =====================================================================================================
# The script
# =====================================================================================================

def _parser():
    p = argparse.ArgumentParser(
        prog="annotate_labels.py",
        description="Name every label of one model at once: the evidence and the prompt (evidence), the checks and "
                    "the names table with draft names (apply), a list of candidate labels (candidates). No punkst.")
    sub = p.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("evidence", help="read the evidence of every label and write the prompt")
    e.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    e.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    e.add_argument("--model", required=True, metavar="MODEL", help="a model of the Dataset")
    e.add_argument("--organism", required=True, help="the organism, for example human or mouse (ask the user)")
    e.add_argument("--tissue", required=True, help="the tissue and condition, for example 'kidney (IgA "
                                                   "nephropathy)' (ask the user)")
    e.add_argument("--mode", choices=("cell_type", "either", "program"),
                   help="what a label may be (default: cell_type for cell and square-bin clusters, else either)")
    e.add_argument("--candidates", nargs="+", default=[], metavar="FILE",
                   help="candidate label files (written by `candidates --ingest`)")
    e.add_argument("--closed", action="store_true", help="labels only from the candidates, or Unresolved")
    e.add_argument("--top-n", type=int, default=10, help="marker genes per ranking (default 10, cartloader's)")
    e.add_argument("--primary-rank", default="Chi2", help="first ranking column of the marker table (default Chi2)")
    e.add_argument("--secondary-rank", default="FoldChange", help="second ranking column (default FoldChange)")
    e.add_argument("--min-markers", type=int, default=5,
                   help="a label with fewer marker genes is not sent (default 5, cartloader's)")
    e.add_argument("--no-specificity", action="store_true", help="leave out the per-gene specificity")
    e.add_argument("--batch-size", type=int, default=0, help="labels per prompt (default 0: one prompt)")
    e.add_argument("--out-dir", default="results/annotate", metavar="DIR",
                   help="the results folder (default results/annotate)")
    e.add_argument("--work-dir", default="work/annotate", metavar="DIR",
                   help="the folder for copies of the Dataset's tables (default work/annotate)")
    e.add_argument("--name", help="first part of the file names (default: the model)")
    a = sub.add_parser("apply", help="check the annotator's answer and write the tables and the draft names")
    a.add_argument("annotations", nargs="+", metavar="ANNOTATIONS.json",
                   help="<out>.annotations.json, or every <out>.batchNN.annotations.json")
    a.add_argument("--names-out", metavar="FILE", help="the names table (default <out>.names.tsv)")
    a.add_argument("--annotator", default="agent", help="who wrote the answer (written into the settings file)")
    a.add_argument("--allow-errors", action="store_true",
                   help="write the review tables although the answer has errors (never the names table)")
    c = sub.add_parser("candidates", help="write the prompt for a list of candidate labels, or take in its answer")
    c.add_argument("--organism", required=True)
    c.add_argument("--tissue", required=True)
    c.add_argument("--mode", choices=("cell_type", "either", "program"), default="either")
    c.add_argument("--ingest", metavar="RAW.json", help="the annotator's answer to the candidate prompt")
    c.add_argument("--out", required=True, metavar="FILE.json", help="the candidate file to write")
    return p


def _script():
    return f"python3 {shlex.quote(sys.argv[0] or 'cartoagent_lite/annotate_labels.py')}"


def _open(dataset, catalog_dir):
    """(Catalog, address) of one Dataset. A Sample whose models were fitted on several Samples together is taken
    too: the two tables read here are the fit's, the same in each of its Samples."""
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    if not catalog_dir:
        dataset = cartostore.resolve_for_script(dataset)
    addr = bf.parse_address(dataset)
    fetch = bf.folder_fetcher(catalog_dir, addr.https_folder) if catalog_dir else bf.http_fetcher()

    def reading(url, start=None, length=None):
        print(f"read {url}", flush=True)
        return fetch(url, start, length)
    return bf.load_catalog(addr, reading, sample_of_multi=True), dataset


def _evidence(args):
    from cartoagent_lite import composition as C
    if args.top_n < 1 or args.min_markers < 1 or args.batch_size < 0:
        raise AnnotateError("--top-n and --min-markers must be 1 or more and --batch-size 0 or more.")
    if not args.organism.strip() or not args.tissue.strip():
        raise AnnotateError("--organism and --tissue must not be empty; ask the user for them.")
    catalog, dataset = _open(args.dataset, args.catalog_dir)
    out = Path(args.out_dir) / (args.name or C._safe(args.model))
    work = Path(args.work_dir) / C._safe(args.model)
    evi = build(catalog, dataset, args.model, out, args.organism.strip(), args.tissue.strip(), work, mode=args.mode,
                candidates=args.candidates, closed=args.closed, top_n=args.top_n, primary_rank=args.primary_rank,
                secondary_rank=args.secondary_rank, min_markers=args.min_markers,
                no_specificity=args.no_specificity, batch_size=args.batch_size, apply_command=f"{_script()} apply")
    paths = write(evi, out)
    src, par = evi["sources"], evi["params"]
    st = Path(f"{out}.evidence.settings.txt")
    st.write_text("\n".join([
        f"dataset: {dataset}", f"model: {evi['layer']} ({evi['n_labels']} labels; family {evi['family']})",
        f"organism: {evi['organism']}", f"tissue: {evi['tissue_summary']}",
        f"mode: {evi['mode']} ({evi['mode_source']})",
        f"gene-by-label table: {src['model_link']} (Catalog key `{src['model_key']}`)",
        "marker table: " + (f"{src['de_link']} (Catalog key `{src['de_key']}`)" if src["de_link"] else src["de"]),
        f"candidates: {', '.join(evi['candidate_files']) or 'none'}; closed: {evi['closed']}",
        f"top_n: {par['top_n']}; primary_rank: {par['primary_rank']}; secondary_rank: {par['secondary_rank']}; "
        f"min_markers: {par['min_markers']}; no_specificity: {par['no_specificity']}; batch_size: "
        f"{par['batch_size']}",
        f"labels sent: {len(evi['usable'])} of {evi['n_labels']}",
        "joint fit: " + ("yes: the model was fitted on several Samples together and the two tables are the fit's; "
                         "where each label is found across the Samples is not part of this evidence"
                         if evi["joint_fit"] else "no"),
        f"prompt: cartloader {S.PROMPT_VERSION} ({S.CARTLOADER_SCRIPT})",
        "", "The evidence comes from the fit of the model on the whole data. The names in use are in the "
            ".names.json file; the prompt leaves them out on purpose."]) + "\n", encoding="utf-8")
    paths.append(str(st))
    print(f"{evi['layer']}: {evi['n_labels']} labels, {len(evi['usable'])} sent in {len(evi['batches'])} prompt(s); "
          f"mode {evi['mode']}")
    for p_ in paths:
        print(p_)
    print("next: read the prompt(s), write the answer file(s) named in them, then run `apply`")
    return 0


def _apply(args):
    from cartoagent_lite.tables import write_tsv
    files = [Path(f) for f in args.annotations]
    stems = {V.stem(f) for f in files}
    if len(stems) != 1:
        raise AnnotateError("The annotation files belong to different runs; give the files of one evidence file.")
    out = stems.pop()
    evi_path = Path(f"{out}.evidence.json")
    try:
        evi = V.load_json(evi_path, "The evidence file")
        names_path = Path(f"{out}.names.json")
        names = V.load_json(names_path, "The names file") if names_path.is_file() else {}
        answers = [(str(f), V.load_json(f, "The annotations file")) for f in files]
    except V.ReviewError as e:
        raise AnnotateError(f"{e}.") from None
    if evi.get("schema_version") != SCHEMA_VERSION or "profiles" not in evi:
        raise AnnotateError(f"{evi_path} is not an evidence file of this version; run `evidence` again.")
    raw, summaries, issues = V.merge_answers(evi, answers)
    paths = [str(write_tsv(V.validation_table(issues), f"{out}.validation.tsv"))]
    cnt = V.counts(issues)
    if cnt["error"] and not args.allow_errors:
        first = next(f"{'label ' + str(f) + ': ' if f is not None else ''}{m}" for f, s, m in issues if s == "error")
        raise AnnotateError(f"The answer has {cnt['error']} error(s), listed in {out}.validation.tsv (the first: "
                            f"{first}); correct the answer file and run apply again.")
    usable = [p for p in evi["profiles"] if p["factor"] in set(evi["usable"])]
    table = S.to_annotations(evi["profiles"], usable, raw, {c["label"] for c in evi.get("candidates") or []})
    table.to_csv(f"{out}.annotations.tsv", sep="\t", index=False)
    S.alias_table(table).to_csv(f"{out}.alias.tsv", sep="\t", index=False)
    rt = V.review_table(evi, raw, issues, names)
    paths += [f"{out}.annotations.tsv", f"{out}.alias.tsv", str(write_tsv(rt, f"{out}.review.tsv")),
              str(write_tsv(V.diff_table(rt), f"{out}.diff.tsv"))]
    res = None
    names_out = args.names_out or f"{out}.names.tsv"
    if not cnt["error"]:
        source = f"annotate_labels.py apply {Path(out).name}.annotations.tsv (evidence sha256 {_sha(evi_path)[:12]})"
        try:
            props = V.names_proposals(rt, source)
        except ValueError:
            raise AnnotateError(f"The label ids of {evi['layer']} are not whole numbers, so no names table can be "
                                "written.") from None
        res = merge_names(names_out, props)
        paths.append(str(names_out))
    status = table["status"].value_counts().to_dict()
    changed = int((rt["vs_current"] == "different").sum())
    st = Path(f"{out}.apply.settings.txt")
    st.write_text("\n".join([
        f"dataset: {evi.get('catalog')}", f"model: {evi['layer']}", f"annotator: {args.annotator}",
        f"evidence: {evi_path.name} (sha256 {_sha(evi_path)})",
        "answers: " + ", ".join(f"{f.name} (sha256 {_sha(f)[:12]})" for f in files),
        f"allow_errors: {args.allow_errors}",
        "labels: " + ", ".join(f"{v} {k}" for k, v in status.items()),
        f"issues: {cnt['error']} error(s), {cnt['warning']} warning(s), {cnt['flag']} flag(s)",
        f"names table: {names_out if res else 'not written (the answer has errors)'}"
        + (f" (draft rows added {len(res['added'])}, replaced {len(res['updated'])}, approved or rejected rows kept "
           f"{len(res['kept'])})" if res else ""),
        "", "Every name is a draft until the user approves it."]) + "\n", encoding="utf-8")
    paths.append(str(st))
    print(f"{evi['layer']}: {len(table)} labels ({', '.join(f'{v} {k}' for k, v in status.items())}); {changed} "
          f"differ from the name in use; {cnt['error']} error(s), {cnt['warning']} warning(s), {cnt['flag']} flag(s)")
    for p_ in paths:
        print(p_)
    print("next: show the user the diff table; every name is a draft until the user approves it")
    return 0


def _candidates(args):
    out = Path(args.out)
    stem = str(out)[:-5] if str(out).endswith(".json") else str(out)
    if not args.ingest:
        system, user = S.candidate_request(args.organism, args.tissue, args.mode)
        raw = f"{stem}.raw.json"
        trailer = (f"\n\n{S.EXT_RULES_HEADING}\nWrite only the JSON object required by the schema below to `{raw}` "
                   f"(UTF-8). Then run:\n    {_script()} candidates --organism {shlex.quote(args.organism)} --tissue "
                   f"{shlex.quote(args.tissue)} --mode {args.mode} --ingest {shlex.quote(raw)} --out "
                   f"{shlex.quote(str(out))}\n\nResponse schema (JSON Schema):\n```json\n"
                   f"{json.dumps(S.CANDIDATES_SCHEMA, indent=1)}\n```")
        out.parent.mkdir(parents=True, exist_ok=True)
        Path(f"{stem}.prompt.md").write_text(S.prompt_text(system, user + trailer), encoding="utf-8")
        Path(f"{stem}.schema.json").write_text(json.dumps(S.CANDIDATES_SCHEMA, indent=1) + "\n", encoding="utf-8")
        print(f"{stem}.prompt.md\n{stem}.schema.json\nnext: answer the prompt, then run the command at its end")
        return 0
    try:
        raw = V.load_json(args.ingest, "The candidate answer")
    except V.ReviewError as e:
        raise AnnotateError(f"{e}.") from None
    issues = []
    V.check_schema(raw, S.CANDIDATES_SCHEMA, "$", issues)
    errs = [m for _, s, m in issues if s == "error"]
    if errs:
        raise AnnotateError(f"The candidate answer does not follow the schema ({errs[0]}).")
    cands = S.candidate_postprocess(raw, args.tissue, args.mode)
    if not cands:
        raise AnnotateError("The candidate answer holds no usable label.")
    doc = {"schema_version": 1, "key": S.cache_key(args.organism, args.tissue, args.mode), "candidates": cands,
           "generated_by": {"model": "agent", "created_at": dt.datetime.now().isoformat(timespec="seconds"),
                            "tissue_context_as_given": args.tissue,
                            "prompt": f"{S.CARTLOADER_CANDIDATES_SCRIPT} CANDIDATE_PROMPT "
                                      f"({S.CANDIDATE_PROMPT_VERSION})"}}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"{len(cands)} candidate labels\n{out}")
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: annotate_labels.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import dotplot as dp
    args = _parser().parse_args(argv)
    try:
        return {"evidence": _evidence, "apply": _apply, "candidates": _candidates}[args.cmd](args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (AnnotateError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:
        if type(e).__name__ not in ("CompositionError", "DotplotError", "DatasetsError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
