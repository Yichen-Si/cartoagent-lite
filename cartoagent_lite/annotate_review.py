# Provenance: moved 2026-12-02 from seqscope/cartoagent cartoagent/annotate/review.py (MIT) at 4659b1c, which adapted
#   miniagent/annotate.py (section 'apply'). Transform: adapt (the error is ReviewError). cartoagent now takes this code
#   from here through cartoagent/lite.py. See PROVENANCE.tsv.
"""annotate_review — checks and review tables for an annotations JSON (the answer an annotator wrote from the prompt
of annotate_labels.py or of `cartoagent annotate evidence`).

validate() checks one answer against the evidence: cartloader's response schema, the labels the batch asked for, and
the genes the prompt showed. merge_answers() joins the answers of several batches as cartloader does. The tables:

  review_table      cartloader's annotation of each label plus the name in use, the Dataset's AI and manual
                    names, the flags and new_name (the label, or 'Unresolved (G1+ G2+)')
  diff_table        new_name against the name in use and the AI name: same / similar / different
  validation_table  every issue (error, warning, flag) with its label
  names_proposals   draft rows for a names table (K name evidence_top_genes evidence_source note)
  store_labels      {K: {label, confidence, evidence}} of the labels the annotator named

Issues are (label id or None, severity, message); severity is error, warning or flag (low confidence, Unresolved,
a duplicate name, a key gene that was not shown, ...).
"""

import difflib
import json
import re
from pathlib import Path

import sys

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cartoagent_lite import annotate_scheme as S  # noqa: E402


class ReviewError(ValueError):
    """A file cannot be read as what it should be; str(e) is one sentence."""


SEVERITIES = ("error", "warning", "flag")
REVIEW_COLUMNS = ["factor", "status", "new_name", "label", "alias", "kind", "compartment", "confidence",
                  "confidence_score", "key_genes", "alternatives", "rationale", "current_name", "vs_current",
                  "ai_alias", "vs_ai_alias", "catalog_alias", "flags", "share", "abundance", "de_support", "n_de",
                  "distribution", "marker_genes", "color"]
DIFF_COLUMNS = ["factor", "current_name", "ai_alias", "new_name", "confidence", "kind", "compartment", "vs_current",
                "vs_ai_alias", "key_genes", "alternatives"]
MAX_ALIAS = 40          # cartloader asks for short CamelCase aliases
MAX_RATIONALE = 200     # cartloader's rule: one or two sentences
MAX_ALTERNATIVES = 3
# keys of cartoagent's additions (evidence "ext") whose value is a list of genes the prompt showed for the factor
GENE_LIST_KEYS = ("decoded_markers",)


# ---------------------------------------------------------------- schema

def _type_ok(v, t):
    return {"string": isinstance(v, str), "array": isinstance(v, list), "boolean": isinstance(v, bool),
            "object": isinstance(v, dict)}.get(t, True)


def check_schema(obj, schema, path, issues, k=None):
    """Minimal JSON-schema check (type, enum, required, additionalProperties, items); appends to `issues`."""
    t = schema.get("type")
    if t and not _type_ok(obj, t):
        issues.append((k, "error", f"{path}: expected {t}, got {type(obj).__name__}"))
        return
    if "enum" in schema and obj not in schema["enum"]:
        issues.append((k, "error", f"{path}: {obj!r} not in {schema['enum']}"))
    if t == "object":
        for r in schema.get("required", []):
            if r not in obj:
                issues.append((k, "error", f"{path}: missing '{r}'"))
        props = schema.get("properties", {})
        if schema.get("additionalProperties") is False:
            for x in obj:
                if x not in props:
                    issues.append((k, "warning", f"{path}: unexpected field '{x}' (ignored)"))
        for x, sub in props.items():
            if x in obj:
                check_schema(obj[x], sub, f"{path}.{x}", issues, k)
    if t == "array" and "items" in schema:
        for i, it in enumerate(obj):
            check_schema(it, schema["items"], f"{path}[{i}]", issues, k)


# ---------------------------------------------------------------- what the prompt showed

def shown_genes(evi, f):
    """Genes the prompt shows for factor f: its marker_genes, its markers_by_sample and the gene lists of
    cartoagent's additions (e.g. decoded_markers)."""
    p = next((p for p in evi["profiles"] if p["factor"] == f), None)
    out = set(p["marker_genes"]) if p else set()
    for g in (p or {}).get("evidence", {}).get("markers_by_sample", {}).values():
        out |= set(g)
    ext = (evi.get("ext") or {}).get(f, {})
    for key in GENE_LIST_KEYS:
        if isinstance(ext.get(key), list):
            out |= {str(g) for g in ext[key]}
    return out


def request_ids(evi, path):
    """Factor ids requested by the batch an annotations file answers (by its .batchNN. name); a single batch, or
    a file named <out>.annotations.json, gets every usable factor."""
    m = re.search(r"\.(batch\d+)\.annotations\.json$", str(path))
    if m:
        for b in evi.get("batches", []):
            if b["name"] == m.group(1):
                return list(b["factors"])
    return list(evi["usable"])


def batch_of(evi, path):
    """The batch name an annotations file answers, or None (a file for every batch)."""
    m = re.search(r"\.(batch\d+)\.annotations\.json$", str(path))
    return m.group(1) if m and any(b["name"] == m.group(1) for b in evi.get("batches", [])) else None


# ---------------------------------------------------------------- validation

def validate(data, evi, requested=None):
    """(annotations by factor id, issues [(factor|None, severity, message)]) for one answer.
    Errors: schema violations, duplicated or unknown factors, requested factors not annotated, genes not on the
    panel, key genes not shown for the factor. Warnings: annotations for factors not in the request (ignored, as
    cartloader does), alternative genes not shown, alias style, shared labels, key gene count, long rationale.
    Flags: low confidence, Unresolved."""
    issues = []
    schema = evi.get("schema") or S.response_schema()
    check_schema(data, {k: v for k, v in schema.items() if k != "properties"} |
                 {"properties": {"dataset_summary": {"type": "string"}, "annotations": {"type": "array"}}},
                 "$", issues)
    if any(s == "error" for _, s, _ in issues):
        return {}, issues
    item_schema = schema["properties"]["annotations"]["items"]
    ids = [p["factor"] for p in evi["profiles"]]
    requested = list(evi["usable"]) if requested is None else list(requested)
    req = set(requested)
    panel = set(evi["panel_genes"])
    out = {}
    for i, a in enumerate(data["annotations"]):
        fid = a.get("factor") if isinstance(a, dict) else None
        f = str(fid).strip() if fid is not None else None
        if f not in ids:
            issues.append((None, "error", f"annotations[{i}]: factor {fid!r} is not a label of {evi['layer']}"))
            continue
        if f not in req:
            issues.append((f, "warning", f"factor {f} is not in the request; ignored"))
            continue
        n_err = sum(s == "error" for _, s, _ in issues)
        check_schema(a, item_schema, f"factor {f}", issues, f)
        if f in out:
            issues.append((f, "error", f"factor {f} annotated twice"))
            continue
        if sum(s == "error" for _, s, _ in issues) > n_err:
            out[f] = None   # seen, but not usable for the tables
            continue
        out[f] = a
    for f in requested:
        if f not in out:
            issues.append((f, "error", f"factor {f} not annotated"))
    out = {f: a for f, a in out.items() if a is not None}
    labels = {}
    for f, a in out.items():
        allowed = shown_genes(evi, f)
        unresolved = S.is_unresolved(a)
        kg = a.get("key_genes") or []
        if not unresolved and not (3 <= len(kg) <= 6):
            issues.append((f, "warning", f"{len(kg)} key genes (3-6 expected)"))
        for where, genes, sev in [("key_genes", kg, "error")] + [
                (f"alternative '{x.get('label')}'", x.get("genes") or [], "warning")
                for x in (a.get("alternatives") or [])]:
            for g in genes:
                if g not in panel:
                    issues.append((f, "error", f"{where}: {g} is not on the gene panel (invented)"))
                elif g not in allowed:
                    issues.append((f, sev, f"{where}: {g} is not in this factor's evidence"))
        miss = ((evi.get("not_measured") or {}).get("factors") or {}).get(f) or []
        named = [g for g in miss if re.search(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])",
                                              str(a.get("label", "")))]
        if named and not unresolved:
            issues.append((f, "warning", f"the label names {', '.join(named)}, which this Dataset does not measure "
                                         "(not on its gene panel; the gene comes from the data the profiles were "
                                         "made from): take it out of the label and the alias"))
        cited = [g for g in kg if g in miss and g not in named]
        if cited and not unresolved:
            issues.append((f, "flag", f"key gene(s) {', '.join(cited)} not measured in this Dataset (not on its "
                                      "gene panel)"))
        al = a.get("alias", "")
        if al and S.normalize_alias(al) != al:
            issues.append((f, "warning", f"alias {al!r} normalised to {S.normalize_alias(al)!r}"))
        if len(S.normalize_alias(al)) > MAX_ALIAS:
            issues.append((f, "warning", f"alias {S.normalize_alias(al)!r} is longer than {MAX_ALIAS} characters"))
        if len(a.get("alternatives") or []) > MAX_ALTERNATIVES:
            issues.append((f, "warning", f"{len(a['alternatives'])} alternatives (at most {MAX_ALTERNATIVES})"))
        if a.get("confidence") == "low" and not unresolved:
            issues.append((f, "flag", "low confidence"))
        if unresolved:
            issues.append((f, "flag", "unresolved"))
            if a.get("confidence") != "low":
                issues.append((f, "warning", "Unresolved should have low confidence"))
        else:
            labels.setdefault(str(a.get("label", "")).strip().lower(), []).append(f)
        if len(str(a.get("rationale", ""))) > MAX_RATIONALE:
            issues.append((f, "warning", f"rationale longer than {MAX_RATIONALE} characters"))
        if evi.get("candidates") is not None:
            cl = {c["label"] for c in evi.get("candidates") or []}
            if bool(a.get("in_candidate_set")) != (a.get("label") in cl) and cl:
                issues.append((f, "warning", "in_candidate_set does not match the candidate labels (recomputed)"))
    for lab, fs in labels.items():
        if len(fs) > 1:
            for f in fs:
                issues.append((f, "warning", f"label shared with factor(s) {[x for x in fs if x != f]}"))
    return out, issues


def merge_answers(evi, answers):
    """cartloader's merge of batch responses: [(path, data)] -> (raw by factor, summaries, issues). A factor
    answered in several files is an error, and so is a usable factor that no file was asked about (a batch file
    left out)."""
    raw, summaries, issues, covered = {}, [], [], set()
    for path, data in answers:
        requested = request_ids(evi, path)
        covered |= set(requested)
        anns, iss = validate(data, evi, requested)
        issues += [(f, s, f"{Path(path).name}: {m}") for f, s, m in iss]
        for f, a in anns.items():
            if f in raw:
                issues.append((f, "error", f"factor {f} annotated in several files"))
                continue
            raw[f] = a
        summary = (data.get("dataset_summary") or "").strip() if isinstance(data, dict) else ""
        if summary:
            summaries.append(summary)
    for b in evi.get("batches", []):
        left = [f for f in b["factors"] if f not in covered]
        if left:
            issues.append((None, "error", f"{b['name']} ({b.get('annotations') or 'its annotations JSON'}) was not "
                                          f"given: factor(s) {', '.join(left)} not annotated"))
    return raw, summaries, issues


# ---------------------------------------------------------------- review tables

_STOP = {"cell", "cells", "like", "and", "of", "the", "unclear", "program", "mix", "low", "specificity"}


def similar(a, b):
    """Name agreement: 'same', 'similar' (a shared word or difflib ratio >= 0.6) or 'different'."""
    na = re.sub(r"[^a-z0-9+]+", " ", str(a).lower()).split()
    nb = re.sub(r"[^a-z0-9+]+", " ", str(b).lower()).split()
    if not na or not nb:
        return "different"
    if na == nb:
        return "same"
    shared = (set(na) & set(nb)) - _STOP
    if shared or difflib.SequenceMatcher(None, " ".join(na), " ".join(nb)).ratio() >= 0.6:
        return "similar"
    return "different"


def review_table(evi, raw, issues, names=None):
    """One row per factor: cartloader's annotation plus the name in use, the Catalog's aliases, flags and new_name.
    names: {factor: {current, alias, alias_ai}} (the evidence's <out>.names.json)."""
    names = names or {}
    by_issue = {}
    for f, sev, msg in issues:
        if f is not None and sev in SEVERITIES:
            by_issue.setdefault(f, []).append(f"{sev}: {msg}")
    usable = set(evi["usable"])
    rows = []
    for p in evi["profiles"]:
        f, ev = p["factor"], p["evidence"]
        a = raw.get(f)
        nm = names.get(f, {})
        base = {"factor": f, "current_name": nm.get("current", ""), "ai_alias": nm.get("alias_ai", ""),
                "catalog_alias": nm.get("alias", ""), "color": (evi.get("colors") or {}).get(f),
                "share": round(ev["share"], 6) if "share" in ev else None, "abundance": ev.get("abundance", ""),
                "de_support": ev.get("de_support", ""), "n_de": ev.get("n_de", ""),
                "distribution": ev.get("distribution", ""), "marker_genes": ",".join(p["marker_genes"]),
                "flags": "; ".join(by_issue.get(f, []))}
        if a is None:
            rows.append({**base, "status": "unfitted", "label": "", "alias": S.UNRESOLVED, "kind": "",
                         "compartment": "", "confidence": "", "confidence_score": np.nan, "key_genes": "",
                         "alternatives": "", "rationale": "too few marker genes" if f not in usable else
                         "not returned by the model"})
            continue
        unresolved = S.is_unresolved(a)
        status = "unfitted" if unresolved else ("ambiguous" if a["confidence"] == "low" else "assigned")
        alts = "; ".join(f"{x['label']} [{x['kind']}, {x['confidence']}; {','.join(x.get('genes') or [])}]"
                         for x in a.get("alternatives") or [])
        rows.append({**base, "status": status, "label": "" if unresolved else str(a["label"]).strip(),
                     "alias": S.UNRESOLVED if unresolved else S.normalize_alias(a["alias"]),
                     "kind": "" if unresolved else a["kind"],
                     "compartment": "" if unresolved else a.get("compartment", ""),
                     "confidence": a["confidence"], "confidence_score": S.CONFIDENCE_LEVELS[a["confidence"]],
                     "key_genes": ",".join(a.get("key_genes") or []), "alternatives": alts,
                     "rationale": a["rationale"]})
    t = pd.DataFrame(rows, columns=[c for c in REVIEW_COLUMNS if c not in ("new_name", "vs_current", "vs_ai_alias")])
    t["new_name"] = [lab if lab else f"Unresolved ({' '.join(g + '+' for g in mg.split(',')[:2] if g)})"
                     for lab, mg in zip(t["label"], t["marker_genes"])]
    t["vs_current"] = [similar(a, b) for a, b in zip(t["new_name"], t["current_name"])]
    t["vs_ai_alias"] = [similar(a, b) if b else "" for a, b in zip(t["new_name"], t["ai_alias"])]
    return t[REVIEW_COLUMNS]


def diff_table(t):
    """new_name against the current name and the Catalog's AI alias."""
    return t[DIFF_COLUMNS]


def validation_table(issues):
    return pd.DataFrame([{"factor": "" if f is None else f, "severity": s, "message": m} for f, s, m in issues],
                        columns=["factor", "severity", "message"])


def counts(issues):
    return {s: sum(1 for i in issues if i[1] == s) for s in SEVERITIES}


# ---------------------------------------------------------------- Names table and labels store

def row_note(r):
    """The note of a proposed Names table row: confidence, the name it replaces, the first alternative."""
    bits = [f"confidence {r.confidence}" if r.confidence else "not annotated"]
    if r.vs_current != "same" and r.current_name:
        bits.append(f"was: {r.current_name}")
    if r.alternatives:
        bits.append(f"alt: {r.alternatives.split(' [')[0]}")
    return "; ".join(bits)


def names_proposals(t, source):
    """{K: {name, evidence_top_genes, evidence_source, note}} for every factor of the review table, for
    names.propose (status draft). Factor ids must be label numbers (K >= 0)."""
    bad = [f for f in t["factor"] if not re.fullmatch(r"\d+", str(f))]
    if bad:
        raise ValueError(f"factor ids {bad[:6]} are not label numbers: a Names table needs K = 0, 1, ...")
    return {int(r.factor): {"name": r.new_name,
                            "evidence_top_genes": " ".join((r.key_genes or r.marker_genes).split(",")[:7]),
                            "evidence_source": source, "note": row_note(r)}
            for r in t.itertuples(index=False)}


def store_labels(t, raw, ks=None):
    """{K: {label, confidence, evidence}} for the factors the annotator answered (optionally only K in ks)."""
    out = {}
    for r in t.itertuples(index=False):
        if r.factor not in raw or (ks is not None and int(r.factor) not in ks):
            continue
        ev = f"key genes {r.key_genes}: {r.rationale}" if r.key_genes else str(r.rationale)
        out[str(int(r.factor))] = {"label": r.new_name, "confidence": r.confidence, "evidence": ev}
    return out


# ---------------------------------------------------------------- files

def load_json(path, what):
    """A JSON file, or ReviewError naming what it should be."""
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise ReviewError(f"{what} not found: {path}") from None
    except (OSError, ValueError) as e:
        raise ReviewError(f"{what} {path} is not valid JSON: {e}") from e


def stem(path):
    """<out> of <out>.annotations.json or <out>.batchNN.annotations.json."""
    s = str(path)
    s = re.sub(r"\.batch\d+\.annotations\.json$", "", s)
    return s[:-len(".annotations.json")] if s.endswith(".annotations.json") else str(Path(s).with_suffix(""))
