#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-18 for the spatial annotation loop (step 6: the anatomy gate between the
#   proposed region labels and the region catalog). No dataset value, structure list or section table: the anatomy file and
#   the catalog are always files the user supplies. See PROVENANCE.tsv.
"""anatomy_gate — test the region and fine-domain labels of an annotview build against a per-section anatomy reference (factor
and program names are not gated here: they rest on their genes). A label naming a
structure the reference says is ABSENT from its section is contradicted: the label becomes "unknown" so the next naming
round proposes it again. Everything else passes as "not contradicted", never as confirmed. The gate changes labels only
that way; a term that keeps failing earns a report line recommending a look at λ / K, never an automatic change.

  1 anatomy     a TSV (one row per section, list cells separated by `;`) or a JSON file ({"sections": [...]} or a bare list
                of objects). Fields: section (required, an integer: the build's section id), plane, stage (a number in the
                catalog's stage scale), present, absent, not_in_field, not_identified (structure lists), adjacent (pairs
                expected to touch in that section: `a|b` cells in a TSV; [a, b] or "a|b" in JSON), rois, note (carried into
                the report, not read). Every structure resolves through the catalog (term or synonym, case-insensitive) to its
                term. Every error is collected and refused together (ValueError): an unknown field, a section that is not an
                integer or is listed twice, a stage that is not a number, a structure the catalog does not know, a structure
                in two lists of one section, a structure absent or not in field while one of its children (catalog parents)
                is present there, an adjacency cell that is not a pair or pairs a structure with itself
  2 sections    every section holding a region or a fine domain (their `sections` in <view>/<name>.json) needs a row (a row
                may list nothing), and every row must name a section of the build's hexagons (its `sec` array: a section with
                no region may have a row); a missing row or a row for a section the build lacks refuses
  3 term        per region or fine-domain label (kinds region_<layer> and domain of labels_<name>.json, read with annotview's
                loader: another build refuses; a domain is judged over its own `sections`): "unknown" is skipped; the whole
                label (stripped, case-insensitive) as a catalog term or synonym, else
                the `term: X` the proposal declared (cartoagent_lite.catalog writes it into the label's evidence). No substring
                search: a label naming no catalog term this way is `unresolved` (reported, never judged)
  4 verdict     T contradicts section s when T or one of its catalog ancestors is listed absent in s. The label is
                `contradicted` when that holds in EVERY section the region covers (a region that also covers a section
                where T may be is not contradicted). Otherwise `not_contradicted`, with warnings: contradicted in some
                sections only, T (or an ancestor) not in field in a section (not in field never rejects), a section stage
                outside T's catalog stage window. "not identified" and an unlisted structure are no evidence of absence;
                a listed present T (or a child of T) is reported as such and still only "not contradicted"
  5 write       every refusal comes before the first write. Each judged label gets an independent check through
                annotview.merge_labels (label = the label checked, confidence `anatomy_gate:<status>`, evidence
                `term=<T> | sections=<ids> | <reason> | anatomy <sha12>`), then a pass sets every contradicted label to
                "unknown" (history and prev kept by merge_labels). --dry-run writes no label
  6 persistent  per term, the distinct passes whose anatomy-gate checks found it contradicted (this run included), and per
                region the same over every term it was labelled with. At the profile's anatomy_gate.persist_passes (the
                pup and MOSTA profiles declare 2; --persist overrides; no profile and no --persist refuses) or more: `RECOMMEND revisit
                lambda / K: ...`, a report line only (a region gets its own line when it failed under two or more terms, e.g.
                re-proposed as a sibling of a term whose parent is absent). The count is per label term and per region,
                not per absent structure: two different regions labelled with two sibling terms, each failing once
                because the same ancestor is absent, raise no line
  7 adjacency   (optional, --adjacency) the expected neighbours of a not-contradicted label's term T: the anatomy file's
                pairs naming T in the region's sections and the catalog's `adjacent` pairs naming T (read both ways: a term
                listing T counts), less those absent or not in field in every one of its sections. Regions touch when two
                of their hexagons in one section are within 1.6 pitch (qc_checks.hex_graph). A region whose layer holds a
                region carrying an expected neighbour (its term or a child of it), none of which it touches, gets the
                warning `no expected neighbour touches`; with no carrier in the layer the check is `untestable`. A warning,
                never a reject

Usage:
  python -m cartoagent_lite.anatomy_gate check --anatomy anatomy.tsv --catalog markers.tsv [--view DIR --name NAME]
  python -m cartoagent_lite.anatomy_gate run --view DIR --name NAME --anatomy anatomy.tsv --catalog markers.tsv --pass 3 \\
      --profile NAME|PATH [--out gate_p3.json] [--adjacency] [--persist N] [--dry-run]

Dataset profile (docs/profiles.md, user ruling 2026-10-27 "profile, not default"): the one dataset value here,
persist_passes, is read from the declared profile (module fragment anatomy_gate.json); an explicit --persist / persist= wins.
With neither, `run` refuses (ProfileRequired) before reading any file.
"""
import argparse
import json
import math
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from cartoagent_lite import profiles  # noqa: E402

GATE = "anatomy_gate"
# PERSIST_PASSES moved to the dataset profile: anatomy_gate.persist_passes (pup / MOSTA: 2, DRAFT; docs/profiles.md)
UNKNOWN = "unknown"
FIELDS = ("section", "plane", "stage", "present", "absent", "not_in_field", "not_identified", "adjacent", "rois", "note")
STATUSES = ("present", "absent", "not_in_field", "not_identified")
CHECK_EV = re.compile(r"^term=(.+?) \| ")                       # the term of an anatomy-gate check's evidence


# ---------------------------------------------------------------------------------------------------- terms -------------
def term_index(cat):
    """(names {TERM or SYNONYM upper: term}, parent {term: parent or None}) of a catalog (cartoagent_lite.catalog.load_catalog)."""
    names, parent = {}, {}
    for t in cat["terms"]:
        parent[t["term"]] = t["parent"]
        for k in [t["term"]] + t["synonyms"]:
            names[k.strip().upper()] = t["term"]
    return names, parent


def lineage(term, parent):
    """[term, its parent, ..., the root] (load_catalog refuses cycles)."""
    out = [term]
    while parent.get(out[-1]) is not None:
        out.append(parent[out[-1]])
    return out


def _decl_term(evidence):
    """The `term: X` a proposal declared in a label's evidence (cartoagent_lite.catalog.proposals_to_labels), or None."""
    for part in str(evidence or "").split(" | "):
        if part.startswith("term: "):
            return part[len("term: "):].strip() or None
    return None


def label_term(entry, names):
    """(term or None, how) of a label entry (module docstring, step 3): how = "label", "declared term" or None."""
    t = names.get(str(entry.get("label", "")).strip().upper())
    if t is not None:
        return t, "label"
    d = _decl_term(entry.get("evidence"))
    if d is not None and d.upper() in names:
        return names[d.upper()], "declared term"
    return None, None


# ---------------------------------------------------------------------------------------------------- 1 anatomy ---------
def _raw_sections(path):
    """[(where, {field: value})] of an anatomy file, before validation (catalog._raw_terms' reading, sections not terms)."""
    if path.lower().endswith(".json"):
        with open(path) as fh:
            src = json.load(fh)
        rows = src.get("sections") if isinstance(src, dict) else src
        if not isinstance(rows, list) or not all(isinstance(r, dict) for r in rows):
            raise ValueError(f'{path}: a JSON anatomy file is {{"sections": [{{section, absent, ...}}, ...]}} or a list of such '
                             f'objects')
        return [(f"{path}: section #{i + 1}", dict(r)) for i, r in enumerate(rows)]
    with open(path) as fh:
        lines = [ln.rstrip("\n").rstrip("\r") for ln in fh if ln.strip() and not ln.startswith("#")]
    if not lines:
        raise ValueError(f"{path}: empty anatomy file")
    head = [h.strip() for h in lines[0].split("\t")]
    out = []
    for i, ln in enumerate(lines[1:], start=2):
        cells = ln.split("\t")
        if len(cells) > len(head):
            raise ValueError(f"{path}: line {i}: {len(cells)} cells, header has {len(head)}")
        out.append((f"{path}: line {i}", dict(zip(head, cells + [""] * (len(head) - len(cells))))))
    if not out:
        raise ValueError(f"{path}: a header and no section")
    return out


def _pairs(v):
    """Adjacency pairs of a cell: `a|b;c|d`, or a JSON list of [a, b] / "a|b". -> ([(a, b)], [bad items])."""
    from cartoagent_lite.catalog import _cell_list
    items = v if isinstance(v, list) else _cell_list(v)
    out, bad = [], []
    for it in items:
        p = it if isinstance(it, list) else str(it).split("|")
        p = [str(x).strip() for x in p]
        if len(p) != 2 or not all(p):
            bad.append(it)
        else:
            out.append((p[0], p[1]))
    return out, bad


def load_anatomy(path, catalog):
    """The anatomy file (module docstring, step 1) -> {"path", "sha256", "sections": {section id: {plane, stage, present,
    absent, not_in_field, not_identified (sorted catalog terms), adjacent [[a, b]] (terms), rois, note}}}. catalog:
    load_catalog's dict or a path. Every error refuses together (ValueError)."""
    from cartoagent_lite.annotview import _file_sha
    from cartoagent_lite.catalog import _cell_list, _stage, load_catalog
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    cat = load_catalog(catalog) if isinstance(catalog, str) else catalog
    names, parent = term_index(cat)
    errs, secs = [], {}
    for where, r in _raw_sections(path):
        bad = sorted(set(r) - set(FIELDS))
        if bad:
            errs.append(f"{where}: unknown field(s) {bad} (allowed {list(FIELDS)})")
        s = r.get("section")
        try:
            f = math.nan if isinstance(s, bool) else float(str(s).strip())
            if not f.is_integer():                     # nan, inf and 1.5 are not section ids
                raise ValueError
            sid = int(f)
        except ValueError:
            errs.append(f"{where}: section {s!r} is not an integer (the build's section id)")
            continue
        where = f"{where} (section {sid})"
        if sid in secs:
            errs.append(f"{where}: listed twice")
            continue
        d = dict(plane=str(r.get("plane") or "").strip(), stage=_stage(r.get("stage"), where, errs),
                 rois=_cell_list(r.get("rois")), note=str(r.get("note") or "").strip())
        owner = {}
        for st in STATUSES:
            terms = []
            for x in _cell_list(r.get(st)):
                t = names.get(x.upper())
                if t is None:
                    errs.append(f"{where}: {st} structure {x!r} is not a catalog term or synonym")
                    continue
                if t in owner and owner[t] != st:
                    errs.append(f"{where}: {t!r} is both {owner[t]} and {st}")
                owner.setdefault(t, st)
                terms.append(t)
            d[st] = sorted(set(terms))
        for p in d["present"]:                         # a present child under an absent / not-in-field ancestor
            for a in lineage(p, parent)[1:]:
                if a in d["absent"] or a in d["not_in_field"]:
                    errs.append(f"{where}: {a!r} is {'absent' if a in d['absent'] else 'not_in_field'} but its child {p!r} "
                                f"is present")
        prs, badp = _pairs(r.get("adjacent"))
        if badp:
            errs.append(f"{where}: adjacent {badp[:4]} are not pairs a|b")
        adj = []
        for a, b in prs:
            ta, tb = names.get(a.upper()), names.get(b.upper())
            for x, t in ((a, ta), (b, tb)):
                if t is None:
                    errs.append(f"{where}: adjacent structure {x!r} is not a catalog term or synonym")
            if ta is not None and tb is not None:
                if ta == tb:
                    errs.append(f"{where}: adjacent pair {a!r}|{b!r} names one term")
                else:
                    adj.append(sorted([ta, tb]))
        d["adjacent"] = sorted(map(list, {tuple(p) for p in adj}))
        secs[sid] = d
    if errs:
        raise ValueError(f"{path}: " + "; ".join(errs))
    return dict(path=os.path.abspath(path), sha256=_file_sha(path), sections=dict(sorted(secs.items())))


# ---------------------------------------------------------------------------------------------------- 2 sections --------
def build_sections(doc):
    """The sorted section ids of an annotview build: every region's `sections` (every layer) and every fine domain's."""
    return sorted({int(s) for R in doc["regions"].values() for e in R.values() for s in e["sections"]} |
                  {int(s) for d in doc["fine_domains"] for s in d.get("sections") or ()})


def check_sections(anat, doc, where="anatomy"):
    """Refuse unless every section holding a region has an anatomy row and every row names a section of the build's hexagons
    (module docstring, step 2; a section with hexagons but no region, e.g. one too small for a tree, may have a row)."""
    have, want = set(anat["sections"]), set(build_sections(doc))
    sec = _decode(doc["sec"], "<i4")
    if len(sec) != int(doc["n"]):                   # e.g. a 2-byte section array read as 4-byte: wrong ids, no error
        raise ValueError(f"build {doc.get('build')!r}: sec decodes to {len(sec)} 4-byte ids, not n = {doc['n']} (another "
                         f"encoding?)")
    known = want | {int(s) for s in np.unique(sec)}
    errs = []
    if want - have:
        errs.append(f"build sections {sorted(want - have)[:8]} have no anatomy row (a row may list nothing; a section left out "
                    f"would pass every label unchecked)")
    if have - known:
        errs.append(f"anatomy sections {sorted(have - known)[:8]} are not in the build {sorted(known)[:8]} (another dataset or "
                    f"another section table?)")
    if errs:
        raise ValueError(f"{where}: " + "; ".join(errs))


# ---------------------------------------------------------------------------------------------------- 4 verdict ---------
def judge(term, sections, anat, parent, stage_window=None):
    """The verdict of one label's term over its region's sections (module docstring, step 4) -> {status, sections,
    contradicted [[section, structure]], not_in_field [[section, structure]], present [sections], warnings [text], reason}."""
    lin = lineage(term, parent)
    con, nif, pres, warn = [], [], [], []
    for s in sections:
        a = anat["sections"][s]
        hit = next((x for x in lin if x in a["absent"]), None)
        if hit is not None:
            con.append([s, hit])
            continue
        out = next((x for x in lin if x in a["not_in_field"]), None)
        if out is not None:
            nif.append([s, out])
        elif any(term in lineage(p, parent) for p in a["present"]):
            pres.append(s)
        if stage_window is not None and a["stage"] is not None:
            lo, hi = stage_window
            if (lo is not None and a["stage"] < lo) or (hi is not None and a["stage"] > hi):
                warn.append(f"section {s} stage {a['stage']:g} outside {term!r}'s catalog window "
                            f"[{'' if lo is None else f'{lo:g}'}, {'' if hi is None else f'{hi:g}'}]")
    status = "contradicted" if sections and len(con) == len(sections) else "not_contradicted"
    if con and status != "contradicted":
        warn.append(f"absent in section(s) {[s for s, _ in con]} only, of {list(sections)}")
    if nif:
        warn.append("not in field in section(s) " + ", ".join(f"{s} ({x})" for s, x in nif))
    if status == "contradicted":
        reason = "absent in section(s) " + ", ".join(f"{s} ({x})" for s, x in con)
    elif pres:
        reason = f"listed present in section(s) {pres}"
    else:
        reason = "not described in its section(s)"
    return dict(status=status, sections=list(sections), contradicted=con, not_in_field=nif, present=pres, warnings=warn,
                reason=reason)


# ---------------------------------------------------------------------------------------------------- 6 persistent ------
def gate_checks(L):
    """[(kind, id, pass, status, term)] of every anatomy-gate check in a labels file's region and domain kinds. A check tagged
    `anatomy_gate:` whose evidence does not parse refuses (the gate wrote it; a hand edit is not silently skipped)."""
    out = []
    for kind, ent in L["labels"].items():
        if not (kind.startswith("region_") or kind == "domain") or not isinstance(ent, dict):
            continue
        for i, e in ent.items():
            for c in (e.get("checks") or []) if isinstance(e, dict) else []:
                conf = str(c.get("confidence", ""))
                if not conf.startswith(GATE + ":"):
                    continue
                m = CHECK_EV.match(str(c.get("evidence", "")))
                if not m:
                    raise ValueError(f"{kind} {i}: an {GATE} check with evidence {c.get('evidence')!r} (expected 'term=<T> | ...')")
                out.append((kind, str(i), int(c.get("pass")), conf[len(GATE) + 1:], m.group(1)))
    return out


def resolve_persist(persist=None, profile=None):
    """The persist threshold: an explicit `persist` wins, else the profile's anatomy_gate.persist_passes; neither -> the
    profile refuses (ProfileRequired names the key). No built-in default (docs/profiles.md)."""
    if persist is not None:
        return persist
    return profiles.load(profile).get("anatomy_gate", "persist_passes")


def persistent(checks, persist=None, profile=None):
    """[{by: "term", term, passes, items}] of the terms found contradicted in >= persist distinct passes, then [{by: "region",
    item, terms, passes}] of the regions contradicted in >= persist distinct passes under two or more terms (re-proposed as a
    sibling that fails again; under one term its term line covers it); most passes first. persist: explicit, else the
    profile's anatomy_gate.persist_passes (resolve_persist); neither refuses."""
    persist = resolve_persist(persist, profile)
    by, reg = {}, {}
    for kind, i, p, status, term in checks:
        if status == "contradicted":
            d = by.setdefault(term, dict(passes=set(), items=set()))
            d["passes"].add(p)
            d["items"].add(f"{kind}:{i}")
            r = reg.setdefault(f"{kind}:{i}", dict(passes=set(), terms=set()))
            r["passes"].add(p)
            r["terms"].add(term)
    out = [dict(by="term", term=t, passes=sorted(d["passes"]), items=sorted(d["items"])) for t, d in by.items()
           if len(d["passes"]) >= persist]
    regs = [dict(by="region", item=k, terms=sorted(r["terms"]), passes=sorted(r["passes"])) for k, r in reg.items()
            if len(r["passes"]) >= persist and len(r["terms"]) >= 2]
    return (sorted(out, key=lambda d: (-len(d["passes"]), d["term"])) +
            sorted(regs, key=lambda d: (-len(d["passes"]), d["item"])))


# ---------------------------------------------------------------------------------------------------- 7 adjacency -------
def _decode(s, t):
    from cartoagent_lite.annotview import _unb64
    return _unb64(s, t)


def contacts(doc, layer):
    """{region id: set of region ids it touches} on one layer: hexagons of two regions in one section within 1.6 pitch
    (qc_checks.hex_graph)."""
    from cartoagent_lite.qc_checks import hex_graph
    x, y = _decode(doc["x"], "<f4").astype(np.float64), _decode(doc["y"], "<f4").astype(np.float64)
    sec, lab = _decode(doc["sec"], "<i4"), _decode(doc["layers"][layer], "<i4")
    if not (len(x) == len(y) == len(sec) == len(lab) == int(doc["n"])):
        raise ValueError(f"build {doc.get('build')!r}: x / y / sec / layer {layer!r} lengths differ from n = {doc['n']}")
    ip, ix = hex_graph(np.column_stack([x, y]), float(doc["pitch"]))
    a = np.repeat(np.arange(len(x)), np.diff(ip))
    b = np.asarray(ix)
    ok = (lab[a] >= 0) & (lab[b] >= 0) & (lab[a] != lab[b]) & (sec[a] == sec[b])
    out = {}
    for u, v in set(zip(lab[a[ok]].tolist(), lab[b[ok]].tolist())):
        out.setdefault(int(u), set()).add(int(v))
    return out


def catalog_adjacency(cat, names):
    """{term: set of terms} of the catalog's `adjacent` lists, both ways (a lists b: b touches a too). An adjacent name the
    catalog does not know refuses."""
    out = {}
    for t in cat["terms"]:
        for x in t["adjacent"]:
            u = names.get(x.strip().upper())
            if u is None:
                raise ValueError(f"catalog: {t['term']!r} lists adjacent {x!r}, which is not a catalog term or synonym")
            out.setdefault(t["term"], set()).add(u)
            out.setdefault(u, set()).add(t["term"])
    return out


def expected_neighbours(term, sections, anat, cat_adj, parent):
    """Sorted terms expected to touch `term` in its region's sections (module docstring, step 7). cat_adj: catalog_adjacency."""
    exp = set(cat_adj.get(term, ()))
    for s in sections:
        for a, b in anat["sections"][s]["adjacent"]:
            if term in (a, b):
                exp.add(b if a == term else a)
    exp.discard(term)

    def gone(t, s):
        a = anat["sections"][s]
        return any(x in a["absent"] or x in a["not_in_field"] for x in lineage(t, parent))
    return sorted(t for t in exp if not all(gone(t, s) for s in sections))


# ---------------------------------------------------------------------------------------------------- run ---------------
def run(view_dir, name, anatomy, catalog, pass_no, out=None, adjacency=False, persist=None, dry_run=False,
        log=print, profile=None):
    """The gate over <view>/labels_<name>.json (module docstring). anatomy / catalog: paths or loaded dicts. persist: explicit,
    else the profile's anatomy_gate.persist_passes; neither refuses (ProfileRequired) before any file is read. -> the report."""
    from cartoagent_lite import annotview as AV
    from cartoagent_lite.catalog import load_catalog
    if isinstance(pass_no, bool) or not isinstance(pass_no, int) or pass_no < 1:
        raise ValueError(f"pass must be an integer >= 1, got {pass_no!r}")
    persist = resolve_persist(persist, profile)
    if isinstance(persist, bool) or not isinstance(persist, int) or persist < 1:
        raise ValueError(f"persist must be an integer >= 1, got {persist!r}")
    cat = load_catalog(catalog) if isinstance(catalog, str) else catalog
    anat = load_anatomy(anatomy, cat) if isinstance(anatomy, str) else anatomy
    names, parent = term_index(cat)
    window = {t["term"]: t["stage"] for t in cat["terms"]}
    cat_adj = catalog_adjacency(cat, names) if adjacency else {}
    doc = AV._read_doc(view_dir, name)
    check_sections(anat, doc, anat["path"])
    L = AV._load_labels(os.path.join(view_dir, f"labels_{name}.json"), name, doc["build"])
    items, skipped = [], {"unknown": 0, "not gated": 0}
    doms = {str(d["id"]): d for d in doc["fine_domains"]}
    for kind in sorted(L["labels"]):
        ent = L["labels"][kind]
        layer = kind[len("region_"):] if kind.startswith("region_") else None
        if layer is not None and layer not in doc["regions"]:
            raise ValueError(f"labels_{name}.json: kind {kind!r} has no layer in the build ({sorted(doc['regions'])})")
        if layer is None and kind != "domain":         # factor / program names are gated through their genes, not here
            skipped["not gated"] += sum(1 for e in ent.values() if isinstance(e, dict) and e.get("label"))
            continue
        where = doc["regions"][layer] if layer is not None else doms
        for i in sorted(ent, key=lambda v: int(v)):
            e = ent[i]
            if not isinstance(e, dict) or not str(e.get("label") or "").strip():
                continue
            if str(i) not in where or where[str(i)].get("sections") is None:
                raise ValueError(f"labels_{name}.json: {kind} {i} is not a " + (f"region of layer {layer!r}" if layer else
                                 "fine domain of the build with its sections"))
            lab = e["label"].strip()
            if lab.lower() == UNKNOWN:
                skipped["unknown"] += 1
                continue
            term, how = label_term(e, names)
            secs = [int(s) for s in where[str(i)]["sections"]]
            it = dict(kind=kind, layer=layer, id=str(i), label=lab, term=term, term_from=how, sections=secs)
            if term is None:
                it.update(status="unresolved", warnings=[], reason="names no catalog term (whole label or declared term)")
            else:
                if "|" in term:
                    raise ValueError(f"catalog term {term!r} holds '|' (the gate's check evidence splits on it)")
                it.update(judge(term, secs, anat, parent, window.get(term)))
            items.append(it)
    if adjacency:
        post = {}                                      # (layer, region) -> term, the labels as they stand after this gate
        for it in items:
            if it["status"] == "not_contradicted" and it["layer"] is not None:
                post[(it["layer"], int(it["id"]))] = it["term"]
        touch = {}
        for it in items:
            if it["status"] != "not_contradicted" or it["layer"] is None:     # adjacency is between regions of one layer
                continue
            exp = expected_neighbours(it["term"], it["sections"], anat, cat_adj, parent)
            if not exp:
                continue
            if it["layer"] not in touch:
                touch[it["layer"]] = contacts(doc, it["layer"])
            rid = int(it["id"])
            carriers = sorted(r for (ly, r), t in post.items() if ly == it["layer"] and r != rid
                              and any(x in exp for x in lineage(t, parent)))
            near = sorted(set(carriers) & touch[it["layer"]].get(rid, set()))
            v = "untestable" if not carriers else "touches" if near else "no expected neighbour touches"
            it["adjacency"] = dict(expected=exp, carriers=carriers, touching=near, verdict=v)
            if v == "no expected neighbour touches":
                it["warnings"].append(f"adjacency: touches no region carrying {exp} (carriers {carriers})")
    sha = anat["sha256"][:12]
    checks = {}
    fails = {}
    new = []
    for it in items:
        if it["status"] == "unresolved":
            continue
        ev = f"term={it['term']} | sections={','.join(map(str, it['sections']))} | {it['reason']} | anatomy {sha}"
        checks.setdefault(it["kind"], {})[it["id"]] = dict(label=it["label"], confidence=f"{GATE}:{it['status']}", evidence=ev)
        new.append((it["kind"], it["id"], pass_no, it["status"], it["term"]))
        if it["status"] == "contradicted":
            fails.setdefault(it["kind"], {})[it["id"]] = dict(
                label=UNKNOWN, confidence=GATE, evidence=f"{GATE} pass {pass_no}: {it['label']!r} ({it['term']}) {it['reason']}; "
                                                         f"re-propose")
    pers = persistent(gate_checks(L) + new, persist)   # the passes already recorded + this one = the state after the write
    recs = ["RECOMMEND revisit lambda / K: " + (
        f"term {p['term']!r} contradicted by the anatomy gate in {len(p['passes'])} passes {p['passes']} on "
        f"{len(p['items'])} region(s) {p['items'][:6]}" if p["by"] == "term" else
        f"region {p['item']} contradicted by the anatomy gate in {len(p['passes'])} passes {p['passes']} under terms "
        f"{p['terms'][:6]}") + " (a report line only: nothing was changed)" for p in pers]
    n = {s: sum(1 for it in items if it["status"] == s) for s in ("contradicted", "not_contradicted", "unresolved")}
    nwarn = sum(len(it.get("warnings", [])) for it in items)
    rep = dict(name=name, build=doc["build"], pass_no=pass_no, dry_run=bool(dry_run),
               anatomy=dict(path=anat["path"], sha256=anat["sha256"], sections={str(k): v for k, v in anat["sections"].items()}),
               catalog=dict(path=cat["path"], sha256=cat["sha256"], terms=len(cat["terms"])),
               settings=dict(persist=persist, adjacency=bool(adjacency)), counts=dict(n, warnings=nwarn, skipped=skipped),
               items=items, persistent=pers, recommendations=recs)
    if out is not None:
        AV._strict(rep)                                # a non-finite number refuses before the labels are touched
    if not dry_run and checks:
        AV.merge_labels(view_dir, name, dict(name=name, build=doc["build"], labels=checks), pass_no, independent=True, log=log)
        if fails:                                      # same ids as the checks just merged: refusing here would be a bug
            AV.merge_labels(view_dir, name, dict(name=name, build=doc["build"], labels=fails), pass_no, log=log)
    if out is not None:
        AV._dump(out, rep)
    for it in items:
        if it["status"] == "contradicted":
            log(f"CONTRADICTED {it['kind']} {it['id']} {it['label']!r} ({it['term']}): {it['reason']}")
        for w in it.get("warnings", []):
            log(f"WARN {it['kind']} {it['id']} {it['label']!r}: {w}")
    log(f"ANATOMY_GATE name={name} build={doc['build']} pass={pass_no} checked={len(items)} contradicted={n['contradicted']} "
        f"not_contradicted={n['not_contradicted']} unresolved={n['unresolved']} warnings={nwarn} skipped={skipped}"
        f"{' DRY-RUN (no label written)' if dry_run else ''}{f' -> {out}' if out else ''}")
    for r in recs:
        log(r)
    return rep


# ---------------------------------------------------------------------------------------------------- CLI ---------------
def main(argv=None):
    ap = argparse.ArgumentParser(prog="anatomy_gate", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="validate an anatomy file against the catalog (and a build's sections)")
    c.add_argument("--anatomy", required=True)
    c.add_argument("--catalog", required=True)
    c.add_argument("--view", help="annotview out directory: also check the sections against the build")
    c.add_argument("--name")
    r = sub.add_parser("run", help="gate the region and fine-domain labels of labels_<name>.json")
    for f in ("--view", "--name", "--anatomy", "--catalog"):
        r.add_argument(f, required=True)
    r.add_argument("--pass", dest="pass_no", type=int, required=True, help="the pass number its checks and labels carry")
    r.add_argument("--out", help="write the JSON report here")
    r.add_argument("--adjacency", action="store_true", help="warn on labels touching no region of an expected neighbour")
    r.add_argument("--persist", type=int, default=None, help="passes a term must fail in to earn the revisit line (default: "
                                                              "the profile's anatomy_gate.persist_passes; wins over it)")
    r.add_argument("--dry-run", action="store_true", help="report only; write no label")
    profiles.add_cli_arg(r)
    a = ap.parse_args(argv)
    if a.cmd == "check":
        if (a.view is None) != (a.name is None):
            raise SystemExit("--view and --name go together")
        an = load_anatomy(a.anatomy, a.catalog)
        msg = (f"ANATOMY_OK {len(an['sections'])} sections, absent {sum(len(s['absent']) for s in an['sections'].values())}, "
               f"not in field {sum(len(s['not_in_field']) for s in an['sections'].values())}, adjacency pairs "
               f"{sum(len(s['adjacent']) for s in an['sections'].values())}")
        if a.view:
            from cartoagent_lite import annotview as AV
            doc = AV._read_doc(a.view, a.name)
            check_sections(an, doc, a.anatomy)
            msg += f"; sections match build {doc['build']}"
        print(msg)
    else:
        run(a.view, a.name, a.anatomy, a.catalog, a.pass_no, a.out, a.adjacency, a.persist, a.dry_run,
            profile=profiles.load(a.profile))
    return 0


if __name__ == "__main__":
    sys.exit(main())
