#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-18 for the spatial annotation loop (steps 8, 11, 12 and 13: home / abroad
#   traffic lights, the factor catalog and its proposed marker-catalog diff, the stop rule, the release bundle). No dataset value,
#   gene list, term list or round budget: every input is a file or an argument the user supplies. See PROVENANCE.tsv.
"""factor_catalog — the factor catalog of an annotview build, the diff it proposes against the starting marker catalog, the
loop's stop rule and the release bundle. It decides nothing: names stay the labels in annotview's labels file, and this module
only reads them, judges their gene evidence and reports. It calls no network and no LLM, and never writes the marker catalog.

  1 identity    a factor is (fit, index); its name is a claim. Fits: `<build>:k_low` (the domain-seed consensus factors, seed
                1's model), `<build>:fine` (the fine programs) — the build id hashes both models' contents, so it fixes what
                an index means — and each subfactor child fit by its fit id (lineage_<name>.json, cartoagent_lite.subfactor;
                children are `<fit id>:<j>`). Another build's labels or lineage refuse (annotview / subfactor loaders)
  2 lights      a home_check row's traffic light is cartoagent_lite.catalog.light of its presence label (program supported green,
                genes only amber, no qualifying core evidence / AMBIENT-DECLARED red, unassessable or no verdict grey; pre-v1
                codes legacy: GENUINE green, MIDDLE / INCONCLUSIVE amber, NOTPROG-* (ECHO-<n>) / EYES red, read only from a
                table without presence_v1; any other string refuses); no verdict at all (a program the home check did
                not score, every K_low factor and child) is NOT_MEASURED, grey. A program's home rows are its tiers in the
                build (home_verdicts.tsv: fine T<f>, coarse CF<f>, large L<f>, with kept and hexagons); with home_check's
                pair_verdicts.tsv (--verdicts) they gain residency and enrichment, and abroad = every other scored bed
                (catalog.home_abroad; locations, not verdicts: a second site needs 'program supported'), share = residency
                (the program's slide mass in that bed); a P<b> bed
                names region b of the build's `peel` layer when that layer holds it. A tier verdict that differs between
                the build and pair_verdicts.tsv refuses (two home-check runs). The headline light is the best light over the
                home tiers (green > amber > red), grey without one. Without --verdicts abroad is null (not measured)
  3 status      per labelled factor / program, from the label entry and the build's gene tables: `supported` when the name
                is not "unknown", its confidence is neither `stale` (cartoagent_lite.subfactor) nor `provisional`, its evidence
                cites genes (`genes: a, b` as cartoagent_lite.catalog.merge writes it), every cited gene is among the item's top /
                specific genes, and at least one cited gene is among its specific genes (the distinguishing ones); else
                `provisional`, with every failed condition as a reason. Children are provisional until a build names them.
                Status and light are reported side by side, never folded into each other: a name is supported by its genes,
                a place by the home check
  4 diff        (optional, --markers: the starting catalog, cartoagent_lite.catalog.load_catalog) names resolve to catalog terms
                through anatomy_gate.label_term (the whole name as a term or synonym, else the proposal's declared term).
                new = supported names resolving to no term (proposed with their cited genes as positive markers); renamed
                = supported names reaching a term only through the declared term (a synonym to add), or relabelled (prev)
                from another term; unsupported = named but provisional items, and catalog terms only provisional items
                resolve to; markers = cited genes of supported items missing from their term's positive markers, and
                conflicts = cited genes that their term lists as negative. Written as a proposal file beside the factor
                catalog; an output path that is the marker catalog refuses
  5 rounds      `round` appends a snapshot to <out>/rounds_<name>.json: the build, the lineage directory read (absolute; None
                without --lineage), every region_<layer>, factor, program and domain label (domain labels included: a
                fine-domain tag that still moves is not converged), the stale labels and unlabelled subfactor dependents
                (subfactor.stale_report) and the highest pass seen. A given lineage directory must exist; holding no
                lineage_<name>.json it means no subfactor op yet. Rounds are numbered 0, 1, 2, ... consecutively (round 0 = the
                genes-only names); any other number refuses. Rounds are snapshots, never inferred from pass numbers
  6 stop        over the last two snapshots: stop when (no label changed between them AND nothing is stale) OR the last round
                number has reached the budget (budget B = round 0 plus B loop rounds); the decision names which (stable,
                budget, or both) or why it continues (changed labels, stale items, a first round, a build change after a λ /
                K revisit, a lineage directory given in one round and not the other)
  7 release     <out>/release_v<N>/ (an existing version refuses: a release is never overwritten): region_catalog.json (the
                region_<layer> and domain labels with their hexagons and sections), labels_<name>.json (the whole labels
                file, history included), factor_catalog.json, catalog_diff.json (with --markers), unresolved.tsv
                (provisional factors / programs / children, technical factors tagged so, programs with any red home tier
                even under a better headline, unlabelled / unknown / stale regions,
                unknown or stale domains, unlabelled subfactor dependents, terms the anatomy gate contradicted in >= 2
                passes: revisit λ / K, the user's choice) and provenance.json (inputs with sha256, parameters, the rounds
                ledger, the stop decision). It refuses with no round recorded, unless the stop rule says stop (--allow-open
                records an open release), and unless the build, lineage directory, labels, stale labels and unlabelled
                dependents equal the last round's snapshot (record a round first). Every refusal comes before the first
                write; the bundle is written to a temporary directory and renamed into place

Dataset profile (docs/profiles.md; user ruling 2026-10-27 "profile, not default"): this module holds no dataset value of its
own. `release` (and `unresolved`) read anatomy_gate.persist_passes from the declared profile for the 'contradicted in >= N
passes' line; with no profile the release refuses (ProfileRequired) before writing. `release` prints one GATE line on stderr
with the untagged fine domains it counts but does not list. GENES_SHOWN (6) is a display cut and stays in code; the
technical-factor tag is copied from the annotview build (tree_regions decides it).

Usage:
  python -m cartoagent_lite.factor_catalog build --view DIR --name NAME --out DIR [--verdicts home/pair_verdicts.tsv] \\
      [--lineage SUBDIR] [--markers markers.tsv]
  python -m cartoagent_lite.factor_catalog round --view DIR --name NAME --round 1 --out DIR --lineage SUBDIR
  python -m cartoagent_lite.factor_catalog stop --out DIR --name NAME --budget 5 [--fail-if-continue]
  python -m cartoagent_lite.factor_catalog release --view DIR --name NAME --out DIR --version 1 --budget 5 --lineage SUBDIR \\
      --profile NAME|PATH [--verdicts pair_verdicts.tsv] [--markers markers.tsv] [--allow-open]
"""
import argparse
import csv
import datetime as dt
import json
import os
import re
import shutil
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

TOOL = "factor_catalog"
SUPPORTED, PROVISIONAL = "supported", "provisional"
NOT_MEASURED, GREY = "NOT_MEASURED", "grey"
RANK = {"green": 0, "amber": 1, "red": 2, GREY: 3}            # headline light: the best (lowest) over a program's home tiers
PEEL_BED = re.compile(r"^P(\d+)$")                             # a peel bed of the home check = a region of the `peel` layer
GENES_SHOWN = 6                                                # specific genes listed per entry: a display cut, not a gate
                                                               # (status is judged on the full lists; stays in code)


# ---------------------------------------------------------------------------------------------------- 2 lights ----------
def verdict_light(verdict):
    """The traffic light of a home_check verdict (cartoagent_lite.catalog.light); None / NOT_MEASURED (no verdict) -> grey."""
    from cartoagent_lite.catalog import light
    return GREY if verdict is None or verdict == NOT_MEASURED else light(verdict)


def headline(rows):
    """The best light over home rows (green > amber > red), grey without one."""
    return min((r["light"] for r in rows or ()), key=RANK.__getitem__, default=GREY)


def home_rows(p, entry, pv_home):
    """[{tier, bed, verdict, light, kept, hex, residency, enrichment}] of program p's home tiers in the build, residency and
    enrichment from its pair_verdicts.tsv home rows (None without them; catalog.home_abroad, given the build's programs, has
    refused a verdict that differs between the two). A tier outside TIER_BED refuses."""
    from cartoagent_lite.catalog import TIER_BED
    pv = {r["bed"]: r for r in (pv_home or [])}
    out = []
    for tier, v in sorted((entry.get("home") or {}).items()):
        if tier not in TIER_BED:
            raise ValueError(f"program {p}: home tier {tier!r} is not one of {sorted(TIER_BED)}")
        bed = f"{TIER_BED[tier]}{p}"
        r = pv.get(bed)
        pres = v.get("presence") or (r.get("presence") if r else None)      # presence rule v1 label, when the run has one
        row = dict(tier=tier, bed=bed, verdict=v["verdict"], light=verdict_light(pres or v["verdict"]), kept=bool(v.get("kept")),
                   hex=int(v.get("hex") or 0), residency=r["residency"] if r else None,
                   enrichment=r["enrichment"] if r else None)
        if pres:
            row["presence"] = pres
        out.append(row)
    return out


def abroad_rows(rows, doc, L):
    """home_abroad's abroad rows, a P<b> bed naming region b of the build's `peel` layer (with its current label) when it holds it."""
    peel = doc["regions"].get("peel", {})
    out = []
    for r in rows:
        r = dict(r)
        m = PEEL_BED.match(r["bed"])
        if m and m.group(1) in peel:
            r["region"] = dict(layer="peel", id=int(m.group(1)), label=_label(L, "region_peel", m.group(1)))
        out.append(r)
    return out


# ---------------------------------------------------------------------------------------------------- 3 status ----------
def _label(L, kind, i):
    e = L["labels"].get(kind, {}).get(str(i))
    return e.get("label") if isinstance(e, dict) and str(e.get("label") or "").strip() else None


def cited_genes(evidence):
    """The genes a label's evidence cites (`genes: a, b`, cartoagent_lite.catalog.proposals_to_labels); [] when none (or no such part)."""
    for part in str(evidence or "").split(" | "):
        if part.startswith("genes: "):
            rest = part[len("genes: "):].strip()
            return [] if rest.startswith("none cited") else [g.strip() for g in rest.split(",") if g.strip()]
    return []


def judge(e, item):
    """(status, reasons, cited, distinguishing) of one label entry (or None) against its factor / program entry of the build
    (module docstring, step 3)."""
    from cartoagent_lite.anatomy_gate import UNKNOWN
    from cartoagent_lite.catalog import PROVISIONAL as CONF_PROV, _genes_of
    from cartoagent_lite.subfactor import STALE
    lab = str((e or {}).get("label") or "").strip()
    if not lab:
        return PROVISIONAL, ["unnamed"], [], []
    if lab.lower() == UNKNOWN:
        return PROVISIONAL, ["unknown"], [], []
    why = []
    conf = str(e.get("confidence") or "")
    if conf == STALE:
        why.append("stale: re-tag (a subfactor op changed what it depends on)")
    elif conf == CONF_PROV:
        why.append("confidence provisional")
    cited = cited_genes(e.get("evidence"))
    ev = {g.upper(): g for g in _genes_of(item)}
    spec = {g.upper() for g, _ in item.get("specific", [])}
    if not cited:
        why.append("no cited gene")
    out = [g for g in cited if g.upper() not in ev]
    if out:
        why.append(f"cited gene(s) {out[:6]} are not among its top / specific genes")
    dist = [ev[g.upper()] for g in cited if g.upper() in spec]
    if cited and not dist:
        why.append("no cited gene is among its specific (distinguishing) genes")
    return (PROVISIONAL if why else SUPPORTED), why, cited, dist


# ---------------------------------------------------------------------------------------------------- 1 the catalog -----
def _lineage(lineage_dir, name, build):
    """(path or None, lineage dict) — a given lineage directory must exist (a typo is not "no op"); without lineage_<name>.json
    in it no subfactor op has run yet (ops []); a lineage file of another name or build refuses (subfactor.load_lineage)."""
    from cartoagent_lite.subfactor import load_lineage
    if lineage_dir is None:
        return None, dict(name=name, build=build, ops=[])
    if not os.path.isdir(lineage_dir):
        raise FileNotFoundError(f"{lineage_dir}: no such lineage directory (give the subfactor --out directory; create it "
                                f"empty when no subfactor op has run)")
    p, lin = load_lineage(lineage_dir, name, build)
    return (p if os.path.isfile(p) else None), lin


def _entry(key, fit, model, index, e, item, status, why, cited, dist):
    from cartoagent_lite.anatomy_gate import _decl_term
    e = e or {}
    return dict(key=key, fit=fit, model=model, index=int(index), name=str(e.get("label") or "").strip() or None,
                confidence=str(e.get("confidence") or ""), pass_no=e.get("pass"), prev=e.get("prev"),
                declared_term=_decl_term(e.get("evidence")), status=status, reasons=why, cited=cited, distinguishing=dist,
                specific=[g for g, _ in item.get("specific", [])][:GENES_SHOWN])


def factor_catalog(view_dir, name, verdicts=None, lineage_dir=None):
    """The factor catalog of one annotview build (module docstring, steps 1-3) -> the document (nothing written)."""
    from cartoagent_lite import annotview as AV
    from cartoagent_lite.catalog import home_abroad
    doc = AV._read_doc(view_dir, name)
    b = doc["build"]
    lp_ = os.path.join(view_dir, f"labels_{name}.json")
    L = AV._load_labels(lp_, name, b)
    lin_p, lin = _lineage(lineage_dir, name, b)
    ha = home_abroad(verdicts, doc["programs"]) if verdicts is not None else None
    fk, fp = f"{b}:k_low", f"{b}:fine"
    fits = {fk: dict(model="k_low", k=int(doc.get("k", len(doc["factors"])))),
            fp: dict(model="fine", k=int(doc.get("fine_k", len(doc["programs"]))))}
    by_prog = {}
    for o in lin["ops"]:
        for p in o.get("programs", []):
            rec = dict(op=o["op"], kind=o["kind"])
            if o["kind"] == "combine":
                rec.update(label=o.get("label"), programs=o["programs"])
            else:
                rec.update(fit_id=o["fit_id"], children=[f"{o['fit_id']}:{c['factor']}" for c in o.get("children", [])])
            by_prog.setdefault(int(p), []).append(rec)
    entries = []
    for i, item in sorted(doc["factors"].items(), key=lambda t: int(t[0])):
        e = L["labels"].get("factor", {}).get(str(i))
        ent = _entry(f"{fk}:{i}", fk, "k_low", i, e, item, *judge(e, item))
        ent.update(light=GREY, home=None, abroad=None, lineage=None)     # the home check scores fine programs only
        if item.get("technical"):
            ent["technical"] = True
        entries.append(ent)
    for i, item in sorted(doc["programs"].items(), key=lambda t: int(t[0])):
        e = L["labels"].get("program", {}).get(str(i))
        ent = _entry(f"{fp}:{i}", fp, "fine", i, e, item, *judge(e, item))
        home = home_rows(int(i), item, ha[int(i)]["home"] if ha else None)
        ent.update(light=headline(home), home=home, abroad=abroad_rows(ha[int(i)]["abroad"], doc, L) if ha else None,
                   lineage=by_prog.get(int(i)))
        entries.append(ent)
    for o in lin["ops"]:
        if o["kind"] != "subfactorize":
            continue
        fits[o["fit_id"]] = dict(model="child", k=int(o["k"]), seeds=o["seeds"], op=o["op"], parents=o["programs"], parent_fit=fp)
        for c in o.get("children", []):
            ent = _entry(f"{o['fit_id']}:{c['factor']}", o["fit_id"], "child", c["factor"], None, c, PROVISIONAL,
                         ["child fit: no annotview build names it yet"], [], [])
            ent.update(light=GREY, home=None, abroad=None,
                       lineage=dict(op=o["op"], parents=o["programs"], parent_fit=fp, share=c.get("share"),
                                    n_seeds=c.get("n_seeds"), stable=c.get("stable")))
            entries.append(ent)
    cnt = lambda f: {k: sum(1 for e in entries if f(e) == k) for k in sorted({f(e) for e in entries})}   # noqa: E731
    return dict(name=name, build=b, fits=fits, entries=entries,
                home_check="pair_verdicts.tsv" if verdicts is not None else "build tiers only (no pair_verdicts.tsv: abroad "
                                                                             "not measured)",
                inputs=_inputs(view_dir, name, verdicts=verdicts, lineage=lin_p),
                counts=dict(status=cnt(lambda e: e["status"]), light=cnt(lambda e: e["light"]), model=cnt(lambda e: e["model"])))


def _inputs(view_dir, name, **extra):
    """{role: {path, sha256}} of the build, its labels and every given extra file."""
    from cartoagent_lite.annotview import _file_sha
    files = dict(data=os.path.join(view_dir, f"{name}.json"), labels=os.path.join(view_dir, f"labels_{name}.json"), **extra)
    return {k: dict(path=os.path.abspath(p), sha256=_file_sha(p)) for k, p in files.items() if p is not None and os.path.isfile(p)}


# ---------------------------------------------------------------------------------------------------- 4 diff ------------
def catalog_diff(fc, markers):
    """The proposed diff of a factor catalog against the starting marker catalog (module docstring, step 4) -> the proposal
    document. markers: a path or cartoagent_lite.catalog.load_catalog's dict. Nothing is written."""
    from cartoagent_lite.anatomy_gate import UNKNOWN, term_index
    from cartoagent_lite.catalog import load_catalog
    cat = load_catalog(markers) if isinstance(markers, str) else markers
    names, _ = term_index(cat)
    by = {t["term"]: t for t in cat["terms"]}

    def resolve(nm, declared):
        t = names.get(str(nm).strip().upper())
        if t is not None:
            return t, "label"
        if declared and declared.strip().upper() in names:
            return names[declared.strip().upper()], "declared term"
        return None, None

    new, renamed, unsupported, markers_add, conflicts, used = {}, [], [], {}, [], {}
    for e in fc["entries"]:
        nm = e["name"]
        if not nm or nm.lower() == UNKNOWN:
            continue
        term, how = resolve(nm, e["declared_term"])
        if term is not None:
            used.setdefault(term, []).append(e["status"])
        if e["status"] != SUPPORTED:
            unsupported.append(dict(item=e["key"], name=nm, term=term, reasons=e["reasons"]))
            continue
        if term is None:
            d = new.setdefault(nm.upper(), dict(term=nm, positive=[], items=[], sources=[]))
            d["positive"] += [g for g in e["cited"] if g not in d["positive"]]
            d["items"].append(e["key"])
            d["sources"].append(f"{TOOL} {e['key']}")
        else:
            if how == "declared term":
                renamed.append(dict(item=e["key"], name=nm, term=term, via="declared term",
                                    proposal=f"add {nm!r} as a synonym of {term!r}"))
            pos = {g.upper() for g in by[term]["positive"]}
            neg = {g.upper() for g in by[term]["negative"]}
            add = [g for g in e["cited"] if g.upper() not in pos and g.upper() not in neg]
            if add:
                m = markers_add.setdefault(term, dict(term=term, add_positive=[], items=[]))
                m["add_positive"] += [g for g in add if g not in m["add_positive"]]
                m["items"].append(e["key"])
            bad = [g for g in e["cited"] if g.upper() in neg]
            if bad:
                conflicts.append(dict(item=e["key"], name=nm, term=term, negative_cited=bad))
        prev = e.get("prev")
        if prev and str(prev).strip().lower() != UNKNOWN:
            pt, _ = resolve(prev, None)
            if pt != term:
                renamed.append(dict(item=e["key"], name=nm, term=term, via="relabelled", prev=prev, prev_term=pt))
    terms_unsupported = sorted(t for t, st in used.items() if SUPPORTED not in st)
    return dict(name=fc["name"], build=fc["build"], catalog=dict(path=cat["path"], sha256=cat["sha256"], terms=len(cat["terms"])),
                note="a proposal: nothing here is written to the catalog; a person edits the catalog file",
                new=list(new.values()), renamed=renamed, unsupported=unsupported, terms_unsupported=terms_unsupported,
                markers=list(markers_add.values()), conflicts=conflicts)


def write_proposal(path, diff):
    """Write a catalog diff; a path that is the marker catalog itself refuses."""
    from cartoagent_lite.annotview import _dump
    if os.path.realpath(path) == os.path.realpath(diff["catalog"]["path"]):
        raise ValueError(f"{path} is the marker catalog: the diff is a proposal beside it, never a write to it")
    _dump(path, diff)
    return path


def build(view_dir, name, out_dir, verdicts=None, lineage_dir=None, markers=None, log=print):
    """Write <out>/factor_catalog_<name>.json (and, with markers, catalog_diff_<name>.json). -> (catalog, diff or None)."""
    from cartoagent_lite.annotview import _dump
    fp = os.path.join(out_dir, f"factor_catalog_{name}.json")
    if isinstance(markers, str) and os.path.realpath(fp) == os.path.realpath(markers):
        raise ValueError(f"{fp} is the marker catalog: choose another --out or --name (it is never overwritten)")
    fc = factor_catalog(view_dir, name, verdicts, lineage_dir)
    diff = catalog_diff(fc, markers) if markers is not None else None
    os.makedirs(out_dir, exist_ok=True)
    dp = os.path.join(out_dir, f"catalog_diff_{name}.json")
    if diff is not None:
        write_proposal(dp, diff)
    _dump(fp, fc)
    log(f"FACTOR_CATALOG name={name} build={fc['build']} entries={len(fc['entries'])} status={fc['counts']['status']} "
        f"light={fc['counts']['light']} -> {fp}" + (f"; diff new={len(diff['new'])} renamed={len(diff['renamed'])} "
                                                    f"unsupported={len(diff['unsupported'])} -> {dp}" if diff else ""))
    return fc, diff


# ---------------------------------------------------------------------------------------------------- 5 rounds ----------
def snapshot(view_dir, name, lineage_dir=None):
    """{build, lineage, labels: {kind: {id: label}}, stale: {kind: [ids]}, unlabelled: {kind: [ids]}, n_stale, max_pass} of the
    labels now. lineage = the absolute lineage directory read, or None (not given: subfactor work unseen)."""
    from cartoagent_lite import annotview as AV
    from cartoagent_lite.subfactor import stale_report
    doc = AV._read_doc(view_dir, name)
    L = AV._load_labels(os.path.join(view_dir, f"labels_{name}.json"), name, doc["build"])
    if lineage_dir is not None:
        _lineage(lineage_dir, name, doc["build"])
        lineage_dir = os.path.abspath(lineage_dir)
    labs, mp = {}, 0
    for kind, ent in sorted(L["labels"].items()):
        if not (kind.startswith("region_") or kind in ("factor", "program", "domain")) or not isinstance(ent, dict):
            continue
        for i, e in ent.items():
            if isinstance(e, dict):
                mp = max([mp] + [int(h.get("pass") or 0) for h in e.get("history", [])])
                if str(e.get("label") or "").strip():
                    labs.setdefault(kind, {})[str(i)] = e["label"]
    rep = stale_report(view_dir, name, lineage_dir)
    stale = {k: sorted(v, key=int) for k, v in rep["labels"].items()}
    n = sum(len(v) for v in stale.values()) + sum(len(v) for v in rep["unlabelled"].values())
    return dict(build=doc["build"], lineage=lineage_dir, labels=labs, stale=stale, unlabelled=rep["unlabelled"], n_stale=n,
                max_pass=mp)


def load_rounds(out_dir, name):
    """(path, ledger {"name", "rounds": [...]}) — a fresh ledger when absent; another name refuses."""
    p = os.path.join(out_dir, f"rounds_{name}.json")
    if not os.path.isfile(p):
        return p, dict(name=name, rounds=[])
    with open(p) as fh:
        R = json.load(fh)
    if not isinstance(R, dict) or not isinstance(R.get("rounds"), list) or R.get("name") != name:
        raise ValueError(f"{p}: not the rounds ledger of {name!r} ({{'name', 'rounds'}})")
    return p, R


def record_round(view_dir, name, round_no, out_dir, lineage_dir=None, log=print):
    """Append the snapshot of round `round_no` to <out>/rounds_<name>.json (module docstring, step 5). -> the snapshot."""
    from cartoagent_lite.annotview import _dump
    if isinstance(round_no, bool) or not isinstance(round_no, int) or round_no < 0:
        raise ValueError(f"round must be an integer >= 0, got {round_no!r}")
    p, R = load_rounds(out_dir, name)
    want = R["rounds"][-1]["round"] + 1 if R["rounds"] else 0
    if round_no != want:
        raise ValueError(f"round {round_no}: the next round is {want} (rounds go 0, 1, 2, ... one per iteration: the budget "
                         f"counts them)")
    s = dict(round=round_no, recorded=_now(), **snapshot(view_dir, name, lineage_dir))
    os.makedirs(out_dir, exist_ok=True)
    _dump(p, dict(R, rounds=R["rounds"] + [s]))
    log(f"FACTOR_CATALOG_ROUND name={name} round={round_no} build={s['build']} labels="
        f"{ {k: len(v) for k, v in s['labels'].items()} } stale={s['n_stale']} max_pass={s['max_pass']} -> {p}")
    return s


def _now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


# ---------------------------------------------------------------------------------------------------- 6 stop ------------
def _id_order(i):
    """Sort key of an id: whole numbers by value, then any other id as text (an installed cartoagent store has such ids)."""
    s = str(i)
    return (0, int(s), "") if re.fullmatch(r"-?\d+", s) else (1, 0, s)


def label_changes(a, b):
    """{kind: [ids]} whose label differs between two snapshots' labels (added, removed or retyped)."""
    out = {}
    for kind in sorted(set(a) | set(b)):
        x, y = a.get(kind, {}), b.get(kind, {})
        ids = sorted((i for i in set(x) | set(y) if x.get(i) != y.get(i)), key=_id_order)
        if ids:
            out[kind] = ids
    return out


def stop_decision(rounds, budget):
    """The stop rule over a rounds ledger (module docstring, step 6) -> {stop, reasons, round, budget, changed, n_changed,
    n_stale, message}."""
    if isinstance(budget, bool) or not isinstance(budget, int) or budget < 1:
        raise ValueError(f"budget must be an integer >= 1 (rounds), got {budget!r}")
    rs = rounds["rounds"] if isinstance(rounds, dict) else rounds
    if not rs:
        raise ValueError("no round recorded: record one (factor_catalog round) before asking the stop rule")
    last = rs[-1]
    changed, why = {}, []
    if len(rs) < 2:
        why.append("first round: nothing to compare")
    elif rs[-2]["build"] != last["build"]:
        why.append(f"build changed ({rs[-2]['build']} -> {last['build']}): ids are not comparable")
    elif rs[-2].get("lineage") != last.get("lineage"):
        why.append(f"lineage directory changed ({rs[-2].get('lineage')} -> {last.get('lineage')}): stale items are not "
                   f"comparable (give the same --lineage every round)")
    else:
        changed = label_changes(rs[-2]["labels"], last["labels"])
        if changed:
            why.append(f"{sum(len(v) for v in changed.values())} label(s) changed since round {rs[-2]['round']}")
    if last["n_stale"]:
        why.append(f"{last['n_stale']} stale item(s)")
    reasons = (["stable"] if not why else []) + (["budget"] if last["round"] >= budget else [])
    msg = (f"stop: {' + '.join(reasons)} (round {last['round']} of budget {budget})" if reasons else
           f"continue: {'; '.join(why)} (round {last['round']} of budget {budget})")
    return dict(stop=bool(reasons), reasons=reasons, round=last["round"], budget=budget, changed=changed,
                n_changed=sum(len(v) for v in changed.values()), n_stale=last["n_stale"], open=why, message=msg)


# ---------------------------------------------------------------------------------------------------- 7 release ---------
def unresolved(fc, doc, L, lineage_dir=None, view_dir=None, profile=None, log=None):
    """[(kind, id, name, reason)] still open in a release (module docstring, step 7). The anatomy-gate line reads
    anatomy_gate.persist_passes from the profile (anatomy_gate.persistent); undeclared, it refuses (ProfileRequired). log: when
    given, one GATE line counting the untagged fine domains (counted, not listed)."""
    from cartoagent_lite.anatomy_gate import UNKNOWN, gate_checks, persistent
    from cartoagent_lite.subfactor import STALE, stale_report
    rows, n_dom, n_untagged = [], 0, 0
    for e in fc["entries"]:
        kind = {"k_low": "factor", "fine": "program", "child": "child"}[e["model"]]
        if e["status"] != SUPPORTED:
            tech = "technical factor (naming optional): " if e.get("technical") else ""
            rows.append((kind, e["key"], e["name"] or "", tech + "; ".join(e["reasons"])))
        red = [h for h in e["home"] or () if h["light"] == "red"]
        if red:                                      # any red tier, also under a better headline
            rows.append((kind, e["key"], e["name"] or "", "home verdict red: " + ", ".join(
                f"{h['tier']} {h.get('presence') or h['verdict']}" for h in red) + f" (headline {e['light']})"))   # the v1 label, not the code
    kinds = [(f"region_{ly}", R) for ly, R in doc["regions"].items()] + [("domain", {str(d["id"]): d for d in doc["fine_domains"]})]
    for kind, R in kinds:
        for i in sorted(R, key=int):
            e = L["labels"].get(kind, {}).get(str(i)) or {}
            lab = str(e.get("label") or "").strip()
            n_dom += kind == "domain"
            if not lab:
                if kind != "domain":                 # an untagged fine domain is the common case: counted, not listed
                    rows.append((kind, str(i), "", "unlabelled"))
                else:
                    n_untagged += 1
            elif lab.lower() == UNKNOWN:
                rows.append((kind, str(i), lab, "unknown"))
            elif e.get("confidence") == STALE:
                rows.append((kind, str(i), lab, "stale: re-tag"))
    if view_dir is not None and lineage_dir is not None:
        for kind, ids in stale_report(view_dir, fc["name"], lineage_dir)["unlabelled"].items():
            rows += [(kind, i, "", "unlabelled dependent of a subfactor op") for i in ids]
    if log is not None:
        log(f"GATE factor_catalog unresolved: {n_untagged} of {n_dom} fine domains untagged (counted, not listed in "
            f"unresolved.tsv)")
    for d in persistent(gate_checks(L), profile=profile):
        if d["by"] == "term":
            rows.append(("term", d["term"], "", f"contradicted by the anatomy gate in passes {d['passes']} "
                                               f"({', '.join(d['items'])}): revisit lambda / K (the user's choice)"))
        else:
            kind, i = d["item"].rsplit(":", 1)
            rows.append((kind, i, "", f"contradicted by the anatomy gate in passes {d['passes']} under terms {d['terms']}: "
                                      f"revisit lambda / K (the user's choice)"))
    return rows


def region_catalog(doc, L):
    """{name, build, layers: {layer: {id: {label, confidence, evidence, pass, hex, sections}}}, domains: {...}} — the region and
    domain labels of the labels file with their footprint."""
    def ent(kind, i, extra):
        e = L["labels"].get(kind, {}).get(str(i)) or {}
        return dict(label=e.get("label"), confidence=e.get("confidence", ""), evidence=e.get("evidence", ""), pass_no=e.get("pass"),
                    **extra)
    layers = {ly: {str(r): ent(f"region_{ly}", r, dict(hex=v["hex"], sections=v["sections"])) for r, v in R.items()}
              for ly, R in doc["regions"].items()}
    doms = {str(d["id"]): ent("domain", d["id"], dict(kind=d["kind"], unit=d["unit"], program=d["program"], hex=d["hex"], sections=d.get("sections")))
            for d in doc["fine_domains"]}
    return dict(name=doc["name"], build=doc["build"], layers=layers, domains=doms)


def release(view_dir, name, out_dir, version, budget, verdicts=None, lineage_dir=None, markers=None, allow_open=False, log=print,
            profile=None):
    """Write the release bundle <out>/release_v<version>/ (module docstring, step 7). -> its path. profile: the dataset
    profile whose anatomy_gate.persist_passes sets the 'contradicted in >= N passes' line of unresolved.tsv; undeclared, the
    release refuses (ProfileRequired) before anything is written."""
    from cartoagent_lite import annotview as AV
    from cartoagent_lite.anatomy_gate import resolve_persist
    resolve_persist(None, profile)                   # refuse before any work when the profile does not declare it
    if isinstance(version, bool) or not isinstance(version, int) or version < 1:
        raise ValueError(f"version must be an integer >= 1, got {version!r}")
    dest = os.path.join(out_dir, f"release_v{version}")
    if os.path.exists(dest):
        raise ValueError(f"{dest}: exists (a release is never overwritten: give the next version)")
    for f in [p for p in (verdicts, markers) if p is not None]:
        if not os.path.isfile(f):
            raise FileNotFoundError(f)
    rp, R = load_rounds(out_dir, name)
    if not R["rounds"]:
        raise ValueError(f"{rp}: no round recorded: record one (factor_catalog round) before a release, open or not")
    stop = stop_decision(R, budget)
    if not allow_open and not stop["stop"]:
        raise ValueError(f"the stop rule says {stop['message']}: release refused (--allow-open records an open release)")
    now, last = snapshot(view_dir, name, lineage_dir), R["rounds"][-1]
    moved = [k for k in ("build", "lineage", "stale", "unlabelled") if last.get(k) != now[k]]
    if moved:
        raise ValueError(f"{', '.join(moved)} differ from round {last['round']}'s snapshot ({ {k: last.get(k) for k in moved} } -> "
                         f"{ {k: now[k] for k in moved} }): record a round first (with the same --lineage), so the release is a "
                         f"recorded state")
    ch = label_changes(last["labels"], now["labels"])
    if ch:
        raise ValueError(f"labels changed since round {last['round']} ({ {k: len(v) for k, v in ch.items()} }): record a round "
                         f"first, so the release is a recorded state")
    fc = factor_catalog(view_dir, name, verdicts, lineage_dir)
    diff = catalog_diff(fc, markers) if markers is not None else None
    doc = AV._read_doc(view_dir, name)
    L = AV._load_labels(os.path.join(view_dir, f"labels_{name}.json"), name, doc["build"])
    unres = unresolved(fc, doc, L, lineage_dir, view_dir, profile=profile, log=lambda m: print(m, file=sys.stderr))
    lin_p = os.path.join(lineage_dir, f"lineage_{name}.json") if lineage_dir is not None else None
    prov = dict(tool=TOOL, name=name, build=doc["build"], version=version, created=_now(),
                inputs=_inputs(view_dir, name, verdicts=verdicts, lineage=lin_p, markers=markers,
                               rounds=rp if R["rounds"] else None),
                parameters=dict(budget=budget, allow_open=bool(allow_open)), stop=stop, rounds=R["rounds"],
                counts=dict(fc["counts"], unresolved=len(unres)))
    tmp = os.path.join(out_dir, f".release_v{version}.tmp")
    if os.path.exists(tmp):
        shutil.rmtree(tmp)                           # a crashed earlier attempt: never released
    os.makedirs(tmp)
    AV._dump(os.path.join(tmp, "region_catalog.json"), region_catalog(doc, L))
    AV._dump(os.path.join(tmp, f"labels_{name}.json"), L)
    AV._dump(os.path.join(tmp, "factor_catalog.json"), fc)
    if diff is not None:
        AV._dump(os.path.join(tmp, "catalog_diff.json"), diff)
    with open(os.path.join(tmp, "unresolved.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["kind", "id", "name", "reason"])
        w.writerows([[str(c).replace("\t", " ").replace("\n", " ") for c in r] for r in unres])
    AV._dump(os.path.join(tmp, "provenance.json"), prov)
    os.replace(tmp, dest)
    log(f"FACTOR_CATALOG_RELEASE name={name} build={doc['build']} version={version} stop="
        f"{stop['message'] if stop else 'no round recorded'}{' (OPEN)' if allow_open and not (stop and stop['stop']) else ''} "
        f"unresolved={len(unres)} -> {dest}")
    return dest


# ---------------------------------------------------------------------------------------------------- CLI ---------------
def main(argv=None):
    ap = argparse.ArgumentParser(prog="factor_catalog", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="write the factor catalog (and the proposed marker-catalog diff)")
    r = sub.add_parser("round", help="record this round's label snapshot in the rounds ledger")
    s = sub.add_parser("stop", help="the stop rule over the last two recorded rounds")
    rl = sub.add_parser("release", help="write the versioned release bundle")
    for p in (b, r, rl):                             # round and release must see the subfactor work: --lineage required
        p.add_argument("--view", required=True)
        p.add_argument("--lineage", required=p is not b, help="the subfactor --out directory (it must exist; without "
                                                              "lineage_<name>.json in it: no subfactor op yet)")
    for p in (b, r, s, rl):
        p.add_argument("--name", required=True)
        p.add_argument("--out", required=True)
    for p in (b, rl):
        p.add_argument("--verdicts", help="home_check pair_verdicts.tsv: home residency / enrichment and abroad beds")
        p.add_argument("--markers", help="the starting marker catalog (cartoagent_lite.catalog): write the proposed diff")
    r.add_argument("--round", dest="round_no", type=int, required=True)
    for p in (s, rl):
        p.add_argument("--budget", type=int, required=True, help="the round budget (the user's choice)")
    s.add_argument("--fail-if-continue", action="store_true", help="exit 1 when the rule says continue")
    rl.add_argument("--version", type=int, required=True)
    rl.add_argument("--allow-open", action="store_true", help="release although the stop rule says continue (recorded)")
    from cartoagent_lite import profiles
    profiles.add_cli_arg(rl)                         # anatomy_gate.persist_passes for the unresolved.tsv revisit line
    a = ap.parse_args(argv)
    if a.cmd == "build":
        build(a.view, a.name, a.out, a.verdicts, a.lineage, a.markers)
    elif a.cmd == "round":
        record_round(a.view, a.name, a.round_no, a.out, a.lineage)
    elif a.cmd == "stop":
        d = stop_decision(load_rounds(a.out, a.name)[1], a.budget)
        for kind, ids in sorted(d["changed"].items()):
            print(f"CHANGED {kind} {', '.join(ids[:20])}{' ...' if len(ids) > 20 else ''}")
        print(f"FACTOR_CATALOG_STOP name={a.name} stop={'yes' if d['stop'] else 'no'} {d['message']}")
        return 1 if (a.fail_if_continue and not d["stop"]) else 0
    else:
        release(a.view, a.name, a.out, a.version, a.budget, a.verdicts, a.lineage, a.markers, a.allow_open, profile=a.profile)
    return 0


if __name__ == "__main__":
    sys.exit(main())
