#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-18 for the spatial annotation loop (steps 4, 5 and 9: name factors from
#   genes, propose region labels, rename factors). No dataset value, gene list or term list: the catalog is always a file the
#   user supplies. See PROVENANCE.tsv.
"""catalog — a user-supplied marker catalog, marker evidence for factors, programs and regions, evidence packets for an agent
naming pass, and the merge of its proposed names back into an annotview labels file. It decides nothing: every name stays a
label in annotview's labels file, provisional evidence. This module calls no network and no LLM; web, literature or model
knowledge reach it only as the catalog file and as the proposals file an agent writes.

  1 catalog     a TSV (one row per term, list cells separated by `;`) or a JSON file ({"terms": [...]} or a bare list of
                objects). Fields: term (required), parent, synonyms, positive (required, >= 1 gene), negative, stage_min /
                stage_max (a numeric window in the catalog's own stage scale; JSON may give "stage": [min, max]), location,
                adjacent, sources. Every error is collected and refused together (ValueError): an unknown column or key, an
                empty term, a duplicate term or a synonym naming another term (case-insensitive), an unknown parent, a parent
                cycle, an adjacent name that is no term or synonym (or the term itself), no positive marker, a gene listed
                both positive and negative, a marker holding a comma or a space (a cell separated with `,` instead of `;`), a
                stage that is not a number or min > max, a JSON term giving both "stage" and stage_min / stage_max
  2 universe    the genes a factor's genes were drawn from: the first column of a punkst model.tsv (header `Feature ...`) or a
                list (one gene per line, optional header `gene`). Duplicates refuse. Genes match the catalog case-insensitively,
                so two universe genes equal up to case refuse. One universe per model: --universe is the program model's
                (K_fine: program and domain packets) and --region-universe the region model's (K_low: factor and region
                packets; the region fit may keep genes the program fit dropped as technical). Without --region-universe,
                --universe serves both. A gene the build lists for a model that is missing from that model's universe refuses
  3 overlap     per term, markers outside the universe are dropped first (counted as off_panel) and the query is cut to the
                universe. With N universe genes, n query genes, K positive markers on panel and h of them in the query:
                p_pos = P(X >= h), X ~ hypergeometric(N, K, n), exact (integer binomials, math.comb); p_neg the same tail for the
                negative markers (1 without a negative hit). score = -log10 p_pos + log10 p_neg (positive minus negative
                evidence). Terms with h >= 1 are ranked by score, then p_pos, then term; the top TOP_TERMS (5) are reported with
                the genes that hit. A term with no positive marker on panel is untestable and never reported as a hit
  4 evidence    packets from an annotview build (<view>/<name>.json, never recomputed): the query of a factor (domain-seed
                consensus factor) or program (fine program) is its top and specific genes, of a region its region-specific
                genes. Round 0 = genes only: factor and program packets, no region, no domain, no current label, no home
                verdict. Round >= 1 adds the current labels (labels_<name>.json, same build), region packets per layer
                (region_<layer>: region genes, consensus-factor and fine-program composition with their current labels, fine
                domains, `rejected`: the terms the anatomy gate contradicted for it, with their passes), domain packets (the
                domain's program, its genes and labels, its region per layer, `rejected`), per factor and program `regions`
                (every [layer, region, share, current label] whose mix lists it) and, per program, home (its own tiers, from
                the build) and abroad (every other scored bed, home_check's pair_verdicts.tsv; locations, not verdicts: a
                second site counts only when 'program supported'; a build tier whose verdict differs from the file refuses),
                each row with its traffic light (LIGHTS: from presence_v1 on a v1 table, the record code on a pre-v1 one). --kinds limits the
                packets to some kinds (step 5: region domain; step 9: factor program), so a merge refuses the others. Every
                item lists evidence_genes: the genes a proposed name may cite. Written with annotview's writer (a NaN refuses)
  5 merge       a proposals file {"name", "build", "round", "proposals": {kind: {id: {label, genes, term, confidence, note,
                sources}}}} against the packets it answers: same name and build as the packets and the build; every kind and id
                must have a packet; every cited gene must be in that item's evidence_genes (a gene outside them refuses: the
                agent was not shown it); a confidence the tools reserve (`stale`, `combined`, `anatomy_gate...`) and a '|' in
                term, note or a source refuse (the evidence text is split on " | "). A name with no cited gene stays
                `provisional` whatever confidence it claims. The pass goes through annotview.merge_labels (history, prev,
                independent checks, same refusals); the cited genes, term, sources and note become its evidence text.
                "unknown" is a valid label

Dataset profile (docs/profiles.md; user ruling 2026-10-27 "profile, not default"; docs/generalizable_gates.md): TOP_TERMS (5) is
no longer a module default; it is the profile's catalog.top_terms (the pup and MOSTA profiles declare 5). An explicit `top` /
--top wins. With no profile, overlap() and evidence() refuse (ProfileRequired) unless `top` is given. `evidence` prints one
GATE line on stderr per run: the items whose hit list the cut truncated (and the terms left out), and the catalog terms
that are untestable on each model's universe (no positive marker on panel: never a hit, so absent from every packet; not
measured here, not "tested and absent"). The packets are unchanged. Kept in code, with no number: the traffic-light map
(presence rule v1, a ruling), case-insensitive gene matching and the hypergeometric score.

Usage:
  python -m cartoagent_lite.catalog check --catalog markers.tsv [--universe fine.model.tsv]
  python -m cartoagent_lite.catalog evidence --view DIR --name NAME --catalog markers.tsv --universe fine.model.tsv --round 0 \\
      --out packets_r0.json --profile NAME|PATH [--region-universe regions.model.tsv] [--verdicts home/pair_verdicts.tsv] \\
      [--stage S] [--top N] [--kinds region domain]
  python -m cartoagent_lite.catalog merge --view DIR --name NAME --packets packets_r0.json --proposals names_r0.json --pass 1 \\
      [--independent]
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# TOP_TERMS (5, catalog terms reported per item) moved to the dataset profile's catalog.top_terms (module docstring).
MOD = "catalog"


def _top(top, profile):
    """An explicit `top` wins; else the profile's catalog.top_terms; neither refuses (ProfileRequired). No built-in default."""
    if top is not None:
        return top
    from cartoagent_lite import profiles
    return profiles.load(profile).get(MOD, "top_terms")


FIELDS =("term", "parent", "synonyms", "positive", "negative", "stage_min", "stage_max", "location", "adjacent", "sources")
LISTS = ("synonyms", "positive", "negative", "adjacent", "sources")
PROPOSAL_FIELDS = ("label", "genes", "term", "confidence", "note", "sources")
PROVISIONAL = "provisional"
KINDS = ("factor", "program", "region", "domain")              # evidence --kinds ("region" = every region_<layer>)
PRESENCE_LIGHTS = {"program supported": "green", "genes only": "amber", "no qualifying core evidence": "red",
                   "unassessable": "grey"}   # presence rule v1 (home_check presence_v1, one canonical string per label)
LIGHTS = {**PRESENCE_LIGHTS,
          "GENUINE": "green", "MIDDLE": "amber", "INCONCLUSIVE": "amber", "AMBIENT-DECLARED": "red",
          "EYES": "red"}   # + NOTPROG-*: red. EYES = home_check's rung-2 FAIL whose type ties (core = tail mass): failed, needs a look
# The record codes (GENUINE ... EYES, NOTPROG-*) are pre-v1: GENUINE is the v1 vote at the 3x line only (no null, background or
# credit check), never "program supported". They keep their lights only for reading a pre-v1 table (no presence_v1 column);
# a v1 table is lit from presence_v1 (row_light), never from its record code.
# home_check's rung-2 FAIL types (pre-v1 record codes, ECHO-1/2/3 before 2026-10-22). Under rule v1 they are descriptive fail
# types, not verdicts; the label is genes only / no qualifying core evidence. Echo has no confirmed case until the spatial
# gradient test runs: report 'boundary-pattern candidate'. Tables written before the rename still say ECHO-n; readers map
# them through canonical().
NOT_PROGRAM = {"ECHO-1": "NOTPROG-BORROWED",      # rung 1 FAIL too: the bed's mass for the program sits on other programs' genes
               "ECHO-2": "NOTPROG-TAIL",          # the program's own minor (tail) genes carry more mass than its core
               "ECHO-3": "NOTPROG-UNLOCALIZED"}   # the core carries the mass, but no core gene localizes in the bed


def canonical(verdict):
    """A home_check verdict code in its current spelling (legacy ECHO-1/2/3 -> NOTPROG-*); anything else unchanged."""
    return NOT_PROGRAM.get(verdict, verdict)
OWN_BED = re.compile(r"^(T|CF|L)(\d+)$")                       # a program's own beds in the home check (fine, coarse, large)
TIER_BED = {"fine": "T", "coarse": "CF", "large": "L"}         # home_verdicts.tsv tier -> the program's own bed prefix


def light(verdict):
    """The traffic light of a presence label: program supported green, genes only amber, no qualifying core evidence /
    AMBIENT-DECLARED red, unassessable grey; pre-v1 codes read as legacy (GENUINE green, MIDDLE / INCONCLUSIVE amber,
    NOTPROG-* (legacy ECHO-<n>) / EYES red) for tables without presence_v1 only (row_light picks the label).
    Any other string refuses (a verdict this map does not know is not silently amber)."""
    v = canonical(str(verdict))
    if v in LIGHTS:
        return LIGHTS[v]
    if v in NOT_PROGRAM.values():
        return "red"
    raise ValueError(f"verdict {v!r} has no traffic light (known: {sorted(LIGHTS)}, {sorted(NOT_PROGRAM.values())} and legacy "
                     f"{sorted(NOT_PROGRAM)})")


def _present(x):
    return isinstance(x, str) and x.strip() != ""


def row_light(row):
    """The light of a home-check row (dict): from its presence label (rule v1) when it has one, else from its pre-v1 record code."""
    p = row.get("presence")
    return light(p) if _present(p) else light(row["verdict"])


# ---------------------------------------------------------------------------------------------------- 1 catalog ---------
def _cell_list(v):
    if v is None:
        return []
    if isinstance(v, list):
        return [str(x).strip() for x in v if str(x).strip()]
    return [x.strip() for x in str(v).split(";") if x.strip()]


def _stage(v, where, errs):
    if v is None or (isinstance(v, str) and not v.strip()):
        return None
    try:
        f = float(v) if not isinstance(v, bool) else math.nan
    except (TypeError, ValueError):
        errs.append(f"{where}: stage {v!r} is not a number")
        return None
    if not math.isfinite(f):
        errs.append(f"{where}: stage {v!r} is not a finite number")
        return None
    return f


def _raw_terms(path):
    """[(where, {field: value})] of a catalog file, before validation."""
    if path.lower().endswith(".json"):
        with open(path) as fh:
            src = json.load(fh)
        rows = src.get("terms") if isinstance(src, dict) else src
        if not isinstance(rows, list) or not all(isinstance(r, dict) for r in rows):
            raise ValueError(f'{path}: a JSON catalog is {{"terms": [{{term, positive, ...}}, ...]}} or a list of such objects')
        out = []
        for i, r in enumerate(rows):
            r = dict(r)
            if "stage" in r:
                s = r.pop("stage")
                if not isinstance(s, list) or len(s) != 2:
                    raise ValueError(f"{path}: term #{i + 1}: stage must be [min, max], got {s!r}")
                if "stage_min" in r or "stage_max" in r:
                    raise ValueError(f"{path}: term #{i + 1}: stage and stage_min / stage_max both given (give one form)")
                r.update(stage_min=s[0], stage_max=s[1])
            out.append((f"{path}: term #{i + 1}", r))
        return out
    with open(path) as fh:
        lines = [ln.rstrip("\n").rstrip("\r") for ln in fh if ln.strip() and not ln.startswith("#")]
    if not lines:
        raise ValueError(f"{path}: empty catalog")
    head = [h.strip() for h in lines[0].split("\t")]
    out = []
    for i, ln in enumerate(lines[1:], start=2):
        cells = ln.split("\t")
        if len(cells) > len(head):
            raise ValueError(f"{path}: line {i}: {len(cells)} cells, header has {len(head)}")
        out.append((f"{path}: line {i}", dict(zip(head, cells + [""] * (len(head) - len(cells))))))
    if not out:
        raise ValueError(f"{path}: a header and no term")
    return out


def load_catalog(path):
    """The catalog (module docstring, step 1) -> {"path", "sha256", "terms": [term dicts in file order]}; a term dict holds
    term, parent (None), synonyms, positive, negative, stage ([min, max], either may be None; None without one), location,
    adjacent, sources. Every error refuses together (ValueError)."""
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    errs, terms = [], []
    for where, r in _raw_terms(path):
        bad = sorted(set(r) - set(FIELDS))
        if bad:
            errs.append(f"{where}: unknown field(s) {bad} (allowed {list(FIELDS)})")
        t = str(r.get("term") or "").strip()
        if not t:
            errs.append(f"{where}: empty term")
            continue
        d = {k: _cell_list(r.get(k)) for k in LISTS}
        d.update(term=t, parent=str(r.get("parent") or "").strip() or None, location=str(r.get("location") or "").strip())
        lo, hi = _stage(r.get("stage_min"), f"{where} ({t})", errs), _stage(r.get("stage_max"), f"{where} ({t})", errs)
        if lo is not None and hi is not None and lo > hi:
            errs.append(f"{where} ({t}): stage_min {lo:g} > stage_max {hi:g}")
        d["stage"] = None if lo is None and hi is None else [lo, hi]
        if not d["positive"]:
            errs.append(f"{where} ({t}): no positive marker")
        odd = [g for g in d["positive"] + d["negative"] if re.search(r"[\s,]", g)]
        if odd:                                        # "g1, g2" would be one marker that never matches
            errs.append(f"{where} ({t}): marker(s) with a comma or a space {odd[:4]} (separate markers with ';')")
        both = sorted({g.upper() for g in d["positive"]} & {g.upper() for g in d["negative"]})
        if both:
            errs.append(f"{where} ({t}): gene(s) both positive and negative {both}")
        d["_where"] = where
        terms.append(d)
    owner = {}
    for i, d in enumerate(terms):                      # a term, or a synonym, names one term only (case-insensitive)
        for k in sorted({d["term"].upper()} | {s.upper() for s in d["synonyms"]}):
            if k in owner and owner[k] != i:
                errs.append(f"{d['_where']} ({d['term']}): {k!r} already names term {terms[owner[k]]['term']!r} (a duplicate "
                            f"term or synonym)")
            owner.setdefault(k, i)
    by = {d["term"]: d for d in terms}
    for i, d in enumerate(terms):
        if d["parent"] is not None and d["parent"] not in by:
            errs.append(f"{d['_where']} ({d['term']}): unknown parent {d['parent']!r}")
        odd = [a for a in d["adjacent"] if a.upper() not in owner]          # term or synonym, case-insensitive
        if odd:
            errs.append(f"{d['_where']} ({d['term']}): adjacent {odd[:4]} name no term or synonym")
        if any(owner.get(a.upper()) == i for a in d["adjacent"]):
            errs.append(f"{d['_where']} ({d['term']}): adjacent names the term itself")
    for d in terms:                                    # parent cycles
        seen, p = {d["term"]}, d["parent"]
        while p is not None and p in by:
            if p in seen:
                errs.append(f"{d['_where']} ({d['term']}): parent cycle through {p!r}")
                break
            seen.add(p)
            p = by[p]["parent"]
    if errs:
        raise ValueError(f"{path}: " + "; ".join(errs))
    for d in terms:
        d.pop("_where")
    return dict(path=os.path.abspath(path), sha256=_file_sha(path), terms=terms)


def _file_sha(path):
    from cartoagent_lite.annotview import _file_sha as sha
    return sha(path)


# ---------------------------------------------------------------------------------------------------- 2 universe --------
def read_universe(path):
    """Gene names of the universe file (module docstring, step 2), in file order. An empty file, a duplicate gene or two genes
    equal up to case refuse."""
    with open(path) as fh:
        first = [ln.rstrip("\n").split("\t")[0].strip() for ln in fh if ln.strip() and not ln.startswith("#")]
    if first and first[0].lower() in ("feature", "gene"):
        first = first[1:]
    if not first:
        raise ValueError(f"{path}: no gene")
    seen, errs = {}, []
    for g in first:
        k = g.upper()
        if k in seen:
            errs.append(repr(g) if seen[k] == g else f"{seen[k]!r} / {g!r}")
        seen.setdefault(k, g)
    if errs:
        raise ValueError(f"{path}: duplicate genes (case-insensitive) {errs[:6]}")
    return first


# ---------------------------------------------------------------------------------------------------- 3 overlap ---------
def hyper_tail(h, N, K, n):
    """P(X >= h) for X ~ hypergeometric (N population, K successes, n draws), as (p, -log10 p), exact: a ratio of integer
    binomial sums, so a tail far below 1e-300 keeps a finite -log10 p. h <= 0 -> (1.0, 0.0)."""
    if not (0 <= K <= N and 0 <= n <= N):
        raise ValueError(f"hypergeometric N={N} K={K} n={n}: need 0 <= K, n <= N")
    if h <= 0:
        return 1.0, 0.0
    hi = min(K, n)
    if h > hi:
        return 0.0, math.inf
    num = sum(math.comb(K, i) * math.comb(N - K, n - i) for i in range(h, hi + 1))
    den = math.comb(N, n)
    return num / den, max(math.log10(den) - math.log10(num), 0.0)


def overlap(query, catalog, universe, top=None, stage=None, profile=None, cut=None):
    """The catalog terms hit by a query gene set (module docstring, step 3) -> [hit dicts], best first: term, parent, score,
    p_pos, h (positive hits), K (positive markers on panel), n (query genes on panel), N, genes (positive hits, the query's
    spelling), p_neg, neg_genes, off_panel (positive markers outside the universe), in_window (None without `stage`; False
    when the term's stage window excludes `stage`: reported, never dropped), location (the term's catalog location, "" without
    one). Deterministic. top: explicit, else the profile's catalog.top_terms; neither refuses. cut: when given (a list), the
    number of hits beyond `top` is appended to it (the GATE count; the result is unchanged)."""
    top = _top(top, profile)
    uni = {g.upper(): g for g in universe}
    N = len(uni)
    q = {}
    for g in query:
        if g.upper() in uni:
            q.setdefault(g.upper(), g)
    n = len(q)
    out = []
    for t in catalog["terms"]:
        pos = sorted({g.upper() for g in t["positive"]} & set(uni))
        neg = sorted({g.upper() for g in t["negative"]} & set(uni))
        hit = [q[g] for g in pos if g in q]
        if not pos or not hit:
            continue
        nhit = [q[g] for g in neg if g in q]
        p, lp = hyper_tail(len(hit), N, len(pos), n)
        pn, lpn = hyper_tail(len(nhit), N, len(neg), n)
        win = None
        if stage is not None and t["stage"] is not None:
            lo, hi = t["stage"]
            win = (lo is None or stage >= lo) and (hi is None or stage <= hi)
        out.append(dict(term=t["term"], parent=t["parent"], score=_sig(lp - lpn), p_pos=_sig(p), h=len(hit), K=len(pos), n=n,
                        N=N, genes=hit, p_neg=_sig(pn), neg_genes=nhit,
                        off_panel=len({g.upper() for g in t["positive"]}) - len(pos), in_window=win, location=t["location"]))
    out.sort(key=lambda d: (-d["score"], d["p_pos"], d["term"]))
    if cut is not None:
        cut.append(max(len(out) - int(top), 0))
    return out[:int(top)]


def untestable(catalog, universe):
    """Catalog terms with no positive marker in the universe: they can never be a hit (not measured on this panel)."""
    uni = {g.upper() for g in universe}
    return [t["term"] for t in catalog["terms"] if not {g.upper() for g in t["positive"]} & uni]


def _sig(v, digits=4):
    from cartoagent_lite.annotview import _sig as sig
    if not math.isfinite(v):
        raise ValueError(f"{v} is not finite (a hypergeometric tail of 0: h above min(K, n))")
    return sig(v, digits)


# ---------------------------------------------------------------------------------------------------- 4 evidence --------
def _genes_of(entry):
    """Top and specific genes of a factor / program entry of an annotview build, in that order, no repeats."""
    out = []
    for g, _ in list(entry.get("top", [])) + list(entry.get("specific", [])):
        if g not in out:
            out.append(g)
    return out


def _label(L, kind, i):
    e = L["labels"].get(kind, {}).get(str(i))
    return dict(label=e.get("label"), confidence=e.get("confidence", "")) if isinstance(e, dict) and e.get("label") else None


def home_abroad(verdicts_tsv, programs):
    """{program: {"home": [...], "abroad": [...]}} from home_check's pair_verdicts.tsv: home = the program's own beds (T<f>,
    CF<f>, L<f>), abroad = every other scored bed (nomination is triage). home / abroad are locations, not verdicts: an abroad
    bed counts as a second site only when its presence_v1 is 'program supported'. Rows {bed, verdict, light, enrichment,
    residency} (+ presence, the v1 label, when the table has presence_v1; the light then comes from it), abroad
    sorted by enrichment (descending), then bed. A program id outside `programs` refuses (another fine model). programs: ids,
    or the build's `programs` dict: then a home tier of the build (fine T, coarse CF, large L) whose verdict differs from the
    file's row for that bed refuses too (two home-check runs)."""
    import pandas as pd
    v = pd.read_csv(verdicts_tsv, sep="\t")
    for c in ("factor", "bed", "verdict", "enrichment", "residency"):
        if c not in v.columns:
            raise ValueError(f"{verdicts_tsv}: no {c!r} column (home_check's pair_verdicts.tsv)")
    bad = sorted(set(int(f) for f in v.factor) - {int(p) for p in programs})
    if bad:
        raise ValueError(f"{verdicts_tsv}: programs {bad[:6]} are not in the build's fine model: another fine model")
    out = {int(p): {"home": [], "abroad": []} for p in programs}
    v1 = "presence_v1" in v.columns
    for r in v.itertuples():
        f = int(r.factor)
        m = OWN_BED.match(str(r.bed))
        side = "home" if m and int(m.group(2)) == f else "abroad"
        e = dict(bed=str(r.bed), verdict=str(r.verdict), enrichment=_num(r.enrichment), residency=_num(r.residency))
        if v1:
            e["presence"] = str(r.presence_v1) if _present(r.presence_v1) else None
        e["light"] = row_light(e)
        out[f][side].append(e)
    for d in out.values():
        d["abroad"].sort(key=lambda e: (-(e["enrichment"] if e["enrichment"] is not None else -math.inf), e["bed"]))
    for p, e in (programs.items() if isinstance(programs, dict) else ()):
        pv = {r["bed"]: r["verdict"] for r in out[int(p)]["home"]}
        for tier, v in sorted((e.get("home") or {}).items()):
            if tier not in TIER_BED:
                raise ValueError(f"program {p}: home tier {tier!r} is not one of {sorted(TIER_BED)}")
            bed = f"{TIER_BED[tier]}{p}"
            if bed in pv and pv[bed] != v["verdict"]:
                raise ValueError(f"program {p} {bed}: verdict {v['verdict']!r} in the build, {pv[bed]!r} in {verdicts_tsv}: two "
                                 f"home-check runs")
    return out


def _num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return _sig(f) if math.isfinite(f) else None


def evidence(view_dir, name, catalog, universe, round_no, out, verdicts=None, stage=None, top=None, kinds=None,
             log=print, region_universe=None, profile=None):
    """Write the evidence packets of one annotview build (module docstring, step 4) to `out`. catalog: load_catalog's dict
    or a path; universe: a gene list or a path, the program model's (K_fine) genes, and every model's when region_universe
    is None; region_universe: the region model's (K_low) genes, for factor and region_<layer> packets. Round >= 1 needs
    `verdicts` (pair_verdicts.tsv). Every gene the build lists must be in its own model's universe. kinds: None (every kind of the round) or a subset of KINDS ("region" = every region_<layer>);
    a merge then refuses a proposal for any other kind (no packet). top: explicit, else the profile's catalog.top_terms;
    neither refuses (ProfileRequired) before anything is read. -> the packet document."""
    from cartoagent_lite import annotview as AV
    from cartoagent_lite.anatomy_gate import gate_checks
    top_src = "explicit" if top is not None else None
    top = _top(top, profile)
    if top_src is None:
        from cartoagent_lite import profiles
        top_src = profiles.provenance_class(profiles.load(profile).provenance(MOD, "top_terms")) or "declared"
    if isinstance(round_no, bool) or not isinstance(round_no, int) or round_no < 0:
        raise ValueError(f"round must be an integer >= 0, got {round_no!r}")
    if round_no >= 1 and verdicts is None:
        raise ValueError("round >= 1 adds home and abroad: give home_check's pair_verdicts.tsv (--verdicts)")
    if int(top) < 1:
        raise ValueError(f"top must be >= 1, got {top!r}")
    if kinds is not None:
        kinds = sorted(set(kinds))
        bad = [k for k in kinds if k not in KINDS] or ([k for k in kinds if k in ("region", "domain")] if round_no == 0 else [])
        if bad or not kinds:
            raise ValueError(f"kinds {kinds}: choose from {list(KINDS)} (round 0: factor, program only)")
    cat = load_catalog(catalog) if isinstance(catalog, str) else catalog
    uni_src = universe if isinstance(universe, str) else "list"
    uni = read_universe(universe) if isinstance(universe, str) else list(universe)
    if region_universe is None:                      # one universe for both models
        runi_src, runi = uni_src, uni
    else:
        runi_src = region_universe if isinstance(region_universe, str) else "list"
        runi = read_universe(region_universe) if isinstance(region_universe, str) else list(region_universe)
    doc = AV._read_doc(view_dir, name)
    rlisted = {g for e in doc["factors"].values() for g in _genes_of(e)}             # the region model (K_low)
    rlisted |= {g for R in doc["regions"].values() for e in R.values() for g, _ in e["genes"]}
    plisted = {g for e in doc["programs"].values() for g in _genes_of(e)}            # the program model (K_fine)
    for src, U, listed, what in ((runi_src, runi, rlisted, "region model (factors, region genes)"),
                                 (uni_src, uni, plisted, "program model (programs)")):
        upper = {g.upper() for g in U}
        off = sorted(g for g in listed if g.upper() not in upper)
        if off:
            raise ValueError(f"{src}: {len(off)} gene(s) of the build's {what} are not in the universe {off[:6]}: the "
                             f"universe is not the panel that model was fitted on")
    L = AV._load_labels(os.path.join(view_dir, f"labels_{name}.json"), name, doc["build"]) if round_no >= 1 else None
    ha = home_abroad(verdicts, doc["programs"]) if round_no >= 1 else {}
    where = {"factor": {}, "program": {}}            # factor / program id -> [[layer, region, share, label]] (round >= 1)
    rejected = {}                                    # (kind, id) -> [{term, pass}] the anatomy gate contradicted
    if round_no >= 1:
        for layer, R in doc["regions"].items():
            for r, e in sorted(R.items(), key=lambda t: int(t[0])):
                lab = _label(L, f"region_{layer}", r)
                for kind, col in (("factor", "comp"), ("program", "programs")):
                    for j, s in e[col]:
                        where[kind].setdefault(str(int(j)), []).append([layer, int(r), s, lab])
        for kind, i, p, status, term in gate_checks(L):
            if status == "contradicted":
                rejected.setdefault((kind, i), []).append({"term": term, "pass": p})
    items, cut = {}, {}                              # cut: kind -> [hits beyond `top` per item] (the GATE line only)
    for kind in ("factor", "program"):
        src = doc["factors"] if kind == "factor" else doc["programs"]
        items[kind] = {}
        for i, e in src.items():
            g = _genes_of(e)
            it = dict(top=e["top"], specific=e["specific"],
                      catalog=overlap(g, cat, runi if kind == "factor" else uni, top, stage, cut=cut.setdefault(kind, [])),
                      evidence_genes=g)
            if e.get("technical"):
                it["technical"] = True
            if round_no >= 1:
                it["label"] = _label(L, kind, i)
                it["regions"] = where[kind].get(str(i), [])
                if kind == "program":
                    it["home_tiers"] = {t: dict(v, light=row_light(v)) for t, v in (e.get("home") or {}).items()}
                    it.update(ha[int(i)])
            items[kind][str(i)] = it
    if round_no >= 1:
        for layer, R in doc["regions"].items():
            kind = f"region_{layer}"
            items[kind] = {}
            for r, e in R.items():
                rg = [g for g, _ in e["genes"]]
                comp = [[int(j), s, _label(L, "factor", j)] for j, s in e["comp"]]
                progs = [[int(p), s, _label(L, "program", p)] for p, s in e["programs"]]
                ev = list(rg)                    # a region name may cite its own genes or those of its listed factors / programs
                for j, _, _ in comp:
                    ev += [g for g in _genes_of(doc["factors"][str(j)]) if g not in ev]
                for p, _, _ in progs:
                    ev += [g for g in _genes_of(doc["programs"][str(p)]) if g not in ev]
                items[kind][str(r)] = dict(hex=e["hex"], sections=e["sections"], genes=e["genes"], comp=comp, programs=progs,
                                           fine_domains=e["fine_domains"],
                                           catalog=overlap(rg, cat, runi, top, stage, cut=cut.setdefault("region", [])),
                                           label=_label(L, kind, r), rejected=rejected.get((kind, str(r)), []),
                                           evidence_genes=ev)
        items["domain"] = {}
        for d in doc["fine_domains"]:
            p = str(d["program"])
            items["domain"][str(d["id"])] = dict(kind=d["kind"], unit=d["unit"], program=d["program"], hex=d["hex"],
                                                 sections=d.get("sections"), region=d.get("region"),
                                                 program_label=_label(L, "program", p), label=_label(L, "domain", d["id"]),
                                                 rejected=rejected.get(("domain", str(d["id"])), []),
                                                 evidence_genes=_genes_of(doc["programs"][p]))
    if kinds is not None:
        items = {k: v for k, v in items.items() if k in kinds or (k.startswith("region_") and "region" in kinds)}
    pk = dict(name=name, build=doc["build"], round=round_no,
              catalog=dict(path=cat["path"], sha256=cat["sha256"], terms=len(cat["terms"])),
              universe=dict(source=os.path.abspath(uni_src) if isinstance(universe, str) else uni_src, n=len(uni),
                            sha256=hashlib.sha256("\n".join(uni).encode()).hexdigest()),
              region_universe=None if region_universe is None else dict(
                  source=os.path.abspath(runi_src) if isinstance(region_universe, str) else runi_src, n=len(runi),
                  sha256=hashlib.sha256("\n".join(runi).encode()).hexdigest()),
              settings=dict(top=int(top), stage=stage, kinds=kinds, match="case-insensitive", query="factor / program: top + "
                            "specific genes; region: region-specific genes"),
              rules=["a name cites at least one gene from the item's evidence_genes, or it stays provisional",
                     "a gene outside the item's evidence_genes refuses the merge",
                     "round 0 names factors and programs from genes only; region and domain labels start at round 1",
                     "'unknown' is a valid label"],
              items=items)
    AV._dump(out, pk)
    trunc = ", ".join(f"{k} {sum(1 for c in v if c)} of {len(v)} items ({sum(v)} hits)" for k, v in sorted(cut.items()))
    unt_p, unt_r = untestable(cat, uni), untestable(cat, runi)
    print(f"GATE catalog.top_terms={top} ({top_src}) truncated: {trunc or 'no item'}; untestable terms (no positive marker "
          f"on panel, never a hit, not measured): {len(unt_p)} of {len(cat['terms'])} on the program universe"
          + (f", {len(unt_r)} on the region universe" if region_universe is not None else "")
          + (f" ({', '.join(unt_p[:10])}{' ...' if len(unt_p) > 10 else ''})" if unt_p else ""), file=sys.stderr)
    log(f"CATALOG_EVIDENCE name={name} build={doc['build']} round={round_no} "
        f"items={ {k: len(v) for k, v in items.items()} } terms={len(cat['terms'])} universe={len(uni)} "
        f"region_universe={len(runi) if region_universe is not None else 'same'} -> {out}")
    return pk


# ---------------------------------------------------------------------------------------------------- 5 merge -----------
def proposals_to_labels(packets, proposals, approved=(), reserved=()):
    """Check a proposals document against its packets (module docstring, step 5) -> (annotview labels dict, {kind: [ids
    left provisional]}). Every error refuses together (ValueError). approved: factor ids a person approved; a proposal
    for one refuses. reserved: further confidence values only the caller's tools write. Both are empty for the lite
    loop; the installed cartoagent command passes its own."""
    from cartoagent_lite.anatomy_gate import GATE
    from cartoagent_lite.subfactor import COMBINED, STALE
    errs = []
    if not isinstance(proposals, dict) or not isinstance(proposals.get("proposals"), dict):
        raise ValueError('proposals: {"name", "build", "round", "proposals": {kind: {id: {label, genes, ...}}}}')
    for k in ("name", "build", "round"):
        if proposals.get(k) != packets.get(k):
            errs.append(f"{k} {proposals.get(k)!r}, the packets are {packets.get(k)!r}")
    approved = {str(a) for a in approved}
    labels, prov = {}, {}
    for kind, ent in proposals["proposals"].items():
        if kind not in packets["items"]:
            errs.append(f"kind {kind!r} has no packet in round {packets.get('round')} (packets: {sorted(packets['items'])})")
            continue
        if not isinstance(ent, dict):
            errs.append(f"{kind}: an object of id -> proposal")
            continue
        for i, e in ent.items():
            it = packets["items"][kind].get(str(i))
            if it is None:
                errs.append(f"{kind} {i}: no packet")
                continue
            if not isinstance(e, dict) or set(e) - set(PROPOSAL_FIELDS):
                errs.append(f"{kind} {i}: a proposal is an object with fields {list(PROPOSAL_FIELDS)}")
                continue
            lab = e.get("label")
            if not isinstance(lab, str) or not lab.strip():
                errs.append(f"{kind} {i}: empty or missing label")
                continue
            if kind == "factor" and str(i) in approved:
                errs.append(f"{kind} {i}: approved by the user (record a check with --independent, or ask the user)")
                continue
            genes = e.get("genes", [])
            if not isinstance(genes, list) or not all(isinstance(g, str) and g.strip() for g in genes):
                errs.append(f"{kind} {i}: genes must be a list of gene names")
                continue
            ev = {g.upper(): g for g in it["evidence_genes"]}
            outside = [g for g in genes if g.strip().upper() not in ev]
            if outside:
                errs.append(f"{kind} {i}: cited gene(s) {outside[:6]} are not in its evidence_genes")
                continue
            cited = [ev[g.strip().upper()] for g in genes]
            conf = str(e.get("confidence") or "proposed").strip()
            if conf in (STALE, COMBINED) or conf in reserved or conf.startswith(GATE):
                errs.append(f"{kind} {i}: confidence {conf!r} is reserved for the tools (subfactor, anatomy_gate)")
                continue
            src = _cell_list(e.get("sources"))
            piped = [f for f, v in (("term", e.get("term")), ("note", e.get("note"))) if "|" in str(v or "")]
            piped += ["sources"] if any("|" in s for s in src) else []
            if piped:                                  # evidence parts are split on " | ": a note could declare a term
                errs.append(f"{kind} {i}: '|' in {piped} (it separates the evidence parts)")
                continue
            if not cited:
                conf = PROVISIONAL
                prov.setdefault(kind, []).append(str(i))
            text = [f"genes: {', '.join(cited) if cited else 'none cited (provisional)'}"]
            if e.get("term"):
                text.append(f"term: {e['term']}")
            if src:
                text.append(f"sources: {'; '.join(src)}")
            if e.get("note"):
                text.append(f"note: {e['note']}")
            text.append(f"round {packets.get('round')}")
            labels.setdefault(kind, {})[str(i)] = dict(label=lab.strip(), confidence=conf, evidence=" | ".join(text))
    if errs:
        raise ValueError("proposals: " + "; ".join(errs[:12]) + (f" (+{len(errs) - 12} more)" if len(errs) > 12 else ""))
    return labels, prov


def merge(view_dir, name, packets, proposals, pass_no, independent=False, log=print):
    """Merge an agent's proposals into <view>/labels_<name>.json through annotview.merge_labels. packets / proposals: paths
    or dicts. The packets must be of this build. Nothing is written when anything refuses. -> (coverage, provisional ids)."""
    from cartoagent_lite import annotview as AV
    pk, pr = packets, proposals
    if isinstance(pk, str):
        with open(pk) as fh:
            pk = json.load(fh)
    if isinstance(pr, str):
        with open(pr) as fh:
            pr = json.load(fh)
    if not isinstance(pk, dict) or not isinstance(pk.get("items"), dict):
        raise ValueError(f"{packets}: not a packets file (catalog evidence)")
    doc = AV._read_doc(view_dir, name)
    if pk.get("name") != name or pk.get("build") != doc["build"]:
        raise ValueError(f"packets of {pk.get('name')!r} build {pk.get('build')!r}, this data is {name!r} build {doc['build']!r}: "
                         f"rebuild the packets")
    labels, prov = proposals_to_labels(pk, pr)
    if not labels:
        raise ValueError("proposals: no proposal to merge")
    cov = AV.merge_labels(view_dir, name, dict(name=name, build=doc["build"], labels=labels), pass_no, independent=independent,
                          log=log)
    log(f"provisional (no cited gene): { {k: len(v) for k, v in prov.items()} or 'none'}")
    return cov, prov


# ---------------------------------------------------------------------------------------------------- CLI ---------------
def main(argv=None):
    ap = argparse.ArgumentParser(prog="catalog", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="validate a catalog (and its markers against a universe)")
    c.add_argument("--catalog", required=True)
    c.add_argument("--universe", help="model.tsv or gene list: report each term's positive markers on / off panel")
    e = sub.add_parser("evidence", help="write the evidence packets of an annotview build")
    for f in ("--view", "--name", "--catalog", "--universe", "--out"):
        e.add_argument(f, required=True)
    e.add_argument("--round", dest="round_no", type=int, required=True, help="0 = genes only; >= 1 adds regions, domains, "
                                                                             "labels, home and abroad")
    e.add_argument("--region-universe", help="the region model's (K_low) model.tsv or gene list, for factor and region "
                                             "packets; default: --universe serves every model")
    e.add_argument("--verdicts", help="home_check pair_verdicts.tsv (required from round 1)")
    e.add_argument("--stage", type=float, help="the section's stage, in the catalog's stage scale: flags terms outside it")
    e.add_argument("--top", type=int, default=None, help="catalog terms reported per item (default: the profile's "
                                                          "catalog.top_terms; the flag wins)")
    from cartoagent_lite import profiles
    profiles.add_cli_arg(e)
    e.add_argument("--kinds", nargs="+", choices=KINDS, help="packets for these kinds only (step 5: region domain; step 9: "
                                                             "factor program)")
    m = sub.add_parser("merge", help="merge an agent's proposals into labels_<name>.json")
    for f in ("--view", "--name", "--packets", "--proposals"):
        m.add_argument(f, required=True)
    m.add_argument("--pass", dest="pass_no", type=int, required=True)
    m.add_argument("--independent", action="store_true", help="record as an independent check (the label is unchanged)")
    a = ap.parse_args(argv)
    if a.cmd == "check":
        cat = load_catalog(a.catalog)
        msg = f"CATALOG_OK {len(cat['terms'])} terms, {sum(1 for t in cat['terms'] if t['parent'])} with a parent"
        if a.universe:
            uni = {g.upper() for g in read_universe(a.universe)}
            none = [t["term"] for t in cat["terms"] if not {g.upper() for g in t["positive"]} & uni]
            offp = sum(len({g.upper() for g in t["positive"]} - uni) for t in cat["terms"])
            msg += (f"; universe {len(uni)} genes; positive markers off panel {offp}; untestable terms (no positive marker on "
                    f"panel) {len(none)}{': ' + ', '.join(none[:10]) if none else ''}")
        print(msg)
    elif a.cmd == "evidence":
        evidence(a.view, a.name, a.catalog, a.universe, a.round_no, a.out, a.verdicts, a.stage, a.top, a.kinds,
                 region_universe=a.region_universe, profile=a.profile)
    else:
        merge(a.view, a.name, a.packets, a.proposals, a.pass_no, a.independent)
    return 0


if __name__ == "__main__":
    sys.exit(main())
