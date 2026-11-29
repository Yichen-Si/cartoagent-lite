#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting workstream (user spec
#   2026-08-14: one-by-one factor review prioritized by (non)confidence,
#   global gene evidence per factor, CartoScope link/iframe — strictly a
#   supportive companion to CartoScope). Transform: author. numpy+matplotlib.
"""Static factor-review site into the tailnet-served dir.

  index.html                 workflow-first landing page: how to review, the
                             probe recipe, the model-arms table (incl. why no
                             de-novo f192 report exists), figures, progress
  review/queue.html          priority-ordered review queue (all vetted arms)
  review/<model>-###.html    one card per factor: verdict, evidence, gene
                             tables (lift-only genes flagged — the trap),
                             neighbours as cross-links, spatial map,
                             CartoScope links + on-demand iframe embed
  review/maps/*.png          per-factor spatial loading maps

Priority tiers (review the doubtful first):
  0 verifier-corrected or class disagreement
  1 confidence low   2 confidence medium
  3 high but verdict != RELIABLE-PROGRAM   4 the rest

Page prose and ordering follow docs/review_prose.md: decision object first,
checks ranked by discriminative power (company > container > genes), mass and
class profile demoted to labelled context, agent sentences quoted verbatim.
Reads data/factor_vetting/review_state.tsv (factor = full id, e.g.
t18-f48-004) to show recorded decisions on the queue and each card.
Run: python3 scripts/factor_review_site.py
"""

import argparse
import html
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from cartoagent_lite.domains import load_hex_table  # noqa: E402

FV = "data/factor_vetting"
# Per-dataset registry: everything dataset-specific (arms + vetting states,
# focus classes, figure captions) renders from this file — the generator
# itself is a generic workflow template. Required: without it every card would
# silently lose its CartoScope links (the primary review affordance).
if not os.path.exists(f"{FV}/arms.json"):
    raise SystemExit(f"{os.path.abspath(f'{FV}/arms.json')} not found — run "
                     "from the repo root")
CFG = json.load(open(f"{FV}/arms.json"))
FOCUS_LABEL = CFG.get("focus_label", "focus")
FOCUS_TXT = ", ".join(c.replace("-", " ").lower()
                      for c in CFG.get("focus_classes", [])) or "none configured"
CS = CFG.get("cartoscope", {})  # base URL, dataset uri, optional domain bookmarks
VCOL = {"RELIABLE-PROGRAM": "#2a9d3a", "REAL-BUT-UNSTABLE": "#e8871a",
        "UNCERTAIN": "#777", "NOISE": "#d62728"}
# One-line plain-language meaning per verdict (rubric in docs/factor_vetting.md).
VDESC = {
    "RELIABLE-PROGRAM": "a real, stable expression program — cross-K container, "
                        "gene territory and spatial neighbourhood all cohere",
    "REAL-BUT-UNSTABLE": "real biology (coherent territory + neighbourhood) but "
                         "the factor container is unstable across K",
    "UNCERTAIN": "not demonstrably noise, but not resolvable from this evidence",
    "NOISE": "unstable container AND incoherent neighbourhood — no coherent biology",
}

CSS = """
 body{font:15px/1.5 -apple-system,sans-serif;margin:20px auto;max-width:1080px;padding:0 14px}
 a{color:#0a62c9;text-decoration:none} a:hover{text-decoration:underline}
 .badge{display:inline-block;padding:2px 9px;border-radius:10px;color:#fff;font-size:12px;font-weight:600}
 .chip{display:inline-block;background:#f1f3f5;border-radius:9px;padding:1px 8px;margin:2px;font-size:12px}
 table{border-collapse:collapse;font-size:12.5px}
 td,th{border:1px solid #e2e2e2;padding:3px 8px;text-align:left}
 th{background:#f5f5f5;cursor:pointer;white-space:nowrap;position:sticky;top:0}
 tr:nth-child(even){background:#fafafa}
 .liftonly{color:#c05500;font-weight:600}
 .cols{display:flex;gap:18px;flex-wrap:wrap;align-items:flex-start}
 .cols>div{flex:1;min-width:260px}
 .mapimg{max-width:340px;border:1px solid #ddd}
 .ev{background:#f8f9fa;border-left:3px solid #ccc;padding:8px 12px;font-size:13.5px}
 .issue{border-left-color:#d62728;background:#fdf3f3}
 .ok{border-left-color:#2a9d3a;background:#f2fbf3}
 .ctx{color:#555;background:#fafafa;border-left:3px solid #e2e2e2;padding:8px 12px;font-size:13px}
 .decide button{font:600 13px -apple-system,sans-serif;padding:5px 12px;margin:0 6px 0 0;
  border:1px solid #bbb;border-radius:8px;background:#fff;cursor:pointer}
 .decide button:hover{background:#eef}
 .nav{margin:14px 0;font-size:14px}
 .src{color:#888;font-size:12px}
 h1{font-size:22px} h3{margin:14px 0 6px} h4{margin:10px 0 4px}
"""

DECIDE_JS = """<script>
document.querySelectorAll(".decide button").forEach(b => b.onclick = () =>
 navigator.clipboard.writeText(b.dataset.t).then(() => {
  b.textContent = b.textContent.replace(" \\u2713", "") + " \\u2713"; }));
</script>"""

SORTJS = """<script>
document.querySelectorAll("table.sortable").forEach(tbl =>
 tbl.rows[0] && [...tbl.rows[0].cells].forEach((th, ci) => th.onclick = () => {
  const dir = th._d = -(th._d || -1);
  // tier separator rows have a single spanning cell (no cells[ci]) and any
  // sort reorders across tiers anyway, so they are HIDDEN after a sort — the
  // tier survives as its own sortable column, so no information is lost
  const rows = [...tbl.rows].slice(1);
  const seps = rows.filter(r => r.cells.length <= 1);
  rows.filter(r => r.cells.length > 1).sort((a, b) => {
   const x = a.cells[ci].textContent, y = b.cells[ci].textContent;
   const nx = parseFloat(x), ny = parseFloat(y);
   return dir * (isNaN(nx) || isNaN(ny) ? x.localeCompare(y) : nx - ny);
  }).forEach(r => tbl.appendChild(r));
  seps.forEach(r => r.style.display = "none");
 }));
</script>"""


def tsv(path, strict=True):
    """strict=True (machine-generated tables): a short/long row refuses —
    dict(zip(...)) would silently truncate and a shifted card is worse than a
    loud stop. strict=False (hand-appended overlays: review_state,
    review_bookmarks, probe_results): pad/trim to the header with ONE counted
    warning — a cosmetic defect in an optional overlay must not take out the
    whole site build."""
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        rows, fixed = [], 0
        for ln, line in enumerate(fh, 2):
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) != len(hdr):
                if strict:
                    raise SystemExit(f"{path}:{ln}: {len(p)} fields, header "
                                     f"has {len(hdr)}")
                fixed += 1
                p = (p + [""] * len(hdr))[:len(hdr)]
            rows.append(dict(zip(hdr, p)))
        if fixed:
            print(f"WARNING: {path}: {fixed} row(s) padded/trimmed to the "
                  f"{len(hdr)}-column header", file=sys.stderr)
        return rows


def esc(s):
    return html.escape(str(s))


def parse_genes(s):
    out = []
    for part in s.split(","):
        if ":" in part:
            g, v = part.rsplit(":", 1)
            out.append((g, v))
    return out


def badge(v):
    return (f'<span class="badge" style="background:{VCOL.get(v, "#999")}" '
            f'title="{esc(VDESC.get(v, ""))}">{esc(v)}</span>')


def tier_of(r):
    prov = r.get("provenance", "")
    if (r["upheld"] == "0" or r["class_disagreement"] == "1"
            or prov.endswith("audit-disagree")):
        return 0
    if r["confidence"] == "low" or (prov and not r["best_alias"]):
        return 1
    if r["confidence"] == "medium" or prov == "inherited":
        return 2
    if r["verdict"] != "RELIABLE-PROGRAM":
        return 3
    return 4


TIER_LABEL = {
    0: "verifier-corrected / class disagreement / audit disagreement",
    1: "low confidence / inherited without an alias",
    2: "medium confidence / inherited, not yet audited",
    3: "high confidence or audit-agreed, verdict other than RELIABLE-PROGRAM",
    4: "high confidence or audit-agreed RELIABLE-PROGRAM"}


def carto_panel(model, fid, bm=None):
    """New-window links only (the iframe embed was buggy in review use).
    Bookmarks are this build's ONLY deep link — ?uri= bounces to the dataset
    picker and a URL-loaded session starts with zero layers (verified
    2026-08-15). Link precedence: per-factor review bookmark
    (review_bookmarks.tsv) > per-model base bookmark (arms.json, one UI-save
    per model: SGE background + factor grid) > walk-through via the picker's
    Load-by-URL dialog. Domain-overlay bookmarks deliberately do NOT appear
    here: inferred domains are context for the hierarchy surface, not for
    factor review."""
    if not CS.get("app"):
        return ""
    app = CS["app"]
    base_bm = CS.get("base_bookmarks", {}).get(model)
    if bm:
        body = (
            f'<p><a target="_blank" href="{app}/dataset?bookmark={bm}">Open '
            f"this factor's saved review view (new window)</a> — SGE "
            f'background with {esc(model)} factor <b>{fid}</b> visible.</p>')
    elif base_bm:
        body = (
            f'<p><a target="_blank" href="{app}/dataset?bookmark={base_bm}">'
            f'Open the {esc(model)} base review view (new window)</a> — SGE '
            f'background with the factor grid in hexagon mode. In the Factor '
            f'drawer, <b>double-click factor {fid}</b> to show it alone '
            f'(Reset restores all factors).</p>')
    else:
        body = f"""
<p class="src">No saved view exists yet for this model, and this CartoScope
build offers no URL that opens a dataset with layers pre-loaded (bookmarks are
the only deep link; a URL-loaded session starts empty). Until the base
bookmark is saved:</p>
<ol>
 <li><a target="_blank" href="{app}/datasets">Open CartoScope's dataset page
  (new window)</a>, press its <b>URL</b> button, paste the dataset URL
  <span class="decide"><button data-t="{esc(CS.get("s3_dataset_url", ""))}">copy
  dataset URL</button></span> and press <b>Load</b>.</li>
 <li>Use the session's <b>Load</b> (add layers) button to add the SGE
  background and the <b>{esc(model)}</b> factor grid.</li>
 <li>Make factor <b>{fid}</b> visible.</li>
</ol>"""
    return f"""
<h3>CartoScope</h3>
{body}
<p class="src">Anything you draw there is yours — this page only reads. To
probe a region for this factor: draw ROI(s), save a bookmark named
<code>CARTOAGENT_LITE_REVIEW_PROBE_{esc(model)}-{fid:03d}_yournote</code>, then tell
the Claude session "probe saved".</p>"""


def render_maps(model, fids, outdir):
    os.makedirs(outdir, exist_ok=True)
    hex_path = f"local/domain_partition/hex_{model}.tsv"
    xy, P, factor_ids, _ = load_hex_table(hex_path)
    hex_mtime = os.path.getmtime(hex_path)
    sub = np.random.default_rng(0).random(len(xy)) < 0.35
    col = {int(factor_ids[k]): k for k in range(P.shape[1])}
    cached = 0
    for fid in fids:
        out = f"{outdir}/{model}-{fid:03d}.png"
        # cache is valid only while the hex table is older than the PNG — a
        # re-exported table must not keep pairing old maps with new verdicts
        if os.path.exists(out) and os.path.getmtime(out) >= hex_mtime:
            cached += 1
            continue
        w = P[sub, col[fid]]
        fig, ax = plt.subplots(figsize=(3.6, 6.4))
        ax.scatter(xy[sub, 0], xy[sub, 1], s=0.25, c=w, cmap="inferno",
                   vmax=max(np.percentile(w, 99.5), 1e-3), lw=0, rasterized=True)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.axis("off")
        fig.tight_layout(pad=0.1)
        fig.savefig(out, dpi=110)
        plt.close(fig)
    print(f"maps: {model} ({len(fids) - cached} rendered, {cached} cached)")


def probe_section(probes):
    if not probes:
        return ""
    blocks = []
    for p in probes:
        comp = " ".join(
            f'<span class="chip">F{c.split(":")[0][1:]} · P {c.split(":")[1]} · '
            f'top {float(c.split(":")[2]) * 100:.0f}%</span>'
            for c in p["composition"].split("|") if c)
        genes = " ".join(f'<span class="chip">{esc(g)}</span>'
                         for g in p["target_genes_top20"].split(",")[:15] if g)
        rank = p["target_rank_in_roi"]
        blocks.append(
            f'<div class="ev"><b>{esc(p["roi"])}</b> ({p["n_hex"]} hex'
            f'{", " + esc(p["note"]) if p["note"] else ""}) — target rank '
            f'{"#" + rank if rank != "0" else "ABSENT from top-8"} in local '
            f'composition<br>local composition: {comp}<br>'
            f'target-attributed genes here: {genes}</div>')
    return ("<h3>Local probes (human-directed; never mutate the agentic "
            "verdict)</h3>" + "".join(blocks))


def card(r, ev, xm, pos, total, prev_href, next_href, outdir, probes=None,
         decision=None, bm=None):
    """One review card, ordered for the decision (docs/review_prose.md):
    decision object → quoted agent rationale → the three checks ranked by
    discriminative power (company, container, genes) → context → tools."""
    model, fid = r["model"], int(r["factor"])
    fullid = f"{model}-{fid:03d}"
    terr = parse_genes(ev["model_territory_top20"])
    lift = parse_genes(ev["lift_top20"])
    terr_genes = {g for g, _ in terr}
    n_liftonly = sum(1 for g, _ in lift if g not in terr_genes)
    lift_rows = "".join(
        f'<tr><td class="{"" if g in terr_genes else "liftonly"}">{esc(g)}</td>'
        f'<td>{esc(v.rstrip("x"))}x</td></tr>' for g, v in lift)
    terr_rows = "".join(f"<tr><td>{esc(g)}</td><td>{esc(v)}</td></tr>" for g, v in terr)
    nb = " ".join(
        f'<a class="chip" href="{model}-{int(p.split(":")[0][1:]):03d}.html">'
        f'{esc(p.split(":")[0])} · {esc(p.split(":")[1])}x</a>'
        for p in ev["neighbours"].split(",") if ":" in p)
    fnb = " ".join(f'<span class="chip">{esc(p)}</span>'
                   for p in ev["focus_neighbours"].split(",") if p)
    cls = " ".join(f'<span class="chip">{esc(p)}</span>'
                   for p in ev["class_shares"].split(",") if p)
    second = esc(r["second_best_alias"]) or "—"
    cur = esc(r["current_alias"]) or "<i>(unaliased model)</i>"

    xk = float(ev["xk_min"]) if ev["xk_min"] else float("nan")
    # NaN must not fall through to "marginal": an unmeasured stability is not a
    # measured middling one
    band = ("not measured" if xk != xk
            else "stable" if xk >= 0.60 else "unstable" if xk < 0.30
            else "marginal")
    prov = r.get("provenance", "")
    done = ""
    if decision:
        fin = esc(decision.get("final_alias", ""))
        note = esc(decision.get("note", ""))
        done = (f'<div class="ev ok"><b>Your recorded decision '
                f'({esc(decision.get("date", ""))}):</b> {esc(decision["decision"])}'
                f'{" &rarr; " + fin if fin else ""}{" — " + note if note else ""}</div>')
    issue_label = "Audit note" if prov else "Verifier issue (quoted)"
    issue = (f'<div class="ev issue"><b>{issue_label}:</b> '
             f'{esc(r["issue"])}</div>' if r["issue"] else "")
    if prov:
        status_title = ("inherited from the prior manual vetting effort; the "
                        "audit re-ran this repo's workflow on a 48-factor "
                        "stratified sample of it")
        status_txt = "inherited annotation · " + (
            "audit agreed" if prov.endswith("audit-agree")
            else "audit DISAGREED" if prov.endswith("audit-disagree")
            else "not yet audited")
        ev_label = "Ingestion record"
    else:
        status_title = ("an adversarial verifier re-read the raw evidence; "
                        "its corrections are final")
        status_txt = (f'confidence {esc(r["confidence"])} · '
                      + ("verifier-corrected" if r["upheld"] == "0"
                         else "verifier agreed"))
        # the evidence sentence is the ANNOTATOR's rationale; on corrected rows
        # it may argue for the superseded reading — label it by its real source
        ev_label = ("Annotator rationale (quoted) — the verifier CORRECTED "
                    "this row; the final alias/verdict follows the issue box, "
                    "not this sentence" if r["upheld"] == "0"
                    else "Annotator evidence sentence (quoted; verifier agreed)")
    alias_h1 = esc(r["best_alias"]) or "<i>(no alias inherited — needs a name)</i>"
    # The focus is the dataset's configured area of interest (arms.json), not
    # part of the generic check: show its restricted neighbour test only when
    # the factor actually has a hotspot there, and define it once (queue
    # legend) rather than re-enumerating classes on every card.
    focus_block = ""
    focus_enriched = (ev["focus_enrich"] and float(ev["focus_enrich"]) >= 1)
    if CFG.get("focus_classes") and fnb and focus_enriched:
        focus_block = (
            f'<p class="src" title="{esc(FOCUS_LABEL)} classes: {esc(FOCUS_TXT)}">'
            f'The same test restricted to the {esc(FOCUS_LABEL)} — this '
            f'dataset\'s configured area of interest (defined on the queue '
            f'legend; shown because this factor is enriched there, '
            f'{esc(ev["focus_enrich"])}×):</p>'
            f'<p>{fnb}</p>')
    ctx_focus = (f' · <span title="{esc(FOCUS_LABEL)} classes: {esc(FOCUS_TXT)}">'
                 f'{esc(FOCUS_LABEL)} enrichment {ev["focus_enrich"]}×</span>'
                 if CFG.get("focus_classes") else "")
    xrow = ""
    if xm == "MISSING":
        xrow = ('cross-K orientation table not built — run '
                '<code>factor_vet_driver.py prompts --arm f96</code> to '
                'restore the naming prior this alias was derived from<br>')
    elif xm is not None:
        xrow = (f'closest match at the other model sizes (cosine similarity of '
                f'the gene programs): f48 {esc(xm["f48_match"])} '
                f'{badge(xm["f48_verdict"])} {esc(xm["f48_alias"])} (cos {esc(xm["xk_f48"])}) · '
                f'f192 {esc(xm["f192_match"])} {badge(xm["f192_verdict"])} '
                f'{esc(xm["f192_alias"])} (cos {esc(xm["xk_f192"])})<br>')
    doc = f"""<!doctype html><meta charset="utf-8"><title>{fullid}</title>
<style>{CSS}</style>
<p class="nav"><a href="queue.html">&larr; queue</a> · review {pos}/{total}
 {f'· <a href="{prev_href}">&larr; prev</a>' if prev_href else ''}
 {f'· <a href="{next_href}">next &rarr;</a>' if next_href else ''}</p>
<h1>{fullid} — proposed: {alias_h1} {badge(r["verdict"])}
 <span class="src" title="{esc(status_title)}">{status_txt}</span></h1>
<p class="src">second-best: {second} · previous alias: {cur}</p>
{done}
{issue}
<div class="ev"><b>{ev_label}:</b> {esc(r["evidence"])}</div>
<p class="src">The three checks below audit that sentence, in order of
discriminative power. Neighbourhood company separates real from noise;
container stability separates program from artifact; the gene tables test
whether the alias fits. Mass and class profile are context only — the
workflow measured both and neither separates real from noise.</p>
<div class="cols">
 <div><h3>Check 1 — company: which factors live next door?</h3>
  <p class="src">Factors enriched next to this one's strongest spots (×fold vs
  chance). Coherent biological company supports a real program; company made
  only of noise or attractor factors does not.</p>
  <p>{nb}</p>
  {focus_block}
  <h3>Check 2 — container: does the program survive other model sizes?</h3>
  <p>cross-K stability (<code>xk_min</code>) = <b>{ev["xk_min"]}</b> —
   <b>{band}</b> <span class="src">(≥0.60 stable, &lt;0.30 unstable)</span><br>
   <span class="src">{ev["eff_genes"]} effective genes — a value near the full
   5010-gene panel means an empty, near-uniform slot faking stability</span></p>
  {f'<p class="src">{xrow}</p>' if xrow else ''}
 </div>
 <div><h3>Spatial loading</h3>
  <p class="src">Where this factor is active across the section (bright = high).</p>
  <img class="mapimg" src="maps/{fullid}.png"></div>
</div>
<h3>Check 3 — genes: do they back the alias "{esc(r["best_alias"])}"?</h3>
<div class="cols">
 <div><h4>Territory genes</h4>
  <p class="src">Genes the model places where this factor loads (count per 10k
  transcripts). Model view only — no in-situ measured check exists here.</p>
  <table>{terr_rows}</table></div>
 <div><h4>Lift genes ({n_liftonly} of {len(lift)} lift-only)</h4>
  {"" if ev.get("bundle_rev") else
   '<div class="ev issue"><b>Stale lift column:</b> this evidence bundle '
   'predates the 2026-08-16 lift-background fix — the gene set below is NOT '
   'enrichment vs the whole-dataset average (verified ~83% of set memberships '
   'differ). Rebuild the bundle (factor_evidence.py) before weighing lift; '
   'the territory table is unaffected.</div>'}
  <p class="src">Enrichment vs the whole-dataset average. <span class="liftonly">
  Orange = lift-only</span>: enriched but missing from the territory list —
  the classic false-alias trap. Top gene carries {ev["conc_top1"]} of the
  factor's signal.</p>
  <table>{lift_rows}</table></div>
</div>
<h3>Context — not verdict evidence</h3>
<div class="ctx">carries {100 * float(ev["mass_frac"]):.3f}% of the dataset's
total signal{ctx_focus}<br>
signal split across the partition classes: {cls}</div>
{probe_section(probes or [])}
{carto_panel(model, fid, bm)}
<h3>Record your decision</h3>
<p class="src">Click to copy, paste into the Claude session (add any note after
the colon); Claude appends it to <code>data/factor_vetting/review_state.tsv</code>
and the card shows it on the next rebuild.</p>
<p class="decide">
 <button data-t="{fullid} accept">accept</button>
 <button data-t="{fullid} rename: ">rename&hellip;</button>
 <button data-t="{fullid} flag: ">flag&hellip;</button>
</p>
{DECIDE_JS}
"""
    open(f"{outdir}/{fullid}.html", "w").write(doc)


def write_index(root, rows, state, total):
    """Workflow-first landing page (<root>/index.html), generated with the site
    so the served surface never drifts from the data. The arms table answers
    "where is f192": the original t18-f192 run vetted all 192 factors; this
    repo used that run as the held-out validation target, so no de-novo
    REPORT_f192 exists here by design."""
    import glob
    import shutil
    from collections import Counter
    # every table/report the page links gets synced next to it (idempotent;
    # factor_vet_figs.py does the same sync for the figure viewer)
    for pat in ("REPORT_*.md", "verdicts_*.tsv", "agreement_*.tsv",
                "proposed_alias_*.tsv"):
        for src in glob.glob(f"{FV}/{pat}"):
            shutil.copy(src, root)
    for a in CFG.get("arms", []):
        for extra in a.get("extra_links", {}).values():
            src = f"data/factor_vetting_reference/{extra}"
            if os.path.exists(src):
                shutil.copy(src, root)

    def have(p):
        return os.path.exists(f"{root}/{p}")

    def view(fname, label):
        return (f'<a href="view.html?f={fname}">{esc(label)}</a>'
                if have("view.html") and have(fname) else esc(label))

    arm_counts = {}
    for r in rows:
        arm_counts.setdefault(r["arm"], Counter())[r["verdict"]] += 1

    def split(arm):
        c = arm_counts.get(arm, Counter())
        order = ["RELIABLE-PROGRAM", "REAL-BUT-UNSTABLE", "UNCERTAIN", "NOISE"]
        return " · ".join(f"{c[v]} {v}" for v in order if c[v])

    def audit_of(a):
        """Agreement 'k/n' for an inherited arm, computed from its audit file."""
        name = a.get("audit_agreement", "")
        if not name or not os.path.exists(f"{FV}/{name}"):
            return ""
        ag = tsv(f"{FV}/{name}")
        return f"{sum(1 for x in ag if x['agree'] == '1')}/{len(ag)}"

    agree_any = next((audit_of(a) for a in CFG.get("arms", [])
                      if audit_of(a)), "")

    def arm_row(a):
        arm, model, st = a["arm"], a["model"], a.get("state", "")
        note = esc(a.get("note", ""))
        if st == "de-novo":
            what = ("vetted de novo by this repo's annotate &rarr; "
                    "adversarial-verify workflow — " + note)
            verd = esc(split(arm))
        elif st == "inherited":
            aud = audit_of(a)
            what = ("inherited from a prior vetting effort — " + note +
                    " — and ingested unchanged (factor_ingest_prior.py). This "
                    "workflow audited a stratified sample" +
                    (f" ({aud} agreement)" if aud else "") + "; audit "
                    "disagreements open the queue, unsampled factors ride as "
                    "“inherited, not yet audited”. No de-novo report "
                    "exists — the inherited effort is the annotation source.")
            verd = esc(split(arm)) + " (inherited)"
        else:
            what = note or "not yet vetted — run the workflow to annotate it"
            verd = esc(split(arm)) or "—"
        links = []
        if a.get("report"):
            links.append(view(a["report"], a["report"].rsplit(".", 1)[0]))
        links.append(view(f"verdicts_{arm}.tsv", "verdicts"))
        if a.get("audit_agreement"):
            links.append(view(a["audit_agreement"], "audit"))
        for label, fname in a.get("extra_links", {}).items():
            links.append(view(fname, label))
        return (f"<tr><td>{esc(model)}</td><td>{what}</td>"
                f"<td>{verd}</td><td>{' · '.join(links)}</td></tr>")

    arm_rows = "".join(arm_row(a) for a in CFG.get("arms", []))

    # Figures: per-dataset entries from arms.json plus a generic atlas entry
    # per arm. Captions follow docs/review_prose.md rule 12 — two rows:
    # what the figure is, then "The point".
    figs = list(CFG.get("figures", []))
    for a in CFG.get("arms", []):
        figs.append({
            "file": f'figs/fig_atlas_{a["model"]}.png',
            "title": f'{a["model"]} vetting atlas',
            "what": "Every factor's spatial loading in one grid; border colour "
                    "= final verdict (green RELIABLE-PROGRAM, orange "
                    "REAL-BUT-UNSTABLE, grey UNCERTAIN, red NOISE — panel "
                    "titles abbreviate these to RP / RBU), panel title = alias.",
            "point": "One glance shows where each verdict class lives in the "
                     "section and whether a factor's territory matches its "
                     "name."})
    fig_html = "".join(
        f'<p><b>{esc(f["title"])}</b> — '
        f'{esc(f["what"]).replace("{agree}", esc(agree_any) or "n/a")}<br>'
        f'<b>The point</b> — {esc(f["point"])}</p><img src="{f["file"]}">'
        for f in figs if have(f["file"]))

    ex_model = (CFG.get("arms") or [{}])[-1].get("model", "<model>")
    dataset = CFG.get("dataset", "review workspace")
    doc = f"""<!doctype html><meta charset="utf-8"><title>factor verification</title>
<style>{CSS}</style>
<h1>Factor verification — {esc(dataset)}</h1>
<p><b><a href="review/queue.html">&rarr; Open the review queue</a></b> —
 {len(state)} of {total} decisions recorded.</p>

<h3>How this works</h3>
<ol>
 <li>The queue lists all {total} factors, least-settled first. Each row links
  one card.</li>
 <li>Each card opens with the proposed alias and verdict, quotes the verifier
  (or states the ingestion provenance for an inherited arm), then walks three
  checks in order of discriminative power: company (neighbouring factors),
  container (cross-K stability), genes (do they back the alias). Mass and
  class profile sit last, labelled as context — the workflow measured both
  and neither separates real programs from noise.</li>
 <li>Decide with the card's buttons — accept, rename, flag. A click copies a
  ready line; paste it into the Claude session, which appends it to
  <code>data/factor_vetting/review_state.tsv</code> and rebuilds this site so
  queue and cards show the recorded decision.</li>
 <li>After the review rounds: aliases move proposed &rarr; accepted, and only
  the human reviewer uploads them; a single-factor re-adjudication agent runs
  only on an explicit ask, with probe evidence attached.</li>
</ol>

<h3>To interrogate a factor in CartoScope (probe loop)</h3>
<ol>
 <li>Open a CartoScope session from the factor's card and draw ROI(s) over the
  region in question.</li>
 <li>Save a bookmark named
  <code>CARTOAGENT_LITE_REVIEW_PROBE_&lt;model&gt;-&lt;fid&gt;_note</code>
  (example: <code>CARTOAGENT_LITE_REVIEW_PROBE_{esc(ex_model)}-046_vesselwall</code>).</li>
 <li>Tell the Claude session "probe saved". The probe computes the ROI's full
  factor composition and the target factor's conditional gene decomposition,
  and the card gains a "Local probes" section on the next rebuild. Probes
  inform your review; they never change an agentic verdict.</li>
</ol>

<h3>The model arms — where each annotation started</h3>
<p class="src">Every arm flows through the same cards, checks and decision
loop; what differs is the vetting state its annotations started from. No
vetted work &rarr; an agentic de-novo run. An inherited (manual) vetting
&rarr; ingested unchanged, audited on a stratified sample, reviewed like
everything else. The state is stated per arm, never implied.</p>
<table>
<tr><th>arm</th><th>vetting state</th><th>verdicts</th><th>read</th></tr>
{arm_rows}
</table>

<h3>Figures</h3>
{fig_html or '<p class="src">run scripts/factor_vet_figs.py to generate</p>'}

<h3>Related surfaces</h3>
<ul>
 {'<li><a href="tree.html">Domain hierarchy overview</a> — the tiered domain-partition tree this dataset ships; context for where a factor territory sits.</li>' if have('tree.html') else ''}
 {"".join(f'<li><a target="_blank" href="{CS["app"]}/dataset?bookmark={bmid}">CartoScope with the domain overlay — {esc(lbl)}</a> (context for hierarchy work; factor cards deliberately link factor-review views instead).</li>' for lbl, bmid in CS.get("domain_bookmarks", {}).items()) if CS.get("app") else ''}
 <li>Raw run artifacts (verdict tables, proposed aliases, reports) open in the
  table viewer via the links above.</li>
</ul>
"""
    open(f"{root}/index.html", "w").write(doc)
    print(f"WROTE {root}/index.html")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default="local/a2/review")
    ap.add_argument("--arms", default="",
                    help="comma list; default = every arm in arms.json")
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)

    cfg_arms = {a["arm"]: a for a in CFG.get("arms", [])}
    arm_list = (args.arms.split(",") if args.arms else list(cfg_arms))
    rows = []
    for arm in arm_list:
        if arm not in cfg_arms:
            raise SystemExit(f"arm {arm!r} not in {FV}/arms.json — register it there")
        model = cfg_arms[arm]["model"]
        ev = {int(e["factor"]): e for e in tsv(f"{FV}/evidence_{model}.tsv")}
        for r in tsv(f"{FV}/verdicts_{arm}.tsv"):
            r["model"], r["arm"] = model, arm
            r["_ev"] = ev[int(r["factor"])]
            rows.append(r)
    xmatch = {}
    if os.path.exists("local/factor_vetting/xmatch_f96.tsv"):
        xmatch = {int(x["factor"]): x
                  for x in tsv("local/factor_vetting/xmatch_f96.tsv")}
    elif "f96" in arm_list:
        # the naming prior those aliases were derived from must not vanish
        # silently — the cards say so instead
        print("WARNING: local/factor_vetting/xmatch_f96.tsv missing — f96 "
              "cards will carry an explicit 'not built' note "
              "(factor_vet_driver.py prompts --arm f96 builds it)", file=sys.stderr)
        xmatch = "MISSING"
    probes = {}
    ppath = "local/factor_vetting/probes/probe_results.tsv"
    if os.path.exists(ppath):
        for p in tsv(ppath, strict=False):
            probes.setdefault(p["target"], []).append(p)
    state = {}
    spath = f"{FV}/review_state.tsv"
    if os.path.exists(spath):
        state = {s["factor"]: s for s in tsv(spath, strict=False)
                 if s.get("factor")}
    # optional map of UI-saved per-factor review bookmarks
    # (SGE background + solo factor): full id -> bookmark uuid.
    # Header must be exactly `factor<TAB>bookmark`; a wrong header would parse
    # to zero usable rows, and the fallback to base bookmarks must not be
    # silent after someone hand-saved 336 bookmarks.
    bms = {}
    bpath = "local/factor_vetting/review_bookmarks.tsv"
    if os.path.exists(bpath):
        bms = {b["factor"]: b["bookmark"] for b in tsv(bpath, strict=False)
               if b.get("factor") and b.get("bookmark")}
        if not bms:
            print(f"WARNING: {bpath} exists but parsed to zero usable rows — "
                  "its header must be exactly 'factor<TAB>bookmark'; falling "
                  "back to base bookmarks", file=sys.stderr)

    rows.sort(key=lambda r: (tier_of(r), -float(r["_ev"]["mass_frac"])))
    for model in {r["model"] for r in rows}:
        render_maps(model, [int(r["factor"]) for r in rows if r["model"] == model],
                    f"{args.outdir}/maps")

    total = len(rows)
    for i, r in enumerate(rows):
        prev_href = (f'{rows[i - 1]["model"]}-{int(rows[i - 1]["factor"]):03d}.html'
                     if i else "")
        next_href = (f'{rows[i + 1]["model"]}-{int(rows[i + 1]["factor"]):03d}.html'
                     if i + 1 < total else "")
        fullid = f'{r["model"]}-{int(r["factor"]):03d}'
        card(r, r["_ev"],
             ("MISSING" if xmatch == "MISSING" else xmatch.get(int(r["factor"])))
             if r["arm"] == "f96" else None,
             i + 1, total, prev_href, next_href, args.outdir,
             probes.get(fullid), state.get(fullid), bms.get(fullid))

    qrows, tier_seen = [], set()
    for i, r in enumerate(rows):
        t = tier_of(r)
        if t not in tier_seen:
            tier_seen.add(t)
            qrows.append(f'<tr><td colspan="10" style="background:#eef;border:0">'
                         f'<b>tier {t}</b> — {esc(TIER_LABEL[t])}</td></tr>')
        fullid = f'{r["model"]}-{int(r["factor"]):03d}'
        s = state.get(fullid)
        dec = (f'✓ {esc(s["decision"])}'
               f'{" → " + esc(s["final_alias"]) if s.get("final_alias") else ""}'
               if s else "—")
        qrows.append(
            f'<tr><td>{i + 1}</td>'
            f'<td title="{esc(TIER_LABEL[t])}">{t}</td>'
            f'<td><a href="{fullid}.html">{fullid}</a></td>'
            f'<td>{badge(r["verdict"])}</td><td>{esc(r["confidence"])}</td>'
            f'<td>{esc(r["best_alias"][:44])}</td><td>{esc(r["second_best_alias"][:30])}</td>'
            f'<td>{dec}</td>'
            f'<td>{100 * float(r["_ev"]["mass_frac"]):.3f}%</td>'
            f'<td>{r["_ev"]["xk_min"]}</td></tr>')
    focus_legend = (
        f'<br><b>{esc(FOCUS_LABEL)}</b> — this dataset\'s configured area of '
        f'interest ({esc(FOCUS_TXT)}); a card adds a neighbour test restricted '
        f'to it only when the factor is enriched there (&ge;1×). Every card '
        f'still shows the enrichment value in its context line.'
        if CFG.get("focus_classes") else "")
    doc = f"""<!doctype html><meta charset="utf-8"><title>factor review queue</title>
<style>{CSS}</style>
<p class="nav"><a href="../index.html">&larr; index</a></p>
<h1>Factor review queue — {total} factors, doubtful first</h1>
<p><b>{len(state)} of {total} decisions recorded</b> in
 <code>data/factor_vetting/review_state.tsv</code>.</p>
<p class="src">Ordered so the least-settled verdicts come first: verifier
corrections and class disagreements, then low / medium confidence, then
everything the agents were sure about. Click headers to sort within the table;
each card walks the three checks and ends with copy-paste decision buttons.</p>
<div class="ev"><b>Priority tiers</b> (the tier column survives any sort; the
separator headings are hidden once you sort):<br>
{"<br>".join(f"tier {t} — {esc(l)}" for t, l in sorted(TIER_LABEL.items()))}<br>
<b>Verdict cheat-sheet</b> (hover any badge for the same text):<br>
{"<br>".join(f"{badge(v)} {esc(d)}" for v, d in VDESC.items())}<br>
<b>stability (xk_min)</b> — how well the factor's gene program survives refitting
at the other model sizes (0–1): ≥0.60 = stable container, &lt;0.30 = unstable.<br>
<b>mass</b> — the share of the dataset's total signal this factor carries.
Mass and class profile are context, not verdict evidence — the workflow
measured both and neither separates real programs from noise.<br>
<b>confidence "inherited"</b> — the verdict comes from a prior vetting effort
ingested as-is (an inherited arm); its card states whether this workflow's
audit sample agreed, disagreed, or never sampled it.{focus_legend}</div>
<table class="sortable">
<tr><th>#</th>
<th title="review-priority tier (0 = least settled; see the cheat-sheet)">tier</th>
<th>factor</th><th>verdict</th>
<th title="annotator confidence, verifier-final">confidence</th>
<th>best alias</th><th>second-best</th>
<th title="from data/factor_vetting/review_state.tsv">your decision</th>
<th title="share of the dataset's total signal — context, not verdict evidence">mass</th>
<th title="cross-K container stability, 0–1; ≥0.60 stable, <0.30 unstable">stability (xk_min)</th></tr>
{"".join(qrows)}</table>
{SORTJS}
"""
    open(f"{args.outdir}/queue.html", "w").write(doc)
    n0 = sum(1 for r in rows if tier_of(r) == 0)
    print(f"WROTE {args.outdir}/queue.html ({total} cards; tier0={n0}, "
          f"tier1={sum(1 for r in rows if tier_of(r) == 1)}, "
          f"tier2={sum(1 for r in rows if tier_of(r) == 2)}, "
          f"tier3={sum(1 for r in rows if tier_of(r) == 3)})")
    write_index(os.path.dirname(args.outdir.rstrip("/")) or ".", rows, state, total)


if __name__ == "__main__":
    main()
