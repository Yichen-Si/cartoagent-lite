#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-17 from earlier prototype code by the same author (not distributed): an
#   annotation-page export, a static annotation page and a label-merge script. The per-hexagon layers, the fine-domain rule (kept thin units + rescued
#   large domains of kept large programs) and the region evidence are adapted from it; every dataset value, path, client and
#   gene list stripped. See PROVENANCE.tsv.
"""annotview — one static annotation page over finished tree-arm runs: tissue regions, fine domains inside them, and the
evidence a person needs to name each one. It decides nothing: every label is typed by a person (or merged from a label file)
and stays provisional evidence.

  1 rows        the hex file's rows (punkst_io.read_hex_index) are the frame of every array; sections from
                <run>/sections/sections.npz (tree_regions._sections: its x, y must be the hex rows); in-tissue by peel.in_tissue
  2 layers      region layers on the hex rows, joined by coordinate (punkst_io.kdtree_join within pitch / 4; every rows-file row
                must land on a hex row, and >= the profile's annotview.join_min of the hex rows must be covered, else
                ValueError):
                  tree  the tree arm's region rows (bed = class id, -1 none)
                  peel  (optional) a peel draw's rows; RESIDUE and unstable beds are not regions (stepview._stable_beds)
                  <name> (optional, any number, `--layer NAME=ROWS[,BEDS]`) another region rows file of the same hex build
                        (another λ cut, another method): the same join and, with a beds file, the same stable-bed rule.
                        Layer order is kept: tree, the --layer layers as given, then peel (the alluvial's column order);
                        a digits-only NAME refuses (JavaScript would list it ahead of tree)
                off-tissue rows are -1; fewer than annotview.layer_min of the in-tissue hexagons in a region refuses.
                Rounds: a layer whose beds file has a `round` column (cartoagent_lite.peel writes one) also gets `rounds[layer]` =
                {rounds, beds: [{bed, round, hex (on this layer's map), stable, residue, merged_into, genes}]} for the page's
                peel-rounds view
  3 composition the domain-seed consensus (tree_regions.load_seeds + consensus + seed_agreement) with the technical factors
                the tree arm excluded dropped and the rows renormalised (tree_regions.drop_factors). The excluded set is read
                from `excluded_factors` of the tree_report.json beside the tree rows file, never recomputed: the page shows
                the composition the regions were cut on, whatever --tech-regex / --keep-technical the arm ran with. A
                missing report, or one of another K, refuses
  4 fine        the fine model's top program per hexagon (results joined within tree_regions.RESULTS_JOIN x pitch). Fine
                domains, one id per hexagon:
                  small    a thin-tier unit (thin/thin_units.tsv + thin_assignments.tsv.gz; not satellite / background) of a
                           program the home check kept in the fine tier
                  rescued  a large domain flagged rescued in home/large_domains.tsv.gz of a program kept in the large tier
                           (hexagons already in a small domain stay with it; a rescued domain left with no hexagon is
                           logged by name)
                Non-rescued large domains are pieces of a region: they are not read, and never become a fine domain.
  5 evidence    per region (each layer): hexagons, sections, top consensus factors, region-specific genes (sqrt share in the
                region minus sqrt share in all in-tissue hexagons; only genes detected in the region and enriched), fine-program
                mix (share of its hexagons whose top program it is) and the fine domains inside. Per domain-seed factor and
                per fine program: top genes by model share and specific genes by log2 fold change P(g|k) / P(g|not k) (the
                home check's specificity ranking, mass-weighted: both are ranked on the RAW beta of their model, seed 1's
                model.tsv for the factors and the fine model for the programs), only genes with a share >=
                annotview.spec_share_min; programs carry their home verdicts per tier.

Profile: every dataset value (annotview.join_min / layer_min / spec_share_min and the tree arm's tree_regions.missing_max /
align_min / align_refuse) comes from the declared profile (--profile NAME|PATH; docs/profiles.md), read before any input is
opened. No profile: the build refuses, naming the missing key. GATE lines (value, provenance class, what it removed) go to
stderr; the written files are unchanged.
  6 page        every input is read and every refusal checked before anything is written; then <out>/<name>.json (non-finite
                numbers refuse, never written as null), <out>/labels_<name>.json, <out>/annotate.html (a fixed template: no
                dataset value, no library, fetches only its own JSON files) and <out>/manifest.json (one entry per name).
  7 ordering    (optional) a precomputed alluvial ordering, alluorder_<name>.json = {"layers": [layer, ...], "order": {layer:
                [region id, ...]}, "method": text}, e.g. from wompwomp (Rich, Oakes & Pachter, arXiv:2509.03761;
                pachterlab/wompwomp, MIT). `order` (or build --allu-order) checks it against the build (known layers, >= 2 of
                them, in the build's layer order, known region ids, no repeats) and lists it in the manifest entry; the page
                reads it only when listed, and uses it only while exactly its layers are ticked.
                A rebuild keeps the listing only while the file still checks against the new build.

Labels: labels_<name>.json = {"name", "build", "labels": {kind: {id: {label, confidence, evidence, pass, prev, history,
checks}}}} (history: every merged pass, oldest first; checks: independent checks, which never change the label);
kinds are region_<layer>, factor, program and domain. `build` is a hash of the region layers, the fine domains, the top
program per hexagon, the technical factors excluded and the contents of seed 1's model and the fine model (which fix what a
factor or program id means): a labels file holding labels from another build refuses (ids would land on other regions,
factors or programs). merge_labels merges a label file (the page's export or a reviewer's pass) and refuses unknown kinds,
unknown ids, empty labels and another build.

Notes: the page keeps a person's own label and comment per item ({label, comment, t}) in the browser and, when served by
`serve`, PUTs them to notes_<name>.json (merge_notes: the later t wins per entry; same build checks). `merge --labels
notes_<name>.json` turns their labels into a pass.

Usage:
  python -m cartoagent_lite.annotview build --run-dir RUN --tree-rows tree_<lam>_rows.npz --hex hex.txt --meta hex.json \\
      --seed-results k24_s1.results.tsv ... --seed-models k24_s1.model.tsv ... --fine-results f.results.tsv \\
      --fine-model f.model.tsv --out DIR --name NAME [--peel-rows rows.npz --peel-beds beds.tsv] \\
      [--layer NAME=rows.npz[,beds.tsv] ...] [--allu-order alluorder.json] [--k-top 12] [--pitch RAW] [--label TEXT] \\
      --profile NAME|PATH
  (tree_report.json must sit beside the --tree-rows file, as the tree arm writes it)
  python -m cartoagent_lite.annotview order --out DIR --name NAME --file alluorder.json
  python -m cartoagent_lite.annotview merge --out DIR --name NAME --labels my_labels.json --pass 1 [--independent]
  python -m cartoagent_lite.annotview serve --out DIR [--port 8765]      (then open http://127.0.0.1:8765/annotate.html)
"""
import argparse
import base64
import hashlib
import json
import math
import os
import re
import shutil
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

# Dataset values live in the declared profile (cartoagent_lite.profiles; docs/profiles.md; user ruling 2026-10-27 "profile, not
# default"), read once by settings() before any input is opened:
#   annotview.join_min        rows / assignments / large-domain rows on a hex row, and hex rows covered by a region layer
#   annotview.layer_min       a layer must give a region to at least this share of the in-tissue hexagons
#   annotview.spec_share_min  a gene ranks as specific only with at least this share of its factor / program
#   tree_regions.missing_max, align_min, align_refuse   the tree arm's own keys: the page recomputes the consensus the tree
#                             regions were cut on, so it reads the same gate values the arm read (one definition, rule 6)
# No profile: every one of them refuses (profiles.ProfileRequired names the key). The join tolerance pitch / 4 and
# tree_regions.RESULTS_JOIN x pitch stay in code: lattice geometry (two hexagon centres are >= 1 pitch apart), PHYSICAL.
PROFILE_MODULE = "annotview"
PROFILE_KEYS = ("join_min", "layer_min", "spec_share_min")
TREE_KEYS = ("missing_max", "align_min", "align_refuse")     # read from the tree_regions fragment
# Display counts (how many items the page lists; nothing is removed from any computation): not dataset values.
REGION_GENES = 25                # region-specific genes kept per region
COMP_TOP = 5                     # top consensus factors / fine programs per region
KINDS_FIXED = ("factor", "program", "domain")
SKIP_KINDS = ("satellite", "background")       # thin-unit kinds the home check's beds leave out (home_check.thin_beds): a
                                               # vocabulary of the thin tier's own output, not a dataset value
PAGE_NAME = "annotate.html"
PAGE_SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "annotview.html")


def _gate(msg):
    """A gate / profile line on stderr (never into an output file: docs/profiles.md, byte-identity rule)."""
    print(f"GATE {msg}", file=sys.stderr, flush=True)


def settings(profile):
    """Every dataset value a build needs, read at once from the profile (a name, path, Profile or None = the empty profile):
    {join_min, layer_min, spec_share_min, missing_max, align_min, align_refuse, _profile, _prov: {key: provenance class}}.
    A missing key raises profiles.ProfileRequired naming it (no default)."""
    from cartoagent_lite import profiles
    prof = profiles.load(profile)
    s, prov = {}, {}
    for mod, keys in ((PROFILE_MODULE, PROFILE_KEYS), ("tree_regions", TREE_KEYS)):
        for k in keys:
            s[k] = prof.get(mod, k)
            prov[k] = f"{mod}.{k}={s[k]} ({profiles.provenance_class(prof.provenance(mod, k))})"
    from cartoagent_lite.peel import peel_params
    s["dense_frac"] = peel_params(prof)["dense_frac"]          # the in-tissue cut of the run (peel.dense_frac)
    prov["dense_frac"] = f"peel.dense_frac={s['dense_frac']} ({profiles.provenance_class(prof.provenance('peel', 'dense_frac'))})"
    s["_profile"], s["_prov"] = prof.name, prov
    return s


def _id_ok(name):
    from cartoagent_lite.stepview import ID_RE
    if not isinstance(name, str) or not ID_RE.match(name):
        raise ValueError(f"name {name!r} must match {ID_RE.pattern} (it names <name>.json)")
    if name == "manifest" or name.startswith(("labels_", "notes_", "alluorder_", "handoff_")):
        raise ValueError(f"name {name!r} is reserved: <name>.json would be manifest.json or another dataset's labels / notes / "
                         f"ordering file")
    return name


# ---------------------------------------------------------------------------------------------------- 1 rows ------------
def hex_frame(hex_file, run_dir, pitch=None, *, dense_frac):
    """(hx, hy, molecules, sections, in-tissue, pitch) of the hex rows. pitch: raw units; None -> punkst_io.sample_pitch (used
    only for join tolerances and drawing). dense_frac: the profile's peel.dense_frac (the in-tissue cut the run used)."""
    from cartoagent_lite.peel import in_tissue
    from cartoagent_lite.punkst_io import read_hex_index, sample_pitch
    from cartoagent_lite.tree_regions import _sections
    _, hx, hy, tot = read_hex_index(hex_file)
    if not len(hx):
        raise ValueError(f"{hex_file}: no hex rows")
    pitch = float(pitch) if pitch else sample_pitch(np.column_stack([hx, hy]))
    if not (math.isfinite(pitch) and pitch > 0):
        raise ValueError(f"pitch must be a finite number > 0, got {pitch!r}")
    sp = os.path.join(run_dir, "sections", "sections.npz")
    if not os.path.isfile(sp):
        raise ValueError(f"{sp}: missing (the run's sections stage)")
    sec = _sections(sp, len(hx), hx, hy, pitch / 4)
    intis, _ = in_tissue(tot, sec, dense_frac)
    return hx, hy, tot, sec, intis, pitch


def join(hx, hy, px, py, tol, what, need, log=print):
    """punkst_io.kdtree_join of rows (px, py) onto the hex rows; refuses when under `need` of the rows land within tol
    (need: the profile's annotview.join_min, or 1.0 / 1 - missing_max where the caller says so; no default).
    -> (hex row per joined row, ok mask)."""
    from cartoagent_lite.punkst_io import kdtree_join
    if not len(px):
        return np.zeros(0, np.int64), np.zeros(0, bool)
    try:
        ii, ok, _ = kdtree_join(hx, hy, np.asarray(px, np.float64), np.asarray(py, np.float64), tol)
    except AssertionError as e:
        raise ValueError(f"{what}: {e} (two rows within {tol:g} raw units of one hex row: another lattice?)") from e
    share = float(ok.mean())
    log(f"{what}: {int(ok.sum()):,} of {len(ok):,} rows on a hex row within {tol:g} raw units ({share:.4f})")
    if share < need:
        raise ValueError(f"{what}: only {share:.4f} of its rows join a hex row within {tol:g} raw units (< {need}): another "
                         f"hex build or lattice?")
    return ii, ok


# ---------------------------------------------------------------------------------------------------- 2 layers ----------
def layer(rows_npz, hx, hy, intis, pitch, beds_tsv=None, log=print, *, join_min, layer_min):
    """Region id per hex row (-1 none / off tissue) from a region rows file (x, y, bed[, intissue]). beds_tsv: only its
    stable, non-RESIDUE beds are regions (stepview._stable_beds). join_min / layer_min: the profile's annotview keys."""
    from cartoagent_lite.stepview import _stable_beds
    z = np.load(rows_npz)
    for k in ("x", "y", "bed"):
        if k not in z.files:
            raise ValueError(f"{rows_npz}: no {k!r} array")
    ii, ok = join(hx, hy, z["x"], z["y"], pitch / 4, rows_npz, need=1.0, log=log)   # 1.0: every region row on a hex row
    cover = len(np.unique(ii[ok])) / len(hx)
    if cover < join_min:
        raise ValueError(f"{rows_npz}: covers {cover:.4f} of the hex rows (< {join_min}): region rows hold every hex row")
    b = z["bed"].astype(np.int64)
    if "intissue" in z.files:
        b = np.where(z["intissue"].astype(bool), b, -1)
    if beds_tsv is not None:
        keep = _stable_beds(beds_tsv)
        dropped = sorted(set(np.unique(b[b >= 0]).tolist()) - keep)
        log(f"{beds_tsv}: {len(keep)} stable beds; not regions (RESIDUE / unstable / unlisted): {dropped}")
        b = np.where(np.isin(b, sorted(keep)), b, -1)
    lab = np.full(len(hx), -1, np.int64)
    lab[ii[ok]] = b[ok]
    lab[~intis] = -1
    share = float((lab[intis] >= 0).mean()) if intis.any() else 0.0
    _gate(f"annotview.layer_min={layer_min} {rows_npz}: {share:.4f} of {int(intis.sum()):,} in-tissue hexagons have a "
          f"region ({int((lab[intis] < 0).sum()):,} unassigned){' -> REFUSED' if share < layer_min else ''}")
    if share < layer_min:
        raise ValueError(f"{rows_npz}: {share:.3f} of the in-tissue hexagons have a region (< {layer_min})")
    return lab


def bed_rounds(beds_tsv, lab):
    """{rounds, beds} of a beds file with a `round` column (None without one): per bed its round, its hexagons on this
    layer's map (0 for a bed that is not a region), stable, residue (top_genes RESIDUE), merged_into and its first 3 top
    genes. A round that is not an integer refuses."""
    from cartoagent_lite.stepview import _tsv
    b = _tsv(beds_tsv)
    if "round" not in b.columns:
        return None
    for c in ("bed", "stable"):
        if c not in b.columns:
            raise ValueError(f"{beds_tsv}: no {c!r} column")
    on_map = np.bincount(lab[lab >= 0]) if (lab >= 0).any() else np.zeros(0, np.int64)
    beds = []
    for r in b.itertuples():
        try:
            rd = int(str(r.round))
        except ValueError:
            raise ValueError(f"{beds_tsv}: bed {r.bed}: round {r.round!r} is not an integer") from None
        bed = int(r.bed)
        tg = str(getattr(r, "top_genes", "") if str(getattr(r, "top_genes", "")) != "nan" else "")
        mi = str(getattr(r, "merged_into", "") if str(getattr(r, "merged_into", "")) != "nan" else "")
        try:                                       # a sparse column reads as float: 3.0 -> "3"
            mi = str(int(float(mi))) if mi else ""
        except ValueError:
            pass
        beds.append(dict(bed=bed, round=rd, hex=int(on_map[bed]) if 0 <= bed < len(on_map) else 0,
                         stable=str(r.stable).strip() in ("1", "1.0", "True", "true"), residue=tg == "RESIDUE",
                         merged_into=mi or None,
                         genes=[] if tg == "RESIDUE" else [g.split(":")[0] for g in tg.split(";") if g][:3]))
    return dict(rounds=sorted({d["round"] for d in beds}), beds=beds)


# ---------------------------------------------------------------------------------------------------- 3 composition -----
def _k_of(model_tsv):
    with open(model_tsv) as fh:
        h = fh.readline().rstrip("\n").split("\t")
    k = sum(1 for c in h[1:] if c.strip().lstrip("-").isdigit())
    if k == 0:
        raise ValueError(f"{model_tsv}: no factor columns")
    return k


def tree_excluded(tree_rows, k):
    """The technical factors the tree arm excluded (`excluded_factors` of the tree_report.json beside its rows file). A missing
    report, a report of another K or an id outside 0..k-1 refuses."""
    rp = os.path.join(os.path.dirname(os.path.abspath(tree_rows)), "tree_report.json")
    if not os.path.isfile(rp):
        raise ValueError(f"{rp}: missing (the tree arm writes it beside its rows files; the excluded technical factors are "
                         f"read from it, never recomputed)")
    with open(rp) as fh:
        rep = json.load(fh)
    ex = rep.get("excluded_factors") if isinstance(rep, dict) else None
    if not isinstance(ex, list) or any(isinstance(j, bool) or not isinstance(j, int) or not 0 <= j < k for j in ex):
        raise ValueError(f"{rp}: excluded_factors must be a list of factor ids in 0..{k - 1}, got {ex!r}")
    rk = (rep.get("settings") or {}).get("k")
    if rk is not None and int(rk) != k:
        raise ValueError(f"{rp}: a K = {rk} tree arm, the seed models are K = {k}")
    return sorted(set(ex))


def composition(seed_results, seed_models, hx, hy, pitch, k, excluded, log=print, *, missing_max, align_min, align_refuse):
    """(C (N, K) consensus with the `excluded` factors dropped and the rows renormalised, model genes). missing_max,
    align_min, align_refuse: the profile's tree_regions keys (the values the tree arm cut its regions with)."""
    from cartoagent_lite import tree_regions as TR
    if len(seed_results) != len(seed_models) or not seed_results:
        raise ValueError(f"{len(seed_results)} seed results for {len(seed_models)} seed models")
    P, M, genes = TR.load_seeds(seed_results, seed_models, hx, hy, TR.RESULTS_JOIN * pitch, k=k, missing_max=missing_max,
                                log=log)
    C, perms = TR.consensus(P, M)
    TR.seed_agreement(P, M, perms, floor=align_min, refuse=align_refuse, log=log)
    log(f"consensus of {len(P)} seed(s), K = {k}; technical factors excluded (tree_report.json): {excluded or 'none'}")
    return TR.drop_factors(C, excluded), genes


def gene_tables(genes, B, ids, k_top, spec_share_min=None, profile=None):
    """{id: {top [[gene, share]], specific [[gene, log2 fold]]}} from a (G, K) model: share = beta / its column sum; fold =
    P(g|k) / P(g|not k) (home_check.specificity's ranking), specific only with share >= spec_share_min and fold > 1.
    spec_share_min: explicit, else the profile's annotview.spec_share_min; neither refuses (profiles.ProfileRequired)."""
    if spec_share_min is None:
        from cartoagent_lite import profiles
        spec_share_min = profiles.load(profile).get(PROFILE_MODULE, "spec_share_min")
    B = np.asarray(B, np.float64)
    ck, cg, tot = B.sum(0), B.sum(1), B.sum()
    if (ck <= 0).any():
        raise ValueError(f"factor(s) {[int(ids[j]) for j in np.flatnonzero(ck <= 0)]} have no gene weight")
    share = B / ck[None, :]
    rest = (cg[:, None] - B) / np.maximum(tot - ck, 1e-300)[None, :]
    fc = np.log2(share / np.maximum(rest, 1e-300))
    out = {}
    for j, f in enumerate(ids):
        s = share[:, j]
        top = np.argsort(-s, kind="stable")[:k_top]
        good = (s >= spec_share_min) & (fc[:, j] > 0)
        sp = [g for g in np.argsort(-np.where(good, fc[:, j], -np.inf), kind="stable")[:k_top] if good[g]]
        out[int(f)] = dict(top=[[genes[g], _sig(s[g])] for g in top], specific=[[genes[g], _sig(fc[g, j])] for g in sp])
    return out


def _sig(v, digits=4):
    """v to `digits` significant digits (a small positive score stays positive, which a fixed rounding would zero)."""
    return float(f"{float(v):.{digits}g}")


# ---------------------------------------------------------------------------------------------------- 4 fine ------------
def read_model_k(model_tsv, k):
    """(genes, B (G, k)) of a model whose factor columns are exactly 0..k-1 (read_beta otherwise falls back silently)."""
    from cartoagent_lite.punkst_io import read_beta
    with open(model_tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
    fcols = [c for c in hdr if c.strip().lstrip("-").isdigit()]
    if fcols != [str(i) for i in range(k)]:
        raise ValueError(f"{model_tsv}: factor columns {fcols[:6]}... ({len(fcols)}), not 0..{k - 1}")
    return read_beta(model_tsv, k)


def top_program(fine_results, hx, hy, pitch, log=print, *, missing_max):
    """(top program per hex row, -1 without a results row; program ids). missing_max: the profile's tree_regions key."""
    from cartoagent_lite.punkst_io import read_results
    from cartoagent_lite.tree_regions import RESULTS_JOIN
    xy, P, fid = read_results(fine_results)
    ii, ok = join(hx, hy, xy[:, 0], xy[:, 1], RESULTS_JOIN * pitch, fine_results, need=1 - missing_max, log=log)
    top = np.full(len(hx), -1, np.int64)
    top[ii[ok]] = fid[np.asarray(P[ok]).argmax(1)]
    miss = float((top < 0).mean())
    _gate(f"tree_regions.missing_max={missing_max} {fine_results}: {int((top < 0).sum()):,} of {len(top):,} hex rows have no "
          f"results row ({miss:.4f}){' -> REFUSED' if miss > missing_max else ''}")
    if miss > missing_max:
        raise ValueError(f"{fine_results}: {miss:.2%} of the hex rows have no results row (> {missing_max:.0%})")
    return top, fid


def home_verdicts(run_dir):
    """{program: {tier: {verdict, kept, hex[, presence]}}} from <run>/home/home_verdicts.tsv; presence = the presence rule v1
    label (home_check v1 tables' `presence` column; absent on a pre-v1 table)."""
    import pandas as pd
    p = os.path.join(run_dir, "home", "home_verdicts.tsv")
    if not os.path.isfile(p):
        raise ValueError(f"{p}: missing (the run's home stage)")
    v = pd.read_csv(p, sep="\t")
    for c in ("factor", "tier", "verdict", "kept", "hex"):
        if c not in v.columns:
            raise ValueError(f"{p}: no {c!r} column")
    out = {}
    v1 = "presence" in v.columns
    for r in v.itertuples():
        e = out.setdefault(int(r.factor), {})[str(r.tier)] = dict(
            verdict=str(r.verdict), kept=str(r.kept).strip().lower() == "true",
            hex=int(float(r.hex)) if str(r.hex) not in ("", "nan") else 0)
        if v1 and isinstance(r.presence, str) and r.presence.strip():
            e["presence"] = r.presence
    return out


def fine_domains(run_dir, home, hx, hy, pitch, log=print, *, join_min):
    """(fine-domain id per hex row (-1 none), [domain dicts]); see the module docstring, step 4. join_min: the profile's
    annotview.join_min (share of the kept units' / rescued domains' rows that must land on a hex row)."""
    import pandas as pd
    kf = {p for p, t in home.items() if t.get("fine", {}).get("kept")}
    kl = {p for p, t in home.items() if t.get("large", {}).get("kept")}
    fd = np.full(len(hx), -1, np.int64)
    doms = []
    up = os.path.join(run_dir, "thin", "thin_units.tsv")
    ap = os.path.join(run_dir, "thin", "thin_assignments.tsv.gz")
    for p in (up, ap):
        if not os.path.isfile(p):
            raise ValueError(f"{p}: missing (the run's thin stage)")
    U = pd.read_csv(up, sep="\t")
    A = pd.read_csv(ap, sep="\t")
    for c, t in (("unit", U), ("program", U), ("kind", U), ("x", A), ("y", A), ("unit", A)):
        if c not in t.columns:
            raise ValueError(f"{up if t is U else ap}: no {c!r} column")
    U = U[U.program.astype(int).isin(sorted(kf)) & ~U.kind.astype(str).isin(SKIP_KINDS)]
    A = A[A.unit.isin(set(U.unit))]
    ii, ok = join(hx, hy, A.x.to_numpy(float), A.y.to_numpy(float), pitch / 4, f"{ap} (kept units)", need=join_min, log=log)
    rows_of = {}
    for u, i in zip(A.unit.to_numpy()[ok], ii[ok]):
        rows_of.setdefault(u, []).append(int(i))
    def num(v):
        return float(v) if v is not None and str(v) not in ("", "nan") else None

    for u in U.itertuples():
        i = np.array(sorted(rows_of.get(u.unit, [])), np.int64)
        if not len(i):
            raise ValueError(f"{up}: kept unit {u.unit} has no hexagon in {ap}")
        fd[i] = len(doms)
        doms.append(dict(id=len(doms), kind="small", unit=str(u.unit), program=int(u.program), hex=int(len(i)),
                         shape=str(u.kind), extent_um=num(getattr(u, "extent_um", None)), width=num(getattr(u, "width", None))))
    lp = os.path.join(run_dir, "home", "large_domains.tsv.gz")
    if not os.path.isfile(lp):
        log(f"{lp}: absent (home.large_domains off): no rescued domains")
    else:
        L = pd.read_csv(lp, sep="\t")
        for c in ("x", "y", "program", "domain", "rescued"):
            if c not in L.columns:
                raise ValueError(f"{lp}: no {c!r} column")
        L = L[(L.rescued.astype(int) == 1) & L.program.astype(int).isin(sorted(kl))]
        ii, ok = join(hx, hy, L.x.to_numpy(float), L.y.to_numpy(float), pitch / 4, f"{lp} (rescued, kept large)",
                      need=join_min, log=log)
        L = L[ok].assign(row=ii[ok])
        absorbed = []
        for (p, dm), g in L.groupby(["program", "domain"], sort=True):
            i = g.row.to_numpy(np.int64)
            i = i[fd[i] < 0]
            if not len(i):
                absorbed.append(f"L{int(p)}.{int(dm)}")
                continue
            fd[i] = len(doms)
            doms.append(dict(id=len(doms), kind="rescued", unit=f"L{int(p)}.{int(dm)}", program=int(p), hex=int(len(i)),
                             shape=None, extent_um=None, width=None))
        if absorbed:
            log(f"rescued domains with every hexagon already in a small domain (not shown as rescued): {absorbed}")
    log(f"fine domains: {sum(d['kind'] == 'small' for d in doms)} small (kept fine programs {sorted(kf)}), "
        f"{sum(d['kind'] == 'rescued' for d in doms)} rescued (kept large programs {sorted(kl)})")
    return fd, doms, sorted(kf), sorted(kl)


# ---------------------------------------------------------------------------------------------------- 5 evidence --------
def meta_genes(meta_json):
    """Gene names in hex-file token order from the hex build's .json (`dictionary` name -> index, `n_features`)."""
    with open(meta_json) as fh:
        meta = json.load(fh)
    d = meta.get("dictionary")
    if not isinstance(d, dict) or not d:
        raise ValueError(f"{meta_json}: no 'dictionary'")
    idx = sorted(d.values())
    if idx != list(range(len(d))) or int(meta.get("n_features", len(d))) != len(d):
        raise ValueError(f"{meta_json}: dictionary indices are not 0..{len(d) - 1} or n_features differs")
    return sorted(d, key=d.get)


def region_evidence(hex_file, lab, intis, sec, C, top, fd, genes):
    """{region id: {hex, sections, comp, genes, programs, fine_domains}} of one layer (module docstring, step 5)."""
    from cartoagent_lite.peel import profiles_from_file
    ids = np.unique(lab[(lab >= 0) & intis])
    if not len(ids):
        return {}
    nr = int(ids.max()) + 1
    dom = np.where(intis, np.where(lab >= 0, lab, nr), -1)
    G = profiles_from_file(hex_file, dom, nr + 1, len(genes)).astype(np.float64)
    bg = G.sum(0)
    sbg = np.sqrt(bg / max(bg.sum(), 1))
    out = {}
    for r in ids:
        m = (lab == r) & intis
        comp = C[m].mean(0)
        sc = np.sqrt(G[r] / max(G[r].sum(), 1)) - sbg
        rank = [j for j in np.argsort(-sc, kind="stable") if G[r][j] > 0 and sc[j] > 0][:REGION_GENES]
        tp = top[m]
        tp = tp[tp >= 0]
        pu, pc = np.unique(tp, return_counts=True)
        po = np.argsort(-pc, kind="stable")[:COMP_TOP]
        out[int(r)] = dict(hex=int(m.sum()), sections=sorted(int(s) for s in np.unique(sec[m])),
                           comp=[[int(j), round(float(comp[j]), 4)] for j in np.argsort(-comp, kind="stable")[:COMP_TOP]],
                           genes=[[genes[j], _sig(sc[j])] for j in rank],
                           programs=[[int(pu[j]), round(float(pc[j] / len(tp)), 4)] for j in po],
                           fine_domains=sorted(int(x) for x in np.unique(fd[m]) if x >= 0))
    return out


# ---------------------------------------------------------------------------------------------------- 6 page ------------
def _b64(a, t):
    return base64.b64encode(np.ascontiguousarray(a, dtype=t).tobytes()).decode()


def _unb64(s, t):
    """The array _b64 wrote (read-only view)."""
    return np.frombuffer(base64.b64decode(s), dtype=t)


def _file_sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _build_id(layers, fd, doms, top, excluded, model_files):
    """Hash of everything a label id points through: region layers, fine domains, top program per hexagon, the excluded
    technical factors and the contents of the models that fix factor and program ids (seed 1, fine)."""
    h = hashlib.sha256()
    for k in sorted(layers):
        h.update(k.encode())
        h.update(np.ascontiguousarray(layers[k], "<i4").tobytes())
    h.update(np.ascontiguousarray(fd, "<i4").tobytes())
    h.update(np.ascontiguousarray(top, "<i4").tobytes())
    h.update(json.dumps([[d["kind"], d["unit"], d["program"]] for d in doms]).encode())
    h.update(json.dumps(sorted(int(j) for j in excluded)).encode())
    for p in model_files:
        h.update(_file_sha(p).encode())
    return h.hexdigest()[:16]


def valid_ids(doc):
    """{kind: set of id strings} a label file may name for this data document."""
    v = {"factor": set(doc["factors"]), "program": set(doc["programs"]),
         "domain": {str(d["id"]) for d in doc["fine_domains"]}}
    v.update({f"region_{k}": set(r) for k, r in doc["regions"].items()})
    return v


def _strict(v, where="$"):
    """JSON-safe like stepview._clean (numpy to Python, sets to sorted lists), but a NaN / inf REFUSES instead of becoming
    null: a non-finite score is a bug upstream, not a missing value."""
    if isinstance(v, dict):
        return {str(k): _strict(x, f"{where}.{k}") for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_strict(x, f"{where}[{i}]") for i, x in enumerate(v)]
    if isinstance(v, (set, frozenset)):
        return sorted(_strict(x, where) for x in v)
    if isinstance(v, np.ndarray):
        return _strict(v.tolist(), where)
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        raise ValueError(f"{where}: {v} is not finite (refused, not written as null)")
    return v


def _dump(path, obj):
    txt = json.dumps(_strict(obj), allow_nan=False, separators=(",", ":"))
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write(txt)
    os.replace(tmp, path)


def _load_labels(path, name, build):
    if not os.path.isfile(path):
        return dict(name=name, build=build, labels={})
    with open(path) as fh:
        L = json.load(fh)
    if not isinstance(L, dict) or not isinstance(L.get("labels"), dict):
        raise ValueError(f"{path}: not a labels file ({{'name', 'build', 'labels'}})")
    has = any(isinstance(e, dict) and (e.get("label") or e.get("history") or e.get("checks"))    # all are tied to ids
              for kind in L["labels"].values() for e in kind.values())
    if L.get("build") != build and has:
        raise ValueError(f"{path}: holds labels of build {L.get('build')!r}, not this build {build!r}: region and domain ids "
                         f"differ between builds. Move the file away (keep it as a record) and rebuild")
    return dict(name=name, build=build, labels=L["labels"])


def _manifest(out_dir, name, label, files):
    """(path, the manifest list with this dataset's entry replaced); reads and checks only, writes nothing."""
    p = os.path.join(out_dir, "manifest.json")
    man = []
    if os.path.isfile(p):
        with open(p) as fh:
            man = json.load(fh)
        if not isinstance(man, list) or not all(isinstance(m, dict) and "name" in m for m in man):
            raise ValueError(f"{p}: not a list of datasets")
    man = [m for m in man if m.get("name") != name] + [dict(name=name, label=label, **files)]
    return p, sorted(man, key=lambda m: m["name"])


def check_order(src, regions, where="ordering"):
    """A precomputed alluvial ordering (module docstring, step 7) checked against a build's regions {layer: {id: ...}}.
    src: a path or a dict. -> the normalised {"layers", "order", "method"}; a malformed file, an unknown or repeated layer,
    fewer than 2 layers, an unknown or repeated region id refuses (ValueError)."""
    if isinstance(src, str):
        with open(src) as fh:
            src = json.load(fh)
    if not isinstance(src, dict) or not isinstance(src.get("layers"), list) or not isinstance(src.get("order"), dict):
        raise ValueError(f'{where}: {{"layers": [layer, ...], "order": {{layer: [region id, ...]}}}}')
    lay = src["layers"]
    errs = []
    if not all(isinstance(k, str) for k in lay) or len(lay) < 2 or len(set(lay)) != len(lay):
        errs.append(f"layers {lay!r}: at least 2 layer names, no repeats")
        lay = [k for k in lay if isinstance(k, str)]
    order = {}
    for k in lay:
        if k not in regions:
            errs.append(f"layer {k!r} is not in this build ({sorted(regions)})")
            continue
        ids = src["order"].get(k, [])
        if not isinstance(ids, list) or any(isinstance(i, bool) or not isinstance(i, int) for i in ids):
            errs.append(f"order[{k!r}]: a list of integer region ids")
            continue
        have = {str(r) for r in regions[k]}               # int keys in a build, str keys in a written document
        bad = sorted({i for i in ids if str(i) not in have})
        if bad:
            errs.append(f"order[{k!r}]: unknown region ids {bad[:6]}")
        if len(set(ids)) != len(ids):
            errs.append(f"order[{k!r}]: repeated ids")
        order[k] = ids
    extra = sorted(set(src["order"]) - set(lay))
    if extra:
        errs.append(f"order names layers not in `layers`: {extra}")
    built = [k for k in regions if k in lay]                # the page lays its columns out in build order, never another
    if built != [k for k in lay if k in regions]:
        errs.append(f"layers {lay!r} are not in the build's layer order {list(regions)} (the page's columns follow it, so "
                    f"it could never use this file)")
    if errs:
        raise ValueError(f"{where}: " + "; ".join(errs))
    return dict(layers=list(lay), order=order, method=str(src.get("method", "")))


def set_order(out_dir, name, src, log=print):
    """Check an ordering file against <out>/<name>.json, write it as <out>/alluorder_<name>.json and list it in the manifest
    entry (`order`). Nothing is written when it refuses. -> the written path."""
    doc = _read_doc(out_dir, name)
    o = check_order(src, doc["regions"], src if isinstance(src, str) else "ordering")
    p = os.path.join(out_dir, f"alluorder_{name}.json")
    mp = os.path.join(out_dir, "manifest.json")
    with open(mp) as fh:
        man = json.load(fh)
    ent = [m for m in man if isinstance(m, dict) and m.get("name") == name]
    if not ent:
        raise ValueError(f"{mp}: no entry {name!r} (build first)")
    ent[0]["order"] = os.path.basename(p)
    _dump(p, o)
    _dump(mp, man)
    log(f"ordering of layers {o['layers']} ({o['method'] or 'no method named'}) -> {p}")
    return p


def build(run_dir, tree_rows, hex_file, meta_json, seed_results, seed_models, fine_results, fine_model, out_dir, name,
          peel_rows=None, peel_beds=None, k_top=12, pitch=None, label=None, extra_layers=(), allu_order=None, log=print,
          profile=None):
    """Write <out>/<name>.json, <out>/labels_<name>.json, <out>/annotate.html and update <out>/manifest.json (module
    docstring). extra_layers: [(layer name, rows npz, beds tsv or None)], more region layers. allu_order: an ordering file
    (check_order). profile: the declared dataset profile (name, path or Profile; None = the empty profile, which refuses).
    Every refusal comes before the first write. -> dict of the written paths and counts."""
    from cartoagent_lite.stepview import ID_RE
    _id_ok(name)
    S = settings(profile)                            # every dataset value, before any input is opened
    _gate(f"annotview profile {S['_profile']}: " + "; ".join(S["_prov"].values()))
    if (peel_rows is None) != (peel_beds is None):
        raise ValueError("peel_rows and peel_beds go together")
    extra_layers = [tuple(e) + (None,) * (3 - len(e)) for e in (extra_layers or [])]
    seen = {"tree", "peel"} if peel_rows is not None else {"tree"}
    for ln, rows, beds in extra_layers:
        if not isinstance(ln, str) or not ID_RE.match(ln) or ln.isdigit() or ln in seen:
            raise ValueError(f"layer name {ln!r}: letters, digits, _ and -, not digits only (the page's JSON would move it "
                             f"ahead of tree), and not {sorted(seen)} (it names region_<layer> labels)")
        seen.add(ln)
        for f in [rows] + ([beds] if beds else []):
            if not os.path.isfile(f):
                raise FileNotFoundError(f)
    if int(k_top) < 1:
        raise ValueError(f"k_top must be >= 1, got {k_top!r}")
    for f in [tree_rows, hex_file, meta_json, fine_results, fine_model, *seed_results, *seed_models,
              *([allu_order] if isinstance(allu_order, str) else [])]:
        if not os.path.isfile(f):
            raise FileNotFoundError(f)
    if not os.path.isfile(PAGE_SRC):
        raise FileNotFoundError(PAGE_SRC)
    k = _k_of(seed_models[0])
    excluded = tree_excluded(tree_rows, k)
    hx, hy, _, sec, intis, pitch = hex_frame(hex_file, run_dir, pitch, dense_frac=S["dense_frac"])
    n = len(hx)
    log(f"=== ANNOTVIEW {name} === {n:,} hex rows, {len(np.unique(sec))} section(s), {int(intis.sum()):,} in tissue, "
        f"pitch {pitch:g} raw units")
    genes = meta_genes(meta_json)
    lk = dict(join_min=S["join_min"], layer_min=S["layer_min"])
    layers = {"tree": layer(tree_rows, hx, hy, intis, pitch, log=log, **lk)}
    beds_of = {}
    for ln, rows, beds in extra_layers:
        layers[ln] = layer(rows, hx, hy, intis, pitch, beds, log=log, **lk)
        beds_of[ln] = beds
    if peel_rows is not None:
        layers["peel"] = layer(peel_rows, hx, hy, intis, pitch, peel_beds, log=log, **lk)
        beds_of["peel"] = peel_beds
    rounds = {}
    for ln, beds in beds_of.items():
        r = bed_rounds(beds, layers[ln]) if beds else None
        if r is not None:
            rounds[ln] = r
            log(f"layer {ln}: rounds {r['rounds']} from {beds}")
    C, mgenes = composition(seed_results, seed_models, hx, hy, pitch, k, excluded, log=log, missing_max=S["missing_max"],
                            align_min=S["align_min"], align_refuse=S["align_refuse"])
    g1, B1 = read_model_k(seed_models[0], k)                 # raw beta: the mass-weighted P(g|not k) of home_check
    if list(g1) != list(mgenes):
        raise ValueError(f"{seed_models[0]}: genes differ from the seeds' model genes")
    if set(genes) != set(mgenes):                            # region genes are ranked on the hex features, then checked
        only_hex, only_model = sorted(set(genes) - set(mgenes)), sorted(set(mgenes) - set(genes))   # on this model's list
        raise ValueError(f"{seed_models[0]}: the region model's gene list differs from the hex build's features {meta_json} "
                         f"(only in the hex build {only_hex[:6]}, only in the model {only_model[:6]}): region genes are "
                         f"ranked on the hex features and checked on the region model's list, so the region fit must use "
                         f"the hex build's full feature list")
    factors = gene_tables(mgenes, B1, np.arange(k), k_top, spec_share_min=S["spec_share_min"])
    for j in excluded:
        factors[int(j)]["technical"] = True
    top, fid = top_program(fine_results, hx, hy, pitch, log=log, missing_max=S["missing_max"])
    fg, FB = read_model_k(fine_model, len(fid))
    if not np.array_equal(fid, np.arange(len(fid))):
        raise ValueError(f"{fine_results}: program columns {fid[:6].tolist()}... are not 0..{len(fid) - 1}")
    programs = gene_tables(fg, FB, fid, k_top, spec_share_min=S["spec_share_min"])
    home = home_verdicts(run_dir)
    unknown = sorted(set(home) - set(programs))
    if unknown:
        raise ValueError(f"{run_dir}/home/home_verdicts.tsv: programs {unknown[:6]} are not in {fine_model}: another fine model")
    for p, t in home.items():
        programs[p]["home"] = t
    fd, doms, kf, kl = fine_domains(run_dir, home, hx, hy, pitch, log=log, join_min=S["join_min"])
    for d in doms:
        m = fd == d["id"]
        d["sections"] = sorted(int(s) for s in np.unique(sec[m]))
        d["region"] = {k: int(np.bincount(v[m][v[m] >= 0]).argmax()) if (v[m] >= 0).any() else -1 for k, v in layers.items()}
    regions = {k: region_evidence(hex_file, v, intis, sec, C, top, fd, genes) for k, v in layers.items()}
    for lk, R in regions.items():
        log(f"layer {lk}: {len(R)} regions")
    st = os.path.join(run_dir, "home", "STATUS.json")
    cal = None
    if os.path.isfile(st):
        with open(st) as fh:
            cal = json.load(fh).get("calibration")
    bid = _build_id(layers, fd, doms, top, excluded, [seed_models[0], fine_model])
    dp = os.path.join(out_dir, f"{name}.json")
    lp = os.path.join(out_dir, f"labels_{name}.json")
    L = _load_labels(lp, name, bid)                  # refuses over another build's labels BEFORE anything is written
    files = dict(data=f"{name}.json", labels=f"labels_{name}.json")
    op = os.path.join(out_dir, f"alluorder_{name}.json")
    order = None
    if allu_order is not None:
        order = check_order(allu_order, regions, allu_order if isinstance(allu_order, str) else "allu_order")
    elif os.path.isfile(op):                         # an ordering already beside the data stays listed while it still checks
        try:
            check_order(op, regions, op)
            files["order"] = os.path.basename(op)
        except (ValueError, json.JSONDecodeError) as e:
            log(f"{op}: not listed in the manifest: {e}")
    if order is not None:
        files["order"] = os.path.basename(op)
    mp, man = _manifest(out_dir, name, label or name, files)
    doc = dict(name=name, build=bid, n=n, pitch=pitch, frame="raw hex coordinates (x right, y down), no rotation",
               k=int(k), fine_k=int(len(fid)), x=_b64(hx, "<f4"), y=_b64(hy, "<f4"), sec=_b64(sec, "<i4"),
               inn=_b64(intis, "u1"), layers={k: _b64(v, "<i4") for k, v in layers.items()}, top=_b64(top, "<i4"),
               fd=_b64(fd, "<i4"), regions=regions, rounds=rounds, factors=factors, programs=programs, fine_domains=doms,
               kept=dict(fine=kf, large=kl), excluded_factors=[int(j) for j in excluded], calibration=cal,
               settings=dict(k_top=int(k_top), region_genes=REGION_GENES, spec_share_min=S["spec_share_min"]))
    outs = ((dp, doc), (lp, L), (mp, man)) + (((op, order),) if order is not None else ())
    txt = {p: json.dumps(_strict(o), allow_nan=False, separators=(",", ":")) for p, o in outs}
    os.makedirs(out_dir, exist_ok=True)              # every check passed: write
    for p, _ in outs:
        with open(p + ".tmp", "w") as fh:
            fh.write(txt[p])
        os.replace(p + ".tmp", p)
    shutil.copyfile(PAGE_SRC, os.path.join(out_dir, PAGE_NAME))
    log(f"ANNOTVIEW_DONE name={name} build={bid} regions={ {k: len(v) for k, v in regions.items()} } "
        f"fine_domains={len(doms)} size={os.path.getsize(dp) // 1024} KiB out={out_dir}")
    return dict(data=dp, labels=lp, page=os.path.join(out_dir, PAGE_NAME), manifest=mp, build=bid,
                regions={k: len(v) for k, v in regions.items()}, fine_domains=len(doms))


def _read_doc(out_dir, name):
    _id_ok(name)
    dp = os.path.join(out_dir, f"{name}.json")
    if not os.path.isfile(dp):
        raise ValueError(f"{dp}: missing (build first)")
    with open(dp) as fh:
        doc = json.load(fh)
    # pages built before build ids (the public-data-20261018 release) name the tables k24 / fine and carry no build:
    # read them as this build's page here, once (the page's upgrade() does the same)
    doc.setdefault("factors", doc.get("k24", {}))
    doc.setdefault("programs", doc.get("fine", {}))
    doc.setdefault("build", None)
    return doc


def merge_labels(out_dir, name, label_json, pass_no, independent=False, log=print):
    """Merge a label file into <out>/labels_<name>.json. label_json: a path or a dict, {"labels": {kind: {id: entry}}} with
    optional "name" and "build" (both must match), a notes file ({"name", "build", "notes": {kind: {id: {label, comment,
    t}}}}: its non-empty labels), or a bare {kind: {id: entry}}; entry = a label string or {"label", "confidence",
    "evidence"}. Every merge appends {pass, label, confidence, evidence} to the entry's `history`; a relabelled id keeps its
    previous label as `prev`. independent=True records the file as an independent check (an annotator that saw none of the
    passes) under `checks` and leaves the current label, pass and prev as they are. Unknown kinds or ids, empty labels and
    another name or build refuse (ValueError) and nothing is written. -> {kind: "labelled / ids"}."""
    if isinstance(pass_no, bool) or not isinstance(pass_no, int) or pass_no < 1:
        raise ValueError(f"pass must be an integer >= 1, got {pass_no!r}")
    doc = _read_doc(out_dir, name)
    src = label_json
    if isinstance(label_json, str):
        with open(label_json) as fh:
            src = json.load(fh)
    if not isinstance(src, dict):
        raise ValueError(f"{label_json}: a JSON object")
    if "labels" in src or "notes" in src:
        for k in ("name", "build"):
            want = name if k == "name" else doc["build"]
            if src.get(k) is not None and src[k] != want:
                raise ValueError(f"{label_json}: {k} {src[k]!r}, this data is {want!r}")
        if "labels" in src:
            items = src["labels"]
        else:
            notes = src["notes"] if isinstance(src["notes"], dict) else {}
            items = {k: {i: e["label"] for i, e in ent.items() if isinstance(e, dict) and str(e.get("label") or "").strip()}
                     for k, ent in notes.items() if isinstance(ent, dict)}
            items = {k: v for k, v in items.items() if v}
    else:
        items = src
    valid = valid_ids(doc)
    errs = []
    for kind, ent in items.items():
        if kind not in valid:
            errs.append(f"unknown kind {kind!r} (allowed {sorted(valid)})")
            continue
        if not isinstance(ent, dict):
            errs.append(f"{kind}: an object of id -> label")
            continue
        bad = [i for i in ent if str(i) not in valid[kind]]
        if bad:
            errs.append(f"{kind}: unknown ids {bad[:6]}")
        for i, e in ent.items():
            lab = e if isinstance(e, str) else e.get("label") if isinstance(e, dict) else None
            if not isinstance(lab, str) or not lab.strip():
                errs.append(f"{kind} {i}: empty or missing label")
    if errs:
        raise ValueError(f"{label_json}: " + "; ".join(errs))
    lp = os.path.join(out_dir, f"labels_{name}.json")
    L = _load_labels(lp, name, doc["build"])
    cov = {}
    for kind, ent in items.items():
        cur = L["labels"].setdefault(kind, {})
        for i, e in ent.items():
            e = {"label": e} if isinstance(e, str) else e
            c = cur.setdefault(str(i), {})
            step = {"pass": pass_no, "label": e["label"].strip(), "confidence": str(e.get("confidence", "")),
                    "evidence": str(e.get("evidence", ""))}
            if independent:
                c.setdefault("checks", []).append(step)
                continue
            if c.get("label") and c["label"] != step["label"]:
                c["prev"] = c["label"]
            c.setdefault("history", []).append(step)
            c.update(label=step["label"], confidence=step["confidence"], evidence=step["evidence"], **{"pass": pass_no})
        cov[kind] = f"{sum(1 for v in cur.values() if v.get('label'))} / {len(valid[kind])}"
    _dump(lp, L)
    log(f"merged {'independent check' if independent else 'pass'} {pass_no} into {lp}: {cov}")
    return cov


NOTE_FIELDS = ("label", "comment", "t")
NOTE_MAX = 20000                 # characters per label or comment
NOTES_MAX_BYTES = 4 << 20        # one PUT body


def note_time(t):
    """The UTC datetime of a note's `t`: ISO 8601 with a date and time (a `Z` or an offset; no zone = UTC). Else ValueError."""
    import datetime as dt
    if not isinstance(t, str) or not re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d(:\d\d(\.\d+)?)?(Z|[+-]\d\d:\d\d)?", t):
        raise ValueError(f"t {t!r} is not an ISO 8601 date and time")
    v = dt.datetime.fromisoformat(t.replace("Z", "+00:00"))
    return (v if v.tzinfo else v.replace(tzinfo=dt.timezone.utc)).astimezone(dt.timezone.utc)


def merge_notes(out_dir, name, incoming):
    """Merge the page's notes into <out>/notes_<name>.json = {"name", "build", "notes": {kind: {id: {label, comment, t}}}}.
    Per entry the later `t` (note_time: ISO 8601, compared as UTC times) wins, so two open tabs never undo each other.
    Another name or build, unknown kinds or ids, other fields, non-strings, a `t` that is not a date and time, over-long
    text and a notes file that is not a notes document refuse (ValueError) and nothing is written. -> the merged document."""
    doc = _read_doc(out_dir, name)
    if not isinstance(incoming, dict) or not isinstance(incoming.get("notes"), dict):
        raise ValueError('notes: {"name", "build", "notes": {kind: {id: {label, comment, t}}}}')
    for k, want in (("name", name), ("build", doc["build"])):
        if incoming.get(k) != want:
            raise ValueError(f"notes: {k} {incoming.get(k)!r}, this data is {want!r}")
    valid, errs = valid_ids(doc), []
    for kind, ent in incoming["notes"].items():
        if kind not in valid or not isinstance(ent, dict):
            errs.append(f"unknown kind {kind!r}")
            continue
        for i, e in ent.items():
            if str(i) not in valid[kind]:
                errs.append(f"{kind}: unknown id {i!r}")
            elif not isinstance(e, dict) or set(e) - set(NOTE_FIELDS) or not isinstance(e.get("t"), str) or \
                    any(not isinstance(e.get(f, ""), str) or len(e.get(f, "")) > NOTE_MAX for f in NOTE_FIELDS):
                errs.append(f"{kind} {i}: an entry is {{label, comment, t}} strings, t required, text <= {NOTE_MAX} chars")
            else:
                try:
                    note_time(e["t"])
                except ValueError as x:
                    errs.append(f"{kind} {i}: {x}")
    if errs:
        raise ValueError("notes: " + "; ".join(errs[:8]))
    p = os.path.join(out_dir, f"notes_{name}.json")
    cur = dict(name=name, build=doc["build"], notes={})
    if os.path.isfile(p):
        with open(p) as fh:
            old = json.load(fh)
        if not isinstance(old, dict) or not isinstance(old.get("notes", {}), dict):
            raise ValueError(f"{p}: not a notes file ({{'name', 'build', 'notes'}}): move it away")
        if old.get("build") != doc["build"]:
            raise ValueError(f"{p}: notes of build {old.get('build')!r}, not {doc['build']!r}: move it away (keep it as a record)")
        cur["notes"] = old.get("notes", {})

    def when(e):
        try:
            return note_time(e.get("t"))
        except (ValueError, AttributeError):
            return None                           # a stored entry without a valid time loses to any timed edit
    for kind, ent in incoming["notes"].items():
        have = cur["notes"].setdefault(kind, {})
        for i, e in ent.items():
            prev = when(have[str(i)]) if isinstance(have.get(str(i)), dict) else None
            if prev is None or note_time(e["t"]) >= prev:
                have[str(i)] = {f: e.get(f, "") for f in NOTE_FIELDS}
    _dump(p, cur)
    return cur


HANDOFF_MAX_BYTES = 400_000     # one CartoScope bookmark (partition_payloads.py)


def _now():
    import datetime as dt
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def _handoff_path(out_dir, name):
    return os.path.join(out_dir, f"handoff_{_id_ok(name)}.json")


def _read_handoff(out_dir, name, build):
    p = _handoff_path(out_dir, name)
    if not os.path.isfile(p):
        return dict(name=name, build=build, queue={})
    with open(p) as fh:
        q = json.load(fh)
    if q.get("build") != build:
        raise ValueError(f"{p}: hand-off queue of build {q.get('build')!r}, not {build!r}: move it away (keep it as a record)")
    return q


def handoff(out_dir, name, layer, region, tol_pitch=1.0, log=print):
    """Queue one region for CartoScope: write handoff/<name>.<layer>.<region>.geojson (its outline, simplified at tol_pitch)
    and an entry in handoff_<name>.json, which an agent works through (runbooks/annotview_localhost.md). Sending a region
    again rewrites its outline and keeps a recorded bookmark. Outlines stay in the build's raw hexagon frame."""
    from cartoagent_lite.hex_outline import layer_outlines
    doc = _read_doc(out_dir, name)
    if layer not in doc["layers"]:
        raise ValueError(f"layer {layer!r} not in {sorted(doc['layers'])}")
    if isinstance(region, bool) or not isinstance(region, int) or str(region) not in doc["regions"][layer]:
        raise ValueError(f"region {region!r} not in layer {layer!r}")
    x, y = _unb64(doc["x"], "<f4").astype(float), _unb64(doc["y"], "<f4").astype(float)
    sb = base64.b64decode(doc["sec"])
    sec = np.frombuffer(sb, "<i4" if len(sb) == 4 * len(x) else "<i2")      # older builds wrote sections as int16
    lab = _unb64(doc["layers"][layer], "<i4")
    feats = layer_outlines(x, y, lab, float(doc["pitch"]), _unb64(doc["inn"], "u1").astype(bool) & (lab == region),
                           tol_pitch, prefix=f"{name}_{layer}", sections=sec)
    if not feats:
        raise ValueError(f"region {region} of layer {layer!r}: no hexagon in tissue")
    rid = f"{name}.{layer}.{region}"
    fc = {"type": "FeatureCollection", "features": feats,
          "properties": {"id": rid, "name": name, "build": doc.get("build"), "layer": layer, "region": region,
                         "simplified_pitch": tol_pitch, "frame": "raw hex coordinates (not the CartoScope frame)"}}
    os.makedirs(os.path.join(out_dir, "handoff"), exist_ok=True)
    gp = os.path.join(out_dir, "handoff", rid + ".geojson")
    _dump(gp, fc)
    size = os.path.getsize(gp)
    q = _read_handoff(out_dir, name, doc.get("build"))      # pages built before build ids have none
    old =q["queue"].get(rid, {})
    q["queue"][rid] = dict(id=rid, layer=layer, region=region, file=os.path.relpath(gp, out_dir), bytes=size,
                           hexagons=feats[0]["properties"]["hexagons"], t=_now(),
                           status="done" if old.get("bookmark") else ("too_big" if size > HANDOFF_MAX_BYTES else "queued"),
                           bookmark=old.get("bookmark"))
    _dump(_handoff_path(out_dir, name), q)
    log(f"ANNOTVIEW_HANDOFF {rid} {q['queue'][rid]['status']} {size // 1024} KiB")
    return q["queue"][rid]


def handoff_done(out_dir, name, rid, bookmark):
    """Record the CartoScope bookmark URL an agent saved for a queued region."""
    if not re.fullmatch(r"https://[A-Za-z0-9.-]*cartoscope\.app/\S+", bookmark or ""):
        raise ValueError(f"bookmark {bookmark!r}: an https://…cartoscope.app/… URL")
    doc = _read_doc(out_dir, name)
    q = _read_handoff(out_dir, name, doc.get("build"))
    if rid not in q["queue"]:
        raise ValueError(f"{rid!r} not in the queue ({sorted(q['queue'])})")
    q["queue"][rid].update(status="done", bookmark=bookmark, t_done=_now())
    _dump(_handoff_path(out_dir, name), q)
    return q["queue"][rid]


def serve(out_dir, port=8765, host="127.0.0.1", log=print):
    """Serve <out> like python -m http.server, and accept PUT /notes_<name>.json from the page (merge_notes). Loopback only:
    anyone who can reach the port could write notes. Requests whose Host header is not a loopback name with this port are
    refused (403), so a page that rebinds its own domain to 127.0.0.1 cannot read the data or write notes."""
    import http.server
    import ipaddress
    import socket
    import threading
    try:
        loop = ipaddress.ip_address(socket.gethostbyname(host)).is_loopback
    except (OSError, ValueError):
        loop = False
    if not loop:
        raise ValueError(f"host {host!r} is not a loopback address: notes would be writable from the network")
    if not os.path.isfile(os.path.join(out_dir, "manifest.json")):
        raise ValueError(f"{out_dir}: no manifest.json (build first)")
    if not os.path.isfile(os.path.join(out_dir, PAGE_NAME)):     # a release ships the data only: add this checkout's page
        shutil.copy(PAGE_SRC, os.path.join(out_dir, PAGE_NAME))
        log(f"ANNOTVIEW_PAGE added {PAGE_NAME} from {PAGE_SRC}")
    lock = threading.Lock()

    class H(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **kw):
            super().__init__(*a, directory=out_dir, **kw)

        def log_message(self, fmt, *a):
            if self.command == "PUT":
                log(f"{self.address_string()} {fmt % a}")

        def _send(self, code, obj):
            b = json.dumps(obj).encode()
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(b)))
            self.end_headers()
            self.wfile.write(b)

        def _host_ok(self):
            h = (self.headers.get("Host") or "").strip().lower()
            port = self.server.server_address[1]
            if h in {f"{n}:{port}" for n in ("127.0.0.1", "localhost", "[::1]")}:
                return True
            self._send(403, {"error": f"Host {h!r} is not this loopback server"})
            return False

        def do_GET(self):
            if self._host_ok():
                super().do_GET()

        def do_HEAD(self):
            if self._host_ok():
                super().do_HEAD()

        def do_PUT(self):
            if not self._host_ok():
                return
            m = re.fullmatch(r"/notes_([A-Za-z0-9_-]+)\.json", self.path.split("?")[0])
            try:
                n = int(self.headers.get("Content-Length") or 0)
            except ValueError:
                n = -1
            if not m:
                return self._send(404, {"error": "only /notes_<name>.json accepts PUT"})
            if not 0 < n <= NOTES_MAX_BYTES:
                return self._send(413, {"error": f"Content-Length {self.headers.get('Content-Length')!r} (1..{NOTES_MAX_BYTES} bytes)"})
            try:
                body = json.loads(self.rfile.read(n))
                with lock:
                    cur = merge_notes(out_dir, m.group(1), body)
            except (ValueError, RecursionError, TypeError, AttributeError, KeyError) as e:   # every bad body is a 400
                return self._send(400, {"error": f"{type(e).__name__}: {e}"})
            self._send(200, {"saved": f"notes_{m.group(1)}.json", "entries": sum(len(v) for v in cur["notes"].values())})

        def do_POST(self):
            if not self._host_ok():
                return
            m = re.fullmatch(r"/handoff_([A-Za-z0-9_-]+)\.json", self.path.split("?")[0])
            try:
                n = int(self.headers.get("Content-Length") or 0)
            except ValueError:
                n = -1
            if not m:
                return self._send(404, {"error": "only /handoff_<name>.json accepts POST"})
            if not 0 < n <= 4096:
                return self._send(413, {"error": f"Content-Length {self.headers.get('Content-Length')!r} (1..4096 bytes)"})
            try:
                body = json.loads(self.rfile.read(n))
                with lock:
                    e = handoff(out_dir, m.group(1), body["layer"], body["region"], log=log)
            except (ValueError, RecursionError, TypeError, AttributeError, KeyError) as e:
                return self._send(400, {"error": f"{type(e).__name__}: {e}"})
            self._send(200, e)

    srv = http.server.ThreadingHTTPServer((host, int(port)), H)
    log(f"ANNOTVIEW_SERVE http://{host}:{srv.server_address[1]}/{PAGE_NAME} (notes saved into {os.path.abspath(out_dir)})")
    return srv


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="write <name>.json, labels_<name>.json, annotate.html and manifest.json")
    b.add_argument("--run-dir", required=True, help="the tree arm's out directory (sections/, thin/, home/)")
    b.add_argument("--tree-rows", required=True, help="tree/tree_<lam>_rows.npz of the chosen λ")
    b.add_argument("--hex", required=True, help="punkst hex file the run was built on")
    b.add_argument("--meta", required=True, help="the hex build's .json (dictionary)")
    b.add_argument("--seed-results", required=True, nargs="+", help="domain-seed results.tsv, seed 1 first")
    b.add_argument("--seed-models", required=True, nargs="+", help="the seeds' model.tsv, same order")
    b.add_argument("--fine-results", required=True)
    b.add_argument("--fine-model", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--name", required=True, help="letters, digits, _ and -")
    b.add_argument("--label", help="the dataset picker's text (default the name)")
    b.add_argument("--peel-rows")
    b.add_argument("--peel-beds")
    b.add_argument("--layer", dest="layers", action="append", default=[], metavar="NAME=ROWS[,BEDS]",
                   help="another region layer of the same hex build (repeatable; kept in the given order)")
    b.add_argument("--allu-order", help="a precomputed alluvial ordering (alluorder JSON) to list for the page")
    b.add_argument("--k-top", type=int, default=12)
    b.add_argument("--pitch", type=float, help="hex pitch in raw units (default: sampled from the hex rows)")
    from cartoagent_lite import profiles
    profiles.add_cli_arg(b)
    m = sub.add_parser("merge", help="merge a label file into labels_<name>.json")
    m.add_argument("--out", required=True)
    m.add_argument("--name", required=True)
    m.add_argument("--labels", required=True)
    m.add_argument("--pass", dest="pass_no", type=int, required=True)
    m.add_argument("--independent", action="store_true",
                   help="an independent check (saw none of the passes): kept under `checks`, the current label unchanged")
    o = sub.add_parser("order", help="check a precomputed alluvial ordering and list it for the page")
    o.add_argument("--out", required=True)
    o.add_argument("--name", required=True)
    o.add_argument("--file", required=True, help='{"layers": [...], "order": {layer: [region ids]}, "method": text}')
    s = sub.add_parser("serve", help="serve the page and save the page's notes into notes_<name>.json")
    s.add_argument("--out", required=True)
    s.add_argument("--port", type=int, default=8765)
    s.add_argument("--host", default="127.0.0.1", help="a loopback address (others refuse)")
    h = sub.add_parser("handoff", help="queue a region's outline for CartoScope (what the page's button does)")
    h.add_argument("--out", required=True)
    h.add_argument("--name", required=True)
    h.add_argument("--layer", required=True)
    h.add_argument("--region", type=int, required=True)
    d = sub.add_parser("handoff-done", help="record the bookmark URL saved for a queued region")
    d.add_argument("--out", required=True)
    d.add_argument("--name", required=True)
    d.add_argument("--id", required=True, help="<name>.<layer>.<region>, as in handoff_<name>.json")
    d.add_argument("--bookmark", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "build":
        extra = []
        for spec in a.layers:
            ln, eq, files = spec.partition("=")
            parts = files.split(",") if eq else []
            if not eq or not 1 <= len(parts) <= 2 or not all(parts):
                raise SystemExit(f"--layer {spec!r}: NAME=rows.npz or NAME=rows.npz,beds.tsv")
            extra.append((ln, *parts))
        build(a.run_dir, a.tree_rows, a.hex, a.meta, a.seed_results, a.seed_models, a.fine_results, a.fine_model, a.out, a.name,
              peel_rows=a.peel_rows, peel_beds=a.peel_beds, k_top=a.k_top, pitch=a.pitch, label=a.label, extra_layers=extra,
              allu_order=a.allu_order, profile=a.profile)
    elif a.cmd == "order":
        set_order(a.out, a.name, a.file)
    elif a.cmd == "handoff":
        print(json.dumps(handoff(a.out, a.name, a.layer, a.region)))
    elif a.cmd == "handoff-done":
        print(json.dumps(handoff_done(a.out, a.name, a.id, a.bookmark)))
    elif a.cmd == "merge":
        merge_labels(a.out, a.name, a.labels, a.pass_no, independent=a.independent)
    else:
        srv = serve(a.out, a.port, a.host)
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            srv.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
