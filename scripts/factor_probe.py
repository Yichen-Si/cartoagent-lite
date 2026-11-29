#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite factor-vetting review loop (user spec
#   2026-08-14: user draws an ROI in CartoScope and saves a probe bookmark;
#   the agentic layer reads it and computes the local factor/gene story).
#   Transform: author. numpy+matplotlib env (hex tables, point-in-polygon).
"""Local-interrogation probes: bookmark-saved ROIs -> per-ROI factor story.

Remote loop (all reads; the user's own UI-save is the only write):
  user draws ROI(s) in CartoScope -> saves bookmark named
    CARTOAGENT_LITE_REVIEW_PROBE_<model>-<fid>[_note]   e.g. ..._t18-f96-046_retina
  -> this script (chat-ping: --bookmark ID; session poll: --scan) guest-reads
  the geometry, computes per ROI:
    * full factor composition over hexes inside (mean posterior top-8 +
      argmax share) — what actually lives here
    * conditional gene decomposition for the TARGET factor (validated
      cartoagent_lite.conditional path, argmax attribution) — what the factor
      contributes here
  -> rewrites local/factor_vetting/probes/probe_results.tsv (a re-probed
  bookmark REPLACES its previous rows; + per-probe gene TSVs) and the review
  site renders a "Local probes" section on the card.

Probe results NEVER mutate agentic verdicts — they feed human review;
re-adjudication happens only on explicit user request.

Run:
  python3 scripts/factor_probe.py --scan
  python3 scripts/factor_probe.py \
    --bookmark <id> [--target t18-f96-046]
"""

import argparse
import hashlib
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402
from cartoagent_lite.appsync import list_bookmarks, get_bookmark, bookmark_to_geojson  # noqa: E402
from cartoagent_lite.catalogs import get_catalog, load_catalogs  # noqa: E402
from cartoagent_lite.domains import load_hex_table  # noqa: E402
from cartoagent_lite import conditional  # noqa: E402
from cartoagent_lite import profiles  # noqa: E402

PROBE_PREFIX = "CARTOAGENT_LITE_REVIEW_PROBE_"
PDIR = "local/factor_vetting/probes"
RESULTS = f"{PDIR}/probe_results.tsv"
TARGET_RE = re.compile(r"([A-Za-z0-9]+-f\d+)-(\d+)")
# partition/hierarchy ROI titles are dotted (DOM.X, DOM.X/D###, SUP.NAME) —
# the dot is load-bearing: a bare ^SUP would eat user probes named SUPRA...
BASE_TITLE_RE = re.compile(r"^(DOM|SUP)\.")


def parse_target(s):
    m = TARGET_RE.search(s or "")
    if not m:
        raise SystemExit(f"no <model>-<fid> target in {s!r} — name the probe "
                         f"bookmark {PROBE_PREFIX}t18-f96-046_note or pass --target")
    return m.group(1), int(m.group(2))


def resolve_catalog(catalog_id=None, catalogs_path=None, profile=None):
    """Resolve the registry catalog: by the bookmark's own catalogId when
    available (model ids collide across catalogs, so a hardcoded name can
    silently reconstruct from the wrong dataset's S3 base); for live/geojson
    probes that carry no id, the declared profile's factor_probe.fallback_catalog
    (pup: 't18'). No profile and no catalogId -> ProfileRequired, never a
    silent pup catalog (generalizable-gates sweep, docs/profiles.md)."""
    if catalog_id:
        for name, cfg in load_catalogs(catalogs_path).items():
            if cfg.get("catalog_id") == catalog_id:
                return cfg
        raise SystemExit(f"bookmark catalogId {catalog_id!r} matches no "
                         "registry catalog — add it to data/catalogs.json")
    fallback = profiles.load(profile).get("factor_probe", "fallback_catalog")
    print(f"no catalogId on this probe — assuming catalog '{fallback}'", file=sys.stderr)
    return get_catalog(fallback, catalogs_path)


def check_target(cfg, model, fid):
    if model not in cfg["decode_ids"]:
        raise SystemExit(f"model {model!r} not in catalog {cfg['catalog_id']} "
                         f"(has: {sorted(cfg['decode_ids'])})")
    n = cfg["decode_ids"][model].get("n_factors")
    if n and not 0 <= fid < n:
        raise SystemExit(f"factor {fid} out of range for {model} (0..{n - 1}) — "
                         "a probe for a nonexistent factor would render as "
                         "'factor absent here', which is a wrong finding")


def load_alias_map(model):
    path = f"local/domain_partition/{model}-alias.tsv"
    alias = {}
    if os.path.exists(path):
        with open(path) as fh:
            fh.readline()
            for line in fh:
                if line.strip():
                    i, a = line.rstrip("\n").split("\t")[:2]
                    alias[int(i)] = a
    return alias


_HEX_CACHE = {}


def hex_composition(model, rings, k_top=8, catalog_id=None, zoom=None):
    """Factor composition over hexes inside the ROI polygon(s). The ~745k-row
    hex table is cached per (catalog, model) — an N-ROI probe must not reload
    it N times, and a staged table exported from ANOTHER catalog must not be
    silently scored (registry model ids collide across catalogs). The export
    side stamps `{hex_tsv}.source` with its catalog_id (line 1) and export
    zoom (line 2, stamp v2 — verified when the registry zoom is known);
    legacy tables without the sidecar get a warning, not a refusal."""
    path = f"local/domain_partition/hex_{model}.tsv"
    key = (catalog_id, model)
    if key not in _HEX_CACHE:
        side = f"{path}.source"
        if catalog_id and os.path.exists(side):
            # line 1 is the catalog_id, line 2 (stamp v2) the export zoom. An
            # EMPTY stamp is an interrupted export: unverifiable like a
            # missing stamp, never a silent pass (the previous `stamped and`
            # guard skipped the raise AND the warning for an empty file).
            lines = open(side).read().splitlines()
            stamped = lines[0].strip() if lines else ""
            stamped_zoom = lines[1].strip() if len(lines) > 1 else ""
            if not stamped:
                print(f"  note: {path} has an EMPTY .source stamp "
                      f"(interrupted export?) — cannot verify it came from "
                      f"{catalog_id!r}", file=sys.stderr)
            elif stamped != catalog_id:
                raise SystemExit(f"{path} was exported from catalog "
                                 f"{stamped!r} but this probe resolves to "
                                 f"{catalog_id!r} — re-export the hex table")
            elif stamped_zoom and zoom is not None \
                    and stamped_zoom != str(zoom):
                # same staleness class the export side refuses: a lattice
                # exported at another zoom is a different hex grid, and
                # compositions over it are quietly wrong
                raise SystemExit(f"{path} was exported at zoom {stamped_zoom} "
                                 f"but catalog {catalog_id!r} expects zoom "
                                 f"{zoom} — re-export the hex table")
        elif catalog_id:
            print(f"  note: {path} has no .source stamp — cannot verify it "
                  f"came from {catalog_id!r}", file=sys.stderr)
        _HEX_CACHE[key] = load_hex_table(path)
    xy, P, factor_ids, top = _HEX_CACHE[key]
    inside = np.zeros(len(xy), bool)
    for ring in rings:
        r = np.asarray(ring, float)
        bb = (xy[:, 0] >= r[:, 0].min()) & (xy[:, 0] <= r[:, 0].max()) \
            & (xy[:, 1] >= r[:, 1].min()) & (xy[:, 1] <= r[:, 1].max())
        if bb.any():
            inside[np.where(bb)[0][MplPath(r).contains_points(xy[bb])]] = True
    n = int(inside.sum())
    if not n:
        return 0, []
    mp = P[inside].mean(0)
    am = np.bincount(top[inside], minlength=P.shape[1]) / n
    order = np.argsort(-mp)[:k_top]
    return n, [(int(factor_ids[c]), float(mp[c]), float(am[c])) for c in order]


def process(bookmark_id, target=None, note="", catalogs_path=None, profile=None):
    """Remote path: probe rides a user-saved bookmark."""
    bm = get_bookmark(bookmark_id)
    title = bm.get("title", "")
    gj = bookmark_to_geojson(bm)
    # same refusal the appsync CLI makes: fewer features than roi assets is
    # lost geometry, and a probe over a silently truncated ROI set reads as a
    # measurement of ROIs it never saw (the library converter only warns)
    n_roi = sum(1 for a in (bm.get("assets") or [])
                if a.get("assetType") == "roi")
    if len(gj["features"]) < n_roi:
        raise SystemExit(
            f"kept {len(gj['features'])}/{n_roi} roi asset(s) of bookmark "
            f"{bookmark_id} — refusing to probe a partially lost ROI set; "
            "re-capture per docs/appsync_findings.md")
    model, fid = parse_target(target or title)
    cfg = resolve_catalog((bm.get("dataset") or {}).get("catalogId"),
                          catalogs_path, profile)
    return compute(gj, model, fid, probe_id=bookmark_id, title=title, note=note,
                   cfg=cfg)


def _probe_features(gj):
    """Normalize titles and strip the partition/hierarchy base ROIs. Lives in
    the shared compute path: a LIVE session fiber-reads the same 350 base
    MultiPolygons the bookmark path carries, and the ROI loader rejects
    multi-part geometry — both entries need the same filter."""
    for i, f in enumerate(gj["features"]):  # loader keys on properties.title
        t = (f["properties"].get("title") or f["properties"].get("name")
             or f"PROBE{i + 1}")
        f["properties"]["title"] = t
        f["properties"]["name"] = t
    probe_feats, skipped = [], []
    for f in gj["features"]:
        (skipped if BASE_TITLE_RE.match(f["properties"]["title"])
         else probe_feats).append(f)
    skipped = [f["properties"]["title"] for f in skipped]
    if skipped:
        preview = ", ".join(skipped[:4]) + ("…" if len(skipped) > 4 else "")
        print(f"  ignoring {len(skipped)} partition/hierarchy ROI(s) riding "
              f"the session ({preview})", file=sys.stderr)
    # a LOSS truncates; a duplicate silently BLENDS — conditional.py keys gene
    # counts on title, so same-titled ROIs merge into one bucket and each
    # probe row's gene list becomes the mix of both geometries. Checked HERE,
    # post-strip, so it guards both entries (bookmark and live --geojson) and
    # never counts the ~350 DOM./SUP. base ROIs a doubled partition upload
    # would duplicate — those never reach compute.
    counts = {}
    for f in probe_feats:
        t = f["properties"]["title"]
        counts[t] = counts.get(t, 0) + 1
    dups = sorted(t for t, n in counts.items() if n > 1)
    if dups:
        raise SystemExit(f"duplicate probe ROI title(s) {dups} — rename them "
                         "before probing")
    return {"type": "FeatureCollection", "features": probe_feats}


def compute(gj, model, fid, probe_id, title="", note="", cfg=None, profile=None):
    """Shared compute half — also the live-mode entry (fiber-read GeoJSON)."""
    os.makedirs(PDIR, exist_ok=True)
    gj = _probe_features(gj)
    feats = [f for f in gj["features"]]
    if not feats:
        raise SystemExit(f"probe {probe_id} carries no ROI geometry (after "
                         "dropping partition/hierarchy base ROIs)")
    print(f"probe {title or probe_id}: target {model}-{fid:03d}, "
          f"{len(feats)} ROI(s)", file=sys.stderr)

    gj_path = f"{PDIR}/{probe_id}.geojson"
    json.dump(gj, open(gj_path, "w"))
    alias = load_alias_map(model)
    if cfg is None:
        cfg = resolve_catalog(profile=profile)
    check_target(cfg, model, fid)
    decode_id = cfg["decode_ids"][model]["decode_id"]

    # conditional gene decomposition (all factors; we slice the target), all
    # ROIs at once — rows are (roi, factor_id, gene, count, posterior_sum).
    # The transcript cache is keyed on the GEOMETRY (titles + coordinates) +
    # decode layer + catalog, never the bookmark id alone: bookmarks are
    # mutable, and an edited ROI re-scored against stale cached transcripts is
    # a silent wrong result (parity_conditional.py documents the same trap).
    # Styling (color etc.) is excluded so a cosmetic re-save reuses the cache.
    geom_key = json.dumps(
        [(f["properties"]["title"], f["geometry"]) for f in feats],
        sort_keys=True)
    digest = hashlib.sha256(
        (geom_key + decode_id + cfg.get("catalog_id", "")).encode()
    ).hexdigest()[:16]
    cache = f"{PDIR}/{probe_id}_tx_{digest}.tsv"
    counts, posteriors, stats, rois = conditional.reconstruct(
        gj_path, cfg, decode_id, transcript_cache=cache)
    # reap superseded caches for this probe: a transcript dump can be GBs and
    # every ROI edit would otherwise strand one forever under gitignored local/
    import glob as _glob
    for old in _glob.glob(f"{PDIR}/{probe_id}_tx_*.tsv"):
        if old != cache:
            os.unlink(old)
    rows = list(conditional.conditional_rows(counts, posteriors))

    out_rows = []
    for f in feats:
        roi_title = f["properties"]["title"]
        geom = f["geometry"]
        rings = ([np.asarray(geom["coordinates"][0], float)]
                 if geom["type"] == "Polygon"
                 else [np.asarray(poly[0], float) for poly in geom["coordinates"]])
        n_hex, comp = hex_composition(model, rings,
                                      catalog_id=cfg.get("catalog_id"),
                                      zoom=cfg.get("zoom"))
        comp_s = "|".join(f"F{i}:{mp:.3f}:{am:.2f}" for i, mp, am in comp)
        target_rank = next((r + 1 for r, (i, _, _) in enumerate(comp) if i == fid),
                           0)
        gene_rows = sorted(((g, c) for roi, fi, g, c, _ in rows
                            if roi == roi_title and int(fi) == fid and g),
                           key=lambda gc: -gc[1])
        genes = ",".join(f"{g}:{int(c)}" for g, c in gene_rows[:20])
        gpath = f"{PDIR}/{probe_id}_{re.sub(r'[^A-Za-z0-9_-]', '_', roi_title)}.tsv"
        with open(gpath, "w") as fh:
            fh.write("gene\tcount\n")
            for g, c in gene_rows:
                fh.write(f"{g}\t{int(c)}\n")
        out_rows.append({
            "bookmark": probe_id, "probe_title": title, "target": f"{model}-{fid:03d}",
            "roi": roi_title, "n_hex": n_hex,
            "target_rank_in_roi": target_rank, "composition": comp_s,
            "target_genes_top20": genes, "note": note,
            "alias_hint": alias.get(fid, ""),
        })

    hdr = ["bookmark", "probe_title", "target", "roi", "n_hex",
           "target_rank_in_roi", "composition", "target_genes_top20",
           "note", "alias_hint"]
    # REPLACE this bookmark's previous rows instead of appending beside them:
    # edited bookmarks legitimately re-probe (composite seen key), and the
    # review site renders every row it finds for a target — stale revisions,
    # rows for ROIs since deleted from the bookmark, and failure-rerun
    # duplicates would sit next to fresh rows with nothing to tell them
    # apart. Atomic (tmp + rename): a crash mid-write must not lose the
    # results of every other probe.
    prev = []
    if os.path.exists(RESULTS):
        with open(RESULTS) as fh:
            fh.readline()
            prev = [ln for ln in fh.read().splitlines() if ln.strip()]
    kept = [ln for ln in prev if ln.split("\t", 1)[0] != str(probe_id)]
    # ponytail: pid-suffixed tmp stops two concurrent probes corrupting each
    # other's tmp; the read-modify-write itself is still last-writer-wins —
    # add a lock if concurrent --scan + --bookmark runs become routine
    tmp = f"{RESULTS}.tmp.{os.getpid()}"
    try:
        with open(tmp, "w") as fh:
            fh.write("\t".join(hdr) + "\n")
            for ln in kept:
                fh.write(ln + "\n")
            for r in out_rows:
                fh.write("\t".join(re.sub(r"[\t\r\n]+", " ", str(r[h]))
                                   for h in hdr) + "\n")
        os.replace(tmp, RESULTS)
    finally:
        if os.path.exists(tmp):  # crashed before the rename: no litter
            os.unlink(tmp)
    n_replaced = len(prev) - len(kept)
    print(f"WROTE {len(out_rows)} probe row(s) -> {RESULTS}"
          + (f" (replaced {n_replaced} stale row(s) of this bookmark)"
             if n_replaced else ""))
    for r in out_rows:
        print(f'  {r["roi"]}: {r["n_hex"]} hex, target rank '
              f'{r["target_rank_in_roi"] or "absent from top-8"}; '
              f'genes {r["target_genes_top20"][:90]}')
    return out_rows


def scan(catalogs_path=None, profile=None):
    os.makedirs(PDIR, exist_ok=True)
    seen_path = f"{PDIR}/seen.txt"
    failed_path = f"{PDIR}/failed.tsv"
    seen = (set(open(seen_path).read().splitlines())
            if os.path.exists(seen_path) else set())
    # Legacy bare-id entries (pre-composite-key) are DROPPED, not migrated:
    # stamping them with the current updatedAt would assert the current
    # revision was already probed, silently suppressing any edit made since
    # the last legacy scan — the exact failure the composite key ends. A
    # dropped id just re-probes once: cheap (the transcript cache is
    # geometry-keyed) and clean (compute() replaces that bookmark's rows).
    seen = {s for s in seen if "\t" in s}

    def key(i):
        # id + updatedAt: an edited-and-resaved bookmark must count as fresh
        return f"{i['id']}\t{i.get('updatedAt', '')}"

    items = list_bookmarks(title_prefix=PROBE_PREFIX)
    fresh = [i for i in items if key(i) not in seen]
    print(f"scan: {len(items)} probe bookmark(s), {len(fresh)} new")
    n_ok = n_fail = 0
    for i in fresh:
        # SystemExit is NOT an Exception subclass, and every guard in the probe
        # path raises it — both must be caught or one bad probe wedges the scan
        try:
            process(i["id"], catalogs_path=catalogs_path, profile=profile)
        except (Exception, SystemExit) as e:
            n_fail += 1
            print(f"  FAILED {i.get('title', i['id'])}: {e}", file=sys.stderr)
            new_file = not os.path.exists(failed_path)
            with open(failed_path, "a") as fh:
                if new_file:
                    fh.write("bookmark\tupdatedAt\ttitle\terror\n")
                fh.write("\t".join(re.sub(r"[\t\r\n]+", " ", str(x))
                                   for x in (i["id"], i.get("updatedAt", ""),
                                             i.get("title", ""), e)) + "\n")
            continue
        n_ok += 1
        seen.add(key(i))
        # checkpoint after every success: a later hard failure must not
        # forget probes whose rows are already in RESULTS (they would
        # re-probe and rewrite for nothing on the next scan)
        open(seen_path, "w").write("\n".join(sorted(seen)))
    print(f"scan: {n_ok} processed, {n_fail} failed"
          + (f" (see {failed_path})" if n_fail else ""))
    if n_fail:
        raise SystemExit(1)
    return fresh


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--bookmark")
    ap.add_argument("--geojson", help="live-mode probe: ROI GeoJSON path (needs --target)")
    ap.add_argument("--target", help="override <model>-<fid> when the title lacks it")
    ap.add_argument("--note", default="")
    ap.add_argument("--catalogs", help="registry override path "
                    "(DESIGN §3 resolution order; default env/repo registry)")
    profiles.add_cli_arg(ap)
    args = ap.parse_args(argv)
    if args.scan:
        scan(catalogs_path=args.catalogs, profile=args.profile)
    elif args.bookmark:
        process(args.bookmark, args.target, args.note,
                catalogs_path=args.catalogs, profile=args.profile)
    elif args.geojson:
        model, fid = parse_target(args.target)
        gj = json.load(open(args.geojson))
        pid = os.path.splitext(os.path.basename(args.geojson))[0]
        # live mode carries no bookmark catalogId, but the registry override
        # must still be honoured — without cfg here, compute() falls back to
        # the DEFAULT registry and --catalogs is silently ignored
        compute(gj, model, fid, probe_id=pid, title=pid, note=args.note,
                cfg=resolve_catalog(None, args.catalogs, args.profile))
    else:
        raise SystemExit("need --scan, --bookmark ID, or --geojson PATH --target")


if __name__ == "__main__":
    main()
