# Provenance: cartoagent-lite (new file). Author: 2026-09-03, for a per-cell chondroclast check in
#   the original analysis.
"""percell_rois — turn per-cell analysis calls into CartoScope ROIs for manual verification, and merge
the verdicts back.

The loop (runbooks/percell_roi_verification.md): an analysis on segmented cells produces a GeoJSON
FeatureCollection (one feature per cell, its polygon fragments as a MultiPolygon, its calls and metrics as
properties) and a SHORT selection of cells that need a human eye (a dozen, never every cell: the interface
uploads one ROI per ~5 s and the reviewer's attention is the scarce resource). `build` writes the native
per-ROI JSON for those cells (titles encode the call), the browser staging file, and a verification sheet;
the user uploads with the cartoscope-roi-geojson skill (Put ROIs in), looks at each ROI at its bookmark, fills
the sheet; `merge` joins the verdicts back onto the analysis table by cell id.

Usage:
  python3 -m cartoagent_lite.percell_rois build --geojson percell_rois.geojson[.gz] --select selection.tsv \\
      --dataset <catalog-name> --outdir out/ --profile NAME|PATH [--sheet-cols a,b,c] [--group pv0904]
      # -> rois_native.json, per_roi/*.geojson, stage_rois.js, verification_sheet.tsv
      # the sheet's metric columns and class colours come from the profile (percell_rois.sheet_metric_cols / class_colors);
      # without a profile give --sheet-cols ('' for none), else the build refuses
  python3 -m cartoagent_lite.percell_rois merge --sheet verification_sheet.tsv --cells cells.tsv --out cells_verified.tsv

selection.tsv columns: cell, title, reason [, color]. Verdict vocabulary in the sheet: spillover | merged-cell | real-expression | mis-assigned | clean | unclear (free text allowed in `note`).
"""

import argparse
import csv
import gzip
import json
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartoagent_lite.catalogs import get_catalog
from cartoagent_lite.roi_convert import build_roi_json

# The sheet's structural columns (CONVENTION: the review loop's own fields). The analysis's metric columns copied between
# them (the growth-plate chondroclast check's call / envclass / ... / col10a1 / ocax / sept on the pup) are a dataset and
# analysis choice: the profile's percell_rois.sheet_metric_cols, or build(sheet_cols=...) / --sheet-cols; none -> refused
# (profiles.ProfileRequired). Class colours (title prefix -> colour) are the profile's percell_rois.class_colors; none ->
# UNMEASURED, every ROI the neutral FALLBACK_COLOR (cosmetic). (docs/profiles.md; user ruling 2026-10-27.)
SHEET_HEAD = ["title", "cell", "reason", "list_order"]
SHEET_TAIL = ["verdict", "note"]
VERDICTS = ("spillover", "merged-cell", "real-expression", "mis-assigned", "clean", "unclear")   # 2026-09-05: clean (reference cells) and mis-assigned (the outline is another cell type that passed the call) added
FALLBACK_COLOR = "#BBBBBB"
PROFILE_MODULE = "percell_rois"


def sheet_columns(sheet_cols=None, profile=None):
    """The verification sheet's columns: SHEET_HEAD + the metric columns + SHEET_TAIL. sheet_cols: explicit metric columns
    (a list, [] for none), else the profile's percell_rois.sheet_metric_cols; neither refuses (profiles.ProfileRequired)."""
    from cartoagent_lite import profiles
    if sheet_cols is None:
        sheet_cols = profiles.load(profile).get(PROFILE_MODULE, "sheet_metric_cols")
    if isinstance(sheet_cols, str) or not all(isinstance(c, str) and c for c in sheet_cols):
        raise ValueError(f"sheet metric columns: a list of column names, got {sheet_cols!r}")
    clash = sorted(set(sheet_cols) & set(SHEET_HEAD + SHEET_TAIL))
    if clash or len(set(sheet_cols)) != len(sheet_cols):
        raise ValueError(f"sheet metric columns {sheet_cols!r}: repeated, or a structural column {clash}")
    return SHEET_HEAD + list(sheet_cols) + SHEET_TAIL


def class_colors(profile=None):
    """{class prefix: colour} from the profile's percell_rois.class_colors; absent -> {} (UNMEASURED: every ROI takes
    FALLBACK_COLOR unless the selection names a colour; logged on stderr)."""
    from cartoagent_lite import profiles
    c = profiles.load(profile).get(PROFILE_MODULE, "class_colors", default=profiles.UNMEASURED)
    if profiles.is_unmeasured(c):
        print(f"percell_rois.class_colors UNMEASURED (no profile key): ROIs coloured {FALLBACK_COLOR} unless the selection "
              f"gives a colour", file=sys.stderr)
        return {}
    return dict(c)


def _open(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def _ring_area(ring):
    x = [p[0] for p in ring]; y = [p[1] for p in ring]; n = len(ring)
    return 0.5 * abs(sum(x[i] * y[(i + 1) % n] - x[(i + 1) % n] * y[i] for i in range(n)))


def largest_ring(feature):
    """The largest exterior ring of a (Multi)Polygon feature, closed (first vertex repeated)."""
    g = feature["geometry"]
    rings = [poly[0] for poly in g["coordinates"]] if g["type"] == "MultiPolygon" else [g["coordinates"][0]]
    ring = max(rings, key=_ring_area)
    return ring if ring[0] == ring[-1] else ring + [ring[0]]


def chain_by_neighbour(sel, feats):
    """Issue #22: within each class group (the title's prefix before the first '_', as the colour key), order the selection by
    greedy nearest-neighbour chaining on the outline centroids from the group's first cell; groups keep their first-appearance
    order; ties keep the selection order. Returns a new list."""
    def centroid(cell):
        ring = largest_ring(feats[cell]); xs = [p[0] for p in ring]; ys = [p[1] for p in ring]
        return sum(xs) / len(xs), sum(ys) / len(ys)
    groups = {}
    for i, s in enumerate(sel):
        groups.setdefault(s["title"].rsplit("/", 1)[-1].split("_")[0], []).append(i)
    out = []
    for members in groups.values():
        cen = {i: centroid(sel[i]["cell"]) for i in members}
        left = list(members); cur = left.pop(0); out.append(cur)
        while left:
            cx, cy = cen[cur]
            cur = min(left, key=lambda j: ((cen[j][0] - cx) ** 2 + (cen[j][1] - cy) ** 2, j)); left.remove(cur); out.append(cur)
    return [sel[i] for i in out]


def build(geojson_path, select_path, outdir, catalog_id, zoom, colors=None, group=None, order="abut", sheet_cols=None,
          profile=None):
    """group: optional name; every title becomes '<group>/<title>' (FR-004 convention — this CartoScope
    build has no ROI groups, the layer-list search box filtering on the prefix is the group).
    order: "abut" (issue #22) chains the ROIs of each class group by greedy nearest neighbour on their outline centroids,
    starting from the group's first selected cell (ties keep the selection order), so abutting or overlapping cells sit
    next to each other in CartoScope's ROI list (which has no on-map identity in Inspect mode, FR-018); "given" keeps
    the selection order. The upload order is the per_roi/ filename order and the sheet's list_order column.
    sheet_cols / profile: the sheet's metric columns (sheet_columns); colours: the profile's class_colors, then `colors`."""
    cols = sheet_columns(sheet_cols, profile)        # refuses before anything is read or written
    colors = dict(class_colors(profile), **(colors or {}))
    with _open(geojson_path) as fh:
        feats = {str(f["properties"]["cell"]): f for f in json.load(fh)["features"]}   # a numeric cell id in the GeoJSON matches the sheet's text (Codex review)
    with open(select_path, newline="") as fh:
        sel = list(csv.DictReader(fh, delimiter="\t"))
    for s in sel:
        s["cell"] = str(s["cell"]).strip()
    missing = [s["cell"] for s in sel if s["cell"] not in feats]
    if missing:
        raise KeyError(f"selection cells not in the GeoJSON: {missing}")
    cells = [s["cell"] for s in sel]
    dup = sorted({c for c in cells if cells.count(c) > 1})
    if dup:   # merge() keys verdicts by cell, so a cell selected twice would keep whichever review came last (Codex review)
        raise ValueError(f"selection cells must be unique (a cell reviewed under two titles has no single verdict): {dup}")
    if group:
        for s in sel:
            s["title"] = f"{group}/{s['title']}"
    titles = [s["title"] for s in sel]
    if len(set(titles)) != len(titles):
        raise ValueError("ROI titles must be unique")
    if order == "abut":
        sel = chain_by_neighbour(sel, feats)
    elif order != "given":
        raise ValueError(f"order must be 'abut' or 'given', not {order!r}")
    os.makedirs(outdir, exist_ok=True)
    rois, sheet = [], []
    for s in sel:
        f = feats[s["cell"]]; p = f["properties"]
        color = s.get("color") or colors.get(s["title"].rsplit("/", 1)[-1].split("_")[0], FALLBACK_COLOR)
        rois.append(build_roi_json(catalog_id, s["title"], largest_ring(f), color, zoom))
        row = {c: "" for c in cols}
        row.update({c: p.get(c, "") for c in cols if c in p})
        row.update(title=s["title"], cell=s["cell"], reason=s.get("reason", ""), list_order=len(sheet))
        sheet.append(row)
    with open(os.path.join(outdir, "rois_native.json"), "w") as fh:
        json.dump(rois, fh)
    per = os.path.join(outdir, "per_roi"); os.makedirs(per, exist_ok=True)     # one file per ROI: the group upload takes them all at once
    for stale in os.listdir(per):                                               # a rebuild into the same outdir must not leave last time's cells for the upload
        if stale.endswith(".geojson"): os.remove(os.path.join(per, stale))
    for i, r in enumerate(rois):
        with open(os.path.join(per, f"{i:02d}_{r['title'].replace('/', '_')}.geojson"), "w") as fh:
            json.dump(r, fh)
    with open(os.path.join(outdir, "stage_rois.js"), "w") as fh:
        fh.write("window._roiUploadData = " + json.dumps(rois) + ";")
    with open(os.path.join(outdir, "verification_sheet.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(sheet)
    return rois, sheet


def merge(sheet_path, cells_path, out_path):
    with open(sheet_path, newline="") as fh:
        verdicts = {r["cell"]: r for r in csv.DictReader(fh, delimiter="\t")}
    bad = {c: r["verdict"] for c, r in verdicts.items() if r["verdict"] and r["verdict"] not in VERDICTS}
    if bad:
        raise ValueError(f"verdicts outside the vocabulary {VERDICTS}: {bad}")
    with _open(cells_path) as fh:
        rd = csv.DictReader(fh, delimiter="\t"); rows = list(rd); cols = list(rd.fieldnames)
    for c in ("roi_title", "verdict", "note"):
        if c not in cols:
            cols.append(c)
    n = 0
    for r in rows:
        v = verdicts.get(r.get("cell", ""))
        r.setdefault("roi_title", ""); r.setdefault("verdict", ""); r.setdefault("note", "")
        if v:
            r["roi_title"], r["verdict"], r["note"] = v["title"], v["verdict"], v["note"]; n += 1
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)
    return n


def _selftest():
    import tempfile
    d = tempfile.mkdtemp()
    fc = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"cell": "c1", "call": "osteoclast-type", "envclass": "bone-embedded", "depth": 300},
         "geometry": {"type": "MultiPolygon", "coordinates": [[[[0, 0], [10, 0], [10, 10], [0, 10], [0, 0]]], [[[20, 20], [21, 20], [21, 21], [20, 20]]]]}},
        {"type": "Feature", "properties": {"cell": "c2", "call": "septoclast-like", "envclass": "mixed", "depth": 200},
         "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [5, 0], [5, 5], [0, 5]]]}}]}
    gj = os.path.join(d, "cells.geojson"); json.dump(fc, open(gj, "w"))
    sel = os.path.join(d, "sel.tsv"); open(sel, "w").write("cell\ttitle\treason\nc1\tOCB_spill_01\tmost matrix RNA\nc2\tSCL_hyp_01\tclean\n")
    rois, sheet = build(gj, sel, d, "cat-x", 18, profile="pup_xenium5k")
    assert [r["list_order"] for r in sheet] == [0, 1]
    assert [r["title"] for r in rois] == ["OCB_spill_01", "SCL_hyp_01"] and rois[0]["color"] == "#3399FF"
    assert rois[0]["geometry"]["geometry"]["coordinates"][0][0][0] == [0, 0] and len(rois[0]["geometry"]["geometry"]["coordinates"][0][0]) == 5  # largest ring, closed
    assert rois[1]["geometry"]["geometry"]["coordinates"][0][0][-1] == [0, 0]                                                            # ring closed by us
    assert sheet[0]["depth"] == 300 and sheet[0]["verdict"] == "" and os.path.exists(os.path.join(d, "stage_rois.js"))
    assert sorted(os.listdir(os.path.join(d, "per_roi"))) == ["00_OCB_spill_01.geojson", "01_SCL_hyp_01.geojson"]
    g, gsheet = build(gj, sel, os.path.join(d, "g"), "cat-x", 18, profile="pup_xenium5k", group="pv")
    assert [r["title"] for r in g] == ["pv/OCB_spill_01", "pv/SCL_hyp_01"] and g[0]["color"] == "#3399FF" and gsheet[0]["title"] == "pv/OCB_spill_01"
    assert sorted(os.listdir(os.path.join(d, "g", "per_roi"))) == ["00_pv_OCB_spill_01.geojson", "01_pv_SCL_hyp_01.geojson"]
    cells = os.path.join(d, "cells.tsv"); open(cells, "w").write("cell\tcall\nc1\tosteoclast-type\nc2\tseptoclast-like\nc3\tx\n")
    filled = os.path.join(d, "filled.tsv")
    with open(os.path.join(d, "verification_sheet.tsv")) as fh, open(filled, "w") as out:
        for i, line in enumerate(fh):
            out.write(line if i == 0 else line.rstrip("\n").rsplit("\t", 2)[0] + "\tspillover\tosteoblast next door\n")
    n = merge(filled, cells, os.path.join(d, "out.tsv")); assert n == 2
    rows = list(csv.DictReader(open(os.path.join(d, "out.tsv")), delimiter="\t"))
    assert rows[0]["verdict"] == "spillover" and rows[2]["verdict"] == "" and rows[1]["roi_title"] == "SCL_hyp_01"
    # issue #22: three cells of one class selected as a, b, c at x = 0, 100, 10 come out chained a, c, b; order="given" keeps a, b, c
    fc3 = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"cell": k}, "geometry": {"type": "Polygon", "coordinates": [[[x, 0], [x + 4, 0], [x + 4, 4], [x, 4], [x, 0]]]}}
        for k, x in (("a", 0), ("b", 100), ("c", 10))]}
    gj3 = os.path.join(d, "cells3.geojson"); json.dump(fc3, open(gj3, "w"))
    sel3 = os.path.join(d, "sel3.tsv"); open(sel3, "w").write("cell\ttitle\treason\na\tOCB_x_01\t\nb\tOCB_x_02\t\nc\tOCB_x_03\t\n")
    r3, s3 = build(gj3, sel3, os.path.join(d, "o3"), "cat-x", 18, profile="pup_xenium5k")
    assert [r["title"] for r in r3] == ["OCB_x_01", "OCB_x_03", "OCB_x_02"] and [x["list_order"] for x in s3] == [0, 1, 2], [r["title"] for r in r3]
    assert sorted(os.listdir(os.path.join(d, "o3", "per_roi"))) == ["00_OCB_x_01.geojson", "01_OCB_x_03.geojson", "02_OCB_x_02.geojson"]
    r3g, _ = build(gj3, sel3, os.path.join(d, "o3g"), "cat-x", 18, profile="pup_xenium5k", order="given")
    assert [r["title"] for r in r3g] == ["OCB_x_01", "OCB_x_02", "OCB_x_03"]
    # a rebuild into the same outdir with a shorter selection leaves no stale per_roi file (Codex review P2)
    sel1 = os.path.join(d, "sel1.tsv"); open(sel1, "w").write("cell\ttitle\treason\nc2\tSCL_hyp_01\tclean\n")
    build(gj, sel1, d, "cat-x", 18, profile="pup_xenium5k")
    assert sorted(os.listdir(os.path.join(d, "per_roi"))) == ["00_SCL_hyp_01.geojson"], os.listdir(os.path.join(d, "per_roi"))
    # a numeric cell id in the GeoJSON matches the sheet's text id; the same cell under two titles is refused (Codex review P2s)
    fcn = {"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"cell": 7}, "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [4, 0], [4, 4], [0, 4], [0, 0]]]}}]}
    gjn = os.path.join(d, "cells_num.geojson"); json.dump(fcn, open(gjn, "w"))
    seln = os.path.join(d, "seln.tsv"); open(seln, "w").write("cell\ttitle\treason\n7\tOCB_n_01\t\n")
    rn, sn = build(gjn, seln, os.path.join(d, "on"), "cat-x", 18, profile="pup_xenium5k"); assert [r["title"] for r in rn] == ["OCB_n_01"] and sn[0]["cell"] == "7", sn
    seld = os.path.join(d, "seld.tsv"); open(seld, "w").write("cell\ttitle\treason\nc1\tOCB_d_01\t\nc1\tOCB_d_02\t\n")
    try:
        build(gj, seld, os.path.join(d, "od"), "cat-x", 18, profile="pup_xenium5k"); raise AssertionError("a cell selected twice was accepted")
    except ValueError as e:
        assert "c1" in str(e), e
    print("percell_rois selftest OK")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="percell_rois", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build"); b.add_argument("--geojson", required=True); b.add_argument("--select", required=True)
    b.add_argument("--outdir", required=True); b.add_argument("--dataset"); b.add_argument("--catalogs")
    b.add_argument("--catalog-id"); b.add_argument("--zoom", type=int)
    b.add_argument("--group", help="group name -> title prefix '<group>/' (the layer-list search box is the group; keep it short)")
    b.add_argument("--order", choices=("abut", "given"), default="abut", help="ROI list order: abut = neighbour-chained within each class group (issue #22); given = the selection order")
    b.add_argument("--sheet-cols", help="comma-separated metric columns of the verification sheet ('' for none; default: "
                                        "the profile's percell_rois.sheet_metric_cols; neither -> refused)")
    from cartoagent_lite import profiles
    profiles.add_cli_arg(b)
    m = sub.add_parser("merge"); m.add_argument("--sheet", required=True); m.add_argument("--cells", required=True); m.add_argument("--out", required=True)
    sub.add_parser("selftest")
    a = ap.parse_args(argv)
    if a.cmd == "selftest":
        return _selftest()
    if a.cmd == "merge":
        print(f"{merge(a.sheet, a.cells, a.out)} verdicts merged -> {a.out}"); return
    if a.dataset:                       # catalogs.REQUIRED_FIELDS holds zoom: a registry entry always carries one
        cat = get_catalog(a.dataset, a.catalogs); cid, zoom = cat["catalog_id"], a.zoom or cat["zoom"]
    elif a.catalog_id:
        if not a.zoom:                  # no catalog to read it from: the pup catalog's 18 is not a default
            ap.error("--catalog-id needs --zoom (the catalog's pmtiles zoom)")
        cid, zoom = a.catalog_id, a.zoom
    else:
        ap.error("--dataset or --catalog-id required")
    sc = None if a.sheet_cols is None else [c for c in a.sheet_cols.split(",") if c]
    rois, sheet = build(a.geojson, a.select, a.outdir, cid, zoom, group=a.group, order=a.order, sheet_cols=sc,
                        profile=a.profile)
    print(f"{len(rois)} ROIs -> {a.outdir}/rois_native.json, per_roi/ ({len(rois)} files for the group upload), stage_rois.js, verification_sheet.tsv")


if __name__ == "__main__":
    main()
