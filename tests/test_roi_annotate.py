#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (roi_annotate.py reads the molecules with punkst). Transform:
#   author. The checks of the ROI reader and of the alias download are moved from tests/test_pmpoint_argv.py
#   (Phase-1, 2026-08-10), which pinned the pmpoint command lines and is gone. See PROVENANCE.tsv.
"""cartoagent_lite.roi_annotate: the molecules read with punkst, or with Python when no working punkst can be had,
the stops, the three table forms, the ROI reader, the alias download and the script. No network and no punkst: a
small shell script stands in for punkst, and the molecule file is a toy PMTiles archive written here.

Run: python3 tests/test_roi_annotate.py
"""

import contextlib
import gzip
import io
import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import pmtiles_toy as toy  # noqa: E402
from cartoagent_lite import conditional as cond  # noqa: E402
from cartoagent_lite import pmtiles_read  # noqa: E402
from cartoagent_lite import punkst_run as pr  # noqa: E402
from cartoagent_lite import roi_annotate as ra  # noqa: E402

DECODE = "demo-f8"
Z = 18
TILE = (Z, 131072, 131071)          # the tile whose south-west corner is x = 0, y = 0
STEP = pmtiles_read.tile_origin(Z, 0, 0)[2] / 4096

# (u, v) in tile units, gene, label of demo-f8 (None: no label), posterior
MOLECULES = [(100, 4000, "Gapdh", 3, 0.9), (120, 3990, "Gapdh", 3, 0.5), (200, 3900, "Actb", 3, 0.7),
             (300, 3800, "Col2a1", 7, 0.6), (350, 3850, "Runx2", None, None), (2000, 2000, "Ihh", 3, 0.8)]
# ROI A holds the first five molecules; ROI B holds Col2a1 and Runx2 too (it overlaps A)
ROI_A = [[0, 0], [15, 0], [15, 12], [0, 12], [0, 0]]
ROI_B = [[10, 5], [20, 5], [20, 12], [10, 12], [10, 5]]


def xy(u, v):
    ox, oy, _ = pmtiles_read.tile_origin(*TILE)
    return ox + STEP * u, oy - STEP * v


def write_archive(folder, mixed):
    """A genes_all.pmtiles with MOLECULES in one tile. mixed: the label is stored as a number or as the text NA
    (the kind of file whose label column punkst writes empty); else a molecule without a label has no label
    attribute."""
    feats = []
    for u, v, gene, k, p in MOLECULES:
        attrs = {"gene": gene, "count": 1}
        if k is not None:
            attrs[f"{DECODE}_K1"], attrs[f"{DECODE}_P1"] = k, ("float", p)
        elif mixed:
            attrs[f"{DECODE}_K1"] = "NA"
        feats.append({"type": 1, "close": False, "rings": [[(u, v)]], "attrs": attrs})
    fields = {"gene": "String", "count": "Number", f"{DECODE}_K1": "Mixed" if mixed else "Number",
              f"{DECODE}_P1": "Number"}
    os.makedirs(folder, exist_ok=True)
    toy.write_archive(os.path.join(folder, ra.GENES_ALL_FILE),
                      {TILE: toy.vector_tile([{"name": "genes_all_molecules", "features": feats}])},
                      metadata={"vector_layers": [{"id": "genes_all_molecules", "fields": fields}]})
    return folder


def write_rois(path):
    with open(path, "w") as f:
        json.dump({"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {"title": t}, "geometry": {"type": "Polygon", "coordinates": [ring]}}
            for t, ring in (("A", ROI_A), ("B", ROI_B))]}, f)
    return path


def punkst_rows(labels=True):
    """The table punkst writes for MOLECULES: `#x y gene count <decode>_K1 <decode>_P1`, -1 and 0 for a molecule
    without a label; labels=False: the label columns empty for every molecule (what punkst does on some files)."""
    lines = [f"#x\ty\tgene\tcount\t{DECODE}_K1\t{DECODE}_P1"]
    for u, v, gene, k, p in MOLECULES:
        x, y = xy(u, v)
        kp = "\t" if not labels else ("-1\t0" if k is None else f"{k}\t{p:.6f}")
        lines.append(f"{x:.3f}\t{y:.3f}\t{gene}\t1\t{kp}")
    return "\n".join(lines) + "\n"


def fake_punkst(folder, table, record, options="--zoom --coord-digits --prob-digits", old=False):
    """A stand-in for punkst: `export-pmtiles --help` lists `options`; a run appends its arguments to `record` and
    writes `table` to <--out>.tsv. The version check (punkst_run.keeps_labels) is not recorded; old: it gets the
    answer of a punkst older than v0.1.5 (the label of the first molecule empty)."""
    os.makedirs(folder, exist_ok=True)
    data = os.path.join(folder, "table.tsv")
    with open(data, "w") as f:
        f.write(table)
    path = os.path.join(folder, "punkst")
    with open(path, "w") as f:
        f.write("#!/bin/sh\n"
                'case "$*" in *--help*) echo "Options: --in --out --tile-size --extract-region-geojson '
                + options + '"; exit 0;; esac\n'
                'all="$*"\nout=""\n'
                'while [ $# -gt 0 ]; do if [ "$1" = "--out" ]; then out="$2"; fi; shift; done\n'
                'case "$all" in *punkst-label-probe*) printf "#x\\ty\\tgene\\tcount\\tprobe_K1\\tprobe_P1\\n'
                + '1\\t1\\tA\\t1\\t' + ("" if old else "3") + '\\t0.5\\n" > "$out.tsv"; exit 0;; esac\n'
                f'echo "$all" >> "{record}"\n'
                f'cp "{data}" "$out.tsv"\n: > "$out.index"\n')
    os.chmod(path, 0o755)
    return path


def read(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        return f.read()


def quiet(fn, *a, **k):
    said = []
    return fn(*a, say=said.append, **k), said


def check_punkst_table(tmp):
    """With labels stored as numbers the table is punkst's: its arguments name the region, three and six decimals,
    and no zoom when the deepest level is read; a name ending in .gz is packed."""
    base = write_archive(os.path.join(tmp, "numbers"), mixed=False)
    record = os.path.join(tmp, "p1.args")
    binary = fake_punkst(os.path.join(tmp, "p1"), punkst_rows(), record)
    cfg = {"catalog_id": "toy", "http_base": base}
    out = os.path.join(tmp, "p1.tsv.gz")
    res, said = quiet(ra.export_molecules, cfg, [(0, 0, 20, 20)], out, zoom=Z, decode_ids=[DECODE], punkst=binary,
                      work=os.path.join(tmp, "work"))
    assert res == {"reader": "punkst", "rows": len(MOLECULES)}, res
    assert read(out) == punkst_rows(), read(out)
    args = open(record).read().split()
    assert args[0] == "export-pmtiles" and "--extract-region-geojson" in args, args
    assert args[args.index("--in") + 1] == os.path.join(base, ra.GENES_ALL_FILE), args
    assert args[args.index("--coord-digits") + 1] == "3" and args[args.index("--prob-digits") + 1] == "6", args
    assert "--zoom" not in args, args
    assert not os.path.exists(os.path.join(tmp, "work")), "nothing is written into the working folder"
    assert any("with punkst" in s for s in said), said
    # an older punkst without the digit options is run without them
    record2 = os.path.join(tmp, "p1b.args")
    old = fake_punkst(os.path.join(tmp, "p1b"), punkst_rows(), record2, options="")
    res, _ = quiet(ra.export_molecules, cfg, [(0, 0, 20, 20)], os.path.join(tmp, "p1b.tsv"), decode_ids=[DECODE],
                   punkst=old)
    assert res["reader"] == "punkst" and "--coord-digits" not in open(record2).read(), res


def check_python_instead(tmp):
    """The molecules are read with Python, with one line that says why, only when no working punkst can be had:
    none on this machine and none to download, or a punkst that is older than v0.1.5. The table is the one punkst
    writes. A file whose labels are numbers and text is no reason: punkst reads it."""
    cfg = {"catalog_id": "toy", "http_base": os.path.join(tmp, "numbers")}
    cfg_mixed = {"catalog_id": "toy", "http_base": write_archive(os.path.join(tmp, "mixed"), mixed=True)}
    box = [(0, 0, 20, 20)]
    keep = pr.ensure

    def no_build(*a, **k):
        raise pr.PunkstError(pr.no_build_sentence(key=("linux", "riscv64")))

    pr.ensure = no_build
    try:
        out = os.path.join(tmp, "py.tsv")
        res, said = quiet(ra.export_molecules, cfg, box, out, decode_ids=[DECODE])
        res_mixed, _ = quiet(ra.export_molecules, cfg_mixed, box, os.path.join(tmp, "py-mixed.tsv.gz"))
    finally:
        pr.ensure = keep
    assert res == {"reader": "python", "rows": 5}, res          # Ihh lies outside the box
    line = [s for s in said if "with Python" in s]
    assert len(line) == 1 and "slower than punkst" in line[0] and "no punkst was found" in line[0] \
        and "has no build for Linux riscv64" in line[0], said
    want = punkst_rows().splitlines()[:-1]                      # the same header, molecules and values
    got = read(out).splitlines()
    assert got[0] == want[0] and len(got) == len(want), got
    for g, w in zip(got[1:], want[1:]):
        g, w = g.split("\t"), w.split("\t")
        assert g[:5] == w[:5] and float(g[5]) == float(w[5]), (g, w)
    assert res_mixed == {"reader": "python", "rows": 5}
    assert read(os.path.join(tmp, "py-mixed.tsv.gz")).splitlines()[5].split("\t")[2:] == ["Runx2", "1", "-1", "0"]

    # a punkst that is found is used, whatever the file: the labels are no reason to read with Python
    record = os.path.join(tmp, "py2.args")
    binary = fake_punkst(os.path.join(tmp, "py2"), punkst_rows(), record)
    res, said = quiet(ra.export_molecules, cfg_mixed, box, os.path.join(tmp, "py2.tsv"), punkst=binary)
    assert res["reader"] == "punkst" and os.path.exists(record) and not any("Python" in s for s in said), said

    # a punkst older than v0.1.5 cannot be used: Python, and the line names the fix
    record = os.path.join(tmp, "py3.args")
    old = fake_punkst(os.path.join(tmp, "py3"), punkst_rows(labels=False), record, old=True)
    res, said = quiet(ra.export_molecules, cfg, box, os.path.join(tmp, "py3.tsv"), punkst=old)
    assert res == {"reader": "python", "rows": 5} and not os.path.exists(record), res
    assert any("with Python" in s and "older than v0.1.5" in s for s in said), said


def check_stops(tmp):
    """One sentence for each stop: a wrong --punkst (not a reason to read with Python), a Dataset without the
    file, and, inside cartoagent (no download, no Python reading), no punkst."""
    cfg = {"catalog_id": "toy", "http_base": os.path.join(tmp, "numbers")}
    box = [(0, 0, 20, 20)]

    def stops(needle, config=cfg, **kw):
        out = os.path.join(tmp, "stop.tsv")
        try:
            quiet(ra.export_molecules, config, box, out, decode_ids=[DECODE], **kw)
        except ra.ExportError as e:
            assert needle in str(e), e
            return str(e)
        raise AssertionError(f"no stop with '{needle}'")

    keep = (pr.find, pr.ALLOW_DOWNLOAD)
    pr.find, pr.ALLOW_DOWNLOAD = (lambda *a, **k: None), False
    try:
        stops("cartoagent does not download punkst")
    finally:
        pr.find, pr.ALLOW_DOWNLOAD = keep
    stops("not an executable file", punkst=os.path.join(tmp, "no-such-punkst"))
    stops("", config={"catalog_id": "toy", "http_base": os.path.join(tmp, "nowhere")})


def check_three_table_forms(tmp):
    """punkst's table and the two forms of a table kept from earlier versions give the same counts."""
    rois = ra.load_roi_geojson(write_rois(os.path.join(tmp, "rois.geojson")))
    models = [{"model_id": "demo", "decode_id": DECODE}]
    forms = {}
    forms["punkst"] = os.path.join(tmp, "f.punkst.tsv")
    with open(forms["punkst"], "w") as f:
        f.write(punkst_rows())
    forms["python"] = os.path.join(tmp, "f.python.tsv")      # the form lite's own reader wrote until 2026-12-02
    with open(forms["python"], "w") as f:
        f.write(f"x\ty\tcount\t{DECODE}_K1\t{DECODE}_P1\tgene\n")
        for u, v, gene, k, p in MOLECULES:
            x, y = xy(u, v)
            f.write(f"{x:.3f}\t{y:.3f}\t1\t" + ("NA\t" if k is None else f"{k}\t{p:.6f}") + f"\t{gene}\n")
    forms["earlier"] = os.path.join(tmp, "f.earlier.tsv")
    with open(forms["earlier"], "w") as f:
        f.write(f"X\tY\tgene\tcount\t{DECODE}_K1\t{DECODE}_P1\n")
        for u, v, gene, k, p in MOLECULES:
            x, y = xy(u, v)
            f.write(f"{x:.3f}\t{y:.3f}\t{gene}\t1\t" + ("NA\tNA" if k is None else f"{k}\t{p:.6f}") + "\n")
    seen = {}
    for name, path in forms.items():
        with contextlib.redirect_stderr(io.StringIO()):
            res, genes = ra.assign_transcripts_to_rois(path, rois, models)
            counts, post, stats = cond.attribute_conditional(path, rois, DECODE)
        assert dict(genes["A"]) == {"Gapdh": 2, "Actb": 1, "Col2a1": 1, "Runx2": 1}, (name, genes["A"])
        assert dict(genes["B"]) == {}, (name, genes["B"])           # first match: A takes the shared molecules
        assert dict(res["demo"]["roi_factors"]["A"]) == {3: 3, 7: 1}, (name, res)
        assert abs(res["demo"]["roi_factor_posterior"]["A"][3] - 2.1) < 1e-5, (name, res)
        assert counts["A"] == {3: {"Gapdh": 2, "Actb": 1}, 7: {"Col2a1": 1}}, (name, counts)
        assert counts["B"] == {7: {"Col2a1": 1}}, (name, counts)     # each ROI on its own
        assert stats == {"n_rows": 6, "n_in_roi": 5, "n_unassigned": 1}, (name, stats)
        seen[name] = (counts, {r: dict(g) for r, g in genes.items()})
    assert seen["punkst"] == seen["python"] == seen["earlier"]
    # an empty table (no molecule in the region) is zero counts, not a traceback
    empty = os.path.join(tmp, "f.empty.tsv")
    open(empty, "w").close()
    with contextlib.redirect_stderr(io.StringIO()):
        res, genes = ra.assign_transcripts_to_rois(empty, rois, models)
        counts, _, stats = cond.attribute_conditional(empty, rois, DECODE, factor_ids=[3])
    assert dict(genes["A"]) == {} and counts == {"A": {3: {}}, "B": {3: {}}} and stats["n_rows"] == 0
    # a table without the model's columns still stops and names the columns it has
    try:
        with contextlib.redirect_stderr(io.StringIO()):
            ra.assign_transcripts_to_rois(forms["punkst"], rois, [{"model_id": "x", "decode_id": "other"}])
    except ValueError as e:
        assert f"{DECODE}_K1" in str(e), e
    else:
        raise AssertionError("a missing model column did not stop")


def check_script(tmp):
    """The script end to end on the toy Dataset: the table it writes, the note for --pmpoint-bin, and the same
    counts from conditional.py with a kept table."""
    catalogs = os.path.join(tmp, "catalogs.json")
    with open(catalogs, "w") as f:
        json.dump({"toy": {"catalog_id": "toy", "http_base": os.path.join(tmp, "mixed"), "zoom": Z,
                           "decode_ids": {"demo": {"decode_id": DECODE, "n_factors": 8}}}}, f)
    rois = os.path.join(tmp, "rois.geojson")
    out = os.path.join(tmp, "annot.tsv")
    argv = ["roi_annotate.py", "--roi-geojson", rois, "--dataset", "toy", "--factor-model", "demo", "--output", out,
            "--catalogs", catalogs, "--alias-dir", os.path.join(tmp, "aliases"), "--margin", "2",
            "--pmpoint-bin", "/no/such/pmpoint", "--work", os.path.join(tmp, "work2"), "--punkst",
            fake_punkst(os.path.join(tmp, "p7"), punkst_rows(), os.path.join(tmp, "p7.args"))]
    err = io.StringIO()
    saved = sys.argv
    sys.argv = argv
    try:
        with contextlib.redirect_stderr(err):
            ra.main()
    finally:
        sys.argv = saved
    assert "--pmpoint-bin is no longer used" in err.getvalue(), err.getvalue()
    rows = [line.split("\t") for line in open(out).read().splitlines()]
    assert rows[0][:6] == ["roi", "total_transcripts", "n_unique_genes", "top_factor", "top_factor_count",
                           "top_factor_pct"], rows[0]
    assert rows[1][:6] == ["A", "5", "4", "3", "3", "75.0"], rows[1]
    assert rows[1][6] == "F3=75.0% | F7=25.0%" and rows[1][7].startswith("Gapdh(2)"), rows[1]
    assert rows[2][:5] == ["B", "0", "0", "NA", "0"], rows[2]

    cache = os.path.join(tmp, "cond.tsv.gz")
    out2 = os.path.join(tmp, "cond.tsv")
    argv = ["--roi-geojson", rois, "--dataset", "toy", "--factor-model", "demo", "--output", out2, "--catalogs",
            catalogs, "--transcript-cache", cache, "--pmpoint-bin", "x", "--work", os.path.join(tmp, "work2"),
            "--punkst", os.path.join(tmp, "p7", "punkst")]
    for _ in range(2):                       # the second run reads the kept table
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            cond.main(argv)
        assert "--pmpoint-bin is no longer used" in err.getvalue(), err.getvalue()
        got = open(out2).read().splitlines()
        assert got[0] == "roi\tfactor_id\tgene\tcount\tposterior_sum", got[0]
        assert [line.split("\t")[:4] for line in got[1:]] == [
            ["A", "3", "Gapdh", "2"], ["A", "3", "Actb", "1"], ["A", "7", "Col2a1", "1"],
            ["B", "7", "Col2a1", "1"]], got
    assert "Using cached transcripts" in err.getvalue(), err.getvalue()
    meta = json.load(open(cache + ".meta.json"))
    assert meta["catalog_id"] == "toy" and meta["zoom"] == Z and meta["margin"] == cond.DEFAULT_MARGIN, meta
    assert not os.path.exists(os.path.join(tmp, "work2")), "no working folder is made when nothing is downloaded"


def check_alias_fallback_and_cache(tmp):
    """-alias-ai.tsv is not there, -alias.tsv is: the download falls back, and keeps the file outside the working
    directory. The download is a Python read (no curl)."""
    from cartoagent_lite import bookmark_file as bf
    asked = []

    def fetcher(url, start=None, length=None):
        asked.append(url)
        if url.endswith("-alias-ai.tsv"):
            raise bf.FetchError(f"{url} could not be read (HTTP 404).", url=url, status=404)
        return b"index\talias\n0\tNeuron\n"

    work, cache = os.path.join(tmp, "cwd"), os.path.join(tmp, "cache")
    os.makedirs(work)
    saved = (os.environ.get(ra.CACHE_ENV_VAR), os.getcwd())
    os.environ[ra.CACHE_ENV_VAR] = cache
    os.chdir(work)
    try:
        cfg = {"catalog_id": "cat-x", "http_base": "https://example.invalid/base"}
        with contextlib.redirect_stderr(io.StringIO()):
            path = ra.fetch_alias_ai(cfg, "t18-f48", fetcher=fetcher)
        assert path == os.path.join(cache, "aliases", "cat-x", "t18-f48-alias.tsv"), path
        assert asked == ["https://example.invalid/base/t18-f48-alias-ai.tsv",
                         "https://example.invalid/base/t18-f48-alias.tsv"], asked
        assert ra.load_alias_map(path) == {0: "Neuron"}
        assert os.listdir(work) == [], os.listdir(work)          # nothing written under the cwd
        assert not [f for f in os.listdir(os.path.dirname(path)) if f.endswith(".part")]
        assert ra.fetch_alias_ai(cfg, "t18-f48", fetcher=fetcher) == path and len(asked) == 2   # kept file reused
        # neither file is there: None, and no part file is left
        with contextlib.redirect_stderr(io.StringIO()):
            none = ra.fetch_alias_ai(cfg, "t18-f96", fetcher=lambda url: b"")
        assert none is None and not [f for f in os.listdir(os.path.dirname(path)) if f.endswith(".part")]
        # the CLI's former alias directory, data/<dataset>, is still searched first
        os.makedirs(os.path.join("data", "mycat"))
        with open(os.path.join("data", "mycat", "t18-f96-alias.tsv"), "w") as f:
            f.write("index\talias\n0\tLegacy\n")
        legacy = ra.fetch_alias_ai(cfg, "t18-f96", extra_dirs=[os.path.join("data", "mycat")], fetcher=fetcher)
        assert ra.load_alias_map(legacy) == {0: "Legacy"}, legacy
    finally:
        os.chdir(saved[1])
        if saved[0] is None:
            os.environ.pop(ra.CACHE_ENV_VAR, None)
        else:
            os.environ[ra.CACHE_ENV_VAR] = saved[0]


def check_roi_topology_guard(tmp):
    """Multi-part and holed geometries stop; they are not cut down to the first outer ring."""
    def _write(name, geom):
        path = os.path.join(tmp, name)
        with open(path, "w") as f:
            json.dump({"type": "FeatureCollection", "features": [
                {"type": "Feature", "properties": {"title": "T1"}, "geometry": geom},
            ]}, f)
        return path

    ring = [[0, 0], [4, 0], [4, 4], [0, 4], [0, 0]]
    hole = [[1, 1], [2, 1], [2, 2], [1, 2], [1, 1]]

    ok = ra.load_roi_geojson(_write("ok.geojson", {"type": "MultiPolygon", "coordinates": [[ring]]}))
    assert len(ok) == 1 and ok[0]["coords"] == ring

    for name, geom in [
        ("multi.geojson", {"type": "MultiPolygon", "coordinates": [[ring], [hole]]}),
        ("holed.geojson", {"type": "Polygon", "coordinates": [ring, hole]}),
    ]:
        try:
            ra.load_roi_geojson(_write(name, geom))
        except ValueError:
            pass
        else:
            raise AssertionError(f"{name}: unsupported topology must raise ValueError")


def check_untitled_and_duplicate_titles(tmp):
    """An untitled ROI gets a name outside CartoScope's own ROI<n> names, and two ROIs with one title are warned
    about: consumers that key on the title (conditional.py) merge them."""
    ring = [[0, 0], [4, 0], [4, 4], [0, 4], [0, 0]]
    geom = {"type": "Polygon", "coordinates": [ring]}
    path = os.path.join(tmp, "titles.geojson")
    with open(path, "w") as f:
        json.dump({"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {}, "geometry": geom},
            {"type": "Feature", "properties": {"title": "kept"}, "geometry": geom},
            {"type": "Feature", "properties": {"title": "twin"}, "geometry": geom},
            {"type": "Feature", "properties": {"title": "twin"}, "geometry": geom},
        ]}, f)
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        rois = ra.load_roi_geojson(path)
    titles = [r["title"] for r in rois]
    assert titles == ["ROI_untitled_0", "kept", "twin", "twin"], titles
    assert "duplicate ROI title" in err.getvalue(), err.getvalue()


def main():
    tmp = tempfile.mkdtemp(prefix="cartoagent_lite_roi_annotate_test_")
    saved = {k: os.environ.pop(k, None) for k in (pr.ENV, pr.OLD_ENV)}
    checks = [check_punkst_table, check_python_instead, check_stops, check_three_table_forms, check_script,
              check_alias_fallback_and_cache, check_roi_topology_guard, check_untitled_and_duplicate_titles]
    try:
        for check in checks:
            check(tmp)
            print(f"  ok: {check.__name__[6:]}")
    finally:
        for k, v in saved.items():
            if v is not None:
                os.environ[k] = v
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"PASS tests/test_roi_annotate.py ({len(checks)} checks)")


if __name__ == "__main__":
    main()
