# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). Transform: author. Offline.
"""Shared by the region tests (not a test itself): the toy Catalog folder, a made-up molecule table in punkst's
export layout (two dense patches of the target factors over background and noise), and a stand-in for punkst that
answers export-pmtiles (rows of the toy table inside the region or box), draw-pixel-factors and draw-pixel-features
(a plain PNG of the right size), de-chisq (the top gene of each label; with two count tables the genes whose share
differs), conditional-de-region-pixel and multi-conditional-de-pixel (made-up tables in punkst's layout) and
`<sub-command> --help` (exit 0 for these six, as punkst does), so no test needs punkst or the network. An export of a
file whose name holds `cells` reads the table named by FAKE_PUNKST_CELLS when that is set (a cell model's file of
cells). toy_multi writes a toy Multi-sample dataset: a multi-catalog.yaml and one Catalog folder per Sample."""

import os
import stat
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
TOY = os.path.join(TESTS_DIR, "fixtures", "regions", "toy")
ADDR = "s3://example-bucket/toy-regions/catalog.yaml"
DECODE = "toyR-pixel"
HEADER = ["#x", "y", "gene", "count", "cell_id"] + [f"{DECODE}_{c}{i}" for c in "KP" for i in (1, 2, 3)]
PATCHES = ((110.0, 110.0, 40.0, 1, 3000), (290.0, 200.0, 28.0, 3, 1500))   # cx, cy, r, label, molecules


def molecules(seed=7):
    """Rows (lists of text) of the toy export: background label 0 over 400 x 300 µm, two patches (label 1 at
    (110, 110) r 40, label 3 at (290, 200) r 28), 60 unlabelled molecules (gene GX only unlabelled)."""
    import numpy as np
    rng = np.random.default_rng(seed)
    rows = []

    def add(x, y, gene, k, p):
        ks = [k, (k + 2) % 4, (k + 1) % 4]
        rows.append([f"{x:.2f}", f"{y:.2f}", gene, "1", "UNASSIGNED"] + [str(v) for v in ks]
                    + [f"{v:.4f}" for v in p])
    n = 12000
    xs, ys = rng.uniform(0, 400, n), rng.uniform(0, 300, n)
    genes = rng.choice(["G0a", "G0b", "G2a"], n, p=[0.45, 0.45, 0.1])
    for x, y, g in zip(xs, ys, genes):
        add(x, y, g, 2 if g == "G2a" else 0, (0.8, 0.15, 0.05))
    for cx, cy, r, k, m in PATCHES:
        t, d = rng.uniform(0, 2 * np.pi, m), r * np.sqrt(rng.uniform(0, 1, m))
        gs = rng.choice(["G1a", "G1b"] if k == 1 else ["G3a", "G1b"], m, p=[0.6, 0.4])
        for x, y, g in zip(cx + d * np.cos(t), cy + d * np.sin(t), gs):
            add(x, y, g, k, (0.85, 0.1, 0.05))
    for x, y in zip(rng.uniform(0, 400, 60), rng.uniform(0, 300, 60)):
        rows.append([f"{x:.2f}", f"{y:.2f}", "GX" if x < 200 else "G2a", "1", "UNASSIGNED"] + [""] * 6)
    return rows


def write_molecules(path, seed=7):
    with open(path, "w") as fh:
        fh.write("\t".join(HEADER) + "\n")
        for r in molecules(seed):
            fh.write("\t".join(r) + "\n")
    return path


STAND_IN = r'''#!{python}
"""A stand-in for punkst in tests: export-pmtiles, draw-pixel-factors, draw-pixel-features, de-chisq."""
import json, os, sys
sys.path.insert(0, {repo!r})
args = sys.argv[1:]
if "--help" in args:      # the sub-command check of punkst_run.require; not written to the log
    known = ("export-pmtiles", "draw-pixel-factors", "draw-pixel-features", "de-chisq",
             "conditional-de-region-pixel", "multi-conditional-de-pixel")
    lacks = os.environ.get("FAKE_PUNKST_LACKS", "").split(",")
    sys.exit(0 if args[0] in known and args[0] not in lacks else 1)
if any(a.endswith("punkst-label-probe.pmtiles") for a in args):
    # the version check of punkst_run.require (keeps_labels); not written to the log. FAKE_PUNKST_OLD=1: the
    # answer of a punkst older than v0.1.5
    with open(args[args.index("--out") + 1] + ".tsv", "w") as fh:
        fh.write("#x\ty\tgene\tcount\tprobe_K1\tprobe_P1\n1.00\t1.00\tA\t1\t%s\t0.5\n"
                 % ("" if os.environ.get("FAKE_PUNKST_OLD") else "3"))
    sys.exit(0)
log = os.environ.get("FAKE_PUNKST_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(" ".join(args) + "\n")


def opt(name, default=None):
    return args[args.index(name) + 1] if name in args else default


cmd = args[0] if args else ""
if cmd == "export-pmtiles":
    import numpy as np
    from matplotlib.path import Path as MplPath
    from cartoagent_lite.regions import rings_of
    src = os.environ["FAKE_PUNKST_SOURCE"]
    if "cells" in os.path.basename(opt("--in") or "") and os.environ.get("FAKE_PUNKST_CELLS"):
        src = os.environ["FAKE_PUNKST_CELLS"]          # a cell model's file of cells: its own table
    lines = open(src).read().splitlines()
    hdr, rows = lines[0], lines[1:]
    xy = np.array([[float(v) for v in r.split("\t")[:2]] for r in rows])
    keep = np.ones(len(rows), dtype=bool)
    if "--xmin" in args:
        x0, x1, y0, y1 = (float(opt(k)) for k in ("--xmin", "--xmax", "--ymin", "--ymax"))
        keep &= (xy[:, 0] >= x0) & (xy[:, 0] <= x1) & (xy[:, 1] >= y0) & (xy[:, 1] <= y1)
    geo = opt("--extract-region-geojson")
    if geo:
        doc = json.load(open(geo))
        feats = doc.get("features") if isinstance(doc, dict) and doc.get("type") == "FeatureCollection" else [doc]
        inside = np.zeros(len(rows), dtype=bool)
        for f in feats:
            g = f.get("geometry", f)
            g = g.get("geometry", g) if g.get("type") == "Feature" else g
            for r in rings_of(g):
                inside |= MplPath(r).contains_points(xy)
        keep &= inside
    out = opt("--out")
    with open(out + ".tsv", "w") as fh:
        fh.write("\n".join([hdr] + [r for r, k in zip(rows, keep) if k]) + "\n")
    open(out + ".index", "w").close()
elif cmd == "draw-pixel-factors":
    from PIL import Image
    s = float(opt("--scale"))
    w = max(1, int(round((float(opt("--xmax")) - float(opt("--xmin"))) / s)))
    h = max(1, int(round((float(opt("--ymax")) - float(opt("--ymin"))) / s)))
    img = Image.new("RGB", (w, h), (90, 90, 90))
    if "--channel-list" in args:
        img = Image.new("RGB", (w, h), (0, 0, 0))
        for i in range(w // 4, w // 2):
            for j in range(h // 4, h // 2):
                img.putpixel((i, j), (255, 255, 0))
    img.save(opt("--out"))
elif cmd == "draw-pixel-features":
    from PIL import Image
    s = float(opt("--scale"))
    w = max(1, int(round((float(opt("--xmax")) - float(opt("--xmin"))) / s)))
    h = max(1, int(round((float(opt("--ymax")) - float(opt("--ymin"))) / s)))
    img = Image.new("RGB", (w, h), (30, 30, 30) if "--density-background" in args else (0, 0, 0))
    for i in range(w // 2, 3 * w // 4):
        for j in range(h // 2, 3 * h // 4):
            img.putpixel((i, j), (230, 159, 0))
    img.save(opt("--out"))
elif cmd == "de-chisq":
    out = opt("--out")
    if os.environ.get("FAKE_DECHISQ_EMPTY"):
        open(out, "w").close()
        sys.exit(0)
    second = args[args.index("--input") + 2]
    if not second.startswith("--"):        # two count tables: per label, the gene with the largest ratio A / B
        a, b = ([l.split("\t") for l in open(f).read().splitlines()] for f in (opt("--input"), second))
        with open(out, "w") as fh:
            fh.write("gene\tfactor\tChi2\tpval\tFoldChange\tgene_total\tlog10pval\tCount1\tCount2\n")
            for j, k in enumerate(a[0][1:]):
                ta = sum(float(r[1 + j]) for r in a[1:]) or 1.0
                tb = sum(float(r[1 + j]) for r in b[1:]) or 1.0
                for ra, rb in zip(a[1:], b[1:]):
                    ca, cb = float(ra[1 + j]), float(rb[1 + j])
                    fc = ((ca + 0.5) / ta) / ((cb + 0.5) / tb)
                    if ca + cb >= float(opt("--min-count")) and (fc >= float(opt("--min-fc"))
                                                                 or fc <= 1 / float(opt("--min-fc"))):
                        fh.write(f"{ra[0]}\t{k}\t{10 * abs(ca - cb):.4f}\t\t{fc:.4f}\t{ca + cb:.4f}\t"
                                 f"{abs(ca - cb) / 10:.4f}\t{ca:.4f}\t{cb:.4f}\n")
        sys.exit(0)
    lines = open(opt("--input")).read().splitlines()
    labels = lines[0].split("\t")[1:]
    rows = [l.split("\t") for l in lines[1:]]
    with open(out, "w") as fh:
        fh.write("gene\tfactor\tChi2\tpval\tFoldChange\tgene_total\tlog10pval\n")
        for j, k in enumerate(labels):
            best = max(rows, key=lambda r: float(r[1 + j]) / max(1e-9, sum(float(v) for v in r[1:])))
            tot = sum(float(v) for v in best[1:])
            if float(best[1 + j]) > 0:
                fh.write(f"{best[0]}\t{k}\t100.0\t1e-20\t8.0\t{tot}\t20.0\n")
elif cmd == "conditional-de-region-pixel":
    # made-up tables in punkst's layout: factor 0 has enough grid units in both regions, factor 1 too few in B
    out, a, b = opt("--out"), opt("--region-label-neg"), opt("--region-label-pos")
    for f in (opt("--region-neg"), opt("--region-pos"), opt("--features")):
        assert os.path.isfile(f), f
    genes = open(opt("--features")).read().split()
    with open(f"{out}.{a}_vs_{b}.tsv", "w") as fh:
        fh.write("Slice\tFeature\tBeta\tlog10p\tPi0\tPi1\tTotalCount\tBeta_deconv\tFC_deconv\tlog10p_deconv\n")
        for i, g in enumerate(genes):
            beta = (i - len(genes) / 2) * 0.5
            fh.write(f"0\t{g}\t{beta:.4e}\t{abs(beta) * 4:.4f}\t0.1\t0.2\t{100 + i}\t0\t0\t-1.0000\n")
            fh.write(f"1\t{g}\t{-beta:.4e}\t{abs(beta) * 2:.4f}\t0.2\t0.1\t{50 + i}\t0\t0\t-1.0000\n")
    with open(f"{out}.{a}_vs_{b}.da.tsv", "w") as fh:
        fh.write("Slice\tCount0\tCount1\tFC\tChi2\tlog10p\n0\t900.0\t300.0\t0.5\t50.0\t12.0\n"
                 "1\t100.0\t40.0\t2.0\t20.0\t5.0\n")
    with open(f"{out}.nobs.tsv", "w") as fh:
        fh.write(f"Slice\tData\tnUnits\tTotalCount\n0\t{a}\t40\t900.0\n0\t{b}\t25\t300.0\n"
                 f"1\t{a}\t12\t100.0\n1\t{b}\t3\t40.0\n")
    with open(f"{out}.sums.tsv", "w") as fh:
        fh.write("Slice\tData\tFeature\tTotalCount\n")
        for i, g in enumerate(genes):
            fh.write(f"0\t{a}\t{g}\t{0.0 if i == 0 else 60 + i}\n0\t{b}\t{g}\t{40 + i}\n")
            fh.write(f"1\t{a}\t{g}\t{30 + i}\n1\t{b}\t{g}\t{20 + i}\n")
elif cmd == "multi-conditional-de-pixel":
    # a contrast file with one region per row: made-up tables keyed by the rows' labels, one contrast column
    out = opt("--out")
    rows = [line.split("\t") for line in open(opt("--contrast")).read().splitlines() if line]
    hdr, rows = rows[0], rows[1:]
    assert hdr[:3] == ["pmtiles", "region", "label"] and len(hdr) == 4, hdr
    for r in rows:
        assert os.path.isfile(r[1]) and r[3] in ("-1", "1"), r
    name = hdr[3]
    genes = open(opt("--features")).read().split()
    with open(f"{out}.{name}.tsv", "w") as fh:
        fh.write("Slice\tFeature\tBeta\tlog10p\tPi0\tPi1\tTotalCount\n")
        for i, g in enumerate(genes):
            beta = (i - len(genes) / 2) * 0.5
            fh.write(f"0\t{g}\t{beta:.4e}\t{abs(beta) * 4:.4f}\t0.1\t0.2\t{100 + i}\n")
            fh.write(f"1\t{g}\t{-beta:.4e}\t{abs(beta) * 2:.4f}\t0.2\t0.1\t{50 + i}\n")
    with open(f"{out}.{name}.da.tsv", "w") as fh:
        fh.write("Slice\tCount0\tCount1\tFC\tChi2\tlog10p\n0\t900.0\t300.0\t0.5\t50.0\t12.0\n"
                 "1\t100.0\t40.0\t2.0\t20.0\t5.0\n")
    with open(f"{out}.nobs.tsv", "w") as fh:
        fh.write("Slice\tData\tnUnits\tTotalCount\n")
        for r in rows:              # factor 0: 20 units per row; factor 1: 6 per A row and 2 per B row
            fh.write(f"0\t{r[2]}\t20\t450.0\n1\t{r[2]}\t{6 if r[3] == '-1' else 2}\t50.0\n")
    with open(f"{out}.sums.tsv", "w") as fh:
        fh.write("Slice\tData\tFeature\tTotalCount\n")
        for r in rows:
            for i, g in enumerate(genes):
                fh.write(f"0\t{r[2]}\t{g}\t{0.0 if (i == 0 and r[3] == '-1') else 30 + i}\n")
                fh.write(f"1\t{r[2]}\t{g}\t{10 + i}\n")
else:
    print("Unknown command: " + cmd, file=sys.stderr)
    sys.exit(1)
'''


def stand_in(folder):
    """Write the punkst stand-in into folder and return its path (an executable script)."""
    path = os.path.join(folder, "punkst")
    with open(path, "w") as fh:
        fh.write(STAND_IN.replace("{python}", sys.executable).replace("{repo!r}", repr(REPO_ROOT)))
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


MULTI_ADDR = "s3://example-bucket/toy-multi/multi-catalog.yaml"
MULTI_GENES = ["G0a", "G0b", "G1a", "G1b", "G2a", "G3a", "XIST", "RPS4Y1"]
# per Sample: (key, the share of factors 0..3 in %, Y-gene count); the first three are the controls
MULTI_SAMPLES = (("c1", (60, 10, 20, 10), 0), ("c2", (58, 12, 20, 10), 40), ("c3", (62, 9, 19, 10), 0),
                 ("d1", (30, 40, 20, 10), 35), ("d2", (28, 43, 19, 10), 0), ("d3", (33, 37, 20, 10), 45))


def toy_multi(folder, samples=MULTI_SAMPLES):
    """Write a toy Multi-sample dataset into `folder` (named toy-multi by the caller): multi-catalog.yaml and, per
    Sample, a Catalog folder toy-multi-<key>/ made from the toy Catalog, with the model toyR marked as fitted on
    all Samples, the Sample's own count table (`post`, factor shares as given), a raw panel table, and a second
    model `solo` fitted on that Sample alone. Returns the Sample keys."""
    import json
    import shutil
    os.makedirs(folder, exist_ok=True)
    base = open(os.path.join(TOY, "catalog.yaml")).read()
    keys = [k for k, _, _ in samples]
    with open(os.path.join(folder, "multi-catalog.yaml"), "w") as fh:
        fh.write("id: toy-multi\nanalysis_type: multi-sample\nn_samples: %d\nsamples:\n" % len(keys))
        for k in keys:
            fh.write(f"  {k}: toy-multi-{k}/catalog.yaml\n")
        fh.write("assets:\n  factors:\n    toyR:\n      post: toyR-model.tsv\n      rgb: toyR-rgb.tsv\n")
    for f in ("toyR-model.tsv", "toyR-rgb.tsv"):
        shutil.copy(os.path.join(TOY, f), os.path.join(folder, f))
    for n, (k, shares, ycount) in enumerate(samples):
        sub = os.path.join(folder, f"toy-multi-{k}")
        shutil.copytree(TOY, sub)
        cat = base.replace("id: toy-regions", f"id: toy-multi-{k}", 1)
        cat = cat.replace("    all: genes_all.pmtiles\n", "    all: genes_all.pmtiles\n    counts: "
                                                           "genes_bin_counts.json\n", 1)
        entry = ("    rgb: toyR-rgb.tsv\n", "    rgb: toyR-rgb.tsv\n    post: toyR-pixel-pseudobulk.tsv\n"
                 "    shared_post: toyR-model.tsv\n    analysis_type: multi-sample\n")
        assert entry[0] in cat
        cat = cat.replace(entry[0], entry[1], 1)
        cat = cat.replace("  basemap:\n", "  - id: solo\n    name: solo\n    model_id: solo\n    decode_id: "
                                           "solo-pixel\n    post: toyR-pixel-pseudobulk.tsv\n  basemap:\n", 1)
        with open(os.path.join(sub, "catalog.yaml"), "w") as fh:
            fh.write(cat)
        total = 1000.0 * (n + 1)
        with open(os.path.join(sub, "toyR-pixel-pseudobulk.tsv"), "w") as fh:
            fh.write("Feature\t0\t1\t2\t3\n")
            for g in MULTI_GENES:
                if g in ("XIST", "RPS4Y1"):
                    v = [0.0, 0.0, 0.0, float(ycount) if g == "RPS4Y1" else 5.0]
                else:
                    f = int(g[1])                      # gene G<f>x belongs to factor f
                    v = [total * shares[j] / 100 / 2 * (0.9 if j == f else 0.02) for j in range(4)]
                fh.write(g + "\t" + "\t".join(f"{x:.4f}" for x in v) + "\n")
        with open(os.path.join(sub, "genes_bin_counts.json"), "w") as fh:
            json.dump([{"gene": g, "count": (ycount if g == "RPS4Y1" else 5 if g == "XIST" else 100 + 10 * n),
                        "bin": 1} for g in MULTI_GENES], fh)
    return keys

