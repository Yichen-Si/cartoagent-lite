# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). Transform: author. Offline.
"""Shared by the region tests (not a test itself): the toy Catalog folder, a made-up molecule table in punkst's
export layout (two dense patches of the target factors over background and noise), and a stand-in for punkst that
answers export-pmtiles (rows of the toy table inside the region or box), draw-pixel-factors and draw-pixel-features
(a plain PNG of the right size), de-chisq (the top gene of each label) and `<sub-command> --help` (exit 0 for these
four, as punkst does), so no test needs punkst or the network."""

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
    known = ("export-pmtiles", "draw-pixel-factors", "draw-pixel-features", "de-chisq")
    lacks = os.environ.get("FAKE_PUNKST_LACKS", "").split(",")
    sys.exit(0 if args[0] in known and args[0] not in lacks else 1)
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
    lines = open(os.environ["FAKE_PUNKST_SOURCE"]).read().splitlines()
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
