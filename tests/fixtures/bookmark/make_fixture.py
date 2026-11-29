#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-28 (Bookmark files). Transform: author.
"""Rebuild the Bookmark-file test fixtures (igan/, pup/) from public files of two CartoStore Datasets.

Usage:
    python3 tests/fixtures/bookmark/make_fixture.py SOURCE_DIR [BOOKMARK_SAMPLES_DIR]

SOURCE_DIR holds igan/ and pup/, each with the Dataset's catalog.yaml, the rgb, info and bulk-de tables of the one
factor layer kept (t12-f48, t18-f48), the alias table of the pup layer and genes_bin_counts.json, downloaded
anonymously from https://cartostore.s3.amazonaws.com/<the Dataset's folder>/. BOOKMARK_SAMPLES_DIR (optional) holds
d.json and upload-variants/v6b_scratch_full_dataset.json, files saved from CartoScope's test site with no account.

What is cut, and why (the tests read the fixtures through folder_fetcher, with no network):
- catalog.yaml: the text of the original with every other factor layer, every other basemap and every gene bin file
  not used removed (the rest is byte for byte the original, so the reader is tested on cartloader's own layout);
- the DE table: the 22 rows of each factor with the largest chi-squared value (the Bookmark keeps the top 20);
- genes_bin_counts.json: 6 genes;
- genes_all.pmtiles: a made 127-byte header with the Dataset's real bounds and a gzip metadata block naming the
  pixel fields of the layer kept (the real file is several GB);
- catalog.expected.json: catalog.yaml as PyYAML reads it (PyYAML must be importable to rebuild the fixtures).
The made d.json copy (downloaded_d.json) has its random layer ids replaced by fixed ones.
"""

import csv
import gzip
import io
import json
import os
import re
import shutil
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

SETS = {
    "igan": {"factor": "t12-f48", "basemaps": ["sge", "dapi"],
             "genes": ["PTPRC", "CD3E", "CD68", "MS4A1", "UMOD", "CD8A"],
             "tables": ["t12-f48-rgb.tsv", "t12-f48-info.tsv"], "de": "t12-f48-bulk-de.tsv",
             # the real header bounds of genes_all.pmtiles (degrees x 1e7: min lon, min lat, max lon, max lat)
             "bounds_e7": [423, 567, 164852, 714323],
             "fields": ["cell_id", "count", "gene", "t12-f48-pixel_K1", "t12-f48-pixel_K2", "t12-f48-pixel_K3",
                        "t12-f48-pixel_P1", "t12-f48-pixel_P2", "t12-f48-pixel_P3"]},
    "pup": {"factor": "t18-f48", "basemaps": ["sge", "dapi"],
            "genes": ["Myh8", "Mapt", "Tubb3", "Stmn2", "Actc1", "Afp"],
            "tables": ["t18-f48-rgb.tsv", "t18-f48-info.tsv", "t18-f48-alias.tsv"], "de": "t18-f48-bulk-de.tsv",
            "bounds_e7": [340, 290, 1028860, 2139000],
            "fields": ["cell_id", "count", "gene", "t18-f48-p18-a6_K1", "t18-f48-p18-a6_P1"]},
}


def cut_catalog(text, factor, basemaps, bins):
    """The catalog text with only one factor layer, the named basemaps and the named gene bin files."""
    out, lines, i = [], text.splitlines(), 0
    section = None
    while i < len(lines):
        line = lines[i]
        ind = len(line) - len(line.lstrip())
        s = line.strip()
        if s.endswith(":") and ind == 2:
            section = s[:-1]
        if section == "factors" and re.match(r"^\s*- id: ", line):
            fid = s.split(":", 1)[1].strip()
            block = [line]
            j = i + 1
            while j < len(lines) and not re.match(r"^\s*- id: ", lines[j]) and \
                    (len(lines[j]) - len(lines[j].lstrip()) > ind or lines[j].strip() == ""):
                block.append(lines[j])
                j += 1
            if fid == factor:
                out += block
            i = j
            continue
        if section == "basemap" and ind == 4 and s.endswith(":") is False and ":" in s:
            if s.split(":", 1)[0] not in basemaps:
                i += 1
                continue
        if section == "basemap" and ind == 4 and s.endswith(":"):
            key = s[:-1]
            block = [line]
            j = i + 1
            while j < len(lines) and len(lines[j]) - len(lines[j].lstrip()) > 4:
                block.append(lines[j])
                j += 1
            if key in basemaps:
                out += block
            i = j
            continue
        m = re.match(r"^\s*- genes_bin(\d+)\.pmtiles$", line)
        if m and int(m.group(1)) not in bins:
            i += 1
            continue
        out.append(line)
        i += 1
    return "\n".join(out) + "\n"


def pmtiles(bounds_e7, fields):
    meta = gzip.compress(json.dumps({"name": "genes_all", "format": "pbf", "vector_layers": [
        {"id": "genes_all_molecules", "fields": {f: "String" for f in fields}}]}).encode(), mtime=0)
    h = bytearray(127)
    h[0:7] = b"PMTiles"
    h[7] = 3
    struct.pack_into("<QQQQ", h, 8, 127, 0, 127, len(meta))
    h[97], h[98], h[99] = 2, 2, 1
    struct.pack_into("<iiii", h, 102, *bounds_e7)
    return bytes(h) + meta


def cut_de(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
        cols = list(rows[0].keys())
    chi = next(c for c in cols if c.lower() in ("chisq", "chi2", "chi_sq", "chi-square"))
    by = {}
    for r in rows:
        by.setdefault(r["factor"], []).append(r)
    keep = []
    for k in by:
        keep += sorted(by[k], key=lambda r: -float(r[chi]))[:22]
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(keep)
    return buf.getvalue()


def fixed_ids(obj, counter):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in ("id", "roiId", "selectedRoiId") and isinstance(v, str) and re.search(r"[0-9a-f]{8}-", v):
                counter[0] += 1
                obj[k] = re.sub(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}",
                                f"00000000-0000-4000-8000-{counter[0]:012d}", v)
            else:
                fixed_ids(v, counter)
    elif isinstance(obj, list):
        for v in obj:
            fixed_ids(v, counter)


def main(argv):
    import yaml
    src = argv[1]
    for name, cfg in SETS.items():
        s, d = os.path.join(src, name), os.path.join(HERE, name)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(s, "genes_bin_counts.json")) as f:
            counts = [r for r in json.load(f) if r["gene"] in cfg["genes"]]
        bins = {r["bin"] for r in counts}
        with open(os.path.join(s, "catalog.yaml"), encoding="utf-8") as f:
            text = cut_catalog(f.read(), cfg["factor"], cfg["basemaps"], bins)
        with open(os.path.join(d, "catalog.yaml"), "w", encoding="utf-8") as f:
            f.write(text)
        with open(os.path.join(d, "catalog.expected.json"), "w", encoding="utf-8") as f:
            json.dump(yaml.safe_load(text), f, indent=1)
            f.write("\n")
        with open(os.path.join(d, "genes_bin_counts.json"), "w") as f:
            json.dump(counts, f)
        for t in cfg["tables"]:
            shutil.copyfile(os.path.join(s, t), os.path.join(d, t))
        with open(os.path.join(d, cfg["de"]), "w", encoding="utf-8") as f:
            f.write(cut_de(os.path.join(s, cfg["de"])))
        with open(os.path.join(d, "genes_all.pmtiles"), "wb") as f:
            f.write(pmtiles(cfg["bounds_e7"], cfg["fields"]))
        print("wrote", d)
    if len(argv) > 2:
        bj = argv[2]
        with open(os.path.join(bj, "d.json"), encoding="utf-8") as f:
            dj = json.load(f)
        fixed_ids(dj, [0])
        with open(os.path.join(HERE, "pup", "downloaded_d.json"), "w", encoding="utf-8") as f:
            json.dump(dj, f, ensure_ascii=False, separators=(",", ":"))
        shutil.copyfile(os.path.join(bj, "upload-variants", "v6b_scratch_full_dataset.json"),
                        os.path.join(HERE, "pup", "v6b_scratch_full_dataset.json"))
        print("wrote downloaded_d.json and v6b_scratch_full_dataset.json")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    main(sys.argv)
