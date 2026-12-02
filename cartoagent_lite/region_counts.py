# Provenance: moved 2026-11-29 from cartoagent/molecules.py (read_table -> read_export, label_shares, _export_sum,
#   export_label_shares, check_export_labels) and cartoagent/summaries.py (the hard-count part of pseudobulk and
#   slots -> counts) (seqscope/cartoagent, Apache-2.0) at c6a0d46de81908530b2244cc23dc1ce94d5c6cb2.
#   label_column and region_tables are new (no cache, no Dataset object). See PROVENANCE.tsv.
"""region_counts — the molecules inside ROIs, read with punkst from a deployed Dataset, counted by gene and label.

`region_tables` writes one GeoJSON file per region punkst should read (a file with several ROIs is their union,
each molecule once), runs `punkst export-pmtiles` on the Dataset's genes_all.pmtiles for it, checks that the
model's label column came back filled (`check_export_labels`), and counts each molecule once for its top label
(`counts`): a gene-by-label table (gene, 0 .. n-1). A gene whose molecules in the region carry no label stays as a
row of zeros. Needs numpy and pandas.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from cartoagent_lite.regions import RegionsError, _quiet
from cartoagent_lite.tables import read_header, read_tsv

RENAME = {"X": "x", "Y": "y", "feature": "gene", "Feature": "gene", "ct": "count"}   # tool header -> table column
GENES_ALL_WARN = 0.95       # labelled share below this: a note
GENES_ALL_FAIL = 0.50       # labelled share below this: a stop (unless allowed)
LABEL_MIN_UNLABELLED = 10   # an export with fewer unlabelled molecules than this is never flagged
PUNKST_DROP = ("a punkst older than v0.1.5 writes a label column empty for whole tiles; update punkst to v0.1.5 or "
               "newer")


def read_export(path, columns=None):
    """Read a molecule table (punkst's, or one kept from pmpoint) by header name, normalizing X/Y/feature/Feature -> x/y/gene. columns: normalized
    names to keep (missing ones raise RegionsError). Label columns (*_K1..K3) are int16 with -1 where empty."""
    hdr = read_header(path)
    norm = [RENAME.get(c, c) for c in hdr]
    no_cell = columns is not None and "cell_id" in columns and "cell_id" not in norm
    if no_cell:
        columns = [c for c in columns if c != "cell_id"]
    if columns is not None:
        missing = [c for c in columns if c not in norm]
        if missing:
            raise RegionsError(f"{path}: missing columns {missing}; has {norm}")
    dtype = {}
    for raw, c in zip(hdr, norm):
        if columns is not None and c not in columns:
            continue
        if c in ("x", "y"):
            dtype[raw] = "float64"
        elif c in ("gene", "cell_id"):
            dtype[raw] = "category"
        elif c == "count":
            dtype[raw] = "int32"
        elif c.endswith(("_K1", "_K2", "_K3")) or c in ("K1", "K2", "K3"):
            # empty for unlabelled molecules AND for every molecule of a tile punkst dropped the column of
            dtype[raw] = "float32"
        elif c.endswith(("_P1", "_P2", "_P3")) or c in ("P1", "P2", "P3"):
            dtype[raw] = "float32"
    use = None if columns is None else [h for h, c in zip(hdr, norm) if c in columns]
    # low_memory=True: chunked parsing (a whole-Sample export is large); dtypes are explicit so chunking is safe
    df = read_tsv(path, usecols=use, dtype=dtype, low_memory=True)
    df = df.rename(columns=dict(zip(hdr, norm)))
    for c in df.columns:
        if c.endswith(("_K1", "_K2", "_K3")) or c in ("K1", "K2", "K3"):
            df[c] = df[c].fillna(-1).astype("int16")
    if no_cell:
        df["cell_id"] = pd.Categorical.from_codes(np.full(len(df), -1, dtype=np.int8), ["UNASSIGNED"])
    return df


def label_column(catalog, model):
    """The column of the model's top label in a genes_all export: `<decode id>_K1` (the Catalog entry's
    decode_id, else the model id)."""
    entry = catalog.factor(model) if hasattr(catalog, "factor") else catalog
    return f"{entry.get('decode_id') or entry.get('id') or model}_K1"


def counts(table, label_col, n_labels=None, note=_quiet):
    """Genes by labels of a molecule table (columns gene, count, label_col): each molecule counted once, for its
    top label (molecules with no label, -1, count nowhere). Every gene of the table is a row (a gene with no
    labelled molecule is a row of zeros); genes sorted; columns gene, '0' .. 'n-1' (floats). n = n_labels, widened
    to the largest label seen (with a note)."""
    if label_col not in table.columns:
        raise RegionsError(f"the molecule table has no column {label_col}")
    k = table[label_col].to_numpy().astype(np.int64)
    kmax = int(k.max()) if len(k) else -1
    n = int(n_labels or 0)
    if kmax >= n:
        if n_labels:
            note("%s: label %d >= n_labels %d; widening", label_col, kmax, n)
        n = kmax + 1
    cnt = table["count"].to_numpy(dtype=float) if "count" in table.columns else np.ones(len(table))
    genes = table["gene"].astype(str).to_numpy()
    uniq, gi = np.unique(genes, return_inverse=True)
    mat = np.zeros(len(uniq) * n)
    w = np.where(k >= 0, cnt, 0.0)
    k = np.where(w > 0, k, -1)
    ok = k >= 0
    mat += np.bincount(gi[ok] * n + k[ok], weights=w[ok], minlength=len(uniq) * n)
    t = pd.DataFrame(mat.reshape(len(uniq), n), columns=[str(c) for c in range(n)])
    t.insert(0, "gene", uniq)
    return t


def label_shares(df, decode_ids, prefix=""):
    """{decode id: (labelled molecules, molecules)} of a table read with read_export (molecules = sum of `count`;
    labelled: K1 >= 0, i.e. non-empty). Columns are `<prefix><decode id>_K1`."""
    cnt = df["count"].to_numpy(dtype=float) if "count" in df.columns else np.ones(len(df))
    tot = float(cnt.sum())
    return {i: (float(cnt[df[f"{prefix}{i}_K1"].to_numpy() >= 0].sum()), tot)
            for i in decode_ids if f"{prefix}{i}_K1" in df.columns}


def export_sum(prefix, decode_ids=None):
    """(molecule count, {decode id: labelled count}) of one export file <prefix>.tsv, for every decode column or
    only `decode_ids`. A 0-byte export (nothing in the region) is (0, {})."""
    path = f"{prefix}.tsv"
    if Path(path).stat().st_size == 0:
        return 0.0, {}
    hdr = [RENAME.get(h, h) for h in read_header(path)]
    dec = [h[:-3] for h in hdr if h.endswith("_K1") and (decode_ids is None or h[:-3] in set(decode_ids))]
    cols = ["count"] + [f"{d}_K1" for d in dec]
    df = read_tsv(path, usecols=[h for h in read_header(path) if RENAME.get(h, h) in cols], dtype="float64")
    df = df.rename(columns=RENAME)
    cnt = df["count"].to_numpy()
    return float(cnt.sum()), {d: float(cnt[df[f"{d}_K1"].to_numpy() >= 0].sum()) for d in dec}


def export_label_shares(prefix, decode_ids, side=True):
    """label_shares of an export file (<prefix>.tsv), kept next to it in <prefix>.labels.json (side=True) and read
    once per file version."""
    path, sidef = Path(f"{prefix}.tsv"), Path(f"{prefix}.labels.json")
    st = path.stat()
    stamp = [st.st_size, st.st_mtime_ns]
    try:
        cached = json.loads(sidef.read_text()) if side and sidef.exists() else {}
    except (OSError, ValueError):
        cached = {}
    have = cached.get("shares", {}) if cached.get("stamp") == stamp else {}
    need = [i for i in decode_ids if i not in have]
    if need:
        tot, lab = export_sum(prefix, need)
        have.update({i: [lab[i], tot] for i in lab})
        if side:
            sidef.write_text(json.dumps({"stamp": stamp, "shares": have}) + "\n")
    return {i: tuple(have[i]) for i in decode_ids if i in have}


def label_check(shares):
    """({decode id: labelled share or None}, {id: share below GENES_ALL_WARN}, {id: share below GENES_ALL_FAIL}) of
    label shares ({decode id: (labelled, molecules)}). Raw PMTiles tiles are labelled on about 99.9% of their
    molecules, so a low share means that the punkst that read them is older than v0.1.5. An export with fewer than
    LABEL_MIN_UNLABELLED unlabelled molecules is never flagged."""
    out, low = {}, {}
    for i, (lab, tot) in shares.items():
        out[i] = round(lab / tot, 6) if tot > 0 else None
        if tot > 0 and tot - lab >= LABEL_MIN_UNLABELLED and out[i] < GENES_ALL_WARN:
            low[i] = out[i]
    return out, low, {i: f for i, f in low.items() if f < GENES_ALL_FAIL}


def check_export_labels(shares, source, allow=False, note=_quiet):
    """Act on the label shares of one export: below GENES_ALL_FAIL a stop (RegionsError) unless allow, below
    GENES_ALL_WARN a note. Returns {decode id: labelled share}."""
    out, low, bad = label_check(shares)
    if not low:
        return out
    lst = ", ".join(f"{i} {f:.1%}" for i, f in low.items())
    if bad and not allow:
        raise RegionsError(f"Most molecules read from {Path(str(source)).name} have no label of the model "
                           f"(labelled: {lst}); {PUNKST_DROP}.")
    note("only %s of the molecules in %s carry a label (expected about 99.9%%; %s)", lst, source, PUNKST_DROP)
    return out


# ---------------------------------------------------------------- regions

def read_roi_features(path):
    """[(title, feature dict)] of an ROI file (a CartoScope ROI file, a list of them, a Feature, a FeatureCollection
    or a bare geometry), through bookmark_file's reader (titles as CartoScope reads them)."""
    from cartoagent_lite import bookmark_file as bf
    p = Path(path)
    if not p.is_file():
        raise RegionsError(f"ROI file {path} was not found.")
    rois = bf.read_rois([{"file": str(p.resolve())}], p.resolve().parent)
    return [(r.title, {"type": "Feature", "properties": {"title": r.title, "name": r.title, "color": r.color},
                       "geometry": {"type": "MultiPolygon", "coordinates": r.coordinates}}) for r in rois]


def _safe(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)) or "roi"


def _region_file(features, path):
    """Write the same polygon rings for Punkst aggregations and molecule exports."""
    feats = [{"type": "Feature", "properties": {"title": title}, "geometry": f["geometry"]}
             for title, f in features]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps({"type": "FeatureCollection", "features": feats}) + "\n")
    return str(path)


def plan_regions(roi_files, pool=True):
    """[(region name, [(title, feature)])]: pooled, one region with every ROI of every file; else one region per
    ROI. Two ROIs with one title are refused (each region is named by its title)."""
    feats = []
    for f in roi_files:
        feats += read_roi_features(f)
    titles = [t for t, _ in feats]
    dup = sorted({t for t in titles if titles.count(t) > 1})
    if dup:
        raise RegionsError(f"Two ROIs are titled {dup[0]} in the ROI files given; give each region its own title.")
    if not feats:
        raise RegionsError("The ROI files given hold no ROI.")
    if pool:
        return [("pooled", feats)]
    return [(t, [(t, f)]) for t, f in feats]


def _aggregate_tables(binary, src, decode, plan, base, pool, k, note, log, *, work=None, fields=None):
    """Build the existing gene-by-hard-label tables from one ROI aggregation."""
    import tempfile
    from cartoagent_lite import punkst_run as pr, roi_cache, roi_summaries
    base.mkdir(parents=True, exist_ok=True)
    base = Path(tempfile.mkdtemp(prefix="roi-aggregate.", dir=base))
    models = [(decode, k)]
    features = [item for _, group in plan for item in group]
    hit = None
    if work is not None:
        geo = _region_file(features, base / "cache-roi.geojson")
        hit = roi_cache.cached_roi(binary, src, geo, models, work, fields=fields)
    factors, region_genes, prefix = roi_summaries.run_summary(
        src, [(title, f["geometry"]) for title, f in features], models, base,
        lambda cmd: pr.run(binary, cmd, log=log), 4, cached=hit,
        pool=plan[0][0] if pool else None, fields=fields)
    gene_factors = roi_summaries.gene_factors(prefix)
    tables = {}
    for name, _ in plan:
        _, _, total, labelled, _ = roi_summaries.model_summary(factors, name, decode, k)
        if total == 0:
            raise RegionsError(f"punkst found no molecule inside region {name}.")
        # Coverage remains a diagnostic. These counts came from the point decoder, rather than a TSV export.
        _, low, bad = label_check({decode: (labelled, total)})
        if bad:
            raise RegionsError(f"Most molecules in region {name} have no label for {decode} ({labelled / total:.1%}).")
        if low:
            note("%s: %s covers %.1f%% of molecules", name, decode, 100 * labelled / total)
        tables[name] = roi_summaries.gene_summary(gene_factors, name, decode, region_genes[name], k, hard=True)
    return tables, plan, dict.fromkeys(tables, str(prefix.with_suffix(".gene_factor_counts.tsv")))


def region_tables(binary, catalog, model, roi_files, work, pool=True, n_labels=None, note=_quiet, log=None):
    """{region name: gene-by-label table} of the molecules inside the ROIs: pooled ({'pooled': table}, the union of
    every ROI of every file, each molecule once) or one table per ROI (keys: the ROI titles). One `punkst
    export-pmtiles` per region over the Catalog's genes_all.pmtiles, into <work>/regions/<catalog id>/; the label
    check stops when the model's label column came back empty. Also returns the region plan: (tables, plan,
    exports) with exports {region: <prefix>.tsv}."""
    from cartoagent_lite import punkst_run as pr
    entry = catalog.factor(model)
    col = label_column(entry, model)
    decode = col[:-3]
    sge_all = (catalog.assets.get("sge") or {}).get("all")
    if not sge_all:
        raise RegionsError("The Catalog names no genes_all.pmtiles (assets.sge.all), so the molecules inside the "
                           "regions cannot be read.")
    src = catalog.link(sge_all)
    base = Path(work) / "regions" / _safe(catalog.address.catalog_id)
    plan = plan_regions(roi_files, pool)
    k = entry.get("n_factors") or n_labels
    if k and {"--roi-pool-id", "--pmtiles-factor-prefix", "--roi-top-rank", "--roi-max-rank"} <= pr.options(binary, "tiles2rois"):
        from cartoagent_lite.roi_cache import catalog_fields
        return _aggregate_tables(binary, src, decode, plan, base, pool, int(k), note, log, work=work,
                                 fields=catalog_fields(entry))
    tables, exports = {}, {}
    for name, feats in plan:
        geo = _region_file(feats, base / f"{_safe(name)}.geojson")
        prefix = base / _safe(name)
        pr.export_pmtiles(binary, src, prefix, roi_file=geo, log=log)
        path = f"{prefix}.tsv"
        if Path(path).stat().st_size == 0:
            raise RegionsError(f"punkst found no molecule inside region {name}.")
        df = read_export(path, ["gene", "count", col])
        check_export_labels(label_shares(df, [decode]), path, note=note)
        tables[name] = counts(df, col, n_labels, note=note)
        exports[name] = path
    return tables, plan, exports


def write_punkst_counts(table, path):
    """A `Feature 0..n-1` copy of a count table for `punkst de-chisq`."""
    t = table.rename(columns={"gene": "Feature"})
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(path, sep="\t", index=False, float_format="%.6f")
    return str(path)

