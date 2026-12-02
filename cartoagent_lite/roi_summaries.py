"""Read Punkst ROI factor summaries without constructing molecule tables."""

import json
from pathlib import Path

import pandas as pd


def run_summary(source, regions, models, work, run, threads, *, cached=None, pool=None, fields=None):
    """Run one scan over named GeoJSON geometries. Return the tables and input route."""
    from .roi_cache import pmtiles_fields

    work = Path(work)
    geo = work / "regions.geojson"
    features = [{"type": "Feature", "properties": {"title": name}, "geometry": geometry}
                for name, geometry in regions]
    geo.write_text(json.dumps({"type": "FeatureCollection", "features": features}) + "\n")
    prefix = work / "counts"
    if cached:
        input_args = ["--in-bin", cached.with_suffix(".bin"), "--in-index", cached.with_suffix(".index"),
                      "--factor-model", *(name for name, _ in models)]
    else:
        input_args = ["--pmtiles", source, "--pmtiles-factor-prefix", *(name for name, _ in models),
                      *pmtiles_fields(fields or {})]
    run(["tiles2rois", *input_args, "--geojson", geo, "--K", *(k for _, k in models),
         "--roi-top-rank", "--roi-max-rank", 3, "--min-count", 0, "--threads", threads, "--out", prefix,
         *(["--roi-pool-id", pool] if pool else [])])
    factor_path = prefix.with_suffix(".factor_counts.tsv")
    factors = pd.read_csv(factor_path, sep="\t", dtype={"roi_id": str, "model": str, "factor_id": str},
                          keep_default_na=False)
    names = {i: gene for gene, i in json.loads(prefix.with_suffix(".json").read_text())["dictionary"].items()}
    genes = {}
    with prefix.with_suffix(".tsv").open() as stream:
        for line in stream:
            name, *fields = line.rstrip("\n").split("\t")
            genes[name] = sorted(names[int(field.split()[0])] for field in fields[4:])
    return factors, genes, prefix


def model_summary(factors, roi, prefix, k, hard=False):
    rows = factors.loc[(factors["roi_id"] == roi) & (factors["model"] == prefix)]
    sentinel = rows.loc[rows["factor_id"] == "."].iloc[0]
    values = rows.loc[rows["factor_id"] != "."].copy()
    values.index = values["factor_id"].astype(int)
    values = values.reindex(range(k), fill_value=0)
    mass = values["hard_count" if hard else "soft_mass"].to_numpy(dtype=float)
    records = values["hard_records"].to_numpy(dtype=int)
    total = int(sentinel.total_count)
    return mass, records, total, total - int(sentinel.unassigned_count), int(sentinel.total_records)


def gene_factors(prefix):
    return pd.read_csv(prefix.with_suffix(".gene_factor_counts.tsv"), sep="\t",
                       dtype={"roi_id": str, "model": str, "gene": str, "factor_id": int}, keep_default_na=False)


def gene_summary(rows, roi, model, genes, k, hard=False):
    rows = rows.loc[(rows["roi_id"] == roi) & (rows["model"] == model)]
    table = rows.pivot(index="gene", columns="factor_id", values="hard_count" if hard else "soft_mass")
    table = table.reindex(index=genes, columns=range(k)).fillna(0).astype(float)
    table.index.name = "gene"
    table.columns = [str(i) for i in range(k)]
    return table.reset_index()
