"""Save a bounded molecule ROI for later Punkst analyses."""

import argparse
import json
import math
from pathlib import Path
import sys
import tempfile


def main(argv=None):
    from . import composition as C, punkst_run as pr, region_counts as rc, regions as R, roi_cache

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", "-d", required=True)
    parser.add_argument("--catalog-dir")
    area = parser.add_mutually_exclusive_group(required=True)
    area.add_argument("--roi", "-r", action="append", help="GeoJSON ROI file. Multiple regions are saved as a union.")
    area.add_argument("--box", "--bbox", help="xmin,ymin,xmax,ymax in tissue units")
    parser.add_argument("--models", "-l", required=True, help="Comma-separated stored decode models, in order")
    parser.add_argument("--work", default="work")
    parser.add_argument("--punkst")
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args(argv)
    try:
        box = C.parse_box(args.box) if args.box else None
        if box and not all(map(math.isfinite, box[1])):
            raise ValueError("Box bounds must be finite")
        regions = C.plan(args.roi or [], [box] if box else [])
        catalog, _ = C._open(args.dataset, args.catalog_dir)
        names = [name.strip() for name in args.models.split(",") if name.strip()]
        if not names:
            raise ValueError("Give at least one stored decode model")
        models, fields = [], []
        for name in names:
            decode = C.decode_id(catalog, name)
            entry = catalog.factor(name)
            k = C.layer_of(catalog, name).n_labels
            if not k:
                raise ValueError(f"{name} must be a stored decode with a known factor count")
            models.append((decode, k))
            fields.append(roi_cache.catalog_fields(entry))
        if len({name for name, _ in models}) != len(models) or any(f != fields[0] for f in fields[1:]):
            raise ValueError("Give each stored decode once and use the same field settings")
        binary = pr.ensure(args.work, args.punkst, note=lambda text: print(text, file=sys.stderr))
        if not {"--binary", "--K", "--pmtiles-factor-prefix", "--extract-region-geojson"} <= pr.options(binary, "export-pmtiles"):
            raise ValueError("This Punkst build cannot export weighted ROI caches")
        work = Path(args.work)
        work.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="cache-roi.", dir=work) as tmp:
            geo = rc._region_file([item for _, group in regions for item in group], Path(tmp) / "region.geojson")
            spec = roi_cache.request(R.molecules_source(catalog), geo, models, binary, **fields[0])
            prefix, hit = roi_cache.create(work / "weighted-rois", spec, geo, lambda cmd: pr.run(binary, cmd),
                                           refresh=args.refresh)
        print(json.dumps({"prefix": str(prefix), "route": "weighted-binary", "cache_hit": hit,
                          "build": spec["build"], "archive": spec["source"], "models": models,
                          "bytes": sum(prefix.with_suffix(s).stat().st_size for s in (".bin", ".index"))}))
        return 0
    except (OSError, ValueError, RuntimeError) as e:
        print(str(e), file=sys.stderr)
        return 4


if __name__ == "__main__":
    sys.exit(main())
