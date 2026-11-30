#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (the Python reader of polygon PMTiles). Transform: author.
"""Cut a few tiles out of a PMTiles archive into a small archive, for a test fixture.

    python3 scripts/make_tile_fixture.py ADDRESS --list [--zoom Z]
    python3 scripts/make_tile_fixture.py ADDRESS --tiles X/Y,X/Y --out FILE.pmtiles [--zoom Z]

--list prints every tile of the zoom level (default: the deepest) with its stored size, smallest first. With --tiles
the named tiles are copied as they are stored. Of the metadata only `vector_layers` is kept: the rest can name the
folders of the machine that built the archive. Needs the network for a remote ADDRESS; the tests do not.

The fixtures in tests/fixtures/tiles/ were made with it from the public IgAN kidney Dataset
(s3://cartostore/data/batch=2026_05/xenium-geo-public-dataset-collection/
xenium-human-kidney-igan-bull2024-20260615-sc): tiles 131081/131068 and 131082/131068 at zoom 18 of
xeniumranger-boundaries.pmtiles (cells.pmtiles) and of t12-f48.pmtiles (hexagons.pmtiles).
"""

import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

import pmtiles_toy as toy  # noqa: E402
from cartoagent_lite import pmtiles_read as T  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(description="Cut a few tiles out of a PMTiles archive.")
    p.add_argument("address")
    p.add_argument("--list", action="store_true")
    p.add_argument("--tiles", metavar="X/Y,X/Y")
    p.add_argument("--out", metavar="FILE.pmtiles")
    p.add_argument("--zoom", type=int)
    args = p.parse_args(argv)
    try:
        a = T.open_archive(args.address)
        z = a.zoom(args.zoom)
        rows = a.tiles(z)
        if args.list or not args.tiles:
            for x, y, _, n in sorted(rows.tolist(), key=lambda r: r[3]):
                print(f"{x}/{y}\t{n}")
            return 0
        if not args.out:
            p.error("--tiles needs --out")
        want = [tuple(int(v) for v in t.split("/")) for t in args.tiles.split(",")]
        have = {(x, y): (x, y, o, n) for x, y, o, n in rows.tolist()}
        missing = [f"{x}/{y}" for x, y in want if (x, y) not in have]
        if missing:
            raise T.TilesError(f"{args.address} has no tile {', '.join(missing)} at zoom {z}.")
        picked = [have[t] for t in want]
        stored = a.read(picked, raw=True)
        size = 2 * T.R / 2 ** z
        xs, ys = [t[0] for t in want], [t[1] for t in want]
        bounds = (min(xs) * size - T.R, T.R - (max(ys) + 1) * size, (max(xs) + 1) * size - T.R, T.R - min(ys) * size)
        layers = a.metadata().get("vector_layers")
        toy.write_archive(args.out, {(z, x, y): data for (x, y), data in zip(want, stored)},
                          metadata={"vector_layers": layers} if layers else {},
                          tile_type={v: k for k, v in T.TILE_TYPE.items()}[a.tile_type], pack_tiles=False,
                          tile_compression={v: k for k, v in T.COMPRESSION.items()}[a.tile_compression],
                          bounds_um=bounds)
        print(f"{len(want)} tiles of zoom {z} written to {args.out} ({os.path.getsize(args.out)} bytes).")
        return 0
    except T.TilesError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
