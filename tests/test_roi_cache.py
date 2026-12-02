"""Check that an ROI cache only serves complete, matching exports."""

import json
import shutil
import sys

import pytest

from cartoagent_lite import roi_cache


def test_weighted_roi_cache_publication(tmp_path):
    root = tmp_path / "cache"
    archive = tmp_path / "points.pmtiles"
    archive.write_bytes(b"test archive")
    geo = tmp_path / "roi.json"
    geometry = {"type": "Polygon", "coordinates": [[[0, 0], [4, 0], [4, 5], [0, 0]]]}
    feature = {"type": "Feature", "properties": {"title": "analysis A"}, "geometry": geometry}
    geo.write_text(json.dumps(feature))
    models = [("x", 2), ("y", 3)]
    binary = tmp_path / "punkst"
    shutil.copyfile(sys.executable, binary)
    spec = roi_cache.request(archive, geo, models, binary, count_field="ct")
    calls = []

    def publish(args):
        calls.append(args)
        prefix = args[args.index("--out") + 1]
        assert args[args.index("--K") + 1:][:2] == [2, 3]
        assert args[-2:] == ["--pmtiles-count-field", "ct"]
        for suffix in (".bin", ".index"):
            prefix.with_suffix(suffix).write_bytes(b"data")

    prefix, hit = roi_cache.create(root, spec, geo, publish)
    assert not hit
    assert roi_cache.create(root, spec, geo, publish) == (prefix, True)
    assert len(calls) == 1
    feature["properties"]["title"] = "analysis B"
    geo.write_text(json.dumps(feature))
    assert roi_cache.request(archive, geo, models, binary, count_field="ct") == spec
    wrapped = {"title": "CartoScope ROI", "geometry": {
        "type": "Feature", "geometry": {"type": "MultiPolygon", "coordinates": [geometry["coordinates"]]}}}
    geo.write_text(json.dumps(wrapped))
    assert roi_cache.request(archive, geo, models, binary, count_field="ct") == spec
    for change in ({"zoom": 17}, {"build": "other"}, {"count_field": "count"},
                   {"models": list(reversed(spec["models"]))}, {"geometry": "other"}):
        assert roi_cache.lookup(root, {**spec, **change}) is None

    with pytest.raises(ValueError, match="both files"):
        roi_cache.create(root, spec, geo, lambda args: None, refresh=True)
    assert roi_cache.lookup(root, spec) == prefix
    new, hit = roi_cache.create(root, spec, geo, publish, refresh=True)
    assert new != prefix and not hit
    assert prefix.with_suffix(".bin").is_file()
    assert roi_cache.lookup(root, spec) == new
    archive.write_bytes(b"updated test archive")
    assert roi_cache.lookup(root, spec) is None
