#!/usr/bin/env python3
# Provenance: authored 2026-08-11 (transform: author). The SigV4 expectation is AWS's
#   own published derivation example (not a value produced by this code); the bookmark
#   fixture mirrors the asset shape measured in the 2026-08-11 live capture
#   (docs/appsync_findings.md): options is a JSON *string* whose .geometry is already
#   a GeoJSON Feature wrapping a MultiPolygon.
"""Gate: SigV4 key derivation + bookmark(assets) -> ROI GeoJSON conversion, the
two regions get_bookmark resolves from two different sources, and the CLI's
refusal to report partial ROI loss as success.

Offline only — no network, no credentials.

Run: python3 tests/test_appsync.py
"""

import contextlib
import io
import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import appsync  # noqa: E402

# AWS SigV4 documentation example (secret/date/region/service -> signing key).
AWS_EXAMPLE_SECRET = "wJalrXUtnFEMI/K7MDENG+bPxRfiCYEXAMPLEKEY"
AWS_EXAMPLE_KEY_HEX = "f4780e2d9f65fa895f9c67b32ce1baf0b0d8a43505a000a1a9e090d414db404d"

RING = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 0.0]]


def _roi_asset(title, color="#4488ff"):
    return {
        "title": title,
        "assetType": "roi",
        "options": json.dumps({
            "color": color, "expectedLoadingOption": "all", "status": "Loading",
            "geometry": {"type": "Feature", "properties": {},
                         "geometry": {"type": "MultiPolygon", "coordinates": [[RING]]}},
        }),
    }


def check_signing_key_matches_aws_example():
    key = appsync.signing_key(AWS_EXAMPLE_SECRET, "20120215", "us-east-1", "iam")
    assert key.hex() == AWS_EXAMPLE_KEY_HEX, key.hex()


def check_sigv4_headers_shape():
    creds = {"access_key": "AKIDEXAMPLE", "secret_key": AWS_EXAMPLE_SECRET,
             "session_token": "TOKEN"}
    h = appsync.sigv4_headers(creds, "https://example.appsync-api.us-east-1.amazonaws.com/graphql",
                              '{"query":"{x}"}')
    assert h["Authorization"].startswith("AWS4-HMAC-SHA256 Credential=AKIDEXAMPLE/"), h
    # Every signed header must actually be sent, or AppSync rejects the signature.
    assert "SignedHeaders=content-type;host;x-amz-date;x-amz-security-token" in h["Authorization"]
    assert h["X-Amz-Security-Token"] == "TOKEN"
    assert "/us-east-1/appsync/aws4_request" in h["Authorization"]


def check_bookmark_to_geojson():
    book = {"assets": [
        {"title": "bg", "assetType": "bg", "options": "{}"},
        _roi_asset("ROI311"),
        {"title": "f42", "assetType": "factor", "options": "{}"},
        _roi_asset("ROI312", color="#ff0000"),
    ]}
    fc = appsync.bookmark_to_geojson(book)
    assert fc["type"] == "FeatureCollection"
    # Non-ROI assets (bg / factor / metadata) must not become features.
    assert len(fc["features"]) == 2, len(fc["features"])
    # `title` is the key every consumer reads (roi_annotate.py, parity_conditional.py)
    # and the one the browser producer emits; `name` is the kept-alive alias.
    assert [f["properties"]["title"] for f in fc["features"]] == ["ROI311", "ROI312"]
    assert [f["properties"]["name"] for f in fc["features"]] == ["ROI311", "ROI312"]
    assert fc["features"][1]["properties"]["color"] == "#ff0000"
    geom = fc["features"][0]["geometry"]
    assert geom["type"] == "MultiPolygon", geom["type"]
    # MultiPolygon nesting must survive unflattened: [polygon][ring][point][xy].
    assert geom["coordinates"][0][0][1] == [1.0, 0.0], geom["coordinates"]


def check_bookmark_to_geojson_tolerates_bad_assets():
    """Bad assets are skipped, counted, and reported — never silently dropped.

    The warning path runs here too (2 skipped, 1 kept): a stderr write in the
    middle of the loop must not crash the conversion it is reporting on.
    """
    book = {"assets": [
        {"title": "ROI-empty", "assetType": "roi", "options": "{}"},
        {"title": "ROI-nogeom", "assetType": "roi",
         "options": json.dumps({"geometry": {"type": "Feature", "properties": {}}})},
        _roi_asset("ROI1"),
    ]}
    fc = appsync.bookmark_to_geojson(book)
    assert [f["properties"]["title"] for f in fc["features"]] == ["ROI1"]

    # Schema drift on that one field must not look like "this bookmark has no ROIs".
    all_bad = {"assets": [{"title": "ROI-empty", "assetType": "roi", "options": "{}"}]}
    assert appsync.bookmark_to_geojson(all_bad)["features"] == []


def check_untitled_roi_gets_a_name_not_none():
    """A null/absent asset title must never be emitted as ``title: None``.

    roi_annotate.load_roi_geojson falls back on the ABSENCE of the key
    (``props.get("title", props.get("id", f"ROI_untitled_{len(rois)}"))``), so a title that
    is present and null defeats the fallback and buckets every untitled ROI
    together. Name them here — but NOT with the ROI<n> convention: that is
    CartoScope's own auto-name (docs/appsync_findings.md records a live
    ``ROI311``), and title-keyed consumers (conditional.py counts) merge
    same-named ROIs into one bucket, so the fallback must live outside the
    app's namespace.
    """
    book = {"assets": [
        dict(_roi_asset("kept-a"), title=None),
        _roi_asset("kept-b"),
        {k: v for k, v in _roi_asset("kept-c").items() if k != "title"},
    ]}
    fc = appsync.bookmark_to_geojson(book)
    titles = [f["properties"]["title"] for f in fc["features"]]
    assert titles == ["ROI_untitled_0", "kept-b", "ROI_untitled_2"], titles
    assert [f["properties"]["name"] for f in fc["features"]] == titles, \
        "the name alias must carry the same value as title"


def check_get_bookmark_takes_its_two_regions_from_two_sources():
    """Cognito Identity's region is the POOL ID's prefix, SigV4's is the endpoint's.

    They are different resources and need not agree: wiring both to
    region_from_endpoint made a us-east-1 identity pool unreachable whenever the
    AppSync stack lived anywhere else.
    """
    cfg = {"endpoint": "https://abc.appsync-api.eu-west-2.amazonaws.com/graphql",
           "identity_pool_id": "us-east-1:0000-1111"}
    seen = {}

    def fake_creds(pool, region=None):
        seen["cognito"] = (pool, region)
        return {"access_key": "AK", "secret_key": "SK", "session_token": "TK"}

    def fake_headers(creds, url, payload, region=None):
        seen["sigv4"] = region
        return {}

    def fake_post(url, body, headers):
        return {"data": {"getBookmark": {"id": "b1"}}}

    saved = (appsync.guest_credentials, appsync.sigv4_headers, appsync._post_json)
    appsync.guest_credentials, appsync.sigv4_headers, appsync._post_json = (
        fake_creds, fake_headers, fake_post)
    try:
        assert appsync.get_bookmark("b1", config=cfg) == {"id": "b1"}
    finally:
        appsync.guest_credentials, appsync.sigv4_headers, appsync._post_json = saved
    assert seen["cognito"] == ("us-east-1:0000-1111", "us-east-1"), seen["cognito"]
    assert seen["sigv4"] == "eu-west-2", seen["sigv4"]


def check_cli_refuses_partial_roi_loss():
    """Keeping 1 of 2 roi assets is the same silent failure as keeping 0 of 2.

    Exit 2 in BOTH output modes, kept/expected on stdout, and nothing written.
    """
    partial = {"assets": [_roi_asset("good"),
                          {"title": "bad", "assetType": "roi", "options": "{}"}]}
    saved_get, saved_argv = appsync.get_bookmark, sys.argv
    out_dir = tempfile.mkdtemp(prefix="cartoagent_lite_appsync_test_")
    written = os.path.join(out_dir, "roi.geojson")
    try:
        appsync.get_bookmark = lambda bid, **kw: partial
        for label, extra in (("stdout mode", []), ("--out mode", ["-o", written])):
            sys.argv = ["appsync", "bm-1"] + extra
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = appsync.main()
            assert rc == 2, f"{label}: partial ROI loss must exit 2, got {rc}"
            assert "1/2" in buf.getvalue(), \
                f"{label}: kept/expected counts not on stdout: {buf.getvalue()!r}"
        assert not os.path.exists(written), \
            "the refusal path must not leave a truncated GeoJSON behind"

        # A bookmark whose every roi asset converts still succeeds.
        appsync.get_bookmark = lambda bid, **kw: {"assets": [_roi_asset("good")]}
        sys.argv = ["appsync", "bm-1", "-o", written]
        with contextlib.redirect_stdout(io.StringIO()):
            assert appsync.main() == 0, "a fully converted bookmark must exit 0"
        assert json.load(open(written))["features"], "output not written on success"
    finally:
        appsync.get_bookmark, sys.argv = saved_get, saved_argv
        shutil.rmtree(out_dir, ignore_errors=True)


def check_region_follows_the_configured_endpoint():
    """Signing scope must be parsed from the endpoint, not hardcoded."""
    assert appsync.region_from_endpoint(
        "https://abc123.appsync-api.eu-west-2.amazonaws.com/graphql") == "eu-west-2"
    assert appsync.region_from_endpoint(
        "https://abc123.appsync-api.us-east-1.amazonaws.com/graphql") == "us-east-1"
    # A host that is not an AppSync endpoint falls back rather than guessing.
    assert appsync.region_from_endpoint("https://gql.example.com/graphql") == appsync.REGION


def check_load_config_reports_missing():
    env_backup = {v: os.environ.pop(v, None) for v in appsync._CONFIG_ENV.values()}
    try:
        appsync.load_config(path=os.path.join(TESTS_DIR, "does-not-exist.json"))
    except RuntimeError as exc:
        assert "CARTOAGENT_LITE_APPSYNC_ENDPOINT" in str(exc), str(exc)
    else:
        raise AssertionError("load_config must refuse to run unconfigured")
    finally:
        for k, v in env_backup.items():
            if v is not None:
                os.environ[k] = v


def main():
    check_signing_key_matches_aws_example()
    print("  ok: signing_key_matches_aws_published_example")
    check_sigv4_headers_shape()
    print("  ok: sigv4_headers_shape")
    check_bookmark_to_geojson()
    print("  ok: bookmark_to_geojson")
    check_bookmark_to_geojson_tolerates_bad_assets()
    print("  ok: bookmark_to_geojson_tolerates_bad_assets")
    check_untitled_roi_gets_a_name_not_none()
    print("  ok: untitled_roi_gets_a_name_not_none")
    check_get_bookmark_takes_its_two_regions_from_two_sources()
    print("  ok: get_bookmark_takes_its_two_regions_from_two_sources")
    check_cli_refuses_partial_roi_loss()
    print("  ok: cli_refuses_partial_roi_loss")
    check_region_follows_the_configured_endpoint()
    print("  ok: region_follows_the_configured_endpoint")
    check_load_config_reports_missing()
    print("  ok: load_config_reports_missing")
    print("PASS tests/test_appsync.py (9 checks)")


if __name__ == "__main__":
    main()
