# Provenance: authored 2026-08-11 (transform: author) against the live capture in
#   docs/appsync_findings.md §"Write mutations — CAPTURED 2026-08-11". The GraphQL
#   document text is the frontend's own, captured verbatim from a production
#   test.cartoscope.app session (build index-CSxmxyRe.js).
"""Headless CartoScope AppSync reads: bookmark id -> ROI GeoJSON.

Replaces the browser fiber-DFS reader for *bookmarked* state (DESIGN §6). Live
un-bookmarked state still needs the browser (`js/cartoscope_fiber.js`
``findShapeArray``) — an unsaved ROI exists only in the page.

**NOT PROMOTED.** `docs/appsync_graphql.md` §Promotion gate item 4 (maintainer
sign-off, the CartoScope maintainers) is unmet: this ships as an investigation result, not
a routine tool. Read paths only — no mutation is implemented here on purpose;
the four write shapes are documented in `docs/appsync_findings.md` and gated.

Auth (measured, not assumed): reads authenticate as a **Cognito Identity Pool
guest** via SigV4 — no login. Writes require a User Pool JWT, which is why they
stay out of this module.

Configuration carries tenant identifiers, so it never lives in the repo. Set
either environment variables or an untracked ``local/appsync.json``::

    {"endpoint": "https://<id>.appsync-api.us-east-1.amazonaws.com/graphql",
     "identity_pool_id": "us-east-1:<uuid>"}

Both are visible to any visitor (bundle config / localStorage
``com.amplify.Cognito.<pool-id>.identityId``); they are withheld from the repo
per `docs/appsync_graphql.md` §Rules, not because they are secret.
"""

import datetime
import hashlib
import hmac
import json
import os
import sys
import urllib.parse
import urllib.request

#: Fallback only, and for two different resources: the AppSync signing region is
#: parsed out of the configured endpoint host (``region_from_endpoint``), while
#: Cognito Identity's region is the literal prefix of the pool id
#: ("us-east-1:<uuid>"). They are separate stacks and need not agree.
REGION = "us-east-1"
_CONFIG_ENV = {"endpoint": "CARTOAGENT_LITE_APPSYNC_ENDPOINT",
               "identity_pool_id": "CARTOAGENT_LITE_COGNITO_IDENTITY_POOL"}
_LOCAL_CONFIG = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "local", "appsync.json",
)

#: getBookmark, captured verbatim from the frontend (docs/appsync_findings.md).
#: The ROI geometries ride inside ``assets`` — there is no second fetch.
GET_BOOKMARK = """query ($id: ID!) { getBookmark(id: $id) {
  id scope dataset { catalogId provider yaml bucket uri }
  owner authorId ownerEmail authorName title description
  viewState { lat lng zoom isFactorDrawerOpen }
  assets { title assetType factorId options toggledOptions assetUrls
           properties { id color { r g b a } alias topN }
           styles { color radius opacity visibility }
           interactionMode factorToggleStates alias_source hasK2 }
  createdAt updatedAt } }"""


def load_config(path=None):
    """Resolve endpoint + identity pool id: env > local/appsync.json > error."""
    cfg = {k: os.environ.get(env) for k, env in _CONFIG_ENV.items()}
    if not all(cfg.values()):
        path = path or _LOCAL_CONFIG
        if os.path.exists(path):
            with open(path) as fh:
                disk = json.load(fh)
            cfg = {k: cfg[k] or disk.get(k) for k in cfg}
    missing = [k for k, v in cfg.items() if not v]
    if missing:
        raise RuntimeError(
            "AppSync config missing %s — set %s or write %s (see module docstring)"
            % (missing, [_CONFIG_ENV[k] for k in missing], _LOCAL_CONFIG))
    return cfg


def region_from_endpoint(endpoint, default=REGION):
    """``<id>.appsync-api.<region>.amazonaws.com`` -> ``<region>``.

    The signing scope has to follow configuration: point CARTOAGENT_LITE_APPSYNC_ENDPOINT
    at a non-us-east-1 stack and a hardcoded region signs a request the service
    rejects with an opaque signature mismatch, never with "wrong region". Falls
    back to ``default`` for a host that does not look like an AppSync endpoint
    (a proxy, a custom domain) rather than guessing.
    """
    parts = urllib.parse.urlparse(endpoint).netloc.split(".")
    if len(parts) >= 5 and parts[1] == "appsync-api":
        return parts[2]
    return default


def _post_json(url, body, headers, timeout=30):
    req = urllib.request.Request(url, data=body.encode(), headers=headers, method="POST")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode())


def guest_credentials(identity_pool_id, region=REGION):
    """Mint temporary guest credentials from the Cognito Identity Pool.

    Two unsigned JSON-RPC calls (GetId, GetCredentialsForIdentity) — this is the
    unauthenticated role every page visitor gets. Note the field is ``SecretKey``
    here, not ``SecretAccessKey`` as everywhere else in AWS.

    ``region`` is Cognito Identity's own region — the pool id's literal prefix
    ("us-east-1:<uuid>"), NOT the AppSync signing region. Callers pass
    ``identity_pool_id.split(":")[0]``.
    """
    url = "https://cognito-identity.%s.amazonaws.com/" % region
    hdr = {"Content-Type": "application/x-amz-json-1.1"}
    ident = _post_json(url, json.dumps({"IdentityPoolId": identity_pool_id}),
                       dict(hdr, **{"X-Amz-Target": "AWSCognitoIdentityService.GetId"}))
    creds = _post_json(
        url, json.dumps({"IdentityId": ident["IdentityId"]}),
        dict(hdr, **{"X-Amz-Target": "AWSCognitoIdentityService.GetCredentialsForIdentity"}))
    c = creds["Credentials"]
    return {"access_key": c["AccessKeyId"], "secret_key": c["SecretKey"],
            "session_token": c["SessionToken"]}


def _sign(key, msg):
    return hmac.new(key, msg.encode(), hashlib.sha256).digest()


def signing_key(secret_key, datestamp, region, service):
    """SigV4 derived signing key (AWS4 -> date -> region -> service -> request)."""
    k = _sign(("AWS4" + secret_key).encode(), datestamp)
    for part in (region, service, "aws4_request"):
        k = _sign(k, part)
    return k


def sigv4_headers(creds, url, payload, region=REGION, service="appsync", now=None):
    """Build SigV4 headers for a POST. Only the headers AppSync requires are signed."""
    parts = urllib.parse.urlparse(url)
    host, path = parts.netloc, parts.path or "/"
    now = now or datetime.datetime.now(datetime.timezone.utc)
    amzdate = now.strftime("%Y%m%dT%H%M%SZ")
    datestamp = now.strftime("%Y%m%d")

    signed_headers = "content-type;host;x-amz-date;x-amz-security-token"
    canonical_headers = (
        "content-type:application/json\n"
        "host:%s\nx-amz-date:%s\nx-amz-security-token:%s\n"
        % (host, amzdate, creds["session_token"]))
    canonical_request = "\n".join([
        "POST", path, "", canonical_headers, signed_headers,
        hashlib.sha256(payload.encode()).hexdigest()])
    scope = "%s/%s/%s/aws4_request" % (datestamp, region, service)
    to_sign = "\n".join([
        "AWS4-HMAC-SHA256", amzdate, scope,
        hashlib.sha256(canonical_request.encode()).hexdigest()])
    signature = hmac.new(signing_key(creds["secret_key"], datestamp, region, service),
                         to_sign.encode(), hashlib.sha256).hexdigest()
    return {
        "Content-Type": "application/json",
        "X-Amz-Date": amzdate,
        "X-Amz-Security-Token": creds["session_token"],
        "Authorization": ("AWS4-HMAC-SHA256 Credential=%s/%s, SignedHeaders=%s, Signature=%s"
                          % (creds["access_key"], scope, signed_headers, signature)),
    }


LIST_BOOKMARKS = """query ($filter: ModelBookmarkFilterInput, $limit: Int, $nextToken: String) {
  listBookmarks(filter: $filter, limit: $limit, nextToken: $nextToken) {
    items { id title scope owner createdAt updatedAt }
    nextToken } }"""


def list_bookmarks(title_prefix=None, config=None, creds=None, page_limit=100,
                   max_pages=20):
    """Paginated bookmark listing as guest (READ side only, like the rest of
    this module). `title_prefix` filters server-side via beginsWith; items
    carry metadata only — fetch geometry per id with get_bookmark.

    The filter is applied AFTER the per-page scan, so page_limit bounds scanned
    rows, not matches; when max_pages is exhausted with a nextToken remaining
    this RAISES rather than returning a silently truncated listing (a probe
    scan reading a partial list would report a saved probe as never saved)."""
    cfg = config or load_config()
    # same region wiring as get_bookmark: SigV4 scope follows the endpoint,
    # Cognito follows the pool id's own region prefix — the first call of a
    # probe scan must not sign for a different region than its sibling
    region = region_from_endpoint(cfg["endpoint"])
    creds = creds or guest_credentials(
        cfg["identity_pool_id"], region=cfg["identity_pool_id"].split(":")[0])
    items, token = [], None
    filt = {"title": {"beginsWith": title_prefix}} if title_prefix else None
    for _ in range(max_pages):
        variables = {"filter": filt, "limit": page_limit, "nextToken": token}
        payload = json.dumps({"query": LIST_BOOKMARKS, "variables": variables})
        headers = sigv4_headers(creds, cfg["endpoint"], payload, region=region)
        out = _post_json(cfg["endpoint"], payload, headers)
        if out.get("errors"):
            raise RuntimeError("listBookmarks errors: %s"
                               % json.dumps(out["errors"])[:400])
        page = (out.get("data") or {}).get("listBookmarks")
        if page is None:
            raise RuntimeError("listBookmarks returned null (not readable by "
                               "the guest role, or partial failure)")
        items += [i for i in page["items"] if i]
        token = page.get("nextToken")
        if not token:
            break
    if token:
        raise RuntimeError(f"listBookmarks exceeded max_pages={max_pages} with "
                           f"{len(items)} item(s) collected and more remaining "
                           "— raise max_pages/page_limit; a truncated listing "
                           "must not pass as complete")
    return items


def get_bookmark(bookmark_id, config=None, creds=None):
    """Fetch one bookmark (dataset pointer, view state, layers, ROIs) as guest."""
    cfg = config or load_config()
    # Two resources, two regions: Cognito Identity lives in the region the pool
    # id names as its literal prefix ("us-east-1:<uuid>"), so a pool in another
    # region is unreachable at the endpoint's host. The SigV4 scope is AppSync's
    # own region, off the endpoint host.
    creds = creds or guest_credentials(
        cfg["identity_pool_id"], region=cfg["identity_pool_id"].split(":")[0])
    payload = json.dumps({"query": GET_BOOKMARK, "variables": {"id": bookmark_id}})
    headers = sigv4_headers(creds, cfg["endpoint"], payload,
                            region=region_from_endpoint(cfg["endpoint"]))
    out = _post_json(cfg["endpoint"], payload, headers)
    if out.get("errors"):
        raise RuntimeError("getBookmark failed: %s" % json.dumps(out["errors"])[:400])
    book = (out.get("data") or {}).get("getBookmark")
    if book is None:
        raise RuntimeError("getBookmark returned null for id %r (wrong id, or not "
                           "readable by the guest role)" % bookmark_id)
    return book


def bookmark_to_geojson(bookmark):
    """ROI assets -> GeoJSON FeatureCollection, ROI title carried as ``properties.title``.

    ``options.geometry`` is already a GeoJSON Feature in CartoScope's own payload
    (measured: 582/582 MultiPolygon), so this is a pass-through plus naming — it
    deliberately does not re-derive geometry.

    ``title`` is the key every consumer reads (`cartoagent_lite/roi_annotate.py`,
    `scripts/parity_conditional.py`) and the one the browser producer
    (`js/cartoscope_roi_io.js`) emits; ``name`` is kept as a duplicate alias so
    anything already reading it keeps working. An asset with no title gets
    ``ROI_untitled_<n>`` here — deliberately OUTSIDE CartoScope's own
    auto-naming namespace: the app really names ROIs ``ROI<n>`` (a live
    ``ROI311`` is recorded in docs/appsync_findings.md), and since consumers
    key on title (`cartoagent_lite/conditional.py` buckets counts per title), a
    fallback that lands on an existing ``ROI<n>`` silently merges two ROIs
    into one bucket. (`roi_annotate.load_roi_geojson` carries the same
    out-of-namespace fallback for its other producers; it cannot fire for
    this path anyway — the key is present and null.)

    ROI assets whose ``options.geometry`` is missing or empty are counted and
    reported on stderr rather than dropped silently: schema drift in that one field
    would otherwise turn a 582-ROI bookmark into an empty FeatureCollection.
    """
    features = []
    skipped = 0
    for asset in bookmark.get("assets") or []:
        if asset.get("assetType") != "roi":
            continue
        opts = json.loads(asset["options"]) if isinstance(asset.get("options"), str) \
            else (asset.get("options") or {})
        feat = opts.get("geometry")
        if not feat or not feat.get("geometry"):
            skipped += 1
            continue
        props = dict(feat.get("properties") or {})
        # A null/absent asset title must not emit `title: None`: that key is
        # PRESENT, so roi_annotate.load_roi_geojson's key-absence fallback never fires
        # and every untitled ROI collapses into one bucket downstream. Name them
        # here instead, uniquely — and NOT as `ROI<n>`, which is CartoScope's
        # own auto-name and can collide with a real asset (see docstring).
        props["title"] = asset.get("title") or f"ROI_untitled_{len(features)}"
        props["name"] = props["title"]          # alias, kept for older readers
        if opts.get("color"):
            props["color"] = opts["color"]
        features.append({"type": "Feature", "properties": props,
                         "geometry": feat["geometry"]})
    if skipped:
        sys.stderr.write(
            f"WARNING: {skipped} roi asset(s) had no options.geometry.geometry and "
            f"were skipped ({len(features)} kept). If that count is the whole "
            f"bookmark, the asset schema moved — re-capture it per "
            f"docs/appsync_findings.md before trusting this output.\n")
    counts = {}
    for f in features:
        t = f["properties"]["title"]
        counts[t] = counts.get(t, 0) + 1
    dups = {t: n for t, n in counts.items() if n > 1}
    if dups:
        sys.stderr.write(
            f"WARNING: duplicate ROI title(s) {dups} — consumers key on title "
            f"(cartoagent_lite/conditional.py sums gene counts per title), so "
            f"same-named ROIs silently merge into one bucket. Rename them in "
            f"CartoScope before trusting per-ROI numbers.\n")
    return {"type": "FeatureCollection", "features": features}


def main():
    import argparse
    ap = argparse.ArgumentParser(description="Bookmark -> ROI GeoJSON, headless (guest read)")
    ap.add_argument("bookmark_id")
    ap.add_argument("-o", "--out", help="write GeoJSON here (default: stdout)")
    args = ap.parse_args()
    bookmark = get_bookmark(args.bookmark_id)
    n_roi = sum(1 for a in (bookmark.get("assets") or []) if a.get("assetType") == "roi")
    fc = bookmark_to_geojson(bookmark)
    kept = len(fc["features"])
    # Fewer features than roi assets is lost geometry, not a smaller bookmark, and
    # 581-of-582 is the same silent failure as 0-of-582: exit 0 would let a caller
    # pipe a truncated ROI set into roi_annotate and call it a run. Counts go to stdout
    # in both output modes, and nothing is written on this path.
    if kept < n_roi:
        print(f"cartoagent_lite.appsync: kept {kept}/{n_roi} roi asset(s) of bookmark "
              f"{args.bookmark_id} — refusing to report partial ROI loss as "
              f"success; re-capture per docs/appsync_findings.md.")
        return 2
    text = json.dumps(fc)
    if args.out:
        with open(args.out, "w") as fh:
            fh.write(text)
        print("%d ROIs -> %s" % (len(fc["features"]), args.out))
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
