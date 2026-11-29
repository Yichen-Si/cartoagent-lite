# AppSync capture — findings (session 2026-08-10 EDT, user present)

Capture per the protocol in `appsync_graphql.md`. Shapes only; no credentials recorded
anywhere. Frontend: production `test.cartoscope.app`, **new toolbar build**
(`Create | Upload | Manage | ROI Stats | Comparison` — see COMPAT §1).

## Endpoint and auth — the third option

- Endpoint: `https://<appsync-api-id>.appsync-api.us-east-1.amazonaws.com/graphql`
  (The API identifier is technically visible to every visitor and useless without
  signed credentials, but it is a tenant identifier — withheld from the repo per
  `appsync_graphql.md` §Rules, same policy as the Cognito pool id. The live value
  lives in untracked `local/appsync.json` or `CARTOAGENT_LITE_APPSYNC_ENDPOINT`.)
- Auth: **AWS SigV4** (`AWS4-HMAC-SHA256`) with **temporary STS credentials from a Cognito
  Identity Pool guest role** — two `cognito-identity.us-east-1.amazonaws.com` calls at page
  load, no user login anywhere. This is neither of the two modes the protocol anticipated
  (`da2-` API key / Cognito user JWT).
  > ⚠ **Scope correction (2026-08-11).** That describes the **read** path only. The API is
  > dual-auth: guest SigV4 for reads, **User Pool JWT for every write**. See
  > §"Write mutations — CAPTURED 2026-08-11".
- Headless-replay consequence: plain `curl` cannot call this API. A client must
  (1) mint guest credentials from the Identity Pool (pool id ships in the app bundle
  config — grep the `main.*.js` chunk), then (2) SigV4-sign each POST. `awscurl`,
  `boto3`/`botocore`'s signer, or ~40 lines of stdlib HMAC do this. Guest-role creds are
  mintable by anyone who can load the page, so "headless read" is real, just not one-liner.

## `getBookmark` — captured in full, and it carries the ROIs

Operation (query text captured verbatim):

```graphql
query ($id: ID!) { getBookmark(id: $id) {
  id scope dataset { catalogId provider yaml bucket uri }
  owner authorId ownerEmail authorName title description
  viewState { lat lng zoom isFactorDrawerOpen }
  assets { title assetType factorId options toggledOptions assetUrls
           properties { id color { r g b a } alias topN }
           styles { color radius opacity visibility }
           interactionMode factorToggleStates alias_source hasK2 }
  createdAt updatedAt } }
```

★ **The 582 ROI geometries traveled inside this one response.** The full network log of the
bookmark load contains zero ROI/GeoJSON side-fetches — every other request is plain S3
(pmtiles range reads + per-model TSVs). Therefore:

> **Headless bookmark read is achievable**: one guest-signed `getBookmark(id)` returns the
> dataset pointer, view state, factor-layer state, and ROI assets. This replaces the
> fiber-DFS reader for *bookmarked* state (DESIGN §6's hoped-for outcome). The fiber DFS
> remains the only reader for *un-bookmarked live* state.

Also confirmed: **bookmark IDs do not expire** — this session loaded a 2026-03-18 bookmark
(notes of the original analysis said they expire; the bookmark skill said they don't;
the skill was right).

## Not captured — write mutations *(SUPERSEDED 2026-08-11 — all four captured; kept for the record of why the first attempt stalled)*

Bookmark save / ROI upload / rename / delete mutations were **not** captured: the
permission layer declined synthetic UI actions (button clicks) even with the user present,
and the capture stopped at the read. Two ways to finish, both requiring the user:

1. The user switches the session's permission mode so each browser action prompts for
   explicit approval, and the automation performs the four writes on throwaway objects.
2. The user performs the four writes by hand in the automation browser window
   (Upload-by-group with pre-staged files, Manage-panel rename/delete, bookmark save)
   while the network log records the mutations passively.

Either way the mutations land on throwaway objects only (`CARTOAGENT_LITE_TEST_*` ROIs, one
`CARTOAGENT_LITE_CAPTURE_TEST` bookmark), and the §Promotion gate in `appsync_graphql.md` still
applies before anything ships as a tool.

## Decision-gate consequence (partial)

The read side is settled: `getBookmark` + guest SigV4 → implementable as
`cartoagent_lite/appsync.py` **read-only** (bookmark → ROI GeoJSON, headless), subject to the
promotion gate's maintainer-courtesy item. The write side remains unmapped until the
mutations are captured.

## Write mutations — attempted live 2026-08-10, partially resolved

The user authorized driving writes. Native Playwright interaction (not DOM-synthetic) was
**not** blocked. What was learned:

- **ROI upload is client-side only** — no AppSync POST fires on upload. Reloading the page
  discards uploaded-but-unsaved ROIs (verified: 582→584 after two uploads, back to 582 on
  reload). So ROI persistence happens ONLY inside a bookmark-save write.
- **The write-mutation operation strings are NOT in the main JS bundle** (`index-*.js`,
  10.4 MB — contains `mutation` tokens but no `createBookmark`/`updateBookmark`/`getBookmark`
  literal). They live in a lazily-loaded chunk fetched when the relevant view mounts. So the
  captured `getBookmark` read came from such a chunk; the write shapes need either (a) the
  save UI exercised with the network log open, or (b) locating and dumping that chunk.
- **The bookmark-save control** is the ribbon icon in the top-right app bar (confirmed by
  screenshot), but it carries no accessible name / test-id, so it is not content-addressable
  the way the rest of the UI is. Capturing `createBookmark`/`updateBookmark` is therefore a
  small, well-scoped follow-up, not a blocker.

**Net for `cartoagent_lite/appsync.py`:** the READ path (`getBookmark` + guest SigV4 → ROI GeoJSON)
is fully specified and implementable now. The WRITE path is one short capture session away.

---

# Write mutations — CAPTURED 2026-08-11 (user present)

Frontend build `index-CSxmxyRe.js` on production `test.cartoscope.app`. Captured through
Playwright's browser-level network log, on a throwaway bookmark
(`CARTOAGENT_LITE_CAPTURE_TEST` → renamed twice → deleted; the list went 105 → 106 → 105, so
nothing was left behind). Shapes only — no token, key, or pool id is recorded in this repo.

> **In-page `fetch`/XHR monkey-patching captured nothing** and cost time: Amplify binds its
> transport before user script runs. Use the browser-level network log (Playwright
> `browser_network_requests` / DevTools HAR), not a page-side hook.
> To pin *which* request is the mutation without paging through dozens of `listBookmarks`
> calls: note the highest request index, fire exactly one UI action, and read the first
> new index.

## ★ Auth is DUAL — the write path is not the read path

| Path | Auth | Login needed |
|---|---|---|
| Reads at page load (`getBookmark`, `listBookmarks`) | SigV4 with Cognito **Identity-Pool guest** creds | no |
| **All four Bookmark mutations** | `Authorization: <User Pool **access** JWT>` (raw token, no `Bearer` prefix) | **yes — Google-federated login** |

The frontend forces this per call: every Bookmark write goes through
`generateClient({authMode:"userPool"})`, while the client default is `AWS_IAM`. The JWT is a
1-hour access token (`token_use: "access"`, `exp - iat = 3600`); the refresh token sits in
`localStorage` under `CognitoIdentityServiceProvider.*`. The save control stays **`disabled`
until a user is present** — that, not a missing view change, is why the ribbon icon appeared
dead in earlier sessions.

`model_introspection` auth rules on `Bookmark` (bundle):

| Rule | Provider | Operations |
|---|---|---|
| `allow: public` | `iam` | **read** |
| `allow: private` | (default) | read |
| `allow: owner`, `ownerField: owner`, `identityClaim: cognito:username` | `userPools` | create, update, delete, read |
| `allow: groups` `["Admins"]` | `userPools` (`cognito:groups`) | update, delete |

**Consequence, measured: `UNLISTED` means unlisted, not private.** A guest holding the id
reads the whole bookmark — geometries included — with no login. That matches the UI's own
wording ("Private bookmark accessible only via link"), but it is worth stating plainly
before anyone treats an UNLISTED bookmark as access control.

## The four operations

All four use `$input` and select the **full Bookmark** in the response.

### `createBookmark($input: CreateBookmarkInput!)`

```
input: { scope, dataset{catalogId,yaml,provider,bucket,uri}, ownerEmail, authorId,
         authorName, title, description, viewState{lng,lat,zoom}, assets[…] }
```

`assets` carries the entire session. Measured on the session-26 bookmark: **589 assets =
582 `roi` + 4 `bg` + 1 `factor` + 1 `orientation` + 1 `bookmark_metadata`**, in a
**483,567-byte** request body (~830 B per ROI).

An ROI asset:

```jsonc
{ "title": "ROI311", "assetType": "roi",
  "options": "{\"color\":\"#4488ff\",\"expectedLoadingOption\":\"all\",
               \"status\":\"Loading\",\"geometry\":{…}}",   // JSON *string*
  "toggledOptions": "{}", "assetUrls": "{}",
  "styles": {"color":"#4488ff","radius":2.2,"opacity":0.8,"visibility":true} }
```

`options.geometry` is **already a GeoJSON `Feature`** wrapping a `MultiPolygon`
(582/582 measured), so bookmark → GeoJSON is a pass-through plus naming — no geometry
re-derivation. Response echoes everything and adds `id`, `createdAt`, `updatedAt`; the
returned `owner` is the bare `cognito:username`. The frontend then builds the share URL as
`${origin}${pathname}?bookmark=${data.id}`. The bundle also holds a **legacy retry**: if
create errors, it re-sends with `hasK2` and `alias_source` stripped from every asset.

### `updateBookmark($input: UpdateBookmarkInput!)` — metadata only

```
input: { id, title, description, scope }
```

★ **Assets and viewState are NOT re-sent, and survive untouched.** So the UI has no
"append ROIs to an existing bookmark" path at all — new ROI state means a new bookmark.
Anyone hoping to grow a bookmark incrementally has to send `assets` explicitly, which no
observed client does.

### `deleteBookmark($input: DeleteBookmarkInput!)`

```
input: { id }
```

Hard delete behind a "cannot be undone" confirm dialog. Verified: row gone, count 106 → 105.

### `listBookmarks(filter, limit, nextToken)`

Paginated (opaque `nextToken`). The catalog Bookmarks tab sends:

```
filter: { or: [ {scope:{eq:"PUBLIC"}},
                {and:[{scope:{eq:"UNLISTED"}}, {owner:{eq:"<sub>::<username>"}}]} ] }
```

⚠ **Unresolved discrepancy:** that filter spells owner `<sub>::<username>`, but the `owner`
actually stored and returned (by both `getBookmark` and `listBookmarks`) is the **bare
`<username>`** — measured over 12 items, of which 4 older PUBLIC ones have `owner: null`.
UNLISTED items still come back. A headless lister should therefore filter on `ownerEmail`,
or re-measure, rather than copying the UI's `sub::username` literal.

## Size ceiling — a measured bracket, and two numbers that are NOT the same thing

Two distinct quantities get conflated here, so keep them apart:

1. **Request-body bytes, measured on both sides.** The 582-ROI `createBookmark` request body
   was **483,567 B and it SUCCEEDED** — ~831 B/ROI. At the other end, ~**2 MB** of raw
   alpha-shape geometry **FAILED**, live, with DynamoDB's own item-size exception (recorded
   verbatim in `scripts/partition_payloads.py`'s docstring — that file lives on the
   downstream `feature/domain-partition` branch, not here):

   ```
   DynamoDB:DynamoDbException — Item size has exceeded the maximum allowed size
   ```

   So the ceiling is **bracketed**: a payload of 483,567 B goes through, ~2 MB does not.
2. **Stored DynamoDB item size, still not read directly.** DynamoDB's item limit is 400 KB
   and it applies to the *item*, not to the wire: a GraphQL request body is not the item (the
   resolver's mapping, attribute names, and any compression all sit in between), which is why
   a body larger than 400 KB could succeed at all. `scripts/partition_payloads.py --target-kb`
   therefore measures **payload-JSON bytes as a PROXY** for the stored item, and its default
   sits well under the low end of the bracket.

Deriving a ceiling honestly: **IF** the body mapped 1:1 to the stored item, 400 KB at
~831 B/ROI would cap a bookmark at roughly **480–490 ROIs** — which the successful 582-ROI
create already contradicts, so that assumption is wrong somewhere.

The original analysis separately recorded a bookmark described as *"ROI1545 setup, due to dynamoDB
limit starting only from ROI13XX+"*, i.e. someone hit *a* ceiling somewhere above 1,300
ROIs. That was not reproduced here.

**Status: ~600 ROIs per bookmark is an unverified observation, not a measured limit** — the
bracket above is in bytes, not ROIs. It is a fine place to start splitting; do not cite it as
a derived figure. Pinning the exact byte ceiling still means reading the stored item size
(e.g. a `DescribeTable`/item-size probe on the table); until then, payload-JSON bytes are the
proxy that has held on both sides of the bracket.

## Headless read — implemented and measured

`cartoagent_lite/appsync.py` (stdlib only: `urllib` + `hmac`/`hashlib` SigV4; the repo has no
third-party deps and gains none). Guest creds → `getBookmark` → GeoJSON.

**Parity vs the browser's own payload: 582/582 ROIs float-for-float identical, 5,682
vertices, same order** — compared against the `createBookmark` body the frontend itself
sent for the same session. No browser involved in the headless side.

Error surface: unknown or malformed id → `data.getBookmark: null` with **no** GraphQL error
(the wrapper raises rather than returning an empty result); a GraphQL `errors` array raises
the same way; tampered signature → HTTP 400. Asset-schema drift is a **failure, not an empty
result**: the CLI exits **2** when a bookmark HAS roi assets but fewer of them (or none)
carried usable geometry, reporting kept-vs-expected so a partial loss reads as loudly as a
total one — re-capture the shapes per this document rather than piping the short output
onward. Exit codes: **0** written / **2** partial-or-empty / **1** raised. The SigV4 chain is
checked offline against AWS's own published key-derivation vector (`tests/test_appsync.py`).

## Promotion-gate status (`appsync_graphql.md` §Promotion gate)

| # | Item | Status |
|---|---|---|
| 1 | Replay round-trips, verified, against a recorded build fingerprint | ✅ read path (`index-CSxmxyRe.js`) |
| 2 | Authorization semantics tested | ◐ guest-read semantics measured (UNLISTED readable by id); write-side authz untested |
| 3 | Error surface probed | ◐ missing / malformed id + bad signature; oversized + throttling not probed |
| 4 | **Maintainer sign-off (the CartoScope maintainers)** | ❌ **not obtained — this is why nothing here ships as a routine tool** |
| 5 | Browser-path fallback named in the docstring | ✅ `js/cartoscope_fiber.js` `findShapeArray` |
| 6 | Capture-artifact retention | ✅ shapes only in-repo; tokens/pool ids never written here |

Writes stay unimplemented **on purpose**: they need a personal login token, and item 4 is
open. The shapes above are the record, not a green light.
