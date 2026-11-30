# CartoScope AppSync GraphQL — headless-write investigation

Status: **capture COMPLETE (2026-08-11).** All four Bookmark operations plus the auth model
are recorded in `docs/appsync_findings.md`; the read path is implemented as
`cartoagent_lite/appsync.py` and measured at 582/582 geometry parity. Writes are **not**
implemented: they require a personal User Pool login token, and promotion-gate item 4
(maintainer sign-off) is open. The protocol below is kept as the method of record.

> *(Historical, 2026-08-10 — resolved by the 2026-08-11 capture.)*
> **Attempted 2026-08-10, deferred — needs a user-present session.** An autonomous run of
> the capture protocol was blocked: driving a live CartoScope session that performs *writes*
> (upload/rename/delete ROIs, save a bookmark) is not something to do unattended, and the
> harness declined it. The protocol below is unchanged and ready; it needs a session where
> the user is present to (a) authorize the browser automation, (b) confirm the throwaway
> bookmark is genuinely throwaway, and (c) be reachable if the session misbehaves.
> The same session should clear the `docs/COMPAT.md` §3 live-validation checklist, since
> both need one live tab and the same write operations.

## What is known

- CartoScope calls `*.appsync-api.us-east-1.amazonaws.com/graphql` for "dynamic queries
  (ROI operations, bookmarks)" — observed in the original analysis and never
  followed up.
- ROI *enrichment/statistics* are computed client-side from pmtiles — there is no server
  API for those, and none is needed (`roi_annotate.py` and `conditional.py` cover them headlessly).
- Therefore the value of AppSync is **persistence**: if bookmark save/load and ROI/alias
  storage ride GraphQL mutations, every browser *write* in the preference ladder collapses
  to authenticated HTTP, and the Playwright layer shrinks to drawing + live-state reads.

## Capture protocol (needs one live CartoScope session)

1. Load a **throwaway** dataset/bookmark. Start network capture (Playwright MCP
   `read_network_requests`, or DevTools → HAR export).
2. Perform one of each write while capturing, with distinct names so payloads are findable:
   save bookmark · upload one ROI · rename one ROI · delete one ROI · upload an alias TSV.
3. For every captured POST to `/graphql`, record into `docs/appsync_findings.md`:
   operation name, query/mutation text, variables **shape** (field names + types, values
   redacted), response shape, and the **auth mode**:
   - `x-api-key: da2-…` header → API-key auth. The key ships in the frontend bundle
     (grep the `main.*.js` chunk for `da2-`) — headless replay is trivial.
   - `Authorization: <JWT>` → Cognito user auth. Headless replay needs the user's token;
     record token lifetime and the refresh call. Fine for personal automation.
4. Replay each mutation with `curl` against the throwaway bookmark; confirm the effect in
   the UI. Record the **frontend build fingerprint** (bundle hash / deploy id) the capture
   ran against — the schema is only known-good for that build.
5. Also record the *read* side (bookmark fetch query) — it may return ROI geometry directly,
   which would replace the fiber-DFS reader for bookmarked state.

## Rules

- **No secrets in the repo.** Findings document shapes; captured keys/tokens/tenant IDs go
  in an untracked `local/` dir (gitignored). API keys found in a public JS bundle are still
  not committed — reference "bundle grep `da2-`" instead.
- **This is a collaborator's platform** (run by the CartoScope maintainers). Capture and
  replay stay on throwaway bookmarks and one's own session data. Before any AppSync-backed
  operation ships as a routine tool, coordinate with the CartoScope maintainers — both as
  courtesy and because the schema is theirs to change without notice.
- Every shipped AppSync operation carries a fallback to the browser path — the endpoint is
  undocumented and may change.

## Promotion gate

A mutation is promoted into `cartoagent_lite` only when ALL hold (a round-trip alone is not
enough — review finding 2026-08-10):

1. Replay round-trips and is verified in the UI, against a recorded frontend fingerprint.
2. Authorization semantics tested: expected failure on someone else's object / missing
   object; retried mutation is idempotent or its duplicate behavior is documented.
3. Error surface probed: malformed payload, oversized payload, throttling response.
4. **Maintainer sign-off** (the CartoScope maintainers) for shipping it as a routine tool — a key
   visible in a public bundle establishes reachability, not authorization.
5. A browser-path fallback exists and is named in the function's docstring.
6. Capture artifacts (HAR, tokens) have a stated retention: deleted after shape extraction;
   nothing but shapes leaves `local/`.

| Outcome of capture | Consequence |
|---|---|
| Mutations pass the gate for ROI/alias/bookmark writes | implement `cartoagent_lite/appsync.py` (stdlib `urllib`), demote `js/cartoscope_roi_io.js` to fallback |
| Only bookmark persistence rides AppSync | headless bookmark save/restore only; ROI writes stay on sandbox/Playwright paths |
| Everything is Amplify-internal/unusable | close the investigation, record why, rely on sandbox bulk UI |
