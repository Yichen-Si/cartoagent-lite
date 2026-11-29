/**
 * cartoagent-lite — js/cartoscope_fiber.js
 * The ONE React-fiber DFS + ONE MUI DataGrid apiRef walk + map/draw duck-typing
 * for CartoScope browser sessions. Public namespace: window._cartoFiber.
 *
 * @status: live-validated 2026-08-10 (new-toolbar build)
 *   All three exported functions — findShapeArray, gridApi, findMapDraw — carry a
 *   VALIDATED row in docs/COMPAT.md §3, which stays the per-function record
 *   (DESIGN §4). Re-validate against a new CartoScope build.
 *
 * All traversal constants below are versioned fallbacks calibrated against one
 * CartoScope build (recorded in docs/COMPAT.md), NOT API contracts. Every constant
 * is overridable via `opts`. Every function throws a descriptive Error on no-match
 * instead of returning undefined; gridApi additionally returns a typed
 * {status:'empty'} result when grids exist but hold no rows yet (wait-and-retry).
 *
 * Injection: Playwright `addScriptTag({path})` or paste into the console. Load this
 * file BEFORE js/cartoscope_roi_io.js (which consumes it). Functions here are
 * synchronous reads (no Promises needed); the write layer in _cartoRoiIo is
 * Promise-based.
 *
 * Registry contract (DESIGN §3): sessions set
 *   window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }
 * from the resolved catalogs registry. This read-only module does not validate the
 * catalog; write operations in js/cartoscope_roi_io.js reject on mismatch.
 *
 * Provenance: consolidated from earlier analysis code by the same author (not distributed).
 * The per-function notes cite line numbers in the original skill and script
 * files, which are not distributed. Import record: PROVENANCE.tsv.
 */
(function () {
  'use strict';

  var DEFAULTS = {
    // Fiber DFS depth cap. Source variants used 80 (x6), 100 (dispatch delete) and
    // 200 (batch enumeration). 200 chosen: superset of everything observed.
    depthCap: 200,
    // st.next hook hops per fiber node. Source variants used 40 (x7) and 50
    // (batch enumeration Method A). 40 kept per DESIGN §4; override via opts.maxHops
    // if a deep hook chain ever needs Method A's 50.
    maxHops: 40,
    // Candidate array length guard. Source variants used >10, >3, >0 and >=1.
    // >=1 chosen: the loosest that still discriminates (predicate does the real work).
    minLength: 1,
    // .return hops from a .MuiDataGrid-root element up to memoizedProps.apiRef.
    // Source variants used 25 (x3) and 30. 30 chosen: superset.
    returnDepth: 30,
    // Map/draw duck-typing walk depth (single source variant used 120).
    mapDrawDepthCap: 120
  };

  function _opt(opts, key) {
    return opts && opts[key] != null ? opts[key] : DEFAULTS[key];
  }

  function _rootFiber(opts) {
    var rootEl = (opts && opts.rootElement) || document.getElementById('root');
    if (!rootEl) {
      throw new Error('_cartoFiber: #root element not found — is this a CartoScope page?');
    }
    var key = Object.keys(rootEl).find(function (k) {
      return k.indexOf('__reactContainer$') === 0;
    });
    if (!key) {
      throw new Error('_cartoFiber: no __reactContainer$ key on #root — React 18 ' +
        'createRoot fiber not found (page still loading, or the build changed; see docs/COMPAT.md).');
    }
    return rootEl[key];
  }

  // Default shape predicate: the strict check used by 7 of 8 source variants.
  // The batch-enumeration variant's loose predicate
  // (geometry || name || coordinates || type === 'Feature') is available by
  // passing opts.predicate.
  function _defaultShapePredicate(item) {
    return !!(item && typeof item === 'object' && item.geometry && item.title);
  }

  /**
   * Shared DFS over React hook states. Collects ALL candidate shape arrays
   * (deduplicated by reference identity) together with the owning hook's
   * dispatch function when present. No early return — ambiguity must be
   * detectable so callers can error loudly instead of silently picking one
   * (DESIGN §4). Traversal semantics preserved from the sources: child AND
   * sibling recursion both consume one depth unit.
   */
  function _collectShapeArrays(opts) {
    var depthCap = _opt(opts, 'depthCap');
    var maxHops = _opt(opts, 'maxHops');
    var minLength = _opt(opts, 'minLength');
    var predicate = (opts && opts.predicate) || _defaultShapePredicate;
    var candidates = [];

    function existing(arr) {
      for (var i = 0; i < candidates.length; i++) {
        if (candidates[i].array === arr) return candidates[i];
      }
      return null;
    }

    function walk(node, depth) {
      if (!node || depth > depthCap) return;
      var st = node.memoizedState;
      var hop = 0;
      while (st && hop < maxHops) {
        var val = st.memoizedState;
        if (Array.isArray(val) && val.length >= minLength && predicate(val[0])) {
          var dispatch = (st.queue && typeof st.queue.dispatch === 'function')
            ? st.queue.dispatch : null;
          var entry = existing(val);
          if (!entry) {
            candidates.push({ array: val, dispatch: dispatch });
          } else if (!entry.dispatch && dispatch) {
            entry.dispatch = dispatch;
          }
        }
        st = st.next;
        hop++;
      }
      walk(node.child, depth + 1);
      walk(node.sibling, depth + 1);
    }

    walk(_rootFiber(opts), 0);
    return candidates;
  }

  function _describeCandidates(candidates) {
    return candidates.map(function (c) {
      var f = c.array[0] || {};
      return '{len:' + c.array.length +
        ', first:{title:' + JSON.stringify(f.title === undefined ? null : f.title) +
        ', keys:[' + Object.keys(f).slice(0, 6).join(',') + ']}' +
        (c.dispatch ? ', dispatch:yes' : ', dispatch:no') + '}';
    }).join('; ');
  }

  /**
   * findShapeArray(opts) → Array (the live ROI/shape state array)
   *
   * React-18 __reactContainer$ DFS for the hook-state array whose first element
   * satisfies the shape predicate (default: .geometry && .title).
   *
   * opts: { depthCap=200, maxHops=40, minLength=1, predicate, rootElement }
   *
   * Throws on zero candidates AND on multiple distinct candidates — never picks
   * silently. If the session legitimately has fewer ROIs than opts.minLength
   * (e.g. an empty session), that is indistinguishable from "not found".
   *
   * Consolidated from 7 source variants (one row each in PROVENANCE.tsv):
   *   cartoscope-roi-geojson SKILL.md L37-99 (len>10) and L349-385 (len>=1);
   *   cartoscope-burst-draw SKILL.md L67-89, L352-365, L457-490 (len>10);
   *   cartoscope-xr-segmentation SKILL.md L82-127 (len>0);
   *   cartoscope-annotate-roi SKILL.md L1525-1565 (Method A: depth 200, len>3,
   *   loose predicate — reachable via opts.predicate).
   */
  function findShapeArray(opts) {
    var candidates = _collectShapeArrays(opts);
    if (candidates.length === 0) {
      throw new Error('_cartoFiber.findShapeArray: no shape array found in the fiber tree. ' +
        'Ensure ROIs are loaded (bookmark restored or ROI drawn) and the map has finished ' +
        'loading. If ROIs are visibly present, the build may have changed — tune ' +
        'opts.{depthCap,maxHops,minLength,predicate} (see docs/COMPAT.md).');
    }
    if (candidates.length > 1) {
      throw new Error('_cartoFiber.findShapeArray: ' + candidates.length +
        ' distinct candidate shape arrays found — refusing to pick one silently ' +
        '(DESIGN §4). Tighten opts.predicate or opts.minLength. Candidates: ' +
        _describeCandidates(candidates));
    }
    return candidates[0].array;
  }

  /**
   * RETIRED 2026-08-11 — _shapeDispatch(opts) → { shapes: Array, dispatch: Function }
   *
   * No consumer since the Manage-panel rewrite of deleteRois; retained only as a
   * documented fallback. Do not call from skills or new code.
   *
   * Finds the shape-state hook that also exposes its React useState dispatch
   * (st.queue.dispatch), for whole-array rewrites (bulk delete). Kept OFF the
   * public _cartoFiber namespace: React state-hook dispatch is a last-resort,
   * fragile write path (DESIGN §4), and the shipped Manage panel is its successor —
   * the dispatch version reported `{deleted:2, kept:582}` while both ROIs remained
   * (COMPAT §3, deleteRois row).
   *
   * Source variant: cartoscope-burst-draw SKILL.md L560-593 (Step 4d, depth cap
   * 100 → consolidated 200 superset).
   */
  function _shapeDispatch(opts) {
    var withDispatch = _collectShapeArrays(opts).filter(function (c) { return !!c.dispatch; });
    if (withDispatch.length === 0) {
      throw new Error('_cartoFiber(internal).shapeDispatch: no shape-array hook with a ' +
        'dispatch function found. Ensure ROIs are loaded; if they are, the hook layout ' +
        'may have changed (see docs/COMPAT.md).');
    }
    if (withDispatch.length > 1) {
      throw new Error('_cartoFiber(internal).shapeDispatch: ' + withDispatch.length +
        ' dispatch-bearing shape arrays found — refusing to pick one silently. ' +
        'Candidates: ' + _describeCandidates(withDispatch));
    }
    return { shapes: withDispatch[0].array, dispatch: withDispatch[0].dispatch };
  }

  // Grid presets: identify MUI DataGrids by FIRST-ROW COLUMN SHAPE, never by DOM
  // index (grids remount on tab switches and panel changes). Preset table from
  // cartoscope-annotate-roi SKILL.md L115-135.
  var GRID_PRESETS = {
    roiEnrichment: function (row) { return !!row && ('roiCount' in row); },   // ROI Gene/Factor View
    conditional: function (row) { return !!row && ('roi1Count' in row); },    // Compare > Conditional
    factorOverview: function (row) { return !!row && ('alias' in row) && ('topN' in row); },
    geneOverview: function (row) { return !!row && ('gene' in row) && ('gn' in row); }
  };

  function _apiRefOf(gridEl, returnDepth) {
    var key = Object.keys(gridEl).find(function (k) {
      return k.indexOf('__reactFiber$') === 0;
    });
    if (!key) return null;
    var node = gridEl[key];
    for (var d = 0; d < returnDepth && node; d++) {
      if (node.memoizedProps && node.memoizedProps.apiRef && node.memoizedProps.apiRef.current) {
        return node.memoizedProps.apiRef.current;
      }
      node = node.return;
    }
    return null;
  }

  /**
   * gridApi(matcher, opts) →
   *   { status:'ok', api, element, rowsCount, firstRow }   — exactly one grid matches
   *   { status:'empty', gridsPresent, gridsWithApi, gridsEmpty, note }
   *       — grid(s) present but no rows yet (loading): a DEFINED state so callers
   *         wait-and-retry instead of misidentifying (DESIGN §4). Not an error.
   *
   * matcher: preset name ('roiEnrichment' | 'conditional' | 'factorOverview' |
   * 'geneOverview') or a function(firstRow, api, gridEl) → boolean.
   * opts: { returnDepth=30, rootElement }
   *
   * Throws when: no grids on the page; no apiRef reachable; multiple grids match;
   * or grids have data but none match (message lists the first-row shapes seen).
   * The fiber key is resolved per element (not cached from grids[0]).
   *
   * Consolidated from: cartoscope-annotate-roi SKILL.md L399-434 (returnDepth 25,
   * roiCount), L1096-1106 (roi1Count, no pixel gate), L1656-1690 (batch variant);
   * the original batch-Conditional script L96-131 (returnDepth 30; its r.x 1300-1500
   * pixel gate REMOVED — column-shape matching only, per DESIGN §4).
   */
  function gridApi(matcher, opts) {
    var returnDepth = _opt(opts, 'returnDepth');
    var scope = (opts && opts.rootElement) || document;
    var fn, label;
    if (typeof matcher === 'function') {
      fn = matcher;
      label = matcher.name || '<custom matcher>';
    } else if (typeof matcher === 'string') {
      fn = GRID_PRESETS[matcher];
      label = matcher;
      if (!fn) {
        throw new Error('_cartoFiber.gridApi: unknown preset "' + matcher + '". Known presets: ' +
          Object.keys(GRID_PRESETS).join(', ') + ' — or pass a function(firstRow, api, gridEl).');
      }
    } else {
      throw new Error('_cartoFiber.gridApi: matcher must be a preset name or a function.');
    }

    var grids = scope.querySelectorAll('.MuiDataGrid-root');
    if (grids.length === 0) {
      throw new Error('_cartoFiber.gridApi: no .MuiDataGrid-root on the page — open the ' +
        'panel whose grid you need before extracting.');
    }

    var matches = [];
    var empties = 0;
    var withApi = 0;
    var shapesSeen = [];
    for (var i = 0; i < grids.length; i++) {
      var api = _apiRefOf(grids[i], returnDepth);
      if (!api) continue;
      withApi++;
      if (api.getRowsCount() === 0) { empties++; continue; }
      var ids = api.getAllRowIds();
      var first = api.getRow(ids[0]);
      shapesSeen.push(Object.keys(first || {}).join(','));
      if (fn(first, api, grids[i])) {
        matches.push({ api: api, element: grids[i], rowsCount: api.getRowsCount(), firstRow: first });
      }
    }

    if (matches.length === 1) {
      return {
        status: 'ok',
        api: matches[0].api,
        element: matches[0].element,
        rowsCount: matches[0].rowsCount,
        firstRow: matches[0].firstRow
      };
    }
    if (matches.length > 1) {
      throw new Error('_cartoFiber.gridApi: ' + matches.length + ' grids match "' + label +
        '" — refusing to pick one silently. Scope with opts.rootElement or use a stricter matcher.');
    }
    if (empties > 0) {
      return {
        status: 'empty',
        api: null,
        element: null,
        gridsPresent: grids.length,
        gridsWithApi: withApi,
        gridsEmpty: empties,
        note: 'grid present but empty/loading — wait and retry (typed state, not an error)'
      };
    }
    if (withApi === 0) {
      throw new Error('_cartoFiber.gridApi: ' + grids.length + ' grid element(s) present but no ' +
        'apiRef reachable within ' + returnDepth + ' .return hops — raise opts.returnDepth, or ' +
        'the MUI/React build changed (see docs/COMPAT.md).');
    }
    throw new Error('_cartoFiber.gridApi: ' + withApi + ' grid(s) with data, none match "' + label +
      '". First-row shapes seen: [' + shapesSeen.join(' | ') + ']');
  }

  /**
   * findMapDraw(opts) → { map, draw }
   *
   * Duck-typed search for the MapLibre GL map instance (getZoom/on/getCanvas) and
   * the Draw control (getAll/deleteAll/add) via fiber refs and hook states. They
   * are NOT pre-exposed as window globals. First match wins (single source
   * variant; no ambiguity semantics defined for map/draw). Returns the pair —
   * deliberately does NOT cache onto window (the source set window._csMap /
   * window._csDraw as a side effect; callers now cache if they need persistence).
   *
   * opts: { mapDrawDepthCap=120, maxHops=40, rootElement }
   *
   * Throws (naming which handle is missing) when the map has not finished
   * loading — wait until the zoom indicator shows a number, then retry.
   *
   * Source variant: cartoscope-burst-draw SKILL.md L99-143 (Step 1.5).
   */
  function findMapDraw(opts) {
    var depthCap = _opt(opts, 'mapDrawDepthCap');
    var maxHops = _opt(opts, 'maxHops');
    var map = null;
    var draw = null;

    function consider(v) {
      if (!v || typeof v !== 'object') return;
      if (!map && typeof v.getZoom === 'function' && typeof v.on === 'function' &&
          typeof v.getCanvas === 'function') {
        map = v;
      }
      if (!draw && typeof v.getAll === 'function' && typeof v.deleteAll === 'function' &&
          typeof v.add === 'function') {
        draw = v;
      }
    }

    function walk(node, depth) {
      if (!node || depth > depthCap || (map && draw)) return;
      if (node.ref && node.ref.current) consider(node.ref.current);
      var st = node.memoizedState;
      var hop = 0;
      while (st && hop < maxHops) {
        var v = st.memoizedState;
        if (v) {
          consider(v);
          if (v.current) consider(v.current);
        }
        st = st.next;
        hop++;
      }
      walk(node.child, depth + 1);
      if (!map || !draw) walk(node.sibling, depth + 1);
    }

    walk(_rootFiber(opts), 0);

    if (!map && !draw) {
      throw new Error('_cartoFiber.findMapDraw: neither map nor draw control found — the map ' +
        'is likely still loading. Wait until the zoom indicator shows a number, then retry.');
    }
    if (!map) {
      throw new Error('_cartoFiber.findMapDraw: draw control found but no map instance — ' +
        'unexpected state; raise opts.mapDrawDepthCap or see docs/COMPAT.md.');
    }
    if (!draw) {
      throw new Error('_cartoFiber.findMapDraw: map found but no draw control — the draw ' +
        'plugin may not be initialized yet; retry after the map fully loads.');
    }
    return { map: map, draw: draw };
  }

  window._cartoFiber = {
    findShapeArray: findShapeArray,
    gridApi: gridApi,
    findMapDraw: findMapDraw
  };

  // RETIRED 2026-08-11 — no consumer since the Manage-panel rewrite of deleteRois;
  // retained only as a documented fallback. Do not call from skills or new code.
  // Still NOT part of the public _cartoFiber API and not a general write primitive
  // (DESIGN §4: React state-hook dispatch stays internal; the shipped Manage panel
  // is the successor).
  window.__cartoFiberInternal = { shapeDispatch: _shapeDispatch };
})();
