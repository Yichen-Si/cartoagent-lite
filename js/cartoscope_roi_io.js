/**
 * cartoagent-lite — js/cartoscope_roi_io.js
 * CartoScope ROI I/O over the live browser session: bulk upload (file-input
 * injection), GeoJSON FeatureCollection download, and Manage-panel delete and
 * rename. Public namespace: window._cartoRoiIo (all four functions return
 * Promises).
 *
 * @status: partially live-validated — per FUNCTION, see docs/COMPAT.md §3
 *   Some exports have a VALIDATED row there (with date + CartoScope build), the rest
 *   are pending, and uploadRois is validated for a SINGLE-ROI call only; this tag is
 *   deliberately not a claim about any one of them. Check the row for the function
 *   you are about to call (DESIGN §4).
 *
 * The sandbox Manage panel HAS SHIPPED to production (COMPAT §1), and delete and
 * rename now drive it. Delete used to write React state directly and reported
 * {deleted: 2} while deleting nothing — this build keeps ROI state in two stores
 * and the dispatch reached only one. Both functions therefore verify their effect
 * against the panel before resolving.
 *
 * Dependencies (load order): js/cartoscope_fiber.js (downloadRoisGeojson) and
 * js/cartoscope_ui.js (deleteRois, renameRois) must be injected BEFORE calling
 * those functions; missing modules throw descriptive errors at call time.
 *
 * Registry contract (DESIGN §3): the session must set
 *   window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }
 * from the resolved catalogs registry. The functions that address S3 or embed a
 * dataset id — uploadRois, downloadRoisGeojson — require opts.catalogId and throw
 * on mismatch with window._cartoCatalog (double-entry check — the
 * caller states which dataset it thinks it is operating on; the session config
 * states which dataset is loaded). uploadRois additionally checks every ROI
 * payload's own catalogId: CartoScope's handler rejects mismatches with
 * "Mismatch dataset id", and an ARRAY payload fails the same way because
 * parsed.catalogId is undefined on arrays — one object per file, always.
 * deleteRois/renameRois take no catalogId: they act on whatever session is
 * loaded, address nothing, and gain no safety from a check they cannot enforce.
 *
 * Provenance: consolidated from earlier analysis code by the same author (not distributed).
 * The per-function notes cite line numbers in the original skill and script
 * files, which are not distributed. Import record: PROVENANCE.tsv.
 */
(function () {
  'use strict';

  var DEFAULTS = {
    // Upload dispatch interval, ms. Measured value used by every source variant
    // (2.5 s). Actual wall-clock throughput is ~5 s/ROI: CartoScope's synchronous
    // tile fetch + SGE computation adds ~2.5 s on top of the interval.
    intervalMs: 2500,
    // Post-dispatch verification (uploadRois): how long to wait for every
    // dispatched title to appear in the live shape array, and the poll step.
    verifyTimeoutMs: 8000,
    verifyPollMs: 250
    // popoverTimeoutMs / popoverPollMs / stepDelayMs / drawerSettleMs /
    // renameRowClimb / settingsButtonIndex died with the settings-popover rename
    // path (2026-08-11). The Manage-panel functions take their own timeouts.
  };

  // File-input selector — MUST stay exactly this (DESIGN §4): CartoScope keeps
  // several hidden file inputs and the generic 'input[type="file"]' can resolve
  // to the alias-TSV input, making uploads fail SILENTLY (no error, no ROI).
  // Chosen over one source variant's dot-less 'accept*="geojson"' (3 of 4
  // variants used the dot form; it is the stricter discriminator).
  var FILE_INPUT_SELECTOR = 'input[type="file"][accept*=".geojson"]';

  function _requireCatalog(opts, fnName) {
    var cat = window._cartoCatalog;
    if (!cat || !cat.catalogId) {
      throw new Error('_cartoRoiIo.' + fnName + ': window._cartoCatalog is not set. Set it once ' +
        'per session from the resolved catalogs registry (DESIGN §3), e.g. ' +
        'window._cartoCatalog = { catalogId: "<catalog-id>", zoomLevel: <zoom> }.');
    }
    var given = opts && opts.catalogId;
    if (!given) {
      throw new Error('_cartoRoiIo.' + fnName + ': opts.catalogId is required (double-entry ' +
        'check against window._cartoCatalog).');
    }
    if (given !== cat.catalogId) {
      throw new Error('_cartoRoiIo.' + fnName + ': catalogId mismatch — opts.catalogId="' + given +
        '" but the session declares window._cartoCatalog.catalogId="' + cat.catalogId +
        '". Refusing a cross-dataset operation.');
    }
    return cat;
  }

  function _requireFiber(fnName) {
    if (!window._cartoFiber) {
      throw new Error('_cartoRoiIo.' + fnName + ': js/cartoscope_fiber.js is not loaded — ' +
        'inject it (addScriptTag) before this operation.');
    }
    return window._cartoFiber;
  }

  function _requireUi(fnName) {
    if (!window._cartoUi) {
      throw new Error('_cartoRoiIo.' + fnName + ': js/cartoscope_ui.js is not loaded — ' +
        'inject it (addScriptTag) before this operation.');
    }
    return window._cartoUi;
  }

  function _opt(opts, key) {
    return opts && opts[key] != null ? opts[key] : DEFAULTS[key];
  }

  /**
   * uploadRois(rois, opts) → Promise<{uploaded, dispatched, attempted, missing,
   *                                   errors, verifyError?, elapsedS, perRoiS}>
   *
   * Bulk-upload CartoScope-native single-ROI objects via programmatic file-input
   * injection: Blob → File → DataTransfer → 'change', one ROI per file (the
   * handler reads files[0] only), default 2.5 s dispatch interval
   * (opts.intervalMs; expect ~5 s/ROI wall-clock — see DEFAULTS note). The file
   * input is RE-QUERIED per dispatch: CartoScope consumes it per upload, and the
   * detached-node reuse was the measured cause of "20 dispatched, 1 landed"
   * (COMPAT §uploadRois).
   *
   * `dispatched` counts change events that fired; `uploaded` counts ROIs
   * VERIFIED in the live shape array (per-title count delta vs a pre-upload
   * snapshot, polled up to opts.verifyTimeoutMs) — a dispatch CartoScope
   * rejects internally is invisible to `errors`, so dispatch alone proves
   * nothing. Titles that never appear are listed in `missing`. When the shape
   * array is unreadable (fiber module absent), `uploaded`/`missing` are null
   * and `verifyError` says so — an explicit "not verified", never a fake count.
   *
   * Each element of `rois` must be a single object (NOT an array) shaped like
   * cartoagent_lite/roi_convert.py output: { catalogId, expectedLoadingOption, zoomLevel,
   * title, color, geometry: {type:'Feature', properties, geometry} }. All
   * payloads are validated upfront against opts.catalogId / window._cartoCatalog;
   * any mismatch rejects before the first dispatch.
   *
   * Preconditions (rejected with descriptive errors): ROI panel open (the
   * .geojson input exists only then) and dataset fully loaded (otherwise
   * CartoScope raises "Invalid dataset").
   *
   * Sources: cartoscope-roi-geojson SKILL.md L249-315 (Mode B staged loop);
   * cartoscope-xr-segmentation SKILL.md L223-270 (addScriptTag loop with
   * elapsed/per-ROI timing — timing adopted); cartoscope-burst-draw SKILL.md
   * L180-200 (single uploadROI; dot-less selector variant NOT adopted) and
   * L610-630 (Step 4e batch loop).
   */
  function uploadRois(rois, opts) {
    return new Promise(function (resolve, reject) {
      var fnName = 'uploadRois';
      _requireCatalog(opts, fnName);

      if (!Array.isArray(rois) || rois.length === 0) {
        reject(new Error('_cartoRoiIo.uploadRois: rois must be a non-empty array of ' +
          'CartoScope-native single-ROI objects.'));
        return;
      }
      for (var i = 0; i < rois.length; i++) {
        var r = rois[i];
        if (!r || typeof r !== 'object' || Array.isArray(r)) {
          reject(new Error('_cartoRoiIo.uploadRois: rois[' + i + '] is not a single ROI object. ' +
            'Arrays are rejected by CartoScope with "Mismatch dataset id" (catalogId is ' +
            'undefined on an array) — one object per file.'));
          return;
        }
        if (r.catalogId !== opts.catalogId) {
          reject(new Error('_cartoRoiIo.uploadRois: rois[' + i + '] (title "' + r.title +
            '") carries catalogId "' + r.catalogId + '" != opts.catalogId "' + opts.catalogId +
            '" — CartoScope would reject it with "Mismatch dataset id".'));
          return;
        }
        if (!r.title || !r.geometry) {
          reject(new Error('_cartoRoiIo.uploadRois: rois[' + i + '] is missing title and/or ' +
            'geometry.'));
          return;
        }
      }

      if (!document.querySelector(FILE_INPUT_SELECTOR)) {
        reject(new Error('_cartoRoiIo.uploadRois: no ' + FILE_INPUT_SELECTOR + ' in the DOM — ' +
          'open the ROI panel first (the .geojson input only exists while it is open).'));
        return;
      }

      // Pre-upload snapshot: uploads are verified by per-title count DELTA, so
      // a pre-existing same-titled ROI cannot mask a failed upload.
      var preCounts = null, preErr = null;
      try {
        preCounts = _titleCounts(_requireFiber(fnName).findShapeArray(opts));
      } catch (e) { preErr = e; }
      // Refuse to add to a session that already holds duplicate titles: this build
      // restores bookmarked ROIs as `roi-bookmark-<title>`, so same-titled ROIs share
      // a React key and the layer list duplicates their rows on EVERY re-render —
      // each upload adds a row (COMPAT §1, measured 2026-09-04). State is unaffected;
      // the session just becomes unreadable. Override with opts.allowDuplicateTitles.
      if (preCounts && !(opts && opts.allowDuplicateTitles)) {
        var dupTitles = Object.keys(preCounts).filter(function (t) { return preCounts[t] > 1; });
        if (dupTitles.length) {
          reject(new Error('_cartoRoiIo.uploadRois: the live session already holds duplicate ROI ' +
            'titles (' + dupTitles.join(', ') + ') and every upload multiplies their layer rows ' +
            'on this build. Start from a base without duplicates (the zero-ROI launch URL, or ' +
            'rename one of each pair in Manage) or pass opts.allowDuplicateTitles.'));
          return;
        }
      }

      var intervalMs = _opt(opts, 'intervalMs');
      var idx = 0;
      var errors = [];
      var start = Date.now();

      function finish() {
        var elapsedS = (Date.now() - start) / 1000;
        var out = {
          attempted: rois.length,
          dispatched: rois.length - errors.length,
          errors: errors,
          elapsedS: Number(elapsedS.toFixed(1)),
          perRoiS: Number((elapsedS / rois.length).toFixed(1))
        };
        if (preCounts === null) {
          out.uploaded = null;
          out.missing = null;
          out.verifyError = 'live state not checked: ' +
            String((preErr && preErr.message) || preErr);
          resolve(out);
          return;
        }
        var erroredIdx = {};
        for (var e2 = 0; e2 < errors.length; e2++) erroredIdx[errors[e2].index] = true;
        var wanted = {};
        for (var w = 0; w < rois.length; w++) {
          if (erroredIdx[w]) continue;
          wanted[rois[w].title] = (wanted[rois[w].title] || 0) + 1;
        }
        function measure() {
          var now = _titleCounts(_requireFiber(fnName).findShapeArray(opts));
          var verified = 0, missing = [];
          for (var t in wanted) {
            var got = (now[t] || 0) - (preCounts[t] || 0);
            if (got >= wanted[t]) { verified += wanted[t]; }
            else { verified += Math.max(0, got); missing.push(t); }
          }
          return { verified: verified, missing: missing };
        }
        _pollFor(function () {
          try {
            var m = measure();
            return m.missing.length === 0 ? m : null;
          } catch (e) { return null; }
        }, _opt(opts, 'verifyTimeoutMs'), _opt(opts, 'verifyPollMs')).then(function (ok) {
          try {
            var m = ok || measure();
            out.uploaded = m.verified;
            out.missing = m.missing;
          } catch (e) {
            out.uploaded = null;
            out.missing = null;
            out.verifyError = 'live state unreadable after dispatch: ' +
              String((e && e.message) || e);
          }
          resolve(out);
        });
      }

      function next() {
        if (idx >= rois.length) {
          finish();
          return;
        }
        var roi = rois[idx];
        try {
          // Re-query EVERY time: CartoScope consumes the input per upload, and
          // feeding the stale node dispatches into a detached element — the
          // measured "20 dispatched, 1 landed" false success (COMPAT §uploadRois).
          var input = document.querySelector(FILE_INPUT_SELECTOR);
          if (!input) {
            throw new Error('the ' + FILE_INPUT_SELECTOR + ' input disappeared mid-run ' +
              '(ROI panel closed?)');
          }
          var blob = new Blob([JSON.stringify(roi)], { type: 'application/json' });
          var file = new File([blob], roi.title + '.geojson', { type: 'application/json' });
          var dt = new DataTransfer();
          dt.items.add(file);
          input.files = dt.files;
          input.dispatchEvent(new Event('change', { bubbles: true }));
        } catch (e) {
          errors.push({ index: idx, title: roi.title, message: String(e && e.message || e) });
        }
        idx++;
        setTimeout(next, intervalMs);
      }

      next();
    });
  }

  /**
   * duplicateTitles(opts) → { title: count } for every title that occurs more than
   * once in the live shape array; {} when none (a zero-ROI session counts as none).
   * Run it BEFORE uploading onto a bookmark: see the guard in uploadRois.
   */
  function duplicateTitles(opts) {
    var shapes;
    try { shapes = _requireFiber('duplicateTitles').findShapeArray(opts); }
    catch (e) { if (/no shape array/.test(String(e && e.message))) return {}; throw e; }
    var counts = _titleCounts(shapes), dups = {};
    for (var t in counts) if (counts[t] > 1) dups[t] = counts[t];
    return dups;
  }

  function _titleCounts(shapes) {
    var counts = {};
    for (var i = 0; i < shapes.length; i++) {
      var t = shapes[i] && shapes[i].title;
      if (t != null) counts[t] = (counts[t] || 0) + 1;
    }
    return counts;
  }

  /**
   * downloadRoisGeojson(opts) → Promise<FeatureCollection>
   *
   * Read every ROI from the live session (via _cartoFiber.findShapeArray — the
   * ROI panel does NOT need to be open) and build a standard GeoJSON
   * FeatureCollection. Feature properties: { id (with any 'roi-bookmark-' prefix
   * stripped), title, color, status }; geometry unwrapped from CartoScope's
   * nested Feature ({...geometry.geometry} when present). Shapes without
   * geometry are skipped, matching the sources. Coordinates are map spatial
   * units (µm), not lon/lat.
   *
   * Shape objects carrying their own catalogId are cross-checked against
   * opts.catalogId; any mismatch rejects (a different dataset is loaded than the
   * caller believes).
   *
   * opts: { catalogId (required), padTo=0, + findShapeArray opts (depthCap,
   * maxHops, minLength, predicate) passed through }. padTo > 0 appends a `_pad`
   * filler property so the serialized result exceeds padTo characters — a
   * harness accommodation; WHY (and the temp-file parse recipe) is documented
   * once, in the skills/cartoscope-roi-geojson exemplar skill, not here.
   *
   * Sources: cartoscope-roi-geojson SKILL.md L37-105 (Mode A builder + padding);
   * cartoscope-xr-segmentation SKILL.md L148-180 (all-ROI variant).
   */
  function downloadRoisGeojson(opts) {
    return new Promise(function (resolve, reject) {
      var fnName = 'downloadRoisGeojson';
      try {
        _requireCatalog(opts, fnName);
        var fiber = _requireFiber(fnName);
        var shapes = fiber.findShapeArray(opts);

        var features = [];
        for (var i = 0; i < shapes.length; i++) {
          var r = shapes[i];
          if (!r.geometry) continue;
          if (r.catalogId && r.catalogId !== opts.catalogId) {
            reject(new Error('_cartoRoiIo.downloadRoisGeojson: loaded ROI "' + r.title +
              '" carries catalogId "' + r.catalogId + '" != opts.catalogId "' + opts.catalogId +
              '" — a different dataset is loaded than expected.'));
            return;
          }
          var geom = r.geometry.geometry || r.geometry;
          features.push({
            type: 'Feature',
            properties: {
              id: r.id ? String(r.id).replace(/^roi-bookmark-/, '') : r.title,
              title: r.title,
              color: r.color,
              status: r.status || null
            },
            geometry: { type: geom.type, coordinates: geom.coordinates }
          });
        }

        var fc = { type: 'FeatureCollection', features: features };
        var padTo = (opts && opts.padTo) || 0;
        if (padTo > 0) {
          var needed = padTo - JSON.stringify(fc).length;
          if (needed > 0) fc._pad = new Array(needed + 1).join('X');
        }
        resolve(fc);
      } catch (e) {
        reject(e);
      }
    });
  }

  // ===========================================================================
  // Manage-panel write path (replaces React state dispatch — DESIGN §7)
  //
  // Measured 2026-08-10 on the production build: the dispatch path reported
  // {deleted: 2, kept: 582} while both ROIs stayed on screen. This build keeps ROI
  // state in TWO places — the fiber shape array the layer list renders from, and
  // the Manage panel's own store — so writing one leaves the other authoritative
  // and the caller is told a lie. A UI action updates both.
  //
  // Because that failure was a FALSE SUCCESS, every function below re-reads the
  // panel after acting and resolves only on the observed effect. Neither takes
  // opts.catalogId: they address no S3 object and embed no dataset id, they act on
  // whatever session is loaded (DESIGN §3).
  // ===========================================================================

  var MANAGE_DELETE_ARIA = 'Delete selected ROIs';
  var MANAGE_RENAME_ARIA = 'Rename selected ROI';
  var MANAGE_CLIMB = 8;
  // Per-operation, never one shared list: a rename dialog that happens to carry a
  // Delete button must not be "confirmed" by clicking it.
  var CONFIRM_DELETE = ['Delete', 'Confirm', 'Yes', 'OK'];
  var CONFIRM_RENAME = ['Rename', 'Save', 'Confirm', 'OK', 'Yes'];

  function _delay(ms) {
    return new Promise(function (resolve) { setTimeout(resolve, ms); });
  }

  // Poll `probe` until truthy. Resolves with the probe value, or null on timeout —
  // callers decide whether a timeout is fatal, since the effect check does.
  function _pollFor(probe, timeoutMs, intervalMs) {
    var t0 = Date.now();
    return new Promise(function (resolve) {
      (function check() {
        var v = null;
        try { v = probe(); } catch (e) { v = null; }
        if (v) { resolve(v); return; }
        if (Date.now() - t0 > timeoutMs) { resolve(null); return; }
        setTimeout(check, intervalMs);
      })();
    });
  }

  /**
   * Locate the ROI Manage panel: the nearest ancestor of the "Delete selected
   * ROIs" action that also owns the ROI checkbox list. Content-addressed by
   * aria-label plus structure — never by position.
   *
   * Returns a Promise, because the panel can be briefly unreachable for a benign
   * reason: a dialog just confirmed (rename) leaves its backdrop over the panel
   * for an unmount frame or two. So this WAITS up to `panelReadyMs` for the panel
   * to become hit-testable instead of failing on the first frame — and if it never
   * does, it says which of the two causes it is (slid off-screen = drawer closed,
   * vs covered = a modal is still up), because the remedies differ.
   *
   * Presence is not enough: this build slides the closed drawer out of the
   * viewport rather than unmounting it, so `offsetParent` and
   * `getBoundingClientRect()` both report a closed panel as visible.
   */
  function _managePanel(fnName, opts) {
    return Promise.resolve().then(function () {
      var ui = _requireUi(fnName);
      var root = (opts && opts.root) || document;
      var panelReadyMs = (opts && opts.panelReadyMs) || 2500;
      var pollMs = (opts && opts.pollMs) || 150;
      var buttons = root.querySelectorAll('button');
      var action = null;
      for (var i = 0; i < buttons.length; i++) {
        if ((buttons[i].getAttribute('aria-label') || '') === MANAGE_DELETE_ARIA) {
          action = buttons[i];
          break;
        }
      }
      if (!action) {
        throw new Error('_cartoRoiIo.' + fnName + ': the ROI Manage panel is not mounted (no button ' +
          'with aria-label "' + MANAGE_DELETE_ARIA + '"). Open the ROI drawer and its Manage tab ' +
          'first: _cartoFlows.ensureRoiPanel({ tab: "Manage" }).');
      }

      return _pollFor(function () { return ui.isInteractable(action); }, panelReadyMs, pollMs)
        .then(function (ready) {
          if (!ready) {
            var r = action.getBoundingClientRect();
            var cx = r.left + r.width / 2;
            var offScreen = cx > window.innerWidth || cx < 0;
            var top = offScreen ? null : document.elementFromPoint(cx, r.top + r.height / 2);
            throw new Error('_cartoRoiIo.' + fnName + ': the Manage panel is mounted but not ' +
              'reachable after ' + panelReadyMs + 'ms — ' + (offScreen
                ? ('it is parked off-screen (centre x=' + Math.round(cx) + ', viewport ' +
                   window.innerWidth + '), i.e. the ROI drawer is CLOSED. Call ' +
                   '_cartoFlows.ensureRoiPanel({ tab: "Manage" }) first.')
                : ('something is covering it (topmost element at its centre: ' +
                   (top ? top.tagName + '.' + String(top.className || '').slice(0, 40) : 'none') +
                   '). Dismiss the open dialog/backdrop, then retry.')));
          }
          var panel = action;
          for (var c = 0; c < MANAGE_CLIMB && panel; c++) {
            if (panel.querySelectorAll('input[type="checkbox"]').length >= 3) break;
            panel = panel.parentElement;
          }
          if (!panel || panel.querySelectorAll('input[type="checkbox"]').length < 3) {
            throw new Error('_cartoRoiIo.' + fnName + ': found the Manage actions but no ROI ' +
              'checkbox list within ' + MANAGE_CLIMB + ' ancestors — the panel layout changed.');
          }
          return { panel: panel, actions: root, ui: ui };
        });
    });
  }

  function _manageAction(scope, aria, fnName) {
    var buttons = (scope || document).querySelectorAll('button');
    for (var i = 0; i < buttons.length; i++) {
      if ((buttons[i].getAttribute('aria-label') || '') === aria) return buttons[i];
    }
    throw new Error('_cartoRoiIo.' + fnName + ': no Manage action with aria-label "' + aria + '".');
  }

  // Row lookup by EXACT title: the childless leaf whose trimmed text equals the
  // title, climbed to the ancestor owning exactly one checkbox. Exact match, not
  // prefix — "ROI1" must never resolve to "ROI10". Ambiguity throws rather than
  // picking one, because both callers here are destructive.
  function _findManageRow(panel, title) {
    var leaves = panel.querySelectorAll('p, span, div');
    var rows = [];
    for (var i = 0; i < leaves.length; i++) {
      var leaf = leaves[i];
      if (leaf.children.length !== 0) continue;
      if ((leaf.textContent || '').trim() !== title) continue;
      var node = leaf;
      for (var c = 0; c < MANAGE_CLIMB && node && node !== panel; c++) {
        var boxes = node.querySelectorAll('input[type="checkbox"]');
        if (boxes.length === 1) {
          if (rows.indexOf(node) < 0) rows.push(node);
          break;
        }
        if (boxes.length > 1) break; // climbed past the row into the list
        node = node.parentElement;
      }
    }
    if (rows.length > 1) {
      throw new Error('_cartoRoiIo: "' + title + '" matches ' + rows.length + ' Manage rows — ' +
        'refusing to act on an ambiguous title.');
    }
    return rows[0] || null;
  }

  function _checkedCount(panel) {
    return panel.querySelectorAll('input[type="checkbox"]:checked').length;
  }

  function _boxCount(panel) {
    return panel.querySelectorAll('input[type="checkbox"]').length;
  }

  // Select exactly `rows`, refusing to start from a dirty selection — a
  // pre-existing tick would be swept into a delete the caller never asked for.
  function _selectRows(panel, rows, fnName) {
    var already = _checkedCount(panel);
    if (already !== 0) {
      throw new Error('_cartoRoiIo.' + fnName + ': ' + already + ' Manage rows are already ' +
        'selected. Refusing to act on a selection this call did not make — clear it first.');
    }
    for (var i = 0; i < rows.length; i++) {
      var box = rows[i].row.querySelector('input[type="checkbox"]');
      if (!box.checked) box.click();
    }
    for (var j = 0; j < rows.length; j++) {
      if (!rows[j].row.querySelector('input[type="checkbox"]').checked) {
        throw new Error('_cartoRoiIo.' + fnName + ': the checkbox for "' + rows[j].title +
          '" did not take the click — aborting before the destructive step.');
      }
    }
  }

  function _clearSelection(panel) {
    var boxes = panel.querySelectorAll('input[type="checkbox"]:checked');
    for (var i = 0; i < boxes.length; i++) boxes[i].click();
  }

  // Some Manage actions raise a confirm dialog; some act immediately. Click the
  // confirming button if one shows up, otherwise carry on — the effect check
  // downstream is what decides success either way.
  function _confirmIfPrompted(accepted, timeoutMs, pollMs) {
    return _pollFor(function () {
      var dialogs = document.querySelectorAll('[role="dialog"]');
      for (var i = 0; i < dialogs.length; i++) {
        var buttons = dialogs[i].querySelectorAll('button');
        for (var j = 0; j < buttons.length; j++) {
          var text = (buttons[j].textContent || '').trim();
          if (accepted.indexOf(text) >= 0) return buttons[j];
        }
      }
      return null;
    }, timeoutMs, pollMs).then(function (button) {
      if (button) button.click();
      return !!button;
    });
  }

  /**
   * deleteRois(titles, opts) → Promise<{deleted, notFound, confirmed}>
   *
   * Delete ROIs by EXACT title through the Manage panel, then PROVE it: resolves
   * only once every requested title is gone from the panel AND the row count has
   * dropped by exactly the number selected. The previous dispatch implementation
   * resolved on the write it issued, which is how it reported success while
   * deleting nothing.
   *
   * Rejects when no title matches (a silent no-op hides caller bugs); partial
   * matches proceed and report `notFound`.
   *
   * Deletions are session-only — a reload restores the bookmark's stored ROIs.
   *
   * Precondition: the ROI drawer's Manage tab is open
   * (`_cartoFlows.ensureRoiPanel({tab: 'Manage'})`). This function will not open
   * it: navigating the UI from inside a destructive call is how you delete in the
   * wrong session.
   *
   * opts: { verifyTimeoutMs=8000, confirmTimeoutMs=1500, pollMs=150, root }
   */
  function deleteRois(titles, opts) {
    var fnName = 'deleteRois';
    return Promise.resolve().then(function () {
      if (!Array.isArray(titles) || titles.length === 0) {
        throw new Error('_cartoRoiIo.deleteRois: titles must be a non-empty array of exact ROI titles.');
      }
      return _managePanel(fnName, opts);
    }).then(function (found) {
      var panel = found.panel;
      var verifyTimeoutMs = (opts && opts.verifyTimeoutMs) || 8000;
      var confirmTimeoutMs = (opts && opts.confirmTimeoutMs) || 1500;
      var pollMs = (opts && opts.pollMs) || 150;

      var rows = [];
      var notFound = [];
      var seen = {};
      for (var i = 0; i < titles.length; i++) {
        if (Object.prototype.hasOwnProperty.call(seen, titles[i])) continue;
        seen[titles[i]] = 1;
        var row = _findManageRow(panel, titles[i]);
        if (row) rows.push({ title: titles[i], row: row });
        else notFound.push(titles[i]);
      }
      if (rows.length === 0) {
        throw new Error('_cartoRoiIo.deleteRois: none of the ' + titles.length + ' titles exist in ' +
          'the Manage list — refusing a silent no-op. First missing: ' + notFound.slice(0, 5).join(', '));
      }

      var boxesBefore = _boxCount(panel);
      _selectRows(panel, rows, fnName);
      _manageAction(found.actions, MANAGE_DELETE_ARIA, fnName).click();

      return _confirmIfPrompted(CONFIRM_DELETE, confirmTimeoutMs, pollMs).then(function (confirmed) {
        return _pollFor(function () {
          for (var k = 0; k < rows.length; k++) {
            if (_findManageRow(panel, rows[k].title)) return null; // still listed
          }
          return (boxesBefore - _boxCount(panel)) === rows.length ? true : null;
        }, verifyTimeoutMs, pollMs).then(function (ok) {
          var stillListed = [];
          for (var k = 0; k < rows.length; k++) {
            if (_findManageRow(panel, rows[k].title)) stillListed.push(rows[k].title);
          }
          if (!ok) {
            throw new Error('_cartoRoiIo.deleteRois: clicked Delete' +
              (confirmed ? ' and confirmed' : '') + ' but the panel does not show the deletion ' +
              'after ' + verifyTimeoutMs + 'ms. Rows still listed: ' +
              (stillListed.join(', ') || 'none') + '; checkbox count ' + boxesBefore + ' → ' +
              _boxCount(panel) + ' (expected -' + rows.length + '). NOTHING is assumed deleted.');
          }
          // No `remaining` count: the panel's checkbox total includes its
          // select-all box, so any figure derived from it is off by one. Callers
          // that need a count ask _cartoFlows.listRoiTitles().
          return { deleted: rows.length, notFound: notFound, confirmed: confirmed };
        });
      });
    });
  }

  /**
   * renameRois(pairs, opts) → Promise<{results, summary}>
   *
   * Sequential rename through the Manage panel: select one row by exact title →
   * "Rename selected ROI" → set the input React-safely → confirm → verify the new
   * title is listed and the old one is gone. Selection is cleared after each pair,
   * so one failure cannot leak a tick into the next.
   *
   * Replaces the layer-row settings-popover path, which depended on a DOM-order
   * button index (`settingsButtonIndex`) and on the same split-store state the
   * delete bug came from. An unverified rename is reported as a failure: a
   * bookmark saved over a rename that did not land would persist the stale name.
   *
   * Renames are session-only — save a bookmark to persist them.
   *
   * Precondition: the Manage tab is open (see deleteRois).
   *
   * opts: { verifyTimeoutMs=8000, confirmTimeoutMs=1500, pollMs=150,
   *         inputTimeoutMs=3000, root }
   */
  function renameRois(pairs, opts) {
    var fnName = 'renameRois';
    return Promise.resolve().then(function () {
      if (!Array.isArray(pairs) || pairs.length === 0) {
        throw new Error('_cartoRoiIo.renameRois: pairs must be a non-empty array of {from, to}.');
      }
      for (var i = 0; i < pairs.length; i++) {
        if (!pairs[i] || !pairs[i].from || !pairs[i].to) {
          throw new Error('_cartoRoiIo.renameRois: pairs[' + i + '] must have non-empty {from, to}.');
        }
      }
      return _managePanel(fnName, opts);
    }).then(function (found) {
      var panel = found.panel;
      var ui = found.ui;
      var verifyTimeoutMs = (opts && opts.verifyTimeoutMs) || 8000;
      var confirmTimeoutMs = (opts && opts.confirmTimeoutMs) || 1500;
      var inputTimeoutMs = (opts && opts.inputTimeoutMs) || 3000;
      var pollMs = (opts && opts.pollMs) || 150;
      var results = [];

      function record(pair, fields) {
        var entry = { from: pair.from, to: pair.to };
        for (var k in fields) {
          if (Object.prototype.hasOwnProperty.call(fields, k)) entry[k] = fields[k];
        }
        results.push(entry);
      }

      function one(pair) {
        return Promise.resolve().then(function () {
          var row = _findManageRow(panel, pair.from);
          if (!row) throw new Error('no Manage row titled "' + pair.from + '"');
          _selectRows(panel, [{ title: pair.from, row: row }], fnName);
          _manageAction(found.actions, MANAGE_RENAME_ARIA, fnName).click();

          // The rename field is the visible text input carrying the old title.
          return _pollFor(function () {
            var inputs = document.querySelectorAll('input[type="text"], input:not([type])');
            for (var n = 0; n < inputs.length; n++) {
              if (inputs[n].offsetParent !== null && inputs[n].value === pair.from) return inputs[n];
            }
            return null;
          }, inputTimeoutMs, pollMs);
        }).then(function (input) {
          if (!input) throw new Error('rename input pre-filled with "' + pair.from + '" never appeared');
          ui.setReactInput(input, pair.to);
          return _confirmIfPrompted(CONFIRM_RENAME, confirmTimeoutMs, pollMs);
        }).then(function (confirmed) {
          return _pollFor(function () {
            return (_findManageRow(panel, pair.to) && !_findManageRow(panel, pair.from)) || null;
          }, verifyTimeoutMs, pollMs).then(function (ok) {
            if (!ok) {
              throw new Error('rename not observed in the panel after ' + verifyTimeoutMs + 'ms ' +
                '(new title listed: ' + !!_findManageRow(panel, pair.to) + ', old title still ' +
                'listed: ' + !!_findManageRow(panel, pair.from) + ')');
            }
            record(pair, { success: true, verified: true, confirmed: confirmed });
          });
        }).catch(function (e) {
          record(pair, { success: false, error: String((e && e.message) || e) });
        }).then(function () {
          // Always leave the panel unselected: _selectRows refuses to start dirty.
          try { _clearSelection(panel); } catch (e) { /* best effort */ }
          return _delay(pollMs);
        });
      }

      return pairs.reduce(function (chain, pair) {
        return chain.then(function () { return one(pair); });
      }, Promise.resolve()).then(function () {
        var ok = 0;
        for (var r = 0; r < results.length; r++) if (results[r].success) ok++;
        return {
          results: results,
          summary: { total: pairs.length, ok: ok, failed: pairs.length - ok }
        };
      });
    });
  }

  window._cartoRoiIo = {
    uploadRois: uploadRois,
    duplicateTitles: duplicateTitles,
    downloadRoisGeojson: downloadRoisGeojson,
    deleteRois: deleteRois,
    renameRois: renameRois
  };
})();
