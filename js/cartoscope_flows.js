/**
 * cartoagent-lite — js/cartoscope_flows.js
 * Multi-step CartoScope browser FLOWS, composed over the primitives in
 * js/cartoscope_fiber.js (fiber/apiRef reads) and js/cartoscope_ui.js
 * (content-based element selection). Public namespace: window._cartoFlows.
 *
 * @status: partially live-validated — per FUNCTION, see docs/COMPAT.md §3
 *   Some exports have a VALIDATED row there (with date + CartoScope build), the rest
 *   are pending; this tag is deliberately not a claim about any one of them. Check
 *   the row for the flow you are about to call (DESIGN §4).
 *
 * Everything here is Promise-based, dataset-agnostic (no catalog/factor-set/ROI
 * literals — every such value arrives through opts, resolved by the caller from
 * the catalogs registry) and selects elements by ROLE / ACCESSIBLE NAME / TEXT
 * CONTENT ONLY. No getBoundingClientRect, no pixel windows: the source variants'
 * pixel gates caused two off-by-one failures and one silent wrong-panel
 * extraction (DESIGN §4). Where the sources disambiguated by x/y, these flows
 * disambiguate structurally — `_scopedTab` climbs from a content-identified
 * anchor to the nearest ancestor in which the wanted tab is unique, and
 * `_nearestTo` picks the candidate sharing the closest ancestor with an anchor.
 *
 * HARD-WON GOTCHAS, encoded here as code (not just prose):
 *
 * 1. SGE MUST BE COMPUTED PER-ROI FIRST, or Compare>Conditional is PERMANENTLY
 *    EMPTY for the session (only a page reload recovers). CartoScope computes an
 *    ROI's spatially-resolved gene expression only when that ROI is viewed in the
 *    single-ROI tab; selecting it inside Compare does NOT trigger the computation.
 *    → `preloadRoiSge()` exists solely for this, records what it loaded in
 *      window._cartoFlowsState.sgeLoaded, and `enterConditional()` REFUSES to run
 *      unless both ROIs are recorded (escape hatch: opts.assumeSgeLoaded).
 * 2. THE FACTOR BASIS DROPDOWN DEFAULTS TO THE WRONG FACTOR SET (the sources
 *    found it defaulting to a coarser factor set than the one being annotated,
 *    silently attributing transcripts to the wrong basis) — force it every time.
 *    → `enterConditional()` always reads it and re-selects when it differs.
 * 3. ROI1 === ROI2 COLLAPSES Compare mode (the factor dropdown disappears and
 *    only re-selecting a different ROI1 recovers). → guarded, both in
 *    `enterConditional()` and `extractConditionalByFactor()`.
 * 4. DRAWER STATE MUST BE RESTORED. Blind-toggling a drawer that is already open
 *    CLOSES it — every open is preceded by a probe (`ensureRoiPanel`), and
 *    `createRoiFromPolygon` closes again a drawer it opened itself.
 * 5. NEVER RELOAD THE BOOKMARK because ROI enumeration came back empty. The
 *    source's most expensive failure loop was: fiber enumeration returns 0 →
 *    "session not initialized" → reload bookmark → fiber still returns 0 → loop.
 *    → `listRoiTitles()` falls back fiber → combobox internally and only fails
 *      after BOTH, with an error that spells out the anti-loop rule.
 *
 * Dependencies: js/cartoscope_fiber.js and js/cartoscope_ui.js must be injected
 * first (missing modules throw descriptive errors). js/cartoscope_roi_io.js is
 * NOT required — writes (upload/delete/rename) live there, not here; in
 * particular the ROI rename flow is `_cartoRoiIo.renameRois`, not duplicated.
 *
 * Registry contract (DESIGN §3): these flows neither address S3 nor write
 * cross-dataset payloads, so they do not take `catalogId` — they operate on
 * whatever session is loaded. Values that ARE dataset-specific (factor-set name,
 * ROI titles) are required opts, resolved by the caller from the registry.
 *
 * Provenance: extracted from earlier analysis code by the same author (not distributed).
 * The per-function notes cite line numbers in the original skill and script
 * files, which are not distributed. Import record: PROVENANCE.tsv.
 */
(function () {
  'use strict';

  var DEFAULTS = {
    // UI settle windows, ms. Source values preserved where they were measured.
    drawerSettleMs: 500,     // drawer open/close animation (source: 500)
    stepDelayMs: 200,        // between chained DOM steps (source: 200)
    tabSettleMs: 800,        // after a tab click, before reading a grid (source: 800)
    gridSettleMs: 1500,      // after a factor selection, grid recompute (source: 1500)
    gridPollMs: 300,         // grid readiness poll interval (source: 300)
    gridTimeoutMs: 8000,     // grid readiness timeout (source: 5000, raised: the
                             // source proceeded silently on timeout; we reject)
    loadedTimeoutMs: 30000,  // "Fully Loaded" wait (source: 15000-30000)
    toggleSettleMs: 1500,    // ROI1 toggle retry settle (source: 1500)
    conditionalTopRows: 15,  // rows kept per factor (source: slice(0, 15))
    climbLimit: 12,          // ancestor climb cap for structural scoping
    // Content matchers replacing the sources' pixel windows. All overridable.
    roiTitlePattern: /^[A-Za-z]{2,6}\d{1,6}/,   // 'ROI063', 'HC001', 'FOI761'
    factorNumberMatcher: /^\d+$/,               // factor-id combobox shows digits
    factorBasisMatcher: /-f\d+/,                // factor-set naming convention
    excludeComboText: ['Select layer']          // never an ROI/factor combobox
  };

  function _opt(opts, key) {
    return opts && opts[key] != null ? opts[key] : DEFAULTS[key];
  }

  function _requireModule(name, file, fnName) {
    if (!window[name]) {
      throw new Error('_cartoFlows.' + fnName + ': ' + file + ' is not loaded — inject it ' +
        '(addScriptTag) before this operation.');
    }
    return window[name];
  }

  function _fiber(fnName) { return _requireModule('_cartoFiber', 'js/cartoscope_fiber.js', fnName); }
  function _ui(fnName) { return _requireModule('_cartoUi', 'js/cartoscope_ui.js', fnName); }

  function _delay(ms) {
    return new Promise(function (resolve) { setTimeout(resolve, ms); });
  }

  function _state() {
    if (!window._cartoFlowsState) {
      window._cartoFlowsState = { sgeLoaded: {}, lastConditional: null };
    }
    return window._cartoFlowsState;
  }

  function _text(el) { return ((el && el.textContent) || '').trim(); }

  // "Is this combobox ALREADY showing exactly `title`?" A bare
  // text.indexOf(title) === 0 answers yes for "ROI1" when "ROI10" is selected,
  // which silently extracts the wrong ROI. A trailing digit means a longer,
  // different title — the same rule selectRoi() verifies with.
  function _showsTitle(text, title) {
    if (!title || text.indexOf(title) !== 0) return false;
    return !/\d/.test(text.charAt(title.length));
  }

  // Async poll: retries `probe` (which may throw — throws are treated as
  // not-ready-yet) until it returns a truthy value or the timeout elapses.
  function _pollAsync(probe, timeoutMs, intervalMs, label) {
    return new Promise(function (resolve, reject) {
      var t0 = Date.now();
      var lastErr = null;
      (function check() {
        var v = null;
        try { v = probe(); } catch (e) { lastErr = e; }
        if (v) { resolve(v); return; }
        if (Date.now() - t0 > timeoutMs) {
          var err = new Error('_cartoFlows: timed out after ' + timeoutMs + 'ms waiting for ' +
            label + (lastErr ? ' — last error: ' + lastErr.message : ''));
          // Tagged so callers can tell "never populated" (a retryable degraded
          // state) apart from a real failure like a missing combobox.
          err.timedOut = true;
          reject(err);
          return;
        }
        setTimeout(check, intervalMs);
      })();
    });
  }

  /**
   * Structural scoping helper (replaces the sources' "x > 800, 100 < y < 200"
   * gate that kept "Gene View"/"Factor View" clicks inside the ROI panel).
   * Climbs from a content-identified anchor element to the nearest ancestor in
   * which `_cartoUi.findTab(name)` resolves UNIQUELY, and returns that element.
   * Falls back to an unscoped findTab (which throws loudly on ambiguity).
   */
  function _scopedTab(anchorEl, name, opts) {
    var ui = _ui('_scopedTab');
    var climb = _opt(opts, 'climbLimit');
    var node = anchorEl;
    for (var i = 0; node && i < climb; i++) {
      try { return ui.findTab(name, { root: node }); } catch (e) { /* widen scope */ }
      node = node.parentElement;
    }
    return ui.findTab(name, opts);
  }

  /**
   * Structural disambiguation helper: of several candidate elements, pick the one
   * sharing the CLOSEST common ancestor with `anchor` (e.g. the factor-basis
   * combobox that sits in the same Compare panel as the factor-number combobox,
   * as opposed to the identically-named one in the left sidebar). Replaces the
   * sources' x-range gates (x 1350-1450 vs x~56).
   */
  function _nearestTo(candidates, anchor, opts, label) {
    if (candidates.length === 1) return candidates[0];
    if (candidates.length === 0) {
      throw new Error('_cartoFlows: no ' + label + ' found. Is the right panel/tab open?');
    }
    if (anchor) {
      var climb = _opt(opts, 'climbLimit');
      var node = anchor;
      for (var i = 0; node && i < climb; i++) {
        var inside = candidates.filter(function (c) { return node.contains(c); });
        if (inside.length === 1) return inside[0];
        if (inside.length > 1) break; // ambiguity is real, not a scoping artifact
        node = node.parentElement;
      }
    }
    throw new Error('_cartoFlows: ' + candidates.length + ' candidates match ' + label +
      ' and none could be disambiguated structurally — refusing to pick one silently. ' +
      'Pass an explicit index option, or scope with opts.root.');
  }

  // ROI-combobox matcher. Content-only (source variants used x>300, 80<y<200).
  // Accepts: an ROI-looking title, "Select ROI", or a load-status string.
  // Rejects: the "Select layer" picker and any caller-listed text (pass the
  // factor-set name via opts.excludeComboText to be extra safe).
  function _roiComboMatcher(opts) {
    if (opts && opts.roiComboMatcher) return opts.roiComboMatcher;
    var pattern = _opt(opts, 'roiTitlePattern');
    var excludes = _opt(opts, 'excludeComboText');
    return function (t) {
      for (var i = 0; i < excludes.length; i++) {
        if (t.indexOf(excludes[i]) >= 0) return false;
      }
      return pattern.test(t) || t.indexOf('Select ROI') >= 0 ||
        t.indexOf('Fully Loaded') >= 0 || t.indexOf('Loading') >= 0;
    };
  }

  function _roiCombos(opts) {
    return _ui('_roiCombos').findComboboxes(_roiComboMatcher(opts), opts);
  }

  function _rowsOf(api) {
    return api.getAllRowIds().map(function (id) { return api.getRow(id); });
  }

  function _sortDesc(rows, key) {
    rows.sort(function (a, b) { return (b[key] || 0) - (a[key] || 0); });
    return rows;
  }

  // Grid matchers by first-row column shape (DESIGN §4 — never DOM index).
  // Gene View and Factor View share the `roiCount` column; the row ID
  // discriminates (gene symbols vs numeric factor ids) — this reproduces the
  // sources' isGene/isNum re-check as a matcher instead of a retry heuristic.
  function _geneRow(first) {
    return !!first && ('roiCount' in first) && !/^\d+$/.test(String(first.id));
  }
  function _factorRow(first) {
    return !!first && ('roiCount' in first) && /^\d+$/.test(String(first.id));
  }

  /** Poll `_cartoFiber.gridApi` until one grid matches with rows. */
  function _pollGrid(matcher, opts, label) {
    var fiber = _fiber('_pollGrid');
    return _pollAsync(function () {
      var r = fiber.gridApi(matcher, opts);
      return r.status === 'ok' ? r : null;
    }, _opt(opts, 'gridTimeoutMs'), _opt(opts, 'gridPollMs'), label);
  }

  /**
   * ensureRoiPanel(opts) → Promise<{open, wasOpen, toggled, tab?}>
   *
   * Make sure the ROI drawer is open — PROBING FIRST. Blind-toggling a drawer
   * that is already open closes it (source guard: "NEVER blindly click nav
   * toggle"). Optionally switches to a sub-tab afterwards (opts.tab, e.g. the
   * single-ROI 'ROI' tab or 'Compare').
   *
   * `wasOpen` is returned so callers can restore the user's drawer state.
   *
   * ★ Open-state is decided by HIT-TESTING the marker (`_cartoUi.isInteractable`),
   * never by its presence. Measured 2026-08-11: the production build keeps the ROI
   * drawer mounted when closed and slides it off-screen, so the original
   * presence-only probe answered "open" for a shut drawer and every caller then
   * toggled it the wrong way. The marker is resolved across builds — first an
   * aria-label that exists, else a toolbar button by exact text, because the new
   * toolbar's `Create`/`Manage` buttons carry NO aria-label.
   *
   * opts: { openMarkers=[{aria:'Create new ROI'}, {aria:'Compare two ROIs.'},
   *         {text:'Manage'}, {text:'Create'}], toggleAria='Toggle ROI drawer',
   *         tab, drawerSettleMs=500, root }
   *   (legacy `openMarkerAria` is still honoured and takes priority.)
   *
   * Sources: annotate-roi SKILL.md L259-264 (drawer probe + toggle), L783-795
   * (Compare-button probe), L1836-1847 (drawer-open guard: "if drawer is already
   * open, clicking closes it"); bookmark mode_c_initialize.md L255-265.
   */
  var ROI_PANEL_MARKERS = [
    { aria: 'Create new ROI' },     // pre-2026-08 build
    { aria: 'Compare two ROIs.' },  // new toolbar, only aria-labelled entry
    { text: 'Manage' },
    { text: 'Create' }
  ];

  function ensureRoiPanel(opts) {
    var fnName = 'ensureRoiPanel';
    var ui = _ui(fnName);
    var markers = (opts && opts.openMarkers) ||
      ((opts && opts.openMarkerAria) ? [{ aria: opts.openMarkerAria }] : ROI_PANEL_MARKERS);
    var toggleAria = (opts && opts.toggleAria) || 'Toggle ROI drawer';
    var settle = _opt(opts, 'drawerSettleMs');
    var root = (opts && opts.root) || document;

    function findMarker() {
      for (var i = 0; i < markers.length; i++) {
        var m = markers[i];
        if (m.aria) {
          var byAria = ui.findButtonByLabel(m.aria, { optional: true, root: opts && opts.root });
          if (byAria) return byAria;
        } else if (m.text) {
          var buttons = root.querySelectorAll('button');
          for (var j = 0; j < buttons.length; j++) {
            if ((buttons[j].textContent || '').trim() === m.text) return buttons[j];
          }
        }
      }
      return null;
    }

    function isOpen() {
      return ui.isInteractable(findMarker());
    }

    var markerAria = markers.map(function (m) { return m.aria || ('text:' + m.text); }).join(' | ');

    return Promise.resolve().then(function () {
      var wasOpen = isOpen();
      if (wasOpen) return { open: true, wasOpen: true, toggled: false };
      var toggle = ui.findButtonByLabel(toggleAria, { optional: true, root: opts && opts.root });
      if (!toggle) {
        throw new Error('_cartoFlows.ensureRoiPanel: the ROI drawer is closed and no button with ' +
          'aria-label containing "' + toggleAria + '" is visible. Open the ROI panel from the top ' +
          'nav, or pass opts.toggleAria / opts.openMarkers for this build.');
      }
      toggle.click();
      // The drawer SLIDES in — a single check one settle later races the
      // animation (measured: still off-screen 1.2 s after the click). Poll.
      return _pollAsync(isOpen, settle * 8, Math.max(100, settle / 5),
        'the ROI drawer to finish opening (marker: ' + markerAria + ')'
      ).then(function () {
        return { open: true, wasOpen: false, toggled: true };
      }, function (e) {
        throw new Error('_cartoFlows.ensureRoiPanel: toggled the drawer but no marker (' +
          markerAria + ') became hit-testable — the toggle may have opened a different ' +
          'drawer, or this build renames the markers. ' + e.message);
      });
    }).then(function (res) {
      if (!(opts && opts.tab)) return res;
      ui.clickTab(opts.tab, opts);
      return _delay(_opt(opts, 'stepDelayMs')).then(function () {
        res.tab = opts.tab;
        return res;
      });
    });
  }

  /**
   * listRoiTitles(opts) → Promise<{method, titles, count, fiberError?}>
   *
   * Enumerate EVERY ROI title in the session. Method A = the React fiber shape
   * array (complete; the sidebar list is virtualized and shows only ~15-20).
   * Method B = the single-ROI combobox listbox (also complete — MUI Selects are
   * not virtualized) when the fiber walk fails, e.g. at very large ROI counts.
   *
   * DO NOT RELOAD THE BOOKMARK when Method A comes back empty — that was the
   * source's infinite failure loop (empty → "not initialized" → reload → empty).
   * This function does the A→B fallback internally and only rejects after BOTH,
   * with that rule restated in the error.
   *
   * opts: { roiComboMatcher / roiTitlePattern, titlePattern (parse of option
   *         text, default roiTitlePattern), + findShapeArray passthrough }
   *
   * Sources: annotate-roi SKILL.md L1525-1565 (Method A), L1575-1607 (Method B),
   * L1499-1506 (the anti-reload rule), L1559-1562 (roi-bookmark- prefix strip);
   * Method C (sidebar scan) NOT ported — it is pixel-gated and incomplete.
   */
  function listRoiTitles(opts) {
    var fnName = 'listRoiTitles';
    var fiber = _fiber(fnName);
    var ui = _ui(fnName);
    var parse = (opts && opts.titlePattern) || _opt(opts, 'roiTitlePattern');
    var fiberError = null;

    return Promise.resolve().then(function () {
      var shapes = fiber.findShapeArray(opts);
      var titles = shapes.map(function (s) {
        return String(s.title || s.name || s.id || '').replace(/^roi-bookmark-/, '');
      }).filter(function (t) { return t.length > 0; });
      if (titles.length === 0) throw new Error('shape array present but carried no titles');
      return { method: 'fiber', titles: titles, count: titles.length };
    }).catch(function (err) {
      fiberError = err.message;
      return ui.listComboboxOptions(_roiComboMatcher(opts), opts).then(function (texts) {
        var titles = [];
        texts.forEach(function (t) {
          var m = t.match(parse);
          if (m) titles.push(m[0]);
        });
        if (titles.length === 0) {
          throw new Error('the ROI combobox listbox held no option matching ' + parse);
        }
        return { method: 'combobox', titles: titles, count: titles.length, fiberError: fiberError };
      }).catch(function (err2) {
        throw new Error('_cartoFlows.listRoiTitles: BOTH enumeration methods failed. ' +
          'Fiber: ' + fiberError + ' | Combobox: ' + err2.message + '. ' +
          'DO NOT reload the bookmark on this alone — that is a known infinite loop. ' +
          'Check that the page is CartoScope with the ROI panel open in single-ROI mode; ' +
          'reload only if the dataset itself is not loaded.');
      });
    });
  }

  /**
   * selectRoi(title, opts) → Promise<{selected, comboText, loaded, elapsedMs, timedOut}>
   *
   * Select one ROI in the single-ROI combobox and wait for its "Fully Loaded"
   * status. This is also what computes that ROI's SGE (see preloadRoiSge).
   *
   * Prefix collisions are handled explicitly: an EXACT option match is tried
   * first, and the substring fallback then VERIFIES that the resulting combobox
   * text starts with `title` not followed by another digit — otherwise "ROI7"
   * silently selects "ROI70" (the source guarded this with an ad-hoc
   * `indexOf(name + '0') < 0` check that only covered one collision digit).
   *
   * opts: { loadedTimeoutMs=30000, timeoutMs, settleMs, roiComboMatcher, root }
   *
   * Sources: annotate-roi SKILL.md L367-390 (select-before-extract rule),
   * L750-767 + L818-832 (selectInCombobox + wait), L1711-1745 (batch variant
   * with the prefix-collision guard and the "wait for Fully Loaded, not a fixed
   * delay" fix).
   */
  function selectRoi(title, opts) {
    var fnName = 'selectRoi';
    var ui = _ui(fnName);
    if (!title) throw new Error('_cartoFlows.selectRoi: title is required.');
    var combos = _roiCombos(opts);
    var idx = (opts && opts.index != null) ? opts.index : 0;
    var combo = combos[idx];
    if (!combo) {
      throw new Error('_cartoFlows.selectRoi: no single-ROI combobox found (matched ' +
        combos.length + ' candidates, wanted index ' + idx + '). Open the ROI panel in ' +
        'single-ROI mode ("ROI" in the panel toolbar, not "Compare").');
    }

    function verify(res) {
      var t = res.comboText || _text(combo);
      var at = t.indexOf(title);
      var after = at >= 0 ? t.charAt(at + title.length) : '';
      if (at !== 0 || /\d/.test(after)) {
        throw new Error('_cartoFlows.selectRoi: asked for "' + title + '" but the combobox now ' +
          'reads "' + t + '" — a longer title starting with the same characters was selected. ' +
          'Pass the full exact ROI title.');
      }
      return res;
    }

    return ui.selectComboboxOption(combo, title, Object.assign({}, opts, { exact: true }))
      .catch(function () {
        return ui.selectComboboxOption(combo, title, Object.assign({}, opts, { exact: false }))
          .then(verify);
      })
      .then(function (sel) {
        return ui.waitFullyLoaded(opts).then(function (load) {
          if (load.loaded) _state().sgeLoaded[title] = Date.now();
          return {
            selected: sel.selected, comboText: _text(combo),
            loaded: load.loaded, elapsedMs: load.elapsedMs, timedOut: !!load.timedOut
          };
        });
      });
  }

  /**
   * preloadRoiSge(titles, opts) → Promise<{loaded, results}>
   *
   * *** RUN THIS BEFORE EVERY Compare>Conditional SESSION. ***
   * CartoScope computes an ROI's SGE (spatially-resolved gene expression) ONLY
   * when that ROI is viewed in the single-ROI tab. Selecting it inside Compare
   * does NOT trigger the computation, and a Conditional grid entered without it
   * returns "No rows" — PERMANENTLY for that session; even loading the ROIs
   * afterwards may not recover it (page reload required).
   *
   * Loads each title in turn and records success in
   * window._cartoFlowsState.sgeLoaded, which enterConditional() checks.
   * The reference ROI only needs this once per session; target ROIs need it each.
   *
   * opts: as selectRoi. Rejects if any ROI times out without "Fully Loaded"
   * unless opts.tolerateTimeout — the sources proceeded silently on timeout and
   * that is exactly how empty Conditional grids happened.
   *
   * Sources: annotate-roi SKILL.md L665-705 (the rule + correct sequence),
   * L707-834 (Phase 5 Step 1 script), L841-843 (load the reference once);
   * bookmark mode_c_initialize.md L217-233 (session-init reference preload).
   */
  function preloadRoiSge(titles, opts) {
    if (!Array.isArray(titles) || titles.length === 0) {
      throw new Error('_cartoFlows.preloadRoiSge: titles must be a non-empty array.');
    }
    var results = [];
    var chain = Promise.resolve();
    titles.forEach(function (title) {
      chain = chain.then(function () {
        return selectRoi(title, opts).then(function (r) {
          results.push({ title: title, loaded: r.loaded, elapsedMs: r.elapsedMs });
        });
      });
    });
    return chain.then(function () {
      var stalled = results.filter(function (r) { return !r.loaded; });
      if (stalled.length && !(opts && opts.tolerateTimeout)) {
        throw new Error('_cartoFlows.preloadRoiSge: ' + stalled.length + ' of ' + titles.length +
          ' ROIs never reached "Fully Loaded" (' +
          stalled.map(function (r) { return r.title; }).join(', ') +
          '). Entering Compare>Conditional now would give a permanently empty grid — ' +
          'wait and retry, or pass opts.tolerateTimeout to proceed deliberately.');
      }
      return { loaded: results.length - stalled.length, results: results };
    });
  }

  /**
   * createRoiFromPolygon(opts) → Promise<{name, verified, drawerRestored, loaded}>
   *
   * Turn the polygon already drawn on the map into a named ROI, in one flow:
   * probe/open the ROI drawer → "Create new ROI" → "Confirm" the polygon → set
   * the name on the React-controlled input (native setter; execCommand silently
   * fails on these) → verify it stuck BEFORE finalizing → finalize "Create" →
   * wait for "Fully Loaded" → verify the title exists in the fiber shape array →
   * restore the drawer if this flow opened it.
   *
   * Verification is fiber-based (title present in the live shape array),
   * replacing the source's pixel-gated sidebar text scan (x < 300).
   *
   * opts: { name (required), namePattern=/^(#|\s*$)/ (which visible input is the
   *         name field when several are visible), restoreDrawer=true,
   *         confirmText='Confirm', createLabel='Create new ROI',
   *         finalizeText='Create', loadedTimeoutMs, root }
   *
   * Source: annotate-roi SKILL.md L214-347 (Phase 2, whole script incl. the
   * React-input note and the verify-before-finalize step). The execCommand
   * fallback (L296-301) is NOT ported — unreliable per docs/COMPAT.md; a name
   * that does not stick now fails loudly instead of creating a misnamed ROI.
   */
  function createRoiFromPolygon(opts) {
    var fnName = 'createRoiFromPolygon';
    var ui = _ui(fnName);
    var fiber = _fiber(fnName);
    var name = opts && opts.name;
    if (!name) throw new Error('_cartoFlows.createRoiFromPolygon: opts.name is required.');
    var namePattern = (opts && opts.namePattern) || /^(#|\s*$)/;
    var confirmText = (opts && opts.confirmText) || 'Confirm';
    var createLabel = (opts && opts.createLabel) || 'Create new ROI';
    var finalizeText = (opts && opts.finalizeText) || 'Create';
    var step = _opt(opts, 'stepDelayMs');
    var wasOpen = true;

    function nameInput() {
      var inputs = (opts && opts.root ? opts.root : document).querySelectorAll('input');
      var visible = [];
      for (var i = 0; i < inputs.length; i++) {
        var el = inputs[i];
        if (el.offsetParent === null) continue;
        if (el.type === 'hidden' || el.type === 'checkbox' || el.type === 'radio' ||
            el.type === 'file') continue;
        visible.push(el);
      }
      if (visible.length === 1) return visible[0];
      var candidates = visible.filter(function (el) { return namePattern.test(el.value); });
      return candidates.length === 1 ? candidates[0] : null;
    }

    function finalizeButton() {
      var buttons = (opts && opts.root ? opts.root : document).querySelectorAll('button');
      var found = [];
      for (var i = 0; i < buttons.length; i++) {
        var b = buttons[i];
        if (b.offsetParent === null) continue;
        if (_text(b) !== finalizeText) continue;
        if ((b.getAttribute('aria-label') || '').indexOf(createLabel) >= 0) continue;
        found.push(b);
      }
      return found.length === 1 ? found[0] : null;
    }

    return ensureRoiPanel(opts).then(function (panel) {
      wasOpen = panel.wasOpen;
      ui.findButtonByLabel(createLabel, opts).click();
      return _pollAsync(function () { return ui.findTab(confirmText, opts); },
        _opt(opts, 'gridTimeoutMs'), step, 'the "' + confirmText + '" button');
    }).then(function (confirmBtn) {
      confirmBtn.click();
      return _pollAsync(nameInput, _opt(opts, 'gridTimeoutMs'), step,
        'the ROI name input (override opts.namePattern if several inputs are visible)');
    }).then(function (input) {
      ui.setReactInput(input, name);
      return _delay(step).then(function () {
        if (input.value !== name) {
          throw new Error('_cartoFlows.createRoiFromPolygon: the name input did not accept "' +
            name + '" (still "' + input.value + '") — React did not register the change. ' +
            'Create was NOT clicked; nothing was named wrongly.');
        }
        return _pollAsync(finalizeButton, _opt(opts, 'gridTimeoutMs'), step,
          'the finalize "' + finalizeText + '" button');
      });
    }).then(function (btn) {
      btn.click();
      return ui.waitFullyLoaded(opts);
    }).then(function (load) {
      var verified = false;
      try {
        verified = fiber.findShapeArray(opts).some(function (s) { return s.title === name; });
      } catch (e) { verified = false; }
      return restoreDrawerIfOpened().then(function (restored) {
        return { name: name, verified: verified, drawerRestored: restored, loaded: load.loaded };
      });
    }).catch(function (err) {
      // Rule 4 (header): drawer state is restored on EVERY exit, not just
      // success — a rejected step must not leave a drawer this flow opened.
      // The original error survives even if the restore itself fails.
      return restoreDrawerIfOpened()
        .catch(function () { /* keep err */ })
        .then(function () { throw err; });
    });

    function restoreDrawerIfOpened() {
      var restore = (!wasOpen && (!opts || opts.restoreDrawer !== false));
      if (!restore) return Promise.resolve(false);
      var toggle = ui.findButtonByLabel((opts && opts.toggleAria) || 'Toggle ROI drawer',
        { optional: true });
      if (toggle) toggle.click();
      return _delay(_opt(opts, 'drawerSettleMs')).then(function () { return !!toggle; });
    }
  }

  /**
   * extractRoiViews(opts) → Promise<{geneView, factorView, centroid, roiTitle}>
   *
   * The single-ROI data pull: click Gene View → read the whole enrichment grid
   * through apiRef → click Factor View → (re)select the panel's factor layer →
   * read that grid → compute the ROI centroid from fiber geometry. All rows,
   * numeric values, sorted in JS — no DataGrid virtualization limit, no string
   * parsing, no header-click sorting.
   *
   * The ROI panel's Factor View has its OWN "Select layer" dropdown, separate
   * from the sidebar layer config; it defaults to empty each session and resets
   * when ROIs are switched rapidly, and an unset layer yields an EMPTY factor
   * grid ("Please select a factor layer to view"). Pass opts.layerName (your
   * factor-set name from the registry) and this flow re-asserts it every call —
   * `_cartoUi.selectLayer` is a cheap no-op when already set.
   *
   * Tab clicks are scoped structurally from the ROI combobox (`_scopedTab`): an
   * unscoped "Factor View" also matches the left-sidebar layer button and
   * silently switches panels, extracting nothing while appearing to work.
   *
   * opts: { layerName, roiTitle (for the centroid; defaults to the combobox
   *         text), geneTab='Gene View', factorTab='Factor View', + timings }
   * Returns factorView already filtered to roiCount > 0 (zero-count rows are
   * noise: high FC with 0 counts is a statistical artifact).
   *
   * Sources: annotate-roi SKILL.md L392-602 (Phase 3 Step 2: combined apiRef
   * extraction, isGene/isNum re-check, centroid), L40-48 + L1773-1803 (the
   * Select-layer gotcha and the per-ROI re-assert), L441-451 (the wrong-panel
   * pixel gate, replaced by _scopedTab). The centroid's DOM-hunting
   * layer.options.geometry walk (L515-565) is replaced by findShapeArray.
   */
  function extractRoiViews(opts) {
    var fnName = 'extractRoiViews';
    var ui = _ui(fnName);
    var fiber = _fiber(fnName);
    var geneTab = (opts && opts.geneTab) || 'Gene View';
    var factorTab = (opts && opts.factorTab) || 'Factor View';
    var combos = _roiCombos(opts);
    var anchor = combos[(opts && opts.index) || 0] || null;
    var roiTitle = (opts && opts.roiTitle) || null;
    if (!roiTitle && anchor) {
      var m = _text(anchor).match(_opt(opts, 'roiTitlePattern'));
      if (m) roiTitle = m[0];
    }
    var out = { geneView: [], factorView: [], centroid: null, roiTitle: roiTitle };

    return Promise.resolve().then(function () {
      _scopedTab(anchor, geneTab, opts).click();
      return _delay(_opt(opts, 'tabSettleMs'));
    }).then(function () {
      return _pollGrid(_geneRow, opts, 'the Gene View enrichment grid');
    }).then(function (g) {
      out.geneView = _sortDesc(_rowsOf(g.api), 'roiCount');
      _scopedTab(anchor, factorTab, opts).click();
      return _delay(_opt(opts, 'tabSettleMs'));
    }).then(function () {
      if (!(opts && opts.layerName)) return null;
      return ui.selectLayer(opts.layerName, opts);
    }).then(function () {
      return _pollGrid(_factorRow, opts, 'the Factor View grid (is opts.layerName set?)');
    }).then(function (g) {
      out.factorView = _sortDesc(_rowsOf(g.api), 'roiCount').filter(function (r) {
        return (r.roiCount || 0) > 0;
      });
      if (roiTitle) out.centroid = roiCentroid(roiTitle, opts);
      return out;
    });
  }

  /**
   * roiCentroid(title, opts) → {x, y, n_vertices} | null
   *
   * Mean of every polygon vertex of the named ROI, from the live fiber shape
   * array, in map spatial units (µm) — the same frame as the catalogs registry's
   * coordinate_frame. Synchronous. Returns null when the title is not present.
   *
   * Source: annotate-roi SKILL.md L494-513 (centroidFromGeom; the surrounding
   * DOM/fiber hunt for the layer object is replaced by findShapeArray).
   */
  function roiCentroid(title, opts) {
    var fiber = _fiber('roiCentroid');
    var shapes = fiber.findShapeArray(opts);
    var target = null;
    for (var i = 0; i < shapes.length; i++) {
      if (shapes[i].title === title) { target = shapes[i]; break; }
    }
    if (!target || !target.geometry) return null;
    var geom = target.geometry.geometry || target.geometry;
    var coords = geom.coordinates;
    if (!coords) return null;
    var pts = [];
    if (geom.type === 'MultiPolygon') {
      coords.forEach(function (poly) {
        poly.forEach(function (ring) { pts = pts.concat(ring); });
      });
    } else if (geom.type === 'Polygon') {
      coords.forEach(function (ring) { pts = pts.concat(ring); });
    } else {
      return null;
    }
    if (pts.length === 0) return null;
    var sx = 0, sy = 0;
    for (var v = 0; v < pts.length; v++) { sx += pts[v][0]; sy += pts[v][1]; }
    return {
      x: Math.round(sx / pts.length * 100) / 100,
      y: Math.round(sy / pts.length * 100) / 100,
      n_vertices: pts.length
    };
  }

  /**
   * enterConditional(opts) → Promise<{roi1, roi2, basis, basisChanged}>
   *
   * Enter Compare > Conditional with both ROI slots populated and the factor
   * basis FORCED to opts.factorSet.
   *
   * Three encoded gotchas:
   *  - PRECONDITION: both ROIs must already have SGE computed (preloadRoiSge);
   *    this flow refuses to proceed otherwise, because the alternative is a
   *    permanently empty Conditional grid for the whole session.
   *  - The factor-basis dropdown DEFAULTS TO THE WRONG FACTOR SET and must be
   *    re-selected every time — it is read and corrected here, always.
   *  - ROI1 === ROI2 collapses Compare mode (the factor dropdown disappears);
   *    rejected up front.
   * Idempotent: slots already holding the right ROIs are left alone.
   *
   * opts: { roi1 (required), roi2 (required), factorSet (required),
   *         assumeSgeLoaded=false, compareTab='Compare',
   *         conditionalTab='Conditional', factorBasisMatcher=/-f\d+/,
   *         factorNumberMatcher=/^\d+$/, + timings }
   *
   * Sources: annotate-roi SKILL.md L845-1041 (Phase 5 Step 2 whole script:
   * drawer → Compare → ROI1/ROI2 → Conditional → basis), L1030-1038 (the
   * pre-load precondition + both-slots rule), L2146-2149 (ROI1 === ROI2
   * collapse). Pixel gates for the ROI combos (L918-934) and the basis combo
   * (L993-1000) are replaced by content matching + _nearestTo.
   */
  function enterConditional(opts) {
    var fnName = 'enterConditional';
    var ui = _ui(fnName);
    var roi1 = opts && opts.roi1;
    var roi2 = opts && opts.roi2;
    var factorSet = opts && opts.factorSet;
    if (!roi1 || !roi2 || !factorSet) {
      throw new Error('_cartoFlows.enterConditional: opts.roi1, opts.roi2 and opts.factorSet ' +
        '(the factor-set name from the catalogs registry) are all required.');
    }
    if (roi1 === roi2) {
      throw new Error('_cartoFlows.enterConditional: roi1 === roi2 ("' + roi1 + '") collapses ' +
        'Compare mode — the factor dropdown disappears and only re-selecting a different ROI1 ' +
        'recovers it. Pick a distinct reference ROI.');
    }
    if (!(opts && opts.assumeSgeLoaded)) {
      var st = _state().sgeLoaded;
      var missing = [roi1, roi2].filter(function (r) { return !st[r]; });
      if (missing.length) {
        throw new Error('_cartoFlows.enterConditional: no SGE preload recorded for ' +
          missing.join(', ') + '. Run preloadRoiSge([...]) FIRST — entering Compare without it ' +
          'gives a Conditional grid that stays empty for the whole session (page reload to ' +
          'recover). Pass opts.assumeSgeLoaded:true only if they were loaded before these ' +
          'modules were injected.');
      }
    }
    var compareTab = (opts && opts.compareTab) || 'Compare';
    var conditionalTab = (opts && opts.conditionalTab) || 'Conditional';
    var result = { roi1: roi1, roi2: roi2, basis: null, basisChanged: false };

    return ensureRoiPanel(opts).then(function () {
      var anchor = _roiCombos(opts)[0] || null;
      _scopedTab(anchor, compareTab, opts).click();
      return _delay(_opt(opts, 'tabSettleMs'));
    }).then(function () {
      var combos = _roiCombos(opts);
      if (combos.length < 2) {
        throw new Error('_cartoFlows.enterConditional: expected 2 ROI comboboxes in the Compare ' +
          'panel (ROI1 then ROI2, document order), found ' + combos.length + '. Is Compare open?');
      }
      // ROI1 first (document order = visual stacking for MUI selects).
      if (_showsTitle(_text(combos[0]), roi1)) return null;
      return ui.selectComboboxOption(combos[0], roi1, Object.assign({}, opts, { exact: true }))
        .catch(function () { return ui.selectComboboxOption(combos[0], roi1, opts); })
        .then(function (res) {
          var t = (res && res.comboText) || _text(_roiCombos(opts)[0]);
          if (!_showsTitle(t, roi1)) {
            throw new Error('_cartoFlows.enterConditional: asked for ROI1 "' + roi1 +
              '" but the slot reads "' + t + '" — a longer title with the same prefix was ' +
              'selected. Pass the full exact ROI title.');
          }
          return res;
        });
    }).then(function () {
      var combos = _roiCombos(opts); // re-query: the panel re-renders after ROI1
      if (combos.length < 2) {
        throw new Error('_cartoFlows.enterConditional: the ROI2 combobox disappeared after ' +
          'setting ROI1 — the panel re-rendered unexpectedly.');
      }
      if (_showsTitle(_text(combos[1]), roi2)) return null;
      return ui.selectComboboxOption(combos[1], roi2, Object.assign({}, opts, { exact: true }))
        .catch(function () { return ui.selectComboboxOption(combos[1], roi2, opts); })
        .then(function (res) {
          var t = (res && res.comboText) || _text(_roiCombos(opts)[1]);
          if (!_showsTitle(t, roi2)) {
            throw new Error('_cartoFlows.enterConditional: asked for ROI2 "' + roi2 +
              '" but the slot reads "' + t + '" — a longer title with the same prefix was ' +
              'selected. Pass the full exact ROI title.');
          }
          return res;
        });
    }).then(function () {
      var anchor = _roiCombos(opts)[0] || null;
      _scopedTab(anchor, conditionalTab, opts).click();
      return _delay(_opt(opts, 'tabSettleMs'));
    }).then(function () {
      var numberCombos = ui.findComboboxes(_opt(opts, 'factorNumberMatcher'), opts);
      var basisCandidates = ui.findComboboxes(_opt(opts, 'factorBasisMatcher'), opts);
      var basis = _nearestTo(basisCandidates, numberCombos[0] || null, opts,
        'the factor-basis combobox (matcher ' + _opt(opts, 'factorBasisMatcher') + ')');
      result.basis = _text(basis);
      if (result.basis.indexOf(factorSet) >= 0) return null;
      result.basisChanged = true;
      return ui.selectComboboxOption(basis, factorSet, Object.assign({}, opts, { exact: false }))
        .then(function (sel) { result.basis = sel.selected; });
    }).then(function () {
      _state().lastConditional = { roi1: roi1, roi2: roi2, factorSet: factorSet };
      return result;
    });
  }

  /**
   * extractConditionalByFactor(factorIds, opts) → Promise<{byFactor, retry}>
   *
   * For each factor id: pick it in the Conditional factor dropdown, let the grid
   * recompute, and read the whole grid through apiRef — the per-factor transcript
   * attribution for ROI1 (`roi1Count`), sorted desc and truncated to
   * opts.topRows. Selection is EXACT-match: substring matching lets factor "1"
   * select "113".
   *
   * Empty results are retried once, the way the source found to work: toggle ROI1
   * to the reference ROI and back, which forces CartoScope to recompute the
   * Conditional grid (a known CartoScope issue — grids sometimes stay empty even
   * after "Fully Loaded"). Requires opts.roi1/opts.roi2 for that retry.
   *
   * Pass EVERY non-zero factor, not just the top few: minority factors at 1-2%
   * carry the diagnostic contrast (source rationale, annotate-roi L1049-1053).
   *
   * opts: { roi1, roi2 (for the retry), topRows=15, gridSettleMs=1500,
   *         factorNumberMatcher=/^\d+$/, factorNumberIndex, + timings }
   *
   * Source: annotate-roi SKILL.md L1043-1285 (whole batch script incl. the
   * ROI1-toggle retry and its _retry metadata). The dropdown's x/y gate
   * (L1115-1135) is replaced by the pure-digit content matcher.
   */
  function extractConditionalByFactor(factorIds, opts) {
    var fnName = 'extractConditionalByFactor';
    var ui = _ui(fnName);
    if (!Array.isArray(factorIds) || factorIds.length === 0) {
      throw new Error('_cartoFlows.extractConditionalByFactor: factorIds must be a non-empty array.');
    }
    if (opts && opts.roi1 && opts.roi1 === opts.roi2) {
      throw new Error('_cartoFlows.extractConditionalByFactor: roi1 === roi2 collapses Compare ' +
        'mode — pick a distinct reference ROI.');
    }
    var topRows = _opt(opts, 'conditionalTopRows');
    if (opts && opts.topRows != null) topRows = opts.topRows;
    var byFactor = {};

    function numberCombo() {
      var combos = ui.findComboboxes(_opt(opts, 'factorNumberMatcher'), opts);
      var idx = (opts && opts.factorNumberIndex != null) ? opts.factorNumberIndex : 0;
      if (combos.length === 0) {
        throw new Error('_cartoFlows.extractConditionalByFactor: no factor-number combobox ' +
          '(pure digits) is visible — is the Conditional tab open with a factor basis set?');
      }
      if (combos.length > 1 && !(opts && opts.factorNumberIndex != null)) {
        throw new Error('_cartoFlows.extractConditionalByFactor: ' + combos.length + ' pure-digit ' +
          'comboboxes match — pass opts.factorNumberIndex (0-based, document order).');
      }
      return combos[idx];
    }

    function one(fid) {
      return ui.selectComboboxOption(numberCombo(), String(fid),
        Object.assign({}, opts, { exact: true }))
        .then(function () { return _delay(_opt(opts, 'gridSettleMs')); })
        .then(function () { return _pollGrid('conditional', opts, 'the Conditional grid'); })
        .then(function (g) {
          byFactor[fid] = _sortDesc(_rowsOf(g.api), 'roi1Count')
            .filter(function (r) { return (r.roi1Count || 0) > 0; })
            .slice(0, topRows);
        })
        .catch(function (err) {
          // A grid that NEVER populates times out here. That is precisely the
          // degraded empty-grid state the ROI1-toggle retry exists to clear, so
          // it must count as empty — not as an opaque error the retry skips.
          byFactor[fid] = { error: err.message, emptyTimeout: !!err.timedOut };
        });
    }

    function pass(ids) {
      var chain = Promise.resolve();
      ids.forEach(function (fid) { chain = chain.then(function () { return one(fid); }); });
      return chain;
    }

    function emptyOnes() {
      return factorIds.filter(function (fid) {
        var r = byFactor[fid];
        if (Array.isArray(r)) return r.length === 0;
        return !!(r && r.emptyTimeout);
      });
    }

    return pass(factorIds).then(function () {
      var empties = emptyOnes();
      if (empties.length === 0) {
        return { byFactor: byFactor, retry: { attempted: false } };
      }
      if (!(opts && opts.roi1 && opts.roi2)) {
        return {
          byFactor: byFactor,
          retry: {
            attempted: false, empty: empties,
            note: 'pass opts.roi1 and opts.roi2 to enable the ROI1-toggle retry'
          }
        };
      }
      // Toggle ROI1 → reference → back, forcing a full Conditional recompute.
      var combos = _roiCombos(opts);
      if (combos.length === 0) {
        return { byFactor: byFactor, retry: { attempted: false, empty: empties,
          note: 'ROI comboboxes not found — cannot toggle' } };
      }
      return ui.selectComboboxOption(combos[0], opts.roi2, opts)
        .then(function () { return _delay(_opt(opts, 'toggleSettleMs')); })
        .then(function () {
          return ui.selectComboboxOption(_roiCombos(opts)[0], opts.roi1, opts);
        })
        .then(function () { return _delay(_opt(opts, 'toggleSettleMs')); })
        .then(function () { return pass(empties); })
        .then(function () {
          var still = emptyOnes();
          return {
            byFactor: byFactor,
            retry: {
              attempted: true, empty: empties, stillEmpty: still,
              recovered: empties.filter(function (f) { return still.indexOf(f) < 0; })
            }
          };
        });
    });
  }

  /**
   * batchFactorViews(titles, opts) → Promise<{results, ok, failed}>
   *
   * Factor View composition for MANY ROIs in one browser round-trip: select each
   * ROI, wait "Fully Loaded", re-assert the panel factor layer (it resets when
   * ROIs are switched rapidly), read the factor grid, move on. Per-ROI failures
   * are RECORDED, not thrown — one bad ROI must not lose a 40-ROI batch.
   *
   * Side effect worth knowing: this computes SGE for every ROI it visits, so a
   * batch run leaves the whole set ready for Compare>Conditional (it records them
   * in window._cartoFlowsState.sgeLoaded like preloadRoiSge does).
   *
   * PERSIST THE RESULT IMMEDIATELY. Re-extracting a batch costs the same wall
   * clock again (~2-3 s/ROI; 30 ROIs ≈ 60-90 s) and the rows are the input to the
   * Conditional stage.
   *
   * opts: { layerName (strongly recommended), keepColumns (default
   *         ['id','roiCount','foldEnrichment']; pass null for whole rows),
   *         factorTab='Factor View', + timings }
   *
   * Source: annotate-roi SKILL.md L1629-1874 (Batch Step 1 whole script:
   * per-ROI loop, ensureLayer re-assert, pollForGrid, panel guard); its ROI-panel
   * guard (L1836-1860, pixel-gated nav clicks) is now ensureRoiPanel.
   */
  function batchFactorViews(titles, opts) {
    var fnName = 'batchFactorViews';
    var ui = _ui(fnName);
    if (!Array.isArray(titles) || titles.length === 0) {
      throw new Error('_cartoFlows.batchFactorViews: titles must be a non-empty array.');
    }
    var factorTab = (opts && opts.factorTab) || 'Factor View';
    var keep = (opts && 'keepColumns' in opts) ? opts.keepColumns
      : ['id', 'roiCount', 'foldEnrichment'];
    var results = {};
    var ok = 0;
    var failed = [];

    function project(rows) {
      if (!keep) return rows;
      return rows.map(function (r) {
        var o = {};
        keep.forEach(function (k) { o[k] = r[k]; });
        return o;
      });
    }

    function one(title) {
      return selectRoi(title, opts).then(function (sel) {
        if (!sel.loaded) throw new Error('never reached "Fully Loaded"');
        var anchor = _roiCombos(opts)[(opts && opts.index) || 0] || null;
        _scopedTab(anchor, factorTab, opts).click();
        return _delay(_opt(opts, 'stepDelayMs'));
      }).then(function () {
        if (!(opts && opts.layerName)) return null;
        return ui.selectLayer(opts.layerName, opts);
      }).then(function () {
        return _pollGrid(_factorRow, opts, 'the Factor View grid for ' + title);
      }).then(function (g) {
        var rows = _sortDesc(_rowsOf(g.api), 'roiCount').filter(function (r) {
          return (r.roiCount || 0) > 0;
        });
        results[title] = project(rows);
        ok++;
      }).catch(function (err) {
        results[title] = { error: err.message };
        failed.push(title);
      });
    }

    return ensureRoiPanel(opts).then(function () {
      var chain = Promise.resolve();
      titles.forEach(function (t) { chain = chain.then(function () { return one(t); }); });
      return chain;
    }).then(function () {
      return { results: results, ok: ok, failed: failed };
    });
  }

  /**
   * prepareSession(opts) → Promise<checklist>
   *
   * Session-start readiness in ONE call: reports what is loaded and applies the
   * two safe, idempotent fixes (open the ROI drawer if closed; select the ROI
   * panel's factor layer if unset), reporting each explicitly. Everything else is
   * reported, never silently repaired.
   *
   * Returns { catalogDeclared, mapReady, roiCount, roiPanelOpened,
   *           layerRowPresent, layerModelMatches, panelLayerStatus, notes[] }.
   *
   * Two checks stay OUT of scope on purpose: whether the factor layer's eye
   * toggle is ON (no readable state without pixels — confirm visually that
   * factor dots are on the map, and flip it with `_cartoUi.toggleLayerEye`), and
   * the reference-ROI preload (that is `preloadRoiSge`, which records its own
   * state). No failed CHECK ever throws — a checklist that throws cannot report
   * a checklist; every failure lands in `notes[]`. (A missing opts.layerName is
   * a caller error and does throw.)
   *
   * opts: { layerName (required — factor-set name from the registry),
   *         viewButtonText='Factor View', root }
   *
   * Source: cartoscope-bookmark mode_c_initialize.md L26-171 (Steps 3/4a/5:
   * layer presence, eye toggle, model check), L175-215 (Step 5b panel layer),
   * L321-333 (the 8-item checklist); annotate-roi SKILL.md L29-48 (the same
   * prerequisites stated from the consumer side).
   */
  function prepareSession(opts) {
    var fnName = 'prepareSession';
    var ui = _ui(fnName);
    var fiber = _fiber(fnName);
    var layerName = opts && opts.layerName;
    if (!layerName) {
      throw new Error('_cartoFlows.prepareSession: opts.layerName is required (the factor-set ' +
        'name from the catalogs registry, e.g. the decode id you annotate against).');
    }
    var viewButtonText = (opts && opts.viewButtonText) || 'Factor View';
    var out = {
      catalogDeclared: !!(window._cartoCatalog && window._cartoCatalog.catalogId),
      mapReady: false, roiCount: 0, roiPanelOpened: null,
      layerRowPresent: false, layerModelMatches: false,
      panelLayerStatus: null, notes: []
    };

    try {
      fiber.findMapDraw(opts);
      out.mapReady = true;
    } catch (e) {
      out.notes.push('map/draw handles not found — the dataset is probably still loading ' +
        '(bookmarks take 10-30 s+; a 404 for the bookmark URL in the console is a red herring): ' +
        e.message);
    }
    try {
      out.roiCount = fiber.findShapeArray(opts).length;
    } catch (e) {
      out.notes.push('no ROI shape array yet: ' + e.message);
    }
    try {
      var row = ui.findLayerRow(viewButtonText, { optional: true, root: opts && opts.root });
      out.layerRowPresent = !!row;
      if (row) {
        out.layerModelMatches = _text(row).indexOf(layerName) >= 0;
        if (!out.layerModelMatches) {
          out.notes.push('the "' + viewButtonText + '" layer row does not mention "' + layerName +
            '" — switch its model dropdown, or add a Factor Set Layer via "Load Layers".');
        }
      } else {
        out.notes.push('no "' + viewButtonText + '" layer row in the sidebar — add one via ' +
          '"Load Layers" > "Factor Set Layer".');
      }
    } catch (e) {
      out.notes.push('layer row probe failed: ' + e.message);
    }
    out.notes.push('Factor-layer VISIBILITY (eye toggle) is not machine-readable — confirm ' +
      'factor dots on the map visually; toggle with _cartoUi.toggleLayerEye("' +
      viewButtonText + '").');

    return ensureRoiPanel(opts).then(function (p) {
      out.roiPanelOpened = p.toggled ? 'opened-by-this-call' : 'already-open';
      return ui.selectLayer(layerName, opts);
    }).then(function (sel) {
      out.panelLayerStatus = sel.status;
      if (sel.status === 'placeholder-not-found') {
        out.notes.push('the ROI panel\'s "Select layer" placeholder was absent — normally means ' +
          'it is already set; verify once via a Factor View read.');
      }
      return out;
    }).catch(function (e) {
      out.notes.push('panel preparation incomplete: ' + e.message);
      return out;
    });
  }

  window._cartoFlows = {
    ensureRoiPanel: ensureRoiPanel,
    listRoiTitles: listRoiTitles,
    selectRoi: selectRoi,
    preloadRoiSge: preloadRoiSge,
    createRoiFromPolygon: createRoiFromPolygon,
    extractRoiViews: extractRoiViews,
    roiCentroid: roiCentroid,
    enterConditional: enterConditional,
    extractConditionalByFactor: extractConditionalByFactor,
    batchFactorViews: batchFactorViews,
    prepareSession: prepareSession
  };
})();
