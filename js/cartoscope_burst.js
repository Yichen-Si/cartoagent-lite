/**
 * cartoagent-lite — js/cartoscope_burst.js
 * Burst-draw support for CartoScope: install/uninstall a draw.selectionchange
 * listener that turns each completed (deselected) polygon into an uploaded ROI,
 * plus the calibration primitives — lng/lat→spatial transform builder,
 * reference-ROI drift measurement, and the affine drift fit.
 * Public namespace: window._cartoBurst.
 *
 * @status: consolidated-unvalidated
 *   Validation so far = `node --check` + consolidation review only. Live browser
 *   validation is tracked in docs/COMPAT.md §3 (DESIGN §4).
 *
 * CALIBRATION CONTRACT — this module ships NO transform constants. The lng/lat →
 * spatial mapping ({scale, offX, offY}) and the affine drift coefficients
 * ({a, b_sx, c_sy} per axis) are DATASET-CALIBRATED OUTPUTS, produced by the
 * procedures in skills/cartoscope-burst-draw/SKILL.md and passed in via opts.
 * Worked-example values for one dataset live in that skill's appendix — never here.
 *
 * Model forms (semantics of the parameters):
 *   forward transform:  spatial = (lnglat + off) / scale        (isotropic scale)
 *   drift per axis:     drift(sx, sy) = a + b_sx*sx + c_sy*sy   (least squares)
 *   correction:         corrected = spatial − drift(sx, sy)     (applied offline)
 *
 * Dependencies: js/cartoscope_fiber.js (findMapDraw, findShapeArray) is required
 * by install() and measureReferenceDrift(); js/cartoscope_roi_io.js (uploadRois)
 * is required by install(). makeLnglatToSpatial, transformDrawGeom and
 * fitDriftAffine are dependency-free. Missing modules throw descriptive errors.
 *
 * Registry contract (DESIGN §3): sessions set
 *   window._cartoCatalog = { catalogId: '<catalog-id>', zoomLevel: <zoom> }
 * install() requires opts.catalogId, throws on mismatch with window._cartoCatalog,
 * and stamps every uploaded ROI with the session's catalogId + zoomLevel (the
 * source hardcoded a per-dataset zoom; the registry supplies it now).
 *
 * Provenance: consolidated from earlier analysis code by the same author (not distributed).
 * The per-function notes cite line numbers in the original skill and script
 * files, which are not distributed. Import record: PROVENANCE.tsv.
 */
(function () {
  'use strict';

  var DEFAULTS = {
    prefix: 'ROI',
    color: '#FF4444',
    padWidth: 3,
    refTitlePrefix: '#'
  };

  function _requireCatalog(opts, fnName) {
    var cat = window._cartoCatalog;
    if (!cat || !cat.catalogId) {
      throw new Error('_cartoBurst.' + fnName + ': window._cartoCatalog is not set. Set it once ' +
        'per session from the resolved catalogs registry (DESIGN §3), e.g. ' +
        'window._cartoCatalog = { catalogId: "<catalog-id>", zoomLevel: <zoom> }.');
    }
    if (!opts || !opts.catalogId) {
      throw new Error('_cartoBurst.' + fnName + ': opts.catalogId is required (double-entry ' +
        'check against window._cartoCatalog).');
    }
    if (opts.catalogId !== cat.catalogId) {
      throw new Error('_cartoBurst.' + fnName + ': catalogId mismatch — opts.catalogId="' +
        opts.catalogId + '" but the session declares "' + cat.catalogId +
        '". Refusing a cross-dataset operation.');
    }
    return cat;
  }

  function _requireModule(name, file, fnName) {
    if (!window[name]) {
      throw new Error('_cartoBurst.' + fnName + ': ' + file + ' is not loaded — inject it ' +
        '(addScriptTag) before this operation.');
    }
    return window[name];
  }

  function _validateCal(cal, fnName) {
    if (!cal || typeof cal.scale !== 'number' || cal.scale === 0 ||
        typeof cal.offX !== 'number' || typeof cal.offY !== 'number') {
      throw new Error('_cartoBurst.' + fnName + ': opts.cal {scale, offX, offY} is required. ' +
        'These are dataset-calibrated OUTPUTS (skills/cartoscope-burst-draw calibration ' +
        'procedure), not library constants — there are no defaults.');
    }
    return cal;
  }

  function _pad(n, width) {
    var s = String(n);
    while (s.length < width) s = '0' + s;
    return s;
  }

  /**
   * makeLnglatToSpatial(cal) → function(lng, lat) → [sx, sy]
   *
   * Build the forward Draw-coordinate transform from calibration params:
   * spatial = (lnglat + off) / scale, isotropic. cal = {scale, offX, offY} is
   * REQUIRED — the values are calibration outputs per dataset (see the skill's
   * calibration procedure; a worked example lives in its appendix).
   *
   * Source: cartoscope-burst-draw SKILL.md L158-165 (lnglatToSpatial with
   * inlined constants — constants REMOVED here per DESIGN §8A).
   */
  function makeLnglatToSpatial(cal) {
    _validateCal(cal, 'makeLnglatToSpatial');
    return function (lng, lat) {
      return [(lng + cal.offX) / cal.scale, (lat + cal.offY) / cal.scale];
    };
  }

  /**
   * transformDrawGeom(geom, toSpatial) → MultiPolygon (spatial units)
   *
   * Convert a Polygon or MultiPolygon fresh from Mapbox Draw (lng/lat rings)
   * into the MultiPolygon-in-spatial-µm form CartoScope stores. For a
   * MultiPolygon input only the first polygon is taken (source semantics —
   * Draw emits one polygon per completed shape).
   *
   * Source: cartoscope-burst-draw SKILL.md L167-174 (transformGeom).
   */
  function transformDrawGeom(geom, toSpatial) {
    if (!geom || (geom.type !== 'Polygon' && geom.type !== 'MultiPolygon')) {
      throw new Error('_cartoBurst.transformDrawGeom: expected a Polygon or MultiPolygon ' +
        'from Mapbox Draw, got ' + (geom && geom.type ? geom.type : String(geom)) + '.');
    }
    if (typeof toSpatial !== 'function') {
      throw new Error('_cartoBurst.transformDrawGeom: toSpatial must be a function — build ' +
        'it with makeLnglatToSpatial(cal).');
    }
    var rings = geom.type === 'Polygon' ? geom.coordinates : geom.coordinates[0];
    var newRings = rings.map(function (ring) {
      return ring.map(function (pt) { return toSpatial(pt[0], pt[1]); });
    });
    return { type: 'MultiPolygon', coordinates: [newRings] };
  }

  /**
   * install(opts) → { installed, next, color, max }
   *
   * Install the burst-draw listener: on every draw.selectionchange that signals
   * a completed-and-deselected polygon (empty e.features with drawn features
   * present), transform the polygon via transformDrawGeom, name it
   * prefix + zero-padded counter, clear the draw canvas, and upload it as a
   * CartoScope-native ROI via _cartoRoiIo.uploadRois (which enforces the
   * single-object payload and the .geojson-scoped file-input selector).
   *
   * opts: { catalogId (required), cal (required {scale, offX, offY}),
   *         nextNum (required int), prefix='ROI', color='#FF4444',
   *         max=Infinity, padWidth=3, intervalMs (uploadRois passthrough) }
   *
   * Preconditions: map fully loaded (findMapDraw throws otherwise) and the ROI
   * panel open — the upload file input only exists while it is open; a closed
   * panel surfaces as a descriptive uploadRois rejection on the FIRST polygon
   * (recorded in state.errors and the console), so open the panel first.
   *
   * State lives at window._cartoBurstState (count, nextNum, errors, ...).
   * Re-installing uninstalls the previous listener first. A polygon left
   * unfinished by a previous session is cleared at install (deleteAll); the
   * lock flag swallows any selectionchange that fires during an upload.
   *
   * Sources: cartoscope-burst-draw SKILL.md L144-256 (Step 2: listener install,
   * lock/counter/deleteAll flow; inline uploadROI replaced by
   * _cartoRoiIo.uploadRois; window._csMap/_csDraw globals replaced by
   * _cartoFiber.findMapDraw) and L645-652 (restart-after-reconnect — re-inject
   * modules and re-install with an updated nextNum).
   */
  function install(opts) {
    var fnName = 'install';
    var cat = _requireCatalog(opts, fnName);
    var fiber = _requireModule('_cartoFiber', 'js/cartoscope_fiber.js', fnName);
    var roiIo = _requireModule('_cartoRoiIo', 'js/cartoscope_roi_io.js', fnName);
    var toSpatial = makeLnglatToSpatial(opts.cal);
    if (typeof opts.nextNum !== 'number' || !isFinite(opts.nextNum)) {
      throw new Error('_cartoBurst.install: opts.nextNum (integer) is required — detect it ' +
        'from your own ROI name map + the live session (see the skill).');
    }
    if (typeof cat.zoomLevel !== 'number') {
      throw new Error('_cartoBurst.install: window._cartoCatalog.zoomLevel is required — ' +
        'every uploaded ROI is stamped with it (set it from the catalogs registry).');
    }

    uninstall(); // idempotent cleanup of any previous listener
    var md = fiber.findMapDraw(opts);

    var state = {
      active: true,
      locked: false,
      count: 0,
      nextNum: Math.floor(opts.nextNum),
      prefix: opts.prefix != null ? opts.prefix : DEFAULTS.prefix,
      color: opts.color != null ? opts.color : DEFAULTS.color,
      max: opts.max != null ? opts.max : Infinity,
      padWidth: opts.padWidth != null ? opts.padWidth : DEFAULTS.padWidth,
      catalogId: opts.catalogId,
      errors: [],
      map: md.map,
      draw: md.draw,
      handler: null
    };

    md.draw.deleteAll(); // clear stale draw state from any previous session

    state.handler = function (e) {
      if (!state.active || state.locked) return;
      if (e && e.features && e.features.length > 0) return; // polygon still selected
      var drawn = state.draw.getAll();
      if (!drawn.features.length) return; // nothing drawn

      state.locked = true;
      var spatialGeom;
      try {
        spatialGeom = transformDrawGeom(drawn.features[0].geometry, toSpatial);
      } catch (err) {
        state.errors.push({ title: null, message: String((err && err.message) || err) });
        console.error('[cartoBurst] transform error:', err);
        state.locked = false;
        return;
      }

      // nextNum advances now (the number is claimed the moment we attempt it, so
      // a failure never silently reuses a title), but `count` is the count of
      // ROIs actually CREATED and is incremented only on success — otherwise a
      // failed upload both inflates the status report and consumes a slot
      // against `max`, letting later draws run past the configured maximum.
      var title = state.prefix + _pad(state.nextNum, state.padWidth);
      state.nextNum++;
      state.draw.deleteAll(); // clear the canvas immediately

      var roi = {
        catalogId: state.catalogId,
        expectedLoadingOption: 'all',
        zoomLevel: cat.zoomLevel,
        title: title,
        color: state.color,
        geometry: { type: 'Feature', properties: {}, geometry: spatialGeom }
      };
      console.log('[cartoBurst] uploading', title, '(' + (state.count + 1) + '/' +
        (state.max === Infinity ? 'unlimited' : state.max) + ')');
      roiIo.uploadRois([roi], { catalogId: state.catalogId, intervalMs: opts.intervalMs })
        .then(function (res) {
          var failed = !!(res.errors && res.errors.length);
          if (failed) {
            state.errors.push.apply(state.errors, res.errors);
            console.error('[cartoBurst] upload reported errors for ' + title +
              ' — NOT counted toward max.');
          } else {
            state.count++;
            console.log('[cartoBurst]', title, 'registered');
          }
          if (state.count >= state.max) {
            console.log('[cartoBurst] reached max (' + state.max + ') — uninstalling.');
            uninstall();
          }
          state.locked = false;
        }, function (err) {
          state.errors.push({ title: title, message: String((err && err.message) || err) });
          console.error('[cartoBurst] upload error for ' + title +
            ' — NOT counted toward max:', err);
          state.locked = false;
        });
    };

    md.map.on('draw.selectionchange', state.handler);
    window._cartoBurstState = state;
    return {
      installed: true,
      next: state.prefix + _pad(state.nextNum, state.padWidth),
      color: state.color,
      max: state.max === Infinity ? 'unlimited' : state.max
    };
  }

  /**
   * uninstall() → { stopped, count, errors } | { stopped:false, count:0, note }
   *
   * Remove the burst listener, clear the draw canvas, and report how many ROIs
   * this burst session created (plus any accumulated per-ROI errors). Safe to
   * call when nothing is installed (typed no-op result, never a throw).
   *
   * Source: cartoscope-burst-draw SKILL.md L279-288 (stop snippet) and
   * L150-156 (install-time cleanup of an existing listener).
   */
  function uninstall() {
    var state = window._cartoBurstState;
    if (!state) return { stopped: false, count: 0, note: 'no burst listener installed' };
    state.active = false;
    if (state.map && state.handler) {
      state.map.off('draw.selectionchange', state.handler);
    }
    if (state.draw) {
      try { state.draw.deleteAll(); } catch (e) { /* draw already torn down */ }
    }
    window._cartoBurstState = null;
    return { stopped: true, count: state.count, errors: state.errors };
  }

  /**
   * status() → { active, count, next, max, errors } | { active:false, count:0 }
   *
   * Read-only peek at the live burst session (for progress checks between
   * draws). Authored for this module (no direct source snippet — the source
   * skill inspected window._burstCount ad hoc).
   */
  function status() {
    var state = window._cartoBurstState;
    if (!state) return { active: false, count: 0 };
    return {
      active: state.active,
      count: state.count,
      next: state.prefix + _pad(state.nextNum, state.padWidth),
      max: state.max === Infinity ? 'unlimited' : state.max,
      errors: state.errors.length
    };
  }

  /**
   * measureReferenceDrift(opts) → [{ title, sx, sy, dx_um, dy_um, matchedSource }]
   *
   * Measure the true rendering drift at each manually-created reference ROI:
   * compare the lng/lat centroid CartoScope actually renders (the ROI's
   * non-bookmark MapLibre source, s-roi-<uuid>) against the lng/lat predicted
   * by pushing its stored spatial centroid through the forward calibration
   * (predLng = sx*scale − offX). Matching is by exact vertex count + nearest
   * predicted-position distance in lng/lat space (geometric, no screen pixels).
   * dx_um/dy_um are the measured drifts in spatial units — feed the returned
   * array to fitDriftAffine.
   *
   * opts: { cal (required {scale, offX, offY}), refPredicate (default: title
   *         starts with '#' — CartoScope's auto-assigned reference names; pass
   *         a custom predicate for user-named references), map (optional
   *         override), + findShapeArray passthrough opts }
   *
   * Throws when no shapes match the predicate, when the session has no
   * non-bookmark s-roi-* sources (reference ROIs must be created in THIS
   * session — bookmark-restored ROIs render from s-roi-bookmark-* sources and
   * carry no measurable drift), and when nothing matches by vertex count.
   *
   * Source: cartoscope-burst-draw SKILL.md L344-400 (Step 4a measurement:
   * fiber walk replaced by _cartoFiber.findShapeArray; silent empty results
   * replaced by descriptive throws).
   */
  function measureReferenceDrift(opts) {
    var fnName = 'measureReferenceDrift';
    var fiber = _requireModule('_cartoFiber', 'js/cartoscope_fiber.js', fnName);
    var cal = _validateCal(opts && opts.cal, fnName);
    var predicate = (opts && opts.refPredicate) || function (s) {
      return typeof s.title === 'string' && s.title.charAt(0) === DEFAULTS.refTitlePrefix;
    };

    var shapes = fiber.findShapeArray(opts);
    var refs = [];
    for (var i = 0; i < shapes.length; i++) {
      if (shapes[i].geometry && predicate(shapes[i])) refs.push(shapes[i]);
    }
    if (refs.length === 0) {
      throw new Error('_cartoBurst.measureReferenceDrift: no reference ROIs matched the ' +
        'predicate (default: title starting with "' + DEFAULTS.refTitlePrefix + '"). Create ' +
        '~5 reference ROIs via standard Create in THIS session, or pass opts.refPredicate.');
    }

    var map = (opts && opts.map) || fiber.findMapDraw(opts).map;
    var sources = map.getStyle().sources;
    var candidates = [];
    Object.keys(sources).forEach(function (id) {
      if (id.indexOf('s-roi-') !== 0 || id.indexOf('bookmark') >= 0) return;
      var g = sources[id].data && sources[id].data.geometry;
      if (!g || !g.coordinates) return;
      var ring = g.type === 'MultiPolygon' ? g.coordinates[0][0] : g.coordinates[0];
      var lngSum = 0, latSum = 0;
      for (var v = 0; v < ring.length; v++) { lngSum += ring[v][0]; latSum += ring[v][1]; }
      candidates.push({
        id: id, lng: lngSum / ring.length, lat: latSum / ring.length, nVerts: ring.length
      });
    });
    if (candidates.length === 0) {
      throw new Error('_cartoBurst.measureReferenceDrift: no non-bookmark s-roi-* MapLibre ' +
        'sources found — reference ROIs must be created in this browser session (not restored ' +
        'from a bookmark; restored ROIs render from s-roi-bookmark-* and have no drift).');
    }

    var out = [];
    refs.forEach(function (s) {
      var g = (s.geometry && s.geometry.geometry) || s.geometry;
      var ring = g.type === 'MultiPolygon' ? g.coordinates[0][0] : g.coordinates[0];
      var sxSum = 0, sySum = 0;
      for (var v = 0; v < ring.length; v++) { sxSum += ring[v][0]; sySum += ring[v][1]; }
      var sx = sxSum / ring.length, sy = sySum / ring.length;
      var predLng = sx * cal.scale - cal.offX;
      var predLat = sy * cal.scale - cal.offY;
      var best = null, bestDist = Infinity;
      candidates.forEach(function (c) {
        if (c.nVerts !== ring.length) return;
        var d = Math.sqrt(Math.pow(c.lng - predLng, 2) + Math.pow(c.lat - predLat, 2));
        if (d < bestDist) { bestDist = d; best = c; }
      });
      if (!best) return; // no source with the same vertex count — skip this ref
      out.push({
        title: s.title, sx: sx, sy: sy,
        dx_um: (best.lng - predLng) / cal.scale,
        dy_um: (best.lat - predLat) / cal.scale,
        matchedSource: best.id
      });
    });
    if (out.length === 0) {
      throw new Error('_cartoBurst.measureReferenceDrift: none of the ' + refs.length +
        ' reference ROIs matched a MapLibre source by vertex count — were they drawn in ' +
        'this session? (Edited/simplified geometry changes the vertex count.)');
    }
    return out;
  }

  /**
   * fitDriftAffine(refs) → { fitDx: {a, b_sx, c_sy}, fitDy: {a, b_sx, c_sy}, nRefs }
   *
   * Least-squares fit of the position-dependent drift model, one 3-parameter
   * affine per axis:  drift = a + b_sx*sx + c_sy*sy. Input is the array from
   * measureReferenceDrift (needs sx, sy, dx_um, dy_um per point). Minimum 3
   * points (exactly determined); 5+ spanning the burst-draw extent recommended.
   * The correction applied offline is the NEGATIVE of the fitted drift.
   * Pure function — no browser dependencies.
   *
   * Source: cartoscope-burst-draw SKILL.md L404-438 (Step 4a fitAffine —
   * normal-equations solve via 3x3 Cramer's rule, preserved; singular matrix
   * now throws instead of returning NaN coefficients).
   */
  function fitDriftAffine(refs) {
    if (!Array.isArray(refs) || refs.length < 3) {
      throw new Error('_cartoBurst.fitDriftAffine: need >= 3 reference points (5+ spanning ' +
        'the burst-draw extent recommended); got ' + (Array.isArray(refs) ? refs.length : 0) + '.');
    }
    function det3(m) {
      return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
           - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
           + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }
    function solve(field) {
      var XtX = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
      var Xty = [0, 0, 0];
      for (var i = 0; i < refs.length; i++) {
        var row = [1, refs[i].sx, refs[i].sy];
        var y = refs[i][field];
        if (typeof y !== 'number' || !isFinite(y)) {
          throw new Error('_cartoBurst.fitDriftAffine: refs[' + i + '].' + field +
            ' is not a finite number — pass the array from measureReferenceDrift.');
        }
        for (var j = 0; j < 3; j++) {
          Xty[j] += row[j] * y;
          for (var k = 0; k < 3; k++) XtX[j][k] += row[j] * row[k];
        }
      }
      var D = det3(XtX);
      if (!isFinite(D) || D === 0) {
        throw new Error('_cartoBurst.fitDriftAffine: singular normal matrix — reference ROIs ' +
          'are collinear or coincident; spread them across the burst-draw extent.');
      }
      var beta = [];
      for (var col = 0; col < 3; col++) {
        var M = [XtX[0].slice(), XtX[1].slice(), XtX[2].slice()];
        for (var r2 = 0; r2 < 3; r2++) M[r2][col] = Xty[r2];
        beta.push(det3(M) / D);
      }
      return { a: beta[0], b_sx: beta[1], c_sy: beta[2] };
    }
    return { fitDx: solve('dx_um'), fitDy: solve('dy_um'), nRefs: refs.length };
  }

  window._cartoBurst = {
    makeLnglatToSpatial: makeLnglatToSpatial,
    transformDrawGeom: transformDrawGeom,
    install: install,
    uninstall: uninstall,
    status: status,
    measureReferenceDrift: measureReferenceDrift,
    fitDriftAffine: fitDriftAffine
  };
})();
