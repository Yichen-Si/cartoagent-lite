// cartoagent-lite — runbooks/percell_roi_verification.md step 4, as ONE Playwright script.
// Run with the Playwright MCP tool browser_run_code_unsafe({ filename: <this file> }) from a
// directory Playwright may read (your working directory's .playwright-mcp/). Edit CFG only.
// What it does, in order (draw order = add order, latest on top, so layers go in bottom-up and
// the ROIs last): open the zero-ROI launch URL -> Load -> add DAPI, the factor layer (hidden),
// the Xenium Ranger cell layer, the gene layers (radius 0.6) -> ROI drawer -> Upload (multi-file
// input) -> verify N ROIs, no duplicate titles -> frame the first ROI -> save an unlisted bookmark
// -> return the URL and the timings -> reopen the bookmark in a second page and verify the restore.
// Gene groups carry a pinned colour (Edit Layer -> swatch -> HEX field, fill() not typing); the factor layer
// is put in RAW_PIXEL mode with a double-click solo set built in the Factor drawer (CartoScope stores the
// set in the bookmark but does not apply it to the map on restore: one double-click pair re-applies it).
// Nothing here writes to the repo.
async (page) => {
  const CFG = {
    launchUrl: 'https://test.cartoscope.app/dataset?uri=s3%2Fcartostore%2Fdata%2Fbatch%3D2025_12%2Fmouse-embryo-pup-collection%2Fxenium-prime-mouse-pup-ffpe-v2-20251221',
    catalogId: 'xenium-prime-mouse-pup-ffpe-v2-20251221',
    fiberJs: '/path/to/workdir/js/cartoscope_fiber.js',   // set to your own path
    roiDir: '/path/to/workdir/verify_rois_pv',   // set to your own path
    roiFiles: ["00_pv0904_OCB_FDOM_01.geojson", "01_pv0904_OCB_FDOM_02.geojson", "02_pv0904_OCB_FDOM_03.geojson", "03_pv0904_OCB_FDOM_04.geojson", "04_pv0904_OCB_FDOM_05.geojson", "05_pv0904_OCB_FDOM_06.geojson", "06_pv0904_OCB_FDOM_07.geojson", "07_pv0904_OCB_FDOM_08.geojson", "08_pv0904_OCB_FDOM_09.geojson", "09_pv0904_OCB_SPILL_01.geojson", "10_pv0904_OCB_SPILL_02.geojson", "11_pv0904_OCB_SPILL_03.geojson", "12_pv0904_OCB_SPILL_04.geojson", "13_pv0904_OCB_SPILL_05.geojson", "14_pv0904_OCB_UNCL_01.geojson", "15_pv0904_OCB_UNCL_02.geojson", "16_pv0904_OCB_UNCL_03.geojson", "17_pv0904_OCB_UNCL_04.geojson", "18_pv0904_OCB_UNCL_05.geojson", "19_pv0904_OCB_CLEAN_01.geojson", "20_pv0904_OCB_CLEAN_02.geojson", "21_pv0904_OCB_CLEAN_03.geojson", "22_pv0904_OCM_FDOM_01.geojson", "23_pv0904_OCM_FDOM_02.geojson", "24_pv0904_OCM_FDOM_03.geojson", "25_pv0904_OCM_SPILL_01.geojson", "26_pv0904_OCM_SPILL_02.geojson", "27_pv0904_OCM_SPILL_03.geojson", "28_pv0904_OCH_CLEAN_01.geojson", "29_pv0904_OCH_CLEAN_02.geojson", "30_pv0904_OCH_CLEAN_03.geojson", "31_pv0904_OCH_CLEAN_04.geojson", "32_pv0904_SCL_FDOM_01.geojson", "33_pv0904_SCL_FDOM_02.geojson", "34_pv0904_SCL_FDOM_03.geojson", "35_pv0904_SCL_CLEAN_01.geojson", "36_pv0904_SCL_CLEAN_02.geojson"],
    firstRoi: 'pv0904/OCB_FDOM_08',   // review order 2026-09-05: the one trabecular foreign-dominated cell first
    zoom: 20,
    // draw order = add order (latest on top): these go UNDER the ROIs …
    layersUnderRois: [
      { kind: 'bg', name: 'DAPI nuclear staining' },
      { kind: 'factor', name: 't18-f192: FICTURE - 192 factor LDA with 18µm hexagons', mode: 'RAW_PIXEL', factorSubset: [42, 48, 118, 49, 113, 44, 50, 18, 4], hide: true },   // RAW_PIXEL = the only mode whose per-factor solo (double-click in the Factor drawer) works; the set = septoclast F42 / myeloid F48 / resorption F118 / bone matrix F49 / hypertrophic F113 / cartilage ECM F44 / ossification niche F50 / perichondrial F18 / collagenous matrix F4; saved hidden so the review opens on molecules
      { kind: 'factor', name: 'cell: Xenium cell segmentation and clustering (Xenium Ranger)', mode: 'CELLS', radius: 0.6 },   // centroid dots by cluster; BOUNDARIES/CELL&BOUND fill the cells opaquely (the Opacity slider does not reach that fill) and hide the DAPI — the reviewer flips the row's mode combobox when outlines are wanted
    ],
    roiOpacity: 0.3,   // the upload's fill is 0.8 (hides nuclei and molecules inside the outline); set in bulk after the upload
    // … and these go OVER them (molecules must stay visible inside the ROI fill)
    layersOverRois: [
      { kind: 'gene', genes: ['Col10a1'], group: 'Col10a1', radius: 0.6, color: '#007FFF' },   // a group of one: Individual mode does not add reliably under automation; colours pinned to the palette of the earlier review bookmark (CartoScope assigns by insertion order otherwise)
      { kind: 'gene', genes: ['Col1a1', 'Ibsp'], group: 'Col1a1+Ibsp (osteoblast matrix)', radius: 0.6, color: '#7F32CC' },
      { kind: 'gene', genes: ['Ctsk', 'Acp5'], group: 'Ctsk+Acp5 (osteoclast)', radius: 0.6, color: '#FFE598' },
      { kind: 'gene', genes: ['Abcc9', 'Gjc1', 'Gucy1a1', 'Heyl', 'Itga1', 'Kcnj8', 'Mcam', 'Notch3', 'S1pr3', 'Trpc3', 'Vstm4'], group: 'F42x (septoclast side of panel E)', radius: 0.6, color: '#66FF66' },   // the discriminant's F42 core without Pdgfrb (frozen core_members.tsv); replaces Mmp13+Mmp14+Pdgfrb, whose Mmp13/Mmp14 are F118 core and whose Pdgfrb is the gene panel E removes
    ],
    bookmark: {
      title: 'percell-verify-2026-09-05b',
      description: '37 osteoclast-lineage XR cells (group pv0904) for manual spillover verdicts: OCB_FDOM 9 / OCB_SPILL 5 / OCB_UNCL 5 / OCB_CLEAN 3 / OCM_FDOM 3 / OCM_SPILL 3 / OCH_CLEAN 4 / SCL_FDOM 3 / SCL_CLEAN 2. Layers: DAPI; t18-f192 in RAW_PIXEL mode, HIDDEN, with the Factor-drawer solo set 42/48/118/49/113/44/50/18/4 (to see it: show the layer, open the Factor drawer from the row, double-click any tile twice); Xenium Ranger cells (CELLS r0.6); ROI fill 0.3; gene groups on top with pinned colours: Col10a1 blue #007FFF / Col1a1+Ibsp purple #7F32CC / Ctsk+Acp5 yellow #FFE598 / F42x green #66FF66 (F42 core without Pdgfrb = the septoclast side of panel E; replaces Mmp13+Mmp14+Pdgfrb). Supersedes the earlier review bookmark. Opens on pv0904/OCB_FDOM_08.',
    },
  };
  const T = {}; const t0 = Date.now(); const mark = (k) => { T[k] = Date.now() - t0; };
  const wait = (ms) => page.waitForTimeout(ms);
  const dlg = page.locator('[role="dialog"]');
  const layerRows = () => page.getByRole('button', { name: /^(Hide|Show) Layer / });
  const layerNames = () => layerRows().evaluateAll(els => els.map(e => e.innerText.replace(/\n+/g, ' | ').slice(0, 80)));
  const rowByText = (t) => layerRows().filter({ hasText: t }).first();
  // Edit-Layer popovers and the Load menu leave an invisible full-screen MuiBackdrop that Escape does
  // NOT remove (it blocks every later click); click it away, then Escape for dialogs.
  const closeAll = async () => { for (let i = 0; i < 3; i++) { const bd = page.locator('.MuiBackdrop-root').first(); if (!(await bd.count())) break; await bd.click({ position: { x: 10, y: 400 }, force: true }).catch(() => null); await wait(250); } await page.keyboard.press('Escape'); await wait(250); };
  const shapeCount = () => page.evaluate(() => { try { return window._cartoFiber.findShapeArray().length; } catch (e) { return 0; } });

  // 1. launch a zero-ROI session
  await page.goto(CFG.launchUrl);
  await page.locator('[role="dialog"] button', { hasText: /^Load$/ }).click({ timeout: 60000 });
  const roiBtn = page.getByRole('button', { name: 'Toggle ROI drawer to create and compare regions.' });
  await roiBtn.waitFor({ state: 'visible', timeout: 180000 });
  await page.waitForFunction((cat) => document.body.innerText.includes('Dataset ID: ' + cat), CFG.catalogId, { timeout: 120000 });
  await page.addScriptTag({ path: CFG.fiberJs });
  await page.waitForFunction(() => { try { window._cartoFiber.findMapDraw(); return true; } catch (e) { return false; } }, null, { timeout: 120000 });
  mark('sessionReady');
  if (await shapeCount()) throw new Error('launch session is not empty: ' + (await shapeCount()) + ' ROIs');
  // the layer drawer starts CLOSED on a launch session; its Load button only exists while open
  if (!(await page.locator('input[placeholder="Search layers…"]').count())) { await page.getByRole('button', { name: 'Toggle Layer drawer.' }).click(); await wait(1500); }
  await page.getByRole('button', { name: 'Add gene, factor, or background layers.' }).waitFor({ state: 'visible', timeout: 15000 });

  // 2. layers, bottom-up
  const openLoad = async (item) => { await closeAll(); await page.getByRole('button', { name: 'Add gene, factor, or background layers.' }).click(); await wait(700); await page.getByText(item, { exact: true }).click(); await dlg.waitFor({ state: 'visible', timeout: 15000 }); await wait(800); };
  const pickListItem = async (label) => { await dlg.getByText(label, { exact: true }).locator('xpath=preceding-sibling::*[name()="svg"][1]').click(); await wait(250); };
  const done = async () => { await dlg.locator('button', { hasText: /^Done$/ }).click(); await wait(2500); };
  const setFilter = (gene) => page.evaluate((gene) => { const d = document.querySelector('[role="dialog"]'); const g = window._cartoFiber.gridApi((row) => !!row && ('gene' in row), { rootElement: d }); g.api.setFilterModel({ items: gene ? [{ field: 'gene', operator: 'equals', value: gene }] : [] }); }, gene);
  const setRange = async (row, idx, value) => { // Edit Layer popover: range 0 = opacity, 1 = radius
    await row.locator('[aria-label="Edit Layer"] button').first().dispatchEvent('click'); await wait(600);   // the tooltip span intercepts real pointer events on some rows
    const pop = page.locator('.MuiPopover-root').last();
    await page.locator('input[type="range"]').nth(idx).waitFor({ state: 'attached', timeout: 10000 });
    await page.locator('input[type="range"]').nth(idx).evaluate((el, v) => { Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(el, v); el.dispatchEvent(new Event('input', { bubbles: true })); el.dispatchEvent(new Event('change', { bubbles: true })); }, String(value));
    await wait(300); const txt = await pop.evaluate(p => p.innerText.replace(/\n+/g, ' ').slice(0, 200)); await closeAll(); return txt;
  };
  const added = [];
  const addLayers = async (list) => { for (const L of list) {
    const before = (await layerNames()).length;
    let label;
    if (L.kind === 'bg') { await openLoad('Background Layer'); await pickListItem(L.name); await done(); label = L.name; }
    else if (L.kind === 'factor') { await openLoad('Factor Set Layer'); await pickListItem(L.name); await done(); label = L.name; }
    else {
      await openLoad('Gene (Gene Group) Layer');
      const sw = dlg.locator('.MuiSwitch-root input[type="checkbox"]').first();
      const wantGroup = true; L.group = L.group || L.genes.join('+');   // always Group mode (tick → chips → Add → Done)
      if (!(await sw.isChecked())) { await sw.click(); await wait(400); }
      for (const g of L.genes) {
        await setFilter(g); await wait(600);
        const r = dlg.locator(`.MuiDataGrid-row[data-id="${g}"]`); await r.waitFor({ state: 'attached', timeout: 10000 });
        if (wantGroup) await r.locator('input[type="checkbox"]').first().click(); else await r.locator('.MuiDataGrid-cell[data-field="gene"]').click();
        await wait(300);
      }
      await setFilter(null); await wait(300);
      if (wantGroup) { await dlg.locator('input[placeholder="Optional name..."]').fill(L.group); await dlg.locator('button', { hasText: /^Add$/ }).first().click(); await wait(500); }
      await done();
      label = wantGroup ? L.group : L.genes[0];
    }
    const names = await layerNames();
    if (names.length !== before + 1 || !names.some(n => n.includes(label))) throw new Error('layer not added: ' + label + ' — list: ' + names.slice(0, 6).join(' / '));
    const row = rowByText(label);
    const tweaks = {};
    if (L.mode) { // factor-set rows carry a second combobox (CELLS | BOUNDARIES | RAW_PIXEL | RASTER | CELL&BOUND)
      await row.getByRole('combobox').nth(1).click(); await wait(500);
      await page.locator('[role="option"]', { hasText: new RegExp('^' + L.mode + '$') }).click(); await wait(1500);
      tweaks.mode = await row.getByRole('combobox').nth(1).innerText();
    }
    if (L.opacity != null) tweaks.opacity = await setRange(row, 0, L.opacity);
    if (L.radius != null) tweaks.radius = await setRange(row, 1, L.radius);
    if (L.color) { // Edit Layer -> colour swatch -> HEX field (a react-controlled input: fill() sets it whole; typing char by char lands on #000000)
      await row.locator('[aria-label="Edit Layer"] button').first().dispatchEvent('click'); await wait(700);
      await page.locator('[aria-label="Click to change the color manually"]').last().click({ force: true }); await wait(700);
      const hexIdx = await page.locator('input').evaluateAll(els => els.findIndex(e => /^#[0-9A-Fa-f]{6}$/.test(String(e.value))));
      if (hexIdx < 0) throw new Error('colour picker HEX field not found for ' + label);
      const hex = page.locator('input').nth(hexIdx); await hex.fill(L.color); await wait(400); await hex.press('Enter'); await wait(300);
      await closeAll(); await closeAll();
      const got = await page.evaluate((genes) => { const ls = window._cartoFiber.findMapDraw().map.getStyle().layers; return genes.map(g => { const l = ls.find(l => l.id.startsWith('l-gene-' + g + '-')); return l ? String(l.paint['circle-color']) : 'missing'; }); }, L.genes);
      if (!got.every(c => c.toUpperCase() === L.color.toUpperCase())) throw new Error('colour not applied for ' + label + ': ' + got.join(','));
      tweaks.color = got[0];
    }
    if (L.factorSubset) { // Factor drawer bound to THIS row (its own button; the drawer's asset combobox re-targets a layer instead) -> double-click = solo toggle, accumulating
      await row.locator('[aria-label="Click to display this factor asset in the factor drawer"] button').first().dispatchEvent('click'); await wait(3000);
      const paper = page.locator('.MuiDrawer-paper').filter({ hasText: 'Number of Factor Layers' }).first();
      const asset = await paper.getByRole('combobox').first().innerText();
      if (!asset.includes(L.name.split(':')[0])) throw new Error('Factor drawer bound to ' + asset + ', not ' + L.name);
      const smi = await paper.evaluate(p => { const t = p.innerText; const i = t.indexOf('Spatial Map Interaction'); return t.slice(i, i + 60).replace(/\n+/g, ' '); });
      if (!/Double-Click/.test(smi)) throw new Error('spatial map interaction unavailable (' + smi + ') — mode ' + (tweaks.mode || 'unset'));
      // the solo set as painted: a number = none; ONE factor = a `case`/`in` expression with `["literal",[f,"f"]]`; two or more = a `match` of (label, opacity) pairs (measured 2026-09-05)
      const soloParse = (o) => { if (typeof o !== 'object' || !o) return []; if (o[0] === 'case') { const m = JSON.stringify(o).match(/\["literal",\[([^\]]*)\]\]/); return m ? [...new Set(m[1].split(',').map(x => +x.replace(/"/g, '')).filter(x => !isNaN(x)))].sort((a, b) => a - b) : []; } if (o[0] === 'match') { const on = []; for (let i = 2; i + 1 < o.length; i += 2) if (o[i + 1] > 0.5) on.push(+o[i]); return on.sort((a, b) => a - b); } return []; };
      const soloSet = () => page.evaluate(({ mode, parse }) => { const l = window._cartoFiber.findMapDraw().map.getStyle().layers.filter(l => l.id.startsWith('l-factor-' + mode)).pop(); /* newest layer of this mode: a second factor layer in the same mode must not read the first one's paint */ if (!l) return null; return (new Function('return ' + parse)())(l.paint['circle-opacity']); }, { mode: L.mode, parse: soloParse.toString() });
      // one double-click per TILE (the tile grid's p.MuiTypography-t14_B, not the header count "Number of Factor Layers: 4" nor the factor table's cells — on a dataset with 4 factor layers the bare text match hit the header), each verified on the map paint and retried up to 3×
      for (const f of L.factorSubset) { let ok = false; for (let k = 0; k < 3 && !ok; k++) { await paper.locator(`xpath=.//div[contains(@class,'MuiCollapse-wrapperInner')]//p[contains(@class,'MuiTypography-t14_B') and normalize-space(text())='${f}' and not(ancestor::*[@role='gridcell'])]`).first().dblclick(); await wait(1200); ok = ((await soloSet()) || []).includes(f); } if (!ok) throw new Error('factor ' + f + ' did not join the solo set of ' + L.name); }
      await wait(1500);
      const on = await soloSet(); const want = [...L.factorSubset].sort((a, b) => a - b);
      if (JSON.stringify(on) !== JSON.stringify(want)) throw new Error('solo set mismatch: got ' + JSON.stringify(on) + ' want ' + JSON.stringify(want));
      tweaks.factorSubset = on;
      // the drawer is a modal: while open it aria-hides the layer list (role queries return nothing) -> close it and wait for the rows to come back
      const drawerShown = async () => { const b = await paper.boundingBox().catch(() => null); return !!b && b.width > 50 && b.x < 5000; };
      await page.keyboard.press('Escape'); await wait(1000);
      if (await drawerShown()) { const bd = page.locator('.MuiBackdrop-root').last(); if (await bd.count()) await bd.click({ position: { x: 700, y: 150 }, force: true }).catch(() => null); await wait(1000); }
      if (await drawerShown()) { const x = paper.locator('svg[data-testid="CloseIcon"], svg[data-testid="ClearIcon"]').first(); if (await x.count()) await x.click({ force: true }).catch(() => null); await wait(1000); }
      if (!(await page.locator('input[placeholder="Search layers…"]').count())) { await page.locator('[aria-label="Toggle Layer drawer."] button, button[aria-label="Toggle Layer drawer."]').first().click({ force: true }); await wait(1500); }
      for (let i = 0; i < 40 && !(await layerRows().count()); i++) await wait(500);
      if (!(await layerRows().count())) throw new Error('layer list not back after closing the Factor drawer: drawerShown=' + (await drawerShown()) + ' search=' + (await page.locator('input[placeholder="Search layers…"]').count()) + ' backdrops=' + (await page.locator('.MuiBackdrop-root').count()) + ' ariaHidden=' + (await page.evaluate(() => [...document.body.children].map(c => c.getAttribute('aria-hidden')).join(','))));
    }
    if (L.hide) { await row.locator('[aria-label="Hide Layer"] button').first().dispatchEvent('click'); await wait(500); tweaks.hidden = /^Show Layer/.test(await row.evaluate(e => e.querySelector('[aria-label="Show Layer"]') ? 'Show Layer' : 'Hide Layer')); }
    added.push({ label, tweaks });
  } };
  await addLayers(CFG.layersUnderRois);
  mark('layersUnderAdded');

  // 3. ROIs (above the backgrounds, below the gene dots)
  await closeAll();
  await roiBtn.click(); await wait(2000);
  await page.evaluate(() => { const b = [...document.querySelectorAll('button')].find(b => (b.textContent || '').trim() === 'Upload' && [...b.parentElement.querySelectorAll('button')].some(x => (x.textContent || '').trim() === 'Manage')); if (!b) throw new Error('ROI toolbar Upload button not found'); b.click(); });
  const input = page.locator('input[type="file"][accept*=".geojson"]');
  await input.waitFor({ state: 'attached', timeout: 15000 });
  const tUp = Date.now();
  await input.setInputFiles(CFG.roiFiles.map(f => CFG.roiDir + '/' + f));
  let n = 0, last = -1, stableSince = Date.now(), allAt = null;
  while (Date.now() - tUp < 240000) {
    n = await shapeCount();
    if (n >= CFG.roiFiles.length && allAt === null) allAt = Date.now() - tUp;
    if (n !== last) { last = n; stableSince = Date.now(); } else if (n > 0 && Date.now() - stableSince > 5000) break;
    await wait(250);
  }
  T.uploadAllMs = allAt; T.uploadN = n;
  const census = await page.evaluate(() => { const a = window._cartoFiber.findShapeArray(); const c = {}; a.forEach(r => { c[r.title] = (c[r.title] || 0) + 1; }); return { n: a.length, dups: Object.entries(c).filter(([k, v]) => v > 1), st: a.reduce((m, r) => { m[r.status] = (m[r.status] || 0) + 1; return m; }, {}) }; });
  if (census.n !== CFG.roiFiles.length || census.dups.length) throw new Error('upload census off: ' + JSON.stringify(census));
  mark('roisUploaded');
  // ROI fill opacity in bulk: Type chip "ROI" (filters the list) → "Select all" → "Change opacity and radius for
  // selected" (a popover with two live ranges: opacity, radius) → close → unselect → unfilter
  if (CFG.roiOpacity != null) {
    await closeAll();
    const typeRow = page.locator(':text-is("Type:")').locator('xpath=..');
    await typeRow.getByText('ROI', { exact: true }).click(); await wait(600);
    // the header checkbox is labelled "Select all" until every listed row is selected, then "Deselect all";
    // the bulk buttons' disabled state is NOT reliable (measured enabled with nothing selected)
    const selBox = page.locator('[aria-label$="all"] input[type="checkbox"]').first();
    const selLabel = () => page.evaluate(() => [...document.querySelectorAll('[aria-label]')].map(e => e.getAttribute('aria-label')).find(a => /all$/i.test(a)) || null);
    if ((await selLabel()) !== 'Deselect all') { await selBox.click(); await wait(400); }
    if ((await selLabel()) !== 'Deselect all') throw new Error('could not select all ROI rows (label: ' + (await selLabel()) + ')');
    await page.locator('[aria-label="Change opacity and radius for selected"] button').first().click(); await wait(800);
    const bulkRange = page.locator('input[type="range"]').nth(0);   // the only range inputs on the page live in the open popover
    await bulkRange.waitFor({ state: 'attached', timeout: 10000 });
    const setBulk = (v) => bulkRange.evaluate((el, v) => { Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(el, v); el.dispatchEvent(new Event('input', { bubbles: true })); el.dispatchEvent(new Event('change', { bubbles: true })); }, String(v));
    await setBulk(Math.min(1, CFG.roiOpacity + 0.1)); await wait(300); await setBulk(CFG.roiOpacity);   // two steps: React ignores a set to the value it already shows
    await wait(600); await closeAll();
    if ((await selLabel()) === 'Deselect all') await selBox.click();
    await wait(300); await typeRow.getByText('ROI', { exact: true }).click(); await wait(600);
    const op = await page.evaluate(() => [...new Set(window._cartoFiber.findMapDraw().map.getStyle().layers.filter(l => /^l-roi/.test(l.id)).map(l => l.paint['fill-opacity']))]);
    if (op.length !== 1 || Math.abs(op[0] - CFG.roiOpacity) > 1e-6) throw new Error('ROI opacity not applied: ' + JSON.stringify(op));
    T.roiOpacity = op[0];
  }
  await addLayers(CFG.layersOverRois);
  mark('layersOverAdded');

  // 4. frame the first ROI (1 unit = 1 m of EPSG:3857 → degrees)
  await page.evaluate(({ title, zoom }) => {
    const { map } = window._cartoFiber.findMapDraw();
    const r = window._cartoFiber.findShapeArray().find(r => r.title === title); if (!r) throw new Error('first ROI not found: ' + title);
    const cs = r.geometry.geometry.coordinates[0][0]; const xs = cs.map(p => p[0]), ys = cs.map(p => p[1]);
    const cx = (Math.min(...xs) + Math.max(...xs)) / 2, cy = (Math.min(...ys) + Math.max(...ys)) / 2, R = 6378137;
    map.jumpTo({ center: [cx / R * 180 / Math.PI, Math.atan(Math.sinh(cy / R)) * 180 / Math.PI], zoom, bearing: 0, pitch: 0 });
  }, { title: CFG.firstRoi, zoom: CFG.zoom });
  await wait(2500);
  const view = await page.evaluate(() => { const { map } = window._cartoFiber.findMapDraw(); const c = map.getCenter(); return { zoom: map.getZoom(), lng: c.lng, lat: c.lat, bearing: map.getBearing(), pitch: map.getPitch() }; });
  const stack = await page.evaluate(() => window._cartoFiber.findMapDraw().map.getStyle().layers.filter(l => !/^gl-draw|^background$/.test(l.id)).map(l => l.id.replace(/-[0-9a-f-]{20,}.*$/, '') + (l.layout && l.layout.visibility === 'none' ? '(hidden)' : '')).reduce((acc, id) => { if (acc[acc.length - 1] && acc[acc.length - 1].id === id) acc[acc.length - 1].n++; else acc.push({ id, n: 1 }); return acc; }, []).map(x => x.n > 1 ? x.id + '×' + x.n : x.id));
  mark('framed');

  // 5. bookmark (unlisted) and its URL from the clipboard
  await page.context().grantPermissions(['clipboard-read', 'clipboard-write']);
  await page.evaluate(() => navigator.clipboard.writeText('SENTINEL'));
  await page.locator('[aria-label^="Save and share current work"] button').first().click();
  await dlg.waitFor({ state: 'visible', timeout: 15000 }); await wait(600);
  const dlgText = await dlg.evaluate(d => d.innerText.replace(/\n+/g, ' | ').slice(0, 400));
  const boxes = dlg.getByRole('textbox');
  await boxes.nth(0).click(); await page.keyboard.type(CFG.bookmark.title);
  await boxes.nth(1).click(); await page.keyboard.type(CFG.bookmark.description);
  const unlisted = dlg.getByText(/^Unlisted$/).first(); if (await unlisted.count()) await unlisted.click().catch(() => null);
  const dlgState = await dlg.evaluate(d => ({ inputs: [...d.querySelectorAll('input, textarea')].map(i => ({ type: i.type, v: (i.value || '').slice(0, 40), checked: i.checked })), buttons: [...d.querySelectorAll('button')].map(b => (b.textContent || '').trim()).filter(Boolean) }));
  await page.mouse.move(5, 5); await wait(600);   // the Unlisted radio's tooltip ("Private bookmark accessible only via link.") covers Create
  const create = dlg.locator('button', { hasText: /^Create$/ });
  try { await create.click({ timeout: 5000 }); } catch (e) { await create.dispatchEvent('click'); }
  let url = null; const tB = Date.now();
  while (Date.now() - tB < 30000) { await wait(1000); url = await page.evaluate(() => navigator.clipboard.readText()); if (/bookmark=/.test(url)) break; }
  mark('bookmarked');
  // 6. fresh-load verification of the bookmark in a second page (gene colours, factor mode/visibility, ROI count; the solo set is NOT applied by the restore — expected [])
  let restore = null;
  if (url && /bookmark=/.test(url)) {
    const p2 = await page.context().newPage(); const tR = Date.now();
    try {
      await p2.goto(url);
      await p2.getByRole('button', { name: 'Toggle ROI drawer to create and compare regions.' }).waitFor({ state: 'visible', timeout: 180000 });
      await p2.addScriptTag({ path: CFG.fiberJs });
      await p2.waitForFunction(() => { try { window._cartoFiber.findMapDraw(); return true; } catch (e) { return false; } }, null, { timeout: 120000 });
      const nGenes = CFG.layersOverRois.reduce((a, L) => a + (L.genes ? L.genes.length : 0), 0);
      let gp = []; while (Date.now() - tR < 120000) { gp = await p2.evaluate(() => window._cartoFiber.findMapDraw().map.getStyle().layers.filter(l => /^l-gene/.test(l.id)).map(l => l.id.replace(/^l-gene-/, '').replace(/-[0-9a-f-]{20,}.*$/, '') + ':' + l.paint['circle-color'])); if (gp.length >= nGenes) break; await p2.waitForTimeout(2000); }
      await p2.waitForTimeout(3000);
      restore = { ms: Date.now() - tR, genePaint: gp, roiN: await p2.evaluate(() => window._cartoFiber.findShapeArray().length),
        factorLayers: await p2.evaluate(() => window._cartoFiber.findMapDraw().map.getStyle().layers.filter(l => /^l-factor/.test(l.id)).map(l => ({ id: l.id.replace(/-[0-9a-f-]{20,}.*$/, ''), vis: l.layout && l.layout.visibility, solo: (() => { const o = l.paint['circle-opacity']; if (typeof o !== 'object' || !o) return 'all'; if (o[0] === 'case') { const m = JSON.stringify(o).match(/\["literal",\[([^\]]*)\]\]/); return m ? [...new Set(m[1].split(',').map(x => +x.replace(/"/g, '')).filter(x => !isNaN(x)))] : []; } const on = []; for (let i = 2; i + 1 < o.length; i += 2) if (o[i + 1] > 0.5) on.push(+o[i]); return on; })() }))),
        rows: await p2.getByRole('button', { name: /^(Hide|Show) Layer / }).evaluateAll(els => els.map(e => e.innerText.replace(/\n+/g, ' | ').slice(0, 90)).filter(n => !/\| pv0904\//.test(n))) };
    } catch (e) { restore = { error: String(e).slice(0, 300), ms: Date.now() - tR }; }
    await p2.close();
  }
  mark('restoreVerified');
  return JSON.stringify({ url, T, added, census, view, stack, dlgText, dlgState, layerList: (await layerNames()).filter(x => !/\| pv0904\//.test(x)), restore }, null, 1);
}
