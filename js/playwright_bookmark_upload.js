// cartoagent-lite — open a Bookmark FILE in CartoScope with no account (catalog page > "Bookmark" > Preview >
// Open bookmark), wait until the session is loaded, and report what came up against what the file asks for.
// Authored 2026-11-28 (Bookmark files). Written by `bookmark_file.py script upload`, which fills CFG (the one token
// below) and copies the Bookmark file and the two helper modules next to this script: the Playwright MCP runner reads
// files only under its .playwright-mcp/ folder. Run with browser_run_code_unsafe({ filename }).
// It works in the current tab when that tab is empty (about:blank) and otherwise in a NEW tab (the session another
// tab keeps is not touched); the result's `tab` says which, so that the next step (the download script) is run in
// the tab that holds the session. It never signs in, never opens the "Save Online" tab and never saves anything
// online. The only thing it sends to the site is the local file chosen in the page.
// CFG: { site, file, catalogId, expect: {layers, geneLayers, factorLayers, rois, roiTitles, view}, uiJs, fiberJs,
//        timeoutMs }
async (page) => {
  const CFG = __CFG__;
  const REFUSALS = ['is not a CartoScope bookmark file', 'created by a newer version', 'is damaged',
    'does not point to a valid dataset', 'too large to open'];
  const TOASTS = ['bookmarked layers could not be restored', 'Bookmarked map coordinates are unavailable',
    'Failed to load catalog', 'Invalid dataset'];
  const blank = page.url() === 'about:blank';
  const p = blank ? page : await page.context().newPage();
  await p.goto(CFG.site + '/datasets');
  await p.getByRole('button', { name: 'Upload an offline bookmark file' }).click();
  await p.locator('input[type=file][aria-label="Offline bookmark file"]').setInputFiles(CFG.file);
  await p.waitForTimeout(1000);
  const dialogText = async () => (await p.locator('[role=dialog]').allInnerTexts()).join('\n');
  const chosen = await dialogText();
  const refused = REFUSALS.find((r) => chosen.includes(r));
  if (refused) {
    throw new Error('CartoScope refused the file, nothing was opened: ' + chosen.split('\n').find((l) => l.includes(refused)));
  }
  await p.getByRole('button', { name: 'Preview', exact: true }).click();
  await p.waitForTimeout(1000);
  const preview = await dialogText();
  await p.getByRole('button', { name: 'Open bookmark' }).click();
  await p.waitForURL(/\/dataset(\?|$)/, { timeout: CFG.timeoutMs || 60000 });
  // toasts that say something was not restored, collected while the session loads
  const toasts = [];
  const seenToast = async () => {
    const t = (await p.locator('.MuiAlert-message, .MuiSnackbarContent-message, [role=alert]').allInnerTexts()).join('\n');
    for (const line of t.split('\n')) if (line.trim() && !toasts.includes(line.trim())) toasts.push(line.trim());
  };
  await p.addScriptTag({ path: CFG.fiberJs });
  await p.addScriptTag({ path: CFG.uiJs });
  const loaded = await p.evaluate((c) => window._cartoUi.waitFullyLoaded({ text: c.catalogId, contains: true,
    loadedTimeoutMs: c.timeoutMs || 60000 }), CFG);
  await seenToast();
  const roiCount = () => p.evaluate(() => { try { return window._cartoFiber.findShapeArray().length; } catch (e) { return 0; } });
  const readMap = () => p.evaluate(() => {
    try {
      const m = window._cartoFiber.findMapDraw().map;
      const ids = (m.getStyle().layers || []).map((l) => l.id);
      const c = m.getCenter();
      return { backgroundLayers: ids.filter((i) => i.startsWith('l-bg')).length,
        geneLayers: ids.filter((i) => i.startsWith('l-gene')).length,
        factorLayers: ids.filter((i) => i.startsWith('l-factor')).length,
        roiLayers: ids.filter((i) => i.startsWith('l-roi')).map((i) => i.replace(/^l-roi-(bookmark-\d+-)?/, '')),
        center: [c.lng, c.lat], zoom: m.getZoom() };
    } catch (e) { return { error: String(e) }; }
  });
  // The page is "loaded" before the layers and the view of the file are applied (seen: several seconds later), so
  // wait until the ROIs, the layers and the view are all there, or 30 s have passed.
  const v = CFG.expect.view;
  const settled = (roiN, map) => {
    if (roiN !== CFG.expect.rois || map.error) return false;
    if (map.geneLayers < CFG.expect.geneLayers || map.factorLayers < CFG.expect.factorLayers) return false;
    return !v || (Math.abs(map.zoom - v.zoom) <= 0.01 && Math.abs(map.center[0] - v.lng) <= 1e-5 &&
      Math.abs(map.center[1] - v.lat) <= 1e-5);
  };
  let roiN = await roiCount();
  let map = await readMap();
  for (let waited = 0; !settled(roiN, map) && waited < 30000; waited += 1000) {
    await p.waitForTimeout(1000);
    await seenToast();
    roiN = await roiCount();
    map = await readMap();
  }
  await seenToast();
  const found = { roiN, ...map };
  const bad = toasts.filter((t) => TOASTS.some((x) => t.includes(x)));
  const ok = loaded.loaded && bad.length === 0 && settled(roiN, map);
  const tab = blank ? 'the current tab' : 'a new tab (the last one): select it before the next step';
  return JSON.stringify({ ok, tab, url: p.url(), loaded, preview, toasts, found, expect: CFG.expect });
}
