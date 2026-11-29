// cartoagent-lite — save the CartoScope session of this tab as a Bookmark FILE with no account
// ("Save and share current work" > Offline > Download). Authored 2026-11-28 (Bookmark files). Written by
// `bookmark_file.py script download`, which fills CFG (the one token below). Run with
// browser_run_code_unsafe({ filename }) in the tab that holds the session.
// It never signs in and never creates an online Bookmark: when the dialog offers a choice of type (a browser that is
// signed in; that form of the dialog was not seen when this was written) it picks "Offline" and goes on only if a
// "Download" button is there. The fields are filled by real typing: they ignore values set from a script.
// CartoScope asks for a title AND a description ("Title and description are mandatory to create a bookmark."), so
// CFG.description is never empty: `script download` uses the title when none is given.
// CFG: { site, title, description, saveAs }
async (page) => {
  const CFG = __CFG__;
  const dialog = page.locator('[role=dialog]').last();
  const open = (await dialog.count()) && (await dialog.innerText()).includes('Create Bookmark');
  if (!open) {
    const save = page.locator('[aria-label^="Save and share current work"] button').first();
    if (!(await save.count())) throw new Error('No "Save and share current work" button: open a CartoScope session first (after an upload in a new tab, select that tab).');
    await save.click();
  }
  await dialog.waitFor({ timeout: 10000 });
  const text = await dialog.innerText();
  if (text.includes('No layers available')) {
    throw new Error('This session has no layer, so CartoScope cannot save it; add a layer first.');
  }
  const offline = dialog.getByText('Offline', { exact: true });
  if (await offline.count()) await offline.first().click();
  const download = page.getByRole('button', { name: 'Download' });
  if (!(await download.count())) throw new Error('The dialog offers no Download button; nothing was saved.');
  await page.getByPlaceholder('Enter a bookmark title').click();
  await page.keyboard.press('ControlOrMeta+A');
  await page.keyboard.type(CFG.title);
  await page.getByPlaceholder('Enter a description for this bookmark').click();
  await page.keyboard.press('ControlOrMeta+A');
  await page.keyboard.type(CFG.description || CFG.title);
  const waiting = page.waitForEvent('download', { timeout: 20000 }).catch(() => null);
  await download.click();
  const d = await waiting;
  if (!d) {
    const said = (await page.locator('.MuiAlert-message, [role=alert]').allInnerTexts()).join(' ').trim();
    throw new Error('CartoScope did not download a file' + (said ? ': ' + said : '.'));
  }
  await d.saveAs(CFG.saveAs);
  return JSON.stringify({ saved: CFG.saveAs, suggested: d.suggestedFilename() });
}
