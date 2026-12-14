// PORT=3862 node tests/check_fungal_atlas_downloads.cjs against the full QA preview.
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const {chromium} = require('playwright');

async function check(browser, width) {
  const page = await browser.newPage({viewport: {width, height: 860}});
  const errors = [];
  page.on('pageerror', err => errors.push(err.message));
  page.setDefaultTimeout(75000);
  const click = selector => page.locator(selector).first().click();
  const get = async (id, suffix, state = 'initial') => {
    const [download] = await Promise.all([page.waitForEvent('download'), click('#' + id)]);
    assert(download.suggestedFilename().endsWith(suffix));
    const body = await fs.readFile(await download.path(), 'utf8');
    assert(!body.includes('<!DOCTYPE html>'));
    if (process.env.SHOTS) {
      await fs.mkdir(process.env.SHOTS, {recursive:true});
      await download.saveAs(process.env.SHOTS + '/' + width + '-' + state + '-' + download.suggestedFilename());
    }
    return body;
  };
  await page.goto('http://127.0.0.1:' + (process.env.PORT || 3862));
  await page.locator('#primer_map [data-pair-id=BF2_BR2]').first().waitFor();
  await click('#atlas-questions summary');
  await click('#question_fungi');
  const glyph = '#fungal_primer_atlas .fungal-atlas-primer';
  await page.locator(glyph).first().waitFor();
  const visible = await page.locator(glyph).evaluateAll(all => [...new Set(all.map(x => x.dataset.catalogId))]);
  const table = await get('fungal_atlas_csv', '.csv');
  assert(visible.length > 0 && visible.every(id => table.includes('"' + id + '"')));
  const svg = await get('fungal_atlas_svg', '.svg');
  assert(!/<script|data-primer-input|tabindex|role="button"|aria-pressed|cursor:pointer/i.test(svg));
  const contents = await page.evaluate(xml => {
    const doc = new DOMParser().parseFromString(xml, 'image/svg+xml');
    return [doc.documentElement.namespaceURI,
      [...new Set([...doc.querySelectorAll('[data-catalog-id]')].map(x => x.dataset.catalogId))],
      doc.querySelectorAll('[data-selected="true"]').length];
  }, svg);
  assert.equal(contents[0], 'http://www.w3.org/2000/svg');
  assert.deepEqual(contents[1].sort(), visible.sort());
  assert.equal(contents[2], 0);
  const forward = glyph + '[data-direction="forward"]';
  await click(forward + ' text');
  await page.locator(forward + '[data-selected="true"]').first().waitFor();
  const chosen = await page.locator(forward + '[data-selected="true"]').first().getAttribute('data-assigned-catalog-id');
  const selectedTable = await get('fungal_atlas_csv', '.csv', 'selected');
  assert(selectedTable.includes(',TRUE,"' + chosen + '"'));
  assert((await get('fungal_atlas_svg', '.svg', 'selected')).includes('data-selected="true"'));
  await click(glyph + '[data-direction="reverse"] text');
  await page.locator(glyph + '[data-direction="reverse"][data-selected="true"]').first().waitFor();
  await click('[data-investigation-stage=compare]');
  await page.locator('.fungal-builder-matrix').evaluate(x => { x.open = true; });
  const row = page.locator('.fungal-builder-table [data-pair-id]').first();
  await row.waitFor();
  const pair = await row.getAttribute('data-pair-id');
  const combinations = await get('fungal_requested_csv', '.csv', 'comparison');
  assert(combinations.includes('"' + pair + '"'));
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
  assert.deepEqual(errors, []);
  console.log(width, visible.length, 'displayed primers, SVG and CSV, selection change and requested table passed');
  await page.close();
}

(async () => {
  const browser = await chromium.launch({executablePath:process.env.CHROMIUM_PATH || undefined});
  try { for (const width of [1376, 390]) await check(browser, width); }
  finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
