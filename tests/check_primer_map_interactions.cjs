// Run against the Shiny bundle with PORT, NODE_PATH and CHROMIUM_PATH set.
const assert = require('node:assert/strict');
const {chromium} = require('playwright');

async function mapInteractions(browser) {
  const page = await browser.newPage({viewport: {width: 1280, height: 900}});
  page.setDefaultTimeout(process.env.ATLAS_URL ? 105000 : 75000);
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  const map = page.locator('#primer_map');
  const row = map.locator('.primer-overview-row[data-pair-id=BF2_BR2]');
  const checkboxes = page.locator('#pair_select input[type=checkbox]');
  const settled = n => page.waitForFunction(count =>
    document.querySelectorAll('#primer_map .primer-overview-row').length === count &&
    document.querySelectorAll('#pair_select input:checked').length === count, n);
  const picked = value => page.waitForFunction(expected =>
    document.querySelector('#primer_map .primer-overview-row[data-pair-id=BF2_BR2]')
      ?.getAttribute('aria-pressed') === expected, String(value));

  await page.goto(process.env.ATLAS_URL || 'http://127.0.0.1:' + (process.env.PORT || 3877));
  await row.waitFor();
  await page.waitForFunction(() => document.querySelector('#pair_select label span')?.innerText.startsWith('1 ·'));
  const count = await checkboxes.count();
  assert(count > 10);
  await settled(count);
  const labels = () => page.locator('#pair_select label span').allTextContents();
  const original = await labels();
  await page.click('#select_all');
  const lower = checkboxes.nth(count - 3);
  await lower.click();
  await settled(count - 1);
  await page.waitForFunction(i => !/^\d+ ·/.test(document.querySelectorAll('#pair_select label span')[i].innerText), count - 3);
  assert(await lower.evaluate(el => el === document.activeElement && el.closest('.shiny-options-group').scrollTop > 0),
    'Renumbering must preserve keyboard focus and the filter scroll position');
  await lower.click();
  await settled(count);

  // The old server repeatedly echoed an obsolete selection after rapid bulk actions.
  await page.evaluate(() => {
    window.mapSelectionChanges = [];
    $(document).on('shiny:inputchanged.map-test', event => {
      if (event.name === 'pair_select') window.mapSelectionChanges.push(event.value?.length || 0);
    });
  });
  await page.click('#clear_all');
  await page.click('#select_all');
  await page.waitForFunction(n => window.mapSelectionChanges.includes(0) &&
    window.mapSelectionChanges.includes(n), count);
  await settled(count);
  // Observe a quiet interval too. A single correct frame can conceal a feedback loop.
  await page.waitForTimeout(1400);
  assert.deepEqual(await page.evaluate(() => window.mapSelectionChanges), [0, count]);
  assert.deepEqual(await labels(), original);
  console.log('Rapid Hide/Show settled, numbered labels and filter focus preserved.');

  const firstLabel = row.locator('text[fill="#2563eb"]').first();
  await firstLabel.hover();
  await page.locator('.primer-hover-tooltip.compact-preview.visible').waitFor();
  await firstLabel.click();
  await picked(true);
  // A horizontal SVG line has a zero-height bounding box even with a
  // visible stroke. Click the midpoint of the stroke in screen coordinates.
  const point = await row.locator('line.primer-tooltip-target').first().evaluate(el => {
    const rect = el.getBoundingClientRect();
    return {x: rect.left + rect.width / 2, y: rect.top};
  });
  await page.mouse.click(point.x, point.y);
  await picked(false);
  await row.press('Enter');
  await picked(true);
  await row.press('Space');
  await picked(false);
  await page.locator('button[aria-controls=primer_map]').click();
  await map.locator('[data-inline-measurements=true]').waitFor();
  await row.locator('text[fill="#34423a"]').first().click();
  await picked(true);
  await page.setViewportSize({width: 390, height: 835});
  await page.waitForFunction(() => {
    const svg = document.querySelector('#primer_map svg.primer-map');
    return svg && svg.viewBox.baseVal.width === 560;
  });
  await picked(true);
  const cue = await map.locator('.primer-direct-exports').evaluate(el => getComputedStyle(el, '::after').content);
  assert.match(cue, /Scroll sideways/);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
  await row.locator('text').first().click();
  await picked(false);
  await page.locator('#legacy-primer-workspace .collapse-toggle').click();
  await page.locator('#primer_map_filters').waitFor();
  await page.click('#clear_all');
  await settled(0);
  await map.getByText('All assays are hidden.', {exact: false}).waitFor();
  await page.click('#select_all');
  await settled(count);
  assert.deepEqual(errors, []);
  console.log('Row text, bars, keyboard, inline measurements, resize and mobile filters passed.');
  await page.close();
}

(async () => {
  const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH});
  try { await mapInteractions(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
