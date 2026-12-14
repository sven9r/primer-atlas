// Run against scripts/preview_aquatic.R only.
const assert = require('node:assert/strict');
const { chromium } = require('playwright');

(async () => {
  const browser = await chromium.launch({ executablePath: process.env.CHROMIUM_PATH });
  try {
    const page = await browser.newPage();
    const errors = [];
    page.on('pageerror', err => errors.push(err.message));
    page.setDefaultTimeout(12000);
    await page.goto('http://127.0.0.1:3845/');
    const summary = page.locator('#water-summary');
    const select = (id, value) => page.locator('#water-' + id).evaluate(
      (el, v) => el.selectize.setValue(v), value);
    await summary.filter({ hasText: '0 of 65' }).waitFor();
    await page.locator('#water-records tbody').getByText('Metanephrops mozambicus').waitFor();
    await select('A', 'China');
    await select('B', 'Mongolia');
    await select('scope', 'Freshwater');
    await summary.filter({ hasText: '89 of 818' }).waitFor();
    await page.locator('#water-families tbody').getByText('Gammaridae').waitFor();
    await select('B', 'China');
    await summary.filter({ hasText: 'Regions overlap' }).waitFor();
    await page.setViewportSize({ width: 390, height: 844 });
    await select('B', 'Mongolia');
    await summary.filter({ hasText: '25 of 27' }).waitFor();
    assert.deepEqual(errors, []);
    console.log('Aquatic preview passed');
  } finally {
    await browser.close();
  }
})().catch(err => { console.error(err); process.exitCode = 1; });
