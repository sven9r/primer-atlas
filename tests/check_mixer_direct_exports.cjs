// Run against a local Shiny preview. Verify actual browser downloads, including
// the distinction between plotted products and unplotted rows in Compare.
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const { chromium } = require('playwright');

async function check(browser, width, group) {
  const page = await browser.newPage({viewport: {width, height: 900}});
  page.setDefaultTimeout(45000);
  const errors = [];
  page.on('pageerror', err => errors.push(err.message));
  const select = (name, value) => page.locator('#' + name).evaluate((x,v) => x.selectize.setValue(v), value);
  async function download(stage, ext) {
    const link = page.locator('#explore-' + stage + '_' + ext + '.shiny-bound-output[href*="download"]');
    const [item] = await Promise.all([page.waitForEvent('download'), link.click()]);
    assert(item.suggestedFilename().endsWith('.' + ext));
    return fs.readFile(await item.path(), 'utf8');
  }
  async function verify(stage, chart, field, csvIds) {
    const selector = 'g[' + field + ']';
    const ids = await page.locator(chart + ' ' + selector).evaluateAll(
      (elements, key) => elements.map(x => x.getAttribute(key)).sort(), field);
    assert(ids.length);
    const svg = await download(stage, 'svg');
    const exported = await page.evaluate(({svg, field, selector}) => {
      const doc = new DOMParser().parseFromString(svg, 'image/svg+xml');
      if (doc.querySelector('parsererror,script,foreignObject,[onclick],[href]')) throw Error('Invalid standalone SVG');
      return [...doc.querySelectorAll(selector)].map(x => x.getAttribute(field)).sort();
    }, {svg, field, selector});
    assert.deepEqual(exported, ids);
    const csv = await download(stage, 'csv');
    const expected = csvIds || ids;
    assert.equal(csv.trim().split(/\r?\n/).length, expected.length + 1);
    for (const id of expected) assert(csv.includes('"' + id + '"'));
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
    console.log(group, width, stage, ids.length, 'SVG rows and', expected.length, 'CSV rows matched');
  }
  try {
    await page.goto('http://127.0.0.1:' + (process.env.PORT || 3861));
    await page.locator('#primer_map [data-pair-id=BF2_BR2]').first().waitFor();
    await select('map_organism', group);
    await page.waitForFunction(() => document.getElementById('map_marker').selectize.options['12S_MT']);
    await select('map_marker', '12S_MT');
    await page.locator('#primer-workspaces[data-marker="12S_MT"][data-group="' + group + '"]').waitFor();
    if (group === 'BIRDS') await page.locator('#primer-workflow-toggle').click();
    await page.locator('#explore-overview svg g[data-primer-id]').first().waitFor();
    await page.waitForTimeout(600);
    await verify('overview', '#explore-overview svg', 'data-primer-id');
    await page.locator('#explore-example').click();
    await page.locator('#explore-mix_card [data-investigation-stage=compare]').click();
    await page.locator('#explore-map svg g[data-pair-id]').first().waitFor();
    const show = page.locator('#explore-amplicon_map .primer-measurements-toggle');
    if (await show.getAttribute('aria-expanded') === 'false') await show.click();
    await page.waitForFunction(() => document.querySelectorAll('#explore-comparison [data-explore-pair]').length);
    const compared = await page.locator('#explore-comparison [data-explore-pair]').evaluateAll(
      items => items.map(e => e.dataset.explorePair));
    await show.click();
    await verify('comparison', '#explore-map svg', 'data-pair-id', compared);
    assert.deepEqual(errors, []);
  } finally { await page.close(); }
}

(async () => {
  const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH || undefined});
  try { await check(browser, 1376, 'FISH'); await check(browser, 390, 'BIRDS'); }
  finally { await browser.close(); }
})().catch(err => {console.error(err); process.exitCode = 1;});
