// Run against the Connect bundle. Exercises the public, scores-only release
// and its separate, fixed inventory through user-visible controls.
const assert = require('node:assert/strict');
const {chromium} = require('playwright');
const fs = require('node:fs/promises');

async function check(browser, width) {
  const page = await browser.newPage({viewport: {width, height: 900}});
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  page.setDefaultTimeout(process.env.ATLAS_URL ? 105000 : 40000);
  const el = s => page.locator(s).first();
  const tab = t => el('#region_tabs a[data-value="' + t + '"]');
  const label = (id, text) => el('#' + id).filter({hasText: text}).waitFor();
  const click = s => el(s).click();
  const choose = async (id, value, type = '') => {
    await click('#region_' + id + ' + .selectize-control .selectize-input');
    if (type) await page.keyboard.type(type);
    await click('.selectize-dropdown:visible [data-value="' + value + '"]');
    await page.keyboard.press('Escape');
  };
  const filter = async () => {
    if (width < 768) await click('.tab-pane[data-value=regions] .collapse-toggle');
  };
  const shot = async name => {
    if (process.env.SHOTS) await page.screenshot({path: process.env.SHOTS + '/' + width + '-' + name + '.png'});
  };
  try {
    await page.goto(process.env.ATLAS_URL || 'http://127.0.0.1:' + (process.env.PORT || 3876));
    await el('#primer_map [data-pair-id]').waitFor();
    await click('#atlas-questions summary');
    await click('#question_regions');
    await label('region_source_note', '12,860');
    await tab('COI alignment').waitFor({state: 'hidden'});
    assert.equal(await tab('Binding-site differences').isVisible(), false);
    await label('region_interpretation', 'Filters');
    assert.equal(await page.locator('#region_lineage_comparison table:visible').count(), 0);
    const gap = await page.evaluate(() => document.getElementById('region_rank').closest('.reference-origin-panel').getBoundingClientRect().top -
      document.getElementById('region_source_note').firstElementChild.getBoundingClientRect().bottom);
    assert(gap >= 0 && gap < 50, 'Keep controls near the source note (' + gap + 'px gap)');
    await shot('initial');
    await filter();
    await choose('a', 'Canada', 'Canad');
    await choose('b', 'Germany', 'Germ');
    await filter();
    await el('#region_interpretation strong').waitFor();
    await el('#region_lineage_comparison tbody tr td:nth-child(3)').waitFor();
    await shot('lineages');
    const [download] = await Promise.all([
      page.waitForEvent('download'), click('#download_region_lineages')
    ]);
    const csv = await fs.readFile(await download.path(), 'utf8');
    assert(csv.includes('20261119-coi-family-inventory-qa'));
    assert(!/penalty|scorable/.test(csv));
    await tab('Overview').click();
    await label('region_lineage_scope', 'Canada · 564');
    await label('region_lineage_scope', 'Germany · 17');
    await el('#region_origin_map svg').waitFor();
    await shot('origins');
    await tab('Sequences').click();
    await label('region_sequence_download', 'Specimen records CSV');
    await tab('Lineages').click();
    await filter();
    await choose('order', 'Araneae', 'Araneae');
    await label('region_denominator_note', 'eligible references');
    await choose('order', 'All');
    await choose('pair', 'BEEPRIME');
    await filter();
    await label('region_source_note', 'BeePrime study');
    await tab('Binding-site differences').waitFor();
    assert.equal(await tab('COI alignment').isVisible(), false);
    await label('region_source_note', 'records report a country');
    assert.equal(await el('#region_reference_mode').isVisible(), false);
    await shot('study');
    await filter();
    await choose('pair', 'INVENTORY');
    await filter();
    await label('region_source_note', '12,860');
    await tab('Binding-site differences').waitFor({state: 'hidden'});
    if (width > 768) await label('region_denominator_note', '12,860');
    assert.equal(await page.locator('.shiny-output-error:visible').count(), 0);
    assert.deepEqual(errors, []);
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
    console.log(width, 'inventory, location filters, export, map and source changes passed');
  } catch (e) {
    await shot('error');
    console.error((await page.locator('body').innerText()).slice(0, 1700));
    throw e;
  } finally { await page.close(); }
}

(async () => {
  const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH});
  try { for (const width of [1376, 390]) await check(browser, width); }
  finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
