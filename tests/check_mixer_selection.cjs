// Test the existing catalog with real dropdown and button clicks on both screen sizes.
const assert = require('node:assert/strict');
const { chromium } = require('playwright');

async function check(browser, width) {
  const page = await browser.newPage({viewport: {width, height: 860}});
  const errors = [];
  page.on('pageerror', err => errors.push(err.message));
  page.setDefaultTimeout(process.env.ATLAS_URL ? 105000 : 75000);
  const el = selector => page.locator(selector);
  const click = selector => el(selector).click();
  const control = role => '#explore-' + role + ' + .selectize-control';
  const choices = role => el(control(role) + ' .selectize-input .item').evaluateAll(
    items => items.map(e => e.dataset.value));
  async function pick(role) {
    await click(control(role) + ' .selectize-input');
    await el(control(role) + ' .selectize-dropdown .option:visible').first().click();
    await page.keyboard.press('Escape');
  }
  async function compared(n) {
    await el('#explore-result_status .atlas-status-chip').filter({hasText: n + ' of ' + n}).waitFor();
    // Every visible comparison entry has either a bar or an explicit off-map button.
    const selector = '#explore-map svg g[data-pair-id], #explore-map .explore-unplotted [data-explore-pair]';
    await page.waitForFunction(({selector,n}) => document.querySelectorAll(selector).length === n, {selector,n});
    const ids = await el(selector).evaluateAll(items => items.map(e => e.dataset.pairId || e.dataset.explorePair));
    assert.equal(new Set(ids).size, n);
    return ids;
  }
  try {
    await page.goto(process.env.ATLAS_URL || 'http://127.0.0.1:' + (process.env.PORT || 3878));
    await el('#primer_map [data-pair-id]').first().waitFor();
    await click('#primer-workflow-toggle');
    await pick('forward');
    await pick('reverse');
    const before = await choices('forward');
    await click('#explore-mix_card [data-investigation-stage=compare]');
    const first = await compared(1);
    assert.ok(await el('#explore-mix_card').isVisible());
    await pick('forward');
    const next = await compared(2);
    assert.ok(next.includes(first[0]));
    assert.equal((await choices('forward'))[0], before[0]);
    await pick('reverse');
    const all = await compared(4);
    assert.ok(next.every(id => all.includes(id)));
    const missing = el('#explore-map .explore-unplotted [data-explore-pair]');
    if (await missing.count()) {
      const button = missing.last();
      const id = await button.getAttribute('data-explore-pair');
      await button.click();
      await el('#explore-map [data-explore-pair="' + id + '"][aria-pressed=true]').waitFor();
    }
    const show = el('#explore-amplicon_map .primer-measurements-toggle');
    if (await show.getAttribute('aria-expanded') === 'false') await show.click();
    const rows = el('#explore-comparison [data-explore-pair]');
    await rows.nth(3).waitFor();
    const table = await rows.evaluateAll(items => items.map(e => e.dataset.explorePair));
    assert.deepEqual(table.sort(), all.sort());
    await show.click();
    if (process.env.SHOTS) await page.screenshot({path: process.env.SHOTS + '/mixer-compare-' + width + '.png'});
    await el(control('reverse') + ' .item .remove').last().click();
    assert.deepEqual((await compared(2)).sort(), next.sort());
    await click('#primer-investigation-nav [data-investigation-stage=overview]');
    assert.equal((await choices('forward')).length, 2);
    assert.equal((await choices('reverse')).length, 1);
    await click('#primer-investigation-nav [data-investigation-stage=compare]');
    assert.deepEqual((await compared(2)).sort(), next.sort());
    await click('#explore-mix_card .explore-custom > summary');
    await click('#explore-add_custom');
    await el('#explore-custom_status strong').filter({hasText:'Not added'}).waitFor();
    await el('#explore-custom_name').fill('Test name');
    await el('#explore-custom_status strong').waitFor({state:'detached'});
    assert.deepEqual((await compared(2)).sort(), next.sort());
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
    assert.deepEqual(errors, []);
    assert.equal(await el('.shiny-output-error:visible').count(), 0);
    console.log(width, 'Compare 1 → 2 → 4 → 2. Existing selections, table, stage changes and empty-form feedback passed.');
  } finally { await page.close(); }
}

(async () => {
  const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH});
  try { for (const width of [1340,390]) await check(browser, width); }
  finally { await browser.close(); }
})().catch(err => {console.error(err); process.exitCode = 1;});
