// Browser-only regressions. Run against a local Shiny preview with Playwright.
const assert = require('node:assert/strict');
const { chromium } = require('playwright');

async function check(page) {
  const errors = [];
  page.on('pageerror', error => errors.push(error.message));
  page.setDefaultTimeout(90000);
  const visible = selector => page.locator(selector).first().waitFor({ state: 'visible' });
  const click = selector => page.locator(selector).first().click();
  const step = stage => click('[data-investigation-stage="' + stage + '"]');
  async function navigate(id) {
    const top = page.locator('#main_nav');
    const link = top.locator('a[data-value="' + id + '"]');
    if (!await top.isVisible()) await click('.navbar-toggle');
    await visible('#main_nav .dropdown-toggle');
    if (!await link.isVisible()) await click('#main_nav .dropdown-toggle');
    await link.click();
  }

  const port = Number(process.env.PORT || 3838);
  await page.goto('http://127.0.0.1:' + port + '/');
  await visible('#primer_map [data-pair-id=BF2_BR2]');
  await navigate('start');
  await click('#go_18s_start');
  const catalog = '#primer-workspaces[data-workflow=pr2][data-stage=overview]';
  await visible(catalog + ' #primer_map svg');
  await visible(catalog + ' #combination_browser_ui');
  await page.waitForFunction(() =>
    document.getElementById('combination_browser_ui').textContent.includes('Documented 18S combinations (123)') &&
    document.getElementById('pair_select_18s').selectedOptions.length === 4);
  await page.waitForFunction(() =>
    document.getElementById('primer_overview_controls').innerText.includes('FU970071'));
  await click('#primer-workflow-toggle');
  await step('compare');
  await navigate('start');
  await click('#go_18s_start');
  await visible(catalog + ' #primer_map svg');

  await navigate('regions');
  await click('#region_tabs a[data-value="Primer pilot"]');
  await visible('#regional_pilot table');
  assert.equal(await page.locator('#regional_pilot table').count(), 2);
  await page.locator('#region_pair + .selectize-control').waitFor({ state: 'hidden' });
  await click('#region_tabs a[data-value="Lineages"]');
  await visible('#region_pair + .selectize-control');

  await navigate('start');
  await click('#go_fungal_explore');
  await visible('#fungal_primer_atlas svg');
  const atlas = page.locator('#fungal_primer_atlas .fungal-primer-atlas').first();
  const openingReference = await atlas.getAttribute('data-accession');
  assert.ok(openingReference);
  assert.equal(await page.locator('#primer_overview_reference').inputValue(), openingReference);
  if (await atlas.getAttribute('data-version-id') === 'v3-c6fa87f256e1') {
    assert.equal(openingReference, 'PZ276773.1');
  }
  await step('evidence');
  await visible('#fungal-publication-export summary');
  await click('#primer-workflow-toggle');
  await step('evidence');
  const detail = page.locator('#explore-detail_panel');
  await detail.locator('summary').click();
  await visible('#explore-detail_panel[open] .primer-detail-toolbar');
  await step('compare');
  await step('evidence');
  await visible('#explore-detail_panel:not([open]) summary');
  await detail.locator('summary').click();
  await navigate('taxa');
  await navigate('find');
  await visible('#explore-detail_panel:not([open]) summary');

  await page.setViewportSize({ width: 390, height: 844 });
  await navigate('start');
  await visible('#go_18s_start');
  await page.locator('#main_nav').waitFor({ state: 'hidden' });
  await click('#go_18s_start');
  await visible(catalog + ' #primer_map svg');
  await page.waitForFunction(() =>
    document.getElementById('primer_overview_controls').innerText.includes('FU970071'));
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth), 390);
  assert.deepEqual(errors, []);
  console.log('PR2, regional filters, fungal exports, detailed map and phone navigation passed.');
}

(async () => {
  const browser = await chromium.launch({ executablePath: process.env.CHROMIUM_PATH || undefined });
  try {
    const page = await browser.newPage({ viewport: { width: 1376, height: 850 } });
    await check(page);
  } finally {
    await browser.close();
  }
})().catch(error => {
  console.error(error);
  process.exitCode = 1;
});
