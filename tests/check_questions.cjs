// PORT=3846 node tests/check_questions.cjs against the November QA preview.
const assert = require('node:assert/strict');
const { chromium } = require('playwright');
const fs = require('node:fs/promises');

async function check(browser, width) {
  const page = await browser.newPage({ viewport: { width, height: 844 } });
  page.setDefaultTimeout(60000);
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  const visible = selector => page.locator(selector).first().waitFor({ state: 'visible' });
  const click = selector => page.locator(selector).first().click();
  async function capture(name) {
    await page.waitForTimeout(450);
    const overflow = await page.evaluate(() => document.documentElement.scrollWidth - innerWidth);
    console.log(width, name, 'overflow', overflow);
    assert.equal(overflow, 0);
    if (process.env.SHOTS) {
      await fs.mkdir(process.env.SHOTS, {recursive:true});
      await page.screenshot({path: process.env.SHOTS + '/' + name + '-' + width + '.png'});
    }
    assert.equal(await page.locator('.shiny-output-error:visible:not(.shiny-output-error-validation)').count(), 0);
  }
  async function guide() {
    const summary = page.locator('#atlas-questions summary');
    await summary.press('Enter');
    await visible('#question_fit');
  }
  async function back() {
    if (!await page.locator('#main_nav').isVisible()) await click('.navbar-toggle');
    await click('#main_nav a[data-value=find]');
    if (width < 768) await page.locator('#main_nav').waitFor({state:'hidden'});
    await guide();
  }
  await page.goto('http://127.0.0.1:' + (process.env.PORT || 3846));
  const row = '#primer_map [data-pair-id=BF2_BR2]';
  await visible(row);
  await click(row);
  await visible('.guided-compare-count:not(:empty)');
  const count = await page.locator('.guided-compare-count').innerText();
  await guide();
  await capture('questions');
  await page.keyboard.press('Tab');
  assert.equal(await page.evaluate(() => document.activeElement.id), 'question_fit');
  await page.keyboard.press('Enter');
  await visible('.heatmap');
  await capture('heatmap');
  await back();
  assert.equal(await page.locator('.guided-compare-count').innerText(), count);
  await click('#question_pilot');
  await visible('#regional_pilot table');
  assert.equal(await page.locator('#regional_pilot table').count(), 2);
  await capture('pilot');
  await back();
  await click('#question_regions');
  await visible('#region_interpretation:has-text("Filters")');
  assert.equal(await page.locator('#region_lineage_comparison table:visible').count(), 0);
  const toggle = '.tab-pane[data-value=regions] .collapse-toggle';
  if (width < 768) await click(toggle);
  for (const [side, country] of [['a','Canada'], ['b','Germany']]) {
    const control = '#region_' + side + ' + .selectize-control';
    await click(control + ' .selectize-input');
    await page.keyboard.type(country);
    await click('.selectize-dropdown:visible [data-value="' + country + '"]');
    await page.keyboard.press('Escape');
  }
  if (width < 768) await click(toggle);
  await visible('#region_interpretation strong');
  await visible('#region_lineage_comparison tbody tr');
  await capture('regions');
  await click('#region_tabs a[data-value=Overview]');
  await visible('#region_origin_map svg');
  await capture('origins');
  await back();
  await click('#question_search');
  const query = page.locator('#thermal_primer_query');
  await query.fill('zzzznonexistent');
  await visible('#thermal_scope_status p');
  await capture('empty');
  await query.fill('BF2');
  await visible('#thermal_result:has-text("BF2")');
  await capture('search');
  await back();
  await click('#question_pr2');
  await visible('#primer-workspaces[data-workflow=pr2] #primer_map svg');
  await visible('#primer_overview_controls:has-text("FU970071")');
  await capture('pr2');
  await guide();
  await click('#question_fungi');
  await visible('#primer-workspaces[data-workflow=fungal]');
  await visible('#fungal_primer_atlas svg');
  await click('[data-investigation-stage=evidence]');
  await visible('#fungal-publication-export summary');
  await capture('exports');
  assert.deepEqual(errors, []);
  await page.close();
}

(async () => {
  const browser = await chromium.launch({executablePath:process.env.CHROMIUM_PATH || undefined});
  try {
    for (const width of [390, 1376]) await check(browser, width);
  } catch (error) {
    const page = browser.contexts()[0].pages()[0];
    console.error(await page.locator('body').innerText().then(s => s.slice(0,600)));
    throw error;
  } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
