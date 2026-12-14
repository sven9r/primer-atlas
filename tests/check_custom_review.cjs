// Run from the repository root with the QA preview listening on 127.0.0.1:3856.
const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const { chromium } = require('playwright');
const origin = 'http://127.0.0.1:' + (process.env.PORT || 3856);

const catalog = readFileSync('data/primers.csv', 'utf8').split(/\r?\n/);
async function check(browser, width) {
  const page = await browser.newPage({ viewport: { width, height: 844 } });
  page.setDefaultTimeout(45000);
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  await page.route('**/*', route => new URL(route.request().url()).origin === origin
    ? route.continue() : route.abort());
  const status = page.locator('#custom_location_status');
  const summary = status.locator('.custom-review');
  const expectStatus = text => status.getByText(text, {exact:false}).first().waitFor();
  const fit = async () => {
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
    assert.equal(await page.locator('.shiny-output-error:visible:not(.shiny-output-error-validation)').count(), 0);
  };
  async function submit(id) {
    // Only the two public animal catalog controls used below.
    const rows = catalog.filter(line => line.startsWith(id + ',')).map(line => line.split(','));
    assert.equal(rows.length, 2);
    await page.fill('#custom_pair_name', id);
    for (const direction of ['forward','reverse']) {
      await page.fill('#custom_' + direction, rows.find(row => row[3] === direction)[4]);
    }
    await page.click('#locate_custom');
    await summary.getByText('Selected saved check · ' + id, {exact:false}).waitFor({timeout:120000});
    await expectStatus('Added to the map queue');
    assert.match(await summary.innerText(), /Reference placement[\s\S]*Expanded reference data[\s\S]*Observed PCR outcomes[\s\S]*None recorded/);
    const coverage = await summary.locator('dd').nth(1).innerText();
    const counts = coverage.replaceAll(',', '').match(/(\d+) of (\d+) template rows evaluable at both sites[.] (\d+) missing/);
    assert.ok(counts, coverage);
    assert.equal(+counts[1] + +counts[3], +counts[2]);
    assert.match(await summary.locator('dd').nth(2).innerText(), /COI centroids evaluable|Evaluable and missing counts unavailable/);
    console.log(width, id, coverage);
    await fit();
  }
  try {
    await page.goto(origin);
    await page.waitForSelector('#primer_map [data-pair-id=BF2_BR2]');
    await page.click('#atlas-questions summary');
    await fit();
    if (width < 768) await page.click('#question_custom');
    else await page.press('#question_custom', 'Enter');
    await page.waitForSelector('#custom-entry[open] #custom_forward');
    assert.ok(await page.locator('#custom-entry > summary:focus').count());
    assert.equal(await page.locator('#atlas-questions[open]').count(), 0);
    await expectStatus('No result yet');
    await fit();
    await submit('BF2_BR2');
    await page.fill('#custom_reverse', '');
    await expectStatus('Inputs changed');
    await page.click('#locate_custom');
    await expectStatus('No result added');
    assert.match(await summary.innerText(), /BF2_BR2/);
    assert.doesNotMatch(await status.innerText(), /Added to the map queue/);
    assert.equal(await page.locator('#custom_pair_queue .pill').count(), 1);
    if (width > 768) {
      await submit('BF1_BR1');
      await page.click('[data-investigation-stage=evidence]');
      await page.click('#primer-evidence-inspector > summary');
      await page.click('#custom_diagnostic_select + .selectize-control .selectize-input');
      await page.click('.selectize-dropdown:visible [data-value=CUSTOM_1]');
      await expectStatus('An earlier check is selected');
      assert.match(await summary.innerText(), /BF2_BR2/);
      await page.waitForSelector('#custom_location_detail .custom-review:has-text("BF2_BR2")');
    }
    await page.click('#clear_custom');
    await expectStatus('No result yet');
    assert.equal(await summary.count(), 0);
    assert.equal(await page.locator('#custom_pair_queue .pill').count(), 0);
    await fit();
    assert.deepEqual(errors, []);
    console.log(width, 'passed');
  } catch (e) {
    console.error(await status.innerText({timeout:1000}).catch(() => 'No status'), errors);
    throw e;
  } finally { await page.close(); }
}

(async () => {
  const browser = await chromium.launch({ headless:true, executablePath:process.env.CHROMIUM_PATH });
  try { for (const width of [390,1376]) await check(browser, width); }
  finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
