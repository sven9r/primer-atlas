// Compare the visible heatmap to both downloaded files on the named reference.
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const {execFileSync} = require('node:child_process');
const {chromium} = require('playwright');

async function check(browser, width) {
  const page = await browser.newPage({viewport:{width, height:915}});
  page.setDefaultTimeout(process.env.ATLAS_URL ? 105000 : 60000);
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  const origin = new URL(process.env.ATLAS_URL || 'http://127.0.0.1:' + (process.env.PORT || 3860)).origin;
  await page.route('**/*', route => new URL(route.request().url()).origin === origin
    ? route.continue() : route.abort());
  const chart = page.locator('#order_matrix .heatmap-scroll-shell');
  const cells = chart.locator('.heat-cell[data-pair]');
  const select = page.locator('#order_pair_select');
  async function file(format, n) {
    const link = chart.locator('#download_order_matrix_' + format + '[href*="download"]');
    const [download] = await Promise.all([page.waitForEvent('download'), link.click()]);
    assert(download.suggestedFilename().endsWith('.' + format));
    if (process.env.SHOTS && width > 768) {
      await fs.mkdir(process.env.SHOTS, {recursive:true});
      await download.saveAs(process.env.SHOTS + '/heatmap-' + n + '.' + format);
    }
    return fs.readFile(await download.path(), 'utf8');
  }
  async function verify(ids) {
    const ref = await chart.getAttribute('data-reference');
    const groups = await chart.locator('.order-label').allTextContents();
    assert(groups.length && new Set(groups).size === groups.length);
    if (ref === '20261119-coi-family-inventory-qa') assert.equal(groups.length, 22);
    if (ref === '36864394345-COI') assert.equal(groups.length, 23);
    await select.evaluate((el,v) => el.selectize.setValue(v), ids);
    await page.waitForFunction(count =>
      document.querySelectorAll('#order_matrix .heat-cell[data-pair]').length === count, groups.length * ids.length);
    const live = await cells.evaluateAll(nodes => nodes.map(n => [
      n.dataset.pair, n.dataset.order, n.firstElementChild.textContent,
      n.querySelector('small').textContent, n.style.backgroundColor
    ]));
    assert.deepEqual(live.slice(0,ids.length).map(x => x[0]), ids);
    const svg = await file('svg', ids.length);
    const drawn = await page.evaluate(xml => {
      const doc = new DOMParser().parseFromString(xml, 'image/svg+xml');
      if (doc.querySelector('parsererror,script,foreignObject')) throw Error('Invalid standalone SVG');
      const el = document.createElement('span');
      return [...doc.querySelectorAll('g[data-pair]')].map(g => {
        const fill = g.querySelector('rect').getAttribute('fill');
        el.style.backgroundColor = fill.startsWith('url') ? '' : fill;
        return [g.dataset.pair, g.dataset.order, ...[...g.querySelectorAll('text')].map(t=>t.textContent),
                el.style.backgroundColor];
      });
    }, svg);
    assert.deepEqual(drawn, live);
    const rows = JSON.parse(execFileSync('python3', ['-c',
      'import sys,csv,json; print(json.dumps(list(csv.DictReader(sys.stdin))))'], {input:await file('csv',ids.length)}));
    assert.deepEqual(rows.map(r => [r.pair_id,r.order]), live.map(r => r.slice(0,2)));
    assert.deepEqual(rows.map(r => r.order), groups.flatMap(group => ids.map(() => group)));
    assert.equal(await chart.getAttribute('data-reference'), ref);
    assert(rows.every(r => r.reference_version === ref));
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth),0);
    console.log(width, live.length, 'cells match order, labels, colors and table keys');
  }
  try {
    await page.goto(origin);
    await page.locator('#primer_map [data-pair-id=BF2_BR2]').first().waitFor();
    await page.click('#atlas-questions summary');
    await page.click('#question_fit');
    await cells.first().waitFor();
    // A filled field can leave no empty area to touch. Add via the visible
    // control, with the current selections intact, before the export checks.
    await page.click('#order_clear');
    await chart.waitFor({state:'detached'});
    for (const id of ['MCO', 'ANML', 'BF2_BR2']) {
      await page.click('#order_add_pair');
      await page.click('.selectize-dropdown:visible [data-value="' + id + '"]');
      await page.keyboard.press('Escape');
      await chart.locator('.heat-cell[data-pair="' + id + '"]').first().waitFor();
    }
    assert.equal(await page.locator('#order_pair_select + .selectize-control .item').count(), 3);
    await verify(['BF2_BR2','MCO']);
    await verify(['MCO']);
    await page.click('#order_clear');
    await chart.waitFor({state:'detached'});
    assert.equal(await page.locator('#download_order_matrix_svg,#download_order_matrix_csv').count(),0);
    assert.deepEqual(errors,[]);
  } finally { await page.close(); }
}

(async () => {
  const browser = await chromium.launch({headless:true,executablePath:process.env.CHROMIUM_PATH});
  try { for (const width of [1376,390]) await check(browser,width); }
  finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
