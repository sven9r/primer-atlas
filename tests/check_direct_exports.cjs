// Run against the local Shiny preview on port 3859 with Node, Playwright and Python 3.
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const {execFileSync} = require('node:child_process');
const {chromium} = require('playwright');

async function check(browser) {
  const width = Number(process.env.WIDTH || 1440);
  const page = await browser.newPage({viewport:{width,height:960}});
  const origin = 'http://127.0.0.1:' + (process.env.PORT || 3859);
  await page.route('**/*', route => new URL(route.request().url()).origin === origin
    ? route.continue() : route.abort());
  page.setDefaultTimeout(60000);
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  const map = page.locator('#primer_map');
  const compare = page.locator('#guided_coi-compare');
  const lanes = panel => panel.locator('svg .primer-overview-row');
  const stage = name => page.locator('#primer-investigation-nav [data-investigation-stage=' + name + ']').click();
  async function file(panel, format) {
    const [download] = await Promise.all([page.waitForEvent('download'),
      panel.locator('[data-map-format=' + format + ']').click()]);
    assert(download.suggestedFilename().endsWith('.' + format));
    if (process.env.SHOTS) {
      await fs.mkdir(process.env.SHOTS, {recursive:true});
      const name = panel === compare ? 'comparison' : 'overview';
      await download.saveAs(process.env.SHOTS + '/' + name + '-' + await lanes(panel).count() + '.' + format);
    }
    return fs.readFile(await download.path(), 'utf8');
  }
  async function verify(panel, expected) {
    const ids = await lanes(panel).evaluateAll(rows => rows.map(row => row.dataset.pairId));
    if (expected) assert.deepEqual(ids, expected);
    const csv = await file(panel, 'csv');
    const rows = JSON.parse(execFileSync('python3', ['-c',
      'import sys,csv,json; print(json.dumps(list(csv.DictReader(sys.stdin))))'], {input:csv.replace(/^\uFEFF/, '')}));
    assert.deepEqual(rows.map(row => row.pair_id), ids);
    const positions = await lanes(panel).evaluateAll(nodes => nodes.map(n => [n.dataset.forwardStartBp,
      n.dataset.forwardEndBp,n.dataset.reverseStartBp,n.dataset.reverseEndBp,n.dataset.productBp]));
    assert.deepEqual(rows.map(r => [r.forward_start_bp,r.forward_end_bp,r.reverse_start_bp,
      r.reverse_end_bp,r.aligned_amplicon_bp]), positions);
    const svg = await file(panel, 'svg');
    const parsed = await page.evaluate(xml => {
      const doc = new DOMParser().parseFromString(xml, 'image/svg+xml');
      return {ids:Array.from(doc.querySelectorAll('[data-pair-id]'), el => el.dataset.pairId),
        arrows:doc.querySelectorAll('polygon').length, text:doc.querySelectorAll('text').length,
        unsafe:!!doc.querySelector('parsererror,script,style,a,image,foreignObject,[href]')};
    }, svg);
    assert.deepEqual(parsed.ids, ids);
    assert.equal(parsed.arrows, await panel.locator('svg polygon').count());
    assert(parsed.text && !parsed.unsafe && !/\son\w+=|url\(/i.test(svg));
    assert(svg.includes(' bp'));
    if (rows[0].marker_id === 'COI') assert(svg.includes('#2563eb') && svg.includes('#dc2626'));
    const html = await file(panel, 'html');
    assert.equal((html.match(/<tr>/g) || []).length, ids.length + 1);
    assert(!html.includes('<script'));
    for (const r of rows) {
      if (r.forward_sequence) assert(html.includes(r.forward_sequence));
      if (r.reverse_sequence) assert(html.includes(r.reverse_sequence));
    }
    console.log(rows[0].scope, rows[0].marker_id, ids.length, 'rows, three files verified');
    return rows;
  }
  await page.goto(origin);
  await map.locator('[data-pair-id=BF2_BR2]').first().waitFor();
  const rows = await verify(map);
  const first = rows.find(row => row.pair_id === 'BF2_BR2');
  assert(first.forward_primer && first.reverse_primer && first.forward_citation && first.reverse_url);
  assert(first.forward_sequence && first.reverse_sequence);
  const selected = ['BF2_BR2', rows.find(r => r.pair_id !== 'BF2_BR2').pair_id];
  for (const id of selected) {
    const lane = map.locator('svg [data-pair-id="' + id + '"]');
    await lane.click();
    await lane.locator('xpath=self::*[contains(@class,"is-in-comparison")]').waitFor();
  }
  await page.locator('button[aria-controls=primer_map]').click();
  await map.locator('[data-inline-measurements=true]').waitFor();
  await verify(map, rows.map(row => row.pair_id));
  await stage('compare');
  await lanes(compare).nth(1).waitFor();
  await verify(compare, selected);
  await page.locator('#guided_coi-compare_workspace .primer-measurements-toggle').click();
  for (const id of selected) {
    await page.locator('[data-coi-guided-action=remove][data-coi-guided-pair="' + id + '"]').click();
    await compare.locator('svg [data-pair-id="' + id + '"]').waitFor({state:'detached'});
    if (id === selected[0]) await verify(compare, selected.slice(1));
  }
  assert.equal(await compare.locator('[data-map-format]').count(), 0);
  console.log('Empty comparison controls omitted');
  await stage('overview');
  await page.click('#atlas-questions summary');
  await page.click('#question_pr2');
  await page.waitForFunction(() => document.getElementById('pair_select_18s').selectedOptions.length === 4 &&
      document.getElementById('primer_overview_controls').innerText.includes('FU970071'));
  await page.locator('#pair_select_18s').evaluate(el =>
    el.selectize.setValue(Object.keys(el.selectize.options).slice(0, 14)));
  await map.locator('.primer-direct-exports:has-text("1 of 2")').waitFor();
  const firstPage = await verify(map);
  assert.equal(firstPage.length, 10);
  assert(firstPage.every(r => r.marker_id === '18S' && r.scope.includes('1 of 2')));
  await page.click('#overview_next');
  await map.locator('.primer-direct-exports:has-text("2 of 2")').waitFor();
  const lastPage = await verify(map);
  assert.equal(lastPage.length, 4);
  assert(lastPage.every(r => r.scope.includes('2 of 2')));
  assert.equal(new Set(firstPage.concat(lastPage).map(r => r.pair_id)).size, 14);
  assert.deepEqual(errors, []);
}

(async () => {
  const browser = await chromium.launch({headless:true,executablePath:process.env.ATLAS_CHROMIUM || process.env.CHROMIUM_PATH});
  try { await check(browser); } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
