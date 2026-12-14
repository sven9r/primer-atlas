// Run with Playwright against the full November Shiny preview on 127.0.0.1:3855.
const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { chromium } = require('playwright');

const release = '20261119-coi-family-inventory-qa';
const catalog = 'BF2_BR2';
const origin = 'http://127.0.0.1:' + (process.env.PORT || 3855);
// Only read the unquoted leading fields of these two public control records.
const rows = readFileSync(join(__dirname, '../data/primers.csv'), 'utf8')
  .split(/\r?\n/).filter(line => line.startsWith(catalog + ','));
assert.equal(rows.length, 2);
const fixture = Object.fromEntries(rows.map(line => {
  const [, , , direction, value] = line.split(',');
  assert(value && !value.includes('"'));
  return [direction, value];
}));
assert.deepEqual(Object.keys(fixture).sort(), ['forward', 'reverse']);

async function check(page) {
  const errors = [];
  page.on('pageerror', e => errors.push(e.name));
  await page.route('**/*', route => new URL(route.request().url()).origin === origin
    ? route.continue() : route.abort());
  const el = selector => page.locator(selector);
  const click = selector => el(selector).click();
  const shown = (selector, hasText) => el(selector).filter({hasText}).waitFor();
  const status = '#custom_location_status';
  const map = id => '#primer_map [data-pair-id="' + id + '"][data-product-bp]';
  const heat = '.heatmap-scroll-shell[data-reference="' + release + '"]';
  const cells = id => heat + ' [data-order][data-pair="' + id + '"]';
  const back = () => click('#main_nav a[data-value=find]');
  async function fit() {
    if (!await el('#question_fit').isVisible()) await click('#atlas-questions summary');
    await click('#question_fit');
    await el(cells(catalog) + '[data-order=Acari]').waitFor();
  }
  async function placement(id) {
    return el(map(id)).evaluate(e => ['forwardStartBp','forwardEndBp','reverseStartBp',
      'reverseEndBp','productBp'].map(key => Number(e.dataset[key])));
  }
  async function submit(id) {
    await el('#custom_pair_name').fill('Replay ' + id);
    for (const [direction, value] of Object.entries(fixture)) {
      await el('#custom_' + direction).fill(value);
    }
    const start = performance.now();
    await click('#locate_custom');
    await shown(status, /Added to the map queue/i);
    await shown('#custom_pair_queue', 'Replay ' + id);
    await el(map(id)).waitFor();
    console.log(id, 'submit to status, queue and map (ms)', Math.round(performance.now() - start));
    assert.deepEqual(await placement(id), baseline);
    const [a,b,c,d,size] = baseline;
    await shown(status, a + '–' + b + ' / ' + c + '–' + d);
    await shown(status, size + ' bp');
    console.log('Expanded detail limitation shown', /not bundled/i.test(await el(status).innerText()));
  }
  async function counts(id) {
    const data = await el(cells(id)).evaluateAll(nodes => nodes.map(e => ({
      order: e.dataset.order, title: e.title, text: e.innerText
    })));
    const byOrder = {};
    for (const {order, title, text} of data) {
      assert(!Object.hasOwn(byOrder, order), 'Duplicate order ' + order);
      const n = title.match(/scorable in ([\d,]+)\/([\d,]+) templates/);
      const missing = title.match(/No pair-scorable templates;\s*([\d,]+) reference templates/i);
      const percent = text.match(/(\d+)% available/);
      assert((n || missing) && percent, 'Missing availability for ' + id + ' ' + order);
      if (missing) assert.match(text, /\bNA\b/);
      const number = x => Number(x.replaceAll(',', ''));
      byOrder[order] = [n ? number(n[1]) : 0, number(n ? n[2] : missing[1]), Number(percent[1])];
    }
    return byOrder;
  }
  async function inspect(id, source) {
    await click(cells(id) + '[data-order=Acari]');
    await page.waitForFunction(pair => document.querySelector('#detail_pair').value === pair &&
      document.querySelector('#detail_order').value === 'Acari', id);
    await click('#coi-open-families');
    const cohort = '#claimed_family_cohort';
    await shown(cohort, source);
    await shown(cohort, release);
    const summary = (await el(cohort).innerText()).replaceAll(',', '').replace(/\s+/g,' ');
    const match = summary.match(/Acari · (\d+) retained · (\d+) both sites scorable · (\d+) pair penalties · (\d+) family unresolved.*?Whole cohort:\s*(\d+)\/(\d+)/);
    assert(match, 'Missing Acari or whole-cohort counts for ' + id);
    return match.slice(1).map(Number);
  }

  await page.goto(origin);
  await el(map(catalog)).waitFor();
  const baseline = await placement(catalog);
  assert(baseline.every(n => Number.isInteger(n) && n > 0));
  console.log(catalog, 'map', baseline);
  await click('#custom-entry > summary');
  assert.equal(await el('#custom_marker').inputValue(), 'COI');
  await click('#locate_custom');
  await shown(status, /No result added\.\s*Forward/i);
  assert.equal(await el('#primer_map [data-pair-id^=CUSTOM_]').count(), 0);

  await submit('CUSTOM_1');
  const [receipt] = await Promise.all([page.waitForEvent('download'), click('#quick_receipt_CUSTOM_1')]);
  const report = readFileSync(await receipt.path(), 'utf8');
  assert(report.includes('Replay CUSTOM_1') && report.includes(release));
  assert(/Total template rows\s+12860/.test(report) && /Evaluable rows\s+9553/.test(report) &&
    /Missing data\s+3307/.test(report));
  assert(report.includes(await el(status + ' .custom-record-counts').innerText()));
  assert(!report.includes(fixture.forward) && !report.includes(fixture.reverse));
  console.log('Selected check report matched the visible summary');
  await fit();
  await el(cells('CUSTOM_1') + '[data-order=Acari]').waitFor();
  const published = await counts(catalog);
  assert.equal(Object.keys(published).length, 22);
  assert.deepEqual(await counts('CUSTOM_1'), published);
  const totals = [0,1].map(i => Object.values(published).reduce((sum, row) => sum + row[i], 0));
  console.log('22 orders matched, scorable / retained', totals);
  for (const order of Object.keys(published)) {
    const median = id => el(cells(id) + '[data-order="' + order + '"]').getAttribute('title')
      .then(title => title.match(/Raw pair median ([\d.]+)/)?.[1]);
    const a = await median(catalog), b = await median('CUSTOM_1');
    assert.equal(a, b, 'Displayed median differs for ' + order);
  }
  const reference = await inspect(catalog, /Published frozen COI release/);
  assert.deepEqual(await inspect('CUSTOM_1', /Session pair/), reference);
  assert.deepEqual(reference.slice(-2), totals);
  console.log('Matched Acari and whole-cohort summary', reference);

  await back();
  await click(map('CUSTOM_1'));
  const selection = '#guided_coi_selection [data-compare-picks]';
  await el(selection + '[data-compare-picks*="CUSTOM_1"]').waitFor({state:'attached'});
  console.log('Selected CUSTOM_1');
  await click('#primer-investigation-nav [data-investigation-stage=compare]');
  await el('#guided_coi-compare svg [data-pair-id=CUSTOM_1]').waitFor();
  for (const format of ['svg', 'csv', 'html']) {
    const [download] = await Promise.all([page.waitForEvent('download'),
      click('#guided_coi-compare [data-map-format=' + format + ']')]);
    const body = readFileSync(await download.path(), 'utf8');
    assert(body.includes('CUSTOM_1') && !body.includes('CUSTOM_2'));
    if (format !== 'svg') assert(body.includes(fixture.forward) && body.includes(fixture.reverse));
  }
  console.log('Custom comparison SVG and both tables downloaded');
  await click('#primer-investigation-nav [data-investigation-stage=overview]');
  await el('#custom_reverse').fill('!!!');
  await click('#locate_custom');
  await shown(status, /No result added\.\s*Reverse/i);
  assert.doesNotMatch(await el(status).innerText(), /Added to the map queue/);
  await el('#quick_receipt_CUSTOM_1').waitFor({state:'detached'});
  await shown('#custom_pair_queue', 'Replay CUSTOM_1');
  assert.deepEqual(await placement('CUSTOM_1'), baseline);
  assert.equal(await el(map('CUSTOM_2')).count(), 0);
  await click('#clear_custom');
  await shown(status, /No result yet/i);
  await el(selection + ':not([data-compare-picks*="CUSTOM_1"])').waitFor({state:'attached'});
  console.log('Cleared selection');
  await el(map('CUSTOM_1')).waitFor({state:'detached'});
  assert.equal((await el('#custom_pair_queue').textContent()).trim(), '');
  await fit();
  await page.waitForFunction(selector => !document.querySelector(selector), cells('CUSTOM_1'));
  await page.waitForFunction(() => !document.querySelector('#detail_pair').value.startsWith('CUSTOM_'));
  await page.waitForFunction(() => !document.querySelector('#coi-order-inspector').innerText.includes('Replay CUSTOM_1')
    && !document.querySelector('#coi_family_context').innerText.includes('Replay CUSTOM_1'));
  await back();
  console.log('Cleared previous results, retrying');
  await submit('CUSTOM_2');
  await fit();
  await el(cells('CUSTOM_2') + '[data-order=Acari]').waitFor();
  assert.equal(await el(cells('CUSTOM_1')).count(), 0);
  assert.deepEqual(await counts('CUSTOM_2'), published);
  assert.deepEqual(errors, []);
  assert.equal(await el('.shiny-output-error:visible').count(), 0);
  console.log('Empty, malformed, clear and retry passed');
}

(async () => {
  const browser = await chromium.launch({headless:true, executablePath:process.env.CHROMIUM_PATH || undefined});
  try {
    const page = await browser.newPage({viewport:{width:1460,height:980}});
    page.setDefaultTimeout(90000); // Browser wait guard only. Timings are descriptive.
    await check(page);
  } finally { await browser.close(); }
})().catch(e => {
  console.error(e.stack.replace(/[ACGTMRWSYKVHDBN]{12,}/gi, '[redacted]'));
  process.exitCode = 1;
});
