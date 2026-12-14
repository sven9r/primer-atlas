// Run against an isolated Shiny app. Use real UI events, including the second
// addition from inside Compare and a round trip through Regions.
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const { chromium } = require('playwright');
const origin = process.env.ATLAS_URL || ('http://127.0.0.1:' + (process.env.PORT || 3879));

async function check(browser, width) {
  const page = await browser.newPage({viewport:{width,height:855}});
  const errors = [];
  page.on('pageerror', error => errors.push(error.message));
  page.setDefaultTimeout(process.env.ATLAS_URL ? 105000 : 45000);
  const scope = '#guided_coi-compare_workspace';
  const selector = scope + ' [data-compare-candidate]';
  const rows = '#guided_coi-compare svg .primer-overview-row';
  const mapRows = '#primer_map svg .primer-overview-row';
  const stage = name => page.click('#primer-investigation-nav [data-investigation-stage=' + name + ']');
  async function shot(key) {
    if (process.env.OUT) await page.screenshot({path:process.env.OUT + '/' + width + '-' + key + '.png'});
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth),0);
    assert.deepEqual(errors,[]);
  }
  async function checkRows(expected) {
    await page.waitForFunction(({rows,expected}) => {
      const shown = [...document.querySelectorAll(rows)].map(x => x.dataset.pairId);
      const pills = [...document.querySelectorAll('[data-compare-remove]')].map(x => x.dataset.compareRemove);
      const count = document.querySelector('.guided-compare-count').textContent.trim();
      return JSON.stringify(shown) === JSON.stringify(expected) &&
        JSON.stringify(pills) === JSON.stringify(expected) &&
        count === (expected.length ? '(' + expected.length + ')' : '');
    },{rows,expected});
    assert.equal(await page.locator(selector + ' option').evaluateAll((opts,chosen) =>
      opts.some(o => chosen.includes(o.value)),expected),false);
  }
  async function add(id) {
    await page.selectOption(selector,id);
    await page.click(scope + ' [data-compare-add]');
  }
  async function verifyDownloads(expected) {
    for (const format of ['csv','svg']) {
      const [download] = await Promise.all([page.waitForEvent('download'),
        page.click('#guided_coi-compare [data-map-format=' + format + ']')]);
      const text = await fs.readFile(await download.path(),'utf8');
      if (format==='csv') {
        const {execFileSync} = require('node:child_process');
        const ids=JSON.parse(execFileSync('python3',['-c',
          'import csv,json,sys; print(json.dumps([r["pair_id"] for r in csv.DictReader(sys.stdin)]))'],
          {input:text.replace(/^\uFEFF/,'')}));
        assert.deepEqual(ids,expected);
      } else {
        const ids=await page.evaluate(xml => {
          const doc = new DOMParser().parseFromString(xml,'image/svg+xml');
          if (doc.querySelector('parsererror')) throw Error('Invalid comparison SVG');
          return [...doc.querySelectorAll('[data-pair-id]')].map(x => x.dataset.pairId);
        },text);
        assert.deepEqual(ids,expected);
      }
    }
  }
  try {
    await page.goto(origin,{timeout:100000});
    await page.locator(mapRows).nth(2).waitFor({timeout:100000});
    const [first,second,third] = await page.locator(mapRows).evaluateAll(ns => ns.map(n => n.dataset.pairId));
    await page.locator(mapRows).first().click();
    await stage('compare');
    await checkRows([first]);
    await add(second);
    await checkRows([first,second]);
    await verifyDownloads([first,second]);
    await shot('two');
    console.log(width,'Added second pair in Compare, map count, SVG and CSV agree.');
    await page.click('[data-compare-remove="' + first + '"]');
    await checkRows([second]);
    await add(third);
    await checkRows([second,third]);
    await stage('overview');
    await page.waitForFunction(({mapRows,expected}) =>
      [...document.querySelectorAll(mapRows + '.is-in-comparison')].map(n=>n.dataset.pairId).join('|') === expected.join('|'),
      {mapRows,expected:[second,third]});
    await page.click('#atlas-questions summary');
    await page.click('#question_regions');
    await page.locator('#region_tabs').waitFor();
    await page.locator('#main_nav .dropdown-menu.show').waitFor({state:'hidden'});
    await shot('regions');
    if (!await page.locator('#main_nav').isVisible()) await page.click('.navbar-toggle');
    await page.click('#main_nav a[data-value=find]');
    if (width<768) await page.locator('#main_nav').waitFor({state:'hidden'});
    await stage('compare');
    await checkRows([second,third]);
    await page.click('[data-compare-remove="' + third + '"]');
    await checkRows([second]);
    await page.click('[data-compare-remove="' + second + '"]');
    await checkRows([]);
    await add(first);
    await checkRows([first]);
    await shot('readd');
    console.log(width,'Removal, add, Regions round trip, clear and re-add passed.');
  } catch (e) {
    console.error(width,errors,await page.locator(scope).innerText({timeout:1000}).then(s=>s.slice(0,320)).catch(()=>'No comparison layout'));
    if (process.env.OUT) await page.screenshot({path:process.env.OUT + '/' + width + '-failure.png'});
    throw e;
  } finally { await page.close(); }
}

(async()=>{
  const browser=await chromium.launch({executablePath:process.env.CHROMIUM_PATH});
  try { for(const width of [1280,390]) await check(browser,width); }
  finally { await browser.close(); }
})().catch(err=>{ console.error(err); process.exitCode=1; });
