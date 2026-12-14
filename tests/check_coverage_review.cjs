// Run against the Connect bundle or a full checkout. No preview setting needed.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');

async function review(browser, width) {
  const page = await browser.newPage({viewport: {width, height: 880}});
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  page.setDefaultTimeout(45000);
  const el = selector => page.locator(selector).first();
  const select = (id, value) => el('#' + id).evaluate((x, v) => x.selectize.setValue(v), value);
  const summary = (id, text) => page.locator('#' + id + '-summary').filter({hasText: text}).waitFor();
  async function shot(key) {
    await page.waitForTimeout(300);
    if (process.env.SHOTS) {
      await fs.mkdir(process.env.SHOTS, {recursive:true});
      await page.screenshot({path: process.env.SHOTS + '/' + key + '-' + width + '.png'});
    }
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
    assert.deepEqual(errors, []);
  }
  await page.goto('http://127.0.0.1:' + (process.env.PORT || 3847));
  await el('#primer_map [data-pair-id=BF2_BR2]').waitFor();
  await el('#atlas-questions summary').click();
  await el('#question_gaps').click();
  await summary('gaps', '446 families');
  await el('#gaps-families tbody tr').waitFor();
  assert.equal(await el('#region_pair + .selectize-control').isVisible(), false);
  await shot('gaps');
  await select('gaps-group', 'Araneae');
  await select('gaps-label', 'Madagascar');
  await page.locator('#gaps-families tbody').getByText('Liocranidae', {exact:true}).waitFor();
  const n = await page.locator('#gaps-families tbody tr').count();
  const [download] = await Promise.all([page.waitForEvent('download'), el('#gaps-csv').click()]);
  const data = await fs.readFile(await download.path(), 'utf8');
  assert.equal(data.trim().split('\n').length, n + 1);
  assert(data.includes('Liocranidae') && data.includes('Madagascar'));
  assert(data.trim().split('\n').slice(1).every(row => row.startsWith('"Araneae",')));
  assert(await page.evaluate(() => {
    const table = document.querySelector('#gaps-families .dataTables_wrapper');
    return table.getBoundingClientRect().bottom <= document.querySelector('#gaps-families + h4').getBoundingClientRect().top + 1;
  }), 'Family review table must clear the notes below');
  await select('gaps-group', 'Megaloptera');
  await summary('gaps', '0 families selected');
  await el('#region_tabs a[data-value=Aquatic]').click();
  await summary('water', '0 of 65');
  await select('water-A', 'China');
  await select('water-B', 'Mongolia');
  await select('water-scope', 'Freshwater');
  await summary('water', '89 of 818');
  await summary('water', '25 of 27');
  await page.locator('#water-families tbody').getByText('Gammaridae').waitFor();
  await shot('aquatic');
  await el('#region_tabs a[data-value="Specimen map"]').click();
  await el('#specimens-coverage').filter({hasText:'49 records · 32 with coordinates'}).waitFor();
  await el('#specimens-map').filter({hasText:'32 references at 10 reported positions'}).waitFor();
  await shot('specimens');
  await select('specimens-group', 'Araneae');
  await el('#specimens-coverage').filter({hasText:'3 records ·'}).waitFor();
  await select('specimens-group', 'Megaloptera');
  await el('#specimens-coverage').filter({hasText:'No records match'}).waitFor();
  await select('specimens-group', 'Araneae');
  await select('specimens-country', '*');
  await el('#specimens-coverage').filter({hasText:'67 with coordinates'}).waitFor();
  await el('#specimens-map svg').waitFor();
  await shot('spiders');
  await el('#region_tabs a[data-value=Lineages]').click();
  await el('#region_interpretation').waitFor();
  if (width > 800) await el('#region_pair + .selectize-control').waitFor();
  await el('#region_tabs a[data-value="Family gaps"]').click();
  await summary('gaps', '0 families selected');
  assert.deepEqual(errors, []);
  console.log(width, n, 'filtered families, export, empty state, aquatic and return all passed');
  await page.close();
}

(async () => {
  const browser = await chromium.launch({executablePath:process.env.CHROMIUM_PATH || undefined});
  try { for (const width of [1376, 390]) await review(browser, width); }
  catch (err) {
    const page = browser.contexts()[0].pages()[0];
    console.error((await page.locator('body').innerText()).slice(0, 1300));
    throw err;
  } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
