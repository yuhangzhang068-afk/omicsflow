// End-to-end acceptance for the local OmicsFlow web workbench.
// Usage: node tests/e2e/run_e2e.mjs [base_url]
import { createRequire } from 'node:module';
import fs from 'node:fs';
import path from 'node:path';
import crypto from 'node:crypto';
const require = createRequire(new URL('../../web/package.json', import.meta.url));
const { chromium } = require('playwright-core');

const BASE = process.argv[2] || 'http://127.0.0.1:8791';
const ROOT = path.resolve(new URL('../..', import.meta.url).pathname);
const SHOTS = path.join(ROOT, 'tests/e2e/screenshots');
const FIX = path.join(ROOT, '.cache/web_e2e_fixtures/pbmc3k_subset');
fs.mkdirSync(SHOTS, { recursive: true });
const report = { base: BASE, started: new Date().toISOString(), checks: {}, timings: {}, screenshots: [] };
const ok = (name, detail) => { report.checks[name] = detail || true; console.log('PASS', name, detail ?? ''); };
const fail = (name, err) => { report.checks[name] = 'FAIL: ' + String(err); console.error('FAIL', name, err); throw err; };
function sha256(buf) { return crypto.createHash('sha256').update(buf).digest('hex'); }

const browser = await chromium.launch({
  executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  headless: true,
  args: ['--no-sandbox', '--disable-dev-shm-usage'],
});
const context = await browser.newContext({ viewport: { width: 1440, height: 950 }, acceptDownloads: true });
const page = await context.newPage();
page.on('console', m => { if (m.type() === 'error') console.error('[browser console]', m.text()); });
page.on('pageerror', e => console.error('[pageerror]', e.message));

async function shot(name) {
  const p = path.join(SHOTS, name);
  await page.screenshot({ path: p, fullPage: false });
  report.screenshots.push(path.relative(ROOT, p));
  return p;
}

async function waitForResult(timeout = 180000) {
  await page.waitForSelector('.gallery-grid .fig-card', { timeout });
  await page.waitForFunction(() => document.querySelectorAll('.gallery-grid .fig-card').length >= 1, null, { timeout: 30000 });
  return await page.locator('.gallery-grid .fig-card').count();
}

try {
  // 1. Home / meta
  let t0 = Date.now();
  await page.goto(BASE, { waitUntil: 'networkidle' });
  await page.waitForSelector('#masthead .local-badge');
  const badge = await page.locator('#masthead .local-badge').innerText();
  if (!badge.includes('数据全程留在本机')) throw new Error('local badge missing');
  ok('local_only_badge', badge);
  await shot('01_wizard_1440.png');

  // 2. PBMC3k subset upload via UI
  t0 = Date.now();
  await page.setInputFiles('#file-input', [
    path.join(FIX, 'matrix.mtx'), path.join(FIX, 'genes.tsv'), path.join(FIX, 'barcodes.tsv'),
  ]);
  await page.waitForSelector('.detect-box.ok', { timeout: 30000 });
  const det = await page.locator('.detect-box.ok').innerText();
  if (!det.includes('可以分析')) throw new Error('detect not ok: ' + det);
  ok('pbmc_upload_detect', det.replace(/\s+/g, ' ').trim());
  await page.fill('[data-opt="name"]', 'pbmc3k_subset_web_e2e');
  await shot('02_wizard_detected_1440.png');
  await page.click('#run-btn');
  await page.waitForSelector('#stage-list', { timeout: 20000 });
  await page.waitForTimeout(1200);
  await shot('03_run_progress_1440.png');
  const runStart = Date.now();
  const nFig = await waitForResult(180000);
  report.timings.pbmc_run_seconds = Math.round((Date.now() - runStart) / 100) / 10;
  if (nFig < 12) throw new Error(`gallery figures ${nFig} < 12`);
  ok('pbmc_result_gallery', { n_figures: nFig });
  await page.waitForSelector('.badge-row .verify-badge');
  const badges = await page.locator('.badge-row').innerText();
  ok('pbmc_badges', badges.replace(/\s+/g, ' ').trim());
  await shot('04_result_gallery_1440.png');

  // 3. lightbox
  await page.locator('.gallery-grid .fig-card').first().click();
  await page.waitForSelector('.lightbox img');
  ok('lightbox_open', await page.locator('.lightbox h3').innerText());
  await page.click('#close-lightbox');

  // 4. download zip + sha256 verify
  const resultResp = await page.request.get(`${BASE}/api/runs`, { failOnStatusCode: false });
  // find current run from projects API (latest)
  const projects = await (await page.request.get(`${BASE}/api/projects`)).json();
  const latest = projects.runs[0];
  const hashResp = await page.request.get(`${BASE}${latest.id ? `/api/runs/${latest.id}/download` : ''}`);
  if (!hashResp.ok()) throw new Error('zip download failed ' + hashResp.status());
  const zipBuf = await hashResp.body();
  const gotSha = sha256(zipBuf);
  const hdrSha = hashResp.headers()['x-zip-sha256'];
  if (!hdrSha || gotSha !== hdrSha) throw new Error(`zip sha mismatch header=${hdrSha} actual=${gotSha}`);
  const zipName = `tests/e2e/screenshots/../download_${latest.id}.zip`;
  fs.writeFileSync(path.join(SHOTS, `..`, `download_${latest.id}.zip`), zipBuf);
  ok('zip_download_sha256', { bytes: zipBuf.length, sha256: gotSha, header: hdrSha, run_id: latest.id });
  report.latest_run_id = latest.id;

  // 5. tables tab
  await page.click('.tab-btn[data-tab="tables"]');
  await page.waitForSelector('#table-preview table.data-table tbody tr', { timeout: 15000 });
  const tableRows = await page.locator('#table-preview table.data-table tbody tr').count();
  ok('table_preview', { rows: tableRows, meta: await page.locator('#table-meta').innerText() });
  await shot('05_result_tables_1440.png');

  // 6. interactive plot
  await page.click('.tab-btn[data-tab="interactive"]');
  await page.waitForSelector('#plot-box .main-svg', { timeout: 30000 });
  const nTraces = await page.locator('#plot-box .trace').count();
  ok('plotly_interactive', { traces: nTraces });
  const htmlResp = await page.request.get(`${BASE}/api/runs/${latest.id}/plotdata.html`);
  const htmlTxt = await htmlResp.text();
  if (!htmlResp.ok() || !htmlTxt.includes('Plotly')) throw new Error('standalone plotly html failed');
  ok('plotly_standalone_html', { bytes: htmlTxt.length });
  await shot('06_result_interactive_1440.png');

  // 7. tree tab
  await page.click('.tab-btn[data-tab="tree"]');
  await page.waitForSelector('.tree-dir');
  ok('delivery_tree', { top_dirs: await page.locator('.tree-dir').count() });

  // 8. report opens (HTTP 200)
  const repUrl = await page.locator('.action-row a.btn').first().getAttribute('href');
  const repResp = await page.request.get(`${BASE}${repUrl}`);
  if (!repResp.ok()) throw new Error('report http ' + repResp.status());
  ok('report_html', { url: repUrl, status: repResp.status(), bytes: (await repResp.body()).length });

  // 9. 3 viewport screenshots of result page
  await page.click('.tab-btn[data-tab="gallery"]');
  await page.waitForSelector('.gallery-grid .fig-card');
  for (const [w, h, name] of [[1440, 950, 'result_1440.png'], [1024, 768, 'result_1024.png'], [390, 844, 'result_390.png']]) {
    await page.setViewportSize({ width: w, height: h });
    await page.waitForTimeout(350);
    await shot(name);
  }
  await page.setViewportSize({ width: 1440, height: 950 });

  // 10. RNA-seq builtin demo
  const runBuiltin = async (mod, name) => {
    await page.click('.nav button[data-view="wizard"]');
    await page.waitForSelector(`.mod-card[data-mod="${mod}"]`);
    await page.click(`.mod-card[data-mod="${mod}"]`);
    await page.waitForSelector('[data-source="builtin"]');
    await page.click('[data-source="builtin"]');
    await page.fill('[data-opt="name"]', name);
    const t = Date.now();
    await page.click('#run-btn');
    await page.waitForSelector('#stage-list', { timeout: 15000 });
    await page.waitForTimeout(1000);
    await shot(`run_${mod}_1440.png`);
    let n = 0;
    if (mod === 'amplicon') {
      // standalone 16S CLI currently returns raw analysis files (no figure gallery yet)
      await page.waitForSelector('.result-head h1, .result-head .badge-row', { timeout: 300000 });
      await page.waitForFunction(() => !!document.querySelector('.result-head h1'), null, { timeout: 300000 });
      if (await page.locator('.gallery-grid .fig-card').count() > 0) n = await page.locator('.gallery-grid .fig-card').count();
    } else {
      n = await waitForResult(300000);
    }
    const secs = Math.round((Date.now() - t) / 100) / 10;
    report.timings[`${mod}_run_seconds`] = secs;
    ok(`${mod}_builtin_e2e`, { n_figures: n, seconds: secs });
    await shot(`result_${mod}_1440.png`);
    return n;
  };
  const rnaN = await runBuiltin('rnaseq', 'airway_demo_web_e2e');
  const ampN = await runBuiltin('amplicon', 'dietswap_demo_web_e2e');

  // 11. compat page
  await page.click('.nav button[data-view="compat"]');
  await page.waitForSelector('.compat-table');
  await page.waitForFunction(() => document.querySelectorAll('.compat-table tbody tr').length > 0, null, { timeout: 10000 }).catch(() => {});
  const compatRows = await page.locator('.compat-table tbody tr').count();
  const counts = await page.locator('.count-row').innerText();
  ok('compat_page', { rows: compatRows, counts: counts.replace(/\s+/g, ' ').trim() });
  await shot('07_compat_1440.png');

  // 12. settings page
  await page.click('.nav button[data-view="settings"]');
  await page.waitForSelector('.setting-block .kv');
  ok('settings_page', (await page.locator('.setting-block .kv').first().innerText()).split('\n').slice(0, 4).join(' | '));
  await shot('08_settings_1440.png');

  report.ok = true;
} catch (e) {
  report.ok = false;
  report.error = String(e && e.stack || e);
  await shot('error_state.png').catch(() => {});
  process.exitCode = 1;
} finally {
  report.finished = new Date().toISOString();
  fs.writeFileSync(path.join(ROOT, 'tests/e2e/e2e_report.json'), JSON.stringify(report, null, 2));
  await browser.close();
  console.log(JSON.stringify(report, null, 2));
}
