// G2 P2-10~12 补充截图：390 全高 compat / interactive、tables 含否态与空值行（route 模拟）。
// Usage: node tests/e2e/run_design_shots_extra.mjs [base_url]
import { createRequire } from 'node:module';
import fs from 'node:fs';
import path from 'node:path';
const require = createRequire(new URL('../../web/package.json', import.meta.url));
const { chromium } = require('playwright-core');
const BASE = process.argv[2] || 'http://127.0.0.1:8791';
const ROOT = path.resolve(new URL('../..', import.meta.url).pathname);
const OUT = path.join(ROOT, 'docs/screenshots/2026-12-18');
const out = { base: BASE, shots: [], errors: [] };

const browser = await chromium.launch({ executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', headless: true });
try {
  const projects = await (await fetch(`${BASE}/api/projects`)).json();
  const run = (projects.runs || []).find(r => r.status === 'succeeded' && r.name.includes('pbmc3k')) || (projects.runs || []).find(r => r.status === 'succeeded' && r.n_figures > 5);
  if (!run) throw new Error('no run');
  const ctx = await browser.newContext({ viewport: { width: 1440, height: 950 } });
  const page = await ctx.newPage();
  page.on('pageerror', e => out.errors.push(e.message));
  page.on('console', m => { if (m.type() === 'error') out.errors.push(m.text()); });
  const gotoRun = async () => { await page.goto(`${BASE}/?run=${run.id}`, { waitUntil: 'networkidle' }); await page.waitForSelector('.gallery-grid .fig-card'); };
  const theme = async (t) => {
    await page.evaluate(x => localStorage.setItem('of_theme', x), t);
    await page.reload({ waitUntil: 'networkidle' });
    await page.waitForSelector('.gallery-grid .fig-card');
    await page.waitForTimeout(350);
    const cur = await page.evaluate(() => document.documentElement.getAttribute('data-theme'));
    if (cur !== t) throw new Error('theme set failed: ' + cur);
  };
  const shot = async (name, fullPage = false) => { await page.screenshot({ path: path.join(OUT, name), fullPage }); out.shots.push(name); };

  // ---- P2-12 compat 390 full height ----
  await page.setViewportSize({ width: 390, height: 844 });
  for (const t of ['light', 'dark']) {
    await gotoRun(); await theme(t);
    await page.click('.nav-item[data-view="compat"]'); await page.waitForSelector('.compat-table tbody tr');
    await page.waitForTimeout(250);
    await shot(`compat_390_${t}_full.png`, true);
    await page.locator('.compat-table tbody tr').first().scrollIntoViewIfNeeded(); await page.waitForTimeout(150);
    await shot(`compat_390_${t}_rows.png`);
    const noRow = page.locator('.compat-table .stamp.no').first();
    if (await noRow.count()) { await noRow.scrollIntoViewIfNeeded(); await page.waitForTimeout(150); await shot(`compat_390_${t}_rows2.png`); }
  }

  // ---- P2-10 interactive 390 full height ----
  for (const t of ['light', 'dark']) {
    await gotoRun(); await theme(t);
    await page.click('.tab-btn[data-tab="interactive"]');
    await page.waitForSelector('#plot-box .main-svg', { timeout: 30000 }).catch(() => {});
    await page.waitForSelector('.plot-chip');
    await page.waitForTimeout(800);
    const info = await page.evaluate(() => ({ chips: document.querySelectorAll('.plot-chip').length, docW: document.documentElement.scrollWidth, winW: innerWidth }));
    out[`interactive_390_${t}`] = info;
    await shot(`interactive_390_${t}_full.png`, true);
  }
  // P2-9: 1440 dark interactive (registry cluster 7 color)
  await page.setViewportSize({ width: 1440, height: 950 });
  await gotoRun(); await theme('dark');
  await page.click('.tab-btn[data-tab="interactive"]'); await page.waitForSelector('.plot-chip'); await page.waitForTimeout(800);
  await shot('interactive_1440_dark.png');

  // ---- P2-11 tables 含否态/空值行（route 模拟） ----
  await gotoRun(); await theme('light');
  const mock = {
    header: ['gene', 'log2FC', 'p_adj', 'pass_qc', 'note'],
    rows: [
      ['ENSG000001', 2.31, 0.0012, 'true', ''],
      ['ENSG000002', -1.02, 0.4800, 'false', '低丰度'],
      ['ENSG000003', '', '', '', ''],
      ['ENSG000004', 0.55, 0.0210, 'true', ''],
    ],
    n_rows_shown: 4, truncated: false,
  };
  await page.route('**/api/runs/*/tables/**', route => route.fulfill({ json: mock }));
  await page.click('.tab-btn[data-tab="tables"]');
  await page.waitForSelector('#table-preview table.data-table tbody tr');
  await page.waitForTimeout(200);
  await page.evaluate(() => {
    const v = document.querySelector('#table-picker .of-select-value');
    if (v) v.textContent = '04.Differential/cell_states_demo.tsv';
  });
  out.tables_states = await page.evaluate(() => ({
    flags: Array.from(document.querySelectorAll('#table-preview .cell-flag')).map(e => e.innerText.trim()),
    empty: document.querySelectorAll('#table-preview .cell-empty').length,
    numRight: Array.from(document.querySelectorAll('#table-preview td.num')).slice(0, 3).map(e => getComputedStyle(e).textAlign),
  }));
  await shot('tables_1440_light_states.png', false);
  await page.locator('#table-preview table.data-table tbody tr').nth(1).hover(); await page.waitForTimeout(200);
  await shot('tables_1440_light_hover.png', false);
  await page.setViewportSize({ width: 390, height: 844 });
  await page.waitForTimeout(250);
  await shot('tables_390_light_states_full.png', true);

  // ---- V2 Epic J：自动设计推断确认 / 交付清单 / 确认页 ----
  await page.unroute('**/api/runs/*/tables/**').catch(() => {});
  await page.setViewportSize({ width: 1440, height: 950 });
  await page.goto(BASE, { waitUntil: 'networkidle' });
  await page.evaluate(() => localStorage.setItem('of_theme', 'light'));
  await page.reload({ waitUntil: 'networkidle' });
  await page.waitForSelector('.mod-card');
  await page.click('.mod-card[data-mod="rnaseq"]');
  await page.waitForSelector('[data-source="builtin"]');
  await page.click('[data-source="builtin"]');
  await page.waitForSelector('#design-infer');
  await page.fill('[data-opt="name"]', 'airway_delivery_demo');
  await page.waitForTimeout(300);
  const scrollToSec = async (id, offset = 12) => {
    await page.evaluate(([sel, off]) => { const el = document.querySelector(sel); if (el) window.scrollTo(0, el.getBoundingClientRect().top + window.scrollY - off); }, [id, offset]);
    await page.waitForTimeout(200);
  };
  await scrollToSec('#sec-03');
  await shot('wizard_design_1440_light.png');
  out.design_inference = await page.evaluate(() => ({
    stamp: document.querySelector('#design-stamp')?.innerText.trim(),
    rows: Array.from(document.querySelectorAll('#design-infer .di-row')).map(d => d.innerText.replace(/\n/g, ' | ')),
    overflowX: document.documentElement.scrollWidth > innerWidth + 1,
  }));
  await scrollToSec('#sec-04');
  await shot('wizard_delivery_plan_1440_light.png');
  out.delivery_plan = await page.evaluate(() => ({
    dirs: document.querySelectorAll('#delivery-plan .dp-row').length,
    eta: document.querySelector('#plan-eta')?.innerText.trim(),
    deepOn: document.querySelectorAll('#delivery-plan .deep-list.on li').length,
    deepOff: document.querySelectorAll('#delivery-plan .deep-list.off li').length,
  }));
  await page.click('#preview-delivery-btn');
  await page.waitForSelector('#confirm-run-btn');
  await page.waitForTimeout(200);
  await shot('wizard_confirm_1440_light.png');
  out.confirm_dialog = await page.evaluate(() => ({
    title: document.querySelector('.confirm-dialog .dlg-title')?.innerText.trim(),
    rows: document.querySelectorAll('.confirm-dialog .cd-grid > div').length,
    dirs: document.querySelectorAll('.confirm-dialog .cd-dirs .mono').length,
  }));
  await page.click('[data-act="cancel"]');
  await page.waitForTimeout(150);
  await page.setViewportSize({ width: 390, height: 844 });
  await page.waitForTimeout(250);
  await scrollToSec('#sec-03');
  await shot('wizard_design_390_light.png');
  await scrollToSec('#sec-04');
  await shot('wizard_delivery_plan_390_light.png');
  out.design_390_overflow = await page.evaluate(() => document.documentElement.scrollWidth > innerWidth + 1);

  out.ok = out.errors.length === 0;
} catch (e) {
  out.ok = false; out.error = String(e && e.stack || e); process.exitCode = 1;
} finally {
  fs.writeFileSync(path.join(OUT, 'shots_extra_report.json'), JSON.stringify(out, null, 2));
  await browser.close();
  console.log(JSON.stringify(out, null, 2));
}