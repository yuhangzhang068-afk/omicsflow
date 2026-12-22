// Design gates G4 (usability 5-step), G5 (keyboard/a11y), G6 (LCP), G7 (responsive overflow).
// Usage: node tests/e2e/run_gates.mjs [base_url]
import { createRequire } from 'node:module';
import fs from 'node:fs';
import path from 'node:path';
const require = createRequire(new URL('../../web/package.json', import.meta.url));
const { chromium } = require('playwright-core');

const BASE = process.argv[2] || 'http://127.0.0.1:8791';
const ROOT = path.resolve(new URL('../..', import.meta.url).pathname);
const out = { base: BASE, started: new Date().toISOString(), G4: {}, G5: {}, G6: {}, G7: [] };

const browser = await chromium.launch({
  executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  headless: true, args: ['--no-sandbox', '--disable-dev-shm-usage'],
});

async function measureLCP(page) {
  return await page.evaluate(() => new Promise((resolve) => {
    let last = 0;
    try { new PerformanceObserver((l) => { for (const e of l.getEntries()) last = Math.max(last, e.startTime); }).observe({ type: 'largest-contentful-paint', buffered: true }); } catch (e) {}
    setTimeout(() => resolve(Math.round(last)), 600);
  }));
}

try {
  const projects = await (await fetch(`${BASE}/api/projects`)).json();
  const runs = projects.runs || [];
  const target = runs.find(r => r.status === 'succeeded' && r.name.includes('pbmc3k')) || runs.find(r => r.status === 'succeeded' && (r.n_figures || 0) > 5);
  if (!target) throw new Error('no succeeded run with figures');

  const context = await browser.newContext({ viewport: { width: 1440, height: 950 } });
  const page = await context.newPage();
  page.setDefaultTimeout(20000);
  const pageErrors = [];
  page.on('pageerror', e => pageErrors.push(e.message));
  const load = async (url) => { await page.goto(url, { waitUntil: 'domcontentloaded' }); };
  const rest = async () => { await page.waitForLoadState('networkidle').catch(() => {}); };

  // ---------- G6 LCP ----------
  await load(BASE); await rest(); await page.waitForSelector('.mod-card');
  out.G6.wizard_1440_light_ms = await measureLCP(page);
  await load(`${BASE}/?run=${target.id}`); await rest(); await page.waitForSelector('.gallery-grid .fig-card');
  out.G6.gallery_1440_light_ms = await measureLCP(page);

  // ---------- G5 keyboard walk ----------
  await load(BASE); await rest(); await page.waitForSelector('.mod-card');
  const focusSeq = [];
  for (let i = 0; i < 14; i++) {
    await page.keyboard.press('Tab');
    focusSeq.push(await page.evaluate(() => {
      const el = document.activeElement; if (!el) return null;
      const cs = getComputedStyle(el), r = el.getBoundingClientRect();
      return { tag: el.tagName, cls: (el.className || '').toString().slice(0, 40), text: (el.innerText || el.getAttribute('aria-label') || '').trim().slice(0, 28).replace(/\s+/g, ' '),
               outline: cs.outlineStyle + ' ' + cs.outlineWidth, visible: r.width > 0 && r.height > 0 };
    }));
  }
  out.G5.wizard_tab_sequence = focusSeq;
  out.G5.all_focus_visible = focusSeq.every(f => f && f.visible && !f.outline.startsWith('none'));

  // keyboard: Plate Viewer ←/→/Esc
  await load(`${BASE}/?run=${target.id}`); await rest(); await page.waitForSelector('.gallery-grid .fig-card');
  await page.locator('.gallery-grid .fig-card').first().click();
  await page.waitForSelector('.lightbox img');
  const p1 = (await page.locator('.v-page').innerText()).trim();
  await page.keyboard.press('ArrowRight'); await page.waitForTimeout(200);
  const p2 = (await page.locator('.v-page').innerText()).trim();
  await page.keyboard.press('ArrowLeft'); await page.waitForTimeout(200);
  const p3 = (await page.locator('.v-page').innerText()).trim();
  await page.keyboard.press('Escape'); await page.waitForTimeout(200);
  const closed = (await page.locator('.lightbox').count()) === 0;
  out.G5.plate_viewer_keyboard = { start: p1, after_right: p2, after_left: p3, esc_closed: closed, pass: p1 !== p2 && p1 === p3 && closed };

  // ---------- G7 responsive overflow ----------
  const check = (pg, w, theme, m) => out.G7.push({ page: pg, width: w, theme, ok: m.docW <= m.winW + 1 && m.offenders.length === 0, docW: m.docW, winW: m.winW, offenders: m.offenders });
  const measure = () => page.evaluate(() => ({
    docW: document.documentElement.scrollWidth, winW: window.innerWidth,
    offenders: Array.from(document.querySelectorAll('body *')).filter(el => {
      const r = el.getBoundingClientRect();
      if (r.width === 0 || r.height === 0) return false;
      if (getComputedStyle(el).position === 'fixed') return false;
      if (el.closest('.archive-tree, .tabs, .nav, .tree-pane, .table-wrap, .of-select-menu, .log-box, .text-preview, .viewer-stage, .viewer-caption, pre, .code, .strip')) return false;
      return r.right > window.innerWidth + 1.5;
    }).slice(0, 4).map(el => ({ tag: el.tagName, cls: (el.className || '').toString().slice(0, 30), right: Math.round(el.getBoundingClientRect().right) })),
  }));
  const setTheme = async (t) => {
    const cur = await page.evaluate(() => document.documentElement.getAttribute('data-theme'));
    if (cur !== t) {
      const had = await page.locator('#theme-toggle').count();
      if (had) { await page.click('#theme-toggle'); await page.waitForTimeout(150); }
    }
  };
  for (const [w, h] of [[1440, 950], [1024, 768], [390, 844]]) {
    await page.setViewportSize({ width: w, height: h });
    await load(BASE); await rest(); await page.waitForSelector('.mod-card');
    for (const theme of ['light', 'dark']) {
      await setTheme(theme); await page.waitForTimeout(150);
      check('wizard', w, theme, await measure());
    }
    for (const theme of ['light', 'dark']) {
      await load(`${BASE}/?run=${target.id}`); await rest(); await page.waitForSelector('.gallery-grid .fig-card');
      await setTheme(theme); await page.waitForTimeout(150);
      check('gallery', w, theme, await measure());
      await page.locator('.gallery-grid .fig-card').first().click(); await page.waitForSelector('.lightbox img');
      await page.waitForTimeout(120); check('viewer', w, theme, await measure());
      await page.keyboard.press('Escape'); await page.waitForTimeout(120);
      if (theme === 'light') { // tabs live inside result view; check both themes without extra page load on 2nd pass
        await page.click('.tab-btn[data-tab="tree"]'); await page.waitForSelector('.tree-dir');
        await page.waitForTimeout(120); check('archive', w, theme, await measure());
        await page.click('.tab-btn[data-tab="tables"]');
        await page.waitForSelector('#table-preview table.data-table tbody tr', { timeout: 15000 }).catch(() => {});
        await page.waitForTimeout(120); check('tables', w, theme, await measure());
        await page.click('.tab-btn[data-tab="interactive"]'); await page.waitForTimeout(700);
        check('interactive', w, theme, await measure());
      } else {
        await page.click('.tab-btn[data-tab="tree"]'); await page.waitForSelector('.tree-dir'); await page.waitForTimeout(120);
        check('archive', w, theme, await measure());
      }
      await page.click('.nav-item[data-view="compat"]'); await page.waitForSelector('.compat-table tbody tr');
      await page.waitForTimeout(150); check('compat', w, theme, await measure());
      await page.click('.nav-item[data-view="settings"]'); await page.waitForSelector('.setting-block .kv');
      await page.waitForTimeout(150); check('settings', w, theme, await measure());
    }
  }

  // ---------- G4 new-user walkthrough (5 steps, builtin rnaseq demo) ----------
  await page.setViewportSize({ width: 1440, height: 950 });
  await load(BASE); await rest(); await page.waitForSelector('.mod-card');
  await setTheme('light');
  const steps = [];
  let t = Date.now();
  const mark = (name) => { const now = Date.now(); steps.push({ step: name, ms: now - t }); t = now; };
  await page.click('.mod-card[data-mod="rnaseq"]'); mark('1 选择模态 RNA-seq');
  await page.waitForSelector('[data-source="builtin"]');
  await page.click('[data-source="builtin"]'); mark('2 选择内置公开示例');
  await page.fill('[data-opt="name"]', 'g4_walkthrough_rnaseq'); mark('3 填写项目名称');
  await page.click('#run-btn'); mark('4 点击运行');
  await page.waitForSelector('#stage-list', { timeout: 15000 });
  await page.waitForSelector('.gallery-grid .fig-card', { timeout: 240000 });
  const n = await page.locator('.gallery-grid .fig-card').count();
  mark(`5 等待并看到图版墙（${n} 图）`);
  out.G4 = { steps, total_ms: steps.reduce((a, s) => a + s.ms, 0), steps_count: steps.length, figures: n, pass: steps.length <= 5 && n > 0 };

  out.page_errors = pageErrors;
  out.ok = out.G5.all_focus_visible && out.G5.plate_viewer_keyboard.pass && out.G4.pass && out.G7.every(x => x.ok) && out.G6.gallery_1440_light_ms < 2500 && pageErrors.length === 0;
} catch (e) {
  out.ok = false; out.error = String(e && e.stack || e); process.exitCode = 1;
} finally {
  out.finished = new Date().toISOString();
  fs.writeFileSync(path.join(ROOT, 'docs/design/GATES.json'), JSON.stringify(out, null, 2));
  await browser.close();
  console.log(JSON.stringify({ ok: out.ok, error: out.error, G4: out.G4, G5_focus: out.G5.all_focus_visible, G5_viewer: out.G5.plate_viewer_keyboard, G6: out.G6, G7_fail: out.G7.filter(x => !x.ok) }, null, 2));
}