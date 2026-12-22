// Design gate screenshots: every page × 3 viewports × light/dark (G2/G7 evidence).
// Usage: node tests/e2e/run_design_shots.mjs [base_url]
import { createRequire } from 'node:module';
import crypto from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';
const require = createRequire(new URL('../../web/package.json', import.meta.url));
const { chromium } = require('playwright-core');

const BASE = process.argv[2] || 'http://127.0.0.1:8791';
const ROOT = path.resolve(new URL('../..', import.meta.url).pathname);
const OUT = path.join(ROOT, 'docs/screenshots/2026-12-18');
fs.mkdirSync(OUT, { recursive: true });

const VIEWPORTS = [[1440, 950], [1024, 768], [390, 844]];
const THEMES = ['light', 'dark'];
const PAGES = ['wizard', 'run', 'gallery', 'viewer', 'archive', 'tables', 'interactive', 'compat', 'settings'];

const report = { base: BASE, started: new Date().toISOString(), screenshots: [], lcp: {}, notes: [], overflow_x: [], checks: {} };
const browser = await chromium.launch({
  executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  headless: true,
  args: ['--no-sandbox', '--disable-dev-shm-usage'],
});

async function main() {
  const respProj = await fetch(`${BASE}/api/projects`);
  const projects = await respProj.json();
  const runs = projects.runs || [];
  const target = runs.find(r => String(r.name || '').includes('pbmc3k') && r.status === 'succeeded') || runs.find(r => r.status === 'succeeded' && (r.n_figures || 0) > 5);
  if (!target) throw new Error('no succeeded run with figures in workspace: run tests/e2e/run_e2e.mjs first');
  report.run_used = { id: target.id, name: target.name, n_figures: target.n_figures };

  const context = await browser.newContext({ viewport: { width: 1440, height: 950 } });
  const page = await context.newPage();
  const errors = [];
  page.on('pageerror', e => errors.push('pageerror: ' + e.message));
  page.on('console', m => { if (m.type() === 'error') errors.push('console: ' + m.text()); });

  // 移动端（≤520px）：结果页首屏若被页头占满，把标签栏滚到视口顶端，
  // 确保 gallery / archive / tables / interactive 四张截图各自锚定到对应标签页内容，
  // 不会因为都截到同一屏首屏而 md5 相同（G2 第四轮 P2-23 截图脚本缺陷）。
  const focusResultTabs = async () => {
    const vp = page.viewportSize();
    if (!vp || vp.width > 520) return;
    const hasTabs = await page.locator('.tabs').count();
    if (!hasTabs) return;
    await page.locator('.tabs').evaluate((el) => {
      const y = el.getBoundingClientRect().top + window.scrollY;
      window.scrollTo(0, Math.max(0, y - 6));
    });
    await page.waitForTimeout(90);
  };
  const shot = async (name, keepScroll = false) => {
    if (!keepScroll) await page.evaluate(() => window.scrollTo(0, 0));
    await page.waitForTimeout(60);
    const overflow = await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth + 1);
    if (overflow) report.overflow_x.push(name);
    const p = path.join(OUT, name);
    await page.screenshot({ path: p, fullPage: false });
    report.screenshots.push(path.relative(ROOT, p));
  };
  const shotResult = async (name) => {
    await focusResultTabs();
    const vp = page.viewportSize();
    await shot(name, !!vp && vp.width <= 520);
  };
  const gotoTheme = async (theme, width, height, runId = null) => {
    await page.setViewportSize({ width, height });
    await page.goto(runId ? `${BASE}/?run=${runId}` : BASE, { waitUntil: 'networkidle' });
    await page.evaluate((t) => localStorage.setItem('of_theme', t), theme);
    await page.reload({ waitUntil: 'networkidle' });
    await page.waitForSelector('#masthead .local-badge', { timeout: 10000 });
    // 主题切换有 200ms 颜色过渡；等过渡结束再截首屏，避免截到深底半过渡的暗色文字。
    await page.waitForTimeout(350);
  };
  const openResult = async () => {
    await page.goto(`${BASE}/?run=${target.id}`, { waitUntil: 'networkidle' });
    await page.waitForSelector('.gallery-grid .fig-card', { timeout: 30000 });
    await page.waitForTimeout(350);
  };

  for (const theme of THEMES) {
    for (const [w, h] of VIEWPORTS) {
      await gotoTheme(theme, w, h);
      const suffix = `${w}_${theme}`;

      // 1. wizard
      await page.waitForSelector('.mod-card');
      if (theme === 'light' && w === 1440) {
        report.checks.wizard_title_nowrap = await page.locator('.mod-card[data-mod="rnaseq"] .mc-zh .nw').evaluate((el) => getComputedStyle(el).whiteSpace);
        report.checks.wizard_archive_preview = await page.locator('#archive-tree .arch-preview').count();
      }
      await shot(`wizard_${suffix}.png`);

      // 2. result gallery
      await openResult();
      if (theme === 'light') {
        report.checks[`gallery_${w}_plate_below_image`] = await page.evaluate(() => {
          const card = document.querySelector('.gallery-grid .fig-card');
          const img = card?.querySelector('.plate-frame');
          const plate = card?.querySelector('.fc-plate');
          if (!img || !plate) return { ok: false };
          const ir = img.getBoundingClientRect(); const pr = plate.getBoundingClientRect();
          return { ok: pr.top >= ir.bottom - 1, plateTop: Math.round(pr.top), frameBottom: Math.round(ir.bottom) };
        });
      }
      await shotResult(`gallery_${suffix}.png`);

      // measure LCP once (1440 light, after gallery loaded)
      if (theme === 'light' && w === 1440) {
        const lcp = await page.evaluate(() => new Promise((resolve) => {
          let last = 0;
          try {
            new PerformanceObserver((list) => { for (const e of list.getEntries()) last = Math.max(last, e.startTime); }).observe({ type: 'largest-contentful-paint', buffered: true });
          } catch (e) {}
          setTimeout(() => resolve(last), 600);
        }));
        report.lcp['gallery_1440_light_ms'] = Math.round(lcp);
      }

      // 3. plate viewer
      await page.evaluate(() => window.scrollTo(0, 0));
      await page.locator('.gallery-grid .fig-card').first().click();
      await page.waitForSelector('.lightbox img');
      await page.waitForTimeout(300);
      await shot(`viewer_${suffix}.png`);
      await page.click('#close-lightbox');

      // 4. archive browser (expand a numbered folder with figures)
      await page.click('.tab-btn[data-tab="tree"]');
      await page.waitForSelector('.tree-dir');
      const dirs = await page.locator('.tree-dir > summary').all();
      let opened = false;
      for (const d of dirs) {
        const txt = (await d.innerText()).trim();
        if (/^0[5-7]\./.test(txt)) { await d.click(); opened = true; break; }
      }
      if (!opened && dirs.length) await dirs[0].click();
      await page.waitForTimeout(500);
      await shotResult(`archive_${suffix}.png`);

      // 5. tables
      await page.click('.tab-btn[data-tab="tables"]');
      await page.waitForSelector('#table-preview table.data-table tbody tr', { timeout: 20000 });
      await page.waitForTimeout(200);
      if (theme === 'light' && w === 390) {
        report.checks.tables_390_hint = await page.evaluate(() => {
          const h = document.querySelector('.scroll-hint');
          const wrap = document.querySelector('.table-wrap');
          if (!h || !wrap) return { ok: false, reason: 'missing hint/table' };
          const hr = h.getBoundingClientRect();
          const wr = wrap.getBoundingClientRect();
          const cs = getComputedStyle(h);
          return {
            ok: cs.display !== 'none' && h.classList.contains('show') && hr.height > 0 && hr.top >= 0 && hr.bottom <= innerHeight && hr.bottom <= wr.top + 1,
            cls: h.className, display: cs.display,
            hint: { top: Math.round(hr.top), bottom: Math.round(hr.bottom) },
            tableTop: Math.round(wr.top), viewportH: innerHeight,
          };
        });
      }
      await shotResult(`tables_${suffix}.png`);

      // 6. interactive plot
      await page.click('.tab-btn[data-tab="interactive"]');
      await page.waitForSelector('#plot-box .main-svg', { timeout: 30000 }).catch(() => {});
      await page.waitForTimeout(450);
      await shotResult(`interactive_${suffix}.png`);

      // 7. compat
      await page.click('.nav button[data-view="compat"]');
      await page.waitForSelector('.compat-table tbody tr', { timeout: 15000 });
      await page.waitForTimeout(250);
      await shot(`compat_${suffix}.png`);

      // 8. settings
      await page.click('.nav button[data-view="settings"]');
      await page.waitForSelector('.setting-block .kv', { timeout: 15000 });
      await page.waitForTimeout(250);
      await shot(`settings_${suffix}.png`);

      // 9. run page (freeze the run polling so the page stays on the record strip)
      await page.click('.nav button[data-view="wizard"]');
      await page.waitForSelector('.mod-card[data-mod="amplicon"]');
      await page.click('.mod-card[data-mod="amplicon"]');
      await page.waitForSelector('[data-source="builtin"]');
      await page.click('[data-source="builtin"]');
      // Run page is rendered from a synthetic running job (route mock): no real jobs are
      // created, so the showcase workspace is not polluted with cancelled design_shot_run records.
      const fakeId = 'deadbeef';
      const stages = ['[1/5] 导入与格式检查', '[2/5] 多样性分析', '[3/5] 统计检验与差异丰度', '[4/5] 图表与报告', '[5/5] 数值核对与交付包'];
      const fakeJob = {
        id: fakeId, name: 'design_shot_run', modality: 'amplicon', source: 'builtin', status: 'running',
        seconds: 6.4, progress: { stages, stage_index: 3, stage_total: 5, label: stages[3] }, error: null,
      };
      const runPost = async (route) => {
        if (route.request().method() === 'POST') {
          await route.fulfill({ status: 200, contentType: 'application/json', body: JSON.stringify({ ...fakeJob, status: 'queued' }) });
        } else await route.continue();
      };
      const runFake = async (route) => {
        if (route.request().url().endsWith('/logs')) {
          await route.fulfill({ status: 200, contentType: 'application/json', body: JSON.stringify({ lines: ['[1/5] 导入与格式检查', '[2/5] 多样性分析', '[3/5] 统计检验与差异丰度'] }) });
        } else {
          await route.fulfill({ status: 200, contentType: 'application/json', body: JSON.stringify(fakeJob) });
        }
      };
      await page.route('**/api/runs', runPost);
      await page.route(`**/api/runs/${fakeId}**`, runFake);
      await page.fill('[data-opt="name"]', 'design_shot_run');
      await page.click('#run-btn');
      await page.waitForSelector('#stage-list', { timeout: 15000 });
      await page.waitForTimeout(900);
      if (theme === 'light' && w === 1440) {
        report.checks.run_step_matches_active = await page.evaluate(() => {
          const meta = document.querySelector('.run-meta')?.innerText || '';
          const active = document.querySelector('.stage-item.active');
          const label = document.querySelector('#progress-label')?.innerText || '';
          const idx = active ? Number(active.getAttribute('data-stage')) + 1 : -1;
          const name = active?.querySelector('.st-name')?.innerText || '';
          return { ok: idx > 0 && meta.includes(`当前步骤 ${idx}/5`) && label.includes(String(idx).padStart(2, '0')) && label.includes(name) && !name.includes('['), idx, name, label, meta: meta.replace(/\n/g, ' | ') };
        });
      }
      await shot(`run_${suffix}.png`);
      await page.unroute('**/api/runs', runPost);
      await page.unroute(`**/api/runs/${fakeId}**`, runFake);
    }
  }
  // 唯一性自检：任意两张常规截图不允许字节相同（G2 第四轮 P2-23 回归护栏）
  const hashes = {};
  for (const rel of report.screenshots) {
    const h = crypto.createHash('md5').update(fs.readFileSync(path.join(ROOT, rel))).digest('hex');
    (hashes[h] = hashes[h] || []).push(rel);
  }
  report.duplicate_screenshots = Object.values(hashes).filter(v => v.length > 1);
  if (report.duplicate_screenshots.length) throw new Error('duplicate screenshots: ' + JSON.stringify(report.duplicate_screenshots));
  report.browser_errors = errors;
  report.ok = true;
}

try { await main(); } catch (e) { report.ok = false; report.error = String(e && e.stack || e); process.exitCode = 1; }
report.finished = new Date().toISOString();
fs.writeFileSync(path.join(OUT, 'shots_report.json'), JSON.stringify(report, null, 2));
await browser.close();
console.log(JSON.stringify({ ok: report.ok, error: report.error, lcp: report.lcp, shots: report.screenshots.length, errors: report.browser_errors }, null, 2));