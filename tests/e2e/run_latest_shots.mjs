// Early-acceptance shots (UI doctrine §8): refreshed on every homepage/theme change.
// Produces docs/screenshots/LATEST_HOME_desktop.png (1440x900), LATEST_HOME_mobile.png (390x844)
// and LATEST_CORE_desktop.png (1440x900, the plate wall = core deliverable view).
// Usage: node tests/e2e/run_latest_shots.mjs [base_url]
import { createRequire } from 'node:module';
import fs from 'node:fs';
import path from 'node:path';
const require = createRequire(new URL('../../web/package.json', import.meta.url));
const { chromium } = require('playwright-core');

const BASE = process.argv[2] || 'http://127.0.0.1:8791';
const ROOT = path.resolve(new URL('../..', import.meta.url).pathname);
const OUT = path.join(ROOT, 'docs/screenshots');
fs.mkdirSync(OUT, { recursive: true });

const report = { base: BASE, captured_at: new Date().toISOString(), shots: [], notes: [] };

const browser = await chromium.launch({
  executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  headless: true,
  args: ['--no-sandbox', '--disable-dev-shm-usage'],
});

async function main() {
  const resp = await fetch(`${BASE}/api/projects`);
  const projects = await resp.json();
  const runs = projects.runs || [];
  const target = runs.find(r => String(r.name || '').includes('pbmc3k') && r.status === 'succeeded')
    || runs.find(r => r.status === 'succeeded' && (r.n_figures || 0) > 5);
  if (!target) throw new Error('no succeeded run with figures in workspace: run tests/e2e/run_e2e.mjs first');
  report.run_used = { id: target.id, name: target.name, n_figures: target.n_figures };

  const context = await browser.newContext({ viewport: { width: 1440, height: 900 } });
  const page = await context.newPage();
  const errors = [];
  page.on('pageerror', e => errors.push('pageerror: ' + e.message));
  page.on('console', m => { if (m.type() === 'error') errors.push('console: ' + m.text()); });

  const shot = async (name, w, h) => {
    await page.setViewportSize({ width: w, height: h });
    await page.evaluate(() => window.scrollTo(0, 0));
    await page.waitForTimeout(120);
    const p = path.join(OUT, name);
    await page.screenshot({ path: p, fullPage: false });
    report.shots.push({ file: path.relative(ROOT, p), width: w, height: h });
  };

  // light theme for the early-acceptance sheet (matches crosscheck's LATEST_* convention)
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto(BASE, { waitUntil: 'networkidle' });
  await page.evaluate(() => localStorage.setItem('of_theme', 'light'));
  await page.reload({ waitUntil: 'networkidle' });
  await page.waitForSelector('#masthead .local-badge', { timeout: 10000 });
  await page.waitForSelector('.mod-card', { timeout: 10000 });
  await page.waitForTimeout(350);
  await shot('LATEST_HOME_desktop.png', 1440, 900);

  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto(BASE, { waitUntil: 'networkidle' });
  await page.waitForSelector('#masthead .local-badge', { timeout: 10000 });
  await page.waitForSelector('.mod-card', { timeout: 10000 });
  await page.waitForTimeout(350);
  await shot('LATEST_HOME_mobile.png', 390, 844);

  // core page: the plate wall of a finished delivery package
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto(`${BASE}/?run=${target.id}`, { waitUntil: 'networkidle' });
  await page.waitForSelector('.gallery-grid .fig-card', { timeout: 30000 });
  await page.waitForTimeout(500);
  await shot('LATEST_CORE_desktop.png', 1440, 900);

  const overflow = await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth + 1);
  report.overflow_x = overflow;
  report.errors = errors;
  fs.writeFileSync(path.join(OUT, '2026-12-18', 'latest_shots_report.json'),
    JSON.stringify(report, null, 2) + '\n');
  console.log(JSON.stringify(report, null, 2));
}

try {
  await main();
} finally {
  await browser.close();
}
