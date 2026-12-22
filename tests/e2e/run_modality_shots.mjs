// Modality core-page shots: one representative gate delivery report per modality (6 modalities).
// Real artefacts only — each shot is the top of the report.html produced by a gate run under
// .cache/gate/<dataset>/run1/... (not a mockup). Output:
//   docs/screenshots/2026-12-18/modality_<key>_1440_light.png
//   docs/screenshots/2026-12-18/modality_shots_report.json
// Usage: node tests/e2e/run_modality_shots.mjs
import { createRequire } from 'node:module';
import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
const require = createRequire(new URL('../../web/package.json', import.meta.url));
const { chromium } = require('playwright-core');

const ROOT = path.resolve(new URL('../..', import.meta.url).pathname);
const OUT = path.join(ROOT, 'docs/screenshots/2026-12-18');
fs.mkdirSync(OUT, { recursive: true });

// key, modality label, dataset, report path (relative to repo root)
const TARGETS = [
  { key: 'scrna', modality: 'scRNA-seq', dataset: 'sc_pbmc3k',
    report: '.cache/gate/sc_pbmc3k/run1/delivery/report.html' },
  { key: 'spatial', modality: 'Spatial', dataset: 'sp_mouse_brain',
    report: '.cache/gate/sp_mouse_brain/run1/delivery/report.html' },
  { key: 'rnaseq', modality: 'RNA-seq', dataset: 'rnaseq_o19',
    report: '.cache/gate/rnaseq_o19/run1/project/results/6.Report/report.html' },
  { key: 'amplicon', modality: '16S amplicon', dataset: 'amplicon_dietswap',
    report: '.cache/gate/amplicon_dietswap/run1/delivery/6.Report/report.html' },
  { key: 'metabolomics', modality: 'Metabolomics', dataset: 'metabolomics_nutrimouse',
    report: '.cache/gate/metabolomics_nutrimouse/run1/delivery/6.Report/report.html' },
];

const W = 1440, H = 1400;
const report = { captured_at: new Date().toISOString(), viewport: { width: W, height: H }, shots: [], errors: [] };

const browser = await chromium.launch({
  executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  headless: true,
  args: ['--no-sandbox', '--disable-dev-shm-usage', '--allow-file-access-from-files'],
});

try {
  const context = await browser.newContext({ viewport: { width: W, height: H }, deviceScaleFactor: 1 });
  const page = await context.newPage();
  page.on('pageerror', e => report.errors.push('pageerror: ' + e.message));
  page.on('console', m => { if (m.type() === 'error') report.errors.push('console: ' + m.text()); });

  for (const t of TARGETS) {
    const abs = path.join(ROOT, t.report);
    if (!fs.existsSync(abs)) throw new Error('missing report: ' + t.report);
    await page.goto(pathToFileURL(abs).href, { waitUntil: 'load', timeout: 120000 });
    await page.waitForTimeout(400);
    const title = await page.title();
    const overflow = await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth + 1);
    const file = `modality_${t.key}_1440_light.png`;
    await page.screenshot({ path: path.join(OUT, file), fullPage: false });
    report.shots.push({
      key: t.key, modality: t.modality, dataset: t.dataset, source_report: t.report,
      title, file: 'docs/screenshots/2026-12-18/' + file, overflow_x: overflow,
    });
  }
} finally {
  await browser.close();
}

fs.writeFileSync(path.join(OUT, 'modality_shots_report.json'), JSON.stringify(report, null, 2) + '\n');
console.log(JSON.stringify(report, null, 2));
