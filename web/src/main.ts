// OmicsFlow Web 工作台 V2 —— 期刊编辑部 · 图版册
// 设计文档：docs/design/{RESEARCH,BRIEF,WIREFRAMES,TOKENS,ICONS}.md（G1 线审 PASS 后实现）
// @ts-ignore
import Plotly from 'plotly.js-dist-min';
import './fonts.css';
import './tokens.css';
import './style.css';
import { icon } from './icons';
import { esc, $, $$, fmtBytes, toast, confirmDialog, selectMarkup, wireSelects, emptyState, skeletonBlock, errorStrip } from './ui';

type Run = any;
type View = 'wizard' | 'run' | 'result' | 'compat' | 'settings';

// 分类色板（omicsflow_plate 受控分类色板：色盲友好 Okabe–Ito 色系的降饱和暖纸版，≤8 色固定顺序）
const PALETTE = ['#1F5A7A', '#B0452A', '#2E7D63', '#9C5B86', '#B87A22', '#5E93AD', '#A89B3F', '#3F3B35'];
// 深色纸面上把簇色向纸底提亮，保持同一色相家族与足够对比
function blendHex(hex: string, toward: string, t: number): string {
  const p = (h: string) => [0, 2, 4].map(i => parseInt(h.slice(i + 1, i + 3), 16));
  const [r1, g1, b1] = p(hex); const [r2, g2, b2] = p(toward);
  const m = (a: number, b: number) => Math.round(a + (b - a) * t).toString(16).padStart(2, '0');
  return `#${m(r1, r2)}${m(g1, g2)}${m(b1, b2)}`;
}

// 隐私：截图与界面不泄露本机用户名；主目录统一缩写为 ~（原始值仅保留在 title 提示与 API 中）
function homeShort(p: string): string {
  const v = String(p || '');
  return v.replace(/^(?:\/Users|\/home)\/[^/]+/, '~').replace(/^[A-Za-z]:\\Users\\[^\\]+/, '~');
}
// 路径只在斜杠处折行（零宽空格），不在词内断开
function pathHtml(p: string): string { return esc(homeShort(p)).replace(/\//g, '/&#8203;'); }

const S: {
  meta: any; runs: Run[]; view: View; currentRunId: string | null; currentRun: Run | null;
  result: any; resultTab: 'gallery' | 'tree' | 'tables' | 'interactive'; plateFilter: string | null;
  uploadId: string | null; uploadedFiles: string[]; uploadedBytes: number; uploadBusy: boolean;
  detect: any; modality: string; source: string; builtin: string; options: Record<string, any>;
  estimate: any; logs: string[]; pollTimer: any; lang: string; theme: string;
  compat: any; compatFilter: string; settings: any;
  viewer: { list: { f: any; idx: number }[]; pos: number; open: boolean; runId: string | null };
  offline: boolean; archiveExpanded: Record<string, boolean>; treeSelected: string | null; resultLoading: boolean;
  designConfirmed: boolean; prefillKey: string;
} = {
  meta: null, runs: [], view: 'wizard', currentRunId: null, currentRun: null,
  result: null, resultTab: 'gallery', plateFilter: null,
  uploadId: null, uploadedFiles: [], uploadedBytes: 0, uploadBusy: false,
  detect: null, modality: 'scrna', source: 'upload', builtin: '', options: {},
  estimate: null, logs: [], pollTimer: null,
  lang: localStorage.getItem('of_lang') || 'zh',
  theme: localStorage.getItem('of_theme') || (window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light'),
  compat: null, compatFilter: 'all', settings: null,
  viewer: { list: [], pos: 0, open: false, runId: null },
  offline: !navigator.onLine, archiveExpanded: {}, treeSelected: null, resultLoading: false,
  designConfirmed: false, prefillKey: '',
};

const tr = (zh: string, en: string) => (S.lang === 'en' ? en : zh);

function applyTheme() {
  document.documentElement.setAttribute('data-theme', S.theme);
  document.documentElement.setAttribute('lang', S.lang === 'en' ? 'en' : 'zh-CN');
}

async function api(path: string, opts: RequestInit = {}): Promise<any> {
  const res = await fetch(path, opts);
  if (!res.ok) {
    let msg = res.status + ' ' + res.statusText;
    try { const j = await res.json(); msg = j.detail || j.error || msg; } catch (e) {}
    throw new Error(msg);
  }
  return res.json();
}
function fmtTime(iso: string | null): string {
  if (!iso) return '';
  try { const d = new Date(iso); return `${String(d.getMonth() + 1).padStart(2, '0')}-${String(d.getDate()).padStart(2, '0')} ${String(d.getHours()).padStart(2, '0')}:${String(d.getMinutes()).padStart(2, '0')}`; } catch (e) { return iso; }
}
function pad(n: number): string { return String(n).padStart(2, '0'); }
function statusLabel(s: string): string {
  return ({ succeeded: tr('完成', 'completed'), running: tr('运行中', 'running'), failed: tr('失败', 'failed'), queued: tr('排队', 'queued'), cancelled: tr('已中止', 'cancelled') } as any)[s] || s;
}
function statusIcon(s: string): string {
  const m: any = { succeeded: ['check', 'ok'], running: ['refresh', 'run'], failed: ['x', 'bad'], queued: ['clock', 'idle'], cancelled: ['stop', 'idle'] };
  const [n, c] = m[s] || ['clock', 'idle'];
  return `<span class="st-ic ${c}">${icon(n, 13)}</span>`;
}

/* ============================================================
   骨架：masthead / 左栏（导航 + 交付目录树 + 项目档案） / 右栏
   ============================================================ */
function renderSkeleton() {
  $('#app').innerHTML = `
    <header class="masthead" id="masthead"></header>
    <div class="shell">
      <aside class="left-rail" id="left-rail">
        <nav class="nav" id="nav" aria-label="${tr('主导航', 'Primary')}"></nav>
        <section class="rail-block" id="archive-block">
          <p class="rail-label">${tr('交付目录', 'Archive')} <span class="rail-label-en">DELIVERY TREE</span></p>
          <div class="archive-tree" id="archive-tree"></div>
          <div class="archive-hint" aria-hidden="true">${tr('横滑查看更多编号 →', 'Swipe for more folders →')}</div>
        </section>

        <section class="rail-block">
          <p class="rail-label">${tr('项目档案', 'Projects')} <span class="rail-label-en">RUNS</span></p>
          <div class="project-list" id="project-list"></div>
        </section>
      </aside>
      <main class="center-col" id="center" tabindex="-1"></main>
      <aside class="right-rail" id="right-rail"></aside>
    </div>
    <div id="modal-root"></div>`;
  renderMasthead();
  renderNav();
}

function renderMasthead() {
  const head = $('#masthead'); if (!head) return;
  const badge = S.offline
    ? `<span class="local-badge offline" title="${tr('网络已断开：本机工作区仍可浏览', 'Offline: workspace still browsable locally')}">${icon('alert', 13)} ${tr('离线 · 本机工作区仍可浏览', 'Offline · local workspace readable')}</span>`
    : `<span class="local-badge" title="${tr('数据全程留在本机', 'All data stays on this machine')}">${icon('lock', 13)} ${tr('数据全程留在本机 · 127.0.0.1 · 不上传云端', 'All data stays on this machine · 127.0.0.1 · no cloud upload')}</span>`;
  head.innerHTML = `
    <div class="brand">
      <div class="logo">Omics<em>Flow</em></div>
      <div class="brand-sub">
        <span class="tagline">${tr('公开数据集下游分析交付引擎', 'Downstream delivery engine for public datasets')}</span>
        <span class="edition">${tr('专业工作台 · 期刊编辑部版', 'Professional workbench · Journal Editor’s Desk')} · Ed. 2026.12</span>
      </div>
    </div>
    <div class="mast-actions">
      ${badge}
      <button class="icon-btn" id="theme-toggle" type="button" aria-label="${tr('切换深浅主题', 'Toggle light/dark theme')}" title="${tr('切换深浅主题', 'Toggle light/dark theme')}">${icon(S.theme === 'dark' ? 'sun' : 'moon', 16)}</button>
    </div>`;
  $('#theme-toggle')?.addEventListener('click', () => {
    S.theme = S.theme === 'dark' ? 'light' : 'dark';
    localStorage.setItem('of_theme', S.theme); applyTheme(); renderMasthead();
    if (S.view === 'result' && S.resultTab === 'interactive') renderCenter();
    toast(S.theme === 'dark' ? tr('已切换到铅字夜校（深色）', 'Dark theme on') : tr('已切换到纸面（浅色）', 'Light theme on'), 'info');
  });
}

function renderNav() {
  const items: [View, string, string, string][] = [
    ['wizard', 'I', tr('新建交付', 'New delivery'), 'Wizard'],
    ['result', 'II', tr('结果图版墙', 'Plate wall'), 'Plates'],
    ['compat', 'III', tr('与诺禾对照', 'Compare'), 'Ledger'],
    ['settings', 'IV', tr('设置', 'Colophon'), 'Settings'],
  ];
  const nav = $('#nav'); if (!nav) return;
  nav.innerHTML = items.map(([k, num, label, en]) =>
    `<button type="button" data-view="${k}" class="nav-item ${S.view === k ? 'active' : ''}">
      <span class="nav-num">${num}</span><span class="nav-label">${esc(label)}</span><span class="nav-en">${esc(en)}</span></button>`).join('');
  nav.querySelectorAll('button').forEach(b => b.addEventListener('click', () => {
    const v = b.getAttribute('data-view') as View;
    if (v === 'result') {
      if (!S.currentRunId && S.runs.length) { openRun(S.runs[0].id); return; }
      if (S.currentRunId && (!S.result || S.result.run?.id !== S.currentRunId)) { openRun(S.currentRunId); return; }
    }
    S.view = v; renderNav(); renderCenter(); renderRails();
    if (v === 'compat') loadCompat();
    if (v === 'settings') loadSettings();
  }));
}

function renderRails() {
  renderArchiveTree();
  const pl = $('#project-list');
  if (pl) {
    if (!S.runs.length) pl.innerHTML = `<div class="empty-list">${tr('还没有交付记录。从「新建交付」开始。', 'No deliveries yet. Start from “New delivery”.')}</div>`;
    else pl.innerHTML = S.runs.map(r => `
      <button type="button" class="project-item ${r.id === S.currentRunId ? 'active' : ''}" data-run="${r.id}">
        <div class="pi-top"><span class="pi-name" title="${esc(r.name)}">${esc(r.name)}</span><span class="mod-badge ${esc(r.modality)}">${esc(r.modality)}</span></div>
        <div class="pi-meta">${statusIcon(r.status)}<span>${statusLabel(r.status)}</span><span class="pi-dot">·</span><span>${fmtTime(r.created_at)}</span>${r.n_figures ? `<span class="pi-dot">·</span><span>${r.n_figures} ${tr('图', 'fig')}</span>` : ''}</div>
      </button>`).join('');
    pl.querySelectorAll('.project-item').forEach(b => b.addEventListener('click', () => openRun(b.getAttribute('data-run')!)));
  }
  const rr = $('#right-rail');
  if (rr) {
    const recent = S.runs.slice(0, 6);
    const ws = homeShort(S.settings?.workspace || '') || tr('本机工作区', 'local workspace');
    // settings 中心的「环境自检」已列路径与绑定信息，右栏不再重复静态说明。
    const railNotes = S.view === 'settings' ? '' : `
      <section class="rail-card">
        <p class="rail-label">${tr('工作方式', 'Method')}</p>
        <p class="small">${tr('所有分析由本机 omicsflow CLI 子进程执行；网页只做任务排队、日志与交付包浏览，不在浏览器或后端重写分析逻辑。', 'All analyses run as local omicsflow CLI subprocesses; the page only queues jobs, streams logs and browses the delivery.')}</p>
      </section>
      <section class="rail-card">
        <p class="rail-label">${tr('本地路径', 'Local path')}</p>
        <p class="small mono rail-path" title="${esc(S.settings?.workspace || '')}">${pathHtml(ws)}</p>
        <p class="small">${tr('页面与 API 仅绑定 127.0.0.1；不上传云端、不读取未选择目录。', 'Page and API bind to 127.0.0.1 only; nothing is uploaded.')}</p>
      </section>
      <section class="rail-card">
        <p class="rail-label">${tr('如何阅读', 'How to read')}</p>
        <p class="small">${tr('先看核对条（数值核对 / 参考实现 / MD5），再看图版与图注；探索性分析均在图注中标明。', 'Read the proof strip first (numeric check / reference / MD5), then plates and captions; exploratory steps are flagged in captions.')}</p>
      </section>`;
    rr.innerHTML = `
      <section class="rail-card">
        <p class="rail-label">${tr('运行档案', 'History')} <span class="rail-label-en">RUN LOG</span></p>
        ${recent.length ? recent.map(r => `<button type="button" class="rail-run" data-run="${r.id}" title="${esc(r.name)}">${statusIcon(r.status)}<span class="rr-name">${esc(r.name)}</span><span class="rr-time">${fmtTime(r.created_at)}</span></button>`).join('') : `<div class="empty-list">${tr('暂无历史', 'No history')}</div>`}
      </section>${railNotes}`;
    rr.querySelectorAll('.rail-run').forEach(b => b.addEventListener('click', () => openRun(b.getAttribute('data-run')!)));
  }
}

/* ---------- 左栏 · 诺禾式编号交付目录树（选中即展开图集） ---------- */
// 图版归属编号卷：优先按 path 前缀；scrna/spatial 的图在 figures/ 下，按 manifest.type 归卷
const TYPE_DIR: Record<string, string> = {
  qc: '02.QC', hvg: '03.Normalization_HVG', integration: '04.Integration',
  pca: '05.DimReduction_Clustering', clustering: '05.DimReduction_Clustering',
  umap: '05.DimReduction_Clustering', marker: '06.MarkerGenes', markers: '06.MarkerGenes',
  annotation: '07.CellAnnotation', de: '08.DifferentialExpression', differential: '08.DifferentialExpression',
  composition: '09.Composition', enrichment: '10.Enrichment',
  trajectory: '11.Trajectory', paga: '11.Trajectory', pseudotime: '11.Trajectory',
  ccc: '12.CellCellCommunication',
};
function volumeOf(f: any): string | null {
  const p = String(f.path || '');
  const top = p.split('/')[0];
  if (/^\d/.test(top)) return top;
  return TYPE_DIR[String(f.type || '')] || null;
}
function inVolume(f: any, name: string): boolean { return volumeOf(f) === name || String(f.path || '').startsWith(name + '/'); }

/* ---------- 交付计划（编号目录 / 分析项 / 默认深度分析族） ---------- */
type PlanItem = { dir: string; zh: string; en: string };
function deliveryPlan(mod: string): PlanItem[] {
  const scrub = (rows: [string, string, string][]): PlanItem[] => rows.map(([dir, zh, en]) => ({ dir, zh, en }));
  if (mod === 'scrna') return scrub([
    ['01.RawData', '读入与格式检查', 'Import & format check'],
    ['02.QC', '细胞与基因质控 / 双细胞', 'Cell & gene QC / doublets'],
    ['03.Normalization_HVG', '标准化与高变基因', 'Normalization & HVG'],
    ['04.Integration', '批次整合', 'Batch integration'],
    ['05.DimReduction_Clustering', '降维与聚类', 'Dim reduction & clustering'],
    ['06.MarkerGenes', '标志基因点图与热图', 'Marker genes & dot plots'],
    ['07.CellAnnotation', '细胞注释与置信度', 'Cell annotation & confidence'],
    ['08.DifferentialExpression', '伪批量差异表达', 'Pseudobulk differential expression'],
    ['09.Composition', '细胞组成变化', 'Cell composition'],
    ['10.Enrichment', '富集与通路', 'Enrichment & pathways'],
    ['11.Trajectory', '轨迹 / PAGA', 'Trajectory / PAGA'],
    ['12.CellCellCommunication', '细胞通讯（探索性）', 'Cell–cell communication (exploratory)'],
    ['98.SupFile', '核对表与清单', 'Verification & manifests'],
    ['99.Report', '双语 HTML 报告', 'Bilingual HTML report'],
  ]);
  if (mod === 'spatial') return scrub([
    ['01.RawData', '读入与格式检查', 'Import & format check'],
    ['02.QC', 'spot 质控与标准化', 'Spot QC & normalization'],
    ['03.Normalization', '表达标准化', 'Normalization'],
    ['04.Clustering_SpatialDomains', '空间域聚类', 'Spatial domains'],
    ['05.SpatiallyVariableGenes', '空间可变基因', 'Spatially variable genes'],
    ['06.Neighborhood_CoOccurrence', '邻域共现', 'Neighborhood co-occurrence'],
    ['07.Markers_Overlay', 'marker 与空间叠加', 'Markers & spatial overlay'],
    ['08.LigandReceptor', '配体受体（探索性）', 'Ligand–receptor (exploratory)'],
    ['09.Deconvolution', '去卷积（有参考时）', 'Deconvolution (with reference)'],
    ['98.SupFile', '核对表与清单', 'Verification & manifests'],
    ['99.Report', '双语 HTML 报告', 'Bilingual HTML report'],
  ]);
  if (mod === 'rnaseq') return scrub([
    ['0.SupFile', '核对表与清单', 'Verification & manifests'],
    ['1.QC', '样本 QC 与过滤', 'Sample QC & filtering'],
    ['2.Mapping', '参考一致性 / 映射信息', 'Reference & mapping info'],
    ['3.Quant', '定量矩阵汇总', 'Quantification summary'],
    ['4.Differential', '差异表达（Wald + BH）', 'Differential expression (Wald + BH)'],
    ['5.Enrichment', '基因集富集（GO / Reactome / WikiPathways / Hallmark）', 'Gene-set enrichment (GO / Reactome / WikiPathways / Hallmark)'],
    ['6.Report', '双语 HTML 报告', 'Bilingual HTML report'],
  ]);
  if (mod === 'amplicon' || mod === 'metabolomics') {
    const what = mod === 'amplicon' ? tr('16S 菌群', '16S community') : tr('代谢组', 'Metabolomics');
    return scrub([
      ['0.SupFile', '核对表与清单', 'Verification & manifests'],
      ['1.QC', '质控与过滤', 'QC & filtering'],
      ['2.Mapping', '特征 / 映射信息', 'Feature / mapping info'],
      ['3.Quant', '丰度矩阵汇总', 'Abundance summary'],
      ['4.Differential', `${what} 差异分析`, `${what} differential analysis`],
      ['5.Enrichment', '富集与通路', 'Enrichment & pathways'],
      ['6.Report', '双语 HTML 报告', 'Bilingual HTML report'],
    ]);
  }
  return scrub([['6.Report', '交付报告', 'Delivery report']]);
}
function deepAnalysisFamily(): { on: [string, string][]; off: [string, string][] } {
  return {
    on: [
      [tr('质控与差异', 'QC & differential'), tr('质控 / 差异表达', 'QC / differential expression')],
      [tr('富集', 'Enrichment'), tr('GO 三分类 + Reactome + WikiPathways + Hallmark', 'GO CC/MF/BP + Reactome + WikiPathways + Hallmark')],
      [tr('WGCNA', 'WGCNA'), tr('共表达网络与模块', 'Co-expression network & modules')],
      [tr('通路活性', 'Pathway activity'), tr('通路级活性评分', 'Pathway-level activity scoring')],
      [tr('TF 活性', 'TF activity'), tr('转录因子活性推断', 'Transcription-factor activity')],
      [tr('免疫', 'Immune'), tr('免疫浸润与微环境', 'Immune infiltration / context')],
      [tr('临床', 'Clinical'), tr('临床变量关联（非诊断）', 'Clinical associations (not diagnostic)')],
      [tr('机器学习', 'Machine learning'), tr('特征筛选与预测模型', 'Feature selection & models')],
      [tr('整合', 'Integration'), tr('多组学 / 多模态整合', 'Multi-omics / multi-modal integration')],
    ],
    off: [
      [tr('KEGG 通路', 'KEGG pathways'), tr('许可证受限，默认关闭', 'license-restricted, off by default')],
      [tr('CIBERSORT 免疫解卷积', 'CIBERSORT deconvolution'), tr('默认关闭，不自动下载依赖', 'off by default, no auto-download')],
    ],
  };
}

/* ---------- 自动设计推断（前端启发式；仅用 /api/detect 返回的列名，不读取单元格取值） ---------- */
type DesignInfer = {
  sourceZh: string; sourceEn: string; hasTable: boolean; columns: string[];
  groupCol: string; sampleCol: string; batchCol: string; reference: string; target: string;
  contrasts: string[];
  basis: { group: [string, string]; sample: [string, string]; batch: [string, string]; levels: [string, string]; contrasts: [string, string] };
};
function detectColumns(): string[] {
  const d = S.detect?.details || {};
  const out: string[] = [];
  const add = (arr: any) => { if (Array.isArray(arr)) arr.forEach((c) => { const s = String(c ?? '').trim(); if (s && !out.includes(s)) out.push(s); }); };
  if (d.columns && typeof d.columns === 'object') add(Object.keys(d.columns));
  if (d.headers && typeof d.headers === 'object') Object.values(d.headers).forEach((v) => add(v));
  if (d.samplesheet && d.headers?.[d.samplesheet]) add(d.headers[d.samplesheet]);
  if (d.observations && d.headers?.[d.observations]) add(d.headers[d.observations]);
  return out;
}
function pickColumn(cols: string[], patterns: RegExp[]): string {
  for (const re of patterns) {
    const hit = cols.find((c) => re.test(c));
    if (hit) return hit;
  }
  return '';
}
function guessLevels(groupCol: string): { reference: string; target: string; zh: string; en: string } {
  if (/treatment|drug|stim|dose|exposure/i.test(groupCol)) return { reference: 'control', target: 'treated', zh: '按列名约定推断（低置信，未读取取值）', en: 'name-convention guess (low confidence; values not read)' };
  if (/disease|status|case|condition/i.test(groupCol)) return { reference: 'control', target: 'case', zh: '按列名约定推断（低置信，未读取取值）', en: 'name-convention guess (low confidence; values not read)' };
  if (/genotype/i.test(groupCol)) return { reference: 'wildtype', target: 'mutant', zh: '按列名约定推断（低置信，未读取取值）', en: 'name-convention guess (low confidence; values not read)' };
  if (/sex|gender/i.test(groupCol)) return { reference: 'female', target: 'male', zh: '按列名约定推断（低置信，未读取取值）', en: 'name-convention guess (low confidence; values not read)' };
  if (/time|stage/i.test(groupCol)) return { reference: 'baseline', target: 'late', zh: '按列名约定推断（低置信，未读取取值）', en: 'name-convention guess (low confidence; values not read)' };
  return { reference: 'control', target: 'treated', zh: '默认命名约定（低置信，未读取取值；请按样本表修改）', en: 'default naming guess (low confidence; values not read; edit per sample sheet)' };
}
function inferDesign(ignoreOptions = false): DesignInfer {
  const builtin = S.source === 'builtin';
  const cols = builtin ? [] : detectColumns();
  const hasTable = cols.length > 0;
  let groupCol = '', sampleCol = '', batchCol = '', reference = '', target = '';
  let sourceZh = tr('未检测到可用的样本表列', 'no sample-table columns detected');
  let sourceEn = 'no sample-table columns detected';
  let basis: DesignInfer['basis'] = {
    group: ['尚未上传样本表或表头未返回', 'sample sheet not uploaded or headers unavailable'],
    sample: ['尚未上传样本表或表头未返回', 'sample sheet not uploaded or headers unavailable'],
    batch: ['尚未上传样本表或表头未返回', 'sample sheet not uploaded or headers unavailable'],
    levels: ['尚未读取样本表元数据列', 'sample-table metadata not read yet'],
    contrasts: ['需先确定分组列与参考/目标水平', 'needs group column and reference/target levels'],
  };
  if (builtin) {
    sourceZh = tr('内置公开示例预设（非真实数据校验）', 'built-in public demo preset (not data validation)');
    sourceEn = 'built-in public demo preset (not data validation)';
    if (S.modality === 'rnaseq') {
      groupCol = 'treatment'; sampleCol = 'sample'; reference = 'mCherry'; target = 'hND6';
      basis = {
        group: ['内置 SRP254919 小鼠示例的分组列（treatment）', 'treatment column of the built-in SRP254919 mouse demo'],
        sample: ['内置公开示例样本表默认列', 'default sample column in built-in demo'],
        batch: ['内置示例无批次列', 'no batch column in built-in demo'],
        levels: ['内置示例分组为 mCherry（对照）/ hND6（处理），各 3 个样本', 'built-in demo groups: mCherry (control) / hND6 (treated), 3 samples each'],
        contrasts: ['按内置示例生成 hND6 vs mCherry', 'hND6 vs mCherry from demo groups'],
      };
    } else if (S.modality === 'amplicon') {
      groupCol = 'group'; sampleCol = 'sample'; reference = 'AFR'; target = 'AAM';
      basis = {
        group: ['内置 dietswap 示例的分组列预设', 'preset for built-in dietswap demo'],
        sample: ['内置公开示例样本表默认列', 'default sample column in built-in demo'],
        batch: ['内置示例无批次列', 'no batch column in built-in demo'],
        levels: ['内置示例已知分组为 AFR / AAM', 'built-in demo groups are AFR / AAM'],
        contrasts: ['按内置示例分组生成 AAM vs AFR', 'AAM vs AFR from demo groups'],
      };
    } else {
      basis = {
        group: ['内置空间/单细胞示例无可用的样本分组表', 'built-in spatial/scRNA demo has no sample group table'],
        sample: ['未提供样本表', 'no sample sheet'],
        batch: ['未提供批次列', 'no batch column'],
        levels: ['未推断参考/目标水平', 'no reference/target inferred'],
        contrasts: ['默认仅聚类 / 注释，不生成组间对比', 'clustering / annotation only; no group contrast'],
      };
    }
  } else if (hasTable) {
    sourceZh = tr('上传文件表头（/api/detect 返回的列名）', 'uploaded headers (column names from /api/detect)');
    sourceEn = 'uploaded headers (column names from /api/detect)';
    const groupPatterns = [/^(group|condition|treatment|trt|status|disease|class|genotype|phenotype|arm|cohort)$/i, /group|condition|treatment|trt|disease|status|genotype|phenotype/i];
    const samplePatterns = [/^(sample|sampleid|sample_id|sample_name|library|barcode|well|subject|patient|donor|replicate)$/i, /sample|subject|patient|donor|library|barcode|replicate/i];
    const batchPatterns = [/^(batch|plate|lane|run|seq_run|center|site|pool)$/i, /batch|plate|lane|seq_run|center|site|pool/i];
    const skip = (c: string) => /^(feature_id|taxa|taxon|otu|metabolite|gene|gene_id)$/i.test(c);
    const colsForPick = cols.filter((c) => !skip(c));
    groupCol = pickColumn(colsForPick.filter((c) => !samplePatterns[0].test(c) && !batchPatterns[0].test(c)), groupPatterns);
    sampleCol = pickColumn(colsForPick, samplePatterns);
    batchCol = pickColumn(colsForPick, batchPatterns);
    if (groupCol) {
      const lv = guessLevels(groupCol);
      reference = (ignoreOptions ? '' : S.options.reference) || lv.reference;
      target = (ignoreOptions ? '' : S.options.target) || lv.target;
      basis = {
        group: [`样本表表头匹配分组类列名：${groupCol}`, `sample-sheet header matches group-like column: ${groupCol}`],
        sample: [sampleCol ? `样本表表头匹配样本列：${sampleCol}` : '表头中未发现 sample / subject 类列', sampleCol ? `header matches sample column: ${sampleCol}` : 'no sample/subject-like column found'],
        batch: [batchCol ? `样本表表头匹配批次列：${batchCol}` : '表头中未发现 batch / plate 类列', batchCol ? `header matches batch column: ${batchCol}` : 'no batch/plate-like column found'],
        levels: [lv.zh, lv.en],
        contrasts: [`按推断水平生成 ${target} vs ${reference}（仅为约定推断）`, `inferred ${target} vs ${reference} by convention only`],
      };
    } else {
      basis = {
        group: ['表头中未发现 group / condition / treatment 类列；请手动选择或在下方填写', 'no group/condition/treatment-like column in headers; pick or type below'],
        sample: [sampleCol ? `样本表表头匹配样本列：${sampleCol}` : '表头中未发现 sample / subject 类列', sampleCol ? `header matches sample column: ${sampleCol}` : 'no sample/subject-like column found'],
        batch: [batchCol ? `样本表表头匹配批次列：${batchCol}` : '表头中未发现 batch / plate 类列', batchCol ? `header matches batch column: ${batchCol}` : 'no batch/plate-like column found'],
        levels: ['未推断出分组列，参考/目标水平待填写', 'no group column inferred; reference/target TBD'],
        contrasts: ['未推断出对比；可在参数区补充分组列后重试', 'no contrast inferred; add a group column then retry'],
      };
    }
  }
  const finalRef = (ignoreOptions ? '' : S.options.reference) || reference;
  const finalTarget = (ignoreOptions ? '' : S.options.target) || target;
  const finalGroup = (ignoreOptions ? '' : S.options.group_column) || groupCol;
  const finalSample = (ignoreOptions ? '' : S.options.sample_column) || sampleCol;
  const finalBatch = (ignoreOptions ? '' : S.options.batch_column) || batchCol;
  const contrasts = finalRef && finalTarget ? [`${finalTarget} vs ${finalRef}`] : (finalGroup ? [tr('待确认（需填写参考/目标水平）', 'TBD (set reference/target)')] : [tr('未推断到对比', 'no contrast inferred')]);
  return {
    sourceZh, sourceEn, hasTable, columns: cols,
    groupCol: finalGroup, sampleCol: finalSample, batchCol: finalBatch,
    reference: finalRef, target: finalTarget, contrasts, basis,
  };
}
function prefillInference(force = false): DesignInfer {
  const inf = inferDesign();
  const key = `${S.modality}|${S.source}|${S.uploadId || ''}|${S.builtin || ''}|${S.detect ? JSON.stringify(S.detect.details?.columns || {}) : ''}`;
  if (!force && S.prefillKey === key) return inf;
  S.prefillKey = key;
  S.designConfirmed = false;
  const defs = modalityOptions(S.modality).map((o) => o.key);
  const map: Record<string, string> = {
    group_column: inf.groupCol, sample_column: inf.sampleCol, batch_column: inf.batchCol,
    reference: inf.reference, target: inf.target,
  };
  for (const [k, v] of Object.entries(map)) {
    if (v && defs.includes(k) && !S.options[k]) S.options[k] = v;
  }
  return inferDesign();
}

function renderArchiveTree() {
  const host = $('#archive-tree'); if (!host) return;
  const tree = S.result?.tree || [];
  if (!tree.length) {
    if (S.view === 'wizard') {
      const plan = deliveryPlan(S.modality);
      host.innerHTML = `
        <div class="arch-preview-note">${tr('预生成编号目录 · 运行后展开为可点击目录树', 'Planned numbered folders · clickable after a run')}</div>
        ${plan.map((p) => `<div class="arch-item arch-preview" title="${esc(tr(p.zh, p.en))}"><span class="arch-chev">${icon('chevron-right', 12)}</span><span class="arch-name">${esc(p.dir)}</span></div>`).join('')}`;
      return;
    }
    host.innerHTML = `<div class="empty-list">${tr('完成一次运行后，编号目录会常驻在这里。', 'Numbered folders appear here after a run.')}</div>`;
    return;
  }
  const dirs = tree.filter((n: any) => n.type === 'dir');
  const numbered = dirs.filter((n: any) => /^\d/.test(n.name));
  const others = dirs.filter((n: any) => !/^\d/.test(n.name));
  const figs: any[] = S.result?.figures || [];
  const countIn = (name: string) => figs.filter(f => inVolume(f, name)).length;
  const inResult = S.view === 'result';
  const item = (n: any) => {
    const active = inResult && S.plateFilter === n.name;
    const cnt = countIn(n.name);
    const kids = (n.children || []).filter((c: any) => c.type === 'dir');
    return `<button type="button" class="arch-item ${active ? 'active' : ''}" data-arch="${esc(n.name)}">
        <span class="arch-chev">${icon(active ? 'chevron-down' : 'chevron-right', 12)}</span>
        <span class="arch-name">${esc(n.name)}</span>
        ${cnt ? `<span class="arch-cnt">${cnt}</span>` : ''}
      </button>
      ${active && kids.length ? `<div class="arch-kids">${kids.map((k: any) => `<span class="arch-kid">${esc(k.name)}/</span>`).join('')}</div>` : ''}`;
  };
  host.innerHTML = `
    <button type="button" class="arch-item arch-all ${inResult && !S.plateFilter ? 'active' : ''}" data-arch="">
      <span class="arch-chev">${icon('layers', 12)}</span><span class="arch-name">${tr('全部图版', 'All plates')}</span><span class="arch-cnt">${figs.length}</span>
    </button>
    ${numbered.map(item).join('')}
    ${others.length ? `<div class="arch-sub">${tr('其他目录', 'Other')}</div>${others.map((n: any) => {
      const active = inResult && S.plateFilter === n.name;
      return `<button type="button" class="arch-item ${active ? 'active' : ''}" data-arch="${esc(n.name)}"><span class="arch-chev">${icon('chevron-right', 12)}</span><span class="arch-name">${esc(n.name)}/</span></button>`;
    }).join('')}` : ''}`;
  host.querySelectorAll('button.arch-item').forEach(b => b.addEventListener('click', () => {
    const name = b.getAttribute('data-arch') || '';
    S.plateFilter = name || null;
    S.resultTab = 'gallery';
    if (S.view !== 'result') S.view = 'result';
    S.treeSelected = name || null;
    renderNav(); renderCenter(); renderRails();
    if (name) toast(tr(`已展开卷 ${name}：${countIn(name)} 张图版`, `Opened ${name}: ${countIn(name)} plates`), 'info');
  }));
}

function footNote(): string {
  return `<footer class="colophon-foot">
    <span><strong>${tr('本机路径', 'Local')}</strong> <span class="mono" title="${esc(S.settings?.workspace || '')}">${esc(homeShort(S.settings?.workspace || '') || tr('本机工作区', 'local workspace'))}</span></span>
    <span><strong>${tr('如何阅读', 'How to read')}</strong> ${tr('先看核对条，再看图版与图注。', 'Proof strip first, then plates.')}</span>
  </footer>`;
}

function renderCenter() {
  const c = $('#center'); if (!c) return;
  if (S.view !== 'result') delete c.dataset.tab;
  document.getElementById('left-rail')?.classList.toggle('hide-archive',
    S.view === 'compat' || S.view === 'settings' || (S.view === 'result' && S.resultTab === 'tree'));
  if (S.view === 'wizard') renderWizard(c);
  else if (S.view === 'run') renderRunView(c);
  else if (S.view === 'result') renderResult(c);
  else if (S.view === 'compat') renderCompat(c);
  else if (S.view === 'settings') renderSettings(c);
  c.insertAdjacentHTML('beforeend', footNote());
}

/* ============================================================
   P1 向导长卷（原型① 向导长卷）
   ============================================================ */
type OptDef = { key: string; label: string; type: 'text' | 'number' | 'select' | 'checkbox'; options?: [string, string][]; placeholder?: string; hint?: string };

function modalityOptions(mod: string): OptDef[] {
  const common: OptDef[] = [
    { key: 'name', label: tr('项目名称', 'Project name'), type: 'text', placeholder: tr('例如 pbmc3k_demo', 'e.g. pbmc3k_demo') },
  ];
  if (mod === 'scrna') return [
    ...common,
    { key: 'subsample', label: tr('抽样细胞数（可选）', 'Subsample cells (optional)'), type: 'number', placeholder: tr('例如 700；留空用全部', 'e.g. 700; empty = all') },
    { key: 'organism', label: tr('物种', 'Organism'), type: 'select', options: [['human', 'human（人）'], ['mouse', 'mouse（小鼠）']] },
    { key: 'group_column', label: tr('分组列（可选）', 'Group column (optional)'), type: 'text', placeholder: tr('如 group；没有则只做聚类/注释', 'e.g. group') },
    { key: 'sample_column', label: tr('样本列（可选）', 'Sample column (optional)'), type: 'text', placeholder: tr('如 sample；伪批量必需', 'e.g. sample; required for pseudobulk') },
    { key: 'batch_column', label: tr('批次列（可选）', 'Batch column (optional)'), type: 'text', placeholder: 'batch' },
    { key: 'reference', label: tr('对照组水平（可选）', 'Reference level (optional)'), type: 'text', placeholder: 'ctrl' },
    { key: 'target', label: tr('目标组水平（可选）', 'Target level (optional)'), type: 'text', placeholder: 'stim' },
    { key: 'seed', label: tr('随机种子', 'Random seed'), type: 'number', placeholder: '123' },
    { key: 'no_enrichment', label: tr('跳过富集分析', 'Skip enrichment'), type: 'checkbox' },
  ];
  if (mod === 'spatial') return [
    ...common,
    { key: 'n_clusters', label: tr('空间域数 K', 'Spatial domains K'), type: 'number', placeholder: tr('Visium 默认 7', 'default 7') },
    { key: 'cluster_key', label: tr('已有簇列（可选）', 'Existing cluster column (optional)'), type: 'text', placeholder: 'cluster' },
    { key: 'subsample', label: tr('抽样 spot 数（可选）', 'Subsample spots (optional)'), type: 'number', placeholder: tr('留空用全部', 'empty = all') },
  ];
  if (mod === 'rnaseq') return [
    ...common,
    { key: 'group_column', label: tr('分组列（可选，默认自动）', 'Group column (optional)'), type: 'text', placeholder: 'group' },
    { key: 'sample_column', label: tr('样本列（可选，默认自动）', 'Sample column (optional)'), type: 'text', placeholder: 'sample' },
    { key: 'reference', label: tr('对照组水平（可选）', 'Reference level (optional)'), type: 'text', placeholder: 'mCherry / Control' },
    { key: 'target', label: tr('目标组水平（可选）', 'Target level (optional)'), type: 'text', placeholder: 'hND6 / Treated' },
  ];
  if (mod === 'amplicon') return [
    ...common,
    { key: 'group_column', label: tr('分组列', 'Group column'), type: 'text', placeholder: 'group' },
    { key: 'reference', label: tr('对照组水平', 'Reference level'), type: 'text', placeholder: 'AFR' },
    { key: 'target', label: tr('目标组水平', 'Target level'), type: 'text', placeholder: 'AAM' },
    { key: 'skip_da', label: tr('跳过 R 差异丰度（快速预览）', 'Skip R differential abundance (fast preview)'), type: 'checkbox' },
  ];
  return common;
}

function noBreakText(s: any): string {
  return esc(s).replace(/RNA-seq/g, '<span class="nw">RNA-seq</span>').replace(/CIBERSORT/g, '<span class="nw">CIBERSORT</span>');
}
function fieldHtml(o: OptDef): string {
  const val = S.options[o.key] ?? '';
  if (o.type === 'select') {
    const opts = o.options || [['human', 'human']];
    const cur = String(S.options[o.key] ?? opts[0][0]);
    return `<div class="field"><label>${esc(o.label)}</label>${selectMarkup(o.key, opts, cur)}</div>`;
  }
  if (o.type === 'checkbox') {
    return `<div class="field field-check"><label class="of-check">
      <input type="checkbox" class="visually-hidden" data-opt="${o.key}" ${S.options[o.key] ? 'checked' : ''}/>
      <span class="of-check-box">${icon('check', 13)}</span><span class="of-check-label">${esc(o.label)}</span></label></div>`;
  }
  if (o.type === 'number') {
    return `<div class="field"><label>${esc(o.label)}</label>
      <div class="of-num">
        <input type="text" inputmode="numeric" data-opt="${o.key}" data-type="number" value="${esc(val)}" placeholder="${esc(o.placeholder || '')}" autocomplete="off"/>
        <span class="of-num-btns"><button type="button" class="num-btn" data-step="1" aria-label="${tr('增加', 'Increment')}">+</button><button type="button" class="num-btn" data-step="-1" aria-label="${tr('减少', 'Decrement')}">−</button></span>
      </div>
      <div class="field-error" data-err="${o.key}" hidden>${tr('需为非负整数', 'Must be a non-negative integer')}</div></div>`;
  }
  return `<div class="field"><label>${esc(o.label)}</label>
    <input type="text" class="of-input" data-opt="${o.key}" value="${esc(val)}" placeholder="${esc(o.placeholder || '')}" autocomplete="off"/>${o.hint ? `<div class="field-hint">${esc(o.hint)}</div>` : ''}</div>`;
}

function designStampSpec(inf: DesignInfer): { cls: string; ic: string; text: string } {
  if (S.designConfirmed) return { cls: 'yes', ic: 'check', text: tr('已确认 · 可按当前设计运行', 'Confirmed · ready to run') };
  if (inf.groupCol) return { cls: 'warn', ic: 'alert', text: tr('待确认 · 请核对推断', 'Needs confirmation') };
  if (S.modality === 'rnaseq' || S.modality === 'amplicon') return { cls: 'warn', ic: 'alert', text: tr('需人工填写分组列', 'Manual group column needed') };
  return { cls: '', ic: 'info', text: tr('未检测到样本表 · 按默认设计', 'No sample table · default design') };
}
function designInferHtml(inf: DesignInfer): string {
  const val = (v: string) => v ? `<span class="mono di-v">${esc(v)}</span>` : `<span class="muted">— ${tr('待填写', 'TBD')}</span>`;
  const why = (b: [string, string]) => `<span class="di-why">${esc(tr(b[0], b[1]))}</span>`;
  const row = (label: string, valueHtml: string, basis: [string, string]) =>
    `<div class="di-row"><dt>${esc(label)}</dt><dd>${valueHtml}${why(basis)}</dd></div>`;
  const contrastHtml = inf.contrasts.map((c) => {
    const tbd = /^待确认/.test(c) || /^TBD/.test(c) || /^未推断/.test(c) || /^no contrast/i.test(c);
    return tbd ? `<span class="muted small">${esc(c)}</span>` : `<span class="stamp">${esc(c)}</span>`;
  }).join(' ');
  const st = designStampSpec(inf);
  return `
    <div class="design-infer" id="design-infer">
      <div class="di-head">
        <div>
          <p class="micro-label">${tr('自动设计推断确认', 'Design inference')} <span class="rail-label-en">DESIGN INFERENCE</span></p>
          <div class="small di-source">${tr('推断来源', 'Source')}：${esc(S.lang === 'en' ? inf.sourceEn : inf.sourceZh)}</div>
        </div>
        <span class="stamp ${st.cls}" id="design-stamp">${icon(st.ic, 12)} ${esc(st.text)}</span>
      </div>
      <dl class="di-grid">
        ${row(tr('分组列', 'Group column'), val(inf.groupCol), inf.basis.group)}
        ${row(tr('样本列', 'Sample column'), val(inf.sampleCol), inf.basis.sample)}
        ${row(tr('批次列', 'Batch column'), val(inf.batchCol), inf.basis.batch)}
        ${row(tr('参考 / 目标水平', 'Reference / target'), inf.reference || inf.target ? `${val(inf.reference)} → ${val(inf.target)}` : val(''), inf.basis.levels)}
        ${row(tr('对比列表', 'Contrasts'), contrastHtml, inf.basis.contrasts)}
      </dl>
      <div class="strip info di-note">${icon('info', 15)}<div><strong>${tr('仅启发式推断，尚未校验真实数据', 'Heuristic inference only — not a validation of the real data')}</strong><div class="strip-detail">${tr('推断依据为 /api/detect 返回的表头列名与内置示例预设，未读取单元格取值；请核对、修改后再运行。', 'Basis: column names returned by /api/detect and built-in presets; cell values were not read. Review or edit before running.')}</div></div></div>
      <div class="di-actions">
        <button type="button" class="btn secondary sm" id="apply-infer-btn">${icon('check', 13)}${tr('应用推断到参数', 'Apply inferred design')}</button>
        <button type="button" class="btn ghost sm" id="focus-params-btn">${tr('修改参数 ↑', 'Edit parameters ↑')}</button>
        <button type="button" class="btn secondary sm" id="confirm-design-btn">${tr('确认设计', 'Confirm design')}</button>
        <button type="button" class="btn sm" id="preview-delivery-btn">${tr('预览确认页', 'Preview confirmation')}</button>
      </div>
    </div>`;
}

function renderWizard(c: HTMLElement) {
  const mods = S.meta?.modalities || [];
  const selectedMod = mods.find((m: any) => m.id === S.modality) || mods[0];
  const hasBuiltin = ['rnaseq', 'spatial', 'amplicon'].includes(S.modality);
  const opts = modalityOptions(S.modality);
  const inf = prefillInference();
  const fields = opts.map(fieldHtml).join('');
  const plan = deliveryPlan(S.modality);
  const fam = deepAnalysisFamily();
  const builtinLabel = S.modality === 'rnaseq' ? tr('SRP254919 小鼠公开演示数据（omicsflow demo）', 'SRP254919 mouse public demo (omicsflow demo)')
    : S.modality === 'amplicon' ? tr('dietswap 16S 公开示例（若本机 .cache 已有）', 'dietswap 16S public sample (if cached)')
    : tr('Visium 小鼠脑公开示例（若本机 .cache 已有）', 'Visium mouse brain public sample (if cached)');

  c.innerHTML = `
    <div class="scroll-head">
      <div class="kicker">${tr('交付引擎', 'Delivery engine')} · ${tr('第 01 卷', 'Vol. 01')} · ${esc(S.modality)}</div>
      <h1 class="display">${tr('新建交付', 'New delivery')}</h1>
      <p class="lede">${tr('从公开数据集或本机文件出发，一次走完模态 → 数据输入（自动检测）→ 设计与参数（自动推断确认）→ 交付清单、预估与运行，生成编号目录、图版墙、报告与核对条齐全的可交付包。上传只写入本机工作区。', 'Start from public datasets or local files: modality → data (auto-detect) → design & parameters (auto-inference) → delivery plan, estimate & run. One pass produces a numbered archive, plate wall, report and proof strip. Uploads stay local.')}</p>
    </div>

    <section class="scroll-sec" id="sec-01">
      <div class="sec-head"><span class="sec-num">01</span><div><h2 class="sec-title">${tr('选择模态', 'Choose modality')}</h2><div class="sec-sub">${tr('五种模态，各有一张标本签；输入形态写在签上。', 'Five modalities, each with a specimen label.')}</div></div></div>
      <div class="mod-list" id="mod-grid">
        ${mods.map((m: any) => `<button type="button" class="mod-card ${m.id === S.modality ? 'active' : ''}" data-mod="${m.id}" aria-pressed="${m.id === S.modality}">
          <span class="mc-bar"></span>
          <span class="mc-zh">${noBreakText(m.label_zh || m.label_en || m.id)}</span>
          <span class="mc-en">${esc(m.id)} · ${esc((m.label_en || '').toUpperCase().replace(/-/g, '\u2011'))}</span>
          <span class="mc-in">${esc(m.input || '')}</span>
          <span class="mc-check">${m.id === S.modality ? icon('check', 13) : ''}</span>
        </button>`).join('')}
      </div>
    </section>

    <section class="scroll-sec" id="sec-02">
      <div class="sec-head"><span class="sec-num">02</span><div><h2 class="sec-title">${tr('数据输入', 'Data input')}</h2><div class="sec-sub">${tr('文件只写入本机 127.0.0.1 工作区；选择后自动上传并检测能否分析。', 'Files stay on 127.0.0.1; upload and detection start automatically.')}</div></div></div>
      ${hasBuiltin ? `<div class="source-row" role="radiogroup" aria-label="${tr('数据来源', 'Data source')}">
        <span class="micro-label">${tr('数据来源', 'Source')}</span>
        <button type="button" class="seg-btn ${S.source === 'upload' ? 'on' : ''}" role="radio" aria-checked="${S.source === 'upload'}" data-source="upload">${icon('upload', 14)}${tr('上传文件', 'Upload files')}</button>
        <button type="button" class="seg-btn ${S.source === 'builtin' ? 'on' : ''}" role="radio" aria-checked="${S.source === 'builtin'}" data-source="builtin">${icon('flask', 14)}${tr('内置公开示例', 'Built-in public demo')}</button>
        ${S.source === 'builtin' ? `<span class="source-note">${builtinLabel}</span>` : ''}
      </div>` : ''}
      ${S.source === 'builtin' && hasBuiltin
        ? `<div class="strip ok">${icon('check', 15)}<div><strong>${tr('将直接调用本机内置公开示例数据', 'Will use the built-in public demo data')}</strong><div class="strip-detail">${tr('无需上传；若本机缓存缺失会给出可读错误与下一步。', 'No upload needed; a missing cache yields a readable error and next step.')}</div></div></div>`
        : `<div class="drop-zone ${S.uploadBusy ? 'busy' : ''}" id="drop-zone">
            <span class="dz-corner tl"></span><span class="dz-corner tr"></span><span class="dz-corner bl"></span><span class="dz-corner br"></span>
            <div class="dz-art">${icon('upload', 34)}</div>
            <div class="dz-copy">
              <div class="dz-title">${S.uploadBusy ? tr('正在写入本机工作区…', 'Writing to local workspace…') : tr('把文件拖到这里，或从本机选择', 'Drop files here, or choose from this machine')}</div>
              <div class="dz-sub">${tr('单细胞请选择 10x 三件套（matrix.mtx / features.tsv / barcodes.tsv）或 .h5ad；RNA-seq / 16S / 代谢组请选择计数表与样本表 TSV。', 'scRNA: 10x triad (matrix.mtx / features.tsv / barcodes.tsv) or .h5ad; RNA-seq / 16S / metabolomics: count table + sample sheet TSV.')}</div>
            </div>
            <div class="dz-actions">
              <button type="button" class="btn secondary" id="pick-file-btn">${icon('file', 14)}${tr('选择文件', 'Choose files')}</button>
              <button type="button" class="btn secondary" id="pick-folder-btn">${icon('folder', 14)}${tr('选择文件夹', 'Choose folder')}</button>
              <input id="file-input" type="file" multiple class="visually-hidden" aria-label="${tr('选择文件', 'Choose files')}"/>
              <input id="folder-input" type="file" webkitdirectory multiple class="visually-hidden" aria-label="${tr('选择文件夹', 'Choose folder')}"/>
            </div>
          </div>
          ${S.uploadedFiles.length ? `<ul class="file-list" aria-label="${tr('已上传文件', 'Uploaded files')}">${S.uploadedFiles.map((f, i) => `<li><span class="fl-ic">${icon(/\.(tsv|csv|mtx|gz)$/i.test(f) ? 'table' : /\.(h5ad|h5)$/i.test(f) ? 'layers' : 'file', 14)}</span><span class="fl-name">${esc(f)}</span><span class="fl-size">${tr('本机工作区', 'local')}</span></li>`).join('')}</ul>` : ''}
          ${S.detect ? `<div class="detect-box ${S.detect.ok ? 'ok' : 'fail'}">
            ${icon(S.detect.ok ? 'check' : 'alert', 15)}
            <div><strong>${S.detect.ok ? tr('可以分析', 'Ready to analyse') : tr('需要检查', 'Needs attention')}</strong>：${esc(S.detect.reason || '')}
            ${S.detect.modality ? `<span class="inline-tag">${tr('识别模态', 'detected')} ${esc(S.detect.modality)}</span>` : ''}
            ${S.detect.details?.columns ? `<div class="small">${tr('可用列', 'Columns')}：${Object.keys(S.detect.details.columns).map(esc).join('、')}</div>` : ''}
            ${!S.detect.ok ? `<div class="strip-next">${tr('下一步', 'Next')}：${tr('确认选择了 10x 三件套或计数表+样本表，再重新选择文件。', 'Make sure the 10x triad or count+sample tables are selected, then re-pick files.')}</div>` : ''}
            </div></div>` : (S.uploadedFiles.length ? '' : `<div class="strip info">${icon('info', 15)}<div>${tr('选择文件后自动上传并检测格式与模态。', 'Files are uploaded and detected automatically after selection.')}</div></div>`)}
        `}
    </section>

    <section class="scroll-sec" id="sec-03">
      <div class="sec-head"><span class="sec-num">03</span><div><h2 class="sec-title">${tr('设计与参数', 'Design & parameters')}</h2><div class="sec-sub">${tr('留空的参数使用引擎默认值；分组 / 样本 / 批次列会写进交付记录的 Methods。', 'Empty fields use engine defaults; group / sample / batch columns are recorded in Methods.')}</div></div></div>
      ${designInferHtml(inf)}
      <div class="form-grid" id="opt-form">${fields}</div>
      <div id="param-notes" class="small param-note"></div>
    </section>

    <section class="scroll-sec" id="sec-04">
      <div class="sec-head"><span class="sec-num">04</span><div><h2 class="sec-title">${tr('交付清单、预估与运行', 'Delivery plan, estimate & run')}</h2><div class="sec-sub">${tr('先核对本次会生成的编号目录、深度分析族与时间/内存预算，再一键生成全套交付。', 'Review the numbered folders, deep-analysis family and time/memory budget before generating the full delivery.')}</div></div></div>
      <div class="delivery-plan" id="delivery-plan">
        <div class="dp-head">
          <p class="rail-label">${tr('本次交付内容', 'Delivery plan')} <span class="rail-label-en">NUMBERED ARCHIVE</span></p>
          <span class="small mono" id="plan-eta">${tr('预估耗时计算中…', 'Estimating…')}</span>
        </div>
        <div class="dp-grid">
          <div class="dp-tree" aria-label="${tr('预生成编号目录', 'Planned numbered folders')}">
            ${plan.map((p) => `<div class="dp-row"><span class="dp-dir mono">${esc(p.dir)}</span><span class="dp-name">${esc(tr(p.zh, p.en))}</span></div>`).join('')}
          </div>
          <div class="dp-config">
            <p class="micro-label">${tr('默认启用深度分析族', 'Default deep-analysis family')}</p>
            <ul class="deep-list on">${fam.on.map((it) => `<li><span class="deep-k">${esc(it[0])}</span><span class="deep-n">${esc(it[1])}</span></li>`).join('')}</ul>
            <p class="micro-label">${tr('默认关闭（需明确开启）', 'Off by default')}</p>
            <ul class="deep-list off">${fam.off.map((it) => `<li><span class="deep-k">${esc(it[0])}</span><span class="deep-n">${esc(it[1])}</span></li>`).join('')}</ul>
            <p class="small">${tr('深度分析族按模态与输入自动裁剪；未执行项在交付报告与图注中如实标注 not_run。', 'Deep analyses are trimmed by modality and input; not-run items are marked not_run in reports and captions.')}</p>
          </div>
        </div>
      </div>
      <div class="estimate" id="estimate">
        <div class="est-cell"><div class="k">${tr('预估耗时（单次）', 'Estimated time')}</div><div class="v">—</div></div>
        <div class="est-cell"><div class="k">${tr('预估峰值内存', 'Peak memory')}</div><div class="v">—</div></div>
        <div class="est-note"><div class="k">${tr('预算说明', 'Budget note')}</div><div class="small">${esc(selectedMod?.budget_zh || selectedMod?.budget_en || '')}</div></div>
      </div>
      <div id="estimate-notes" class="est-notices"></div>
      <div class="run-row">
        <button type="button" class="btn primary-lg" id="run-btn">${icon('play', 15)}${tr('生成全套交付', 'Generate full delivery')}</button>
        <button type="button" class="btn secondary" id="estimate-btn">${icon('refresh', 14)}${tr('刷新预估', 'Refresh estimate')}</button>
        <span class="small" id="run-hint" role="status"></span>
      </div>
    </section>`;

  const updateDesignStamp = () => {
    const el = $('#design-stamp');
    if (!el) return;
    const st = designStampSpec(inferDesign());
    el.className = `stamp ${st.cls}`;
    el.innerHTML = `${icon(st.ic, 12)} ${esc(st.text)}`;
  };

  c.querySelectorAll('.mod-card').forEach(b => b.addEventListener('click', () => {
    S.modality = b.getAttribute('data-mod')!; S.options = {}; S.detect = null; S.uploadId = null; S.uploadedFiles = []; S.designConfirmed = false; S.prefillKey = ''; S.estimate = null;
    renderWizard(c); renderRails();
  }));
  c.querySelectorAll('[data-source]').forEach(b => b.addEventListener('click', () => {
    S.source = b.getAttribute('data-source')!; S.designConfirmed = false; S.prefillKey = ''; renderWizard(c);
  }));

  const handleFiles = async (fileList: FileList | null) => {
    if (!fileList || !fileList.length) return;
    S.uploadBusy = true; renderWizard(c);
    const fd = new FormData();
    for (const f of Array.from(fileList)) fd.append('files', f, f.name);
    try {
      const up = await api('/api/upload', { method: 'POST', body: fd });
      S.uploadId = up.upload_id; S.uploadedFiles = up.files || []; S.uploadedBytes = up.bytes || 0;
      S.detect = await api('/api/detect', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ upload_id: up.upload_id, modality: S.modality }) });
      S.prefillKey = ''; S.designConfirmed = false;
      S.uploadBusy = false; renderWizard(c);
      toast(tr(`已上传 ${S.uploadedFiles.length} 个文件（${fmtBytes(S.uploadedBytes)}）`, `Uploaded ${S.uploadedFiles.length} files`), 'ok');
    } catch (e: any) {
      S.uploadBusy = false; renderWizard(c);
      toast(tr('上传失败：', 'Upload failed: ') + e.message, 'bad');
    }
  };
  $('#pick-file-btn')?.addEventListener('click', () => ($('#file-input') as HTMLInputElement)?.click());
  $('#pick-folder-btn')?.addEventListener('click', () => ($('#folder-input') as HTMLInputElement)?.click());
  $('#file-input')?.addEventListener('change', (e: any) => handleFiles(e.target.files));
  $('#folder-input')?.addEventListener('change', (e: any) => handleFiles(e.target.files));
  const dz = $('#drop-zone');
  if (dz) {
    dz.addEventListener('dragover', (e: any) => { e.preventDefault(); dz.classList.add('drag'); });
    dz.addEventListener('dragleave', () => dz.classList.remove('drag'));
    dz.addEventListener('drop', (e: any) => { e.preventDefault(); dz.classList.remove('drag'); handleFiles(e.dataTransfer.files); });
  }
  // 选项绑定（自绘控件 → state.options）
  c.querySelectorAll('[data-opt]').forEach(el => {
    const input = el as HTMLInputElement;
    const key = el.getAttribute('data-opt')!;
    if (input.tagName === 'SELECT') { el.addEventListener('change', () => { S.options[key] = input.value; }); return; }
    if (input.type === 'checkbox') { el.addEventListener('change', () => { S.options[key] = input.checked; S.designConfirmed = false; updateDesignStamp(); }); return; }
    const ev = 'input';
    el.addEventListener(ev, () => {
      const v = input.value.trim();
      if (input.dataset.type === 'number') {
        const bad = v !== '' && !/^\d+$/.test(v);
        const err = c.querySelector(`[data-err="${key}"]`) as HTMLElement | null;
        if (err) err.hidden = !bad;
        input.classList.toggle('invalid', bad);
        if (bad) return;
      }
      S.options[key] = v;
      S.designConfirmed = false; updateDesignStamp();
    });
  });
  c.querySelectorAll('.num-btn').forEach(btn => btn.addEventListener('click', () => {
    const input = btn.closest('.of-num')!.querySelector('input') as HTMLInputElement;
    const key = input.getAttribute('data-opt')!;
    const cur = parseInt(input.value || '0', 10) || 0;
    const next = Math.max(0, cur + Number(btn.getAttribute('data-step')));
    input.value = String(next); S.options[key] = input.value;
    S.designConfirmed = false; updateDesignStamp();
    const err = c.querySelector(`[data-err="${key}"]`) as HTMLElement | null; if (err) err.hidden = true;
    input.classList.remove('invalid');
  }));
  wireSelects(c, (key, value) => { S.options[key] = value; S.designConfirmed = false; updateDesignStamp(); });

  $('#apply-infer-btn')?.addEventListener('click', () => {
    const raw = inferDesign(true);
    const defs = modalityOptions(S.modality).map((o) => o.key);
    const set = (k: string, v: string) => { if (v && defs.includes(k)) S.options[k] = v; };
    set('group_column', raw.groupCol); set('sample_column', raw.sampleCol); set('batch_column', raw.batchCol);
    set('reference', raw.reference); set('target', raw.target);
    S.designConfirmed = true;
    renderWizard(c);
    toast(tr('已把推断值写入参数，请核对后生成全套交付', 'Inferred values applied to parameters; review and generate'), 'ok');
  });
  $('#focus-params-btn')?.addEventListener('click', () => {
    const form = $('#opt-form');
    form?.scrollIntoView({ behavior: 'smooth', block: 'center' });
    (form?.querySelector('input, button') as HTMLElement | null)?.focus?.();
  });
  $('#confirm-design-btn')?.addEventListener('click', () => {
    S.designConfirmed = true; updateDesignStamp();
    toast(tr('设计已确认（推断未校验真实数据，运行后可看核对条）', 'Design confirmed (inference is not data validation; see proof strip after run)'), 'ok');
  });

  const updateEstimate = async () => {
    try {
      const body = { name: S.options.name || '', modality: S.modality, source: S.source, upload_id: S.uploadId, builtin: S.builtin, options: S.options };
      const est = await api('/api/estimate', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
      S.estimate = est;
      const box = $('#estimate');
      if (box) box.innerHTML = `
        <div class="est-cell"><div class="k">${tr('预估耗时（单次）', 'Estimated time')}</div><div class="v">≈ ${est.estimated_seconds} ${tr('秒', 's')}</div></div>
        <div class="est-cell"><div class="k">${tr('预估峰值内存', 'Peak memory')}</div><div class="v">≈ ${est.estimated_memory_gib} GiB</div></div>
        <div class="est-note"><div class="k">${tr('预算说明', 'Budget note')}</div><div class="small">${esc(est.budget_note || '')}</div></div>`;
      const eta = $('#plan-eta');
      if (eta) eta.textContent = `≈ ${est.estimated_seconds} ${tr('秒', 's')} · ≈ ${est.estimated_memory_gib} GiB`;
      const notes = $('#estimate-notes');
      if (notes) notes.innerHTML = (est.notes || []).map((n: string) => `<div class="strip warn">${icon('alert', 15)}<div>${esc(n)}</div></div>`).join('');
      const pn = $('#param-notes');
      if (pn) pn.textContent = S.modality === 'scrna' ? tr('单细胞提示：有重复样本时差异表达仅使用伪批量（pseudobulk），不会把每个细胞当重复；样本数不足时会明确警示。', 'scRNA note: with replicates, DE uses pseudobulk only; cells are never treated as replicates.')
        : S.modality === 'spatial' ? tr('空间提示：配体受体为探索性；未提供单细胞参考时不做去卷积。', 'Spatial note: ligand–receptor is exploratory; no deconvolution without a single-cell reference.')
        : S.modality === 'rnaseq' ? tr('RNA-seq 提示：上传数据由 project init 从样本表自动识别设计；本页推断用于核对与确认，未校验真实取值。', 'RNA-seq note: uploads derive the design from the sample sheet in project init; inference on this page is for confirmation only and does not validate values.')
        : S.modality === 'amplicon' ? tr('16S 提示：分组列 / 参考 / 目标水平会写入运行参数；推断仅来自表头，请核对样本表实际取值。', '16S note: group column / reference / target are passed as run parameters; inference uses headers only — verify actual sample-sheet values.')
        : '';
    } catch (e) {}
  };
  updateEstimate();
  $('#estimate-btn')?.addEventListener('click', updateEstimate);

  const startRun = async () => {
    const hint = $('#run-hint');
    if (S.source === 'upload' && !S.uploadId) { if (hint) hint.textContent = tr('请先上传数据文件', 'Upload data files first'); toast(tr('请先上传数据文件', 'Upload data files first'), 'warn'); return; }
    const btn = $('#run-btn') as HTMLButtonElement | null;
    if (btn) btn.disabled = true;
    if (hint) hint.textContent = tr('正在创建任务…', 'Creating job…');
    S.designConfirmed = true;
    try {
      const body = { name: S.options.name || `${S.modality}_${new Date().toISOString().slice(5, 10)}`, modality: S.modality, source: S.source, upload_id: S.uploadId, builtin: S.builtin, options: { ...S.options } };
      const job = await api('/api/runs', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
      S.currentRunId = job.id; S.currentRun = job; S.result = null; S.logs = []; S.plateFilter = null;
      S.view = 'run'; renderNav(); renderCenter(); refreshRuns(); startPoll();
    } catch (e: any) { if (hint) hint.textContent = tr('创建失败：', 'Failed: ') + e.message; if (btn) btn.disabled = false; toast(tr('创建任务失败：', 'Job creation failed: ') + e.message, 'bad'); }
  };
  $('#run-btn')?.addEventListener('click', startRun);

  $('#preview-delivery-btn')?.addEventListener('click', () => {
    const cur = inferDesign();
    const root = $('#modal-root') || document.body;
    const wrap = document.createElement('div');
    wrap.className = 'modal-layer';
    const name = S.options.name || `${S.modality}_${new Date().toISOString().slice(5, 10)}`;
    const est = S.estimate;
    const rows: [string, string][] = [
      [tr('模态', 'Modality'), `${S.modality} · ${selectedMod?.label_zh || selectedMod?.label_en || ''}`],
      [tr('项目名称', 'Project name'), name],
      [tr('数据来源', 'Source'), S.source === 'builtin' ? tr('内置公开示例', 'Built-in public demo') : tr('上传文件（本机工作区）', 'Uploaded files (local workspace)')],
      [tr('分组列', 'Group column'), cur.groupCol || tr('未确定', 'not set')],
      [tr('样本列', 'Sample column'), cur.sampleCol || tr('未确定', 'not set')],
      [tr('批次列', 'Batch column'), cur.batchCol || tr('未确定', 'not set')],
      [tr('参考 / 目标水平', 'Reference / target'), (cur.reference || cur.target) ? `${cur.reference || '—'} → ${cur.target || '—'}` : tr('未确定', 'not set')],
      [tr('对比列表', 'Contrasts'), cur.contrasts.join('；')],
      [tr('预计耗时 / 内存', 'Estimated time / memory'), est ? `≈ ${est.estimated_seconds} ${tr('秒', 's')} · ≈ ${est.estimated_memory_gib} GiB` : tr('计算中…', 'estimating…')],
    ];
    wrap.innerHTML = `<div class="dialog confirm-dialog" role="dialog" aria-modal="true" aria-label="${tr('确认交付设计', 'Confirm delivery design')}">
      <h3 class="dlg-title">${tr('确认交付设计并生成全套交付', 'Confirm delivery design & generate')}</h3>
      <p class="dlg-body">${tr('以下为本次交付将使用的设计与编号目录。推断仅来自表头列名与内置预设，尚未校验真实数据；可返回修改参数。', 'Review the design and numbered folders below. Inference comes from headers/presets only and is not data validation; return to edit parameters if needed.')}</p>
      <dl class="cd-grid">${rows.map(([k, v]) => `<div><dt>${esc(k)}</dt><dd>${esc(v)}</dd></div>`).join('')}</dl>
      <div class="cd-plan">
        <p class="micro-label">${tr('编号目录', 'Numbered folders')}</p>
        <div class="cd-dirs">${plan.map((p) => `<span class="mono">${esc(p.dir)}</span>`).join('')}</div>
        <p class="micro-label">${tr('深度分析族', 'Deep-analysis family')}</p>
        <p class="small">${tr('默认启用：', 'Default on: ')}${fam.on.map((it) => esc(it[0])).join(' · ')}<br>${tr('默认关闭：', 'Off by default: ')}${fam.off.map((it) => esc(it[0])).join(' · ')}</p>
      </div>
      <div class="dlg-actions">
        <button type="button" class="btn secondary" data-act="cancel">${tr('返回修改', 'Back to edit')}</button>
        <button type="button" class="btn" id="confirm-run-btn">${icon('play', 14)}${tr('确认设计并生成全套交付', 'Confirm & generate full delivery')}</button>
      </div>
    </div>`;
    root.appendChild(wrap);
    const prevFocus = document.activeElement as HTMLElement | null;
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') { e.preventDefault(); close(false); }
      if (e.key === 'Enter' && e.target && (e.target as HTMLElement).tagName !== 'BUTTON') { e.preventDefault(); close(true); }
    };
    const close = (go: boolean) => {
      wrap.remove(); document.removeEventListener('keydown', onKey); prevFocus?.focus?.();
      if (go) { S.designConfirmed = true; updateDesignStamp(); startRun(); }
    };
    wrap.querySelector('[data-act="cancel"]')?.addEventListener('click', () => close(false));
    wrap.querySelector('#confirm-run-btn')?.addEventListener('click', () => close(true));
    wrap.addEventListener('click', (e) => { if (e.target === wrap) close(false); });
    document.addEventListener('keydown', onKey);
    (wrap.querySelector('#confirm-run-btn') as HTMLElement | null)?.focus();
  });
}

/* ============================================================
   P2 运行页（原型② 实验记录页）
   ============================================================ */
function renderRunView(c: HTMLElement) {
  const job = S.currentRun;
  if (!job) { c.innerHTML = `<div class="scroll-head"><div class="kicker">${tr('运行记录', 'Run record')}</div><h1 class="display">${tr('运行', 'Run')}</h1></div><p class="lede">${tr('尚未选择运行任务。', 'No run selected.')}</p>`; return; }
  const prog = job.progress || { stages: [], stage_index: 0, stage_total: 0 };
  const stages: string[] = prog.stages || [];
  const total = prog.stage_total || stages.length || 1;
  const done = Math.min(prog.stage_index ?? 0, total);
  const cleanStage = (s: string) => String(s || '').replace(/^\s*\[\d+\/\d+\]\s*/, '');
  const curStageRaw = stages[Math.min(done, total - 1)] || prog.label || '';
  const curStage = cleanStage(curStageRaw);
  const currentStep = job.status === 'succeeded' ? total : (job.status === 'queued' ? 0 : Math.min(done + 1, total));
  const progressText = job.status === 'succeeded'
    ? tr(`已完成全部 ${total} 个阶段`, `All ${total} stages completed`)
    : job.status === 'failed'
      ? tr(`失败于 ${pad(Math.min(done + 1, total))} · ${curStage}`, `Failed at ${pad(Math.min(done + 1, total))} · ${curStage}`)
      : job.status === 'cancelled'
        ? tr('已中止运行', 'Run cancelled')
        : job.status === 'queued'
          ? tr('排队中，等待执行…', 'Queued, waiting to start…')
          : (curStage ? tr(`正在执行 ${pad(Math.min(done + 1, total))} · ${curStage}`, `Running ${pad(Math.min(done + 1, total))} · ${curStage}`) : tr('准备中…', 'Preparing…'));
  const segs = Array.from({ length: total }).map((_, i) => `<span class="seg ${i < done ? 'done' : (i === done && job.status === 'running' ? 'active' : (job.status === 'succeeded' ? 'done' : ''))}"></span>`).join('');
  const rows = stages.map((s: string, i: number) => {
    const cls = (i < done || job.status === 'succeeded') ? 'done' : (i === done && job.status === 'running' ? 'active' : (i === done && job.status === 'failed' ? 'failed' : ''));
    const mark = cls === 'done' ? icon('check', 14) : cls === 'active' ? icon('refresh', 14, 'spin') : cls === 'failed' ? icon('x', 14) : '';
    return `<li class="stage-item ${cls}" data-stage="${i}"><span class="st-index">${pad(i + 1)}</span><span class="st-name">${esc(cleanStage(s))}</span><span class="st-mark">${mark}</span></li>`;
  }).join('');
  c.innerHTML = `
    <div class="scroll-head">
      <div class="kicker">${tr('运行记录', 'Run record')} · ${esc(job.modality)}</div>
      <h1 class="display name-${esc(job.status)}" style="word-break:break-word">${esc(job.name)}</h1>
      <p class="run-meta">
        <span class="status-chip ${esc(job.status)}">${statusIcon(job.status)}${statusLabel(job.status)}</span>
        <span>${tr('已用', 'elapsed')} <span class="mono num">${esc(job.seconds ?? 0)}</span> s</span>
        <span>${tr('当前步骤', 'Step')} <span class="mono num">${currentStep}/${total}</span></span>
        <span class="mono run-id" title="${tr('点击复制运行 ID', 'Click to copy run id')}" id="copy-run-id">ID ${esc(job.id)} ${icon('copy', 12)}</span>
      </p>
    </div>
    <div class="progress-wrap">
      <div class="progress-seg" id="progress-seg" role="progressbar" aria-valuemin="0" aria-valuemax="${total}" aria-valuenow="${done}" aria-valuetext="${esc(progressText)}">${segs}</div>
      <div class="seg-key small" aria-label="${tr('进度条图例', 'Progress legend')}"><span class="k"><i class="sw done"></i>${tr('已完成', 'Done')}</span><span class="k"><i class="sw active"></i>${tr('当前步', 'Current step')}</span><span class="k"><i class="sw pending"></i>${tr('待运行', 'Pending')}</span></div>
      <div class="progress-label" id="progress-label">${esc(progressText)}</div>
    </div>
    <ol class="stage-list" id="stage-list">${rows}</ol>
    <div id="run-error">${job.status === 'failed' ? errorStrip(tr('运行失败 · 可读原因', 'Run failed · readable reason'), job.error || '', tr('检查输入格式、分组列/参数，或查看下方日志。', 'Check input format, group column/parameters, or the log below.')) : ''}</div>
    <div class="run-actions">
      ${['queued', 'running'].includes(job.status) ? `<button type="button" class="btn secondary danger" id="cancel-btn">${icon('stop', 14)}${tr('中止运行', 'Cancel run')}</button>` : ''}
      ${job.status === 'succeeded' ? `<button type="button" class="btn primary-lg" id="open-result-btn">${tr('查看图版墙', 'Open plate wall')} ${icon('arrow-right', 14)}</button>` : ''}
      <button type="button" class="btn secondary" id="refresh-run-btn">${icon('refresh', 14)}${tr('刷新状态', 'Refresh')}</button>
    </div>
    <details class="log-details" ${job.status === 'failed' ? 'open' : ''}>
      <summary>${icon('terminal', 13)} ${tr('实时日志（折叠）', 'Live log (collapsed)')} · <span id="log-count">${S.logs.length}</span> ${tr('行', 'lines')}</summary>
      <pre class="log-box" id="log-box">${esc(S.logs.slice(-200).join('\n'))}</pre>
    </details>`;
  $('#copy-run-id')?.addEventListener('click', async () => { try { await navigator.clipboard.writeText(job.id); toast(tr('已复制运行 ID', 'Run ID copied'), 'ok'); } catch (e) { toast(job.id, 'info'); } });
  $('#cancel-btn')?.addEventListener('click', async () => {
    const yes = await confirmDialog(tr('中止运行？', 'Cancel this run?'), tr('当前进程会被终止，已写入的中间文件保留在运行目录中。', 'The process will be terminated; intermediate files remain in the run directory.'), tr('中止运行', 'Cancel run'), tr('继续运行', 'Keep running'));
    if (!yes) return;
    await api(`/api/runs/${job.id}/cancel`, { method: 'POST' }); toast(tr('已发送中止请求', 'Cancel requested'), 'warn'); pollRunOnce();
  });
  $('#open-result-btn')?.addEventListener('click', () => openRun(job.id));
  $('#refresh-run-btn')?.addEventListener('click', pollRunOnce);
}

async function pollRunOnce() {
  if (!S.currentRunId) return;
  try {
    const job = await api(`/api/runs/${S.currentRunId}`);
    S.currentRun = job;
    try { const lg = await api(`/api/runs/${S.currentRunId}/logs`); S.logs = lg.lines || []; } catch (e) {}
    if (S.view === 'run') {
      renderRunView($('#center')!);
      const lb = $('#log-box'); if (lb) lb.scrollTop = lb.scrollHeight;
    }
    refreshRunsQuiet();
    if (job.status === 'succeeded') { stopPoll(); await openRun(job.id); }
    else if (['failed', 'cancelled'].includes(job.status)) { stopPoll(); refreshRuns(); }
  } catch (e) { console.error(e); }
}
async function refreshRunsQuiet() { try { const data = await api('/api/projects'); S.runs = data.runs || []; renderRails(); } catch (e) {} }
function startPoll() { stopPoll(); S.pollTimer = setInterval(pollRunOnce, 800); }
function stopPoll() { if (S.pollTimer) { clearInterval(S.pollTimer); S.pollTimer = null; } }

/* ============================================================
   结果视图 P3–P7
   ============================================================ */
async function openRun(id: string) {
  stopPoll();
  S.currentRunId = id; S.view = 'result'; S.resultTab = 'gallery'; S.plateFilter = null; S.resultLoading = true;
  renderNav(); renderCenter();
  try { S.currentRun = await api(`/api/runs/${id}`); } catch (e) { S.resultLoading = false; renderCenter(); return; }
  if (S.currentRun.status === 'succeeded') {
    try { S.result = await api(`/api/runs/${id}/result`); } catch (e: any) { S.result = null; toast(tr('读取交付包失败：', 'Failed to read delivery: ') + e.message, 'bad'); }
    S.resultLoading = false;
  } else if (['queued', 'running'].includes(S.currentRun.status)) {
    S.resultLoading = false; S.view = 'run'; renderNav(); renderCenter(); startPoll(); refreshRuns(); return;
  } else { S.result = null; S.resultLoading = false; }
  renderNav(); renderCenter(); refreshRuns();
}

function proofStrip(r: any): string {
  const verify = r.verify?.summary || r.verify?.verify?.summary;
  const cells: string[] = [];
  if (verify) {
    const total = verify.total ?? ((verify.verified ?? 0) + (verify.refuted ?? 0));
    const refuted = verify.refuted ?? 0;
    cells.push(`<div class="verify-badge proof-cell ${refuted ? 'bad' : 'good'}" data-proof="verify">
      <span class="pc-label">${icon(refuted ? 'alert' : 'check', 14)} ${tr('数值核对', 'Numeric check')}</span>
      <span class="pc-value">${verify.verified ?? 0}/${total}</span>
      <span class="pc-sub">${refuted ? `REFUTED ${refuted}` : tr('通过 VERIFIED', 'VERIFIED')} · ${tr('偏差', 'deviations')} ${(r.deviations || []).length} ${tr('项', 'items')}</span></div>`);
  } else {
    cells.push(`<div class="verify-badge proof-cell" data-proof="verify"><span class="pc-label">${icon('info', 14)} ${tr('数值核对', 'Numeric check')}</span><span class="pc-value">—</span><span class="pc-sub">${tr('见 98.SupFile/crosscheck_pack', 'see 98.SupFile/crosscheck_pack')}</span></div>`);
  }
  const refMetrics = r.reference?.metrics || [];
  if (refMetrics.length) {
    const pick = ['hvg_top2000_overlap', 'cluster_ari', 'marker_jaccard_top20_median', 'ari_domains_vs_reference', 'svg_top100_overlap'];
    const names: any = { hvg_top2000_overlap: 'HVG', cluster_ari: 'ARI', marker_jaccard_top20_median: 'Marker Jaccard', ari_domains_vs_reference: 'vs R ARI', svg_top100_overlap: 'SVG top100' };
    const parts = pick.map(k => refMetrics.find((m: any) => m.metric === k)).filter(Boolean);
    const dev = parts.some((m: any) => m.status === 'deviation');
    cells.push(`<div class="verify-badge proof-cell ${dev ? 'warn' : 'good'}" data-proof="ref">
      <span class="pc-label">${icon(dev ? 'alert' : 'check', 14)} ${tr('参考实现一致度', 'Reference agreement')}</span>
      <span class="pc-value small-v">${esc(parts.map((m: any) => `${names[m.metric] || m.metric} ${m.value}`).join(' · '))}</span>
      <span class="pc-sub">${dev ? tr('含偏差项（见明细）', 'deviation flagged') : tr('与 R 参考一致', 'agrees with R reference')}</span></div>`);
  } else if (r.reference?.status === 'not_run_in_cli' || r.reference?.status === 'not_run') {
    cells.push(`<div class="verify-badge proof-cell" data-proof="ref"><span class="pc-label">${icon('info', 14)} ${tr('参考实现', 'Reference')}</span><span class="pc-value small-v">${tr('验收集另行对照', 'checked in gate')}</span><span class="pc-sub">${tr('R 对照在验收集执行，不在网页运行内', 'R reference runs in the gate, not in web')}</span></div>`);
  } else if (r.reference?.status) {
    cells.push(`<div class="verify-badge proof-cell" data-proof="ref"><span class="pc-label">${icon('info', 14)} ${tr('参考实现', 'Reference')}</span><span class="pc-value small-v">${esc(r.reference.status)}</span><span class="pc-sub">${tr('见交付包 engine_reference.json', 'see engine_reference.json')}</span></div>`);
  }
  const md5 = r.md5 || {};
  if (md5.present) cells.push(`<div class="verify-badge proof-cell ${md5.ok ? 'good' : 'bad'}" data-proof="md5"><span class="pc-label">${icon(md5.ok ? 'check' : 'alert', 14)} ${tr('文件校验', 'File integrity')}</span><span class="pc-value">${md5.ok ? tr('通过', 'OK') : tr('失败', 'FAIL')}</span><span class="pc-sub">MD5.txt · ${md5.checked} ${tr('文件', 'files')}</span></div>`);
  cells.push(`<div class="verify-badge proof-cell good" data-proof="figs"><span class="pc-label">${icon('image', 14)} ${tr('图版 / 交付', 'Plates / files')}</span><span class="pc-value">${(r.figures || []).length}</span><span class="pc-sub">${tr('图版', 'plates')} · ${tr('页脚版次', 'edition')} 第 1 版</span></div>`);
  return cells.join('');
}

function renderResult(c: HTMLElement) {
  if (S.resultLoading) {
    c.innerHTML = `<div class="scroll-head"><div class="kicker">${tr('交付', 'Delivery')}</div>${skeletonBlock(2)}</div><div class="skeleton-grid">${Array.from({ length: 3 }).map(() => `<div class="sk-card"></div>`).join('')}</div>`;
    return;
  }
  const job = S.currentRun;
  if (!job) { c.innerHTML = `<div class="scroll-head"><div class="kicker">${tr('交付', 'Delivery')}</div><h1 class="display">${tr('结果图版墙', 'Plate wall')}</h1></div><p class="lede">${tr('还没有选择结果。请先在左栏「项目档案」里选一个已完成的项目。', 'No result selected yet. Pick a completed run from Projects.')}</p>`; return; }
  if (job.status !== 'succeeded') {
    c.innerHTML = `<div class="scroll-head"><div class="kicker">${tr('交付', 'Delivery')} · ${esc(job.modality)}</div><h1 class="display">${esc(job.name)}</h1></div>${errorStrip(tr('任务状态：', 'Run status: ') + statusLabel(job.status), job.error || '')}`;
    return;
  }
  const r = S.result;
  if (!r) { c.innerHTML = `<div class="scroll-head"><div class="kicker">${tr('交付', 'Delivery')}</div>${skeletonBlock(2)}</div>${errorStrip(tr('交付包读取失败', 'Failed to read delivery'), '', tr('重试或检查运行目录是否完整。', 'Retry or check the run directory.'))}`; return; }
  const figs: any[] = r.figures || [];
  const tab = S.resultTab;
  c.dataset.tab = tab;
  document.getElementById('left-rail')?.classList.toggle('hide-archive', tab === 'tree');
  const tabs: [string, string, string][] = [
    ['gallery', 'image', tr('图版墙', 'Plate wall')],
    ['tree', 'folder-open', tr('交付目录', 'Archive')],
    ['tables', 'table', tr('表格', 'Tables')],
    ['interactive', 'grid', tr('交互图', 'Plotly')],
  ];
  c.innerHTML = `
    <div class="result-head">
      <div>
        <div class="kicker">${tr('交付', 'Delivery')} · ${esc(job.modality)} · ${tr('第 1 版', 'Edition 1')}</div>
        <h1 class="display result-title">${esc(job.name)}</h1>
        <p class="small result-meta">${statusLabel(job.status)} · ${tr('耗时', 'elapsed')} <span class="mono num">${esc(job.seconds ?? '—')}</span> s · ${fmtTime(job.finished_at)} · <span class="mono">ID ${esc(job.id)}</span></p>
      </div>
      <div class="action-row">
        ${r.report_url ? `<a class="btn" href="${r.report_url}" target="_blank" rel="noopener">${icon('pdf', 14)}${tr('打开报告', 'Open report')} report.html ↗</a>` : ''}
        <a class="btn secondary" href="${r.download_url}" id="download-zip">${icon('download', 14)}${tr('下载交付包 zip', 'Download zip')}</a>
        ${r.has_plotdata ? `<a class="btn secondary" href="/api/runs/${job.id}/plotdata.html" target="_blank" rel="noopener">${icon('external', 14)}${tr('交互图 HTML', 'Interactive HTML')} ↗</a>` : ''}
      </div>
    </div>
    <div class="badge-row proof-strip">${proofStrip(r)}</div>
    ${(r.deviations || []).length ? `<div class="strip warn deviation-strip">${icon('alert', 15)}<div><strong>${tr('偏差明细', 'Deviation details')}</strong>：${r.deviations.map((d: any) => esc(`${d.id || ''}：${d.detail || d.status_text || d.note || JSON.stringify(d)}`)).join('；')}</div></div>` : ''}
    <div class="tabs" role="tablist">
      ${tabs.map(([k, ic, label]) => `<button type="button" class="tab-btn ${tab === k ? 'active' : ''}" role="tab" aria-selected="${tab === k}" data-tab="${k}">${icon(ic, 14)}<span>${label}</span></button>`).join('')}
    </div>
    <div id="result-body"></div>`;
  c.querySelectorAll('.tab-btn').forEach(b => b.addEventListener('click', () => {
    const k = b.getAttribute('data-tab') as any; S.resultTab = k; if (k !== 'gallery') S.plateFilter = k === 'tree' ? S.plateFilter : S.plateFilter; renderResult(c); renderRails();
  }));
  const body = $('#result-body')!;

  if (tab === 'gallery') {
    const all = figs.map((f: any, idx: number) => ({ f, idx }));
    const shown = S.plateFilter ? all.filter(x => inVolume(x.f, S.plateFilter!)) : all;
    body.innerHTML = `
      ${S.plateFilter ? `<div class="filter-row"><span class="filter-label">${tr('当前卷', 'Volume')}</span><span class="filter-chip on">${icon('folder-open', 13)}${esc(S.plateFilter)} · ${shown.length} ${tr('张图版', 'plates')}<button type="button" id="clear-filter" aria-label="${tr('清除筛选', 'Clear filter')}">${icon('x', 12)}</button></span><span class="small">${tr('点左侧其他编号切换卷。', 'Pick another numbered folder on the left.')}</span></div>` : ''}
      ${shown.length ? `<div class="gallery-grid">${shown.map(({ f, idx }, pos) => `
        <button type="button" class="fig-card ${pos === 0 && !S.plateFilter ? 'featured' : ''}" data-fig="${idx}" aria-label="Plate ${pad(idx + 1)} ${esc(f.title_zh)}">
          <span class="plate-frame">
            <span class="plate-letter">A</span>
            <img loading="lazy" src="${f.url}" alt="${esc(f.title_zh)}"/>
          </span>
          <span class="fc-body">
            <span class="fc-plate mono">Plate ${pad(idx + 1)}</span>
            <span class="fc-title">${esc(S.lang === 'en' ? (f.title_en || f.title_zh) : f.title_zh)}</span>
            <span class="fc-cap">${esc(S.lang === 'en' ? (f.caption_en || f.caption_zh || f.title_en || '') : (f.caption_zh || f.title_en || ''))}</span>
            <span class="fc-data mono">${esc(f.path)}</span>
          </span>
        </button>`).join('')}</div>` : emptyState(tr('这一卷没有图版', 'No plates in this folder'), tr('选择其他编号，或点「全部图版」。', 'Pick another folder or All plates.'))}`;
    $('#clear-filter')?.addEventListener('click', () => { S.plateFilter = null; renderResult(c); renderRails(); });
    body.querySelectorAll('.fig-card').forEach(b => b.addEventListener('click', () => {
      const idx = Number(b.getAttribute('data-fig'));
      const list = shown.map(x => ({ f: x.f, idx: x.idx }));
      const pos = list.findIndex(x => x.idx === idx);
      openPlateViewer(job.id, list, Math.max(0, pos), r);
    }));
  } else if (tab === 'tree') {
    renderArchive(c, body, r, figs);
  } else if (tab === 'tables') {
    const tables: any[] = r.tables || [];
    if (!tables.length) { body.innerHTML = emptyState(tr('该交付包没有表格预览', 'No table previews in this delivery'), tr('可能仅有报告或图表。', 'Report or figures only.'), 'table'); return; }
    body.innerHTML = `<div class="table-tools">
        <span class="micro-label">${tr('选择表格', 'Table')}</span>
        <div class="table-picker" id="table-picker">${selectMarkup('__table', tables.map((t: any, i: number) => [t.path, t.path]), tables[0].path)}</div>
        <a id="table-download" class="btn secondary" href="#" download>${icon('download', 14)}${tr('导出原文件', 'Download file')}</a>
        <span class="small" id="table-meta" role="status"></span>
      </div>
      <div class="scroll-hint mono" aria-hidden="true">${tr('横滑查看更多列 →', 'Swipe to see more columns →')}</div>
      <div class="table-wrap" id="table-preview">${skeletonBlock(4)}</div>`;
    const loadTable = async (path: string) => {
      const dl = $('#table-download') as HTMLAnchorElement;
      dl.href = `/api/runs/${job.id}/file/${path.split('/').map(encodeURIComponent).join('/')}?download=1`;
      const pv = $('#table-preview')!;
      pv.innerHTML = skeletonBlock(4);
      try {
        const data = await api(`/api/runs/${job.id}/tables/${path.split('/').map(encodeURIComponent).join('/')}?limit=80`);
        $('#table-meta')!.textContent = `${tr('显示', 'showing')} ${data.n_rows_shown} ${tr('行', 'rows')}${data.truncated ? tr('（截断）', ' (truncated)') : ''} · ${data.header.length} ${tr('列', 'cols')}`;
        pv.innerHTML = tableHtml(data);
        syncScrollHint(pv);
      } catch (e: any) { pv.innerHTML = errorStrip(tr('读取失败', 'Read failed'), e.message, tr('换一张表或导出原文件。', 'Pick another table or download the file.')); }
    };
    wireSelects(body, (_k, v) => loadTable(v));
    loadTable(tables[0].path);
  } else {
    body.innerHTML = `<div class="table-tools"><span class="small">${tr('交互图使用 Plotly.js；点数 > 50,000 时自动切到 WebGL（scattergl）。', 'Interactive plots use Plotly.js; > 50,000 points switch to WebGL (scattergl).')}</span><a class="btn secondary" href="/api/runs/${job.id}/plotdata.html" target="_blank" rel="noopener">${icon('external', 14)}${tr('打开自包含 HTML', 'Standalone HTML')} ↗</a></div>
      ${r.has_plotdata ? `<div class="plot-tools"><div class="plot-legend" id="plot-legend" aria-label="${tr('簇图例（点击开关）', 'Cluster legend (click to toggle)')}"></div><div class="plot-actions"><button type="button" class="btn ghost sm" id="plot-all">${tr('全部显示', 'Show all')}</button><button type="button" class="btn ghost sm" id="plot-reset">${icon('refresh', 13)}${tr('重置视图', 'Reset view')}</button></div></div><div class="plot-box" id="plot-box">${skeletonBlock(4)}</div>` : emptyState(tr('该交付包没有 UMAP / 空间坐标表', 'No UMAP / spatial coordinates in this delivery'), tr('无法绘制交互图；可查看图版墙中的静态图。', 'No interactive plot; see the static plates.'), 'grid')}`;
    if (r.has_plotdata) renderInteractivePlot(job.id);
  }
}

function fmtFloatCell(raw: string): string {
  const t = raw.trim();
  if (!/^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/.test(t)) return raw;
  const n = Number(t);
  if (!Number.isFinite(n)) return raw;
  const mantissa = t.split(/[eE]/)[0];
  const decimals = (mantissa.split('.')[1] || '').length;
  // Leave integers and already-compact numbers untouched; only long floats are shortened.
  if (!/[eE]/.test(t) && decimals <= 4) return raw;
  if (n === 0) return '0';
  const abs = Math.abs(n);
  if (abs >= 1e6 || abs < 1e-4) {
    const [m, e] = n.toExponential(2).split('e');
    return `${m.replace(/\.?0+$/, '')}e${e.replace(/^\+/, '')}`;
  }
  if (abs >= 1000) return n.toFixed(1);
  if (abs >= 100) return n.toFixed(2);
  if (abs >= 1) return n.toFixed(3);
  if (abs >= 0.001) return n.toFixed(4);
  return n.toPrecision(2).replace(/\.?0+$/, '');
}

function syncScrollHint(wrap: HTMLElement | null) {
  if (!wrap) return;
  const hint = wrap.previousElementSibling as HTMLElement | null;
  if (!hint || !hint.classList.contains('scroll-hint')) return;
  const overflow = wrap.scrollWidth > wrap.clientWidth + 1;
  hint.classList.toggle('show', overflow);
  hint.setAttribute('aria-hidden', overflow ? 'false' : 'true');
}

function tableHtml(data: any): string {
  if (!data.header?.length) return emptyState(tr('空表格', 'Empty table'));
  const rows: any[][] = data.rows || [];
  const colVals = (ci: number) => rows.map(r => String(r[ci] ?? '').trim());
  const isBool = data.header.map((_: any, ci: number) => { const v = colVals(ci).filter(x => x !== ''); return v.length > 0 && v.every(x => /^(true|false)$/i.test(x)); });
  const isNum = data.header.map((_: any, ci: number) => { const v = colVals(ci).filter(x => x !== ''); return v.length > 0 && v.every(x => /^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/.test(x)); });
  const head = data.header.map((h: string, ci: number) => `<th class="${isNum[ci] ? 'num' : ''}">${esc(h)}</th>`).join('');
  const body = rows.map((row, ri) => `<tr data-row="${ri}">` + row.map((v: any, ci: number) => {
    const raw = String(v ?? ''); const t = raw.trim();
    if (isBool[ci] && t !== '') {
      const yes = /^true$/i.test(t);
      return `<td class="flag" title="${esc(raw)}"><span class="cell-flag ${yes ? 'yes' : 'no'}">${icon(yes ? 'check' : 'x', 12)}<span>${yes ? tr('是', 'Yes') : tr('否', 'No')}</span></span></td>`;
    }
    const cls = [ci === 0 ? 'mono' : '', isNum[ci] ? 'mono num' : ''].filter(Boolean).join(' ');
    if (t === '') return `<td class="${cls}" title="${esc(raw)}"><span class="cell-empty">—</span></td>`;
    const shown = isNum[ci] ? fmtFloatCell(t) : raw;
    return `<td class="${cls}" title="${esc(raw)}">${esc(shown)}</td>`;
  }).join('') + '</tr>').join('');
  return `<table class="data-table"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
}

/* ---------- P5 交付目录浏览器 ---------- */
function renderArchive(c: HTMLElement, body: HTMLElement, r: any, figs: any[]) {
  const tree = r.tree || [];
  const job = S.currentRun;
  body.innerHTML = `<div class="archive-shell">
    <div class="tree-pane" id="tree-pane">${renderTreeNodes(tree, 0)}</div>
    <div class="preview-pane" id="preview-pane">${emptyState(tr('在左侧目录中点选一个编号或文件', 'Pick a numbered folder or a file on the left'), tr('选中目录即展开该卷图集；选中 .tsv 预览前 80 行。', 'Folders open their plate set; .tsv files preview the first 80 rows.'), 'folder-open')}</div>
  </div>`;
  const pane = $('#preview-pane')!;
  const showDir = (dir: any) => {
    const inside: any[] = [];
    const walk = (n: any) => { if (n.type === 'file') inside.push(n); (n.children || []).forEach(walk); };
    walk(dir);
    const dirFigs = figs.filter(f => inVolume(f, dir.name));
    pane.innerHTML = `<div class="pv-head"><div class="kicker">${tr('卷', 'Volume')}</div><h3 class="pv-title">${icon('folder-open', 16)} ${esc(dir.name)}</h3>
      <div class="small">${inside.length} ${tr('个文件', 'files')} · ${dirFigs.length} ${tr('张图版', 'plates')}</div></div>
      ${dirFigs.length ? `<div class="pv-plates">${dirFigs.map((f: any) => {
        const idx = figs.indexOf(f);
        return `<button type="button" class="fig-card mini" data-fig="${idx}" aria-label="Plate ${pad(idx + 1)} ${esc(f.title_zh)}"><span class="plate-frame"><img loading="lazy" src="${f.url}" alt="${esc(f.title_zh)}"/></span><span class="fc-body"><span class="fc-plate mono">Plate ${pad(idx + 1)}</span><span class="fc-title">${esc(f.title_zh)}</span></span></button>`;
      }).join('')}</div>` : `<p class="small">${tr('这一卷没有图版。', 'No plates in this folder.')}</p>`}
      ${inside.length ? `<ul class="pv-files">${inside.map((n: any) => `<li><button type="button" class="link-btn" data-open="${esc(n.path)}">${icon(/\\.png$/i.test(n.name) ? 'image' : /\\.(tsv|csv)/i.test(n.name) ? 'table' : /\\.html$/i.test(n.name) ? 'external' : 'file', 13)}<span class="mono">${esc(n.path)}</span><span class="small">${fmtBytes(n.size)}</span></button></li>`).join('')}</ul>` : ''}`;
    pane.querySelectorAll('.fig-card').forEach(b => b.addEventListener('click', () => {
      const idx = Number(b.getAttribute('data-fig'));
      const list = figs.map((f: any, i: number) => ({ f, idx: i }));
      openPlateViewer(job.id, list, idx, r);
    }));
    wireFileButtons(pane, job.id, figs, r);
  };
  const showFile = async (node: any) => {
    const low = node.name.toLowerCase();
    const figsByIdx = figs.findIndex(f => f.path === node.path);
    if (low.endsWith('.png') && figsByIdx >= 0) {
      openPlateViewer(job.id, figs.map((f: any, i: number) => ({ f, idx: i })), figsByIdx, r); return;
    }
    if (low.endsWith('.html')) { window.open(`/api/runs/${job.id}/file/${node.path.split('/').map(encodeURIComponent).join('/')}`, '_blank'); return; }
    if (/\.(tsv|csv)(\.gz)?$/i.test(node.name)) {
      pane.innerHTML = `<div class="pv-head"><div class="kicker">${tr('表格校样', 'Table proof')}</div><h3 class="pv-title">${esc(node.name)}</h3><div class="small mono">${esc(node.path)} · ${fmtBytes(node.size)}</div>
        <div class="pv-actions"><a class="btn secondary" href="/api/runs/${job.id}/file/${node.path.split('/').map(encodeURIComponent).join('/')}?download=1">${icon('download', 14)}${tr('导出原文件', 'Download')}</a></div></div>
        <div class="scroll-hint mono" aria-hidden="true">${tr('横滑查看更多列 →', 'Swipe to see more columns →')}</div>
        <div class="table-wrap" id="tree-table">${skeletonBlock(4)}</div>`;
      try {
        const data = await api(`/api/runs/${job.id}/tables/${node.path.split('/').map(encodeURIComponent).join('/')}?limit=80`);
        const tt = $('#tree-table'); if (tt) { tt.innerHTML = tableHtml(data); syncScrollHint(tt); }
      } catch (e: any) { const tt = $('#tree-table'); if (tt) tt.innerHTML = errorStrip(tr('读取失败', 'Read failed'), e.message); }
      return;
    }
    try {
      const txt = await (await fetch(`/api/runs/${job.id}/file/${node.path.split('/').map(encodeURIComponent).join('/')}`)).text();
      let pretty = txt; try { pretty = JSON.stringify(JSON.parse(txt), null, 2); } catch (e) {}
      pane.innerHTML = `<div class="pv-head"><div class="kicker">${tr('文件', 'File')}</div><h3 class="pv-title">${esc(node.name)}</h3><div class="small mono">${esc(node.path)} · ${fmtBytes(node.size)}</div>
        <div class="pv-actions"><a class="btn secondary" href="/api/runs/${job.id}/file/${node.path.split('/').map(encodeURIComponent).join('/')}?download=1">${icon('download', 14)}${tr('导出原文件', 'Download')}</a></div></div>
        <pre class="text-preview">${esc(pretty.slice(0, 8000))}</pre>`;
    } catch (e: any) { pane.innerHTML = errorStrip(tr('预览失败', 'Preview failed'), e.message); }
  };
  body.querySelectorAll('.tree-dir > summary').forEach(s => s.addEventListener('click', (ev) => {
    ev.preventDefault();
    const det = s.parentElement as HTMLDetailsElement;
    det.open = !det.open;
    const dirPath = det.getAttribute('data-dir') || '';
    const dirNode = findNode(tree, dirPath);
    if (det.open && dirNode) {
      body.querySelectorAll('.tree-dir.open, .tree-file.active').forEach(x => x.classList.remove('open', 'active'));
      det.classList.add('open'); showDir(dirNode);
    }
  }));
  body.querySelectorAll('.tree-file').forEach(b => b.addEventListener('click', () => {
    body.querySelectorAll('.tree-dir.open, .tree-file.active').forEach(x => x.classList.remove('open', 'active'));
    (b.closest('details') as HTMLElement | null)?.classList.add('open');
    b.classList.add('active');
    const path = b.getAttribute('data-path')!;
    const node = findNode(tree, path); if (node) showFile(node);
  }));
}
function findNode(nodes: any[], path: string): any {
  for (const n of nodes) { if (n.path === path) return n; if (n.children) { const r = findNode(n.children, path); if (r) return r; } }
  return null;
}
function renderTreeNodes(nodes: any[], depth: number): string {
  return (nodes || []).map(n => {
    if (n.type === 'dir') {
      return `<details class="tree-dir" data-dir="${esc(n.path)}"><summary><span class="td-chev">${icon('chevron-right', 12)}</span><span class="td-ic">${icon(/^\d/.test(n.name) ? 'folder' : 'folder', 13)}</span><span class="td-name">${esc(n.name)}</span></summary>${renderTreeNodes(n.children || [], depth + 1)}</details>`;
    }
    return `<button type="button" class="tree-file" data-path="${esc(n.path)}" title="${esc(n.path)}"><span class="tf-ic">${icon(/\.png$/i.test(n.name) ? 'image' : /\.(tsv|csv)/i.test(n.name) ? 'table' : /\.html$/i.test(n.name) ? 'external' : 'file', 12)}</span><span class="tf-name">${esc(n.name)}</span><span class="tf-size">${fmtBytes(n.size)}</span></button>`;
  }).join('');
}
function wireFileButtons(scope: HTMLElement, runId: string, figs: any[], r: any) {
  scope.querySelectorAll('[data-open]').forEach(b => b.addEventListener('click', () => {
    const path = b.getAttribute('data-open')!;
    const node = { name: path.split('/').pop(), path, type: 'file', size: 0 };
    // 复用目录内文件的点击逻辑：直接触发同路径的树节点
    const target = document.querySelector(`.tree-file[data-path="${CSS.escape(path)}"]`) as HTMLElement | null;
    if (target) target.click();
  }));
}

/* ---------- P4 图版检视 Plate Viewer（键盘 ←/→ 翻页，Esc 合上） ---------- */
function openPlateViewer(runId: string, list: { f: any; idx: number }[], pos: number, r: any) {
  const root = $('#modal-root')!;
  S.viewer = { list, pos, open: true, runId };
  document.body.classList.add('viewer-open');
  const render = () => {
    const total = list.length;
    const cur = list[S.viewer.pos];
    if (!cur) { close(); return; }
    const f = cur.f;
    const verify = r?.verify?.summary || r?.verify?.verify?.summary;
    const stamp = verify && !(verify.refuted > 0) ? `<span class="stamp ok">${icon('check', 12)} ${tr('已核对', 'verified')} ${verify.verified ?? 0}/${verify.total ?? ((verify.verified ?? 0) + (verify.refuted ?? 0))}</span>` : `<span class="stamp">${icon('info', 12)} ${tr('见核对条', 'see proof strip')}</span>`;
    const en = S.lang === 'en';
    const cap = en ? (f.caption_en || f.caption_zh || '') : (f.caption_zh || f.caption_en || '');
    const how = en ? (f.how_to_read_en || f.how_to_read_zh || cap) : (f.how_to_read_zh || f.how_to_read_en || cap);
    root.innerHTML = `<div class="lightbox" id="lightbox" role="dialog" aria-modal="true" aria-label="Plate ${cur.idx + 1}">
      <div class="viewer">
        <div class="viewer-bar">
          <span class="v-run">${esc(cur.f.title_en || S.currentRun?.name || '')} <span class="v-range">Plates 01–${pad(figsOf(r).length)}</span></span>
          <span class="v-page mono">Plate ${pad(cur.idx + 1)} / ${pad(figsOf(r).length || total)}</span>
          <span class="v-nav">
            <button type="button" class="btn ghost" data-nav="-1" aria-label="${tr('上一张', 'Previous plate')}">${icon('arrow-left', 14)} ${tr('上一张', 'Prev')}</button>
            <button type="button" class="btn ghost" data-nav="1" aria-label="${tr('下一张', 'Next plate')}">${tr('下一张', 'Next')} ${icon('arrow-right', 14)}</button>
          </span>
          <span class="v-keys micro-label">← / → ${tr('翻页', 'flip')} · Esc ${tr('合上', 'close')}</span>
          <button type="button" class="btn secondary" id="close-lightbox">${icon('x', 14)} ${tr('合上', 'Close')}</button>
        </div>
        <div class="viewer-stage"><img src="${f.url}" alt="${esc(f.title_zh)}"/></div>
        <div class="viewer-caption">
          <div class="vc-head"><span class="plate-tag">Plate ${pad(cur.idx + 1)}</span><h3>${esc(en ? (f.title_en || f.title_zh) : f.title_zh)}</h3>${stamp}</div>
          <dl class="vc-rows">
            <dt>${tr('标题', 'Title')} <em>Title</em></dt><dd>${esc(f.title_zh)}${f.title_en ? ` <span class="en">/ ${esc(f.title_en)}</span>` : ''}</dd>
            <dt>${tr('方法', 'Method')} <em>Method</em></dt><dd>${esc(cap || tr('见交付包 Methods 与 figures_manifest.json 的 caption 字段。', 'See Methods in the delivery and caption in figures_manifest.json.'))}</dd>
            <dt>${tr('如何阅读', 'How to read')} <em>Read</em></dt><dd>${esc(how || '—')}</dd>
            <dt>${tr('数据文件', 'Data file')} <em>Data</em></dt><dd class="mono">${esc(f.path)}</dd>
          </dl>
          <div class="vc-actions">
            <a class="btn secondary" href="${f.url}?download=1">${icon('download', 14)}${tr('下载原图', 'Download PNG')}</a>
            ${r?.report_url ? `<a class="btn secondary" href="${r.report_url}" target="_blank" rel="noopener">${icon('pdf', 14)}${tr('打开报告', 'Open report')} ↗</a>` : ''}
          </div>
        </div>
      </div>
    </div>`;
    $('#close-lightbox')?.addEventListener('click', close);
    $$('[data-nav]', root).forEach(b => b.addEventListener('click', () => { S.viewer.pos = (S.viewer.pos + Number(b.getAttribute('data-nav')) + total) % total; render(); }));
    $('#lightbox')?.addEventListener('click', (e: any) => { if (e.target.id === 'lightbox') close(); });
  };
  const close = () => { S.viewer.open = false; root.innerHTML = ''; document.body.classList.remove('viewer-open'); document.removeEventListener('keydown', onKey); };
  const onKey = (e: KeyboardEvent) => {
    if (!S.viewer.open) return;
    if (e.key === 'Escape') { e.preventDefault(); close(); }
    else if (e.key === 'ArrowRight') { e.preventDefault(); S.viewer.pos = (S.viewer.pos + 1) % list.length; render(); }
    else if (e.key === 'ArrowLeft') { e.preventDefault(); S.viewer.pos = (S.viewer.pos - 1 + list.length) % list.length; render(); }
  };
  document.addEventListener('keydown', onKey);
  render();
}
function figsOf(r: any): any[] { return r?.figures || []; }

/* ---------- 交互图（Plotly，共享 omicsflow_plate 色板与字体） ---------- */
async function renderInteractivePlot(runId: string) {
  const box = $('#plot-box'); if (!box) return;
  try {
    const data = await api(`/api/runs/${runId}/plotdata`);
    const points = data.points || [];
    const cats = [...new Set(points.map((p: any) => String(p.c)))] as string[];
    const css = getComputedStyle(document.documentElement);
    const paper = css.getPropertyValue('--paper-3').trim() || '#fffdf8';
    const ink = css.getPropertyValue('--ink').trim() || '#181715';
    const muted = css.getPropertyValue('--muted').trim() || '#67635a';
    const rule = css.getPropertyValue('--rule').trim() || '#d8d2c4';
    const accent = css.getPropertyValue('--accent').trim() || '#8c2f1b';
    const SYMBOLS = ['circle', 'square', 'diamond', 'triangle-up', 'cross', 'x', 'star', 'triangle-down'];
    const isDark = document.documentElement.getAttribute('data-theme') === 'dark';
    // 受控簇配色：取 omicsflow_plate 分类色板（暖纸浆料版 Okabe–Ito 顺序）；点形与下方 HTML 图例块一一对应。
    // 深色纸面上统一向纸底色提亮，避免暗底不可辨，同时不新增强调色。
    const clusterColors = PALETTE.map(c => isDark ? blendHex(c, paper, 0.42) : c);
    const markEdge = isDark ? '#14130f' : paper;
    const traces = cats.map((c, i) => {
      const pts = points.filter((p: any) => String(p.c) === c);
      return {
        x: pts.map((p: any) => p.x), y: pts.map((p: any) => p.y), mode: 'markers',
        type: points.length > 50000 ? 'scattergl' : 'scatter', name: c,
        marker: { size: 5, opacity: 0.88, color: clusterColors[i % clusterColors.length], symbol: SYMBOLS[i % SYMBOLS.length], line: { width: 0.9, color: markEdge } },
        hovertemplate: `<b>${esc(c)}</b><br>${esc(data.x_label || 'x')}=%{x:.2f}<br>${esc(data.y_label || 'y')}=%{y:.2f}<extra></extra>`,
        visible: true,
      };
    });
    const layout: any = {
      colorway: clusterColors,
      title: { text: data.title, font: { family: 'Source Serif 4, Noto Serif SC, serif', size: 16, color: ink }, x: 0.01, xanchor: 'left' },
      xaxis: { title: { text: data.x_label, font: { size: 13, color: muted } }, gridcolor: rule, linecolor: rule, tickfont: { color: muted, size: 11 }, zeroline: false, gridwidth: 0.6, showline: true },
      yaxis: { title: { text: data.y_label, font: { size: 13, color: muted } }, gridcolor: rule, linecolor: rule, tickfont: { color: muted, size: 11 }, zeroline: false, gridwidth: 0.6, showline: true },
      paper_bgcolor: paper, plot_bgcolor: paper,
      font: { family: 'IBM Plex Sans, Noto Sans SC, sans-serif', size: 12, color: ink },
      margin: { l: 56, r: 24, t: 52, b: 52 },
      showlegend: false, hovermode: 'closest',
      hoverlabel: { bgcolor: ink, bordercolor: ink, font: { family: 'IBM Plex Mono, Noto Sans SC, monospace', size: 11, color: paper } },
      modebar: { bgcolor: 'rgba(0,0,0,0)', color: muted, activecolor: accent },
    };
    box.innerHTML = '';
    // @ts-ignore
    Plotly.newPlot('plot-box', traces, layout, { responsive: true, displaylogo: false });
    const legend = $('#plot-legend');
    if (legend) {
      legend.innerHTML = cats.map((c, i) => `<button type="button" class="plot-chip on" data-cat="${esc(c)}" aria-pressed="true" title="${tr('点击隐藏/显示该簇', 'Click to hide/show cluster')}"><i class="sw sym-${SYMBOLS[i % SYMBOLS.length]}" style="--sw:${clusterColors[i % clusterColors.length]}"></i><span class="mono">${esc(c)}</span><span class="plot-n">n=${points.filter((p: any) => String(p.c) === c).length}</span></button>`).join('');
      const vis = cats.map(() => true);
      legend.querySelectorAll('.plot-chip').forEach((btn, i) => btn.addEventListener('click', () => {
        vis[i] = !vis[i]; btn.classList.toggle('on', vis[i]); btn.setAttribute('aria-pressed', String(vis[i]));
        // @ts-ignore
        Plotly.restyle('plot-box', { visible: vis }, [i]);
      }));
    }
    $('#plot-all')?.addEventListener('click', () => {
      cats.forEach((_, i) => { legend?.querySelectorAll('.plot-chip')[i]?.classList.add('on'); });
      // @ts-ignore
      Plotly.restyle('plot-box', { visible: cats.map(() => true) });
    });
    $('#plot-reset')?.addEventListener('click', () => {
      // @ts-ignore
      Plotly.relayout('plot-box', { 'xaxis.autorange': true, 'yaxis.autorange': true });
    });
  } catch (e: any) { box.innerHTML = errorStrip(tr('交互图加载失败', 'Interactive plot failed'), e.message, tr('重试或打开自包含 HTML。', 'Retry or open the standalone HTML.')); }
}

/* ============================================================
   P8 与诺禾对照（原型⑥ 对照账页）
   ============================================================ */
async function loadCompat() { try { S.compat = await api('/api/compat'); } catch (e) { S.compat = { items: [], counts: { yes: 0, partial: 0, no: 0 } }; } if (S.view === 'compat') renderCenter(); }
function renderCompat(c: HTMLElement) {
  const data = S.compat || { items: [], counts: { yes: 0, partial: 0, no: 0 } };
  const counts = data.counts || {};
  const items: any[] = data.items || [];
  const mods = ['all', ...Array.from(new Set(items.map((it: any) => String(it.modality))))];
  const shown = S.compatFilter === 'all' ? items : items.filter((it: any) => String(it.modality) === S.compatFilter);
  const label = (s: string) => s === 'yes' ? tr('有', 'Yes') : s === 'partial' ? tr('部分', 'Partial') : tr('无', 'No');
  const mark = (s: string) => s === 'yes' ? icon('check', 12) : s === 'partial' ? icon('alert', 12) : icon('x', 12);
  c.innerHTML = `
    <div class="scroll-head">
      <div class="kicker">${tr('覆盖对照', 'Coverage')} · ${tr('诚实差距清单', 'honest gap list')}</div>
      <h1 class="display">${tr('与诺禾标准模块对照', 'Compare with standard modules')}</h1>
      <p class="lede">${tr('逐项对照诺禾致源标准模块清单，如实呈现“有 / 部分 / 无”，供演示与报价使用；没有的模块不写成有。', 'Item-by-item against the standard deliverable list, honestly showing yes / partial / no; nothing missing is written as present.')}</p>
    </div>
    <div class="count-row" aria-label="${tr('覆盖计数', 'coverage counts')}">
      <div class="count-item"><div class="num yes">${counts.yes ?? 0}</div><div class="lbl">${tr('有', 'YES')}</div></div>
      <div class="count-item"><div class="num partial">${counts.partial ?? 0}</div><div class="lbl">${tr('部分', 'PARTIAL')}</div></div>
      <div class="count-item"><div class="num no">${counts.no ?? 0}</div><div class="lbl">${tr('无', 'NO')}</div></div>
      <div class="count-note small">${data.source ? `${tr('来源', 'Source')}：<span class="mono">${esc(data.source)}</span>${data.updated ? ` · ${tr('更新', 'updated')} ${esc(data.updated)}` : ''}` : ''}<br>${tr('“无”项的缺口与路线图写在说明列。', 'Gaps and roadmaps for “No” are written in the note column.')}</div>
    </div>
    <div class="filter-row" role="tablist" aria-label="${tr('按模态筛选', 'Filter by modality')}">
      <span class="filter-label">${tr('模态', 'Modality')}</span>
      ${mods.map(m => `<button type="button" class="filter-chip ${S.compatFilter === m ? 'on' : ''}" data-modfilter="${esc(m)}">${m === 'all' ? tr('全部', 'All') : esc(m)}</button>`).join('')}
    </div>
    <div class="table-wrap compat-wrap"><table class="compat-table"><thead><tr><th style="width:112px">${tr('模态', 'Modality')}</th><th>${tr('诺禾标准模块 / 能力', 'Standard module')}</th><th style="width:92px">${tr('状态', 'Status')}</th><th>${tr('说明与依据', 'Note & evidence')}</th></tr></thead>
      <tbody>${(() => {
        const groups: { mod: string; items: any[] }[] = [];
        for (const it of shown) {
          const mod = String(it.modality);
          const last = groups[groups.length - 1];
          if (last && last.mod === mod) last.items.push(it); else groups.push({ mod, items: [it] });
        }
        return groups.map(g => {
          const n = (s: string) => g.items.filter((x: any) => x.status === s).length;
          const head = `<tr class="group-row"><td colspan="4"><span class="grp-mod mono">${esc(g.mod)}</span><span class="grp-meta">${g.items.length} ${tr('项', 'items')} · <span class="gm-yes">${tr('有', 'yes')} ${n('yes')}</span> / <span class="gm-part">${tr('部分', 'partial')} ${n('partial')}</span> / <span class="gm-no">${tr('无', 'no')} ${n('no')}</span></span></td></tr>`;
          const rows = g.items.map((it: any, i: number) => `<tr>
            <td class="mono grp-cell" data-label="${tr('模态', 'Modality')}">${i === 0 ? esc(it.modality) : ''}</td><td data-label="${tr('模块 / 能力', 'Module')}">${esc(it.module)}</td>
            <td data-label="${tr('状态', 'Status')}"><span class="stamp ${esc(it.status)}">${mark(it.status)} ${label(it.status)}</span></td>
            <td class="small" data-label="${tr('说明与依据', 'Note & evidence')}">${esc(it.note || '')}</td></tr>`).join('');
          return head + rows;
        }).join('');
      })()}
      </tbody></table></div>`;
  c.querySelectorAll('[data-modfilter]').forEach(b => b.addEventListener('click', () => { S.compatFilter = b.getAttribute('data-modfilter')!; renderCompat(c); }));
}

/* ============================================================
   P9 设置（原型⑦ 版权页）
   ============================================================ */
async function loadSettings() { try { S.settings = await api('/api/settings'); } catch (e) {} if (S.view === 'settings') renderCenter(); }
function renderSettings(c: HTMLElement) {
  const s = S.settings;
  const head = `<div class="scroll-head"><div class="kicker">${tr('版权页', 'Colophon')}</div><h1 class="display">${tr('设置', 'Settings')}</h1>
    <p class="lede">${tr('语言、主题、本机路径与环境自检。工作台仅绑定 127.0.0.1，所有文件与日志都在本机工作区。', 'Language, theme, local paths and environment self-check. The workbench binds to 127.0.0.1 only.')}</p></div>`;
  if (!s) { c.innerHTML = head + skeletonBlock(4); return; }
  const pkgs = Object.entries(s.packages || {}).map(([k, v]) => `<dt>${esc(k)}</dt><dd class="mono">${esc(v ?? tr('未安装', 'not installed'))}</dd>`).join('');
  c.innerHTML = head + `
    <section class="setting-block">
      <h3>${tr('语言与主题', 'Language & theme')}</h3>
      <div class="radio-rows">
        <div class="radio-row" role="radiogroup" aria-label="${tr('语言', 'Language')}">
          <span class="micro-label">${tr('语言', 'Language')}</span>
          <label class="of-radio"><input type="radio" name="of-lang" value="zh" class="visually-hidden" ${S.lang === 'zh' ? 'checked' : ''}/><span class="of-radio-dot">${icon('check', 11)}</span><span>中文</span></label>
          <label class="of-radio"><input type="radio" name="of-lang" value="en" class="visually-hidden" ${S.lang === 'en' ? 'checked' : ''}/><span class="of-radio-dot">${icon('check', 11)}</span><span>English</span></label>
          <span class="small">${tr('界面标签切换；交付报告本身为中英双语。', 'Switches UI labels; reports stay bilingual.')}</span>
        </div>
        <div class="radio-row" role="radiogroup" aria-label="${tr('主题', 'Theme')}">
          <span class="micro-label">${tr('主题', 'Theme')}</span>
          <label class="of-radio"><input type="radio" name="of-theme" value="light" class="visually-hidden" ${S.theme === 'light' ? 'checked' : ''}/><span class="of-radio-dot">${icon('check', 11)}</span><span>${tr('纸面（浅）', 'Paper (light)')}</span></label>
          <label class="of-radio"><input type="radio" name="of-theme" value="dark" class="visually-hidden" ${S.theme === 'dark' ? 'checked' : ''}/><span class="of-radio-dot">${icon('check', 11)}</span><span>${tr('铅字夜校（深）', 'Night press (dark)')}</span></label>
        </div>
      </div>
    </section>
    <section class="setting-block">
      <h3>${tr('环境自检', 'Environment self-check')}</h3>
      <dl class="kv">
        <dt>OmicsFlow</dt><dd class="mono">${esc(s.version)}</dd>
        <dt>Python</dt><dd class="mono">${esc(s.python)}<span class="path-block path-break muted" title="${esc(s.python_exe)}">${pathHtml(s.python_exe)}</span></dd>
        <dt>R</dt><dd class="mono">${esc(s.r_version || tr('未检测到 Rscript', 'Rscript not found'))}</dd>
        <dt>${tr('仓库路径', 'Repository')}</dt><dd class="mono"><span class="path-block path-break" title="${esc(s.repo_root)}">${pathHtml(s.repo_root)}</span></dd>
        <dt>${tr('本机工作区', 'Workspace')}</dt><dd class="mono"><span class="path-block path-break" title="${esc(s.workspace)}">${pathHtml(s.workspace)}</span></dd>
        <dt>${tr('绑定', 'Binding')}</dt><dd class="mono">127.0.0.1 ${tr('（仅本机；不对外开放）', '(loopback only)')}</dd>
        ${pkgs}
      </dl>
    </section>
    <section class="setting-block">
      <h3>API ${tr('端点', 'endpoints')}</h3>
      <p class="endpoint-list">${(s.endpoints || []).map((e: string) => `<span class="mono">${esc(e)}</span>`).join('<span class="sep">·</span>')}</p>
    </section>`;
  c.querySelectorAll('input[name="of-lang"]').forEach(el => el.addEventListener('change', (e: any) => {
    S.lang = e.target.value; localStorage.setItem('of_lang', S.lang); applyTheme(); renderMasthead(); renderNav(); renderRails(); renderSettings(c);
  }));
  c.querySelectorAll('input[name="of-theme"]').forEach(el => el.addEventListener('change', (e: any) => {
    S.theme = e.target.value; localStorage.setItem('of_theme', S.theme); applyTheme(); renderMasthead(); renderSettings(c);
  }));
}

/* ============================================================
   boot
   ============================================================ */
async function refreshRuns() { try { const data = await api('/api/projects'); S.runs = data.runs || []; renderRails(); } catch (e) { console.error(e); } }

function wireGlobal() {
  window.addEventListener('resize', () => { $$('.table-wrap').forEach((w) => syncScrollHint(w)); });
  window.addEventListener('online', () => { S.offline = false; renderMasthead(); toast(tr('已恢复连接', 'Back online'), 'ok'); });
  window.addEventListener('offline', () => { S.offline = true; renderMasthead(); toast(tr('已离线：分析运行与上传不可用，已加载的交付包仍可浏览', 'Offline: loaded deliveries remain browsable'), 'warn'); });
}

async function boot() {
  applyTheme();
  wireGlobal();
  renderSkeleton();
  try { S.meta = await api('/api/meta'); } catch (e) { console.error(e); }
  try { S.settings = await api('/api/settings'); } catch (e) {}
  await refreshRuns();
  const m = location.search.match(/[?&]run=([0-9a-fA-F]{4,16})/);
  if (m) { await openRun(m[1]); }
  else { renderCenter(); renderRails(); }
  setInterval(() => { if (S.view !== 'run') { refreshRunsQuiet(); } }, 5000);
}
boot();