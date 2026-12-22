import { icon } from './icons';

export const esc = (s: any) => String(s ?? '').replace(/[&<>"']/g, (c: string) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c] as string));
export const $ = (sel: string, root: ParentNode = document) => root.querySelector(sel) as HTMLElement | null;
export const $$ = (sel: string, root: ParentNode = document) => Array.from(root.querySelectorAll(sel)) as HTMLElement[];

export function fmtBytes(n: number | null | undefined): string {
  if (n == null) return '';
  if (n < 1024) return `${n} B`;
  if (n < 1024 * 1024) return `${(n / 1024).toFixed(n < 10240 ? 1 : 0)} KB`;
  return `${(n / 1024 / 1024).toFixed(1)} MB`;
}

/* ---------- toast（右下角直角条，1500ms 自动消失，role=status） ---------- */
let toastTimer: any = null;
export function toast(msg: string, kind: 'info' | 'ok' | 'warn' | 'bad' = 'info') {
  let host = $('#toast-host');
  if (!host) {
    host = document.createElement('div');
    host.id = 'toast-host';
    host.setAttribute('aria-live', 'polite');
    document.body.appendChild(host);
  }
  host.innerHTML = `<div class="toast ${kind}" role="status">${icon(kind === 'ok' ? 'check' : kind === 'bad' ? 'x' : kind === 'warn' ? 'alert' : 'info', 14)}<span>${esc(msg)}</span></div>`;
  requestAnimationFrame(() => host!.firstElementChild?.classList.add('show'));
  if (toastTimer) clearTimeout(toastTimer);
  toastTimer = setTimeout(() => { if (host) host.innerHTML = ''; }, 1800);
}

/* ---------- confirm dialog（自绘，替代 window.confirm） ---------- */
export function confirmDialog(title: string, body: string, okLabel = '确认', cancelLabel = '取消'): Promise<boolean> {
  return new Promise((resolve) => {
    const root = $('#modal-root') || document.body;
    const wrap = document.createElement('div');
    wrap.className = 'modal-layer';
    wrap.innerHTML = `<div class="dialog" role="dialog" aria-modal="true" aria-label="${esc(title)}">
      <h3 class="dlg-title">${esc(title)}</h3>
      <p class="dlg-body">${esc(body)}</p>
      <div class="dlg-actions"><button class="btn secondary" data-act="cancel">${esc(cancelLabel)}</button><button class="btn" data-act="ok">${esc(okLabel)}</button></div>
    </div>`;
    root.appendChild(wrap);
    const prevFocus = document.activeElement as HTMLElement | null;
    const close = (v: boolean) => { wrap.remove(); document.removeEventListener('keydown', onKey); prevFocus?.focus?.(); resolve(v); };
    const onKey = (e: KeyboardEvent) => { if (e.key === 'Escape') close(false); if (e.key === 'Enter') close(true); };
    wrap.querySelector('[data-act="ok"]')?.addEventListener('click', () => close(true));
    wrap.querySelector('[data-act="cancel"]')?.addEventListener('click', () => close(false));
    wrap.addEventListener('click', (e) => { if (e.target === wrap) close(false); });
    document.addEventListener('keydown', onKey);
    (wrap.querySelector('[data-act="ok"]') as HTMLElement)?.focus();
  });
}

/* ---------- 自绘下拉（role=listbox；键盘 ↑↓/Enter/Esc） ---------- */
export function selectMarkup(key: string, options: [string, string][], value: string): string {
  const cur = options.find(o => o[0] === value) || options[0];
  return `<div class="of-select" data-select="${esc(key)}">
    <button type="button" class="of-select-trigger" role="combobox" aria-haspopup="listbox" aria-expanded="false" aria-label="${esc(key)}">
      <span class="of-select-value">${esc(cur?.[1] ?? value)}</span><span class="of-select-arrow" aria-hidden="true">${icon('chevron-down', 12)}</span>
    </button>
    <ul class="of-select-menu" role="listbox" hidden>
      ${options.map(([v, l]) => `<li role="option" class="of-option ${v === value ? 'selected' : ''}" data-value="${esc(v)}" aria-selected="${v === value}">${icon('check', 13)}<span>${esc(l)}</span></li>`).join('')}
    </ul>
  </div>`;
}

export function wireSelects(root: HTMLElement, onChange: (key: string, value: string) => void) {
  const closeAll = () => $$('.of-select-menu', root).forEach(m => { m.hidden = true; m.parentElement?.classList.remove('open'); m.parentElement?.querySelector('.of-select-trigger')?.setAttribute('aria-expanded', 'false'); });
  $$('.of-select', root).forEach((sel) => {
    const key = sel.getAttribute('data-select')!;
    const trigger = $('.of-select-trigger', sel)!;
    const menu = $('.of-select-menu', sel)!;
    const opts = $$('.of-option', menu);
    let idx = Math.max(0, opts.findIndex(o => o.classList.contains('selected')));
    trigger.addEventListener('click', (e) => {
      e.stopPropagation();
      const open = menu.hidden;
      closeAll();
      if (open) { menu.hidden = false; sel.classList.add('open'); trigger.setAttribute('aria-expanded', 'true'); opts[idx]?.focus?.(); }
    });
    trigger.addEventListener('keydown', (e: any) => {
      if (e.key === 'ArrowDown' || e.key === 'Enter' || e.key === ' ') { e.preventDefault(); menu.hidden = false; sel.classList.add('open'); trigger.setAttribute('aria-expanded', 'true'); opts[idx]?.focus?.(); }
    });
    opts.forEach((opt, i) => {
      opt.tabIndex = -1;
      const choose = () => {
        const v = opt.getAttribute('data-value')!;
        opts.forEach(o => { o.classList.remove('selected'); o.setAttribute('aria-selected', 'false'); });
        opt.classList.add('selected'); opt.setAttribute('aria-selected', 'true');
        $('.of-select-value', trigger)!.textContent = opt.textContent || '';
        closeAll(); onChange(key, v);
      };
      opt.addEventListener('click', (e) => { e.stopPropagation(); choose(); });
      opt.addEventListener('keydown', (e: any) => {
        if (e.key === 'ArrowDown') { e.preventDefault(); idx = (i + 1) % opts.length; opts[idx].focus(); }
        else if (e.key === 'ArrowUp') { e.preventDefault(); idx = (i - 1 + opts.length) % opts.length; opts[idx].focus(); }
        else if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); choose(); }
        else if (e.key === 'Escape') { e.preventDefault(); closeAll(); trigger.focus(); }
      });
    });
  });
  if (!(root as any)._ofSelectDocWired) {
    (root as any)._ofSelectDocWired = true;
    document.addEventListener('click', () => $$('.of-select-menu').forEach(m => { m.hidden = true; m.parentElement?.classList.remove('open'); m.parentElement?.querySelector('.of-select-trigger')?.setAttribute('aria-expanded', 'false'); }));
  }
}

/* ---------- 空态 / 骨架 / 错误 小件 ---------- */
export function emptyState(title: string, note = '', glyph = 'image'): string {
  return `<div class="empty-state">
    <div class="empty-art">${icon('image', 34)}${icon('folder', 22)}</div>
    <div class="empty-title">${esc(title)}</div>
    ${note ? `<div class="empty-note">${esc(note)}</div>` : ''}
  </div>`;
}
export function skeletonBlock(lines = 3): string {
  return `<div class="skeleton" aria-busy="true">${Array.from({ length: lines }).map((_, i) => `<div class="sk-line" style="width:${[92, 74, 58, 84][i % 4]}%"></div>`).join('')}</div>`;
}
export function errorStrip(title: string, detail = '', next = ''): string {
  return `<div class="strip bad" role="alert">${icon('alert', 15)}<div><strong>${esc(title)}</strong>${detail ? `<div class="strip-detail">${esc(detail)}</div>` : ''}${next ? `<div class="strip-next">下一步：${esc(next)}</div>` : ''}</div></div>`;
}