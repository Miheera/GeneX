import { state } from './store.js';

export const API_BASE = '';

/* ═══════════════════════════════════════════════════════════════════
   UTILS
═══════════════════════════════════════════════════════════════════ */
export async function apiFetch(url, options = {}) {
    return fetch(url, { credentials: 'include', ...options });
}

export function fmt(n, digits = 4) {
    if (n == null || !isFinite(n)) return '—';
    return Number(n).toFixed(digits);
}
export function fmtPct(n, digits = 2) {
    if (n == null || !isFinite(n)) return '—';
    return Number(n).toFixed(digits) + '%';
}

export function showTooltip(html, event) {
    state.tooltip.innerHTML = html;
    state.tooltip.style.display = 'block';
    state.tooltip.setAttribute('aria-hidden', 'false');
    moveTooltip(event);
}
export function moveTooltip(event) {
    const pad = 14;
    let left = event.clientX + pad;
    let top  = event.clientY - 10;
    if (left + 210 > window.innerWidth)  left = event.clientX - 210 - pad;
    if (top  + 100 > window.innerHeight) top  = event.clientY - 100;
    state.tooltip.style.left = left + 'px';
    state.tooltip.style.top  = top  + 'px';
}
export function hideTooltip() {
    state.tooltip.style.display = 'none';
    state.tooltip.setAttribute('aria-hidden', 'true');
}

export function setElem(id, txt) {
    const el = document.getElementById(id);
    if (el) el.textContent = txt;
}
export function showElem(id)   { const el = document.getElementById(id); if (el) el.hidden = false; }
export function hideElem(id)   { const el = document.getElementById(id); if (el) el.hidden = true;  }
export function showError(id, msg) { const el = document.getElementById(id); if (el) { el.textContent = msg; el.hidden = false; } }
export function hideError(id)      { const el = document.getElementById(id); if (el) el.hidden = true; }
