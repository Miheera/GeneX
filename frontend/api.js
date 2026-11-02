import { state } from './store.js';

export const API_BASE = '';

/* ═══════════════════════════════════════════════════════════════════
   UTILS
═══════════════════════════════════════════════════════════════════ */
export async function apiFetch(url, options = {}) {
    const method = (options.method || 'GET').toUpperCase();
    const headers = new Headers(options.headers || {});
    if (!['GET', 'HEAD', 'OPTIONS'].includes(method)) headers.set('X-GenX-Request', '1');
    return fetch(url, { ...options, headers, credentials: 'include' });
}

async function jsonApi(url, options = {}) {
    const response = await apiFetch(url, options);
    let payload;
    try { payload = await response.json(); }
    catch { payload = {}; }
    if (!response.ok) throw new Error(payload.detail || `Request failed (HTTP ${response.status})`);
    return payload;
}

export async function getCandidates(cancer = state.activeCancer || 'breast') {
    // This endpoint returns the complete candidate table; filters stay client-side.
    try {
        return await jsonApi(`${API_BASE}/api/candidates?cancer=${encodeURIComponent(cancer)}`, {
            signal: AbortSignal.timeout(20000),
        });
    } catch (error) {
        if (error?.name === 'TimeoutError' || error?.name === 'AbortError') {
            throw new Error(`Loading the ${cancer} candidate table timed out. Check that the GenX server is responding, then retry.`);
        }
        throw error;
    }
}

export function getSeedGenes(cancer = state.activeCancer || 'breast') {
    return jsonApi(`${API_BASE}/api/config/seeds?cancer=${encodeURIComponent(cancer)}`).then(payload => Array.isArray(payload.seed_genes) ? payload.seed_genes : []);
}

export function getCancerConfigurations() {
    return jsonApi(`${API_BASE}/api/config/cancers`);
}

export function simulateGene(geneSymbol, cancer = state.activeCancer || 'breast') {
    return jsonApi(`${API_BASE}/api/candidates/${encodeURIComponent(geneSymbol)}/simulate?cancer=${encodeURIComponent(cancer)}`, { method: 'POST' });
}

export function getPathwayEnrichment(genes, { cancer = state.activeCancer || 'breast', analysisType = 'knockout', context = '' } = {}) {
    return jsonApi(`${API_BASE}/api/analysis/pathway-enrichment`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ genes, cancer, analysis_type: analysisType, context }),
    });
}

export async function downloadDossierPdf(gene, cancer = state.activeCancer || 'breast') {
    const response = await apiFetch(`${API_BASE}/api/export/dossier-pdf`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ gene, cancer }),
    });
    if (!response.ok) {
        let payload = {};
        try { payload = await response.json(); } catch { /* handled below */ }
        throw new Error(payload.detail || `Request failed (HTTP ${response.status})`);
    }
    const url = URL.createObjectURL(await response.blob());
    const link = document.createElement('a');
    link.href = url;
    link.download = `genx-${cancer}-${gene}-target-brief.pdf`;
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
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
