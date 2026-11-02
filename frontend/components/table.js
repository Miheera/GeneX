import { state } from '../store.js';
import { API_BASE, apiFetch, fmt, fmtPct } from '../api.js';

let poolRequestId = 0;

/* ═══════════════════════════════════════════════════════════════════
   ON-DEMAND CANDIDATE SIMULATION POOL
═══════════════════════════════════════════════════════════════════ */
export function setupCandidatePool() {
    document.getElementById('candidate-simulated-only')?.addEventListener('change', renderCandidatePool);
    document.getElementById('candidate-pool-rows')?.addEventListener('click', async event => {
        const button = event.target.closest('[data-simulate-gene]');
        if (!button) return;
        const gene = button.dataset.simulateGene;
        button.disabled = true;
        button.innerHTML = '<span class="spinner" aria-hidden="true"></span> Running';
        button.setAttribute('aria-label', `Running simulation for ${gene}`);
        try {
            const cancer = state.cancerType || 'breast';
            const response = await apiFetch(`${API_BASE}/api/candidates/${encodeURIComponent(gene)}/simulate?cancer=${encodeURIComponent(cancer)}`, { method: 'POST' });
            const payload = await response.json();
            if (!response.ok) throw new Error(payload.detail || `HTTP ${response.status}`);
            if ((state.cancerType || 'breast') !== cancer) return;
            const row = state.candidateRowsByGene.get(gene) || {};
            Object.assign(row, payload, { simulated: true });
            state.candidateRowsByGene.set(gene, row);
            state.candidateTableRows = [...state.candidateRowsByGene.values()];
            renderCandidatePool();
        } catch (error) {
            button.disabled = false;
            button.textContent = 'Run';
            button.removeAttribute('aria-label');
            const errorEl = document.getElementById('candidate-pool-error');
            if (errorEl) { errorEl.textContent = `Simulation failed for ${gene}: ${error.message}`; errorEl.hidden = false; }
        }
    });
}

export async function loadCandidatePool(cancer = state.cancerType || 'breast') {
    const requestId = ++poolRequestId;
    const body = document.getElementById('candidate-pool-rows');
    if (!body) return;
    try {
        const response = await apiFetch(`${API_BASE}/api/candidates/dev/cheap?cancer=${encodeURIComponent(cancer)}`);
        const payload = await response.json();
        if (requestId !== poolRequestId) return;
        if (!response.ok) throw new Error(payload.detail || `HTTP ${response.status}`);
        state.candidateTableRows = payload.rows || [];
        state.candidatePoolCount = Number.isFinite(Number(payload.pool_count)) ? Number(payload.pool_count) : null;
        const footnote = document.getElementById('candidate-pool-footnote');
        if (footnote && state.candidatePoolCount != null) {
            footnote.textContent = `* Rank percentile and stability band are relative to the stored simulated pool (n=${state.candidatePoolCount}).`;
        }
        state.candidateRowsByGene = new Map(state.candidateTableRows.map(row => [row.gene_symbol, row]));
        const download = document.getElementById('candidate-pool-download');
        if (download) download.href = `${API_BASE}/api/candidates/dev/pool.csv?cancer=${encodeURIComponent(cancer)}`;
        renderCandidatePool();
    } catch (error) {
        if (requestId !== poolRequestId) return;
        body.innerHTML = '<tr><td colspan="4">Candidate table unavailable.</td></tr>';
        const count = document.getElementById('candidate-pool-count');
        if (count) count.textContent = 'Simulation pool unavailable';
        const errorEl = document.getElementById('candidate-pool-error');
        if (errorEl) { errorEl.textContent = error.message; errorEl.hidden = false; }
    }
}

export function renderCandidatePool() {
    const body = document.getElementById('candidate-pool-rows');
    if (!body) return;
    const simulated = state.candidateTableRows.filter(row => row.simulated);
    const count = document.getElementById('candidate-pool-count');
    if (count) count.textContent = `${simulated.length} simulated / ${state.candidateTableRows.length} total`;
    const onlySimulated = document.getElementById('candidate-simulated-only')?.checked ?? true;
    const visibleRows = (onlySimulated ? simulated : state.candidateTableRows)
        .slice().sort((a, b) => (b.impact_score ?? -Infinity) - (a.impact_score ?? -Infinity) || a.gene_symbol.localeCompare(b.gene_symbol));
    body.replaceChildren(...visibleRows.map(row => {
        const tr = document.createElement('tr');
        const gene = document.createElement('td'); gene.textContent = row.gene_symbol; tr.appendChild(gene);
        const impact = document.createElement('td');
        const rank = document.createElement('td');
        const stability = document.createElement('td');
        const poolLabel = state.candidatePoolCount == null ? 'simulated pool' : `simulated pool (n=${state.candidatePoolCount})`;
        rank.title = `Rank percentile relative to the ${poolLabel}, using its stored distribution; no pool simulation is recomputed.`;
        stability.title = `Stability band relative to the ${poolLabel}, using its stored distribution; no pool simulation is recomputed.`;
        if (!row.simulated) {
            for (const cell of [impact, rank, stability]) cell.textContent = 'not simulated';
            const run = document.createElement('button');
            run.type = 'button'; run.className = 'btn btn-secondary btn-sm candidate-run';
            run.textContent = 'Run'; run.dataset.simulateGene = row.gene_symbol;
            stability.appendChild(document.createElement('br')); stability.appendChild(run);
        } else {
            impact.textContent = row.impact_score == null ? '—' : fmt(row.impact_score, 3);
            rank.textContent = row.rank_pct_mean == null ? '—' : fmtPct(row.rank_pct_mean * 100, 1);
            stability.textContent = row.tsi_band || '—';
        }
        tr.append(impact, rank, stability);
        return tr;
    }));
    if (!visibleRows.length) body.innerHTML = `<tr><td colspan="4">${onlySimulated ? 'No simulated candidates.' : 'No candidates available.'}</td></tr>`;
}
