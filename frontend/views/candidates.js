import { get, set, subscribe, getUserScopedValue } from '../state.js';
import { downloadDossierPdf, getCandidates, getSeedGenes, simulateGene } from '../api.js';
import { state as legacyState } from '../store.js';

let page = 0;
let loading = false;
let loadError = '';
let candidateLoadSequence = 0;
const running = new Set();
const numericSortKeys = new Set(['median_tpm', 'impact_score', 'rwr_total_abs_delta', 'tsi_target', 'degree', 'network_centrality']);

const escText = value => String(value ?? '');
const numeric = value => value == null || value === '' || !Number.isFinite(Number(value)) ? null : Number(value);

export function setupCandidateExplorer({ load = true } = {}) {
    const root = document.getElementById('candidate-explorer');
    if (!root || root.dataset.bound) return;
    root.dataset.bound = 'true';

    root.addEventListener('input', event => {
        if (event.target.id === 'candidate-search') {
            updateFilters({ searchQuery: event.target.value });
        }
    });
    root.addEventListener('change', event => {
        if (event.target.id === 'candidate-druggable') updateFilters({ druggableOnly: event.target.checked });
        if (event.target.id === 'candidate-tsi-filter') updateFilters({ minTSI: event.target.checked ? 0.8 : 0 });
        if (event.target.id === 'candidate-simulated') updateFilters({ simulatedOnly: event.target.checked });
        if (event.target.id === 'candidate-page-size') {
            page = 0;
            renderCandidateExplorer();
        }
    });
    root.addEventListener('click', async event => {
        const sortButton = event.target.closest('[data-sort]');
        if (sortButton) {
            const key = sortButton.dataset.sort;
            const current = get('gridSort') || { key: 'gene_symbol', direction: 'asc' };
            set('gridSort', { key, direction: current.key === key && current.direction === 'asc' ? 'desc' : 'asc' });
            page = 0;
            renderCandidateExplorer();
            return;
        }
        const action = event.target.closest('[data-action]');
        if (!action) return;
        const gene = action.dataset.gene;
        if (action.dataset.action === 'simulate') await runSimulation(gene);
        if (action.dataset.action === 'send') sendToSimulator(gene);
        if (action.dataset.action === 'shortlist') toggleShortlist(gene);
        if (action.dataset.action === 'pdf') await exportTargetBrief(action);
    });
    document.getElementById('export-shortlist-pairs')?.addEventListener('click', exportShortlistedPairs);

    subscribe('candidateRows', renderCandidateExplorer);
    subscribe('candidateRows', renderShortlistPlan);
    subscribe('gridFilters', renderCandidateExplorer);
    subscribe('shortlist', renderCandidateExplorer);
    subscribe('shortlist', renderShortlistPlan);
    if (load) loadCandidateExplorer();
    renderShortlistPlan();
}

function updateFilters(patch) {
    page = 0;
    set('gridFilters', { ...get('gridFilters'), ...patch });
}

export async function loadCandidateExplorer(cancer = get('activeCancer') || 'breast') {
    const sequence = ++candidateLoadSequence;
    const status = document.getElementById('candidate-status');
    loading = true;
    loadError = '';
    if (status) status.textContent = 'Loading candidates…';
    renderCandidateExplorer();
    try {
        const payload = await getCandidates(cancer);
        if (sequence !== candidateLoadSequence) return;
        const sourceRows = Array.isArray(payload) ? payload : payload?.rows;
        if (!Array.isArray(sourceRows)) throw new Error('The candidates API returned an unexpected response.');
        const rows = sourceRows
            .filter(row => row && typeof row === 'object')
            .map(row => ({ ...row, gene_symbol: String(row.gene_symbol || '').trim() }))
            .filter(row => row.gene_symbol);
        loadError = '';
        const tableSeeds = rows.filter(row => row.is_seed).map(row => row.gene_symbol);
        if (tableSeeds.length) legacyState.SEED_GENES = tableSeeds;
        set('candidateRows', rows);
        set('candidateCount', Number(payload.count) || rows.length);
        if (status) status.textContent = `${rows.length.toLocaleString()} candidates · ${cancer} · observed TCGA expression`;
        const coverage = document.getElementById('candidate-coverage-status');
        if (coverage) coverage.textContent = `Coverage: 100% Observed (${rows.length.toLocaleString()} targets)`;
        const shortlisted = (get('shortlist') || []).map(item => typeof item === 'string' ? item : item.gene_symbol);
        const cohortGenes = new Set(rows.map(row => row.gene_symbol));
        const unavailable = shortlisted.filter(gene => !cohortGenes.has(gene));
        const notice = document.getElementById('cancer-shortlist-notice');
        if (notice) {
            notice.hidden = unavailable.length === 0;
            notice.textContent = unavailable.length
                ? `${unavailable.length} shortlisted gene${unavailable.length === 1 ? '' : 's'} are not in the ${cancer} cohort: ${unavailable.join(', ')}. They remain saved and will reappear when available.`
                : '';
        }
        // Seed configuration enriches badges and graph selection but must not
        // block the candidate table from appearing.
        void getSeedGenes(cancer).then(seeds => {
            if (sequence !== candidateLoadSequence || !seeds.length) return;
            legacyState.SEED_GENES = seeds;
            const currentRows = get('candidateRows') || [];
            set('candidateRows', currentRows.map(row => ({ ...row, is_seed: seeds.includes(row.gene_symbol) })));
        }).catch(() => { /* Candidate rows already include their persisted seed flags. */ });
    } catch (error) {
        if (sequence !== candidateLoadSequence) return;
        loadError = error?.message || 'Request failed.';
        console.error('Candidate cohort load failed:', cancer, error);
        if (status) status.textContent = error.message;
        const coverage = document.getElementById('candidate-coverage-status');
        if (coverage) coverage.textContent = 'Candidate coverage unavailable';
    } finally {
        if (sequence === candidateLoadSequence) {
            loading = false;
            renderCandidateExplorer();
        }
    }
}

function visibleRows() {
    const filters = get('gridFilters') || { searchQuery: '', druggableOnly: false, minTSI: 0, simulatedOnly: false };
    const query = String(filters.searchQuery || '').trim().toUpperCase();
    const shortlist = new Set((get('shortlist') || []).map(item => typeof item === 'string' ? item : item.gene_symbol));
    const rows = (get('candidateRows') || []).filter(row => {
        if (query && !String(row?.gene_symbol || '').toUpperCase().includes(query)) return false;
        if (filters.druggableOnly && !(row.has_approved_drug || row.n_interactions > 0)) return false;
        if (filters.minTSI && (numeric(row.tsi_target) ?? -1) < filters.minTSI) return false;
        if (filters.simulatedOnly && !row.simulated) return false;
        return true;
    });
    const sort = get('gridSort') || { key: 'gene_symbol', direction: 'asc' };
    const factor = sort.direction === 'asc' ? 1 : -1;
    rows.sort((a, b) => {
        if (sort.key === 'shortlisted') return factor * (Number(shortlist.has(a.gene_symbol)) - Number(shortlist.has(b.gene_symbol)));
        const av = a[sort.key], bv = b[sort.key];
        if (numericSortKeys.has(sort.key) || typeof av === 'number' || typeof bv === 'number') return factor * ((numeric(av) ?? -Infinity) - (numeric(bv) ?? -Infinity));
        return factor * escText(av).localeCompare(escText(bv));
    });
    return rows;
}

function badge(text, className, title = '') {
    const node = document.createElement('span');
    node.className = `candidate-badge ${className}`;
    node.textContent = text;
    if (title) node.title = title;
    return node;
}

function button(label, action, gene, className = 'btn btn-secondary btn-sm') {
    const node = document.createElement('button');
    node.type = 'button';
    node.className = className;
    node.dataset.action = action;
    node.dataset.gene = gene;
    node.textContent = label;
    return node;
}

function makeCell(text) {
    const cell = document.createElement('td');
    cell.textContent = text;
    return cell;
}

function renderRow(row) {
    const tr = document.createElement('tr');
    const geneCell = document.createElement('td');
    geneCell.className = 'candidate-gene-cell';
    const gene = document.createElement('strong');
    gene.textContent = row.gene_symbol;
    geneCell.append(gene);
    if (row.is_seed) geneCell.append(badge('Seed', 'seed', 'Primary seed gene'));
    tr.append(geneCell);

    const expression = document.createElement('td');
    expression.className = 'candidate-expression-cell';
    const tpmValue = document.createElement('span');
    const tpm = numeric(row.median_tpm);
    tpmValue.textContent = tpm == null ? '—' : tpm.toLocaleString(undefined, { maximumFractionDigits: 2 });
    const observed = row.has_observed_expression !== false;
    expression.append(tpmValue, badge(observed ? 'Observed' : 'imputed_knn', observed ? 'observed' : 'imputed',
        observed ? 'Measured TCGA expression' : 'KNN-imputed from observed graph neighbors'));
    tr.append(expression);

    const impact = numeric(row.impact_score);
    tr.append(makeCell(row.simulated && impact != null ? `${impact.toFixed(2)}%` : '—'));
    const flux = numeric(row.rwr_total_abs_delta);
    tr.append(makeCell(row.simulated && flux != null ? flux.toPrecision(4) : '—'));

    const tsiCell = document.createElement('td');
    const tsi = numeric(row.tsi_target);
    if (!row.simulated || tsi == null) tsiCell.append(badge('Not Simulated', 'not-simulated'));
    else if (tsi >= 0.85) tsiCell.append(badge(`High · ${tsi.toFixed(2)}`, 'tsi-high'));
    else if (tsi >= 0.70) tsiCell.append(badge(`Medium · ${tsi.toFixed(2)}`, 'tsi-medium'));
    else tsiCell.append(badge(`Low · ${tsi.toFixed(2)}`, 'tsi-low'));
    tr.append(tsiCell);

    const drugCell = document.createElement('td');
    if (row.has_approved_drug) drugCell.append(badge('Approved Drug', 'drug-approved'));
    else if ((Number(row.n_interactions) || 0) > 0) drugCell.append(badge('Interacting / In Trials', 'drug-trials', 'DGIdb interaction claim; clinical-trial status is not supplied by this endpoint.'));
    else drugCell.append(badge('Unannotated', 'drug-none'));
    tr.append(drugCell);

    const actions = document.createElement('td');
    actions.className = 'candidate-actions';
    if (row.simulated) {
        actions.append(button('Send to Simulator', 'send', row.gene_symbol));
        const inShortlist = (get('shortlist') || []).some(item => (typeof item === 'string' ? item : item.gene_symbol) === row.gene_symbol);
        actions.append(button(inShortlist ? 'Remove Shortlist' : 'Add to Shortlist', 'shortlist', row.gene_symbol));
    } else {
        const run = button(running.has(row.gene_symbol) ? 'Running…' : 'Run Simulation', 'simulate', row.gene_symbol, 'btn btn-primary btn-sm');
        run.disabled = running.has(row.gene_symbol);
        if (running.has(row.gene_symbol)) run.insertAdjacentHTML('afterbegin', '<span class="spinner" aria-hidden="true"></span> ');
        actions.append(run);
    }
    actions.append(button('Export PDF', 'pdf', row.gene_symbol));
    tr.append(actions);
    return tr;
}

async function exportTargetBrief(buttonNode) {
    const gene = buttonNode.dataset.gene;
    const cancer = get('activeCancer') || 'breast';
    buttonNode.disabled = true;
    buttonNode.textContent = 'Preparing…';
    try {
        await downloadDossierPdf(gene, cancer);
        buttonNode.textContent = 'Downloaded';
    } catch (error) {
        buttonNode.textContent = 'PDF failed';
        buttonNode.title = error.message;
    } finally {
        setTimeout(() => {
            buttonNode.disabled = false;
            buttonNode.textContent = 'Export PDF';
        }, 1800);
    }
}

export function renderCandidateExplorer() {
    const body = document.getElementById('candidate-rows');
    if (!body) return;
    const rows = visibleRows();
    const size = Number(document.getElementById('candidate-page-size')?.value) || 25;
    const pageCount = Math.max(1, Math.ceil(rows.length / size));
    page = Math.min(page, pageCount - 1);
    const current = rows.slice(page * size, (page + 1) * size);
    body.replaceChildren(...current.map(renderRow));
    if (!current.length) {
        const tr = document.createElement('tr');
        const td = makeCell(loading ? 'Loading candidates…' : loadError ? `Could not load candidates: ${loadError}` : 'No candidates match these filters.');
        td.colSpan = 7; td.className = 'candidate-empty'; tr.append(td); body.append(tr);
    }
    const range = document.getElementById('candidate-page-status');
    if (range) range.textContent = rows.length ? `${page * size + 1}–${Math.min((page + 1) * size, rows.length)} of ${rows.length}` : '0 candidates';
    const prev = document.getElementById('candidate-page-prev');
    const next = document.getElementById('candidate-page-next');
    if (prev) prev.disabled = page === 0;
    if (next) next.disabled = page >= pageCount - 1;
    document.querySelectorAll('[data-sort]').forEach(header => {
        const sort = get('gridSort') || { key: 'gene_symbol', direction: 'asc' };
        header.setAttribute('aria-sort', header.dataset.sort === sort.key ? (sort.direction === 'asc' ? 'ascending' : 'descending') : 'none');
    });
}

async function runSimulation(gene) {
    if (!gene || running.has(gene)) return;
    running.add(gene);
    const cancer = get('activeCancer') || 'breast';
    renderCandidateExplorer();
    try {
        const result = await simulateGene(gene, cancer);
        if ((get('activeCancer') || 'breast') === cancer) {
            const rows = (get('candidateRows') || []).map(row => row.gene_symbol === gene ? { ...row, ...result, simulated: true } : row);
            set('candidateRows', rows);
        }
    } catch (error) {
        const status = document.getElementById('candidate-status');
        if (status) status.textContent = `Simulation for ${gene} failed: ${error.message}`;
    } finally {
        running.delete(gene);
        renderCandidateExplorer();
    }
}

function sendToSimulator(gene) {
    set('selectedGene', gene);
    legacyState.selectedGene = gene;
    legacyState.selectedNodeId = gene;
    document.querySelector('.nav-btn[data-view="simulate"]')?.click();
}

function toggleShortlist(gene) {
    const current = get('shortlist') || [];
    const exists = current.some(item => (typeof item === 'string' ? item : item.gene_symbol) === gene);
    const updated = exists ? current.filter(item => (typeof item === 'string' ? item : item.gene_symbol) !== gene)
        : [...current, { gene_symbol: gene, added_at: new Date().toISOString() }];
    set('shortlist', updated);
}

function exportShortlistedPairs() {
    const saved = getUserScopedValue('shortlist-pairs', []);
    const pairs = saved.filter(item => Array.isArray(item?.pair) && item.pair.length >= 2)
        .map(item => [String(item.pair[0] || ''), String(item.pair[1] || '')]);
    const quote = value => `"${String(value).replaceAll('"', '""')}"`;
    const csv = ['gene_a,gene_b', ...pairs.map(pair => pair.map(quote).join(','))].join('\r\n');
    const url = URL.createObjectURL(new Blob([csv], { type: 'text/csv;charset=utf-8' }));
    const link = document.createElement('a');
    link.href = url;
    link.download = 'genx-shortlisted-pairs.csv';
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
}

export function setupCandidatePagination() {
    document.getElementById('candidate-page-prev')?.addEventListener('click', () => { page = Math.max(0, page - 1); renderCandidateExplorer(); });
    document.getElementById('candidate-page-next')?.addEventListener('click', () => { page += 1; renderCandidateExplorer(); });
}

export function renderShortlistPlan() {
    const body = document.getElementById('shortlist-rows');
    if (!body) return;
    const selected = get('shortlist') || [];
    const byGene = new Map((get('candidateRows') || []).map(row => [row.gene_symbol, row]));
    const items = selected.map(item => typeof item === 'string' ? { gene_symbol: item } : item);
    const empty = document.getElementById('shortlist-empty');
    const table = document.getElementById('shortlist-table-wrap');
    if (empty) empty.hidden = items.length > 0;
    if (table) table.hidden = items.length === 0;
    const count = document.getElementById('shortlist-count');
    if (count) count.textContent = `${items.length} target${items.length === 1 ? '' : 's'}`;
    body.replaceChildren(...items.map(item => {
        const row = byGene.get(item.gene_symbol) || item;
        const tr = document.createElement('tr');
        const gene = document.createElement('td'); gene.textContent = item.gene_symbol;
        const impact = document.createElement('td'); impact.textContent = row.impact_score == null ? '—' : `${Number(row.impact_score).toFixed(2)}%`;
        const flux = document.createElement('td'); flux.textContent = row.rwr_total_abs_delta == null ? '—' : Number(row.rwr_total_abs_delta).toPrecision(4);
        const tsi = document.createElement('td'); tsi.textContent = row.tsi_target == null ? 'Not simulated' : Number(row.tsi_target).toFixed(2);
        const action = document.createElement('td');
        action.append(button('Remove', 'remove-shortlist', item.gene_symbol));
        tr.append(gene, impact, flux, tsi, action);
        return tr;
    }));
    body.querySelectorAll('[data-action="remove-shortlist"]').forEach(node => node.addEventListener('click', () => toggleShortlist(node.dataset.gene)));
}
