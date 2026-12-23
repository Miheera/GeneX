import { state } from '../store.js';
import { API_BASE, apiFetch, fmt, fmtPct, setElem, showTooltip, moveTooltip, hideTooltip, showError, hideError } from '../api.js';

const TOL_COLORS = { degree: '#2563eb', betweenness: '#7c3aed', random: '#059669' };
let depmapRequestSequence = 0;

export function setupToleranceControls() {
    document.getElementById('strategy-toggle')?.querySelectorAll('.toggle-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            document.getElementById('strategy-toggle').querySelectorAll('.toggle-btn')
                .forEach(b => b.classList.remove('active'));
            btn.classList.add('active');
            state.tolStrategy = btn.dataset.strategy;
            loadTolerance(state.tolStrategy);
        });
    });
    document.getElementById('metric-toggle')?.querySelectorAll('.toggle-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            document.getElementById('metric-toggle').querySelectorAll('.toggle-btn')
                .forEach(b => b.classList.remove('active'));
            btn.classList.add('active');
            state.tolMetric = btn.dataset.metric;
            if (state.tolDataCache[state.tolStrategy]) renderToleranceChart(state.tolDataCache[state.tolStrategy], state.tolStrategy, state.tolMetric);
        });
    });

    // Auto-load on drawer open
    document.getElementById('drawer-tol')?.addEventListener('toggle', function() {
        if (this.open && !state.tolDataCache[state.tolStrategy]) loadTolerance(state.tolStrategy);
    });
}

export async function loadTolerance(strategy) {
    const loadingEl = document.getElementById('tol-loading');
    const errorEl   = document.getElementById('tol-error');
    const chartEl   = document.getElementById('tol-chart');
    if (!loadingEl) return;

    if (state.tolDataCache[strategy]) { renderToleranceChart(state.tolDataCache[strategy], strategy, state.tolMetric); return; }

    loadingEl.hidden = false;
    if (errorEl) errorEl.hidden = true;
    if (chartEl) chartEl.innerHTML = '';

    try {
        const res = await apiFetch(`${API_BASE}/api/analysis/attack-tolerance?strategy=${strategy}`);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        const data = await res.json();
        state.tolDataCache[strategy] = data;
        if (loadingEl) loadingEl.hidden = true;
        renderToleranceChart(data, strategy, state.tolMetric);
    } catch(err) {
        if (loadingEl) loadingEl.hidden = true;
        showError('tol-error', `Failed to load attack tolerance: ${err.message}`);
    }
}

export function renderToleranceChart(data, strategy, metric) {
    const container = document.getElementById('tol-chart');
    if (!container) return;
    container.innerHTML = '';
    if (!data?.length) { container.innerHTML = '<p class="field-hint">No data returned.</p>'; return; }

    const color  = TOL_COLORS[strategy] || '#2563eb';
    const isRand = strategy === 'random';
    const stdKey = metric === 'efficiency' ? 'efficiency_std' : 'lcc_fraction_std';

    const margin = { top: 16, right: 36, bottom: 52, left: 58 };
    const W = Math.max(container.getBoundingClientRect().width || 680, 400);
    const H = Math.max(container.getBoundingClientRect().height || 320, 280);
    const iW = W - margin.left - margin.right;
    const iH = H - margin.top  - margin.bottom;

    const xScale = d3.scaleLinear().domain([0, d3.max(data, d => +d.fraction_removed) || 1]).range([0, iW]);
    const yMax = isRand && data[0][stdKey] != null ? d3.max(data, d => +d[metric] + (+d[stdKey] || 0)) : d3.max(data, d => +d[metric]);
    const yScale = d3.scaleLinear().domain([0, Math.min((yMax || 1) * 1.05, 1)]).range([iH, 0]);

    const svg = d3.select(container).append('svg').attr('width', W).attr('height', H);
    const g   = svg.append('g').attr('transform', `translate(${margin.left},${margin.top})`);

    g.append('g').attr('class', 'grid').call(d3.axisLeft(yScale).ticks(5).tickSize(-iW).tickFormat(''))
        .selectAll('line').attr('stroke', '#e2e8f0').attr('stroke-dasharray', '3,3');
    g.select('.grid .domain').remove();

    if (isRand && data[0][stdKey] != null) {
        const area = d3.area()
            .x(d => xScale(+d.fraction_removed))
            .y0(d => yScale(Math.max(0, +d[metric] - (+d[stdKey] || 0))))
            .y1(d => yScale(Math.min(1, +d[metric] + (+d[stdKey] || 0))))
            .curve(d3.curveMonotoneX);
        g.append('path').datum(data).attr('fill', color).attr('fill-opacity', 0.12).attr('d', area);
    }

    const line = d3.line().x(d => xScale(+d.fraction_removed)).y(d => yScale(+d[metric])).curve(d3.curveMonotoneX);
    const path = g.append('path').datum(data).attr('fill', 'none').attr('stroke', color).attr('stroke-width', 2.5).attr('d', line);
    const len  = path.node().getTotalLength();
    path.attr('stroke-dasharray', len).attr('stroke-dashoffset', len)
        .transition().duration(900).ease(d3.easeCubicOut).attr('stroke-dashoffset', 0);

    g.selectAll('.dot').data(data).join('circle').attr('class', 'dot')
        .attr('cx', d => xScale(+d.fraction_removed)).attr('cy', d => yScale(+d[metric]))
        .attr('r', 3.5).attr('fill', color).attr('stroke', 'white').attr('stroke-width', 1.5)
        .style('opacity', 0).transition().delay(800).duration(200).style('opacity', 1);

    g.selectAll('.dot-hit').data(data).join('circle').attr('class', 'dot-hit')
        .attr('cx', d => xScale(+d.fraction_removed)).attr('cy', d => yScale(+d[metric]))
        .attr('r', 10).attr('fill', 'transparent')
        .on('mouseover', (event, d) => {
            const val = (+d[metric]).toFixed(4);
            const std = d[stdKey] != null ? ` ± ${(+d[stdKey]).toFixed(4)}` : '';
            showTooltip(`<strong>Removed: ${(+d.fraction_removed * 100).toFixed(0)}%</strong><br>${metric === 'efficiency' ? 'Efficiency' : 'LCC'}: ${val}${std}`, event);
        })
        .on('mousemove', moveTooltip)
        .on('mouseleave', hideTooltip);

    g.append('g').attr('transform', `translate(0,${iH})`).call(d3.axisBottom(xScale).ticks(6).tickFormat(d => `${Math.round(d * 100)}%`))
        .selectAll('text').attr('font-size', '11px').attr('fill', '#64748b');
    g.append('g').call(d3.axisLeft(yScale).ticks(5).tickFormat(d3.format('.2f')))
        .selectAll('text').attr('font-size', '11px').attr('fill', '#64748b');

    g.append('text').attr('text-anchor', 'middle').attr('x', iW / 2).attr('y', iH + 44)
        .attr('fill', '#64748b').attr('font-size', '12px').text('Fraction of nodes removed');
    g.append('text').attr('text-anchor', 'middle').attr('transform', `translate(-46,${iH / 2}) rotate(-90)`)
        .attr('fill', '#64748b').attr('font-size', '12px').text(metric === 'efficiency' ? 'Global Efficiency' : 'LCC Fraction');
}

/* ═══════════════════════════════════════════════════════════════════
   DGIDB TARGET ANNOTATIONS
═══════════════════════════════════════════════════════════════════ */
export function setupDruggabilityControls() {
    const topnSlider = document.getElementById('topn-slider');
    const topnLabel  = document.getElementById('topn-value');
    topnSlider?.addEventListener('input', () => {
        state.topN = parseInt(topnSlider.value);
        if (topnLabel) topnLabel.textContent = state.topN;
    });
    document.getElementById('btn-load-druggable')?.addEventListener('click', () => loadDruggability(state.topN));

    // Subtab switching
    document.querySelectorAll('.subtab').forEach(tab => {
        tab.addEventListener('click', () => {
            const parent = tab.closest('.drawer-body') || document;
            parent.querySelectorAll('.subtab').forEach(t => t.classList.remove('active'));
            parent.querySelectorAll('.subtab-panel').forEach(p => p.hidden = true);
            tab.classList.add('active');
            const panel = document.getElementById(tab.dataset.target);
            if (panel) panel.hidden = false;
        });
    });

    document.getElementById('drawer-dgidb')?.addEventListener('toggle', function() {
        if (this.open) loadDruggability(state.topN);
    });
}

export async function loadDruggability(n) {
    n = Math.max(1, parseInt(n, 10) || 20);
    if (state.dgidbCache && state.dgidbLoadedTopN >= n) return;
    if (state.dgidbRequest) {
        await state.dgidbRequest;
        if (state.dgidbCache && state.dgidbLoadedTopN >= n) return;
    }

    const loadingEl = document.getElementById('drug-loading');
    const errorEl   = document.getElementById('drug-error');
    const contentEl = document.getElementById('drug-content');
    const noteEl    = document.getElementById('drug-methodology-note');
    if (!loadingEl) return;

    if (loadingEl) loadingEl.hidden = false;
    if (errorEl)   errorEl.hidden   = true;
    if (contentEl) contentEl.hidden = true;
    if (noteEl)    noteEl.hidden    = true;

    const request = (async () => {
    try {
        const res = await apiFetch(`${API_BASE}/api/analysis/dgidb-target-annotations?top_n=${n}`);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        const data = await res.json();

        if (loadingEl) loadingEl.hidden = true;
        if (contentEl) contentEl.hidden = false;

        const noteText = data.methodology_note || data.druggable?.[0]?.methodology_note || '';
        if (noteText && noteEl) { noteEl.innerHTML = `<strong>⚠ Methodology Note:</strong> ${noteText}`; noteEl.hidden = false; }

        setElem('count-druggable',   (data.druggable || []).length);
        setElem('count-open',        (data.open_targets || []).length);
        setElem('count-unannotated', (data.annotation_unavailable || []).length);

        // Build gene-keyed lookup cache for instant node-click annotation display
        state.dgidbCache = {};
        state.dgidbLoadedTopN = n;
        const allRows = [
            ...(data.druggable || []),
            ...(data.open_targets || []),
            ...(data.annotation_unavailable || []),
        ];
        allRows.forEach(row => { if (row.gene_symbol) state.dgidbCache[row.gene_symbol] = row; });

        const allScores = allRows.map(d => +d.structural_score || 0);
        const maxScore = d3.max(allScores) || 1;

        renderDruggableTable(data.druggable    || [], 'druggable-table-body', true,  maxScore);
        renderDruggableTable(data.open_targets || [], 'open-table-body',      false, maxScore);
        renderDruggableTable(data.annotation_unavailable || [], 'unannotated-table-body', false, maxScore);
    } catch(err) {
        if (loadingEl) loadingEl.hidden = true;
        showError('drug-error', `Failed to load DGIdb interaction evidence: ${err.message}`);
    }
    })();
    state.dgidbRequest = request;
    try {
        await request;
    } finally {
        if (state.dgidbRequest === request) state.dgidbRequest = null;
    }
}

export function renderDruggableTable(rows, containerId, showDrugCols, maxScore) {
    const container = document.getElementById(containerId);
    if (!container) return;
    container.innerHTML = '';

    if (!rows.length) {
        container.innerHTML = '<p class="field-hint" style="padding:14px 0;">No genes to display.</p>';
        return;
    }

    const table  = document.createElement('table');
    table.className = 'gene-table';
    const header = showDrugCols
        ? ['Rank', 'Gene', 'Weighted BC', 'Drugs', 'Approved', 'Sources']
        : ['Rank', 'Gene', 'Weighted BC', 'Sources'];
    table.innerHTML = `<thead><tr>${header.map(c => `<th>${c}</th>`).join('')}</tr></thead>`;
    const tbody = document.createElement('tbody');

    rows.forEach(row => {
        const tr  = document.createElement('tr');
        const drugs   = Array.isArray(row.drug_names) ? row.drug_names : (row.drug_names ? row.drug_names.split('|').filter(Boolean) : []);
        const sources = row.sources    ? row.sources.split('|').filter(Boolean) : [];
        const hasApproved = String(row.has_approved_drug).toLowerCase() === 'true';
        const pct = maxScore > 0 ? ((+row.structural_score || 0) / maxScore * 100).toFixed(1) : 0;

        const rankCell  = `<td><span class="rank-badge">#${row.rank}</span></td>`;
        const geneCell  = `<td><span class="gene-sym">${row.gene_symbol}</span></td>`;
        const scoreCell = `<td style="min-width:100px"><div class="score-bar-wrap"><div class="score-bar-track"><div class="score-bar-fill" style="width:${pct}%"></div></div><span class="score-bar-lbl">${(+row.structural_score || 0).toFixed(2)}</span></div></td>`;
        const srcCell   = `<td><div class="src-chips">${sources.length ? sources.map(s => `<span class="src-chip">${s}</span>`).join('') : '<span class="src-chip">—</span>'}</div></td>`;

        if (showDrugCols) {
            const drugsCell    = `<td><div class="drug-chips">${drugs.length ? drugs.map(d => `<span class="drug-chip${hasApproved ? ' approved' : ''}">${d}</span>`).join('') : '<span style="color:#94a3b8;font-size:.8rem;">—</span>'}</div></td>`;
            const approvedCell = `<td>${hasApproved ? `<span class="badge-approved">✓ Yes</span>` : `<span class="badge-none">No</span>`}</td>`;
            tr.innerHTML = rankCell + geneCell + scoreCell + drugsCell + approvedCell + srcCell;
        } else {
            tr.innerHTML = rankCell + geneCell + scoreCell + srcCell;
        }
        tbody.appendChild(tr);
    });

    table.appendChild(tbody);
    container.appendChild(table);
}

/* ═══════════════════════════════════════════════════════════════════
   THRESHOLD SENSITIVITY
═══════════════════════════════════════════════════════════════════ */
const THRESH_METRIC_LABELS = { edge_count: 'Edge Count', node_count: 'Node Count', density: 'Density', mean_degree: 'Mean Degree' };
const THRESH_METRIC_FMT   = { edge_count: d3.format('d'), node_count: d3.format('d'), density: d3.format('.4f'), mean_degree: d3.format('.2f') };

export function setupThresholdControls() {
    document.getElementById('thresh-metric-toggle')?.querySelectorAll('.toggle-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            document.getElementById('thresh-metric-toggle').querySelectorAll('.toggle-btn').forEach(b => b.classList.remove('active'));
            btn.classList.add('active');
            state.threshMetric = btn.dataset.tmetric;
            if (state.threshData) renderThresholdCharts(state.threshData);
        });
    });
    document.getElementById('drawer-threshold')?.addEventListener('toggle', function() {
        if (this.open && !state.threshData) loadThreshold();
    });
}

export async function loadThreshold() {
    const loadingEl = document.getElementById('thresh-loading');
    const errorEl   = document.getElementById('thresh-error');
    const contentEl = document.getElementById('thresh-content');
    if (!loadingEl) return;
    loadingEl.hidden = false;
    if (errorEl) errorEl.hidden = true;
    if (contentEl) contentEl.hidden = true;

    try {
        const res = await apiFetch(`${API_BASE}/api/analysis/threshold-sensitivity`);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        const raw = await res.json();
        state.threshData = raw.map(row => ({
            threshold:                  +row.threshold,
            node_count:                 +row.node_count,
            edge_count:                 +row.edge_count,
            mean_degree:                parseFloat(row.mean_degree) || 0,
            density:                    parseFloat(row.density) || 0,
            n_connected_components:     +row.n_connected_components,
            is_fully_connected:         String(row.is_fully_connected).toLowerCase() === 'true',
            jaccard_vs_shipping_threshold: row.jaccard_vs_shipping_threshold !== '' && row.jaccard_vs_shipping_threshold != null ? parseFloat(row.jaccard_vs_shipping_threshold) : null,
            status:        row.status || 'unknown',
            error_message: row.error_message || '',
        }));
        loadingEl.hidden = true;
        if (contentEl) contentEl.hidden = false;
        renderThresholdCharts(state.threshData);
    } catch(err) {
        loadingEl.hidden = true;
        showError('thresh-error', `Failed to load threshold data: ${err.message}`);
    }
}

export function renderThresholdCharts(data) {
    renderThreshMainChart(data, state.threshMetric);
    renderThreshJaccardChart(data);
    renderThreshStatusTable(data);
}

export function renderThreshMainChart(data, metric) {
    const container = document.getElementById('thresh-main-chart');
    if (!container) return;
    container.innerHTML = '';
    const successData = data.filter(d => d.status === 'success');
    const margin = { top: 14, right: 30, bottom: 48, left: 62 };
    const W = Math.max(container.getBoundingClientRect().width || 680, 400);
    const H = 220;
    const iW = W - margin.left - margin.right;
    const iH = H - margin.top  - margin.bottom;
    const color = '#2563eb';
    const xScale = d3.scaleLinear().domain(d3.extent(data, d => d.threshold)).range([0, iW]).nice();
    const yMax   = d3.max(successData, d => d[metric]) || 1;
    const yScale = d3.scaleLinear().domain([0, yMax * 1.08]).range([iH, 0]);
    const svg = d3.select(container).append('svg').attr('width', W).attr('height', H);
    const g   = svg.append('g').attr('transform', `translate(${margin.left},${margin.top})`);
    g.append('g').attr('class', 'grid').call(d3.axisLeft(yScale).ticks(4).tickSize(-iW).tickFormat(''))
        .selectAll('line').attr('stroke', '#e2e8f0').attr('stroke-dasharray', '3,3');
    g.select('.grid .domain').remove();
    if (successData.length > 1) {
        const line = d3.line().x(d => xScale(d.threshold)).y(d => yScale(d[metric])).curve(d3.curveMonotoneX);
        const path = g.append('path').datum(successData).attr('fill', 'none').attr('stroke', color).attr('stroke-width', 2.5).attr('d', line);
        const len = path.node().getTotalLength();
        path.attr('stroke-dasharray', len).attr('stroke-dashoffset', len).transition().duration(800).ease(d3.easeCubicOut).attr('stroke-dashoffset', 0);
    }
    const dotColor = d => d.status === 'success' ? color : d.status === 'degraded' ? '#f59e0b' : '#ef4444';
    g.selectAll('.thresh-dot').data(data).join('circle').attr('class', 'thresh-dot')
        .attr('cx', d => xScale(d.threshold)).attr('cy', d => d.status === 'success' ? yScale(d[metric]) : iH * 0.5)
        .attr('r', 5).attr('fill', dotColor).attr('stroke', 'white').attr('stroke-width', 1.5)
        .on('mouseover', (event, d) => showTooltip(`<strong>t = ${d.threshold}</strong><br>${THRESH_METRIC_LABELS[metric]}: ${d.status === 'success' ? THRESH_METRIC_FMT[metric](d[metric]) : '—'}<br>Status: ${d.status}`, event))
        .on('mousemove', moveTooltip).on('mouseleave', hideTooltip);
    g.append('g').attr('transform', `translate(0,${iH})`).call(d3.axisBottom(xScale).ticks(data.length).tickFormat(d3.format('d')))
        .selectAll('text').attr('font-size', '11px').attr('fill', '#64748b');
    g.append('g').call(d3.axisLeft(yScale).ticks(4).tickFormat(THRESH_METRIC_FMT[metric]))
        .selectAll('text').attr('font-size', '11px').attr('fill', '#64748b');
    g.append('text').attr('text-anchor', 'middle').attr('x', iW / 2).attr('y', iH + 42).attr('fill', '#64748b').attr('font-size', '12px').text('STRING Confidence Threshold');
    g.append('text').attr('text-anchor', 'middle').attr('transform', `translate(-48,${iH / 2}) rotate(-90)`).attr('fill', '#64748b').attr('font-size', '12px').text(THRESH_METRIC_LABELS[metric]);
}

export function renderThreshJaccardChart(data) {
    const container = document.getElementById('thresh-jaccard-chart');
    if (!container) return;
    container.innerHTML = '';
    const jData = data.filter(d => d.jaccard_vs_shipping_threshold != null);
    if (!jData.length) { container.innerHTML = '<p class="field-hint">Jaccard data not available.</p>'; return; }
    const margin = { top: 10, right: 24, bottom: 44, left: 54 };
    const W = Math.max(container.getBoundingClientRect().width || 300, 200);
    const H = 180;
    const iW = W - margin.left - margin.right;
    const iH = H - margin.top  - margin.bottom;
    const color = '#7c3aed';
    const xScale = d3.scaleLinear().domain(d3.extent(data, d => d.threshold)).range([0, iW]).nice();
    const yScale = d3.scaleLinear().domain([0, 1]).range([iH, 0]);
    const svg = d3.select(container).append('svg').attr('width', W).attr('height', H);
    const g   = svg.append('g').attr('transform', `translate(${margin.left},${margin.top})`);
    g.append('g').attr('class', 'grid').call(d3.axisLeft(yScale).ticks(4).tickSize(-iW).tickFormat(''))
        .selectAll('line').attr('stroke', '#e2e8f0').attr('stroke-dasharray', '3,3');
    g.select('.grid .domain').remove();
    if (jData.length > 1) {
        const line = d3.line().x(d => xScale(d.threshold)).y(d => yScale(d.jaccard_vs_shipping_threshold)).curve(d3.curveMonotoneX);
        const path = g.append('path').datum(jData).attr('fill', 'none').attr('stroke', color).attr('stroke-width', 2).attr('d', line);
        const len  = path.node().getTotalLength();
        path.attr('stroke-dasharray', len).attr('stroke-dashoffset', len).transition().duration(700).attr('stroke-dashoffset', 0);
    }
    g.selectAll('.jacc-dot').data(jData).join('circle').attr('class', 'jacc-dot')
        .attr('cx', d => xScale(d.threshold)).attr('cy', d => yScale(d.jaccard_vs_shipping_threshold))
        .attr('r', 4).attr('fill', color).attr('stroke', 'white').attr('stroke-width', 1.5)
        .on('mouseover', (event, d) => showTooltip(`<strong>t = ${d.threshold}</strong><br>Jaccard: ${d.jaccard_vs_shipping_threshold.toFixed(3)}`, event))
        .on('mousemove', moveTooltip).on('mouseleave', hideTooltip);
    g.append('g').attr('transform', `translate(0,${iH})`).call(d3.axisBottom(xScale).ticks(jData.length).tickFormat(d3.format('d')))
        .selectAll('text').attr('font-size', '10px').attr('fill', '#64748b');
    g.append('g').call(d3.axisLeft(yScale).ticks(4).tickFormat(d3.format('.2f')))
        .selectAll('text').attr('font-size', '10px').attr('fill', '#64748b');
    g.append('text').attr('text-anchor', 'middle').attr('x', iW / 2).attr('y', iH + 38).attr('fill', '#64748b').attr('font-size', '11px').text('Threshold');
    g.append('text').attr('text-anchor', 'middle').attr('transform', `translate(-40,${iH / 2}) rotate(-90)`).attr('fill', '#64748b').attr('font-size', '11px').text('Jaccard');
}

export function renderThreshStatusTable(data) {
    const container = document.getElementById('thresh-status-table');
    if (!container) return;
    container.innerHTML = '';
    const table = document.createElement('table');
    table.className = 'thresh-status-tbl';
    table.innerHTML = `<thead><tr><th>Threshold</th><th>Status</th><th>Nodes</th><th>Edges</th></tr></thead>`;
    const tbody = document.createElement('tbody');
    data.forEach(row => {
        const tr = document.createElement('tr');
        const cls  = { success: 'success', degraded: 'degraded', empty: 'empty', failed: 'failed' }[row.status] || 'empty';
        const icon = { success: '✓', degraded: '⚠', empty: '○', failed: '✕' }[row.status] || '?';
        tr.innerHTML = `<td style="font-weight:600;font-family:var(--mono);font-size:.82rem;">${row.threshold}</td><td><span class="status-badge ${cls}">${icon} ${row.status}</span></td><td>${row.node_count || '—'}</td><td>${row.edge_count || '—'}</td>`;
        tbody.appendChild(tr);
    });
    table.appendChild(tbody);
    container.appendChild(table);
}

/* ═══════════════════════════════════════════════════════════════════
   COSMIC BENCHMARK
═══════════════════════════════════════════════════════════════════ */
const COSMIC_COLORS = { betweenness: '#2563eb', degree: '#7c3aed', impact_score: '#059669' };
const COSMIC_LABELS = { betweenness: 'Betweenness', degree: 'Degree', impact_score: 'Impact Score' };

export function setupCosmicControls() {
    document.getElementById('cosmic-metric-toggle')?.querySelectorAll('.toggle-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            document.getElementById('cosmic-metric-toggle').querySelectorAll('.toggle-btn').forEach(b => b.classList.remove('active'));
            btn.classList.add('active');
            state.cosmicMetric = btn.dataset.cmetric;
            if (state.cosmicData) renderCosmicChart(state.cosmicData, state.cosmicMetric);
        });
    });
    document.getElementById('drawer-cosmic')?.addEventListener('toggle', function() {
        if (this.open && !state.cosmicData) loadCosmic();
    });
}

export async function loadCosmic() {
    const loadingEl = document.getElementById('cosmic-loading');
    const errorEl   = document.getElementById('cosmic-error');
    const contentEl = document.getElementById('cosmic-content');
    if (!loadingEl) return;
    loadingEl.hidden = false;
    if (errorEl) errorEl.hidden = true;
    if (contentEl) contentEl.hidden = true;

    try {
        const res = await apiFetch(`${API_BASE}/api/analysis/cosmic-benchmark`);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        state.cosmicData = await res.json();
        loadingEl.hidden = true;
        if (contentEl) contentEl.hidden = false;

        const note = state.cosmicData[0]?.methodology_note || '';
        if (note) {
            const noteEl = document.getElementById('cosmic-methodology-note');
            if (noteEl) { noteEl.innerHTML = `<strong>ℹ Methodology:</strong> ${note}`; noteEl.hidden = false; }
        }

        const ref = state.cosmicData[0] || {};
        const posBar = document.getElementById('cosmic-positives-bar');
        if (posBar) posBar.innerHTML = `
            <div class="stat-chip"><span class="stat-val">${ref.n_positives_total ?? '—'}</span><span class="stat-lbl">COSMIC breast drivers</span></div>
            <div class="stat-chip"><span class="stat-val" style="color:var(--primary)">${ref.n_positives_in_graph ?? '—'}</span><span class="stat-lbl">In this network</span></div>
            <div class="stat-chip"><span class="stat-val" style="color:var(--text-faint)">${ref.n_positives_excluded_from_graph ?? '—'}</span><span class="stat-lbl">Excluded (below threshold)</span></div>
        `;
        renderCosmicChart(state.cosmicData, state.cosmicMetric);
    } catch(err) {
        loadingEl.hidden = true;
        showError('cosmic-error', `Failed to load COSMIC data: ${err.message}`);
    }
}

export function renderCosmicChart(data, metric) {
    const container = document.getElementById('cosmic-chart');
    if (!container) return;
    container.innerHTML = '';
    const methods  = ['betweenness', 'degree', 'impact_score'];
    const topNVals = [10, 20, 50];
    const lookup   = {};
    data.forEach(row => {
        if (!lookup[row.rank_by]) lookup[row.rank_by] = {};
        lookup[row.rank_by][+row.top_n] = +row[metric];
    });

    const margin = { top: 18, right: 30, bottom: 58, left: 62 };
    const W = Math.max(container.getBoundingClientRect().width || 680, 400);
    const H = 300;
    const iW = W - margin.left - margin.right;
    const iH = H - margin.top  - margin.bottom;
    const x0 = d3.scaleBand().domain(topNVals.map(String)).range([0, iW]).padding(0.25);
    const x1 = d3.scaleBand().domain(methods).range([0, x0.bandwidth()]).padding(0.08);
    const allVals = data.map(d => +d[metric]);
    const yScale  = d3.scaleLinear().domain([0, Math.max(d3.max(allVals) || 1, 0.1) * 1.15]).range([iH, 0]);

    const svg = d3.select(container).append('svg').attr('width', W).attr('height', H);
    const g   = svg.append('g').attr('transform', `translate(${margin.left},${margin.top})`);
    g.append('g').attr('class', 'grid').call(d3.axisLeft(yScale).ticks(5).tickSize(-iW).tickFormat(''))
        .selectAll('line').attr('stroke', '#e2e8f0').attr('stroke-dasharray', '3,3');
    g.select('.grid .domain').remove();

    const groups = g.selectAll('.bar-group').data(topNVals.map(String)).join('g').attr('class', 'bar-group')
        .attr('transform', n => `translate(${x0(n)},0)`);
    groups.selectAll('rect').data(n => methods.map(m => ({ method: m, value: (lookup[m] || {})[+n] ?? 0, n })))
        .join('rect').attr('x', d => x1(d.method)).attr('y', iH).attr('width', x1.bandwidth()).attr('height', 0)
        .attr('rx', 3).attr('fill', d => COSMIC_COLORS[d.method]).attr('opacity', 0.85)
        .transition().duration(700).delay((d, i) => i * 80)
        .attr('y', d => yScale(d.value)).attr('height', d => iH - yScale(d.value));

    groups.selectAll('.bar-hit').data(n => methods.map(m => ({ method: m, value: (lookup[m] || {})[+n] ?? 0, n })))
        .join('rect').attr('class', 'bar-hit').attr('x', d => x1(d.method)).attr('y', 0)
        .attr('width', x1.bandwidth()).attr('height', iH).attr('fill', 'transparent')
        .on('mouseover', (event, d) => showTooltip(`<strong>${COSMIC_LABELS[d.method]}</strong><br>Top-${d.n}: ${d3.format('.4f')(d.value)}`, event))
        .on('mousemove', moveTooltip).on('mouseleave', hideTooltip);

    g.append('g').attr('transform', `translate(0,${iH})`).call(d3.axisBottom(x0).tickFormat(n => `Top ${n}`))
        .selectAll('text').attr('font-size', '12px').attr('fill', '#64748b');
    g.append('g').call(d3.axisLeft(yScale).ticks(5).tickFormat(d3.format('.2f')))
        .selectAll('text').attr('font-size', '11px').attr('fill', '#64748b');
    g.append('text').attr('text-anchor', 'middle').attr('x', iW / 2).attr('y', iH + 50)
        .attr('fill', '#64748b').attr('font-size', '12px').text('Top-N cutoff');
    const metricLabel = metric === 'f1' ? 'F1 Score' : metric.charAt(0).toUpperCase() + metric.slice(1);
    g.append('text').attr('text-anchor', 'middle').attr('transform', `translate(-50,${iH / 2}) rotate(-90)`)
        .attr('fill', '#64748b').attr('font-size', '12px').text(metricLabel);
}

/* ═══════════════════════════════════════════════════════════════════
   STRUCTURAL vs EXPRESSION
═══════════════════════════════════════════════════════════════════ */
export function correlationDescription(rho) {
    const str = Math.abs(rho) < 0.2 ? 'negligible' : Math.abs(rho) < 0.4 ? 'weak' : Math.abs(rho) < 0.6 ? 'moderate' : Math.abs(rho) < 0.8 ? 'strong' : 'very strong';
    const dir = rho > 0 ? 'positive' : rho < 0 ? 'negative' : 'no';
    return `${str.charAt(0).toUpperCase() + str.slice(1)} ${dir} monotonic association.`;
}

export function setupExpressionControls() {
    document.getElementById('drawer-expression')?.addEventListener('toggle', function() {
        if (this.open) {
            const content = document.getElementById('expression-content');
            if (!content || content.hidden) loadExpressionCorrelation();
        }
    });
}

export async function loadExpressionCorrelation() {
    const loadingEl = document.getElementById('expression-loading');
    const errorEl   = document.getElementById('expression-error');
    const contentEl = document.getElementById('expression-content');
    if (!loadingEl) return;
    loadingEl.hidden = false;
    if (errorEl) errorEl.hidden = true;
    if (contentEl) contentEl.hidden = true;

    try {
        const res = await apiFetch(`${API_BASE}/api/analysis/structural-expression`);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        const data = await res.json();

        setElem('expression-rho',           d3.format('+.3f')(+data.spearman_rho));
        setElem('expression-pvalue',        d3.format('.4f')(+data.spearman_pvalue));
        setElem('expression-gene-count',    data.n_genes ?? '—');
        setElem('expression-interpretation', correlationDescription(+data.spearman_rho));
        const raw = data.raw_expression_correlation || {};
        setElem('expression-raw-correlation', `Raw expression: ρ ${d3.format('+.3f')(+raw.spearman_rho)}, p ${d3.format('.4f')(+raw.spearman_pvalue)}.`);
        const significanceCaveat = +data.spearman_pvalue > 0.05 ? ' This z-score association is not statistically significant (p > 0.05).' : '';
        const noteEl = document.getElementById('expression-methodology-note');
        if (noteEl) noteEl.innerHTML = `<strong>ℹ Methodology:</strong> ${data.methodology_note || ''}${significanceCaveat}`;

        renderExpressionScatter(data.points || []);
        loadingEl.hidden = true;
        if (contentEl) contentEl.hidden = false;
    } catch(err) {
        loadingEl.hidden = true;
        showError('expression-error', `Failed to load structural-expression analysis: ${err.message}`);
    }
}

export function renderExpressionScatter(points) {
    const container = document.getElementById('expression-scatter');
    if (!container) return;
    container.innerHTML = '';
    const data = points.map(p => ({ ...p, median_zscore: +p.median_zscore, structural_score: +p.structural_score }))
        .filter(p => Number.isFinite(p.median_zscore) && Number.isFinite(p.structural_score));
    if (!data.length) { container.innerHTML = '<p class="field-hint">No valid expression-score points returned.</p>'; return; }

    const margin = { top: 18, right: 26, bottom: 60, left: 68 };
    const W = Math.max(container.getBoundingClientRect().width || 680, 400);
    const H = 360;
    const iW = W - margin.left - margin.right;
    const iH = H - margin.top  - margin.bottom;
    const zExt = d3.extent(data, d => d.median_zscore);
    const zPad = Math.max((zExt[1] - zExt[0]) * 0.1, 0.1);
    const xScale = d3.scaleLinear().domain([zExt[0] - zPad, zExt[1] + zPad]).nice().range([0, iW]);
    const yScale = d3.scaleLinear().domain([0, (d3.max(data, d => d.structural_score) || 1) * 1.1]).nice().range([iH, 0]);

    const svg = d3.select(container).append('svg').attr('width', W).attr('height', H);
    const g   = svg.append('g').attr('transform', `translate(${margin.left},${margin.top})`);
    g.append('g').attr('class', 'grid').call(d3.axisLeft(yScale).ticks(5).tickSize(-iW).tickFormat(''))
        .selectAll('line').attr('stroke', '#e2e8f0').attr('stroke-dasharray', '3,3');
    g.select('.grid .domain').remove();

    g.selectAll('circle').data(data).join('circle')
        .attr('cx', d => xScale(d.median_zscore)).attr('cy', d => yScale(d.structural_score))
        .attr('r', 0).attr('fill', '#2563eb').attr('fill-opacity', 0.75).attr('stroke', '#1d4ed8').attr('stroke-width', 1)
        .on('mouseover', (event, d) => showTooltip(`<strong>${d.gene_symbol}</strong><br>Median z-score: ${d3.format('.3f')(d.median_zscore)}<br>Knockout impact: ${d3.format('.2f')(d.structural_score)}`, event))
        .on('mousemove', moveTooltip).on('mouseleave', hideTooltip)
        .transition().duration(500).delay((d, i) => i * 15).attr('r', 5);

    g.append('g').attr('transform', `translate(0,${iH})`).call(d3.axisBottom(xScale).ticks(6))
        .selectAll('text').attr('font-size', '11px').attr('fill', '#64748b');
    g.append('g').call(d3.axisLeft(yScale).ticks(5))
        .selectAll('text').attr('font-size', '11px').attr('fill', '#64748b');
    g.append('text').attr('x', iW / 2).attr('y', iH + 50).attr('text-anchor', 'middle').attr('fill', '#64748b').attr('font-size', '12px').text('Median TCGA BRCA expression z-score');
    g.append('text').attr('transform', `translate(-52,${iH / 2}) rotate(-90)`).attr('text-anchor', 'middle').attr('fill', '#64748b').attr('font-size', '12px').text('Knockout impact score (% efficiency change)');
}

/* ═══════════════════════════════════════════════════════════════════
   DEPMAP BENCHMARK
═══════════════════════════════════════════════════════════════════ */
export async function loadDepmapValidation(cancer = state.cancerType || document.getElementById('cancer-type')?.value || 'breast') {
    const requestSequence = ++depmapRequestSequence;
    const loadingEl = document.getElementById('depmap-loading');
    const errorEl   = document.getElementById('depmap-error');
    const contentEl = document.getElementById('depmap-content');
    if (!loadingEl) return;
    loadingEl.hidden = false;
    if (errorEl) errorEl.hidden = true;
    if (contentEl) contentEl.hidden = true;

    try {
        const res = await apiFetch(`${API_BASE}/api/analysis/depmap-validation?cancer=${encodeURIComponent(cancer)}`);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        const data = await res.json();
        if (requestSequence !== depmapRequestSequence) return;
        const primary = data.primary;
        const degree  = data.degree_baseline;
        const rwr = (data.metric_summaries || []).find(metric => metric.metric === 'tissue_weighted_rwr_differential_flux');

        setElem('depmap-rho',          d3.format('+.3f')(primary.spearman_rho));
        setElem('depmap-ci',           `[${d3.format('+.3f')(primary.bootstrap_ci_lower)}, ${d3.format('+.3f')(primary.bootstrap_ci_upper)}]`);
        setElem('depmap-degree-rho',   d3.format('+.3f')(degree.spearman_rho));
        setElem('depmap-target-count', d3.format(',')(primary.N));
        const qFormat = value => value == null ? 'not available' : d3.format('.3g')(value);
        setElem('depmap-pvalues', `Global efficiency collapse: asymptotic p=${d3.format('.3g')(primary.asymptotic_p ?? primary.p_value)}; BH q=${qFormat(primary.fdr_q_value)}. Degree baseline BH q=${qFormat(degree.fdr_q_value)}.`);

        const methodEl = document.getElementById('depmap-methodology');
        if (methodEl) methodEl.textContent = `Frozen benchmark: ${data.provenance}. ${data.cohort.lineage} cohort; ${Number(data.cohort.represented_models).toLocaleString()} represented DepMap models; ${Number(primary.N).toLocaleString()} target genes. Primary metric: global efficiency collapse, ρ=${d3.format('+.4f')(primary.spearman_rho)}, BH q=${qFormat(primary.fdr_q_value)}. Associations are retrospective and do not establish individual predictive value.`;

        const cohort = data.cohort;
        const subtitle = document.getElementById('depmap-chart-subtitle');
        if (subtitle) subtitle.textContent = `DepMap Public 26Q1 ${cancer} cohort — one point per represented target gene`;
        setElem('depmap-audit-badge', `Tissue-weighted RWR BH q: ${qFormat(rwr?.fdr_q_value)}`);
        setElem('depmap-cohort-counts', `${cancer}: ${Number(cohort.represented_models).toLocaleString()} represented cell line models from ${Number(cohort.metadata_models).toLocaleString()} eligible metadata models; ${Number(cohort.graph_nodes).toLocaleString()} graph nodes and ${Number(cohort.graph_edges).toLocaleString()} edges. Global efficiency is estimated from ${data.methodology?.global_efficiency_source_count ?? 25} deterministic sources.`);

        const sensitivityRows = (data.metric_summaries || []).map(metric => ({
            analysis: metric.label, N: metric.N, spearman_rho: metric.spearman_rho,
            p_value: metric.asymptotic_p_value, fdr_q_value: metric.fdr_q_value,
        }));
        const tbody = document.getElementById('depmap-sensitivity-rows');
        if (tbody) tbody.replaceChildren(...sensitivityRows.map(row => {
            const tr = document.createElement('tr');
            [row.analysis, d3.format(',')(row.N), d3.format('+.4f')(row.spearman_rho), d3.format('.4g')(row.p_value), d3.format('.4g')(row.fdr_q_value)].forEach(val => {
                const td = document.createElement('td'); td.textContent = val; tr.appendChild(td);
            });
            return tr;
        }));

        renderDepmapScatter(data.points || []);
        loadingEl.hidden = true;
        if (contentEl) contentEl.hidden = false;
    } catch(err) {
        if (requestSequence !== depmapRequestSequence) return;
        loadingEl.hidden = true;
        showError('depmap-error', `Failed to load DepMap benchmark: ${err.message}`);
    }
}

export function renderDepmapScatter(points) {
    const container = document.getElementById('depmap-scatter');
    if (!container) return;
    container.innerHTML = '';
    const data = points.map(p => ({ ...p, impact: +p.impact, dependency: +p.dependency, median_chronos: +p.median_chronos, n_models: +p.n_models, degree: +p.degree }))
        .filter(d => Number.isFinite(d.impact) && Number.isFinite(d.dependency));
    if (!data.length) { container.innerHTML = '<p class="field-hint">No valid DepMap observations returned.</p>'; return; }

    const margin = { top: 18, right: 26, bottom: 62, left: 73 };
    const W = Math.max(container.getBoundingClientRect().width || 680, 420);
    const H = 420;
    const iW = W - margin.left - margin.right;
    const iH = H - margin.top  - margin.bottom;
    const xMax  = d3.max(data, d => d.impact) || 1;
    const yExt  = d3.extent(data, d => d.dependency);
    const yPad  = Math.max((yExt[1] - yExt[0]) * 0.08, 0.05);
    const x = d3.scaleLinear().domain([0, xMax * 1.04]).nice().range([0, iW]);
    const y = d3.scaleLinear().domain([yExt[0] - yPad, yExt[1] + yPad]).nice().range([iH, 0]);

    const svg = d3.select(container).append('svg').attr('width', W).attr('height', H);
    const g   = svg.append('g').attr('transform', `translate(${margin.left},${margin.top})`);
    g.append('g').attr('class', 'grid').call(d3.axisLeft(y).ticks(6).tickSize(-iW).tickFormat(''))
        .selectAll('line').attr('stroke', '#e2e8f0').attr('stroke-dasharray', '3,3');
    g.selectAll('.domain').remove();

    g.selectAll('circle').data(data).join('circle')
        .attr('cx', d => x(d.impact)).attr('cy', d => y(d.dependency))
        .attr('r', 4).attr('fill', '#2563eb').attr('fill-opacity', 0.55).attr('stroke', '#1d4ed8').attr('stroke-width', 0.5)
        .on('mouseover', (event, d) => showTooltip(`<strong>${d.gene}</strong><br>Impact: ${d3.format('.4f')(d.impact)}%<br>Median Chronos: ${d3.format('+.3f')(d.median_chronos)}<br>−Median (dependency): ${d3.format('+.3f')(d.dependency)}<br>Breast models (finite): ${d.n_models}<br>Degree: ${d.degree}`, event))
        .on('mousemove', moveTooltip).on('mouseleave', hideTooltip);

    g.append('g').attr('transform', `translate(0,${iH})`).call(d3.axisBottom(x).ticks(6));
    g.append('g').call(d3.axisLeft(y).ticks(6));
    g.append('text').attr('x', iW / 2).attr('y', iH + 52).attr('text-anchor', 'middle').attr('fill', '#64748b').attr('font-size', '12px').text('Absolute global-efficiency change after virtual knockout (%)');
    g.append('text').attr('transform', `translate(-55,${iH / 2}) rotate(-90)`).attr('text-anchor', 'middle').attr('fill', '#64748b').attr('font-size', '12px').text('DepMap dependency (−median Chronos)');
}

/* ═══════════════════════════════════════════════════════════════════
   INITIALIZATION
═══════════════════════════════════════════════════════════════════ */
