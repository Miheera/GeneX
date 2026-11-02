import { state } from '../store.js';
import { getUserScopedValue, setUserScopedValue } from '../state.js';
import { API_BASE, apiFetch, fmt, fmtPct, setElem, showElem, hideElem, showTooltip, hideTooltip, showError, hideError, getPathwayEnrichment } from '../api.js';
import { COLORS, rwrColorScale, edgePassesThreshold, getSeedSubnetwork, renderGraph, renderSeedView, refreshCanvasStats, selectNode, fitGenxNetwork, renderSimulationCanvas, tearDownSimulationCanvas } from '../graph.js';

export function enterSimulationView() {
    const picker = document.getElementById('perturb-gene-search');
    const selected = state.selectedGene || state.selectedNodeId;
    if (picker && selected) picker.value = selected;
    if (selected) selectNode(selected);
    renderSimulationCanvas();
}

export function leaveSimulationView() {
    tearDownSimulationCanvas();
}

export function setupPerturbationControls() {
    // Type toggle
    const typeGroup = document.getElementById('perturb-type-toggle');
    typeGroup?.querySelectorAll('.toggle-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            typeGroup.querySelectorAll('.toggle-btn').forEach(b => b.classList.remove('active'));
            btn.classList.add('active');
            state.perturbationType = btn.dataset.type;
            const strengthSec = document.getElementById('strength-section');
            const synergySec  = document.getElementById('synergy-section');
            if (strengthSec) strengthSec.hidden = (state.perturbationType === 'knockout');
            if (synergySec)  synergySec.hidden  = (state.perturbationType === 'knockout');
        });
    });

    // Strength slider
    const slider = document.getElementById('strength-slider');
    const sliderLbl = document.getElementById('slider-value');
    slider?.addEventListener('input', () => {
        state.perturbStrength = +slider.value / 100;
        if (sliderLbl) sliderLbl.textContent = slider.value + '%';
    });

    // Synergy enable checkbox
    const enableSyn = document.getElementById('enable-synergy');
    enableSyn?.addEventListener('change', () => {
        const geneBInput = document.getElementById('synergy-gene-b');
        if (geneBInput) geneBInput.disabled = !enableSyn.checked;
    });
    document.getElementById('run-synergy')?.addEventListener('click', () => {
        const geneA = state.perturbGeneId || state.selectedGene;
        const geneB = document.getElementById('synergy-gene-b')?.value?.trim().toUpperCase();
        if (geneA && geneB) runSynergyAnalysis(geneA, geneB);
    });
    document.getElementById('synergy-gene-b')?.addEventListener('input', event => {
        state.candidatePair = event.target.value.trim().toUpperCase() || null;
    });
    document.getElementById('save-gene-shortlist')?.addEventListener('click', () => saveShortlist({ genes: [state.perturbGeneId || state.selectedGene].filter(Boolean) }));
    document.getElementById('save-pair-shortlist')?.addEventListener('click', () => saveShortlist({ pair: [state.perturbGeneId || state.selectedGene, state.candidatePair].filter(Boolean) }));

    // Run button
    document.getElementById('btn-simulate')?.addEventListener('click', runPerturbation);

    // Reset
    document.getElementById('btn-reset')?.addEventListener('click', resetPerturbation);
}

export function resetPerturbation() {
    state.perturbGeneId   = null;
    state.lastRwrScores   = null;
    state.rwrFocusActive  = false;
    state.perturbationType = 'inhibition';
    state.perturbStrength  = 0.5;

    // Reset form UI
    const slider    = document.getElementById('strength-slider');
    const sliderLbl = document.getElementById('slider-value');
    if (slider)    slider.value = '50';
    if (sliderLbl) sliderLbl.textContent = '50%';

    document.getElementById('perturb-gene-search') &&
        (document.getElementById('perturb-gene-search').value = '');
    document.getElementById('perturb-selected-gene') &&
        (document.getElementById('perturb-selected-gene').textContent = 'No gene selected');
    document.getElementById('btn-simulate') &&
        (document.getElementById('btn-simulate').disabled = true);
    hideElem('perturb-selected-degree');
    hideError('simulate-error');
    hideElem('knockout-results');
    hideElem('rwr-results');
    hideElem('synergy-results');
    hideElem('impact-section');
    hideElem('rwr-focus-bar');
    hideElem('rwr-focus-bar-p');
    showElem('results-empty-hint');

    // Reset toggle
    document.getElementById('perturb-type-toggle')?.querySelectorAll('.toggle-btn').forEach((b, i) => {
        b.classList.toggle('active', i === 1); // inhibition is index 1
    });
    document.getElementById('strength-section').hidden = false;

    // Restore canvas
    state.selectedNodeId = null;
    renderSeedView();
    recolorNodes();

    // Reset explorer canvas legend
    showElem('canvas-legend-default');
    hideElem('canvas-legend-rwr');
    showElem('canvas-legend-default-p');
    hideElem('canvas-legend-rwr-p');
}

export async function runPerturbation() {
    if (!state.perturbGeneId) return;
    const errorEl  = document.getElementById('simulate-error');
    const runBtn   = document.getElementById('btn-simulate');
    const banner   = document.getElementById('perturb-running-banner');
    hideError('simulate-error');
    if (runBtn) runBtn.disabled = true;
    if (banner) banner.hidden = false;
    hideElem('knockout-results');
    hideElem('rwr-results');
    hideElem('synergy-results');
    hideElem('impact-section');
    hideElem('rwr-focus-bar');
    showElem('results-empty-hint');

    try {
        const body = {
            cancer: state.cancerType || 'breast',
            gene_id:           state.perturbGeneId,
            perturbation_type: state.perturbationType,
            strength:          state.perturbationType === 'knockout' ? 1 : state.perturbStrength,
            // The simulator displays primary RWR results only. The costly
            // nine-scenario TSI ensemble remains available to API callers.
            include_stability: false,
        };
        const res = await apiFetch(`${API_BASE}/api/perturb`, {
            method:  'POST',
            headers: { 'Content-Type': 'application/json' },
            body:    JSON.stringify(body),
        });
        if (!res.ok) {
            const err = await res.json();
            throw new Error(err.detail || `Server error HTTP ${res.status}`);
        }
        const data = await res.json();
        state.lastPerturbationData = { data, cancer: state.cancerType || 'breast' };

        hideElem('results-empty-hint');

        if (state.perturbationType === 'knockout') {
            displayKnockoutResults(data);
            animateKnockout(state.perturbGeneId);
        } else {
            state.lastRwrScores = data.propagation_scores || {};
            displayRwrResults(data);
            applyRwrColoring();
        }
        const affected = state.perturbationType === 'knockout'
            ? (data.top_impacted || []).map(item => item.gene)
            : (data.top_impacted_genes || []).map(item => item.gene);
        await updatePathwayEnrichment(
            [state.perturbGeneId, ...affected],
            state.perturbationType === 'knockout' ? 'knockout' : 'rwr',
            state.perturbGeneId,
        );

        // Synergy (if enabled)
        const enableSyn = document.getElementById('enable-synergy');
        const geneBVal  = document.getElementById('synergy-gene-b')?.value?.trim().toUpperCase();
        if (enableSyn?.checked && geneBVal && state.perturbationType !== 'knockout') {
            await runSynergyAnalysis(state.perturbGeneId, geneBVal);
        }

    } catch(err) {
        showError('simulate-error', err.message);
        console.error('Perturbation error:', err);
    } finally {
        if (runBtn) runBtn.disabled = false;
        if (banner) banner.hidden = true;
    }
}

export function displayKnockoutResults(data) {
    showElem('knockout-results');
    // Backend fields: efficiency_baseline, efficiency_perturbed, efficiency_delta_pct,
    // impact_score, connected_components, lcc_size, lcc_fraction, top_impacted.
    setElem('ko-baseline',    fmt(data.efficiency_baseline,   6));
    setElem('ko-perturbed',   fmt(data.efficiency_perturbed,  6));
    const delta  = data.efficiency_delta_pct ?? 0;
    const impact = data.impact_score ?? 0;
    const koEl   = document.getElementById('ko-delta');
    if (koEl) {
        koEl.textContent = fmtPct(delta, 3);
        koEl.className   = 'metric-val ' + (delta < 0 ? 'metric-delta-neg' : 'metric-delta-pos');
    }
    setElem('ko-impact',      fmt(impact, 4));
    setElem('ko-components',  data.connected_components ?? '—');
    const lccFrac = data.lcc_fraction != null ? ` (${fmtPct(data.lcc_fraction * 100, 1)} of graph)` : '';
    setElem('ko-lcc',         data.lcc_size ? `${data.lcc_size} nodes${lccFrac}` : '—');
    // top_impacted is an array of {gene, delta_bc, direction}
    const topImpacted = (data.top_impacted || []).map(g => ({
        gene: g.gene,
        propagation_score: g.delta_bc,   // reuse chart field
        absolute_score:    Math.abs(g.delta_bc),
    }));
    renderImpactChart(topImpacted);
    document.getElementById('impact-chart-title') &&
        (document.getElementById('impact-chart-title').textContent = 'Top betweenness changes');
}

export function displayRwrResults(data) {
    showElem('rwr-results');
    setElem('rwr-target',     data.target_gene);
    setElem('rwr-type',       data.perturbation_type);
    setElem('rwr-iterations', data.iterations);
    setElem('rwr-strength',   fmtPct(+(data.perturbation_strength || 0) * 100, 0));
    setElem('rwr-alpha',      data.alpha ?? '0.85');

    renderImpactChart(data.top_impacted_genes || []);
    showElem(state.activeCanvasSvgId === 'network-svg-p' ? 'rwr-focus-bar-p' : 'rwr-focus-bar');
    requestAnimationFrame(() => fitGenxNetwork?.());

    // Update the legend belonging to the active view's canvas.
    const simulatorCanvas = state.activeCanvasSvgId === 'network-svg-p';
    showElem(simulatorCanvas ? 'canvas-legend-rwr-p' : 'canvas-legend-rwr');
    hideElem(simulatorCanvas ? 'canvas-legend-default-p' : 'canvas-legend-default');
}

export function applyRwrColoring() {
    if (!state.nodeSel) return;
    state.nodeSel.transition().duration(550).ease(d3.easeCubicOut)
        .attr('fill', d => {
            const score = state.lastRwrScores?.[d.id] ?? 0;
            const clamped = Math.max(-state.RWR_CLAMP, Math.min(state.RWR_CLAMP, score));
            const t = clamped / state.RWR_CLAMP;
            return rwrColorScale(t);
        })
        .attr('stroke', d => {
            const score = state.lastRwrScores?.[d.id] ?? 0;
            if (Math.abs(score) < 1e-6) return '#fff';
            const clamped = Math.max(-state.RWR_CLAMP, Math.min(state.RWR_CLAMP, score));
            const t = clamped / state.RWR_CLAMP;
            return rwrColorScale(t);
        })
        .attr('stroke-width', d => {
            const score = state.lastRwrScores?.[d.id] ?? 0;
            // Give higher-signal nodes a more prominent border
            return Math.abs(score) > state.RWR_CLAMP * 0.5 ? 2.5 : 1.5;
        })
        .style('filter', d => {
            const score = state.lastRwrScores?.[d.id] ?? 0;
            if (Math.abs(score) <= state.RWR_CLAMP * 0.5) return null;
            const t = Math.max(-1, Math.min(1, score / state.RWR_CLAMP));
            return `drop-shadow(0 0 4px ${rwrColorScale(t)})`;
        });
}

export function animateKnockout(geneId) {
    if (!state.nodeSel) return;
    state.nodeSel.filter(d => d.id === geneId)
        .transition().duration(300).attr('r', 18).attr('fill', COLORS.ko).attr('fill-opacity', 0.7)
        .transition().duration(400).attr('r', 0).attr('fill-opacity', 0).remove();
    state.linkSel?.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return s === geneId || t === geneId;
    }).transition().duration(500).attr('stroke-opacity', 0).remove();
}

export async function runSynergyAnalysis(geneA, geneB) {
    const runBtn = document.getElementById('run-synergy');
    const results = document.getElementById('synergy-results');
    if (runBtn) { runBtn.disabled = true; runBtn.textContent = 'Running synergy…'; }
    if (results) { results.hidden = false; setElem('syn-score', 'Running several network solves…'); }
    try {
        const res = await apiFetch(`${API_BASE}/api/synergy`, {
            method:  'POST',
            headers: { 'Content-Type': 'application/json' },
            body:    JSON.stringify({ gene_a: geneA, gene_b: geneB, cancer: state.cancerType || 'breast' }),
        });
        if (!res.ok) {
            const err = await res.json();
            throw new Error(err.detail || `Server error HTTP ${res.status}`);
        }
        const data = await res.json();
        state.lastSynergyData = { data, cancer: state.cancerType || 'breast' };
        showElem('synergy-results');
        setElem('syn-pair', `${geneA} + ${geneB}`);
        state.candidatePair = geneB;
        const badge = document.getElementById('syn-evidence-badge');
        const evidenceClass = data.evidence_classification || 'computational_candidate_only';
        if (badge) {
            badge.textContent = evidenceClass === 'validated_combination' ? 'Validated combination' : 'Computational candidate only';
            badge.dataset.class = evidenceClass;
        }
        // Optionally overlay synergy scores; for now, display text summary
        const topSyn = Object.entries(data.synergy_scores || {})
            .sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]))
            .slice(0, 5)
            .map(([g, s]) => `${g}: ${fmt(s, 5)}`).join(', ');
        setElem('syn-score', `Top synergy scores: ${topSyn || 'No data'}`);
        setElem('syn-caveat', 'Model-derived non-additivity under the restart-seed model. Not synthetic lethality evidence.');
        const topGenes = (data.top_synergy_genes || []).map(item => item.gene);
        await updatePathwayEnrichment([geneA, geneB, ...topGenes], 'synergy', `${geneA} + ${geneB}`);
    } catch(err) {
        console.warn('Synergy request error:', err);
        setElem('syn-score', `Synergy failed: ${err.message}`);
    } finally {
        if (runBtn) { runBtn.disabled = false; runBtn.textContent = 'Run synergy'; }
    }
}

async function updatePathwayEnrichment(genes, analysisType, context) {
    const status = document.getElementById('pathway-enrichment-status');
    const body = document.getElementById('pathway-enrichment-rows');
    if (status) status.textContent = 'Calculating Reactome pathway enrichment…';
    if (body) body.innerHTML = '<tr><td colspan="5" class="candidate-empty">Calculating…</td></tr>';
    try {
        const cancer = state.cancerType || 'breast';
        const result = await getPathwayEnrichment(genes, { cancer, analysisType, context });
        if ((state.cancerType || 'breast') !== cancer) return;
        state.lastPathwayEnrichment = result;
        if (status) status.textContent = `${result.query_gene_count} affected genes · ${result.pathways.length} pathways returned · ${analysisType} · ${context}`;
        if (!body) return;
        if (!result.pathways.length) {
            body.innerHTML = '<tr><td colspan="5" class="candidate-empty">No Reactome pathways met the minimum overlap.</td></tr>';
            return;
        }
        body.replaceChildren(...result.pathways.map(pathway => {
            const row = document.createElement('tr');
            for (const value of [
                `${pathway.pathway} (${pathway.reactome_id})`,
                (pathway.overlapping_genes || []).join(', '),
                `${pathway.overlap_count}/${pathway.pathway_size}`,
                Number(pathway.p_value).toExponential(2),
                Number(pathway.q_value).toExponential(2),
            ]) {
                const cell = document.createElement('td');
                cell.textContent = value;
                row.append(cell);
            }
            return row;
        }));
    } catch (error) {
        if (status) status.textContent = `Pathway enrichment unavailable: ${error.message}`;
        if (body) body.innerHTML = '<tr><td colspan="5" class="candidate-empty">Could not calculate pathway enrichment.</td></tr>';
    }
}

function saveShortlist(item) {
    const items = getUserScopedValue('shortlist-pairs', []);
    items.push({ ...item, saved_at: new Date().toISOString() });
    setUserScopedValue('shortlist-pairs', items);
}

/* ═══════════════════════════════════════════════════════════════════
   IMPACT BAR CHART
═══════════════════════════════════════════════════════════════════ */
export function renderRWRBarChart(genes) {
    const container = document.getElementById('impact-chart-container');
    if (!container) return;
    container.innerHTML = '';

    if (!genes || !genes.length) {
        container.innerHTML = '<p class="field-hint" style="padding:10px 0;">No impacted genes returned.</p>';
        return;
    }

    const top = genes.slice(0, 10);
    showElem('impact-section');

    const hasSign = top.some(g => g.propagation_score != null);
    const colorOf = g => {
        if (!hasSign) return '#4a90d9';
        return (g.propagation_score ?? g.absolute_score ?? 0) >= 0 ? '#b2182b' : '#2166ac';
    };

    const margin = { top: 6, right: 48, bottom: 6, left: 56 };
    const W = container.clientWidth || 280;
    const H = top.length * 22 + margin.top + margin.bottom;
    const innerW = W - margin.left - margin.right;
    const innerH = H - margin.top  - margin.bottom;

    const xMax = d3.max(top, d => Math.abs(d.propagation_score ?? d.absolute_score ?? 0)) || 1;
    const xScale = d3.scaleLinear().domain([0, xMax]).range([0, innerW]);
    const yScale = d3.scaleBand().domain(top.map(d => d.gene)).range([0, innerH]).padding(0.25);

    const svg = d3.select(container).append('svg').attr('width', W).attr('height', H);
    const g   = svg.append('g').attr('transform', `translate(${margin.left},${margin.top})`);

    g.selectAll('rect').data(top).join('rect')
        .attr('y', d => yScale(d.gene))
        .attr('height', yScale.bandwidth())
        .attr('x', 0)
        .attr('width', 0)
        .attr('fill', d => colorOf(d))
        .attr('rx', 3)
        .transition().duration(500).delay((d, i) => i * 40)
        .attr('width', d => xScale(Math.abs(d.propagation_score ?? d.absolute_score ?? 0)));

    g.selectAll('text.gene-lbl').data(top).join('text')
        .attr('class', 'gene-lbl')
        .attr('x', -4).attr('y', d => yScale(d.gene) + yScale.bandwidth() / 2)
        .attr('dy', '.35em').attr('text-anchor', 'end')
        .attr('font-size', '9px').attr('fill', '#475569').attr('font-family', 'Inter,sans-serif')
        .text(d => d.gene);

    g.selectAll('text.val-lbl').data(top).join('text')
        .attr('class', 'val-lbl')
        .attr('y', d => yScale(d.gene) + yScale.bandwidth() / 2)
        .attr('dy', '.35em').attr('text-anchor', 'start')
        .attr('font-size', '8px').attr('fill', '#64748b').attr('font-family', 'Inter,sans-serif')
        .attr('x', d => xScale(Math.abs(d.propagation_score ?? d.absolute_score ?? 0)) + 4)
        .text(d => d3.format('.4f')(Math.abs(d.propagation_score ?? d.absolute_score ?? 0)));
}

// Legacy caller name retained for the knockout result panel.
export function renderImpactChart(genes) { renderRWRBarChart(genes); }

/* ═══════════════════════════════════════════════════════════════════
   ATTACK TOLERANCE
═══════════════════════════════════════════════════════════════════ */
