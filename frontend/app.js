/* ---- store.js ---- */
/* Shared mutable application state exposed during the first extraction pass.
   Modules import this file before using the legacy cross-module identifiers. */
function loadSavedNodePositions() {
    try { return JSON.parse(localStorage.getItem('genx-node-layout-v1') || '{}'); }
    catch { return {}; }
}

function persistNodePositions() {
    try { localStorage.setItem(state.NODE_LAYOUT_STORAGE_KEY, JSON.stringify(state.savedNodePositions)); }
    catch { /* Keep the current session usable if browser storage is unavailable. */ }
}

const state = {
    SEED_GENES: [
        'BRCA1', 'BRCA2', 'TP53', 'ATM', 'CHEK2', 'PALB2', 'PTEN',
        'STK11', 'CDH1', 'NBN', 'BARD1', 'BRIP1', 'RAD51C'
    ],
    DEFAULT_THRESHOLD: 900,
    MAX_SEED_PARTNERS_PER_GENE: 4,
    RWR_CLAMP: 0.05,
    currentUser: null,
    fullGraphData: null,
    canvasGraphData: null,
    allGeneList: [],
    d3Simulation: null,
    svgRoot: null,
    zoomBehavior: null,
    nodeSel: null,
    linkSel: null,
    linkWidthScale: null,
    NODE_LAYOUT_STORAGE_KEY: 'genx-node-layout-v1',
    savedNodePositions: null,
    hoveredNodeId: null,
    labelSel: null,
    selectedNodeId: null,
    networkView: 'seed',
    edgeThreshold: 900,
    lastRwrScores: null,
    rwrFocusActive: false,
    perturbGeneId: null,
    perturbationType: 'inhibition',
    perturbStrength: 0.5,
    tolDataCache: {},
    tolStrategy: 'degree',
    tolMetric: 'efficiency',
    threshData: null,
    threshMetric: 'edge_count',
    cosmicData: null,
    cosmicMetric: 'f1',
    topN: 20,
    dgidbCache: null,
    dgidbLoadedTopN: 0,
    dgidbRequest: null,
    candidateRowsByGene: new Map(),
    candidateTableRows: [],
    candidateCoverage: 'imputed',
    dashboardInitialized: false,
    activeView: 'explorer',
    tooltip: document.getElementById('node-tooltip')
};
state.savedNodePositions = loadSavedNodePositions();

/* ---- api.js ---- */

const API_BASE = '';

/* ═══════════════════════════════════════════════════════════════════
   UTILS
═══════════════════════════════════════════════════════════════════ */
async function apiFetch(url, options = {}) {
    return fetch(url, { credentials: 'include', ...options });
}

function fmt(n, digits = 4) {
    if (n == null || !isFinite(n)) return '—';
    return Number(n).toFixed(digits);
}
function fmtPct(n, digits = 2) {
    if (n == null || !isFinite(n)) return '—';
    return Number(n).toFixed(digits) + '%';
}

function showTooltip(html, event) {
    state.tooltip.innerHTML = html;
    state.tooltip.style.display = 'block';
    state.tooltip.setAttribute('aria-hidden', 'false');
    moveTooltip(event);
}
function moveTooltip(event) {
    const pad = 14;
    let left = event.clientX + pad;
    let top  = event.clientY - 10;
    if (left + 210 > window.innerWidth)  left = event.clientX - 210 - pad;
    if (top  + 100 > window.innerHeight) top  = event.clientY - 100;
    state.tooltip.style.left = left + 'px';
    state.tooltip.style.top  = top  + 'px';
}
function hideTooltip() {
    state.tooltip.style.display = 'none';
    state.tooltip.setAttribute('aria-hidden', 'true');
}

function setElem(id, txt) {
    const el = document.getElementById(id);
    if (el) el.textContent = txt;
}
function showElem(id)   { const el = document.getElementById(id); if (el) el.hidden = false; }
function hideElem(id)   { const el = document.getElementById(id); if (el) el.hidden = true;  }
function showError(id, msg) { const el = document.getElementById(id); if (el) { el.textContent = msg; el.hidden = false; } }
function hideError(id)      { const el = document.getElementById(id); if (el) el.hidden = true; }

/* ---- graph.js ---- */

/* ═══════════════════════════════════════════════════════════════════
   GRAPH LOADING & FILTERING
═══════════════════════════════════════════════════════════════════ */
async function loadGraph(cancerKey = 'breast_cancer') {
    const statusEl = document.getElementById('graph-status');
    statusEl.textContent = 'Loading graph…';
    statusEl.hidden = false;

    try {
        const [res, configRes] = await Promise.all([
            apiFetch(`${API_BASE}/api/graph/${cancerKey}`),
            apiFetch(`${API_BASE}/api/config/seeds`),
        ]);
        if (!res.ok) throw new Error(`Server returned HTTP ${res.status}`);
        if (configRes.ok) {
            const config = await configRes.json();
            if (Array.isArray(config.seed_genes) && config.seed_genes.length) {
                state.SEED_GENES = config.seed_genes;
            }
            if (Number.isFinite(+config.min_confidence_score)) {
                state.DEFAULT_THRESHOLD = +config.min_confidence_score;
                state.edgeThreshold = state.DEFAULT_THRESHOLD;
                const slider = document.getElementById('edge-threshold');
                if (slider) slider.value = String(state.DEFAULT_THRESHOLD);
            }
        }
        state.fullGraphData = await res.json();
        // Normalise: backend uses 'edges', D3 helpers expect 'links'
        if (!state.fullGraphData.links && state.fullGraphData.edges) {
            state.fullGraphData.links = state.fullGraphData.edges;
        }
        state.fullGraphData.links = state.fullGraphData.links || [];

        // Populate gene datalists
        state.allGeneList = state.fullGraphData.nodes.map(n => n.id).sort();
        populateDatalist('gene-options',   state.allGeneList);
        populateDatalist('gene-options-p', state.allGeneList);
        populateDatalist('gene-options-p2',state.allGeneList);

        // Update full graph stats
        setElem('stat-nodes',      state.fullGraphData.nodes.length.toLocaleString());
        setElem('stat-edges',      state.fullGraphData.links.length.toLocaleString());
        setElem('ctx-graph-nodes', state.fullGraphData.nodes.length.toLocaleString());
        setElem('ctx-graph-edges', state.fullGraphData.links.length.toLocaleString());


        // Render seed view
        renderSeedView();
        statusEl.hidden = true;

    } catch(err) {
        statusEl.textContent = `Error loading network: ${err.message}`;
        console.error('Graph load error:', err);
    }
}

function populateDatalist(id, genes) {
    const dl = document.getElementById(id);
    if (!dl) return;
    dl.innerHTML = genes.map(g => `<option value="${g}">`).join('');
}

function filterByThreshold(nodes, links, threshold) {
    const validNodes = new Set(nodes.map(n => n.id));
    const filteredLinks = links.filter(l => {
        const w = edgeConfidence(l);
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return w >= threshold && validNodes.has(s) && validNodes.has(t);
    });
    // Keep nodes that appear in at least one edge or are seeds
    const connectedSet = new Set();
    filteredLinks.forEach(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        connectedSet.add(s); connectedSet.add(t);
    });
    state.SEED_GENES.forEach(g => { if (validNodes.has(g)) connectedSet.add(g); });
    const filteredNodes = nodes.filter(n => connectedSet.has(n.id));
    return { nodes: filteredNodes, links: filteredLinks };
}

// The API returns normalized STRING probabilities [0.9, 1.0], while the
// threshold control uses the original STRING score scale [900, 1000].
function edgeConfidence(link) {
    const value = +(link.weight ?? link.score ?? 0);
    return value <= 1 ? value * 1000 : value;
}

function edgePassesThreshold(link, threshold = state.edgeThreshold) {
    return edgeConfidence(link) >= threshold;
}

function filterPrimarySeedSubnetwork(fullGraphData) {
    if (!fullGraphData) return { nodes: [], links: [] };
    const { nodes, links } = fullGraphData;
    const seedSet = new Set(state.SEED_GENES);
    // Limit the overview to the strongest four 1-hop partners per seed. The
    // full graph remains available for search and on-demand neighborhood views.
    const seedLinks = links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return edgePassesThreshold(l) && (seedSet.has(s) || seedSet.has(t));
    });
    const nodeSet = new Set(state.SEED_GENES.filter(g => nodes.some(n => n.id === g)));
    state.SEED_GENES.forEach(seed => {
        seedLinks
            .filter(l => {
                const s = typeof l.source === 'object' ? l.source.id : l.source;
                const t = typeof l.target === 'object' ? l.target.id : l.target;
                return s === seed || t === seed;
            })
            .sort((a, b) => edgeConfidence(b) - edgeConfidence(a))
            .slice(0, state.MAX_SEED_PARTNERS_PER_GENE)
            .forEach(l => {
                nodeSet.add(typeof l.source === 'object' ? l.source.id : l.source);
                nodeSet.add(typeof l.target === 'object' ? l.target.id : l.target);
            });
    });
    // Include confident links between selected nodes to keep the overview connected.
    const subNodes = nodes.filter(n => nodeSet.has(n.id));
    const subLinks = links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return nodeSet.has(s) && nodeSet.has(t) && edgePassesThreshold(l);
    });
    return { nodes: subNodes, links: subLinks };
}

function getSeedSubnetwork() {
    return filterPrimarySeedSubnetwork(state.fullGraphData);
}

function getNeighborhood(centerId) {
    if (!state.fullGraphData) return { nodes: [], links: [] };
    const { nodes, links } = state.fullGraphData;
    const neighborSet = new Set([centerId]);
    links.forEach(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        if (s === centerId) neighborSet.add(t);
        if (t === centerId) neighborSet.add(s);
    });
    const subNodes = nodes.filter(n => neighborSet.has(n.id));
    const subLinks = links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return neighborSet.has(s) && neighborSet.has(t) && edgePassesThreshold(l);
    });
    return { nodes: subNodes, links: subLinks };
}

function renderSeedView() {
    state.networkView   = 'seed';
    state.canvasGraphData = getSeedSubnetwork();
    renderGraph(state.canvasGraphData);
    document.getElementById('show-full-network').classList.add('active');
    document.getElementById('show-neighborhood').classList.remove('active');
    document.getElementById('show-neighborhood').disabled = !state.selectedNodeId;
}

/* ═══════════════════════════════════════════════════════════════════
   D3 FORCE SIMULATION
═══════════════════════════════════════════════════════════════════ */
const COLORS = {
    default:  '#4a90d9',
    seed:     '#7c3aed',
    selected: '#f97316',
    ko:       '#ef4444',  // knocked out (animated removal)
};

// Diverging color scale for signed Δr.
// Negative Δr → blue, positive Δr → red. Reverse RdBu's native direction.
const rwrColorScale = d3.scaleDiverging(t => d3.interpolateRdBu(1 - t)).domain([-1, 0, 1]);

function nodeColor(d) {
    if (state.lastRwrScores && !state.rwrFocusActive) {
        // Map signed Δr to color. Clamp to ±state.RWR_CLAMP.
        // Negative → blue, positive → red (domain [-1, 0, 1] with interpolateRdBu).
        const score = state.lastRwrScores[d.id] ?? 0;
        const clamped = Math.max(-state.RWR_CLAMP, Math.min(state.RWR_CLAMP, score));
        // Normalise to [-1, 1]
        const t = clamped / state.RWR_CLAMP;
        return rwrColorScale(t);
    }
    if (d.id === state.selectedNodeId) return COLORS.selected;
    if (state.SEED_GENES.includes(d.id)) return COLORS.seed;
    return COLORS.default;
}

function nodeRadius(d) {
    if (state.SEED_GENES.includes(d.id)) return 9;
    const deg = d._canvasDeg ?? d.degree ?? (state.canvasGraphData?.links?.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return s === d.id || t === d.id;
    }).length ?? 0);
    return Math.max(5, Math.min(14, 4 + Math.sqrt(deg || 1)));
}

function renderGraph(data) {
    const svgEl = document.getElementById('network-svg');
    if (!svgEl) return;
    state.hoveredNodeId = null;

    const W = svgEl.clientWidth  || svgEl.getBoundingClientRect().width  || 800;
    const H = svgEl.clientHeight || svgEl.getBoundingClientRect().height || 600;

    // Stop old simulation
    if (state.d3Simulation) state.d3Simulation.stop();

    // Clear
    d3.select(svgEl).selectAll('*').remove();

    if (!data || !data.nodes.length) {
        refreshCanvasStats();
        return;
    }

    // Reuse saved normalized positions so dragged nodes stay put through
    // threshold changes, subnetwork refreshes, and page reloads.
    const nodes = data.nodes.map(n => {
        const position = state.savedNodePositions[n.id];
        if (!position) return { ...n };
        const x = position.x * W;
        const y = position.y * H;
        return { ...n, x, y, fx: x, fy: y };
    });
    const links = data.links.map(l => ({
        source: typeof l.source === 'object' ? l.source.id : l.source,
        target: typeof l.target === 'object' ? l.target.id : l.target,
        weight: edgeConfidence(l),
    }));

    // Compute canvas degree for radius sizing
    const degreeMap = {};
    links.forEach(l => {
        degreeMap[l.source] = (degreeMap[l.source] || 0) + 1;
        degreeMap[l.target] = (degreeMap[l.target] || 0) + 1;
    });
    nodes.forEach(n => { n._canvasDeg = degreeMap[n.id] || 0; });

    state.svgRoot = d3.select(svgEl);
    const g = state.svgRoot.append('g').attr('id', 'graph-g');

    // Zoom / pan
    state.zoomBehavior = d3.zoom().scaleExtent([0.1, 8]).on('zoom', ({ transform }) => {
        g.attr('transform', transform);
    });
    state.svgRoot.call(state.zoomBehavior).on('dblclick.zoom', null);

    // Weight → stroke-width mapping
    const wMax = d3.max(links, l => l.weight) || 1000;
    state.linkWidthScale = d3.scaleLinear().domain([state.edgeThreshold, wMax]).range([0.4, 2.5]).clamp(true);

    // Links
    state.linkSel = g.append('g').attr('class', 'links')
        .selectAll('line')
        .data(links)
        .join('line')
        .attr('stroke', '#cbd5e1')
        .attr('stroke-width', d => state.linkWidthScale(d.weight))
        .attr('stroke-opacity', d => edgeBaseOpacity(d.weight));

    // Nodes
    state.nodeSel = g.append('g').attr('class', 'nodes')
        .selectAll('circle')
        .data(nodes, d => d.id)
        .join('circle')
        .attr('r', nodeRadius)
        .attr('fill', d => nodeColor(d))
        .attr('stroke', '#fff')
        .attr('stroke-width', 1.5)
        .attr('cursor', 'pointer')
        .on('mouseover', (event, d) => {
            state.hoveredNodeId = d.id;
            updateLinkEmphasis(d.id);
            showTooltip(
                `<strong>${d.id}</strong><br>Canvas degree: ${d._canvasDeg || 0}${state.SEED_GENES.includes(d.id) ? '<br><em>Seed gene</em>' : ''}${state.lastRwrScores ? `<br>Signed Δr: ${fmt(state.lastRwrScores[d.id], 5)}` : ''}`,
                event
            );
        })
        .on('mousemove', moveTooltip)
        .on('mouseleave', () => {
            state.hoveredNodeId = null;
            updateLinkEmphasis(state.selectedNodeId);
            hideTooltip();
        })
        .on('click', (event, d) => selectNode(d.id))
        .on('dblclick', (event, d) => {
            event.stopPropagation();
            expandNeighborhood(d.id);
        })
        .call(
            d3.drag()
                .on('start', (event, d) => {
                    if (!event.active) state.d3Simulation.alphaTarget(0.3).restart();
                    d.fx = d.x; d.fy = d.y;
                })
                .on('drag', (event, d) => { d.fx = event.x; d.fy = event.y; })
                .on('end', (event, d) => {
                    if (!event.active) state.d3Simulation.alphaTarget(0);
                    // Leave the node fixed at its dragged location. Saving
                    // normalized coordinates also carries the layout across
                    // a rerender or reload without disabling physics nearby.
                    d.fx = d.x; d.fy = d.y;
                    state.savedNodePositions[d.id] = { x: d.x / W, y: d.y / H };
                    persistNodePositions();
                })
        );

    // Labels — only for seeds + selected
    state.labelSel = g.append('g').attr('class', 'labels')
        .selectAll('text')
        .data(nodes.filter(n => state.SEED_GENES.includes(n.id)))
        .join('text')
        .attr('class', 'node-label')
        .attr('dy', '-10px')
        .attr('text-anchor', 'middle')
        .attr('font-size', '9px')
        .attr('font-weight', '600')
        .text(d => d.id);

    // Force simulation
    state.d3Simulation = d3.forceSimulation(nodes)
        .force('link',   d3.forceLink(links).id(d => d.id).distance(76).strength(0.32))
        .force('charge', d3.forceManyBody().strength(-220))
        .force('center', d3.forceCenter(W / 2, H / 2))
        .force('x',      d3.forceX(W / 2).strength(0.04))
        .force('y',      d3.forceY(H / 2).strength(0.04))
        // The collision radius must include the actual rendered node radius;
        // a fixed 8px radius allowed larger high-degree circles to overlap.
        .force('collide',d3.forceCollide(d => nodeRadius(d) + 5).iterations(2))
        .on('tick', () => {
            state.linkSel
                .attr('x1', d => d.source.x).attr('y1', d => d.source.y)
                .attr('x2', d => d.target.x).attr('y2', d => d.target.y);
            state.nodeSel.attr('cx', d => d.x).attr('cy', d => d.y);
            state.labelSel.attr('x', d => d.x).attr('y', d => d.y);
        });

    updateLinkEmphasis(state.hoveredNodeId || state.selectedNodeId, false);

    refreshCanvasStats();

    // New canvas contents (for example a focused RWR response) need their own
    // framing. Wait until the force layout settles, then fit the final bounds.
    requestAnimationFrame(() => fitGenxNetwork?.({ reheat: true }));
}

function fitGenxNetwork({ reheat = false } = {}) {
    const svgEl2  = document.getElementById('network-svg');
    if (!svgEl2 || !state.zoomBehavior || !state.nodeSel) return;

    const bounds = svgEl2.getBoundingClientRect();
    const W2 = Math.round(bounds.width);
    const H2 = Math.round(bounds.height);
    if (W2 < 2 || H2 < 2) return;

    // Keep the graph in the usable canvas area between the title and the
    // post-RWR controls instead of centering it underneath either overlay.
    const topInset = 70;
    const focusBar = document.getElementById('rwr-focus-bar');
    const bottomInset = focusBar && !focusBar.hidden ? 76 : 20;
    const centerX = W2 / 2;
    const centerY = (topInset + H2 - bottomInset) / 2;
    const availableWidth = Math.max(80, W2 - 64);
    const availableHeight = Math.max(80, H2 - topInset - bottomInset);

    const nodes = state.nodeSel.data().filter(d => Number.isFinite(d.x) && Number.isFinite(d.y));
    if (!nodes.length) return;
    const minX = d3.min(nodes, d => d.x);
    const maxX = d3.max(nodes, d => d.x);
    const minY = d3.min(nodes, d => d.y);
    const maxY = d3.max(nodes, d => d.y);
    const graphWidth = Math.max(1, maxX - minX);
    const graphHeight = Math.max(1, maxY - minY);
    const scale = Math.max(0.15, Math.min(2.4,
        availableWidth / graphWidth,
        availableHeight / graphHeight
    ));
    const graphCenterX = (minX + maxX) / 2;
    const graphCenterY = (minY + maxY) / 2;

    if (state.d3Simulation) {
        state.d3Simulation.force('center', d3.forceCenter(centerX, centerY));
        state.d3Simulation.force('x', d3.forceX(centerX).strength(0.04));
        state.d3Simulation.force('y', d3.forceY(centerY).strength(0.04));
        if (reheat) {
            state.d3Simulation.on('end.genx-fit', () => {
                state.d3Simulation.on('end.genx-fit', null);
                fitGenxNetwork?.();
            });
            state.d3Simulation.alpha(0.18).restart();
        }
    }
    state.svgRoot?.transition().duration(600).call(
        state.zoomBehavior.transform,
        d3.zoomIdentity.translate(centerX - scale * graphCenterX, centerY - scale * graphCenterY).scale(scale)
    );
}


function refreshCanvasStats() {
    if (!state.canvasGraphData) return;
    setElem('ctx-canvas-nodes', state.canvasGraphData.nodes.length.toLocaleString());
    setElem('ctx-canvas-edges', state.canvasGraphData.links.length.toLocaleString());
}

function edgeBaseOpacity(weight) {
    const span = Math.max(1, 1000 - state.edgeThreshold);
    const strength = Math.max(0, Math.min(1, (weight - state.edgeThreshold) / span));
    return 0.38 + strength * 0.14;
}

function updateLinkEmphasis(activeNodeId = null, animate = true) {
    if (!state.linkSel) return;
    const transition = animate ? state.linkSel.transition().duration(180) : state.linkSel;
    transition
        .attr('stroke', link => {
            if (!activeNodeId) return '#aab8ca';
            const sourceId = typeof link.source === 'object' ? link.source.id : link.source;
            const targetId = typeof link.target === 'object' ? link.target.id : link.target;
            return sourceId === activeNodeId || targetId === activeNodeId ? '#526985' : '#cbd5e1';
        })
        .attr('stroke-opacity', link => {
            if (!activeNodeId) return edgeBaseOpacity(link.weight);
            const sourceId = typeof link.source === 'object' ? link.source.id : link.source;
            const targetId = typeof link.target === 'object' ? link.target.id : link.target;
            return sourceId === activeNodeId || targetId === activeNodeId ? 0.95 : 0.34;
        })
        .attr('stroke-width', link => {
            const sourceId = typeof link.source === 'object' ? link.source.id : link.source;
            const targetId = typeof link.target === 'object' ? link.target.id : link.target;
            if (activeNodeId && (sourceId === activeNodeId || targetId === activeNodeId)) {
                return Math.max(1.4, Math.min(3, (state.linkWidthScale?.(link.weight) ?? 1) * 1.5));
            }
            return state.linkWidthScale?.(link.weight) ?? 1;
        });
}

function recolorNodes() {
    if (!state.nodeSel) return;
    state.nodeSel.transition().duration(400).attr('fill', d => nodeColor(d));
}

function selectNode(id) {
    state.selectedNodeId = id;
    recolorNodes();
    updateLinkEmphasis(state.hoveredNodeId || id);

    // Update explorer right panel
    setElem('gene-name', id);
    const isSeed = state.SEED_GENES.includes(id);
    const seedBadge = document.getElementById('gene-seed-badge');
    if (seedBadge) seedBadge.hidden = !isSeed;

    const nodeData = state.fullGraphData?.nodes.find(n => n.id === id);
    const degree   = state.fullGraphData?.links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return s === id || t === id;
    }).length ?? '—';
    setElem('gene-degree', degree);
    setElem('gene-score', 'Not available');

    const hint = document.getElementById('gene-card-hint');
    if (hint) hint.textContent = `Full-graph degree: ${degree}. Disease evidence score: data not available in this prototype.`;

    // Show RWR score if available
    const rwrScoreEl = document.getElementById('gene-rwr-score');
    if (rwrScoreEl) {
        if (state.lastRwrScores && state.lastRwrScores[id] !== undefined) {
            const score = state.lastRwrScores[id];
            const absScore = Math.abs(score);
            const cls = score > 1e-6 ? 'positive' : score < -1e-6 ? 'negative' : '';
            rwrScoreEl.className = `rwr-score-display ${cls}`;
            rwrScoreEl.hidden = false;
            rwrScoreEl.innerHTML = `<span class="rwr-score-label">Signed Δr</span><span>${score >= 0 ? '+' : ''}${score.toFixed(6)}</span>`;
        } else {
            rwrScoreEl.hidden = true;
        }
    }

    // Show DGIdb annotation if cached
    showDgidbAnnotationForGene(id);

    // Enable neighborhood view
    const nbBtn = document.getElementById('show-neighborhood');
    if (nbBtn) nbBtn.disabled = false;

    // Sync perturb panel
    const perturbPill = document.getElementById('perturb-selected-gene');
    if (perturbPill) perturbPill.textContent = id;
    const degTag = document.getElementById('perturb-selected-degree');
    if (degTag) { degTag.textContent = `deg ${degree}`; degTag.hidden = false; }
    state.perturbGeneId = id;
    const simBtn = document.getElementById('btn-simulate');
    if (simBtn) simBtn.disabled = false;

    // Sync search inputs
    const searchEl = document.getElementById('perturb-gene-search');
    if (searchEl) searchEl.value = id;
}

/**
 * Show DGIdb annotation card for a gene in the right explorer panel.
 * Uses state.dgidbCache if populated; otherwise shows a placeholder.
 */
function showDgidbAnnotationForGene(geneId) {
    const section  = document.getElementById('drug-anno-section');
    const card     = document.getElementById('drug-anno-card');
    if (!section || !card) return;

    if (!state.dgidbCache) {
        section.hidden = false;
        card.innerHTML = `<p class="field-hint">DGIdb data not yet loaded. Open the DGIdb drawer below to load it.</p>`;
        return;
    }
    const row = state.dgidbCache[geneId];
    section.hidden = false;
    if (!row) {
        card.innerHTML = `<p class="field-hint">No DGIdb annotation for <strong>${geneId}</strong> in the imported dataset. Absence is not a statement about druggability.</p>`;
        return;
    }
    const drugs   = Array.isArray(row.drug_names) ? row.drug_names : (row.drug_names ? row.drug_names.split('|').filter(Boolean) : []);
    const sources = row.sources    ? row.sources.split('|').filter(Boolean) : [];
    const hasApproved = String(row.has_approved_drug).toLowerCase() === 'true';
    const drugHtml = drugs.length
        ? drugs.map(d => `<span class="drug-chip${hasApproved ? ' approved' : ''}">${d}</span>`).join('')
        : '<span style="color:var(--text-faint);font-size:.8rem;">None listed</span>';
    card.innerHTML = `
        <div class="anno-row">
            <span class="anno-key">Weighted betweenness rank</span>
            <span class="anno-val">#${row.rank ?? '—'}</span>
        </div>
        <div class="anno-row">
            <span class="anno-key">Weighted betweenness</span>
            <span class="anno-val mono-badge">${(+row.structural_score || 0).toFixed(3)}</span>
        </div>
        <div class="anno-row">
            <span class="anno-key">DGIdb interactions</span>
            <span class="anno-val">${row.n_interactions ?? 0}</span>
        </div>
        <div class="anno-row">
            <span class="anno-key">Approved drug</span>
            <span class="anno-val">${hasApproved ? '<span class="badge-approved">✓ Yes</span>' : '<span class="badge-none">No</span>'}</span>
        </div>
        <div style="margin-top:8px;"><div class="drug-chips">${drugHtml}</div></div>
        ${sources.length ? `<div class="src-chips" style="margin-top:6px;">${sources.map(s => `<span class="src-chip">${s}</span>`).join('')}</div>` : ''}
    `;
}

function expandNeighborhood(centerId) {
    if (!state.fullGraphData) return;
    // Merge current canvas nodes with one new hop
    const currentNodeSet = new Set((state.canvasGraphData?.nodes || []).map(n => n.id));
    const newNeighbors = new Set();
    state.fullGraphData.links.forEach(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        if (s === centerId || t === centerId) {
            newNeighbors.add(s);
            newNeighbors.add(t);
        }
    });
    newNeighbors.forEach(id => currentNodeSet.add(id));

    const expandedNodes = state.fullGraphData.nodes.filter(n => currentNodeSet.has(n.id));
    const expandedLinks = state.fullGraphData.links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        const w = +(l.weight ?? l.score ?? 0);
        return currentNodeSet.has(s) && currentNodeSet.has(t) && edgePassesThreshold(l);
    });

    state.canvasGraphData = { nodes: expandedNodes, links: expandedLinks };
    renderGraph(state.canvasGraphData);
    selectNode(centerId);
}

/* ═══════════════════════════════════════════════════════════════════
   NETWORK CONTROLS
═══════════════════════════════════════════════════════════════════ */
function setupNetworkControls() {
    // Edge threshold
    const threshInput = document.getElementById('edge-threshold');
    const threshLabel = document.getElementById('edge-threshold-value');
    threshInput?.addEventListener('input', () => {
        state.edgeThreshold = +threshInput.value;
        threshLabel.textContent = state.edgeThreshold;
        applyThresholdToCanvas();
    });

    // Full / neighborhood toggle
    document.getElementById('show-full-network')?.addEventListener('click', () => renderSeedView());
    document.getElementById('show-neighborhood')?.addEventListener('click', () => {
        if (!state.selectedNodeId) return;
        state.networkView = 'neighborhood';
        state.canvasGraphData = getNeighborhood(state.selectedNodeId);
        renderGraph(state.canvasGraphData);
        selectNode(state.selectedNodeId);
        document.getElementById('show-full-network').classList.remove('active');
        document.getElementById('show-neighborhood').classList.add('active');
    });

    // Gene search (explorer)
    const geneSearch = document.getElementById('gene-search');
    const findBtn    = document.getElementById('find-gene');
    function searchGene() {
        const term = geneSearch?.value?.trim().toUpperCase();
        if (!term || !state.fullGraphData) return;
        const found = state.fullGraphData.nodes.find(n => n.id === term || n.id.toUpperCase() === term);
        if (!found) {
            const st = document.getElementById('graph-status');
            if (st) { st.textContent = `Gene "${term}" not found in the loaded graph.`; st.hidden = false; setTimeout(() => { st.hidden = true; }, 4000); }
            return;
        }
        // Switch to neighborhood view for this gene
        state.networkView = 'neighborhood';
        state.canvasGraphData = getNeighborhood(found.id);
        renderGraph(state.canvasGraphData);
        selectNode(found.id);
        document.getElementById('show-neighborhood')?.classList.add('active');
        document.getElementById('show-full-network')?.classList.remove('active');
    }
    findBtn?.addEventListener('click', searchGene);
    geneSearch?.addEventListener('keydown', e => { if (e.key === 'Enter') searchGene(); });

    // Gene search (perturb view)
    const perturbSearch = document.getElementById('perturb-gene-search');
    perturbSearch?.addEventListener('input', () => {
        const term = perturbSearch.value.trim().toUpperCase();
        const found = state.fullGraphData?.nodes.find(n => n.id.toUpperCase() === term);
        if (found) selectNode(found.id);
    });

    // Fit / export buttons
    document.getElementById('fit-network')?.addEventListener('click', () => fitGenxNetwork?.());
    document.getElementById('fit-network-p')?.addEventListener('click', () => fitGenxNetwork?.());
    document.getElementById('show-full-network-p')?.addEventListener('click', () => renderSeedView());
    document.getElementById('export-svg-btn')?.addEventListener('click', exportSVG);
    document.getElementById('reset-node-layout')?.addEventListener('click', () => {
        state.savedNodePositions = {};
        try { localStorage.removeItem(state.NODE_LAYOUT_STORAGE_KEY); } catch { /* ignore */ }
        if (state.canvasGraphData) renderGraph(state.canvasGraphData);
    });

    // Cancer type
    document.getElementById('cancer-type')?.addEventListener('change', e => {
        const val = e.target.value;
        const notice = document.getElementById('dataset-scope-notice');
        if (notice) notice.hidden = (val === 'breast');
    });

    // RWR focus bar
    document.getElementById('focus-top-rwr')?.addEventListener('click', focusTopRwrGenes);
    document.getElementById('reset-rwr-focus')?.addEventListener('click', () => {
        state.rwrFocusActive = false;
        hideElem('rwr-focus-bar');
        renderSeedView();
        recolorNodes();
    });
}

function applyThresholdToCanvas() {
    if (state.networkView === 'seed') {
        state.canvasGraphData = getSeedSubnetwork();
    } else if (state.networkView === 'neighborhood' && state.selectedNodeId) {
        state.canvasGraphData = getNeighborhood(state.selectedNodeId);
    }
    renderGraph(state.canvasGraphData);
    if (state.selectedNodeId) selectNode(state.selectedNodeId);
}

function focusTopRwrGenes() {
    if (!state.lastRwrScores || !state.fullGraphData) return;
    const k = parseInt(document.getElementById('rwr-top-k')?.value || '25');
    const sorted = Object.entries(state.lastRwrScores)
        .sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]))
        .slice(0, k)
        .map(([id]) => id);
    const focusSet = new Set([...sorted, ...(state.perturbGeneId ? [state.perturbGeneId] : [])]);
    const subNodes = state.fullGraphData.nodes.filter(n => focusSet.has(n.id));
    const subLinks = state.fullGraphData.links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return focusSet.has(s) && focusSet.has(t);
    });
    state.rwrFocusActive = true;
    state.canvasGraphData = { nodes: subNodes, links: subLinks };
    renderGraph(state.canvasGraphData);
    recolorNodes();
}

function exportSVG() {
    const svgEl = document.getElementById('network-svg');
    if (!svgEl) return;
    const clone = svgEl.cloneNode(true);
    clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
    const blob = new Blob([new XMLSerializer().serializeToString(clone)], { type: 'image/svg+xml' });
    const a    = Object.assign(document.createElement('a'), { href: URL.createObjectURL(blob), download: 'genx-network.svg' });
    a.click();
    URL.revokeObjectURL(a.href);
}

/* ═══════════════════════════════════════════════════════════════════
   PERTURBATION CONTROLS
═══════════════════════════════════════════════════════════════════ */

/* ---- views/discover.js ---- */

const TOL_COLORS = { degree: '#2563eb', betweenness: '#7c3aed', random: '#059669' };

function setupToleranceControls() {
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

async function loadTolerance(strategy) {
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

function renderToleranceChart(data, strategy, metric) {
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
function setupDruggabilityControls() {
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

async function loadDruggability(n) {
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

function renderDruggableTable(rows, containerId, showDrugCols, maxScore) {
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

function setupThresholdControls() {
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

async function loadThreshold() {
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

function renderThresholdCharts(data) {
    renderThreshMainChart(data, state.threshMetric);
    renderThreshJaccardChart(data);
    renderThreshStatusTable(data);
}

function renderThreshMainChart(data, metric) {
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

function renderThreshJaccardChart(data) {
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

function renderThreshStatusTable(data) {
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

function setupCosmicControls() {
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

async function loadCosmic() {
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

function renderCosmicChart(data, metric) {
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
function correlationDescription(rho) {
    const str = Math.abs(rho) < 0.2 ? 'negligible' : Math.abs(rho) < 0.4 ? 'weak' : Math.abs(rho) < 0.6 ? 'moderate' : Math.abs(rho) < 0.8 ? 'strong' : 'very strong';
    const dir = rho > 0 ? 'positive' : rho < 0 ? 'negative' : 'no';
    return `${str.charAt(0).toUpperCase() + str.slice(1)} ${dir} monotonic association.`;
}

function setupExpressionControls() {
    document.getElementById('drawer-expression')?.addEventListener('toggle', function() {
        if (this.open) {
            const content = document.getElementById('expression-content');
            if (!content || content.hidden) loadExpressionCorrelation();
        }
    });
}

async function loadExpressionCorrelation() {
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

function renderExpressionScatter(points) {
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
async function loadDepmapValidation() {
    const loadingEl = document.getElementById('depmap-loading');
    const errorEl   = document.getElementById('depmap-error');
    const contentEl = document.getElementById('depmap-content');
    if (!loadingEl) return;
    loadingEl.hidden = false;
    if (errorEl) errorEl.hidden = true;
    if (contentEl) contentEl.hidden = true;

    try {
        const res = await apiFetch(`${API_BASE}/api/analysis/depmap-validation`);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        const data = await res.json();
        const primary = data.primary;
        const degree  = data.degree_baseline;

        setElem('depmap-rho',          d3.format('+.3f')(primary.spearman_rho));
        setElem('depmap-ci',           `[${d3.format('+.3f')(primary.bootstrap_ci_lower)}, ${d3.format('+.3f')(primary.bootstrap_ci_upper)}]`);
        setElem('depmap-degree-rho',   d3.format('+.3f')(degree.spearman_rho));
        setElem('depmap-target-count', d3.format(',')(primary.N));
        setElem('depmap-pvalues',      `GenX permutation p=${d3.format('.3f')(primary.permutation_p)}; degree baseline p=${d3.format('.3g')(degree.p_value)}. The GenX association is near zero.`);

        const methodEl = document.getElementById('depmap-methodology');
        if (methodEl) methodEl.innerHTML = `<strong>Frozen benchmark:</strong> ${data.provenance}. GenX impact vs. −median Chronos: ρ=${d3.format('+.4f')(primary.spearman_rho)}, asymptotic p=${d3.format('.3f')(primary.asymptotic_p)}. This result does not support predictive value for this metric in this cohort.`;

        const cohort = data.cohort;
        setElem('depmap-cohort-counts', `${cohort.breast_metadata_models} breast models in metadata; ${cohort.breast_models_with_matrix_rows} represented in the CRISPR matrix; ${cohort.missing_gene_model_cells} missing gene/model values (not imputed).`);

        const sensitivityRows = [
            { analysis: 'Primary GenX impact', ...primary },
            { analysis: 'Unweighted degree baseline', ...degree },
            ...(data.sensitivities || []),
        ];
        const tbody = document.getElementById('depmap-sensitivity-rows');
        if (tbody) tbody.replaceChildren(...sensitivityRows.map(row => {
            const tr = document.createElement('tr');
            [row.analysis.replaceAll('_', ' '), d3.format(',')(row.N), d3.format('+.4f')(row.spearman_rho), d3.format('.4g')(row.p_value ?? row.asymptotic_p)].forEach(val => {
                const td = document.createElement('td'); td.textContent = val; tr.appendChild(td);
            });
            return tr;
        }));

        renderDepmapScatter(data.points || []);
        loadingEl.hidden = true;
        if (contentEl) contentEl.hidden = false;
    } catch(err) {
        loadingEl.hidden = true;
        showError('depmap-error', `Failed to load DepMap benchmark: ${err.message}`);
    }
}

function renderDepmapScatter(points) {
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

/* ---- views/simulate.js ---- */

function setupPerturbationControls() {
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

    // Run button
    document.getElementById('btn-simulate')?.addEventListener('click', runPerturbation);

    // Reset
    document.getElementById('btn-reset')?.addEventListener('click', resetPerturbation);
}

function resetPerturbation() {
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
}

async function runPerturbation() {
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
            gene_id:           state.perturbGeneId,
            perturbation_type: state.perturbationType,
            strength:          state.perturbationType === 'knockout' ? 1 : state.perturbStrength,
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

        hideElem('results-empty-hint');

        if (state.perturbationType === 'knockout') {
            displayKnockoutResults(data);
            animateKnockout(state.perturbGeneId);
        } else {
            state.lastRwrScores = data.propagation_scores || {};
            displayRwrResults(data);
            applyRwrColoring();
        }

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

function displayKnockoutResults(data) {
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

function displayRwrResults(data) {
    showElem('rwr-results');
    setElem('rwr-target',     data.target_gene);
    setElem('rwr-type',       data.perturbation_type);
    setElem('rwr-iterations', data.iterations);
    setElem('rwr-strength',   fmtPct(+(data.perturbation_strength || 0) * 100, 0));
    setElem('rwr-alpha',      data.alpha ?? '0.85');

    renderImpactChart(data.top_impacted_genes || []);
    showElem('rwr-focus-bar');
    requestAnimationFrame(() => fitGenxNetwork?.());

    // Update canvas legend
    showElem('canvas-legend-rwr');
    hideElem('canvas-legend-default');
}

function applyRwrColoring() {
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

function animateKnockout(geneId) {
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

async function runSynergyAnalysis(geneA, geneB) {
    try {
        const res = await apiFetch(`${API_BASE}/api/synergy`, {
            method:  'POST',
            headers: { 'Content-Type': 'application/json' },
            body:    JSON.stringify({ gene_a: geneA, gene_b: geneB }),
        });
        if (!res.ok) {
            const err = await res.json();
            console.warn('Synergy analysis failed:', err.detail);
            return;
        }
        const data = await res.json();
        showElem('synergy-results');
        setElem('syn-pair', `${geneA} + ${geneB}`);
        // Optionally overlay synergy scores; for now, display text summary
        const topSyn = Object.entries(data.synergy_scores || {})
            .sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]))
            .slice(0, 5)
            .map(([g, s]) => `${g}: ${fmt(s, 5)}`).join(', ');
        const synResults = document.getElementById('synergy-results');
        if (synResults) {
            const p = synResults.querySelector('p.field-hint');
            if (p) p.textContent = `Synergy top 5: ${topSyn || 'No data'}. Synergy(i) = Δr_(a+b)(i) − Δr_a(i) − Δr_b(i). Model-derived non-additivity — not synthetic lethality evidence.`;
        }
    } catch(err) {
        console.warn('Synergy request error:', err);
    }
}

/* ═══════════════════════════════════════════════════════════════════
   IMPACT BAR CHART
═══════════════════════════════════════════════════════════════════ */
function renderRWRBarChart(genes) {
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
function renderImpactChart(genes) { renderRWRBarChart(genes); }

/* ═══════════════════════════════════════════════════════════════════
   ATTACK TOLERANCE
═══════════════════════════════════════════════════════════════════ */

/* ---- components/table.js ---- */

/* ═══════════════════════════════════════════════════════════════════
   ON-DEMAND CANDIDATE SIMULATION POOL
═══════════════════════════════════════════════════════════════════ */
function setupCandidatePool() {
    document.getElementById('candidate-simulated-only')?.addEventListener('change', renderCandidatePool);
    document.getElementById('candidate-coverage')?.addEventListener('change', event => {
        state.candidateCoverage = event.target.value;
        loadCandidatePool();
    });
    document.getElementById('candidate-pool-rows')?.addEventListener('click', async event => {
        const button = event.target.closest('[data-simulate-gene]');
        if (!button) return;
        const gene = button.dataset.simulateGene;
        button.disabled = true;
        button.innerHTML = '<span class="spinner" aria-hidden="true"></span> Running';
        button.setAttribute('aria-label', `Running simulation for ${gene}`);
        try {
            const response = await apiFetch(`${API_BASE}/api/candidates/${encodeURIComponent(gene)}/simulate?coverage=${encodeURIComponent(state.candidateCoverage)}`, { method: 'POST' });
            const payload = await response.json();
            if (!response.ok) throw new Error(payload.detail || `HTTP ${response.status}`);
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

async function loadCandidatePool() {
    const body = document.getElementById('candidate-pool-rows');
    if (!body) return;
    try {
        const response = await apiFetch(`${API_BASE}/api/candidates/dev/cheap?coverage=${state.candidateCoverage}`);
        const payload = await response.json();
        if (!response.ok) throw new Error(payload.detail || `HTTP ${response.status}`);
        state.candidateTableRows = payload.rows || [];
        state.candidateRowsByGene = new Map(state.candidateTableRows.map(row => [row.gene_symbol, row]));
        const download = document.getElementById('candidate-pool-download');
        if (download) download.href = `${API_BASE}/api/candidates/dev/pool.csv?coverage=${state.candidateCoverage}`;
        renderCandidatePool();
    } catch (error) {
        body.innerHTML = '<tr><td colspan="4">Candidate table unavailable.</td></tr>';
        const count = document.getElementById('candidate-pool-count');
        if (count) count.textContent = 'Simulation pool unavailable';
        const errorEl = document.getElementById('candidate-pool-error');
        if (errorEl) { errorEl.textContent = error.message; errorEl.hidden = false; }
    }
}

function renderCandidatePool() {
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
        rank.title = 'Rank percentile vs pool (n=122), using the stored pool distribution; no pool simulation is recomputed.';
        stability.title = 'Stability band vs pool (n=122), using the stored pool distribution; no pool simulation is recomputed.';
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

/* ---- components/badges.js ---- */
/* Shared status badge helper for candidate and analysis tables. */
function createStatusBadge(status, labels = {}) {
    const span = document.createElement('span');
    span.className = 'status-badge ' + (labels[status] || status || 'empty');
    span.textContent = status || 'unknown';
    return span;
}

/* ---- main.js ---- */

/* ═══════════════════════════════════════════════════════════════════
   AUTH
═══════════════════════════════════════════════════════════════════ */
function initializeAuth() {
    const authScreen  = document.getElementById('auth-screen');
    const appShell    = document.getElementById('app-shell');
    const authError   = document.getElementById('auth-error');
    const loginForm   = document.getElementById('login-form');
    const regForm     = document.getElementById('register-form');
    const tabLogin    = document.getElementById('auth-tab-login');
    const tabReg      = document.getElementById('auth-tab-register');

    function showAuthTab(which) {
        loginForm.hidden = (which !== 'login');
        regForm.hidden   = (which !== 'register');
        tabLogin.classList.toggle('active', which === 'login');
        tabReg.classList.toggle('active',   which === 'register');
        tabLogin.setAttribute('aria-selected', which === 'login');
        tabReg.setAttribute('aria-selected',   which === 'register');
        authError.hidden = true;
    }
    tabLogin.addEventListener('click', () => showAuthTab('login'));
    tabReg.addEventListener(  'click', () => showAuthTab('register'));

    // Check for existing session
    apiFetch(`${API_BASE}/api/auth/me`)
        .then(r => r.ok ? r.json() : null)
        .then(data => {
            if (data?.institution) {
                state.currentUser = data;
                showApp();
            }
        })
        .catch(() => {});

    loginForm.addEventListener('submit', async e => {
        e.preventDefault();
        authError.hidden = true;
        const btn = loginForm.querySelector('button[type=submit]');
        btn.disabled = true;
        btn.textContent = 'Signing in…';
        const form = new FormData(loginForm);
        try {
            const res = await apiFetch(`${API_BASE}/api/auth/login`, {
                method:  'POST',
                headers: { 'Content-Type': 'application/json' },
                body:    JSON.stringify({ email: form.get('email'), password: form.get('password') }),
            });
            const data = await res.json();
            if (!res.ok) throw new Error(data.detail || 'Sign-in failed');
            state.currentUser = data;
            showApp();
        } catch(err) {
            authError.textContent = err.message;
            authError.hidden = false;
        } finally {
            btn.disabled = false;
            btn.textContent = 'Sign in to GenX';
        }
    });

    regForm.addEventListener('submit', async e => {
        e.preventDefault();
        authError.hidden = true;
        const btn = regForm.querySelector('button[type=submit]');
        btn.disabled = true;
        btn.textContent = 'Creating account…';
        const form = new FormData(regForm);
        try {
            const res = await apiFetch(`${API_BASE}/api/auth/register`, {
                method:  'POST',
                headers: { 'Content-Type': 'application/json' },
                body:    JSON.stringify({
                    institution: form.get('institution'),
                    email:       form.get('email'),
                    password:    form.get('password'),
                }),
            });
            const data = await res.json();
            if (!res.ok) throw new Error(data.detail || 'Registration failed');
            state.currentUser = data;
            showApp();
        } catch(err) {
            authError.textContent = err.message;
            authError.hidden = false;
        } finally {
            btn.disabled = false;
            btn.textContent = 'Create account';
        }
    });

    document.getElementById('logout-button').addEventListener('click', async () => {
        await apiFetch(`${API_BASE}/api/auth/logout`, { method: 'POST' }).catch(() => {});
        state.currentUser = null;
        appShell.hidden  = true;
        authScreen.hidden = false;
        authError.hidden = true;
        showAuthTab('login');
    });
}

function showApp() {
    document.getElementById('auth-screen').hidden = true;
    document.getElementById('app-shell').hidden   = false;
    const inst = state.currentUser?.institution || '';
    const el   = document.getElementById('signed-in-as');
    if (el) el.textContent = inst;
    if (!state.dashboardInitialized) {
        state.dashboardInitialized = true;
        initializeDashboard();
    }
}

/* ═══════════════════════════════════════════════════════════════════
   VIEW SWITCHING
═══════════════════════════════════════════════════════════════════ */
function setupNavigation() {
    document.querySelectorAll('.nav-btn').forEach(btn => {
        btn.addEventListener('click', () => switchView(btn.dataset.view));
    });
}

function switchView(view) {
    if (view === state.activeView) return;
    state.activeView = view;

    // Update nav buttons
    document.querySelectorAll('.nav-btn').forEach(btn => {
        const isActive = btn.dataset.view === view;
        btn.classList.toggle('active', isActive);
        btn.setAttribute('aria-selected', isActive);
    });

    // Show / hide panes
    const paneMap = { explorer: 'view-explorer', perturb: 'view-perturb', depmap: 'view-depmap' };
    Object.entries(paneMap).forEach(([v, id]) => {
        const el = document.getElementById(id);
        if (el) el.hidden = (v !== view);
    });

    // Update active class for display:flex
    document.querySelectorAll('.view-pane').forEach(el => {
        el.classList.toggle('active', el.id === paneMap[view]);
    });

    // Move network canvas DOM node to the active host
    if (view === 'perturb') {
        const host = document.getElementById('perturb-canvas-host');
        const container = document.getElementById('network-container');
        if (host && container && !host.contains(container)) {
            host.appendChild(container);
        }
        // Resize simulation
        setTimeout(() => { fitGenxNetwork({ reheat: true }); }, 50);
    } else if (view === 'explorer') {
        const centerPanel = document.querySelector('#view-explorer .center-panel');
        const container   = document.getElementById('network-container');
        if (centerPanel && container && !centerPanel.contains(container)) {
            centerPanel.appendChild(container);
        }
        setTimeout(() => { fitGenxNetwork({ reheat: true }); }, 50);
    }

    // Lazy-load depmap on first visit
    if (view === 'depmap') {
        const content = document.getElementById('depmap-content');
        const loading = document.getElementById('depmap-loading');
        if (!content || content.hidden && loading.hidden) {
            loadDepmapValidation();
        }
    }

    // Analysis links in explorer right panel
    if (view === 'explorer') {
        setTimeout(() => refreshCanvasStats(), 100);
    }
}

/* ═══════════════════════════════════════════════════════════════════
   ANALYSIS DRAWER LINKS
═══════════════════════════════════════════════════════════════════ */
function setupAnalysisLinks() {
    const drawerMap = {
        tol:        'drawer-tol',
        dgidb:      'drawer-dgidb',
        threshold:  'drawer-threshold',
        cosmic:     'drawer-cosmic',
        expression: 'drawer-expression',
    };
    document.querySelectorAll('.analysis-link-btn[data-goto]').forEach(btn => {
        btn.addEventListener('click', () => {
            const drawerId = drawerMap[btn.dataset.goto];
            if (!drawerId) return;
            const drawer = document.getElementById(drawerId);
            if (!drawer) return;
            drawer.open = true;
            drawer.scrollIntoView({ behavior: 'smooth', block: 'start' });
        });
    });
}



function initializeDashboard() {
    setupNavigation();
    setupAnalysisLinks();
    setupNetworkControls();
    setupPerturbationControls();
    setupToleranceControls();
    setupDruggabilityControls();
    setupThresholdControls();
    setupCosmicControls();
    setupExpressionControls();
    setupCandidatePool();
    loadCandidatePool();
    loadGraph('breast_cancer');
    loadThreshold();
    loadCosmic();
}

document.addEventListener('DOMContentLoaded', initializeAuth);
window.addEventListener('resize', () => fitGenxNetwork());

