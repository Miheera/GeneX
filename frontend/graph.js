import { state, persistNodePositions } from './store.js';
import { get as getApp, getUserScopedValue, subscribe } from './state.js';
import { API_BASE, apiFetch, setElem, showElem, showError, showTooltip, moveTooltip, hideTooltip, fmt, hideElem } from './api.js';

/* ═══════════════════════════════════════════════════════════════════
   GRAPH LOADING & FILTERING
═══════════════════════════════════════════════════════════════════ */
let graphRequestId = 0;

subscribe('candidateRows', rows => {
    const seeds = (Array.isArray(rows) ? rows : [])
        .filter(row => row?.is_seed && row.gene_symbol)
        .map(row => row.gene_symbol);
    state.SEED_GENES = seeds;
    if (seeds.length && state.fullGraphData && state.cancerType === getApp('activeCancer')) {
        if (state.activeView === 'perturb') renderSimulationCanvas();
        else renderSeedView();
    }
});

export async function loadGraph(cancerKey = 'breast') {
    const requestId = ++graphRequestId;
    const statusEl = document.getElementById('graph-status');
    // Do not leave the previous cohort's graph visible while a new cohort is loading.
    state.fullGraphData = null;
    state.canvasGraphData = { nodes: [], links: [] };
    ['network-svg', 'network-svg-p'].forEach(id => {
        const svg = document.getElementById(id);
        if (svg) d3.select(svg).selectAll('*').remove();
    });
    ['stat-nodes', 'ctx-graph-nodes', 'sim-graph-node-count', 'seed-graph-node-count'].forEach(id => setElem(id, 'Loading…'));
    ['stat-edges', 'ctx-graph-edges'].forEach(id => setElem(id, 'Loading…'));
    if (statusEl) { statusEl.textContent = `Loading ${cancerKey} graph…`; statusEl.hidden = false; }

    try {
        const configPromise = apiFetch(`${API_BASE}/api/config/seeds?cancer=${encodeURIComponent(cancerKey)}`)
            .then(async response => response.ok ? response.json() : null)
            .catch(() => null);
        const res = await apiFetch(`${API_BASE}/api/graph/${encodeURIComponent(cancerKey)}`);
        if (requestId !== graphRequestId) return;
        if (!res.ok) throw new Error(`Server returned HTTP ${res.status}`);
        const graphData = await res.json();
        if (requestId !== graphRequestId) return;
        state.fullGraphData = graphData;
        state.cancerType = cancerKey;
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
        if (state.activeView === 'perturb') renderSimulationCanvas();
        else renderSeedView();
        if (statusEl) statusEl.hidden = true;

        void configPromise.then(config => {
            if (requestId !== graphRequestId || !config) return;
            if (Array.isArray(config.seed_genes) && config.seed_genes.length) state.SEED_GENES = config.seed_genes;
            if (Number.isFinite(+config.min_confidence_score)) {
                state.DEFAULT_THRESHOLD = +config.min_confidence_score;
                state.edgeThreshold = state.DEFAULT_THRESHOLD;
                const slider = document.getElementById('edge-threshold');
                if (slider) slider.value = String(state.DEFAULT_THRESHOLD);
            }
            if (state.fullGraphData && state.cancerType === cancerKey) {
                if (state.activeView === 'perturb') renderSimulationCanvas();
                else renderSeedView();
            }
        });

    } catch(err) {
        if (requestId !== graphRequestId) return;
        state.fullGraphData = null;
        state.canvasGraphData = { nodes: [], links: [] };
        setElem('stat-nodes', '—');
        setElem('stat-edges', '—');
        ['ctx-graph-nodes', 'sim-graph-node-count', 'seed-graph-node-count', 'ctx-graph-edges'].forEach(id => setElem(id, '—'));
        if (statusEl) statusEl.textContent = `Error loading ${cancerKey} network: ${err.message}`;
        console.error('CRITICAL GENX FRONTEND CRASH: graph loading failed', cancerKey, err);
        console.trace(err);
    }
}

export function populateDatalist(id, genes) {
    const dl = document.getElementById(id);
    if (!dl) return;
    dl.innerHTML = genes.map(g => `<option value="${g}">`).join('');
}

export function filterByThreshold(nodes, links, threshold) {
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
export function edgeConfidence(link) {
    const value = +(link.weight ?? link.score ?? 0);
    return value <= 1 ? value * 1000 : value;
}

export function edgePassesThreshold(link, threshold = state.edgeThreshold) {
    return edgeConfidence(link) >= threshold;
}

export function filterPrimarySeedSubnetwork(fullGraphData) {
    if (!fullGraphData) return { nodes: [], links: [] };
    const { nodes, links } = fullGraphData;
    const geneKey = value => String(value ?? '').trim().toUpperCase();
    const nodeKey = node => geneKey(node?.id || node?.label || node?.gene_symbol || node?.symbol);
    const seedSet = new Set(state.SEED_GENES.map(geneKey));
    const idByGene = new Map(nodes.map(node => [nodeKey(node), node.id]));
    const matchedSeeds = new Set([...seedSet].map(seed => idByGene.get(seed)).filter(Boolean));
    // Limit the overview to the strongest four 1-hop partners per seed. The
    // full graph remains available for search and on-demand neighborhood views.
    const seedLinks = links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return edgePassesThreshold(l) && (matchedSeeds.has(s) || matchedSeeds.has(t));
    });
    const nodeSet = new Set(matchedSeeds);
    const seedFallback = nodeSet.size === 0;
    // If the configured seed list does not overlap this graph, keep the canvas
    // useful while the cohort seed config is unavailable: show the top-degree
    // 40 nodes and their induced high-confidence links.
    if (nodeSet.size === 0) {
        nodes.slice()
            .sort((a, b) => (Number(b.degree) || 0) - (Number(a.degree) || 0) || String(a.id).localeCompare(String(b.id)))
            .slice(0, 40)
            .forEach(node => nodeSet.add(node.id));
    }
    matchedSeeds.forEach(seed => {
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
    // The profile preference expands the default overview by one additional
    // graph hop from the bounded seed + first-hop set.
    const hops = Number(getUserScopedValue('defaultSubnetworkHops', 1)) === 2 ? 2 : 1;
    if (hops === 2 && !seedFallback) {
        const firstHop = new Set(nodeSet);
        links.forEach(l => {
            if (!edgePassesThreshold(l)) return;
            const s = typeof l.source === 'object' ? l.source.id : l.source;
            const t = typeof l.target === 'object' ? l.target.id : l.target;
            if (firstHop.has(s)) nodeSet.add(t);
            if (firstHop.has(t)) nodeSet.add(s);
        });
    }
    // Include confident links between selected nodes to keep the overview connected.
    const subNodes = nodes.filter(n => nodeSet.has(n.id));
    const subLinks = links.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return nodeSet.has(s) && nodeSet.has(t) && edgePassesThreshold(l);
    });
    return { nodes: subNodes, links: subLinks };
}

export function getSeedSubnetwork() {
    return filterPrimarySeedSubnetwork(state.fullGraphData);
}

export function getNeighborhood(centerId) {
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

export function renderSeedView() {
    state.networkView   = 'seed';
    state.canvasGraphData = getSeedSubnetwork();
    renderGraph(state.canvasGraphData);
    const summary = `13 seeds + neighbours (${state.canvasGraphData.nodes.length} nodes)`;
    setElem('sim-canvas-summary', summary);
    setElem('seed-canvas-summary', summary);
    if (state.fullGraphData) {
        setElem('sim-graph-node-count', `${state.fullGraphData.nodes.length.toLocaleString()} nodes`);
        setElem('seed-graph-node-count', `${state.fullGraphData.nodes.length.toLocaleString()} nodes`);
    }
    document.getElementById('show-full-network')?.classList.add('active');
    document.getElementById('show-neighborhood')?.classList.remove('active');
    const neighborhoodButton = document.getElementById('show-neighborhood');
    if (neighborhoodButton) neighborhoodButton.disabled = !state.selectedNodeId;
}

export function renderSimulationCanvas() {
    state.activeCanvasSvgId = 'network-svg-p';
    if (!state.fullGraphData) return;
    state.networkView = 'seed';
    state.rwrFocusActive = false;
    state.canvasGraphData = getSeedSubnetwork();
    renderGraph(state.canvasGraphData);
    setElem('sim-canvas-summary', `${state.SEED_GENES.length} seeds + neighbours (${state.canvasGraphData.nodes.length} nodes)`);
    setElem('sim-graph-node-count', `${state.fullGraphData.nodes.length.toLocaleString()} nodes`);
    setElem('seed-graph-node-count', `${state.fullGraphData.nodes.length.toLocaleString()} nodes`);
    const warning = document.getElementById('sim-full-network-warning');
    if (warning) {
        warning.hidden = state.fullGraphData.nodes.length <= 300;
        warning.textContent = `Warning: the full network has ${state.fullGraphData.nodes.length.toLocaleString()} nodes and may be slow to render.`;
    }
}

export function tearDownSimulationCanvas() {
    if (state.activeCanvasSvgId !== 'network-svg-p') return;
    state.d3Simulation?.stop();
    state.d3Simulation = null;
    d3.select('#network-svg-p').selectAll('*').remove();
    state.svgRoot = null;
    state.zoomBehavior = null;
    state.nodeSel = null;
    state.linkSel = null;
    state.labelSel = null;
    state.linkWidthScale = null;
    state.activeCanvasSvgId = null;
}

function nodeSetHash(nodes) {
    const input = nodes.map(node => node.id).sort().join('|');
    let hash = 2166136261;
    for (let i = 0; i < input.length; i += 1) {
        hash ^= input.charCodeAt(i);
        hash = Math.imul(hash, 16777619);
    }
    return (hash >>> 0).toString(16);
}

function getLayoutPositions(nodes) {
    const context = [state.cancerType || 'breast_cancer', nodeSetHash(nodes)].join(':');
    state.layoutContext = context;
    if (!state.savedNodePositions[context]) state.savedNodePositions[context] = {};
    return state.savedNodePositions[context];
}

/* ═══════════════════════════════════════════════════════════════════
   D3 FORCE SIMULATION
═══════════════════════════════════════════════════════════════════ */
export const COLORS = {
    default:  '#4a90d9',
    seed:     '#7c3aed',
    selected: '#f97316',
    ko:       '#ef4444',  // knocked out (animated removal)
};

// Diverging color scale for signed Δr.
// Negative Δr → blue, positive Δr → red. Reverse RdBu's native direction.
export const rwrColorScale = d3.scaleDiverging(t => d3.interpolateRdBu(1 - t)).domain([-1, 0, 1]);

export function nodeColor(d) {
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

export function nodeRadius(d) {
    if (state.SEED_GENES.includes(d.id)) return 9;
    const deg = d._canvasDeg ?? d.degree ?? (state.canvasGraphData?.links?.filter(l => {
        const s = typeof l.source === 'object' ? l.source.id : l.source;
        const t = typeof l.target === 'object' ? l.target.id : l.target;
        return s === d.id || t === d.id;
    }).length ?? 0);
    return Math.max(5, Math.min(14, 4 + Math.sqrt(deg || 1)));
}

export function renderGraph(data) {
    const svgEl = document.getElementById(state.activeCanvasSvgId || 'network-svg');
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
    const layoutPositions = getLayoutPositions(data.nodes);
    const nodes = data.nodes.map(n => {
        const position = layoutPositions[n.id];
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
                    layoutPositions[d.id] = { x: d.x / W, y: d.y / H };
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

export function fitGenxNetwork({ reheat = false } = {}) {
    const svgEl2  = document.getElementById(state.activeCanvasSvgId || 'network-svg');
    if (!svgEl2 || !state.zoomBehavior || !state.nodeSel) return;

    const bounds = svgEl2.getBoundingClientRect();
    const W2 = Math.round(bounds.width);
    const H2 = Math.round(bounds.height);
    if (W2 < 2 || H2 < 2) return;

    // Keep the graph in the usable canvas area between the title and the
    // post-RWR controls instead of centering it underneath either overlay.
    const topInset = 70;
    const focusBar = document.getElementById(state.activeCanvasSvgId === 'network-svg-p' ? 'rwr-focus-bar-p' : 'rwr-focus-bar');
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


export function refreshCanvasStats() {
    if (!state.canvasGraphData) return;
    setElem('ctx-canvas-nodes', state.canvasGraphData.nodes.length.toLocaleString());
    setElem('ctx-canvas-edges', state.canvasGraphData.links.length.toLocaleString());
}

export function edgeBaseOpacity(weight) {
    const span = Math.max(1, 1000 - state.edgeThreshold);
    const strength = Math.max(0, Math.min(1, (weight - state.edgeThreshold) / span));
    return 0.38 + strength * 0.14;
}

export function updateLinkEmphasis(activeNodeId = null, animate = true) {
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

export function recolorNodes() {
    if (!state.nodeSel) return;
    state.nodeSel.transition().duration(400).attr('fill', d => nodeColor(d));
}

export function resetRwrColors(simulatorCanvas = false) {
    state.lastRwrScores = null;
    state.rwrFocusActive = false;
    recolorNodes();
    showElem(simulatorCanvas ? 'canvas-legend-default-p' : 'canvas-legend-default');
    hideElem(simulatorCanvas ? 'canvas-legend-rwr-p' : 'canvas-legend-rwr');
}

export function selectNode(id) {
    state.selectedNodeId = id;
    state.selectedGene = id;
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
export function showDgidbAnnotationForGene(geneId) {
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

export function expandNeighborhood(centerId) {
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
export function setupNetworkControls() {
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
    document.getElementById('show-full-sim-network')?.addEventListener('click', () => {
        if (!state.fullGraphData) return;
        state.networkView = 'full';
        state.rwrFocusActive = false;
        state.canvasGraphData = {
            nodes: state.fullGraphData.nodes,
            links: state.fullGraphData.links.filter(edge => edgePassesThreshold(edge)),
        };
        renderGraph(state.canvasGraphData);
        setElem('sim-canvas-summary', `Full network (${state.canvasGraphData.nodes.length} nodes)`);
        setElem('sim-graph-node-count', `${state.fullGraphData.nodes.length.toLocaleString()} nodes`);
    });
    document.getElementById('export-svg-btn')?.addEventListener('click', exportSVG);
    document.getElementById('reset-node-layout')?.addEventListener('click', () => {
        if (state.layoutContext) state.savedNodePositions[state.layoutContext] = {};
        persistNodePositions();
        if (state.canvasGraphData) renderGraph(state.canvasGraphData);
    });

    // RWR focus bar
    document.getElementById('focus-top-rwr')?.addEventListener('click', focusTopRwrGenes);
    document.getElementById('focus-top-rwr-p')?.addEventListener('click', focusTopRwrGenes);
    document.getElementById('reset-rwr-colors')?.addEventListener('click', resetRwrColors);
    document.getElementById('reset-rwr-colors-p')?.addEventListener('click', () => resetRwrColors(true));
    document.getElementById('reset-rwr-focus')?.addEventListener('click', () => {
        state.rwrFocusActive = false;
        hideElem('rwr-focus-bar');
        renderSeedView();
        recolorNodes();
    });
    document.getElementById('reset-rwr-focus-p')?.addEventListener('click', () => {
        state.rwrFocusActive = false;
        hideElem('rwr-focus-bar-p');
        renderSeedView();
        recolorNodes();
    });
}

export function applyThresholdToCanvas() {
    if (state.networkView === 'seed') {
        state.canvasGraphData = getSeedSubnetwork();
    } else if (state.networkView === 'neighborhood' && state.selectedNodeId) {
        state.canvasGraphData = getNeighborhood(state.selectedNodeId);
    }
    renderGraph(state.canvasGraphData);
    if (state.selectedNodeId) selectNode(state.selectedNodeId);
}

export function focusTopRwrGenes() {
    if (!state.lastRwrScores || !state.fullGraphData) return;
    const inputId = state.activeCanvasSvgId === 'network-svg-p' ? 'rwr-top-k-p' : 'rwr-top-k';
    const k = parseInt(document.getElementById(inputId)?.value || '25');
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

export function exportSVG() {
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
