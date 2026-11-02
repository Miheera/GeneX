/* Shared mutable application state exposed during the first extraction pass.
   Modules import this file before using the legacy cross-module identifiers. */
export function loadSavedNodePositions() {
    try { return JSON.parse(localStorage.getItem(state.NODE_LAYOUT_STORAGE_KEY) || '{}'); }
    catch { return {}; }
}

export function persistNodePositions() {
    try { localStorage.setItem(state.NODE_LAYOUT_STORAGE_KEY, JSON.stringify(state.savedNodePositions)); }
    catch { /* Keep the current session usable if browser storage is unavailable. */ }
}

export function setNodePositionUserScope(userId) {
    state.NODE_LAYOUT_STORAGE_KEY = userId ? `genx-node-layout-v3:${String(userId)}` : 'genx-node-layout-v3';
    state.savedNodePositions = loadSavedNodePositions();
}

export const state = {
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
    NODE_LAYOUT_STORAGE_KEY: 'genx-node-layout-v3',
    activeCanvasSvgId: null,
    layoutContext: null,
    savedNodePositions: null,
    hoveredNodeId: null,
    labelSel: null,
    selectedNodeId: null,
    selectedGene: null,
    candidatePair: null,
    networkView: 'seed',
    cancerType: 'breast_cancer',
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
    candidatePoolCount: null,
    lastPerturbationData: null,
    lastSynergyData: null,
    lastPathwayEnrichment: null,
    dashboardInitialized: false,
    activeView: 'explorer',
    tooltip: document.getElementById('node-tooltip')
};
state.savedNodePositions = loadSavedNodePositions();
