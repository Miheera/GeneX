import { state, setNodePositionUserScope } from './store.js';
import { API_BASE, apiFetch, getCancerConfigurations } from './api.js';
import { loadGraph, refreshCanvasStats, setupNetworkControls, fitGenxNetwork } from './graph.js';
import { setupPerturbationControls, enterSimulationView, leaveSimulationView } from './views/simulate.js';
import { setupToleranceControls, setupDruggabilityControls, setupThresholdControls, setupCosmicControls, setupExpressionControls, loadThreshold, loadCosmic, loadDepmapValidation } from './views/discover.js';
import { setupCandidatePool, loadCandidatePool } from './components/table.js';
import { get as getApp, set as setApp, setUserScope } from './state.js';
import { loadCandidateExplorer, setupCandidateExplorer, setupCandidatePagination } from './views/candidates.js';
import { setupProfileFrame } from './profile-frame.js';

function reportFrontendCrash(context, error) {
    console.error('CRITICAL GENX FRONTEND CRASH:', context, error);
    console.trace(error);
    const message = `${context}: ${error?.message || 'Unexpected frontend error.'}`;
    const candidateStatus = document.getElementById('candidate-status');
    if (candidateStatus) candidateStatus.textContent = message;
    const graphStatus = document.getElementById('graph-status');
    if (graphStatus) { graphStatus.textContent = message; graphStatus.hidden = false; }
}

window.addEventListener('error', event => {
    reportFrontendCrash('Uncaught frontend exception', event.error || new Error(event.message));
});
window.addEventListener('unhandledrejection', event => {
    reportFrontendCrash('Unhandled frontend promise rejection', event.reason instanceof Error ? event.reason : new Error(String(event.reason)));
});

/* ═══════════════════════════════════════════════════════════════════
   SESSION GUARD
═══════════════════════════════════════════════════════════════════ */
export async function initializeAuth() {
    const appShell = document.getElementById('app-shell');
    const requested = `${location.pathname}${location.search}${location.hash}`;
    try {
        const response = await apiFetch(`${API_BASE}/api/auth/me`);
        if (!response.ok) throw new Error('Unauthenticated');
        state.currentUser = await response.json();
        setUserScope(state.currentUser.id);
        setNodePositionUserScope(state.currentUser.id);
        if (appShell) appShell.hidden = false;
        const name = document.getElementById('signed-in-as');
        if (name) name.textContent = state.currentUser.name || '';
        setupLogout();
        const avatar = document.getElementById('profile-avatar');
        if (avatar) {
            const label = (state.currentUser.name || state.currentUser.email || '?').split(/\s+/).map(part => part[0]).join('').slice(0, 2).toUpperCase();
            avatar.textContent = label;
            avatar.dataset.verified = String(Boolean(state.currentUser.emailVerified));
            setupProfileFrame(state.currentUser);
        }
        setupVerificationNotice();
        if (!state.dashboardInitialized) {
            state.dashboardInitialized = true;
            void initializeDashboard().catch(error => reportFrontendCrash('Workbench initialization failed', error));
        }
    } catch {
        const safeNext = requested.startsWith('/') && !requested.startsWith('//') ? requested : '/';
        location.replace(`/auth?next=${encodeURIComponent(safeNext)}`);
    }
}

function setupLogout() {
    document.getElementById('logout-button')?.addEventListener('click', async () => {
        const button = document.getElementById('logout-button');
        if (button) { button.disabled = true; button.textContent = 'Signing out…'; }
        try { await apiFetch(`${API_BASE}/api/auth/logout`, { method: 'POST' }); } catch { /* Local redirect clears stale browser state. */ }
        state.currentUser = null;
        setUserScope(null);
        location.replace('/auth');
    }, { once: true });
}

function setupVerificationNotice() {
    const banner = document.getElementById('email-verify-banner');
    if (!banner || state.currentUser?.emailVerified) return;
    banner.hidden = false;
    document.getElementById('dismiss-verify-banner')?.addEventListener('click', () => { banner.hidden = true; });
    document.getElementById('resend-verify-button')?.addEventListener('click', async event => {
        const button = event.currentTarget;
        button.disabled = true;
        button.textContent = 'Sending…';
        try {
            const response = await apiFetch(`${API_BASE}/api/auth/resend-verification`, {
                method: 'POST', headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({ email: state.currentUser.email }),
            });
            const payload = await response.json();
            if (!response.ok) throw new Error(payload.detail || 'Could not send the verification email.');
            button.textContent = 'Email sent';
        } catch (error) {
            button.textContent = 'Try again';
            button.title = error.message;
            button.disabled = false;
        }
    }, { once: true });
}

async function setupCancerSelector() {
    const selector = document.getElementById('cancer-type');
    if (!selector || selector.dataset.bound) return;
    selector.dataset.bound = 'true';
    try {
        const config = await getCancerConfigurations();
        const cohorts = Array.isArray(config.supported_cancers) ? config.supported_cancers : [];
        if (!cohorts.length) throw new Error('No cancer cohorts are configured.');
        selector.replaceChildren(...cohorts.map(cohort => {
            const option = document.createElement('option');
            option.value = cohort.id;
            option.textContent = `${cohort.label} (${Number(cohort.node_count).toLocaleString()} targets)`;
            return option;
        }));
        let preferredCancer = null;
        try { preferredCancer = localStorage.getItem('genx_default_cancer'); } catch { /* Keep the configured default. */ }
        const current = cohorts.some(cohort => cohort.id === preferredCancer)
            ? preferredCancer
            : cohorts.some(cohort => cohort.id === getApp('activeCancer'))
                ? getApp('activeCancer') : (config.default || 'breast');
        setApp('activeCancer', current);
        state.cancerType = current;
        selector.value = current;
        selector.addEventListener('change', () => {
            void switchCancer(selector.value).catch(error => {
                reportFrontendCrash(`Switching to ${selector.value} failed`, error);
                const coverage = document.getElementById('candidate-coverage-status');
                if (coverage) coverage.textContent = 'Candidate coverage unavailable';
            });
        });
    } catch (error) {
        const status = document.getElementById('candidate-status');
        if (status) status.textContent = `Could not load cancer cohorts: ${error.message}`;
    }
}

async function switchCancer(cancer) {
    if (!cancer || cancer === getApp('activeCancer')) return;
    setApp('activeCancer', cancer);
    state.cancerType = cancer;
    state.fullGraphData = null;
    state.allGeneList = [];
    state.candidateTableRows = [];
    state.candidateRowsByGene = new Map();
    setApp('candidateRows', []);
    const selector = document.getElementById('cancer-type');
    if (selector) selector.value = cancer;
    const scopeNotice = document.getElementById('dataset-scope-notice');
    if (scopeNotice) scopeNotice.hidden = true;
    const candidateStatus = document.getElementById('candidate-status');
    if (candidateStatus) candidateStatus.textContent = `Loading ${cancer} cohort…`;
    const coverageStatus = document.getElementById('candidate-coverage-status');
    if (coverageStatus) coverageStatus.textContent = `Loading ${cancer} expression data…`;
    // Fetch data and graph independently so a slow table response cannot blank
    // the network canvas (and a slow graph cannot hold up the table).
    const [candidateResult, poolResult, graphResult] = await Promise.allSettled([
        loadCandidateExplorer(cancer),
        loadCandidatePool(cancer),
        loadGraph(cancer),
    ]);
    if (getApp('activeView') === 'plan') await loadDepmapValidation(cancer);
    const genes = new Set(state.allGeneList || []);
    if (state.selectedNodeId && genes.size && !genes.has(state.selectedNodeId)) {
        state.selectedNodeId = null;
        state.selectedGene = null;
        setApp('selectedGene', null);
    }
    const failed = [candidateResult, poolResult, graphResult].find(result => result.status === 'rejected');
    if (failed && candidateStatus) candidateStatus.textContent = `Could not load ${cancer} cohort: ${failed.reason?.message || 'request failed'}`;
}

/* ═══════════════════════════════════════════════════════════════════
   VIEW SWITCHING
═══════════════════════════════════════════════════════════════════ */
export function setupNavigation() {
    document.querySelectorAll('.nav-btn').forEach(btn => {
        btn.addEventListener('click', () => switchView(btn.dataset.view));
    });
}

export function switchView(view) {
    const canonical = ({ explorer: 'discover', perturb: 'simulate', depmap: 'plan' })[view] || view;
    const legacyView = ({ discover: 'explorer', simulate: 'perturb', plan: 'depmap' })[canonical];
    if (!legacyView || canonical === getApp('activeView')) return;
    if (state.activeView === 'perturb' && legacyView !== 'perturb') leaveSimulationView();
    state.activeView = legacyView;
    setApp('activeView', canonical);

    // Update nav buttons
    document.querySelectorAll('.nav-btn').forEach(btn => {
        const isActive = btn.dataset.view === canonical;
        btn.classList.toggle('active', isActive);
        btn.setAttribute('aria-selected', isActive);
    });

    // Show / hide panes
    const paneMap = { discover: 'view-discover', simulate: 'view-simulate', plan: 'view-plan' };
    Object.entries(paneMap).forEach(([v, id]) => {
        const el = document.getElementById(id);
        if (el) el.hidden = (v !== canonical);
    });

    // Update active class for display:flex
    document.querySelectorAll('.view-pane').forEach(el => {
        el.classList.toggle('active', el.id === paneMap[canonical]);
    });

    if (legacyView === 'perturb') {
        enterSimulationView();
    } else if (legacyView === 'explorer') {
        state.activeCanvasSvgId = 'network-svg';
        if (state.fullGraphData) loadGraph(state.cancerType);
        setTimeout(() => { fitGenxNetwork({ reheat: true }); }, 50);
    }

    // Lazy-load depmap on first visit
    if (legacyView === 'depmap') {
        const content = document.getElementById('depmap-content');
        const loading = document.getElementById('depmap-loading');
        if (!content || content.hidden && loading.hidden) {
            loadDepmapValidation();
        }
    }

    // Analysis links in explorer right panel
    if (legacyView === 'explorer') {
        setTimeout(() => refreshCanvasStats(), 100);
    }
}

/* ═══════════════════════════════════════════════════════════════════
   ANALYSIS DRAWER LINKS
═══════════════════════════════════════════════════════════════════ */
export function setupAnalysisLinks() {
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



export async function initializeDashboard() {
  try {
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
    setupCandidateExplorer({ load: false });
    setupCandidatePagination();
    await setupCancerSelector();
    state.cancerType = getApp('activeCancer') || 'breast';
    const initialCancer = state.cancerType;
    await Promise.allSettled([
        loadCandidateExplorer(initialCancer),
        loadCandidatePool(initialCancer),
        loadGraph(initialCancer),
    ]);
    loadThreshold();
    loadCosmic();
  } catch (error) {
    reportFrontendCrash('Workbench initialization failed', error);
  }
}

document.addEventListener('DOMContentLoaded', initializeAuth);
window.addEventListener('resize', () => fitGenxNetwork());

