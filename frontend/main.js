import { state } from './store.js';
import { API_BASE, apiFetch } from './api.js';
import { loadGraph, refreshCanvasStats, setupNetworkControls, fitGenxNetwork } from './graph.js';
import { setupPerturbationControls } from './views/simulate.js';
import { setupToleranceControls, setupDruggabilityControls, setupThresholdControls, setupCosmicControls, setupExpressionControls, loadThreshold, loadCosmic, loadDepmapValidation } from './views/discover.js';
import { setupCandidatePool, loadCandidatePool } from './components/table.js';

/* ═══════════════════════════════════════════════════════════════════
   AUTH
═══════════════════════════════════════════════════════════════════ */
export function initializeAuth() {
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

export function showApp() {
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
export function setupNavigation() {
    document.querySelectorAll('.nav-btn').forEach(btn => {
        btn.addEventListener('click', () => switchView(btn.dataset.view));
    });
}

export function switchView(view) {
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



export function initializeDashboard() {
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

