import { API_BASE, apiFetch } from './api.js';
import { get as getApp, setUserScopedValue, setUserScope, subscribe, getUserScopedValue } from './state.js';
import { state, setNodePositionUserScope, persistNodePositions } from './store.js';
import { renderSeedView, renderSimulationCanvas } from './graph.js';

const $ = id => document.getElementById(id);

async function readResponse(response) {
    const payload = await response.json().catch(() => ({}));
    if (!response.ok) throw new Error(payload.detail || `Request failed (HTTP ${response.status})`);
    return payload;
}

export function setupProfileFrame(user) {
    const dialog = $('profile-modal');
    const avatar = $('profile-avatar');
    if (!dialog || !avatar || dialog.dataset.bound) return;
    dialog.dataset.bound = 'true';

    const initials = (user.name || user.email || '?').trim().split(/\s+/).map(part => part[0]).join('').slice(0, 2).toUpperCase();
    avatar.textContent = initials;
    avatar.setAttribute('aria-haspopup', 'dialog');
    avatar.setAttribute('aria-controls', 'profile-modal');
    $('profile-frame-initials').textContent = initials;
    $('profile-frame-name').textContent = user.name || 'GenX user';
    $('profile-frame-email').textContent = user.email || '';
    const institution = $('profile-frame-institution');
    if (user.institution) { institution.textContent = user.institution; institution.hidden = false; }
    const verified = Boolean(user.emailVerified ?? user.email_verified);
    $('profile-frame-verification').textContent = verified ? 'Email verified' : 'Email verification pending';
    $('profile-frame-verification').classList.toggle('is-verified', verified);
    $('profile-frame-verification').classList.toggle('is-pending', !verified);
    avatar.dataset.verified = String(verified);
    $('profile-frame-resend').hidden = verified;

    const cancerSelect = $('profile-default-cancer');
    try {
        const preferred = localStorage.getItem('genx_default_cancer');
        if (preferred && [...cancerSelect.options].some(option => option.value === preferred)) cancerSelect.value = preferred;
    } catch { /* Preferences remain usable if browser storage is unavailable. */ }
    const hopPreference = Number(getUserScopedValue('defaultSubnetworkHops', 1)) === 2 ? '2' : '1';
    const hopRadio = document.querySelector(`input[name="profile-hops"][value="${hopPreference}"]`);
    if (hopRadio) hopRadio.checked = true;
    updateShortlistCount();

    avatar.addEventListener('click', () => dialog.showModal());
    $('profile-frame-close').addEventListener('click', () => dialog.close());
    dialog.addEventListener('click', event => {
        if (event.target === dialog) dialog.close();
    });
    dialog.addEventListener('close', () => avatar.focus());

    cancerSelect.addEventListener('change', () => {
        try { localStorage.setItem('genx_default_cancer', cancerSelect.value); } catch { /* no-op */ }
    });
    document.querySelectorAll('input[name="profile-hops"]').forEach(input => input.addEventListener('change', () => {
        if (!input.checked) return;
        const hops = input.value === '2' ? 2 : 1;
        setUserScopedValue('defaultSubnetworkHops', hops);
        if (state.fullGraphData) {
            if (state.activeView === 'perturb') renderSimulationCanvas();
            else renderSeedView();
        }
    }));

    $('profile-frame-resend').addEventListener('click', async event => {
        const button = event.currentTarget;
        button.disabled = true;
        button.textContent = 'Sending…';
        try {
            await readResponse(await apiFetch(`${API_BASE}/api/auth/resend-verification`, {
                method: 'POST', headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({ email: user.email }),
            }));
            button.textContent = 'Verification email sent';
        } catch (error) { button.disabled = false; button.textContent = error.message; }
    });

    $('profile-frame-password-form').addEventListener('submit', async event => {
        event.preventDefault();
        const form = event.currentTarget;
        const message = $('profile-frame-password-message');
        const currentPassword = form.elements.current_password.value;
        const newPassword = form.elements.new_password.value;
        const confirmPassword = form.elements.confirm_password.value;
        if (newPassword.length < 12) { message.textContent = 'Use at least 12 characters for the new password.'; return; }
        if (newPassword !== confirmPassword) { message.textContent = 'The new passwords do not match.'; return; }
        const button = form.querySelector('button[type="submit"]');
        button.disabled = true;
        button.textContent = 'Updating…';
        message.textContent = '';
        try {
            await readResponse(await apiFetch(`${API_BASE}/api/profile/change-password`, {
                method: 'POST', headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({ currentPassword, newPassword }),
            }));
            form.reset();
            message.textContent = 'Password changed successfully.';
            message.classList.add('is-success');
        } catch (error) {
            message.textContent = error.message;
            message.classList.remove('is-success');
        } finally { button.disabled = false; button.textContent = 'Update password'; }
    });

    $('profile-frame-export').addEventListener('click', exportWorkspace);
    $('profile-frame-clear-layouts').addEventListener('click', clearLayouts);
    $('profile-frame-signout').addEventListener('click', async event => {
        const button = event.currentTarget;
        button.disabled = true;
        button.textContent = 'Signing out…';
        try { await apiFetch(`${API_BASE}/api/auth/logout`, { method: 'POST' }); } catch { /* Redirect also clears stale client state. */ }
        state.currentUser = null;
        setUserScope(null);
        setNodePositionUserScope(null);
        location.replace('/auth');
    });

    subscribe('shortlist', updateShortlistCount);
}

function updateShortlistCount() {
    const count = $('profile-frame-shortlist-count');
    if (count) count.textContent = String(getApp('shortlist')?.length || 0);
}

function exportWorkspace() {
    const message = $('profile-frame-action-message');
    const data = {
        exportedAt: new Date().toISOString(),
        user: state.currentUser ? { id: state.currentUser.id, email: state.currentUser.email } : null,
        preferences: {
            defaultCancer: (() => { try { return localStorage.getItem('genx_default_cancer') || 'breast'; } catch { return 'breast'; } })(),
            defaultSubnetworkHops: Number(getUserScopedValue('defaultSubnetworkHops', 1)),
        },
        activeCancer: getApp('activeCancer'),
        activeView: getApp('activeView'),
        shortlist: getApp('shortlist') || [],
        candidatePair: getApp('candidatePair'),
        savedGraphLayouts: state.savedNodePositions || {},
    };
    const url = URL.createObjectURL(new Blob([JSON.stringify(data, null, 2)], { type: 'application/json' }));
    const link = document.createElement('a');
    link.href = url;
    link.download = 'genx-workspace-state.json';
    link.click();
    URL.revokeObjectURL(url);
    message.textContent = 'Workspace state exported.';
}

function clearLayouts() {
    state.savedNodePositions = {};
    persistNodePositions();
    const message = $('profile-frame-action-message');
    message.textContent = 'Saved graph layouts cleared.';
    if (state.fullGraphData) {
        if (state.activeView === 'perturb') renderSimulationCanvas();
        else renderSeedView();
    }
}
