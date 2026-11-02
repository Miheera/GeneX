import { API_BASE, apiFetch } from './api.js';

const screenNames = new Set(['login', 'signup', 'forgot', 'reset', 'verify']);
const weakPasswords = new Set([
    'password123456', 'password123', '123456789012', 'qwerty123456', 'letmein123456',
    'welcome123456', 'iloveyou123456', 'admin12345678', 'changeme123456', 'summer2024!',
    'winter2024!', 'correcthorsebatterystaple', 'genxpassword123', 'breastcancer123',
]);

function readRoute() {
    const params = new URLSearchParams(location.search);
    if (location.pathname === '/auth/reset') return { screen: 'reset', token: params.get('token') || '' };
    if (location.pathname === '/auth/verify') return { screen: 'verify', token: params.get('token') || '' };
    if (location.pathname === '/auth/forgot') return { screen: 'forgot' };
    const requested = params.get('view');
    return { screen: requested === 'signup' ? 'signup' : 'login' };
}

function navigate(path, replace = false) {
    const target = new URL(path, location.origin);
    const next = new URLSearchParams(location.search).get('next');
    if (next && target.pathname.startsWith('/auth') && !target.searchParams.has('next')) target.searchParams.set('next', next);
    history[replace ? 'replaceState' : 'pushState']({}, '', `${target.pathname}${target.search}${target.hash}`);
    renderRoute();
}

function safeReturnPath() {
    const candidate = new URLSearchParams(location.search).get('next') || '/';
    if (!candidate.startsWith('/')) return '/';
    try {
        const parsed = new URL(candidate, location.origin);
        return parsed.origin === location.origin ? `${parsed.pathname}${parsed.search}${parsed.hash}` : '/';
    } catch { return '/'; }
}

async function sendJson(path, data) {
    const response = await apiFetch(`${API_BASE}${path}`, {
        method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(data),
    });
    let payload = {};
    try { payload = await response.json(); } catch { /* Use the HTTP status below. */ }
    if (!response.ok) throw Object.assign(new Error(payload.detail || `Request failed (HTTP ${response.status}).`), { status: response.status });
    return payload;
}

function setAlert(form, message, success = false) {
    const alert = form.querySelector('.auth-alert');
    if (!alert) return;
    alert.textContent = message;
    alert.hidden = !message;
    alert.classList.toggle('auth-success', success);
}

function setPending(form, pendingLabel) {
    const button = form.querySelector('button[type="submit"]');
    if (!button) return () => {};
    const label = button.textContent;
    button.disabled = true;
    button.textContent = pendingLabel;
    return () => { button.disabled = false; button.textContent = label; };
}

function bindRouteControls() {
    document.querySelectorAll('[data-view]').forEach(button => button.addEventListener('click', () => {
        const view = button.dataset.view;
        navigate(view === 'signup' ? '/auth?view=signup' : '/auth');
    }));
    document.querySelectorAll('[data-route]').forEach(link => link.addEventListener('click', event => {
        event.preventDefault();
        navigate(link.getAttribute('href') || link.dataset.route);
    }));
    document.querySelectorAll('.auth-show').forEach(button => button.addEventListener('click', () => {
        const input = button.parentElement.querySelector('input');
        const reveal = input.type === 'password';
        input.type = reveal ? 'text' : 'password';
        button.textContent = reveal ? 'Hide' : 'Show';
        button.setAttribute('aria-label', `${reveal ? 'Hide' : 'Show'} password`);
    }));
}

function bindForms() {
    const login = document.getElementById('login-form');
    login.addEventListener('submit', async event => {
        event.preventDefault();
        setAlert(login, '');
        if (!login.reportValidity()) return;
        const restore = setPending(login, 'Signing in…');
        try {
            await sendJson('/api/auth/login', {
                email: login.elements.email.value.trim(), password: login.elements.password.value,
                remember_me: login.elements.remember_me.checked,
            });
            location.assign(safeReturnPath());
        } catch (error) {
            setAlert(login, error.status === 429 ? error.message : 'Invalid email or password.');
        } finally { restore(); }
    });

    const signup = document.getElementById('signup-form');
    const password = signup.elements.password;
    const updateRules = () => {
        const lengthOK = password.value.length >= 12;
        const commonOK = !weakPasswords.has(password.value.toLowerCase());
        document.querySelector('[data-rule="length"]').dataset.valid = String(lengthOK);
        document.querySelector('[data-rule="common"]').dataset.valid = String(commonOK);
        password.setCustomValidity(!lengthOK ? 'Use at least 12 characters.' : !commonOK ? 'Choose a less common password.' : '');
    };
    password.addEventListener('input', updateRules);
    signup.addEventListener('submit', async event => {
        event.preventDefault();
        setAlert(signup, '');
        updateRules();
        if (!signup.reportValidity()) return;
        const restore = setPending(signup, 'Creating account…');
        try {
            await sendJson('/api/auth/signup', {
                name: signup.elements.name.value.trim(), email: signup.elements.email.value.trim(),
                institution: signup.elements.institution.value.trim() || null, password: password.value,
            });
            sessionStorage.setItem('genx-auth-flash', 'Account created. Check your email to verify your address.');
            navigate('/auth', true);
        } catch (error) { setAlert(signup, error.message); }
        finally { restore(); }
    });

    const forgot = document.getElementById('forgot-form');
    forgot.addEventListener('submit', async event => {
        event.preventDefault();
        setAlert(forgot, '');
        document.getElementById('forgot-success').hidden = true;
        if (!forgot.reportValidity()) return;
        const restore = setPending(forgot, 'Sending…');
        try {
            await sendJson('/api/auth/forgot-password', { email: forgot.elements.email.value.trim() });
            document.getElementById('forgot-success').hidden = false;
        } catch (error) { setAlert(forgot, error.status === 429 ? error.message : 'We could not send the reset link. Try again later.'); }
        finally { restore(); }
    });

    const reset = document.getElementById('reset-form');
    reset.addEventListener('submit', async event => {
        event.preventDefault();
        setAlert(reset, '');
        if (!reset.reportValidity()) return;
        if (reset.elements.newPassword.value !== reset.elements.confirmPassword.value) {
            setAlert(reset, 'The passwords do not match.'); return;
        }
        const restore = setPending(reset, 'Resetting password…');
        try {
            await sendJson('/api/auth/reset-password', {
                token: readRoute().token, newPassword: reset.elements.newPassword.value,
            });
            sessionStorage.setItem('genx-auth-flash', 'Your password has been reset. Sign in with your new password.');
            navigate('/auth', true);
        } catch (error) {
            setAlert(reset, error.status === 410 ? 'This reset link is invalid or expired. Send a new link.' : error.message);
        } finally { restore(); }
    });

    const resend = document.getElementById('resend-form');
    resend.addEventListener('submit', async event => {
        event.preventDefault();
        setAlert(resend, '');
        if (!resend.reportValidity()) return;
        const restore = setPending(resend, 'Sending…');
        try {
            await sendJson('/api/auth/resend-verification', { email: resend.elements.email.value.trim() });
            setAlert(resend, 'If your account needs verification, a new link is on its way.', true);
        } catch (error) { setAlert(resend, error.status === 429 ? error.message : 'We could not send a verification link. Try again later.'); }
        finally { restore(); }
    });
}

async function renderRoute() {
    const { screen, token } = readRoute();
    const selected = screenNames.has(screen) ? screen : 'login';
    document.querySelectorAll('[data-screen]').forEach(section => { section.hidden = section.dataset.screen !== selected; });
    document.getElementById('auth-tabs').hidden = !['login', 'signup'].includes(selected);
    document.querySelectorAll('.auth-tab').forEach(tab => tab.setAttribute('aria-selected', String(tab.dataset.view === selected)));
    document.title = `${selected === 'login' ? 'Sign in' : selected === 'signup' ? 'Create account' : selected === 'forgot' ? 'Reset password' : selected === 'verify' ? 'Verify email' : 'Choose a new password'} · GenX`;

    const flash = sessionStorage.getItem('genx-auth-flash');
    if (flash && selected === 'login') {
        const note = document.getElementById('login-flash');
        note.textContent = flash;
        note.hidden = false;
        sessionStorage.removeItem('genx-auth-flash');
    }
    if (selected === 'verify') {
        const status = document.getElementById('verify-status');
        const form = document.getElementById('resend-form');
        if (!token) {
            status.textContent = 'This verification link is missing or invalid. Request a new link.';
            form.hidden = false;
        } else {
            try {
                const result = await sendJson('/api/auth/verify-email', { token });
                status.textContent = result.message || 'Your email is verified. You can now sign in.';
            } catch (error) {
                status.textContent = error.status === 410 ? 'This verification link is invalid or expired. Request a new link.' : 'We could not verify this link right now.';
                form.hidden = false;
            }
        }
    }
    if (selected === 'reset' && !token) setAlert(document.getElementById('reset-form'), 'This reset link is missing. Send a new link.');
}

bindRouteControls();
bindForms();
window.addEventListener('popstate', renderRoute);
renderRoute();
