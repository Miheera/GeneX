/* Small keyed store shared by the workbench views. */
let shortlistStorageKey = null;

function readShortlist(key) {
    try {
        const value = JSON.parse(globalThis.localStorage?.getItem(key) || '[]');
        return Array.isArray(value) ? value : [];
    } catch { return []; }
}

export function createStore(initialState = {}) {
    const values = new Map(Object.entries(initialState));
    const listeners = new Map();

    function get(key) {
        return values.get(key);
    }

    function set(key, value) {
        const previous = values.get(key);
        if (Object.is(previous, value)) return value;
        values.set(key, value);
        if (key === 'shortlist') {
            try { if (shortlistStorageKey) globalThis.localStorage?.setItem(shortlistStorageKey, JSON.stringify(value)); }
            catch { /* Browser storage can be unavailable in private or restricted contexts. */ }
        }
        for (const listener of [...(listeners.get(key) || [])]) {
            listener(value, previous, key);
        }
        return value;
    }

    function subscribe(key, listener) {
        if (typeof listener !== 'function') throw new TypeError('listener must be a function');
        if (!listeners.has(key)) listeners.set(key, new Set());
        listeners.get(key).add(listener);
        return () => {
            listeners.get(key)?.delete(listener);
            if (listeners.get(key)?.size === 0) listeners.delete(key);
        };
    }

    return { get, set, subscribe };
}

export const appStore = createStore({
    activeView: 'discover',
    selectedGene: null,
    shortlist: [],
    candidatePair: null,
    coverageMode: 'observed',
    activeCancer: 'breast',
    gridFilters: { searchQuery: '', druggableOnly: false, minTSI: 0, simulatedOnly: false },
    candidateRows: [],
});

export const { get, set, subscribe } = appStore;

export function setUserScope(userId) {
    shortlistStorageKey = userId ? `genx-shortlist-v1:${String(userId)}` : null;
    set('shortlist', shortlistStorageKey ? readShortlist(shortlistStorageKey) : []);
}

export function getUserScopedValue(name, fallback = null) {
    if (!shortlistStorageKey) return fallback;
    try {
        const value = localStorage.getItem(`${shortlistStorageKey}:${name}`);
        return value == null ? fallback : JSON.parse(value);
    } catch { return fallback; }
}

export function setUserScopedValue(name, value) {
    if (!shortlistStorageKey) return;
    try { localStorage.setItem(`${shortlistStorageKey}:${name}`, JSON.stringify(value)); }
    catch { /* The workbench remains usable if local browser storage is unavailable. */ }
}
