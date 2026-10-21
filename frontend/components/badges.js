/* Shared status badge helper for candidate and analysis tables. */
export function createStatusBadge(status, labels = {}) {
    const span = document.createElement('span');
    span.className = 'status-badge ' + (labels[status] || status || 'empty');
    span.textContent = status || 'unknown';
    return span;
}
