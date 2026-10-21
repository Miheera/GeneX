# GenX UI smoke checklist

Use the local development server at `http://127.0.0.1:8002/` and a configured development account. Run these checks in order after frontend or backend changes. Mark each result and note any failure before proceeding.

## Checks

- [ ] **Login** — Open the app signed out, log in with the development account, and confirm the authenticated app loads without a console error.
- [ ] **Discover loads** — Open Discover / Target Explorer. Confirm the candidate rail and focused seed network render, and that the page has no browser-console errors.
- [ ] **Run a gene** — In Discover / Target Explorer’s candidate rail, run an unsimulated gene. Confirm the pending/spinner state appears, then the row updates with simulation results and remains updated after a refresh. If the simulator is active, switch to Target Explorer first.
- [ ] **Switch coverage** — Change the candidate-pool expression coverage selector between observed and imputed. Confirm the table reloads for each mode and its coverage/count label updates.
- [ ] **Run inhibition** — Open the perturbation simulator, select a gene, choose inhibition, run the perturbation, and confirm signed propagation results render.
- [ ] **Run knockout** — Choose knockout for a gene and run it. Confirm the result panel updates and contains propagation results.
- [ ] **Run synergy** — Enable synergy analysis, select a second gene, run the perturbation, and confirm the dual-gene synergy results render.

## Latest run — 2026-10-21

| Check | Result | Notes |
| --- | --- | --- |
| Login | PASS | Signed in successfully. |
| Discover loads | PASS | Focused network rendered 38 nodes; no console errors. |
| Run a gene | PASS | Candidate row updated and remained updated after refresh. |
| Switch coverage | PASS | Observed/imputed graph counts changed between 856 and 881 nodes. |
| Run inhibition | PASS | BRCA1 signed RWR results rendered. |
| Run knockout | PASS | BRCA1 knockout metrics rendered. |
| Run synergy | PASS | BRCA1 + TP53 synergy scores rendered. |

