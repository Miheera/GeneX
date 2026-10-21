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

Rerun after Step 3b. Existing development session was authenticated; all checklist interactions below were repeated in the browser. Inhibition, knockout, candidate simulation, and coverage switch passed. The reset-colour control was also checked manually. A pre-fix reset click raised `ReferenceError: showElem is not defined`; after importing `showElem`, a fresh reload, inhibition run, and reset click passed with the RWR legend hidden and the default legend restored. No new console errors appeared after that reload.

| Check | Result | Notes |
| --- | --- | --- |
| Login | PASS | Signed in successfully. |
| Discover loads | PASS | Focused network rendered 38 nodes; no console errors. |
| Run a gene | PASS | Unsimmulated row completed; simulated count advanced from 128 to 129. |
| Switch coverage | PASS | Observed (856 genes) and imputed (881 genes) modes loaded. |
| Run inhibition | PASS | BRCA1 signed RWR results rendered; reset-colour control restored default colours. |
| Run knockout | PASS | BRCA1 knockout metrics rendered (ΔE −0.169%, impact 0.1700). |
| Run synergy | PASS | BRCA1 + TP53 synergy scores rendered. |

