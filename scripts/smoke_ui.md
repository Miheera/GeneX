# GenX UI smoke checklist

Use the local development server at `http://127.0.0.1:8765/` and a configured development account. Run these checks in order after frontend or backend changes. Record failures before moving to the next step.

## Checks

- [ ] **Login** — Sign in and confirm the authenticated app loads without browser-console errors.
- [ ] **Discover loads and node count matches API** — Open Discover. Confirm the candidate rail and focused graph render. Read the graph node count from `GET /api/graph/breast_cancer` and confirm the header displays the same API-provided count.
- [ ] **Run a gene** — Run an unsimulated candidate. Confirm the spinner appears, the row updates with simulation results, and it remains simulated after refresh.
- [ ] **Run inhibition** — In Simulate, choose a gene, select inhibition, run it, and confirm signed propagation results render.
- [ ] **Run knockout** — Select knockout and run it. Confirm knockout metrics update.
- [ ] **Run synergy** — Select a second gene, run the pair, and confirm scores, evidence badge, and caveat render.

## Screenshots

Save these to `docs/screenshots/` after the corresponding checks:

- `discover-clean-graph.png` — Discover and API-matching node count.
- `candidate-simulated.png` — Candidate row after a successful Run.
- `simulate-canvas.png` — Simulate canvas on the cleaned graph.
- `header-node-count.png` — Header node count beside the matching API response.
- `simulate-inhibition.png`, `simulate-knockout.png`, and `simulate-synergy.png` — Perturbation modes and pair result.

## Latest run: 2026-10-21

- API auth registration/login succeeded on localhost.
- `/health` reported 860 nodes and 9,265 edges; authenticated graph payload reported 860 nodes.
- Cheap candidate API reported 860 rows; pool CSV endpoint returned HTTP 200 with 122 pool rows.
- A live `POST /api/candidates/AAMP/simulate` returned a numeric impact (0.05), pool percentile (0.3953), and `low` band.
- Browser rendering, browser console, inhibition/knockout/synergy controls, and screenshots were not verified. The Windows Computer Use helper stopped because it could not determine the browser URL with enough confidence to enforce its policy. The screenshots listed above are still pending.
