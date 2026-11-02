# GenX implementation and methodology report

**Status:** Current implementation summary, reconciled with the code on 2026-10-22. This report describes what the repository does; it does not establish biological validity or clinical utility. The authoritative equations and limits are also summarized in [the v2 methodology specification](GENX_V2_METHODOLOGY_SPEC.md).

## Project layout

- `backend/` contains the FastAPI application, graph algorithms, analysis code, data pipeline, tests, and runtime datasets.
- `frontend/` contains the D3.js 7 dashboard (`index.html`, `app.js`, and `style.css`). FastAPI serves this directory at `/`.
- `validation/` contains the frozen DepMap validation and the separate `validation/lincs/` data-availability audit.
- `research/` stores literature PDFs; `docs/` stores methodology and project reports.
- `run_genx.ps1` installs no dependencies; it starts the backend using the project `.venv` when present (otherwise `python`) and opens the local dashboard.

The backend is launched from `backend/` as `uvicorn main:app`. Data paths for the graph are derived from `backend/graph_loader.py`, not from the shell's current directory. The DepMap analysis endpoint resolves repository-level artifacts from the repository root.

## Runtime graph and data inputs

The default edge, node, and expression files are:

- `backend/data/processed/expanded_graph_t900.csv`
- `backend/data/processed/expanded_nodes_t900.csv`
- `backend/data/processed/tcga_expression_scores.csv`

The default graph artifact is an already processed breast-cancer-focused induced subgraph from STRING v12.0 human data. The upstream pipeline in `backend/pipeline/expand_via_string.py` maps STRING protein IDs through `preferred_name`, selects seed genes and qualifying one-hop partners, then retains qualifying edges inside that node set. The runtime loader reads this processed CSV; it does not parse the raw compressed STRING files. The checked-in t900 artifacts contain 860 node records and 9,265 edge records. The loader applies an inclusive confidence threshold of 900 again when constructing the weighted graph.

`GRAPH_CSV_PATH`, `GRAPH_NODES_CSV_PATH`, and `GRAPH_EXPRESSION_CSV_PATH` can override the three paths. The expression dataset is mandatory for runtime tissue-weighted graph construction. If it is missing, `load_graph` raises `FileNotFoundError`; it does not fall back to STRING-only edge weights.

Expression ingestion accepts a `gene_symbol` column and one of `tpm`, `TPM`, `median_expression`, or `expression`. The shipped TCGA file provides `median_expression` values rather than a raw TPM column. Values are min-max mapped across the valid expression rows to `[0.01, 1.0]`; if all values are equal, they map to 1.0. Every retained graph node must have a measured expression value; construction fails if one is missing. This is an implementation-level normalization of the supplied expression field, not a claim that the shipped values are TPM.

## Tissue-weighted edge attributes

For STRING confidence `c`, the loader calculates:

```text
w_STRING = c / 1000
w_tissue = w_STRING * (Expr_i + Expr_j) / 2
path_weight = 1 / w_tissue
```

The default `TISSUE_WEIGHTING_MODE=arithmetic` uses this arithmetic mean; the
loader also supports explicit geometric and mass-action modes.

Each runtime edge stores `weight` and `tissue_weight` as tissue conductance, `string_weight` as `w_STRING`, `expression_a` and `expression_b` as the normalized endpoint values, and `path_weight` as the reciprocal of tissue conductance. The graph API serializes `string_weight` as its baseline-confidence `weight` and returns `tissue_weight` separately. Structural shortest-path calculations use `path_weight`; differential RWR uses tissue conductance.

`path_weight` is an inverse tissue conductance; it is not selected by the `PATH_COST_MODEL` environment variable in the tissue-aware loader. The loader records `inverse_tissue_weight` in graph metadata. The runtime graph requires its TCGA expression profile and raises `FileNotFoundError` if that input is absent. `backend/path_cost.py` remains used by other graph-building/analysis paths, but does not override the tissue-weighted runtime path cost.

## Structural virtual knockout

`POST /api/perturb` with `perturbation_type="knockout"` calls `backend/perturbation.py::run_perturbation`. The routine deep-copies the graph, removes the target node and its edges, and retains all remaining connected components. The request `strength` is accepted and validated but does not change the node-deletion operation.

The startup baseline and post-knockout efficiency use Dijkstra distances with `path_weight`. Efficiency averages reciprocal shortest-path distances over reachable ordered source-target pairs, divided by the number of selected sources times `n-1`; unreachable pairs contribute zero. The implementation samples up to 100 source nodes reproducibly (sorted node identifiers and Python seed 42) and reuses baseline sources after deletion. It reports:

- `efficiency_baseline`, `efficiency_perturbed`, and signed `efficiency_delta_pct`;
- `impact_score = round(abs(efficiency_delta_pct), 2)`;
- baseline and perturbed normalized weighted betweenness, plus the top five signed `delta_bc` changes;
- component count, largest-component size/fraction, fragmentation, and surviving nodes outside the largest component.

Betweenness uses NetworkX's normalized weighted centrality with `path_weight`, `k=min(100,n)`, and seed 42. These scores describe consequences of graph node removal; they are not viability or essentiality predictions.

## Differential random walk with restart

Inhibition and overexpression leave the graph topology and edge attributes unchanged. `backend/propagation.py` uses `tissue_weight` when present, falling back to `weight` for graphs without tissue conductance. It forms a column-stochastic transition matrix; each isolated node receives a self-loop so its column also sums to one:

```text
A_ij = tissue_weight_ij
D_jj = Σ_i A_ij
M = A D^(-1)
r_next = (1 - alpha) p + alpha M r
```

The default `alpha` is 0.85 (`RWR_ALPHA`), convergence tolerance is `1e-10` (`RWR_TOL`), and the iteration cap is 1,000 (`RWR_MAX_ITER`). The iteration stops when the L1 change is below tolerance. The direct solver checks its linear-system residual against the configured tolerance, capped at `1e-9`; both solvers reject non-finite scores. Overexpression injects restart probability at the target on this static tissue graph; inhibition applies the opposite score sign.

The baseline restart vector is uniform over all graph nodes. The perturbed restart vector is one-hot at the selected target. Public `compute_differential_rwr` also accepts a list/tuple of unique seed genes, in which case the restart mass is shared equally among them. The perturbation score is:

```text
Δr_i = strength * (r_pert_i - r_base_i)    overexpression
Δr_i = -strength * (r_pert_i - r_base_i)   inhibition
```

`compute_perturbation_propagation` returns the signed score for every node and up to ten non-target nodes sorted by descending absolute score (gene symbol breaks ties). Strength is constrained to `[0,1]`; zero strength returns zero scores and no ranked targets. These scores are differential topological signal shifts under the specified operator, not measured gene expression, causal effects, response probabilities, or a calibrated dose-response.

`compute_combinatorial_synergy(G, gene_a, gene_b)` compares the overexpression differential shift for the shared two-gene seed vector with the sum of the two single-gene shifts, using the documented implementation equation:

```text
Synergy_i = Δr_(a+b,i) - (Δr_(a,i) + Δr_(b,i))
```

This helper is implemented in the propagation module but is not exposed by a current HTTP endpoint. Its results are mathematical non-additivity under the restart-seed model, not evidence of synthetic lethality.

## API and user interface

The FastAPI app is `backend/main.py`. The principal routes are:

| Route | Purpose |
|---|---|
| `GET /health` | Backend status |
| `GET /api/graph/breast_cancer` | All graph nodes and STRING-confidence edge weights |
| `POST /api/perturb` | Structural knockout or differential RWR inhibition/overexpression |
| `GET /api/analysis/attack-tolerance` | Degree, betweenness, or random node-removal analysis |
| `GET /api/analysis/threshold-sensitivity` | Precomputed threshold report |
| `GET /api/analysis/cosmic-benchmark` | Precomputed COSMIC comparison |
| `GET /api/analysis/dgidb-target-annotations` | Structural-impact ranking with DGIdb annotations |
| `GET /api/analysis/structural-expression` | Structural-impact versus TCGA expression summary |
| `GET /api/analysis/depmap-validation` | Frozen DepMap result artifacts when all required files exist |

Only `breast_cancer` is currently served by the graph endpoint. The API returns the full graph. The dashboard keeps all nodes in the gene selector but initially renders the 13 configured primary breast cancer seed genes and their one-hop partners, plus edges among those displayed nodes. The filter is a visualization choice; it does not remove nodes from the API graph or analysis graph. The canvas applies D3 force layout and, after propagation, maps signed scores to a diverging RdBu color scale with matching border emphasis. The propagation bar width uses `propagation_score`; knockout bars use `delta_bc`.

Authentication routes are `/api/auth/register`, `/api/auth/login`, `/api/auth/logout`, and `/api/auth/me`. Auth storage defaults to `backend/data/private/`, configurable with `GENX_AUTH_DATA_DIR`. The API uses a JWT session cookie. Local prototype accounts do not establish verified institutional affiliation.

## Annotation join behavior

`backend/analysis/open_targets.py` ranks graph genes by knockout impact and looks up each selected gene in the DGIdb annotation CSV. Missing annotation rows are retained (left-join behavior) with `n_interactions=0`, `drug_names=""`, `has_approved_drug=false`, `n_sources=0`, and `sources=""`; status is `not_annotated`. A missing row is treated as unavailable annotation coverage in the separate `annotation_unavailable` result list. It is not evidence that the gene is undruggable. The API endpoint catches expected missing-file and schema errors rather than indexing annotation rows by assumption.

## Additional analyses and limits

- `backend/analysis/attack_tolerance.py` evaluates repeated node removal and reports efficiency and largest-component retention.
- `backend/analysis/benchmark_cosmic.py` compares degree, weighted betweenness, and knockout-impact rankings against the filtered COSMIC set.
- `backend/analysis/expression_correlation.py` compares structural-impact scores with TCGA expression and available mutation/prognostic information.
- `backend/pipeline/` contains graph expansion, identifier mapping, external-data preparation, and threshold-sweep scripts.
- Frozen DepMap artifacts and the metadata-only LINCS audit are kept under `validation/`.

STRING edges represent associations, not necessarily physical binding or signed causal regulation. Tissue-weighted conductance and RWR are model choices; neither encodes activating/inhibiting edge signs. Knockout, differential propagation, and rankings are research calculations and have not thereby become clinical evidence.

## Current evidence and provenance caveats

The default graph files are processed artifacts. The original seed file used for this exact expansion is not part of the current runtime input set, so recreating the shipped node set from the raw STRING inputs alone is not guaranteed. Dataset provenance and source-specific conditions are catalogued in `backend/data/DATA_SOURCES.md` and `validation/lincs/validation_data_availability_report.md`. Validation results are available separately and must be read with their cohort and missingness notes; they do not calibrate the RWR score.
# Scope

> GenX is an **Interactive Exploratory Network Analysis & Computational Hypothesis Generation Workbench**. Its outputs prioritize candidate target combinations for downstream wet-lab validation, rather than serving as clinical diagnostic predictors.

