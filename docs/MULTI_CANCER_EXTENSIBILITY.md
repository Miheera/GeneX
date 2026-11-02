# Multi-cancer extensibility audit

**Scope:** review of `backend/graph_loader.py`, `backend/pipeline/build_candidate_table.py`, `backend/main.py`, API models, frontend cancer selection/fetches, and the current cancer configuration. This report distinguishes reusable mathematics and cancer-scoped plumbing from working multi-cancer application support.

## Finding

**GenX is partially parameterized for additional cancer configurations, but the current web application only works end to end with breast cancer.** Adding an appropriately prepared config and candidate CSV is a necessary data step, not sufficient to make the new cohort available in the UI. No lung, ovarian, or prostate config currently exists under `backend/data/cancers/`; only `breast.json` is present.

### What is already cancer-agnostic

- Tissue-weighted graph construction accepts node, edge, and expression file paths and applies the selected expression-weighting mode to any gene universe with complete expression coverage.
- RWR builds its operator from the passed graph's nodes and edge conductances. The column-normalized operator and differential-flux calculation do not contain disease-specific gene logic.
- Virtual knockout and weighted efficiency operate on the passed graph and target symbol; the algorithm itself is not tied to breast cancer.
- Candidate-table functions accept `cancer`, load `backend/data/cancers/{cancer}.json`, and namespace tables/checkpoints as `candidate_table_{cancer}...`. Candidate API functions also accept a cancer query parameter and in-memory candidate-table cache keys include cancer.
- The cancer configuration already has fields for seed genes, STRING threshold, node/edge/threshold-edge files, expression, and DGIdb annotation files.

### Current end-to-end blockers and stale-data risks

1. **Graph API allowlist:** `GET /api/graph/{cancer_type}` accepts only `breast_cancer` and the `load` alias, and calls `load_graph()` with its default breast configuration. It does not resolve a configured cancer dynamically.
2. **Global graph for compute and analyses:** perturbation, synergy, attack-tolerance, and multiple analysis endpoints use `graph_loader.G`, initialized as the default breast graph. Their request schemas do not consistently accept a cancer identifier. Candidate on-demand simulation is more parameterized because it calls `simulate_single_gene(..., cancer=...)`.
3. **Frontend hardcodes breast:** `frontend/main.js` starts with `loadGraph('breast_cancer')`; `frontend/api.js` uses `cancer=breast` for candidate fetching and on-demand simulation. The cancer selector's graph-change path is not wired as a complete per-cancer application state for every API.
4. **Breast-specific analysis artifacts:** the DepMap endpoint serves a frozen breast cohort; the structural-expression and COSMIC paths are explicitly BRCA/breast. These need new cohort-specific source and validation artifacts, or must be hidden/clearly scoped for other cancers.
5. **Seed defaults in loader/rebuild:** `_contextualize_expression()` marks seed nodes using the default breast seed config. The processed-graph `_load_graph()` path later corrects `is_seed` from the selected cancer config, but `build_tissue_weighted_graph_from_string()` also loads default seeds itself and writes a hard-coded TCGA BRCA provenance label. Its raw-rebuild call path does not rewrite all of that metadata for a non-breast cohort.
6. **Expression acquisition is breast-specific:** `backend/pipeline/fetch_tcga_expression.py` is hard-coded to TCGA BRCA/cBioPortal profile identifiers and default BRCA output paths. New cohorts need another explicit, reviewed source/profile and output path; passing a different cancer slug is not enough.
7. **Candidate results are cancer-namespaced but not fully provenance-keyed:** output names and the API's in-memory table cache are cancer-scoped. Checkpoints are accepted based on cancer, format version, sample settings, and nine cells, but not on graph/expression/annotation file hashes or weighting/parameter configuration. Re-running with changed inputs under the same cancer name can therefore resume stale per-gene calculations unless checkpoints are deliberately invalidated or cache provenance is strengthened.
8. **Threshold graph dependencies:** the TSI ensemble expects a cancer-specific node universe, expression file, and threshold-edge file. If a configuration omits `threshold_edges_csv`, current fallback paths point to the bundled breast artifact. This can mix cohorts or fail schema/universe checks.
9. **Configuration errors surface inconsistently:** graph route returns 404 for unsupported names; missing candidate CSV returns 503; candidate on-demand simulation maps missing config/graph files to 404. These are clean HTTP responses, but they do not make a cohort supported.

## Inputs required for one new cohort

For example, to add ovarian cancer as the slug `ovary`, prepare and version all of the following:

1. **Curated cancer-specific seed symbols** in a reviewed `seed_genes.csv` with a `gene_symbol` column, plus provenance/selection rationale. Ensure each maps unambiguously to a human symbol in STRING v12.
2. **Human STRING v12 protein-info and link files** for taxonomy 9606, with a documented combined-score cutoff. Extract the seed set plus all one-hop partners at that cutoff and write the induced subgraph (all qualifying edges whose endpoints are retained). Keep a fixed node universe for the parameter ensemble.
3. **Cohort-specific expression measurements** for the same symbols, such as a reviewed TCGA OV RNA-seq summary. Provide one finite, nonnegative value per retained node in the supported expression CSV schema (`gene_symbol` and `median_expression`, `median_tpm`, `tpm`, or `TPM`). Record cohort, assay, transformation, and download/source release. The graph loader rejects retained nodes without expression; it will not impute them.
4. **Processed graph artifacts:** node CSV, default edge CSV at the configured cutoff (e.g. 900), and a threshold-edge CSV supporting the RWR grid (the bundled pipeline expects 800/900/950 within one fixed node universe). Preserve confidence scores as integers 0–1000 and expected column names.
5. **Cancer-specific annotations and optional analyses:** a DGIdb annotation file for the new gene universe. Add COSMIC/DepMap artifacts only if prepared and analyzed for that cohort; do not reuse breast labels/results.
6. **A cancer config** at `backend/data/cancers/ovary.json` with `cancer`, `disease`, `seed_genes`, `string_version`, `min_confidence_score`, `nodes_csv`, `edges_csv`, `threshold_edges_csv`, `expression_csv`, and `dgidb_csv`.
7. **Source and derived-artifact manifest:** source URLs/release IDs, retrieval timestamps, licenses/attribution, input hashes, graph counts, removed/unmapped symbol audit, parameters, and pipeline version. This is necessary to avoid cross-run checkpoint reuse under identical cancer slugs.

### Configuration sketch

```json
{
  "cancer": "ovary",
  "disease": "Ovarian Cancer",
  "seed_genes": ["TP53", "BRCA1", "BRCA2"],
  "string_version": "12.0",
  "min_confidence_score": 900,
  "nodes_csv": "backend/data/cancers/ovary/expanded_nodes_t900.csv",
  "edges_csv": "backend/data/cancers/ovary/expanded_graph_t900.csv",
  "threshold_edges_csv": "backend/data/cancers/ovary/expanded_graph_t700.csv",
  "expression_csv": "backend/data/cancers/ovary/tcga_expression_scores.csv",
  "dgidb_csv": "backend/data/cancers/ovary/dgidb_gene_annotations.csv"
}
```

The seed list above is only a syntax example. It must be selected and justified for the intended ovarian cancer subtype before use; copying breast seeds is not a valid cohort definition.

## Reproducible command path using the existing pipeline

The existing STRING expansion helper supports configurable seeds, inputs, threshold, and output paths. From the repository root, after placing the vetted files/config in the paths above:

```powershell
python backend/pipeline/expand_via_string.py `
  --seed-path backend/data/cancers/ovary/seed_genes.csv `
  --info-path backend/data/raw/string/9606.protein.info.v12.0.txt.gz `
  --links-path backend/data/raw/string/9606.protein.links.v12.0.txt.gz `
  --threshold 900 `
  --nodes-output backend/data/cancers/ovary/expanded_nodes_t900.csv `
  --edges-output backend/data/cancers/ovary/expanded_graph_t900.csv
```

That helper expands seeds plus qualifying one-hop STRING partners and emits their induced subgraph. Prepare the same fixed node universe's lower-cutoff edge artifact for the configured RWR sensitivity grid; do not use a separately expanded 700-cutoff node universe for the threshold ensemble. Then, if the graph inputs/config have been validated, build the simulation-free full-node table and expensive simulation pool:

```powershell
python backend/pipeline/build_candidate_table.py --cancer ovary
python backend/pipeline/build_candidate_table.py --cancer ovary --pool --top-k 100 --workers 4 --resume
```

The first command requires a loadable `ovary.json` and matching expression file. The second runs expensive knockout/RWR calculations for seeds + their complete one-hop neighborhood + the top 100 genes by the mean degree/betweenness percentile. Before reusing a slug after changing data or parameters, invalidate the corresponding `backend/data/analysis_outputs/candidate_table_ovary.checkpoint.jsonl` and regenerate outputs; the current checkpoint metadata does not fingerprint all source files/configuration.

**These commands create backend artifacts; they do not make the UI work for ovarian cancer yet.** End-to-end support still requires replacing the graph-route allowlist/global breast graph with cancer-aware graph selection; passing cancer through perturbation, synergy, and analysis requests; wiring frontend state and fetches to the selected cancer; correcting cancer-specific seed/provenance metadata in raw builds; and defining cohort-appropriate validation panels and UI copy. Until those changes are implemented and checked, the exact supported runtime command remains the existing breast-only app launch, not a one-flag multi-cancer launch.

## Architecture verdict

The propagation, resistance-weighted shortest path, knockout-efficiency, and pairwise differential-flux mathematics do not intrinsically require breast-specific formulas. New cancers can reuse those calculations if they supply a coherent, fully expressed graph and cancer-specific seed/annotation data. Today, however, only the backend's candidate-table subsystem has substantial cancer scoping. The main graph/API, simulator, several analysis endpoints, expression acquisition script, provenance labels, and frontend client remain breast-centric. Therefore GenX is **extensible with engineering and data work**, but **not currently a general-purpose multi-cancer application**.
