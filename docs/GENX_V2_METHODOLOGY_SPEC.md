# GenX methodology specification

**Status:** Current implementation summary, reconciled with the repository on 2026-10-13. This is a description of software behavior, not evidence of biological validity or clinical utility. See [the implementation and methodology report](GenX_forensic_methodology.md) for module-level detail and provenance notes.

## 1. Scope and interpretation

> GenX is an **Interactive Exploratory Network Analysis & Computational Hypothesis Generation Workbench**. Its outputs prioritize candidate target combinations for downstream wet-lab validation, rather than serving as clinical diagnostic predictors.

GenX serves one breast-cancer-focused, undirected STRING association graph and exposes two distinct perturbation calculations:

1. **Virtual topological knockout** removes a target node from a graph copy and measures structural changes.
2. **Differential random walk with restart (RWR)** keeps the graph fixed and compares target-seeded propagation with a uniformly seeded graph baseline.

STRING associations are not necessarily physical interactions, signed regulation, or causal links. Neither calculation directly measures gene essentiality, viability, expression response, drug response, or clinical benefit.

## 2. Graph input and tissue weighting

The default runtime files under `backend/data/processed/` are `expanded_graph_t900.csv`, `expanded_nodes_t900.csv`, and `tcga_expression_scores.csv`. The edge artifact was produced from STRING v12.0 human links. Upstream expansion selects seed genes and qualifying one-hop partners at combined score >=900, then emits qualifying edges within the resulting node set. The runtime loader reads the processed CSV; it does not ingest the raw STRING gzip directly.

For reproducibility checks, `build_tissue_weighted_graph_from_string()` rebuilds edges directly from the bundled raw STRING v12.0 link and protein-info gzip files inside the cleaned 860-node universe recorded in `expanded_nodes_t900.csv`. It resolves duplicate symbol pairs by their maximum combined score and uses the confidence threshold in `seed_genes.json`; seed genes are attached as provenance, while node membership comes from the frozen node artifact (it is not re-expanded from those 13 seeds). The shipped files rebuild to 860 nodes and 9,265 edges. `GRAPH_REBUILD_FROM_RAW=1` opts the runtime into this slower full-source edge rebuild; default startup uses the processed edge artifact for speed.

For integer STRING score `c`, the loader stores baseline association weight:

```text
w_STRING = c / 1000
```

Expression input accepts `tpm`, `TPM`, `median_expression`, or `expression`. The shipped TCGA file uses `median_expression`. Valid values are min-max normalized across the expression file to `[0.01, 1.0]`; equal-valued rows map to 1.0. Every node in the retained graph must have a measured expression value; graph construction fails with a clear error if any retained node is missing one. This is normalization of the available expression statistic; the shipped median expression values are not relabeled as TPM.

For endpoints `i,j`, tissue conductance and path cost are:

```text
w_tissue(i,j) = w_STRING(i,j) * (Expr_i + Expr_j) / 2
d_ij = 1 / w_tissue(i,j)
```

The default `TISSUE_WEIGHTING_MODE=arithmetic` uses this arithmetic mean; the
loader also supports explicit geometric and mass-action modes.

At runtime, the NetworkX edge attribute `weight` is tissue-weighted conductance, and `string_weight` preserves baseline STRING confidence (`c / 1000`). `tissue_weight` stores the same tissue conductance explicitly, while `path_weight` is its inverse. Structural shortest paths use `path_weight`; differential RWR uses tissue conductance. The REST graph API serializes `string_weight` as its baseline-confidence `weight` and serializes `tissue_weight` separately. The tissue-aware loader fixes path cost to inverse tissue conductance; `PATH_COST_MODEL` does not replace it. The TCGA expression dataset is mandatory for runtime tissue-weighted graph construction. If it is missing, `load_graph` raises `FileNotFoundError`.

The graph loader environment overrides are `GRAPH_CSV_PATH`, `GRAPH_NODES_CSV_PATH`, and `GRAPH_EXPRESSION_CSV_PATH`. The current checked-in t900 artifact contains 860 nodes and 9,265 edges. The graph endpoint supports only `breast_cancer`.

## 3. Virtual topological knockout

`POST /api/perturb` with `perturbation_type="knockout"` calls `backend/perturbation.py::run_perturbation`. The function copies the graph, removes the target node and incident edges, and retains all remaining components. The request strength is accepted and validated in `[0,1]`, but does not alter this deletion operation.

Baseline and perturbed weighted efficiency use Dijkstra distances on `path_weight`. Up to 100 source nodes are selected deterministically from sorted identifiers using Python seed 42; the same source set is reused after knockout, excluding removed sources. Reciprocal shortest distances for reachable pairs are divided by `k(n-1)`; unreachable pairs contribute zero.

```text
ΔE% = 100 * (E_perturbed - E_baseline) / E_baseline, if E_baseline > 0; else 0
impact_score = round(abs(ΔE%), 2)
```

Weighted betweenness uses NetworkX normalized centrality, `weight="path_weight"`, `k=min(100,n)`, and seed 42. For each surviving non-target node, `delta_bc = bc_perturbed - bc_baseline`; the response returns up to five nodes ranked by absolute change. Positive deltas are labeled `gain`, zero and negative deltas `loss`.

The response also reports component count, largest component size/fraction, whether more than one component remains, and all surviving nodes outside the largest component. These are structural graph properties, not predicted cellular phenotypes.

## 4. Differential RWR

Inhibition and overexpression call `backend/propagation.py::compute_perturbation_propagation`. They leave the graph topology and all edge attributes unchanged. Let `A` be the weighted adjacency matrix using `tissue_weight` (falling back to `weight`), and `D_ii = Σ_j A_ij`. The transition operator and iteration are:

```text
D_jj = Σ_i A_ij
M = A D^(-1)
r_(k+1) = (1 - alpha) p + alpha M r_k
```

The initial vector is `p`. The baseline uses `p_base(i)=1/|V|` for every graph node; a single-target perturbation uses a one-hot restart vector at the target. The public `compute_differential_rwr` additionally accepts multiple unique genes with restart mass divided equally among them.

After convergence, the returned per-node signal is:

```text
Δr(i) = strength * [r_pert(i) - r_base(i)]          overexpression
Δr(i) = -strength * [r_pert(i) - r_base(i)]         inhibition
```

Defaults are `alpha=0.85`, `tol=1e-10`, and `max_iter=1000`, configurable at module import through `RWR_ALPHA`, `RWR_TOL`, and `RWR_MAX_ITER`. Dangling nodes receive self-loops, so every transition column sums to one. Iteration stops when the L1 difference between successive vectors is below tolerance; failure to converge raises an error. The direct solver also enforces a residual tolerance no larger than `1e-9`. Zero-weight edges are ignored. Overexpression injects restart probability at the target on the unchanged graph; inhibition reverses the sign of the resulting differential signal.

`compute_perturbation_propagation` returns all signed node scores plus up to ten non-target nodes ranked by descending absolute score, with gene symbol as tie-break. Strength must be finite and in `[0,1]`; at zero strength all scores are zero and no genes are ranked. The API returns iteration count, convergence status, and `ranking_strength_invariant=true` (the absolute-score ranking is unchanged by positive scalar strength).

The score is a differential signal shift under this graph operator. It is not gene-expression change, protein activity, a causal effect, a response probability, or an experimentally calibrated dose-response.

## 5. Two-gene combinatorial calculation

`compute_combinatorial_synergy(G, gene_a, gene_b)` is available as a Python function but has no HTTP endpoint. It uses the default overexpression sign and unit strength, calculates single-gene and shared two-gene-seed differential profiles, and returns:

```text
Synergy(i) = Δr_(a+b)(i) - [Δr_a(i) + Δr_b(i)]
```

This is non-additivity under the chosen restart-vector and graph model. It does not by itself establish synthetic lethality or any experimental interaction.

## 6. Annotation coverage and joins

The DGIdb analysis ranks graph genes by structural knockout impact and annotates the selected genes from `dgidb_gene_annotations.csv`. Missing gene rows are retained with defaults `n_interactions=0`, empty `drug_names`, `has_approved_drug=false`, `n_sources=0`, and empty `sources`; their status is `not_annotated`. They appear in the `annotation_unavailable` result collection. A missing annotation row means data coverage is absent, not that no drug exists or the gene is undruggable. Drug interaction claims do not establish efficacy or cancer-specific suitability.

## 7. API surface

| Route | Behavior |
|---|---|
| `GET /health` | Health status |
| `GET /api/graph/breast_cancer` | Full graph nodes and STRING weights |
| `POST /api/perturb` | Knockout or inhibition/overexpression RWR |
| `GET /api/analysis/attack-tolerance` | Degree, betweenness, or random attack analysis |
| `GET /api/analysis/threshold-sensitivity` | Precomputed threshold report |
| `GET /api/analysis/cosmic-benchmark` | Precomputed COSMIC benchmark |
| `GET /api/analysis/dgidb-target-annotations` | Knockout-impact ranking with DGIdb annotation join |
| `GET /api/analysis/structural-expression` | Structural score and TCGA expression summary |
| `GET /api/analysis/depmap-validation` | Frozen DepMap result artifacts, if all required files exist |

Authentication routes are `/api/auth/register`, `/api/auth/login`, `/api/auth/logout`, and `/api/auth/me`. The local prototype stores accounts under `backend/data/private/` by default, configurable with `GENX_AUTH_DATA_DIR`.

## 8. Dashboard behavior

The D3 v7 client lives in `frontend/`. The API returns all graph nodes; the client populates its gene selector from the full graph and initially draws the 13 configured primary breast cancer seeds and their one-hop partners. This focused view is only a canvas filter; analysis and API graph data remain full-sized. It is not guaranteed to be 30–50 nodes because the actual number depends on the graph edges.

After RWR, node fills use a signed diverging RdBu scale with matching borders and glow. Propagation bars read `propagation_score`; knockout bars read `delta_bc`. A graph loading failure is shown as an error; the UI does not replace it with a synthetic graph.

## 9. Additional analysis and evidence limits

The repository also includes attack-tolerance, threshold-sensitivity, COSMIC benchmarking, structural-expression comparisons, and frozen DepMap validation artifacts. The LINCS material under `validation/lincs/` is a metadata-availability audit, not a numerical perturbation-response validation. Read each validation report with its cohort, missingness, and protocol limitations.

The shipped graph is a processed artifact; the exact seed CSV used for its historical creation is not currently available with the runtime inputs. STRING provenance and data notes are in `backend/data/DATA_SOURCES.md`. Tissue weighting and differential propagation are implementation choices; additional independent experiments would be needed to evaluate predictive performance or calibrate biological interpretation.

## 10. Data sources and citations

This section cites the external resources and foundational papers relevant to the bundled artifacts. A paper citation is not a substitute for recording a specific downloaded file, release, retrieval date, license, or processing checksum. The local DGIdb and COSMIC annotation files do not currently record exact database release identifiers; the cited papers below are therefore database-method references, not verified snapshot-version claims.

| Source | How GenX uses it | Citation and resource |
|---|---|---|
| **STRING v12.0, human (9606)** | The processed graph contains human functional/physical protein-association evidence filtered at combined confidence `c ≥ 900`. Runtime uses the arithmetic TCGA-expression-weighted conductance by default; the STRING confidence is retained separately. Association evidence is not necessarily direct physical interaction or causal signaling. | Szklarczyk D, et al. *The STRING database in 2023: protein–protein association networks and functional enrichment analyses for any sequenced genome of interest.* Nucleic Acids Research. 2023;51(D1):D638–D646. [doi:10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000). [STRING](https://string-db.org/) |
| **TCGA PanCancer Atlas transcriptomics** | The bundled expression context is TCGA BRCA. The checked-in expression field is `median_expression`; it is normalized for conductance and is not described here as raw TPM. The Hoadley paper is a PanCancer Atlas molecular classification reference; it does not alone specify the exact local expression matrix/file provenance. | Hoadley KA, et al. *Cell-of-Origin Patterns Dominate the Molecular Classification of 10,000 Tumors from 33 Types of Cancer.* Cell. 2018;173(2):291–304.e6. [doi:10.1016/j.cell.2018.03.022](https://doi.org/10.1016/j.cell.2018.03.022). [TCGA PanCancer Atlas publications](https://gdc.cancer.gov/about-data/publications/pancanatlas) |
| **DepMap Public 26Q1 / Project Achilles** | Frozen retrospective breast-cell-line benchmark. The outcome is formed from Chronos CRISPR gene-effect values; the checked-in analysis compares that cohort outcome with network-derived target metrics. It is not a live DepMap query or prospective validation. | Meyers RM, et al. *Computational correction of copy-number effect improves specificity of CRISPR-Cas9 essentiality screens in cancer cells.* Nature Genetics. 2017;49:1779–1784. [doi:10.1038/ng.3984](https://doi.org/10.1038/ng.3984). Chronos: Dempster JM, et al. *Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects.* Genome Biology. 2021;22:343. [doi:10.1186/s13059-021-02540-7](https://doi.org/10.1186/s13059-021-02540-7). [DepMap portal](https://depmap.org/portal/) |
| **DGIdb v5.0.11 export** | Local imported drug–gene interaction claims inform annotation panels and candidate badges. A claim is not evidence of approval, clinical-trial status, efficacy, or cancer-specific suitability. `backend/data/interactions.tsv` records DGIdb v5.0.11 (and Data version Dec-2023); the paper cited is the foundational v4.0 publication. | Freshour SL, et al. *Integration of the Drug–Gene Interaction Database (DGIdb 4.0) with open crowdsource efforts.* Nucleic Acids Research. 2021;49(D1):D1144–D1151. [doi:10.1093/nar/gkaa1084](https://doi.org/10.1093/nar/gkaa1084). [DGIdb](https://www.dgidb.org/) |
| **COSMIC Cancer Gene Census (CGC)** | The local breast annotation is used to compare network-derived rankings with CGC Tier 1 driver classifications. It is a benchmark label set, not an input measurement of the network's causal biology. The checked-in annotation does not record its precise COSMIC release (so do not assume v99+). | Tate JG, et al. *COSMIC: the Catalogue Of Somatic Mutations In Cancer.* Nucleic Acids Research. 2019;47(D1):D941–D947. [doi:10.1093/nar/gky1015](https://doi.org/10.1093/nar/gky1015). [COSMIC Cancer Gene Census](https://cancer.sanger.ac.uk/census) |

The interactive **Plan → Data Sources & Provenance** section presents these citations and usage boundaries. For data redistribution, follow the source database's current terms and attribution requirements.
