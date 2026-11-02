# GenX Workbench: validation and interpretation

> **GenX is an Interactive Exploratory Network Analysis & Computational Hypothesis Generation Workbench.** Its outputs prioritize candidate target combinations for downstream wet-lab validation (for example, dual-CRISPR or Perturb-seq); they are not clinical diagnostic predictors.

This document records the current frozen DepMap analysis, the parameter sensitivity results, the scope of the shipped calculations, and the verification status. GenX is a breast-cancer-focused research prototype. Its scores are network-derived hypotheses, not experimentally calibrated responses.

## Two-tier candidate pipeline

Candidate tables are cancer-scoped and use the single cleaned breast graph. Run `python backend/pipeline/build_candidate_table.py --cancer breast` to write the inexpensive all-node table (`candidate_table_breast.csv`). It includes graph degree, sampled weighted betweenness centrality, a cheap network-only selection score, TCGA median expression, expression provenance, primary-seed and top-degree flags, a `sample_stratum` label, and DGIdb annotations. It does not run knockout or RWR simulations.

Run `python backend/pipeline/build_candidate_table.py --cancer breast --pool --top-k 100 --workers 4 --resume` to simulate the configured pool: all primary seeds, their full one-hop interaction neighborhood, and the top K genes by the mean of their degree and weighted-betweenness percentile ranks. Checkpoints are keyed by cancer and graph format. Pool ranks, degree-residualized percentiles, and TSI are calculated only among the genes in that simulated pool; they are not full-graph ranks. Rows outside the pool return `simulated: false` and null simulation fields. `POST /api/candidates/{gene}/simulate` computes a single gene and caches it; an out-of-pool gene is ranked and assigned a band against the stored pool distribution, without recomputing that distribution.

`--cancer NAME` selects `backend/data/cancers/NAME.json`, and scopes output tables/checkpoints and API cache entries. Breast is currently the bundled configuration. API examples: `GET /api/candidates?cancer=breast`; `POST /api/candidates/TP53/simulate?cancer=breast`.

## Empirical validation summary

The frozen comparison uses DepMap Public 26Q1 Chronos gene-effect data. For each eligible target, the phenotype is the negative median Chronos value across the 50 breast cancer cell lines represented in the gene-effect matrix; larger values therefore indicate stronger dependency. The gene-level analysis includes targets with at least 10 finite model values; the current statistical N is read from the regenerated result artifacts. The metadata query identified 83 breast models, but only 50 had matrix rows. No missing values were imputed.

| Predictor | N targets | Spearman ρ | Two-sided p | 95% bootstrap CI for ρ | BH FDR q | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| Unweighted topological efficiency drop | 846 | +0.0303 | 0.3789 | [−0.0371, +0.0991] | 0.3789 | No detectable association |
| Arithmetic tissue-weighted RWR L₁ flux magnitude | 846 | +0.1500 | 1.18 × 10⁻⁵ | [+0.0825, +0.2165] | 3.53 × 10⁻⁵ | Positive retrospective association; not a causal or prospective prediction |
| Tissue-weighted structural efficiency drop | 846 | +0.0561 | 0.1032 | [−0.0056, +0.1201] | 0.1548 | No detectable association |

The multiple-testing family contains these three predictor associations and uses Benjamini–Hochberg correction. The published figure is generated from the frozen per-target points and this summary table by `python plot_depmap_correlation.py`; it writes a 300-DPI PNG and a vector SVG under `validation/results/`. The bootstrap intervals above are from the current checked-in 1,000-resample output. They differ slightly from earlier draft intervals, so the checked-in results are the source of truth.

The positive RWR association is an exploratory retrospective association within this frozen target set and cohort. It does not establish that STRING edges represent causal signaling, that RWR flux is a biological response, or that the score predicts an individual cell-line or patient outcome. The structural efficiency comparator is near zero in this evaluation.

## Parameter sensitivity regimes

`validation/results/sensitivity_metrics.csv` contains 36 RWR rank-stability settings across four STRING thresholds (800, 850, 900, 950), three restart values (0.70, 0.85, 0.90), and three expression transforms (min-max, log2-TPM, rank), compared with the reference configuration. In the regenerated arithmetic-weighted analysis, **3/36** RWR settings have rank R² greater than 0.85. The efficiency sampling sweep contains 16 settings; 2/16 exceed rank R² of 0.85. These are rank-agreement statistics against the reference configuration, not predictive-model R² or evidence that the reference is biologically optimal.

GenX uses arithmetic mean expression weighting, RWR α = 0.85, and STRING combined score c ≥ 900 as its primary **operational regime** because they define the checked-in graph and default analysis parameters and provide a high-confidence, reproducible baseline for exploration. This designation is a prespecified software default, not a claim that sensitivity testing selected a universal optimum. Expression weighting uses the available TCGA tumor profile; an equivalent CCLE breast-expression comparison is not reported because no CCLE expression profile is included in the repository. Sensitivity output should be regenerated with `python sensitivity_analysis.py` after changing the code or inputs.

## Tool positioning

| Platform | Established focus | GenX relationship and boundary |
|---|---|---|
| Cytoscape | Broad network analysis ecosystem and configurable visualization | GenX offers a focused web workbench that links one breast-cancer graph to differential RWR and virtual knockout calculations. It complements rather than replaces Cytoscape's broader ecosystem. No subsecond performance claim is made here without a dedicated benchmark. |
| Open Targets Platform | Disease-target evidence aggregation and prioritization | GenX shows local network topology and imported annotation context. It does not query or reproduce Open Targets' evidence platform or its disease-association score. |
| GEARS / PDGrapher | Learned perturbation-response prediction models | GenX does not implement these models, a GNN, or an equivalent prediction engine. Its graph is an exploratory interface for its own network calculations; it is not an explainability layer for their outputs. |

## Verification status

The current backend suite has **82 passing pytest cases**, including a slow real-gene simulation pipeline case and audit boundary checks, covering graph ingestion, RWR solvers, perturbation handlers, and safe DGIdb annotation joins. The 2026-10-22 run emitted one SciPy/NumPy compatibility warning and three NetworkX forward-compatibility warnings. Run from the repository root:

```powershell
$env:PYTHONPATH = (Resolve-Path backend).Path
python -m pytest -x -q --confcutdir=. --basetemp=validation\results\.pytest-temp backend\tests test_backend.py
```

These tests exercise API handlers and simulation behavior in-process; they should not be read as a deployment, concurrency, or production-load certification. The validation and sensitivity scripts are separate analyses with their own frozen inputs and generated outputs.

## 11 methodological boundaries

1. **Association network:** STRING combined scores represent gene association evidence; they are not necessarily physical interactions, direction, activation, or causal effects.
2. **Disease scope:** The shipped graph and cohort analyses are breast-cancer-focused. They do not establish performance in other cancers or tissues.
3. **Expression context:** Tissue weighting uses an expression profile to contextualize edges. It does not model regulation, protein abundance, or causal tissue-specific signaling.
4. **RWR meaning:** RWR scores describe diffusion over a chosen graph operator. They are not biological time courses, kinetic rates, or dose-response curves.
5. **Baseline choice:** Differential scores compare target-seeded diffusion with a uniform-seed baseline. This baseline is a computational reference, not an experimentally measured healthy or untreated state.
6. **Inhibition and overexpression:** These modes apply a defined sign convention to a fixed-graph differential score. They do not physically modify gene expression or simulate downstream molecular mechanisms.
7. **Virtual knockout:** Node deletion and resulting efficiency or betweenness changes measure graph structure. They are not direct estimates of cell death or gene essentiality.
8. **Combinatorial synergy:** A non-additive network score is a mathematical comparison of single- and dual-seed shifts. It is not evidence of synthetic lethality without experimental validation.
9. **DepMap association:** The reported association is retrospective and aggregated across 50 represented breast DepMap model IDs and 846 eligible gene targets. It is not an independent prospective validation, causal test, or patient-level prediction.
10. **Annotations:** DGIdb, COSMIC, and other imported records provide evidence or interaction claims. Their presence does not establish drug approval, target engagement, efficacy, or suitability for a patient.
11. **Intended use:** GenX is for interactive exploratory network analysis and computational hypothesis generation to prioritize downstream experiments such as dual-CRISPR or Perturb-seq. It is not a deterministic ODE kinetic simulator, clinical diagnostic predictor, or treatment recommendation system.

## Reproduction files

- Points: `validation/results/depmap_tissue_rwr_points.csv`
- Association statistics: `validation/results/depmap_tissue_rwr_comparison.csv`
- Sensitivity report: `validation/results/sensitivity_metrics.csv`
- Figure generator: `plot_depmap_correlation.py`
- Validation implementation and provenance: `validate_depmap.py`, `validation/depmap_validation_analysis_manifest.json`

## Expression provenance, stability, and follow-up validation

The graph uses a single cleaned node universe with measured TCGA BRCA expression. Twenty-one genes without raw expression were removed, and four recoverable genes were joined by Entrez ID. OCLN has a null z-score and is excluded from z-score-only analyses. The graph contains 860 nodes and 9,265 edges. The expression CSV is required to build a runtime graph; missing input raises `FileNotFoundError`, and retained nodes without values are rejected rather than imputed. See `docs/METHODS_GRAPH_CLEANING.md`.

For the default arithmetic setting, runtime edge conductance is `w_tissue = w_STRING * (Expr_i + Expr_j) / 2`, where `w_STRING = confidence_score / 1000`; expression values are mapped into `[0.01, 1.00]`. Shortest-path resistance is `1 / w_tissue`. Overexpression injects the target as the RWR restart probability vector on this static weighted graph; inhibition applies the inverse sign to the same differential calculation. The transition operator is column-stochastic `M = A D^-1`; dangling nodes receive self-loops.

RWR responses retain `propagation_scores` and also expose the alias `delta_r`, plus per-gene `stability_indices`. The Target Stability Index is `1 - population SD(percentile rank)` over the nine combinations of α ∈ {0.70, 0.85, 0.90} and STRING cutoff c ∈ {800, 900, 950}. Threshold graphs are generated from the bundled t700 edge table and cached by cancer and cutoff. TSI is a ranking-consistency summary across this specified grid, not a probability or biological confidence estimate.

The explicit degree-preserving Maslov–Sneppen RWR null routine is in `validation/empirical_null_model.py`. It defaults to 1,000 rewired graphs and writes per-gene empirical p-values. This is an expensive analysis and is not run on every API request. Example:

```powershell
python validation/empirical_null_model.py --target TP53 --mode inhibition --n-null 1000
```

`python validation/validate_external.py` evaluates the frozen GenX structural knockout score against the non-breast lineage holdout from the local DepMap 26Q1 model and CRISPR files, unless a separate `--dataset` CSV is supplied. The current run has N=846 gene targets, ρ=+0.0494, q=0.1509, and 95% bootstrap CI [−0.0157, +0.1161]. This is a held-out lineage analysis within the same DepMap release, not validation against an independent data release. Results are in `validation/results/external_validation_metrics.csv`.

The synergy API checks gene-level DGIdb annotations and an optional `backend/data/processed/combination_drug_interactions.csv` pair table (or `GENX_COMBINATION_EVIDENCE_CSV`). DGIdb single-gene drug records alone do not count as validated pair evidence. Since no pair-level combination evidence table is currently bundled, unmatched pairs receive `computational_candidate_only` and `has_prior_experimental_evidence: false`.
