# GenX Workbench: validation and interpretation

> **GenX is an Interactive Exploratory Network Analysis & Computational Hypothesis Generation Workbench.** Its outputs prioritize candidate target combinations for downstream wet-lab validation (for example, dual-CRISPR or Perturb-seq); they are not clinical diagnostic predictors.

This document records the current five-cohort DepMap benchmark, the separate breast-only frozen knockout analysis, parameter sensitivity results, and the scope of the shipped calculations. GenX scores are network-derived hypotheses, not experimentally calibrated responses.

## Two-tier candidate pipeline

Candidate tables are cancer-scoped and use the matching configured graph. Run `python backend/pipeline/build_candidate_table.py --cancer breast` to write the inexpensive all-node table (`candidate_table_breast.csv`). It includes graph degree, sampled weighted betweenness centrality, a cheap network-only selection score, TCGA median expression, expression provenance, primary-seed and top-degree flags, a `sample_stratum` label, and DGIdb annotations. It does not run knockout or RWR simulations.

Run `python backend/pipeline/build_candidate_table.py --cancer breast --pool --top-k 100 --workers 4 --resume` to simulate the configured pool: all primary seeds, their full one-hop interaction neighborhood, and the top K genes by the mean of their degree and weighted-betweenness percentile ranks. Checkpoints are keyed by cancer and graph format. Pool ranks, degree-residualized percentiles, and TSI are calculated only among the genes in that simulated pool; they are not full-graph ranks. Rows outside the pool return `simulated: false` and null simulation fields. `POST /api/candidates/{gene}/simulate` computes a single gene and caches it; an out-of-pool gene is ranked and assigned a band against the stored pool distribution, without recomputing that distribution.

`--cancer NAME` selects `backend/data/cancers/NAME.json`, and scopes output tables/checkpoints and API cache entries. Breast is currently the bundled configuration. API examples: `GET /api/candidates?cancer=breast`; `POST /api/candidates/TP53/simulate?cancer=breast`.

## 5. Multi-cohort empirical results and generalizability

The current benchmark evaluates DepMap Public 26Q1 Chronos gene effects in five lineage-matched model cohorts. The outcome is negative median finite Chronos per target; missing effects are not imputed. The full target-level metric comparisons and uncertainty estimates are in [`validation/results/multi_cohort_depmap_metrics.csv`](validation/results/multi_cohort_depmap_metrics.csv) and its JSON companion. BH correction is applied across the five metrics within each cohort. Bootstrap confidence intervals use 10,000 target resamples with seed 20260929. Global efficiency uses a deterministic sample of 25 evenly spaced graph nodes as sources.

| Cohort | Models | Targets | Degree ρ (q) | Betweenness ρ (q) | Efficiency collapse ρ (q) | Unweighted RWR ρ (q) | Tissue RWR ρ (q) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Breast | 50 | 852 | +0.1654 (6.01×10⁻⁶) | +0.1240 (7.15×10⁻⁴) | +0.0922 (0.00708) | +0.1078 (0.00204) | +0.1146 (0.00134) |
| Colorectal | 63 | 781 | +0.1333 (4.67×10⁻⁴) | +0.2055 (3.38×10⁻⁸) | +0.0101 (0.7788) | −0.0595 (0.1612) | −0.0332 (0.4421) |
| Lung | 53 | 748 | +0.1305 (8.65×10⁻⁴) | +0.1899 (8.29×10⁻⁷) | +0.0601 (0.1255) | −0.0539 (0.1412) | −0.0604 (0.1255) |
| Ovary | 58 | 778 | +0.0818 (0.0376) | +0.1721 (6.85×10⁻⁶) | −0.0070 (0.8460) | +0.0723 (0.0547) | +0.1299 (7.03×10⁻⁴) |
| Melanoma (SKCM) | 67 | 746 | +0.1954 (3.71×10⁻⁷) | +0.1867 (6.97×10⁻⁷) | −0.0547 (0.1358) | −0.0888 (0.0255) | −0.0822 (0.0309) |

Degree centrality is strongest in breast and melanoma; betweenness centrality is strongest in colorectal, lung, and ovary. Tissue-weighted RWR flux is significant after within-cohort BH correction in breast and ovary, while the melanoma RWR estimates are negative and should be interpreted as cohort-specific associations. These comparisons do not establish that RWR adds predictive information beyond topology because no incremental or adjusted model comparison was performed. Global-efficiency collapse is significant only in breast among these five cohorts, so it should be described as lineage-restricted in this dataset rather than a general biomarker of cell lethality. All five primary cohorts meet the ≥50 represented-model requirement.

The refreshed multi-cohort figure is [`validation/figures/depmap_topology_vs_tissue_rwr.svg`](validation/figures/depmap_topology_vs_tissue_rwr.svg), with PNG and PDF companions. No full manuscript `.tex` source is checked in, so a manuscript-ready LaTeX table snippet is provided at [`validation/results/multi_cohort_depmap_table.tex`](validation/results/multi_cohort_depmap_table.tex); the CSV/JSON remain the data source of truth. The breast-only frozen virtual-knockout report in `validation/results/depmap_validation_summary.md` is a distinct retrospective analysis with an inverse tissue-weighted path-cost impact, a ≥10 finite-model eligibility rule, and different target counts. Its historical estimates are not interchangeable with the metrics above.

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
2. **Disease scope:** The empirical comparison covers five configured solid-tumor cohorts only. It does not establish performance in other cancers or tissues.
3. **Expression context:** Tissue weighting uses an expression profile to contextualize edges. It does not model regulation, protein abundance, or causal tissue-specific signaling.
4. **RWR meaning:** RWR scores describe diffusion over a chosen graph operator. They are not biological time courses, kinetic rates, or dose-response curves.
5. **Baseline choice:** Differential scores compare target-seeded diffusion with a uniform-seed baseline. This baseline is a computational reference, not an experimentally measured healthy or untreated state.
6. **Inhibition and overexpression:** These modes apply a defined sign convention to a fixed-graph differential score. They do not physically modify gene expression or simulate downstream molecular mechanisms.
7. **Virtual knockout:** Node deletion and resulting efficiency or betweenness changes measure graph structure. They are not direct estimates of cell death or gene essentiality.
8. **Combinatorial synergy:** A non-additive network score is a mathematical comparison of single- and dual-seed shifts. It is not evidence of synthetic lethality without experimental validation.
9. **DepMap association:** The reported associations are retrospective and gene-level across five cohorts with at least 50 represented DepMap model IDs each. They are not independent prospective validation, causal tests, or patient-level predictions.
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
