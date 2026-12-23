# GenX virtual knockout vs DepMap dependency: first validation

> **Analysis scope:** This file is the earlier breast-only virtual-knockout analysis. Its weighted-path efficiency predictor and ≥10 finite-model target eligibility rule differ from the current five-cohort benchmark in [`multi_cohort_depmap_metrics.csv`](multi_cohort_depmap_metrics.csv). For manuscript and UI values, use that current artifact: breast tissue-weighted RWR ρ=+0.1146 (q=0.00134), degree centrality ρ=+0.1654 (q=6.01×10⁻⁶), and unweighted global-efficiency collapse ρ=+0.0922 (q=0.00708). These estimates are from distinct predictor definitions and target populations.

## Frozen population and data coverage

The metadata rule selected 83 breast-cancer DepMap model IDs (`OncotreeLineage = Breast`; `OncotreePrimaryDisease = Invasive Breast Carcinoma`). Of those, 50 DepMap model IDs have rows in `CRISPRGeneEffect.csv` and contribute measurements; the 50 are not the complete set of metadata-eligible DepMap breast models. The other 33 lack matrix rows. Among the 50 represented models, 619 mapped GenX-gene/model cells are missing. Targets were eligible at ≥10 finite measurements, fixed before score calculation; **primary statistical N = 846 eligible GenX genes (not DepMap model IDs)**. No missing values were imputed.

## Primary association in this separate breast-only analysis

Predictor: absolute signed GenX virtual-knockout efficiency change, `|ΔE|`, computed with the existing implementation and inverse tissue-weight path-cost default. Outcome: `−median(Chronos)` across each target's finite values in the represented breast models. Spearman ρ = **0.056068**; 95% target-bootstrap percentile CI **[-0.010918, 0.122753]** (B=10000, seed=20260929); asymptotic two-sided p = **0.103174**; target-label permutation empirical two-sided p = **0.10229** (B=10000, seed=20260930).

## Prespecified sensitivities

- Degree baseline: Spearman( baseline degree, `−median(Chronos)` ) = 0.161969, p=2.18646e-06.
- Degree-adjusted partial Spearman (rank residualization): ρpartial=0.037277, p=0.279084.
- Mean-based outcome on the same targets: Spearman ρ=0.056253, p=0.102038.
- ≥20 finite-model sensitivity: N=846, Spearman ρ=0.056068, p=0.103174.
- Within-degree-stratum permutation: empirical two-sided p=0.161384 (B=10000, seed=20260931; 10 fixed strata).

## Interpretation boundary

The estimates describe an association between the frozen GenX structural-impact metric and DepMap Chronos knockout growth/fitness effects in this target set and these 50 represented breast models. Positive association with uncertainty/permutation evidence would be supporting evidence for this specific relationship; a small or uncertain estimate indicates weak evidence; a near-zero estimate compatible with its null indicates no detectable relationship under this design. No arbitrary pass threshold is used. This analysis does not establish causal STRING signaling, equivalence of graph fragmentation to essentiality, perfect essentiality prediction, mechanistic viability prediction, patient-response prediction, or clinical utility. Degree and degree-aware results are comparisons/sensitivities, not winners.

## Reproducibility

Analysis manifest frozen before association calculation: `D:\GenX\validation\depmap_validation_analysis_manifest.json`. Full target table: `D:\GenX\validation\depmap_validation_target_table.csv`. Inputs and graph were SHA-256 verified against the frozen manifest. Raw DepMap files and GenX source/graph/specification were not modified. No L1000 data were used.
