# GenX graph cleaning and single-graph migration

## 2026-11-26 — Five-cohort DepMap benchmark

Added a five-cohort DepMap Public 26Q1 comparison and refreshed current result summaries and UI labels from its CSV/JSON artifacts. The high-power cohorts are breast, colorectal, lung, ovary, and SKCM melanoma; SKCM contributes 67 represented models after filtering three graph nodes without TCGA expression. Degree is strongest in breast and melanoma; betweenness is strongest in colorectal, lung, and ovary. The earlier prostate-inclusive run is retained only in historical artifacts.

## 2026-10-21

GenX now uses one breast-cancer graph built from genes with raw TCGA BRCA
expression records. The original 13 checked-in seed genes were retained. The
21 genes listed in `docs/removed_genes.csv` were excluded on expression
availability alone, before any new DepMap association statistics were
computed. Four recoverable symbols were joined through Entrez IDs
(CENPJ/55835, H4-16/121504, SLC9A3R1/9368, and OCLN/100506658); OCLN has raw
expression but no z-score, so it remains in the graph and is excluded only
from z-score analyses. No values were imputed.

The graph changed from **881 nodes / 9,681 edges** to **860 nodes / 9,265
edges**. The four recovered genes were already in the original graph; none was
among the 21 removals. The graph remains connected and all seeds and their
retained one-hop neighbours remain present. `has_observed_expression` is kept
as a provenance flag (true for every retained node); it is not a selectable
coverage mode.

### Validation results

| Statistic | 881-node graph | Clean graph | Notes |
|---|---:|---:|---|
| Topology vs DepMap dependency, Spearman rho (N) | 0.01455 (849) | 0.03029 (846) | FDR q: 0.87673 → 0.37895; 95% CI: [−0.04939, 0.08590] → [−0.03713, 0.09911] |
| Tissue-weighted RWR vs dependency, rho (N) | 0.17059 (849) | 0.15002 (846) | Old geometric weighting: p=5.73e−7, q=1.72e−6, CI [0.10172, 0.23597]. New arithmetic weighting: p=1.18e−5, q=3.53e−5, CI [0.08249, 0.21650]; remains FDR-significant. |
| Efficiency impact vs dependency, rho (N) | 0.00533 (849) | 0.05607 (846) | FDR q: 0.87673 → 0.15476; 95% CI: [−0.06163, 0.07143] → [−0.00565, 0.12009] |
| Primary efficiency result, asymptotic p | 0.87672 | 0.10317 | Bootstrap CI: [−0.06402, 0.07464] → [−0.01092, 0.12275] |
| Primary efficiency permutation p | 0.87291 | 0.10229 | 10,000 target-label permutations in new run |
| Degree-matched permutation p | 0.96420 | 0.16138 | 10,000 permutations in new run |
| Degree-only baseline rho (p) | 0.16304 (1.79e−6) | 0.16197 (2.19e−6) | N=849 → 846 |
| Degree-adjusted partial rho (p) | −0.03894 (0.25734) | +0.03728 (0.27908) | N=849 → 846; remains nonsignificant |
| Mean-Chronos sensitivity rho (p) | 0.01410 (0.68166) | 0.05625 (0.10204) | N=849 → 846 |
| ≥20 finite-model sensitivity rho (p) | 0.00533 (0.87672) | 0.05607 (0.10317) | N=849 → 846; same target threshold |
| Non-breast holdout rho (N), p/q | −0.00107 (849), 0.97521/0.97521 | +0.04942 (846), 0.15091/0.15091 | New 95% CI [−0.01570, 0.11610]; 1,155 non-breast DepMap models were evaluated. The control remains near zero and nonsignificant. |
| TCGA median z-score vs structural score, rho (p) | 0.00761 (0.82406) | −0.05724 (0.09366) | New z-score sample excludes OCLN (n=859); raw expression analysis retains all 860. |
| TCGA raw expression vs structural score, rho (p) | 0.14736 (1.50e−5) | 0.01535 (0.65305) | Recomputed on the cleaned graph. |
| Mutation association, rho (p) | 0.07657 (0.02382) | −0.01765 (0.60591) | Recomputed on the cleaned graph. |
| Prognostic association, rho (p) | −0.00539 (0.87481) | −0.00101 (0.97656) | Recomputed on the cleaned graph. |
| RWR sensitivity cells with R² > 0.85 | 15/36 | 3/36 | New run uses arithmetic tissue weighting. |
| Efficiency sensitivity cells with R² > 0.85 | 3/16 | 2/16 | New run uses the cleaned graph. |

The breast tissue-weighted RWR result remains significant after FDR correction;
the non-breast result remains near zero. Those stop-rule checks passed. The
new RWR estimate is lower than the old value; edge-weighting and graph changes
were both recomputed, and the old statistic was not copied into the new result.

### Regenerated outputs

Regenerated the cleaned expression and graph inputs, candidate table and
simulation pool (the full seed one-hop neighbourhood union the top 100 cheap-score genes; the generated CSV and API provide its row count), DepMap target-level results and audit summaries,
tissue-RWR comparisons, external validation, threshold sensitivity, attack
tolerance, COSMIC benchmark, and DGIdb annotations. Candidate tables and
checkpoints remain generated, gitignored outputs. No raw data or generated
candidate tables belong in source control. Old candidate checkpoints and
validation results are retained under their `archive_881node` folders for
traceability. The threshold sweep reports the connected 860-node universe at
each confidence threshold; threshold 900 contains 9,265 edges.

The threshold sensitivity run found 860 nodes at each cutoff and edge counts
of 40,460 / 30,945 / 22,751 / 16,906 / 12,586 / 9,265 for confidence
thresholds 400 / 500 / 600 / 700 / 800 / 900. Attack-tolerance reports sample
10 points along the removal curve for readability; random attack uses 50
trials with seed 20261021.
