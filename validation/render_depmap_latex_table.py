#!/usr/bin/env python3
"""Render a manuscript-ready LaTeX table from the multi-cohort JSON artifact."""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "validation/results/multi_cohort_depmap_metrics.json"
OUTPUT = ROOT / "validation/results/multi_cohort_depmap_table.tex"
LABELS = {
    "degree_centrality": "Degree centrality",
    "betweenness_centrality": "Betweenness centrality",
    "global_efficiency_collapse_abs_pct": r"Efficiency collapse $|\Delta E\%|$",
    "unweighted_rwr_differential_flux": "Unweighted RWR flux",
    "tissue_weighted_rwr_differential_flux": "Tissue-weighted RWR flux",
}
PRIMARY_MIN_MODELS = 50


def main() -> None:
    document = json.loads(SOURCE.read_text(encoding="utf-8"))
    lines = [
        r"% Requires \usepackage{booktabs}.",
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{DepMap Public 26Q1 associations between network metrics and negative median Chronos by TCGA lineage.}",
        r"\label{tab:multi-cohort-depmap}",
        r"\small",
        r"\begin{tabular}{llrrrrrl}",
        r"\toprule",
        r"Cohort & Metric & Targets ($N$) & Models & Spearman $\rho_s$ & $p$ & BH $q$ & 95\% bootstrap CI \\",
        r"\midrule",
    ]
    primary_cohorts = {cancer: cohort for cancer, cohort in document["cohorts"].items()
                       if cohort["represented_model_count"] >= PRIMARY_MIN_MODELS}
    for cancer, cohort in primary_cohorts.items():
        for item in cohort["metrics"]:
            label = LABELS[item["metric"]]
            rho = f"{item['spearman_rho']:+.4f}"
            p_value = f"{item['asymptotic_p_value']:.3g}"
            q_value = f"{item['fdr_q_value']:.3g}"
            ci = f"[{item['bootstrap_ci_lower']:+.4f}, {item['bootstrap_ci_upper']:+.4f}]"
            lines.append(f"{cancer.title()} & {label} & {item['target_count']} & {cohort['represented_model_count']} & {rho} & {p_value} & {q_value} & {ci}" + " \\\\")
        if cancer != list(primary_cohorts)[-1]:
            lines.append(r"\addlinespace")
    lines.extend([
        r"\bottomrule",
        r"\end{tabular}",
        r"\begin{minipage}{0.98\textwidth}\footnotesize",
        r"Primary table rule: at least 50 represented DepMap models. Outcome is negative median finite Chronos per target; no missing values were imputed. BH correction is applied across the five metrics within each cohort. Confidence intervals are target-bootstrap percentile intervals (10,000 replicates; seed 20260929). Global efficiency uses 25 deterministic evenly spaced graph sources. Lower-power cohorts are reported in the supplementary sensitivity appendix.\\",
        r"\end{minipage}",
        r"\end{table*}",
    ])
    lines.extend([
        r"",
        r"% Supplementary low-power sensitivity appendix",
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Low-power sensitivity cohort excluded from primary comparisons.}",
        r"\label{tab:low-power-depmap}",
        r"\small",
        r"\begin{tabular}{lrrrrrr}",
        r"\toprule",
        r"Cohort & Models & Targets & Betweenness $\rho_s$ & Betweenness $q$ & Tissue RWR $\rho_s$ & Tissue RWR $q$ \\",
        r"\midrule",
    ])
    for cancer, cohort in document["cohorts"].items():
        if cohort["represented_model_count"] >= PRIMARY_MIN_MODELS:
            continue
        by_metric = {item["metric"]: item for item in cohort["metrics"]}
        betweenness = by_metric["betweenness_centrality"]
        rwr = by_metric["tissue_weighted_rwr_differential_flux"]
        lines.append(f"{cancer.title()} & {cohort['represented_model_count']} & {cohort['target_count']} & {betweenness['spearman_rho']:+.4f} & {betweenness['fdr_q_value']:.3g} & {rwr['spearman_rho']:+.4f} & {rwr['fdr_q_value']:.3g}" + " \\\\")
    lines.extend([
        r"\bottomrule",
        r"\end{tabular}",
        r"\begin{minipage}{0.98\textwidth}\footnotesize",
        r"The SKCM cohort has 67 represented models from 135 Skin/Melanoma metadata models. Three graph genes lacked TCGA SKCM expression and were removed before graph construction; no Chronos values were imputed.\\",
        r"\end{minipage}",
        r"\end{table*}",
    ])
    OUTPUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
