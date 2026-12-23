"""Pairwise non-parametric tests of target-level DepMap predictors."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import friedmanchisquare, wilcoxon


METRICS = {
    "tissue_weighted_rwr_differential_flux": "Tissue-weighted RWR flux",
    "betweenness_centrality": "Betweenness centrality",
    "degree_centrality": "Degree centrality",
}
COHORTS = ["breast", "colorectal", "lung", "ovary", "melanoma"]


def paired(a: list[float], b: list[float]) -> dict:
    x, y = np.asarray(a, float), np.asarray(b, float)
    keep = np.isfinite(x) & np.isfinite(y)
    x, y = x[keep], y[keep]
    if len(x) < 2 or np.allclose(x, y):
        return {"n": int(len(x)), "statistic": 0.0, "p_value": 1.0}
    result = wilcoxon(x, y, zero_method="wilcox", alternative="two-sided", method="auto")
    return {"n": int(len(x)), "statistic": float(result.statistic), "p_value": float(result.pvalue)}


def main() -> None:
    source = Path("validation/results/multi_cohort_depmap_metrics.json")
    output = Path("validation/results/pairwise_statistical_tests.json")
    latex = Path("validation/results/table_pairwise_tests.tex")
    document = json.loads(source.read_text(encoding="utf-8"))
    rows: list[dict] = []
    for cohort in COHORTS:
        points = document["cohorts"][cohort]["points"]
        labels = ["tissue_weighted_rwr_differential_flux", "betweenness_centrality", "degree_centrality"]
        vectors = {metric: [p.get(metric, np.nan) for p in points] for metric in labels}
        for baseline in labels[1:]:
            result = paired(vectors[labels[0]], vectors[baseline])
            rows.append({"cohort": cohort, "test": "Wilcoxon signed-rank", "contrast": f"{METRICS[labels[0]]} vs {METRICS[baseline]}", **result})
        keep = np.all(np.isfinite(np.column_stack([vectors[m] for m in labels])), axis=1)
        arrays = [np.asarray(vectors[m])[keep] for m in labels]
        if len(arrays[0]) >= 3:
            result = friedmanchisquare(*arrays)
            rows.append({"cohort": cohort, "test": "Friedman rank", "contrast": "Tissue RWR vs betweenness vs degree", "n": int(len(arrays[0])), "statistic": float(result.statistic), "p_value": float(result.pvalue)})
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps({"source": str(source), "tests": rows}, indent=2), encoding="utf-8")
    lines = [r"\begin{table*}[t]", r"\centering", r"\caption{Pairwise non-parametric tests of target-level DepMap predictors.}", r"\label{tab:pairwise-depmap}", r"\begin{tabular}{llrlrr}", r"\toprule", r"Cohort & Test & Contrast & $N$ & Statistic & $p$ \\", r"\midrule"]
    for row in rows:
        contrast = row["contrast"].replace("Tissue-weighted RWR flux", "Tissue RWR").replace("Betweenness centrality", "betweenness").replace("Degree centrality", "degree")
        lines.append(f"{row['cohort'].title()} & {row['test']} & {contrast} & {row['n']} & {row['statistic']:.3f} & {row['p_value']:.3g} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table*}", ""]
    latex.write_text("\n".join(lines), encoding="utf-8")
    print(output, latex)


if __name__ == "__main__":
    main()
