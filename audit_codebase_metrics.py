#!/usr/bin/env python3
"""Audit graph sizes and the frozen five-cohort DepMap benchmark artifact."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXPECTED = {
    "breast": (860, 9265, 50, 852),
    "colorectal": (783, 7294, 63, 781),
    "lung": (755, 7527, 53, 748),
    "ovary": (782, 7977, 58, 778),
    "melanoma": (750, 6083, 67, 746),
}
METRICS = {
    "degree_centrality", "betweenness_centrality", "global_efficiency_collapse_abs_pct",
    "unweighted_rwr_differential_flux", "tissue_weighted_rwr_differential_flux",
}


def rows(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def main() -> int:
    document = json.loads((ROOT / "validation/results/multi_cohort_depmap_metrics.json").read_text(encoding="utf-8"))
    csv_rows = rows(ROOT / "validation/results/multi_cohort_depmap_metrics.csv")
    failures = []
    print("Five-cohort DepMap artifact audit")
    for cancer, expected in EXPECTED.items():
        cohort = document["cohorts"].get(cancer)
        if cohort is None:
            failures.append(f"{cancer}: missing JSON cohort")
            continue
        graph = (cohort["nodes"], cohort["edges"])
        observed = (graph[0], graph[1], cohort["represented_model_count"], cohort["target_count"])
        metrics = {item["metric"] for item in cohort["metrics"]}
        valid_stats = all(item["bootstrap_replicates"] == 10000 and item["bootstrap_seed"] == 20260929
                          and item["spearman_rho"] is not None and item["fdr_q_value"] is not None
                          and math.isfinite(item["spearman_rho"]) and math.isfinite(item["fdr_q_value"])
                          for item in cohort["metrics"])
        valid = observed == expected and metrics == METRICS and valid_stats and bool(cohort["points"])
        print(f"  {cancer:<11} nodes/edges={graph[0]}/{graph[1]} models={cohort['represented_model_count']} targets={cohort['target_count']} {'PASS' if valid else 'FAIL'}")
        if not valid:
            failures.append(f"{cancer}: expected {expected}, observed {observed}; metrics/stats/points invalid={not (metrics == METRICS and valid_stats and bool(cohort['points']))}")
    if len(csv_rows) != 25 or {row["cancer"] for row in csv_rows} != set(EXPECTED):
        failures.append(f"CSV row/cohort coverage invalid: {len(csv_rows)} rows")
    methodology = document.get("methodology", {})
    if methodology.get("bootstrap_seed") != 20260929 or methodology.get("bootstrap_replicates") != 10000:
        failures.append("bootstrap provenance does not match the benchmark specification")
    if failures:
        print("Audit failed: " + "; ".join(failures))
        return 1
    print("All five cohort artifacts and benchmark summaries are consistent.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
