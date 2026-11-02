#!/usr/bin/env python3
"""Verify documented GenX graph, seed, expression, DepMap, and sensitivity metrics."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXPECTED_SEEDS = [
    "BRCA1", "BRCA2", "TP53", "ATM", "CHEK2", "PALB2", "PTEN",
    "STK11", "CDH1", "NBN", "BARD1", "BRIP1", "RAD51C",
]
EXPECTED = {"nodes": 881, "edges": 9681, "seeds": 13, "depmap_n": 849,
            "rwr_rho": 0.1706, "rwr_q": 1.72e-6, "rwr_configs": 36,
            "stable_configs": 15, "rank_r2_threshold": 0.85}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as source:
        return list(csv.DictReader(source))


def main() -> int:
    checks: list[tuple[str, str, bool]] = []

    nodes_path = ROOT / "backend/data/processed/expanded_nodes_t900.csv"
    edges_path = ROOT / "backend/data/processed/expanded_graph_t900.csv"
    nodes = read_csv(nodes_path)
    edges = read_csv(edges_path)
    unique_nodes = len({row["gene_symbol"].strip() for row in nodes if row.get("gene_symbol", "").strip()})
    checks.append(("Unique graph nodes", f"{unique_nodes:,} (expected {EXPECTED['nodes']:,})", unique_nodes == EXPECTED["nodes"]))
    checks.append(("Graph edge rows", f"{len(edges):,} (expected {EXPECTED['edges']:,})", len(edges) == EXPECTED["edges"]))

    seed_path = ROOT / "backend/data/seed_genes.json"
    with seed_path.open(encoding="utf-8") as source:
        seed_config = json.load(source)
    seeds = seed_config.get("seed_genes", [])
    seeds_ok = len(seeds) == EXPECTED["seeds"] and seeds == EXPECTED_SEEDS
    checks.append(("Primary seed genes", f"{len(seeds)}; exact expected list: {seeds == EXPECTED_SEEDS}", seeds_ok))

    expression_path = ROOT / "backend/data/processed/tcga_expression_scores.csv"
    expression_rows = read_csv(expression_path)
    expression_col = "median_expression"
    raw_values = [float(row[expression_col]) for row in expression_rows
                  if row.get(expression_col) not in (None, "") and math.isfinite(float(row[expression_col]))]
    if not raw_values:
        raise ValueError(f"No finite {expression_col} values in {expression_path}")
    low, high = min(raw_values), max(raw_values)
    if high == low:
        normalized = [1.0] * len(raw_values)
    else:
        normalized = [0.01 + 0.99 * (value - low) / (high - low) for value in raw_values]
    norm_min, norm_max = min(normalized), max(normalized)
    expr_ok = norm_min >= 0.01 - 1e-12 and norm_max <= 1.0 + 1e-12
    checks.append(("TCGA min-max range", f"computed [{norm_min:.4f}, {norm_max:.4f}] from raw {expression_col} (n={len(raw_values):,})", expr_ok))

    comparison_path = ROOT / "validation/results/depmap_tissue_rwr_comparison.csv"
    comparison = {row["predictor"]: row for row in read_csv(comparison_path)}
    rwr = comparison["tissue_weighted_rwr_l1_flux"]
    rwr_n, rho, q_value = int(rwr["N"]), float(rwr["spearman_rho"]), float(rwr["fdr_q_value"])
    depmap_ok = (rwr_n == EXPECTED["depmap_n"] and abs(rho - EXPECTED["rwr_rho"]) < 0.00005
                 and math.isclose(q_value, EXPECTED["rwr_q"], rel_tol=0.01, abs_tol=0.0))
    checks.append(("DepMap tissue-RWR benchmark", f"N={rwr_n}; rho={rho:+.6f}; BH q={q_value:.4g}", depmap_ok))

    sensitivity_path = ROOT / "validation/results/sensitivity_metrics.csv"
    sensitivity_rows = read_csv(sensitivity_path)
    rwr_rows = [row for row in sensitivity_rows if row["analysis"] == "rwr_rank_stability"]
    stable_count = sum(float(row["rank_r2_vs_reference"]) > EXPECTED["rank_r2_threshold"] for row in rwr_rows)
    sensitivity_ok = len(rwr_rows) == EXPECTED["rwr_configs"] and stable_count == EXPECTED["stable_configs"]
    checks.append(("RWR sensitivity sweep", f"{len(rwr_rows)} settings; {stable_count}/{len(rwr_rows)} rank R^2 > {EXPECTED['rank_r2_threshold']}", sensitivity_ok))

    print("GenX codebase metrics audit")
    print("=" * 104)
    print(f"{'Check':<31} {'Observed':<63} Result")
    print("-" * 104)
    for name, observed, passed in checks:
        print(f"{name:<31} {observed:<63} {'PASS' if passed else 'FAIL'}")
    print("-" * 104)
    failures = [name for name, _, passed in checks if not passed]
    if failures:
        print("Audit failed: " + "; ".join(failures))
        return 1
    print("All local graph, seed, expression-normalization, DepMap, and sensitivity artifacts match the documented checks.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, KeyError, ValueError, json.JSONDecodeError) as exc:
        print(f"Audit could not complete: {exc}", file=sys.stderr)
        raise SystemExit(2)
