#!/usr/bin/env python3
"""Remove SKCM graph nodes without TCGA expression and write the t900 graph."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COHORT = ROOT / "backend/data/cancers/skcm"
RAW_EDGES = COHORT / "expanded_graph_t900.csv"
RAW_NODES = COHORT / "expanded_nodes_t900.csv"
EXPRESSION = COHORT / "tcga_expression_scores.csv"


def main() -> None:
    with EXPRESSION.open(encoding="utf-8-sig", newline="") as stream:
        expressed = {row["gene_symbol"].strip() for row in csv.DictReader(stream) if row.get("gene_symbol", "").strip()}
    with RAW_NODES.open(encoding="utf-8-sig", newline="") as stream:
        nodes = list(csv.DictReader(stream))
    retained = {row["gene_symbol"].strip() for row in nodes if row.get("gene_symbol", "").strip()} & expressed
    with RAW_EDGES.open(encoding="utf-8-sig", newline="") as stream:
        edges = [row for row in csv.DictReader(stream) if row.get("gene1") in retained and row.get("gene2") in retained]
    with RAW_NODES.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["gene_symbol", "is_seed"])
        writer.writeheader()
        writer.writerows(row for row in nodes if row.get("gene_symbol") in retained)
    with RAW_EDGES.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["gene1", "gene2", "confidence_score", "interaction_type"])
        writer.writeheader()
        writer.writerows(edges)
    print(f"SKCM retained {len(retained)} expressed nodes and {len(edges)} edges; removed {len(nodes) - len(retained)} nodes without expression.")


if __name__ == "__main__":
    main()
