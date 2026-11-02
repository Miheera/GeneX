"""Validate candidate-table row coverage and derived columns from current graph data."""
from __future__ import annotations
import argparse, csv, sys
from collections import Counter
from pathlib import Path
if __package__ in {None, ""}: sys.path.insert(0, str(Path(__file__).parents[1]))
import graph_loader
from pipeline.candidate_correlations import print_correlations
BACKEND_DIR = Path(__file__).parents[1]
TABLE_DIR = BACKEND_DIR / "data" / "analysis_outputs"

def check_table(path: Path, cancer: str = "breast") -> None:
    with path.open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source); rows = list(reader); columns = reader.fieldnames or []
    graph = graph_loader.load_graph(cancer)
    errors = []
    required_strata = {"is_top_degree", "sample_stratum"}
    if not required_strata.issubset(columns):
        errors.append("missing stratum columns: " + ", ".join(sorted(required_strata - set(columns))))
    if len(rows) != graph.number_of_nodes(): errors.append(f"row count {len(rows)} != graph node count {graph.number_of_nodes()}")
    symbols = [row.get("gene_symbol", "") for row in rows]
    if len(set(symbols)) != len(symbols): errors.append("duplicate gene symbols")
    if set(symbols) != set(map(str, graph.nodes)): errors.append("candidate symbols do not match graph nodes")
    high = sum((row.get("tsi_band") or "").casefold() == "high" for row in rows)
    fraction = high / len(rows) if rows else 0.0
    if fraction > 0.06: errors.append(f"high TSI band fraction {fraction:.2%} exceeds 6%")
    strata = Counter((row.get("sample_stratum") or "").strip().casefold() for row in rows)
    allowed_strata = {"seed", "one_hop", "top_degree", "random_fill"}
    invalid_strata = sorted(set(strata) - allowed_strata)
    if invalid_strata:
        errors.append("invalid or missing sample_stratum values: " + ", ".join(invalid_strata))
    for group in ("top_degree", "random_fill"):
        if strata[group] == 0:
            errors.append(f"{group} stratum is empty")
    identity = {"gene_symbol", "cancer", "sample_stratum", "is_top_degree"}
    constant = [column for column in columns if column not in identity and
                len({row.get(column, "") for row in rows if row.get(column, "") not in {None, ""}}) <= 1]
    print(f"Rows: {len(rows)}; high TSI: {high}/{len(rows)} ({fraction:.2%})")
    print("Stratum counts: " + ", ".join(f"{name}={strata[name]}" for name in sorted(allowed_strata)))
    print("Constant columns: " + (", ".join(constant) if constant else "none"))
    print_correlations(path)
    if errors: raise SystemExit("Candidate table sanity check failed: " + "; ".join(errors))
    print("Candidate table sanity checks passed.")

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cancer", default="breast")
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    path = args.csv or TABLE_DIR / f"candidate_table_{args.cancer}.csv"
    if not path.exists(): raise SystemExit(f"Candidate table not found: {path}")
    check_table(path, args.cancer)
if __name__ == "__main__": main()
