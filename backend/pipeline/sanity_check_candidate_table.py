"""Validate a completed full candidate table before downstream use.

Example: python backend/pipeline/sanity_check_candidate_table.py --coverage imputed
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

if __package__ in {None, ""}:
    sys.path.insert(0, str(Path(__file__).parents[1]))

from pipeline.candidate_correlations import print_correlations

BACKEND_DIR = Path(__file__).parents[1]
TABLE_DIR = BACKEND_DIR / "data" / "analysis_outputs"
EXPECTED_ROWS = {"imputed": 881, "observed": 856}


def check_table(path: Path, coverage: str, cancer: str = "breast") -> None:
    with path.open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        rows = list(reader)
        columns = reader.fieldnames or []
    errors = []
    if cancer == "breast" and len(rows) != EXPECTED_ROWS[coverage]:
        errors.append(f"row count {len(rows)} != expected {EXPECTED_ROWS[coverage]}")
    high = sum((row.get("tsi_band") or "").casefold() == "high" for row in rows)
    high_fraction = high / len(rows) if rows else 0.0
    if high_fraction > 0.06:
        errors.append(f"high TSI band fraction {high_fraction:.2%} exceeds 6%")

    # Gene symbols are identifiers. For observed-only tables the source label
    # is necessarily constant by construction, so the constancy check applies
    # to all actual measurements and derived cohort fields.
    expected_constant = {"gene_symbol", "cancer", "coverage", "sample_stratum", "is_top_degree"}
    if coverage == "observed":
        expected_constant.add("expression_source")
    constant = []
    for column in columns:
        if column in expected_constant:
            continue
        values = {row.get(column, "") for row in rows if row.get(column, "") not in {None, ""}}
        if len(values) <= 1:
            constant.append(column)
    if constant:
        errors.append("constant columns: " + ", ".join(constant))

    print(f"Coverage: {coverage}; rows: {len(rows)}; high TSI: {high}/{len(rows)} ({high_fraction:.2%})")
    print("Nonconstant analysis columns: " + (", ".join(c for c in columns
          if c not in expected_constant and c not in constant)))
    print_correlations(path)
    if errors:
        raise SystemExit("Candidate table sanity check failed: " + "; ".join(errors))
    print("Candidate table sanity checks passed.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coverage", choices=("observed", "imputed"), required=True)
    parser.add_argument("--cancer", default="breast", help="Cancer namespace used by the candidate-table build")
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    path = args.csv or TABLE_DIR / f"candidate_table_{args.cancer}_{args.coverage}.csv"
    if not path.exists():
        raise SystemExit(f"Full candidate table not found: {path}")
    check_table(path, args.coverage, args.cancer)


if __name__ == "__main__":
    main()

