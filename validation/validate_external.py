"""Evaluate frozen GenX knockout scores against an independent gene-level dataset.

Input CSV schema: ``gene_symbol,dependency_score``. Negative gene-effect scores
are expected by default and are multiplied by -1 so positive values consistently
mean stronger dependency. Supply another sign with ``--dependency-sign``.
No external cohort is bundled; without ``--dataset`` (or
``GENX_EXTERNAL_DEPENDENCY_CSV``), a reproducible ``dataset_missing`` status row
is written instead of fabricating validation statistics.
"""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
TARGETS = ROOT / "validation" / "depmap_validation_target_table.csv"
DEFAULT_OUTPUT = ROOT / "validation" / "results" / "external_validation_metrics.csv"


def _read_targets(path: Path) -> dict[str, float]:
    with path.open(newline="", encoding="utf-8-sig") as source:
        rows = csv.DictReader(source)
        required = {"genx_gene", "genx_absolute_knockout_impact_unrounded"}
        if not rows.fieldnames or not required.issubset(rows.fieldnames):
            raise ValueError(f"Frozen target table must contain {sorted(required)}")
        return {row["genx_gene"].strip().upper(): float(row["genx_absolute_knockout_impact_unrounded"])
                for row in rows if row.get("genx_gene", "").strip()}


def evaluate(dataset: Path, *, dataset_name: str, dependency_sign: float,
             bootstrap_replicates: int = 1000, seed: int = 20261021) -> dict[str, object]:
    if dataset.resolve() == TARGETS.resolve():
        raise ValueError("External validation input cannot be the in-sample DepMap target table")
    prediction = _read_targets(TARGETS)
    with dataset.open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        required = {"gene_symbol", "dependency_score"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("External dataset must contain gene_symbol and dependency_score columns")
        grouped: dict[str, list[float]] = {}
        for row in reader:
            gene = (row.get("gene_symbol") or "").strip().upper()
            try:
                value = float(row["dependency_score"]) * dependency_sign
            except (TypeError, ValueError):
                continue
            if gene and np.isfinite(value):
                grouped.setdefault(gene, []).append(value)
    external = {gene: float(np.median(values)) for gene, values in grouped.items()}
    genes = sorted(prediction.keys() & external.keys())
    if len(genes) < 3:
        raise ValueError(f"Only {len(genes)} overlapping genes; at least 3 are required")
    x = np.asarray([prediction[g] for g in genes], dtype=float)
    y = np.asarray([external[g] for g in genes], dtype=float)
    result = spearmanr(x, y)
    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(bootstrap_replicates):
        idx = rng.integers(0, len(genes), size=len(genes))
        if np.unique(x[idx]).size > 1 and np.unique(y[idx]).size > 1:
            boot.append(float(spearmanr(x[idx], y[idx]).statistic))
    if not boot:
        raise ValueError("Bootstrap produced no valid Spearman resamples")
    lo, hi = np.quantile(boot, [0.025, 0.975])
    # This script tests one prespecified frozen predictor, so BH over its
    # one-element family yields q = p. Extend the family explicitly if adding
    # more predictors or cohorts to the same analysis.
    q_value = float(result.pvalue)
    return {"dataset": dataset_name, "status": "evaluated", "N": len(genes),
            "spearman_rho": float(result.statistic), "two_sided_p_value": float(result.pvalue),
            "fdr_q_value": q_value, "bootstrap_ci_lower": float(lo),
            "bootstrap_ci_upper": float(hi), "bootstrap_replicates": len(boot),
            "bootstrap_seed": seed, "dependency_sign": dependency_sign,
            "input_file": dataset.name}


def evaluate_nonbreast_depmap(matrix_path: Path, model_path: Path, *,
                              bootstrap_replicates: int = 1000,
                              seed: int = 20261021) -> dict[str, object]:
    """Hold out non-breast models from the local DepMap release by lineage."""
    targets = _read_targets(TARGETS)
    target_rows = {}
    with TARGETS.open(newline="", encoding="utf-8-sig") as source:
        for row in csv.DictReader(source):
            target_rows[row["genx_gene"].strip().upper()] = row
    identifiers = {gene: row.get("depmap_gene_identifier", "")
                   for gene, row in target_rows.items()}
    header = pd.read_csv(matrix_path, nrows=0).columns.tolist()
    columns = [identifiers[gene] for gene in targets
               if identifiers.get(gene) in header]
    if not columns:
        raise ValueError("No frozen target identifiers match the supplied DepMap matrix")
    models = pd.read_csv(model_path, usecols=["ModelID", "OncotreeLineage"])
    heldout_ids = set(models.loc[models["OncotreeLineage"].fillna("").str.casefold() != "breast", "ModelID"].astype(str))
    index_column = header[0]
    matrix = pd.read_csv(matrix_path, usecols=[index_column, *columns],
                         index_col=index_column, low_memory=False)
    matrix.index = matrix.index.astype(str)
    matrix = matrix.loc[matrix.index.intersection(heldout_ids)]
    if matrix.empty:
        raise ValueError("No non-breast model rows overlap the DepMap gene-effect matrix")
    values = matrix.apply(pd.to_numeric, errors="coerce").median(axis=0, skipna=True)
    prediction_by_column = {identifiers[gene]: targets[gene] for gene in targets
                            if identifiers.get(gene) in values.index}
    genes = sorted(set(prediction_by_column))
    x = np.asarray([prediction_by_column[column] for column in genes], dtype=float)
    y = -np.asarray([float(values[column]) for column in genes], dtype=float)
    finite = np.isfinite(x) & np.isfinite(y)
    x, y = x[finite], y[finite]
    if len(x) < 3:
        raise ValueError(f"Only {len(x)} valid overlapping target genes in held-out non-breast cohort")
    result = spearmanr(x, y)
    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(bootstrap_replicates):
        idx = rng.integers(0, len(x), size=len(x))
        if np.unique(x[idx]).size > 1 and np.unique(y[idx]).size > 1:
            boot.append(float(spearmanr(x[idx], y[idx]).statistic))
    if not boot:
        raise ValueError("Bootstrap produced no valid Spearman resamples")
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return {"dataset": "DepMap Public 26Q1 non-breast lineage holdout",
            "status": "evaluated_same_release_lineage_holdout", "N": int(len(x)),
            "spearman_rho": float(result.statistic), "two_sided_p_value": float(result.pvalue),
            "fdr_q_value": float(result.pvalue), "bootstrap_ci_lower": float(lo),
            "bootstrap_ci_upper": float(hi), "bootstrap_replicates": len(boot),
            "bootstrap_seed": seed, "dependency_sign": -1,
            "input_file": f"{matrix_path.name} + {model_path.name} ({len(matrix)} non-breast models)"}


def write_result(path: Path, result: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["dataset", "status", "N", "spearman_rho", "two_sided_p_value", "fdr_q_value",
              "bootstrap_ci_lower", "bootstrap_ci_upper", "bootstrap_replicates",
              "bootstrap_seed", "dependency_sign", "input_file"]
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerow({key: result.get(key, "") for key in fields})


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, default=Path(os.environ["GENX_EXTERNAL_DEPENDENCY_CSV"])
                        if os.environ.get("GENX_EXTERNAL_DEPENDENCY_CSV") else None)
    parser.add_argument("--dataset-name", default="external_dependency_dataset")
    parser.add_argument("--dependency-sign", type=float, choices=(-1.0, 1.0), default=-1.0,
                        help="-1 for negative gene-effect scores; +1 if higher already means stronger dependency")
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20261021)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    if args.bootstrap < 1:
        parser.error("--bootstrap must be positive")
    if args.dataset is None:
        matrix_path, model_path = ROOT / "CRISPRGeneEffect.csv", ROOT / "Model.csv"
        if matrix_path.exists() and model_path.exists():
            outcome = evaluate_nonbreast_depmap(matrix_path, model_path,
                bootstrap_replicates=args.bootstrap, seed=args.seed)
            write_result(args.output, outcome)
            print(f"{outcome['dataset']}: N={outcome['N']}, rho={outcome['spearman_rho']:+.4f}, "
                  f"q={outcome['fdr_q_value']:.4g}, 95% CI [{outcome['bootstrap_ci_lower']:+.4f}, "
                  f"{outcome['bootstrap_ci_upper']:+.4f}]")
            print("This is a held-out lineage evaluation within DepMap 26Q1, not an independent data release.")
            print(f"Saved external validation metrics to {args.output}")
            return 0
        outcome = {"dataset": args.dataset_name, "status": "dataset_missing",
                   "input_file": "Provide --dataset or GENX_EXTERNAL_DEPENDENCY_CSV"}
        write_result(args.output, outcome)
        print(f"No independent dataset supplied; wrote status-only report to {args.output}")
        return 0
    outcome = evaluate(args.dataset, dataset_name=args.dataset_name,
                       dependency_sign=args.dependency_sign,
                       bootstrap_replicates=args.bootstrap, seed=args.seed)
    write_result(args.output, outcome)
    print(f"{outcome['dataset']}: N={outcome['N']}, rho={outcome['spearman_rho']:+.4f}, "
          f"q={outcome['fdr_q_value']:.4g}, 95% CI [{outcome['bootstrap_ci_lower']:+.4f}, "
          f"{outcome['bootstrap_ci_upper']:+.4f}]")
    print(f"Saved external validation metrics to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
