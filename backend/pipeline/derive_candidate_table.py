"""Derive candidate CSV metrics from raw per-gene JSONL checkpoints (no RWR)."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean, pstdev

from scipy.stats import rankdata

FIELDS = [
    "gene_symbol", "impact_score", "delta_bc_rank", "delta_bc_total_abs",
    "rwr_total_abs_delta", "rwr_total_abs_delta_with_self", "rwr_self_abs_delta",
    "rwr_n_shifted", "rwr_n_shifted_1e4_max",
    "rwr_n_shifted_5pct_max", "rwr_n_shifted_10pct_max",
    "rwr_participation_ratio_mean", "rwr_participation_ratio_std",
    "rank_pct_mean", "rank_pct_std", "tsi_target", "tsi_band",
    "rwr_total_abs_delta_degree_resid_pct", "impact_score_degree_resid_pct",
    "rank_pct_mean_degree_resid_pct",
    "median_tpm", "expression_source", "n_interactions", "drug_names",
    "has_approved_drug", "top50_signed_response_genes", "degree",
    "sample_stratum", "is_seed", "is_top_degree",
]


def derive_candidate_table(checkpoint_path: Path, output_path: Path, *, coverage: str,
                           expected_genes: list[str] | None = None,
                           sample_n: int | None = None, cancer: str = "breast") -> list[dict[str, object]]:
    records = {}
    with Path(checkpoint_path).open(encoding="utf-8") as source:
        for line in source:
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            if (record.get("format_version") == 4 and record.get("coverage") == coverage
                    and record.get("cancer", "breast") == cancer
                    and record.get("sample_n") == sample_n and len(record.get("per_cell", [])) == 9):
                records[record["gene_symbol"]] = record
    genes = sorted(expected_genes if expected_genes is not None else records)
    missing = [gene for gene in genes if gene not in records]
    if missing:
        raise ValueError(f"Checkpoint is missing {len(missing)} expected genes; first: {missing[:5]}")

    # The rank distribution is relative to the current checkpoint cohort (all
    # genes for a full run, or explicitly the stratified sample for --sample).
    ranks: dict[str, list[float]] = {gene: [] for gene in genes}
    top5_hits = {gene: 0 for gene in genes}
    top5_count = max(1, math.ceil(len(genes) * 0.05))
    for cell_index in range(9):
        ordered = sorted(genes, key=lambda g: (
            -float(records[g]["per_cell"][cell_index]["total_abs_without_self"]), g))
        # Convert to ranking by non-self total; no self-shift enters the rank.
        # (The compact expression above also avoids trusting a derived CSV.)
        for rank, gene in enumerate(ordered, 1):
            ranks[gene].append((len(genes) - rank + 1) / len(genes))
            if rank <= top5_count:
                top5_hits[gene] += 1

    rows = []
    for gene in genes:
        record = records[gene]
        cells = record["per_cell"]
        total = mean(float(cell["total_abs_without_self"]) for cell in cells)
        with_self = mean(float(cell["total_abs_with_self"]) for cell in cells)
        self_shift = mean(float(cell["self_abs_delta"]) for cell in cells)
        pct = ranks[gene]
        hits = top5_hits[gene]
        tsi = hits / 9.0
        band = "high" if hits >= 8 else "medium" if hits >= 5 else "low"
        row = {
            "gene_symbol": gene, "impact_score": float(record["impact_score"]),
            "delta_bc_rank": 0, "delta_bc_total_abs": float(record["delta_bc_total_abs"]),
            "rwr_total_abs_delta": total, "rwr_total_abs_delta_with_self": with_self,
            "rwr_self_abs_delta": self_shift,
            "rwr_n_shifted": max(int(cell["shift_count_1pct"]) for cell in cells),
            "rwr_n_shifted_1e4_max": max(int(cell["shift_count_1e-4"]) for cell in cells),
            "rwr_n_shifted_5pct_max": max(int(cell["shift_count_5pct"]) for cell in cells),
            "rwr_n_shifted_10pct_max": max(int(cell["shift_count_10pct"]) for cell in cells),
            "rwr_participation_ratio_mean": mean(float(cell["participation_ratio"]) for cell in cells),
            "rwr_participation_ratio_std": pstdev(float(cell["participation_ratio"]) for cell in cells),
            "rank_pct_mean": mean(pct), "rank_pct_std": pstdev(pct),
            "tsi_target": tsi, "tsi_band": band,
            # KNN expression estimates are not observed TPM measurements.
            "median_tpm": (None if record.get("expression_source") == "imputed_knn"
                           else record.get("median_tpm")),
            "expression_source": record.get("expression_source", "unavailable"),
            "n_interactions": int(record.get("n_interactions", 0)),
            "drug_names": list(record.get("drug_names", [])),
            "has_approved_drug": bool(record.get("has_approved_drug", False)),
            "top50_signed_response_genes": next(
                (json.dumps(c["top50_signed_response_genes"], separators=(",", ":"))
                 for c in cells if "top50_signed_response_genes" in c), "[]"),
            "degree": int(record.get("degree", 0)),
            "sample_stratum": record.get("sample_stratum", "other"),
            "is_seed": bool(record.get("is_seed", False)),
            "is_top_degree": bool(record.get("is_top_degree", False)),
        }
        rows.append(row)

    # Degree-adjusted comparison: rank-transform metric and degree (average
    # ranks for ties), regress metric-rank on degree-rank with an intercept,
    # then store the residual's empirical percentile in [0, 1]. These are
    # supplemental within-cohort measures and do not replace raw score fields.
    for metric, output_field in (
        ("rwr_total_abs_delta", "rwr_total_abs_delta_degree_resid_pct"),
        ("impact_score", "impact_score_degree_resid_pct"),
        ("rank_pct_mean", "rank_pct_mean_degree_resid_pct"),
    ):
        metric_ranks = rankdata([float(row[metric]) for row in rows], method="average")
        degree_ranks = rankdata([int(row["degree"]) for row in rows], method="average")
        x_mean = float(degree_ranks.mean())
        y_mean = float(metric_ranks.mean())
        denominator = float(((degree_ranks - x_mean) ** 2).sum())
        slope = (float(((degree_ranks - x_mean) * (metric_ranks - y_mean)).sum()) / denominator
                 if denominator else 0.0)
        residuals = metric_ranks - (y_mean + slope * (degree_ranks - x_mean))
        residual_ranks = rankdata(residuals, method="average") / len(rows)
        for row, percentile in zip(rows, residual_ranks):
            row[output_field] = float(percentile)

    bc_order = sorted(rows, key=lambda row: (-row["delta_bc_total_abs"], row["gene_symbol"]))
    for rank, row in enumerate(bc_order, 1):
        row["delta_bc_rank"] = rank

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp = output_path.with_suffix(output_path.suffix + ".tmp")
    with temp.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({**row,
                             "drug_names": "|".join(row["drug_names"]),
                             "has_approved_drug": str(row["has_approved_drug"]).lower()})
    temp.replace(output_path)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--coverage", choices=("observed", "imputed"), required=True)
    parser.add_argument("--cancer", default="breast")
    parser.add_argument("--sample", type=int)
    args = parser.parse_args()
    rows = derive_candidate_table(args.checkpoint, args.output, coverage=args.coverage,
                                  sample_n=args.sample, cancer=args.cancer)
    print(f"Derived {len(rows)} rows into {args.output}")


if __name__ == "__main__":
    main()
