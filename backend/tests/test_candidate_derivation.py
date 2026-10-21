import csv
import json

from pipeline.derive_candidate_table import derive_candidate_table


def test_candidate_derivation_uses_cellwise_nonself_ranks_and_checkpoint_only(tmp_path):
    checkpoint = tmp_path / "checkpoint.jsonl"
    output = tmp_path / "candidates.csv"
    with checkpoint.open("w", encoding="utf-8") as stream:
        for gene, score in (("A", 2.0), ("B", 1.0)):
            cells = []
            for index in range(9):
                top50 = [{"gene": "X", "delta_r": -0.25}] if index == 4 else None
                cell = {
                    "confidence": 900, "alpha": 0.85, "node_count": 10,
                    "total_abs_with_self": score + 0.2,
                    "total_abs_without_self": score,
                    "self_abs_delta": 0.2,
                    "shift_count_1e-6": 8, "shift_count_1e-4": 4,
                    "shift_count_1pct": 3 if gene == "A" else 2,
                    "shift_count_5pct": 2 if gene == "A" else 1,
                    "shift_count_10pct": 1,
                    "participation_ratio": score,
                }
                if top50 is not None:
                    cell["top50_signed_response_genes"] = top50
                cells.append(cell)
            stream.write(json.dumps({
                "format_version": 4, "coverage": "imputed", "sample_n": 2,
                "sample_seed": 42, "gene_symbol": gene, "impact_score": 1,
                "delta_bc_total_abs": 0.5, "per_cell": cells,
                "degree": 3, "is_seed": gene == "A", "is_top_degree": gene == "B",
                "sample_stratum": "seed" if gene == "A" else "top_degree",
                "median_tpm": 5, "expression_source": "imputed_knn" if gene == "B" else "observed",
                "n_interactions": 0, "drug_names": [], "has_approved_drug": False,
            }) + "\n")

    rows = derive_candidate_table(checkpoint, output, coverage="imputed", sample_n=2)
    by_gene = {row["gene_symbol"]: row for row in rows}
    assert by_gene["A"]["rwr_total_abs_delta"] == 2.0  # self is excluded
    assert by_gene["A"]["rwr_total_abs_delta_with_self"] == 2.2
    assert by_gene["A"]["rwr_self_abs_delta"] == 0.2
    assert by_gene["A"]["rwr_n_shifted"] == 3
    assert by_gene["A"]["rwr_n_shifted_5pct_max"] == 2
    assert by_gene["A"]["rwr_n_shifted_10pct_max"] == 1
    assert by_gene["A"]["rank_pct_mean"] == 1.0
    assert by_gene["A"]["tsi_target"] == 1.0
    assert by_gene["A"]["tsi_band"] == "high"
    assert by_gene["B"]["tsi_band"] == "low"
    assert by_gene["B"]["median_tpm"] is None
    assert 0.0 <= by_gene["A"]["rwr_total_abs_delta_degree_resid_pct"] <= 1.0
    with output.open(newline="", encoding="utf-8") as stream:
        written = list(csv.DictReader(stream))
    assert json.loads(written[0]["top50_signed_response_genes"]) == [
        {"gene": "X", "delta_r": -0.25}
    ]
