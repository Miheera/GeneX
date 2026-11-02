import csv
import json
import networkx as nx

from pipeline import build_candidate_table as builder
from pipeline.build_candidate_table import _primary_seed_subnetwork
from pipeline.derive_candidate_table import derive_candidate_table
from pipeline.candidate_correlations import print_correlations


def test_candidate_pool_seed_neighbourhood_includes_full_one_hop_by_default():
    graph = nx.Graph()
    graph.add_nodes_from(["SEED", *(f"P{i}" for i in range(6))])
    for index in range(6):
        graph.add_edge("SEED", f"P{index}", confidence_score=1000 - index)

    assert _primary_seed_subnetwork(graph, ["SEED"]) == {"SEED", *(f"P{i}" for i in range(6))}
    assert _primary_seed_subnetwork(graph, ["SEED"], partners_per_seed=4) == {
        "SEED", "P0", "P1", "P2", "P3"
    }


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
                "format_version": 5, "sample_n": 2, "cancer": "breast",
                "sample_seed": 42, "gene_symbol": gene, "impact_score": 1,
                "delta_bc_total_abs": 0.5, "per_cell": cells,
                "degree": 3, "is_seed": gene == "A", "is_top_degree": gene == "B",
                "sample_stratum": "seed" if gene == "A" else "top_degree",
                "median_tpm": 5,
                "n_interactions": 0, "drug_names": [], "has_approved_drug": False,
            }) + "\n")

    rows = derive_candidate_table(checkpoint, output, sample_n=2)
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
    assert by_gene["B"]["median_tpm"] == 5
    assert 0.0 <= by_gene["A"]["rwr_total_abs_delta_degree_resid_pct"] <= 1.0
    with output.open(newline="", encoding="utf-8") as stream:
        written = list(csv.DictReader(stream))
    assert json.loads(written[0]["top50_signed_response_genes"]) == [
        {"gene": "X", "delta_r": -0.25}
    ]


def test_cheap_candidate_table_exports_all_strata(tmp_path, monkeypatch):
    graph = nx.Graph()
    graph.add_nodes_from(["SEED", "H0", "H1", *(f"P{i}" for i in range(25)),
                          *(f"C{i}" for i in range(25))])
    graph.add_edges_from([("SEED", "H0"), ("SEED", "H1")])
    graph.add_edges_from(("H0", f"P{i}") for i in range(22))
    graph.add_edges_from((f"C{i}", f"C{(i + 1) % 25}") for i in range(25))
    config = {"seed_genes": ["SEED"], "dgidb_csv": str(tmp_path / "missing.csv"),
              "expression_csv": str(tmp_path / "missing-expression.csv")}
    monkeypatch.setattr(builder.graph_loader, "load_cancer_config", lambda _cancer: config)
    monkeypatch.setattr(builder.perturbation, "approximate_betweenness",
                        lambda current: {gene: 0.0 for gene in current})
    output = tmp_path / "candidate.csv"

    builder.build_cheap_candidate_table(cancer="breast", graph=graph, output_path=output,
                                        dgidb_path=tmp_path / "missing.csv",
                                        expression_path=tmp_path / "missing-expression.csv", top_k=5)

    with output.open(newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    assert {"is_top_degree", "sample_stratum"}.issubset(rows[0])
    assert {row["sample_stratum"] for row in rows} == {
        "seed", "one_hop", "top_degree", "random_fill"
    }
    assert any(row["is_top_degree"].casefold() == "true" for row in rows)


def test_candidate_correlations_reads_top_degree_and_random_fill_strata(tmp_path, capsys):
    path = tmp_path / "candidates.csv"
    fields = ["gene_symbol", "is_seed", "is_top_degree", "sample_stratum", "degree",
              "median_tpm", "rwr_total_abs_delta", "impact_score", "delta_bc_total_abs",
              "rank_pct_mean", "rwr_participation_ratio_mean"]
    with path.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=fields)
        writer.writeheader()
        for index, stratum in enumerate(("top_degree", "top_degree", "random_fill", "random_fill")):
            writer.writerow({"gene_symbol": f"G{index}", "is_seed": "false",
                             "is_top_degree": str(stratum == "top_degree"),
                             "sample_stratum": stratum, "degree": index + 1,
                             "median_tpm": index + 2, "rwr_total_abs_delta": index + 3,
                             "impact_score": index + 4, "delta_bc_total_abs": index + 5,
                             "rank_pct_mean": index + 6,
                             "rwr_participation_ratio_mean": index + 7})

    print_correlations(path)
    output = capsys.readouterr().out
    assert "top_degree\trwr_total_abs_delta\tdegree\t2" in output
    assert "random_fill_only\trwr_total_abs_delta\tdegree\t2" in output
