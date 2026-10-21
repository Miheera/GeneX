import csv

import networkx as nx
import pytest

import graph_loader
import main
from models import SynergyRequest
from propagation import compute_perturbation_propagation
from synergy import classify_pair_evidence
from validation.empirical_null_model import degree_preserving_rewire, empirical_rwr_p_values


def _csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(header)
        writer.writerows(rows)


def test_missing_expression_is_knn_imputed_and_observed_mode_filters_nodes(tmp_path):
    nodes, edges, expression = tmp_path / "nodes.csv", tmp_path / "edges.csv", tmp_path / "expr.csv"
    _csv(nodes, ["gene_symbol"], [["A"], ["B"], ["M"]])
    _csv(edges, ["gene1", "gene2", "confidence_score"],
         [["A", "B", 900], ["A", "M", 900], ["B", "M", 900]])
    _csv(expression, ["gene_symbol", "TPM"], [["A", 0], ["B", 10]])
    complete = graph_loader.build_tissue_weighted_graph(nodes, edges, expression)
    assert complete.nodes["A"]["expression_source"] == "observed"
    assert complete.nodes["M"]["expression_source"] == "imputed_knn"
    assert complete.nodes["M"]["expression"] == pytest.approx(0.505)
    observed = graph_loader.select_expression_subgraph(complete, "observed")
    assert set(observed) == {"A", "B"}
    assert observed.graph["expression_imputed_count"] == 0


def test_propagation_returns_ensemble_stability_indices():
    graph = nx.path_graph(["A", "B", "C", "D"])
    nx.set_edge_attributes(graph, 0.8, "weight")
    result = compute_perturbation_propagation(graph, "A", "inhibition", 0.5)
    assert result["delta_r"] == result["propagation_scores"]
    assert set(result["stability_indices"]) == set(graph)
    assert all(0 <= value <= 1 for value in result["stability_indices"].values())
    assert result["stability_parameter_grid"] == {
        "alpha": [0.70, 0.85, 0.90], "min_confidence": [800, 900, 950]
    }
    assert all("stability_index" in row for row in result["top_impacted_genes"])


def test_pair_evidence_requires_explicit_pair_level_record(tmp_path):
    dgidb = tmp_path / "dgidb.csv"
    combination = tmp_path / "combination.csv"
    _csv(dgidb, ["gene_symbol", "drug_names", "n_interactions"],
         [["A", "DRUG_A", 1], ["B", "DRUG_B", 1]])
    missing = classify_pair_evidence("A", "B", dgidb_path=dgidb,
                                     combination_path=tmp_path / "missing.csv")
    assert missing["evidence_classification"] == "computational_candidate_only"
    assert missing["has_prior_experimental_evidence"] is False
    _csv(combination, ["gene_a", "gene_b", "has_prior_experimental_evidence", "evidence_source"],
         [["B", "A", "true", "PMID:123"]])
    validated = classify_pair_evidence("A", "B", dgidb_path=dgidb, combination_path=combination)
    assert validated["evidence_classification"] == "validated_combination"
    assert validated["has_prior_experimental_evidence"] is True


def test_degree_preserving_null_retains_each_node_degree():
    graph = nx.cycle_graph(10)
    nx.set_edge_attributes(graph, 0.5, "weight")
    randomized = degree_preserving_rewire(graph, seed=17, swaps_per_edge=1)
    assert dict(randomized.degree()) == dict(graph.degree())
    assert randomized.number_of_edges() == graph.number_of_edges()


def test_empirical_null_returns_finite_corrected_p_values():
    graph = nx.cycle_graph(10)
    nx.set_edge_attributes(graph, 0.5, "weight")
    observed, p_values = empirical_rwr_p_values(graph, 0, n_null=3, seed=27)
    assert set(observed) == set(p_values)
    assert all(0.25 <= value <= 1.0 for value in p_values.values())


def test_synergy_endpoint_keeps_scores_and_adds_evidence_badge(monkeypatch):
    graph = nx.Graph()
    graph.add_edge("A", "B", weight=0.8)
    monkeypatch.setattr(graph_loader, "G", graph)

    async def immediate_threadpool(function, *args, **kwargs):
        return function(*args, **kwargs)

    monkeypatch.setattr(main, "run_in_threadpool", immediate_threadpool)
    coroutine = main.combinatorial_synergy(SynergyRequest(gene_a="A", gene_b="B"))
    try:
        coroutine.send(None)
    except StopIteration as complete:
        payload = complete.value
    else:
        raise AssertionError("Synergy route unexpectedly yielded")
    assert "synergy_scores" in payload
    assert "top_synergy_genes" in payload
    assert payload["has_prior_experimental_evidence"] is False
    assert payload["evidence_classification"] == "computational_candidate_only"
