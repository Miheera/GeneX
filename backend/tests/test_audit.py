import csv

import networkx as nx
import pytest

import graph_loader
from propagation import _prepare_rwr_operator, compute_differential_rwr


def _write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.writer(destination)
        writer.writerow(header)
        writer.writerows(rows)


def test_empty_targets_and_invalid_cancer_names_are_rejected():
    with pytest.raises(ValueError, match="one or more unique genes"):
        compute_differential_rwr(nx.path_graph(["A", "B"]), [])
    with pytest.raises(ValueError, match="simple name"):
        graph_loader.load_cancer_config("../breast")


def test_expression_boundaries_produce_finite_conductances(tmp_path):
    nodes, edges, expression = (tmp_path / name for name in ("nodes.csv", "edges.csv", "expression.csv"))
    _write_csv(nodes, ["gene_symbol"], [["ZERO"], ["MAX"]])
    _write_csv(edges, ["gene1", "gene2", "confidence_score"], [["ZERO", "MAX", 1000]])
    _write_csv(expression, ["gene_symbol", "TPM"], [["ZERO", 0], ["MAX", 1]])
    graph = graph_loader.build_tissue_weighted_graph(nodes, edges, expression)
    edge = graph["ZERO"]["MAX"]
    assert graph.nodes["ZERO"]["expression"] == pytest.approx(0.01)
    assert graph.nodes["MAX"]["expression"] == pytest.approx(1.0)
    assert edge["string_weight"] == pytest.approx(1.0)
    assert edge["tissue_weight"] == pytest.approx((0.01 + 1.0) / 2)
    assert edge["path_weight"] == pytest.approx(1.0 / edge["tissue_weight"])


def test_graph_cache_key_changes_when_graph_source_setting_changes(monkeypatch):
    graph_loader._GRAPH_CACHE.clear()
    monkeypatch.setattr(graph_loader, "_load_graph", lambda cancer: nx.Graph(cancer=cancer))
    monkeypatch.setenv("GRAPH_CSV_PATH", "first-graph.csv")
    first = graph_loader.load_graph("breast")
    monkeypatch.setenv("GRAPH_CSV_PATH", "second-graph.csv")
    second = graph_loader.load_graph("breast")
    assert first is not second
    assert len(graph_loader._GRAPH_CACHE) == 2
    graph_loader._GRAPH_CACHE.clear()


def test_rwr_operator_is_column_stochastic_with_disconnected_and_isolated_nodes():
    graph = nx.Graph()
    graph.add_edge("A", "B", tissue_weight=0.5)
    graph.add_edge("C", "D", tissue_weight=0.75)
    graph.add_node("ISOLATED")
    _, _, _, transition = _prepare_rwr_operator(graph)
    assert transition.sum(axis=0).A1 == pytest.approx([1.0] * graph.number_of_nodes())
    power = compute_differential_rwr(graph, "A", alpha=0.8)
    direct = compute_differential_rwr(graph, "A", alpha=0.8, solver="direct")
    assert direct == pytest.approx(power, abs=1e-9)
    assert all(value == value and abs(value) < float("inf") for value in power.values())
