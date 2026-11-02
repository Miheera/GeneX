"""Small end-to-end contract tests for GenX's public FastAPI routes."""
from __future__ import annotations

import sys
import time
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "backend"))

import graph_loader  # noqa: E402
import main  # noqa: E402
import perturbation  # noqa: E402


def test_backend_route_contracts_complete_without_server_errors(monkeypatch):
    graph = nx.Graph()
    graph.add_edge("TP53", "BRCA1", weight=0.9, string_weight=0.9,
                   tissue_weight=0.8, path_weight=1.25)
    graph.add_edge("BRCA1", "BRCA2", weight=0.85, string_weight=0.85,
                   tissue_weight=0.7, path_weight=1.43)
    graph.add_node("UNANNOTATED")
    for node in graph:
        graph.nodes[node].update(label=node, degree=graph.degree(node))

    def init_graph():
        graph_loader.G = graph

    def precompute(_graph):
        perturbation._baseline_efficiency = 0.5
        perturbation._baseline_sources = list(_graph.nodes)
        perturbation._baseline_bc = {str(node): 0.0 for node in _graph}

    monkeypatch.setattr(graph_loader, "init_graph", init_graph)
    monkeypatch.setattr(graph_loader, "load_graph", lambda _cancer="breast": graph)
    monkeypatch.setattr(perturbation, "precompute_baseline", precompute)
    async def immediate_threadpool(func, *args, **kwargs):
        return func(*args, **kwargs)

    monkeypatch.setattr(main, "run_in_threadpool", immediate_threadpool)
    original_open_targets = main.open_targets

    output_path = ROOT / "validation" / "results" / ".api-test-dgidb-output.csv"

    def open_targets_to_temp(graph_arg, annotation_path, top_n=20):
        return original_open_targets(graph_arg, annotation_path, top_n,
                                     output_path=output_path)

    monkeypatch.setattr(main, "open_targets", open_targets_to_temp)
    init_graph()
    precompute(graph)

    def resolve(coroutine):
        try:
            coroutine.send(None)
        except StopIteration as complete:
            return complete.value
        raise AssertionError("Endpoint yielded unexpectedly; test async dependencies must be stubbed")

    try:
        start = time.perf_counter()
        health = resolve(main.health_check())
        assert time.perf_counter() - start < 4
        assert health["status"] == "ok"

        start = time.perf_counter()
        graph_result = resolve(main.get_graph("load"))
        assert time.perf_counter() - start < 4
        assert len(graph_result.nodes) == 4
        assert "hypothesis" in graph_result.scope_framing.casefold()

        from models import PerturbRequest
        for kind, gene in (("inhibition", "TP53"), ("knockout", "BRCA1")):
            start = time.perf_counter()
            result = resolve(main.perturb_gene(PerturbRequest(
                gene_id=gene, perturbation_type=kind, strength=0.5
            )))
            assert time.perf_counter() - start < 4
            assert result.target_gene == gene if kind == "inhibition" else result.gene_id == gene

            start = time.perf_counter()
        annotations = resolve(main.dgidb_interaction_analysis(top_n=20))
        assert time.perf_counter() - start < 4
        assert annotations["gene_annotations"]["UNANNOTATED"]["n_interactions"] == 0
        assert "hypothesis" in annotations["scope_framing"].casefold()

        start = time.perf_counter()
        depmap = resolve(main.depmap_validation_analysis())
        assert time.perf_counter() - start < 4
        assert any(row["predictor"] == "tissue_weighted_rwr_l1_flux"
                   for row in depmap["tissue_weighted_rwr_comparison"])
    finally:
        output_path.unlink(missing_ok=True)

