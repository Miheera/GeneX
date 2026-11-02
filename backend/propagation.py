"""Confidence-weighted Random Walk with Restart on GenX's fixed graph.

Scores describe target-centered topological proximity on the STRING association
network. They are not calibrated biological response predictions.
"""

from __future__ import annotations

import math
import os
import hashlib
from typing import Literal

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.stats import rankdata
from scipy.sparse.linalg import spsolve

RWR_ALPHA = float(os.environ.get("RWR_ALPHA", "0.85"))
RWR_TOL = float(os.environ.get("RWR_TOL", "1e-10"))
RWR_MAX_ITER = int(os.environ.get("RWR_MAX_ITER", "1000"))
PROPAGATION_MODEL = "confidence_weighted_rwr"
PerturbationType = Literal["inhibition", "overexpression"]
_RWR_OPERATOR_CACHE: dict[str, tuple[list[str], dict[str, int], sparse.csr_matrix]] = {}
_RWR_BASELINE_CACHE: dict[tuple[str, float, float, int], tuple[dict[str, float], int]] = {}


def _prepare_rwr_operator(graph: nx.Graph) -> tuple[str, list[str], dict[str, int], sparse.csr_matrix]:
    """Build/cache the symmetric-normalized operator for an immutable graph state."""
    nodes = list(graph.nodes)
    signature_rows = [("N", repr(node)) for node in nodes]
    signature_rows.extend(
        ("E", *sorted((repr(a), repr(b))), float(attrs.get("tissue_weight", attrs.get("weight", 1.0))))
        for a, b, attrs in graph.edges(data=True)
    )
    signature = hashlib.sha256(repr(sorted(signature_rows)).encode("utf-8")).hexdigest()
    cached = _RWR_OPERATOR_CACHE.get(signature)
    if cached is not None:
        cached_nodes, cached_index, transition = cached
        return signature, cached_nodes, cached_index, transition

    index = {node: i for i, node in enumerate(nodes)}
    row_indices: list[int] = []
    col_indices: list[int] = []
    edge_weights: list[float] = []
    degree = np.zeros(len(nodes), dtype=float)
    for a, b, attrs in graph.edges(data=True):
        weight = float(attrs.get("tissue_weight", attrs.get("weight", 1.0)))
        if not math.isfinite(weight) or weight < 0:
            raise ValueError(f"Invalid RWR conductance on edge {a!r}-{b!r}: {weight}")
        if weight == 0:
            continue
        ia, ib = index[a], index[b]
        row_indices.append(ia)
        col_indices.append(ib)
        edge_weights.append(weight)
        degree[ia] += weight
        if ia != ib:
            row_indices.append(ib)
            col_indices.append(ia)
            edge_weights.append(weight)
            degree[ib] += weight
    adjacency = sparse.csr_matrix((edge_weights, (row_indices, col_indices)), shape=(len(nodes), len(nodes)))
    # Give each dangling node a self-loop so every column remains stochastic.
    dangling = np.flatnonzero(degree == 0)
    if dangling.size:
        adjacency = adjacency + sparse.csr_matrix(
            (np.ones(dangling.size), (dangling, dangling)), shape=adjacency.shape
        )
        degree[dangling] = 1.0
    transition = (adjacency @ sparse.diags(1.0 / degree)).tocsr()
    _RWR_OPERATOR_CACHE[signature] = (nodes, index, transition)
    if len(_RWR_OPERATOR_CACHE) > 16:
        _RWR_OPERATOR_CACHE.pop(next(iter(_RWR_OPERATOR_CACHE)))
    return signature, nodes, index, transition


def _symmetric_rwr(graph: nx.Graph, seeds: list[str], *, alpha: float = RWR_ALPHA,
                   tol: float = RWR_TOL, max_iter: int = RWR_MAX_ITER,
                   solver: Literal["power", "direct"] = "power") -> tuple[dict[str, float], int]:
    """Solve on column-stochastic M=A D^-1, with self-loops at dangling nodes.
    """
    _validate_rwr_parameters(alpha, tol, max_iter)
    _signature, nodes, index, transition = _prepare_rwr_operator(graph)
    if not nodes:
        return {}, 0
    absent = [seed for seed in seeds if seed not in graph]
    if absent:
        raise ValueError(f"Target gene not found: {absent[0]}")
    p = np.zeros(len(nodes), dtype=float)
    p[[index[seed] for seed in seeds]] = 1.0 / len(seeds)
    if solver == "direct":
        solution = spsolve(sparse.eye(len(nodes), format="csr") - alpha * transition,
                           (1.0 - alpha) * p)
        if not np.all(np.isfinite(solution)):
            raise RuntimeError("Direct RWR solver produced non-finite scores")
        residual = np.linalg.norm((sparse.eye(len(nodes), format="csr") - alpha * transition) @ solution
                                  - (1.0 - alpha) * p, ord=1)
        if not math.isfinite(float(residual)) or residual > min(tol, 1e-9):
            raise RuntimeError(f"Direct RWR solver residual {residual!r} exceeds tolerance {min(tol, 1e-9)}")
        return dict(zip(nodes, map(float, np.asarray(solution).ravel()))), 1
    if solver != "power":
        raise ValueError("solver must be 'power' or 'direct'")
    scores = p.copy()
    for _ in range(max_iter):
        updated = (1.0 - alpha) * p + alpha * (transition @ scores)
        if not np.all(np.isfinite(updated)):
            raise RuntimeError("Power RWR iteration produced non-finite scores")
        diff = float(np.abs(updated - scores).sum())
        scores = updated
        if diff < tol:
            return dict(zip(nodes, map(float, scores))), _ + 1
    raise RuntimeError(f"RWR did not converge within max_iter={max_iter} (tol={tol})")


def _compute_differential_rwr(
    graph: nx.Graph, target_genes: str | list[str] | tuple[str, ...],
    perturbation_type: PerturbationType = "overexpression", strength: float = 1.0,
    *, alpha: float = RWR_ALPHA, tol: float = RWR_TOL, max_iter: int = RWR_MAX_ITER,
    solver: Literal["power", "direct"] = "power",
) -> tuple[dict[str, float], int]:
    if perturbation_type not in {"inhibition", "overexpression"}:
        raise ValueError(f"Unsupported propagation perturbation type: {perturbation_type}")
    if not math.isfinite(strength) or not 0 <= strength <= 1:
        raise ValueError("strength must be finite and in [0, 1]")
    seeds = list(target_genes) if isinstance(target_genes, (list, tuple)) else [target_genes]
    if not seeds or len(set(seeds)) != len(seeds):
        raise ValueError("target_genes must contain one or more unique genes")
    signature, _nodes, _index, _transition = _prepare_rwr_operator(graph)
    baseline_key = (signature, alpha, tol, max_iter)
    baseline_result = _RWR_BASELINE_CACHE.get(baseline_key) if solver == "power" else None
    if baseline_result is None:
        baseline_result = _symmetric_rwr(graph, list(graph.nodes), alpha=alpha, tol=tol,
                                         max_iter=max_iter, solver=solver)
        if solver == "power":
            _RWR_BASELINE_CACHE[baseline_key] = baseline_result
            if len(_RWR_BASELINE_CACHE) > 64:
                _RWR_BASELINE_CACHE.pop(next(iter(_RWR_BASELINE_CACHE)))
    baseline, baseline_iterations = baseline_result
    perturbed, perturbed_iterations = _symmetric_rwr(graph, seeds, alpha=alpha, tol=tol, max_iter=max_iter, solver=solver)
    sign = -1.0 if perturbation_type == "inhibition" else 1.0
    return ({str(node): sign * strength * (perturbed[node] - baseline[node]) for node in graph},
            max(baseline_iterations, perturbed_iterations))


def compute_differential_rwr(
    graph: nx.Graph,
    target_genes: str | list[str] | tuple[str, ...],
    strength: float = 1.0,
    mode: PerturbationType = "overexpression",
    alpha: float = RWR_ALPHA,
    *, tol: float = RWR_TOL, max_iter: int = RWR_MAX_ITER,
    solver: Literal["power", "direct"] = "power",
) -> dict[str, float]:
    """Return signed perturbation-minus-uniform-baseline RWR signal shifts."""
    scores, _iterations = _compute_differential_rwr(
        graph, target_genes, mode, strength, alpha=alpha, tol=tol, max_iter=max_iter, solver=solver
    )
    return scores


def compute_combinatorial_synergy(
    graph: nx.Graph, gene_a: str, gene_b: str, *, alpha: float = RWR_ALPHA,
    tol: float = RWR_TOL, max_iter: int = RWR_MAX_ITER,
) -> dict[str, float]:
    """Return non-additive dual-gene RWR shifts relative to the uniform baseline."""
    da = compute_differential_rwr(graph, gene_a, alpha=alpha, tol=tol, max_iter=max_iter)
    db = compute_differential_rwr(graph, gene_b, alpha=alpha, tol=tol, max_iter=max_iter)
    dab = compute_differential_rwr(graph, [gene_a, gene_b], alpha=alpha, tol=tol, max_iter=max_iter)
    return {gene: dab[gene] - da[gene] - db[gene] for gene in dab}


def _validate_rwr_parameters(alpha: float, tol: float, max_iter: int) -> None:
    if not math.isfinite(alpha) or not 0 <= alpha < 1:
        raise ValueError("alpha must be finite and in [0, 1)")
    if not math.isfinite(tol) or tol <= 0:
        raise ValueError("tol must be finite and positive")
    if type(max_iter) is not int or max_iter < 1:
        raise ValueError("max_iter must be a positive integer")


def rwr(
    graph: nx.Graph,
    target_node: str,
    *,
    alpha: float = RWR_ALPHA,
    tol: float = RWR_TOL,
    max_iter: int = RWR_MAX_ITER,
) -> tuple[dict[str, float], int]:
    """Return a unit-mass personalized PageRank profile and iteration count.

    The undirected graph is interpreted as a weighted adjacency matrix using
    only the original ``weight`` confidence attribute. Dangling mass returns
    to the one-hot target restart distribution, keeping the transition process
    stochastic. Zero-weight edges are ignored.
    """
    _validate_rwr_parameters(alpha, tol, max_iter)
    if target_node not in graph:
        raise ValueError(f"Target gene not found: {target_node}")

    nodes = list(graph.nodes)
    weighted_neighbors: dict[str, list[tuple[str, float]]] = {}
    weighted_degree: dict[str, float] = {}
    for node in nodes:
        neighbors = []
        for neighbor, attributes in graph[node].items():
            weight = float(attributes.get("weight", 1.0))
            if not math.isfinite(weight) or weight < 0:
                raise ValueError(f"Invalid STRING confidence on edge {node!r}-{neighbor!r}: {weight}")
            if weight > 0:
                neighbors.append((neighbor, weight))
        weighted_neighbors[node] = neighbors
        weighted_degree[node] = sum(weight for _, weight in neighbors)

    scores = {node: float(node == target_node) for node in nodes}
    for iteration in range(1, max_iter + 1):
        dangling_mass = sum(scores[node] for node in nodes if weighted_degree[node] == 0)
        next_scores = {node: 0.0 for node in nodes}
        for node in nodes:
            degree = weighted_degree[node]
            if degree == 0:
                continue
            mass = alpha * scores[node] / degree
            for neighbor, weight in weighted_neighbors[node]:
                next_scores[neighbor] += mass * weight

        # Restart plus dangling redistribution both return mass to the target.
        next_scores[target_node] += (1.0 - alpha) + alpha * dangling_mass
        difference = sum(abs(next_scores[node] - scores[node]) for node in nodes)
        scores = next_scores
        if difference < tol:
            total = sum(scores.values())
            if total <= 0 or not math.isfinite(total):
                raise RuntimeError("RWR produced an invalid score mass")
            if not math.isclose(total, 1.0, rel_tol=1e-12, abs_tol=1e-12):
                scores = {node: value / total for node, value in scores.items()}
            return scores, iteration

    raise RuntimeError(f"RWR did not converge within max_iter={max_iter} (tol={tol})")


def compute_perturbation_propagation(
    graph: nx.Graph,
    target_node: str,
    perturbation_type: PerturbationType,
    strength: float,
    *,
    alpha: float = RWR_ALPHA,
    tol: float = RWR_TOL,
    max_iter: int = RWR_MAX_ITER,
    top_n: int = 10,
    ensemble_graphs: dict[int, nx.Graph] | None = None,
    include_stability: bool = True,
) -> dict:
    """Return signed RWR shifts, optionally including the parameter-grid stability ensemble."""
    if perturbation_type not in {"inhibition", "overexpression"}:
        raise ValueError(f"Unsupported propagation perturbation type: {perturbation_type}")
    if not math.isfinite(strength) or not 0 <= strength <= 1:
        raise ValueError("strength must be finite and in [0, 1]")
    if type(top_n) is not int or top_n < 1:
        raise ValueError("top_n must be a positive integer")

    response, iterations = _compute_differential_rwr(
        graph, target_node, perturbation_type, strength, alpha=alpha, tol=tol, max_iter=max_iter
    )
    stability: dict[str, float] = {}
    if include_stability:
        graph_by_threshold = ensemble_graphs or {800: graph, 900: graph, 950: graph}
        percentile_ranks: dict[str, list[float]] = {str(node): [] for node in graph}
        for threshold in (800, 900, 950):
            scenario_graph = graph_by_threshold.get(threshold, graph)
            for scenario_alpha in (0.70, 0.85, 0.90):
                scenario, _ = _compute_differential_rwr(
                    scenario_graph, target_node, perturbation_type, strength,
                    alpha=scenario_alpha, tol=tol, max_iter=max_iter,
                )
                common_nodes = [str(node) for node in graph if str(node) in scenario]
                values = np.asarray([abs(scenario[node]) for node in common_nodes], dtype=float)
                ranks = rankdata(values, method="average") / max(len(values), 1)
                for node, percentile in zip(common_nodes, ranks):
                    percentile_ranks[node].append(float(percentile))
        stability = {
            gene: max(0.0, min(1.0, 1.0 - float(np.std(ranks, ddof=0)))) if ranks else 0.0
            for gene, ranks in percentile_ranks.items()
        }
    ranked_nodes = sorted(
        (node for node in graph if node != target_node and abs(response[str(node)]) > 0),
        key=lambda node: (-abs(response[str(node)]), str(node)),
    )
    top_impacted = [
        {
            "gene": str(node),
            "rank": rank,
            "propagation_score": response[str(node)],
            "delta_r": response[str(node)],
            "absolute_score": abs(response[str(node)]),
            "stability_index": stability.get(str(node)),
        }
        for rank, node in enumerate(ranked_nodes[:top_n], start=1)
    ] if strength > 0 else []

    return {
        "target_gene": str(target_node),
        "perturbation_type": perturbation_type,
        "perturbation_strength": float(strength),
        "propagation_model": PROPAGATION_MODEL,
        "alpha": alpha,
        "propagation_scores": {str(node): score for node, score in response.items()},
        "delta_r": {str(node): score for node, score in response.items()},
        "stability_indices": stability,
        "top_impacted_genes": top_impacted,
        "iterations": iterations,
        "converged": True,
        "ranking_strength_invariant": True,
        "stability_parameter_grid": ({"alpha": [0.70, 0.85, 0.90], "min_confidence": [800, 900, 950]}
                                     if include_stability else {}),
        "interpretation": (
            "Target-centered topological proximity on a fixed confidence-weighted "
            "STRING association network; not an experimentally calibrated biological response."
        ),
    }
