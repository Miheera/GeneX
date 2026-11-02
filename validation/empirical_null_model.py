"""Degree-preserving network nulls and empirical per-gene RWR p-values.

The Maslov--Sneppen rewiring retains each node's degree. Edge conductances are
permuted across rewired edges, so this null tests topology beyond degree while
preserving the observed conductance distribution. It is computationally
expensive at B=1,000; invoke explicitly from the command line.
"""
from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

import networkx as nx

BACKEND = Path(__file__).resolve().parents[1] / "backend"
if str(BACKEND) not in sys.path:
    sys.path.insert(0, str(BACKEND))

from graph_loader import load_graph  # noqa: E402
from propagation import compute_differential_rwr  # noqa: E402


def degree_preserving_rewire(graph: nx.Graph, *, seed: int, swaps_per_edge: int = 1) -> nx.Graph:
    """Return a simple undirected graph randomized by Maslov--Sneppen swaps."""
    if graph.is_directed() or graph.is_multigraph():
        raise ValueError("Null rewiring expects a simple undirected graph")
    if swaps_per_edge < 1:
        raise ValueError("swaps_per_edge must be at least 1")
    result = graph.copy()
    edges = list(result.edges(data=True))
    if len(edges) < 2:
        raise ValueError("At least two edges are required for degree-preserving rewiring")
    weights = [dict(attrs) for _, _, attrs in edges]
    requested_swaps = max(1, swaps_per_edge * len(edges))
    nx.double_edge_swap(result, nswap=requested_swaps,
                        max_tries=max(100, requested_swaps * 50), seed=seed)
    rewired_edges = list(result.edges())
    rng = random.Random(seed)
    rng.shuffle(weights)
    for (u, v), attributes in zip(rewired_edges, weights):
        result[u][v].update(attributes)
    if dict(graph.degree()) != dict(result.degree()):
        raise RuntimeError("Degree sequence changed during null rewiring")
    return result


def empirical_rwr_p_values(
    graph: nx.Graph,
    target_gene: str,
    *,
    mode: str = "inhibition",
    strength: float = 1.0,
    alpha: float = 0.85,
    n_null: int = 1000,
    swaps_per_edge: int = 1,
    seed: int = 20261021,
) -> tuple[dict[str, float], dict[str, float]]:
    """Return observed signed Δr and two-sided empirical null p-values per gene."""
    if n_null < 1:
        raise ValueError("n_null must be positive")
    observed = compute_differential_rwr(graph, target_gene, strength=strength,
                                        mode=mode, alpha=alpha)
    exceedances = {gene: 0 for gene in observed}
    completed = 0
    for replicate in range(n_null):
        randomized = degree_preserving_rewire(
            graph, seed=seed + replicate, swaps_per_edge=swaps_per_edge
        )
        null_scores = compute_differential_rwr(
            randomized, target_gene, strength=strength, mode=mode, alpha=alpha
        )
        completed += 1
        for gene, score in observed.items():
            if abs(null_scores[gene]) >= abs(score):
                exceedances[gene] += 1
    p_values = {gene: (1 + exceedances[gene]) / (1 + completed) for gene in observed}
    return observed, p_values


def write_empirical_null_csv(path: Path, observed: dict[str, float], p_values: dict[str, float], *,
                             target_gene: str, n_null: int, seed: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(["target_gene", "gene", "delta_r", "empirical_p_value", "null_replicates", "seed"])
        for gene in sorted(observed):
            writer.writerow([target_gene, gene, f"{observed[gene]:.12g}",
                             f"{p_values[gene]:.12g}", n_null, seed])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", required=True, help="Target gene symbol in the loaded graph")
    parser.add_argument("--mode", choices=("inhibition", "overexpression"), default="inhibition")
    parser.add_argument("--strength", type=float, default=1.0)
    parser.add_argument("--alpha", type=float, default=0.85)
    parser.add_argument("--n-null", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20261021)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "results" / "rwr_empirical_null.csv")
    args = parser.parse_args()
    graph = load_graph()
    observed, p_values = empirical_rwr_p_values(graph, args.target, mode=args.mode,
        strength=args.strength, alpha=args.alpha, n_null=args.n_null, seed=args.seed)
    write_empirical_null_csv(args.output, observed, p_values, target_gene=args.target,
                             n_null=args.n_null, seed=args.seed)
    print(f"Saved empirical degree-preserving RWR null results for {args.target} to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
