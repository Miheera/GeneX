#!/usr/bin/env python3
"""Deterministic sensitivity sweep for GenX network ranking stability.

Uses the checked-in STRING v12 links restricted to the current cleaned node
universe. Rank R² is Spearman rank correlation squared against the declared
900/.85/TCGA-minmax arithmetic-weighting reference ranking; it is a stability
statistic, not model fit or predictive validity.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import random
import sys
from pathlib import Path

import networkx as nx
import numpy as np
from scipy import sparse, stats
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import factorized

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "backend"))
import graph_loader  # noqa: E402

THRESHOLDS = (800, 850, 900, 950)
ALPHAS = (0.70, 0.85, 0.90)
SOURCE_SIZES = (50, 100, 200, "All")
NORMALIZATIONS = ("minmax", "log2_tpm", "rank")
OUTPUT = ROOT / "validation" / "results" / "sensitivity_metrics.csv"
RAW = ROOT / "backend" / "data" / "raw" / "string"
NODES = ROOT / "backend" / "data" / "processed" / "expanded_nodes_t900.csv"
EXPRESSION = ROOT / "backend" / "data" / "processed" / "tcga_expression_scores.csv"
TARGETS = ROOT / "validation" / "depmap_validation_target_table.csv"


def _read_raw_edges(node_set: set[str]) -> list[tuple[str, str, int]]:
    info_path = RAW / "9606.protein.info.v12.0.txt.gz"
    links_path = RAW / "9606.protein.links.v12.0.txt.gz"
    if not info_path.exists() or not links_path.exists():
        raise FileNotFoundError("STRING v12 info/links gzip files are required for threshold reconstruction")
    id_to_gene: dict[str, str] = {}
    with gzip.open(info_path, "rt", encoding="utf-8") as source:
        next(source, None)
        for line in source:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[1] in node_set:
                id_to_gene[fields[0]] = fields[1]
    scores_by_pair: dict[tuple[str, str], int] = {}
    with gzip.open(links_path, "rt", encoding="utf-8") as source:
        next(source, None)
        for line in source:
            a_id, b_id, score = line.split()
            a, b = id_to_gene.get(a_id), id_to_gene.get(b_id)
            if a and b and a != b:
                pair = tuple(sorted((a, b)))
                scores_by_pair[pair] = max(scores_by_pair.get(pair, -1), int(score))
    return [(a, b, score) for (a, b), score in sorted(scores_by_pair.items())]


def _graph(nodes: list[str], raw_edges: list[tuple[str, str, int]], threshold: int,
           normalization: str) -> nx.Graph:
    graph = nx.Graph()
    graph.add_nodes_from(nodes)
    expression_values = graph_loader._read_expression(EXPRESSION, normalization)
    for a, b, score in raw_edges:
        if score < threshold:
            continue
        expr_a = expression_values[a]
        expr_b = expression_values[b]
        weight = (score / 1000.0) * ((expr_a + expr_b) / 2.0)
        graph.add_edge(a, b, weight=weight, tissue_weight=weight,
                       path_weight=1.0 / weight)
    graph.graph["weighting_mode"] = "arithmetic"
    graph.graph["expression_normalization"] = normalization
    return graph


def _rwr_flux(graph: nx.Graph, genes: list[str], alpha: float) -> dict[str, float]:
    nodes = list(graph)
    index = {node: i for i, node in enumerate(nodes)}
    rows, cols, vals = [], [], []
    degree = np.zeros(len(nodes), dtype=float)
    for a, b, attrs in graph.edges(data=True):
        i, j = index[a], index[b]
        weight = float(attrs["weight"])
        rows.append(i); cols.append(j); vals.append(weight); degree[i] += weight
        rows.append(j); cols.append(i); vals.append(weight); degree[j] += weight
    inv_sqrt = np.zeros_like(degree)
    inv_sqrt[degree > 0] = 1.0 / np.sqrt(degree[degree > 0])
    adjacency = sparse.csr_matrix((vals, (rows, cols)), shape=(len(nodes), len(nodes)))
    transition = sparse.diags(inv_sqrt) @ adjacency @ sparse.diags(inv_sqrt)
    solve = factorized((sparse.eye(len(nodes), format="csc") - alpha * transition.tocsc()).tocsc())
    baseline_seed = np.full(len(nodes), 1.0 / len(nodes))
    baseline = np.asarray(solve((1.0 - alpha) * baseline_seed)).ravel()
    output = {}
    for gene in genes:
        seed = np.zeros(len(nodes)); seed[index[gene]] = 1.0
        score = np.asarray(solve((1.0 - alpha) * seed)).ravel()
        output[gene] = float(np.abs(score - baseline).sum())
    return output


def _efficiency_impact(graph: nx.Graph, genes: list[str], sources: list[str]) -> dict[str, float]:
    nodes = list(graph)
    index = {node: i for i, node in enumerate(nodes)}
    adjacency = sparse.csr_matrix(nx.to_scipy_sparse_array(
        graph, nodelist=nodes, weight="path_weight", format="csr", dtype=float
    ))
    adjacency.indices = adjacency.indices.astype(np.int32, copy=False)
    adjacency.indptr = adjacency.indptr.astype(np.int32, copy=False)
    source_indices = np.asarray([index[source] for source in sources if source in index], dtype=np.int32)
    n = len(nodes)
    baseline_distances = shortest_path(adjacency, directed=False, indices=source_indices)
    baseline_inverse = np.divide(1.0, baseline_distances, out=np.zeros_like(baseline_distances),
                                 where=np.isfinite(baseline_distances) & (baseline_distances > 0))
    baseline = float(baseline_inverse.sum() / (len(source_indices) * max(n - 1, 1))) if len(source_indices) else 0.0
    impacts = {}
    for gene in genes:
        removed = index.get(gene)
        if removed is None:
            impacts[gene] = 0.0
            continue
        keep = np.ones(n, dtype=bool)
        keep[removed] = False
        reduced = adjacency[keep][:, keep].tocsr()
        remaining_sources = source_indices[source_indices != removed]
        remaining_sources = remaining_sources - (remaining_sources > removed)
        denominator_after = len(remaining_sources) * max(n - 2, 1)
        if len(remaining_sources):
            distances = shortest_path(reduced, directed=False, indices=remaining_sources)
            inverse = np.divide(1.0, distances, out=np.zeros_like(distances),
                                where=np.isfinite(distances) & (distances > 0))
            efficiency = float(inverse.sum() / denominator_after)
        else:
            efficiency = 0.0
        impacts[gene] = abs((efficiency - baseline) / baseline * 100.0) if baseline else 0.0
    return impacts


def _rank_r2(reference: dict[str, float], candidate: dict[str, float]) -> float:
    keys = sorted(set(reference) & set(candidate))
    if len(keys) < 3:
        return float("nan")
    rho = stats.spearmanr([reference[k] for k in keys], [candidate[k] for k in keys]).statistic
    return float(rho * rho)


def run(output: Path = OUTPUT, target_count: int = 50, seed: int = 20261019) -> list[dict[str, object]]:
    with NODES.open(newline="", encoding="utf-8-sig") as source:
        nodes = [row["gene_symbol"] for row in csv.DictReader(source)]
    node_set = set(nodes)
    raw_edges = _read_raw_edges(node_set)
    print(f"STRING raw interactions mapped to fixed node universe: {len(nodes)} nodes, {len(raw_edges)} candidate links", flush=True)
    with TARGETS.open(newline="", encoding="utf-8-sig") as source:
        target_genes = sorted({row["genx_gene"] for row in csv.DictReader(source) if row.get("genx_gene") in node_set})
    rng = random.Random(seed)
    targets = sorted(rng.sample(target_genes, min(target_count, len(target_genes))))
    print(f"Computing sensitivity metrics for deterministic target sample of {len(targets)} genes", flush=True)
    cohort_nodes = sorted(node_set)
    source_sets = {
        size: (cohort_nodes if size == "All" else sorted(rng.sample(cohort_nodes, min(int(size), len(cohort_nodes)))))
        for size in SOURCE_SIZES
    }

    reference_graph = _graph(nodes, raw_edges, 900, "minmax")
    reference_rwr = _rwr_flux(reference_graph, targets, 0.85)
    rows: list[dict[str, object]] = []
    efficiency_metrics: dict[tuple[int, str], dict[str, float]] = {}
    for threshold in THRESHOLDS:
        print(f"Sensitivity threshold {threshold}: constructing RWR and efficiency rankings", flush=True)
        for normalization in NORMALIZATIONS:
            graph = _graph(nodes, raw_edges, threshold, normalization)
            for alpha in ALPHAS:
                rwr = _rwr_flux(graph, targets, alpha)
                rows.append({"analysis": "rwr_rank_stability", "threshold": threshold,
                             "alpha": alpha, "source_k": "NA", "normalization": normalization,
                             "n_targets": len(targets), "rank_r2_vs_reference": _rank_r2(reference_rwr, rwr),
                             "reference": "STRING 900; alpha .85; TCGA minmax; arithmetic weighting",
                             "status": "ok"})
        efficiency_by_size = {}
        for size, sources in source_sets.items():
            graph = _graph(nodes, raw_edges, threshold, "minmax")
            impacts = _efficiency_impact(graph, targets, sources)
            efficiency_by_size[size] = impacts
            efficiency_metrics[(threshold, str(size))] = impacts
        full = efficiency_by_size["All"]
        for size in SOURCE_SIZES:
            rows.append({"analysis": "efficiency_rank_stability", "threshold": threshold,
                         "alpha": "NA", "source_k": size, "normalization": "minmax",
                         "n_targets": len(targets), "rank_r2_vs_reference": "pending",
                         "reference": "STRING 900; source_k All; TCGA minmax; arithmetic weighting",
                         "status": "computed"})
    efficiency_reference = efficiency_metrics[(900, "All")]
    for row in rows:
        if row["analysis"] == "efficiency_rank_stability":
            row["rank_r2_vs_reference"] = _rank_r2(
                efficiency_reference,
                efficiency_metrics[(int(row["threshold"]), str(row["source_k"]))],
            )

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    print(f"STRING raw interactions mapped to fixed node universe: {len(nodes)} nodes, {len(raw_edges)} candidate links")
    print(f"Deterministic target sample: {len(targets)}; report: {output}")
    for analysis in ("rwr_rank_stability", "efficiency_rank_stability"):
        subset = [row for row in rows if row["analysis"] == analysis]
        values = [float(row["rank_r2_vs_reference"]) for row in subset if row["rank_r2_vs_reference"] != "NA"]
        print(f"{analysis}: {len(subset)} settings; rank R² min={min(values):.4f}, max={max(values):.4f}; R²>0.85 settings={sum(value > 0.85 for value in values)}/{len(values)}")
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--target-count", type=int, default=50)
    parser.add_argument("--seed", type=int, default=20261019)
    args = parser.parse_args()
    run(args.output, args.target_count, args.seed)


if __name__ == "__main__":
    main()
