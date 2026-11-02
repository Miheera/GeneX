#!/usr/bin/env python3
"""Compare frozen GenX efficiency impact and tissue-weighted RWR with DepMap.

This exploratory comparison uses the existing frozen DepMap Public 26Q1
target-level table (one row per eligible mapped gene) and the current
tissue-weighted graph. The RWR predictor is each gene's L1 differential-flux
magnitude under unit-strength inhibition; it is not an experimentally
calibrated response. Results are written beside the existing validation data.
"""
from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

import networkx as nx
import numpy as np
from scipy import sparse, stats
from scipy.sparse.csgraph import shortest_path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "backend"))
import graph_loader  # noqa: E402

DEFAULT_TARGETS = ROOT / "validation" / "depmap_validation_target_table.csv"
DEFAULT_OUTPUT = ROOT / "validation" / "results" / "depmap_tissue_rwr_comparison.csv"
DEFAULT_POINTS_OUTPUT = ROOT / "validation" / "results" / "depmap_tissue_rwr_points.csv"
ALPHA = 0.85
TOL = 1e-10
MAX_ITER = 1000
BOOTSTRAP_RESAMPLES = 1000
SCOPE_FRAMING = (
    "GenX is an Interactive Exploratory Network Analysis & Computational Hypothesis "
    "Generation Workbench. Its outputs prioritize candidate target combinations for "
    "downstream wet-lab validation, rather than serving as clinical diagnostic predictors."
)


def _build_transition(graph: nx.Graph) -> tuple[list[str], sparse.csr_matrix]:
    nodes = list(graph.nodes)
    index = {node: i for i, node in enumerate(nodes)}
    rows: list[int] = []
    cols: list[int] = []
    values: list[float] = []
    degree = np.zeros(len(nodes), dtype=float)
    for a, b, attrs in graph.edges(data=True):
        weight = float(attrs.get("tissue_weight", attrs.get("weight", 1.0)))
        if not np.isfinite(weight) or weight < 0:
            raise ValueError(f"Invalid tissue conductance for {a!r}-{b!r}: {weight}")
        if weight == 0:
            continue
        i, j = index[a], index[b]
        rows.append(i); cols.append(j); values.append(weight); degree[i] += weight
        if i != j:
            rows.append(j); cols.append(i); values.append(weight); degree[j] += weight
    inv_sqrt = np.zeros_like(degree)
    nonzero = degree > 0
    inv_sqrt[nonzero] = 1.0 / np.sqrt(degree[nonzero])
    adjacency = sparse.csr_matrix((values, (rows, cols)), shape=(len(nodes), len(nodes)))
    transition = sparse.diags(inv_sqrt) @ adjacency @ sparse.diags(inv_sqrt)
    return nodes, transition.tocsr()


def _diffuse(transition: sparse.csr_matrix, restart: np.ndarray) -> np.ndarray:
    score = restart.copy()
    for _ in range(MAX_ITER):
        updated = (1.0 - ALPHA) * restart + ALPHA * (transition @ score)
        if np.abs(updated - score).sum() < TOL:
            return np.asarray(updated).ravel()
        score = np.asarray(updated).ravel()
    raise RuntimeError(f"RWR did not converge within {MAX_ITER} iterations")


def tissue_rwr_flux(graph: nx.Graph, genes: list[str]) -> dict[str, float]:
    """Calculate L1 |Δr| once per target, reusing the graph transition/base."""
    nodes, transition = _build_transition(graph)
    index = {gene: i for i, gene in enumerate(nodes)}
    missing = sorted(set(genes) - set(index))
    if missing:
        raise ValueError(f"DepMap target genes absent from the graph (first: {missing[:5]})")
    baseline_restart = np.full(len(nodes), 1.0 / len(nodes), dtype=float)
    baseline = _diffuse(transition, baseline_restart)
    flux: dict[str, float] = {}
    for gene in genes:
        restart = np.zeros(len(nodes), dtype=float)
        restart[index[gene]] = 1.0
        perturbed = _diffuse(transition, restart)
        # Inhibition reverses the signed vector, but its L1 magnitude is
        # invariant and serves as a single target-level predictor.
        flux[gene] = float(np.abs(perturbed - baseline).sum())
    return flux


def unweighted_efficiency_drop(graph: nx.Graph, genes: list[str], *, sample_size: int = 100,
                               seed: int = 42) -> dict[str, float]:
    """Sampled-source ΔE% with unit edge lengths (no STRING or expression weights)."""
    nodes = list(graph.nodes)
    index = {node: i for i, node in enumerate(nodes)}
    rows: list[int] = []
    cols: list[int] = []
    for a, b in graph.edges:
        i, j = index[a], index[b]
        rows.append(i); cols.append(j)
        if i != j:
            rows.append(j); cols.append(i)
    adjacency = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(nodes), len(nodes)))
    source_nodes = random.Random(seed).sample(sorted(nodes), min(sample_size, len(nodes)))
    source_indices = np.asarray([index[node] for node in source_nodes], dtype=int)
    baseline_distances = shortest_path(adjacency, directed=False, unweighted=True, indices=source_indices)
    baseline_inverse = np.divide(1.0, baseline_distances,
                                 out=np.zeros_like(baseline_distances),
                                 where=np.isfinite(baseline_distances) & (baseline_distances > 0))
    baseline_efficiency = float(baseline_inverse.sum() / (len(source_nodes) * (len(nodes) - 1)))
    impacts: dict[str, float] = {}
    for gene in genes:
        removed_index = index[gene]
        keep = np.ones(len(nodes), dtype=bool)
        keep[removed_index] = False
        remaining = adjacency[keep][:, keep].tocsr()
        remaining_nodes = [node for node in nodes if node != gene]
        remaining_index = {node: i for i, node in enumerate(remaining_nodes)}
        remaining_sources = [node for node in source_nodes if node != gene]
        if not remaining_sources:
            impacts[gene] = 0.0
            continue
        rows_after = np.asarray([remaining_index[node] for node in remaining_sources], dtype=int)
        distances = shortest_path(remaining, directed=False, unweighted=True, indices=rows_after)
        inverse = np.divide(1.0, distances, out=np.zeros_like(distances),
                            where=np.isfinite(distances) & (distances > 0))
        efficiency = float(inverse.sum() / (len(remaining_sources) * (len(remaining_nodes) - 1)))
        impacts[gene] = abs((efficiency - baseline_efficiency) / baseline_efficiency * 100.0) if baseline_efficiency else 0.0
    return impacts


def _spearman_ci(x: np.ndarray, y: np.ndarray, *, bootstrap: int, seed: int) -> tuple[float, float, float, float, float]:
    observed = stats.spearmanr(x, y)
    if not np.isfinite(observed.statistic) or not np.isfinite(observed.pvalue):
        raise ValueError("Spearman correlation is undefined for these inputs")
    rng = np.random.default_rng(seed)
    n = len(x)
    estimates: list[float] = []
    for _ in range(bootstrap):
        sample = rng.integers(0, n, size=n)
        estimate = stats.spearmanr(x[sample], y[sample]).statistic
        if np.isfinite(estimate):
            estimates.append(float(estimate))
    if not estimates:
        raise RuntimeError("No valid bootstrap replicates")
    lower, upper = np.percentile(estimates, [2.5, 97.5])
    return float(observed.statistic), float(observed.pvalue), float(lower), float(upper), float(len(estimates))


def _bh_fdr(p_values: list[float]) -> list[float]:
    """Benjamini-Hochberg adjusted p-values in original input order."""
    count = len(p_values)
    order = np.argsort(p_values)
    adjusted = np.empty(count, dtype=float)
    running = 1.0
    for rank_index in range(count - 1, -1, -1):
        original_index = int(order[rank_index])
        rank = rank_index + 1
        running = min(running, float(p_values[original_index]) * count / rank)
        adjusted[original_index] = running
    return adjusted.tolist()


def run(targets_path: Path = DEFAULT_TARGETS, output_path: Path = DEFAULT_OUTPUT,
        bootstrap: int = BOOTSTRAP_RESAMPLES, seed: int = 20261019,
        points_path: Path = DEFAULT_POINTS_OUTPUT,
        ccle_expression_path: Path | None = None) -> list[dict[str, object]]:
    if bootstrap < 100:
        raise ValueError("Use at least 100 bootstrap replicates")
    with targets_path.open(newline="", encoding="utf-8-sig") as source:
        records = list(csv.DictReader(source))
    required = {"genx_gene", "genx_absolute_knockout_impact_unrounded", "dependency_score_negative_median_chronos"}
    if not records or not required.issubset(records[0]):
        raise ValueError(f"Target table must contain columns: {sorted(required)}")
    valid = []
    for row in records:
        try:
            gene = row["genx_gene"].strip()
            efficiency = float(row["genx_absolute_knockout_impact_unrounded"])
            dependency = float(row["dependency_score_negative_median_chronos"])
        except (KeyError, TypeError, ValueError):
            continue
        if gene and np.isfinite(efficiency) and np.isfinite(dependency):
            valid.append({"gene": gene, "efficiency": efficiency, "dependency": dependency})
    graph = graph_loader.load_graph()
    rwr_flux = tissue_rwr_flux(graph, [row["gene"] for row in valid])
    unweighted_drops = unweighted_efficiency_drop(graph, [row["gene"] for row in valid])
    outcome = np.asarray([row["dependency"] for row in valid], dtype=float)
    predictors = {
        "unweighted_topological_efficiency_drop": np.asarray([unweighted_drops[row["gene"]] for row in valid], dtype=float),
        "tissue_weighted_rwr_l1_flux": np.asarray([rwr_flux[row["gene"]] for row in valid], dtype=float),
        "frozen_inverse_STRING_efficiency_drop": np.asarray([row["efficiency"] for row in valid], dtype=float),
    }
    if ccle_expression_path is not None:
        if not ccle_expression_path.exists():
            raise FileNotFoundError(f"CCLE expression profile not found: {ccle_expression_path}")
        ccle_graph = graph_loader.build_tissue_weighted_graph(
            graph_loader.DEFAULT_NODES_CSV_PATH,
            graph_loader.DEFAULT_GRAPH_CSV_PATH,
            ccle_expression_path,
            weighting_mode="geometric",
            min_confidence=900,
        )
        ccle_flux = tissue_rwr_flux(ccle_graph, [row["gene"] for row in valid])
        predictors["ccle_expression_tissue_weighted_rwr_l1_flux"] = np.asarray(
            [ccle_flux[row["gene"]] for row in valid], dtype=float
        )
    results: list[dict[str, object]] = []
    for offset, (name, predictor) in enumerate(predictors.items()):
        rho, p_value, low, high, n_valid = _spearman_ci(
            predictor, outcome, bootstrap=bootstrap, seed=seed + offset
        )
        results.append({"predictor": name, "N": len(valid), "spearman_rho": rho,
                        "two_sided_p_value": p_value, "bootstrap_ci_lower": low,
                        "bootstrap_ci_upper": high, "bootstrap_valid_replicates": int(n_valid),
                        "bootstrap_replicates_requested": bootstrap})
    q_values = _bh_fdr([float(row["two_sided_p_value"]) for row in results])
    for row, q_value in zip(results, q_values):
        row["fdr_q_value"] = q_value
        row["fdr_significant_q_lt_0_05"] = q_value < 0.05
        row["fdr_method"] = "Benjamini-Hochberg"
        row["fdr_family_size"] = len(results)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as dest:
        writer = csv.DictWriter(dest, fieldnames=list(results[0]))
        writer.writeheader(); writer.writerows(results)
    point_rows = [{
        "gene": row["gene"],
        "unweighted_topological_efficiency_drop_pct": unweighted_drops[row["gene"]],
        "tissue_weighted_rwr_l1_flux": rwr_flux[row["gene"]],
        "dependency_score_negative_median_chronos": row["dependency"],
    } for row in valid]
    points_path.parent.mkdir(parents=True, exist_ok=True)
    with points_path.open("w", newline="", encoding="utf-8") as dest:
        writer = csv.DictWriter(dest, fieldnames=list(point_rows[0]))
        writer.writeheader(); writer.writerows(point_rows)
    print(f"DepMap cohort: frozen Public 26Q1; 50 represented breast models; N={len(valid)} genes")
    print("Cohort mapping: exact HGNC approved symbol (then exact unique alias/previous symbol) -> Entrez ID -> exact unique DepMap SYMBOL (Entrez ID); see validation/audit/depmap_genx_gene_mapping.csv and frozen_depmap_validation_cohort.csv")
    print(f"Scope: {SCOPE_FRAMING}")
    print(f"Graph: {graph.number_of_nodes()} nodes, {graph.number_of_edges()} edges; tissue weighting={graph.graph.get('weighting_mode', 'unknown')}")
    for result in results:
        print(f"{result['predictor']}: rho={result['spearman_rho']:+.6f}, "
              f"two-sided p={result['two_sided_p_value']:.6g}, "
              f"95% bootstrap CI=[{result['bootstrap_ci_lower']:+.6f}, {result['bootstrap_ci_upper']:+.6f}], "
              f"BH q={result['fdr_q_value']:.6g}")
    if ccle_expression_path is None:
        print("CCLE expression comparison: unavailable (no CCLE expression CSV supplied); pass --ccle-expression to run it")
    print(f"Results saved to {output_path}")
    print(f"Per-gene scatter data saved to {points_path}")
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=Path, default=DEFAULT_TARGETS)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--points-output", type=Path, default=DEFAULT_POINTS_OUTPUT)
    parser.add_argument("--bootstrap", type=int, default=BOOTSTRAP_RESAMPLES)
    parser.add_argument("--seed", type=int, default=20261019)
    parser.add_argument("--ccle-expression", type=Path, default=None,
                        help="Optional gene_symbol, TPM/expression CCLE breast profile CSV")
    args = parser.parse_args()
    run(args.targets, args.output, args.bootstrap, args.seed, args.points_output, args.ccle_expression)


if __name__ == "__main__":
    main()
