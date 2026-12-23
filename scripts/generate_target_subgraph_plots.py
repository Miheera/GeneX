"""Render first/second-order target neighborhood dossiers for each cohort."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

from backend.graph_loader import build_tissue_weighted_graph


COHORTS = {
    "breast": ("backend/data/processed/expanded_nodes_t900.csv", "backend/data/processed/expanded_graph_t900.csv", "backend/data/processed/tcga_expression_scores.csv"),
    "colorectal": ("backend/data/cancers/colorectal/expanded_nodes_t900.csv", "backend/data/cancers/colorectal/expanded_graph_t900.csv", "backend/data/cancers/colorectal/tcga_expression_scores.csv"),
    "lung": ("backend/data/cancers/lung/expanded_nodes_t900.csv", "backend/data/cancers/lung/expanded_graph_t900.csv", "backend/data/cancers/lung/tcga_expression_scores.csv"),
    "ovary": ("backend/data/cancers/ovary/expanded_nodes_t900.csv", "backend/data/cancers/ovary/expanded_graph_t900.csv", "backend/data/cancers/ovary/tcga_expression_scores.csv"),
    "melanoma": ("backend/data/cancers/skcm/expanded_nodes_t900.csv", "backend/data/cancers/skcm/expanded_graph_t900.csv", "backend/data/cancers/skcm/tcga_expression_scores.csv"),
}
DRIVERS = ["BRCA1", "TP53", "BRAF", "PIK3CA"]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=Path("artifacts/subnetwork_dossiers"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for cohort, paths in COHORTS.items():
        if not all(Path(p).exists() for p in paths):
            continue
        graph = build_tissue_weighted_graph(*paths, cancer=cohort)
        centrality = nx.betweenness_centrality(graph, normalized=True, weight="path_weight")
        for driver in DRIVERS:
            if driver not in graph:
                continue
            first = set(nx.single_source_shortest_path_length(graph, driver, cutoff=2))
            subgraph = graph.subgraph(first).copy()
            if subgraph.number_of_nodes() > 180:
                # Keep the driver and strongest tissue-weighted neighbors for readable dossiers.
                ranked = sorted((n for n in subgraph if n != driver), key=lambda n: subgraph.degree(n, weight="weight"), reverse=True)
                subgraph = subgraph.subgraph([driver] + ranked[:179]).copy()
            pos = nx.spring_layout(subgraph, seed=20260929, weight="weight", iterations=80)
            node_values = np.asarray([centrality.get(n, 0.0) for n in subgraph], float)
            sizes = 45 + 950 * (node_values / node_values.max() if node_values.max() > 0 else 0.02)
            edge_values = np.asarray([float(d.get("tissue_weight", d.get("weight", 0.1))) for _, _, d in subgraph.edges(data=True)], float)
            widths = 0.35 + 2.2 * (edge_values / edge_values.max() if len(edge_values) and edge_values.max() > 0 else 0.2)
            fig, ax = plt.subplots(figsize=(8, 7))
            nx.draw_networkx_edges(subgraph, pos, ax=ax, edge_color=edge_values if len(edge_values) else "#999999", edge_cmap=plt.cm.viridis, width=widths, alpha=0.6)
            nx.draw_networkx_nodes(subgraph, pos, ax=ax, node_size=sizes, node_color=node_values, cmap="magma", edgecolors="white", linewidths=0.35)
            labels = {driver: driver}
            labels.update({n: n for n in subgraph if n != driver and centrality.get(n, 0) >= np.quantile(node_values, 0.9)})
            nx.draw_networkx_labels(subgraph, pos, labels=labels, ax=ax, font_size=7)
            ax.set_title(f"{cohort.title()} {driver}: first/second-order interactome neighborhood", fontsize=11, fontweight="bold")
            ax.text(0.01, 0.01, "Node area ∝ betweenness; edge color/width ∝ tissue conductance", transform=ax.transAxes, fontsize=8)
            ax.axis("off")
            fig.tight_layout()
            fig.savefig(args.output_dir / f"{cohort}_{driver}_subnetwork.png", dpi=300, bbox_inches="tight")
            plt.close(fig)
    print(args.output_dir)


if __name__ == "__main__":
    main()
