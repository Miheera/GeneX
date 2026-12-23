#!/usr/bin/env python3
"""Plot cohort-wise DepMap Spearman estimates from the frozen JSON artifact."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "validation/results/multi_cohort_depmap_metrics.json"
OUTPUT = ROOT / "validation/figures/depmap_topology_vs_tissue_rwr"

LABELS = {
    "degree_centrality": "Degree centrality",
    "betweenness_centrality": "Betweenness centrality",
    "global_efficiency_collapse_abs_pct": "Efficiency collapse |ΔE%|",
    "unweighted_rwr_differential_flux": "Unweighted RWR flux",
    "tissue_weighted_rwr_differential_flux": "Tissue-weighted RWR flux",
}
COLORS = {
    "degree_centrality": "#2563eb",
    "betweenness_centrality": "#7c3aed",
    "global_efficiency_collapse_abs_pct": "#059669",
    "unweighted_rwr_differential_flux": "#d97706",
    "tissue_weighted_rwr_differential_flux": "#dc2626",
}


def main() -> None:
    data = json.loads(INPUT.read_text(encoding="utf-8"))
    cohorts = data["cohorts"]
    order = list(cohorts)
    metrics = list(LABELS)
    fig, axes = plt.subplots(1, len(order), figsize=(17, 5.6), sharey=True)
    for ax, cancer in zip(axes, order):
        cohort = cohorts[cancer]
        by_metric = {row["metric"]: row for row in cohort["metrics"]}
        for y, metric in enumerate(metrics):
            row = by_metric[metric]
            rho = row["spearman_rho"]
            low = row["bootstrap_ci_lower"]
            high = row["bootstrap_ci_upper"]
            color = COLORS[metric]
            ax.errorbar(rho, y, xerr=[[rho - low], [high - rho]], fmt="o", color=color,
                        ecolor=color, capsize=2.5, markersize=5, linewidth=1.1)
            star = "*" if row["fdr_q_value"] < 0.05 else ""
            ax.annotate(f"{rho:+.4f}{star}", (rho, y), xytext=(5, 0), textcoords="offset points",
                        va="center", ha="left", fontsize=7.5, color="#263247",
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.35, "alpha": 0.9})
        ax.axvline(0, color="#64748b", linestyle="--", linewidth=0.8)
        ax.set_title(f"{cancer.title()}\n{cohort['represented_model_count']} models · N={cohort['target_count']}", fontsize=10)
        ax.set_xlim(-0.16, 0.34)
        ax.set_ylim(len(metrics) - 0.5, -0.5)
        ax.set_xlabel("Spearman ρ")
        ax.grid(axis="x", color="#e2e8f0", linewidth=0.7)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(len(metrics)), [LABELS[key] for key in metrics])
    fig.suptitle("DepMap Public 26Q1: network metrics vs. negative median Chronos", fontsize=13, y=0.98)
    fig.text(0.5, 0.015, "Points are Spearman correlations; bars are 95% target-bootstrap CIs (10,000 replicates). * BH q < 0.05 within cohort.",
             ha="center", fontsize=8.5, color="#475569")
    fig.tight_layout(rect=(0, 0.06, 1, 0.93), w_pad=1.3)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT.with_suffix(".png"), dpi=300, bbox_inches="tight")
    svg_path = OUTPUT.with_suffix(".svg")
    fig.savefig(svg_path, bbox_inches="tight")
    svg_path.write_text("\n".join(line.rstrip() for line in svg_path.read_text(encoding="utf-8").splitlines()) + "\n", encoding="utf-8")
    fig.savefig(OUTPUT.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
