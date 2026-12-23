"""Generate the publication Figure 5.1 five-cohort DepMap comparison."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


METRICS = [
    ("degree_centrality", "Degree centrality"),
    ("betweenness_centrality", "Betweenness centrality"),
    ("global_efficiency_collapse_abs_pct", r"Efficiency collapse $|\Delta E\%|$"),
    ("unweighted_rwr_differential_flux", r"Unweighted RWR flux $\Delta r_0$"),
    ("tissue_weighted_rwr_differential_flux", r"Tissue-weighted RWR flux $\Delta r$"),
]
COHORT_ORDER = ["breast", "colorectal", "lung", "ovary", "melanoma"]
COHORT_LABELS = {"breast": "Breast", "colorectal": "Colorectal", "lung": "Lung", "ovary": "Ovary", "melanoma": "Melanoma"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", type=Path, default=Path("validation/results/multi_cohort_depmap_metrics.csv"))
    parser.add_argument("--output", type=Path, default=Path("workspace/scratch/fig_5_1_depmap_validation.png"))
    args = parser.parse_args()
    frame = pd.read_csv(args.csv)
    frame = frame[frame["cancer"].isin(COHORT_ORDER)].copy()
    frame["cohort"] = pd.Categorical(frame["cancer"], COHORT_ORDER, ordered=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 5, figsize=(17, 4.8), sharey=True, constrained_layout=True)
    colors = ["#386cb0", "#f0027f", "#bf5b17", "#1b9e77", "#666666"]
    for ax, (metric, label) in zip(axes, METRICS):
        rows = frame[frame["metric"] == metric].sort_values("cohort")
        x = np.arange(len(rows))
        rho = rows["spearman_rho"].to_numpy(float)
        lower = rows["bootstrap_ci_lower"].to_numpy(float)
        upper = rows["bootstrap_ci_upper"].to_numpy(float)
        errors = np.vstack([rho - lower, upper - rho])
        ax.bar(x, rho, yerr=errors, capsize=3, color=colors, edgecolor="black", linewidth=0.45, error_kw={"elinewidth": 0.8})
        ax.axhline(0, color="black", linewidth=0.7)
        ax.set_title(label, fontsize=9)
        ax.set_xticks(x, [COHORT_LABELS[c] for c in rows["cancer"]], rotation=45, ha="right", fontsize=8)
        ax.grid(axis="y", linestyle=":", alpha=0.35)
        ax.set_ylim(-0.24, 0.30)
        for i, q in enumerate(rows["fdr_q_value"]):
            if float(q) < 0.05:
                ax.text(i, max(upper[i] + 0.012, 0.02), "*", ha="center", fontsize=10, fontweight="bold")
    axes[0].set_ylabel(r"Spearman rank correlation $\rho_s$", fontsize=10)
    fig.suptitle("Retrospective DepMap Public 26Q1 validation across five TCGA cohorts", fontsize=13, fontweight="bold")
    fig.text(0.5, -0.02, r"Bars show $\rho_s$; whiskers are 95% target-bootstrap CIs (B = 10,000, seed = 20260929). * BH q < 0.05.", ha="center", fontsize=9)
    fig.savefig(args.output, dpi=300, bbox_inches="tight")
    out_dir = Path("workspace/out")
    out_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(args.output, out_dir / args.output.name)
    # Also honor the absolute paths used by the manuscript build environment when available.
    absolute = Path("/workspace/scratch")
    if absolute.exists():
        absolute.mkdir(parents=True, exist_ok=True)
        shutil.copy2(args.output, absolute / args.output.name)
        Path("/workspace/out").mkdir(parents=True, exist_ok=True)
        shutil.copy2(args.output, Path("/workspace/out") / args.output.name)
    print(args.output)


if __name__ == "__main__":
    main()
