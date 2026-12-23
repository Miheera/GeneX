#!/usr/bin/env python3
"""Paired target-bootstrap contrast: tissue-weighted minus unweighted RWR rho."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "validation/results/multi_cohort_depmap_metrics.json"
OUTPUT = ROOT / "validation/results/depmap_paired_rwr_difference.csv"
BOOTSTRAP_B = 10_000
BOOTSTRAP_SEED = 20260929
BATCH_SIZE = 512


def paired_bootstrap(points: list[dict]) -> tuple[float, float, float, int]:
    unweighted = np.asarray([p["unweighted_rwr_differential_flux"] for p in points], dtype=float)
    tissue = np.asarray([p["tissue_weighted_rwr_differential_flux"] for p in points], dtype=float)
    outcome = np.asarray([p["dependency"] for p in points], dtype=float)
    rho_unweighted = float(spearmanr(unweighted, outcome).statistic)
    rho_tissue = float(spearmanr(tissue, outcome).statistic)
    observed_delta = rho_tissue - rho_unweighted

    rng = np.random.default_rng(BOOTSTRAP_SEED)
    deltas: list[np.ndarray] = []
    n = len(points)
    for start in range(0, BOOTSTRAP_B, BATCH_SIZE):
        count = min(BATCH_SIZE, BOOTSTRAP_B - start)
        indices = rng.integers(0, n, size=(count, n))
        rank_y = rankdata(outcome[indices], axis=1)
        rank_y -= rank_y.mean(axis=1, keepdims=True)
        rank_u = rankdata(unweighted[indices], axis=1)
        rank_u -= rank_u.mean(axis=1, keepdims=True)
        rank_t = rankdata(tissue[indices], axis=1)
        rank_t -= rank_t.mean(axis=1, keepdims=True)
        norm_y = np.sqrt((rank_y * rank_y).sum(axis=1))
        norm_u = np.sqrt((rank_u * rank_u).sum(axis=1))
        norm_t = np.sqrt((rank_t * rank_t).sum(axis=1))
        denom_u = norm_u * norm_y
        denom_t = norm_t * norm_y
        rho_u = np.divide((rank_u * rank_y).sum(axis=1), denom_u,
                          out=np.full(count, np.nan), where=denom_u > 0)
        rho_t = np.divide((rank_t * rank_y).sum(axis=1), denom_t,
                          out=np.full(count, np.nan), where=denom_t > 0)
        paired = rho_t - rho_u
        deltas.append(paired[np.isfinite(paired)])

    valid = np.concatenate(deltas)
    lower, upper = np.quantile(valid, [0.025, 0.975])
    return observed_delta, float(lower), float(upper), int(valid.size)


def main() -> None:
    document = json.loads(SOURCE.read_text(encoding="utf-8"))
    rows = []
    for cancer in ("breast", "ovary"):
        cohort = document["cohorts"][cancer]
        delta, lower, upper, valid = paired_bootstrap(cohort["points"])
        rows.append({
            "cancer": cancer,
            "lineage": cohort["lineage"],
            "target_count": cohort["target_count"],
            "observed_delta_rho_tissue_minus_unweighted": delta,
            "bootstrap_ci_lower": lower,
            "bootstrap_ci_upper": upper,
            "bootstrap_replicates_valid": valid,
            "bootstrap_seed": BOOTSTRAP_SEED,
            "ci_excludes_zero": lower > 0 or upper < 0,
        })

    with OUTPUT.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(f"{row['lineage']}: delta rho={row['observed_delta_rho_tissue_minus_unweighted']:+.6f}; "
              f"95% paired bootstrap CI [{row['bootstrap_ci_lower']:+.6f}, "
              f"{row['bootstrap_ci_upper']:+.6f}]; excludes zero={row['ci_excludes_zero']}")
    print(f"Saved {OUTPUT}")


if __name__ == "__main__":
    main()
