"""Print rank correlations for candidate metrics against degree and expression."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from scipy.stats import spearmanr

METRICS = ["rwr_total_abs_delta", "impact_score", "delta_bc_total_abs",
           "rank_pct_mean", "rwr_participation_ratio_mean"]
ASSOCIATES = ["degree", "median_tpm"]


def read_rows(path: Path) -> list[dict[str, str]]:
    with Path(path).open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def _correlation(rows, metric: str, associate: str) -> tuple[int, float | None, float | None]:
    pairs = []
    for row in rows:
        try:
            pairs.append((float(row[metric]), float(row[associate])))
        except (KeyError, TypeError, ValueError):
            continue
    if len(pairs) < 2:
        return len(pairs), None, None
    stat = spearmanr([x for x, _ in pairs], [y for _, y in pairs])
    rho = float(stat.statistic)
    pvalue = float(stat.pvalue)
    return len(pairs), rho if rho == rho else None, pvalue if pvalue == pvalue else None


def print_correlations(path: Path) -> None:
    rows = read_rows(path)
    seed_rows = [r for r in rows if (r.get("is_seed") or "").strip().casefold() in {"true", "1", "yes"}
                 or (r.get("sample_stratum") or "").strip().casefold() == "seed"]
    degree_rows = [r for r in rows if (r.get("is_top_degree") or "").strip().casefold() in {"true", "1", "yes"}
                   or (r.get("sample_stratum") or "").strip().casefold() == "top_degree"]
    random_rows = [r for r in rows if (r.get("sample_stratum") or "").strip().casefold() == "random_fill"]
    groups = [("all_rows", rows)]
    groups.extend((name, subset) for name, subset in (
        ("seeds", seed_rows), ("top_degree", degree_rows), ("random_fill_only", random_rows)
    ) if subset)
    print(f"Spearman correlations for {path} (n={len(rows)}; overlapping strata where flagged)")
    print("stratum\tmetric\tassociate\tn\trho\tp_value")
    for name, subset in groups:
        for metric in METRICS:
            for associate in ASSOCIATES:
                n, rho, pvalue = _correlation(subset, metric, associate)
                rho_text = "NA" if rho is None else f"{rho:+.5f}"
                p_text = "NA" if pvalue is None else f"{pvalue:.5g}"
                print(f"{name}\t{metric}\t{associate}\t{n}\t{rho_text}\t{p_text}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    print_correlations(args.csv)


if __name__ == "__main__":
    main()
