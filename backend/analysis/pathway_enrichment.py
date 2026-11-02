"""Local Reactome GMT over-representation analysis for GenX gene sets."""
from __future__ import annotations

import os
from pathlib import Path

from scipy.stats import hypergeom

DEFAULT_GMT_PATH = Path(__file__).parents[1] / "data" / "pathways" / "ReactomePathways.gmt"
_CACHE: dict[tuple[str, int, int], list[tuple[str, str, set[str]]]] = {}


def load_reactome_gmt(path: Path | None = None) -> list[tuple[str, str, set[str]]]:
    source = Path(path or os.environ.get("REACTOME_GMT_PATH", DEFAULT_GMT_PATH))
    if not source.exists():
        raise FileNotFoundError(f"Reactome GMT file is missing: {source}")
    stat = source.stat()
    key = (str(source.resolve()), stat.st_mtime_ns, stat.st_size)
    if key in _CACHE:
        return _CACHE[key]
    pathways: list[tuple[str, str, set[str]]] = []
    with source.open(encoding="utf-8-sig") as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 4:
                continue
            name, stable_id, *members = fields
            genes = {symbol.strip().upper() for symbol in members if symbol.strip()}
            if genes:
                pathways.append((name, stable_id, genes))
    if not pathways:
        raise ValueError(f"Reactome GMT file contains no usable gene sets: {source}")
    _CACHE.clear()
    _CACHE[key] = pathways
    return pathways


def _adjust_bh(p_values: list[float]) -> list[float]:
    order = sorted(range(len(p_values)), key=p_values.__getitem__)
    adjusted = [1.0] * len(p_values)
    running = 1.0
    total = len(p_values)
    for rank_index in range(total - 1, -1, -1):
        original_index = order[rank_index]
        rank = rank_index + 1
        running = min(running, p_values[original_index] * total / rank)
        adjusted[original_index] = min(1.0, running)
    return adjusted


def enrich_pathways(
    genes: list[str], universe_genes: set[str], *, path: Path | None = None,
    minimum_overlap: int = 2, maximum_results: int = 25,
) -> list[dict[str, object]]:
    """Rank Reactome sets by hypergeometric over-representation and BH q-value."""
    universe = {gene.upper() for gene in universe_genes}
    query = {gene.upper() for gene in genes} & universe
    if not query:
        return []
    tested: list[dict[str, object]] = []
    for name, stable_id, members in load_reactome_gmt(path):
        pathway = members & universe
        overlap = query & pathway
        if len(pathway) < minimum_overlap or len(overlap) < minimum_overlap:
            continue
        p_value = float(hypergeom.sf(len(overlap) - 1, len(universe), len(pathway), len(query)))
        tested.append({
            "pathway": name,
            "reactome_id": stable_id,
            "overlap_count": len(overlap),
            "pathway_size": len(pathway),
            "query_size": len(query),
            "p_value": p_value,
            "overlapping_genes": sorted(overlap),
        })
    q_values = _adjust_bh([float(row["p_value"]) for row in tested])
    for row, q_value in zip(tested, q_values):
        row["q_value"] = q_value
    tested.sort(key=lambda row: (float(row["q_value"]), float(row["p_value"]), str(row["pathway"])))
    return tested[:maximum_results]
