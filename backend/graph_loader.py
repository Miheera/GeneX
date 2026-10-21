"""Load STRING interactions and expression-contextualized tissue conductances."""

from __future__ import annotations

import csv
import gzip
import json
import logging
import math
import os
from pathlib import Path

import networkx as nx

logger = logging.getLogger(__name__)
G: nx.Graph = nx.Graph()

_DATA_DIR = Path(__file__).parent / "data"
_CANCER_CONFIG_DIR = _DATA_DIR / "cancers"
DEFAULT_GRAPH_CSV_PATH = _DATA_DIR / "processed" / "expanded_graph_t900.csv"
DEFAULT_NODES_CSV_PATH = _DATA_DIR / "processed" / "expanded_nodes_t900.csv"
DEFAULT_EXPRESSION_CSV_PATH = _DATA_DIR / "processed" / "tcga_expression_scores.csv"
DEFAULT_SEED_CONFIG_PATH = _DATA_DIR / "seed_genes.json"
DEFAULT_WEIGHTING_MODE = os.environ.get("TISSUE_WEIGHTING_MODE", "geometric").strip().lower()
EXPRESSION_COVERAGE_MODE = os.environ.get("GENX_EXPRESSION_COVERAGE", "imputed").strip().lower()
KNN_EXPRESSION_K = max(1, int(os.environ.get("GENX_EXPRESSION_K", "5")))
_THRESHOLD_GRAPH_CACHE: dict[tuple[str, int, str], nx.Graph] = {}
_COVERAGE_GRAPH_CACHE: dict[tuple[str, str], nx.Graph] = {}


def _contextualize_expression(graph: nx.Graph, observed: dict[str, float], weighting_mode: str,
                              k: int = KNN_EXPRESSION_K) -> None:
    """Attach observed/KNN-imputed expression and recalculate edge conductances.

    Missing genes are imputed from their k nearest observed-expression nodes by
    inverse path-cost weighted mean. STRING topology and inverse tissue costs
    define neighborhood distance; unreachable genes use the observed median.
    """
    if k < 1:
        raise ValueError("KNN expression k must be positive")
    if not observed:
        raise ValueError("Cannot impute expression without observed gene values")
    missing = [node for node in graph if node not in observed]
    fallback = float(sorted(observed.values())[len(observed) // 2])
    expression = dict(observed)
    for node in missing:
        distances = nx.single_source_dijkstra_path_length(
            graph, node, weight=lambda _a, _b, attrs: 1.0 / max(float(attrs.get("string_weight", attrs.get("weight", 1.0))), 1e-12)
        )
        candidates = sorted(
            ((distance, neighbor) for neighbor, distance in distances.items()
             if neighbor in observed and neighbor != node),
            key=lambda item: (item[0], str(item[1])),
        )[:k]
        if candidates:
            weights = [1.0 / max(distance, 1e-12) for distance, _ in candidates]
            expression[node] = sum(observed[gene] * weight for weight, (_, gene) in zip(weights, candidates)) / sum(weights)
        else:
            expression[node] = fallback

    for node in graph:
        source = "observed" if node in observed else "imputed_knn"
        graph.nodes[node].update(
            expression=expression[node], expression_source=source,
            id=node, label=node, degree=graph.degree(node), disease_score=None,
        )
    for a, b, attrs in graph.edges(data=True):
        expr_a, expr_b = expression[a], expression[b]
        expression_factor = (
            (expr_a + expr_b) / 2.0 if weighting_mode == "arithmetic"
            else math.sqrt(expr_a * expr_b) if weighting_mode == "geometric"
            else expr_a * expr_b
        )
        weight = float(attrs["string_weight"]) * expression_factor
        attrs.update(expression_a=expr_a, expression_b=expr_b,
                     expression_mean=expression_factor, tissue_weight=weight,
                     weight=weight, path_weight=1.0 / weight)


def select_expression_subgraph(graph: nx.Graph, mode: str | None = None) -> nx.Graph:
    """Select complete KNN-imputed or observed-expression-only graph nodes."""
    selected_mode = (mode or EXPRESSION_COVERAGE_MODE).strip().lower()
    if selected_mode not in {"observed", "imputed"}:
        raise ValueError("expression coverage mode must be 'observed' or 'imputed'")
    if selected_mode == "observed":
        nodes = [node for node, attrs in graph.nodes(data=True)
                 if attrs.get("expression_source", "observed") == "observed"]
        result = graph.subgraph(nodes).copy()
    else:
        result = graph.copy()
    result.graph.update(graph.graph)
    result.graph["expression_coverage_mode"] = selected_mode
    result.graph["expression_node_count"] = result.number_of_nodes()
    result.graph["expression_observed_count"] = sum(
        attrs.get("expression_source") == "observed" for _, attrs in result.nodes(data=True)
    )
    result.graph["expression_imputed_count"] = sum(
        attrs.get("expression_source") == "imputed_knn" for _, attrs in result.nodes(data=True)
    )
    return result


def load_cancer_config(cancer: str = "breast") -> dict[str, object]:
    if not cancer or any(not (char.isalnum() or char in "-_") for char in cancer):
        raise ValueError("cancer must be a simple name containing letters, digits, '-' or '_'")
    config_path = _CANCER_CONFIG_DIR / f"{cancer.lower()}.json"
    if not config_path.exists() and cancer.lower() == "breast":
        config_path = DEFAULT_SEED_CONFIG_PATH
    with config_path.open(encoding="utf-8") as source:
        config = json.load(source)
    seeds = config.get("seed_genes")
    if not isinstance(seeds, list) or not all(isinstance(gene, str) and gene for gene in seeds):
        raise ValueError(f"Invalid seed gene configuration: {config_path}")
    return config


def load_seed_config(cancer: str = "breast") -> dict[str, object]:
    """Compatibility name for cancer-scoped seed/config loading."""
    return load_cancer_config(cancer)


def _read_expression(path: str | Path, normalization: str = "minmax") -> dict[str, float]:
    """Read per-gene expression and map selected transforms into [0.01, 1]."""
    values: dict[str, float] = {}
    with Path(path).open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames or "gene_symbol" not in reader.fieldnames:
            raise ValueError("Expression CSV must contain a gene_symbol column")
        value_column = next((c for c in ("tpm", "TPM", "median_expression", "expression") if c in reader.fieldnames), None)
        if value_column is None:
            raise ValueError("Expression CSV must contain TPM or expression values")
        for row in reader:
            gene = (row.get("gene_symbol") or "").strip()
            try:
                value = float(row[value_column])
            except (TypeError, ValueError):
                continue
            if gene and value >= 0:
                values[gene] = value
    if not values:
        return {}
    if normalization not in {"minmax", "log2_tpm", "rank"}:
        raise ValueError("normalization must be 'minmax', 'log2_tpm', or 'rank'")
    if normalization == "log2_tpm":
        values = {gene: math.log2(1.0 + value) for gene, value in values.items()}
    elif normalization == "rank":
        ordered = sorted(values, key=lambda gene: (values[gene], gene))
        ranked: dict[str, float] = {}
        start = 0
        while start < len(ordered):
            end = start + 1
            while end < len(ordered) and values[ordered[end]] == values[ordered[start]]:
                end += 1
            midrank = ((start + 1) + end) / 2.0
            for gene in ordered[start:end]:
                ranked[gene] = midrank
            start = end
        values = ranked
    low, high = min(values.values()), max(values.values())
    if high == low:
        return {gene: 1.0 for gene in values}
    return {gene: 0.01 + 0.99 * (value - low) / (high - low) for gene, value in values.items()}


def build_tissue_weighted_graph(
    nodes_csv: str | Path,
    edges_csv: str | Path,
    expression_csv: str | Path,
    weighting_mode: str = "geometric",
    min_confidence: int = 900,
    expression_normalization: str = "minmax",
) -> nx.Graph:
    """Build a tissue-contextualized STRING graph.

    ``arithmetic``, ``geometric``, and ``mass_action`` modes apply expression
    means to the normalized STRING confidence. The original confidence remains
    available as ``string_weight``; ``weight`` and ``tissue_weight`` are the
    conductance used by propagation and ``path_weight`` is its inverse cost.
    """
    weighting_mode = weighting_mode.strip().lower()
    if weighting_mode not in {"arithmetic", "geometric", "mass_action"}:
        raise ValueError("weighting_mode must be 'arithmetic', 'geometric', or 'mass_action'")
    if type(min_confidence) is not int or not 0 <= min_confidence <= 1000:
        raise ValueError("min_confidence must be an integer in [0, 1000]")
    expression = _read_expression(expression_csv, expression_normalization)
    graph = nx.Graph()
    with Path(nodes_csv).open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames or "gene_symbol" not in reader.fieldnames:
            raise ValueError("Graph nodes CSV must contain a gene_symbol column")
        graph.add_nodes_from((row.get("gene_symbol") or "").strip() for row in reader if (row.get("gene_symbol") or "").strip())
    node_universe = set(graph.nodes)
    with Path(edges_csv).open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        required = {"gene1", "gene2", "confidence_score"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("Graph edges CSV must contain gene1, gene2, and confidence_score columns")
        for row in reader:
            a, b = (row.get("gene1") or "").strip(), (row.get("gene2") or "").strip()
            if not a or not b or a not in node_universe or b not in node_universe:
                continue
            confidence = float(row["confidence_score"])
            if confidence < min_confidence:
                continue
            baseline = confidence / 1000.0
            graph.add_edge(a, b, weight=baseline, string_weight=baseline,
                           confidence_score=int(confidence))
    _contextualize_expression(graph, expression, weighting_mode)
    primary_seeds = set(load_seed_config()["seed_genes"])
    for node in graph:
        graph.nodes[node]["is_seed"] = node in primary_seeds
    graph.graph["path_cost_model"] = "inverse_tissue_weight"
    graph.graph["min_confidence"] = min_confidence
    graph.graph["weighting_mode"] = weighting_mode
    graph.graph["expression_normalization"] = expression_normalization
    graph.graph["expression_observed_count"] = sum(data["expression_source"] == "observed" for _, data in graph.nodes(data=True))
    graph.graph["expression_imputed_count"] = sum(data["expression_source"] == "imputed_knn" for _, data in graph.nodes(data=True))
    return graph


def build_tissue_weighted_graph_from_string(
    nodes_csv: str | Path,
    links_gz: str | Path,
    protein_info_gz: str | Path,
    expression_csv: str | Path,
    weighting_mode: str = "geometric",
    min_confidence: int = 900,
    expression_normalization: str = "minmax",
) -> nx.Graph:
    """Rebuild the fixed gene universe directly from STRING v12 gzip files.

    The processed nodes artifact fixes the deterministic gene universe. Only
    raw STRING links whose mapped endpoints are both in that universe are
    retained. Duplicate symbol pairs keep their maximum combined score.
    """
    weighting_mode = weighting_mode.strip().lower()
    if weighting_mode not in {"arithmetic", "geometric", "mass_action"}:
        raise ValueError("weighting_mode must be 'arithmetic', 'geometric', or 'mass_action'")
    if type(min_confidence) is not int or not 0 <= min_confidence <= 1000:
        raise ValueError("min_confidence must be an integer in [0, 1000]")

    seed_config = load_seed_config()
    with Path(nodes_csv).open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames or "gene_symbol" not in reader.fieldnames:
            raise ValueError("Graph nodes CSV must contain a gene_symbol column")
        gene_order = list(dict.fromkeys(
            row["gene_symbol"].strip() for row in reader if row.get("gene_symbol", "").strip()
        ))
    genes = set(gene_order)
    protein_to_gene: dict[str, str] = {}
    with gzip.open(protein_info_gz, "rt", encoding="utf-8") as source:
        next(source, None)
        for line in source:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[1] in genes and not fields[1].startswith("ENSP"):
                protein_to_gene[fields[0]] = fields[1]

    graph = nx.Graph()
    graph.add_nodes_from(gene_order)

    max_scores: dict[tuple[str, str], int] = {}
    with gzip.open(links_gz, "rt", encoding="utf-8") as source:
        next(source, None)
        for line in source:
            fields = line.split()
            if len(fields) != 3:
                continue
            gene_a, gene_b = protein_to_gene.get(fields[0]), protein_to_gene.get(fields[1])
            if not gene_a or not gene_b or gene_a == gene_b:
                continue
            pair = tuple(sorted((gene_a, gene_b)))
            score = int(fields[2])
            if score >= min_confidence and score > max_scores.get(pair, -1):
                max_scores[pair] = score

    expression = _read_expression(expression_csv, expression_normalization)
    for (gene_a, gene_b), confidence in sorted(max_scores.items()):
        baseline = confidence / 1000.0
        graph.add_edge(gene_a, gene_b, weight=baseline, string_weight=baseline,
                       confidence_score=confidence)
    _contextualize_expression(graph, expression, weighting_mode)
    primary_seeds = set(seed_config["seed_genes"])
    for node in graph:
        graph.nodes[node]["is_seed"] = node in primary_seeds
    graph.graph.update({
        "path_cost_model": "inverse_tissue_weight", "weighting_mode": weighting_mode,
        "expression_normalization": expression_normalization,
        "min_confidence": min_confidence, "string_version": "12.0",
        "data_source": "raw_STRING_v12_links", "seed_genes": seed_config["seed_genes"],
        "node_universe_source": str(nodes_csv),
        "expression_observed_count": sum(data["expression_source"] == "observed" for _, data in graph.nodes(data=True)),
        "expression_imputed_count": sum(data["expression_source"] == "imputed_knn" for _, data in graph.nodes(data=True)),
    })
    return graph


def _load_graph_for_mode(coverage_mode: str, cancer: str = "breast") -> nx.Graph:
    seed_config = load_cancer_config(cancer)
    repo_root = Path(__file__).resolve().parents[1]
    def configured_path(env_name: str, key: str, fallback: Path) -> Path:
        path = Path(os.environ.get(env_name, seed_config.get(key, fallback)))
        return path if path.is_absolute() else repo_root / path
    edges_path = configured_path("GRAPH_CSV_PATH", "edges_csv", DEFAULT_GRAPH_CSV_PATH)
    nodes_path = configured_path("GRAPH_NODES_CSV_PATH", "nodes_csv", DEFAULT_NODES_CSV_PATH)
    expression_path = configured_path("GRAPH_EXPRESSION_CSV_PATH", "expression_csv", DEFAULT_EXPRESSION_CSV_PATH)
    if coverage_mode not in {"observed", "imputed"}:
        raise ValueError("GENX_EXPRESSION_COVERAGE must be 'observed' or 'imputed'")
    raw_dir = _DATA_DIR / "raw" / "string"
    raw_links = configured_path("STRING_LINKS_PATH", "string_links_gz", raw_dir / "9606.protein.links.v12.0.txt.gz")
    raw_info = configured_path("STRING_INFO_PATH", "string_protein_info_gz", raw_dir / "9606.protein.info.v12.0.txt.gz")
    if os.environ.get("GRAPH_REBUILD_FROM_RAW", "0").strip().casefold() in {"1", "true", "yes"}:
        if not (raw_links.exists() and raw_info.exists() and nodes_path.exists() and expression_path.exists()):
            raise FileNotFoundError("Raw graph rebuild requires STRING info/links, nodes, and expression inputs")
        logger.info("Rebuilding the graph from raw STRING v12 files at confidence >= %s", seed_config.get("min_confidence_score", 900))
        rebuilt = build_tissue_weighted_graph_from_string(
            nodes_path, raw_links, raw_info, expression_path,
            weighting_mode=DEFAULT_WEIGHTING_MODE,
            min_confidence=int(seed_config.get("min_confidence_score", 900)),
        )
        result = select_expression_subgraph(rebuilt, coverage_mode)
        result.graph["cancer"] = cancer
        return result
    if expression_path.exists():
        logger.info("Loading tissue-weighted graph from %s", edges_path)
        loaded = build_tissue_weighted_graph(
            nodes_path, edges_path, expression_path, weighting_mode=DEFAULT_WEIGHTING_MODE,
            min_confidence=int(seed_config.get("min_confidence_score", 900)),
        )
        result = select_expression_subgraph(loaded, coverage_mode)
        result.graph["cancer"] = cancer
        seeds = set(seed_config["seed_genes"])
        for node in result:
            result.nodes[node]["is_seed"] = node in seeds
        return result
    logger.warning("Expression profile not found at %s; loading STRING-only weights", expression_path)
    graph = nx.Graph()
    with edges_path.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            a, b = row["gene1"].strip(), row["gene2"].strip()
            confidence = float(row["confidence_score"])
            if a and b and confidence >= int(seed_config.get("min_confidence_score", 900)):
                weight = confidence / 1000.0
                graph.add_edge(a, b, weight=weight, string_weight=weight, tissue_weight=weight, path_weight=1.0 / weight)
    if nodes_path.exists():
        with nodes_path.open(newline="", encoding="utf-8") as source:
            graph.add_nodes_from(row["gene_symbol"].strip() for row in csv.DictReader(source) if row.get("gene_symbol", "").strip())
    primary_seeds = set(seed_config["seed_genes"])
    for node in graph:
        graph.nodes[node].update(id=node, label=node, degree=graph.degree(node),
                                 disease_score=None, is_seed=node in primary_seeds)
    graph.graph["path_cost_model"] = "inverse_string_weight"
    graph.graph["min_confidence"] = int(seed_config.get("min_confidence_score", 900))
    for node in graph:
        graph.nodes[node].update(expression_source="unavailable", expression=None,
                                 id=node, label=node, degree=graph.degree(node),
                                 disease_score=None, is_seed=node in primary_seeds)
    graph.graph["expression_coverage_mode"] = coverage_mode
    graph.graph["cancer"] = cancer
    return graph


def load_graph(coverage_mode: str | None = None, cancer: str = "breast") -> nx.Graph:
    """Load/cache the graph for one expression coverage mode.

    The environment setting remains the default, while callers may request
    either coverage explicitly. Each selected graph is cached independently.
    """
    mode = (coverage_mode or os.environ.get("GENX_EXPRESSION_COVERAGE", EXPRESSION_COVERAGE_MODE)).strip().lower()
    if mode not in {"observed", "imputed"}:
        raise ValueError("expression coverage mode must be 'observed' or 'imputed'")
    key = (cancer.lower(), mode)
    if key not in _COVERAGE_GRAPH_CACHE:
        _COVERAGE_GRAPH_CACHE[key] = _load_graph_for_mode(mode, cancer.lower())
    return _COVERAGE_GRAPH_CACHE[key]


def get_graph_for_coverage(coverage_mode: str | None = None, cancer: str = "breast") -> nx.Graph:
    """Return the cached graph selected by request mode or environment default."""
    return load_graph(coverage_mode, cancer)


def get_graph_at_threshold(min_confidence: int, base_graph: nx.Graph | None = None) -> nx.Graph:
    """Return a cached expression-weighted graph at the requested STRING cutoff.

    The bundled t700 edge file supports the ensemble thresholds 800, 900, and
    950 while the default API graph remains the frozen t900 node universe.
    """
    if type(min_confidence) is not int or not 0 <= min_confidence <= 1000:
        raise ValueError("min_confidence must be an integer in [0, 1000]")
    base = base_graph if base_graph is not None else G
    if min_confidence == int(base.graph.get("min_confidence", -1)):
        return base
    mode = str(base.graph.get("expression_coverage_mode", EXPRESSION_COVERAGE_MODE))
    cancer = str(base.graph.get("cancer", "breast"))
    key = (cancer, min_confidence, mode)
    if key not in _THRESHOLD_GRAPH_CACHE:
        threshold_edges = _DATA_DIR / "processed" / "expanded_graph_t700.csv"
        if not threshold_edges.exists():
            raise FileNotFoundError(f"Parameter ensemble requires {threshold_edges}")
        config = load_cancer_config(cancer)
        root = Path(__file__).resolve().parents[1]
        def cfg_path(name: str, fallback: Path) -> Path:
            path = Path(config.get(name, fallback))
            return path if path.is_absolute() else root / path
        graph = build_tissue_weighted_graph(
            cfg_path("nodes_csv", DEFAULT_NODES_CSV_PATH), cfg_path("threshold_edges_csv", threshold_edges), cfg_path("expression_csv", DEFAULT_EXPRESSION_CSV_PATH),
            weighting_mode=DEFAULT_WEIGHTING_MODE, min_confidence=min_confidence,
        )
        selected = select_expression_subgraph(graph, mode)
        selected.graph["cancer"] = cancer
        _THRESHOLD_GRAPH_CACHE[key] = selected
    return _THRESHOLD_GRAPH_CACHE[key]


def init_graph() -> None:
    global G
    G = load_graph()
