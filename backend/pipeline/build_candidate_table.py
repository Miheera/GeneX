"""Build checkpointed knockout/RWR candidates; derive CSVs without rerunning RWR.

Example: python backend/pipeline/build_candidate_table.py --coverage imputed --sample 60 --resume
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
import math
import os
import random
import sys
import threading
from statistics import mean, pstdev
import time
from pathlib import Path

if __package__ in {None, ""}:
    sys.path.insert(0, str(Path(__file__).parents[1]))

import graph_loader
import perturbation
from analysis.open_targets import _annotation_record, _annotations
from propagation import compute_differential_rwr
from pipeline.derive_candidate_table import derive_candidate_table

BACKEND_DIR = Path(__file__).parents[1]
DATA_DIR = BACKEND_DIR / "data"
OUTPUT_DIR = DATA_DIR / "analysis_outputs"
RWR_THRESHOLDS = (800, 900, 950)
RWR_ALPHAS = (0.70, 0.85, 0.90)
FORMAT_VERSION = 4
SAMPLE_SEED = 42
_CANDIDATE_CACHE_WRITE_LOCK = threading.RLock()


def _read_median_tpm(path: Path) -> dict[str, float]:
    result: dict[str, float] = {}
    if not path.exists():
        return result
    with path.open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        col = next((key for key in ("median_expression", "median_tpm", "tpm", "TPM")
                    if reader.fieldnames and key in reader.fieldnames), None)
        if not col or not reader.fieldnames or "gene_symbol" not in reader.fieldnames:
            return result
        for row in reader:
            try:
                value = float(row[col])
            except (TypeError, ValueError):
                continue
            gene = (row.get("gene_symbol") or "").strip().upper()
            if gene and value >= 0:
                result[gene] = value
    return result


def _select_genes(graph, sample: int | None) -> tuple[list[str], set[str]]:
    all_genes = set(map(str, graph.nodes))
    if sample is None:
        return sorted(all_genes), set()
    if sample < 1 or sample > len(all_genes):
        raise ValueError(f"sample must be between 1 and {len(all_genes)}")
    seed_cfg = graph_loader.load_seed_config()
    seeds = [g for g in seed_cfg.get("seed_genes", []) if g in all_genes]
    top_degree = [g for g, _ in sorted(graph.degree, key=lambda pair: (-pair[1], str(pair[0])))[:20]]
    imputed_knn = ({gene for gene, data in graph.nodes(data=True)
                    if data.get("expression_source") == "imputed_knn"}
                   if graph.graph.get("expression_coverage_mode") == "imputed" else set())
    mandatory = set(seeds) | set(top_degree) | imputed_knn
    if sample < len(mandatory):
        raise ValueError(f"sample must be at least {len(mandatory)} to include all seeds, top-degree, and imputed genes")
    fill = sorted(all_genes - mandatory)
    random.Random(SAMPLE_SEED).shuffle(fill)
    random_fill = set(fill[:sample - len(mandatory)])
    return sorted(mandatory | random_fill), random_fill


def _cell_summary(delta: dict[str, float], target: str, node_count: int,
                  *, include_top50: bool) -> dict[str, object]:
    values = [(gene, abs(float(value))) for gene, value in delta.items() if gene != target]
    max_nonself = max((value for _, value in values), default=0.0)
    squares = sum(value * value for _, value in values)
    fourth = sum(value ** 4 for _, value in values)
    participation = (squares * squares / fourth) if fourth else 0.0
    result: dict[str, object] = {
        "node_count": node_count,
        "total_abs_with_self": sum(abs(float(v)) for v in delta.values()) / max(node_count, 1),
        "total_abs_without_self": sum(value for _, value in values) / max(node_count, 1),
        "self_abs_delta": abs(float(delta.get(target, 0.0))) / max(node_count, 1),
        "shift_count_1e-6": sum(value >= 1e-6 for _, value in values),
        "shift_count_1e-4": sum(value >= 1e-4 for _, value in values),
        "shift_count_1pct": sum(value >= 0.01 * max_nonself for _, value in values) if max_nonself else 0,
        "shift_count_5pct": sum(value >= 0.05 * max_nonself for _, value in values) if max_nonself else 0,
        "shift_count_10pct": sum(value >= 0.10 * max_nonself for _, value in values) if max_nonself else 0,
        "participation_ratio": participation,
    }
    if include_top50:
        result["top50_signed_response_genes"] = [
            {"gene": gene, "delta_r": float(delta[gene])}
            for gene in sorted((g for g in delta if g != target),
                               key=lambda g: (-abs(float(delta[g])), str(g)))[:50]
        ]
    return result


def build_candidate_table(coverage: str, *, graph=None, output_path: Path | None = None,
                          expression_path: Path = graph_loader.DEFAULT_EXPRESSION_CSV_PATH,
                          dgidb_path: Path = DATA_DIR / "processed" / "dgidb_gene_annotations.csv",
                          limit: int | None = None, sample: int | None = None,
                          workers: int = 1, resume: bool = False,
                          genes_override: list[str] | None = None,
                          cancer: str = "breast") -> list[dict[str, object]]:
    cancer = cancer.strip().lower()
    if coverage not in {"observed", "imputed"}:
        raise ValueError("coverage must be 'observed' or 'imputed'")
    if limit is not None and sample is not None:
        raise ValueError("--limit and --sample are mutually exclusive")
    if limit is not None and limit < 1 or sample is not None and sample < 1:
        raise ValueError("limit/sample must be positive")
    if workers < 1:
        raise ValueError("workers must be positive")
    graph = graph if graph is not None else graph_loader.get_graph_for_coverage(coverage, cancer)
    if graph.graph.get("expression_coverage_mode") != coverage:
        graph = graph_loader.select_expression_subgraph(graph, coverage)
    genes, random_fill_set = _select_genes(graph, sample)
    if genes_override is not None:
        genes = sorted(set(genes_override) & set(graph.nodes))
    if limit is not None:
        genes = genes[:limit]
    seed_set = set(graph_loader.load_seed_config(cancer).get("seed_genes", [])) & set(genes)
    top_degree_set = {str(g) for g, _ in sorted(graph.degree,
                      key=lambda pair: (-pair[1], str(pair[0])))[:20]} & set(genes)
    if sample is None:
        random_fill_set = set(genes) - seed_set - top_degree_set

    # Expensive graph-wide baselines and threshold graphs are computed once.
    perturbation.precompute_baseline(graph)
    threshold_graphs = {c: graph_loader.get_graph_at_threshold(c, graph) for c in RWR_THRESHOLDS}
    config = graph_loader.load_cancer_config(cancer)
    configured_dgidb = Path(config.get("dgidb_csv", dgidb_path))
    if not configured_dgidb.is_absolute():
        configured_dgidb = Path(__file__).resolve().parents[2] / configured_dgidb
    annotations = _annotations(configured_dgidb)
    expression_path = Path(config.get("expression_csv", expression_path))
    if not expression_path.is_absolute():
        expression_path = Path(__file__).resolve().parents[2] / expression_path
    median_tpm = _read_median_tpm(expression_path)
    if output_path is None:
        suffix = f"_sample{sample}" if sample else f"_limit{limit}" if limit else ""
        output_path = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}{suffix}_pool.csv"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    checkpoint_path = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}.jsonl"
    completed: dict[str, dict[str, object]] = {}
    if resume and checkpoint_path.exists():
        with checkpoint_path.open(encoding="utf-8") as cp:
            for line in cp:
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if (rec.get("format_version") == FORMAT_VERSION and rec.get("coverage") == coverage
                    and rec.get("cancer", "breast") == cancer
                    and rec.get("sample_n") == sample and rec.get("sample_seed") == SAMPLE_SEED
                    and rec.get("gene_symbol") in genes and len(rec.get("per_cell", [])) == 9):
                    completed[rec["gene_symbol"]] = rec
    else:
        checkpoint_path.write_text("", encoding="utf-8")

    def calculate(gene: str) -> tuple[str, dict[str, object], float]:
        started = time.perf_counter()
        ko = perturbation.run_perturbation(graph, gene, "knockout", 1.0)
        bc_base, bc_pert = ko["bc_baseline"], ko["bc_perturbed"]
        delta_bc = sum(abs(float(bc_pert.get(other, 0.0)) - float(bc_base.get(other, 0.0)))
                       for other in bc_base if other != gene)
        cells = []
        for confidence in RWR_THRESHOLDS:
            g_cell = threshold_graphs[confidence]
            for alpha in RWR_ALPHAS:
                shift = compute_differential_rwr(g_cell, gene, strength=1.0,
                                                  mode="inhibition", alpha=alpha)
                is_reference = confidence == 900 and alpha == 0.85
                cells.append({"confidence": confidence, "alpha": alpha,
                              **_cell_summary(shift, gene, len(g_cell), include_top50=is_reference)})
        ann = _annotation_record(gene, annotations.get(gene.upper()))
        record = {"format_version": FORMAT_VERSION, "coverage": coverage, "cancer": cancer,
                  "sample_n": sample, "sample_seed": SAMPLE_SEED,
                  "gene_symbol": gene, "impact_score": float(ko["impact_score"]),
                  "degree": int(graph.degree(gene)),
                  "is_seed": gene in seed_set,
                  "is_top_degree": gene in top_degree_set,
                  "is_random_fill": gene in random_fill_set,
                  "sample_stratum": "seed|top_degree" if gene in seed_set and gene in top_degree_set
                                    else "seed" if gene in seed_set
                                    else "top_degree" if gene in top_degree_set
                                    else "imputed_knn" if graph.nodes[gene].get("expression_source") == "imputed_knn"
                                    else "random_fill" if sample is not None and gene in random_fill_set
                                    else "other",
                  "delta_bc_total_abs": float(delta_bc), "per_cell": cells,
                  "median_tpm": median_tpm.get(gene.upper()),
                  "expression_source": str(graph.nodes[gene].get("expression_source", "unavailable")),
                  "n_interactions": int(ann["n_interactions"]),
                  "drug_names": list(ann["drug_names"]),
                  "has_approved_drug": bool(ann["has_approved_drug"])}
        return gene, record, time.perf_counter() - started

    pending = [g for g in genes if g not in completed]
    task_durations = []
    started = time.perf_counter()
    with checkpoint_path.open("a", encoding="utf-8") as cp:
        def save(done):
            gene, record, duration = done
            completed[gene] = record
            cp.write(json.dumps(record, separators=(",", ":")) + "\n")
            cp.flush()
            task_durations.append(duration)
            print(f"[{len(completed)}/{len(genes)}] {gene} checkpointed ({duration:.2f}s)", flush=True)
        if workers == 1:
            for gene in pending:
                save(calculate(gene))
        else:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for future in as_completed([pool.submit(calculate, g) for g in pending]):
                    save(future.result())
    elapsed = time.perf_counter() - started
    print(f"Per-gene wall time: {elapsed / max(len(pending), 1):.3f}s; "
          f"mean task time: {sum(task_durations) / max(len(task_durations), 1):.3f}s", flush=True)
    return derive_candidate_table(checkpoint_path, output_path, coverage=coverage,
                                  expected_genes=genes, sample_n=sample, cancer=cancer)


def _primary_seed_subnetwork(graph, seed_genes: list[str], partners_per_seed: int = 4) -> set[str]:
    """Mirror the frontend overview: seeds plus four highest-confidence 1-hop partners each."""
    selected = set(seed_genes) & set(graph.nodes)
    neighbors: dict[str, list[tuple[float, str]]] = {seed: [] for seed in selected}
    for a, b, attrs in graph.edges(data=True):
        weight = float(attrs.get("confidence_score", 0))
        if a in neighbors:
            neighbors[a].append((weight, b))
        if b in neighbors:
            neighbors[b].append((weight, a))
    for seed, candidates in neighbors.items():
        selected.update(gene for _, gene in sorted(candidates, key=lambda item: (-item[0], str(item[1])))[:partners_per_seed])
    return selected


def _percentile(values: dict[str, float]) -> dict[str, float]:
    from scipy.stats import rankdata
    if not values:
        return {}
    ranks = rankdata(list(values.values()), method="average") / len(values)
    return dict(zip(values, map(float, ranks)))


def build_cheap_candidate_table(coverage: str, *, cancer: str = "breast", graph=None,
                                output_path: Path | None = None,
                                dgidb_path: Path = DATA_DIR / "processed" / "dgidb_gene_annotations.csv",
                                expression_path: Path = graph_loader.DEFAULT_EXPRESSION_CSV_PATH,
                                top_k: int = 100) -> tuple[list[dict[str, object]], set[str], dict[str, float]]:
    """Write one simulation-free row per graph node and return pool ingredients."""
    cancer = cancer.strip().lower()
    if coverage not in {"observed", "imputed"}:
        raise ValueError("coverage must be 'observed' or 'imputed'")
    if not cancer or any(not (char.isalnum() or char in "-_") for char in cancer):
        raise ValueError("cancer must be a simple name containing letters, digits, '-' or '_'")
    if top_k < 0:
        raise ValueError("top_k must be non-negative")
    graph = graph if graph is not None else graph_loader.get_graph_for_coverage(coverage, cancer)
    if graph.graph.get("expression_coverage_mode") != coverage:
        graph = graph_loader.select_expression_subgraph(graph, coverage)
    cfg = graph_loader.load_seed_config(cancer)
    seed_genes = list(cfg.get("seed_genes", []))
    seed_nodes = set(seed_genes) & set(graph.nodes)
    if output_path is None:
        output_path = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}.csv"
    config = graph_loader.load_cancer_config(cancer)
    configured_dgidb = Path(config.get("dgidb_csv", dgidb_path))
    if not configured_dgidb.is_absolute():
        configured_dgidb = Path(__file__).resolve().parents[2] / configured_dgidb
    annotations = _annotations(configured_dgidb) if configured_dgidb.exists() else {}
    expression_path = Path(config.get("expression_csv", expression_path))
    if not expression_path.is_absolute():
        expression_path = Path(__file__).resolve().parents[2] / expression_path
    median_tpm = _read_median_tpm(expression_path)
    # Approximate weighted betweenness is a single graph-level operation; no per-gene knockouts.
    centrality = perturbation.approximate_betweenness(graph)
    degree = {str(g): float(d) for g, d in graph.degree()}
    degree_pct = _percentile(degree)
    centrality_pct = _percentile({str(g): float(centrality.get(g, 0.0)) for g in graph})
    cheap_score = {g: (degree_pct[g] + centrality_pct[g]) / 2.0 for g in degree}
    overview_nodes = _primary_seed_subnetwork(graph, seed_genes)
    top_genes = {g for g, _ in sorted(cheap_score.items(), key=lambda item: (-item[1], item[0]))[:top_k]}
    pool = overview_nodes | top_genes
    columns = ["gene_symbol", "simulated", "cancer", "coverage", "degree", "network_centrality", "cheap_score",
               "median_tpm", "expression_source", "is_seed", "n_interactions", "drug_names", "has_approved_drug",
               "impact_score", "delta_bc_rank", "delta_bc_total_abs", "rwr_total_abs_delta",
               "rwr_total_abs_delta_with_self", "rwr_self_abs_delta", "rwr_n_shifted", "rwr_n_shifted_1e4_max",
               "rwr_n_shifted_5pct_max", "rwr_n_shifted_10pct_max", "rwr_participation_ratio_mean",
               "rwr_participation_ratio_std", "rank_pct_mean", "rank_pct_std", "tsi_target", "tsi_band",
               "rwr_total_abs_delta_degree_resid_pct", "impact_score_degree_resid_pct",
               "rank_pct_mean_degree_resid_pct", "top50_signed_response_genes"]
    rows = []
    for gene in sorted(graph.nodes):
        ann = _annotation_record(gene, annotations.get(str(gene).upper()))
        source = str(graph.nodes[gene].get("expression_source", "unavailable"))
        rows.append({"gene_symbol": gene, "simulated": False, "cancer": cancer, "coverage": coverage,
                     "degree": int(graph.degree(gene)), "network_centrality": float(centrality.get(gene, 0.0)),
                     "cheap_score": cheap_score[str(gene)],
                     "median_tpm": None if source == "imputed_knn" else median_tpm.get(str(gene).upper()),
                     "expression_source": source, "is_seed": gene in seed_nodes,
                     "n_interactions": ann["n_interactions"], "drug_names": ann["drug_names"],
                     "has_approved_drug": ann["has_approved_drug"]})
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as dest:
        writer = csv.DictWriter(dest, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: ("" if row.get(key) is None else "|".join(row[key]) if key == "drug_names" else str(row.get(key, ""))) for key in columns})
    return rows, pool, cheap_score


def simulate_pool(coverage: str, *, cancer: str = "breast", top_k: int = 100,
                  workers: int = 1, resume: bool = True, graph=None) -> tuple[list[dict[str, object]], float]:
    cancer = cancer.strip().lower()
    if top_k < 0:
        raise ValueError("top_k must be non-negative")
    graph = graph if graph is not None else graph_loader.get_graph_for_coverage(coverage, cancer)
    if graph.graph.get("expression_coverage_mode") != coverage:
        graph = graph_loader.select_expression_subgraph(graph, coverage)
    seeds = list(graph_loader.load_seed_config(cancer).get("seed_genes", []))
    core = _primary_seed_subnetwork(graph, seeds)
    # Keep the base table score definition identical to the cheap-table builder.
    base_path = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}.csv"
    if not base_path.exists():
        build_cheap_candidate_table(coverage, cancer=cancer, graph=graph, top_k=top_k)
    with base_path.open(newline="", encoding="utf-8") as src:
        cheap_rows = {row["gene_symbol"]: row for row in csv.DictReader(src)}
    centrality = {str(g): float(cheap_rows[str(g)]["network_centrality"]) for g in graph}
    degree_pct = _percentile({str(g): float(d) for g, d in graph.degree()})
    centrality_pct = _percentile({str(g): float(centrality.get(g, 0.0)) for g in graph})
    scores = {str(g): (degree_pct[str(g)] + centrality_pct[str(g)]) / 2.0 for g in graph}
    top = sorted(scores, key=lambda gene: (-scores[gene], gene))[:top_k]
    pool = sorted(core | set(top))
    # Import existing interrupted full, smoke, and sample checkpoints. Their raw
    # per-cell records are valid for this graph/cancer; normalize cohort metadata
    # so a matching gene is reused without rerunning the expensive solvers.
    checkpoint = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}.jsonl"
    if resume:
        sources = [checkpoint,
                   OUTPUT_DIR / f"candidate_table_{coverage}.csv.checkpoint.jsonl",
                   OUTPUT_DIR / f"candidate_table_{coverage}_sample60.csv.checkpoint.jsonl",
                   OUTPUT_DIR / f"candidate_table_{coverage}_limit10.csv.checkpoint.jsonl"]
        imported: dict[str, dict[str, object]] = {}
        for source_path in sources:
            if not source_path.exists():
                continue
            with source_path.open(encoding="utf-8") as src:
                for line in src:
                    try:
                        record = json.loads(line)
                    except json.JSONDecodeError:
                        continue
                    if (record.get("format_version") != FORMAT_VERSION or record.get("coverage") != coverage
                            or len(record.get("per_cell", [])) != 9):
                        continue
                    if record.get("cancer", "breast") != cancer:
                        continue
                    record.update(cancer=cancer, sample_n=None, sample_seed=SAMPLE_SEED)
                    imported[str(record["gene_symbol"])] = record
        checkpoint.parent.mkdir(parents=True, exist_ok=True)
        with checkpoint.open("w", encoding="utf-8") as dst:
            for gene in sorted(imported):
                dst.write(json.dumps(imported[gene], separators=(",", ":")) + "\n")
    started = time.perf_counter()
    pool_csv = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}_pool.csv"
    records = build_candidate_table(coverage, graph=graph, output_path=pool_csv,
                                    genes_override=pool, workers=workers, resume=resume,
                                    cancer=cancer)
    elapsed = time.perf_counter() - started
    # Merge pool simulations into the all-node cheap table.
    base_path = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}.csv"
    base = {row["gene_symbol"]: row for row in _read_candidate_rows(base_path)}
    simulated = {row["gene_symbol"]: row for row in records}
    for gene, row in simulated.items():
        base[gene].update(row)
        base[gene]["simulated"] = True
    _write_candidate_rows(base_path, list(base.values()))
    return records, elapsed


def _apply_pool_relative_rank(row: dict[str, object], gene: str, coverage: str, *, cancer: str = "breast") -> bool:
    """Rank a one-off gene using the already stored nine-cell pool checkpoint."""
    pool_csv = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}_pool.csv"
    checkpoint = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}.jsonl"
    if not pool_csv.exists() or not checkpoint.exists():
        return False
    with pool_csv.open(newline="", encoding="utf-8") as source:
        pool_genes = {item["gene_symbol"] for item in csv.DictReader(source)}
    pool_records: dict[str, dict[str, object]] = {}
    target_record: dict[str, object] | None = None
    with checkpoint.open(encoding="utf-8") as source:
        for line in source:
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            if (record.get("format_version") != 4 or record.get("coverage") != coverage
                    or record.get("cancer", "breast") != cancer or record.get("sample_n") is not None
                    or len(record.get("per_cell", [])) != 9):
                continue
            symbol = record.get("gene_symbol")
            if symbol in pool_genes:
                pool_records[symbol] = record
            if symbol == gene:
                target_record = record
    if not pool_genes or not pool_genes.issubset(pool_records) or target_record is None:
        return False

    n = len(pool_genes)
    top_n = max(1, math.ceil(n * 0.05))
    percentiles: list[float] = []
    top_hits = 0
    for cell_index, target_cell in enumerate(target_record["per_cell"]):
        target_value = float(target_cell["total_abs_without_self"])
        ordered_pool = sorted(
            pool_genes,
            key=lambda symbol: (-float(pool_records[symbol]["per_cell"][cell_index]["total_abs_without_self"]), symbol),
        )
        rank = 1 + sum(
            (-float(pool_records[symbol]["per_cell"][cell_index]["total_abs_without_self"]), symbol)
            < (-target_value, gene)
            for symbol in ordered_pool
        )
        percentiles.append((n - rank + 1) / n)
        top_hits += rank <= top_n
    row["rank_pct_mean"] = mean(percentiles)
    row["rank_pct_std"] = pstdev(percentiles)
    row["tsi_target"] = top_hits / len(percentiles)
    row["tsi_band"] = "high" if top_hits >= 8 else "medium" if top_hits >= 5 else "low"
    return True


def simulate_single_gene(gene: str, coverage: str, *, cancer: str = "breast") -> dict[str, object]:
    """Compute one target and persist its raw cell checkpoint plus API table row."""
    cancer = cancer.strip().lower()
    graph = graph_loader.get_graph_for_coverage(coverage, cancer)
    if gene not in graph:
        raise ValueError(f"Gene not found in {cancer}/{coverage} graph: {gene}")
    base_path = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}.csv"
    if not base_path.exists():
        build_cheap_candidate_table(coverage, cancer=cancer, graph=graph)
    temp_output = OUTPUT_DIR / f"candidate_table_{cancer}_{coverage}_single_{gene}.csv"
    records = build_candidate_table(coverage, graph=graph, output_path=temp_output,
                                    genes_override=[gene], workers=1, resume=True,
                                    cancer=cancer)
    temp_output.unlink(missing_ok=True)
    row = records[0]
    # Cohort residuals are not recalculated for an on-demand gene. Rank
    # percentile and stability use the stored pool's nine-cell distributions.
    for field in ("delta_bc_rank", "rwr_total_abs_delta_degree_resid_pct",
                  "impact_score_degree_resid_pct", "rank_pct_mean_degree_resid_pct"):
        row[field] = None
    _apply_pool_relative_rank(row, gene, coverage, cancer=cancer)
    # Serialize the read/merge/write sequence across genes, then publish a
    # complete file atomically so readers never observe a truncated CSV.
    with _CANDIDATE_CACHE_WRITE_LOCK:
        rows = _read_candidate_rows(base_path)
        for index, existing in enumerate(rows):
            if existing["gene_symbol"].casefold() == gene.casefold():
                existing.update(row)
                existing["simulated"] = True
                rows[index] = existing
                break
        else:
            raise ValueError(f"Gene not found in candidate table: {gene}")
        _write_candidate_rows(base_path, rows)
        return next(row for row in _read_candidate_rows(base_path) if row["gene_symbol"].casefold() == gene.casefold())


def _read_candidate_rows(path: Path) -> list[dict[str, object]]:
    with path.open(newline="", encoding="utf-8") as src:
        rows = list(csv.DictReader(src))
    return rows


def _write_candidate_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    columns = list(rows[0])
    path.parent.mkdir(parents=True, exist_ok=True)
    temp_path = path.with_name(f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    try:
        with temp_path.open("w", newline="", encoding="utf-8") as dest:
            writer = csv.DictWriter(dest, fieldnames=columns, extrasaction="ignore")
            writer.writeheader()
            for row in rows:
                serialized = dict(row)
                if isinstance(serialized.get("drug_names"), list):
                    serialized["drug_names"] = "|".join(serialized["drug_names"])
                if isinstance(serialized.get("top50_signed_response_genes"), list):
                    serialized["top50_signed_response_genes"] = json.dumps(serialized["top50_signed_response_genes"], separators=(",", ":"))
                writer.writerow(serialized)
            dest.flush()
            os.fsync(dest.fileno())
        os.replace(temp_path, path)
    finally:
        temp_path.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coverage", choices=("observed", "imputed"),
                        default=os.environ.get("GENX_EXPRESSION_COVERAGE", "imputed"))
    parser.add_argument("--cancer", default="breast", help="Cancer configuration/output namespace (default: breast)")
    parser.add_argument("--pool", action="store_true", help="Run expensive simulations only for seeds/neighbors plus top K")
    parser.add_argument("--top-k", type=int, default=100, help="Additional genes selected by cheap score in --pool mode")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--limit", type=int, help="Process first N alphabetically (smoke tests)")
    parser.add_argument("--sample", type=int, help="Stratified sample: seeds, top 20 degree, seeded random fill")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--resume", action="store_true", default=True,
                        help="Reuse checkpointed gene records (enabled by default)")
    args = parser.parse_args()
    if args.pool:
        if args.sample or args.limit:
            parser.error("--sample and --limit cannot be combined with --pool")
        rows, elapsed = simulate_pool(args.coverage, cancer=args.cancer, top_k=args.top_k,
                                      workers=args.workers, resume=args.resume)
        print(f"Simulated/reused {len(rows)} pool genes for {args.cancer}/{args.coverage} in {elapsed:.1f}s")
    else:
        if args.sample or args.limit:
            parser.error("--sample and --limit are legacy simulation options; use --pool for the two-tier pipeline")
        rows, pool, _scores = build_cheap_candidate_table(args.coverage, cancer=args.cancer,
                                                           output_path=args.output, top_k=args.top_k)
        print(f"Wrote cheap table with {len(rows)} nodes to {args.output or OUTPUT_DIR / f'candidate_table_{args.cancer}_{args.coverage}.csv'}")
        print(f"Pool size (seeds + frontend partners + top {args.top_k} cheap-score genes): {len(pool)}")


if __name__ == "__main__":
    main()

