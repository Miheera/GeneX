#!/usr/bin/env python3
"""Retrospective multi-lineage DepMap 26Q1 validation benchmark.

Run from any directory with the repository Python environment. Outputs are
written under validation/results. The outcome is negative median Chronos.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import factorized
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))
import graph_loader
from propagation import RWR_ALPHA, _prepare_rwr_operator

# The five primary cohorts intentionally exclude PRAD: only five represented
# PRAD models are available in this release. SKCM is kept in the same pipeline
# contract but requires its own graph and TCGA expression artifact.
COHORTS = {
    "breast": ("BRCA", ROOT / "backend/data/processed/expanded_nodes_t900.csv", ROOT / "backend/data/processed/expanded_graph_t900.csv", ROOT / "backend/data/processed/tcga_expression_scores.csv"),
    "colorectal": ("COADREAD", ROOT / "backend/data/cancers/colorectal/expanded_nodes_t900.csv", ROOT / "backend/data/cancers/colorectal/expanded_graph_t900.csv", ROOT / "backend/data/cancers/colorectal/tcga_expression_scores.csv"),
    "lung": ("LUAD", ROOT / "backend/data/cancers/lung/expanded_nodes_t900.csv", ROOT / "backend/data/cancers/lung/expanded_graph_t900.csv", ROOT / "backend/data/cancers/lung/tcga_expression_scores.csv"),
    "ovary": ("OV", ROOT / "backend/data/cancers/ovary/expanded_nodes_t900.csv", ROOT / "backend/data/cancers/ovary/expanded_graph_t900.csv", ROOT / "backend/data/cancers/ovary/tcga_expression_scores.csv"),
    "melanoma": ("SKCM", ROOT / "backend/data/cancers/skcm/expanded_nodes_t900.csv", ROOT / "backend/data/cancers/skcm/expanded_graph_t900.csv", ROOT / "backend/data/cancers/skcm/tcga_expression_scores.csv"),
}
MODEL_FILTERS = {
    "breast": ("Breast", "Invasive Breast Carcinoma"),
    "colorectal": ("Bowel", "Colorectal Adenocarcinoma"),
    "ovary": ("Ovary/Fallopian Tube", "Ovarian Epithelial Tumor"),
    "melanoma": ("Skin", "Melanoma"),
}
EFFECT = ROOT / "CRISPRGeneEffect.csv"
MODELS = ROOT / "Model.csv"
BOOTSTRAP_B = 10_000
BOOTSTRAP_SEED = 20260929
EFFICIENCY_SOURCE_COUNT = 25
PRIMARY_MIN_MODELS = 50
METRICS = ("degree_centrality", "betweenness_centrality", "global_efficiency_collapse_abs_pct", "unweighted_rwr_differential_flux", "tissue_weighted_rwr_differential_flux")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def bh(p_values):
    valid = [(i, p) for i, p in enumerate(p_values) if p is not None and math.isfinite(p)]
    ordered = sorted(valid, key=lambda item: item[1]); m = len(ordered); result = [None] * len(p_values); running = 1.0
    for rank in range(m, 0, -1):
        i, p = ordered[rank - 1]; running = min(running, p * m / rank); result[i] = running
    return result


def correlation(x, y, rng):
    if len(x) < 3 or len(set(x)) < 2 or len(set(y)) < 2:
        return None, None, None, None
    rho, p = spearmanr(x, y)
    n = len(x); boot_parts = []
    x = np.asarray(x); y = np.asarray(y)
    # Batch the percentile bootstrap. Ranking along each replicate row retains
    # the usual midrank handling for ties while avoiding 10,000 Python calls.
    for start in range(0, BOOTSTRAP_B, 512):
        count = min(512, BOOTSTRAP_B - start)
        idx = rng.integers(0, n, size=(count, n))
        rx = rankdata(x[idx], axis=1); ry = rankdata(y[idx], axis=1)
        rx -= rx.mean(axis=1, keepdims=True); ry -= ry.mean(axis=1, keepdims=True)
        denom = np.sqrt((rx * rx).sum(axis=1) * (ry * ry).sum(axis=1))
        boot_parts.append(np.divide((rx * ry).sum(axis=1), denom, out=np.full(count, np.nan), where=denom > 0))
    boot = np.concatenate(boot_parts)
    boot = boot[np.isfinite(boot)]
    lo, hi = np.quantile(boot, [0.025, 0.975]).tolist() if boot.size else (None, None)
    return float(rho), float(p), float(lo), float(hi)


def load_graph(cancer):
    _, nodes_path, edges_path, expression_path = COHORTS[cancer]
    missing = [str(path) for path in (nodes_path, edges_path, expression_path) if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing {cancer} cohort input(s): " + ", ".join(missing) + ". Supply the configured graph and TCGA expression artifact before running the benchmark.")
    graph = graph_loader.build_tissue_weighted_graph(nodes_path, edges_path, expression_path, cancer=cancer)
    # Keep original STRING confidence for unweighted and weighted metric variants.
    unweighted = nx.Graph()
    unweighted.add_nodes_from(graph.nodes)
    unweighted.add_edges_from(graph.edges)
    return graph, unweighted


def lineage_models(cancer, lineage):
    accepted = {"COADREAD": {"COAD", "READ", "COADREAD"}}.get(lineage, {lineage})
    if cancer in MODEL_FILTERS:
        model_lineage, disease = MODEL_FILTERS[cancer]
        models = [r["ModelID"] for r in read_csv(MODELS)
                  if r.get("OncotreeLineage") == model_lineage and r.get("OncotreePrimaryDisease") == disease]
    else:
        models = [r["ModelID"] for r in read_csv(MODELS) if r.get("OncotreeCode", "").upper() in accepted]
    matrix_rows = set()
    with EFFECT.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f); next(reader, None)
        for row in reader:
            if row: matrix_rows.add(row[0])
    return [m for m in models if m in matrix_rows], len(models)


def dependency_by_gene(models, genes):
    wanted = set(models); wanted_genes = set(genes); result = {}
    with EFFECT.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f); header = next(reader)
        cols = [(i, value.rsplit(" (", 1)[0]) for i, value in enumerate(header) if i > 0 and value.rsplit(" (", 1)[0] in wanted_genes]
        values = {gene: [] for _, gene in cols}
        for row in reader:
            if not row or row[0] not in wanted: continue
            for col, gene in cols:
                try: v = float(row[col])
                except (ValueError, IndexError): continue
                if math.isfinite(v): values[gene].append(v)
        for gene, vals in values.items():
            if vals: result[gene] = (-float(np.median(vals)), float(np.median(vals)), len(vals))
    return result


def target_metrics(weighted, unweighted):
    n = unweighted.number_of_nodes()
    degree = nx.degree_centrality(unweighted)
    between = nx.betweenness_centrality(unweighted, normalized=True)
    # Unweighted RWR uses unit conductance; weighted RWR uses expression conductance.
    unit = nx.Graph(); unit.add_nodes_from(weighted.nodes); unit.add_edges_from(weighted.edges)
    for _, _, data in unit.edges(data=True): data["tissue_weight"] = 1.0
    sources = sorted(unweighted.nodes)
    efficiency_sources = sources[::max(1, n // EFFICIENCY_SOURCE_COUNT)][:EFFICIENCY_SOURCE_COUNT]
    baseline_eff = sum((1 / d) for s in efficiency_sources for t, d in nx.single_source_shortest_path_length(unweighted, s).items() if s != t and d > 0) / (len(efficiency_sources) * (n - 1))
    # Factor once per graph and solve each personalized restart vector against
    # the same operator; this is algebraically the RWR power-iteration fixed
    # point and avoids rebuilding it for every target.
    def rwr_solver(graph):
        _, nodes, index, transition = _prepare_rwr_operator(graph)
        solve = factorized((sparse.eye(len(nodes), format="csc") - RWR_ALPHA * transition.tocsc()).tocsc())
        def score(seed):
            p = np.zeros(len(nodes), dtype=float); p[index[seed]] = 1.0
            return (1.0 - RWR_ALPHA) * solve(p)
        p = np.full(len(nodes), 1.0 / len(nodes))
        return nodes, score, (1.0 - RWR_ALPHA) * solve(p)
    unit_nodes, unit_score, base0 = rwr_solver(unit)
    weighted_nodes, weighted_score, basew = rwr_solver(weighted)
    records = {}
    for i, gene in enumerate(sources, 1):
        deleted = unweighted.copy(); deleted.remove_node(gene)
        n2 = deleted.number_of_nodes()
        remaining_sources = [s for s in efficiency_sources if s != gene and s in deleted]
        post = sum(1 / d for s in remaining_sources for t, d in nx.single_source_shortest_path_length(deleted, s).items() if s != t and d > 0) / (len(remaining_sources) * (n2 - 1)) if remaining_sources else 0.0
        r0 = unit_score(gene)
        rw = weighted_score(gene)
        records[gene] = {"degree_centrality": degree[gene], "betweenness_centrality": between[gene],
                         "global_efficiency_collapse_abs_pct": abs((post - baseline_eff) / baseline_eff * 100) if baseline_eff else 0.0,
                         "unweighted_rwr_differential_flux": float(np.abs(r0 - base0).sum()),
                         "tissue_weighted_rwr_differential_flux": float(np.abs(rw - basew).sum())}
        if i % 100 == 0: print(f"  computed {i}/{n} target genes", flush=True)
    return records


def summarize_payload(payload):
    """Recompute cohort summaries from stored per-target metric points."""
    rows = []
    for cancer, cohort in payload["cohorts"].items():
        cohort_rows = []
        for metric in METRICS:
            points = cohort["points"]
            rho, p, lo, hi = correlation([point[metric] for point in points],
                                         [point["dependency"] for point in points],
                                         np.random.default_rng(BOOTSTRAP_SEED))
            item = {"cancer": cancer, "lineage": cohort["lineage"], "metric": metric, "spearman_rho": rho,
                    "asymptotic_p_value": p, "bootstrap_ci_lower": lo, "bootstrap_ci_upper": hi,
                    "bootstrap_replicates": BOOTSTRAP_B, "bootstrap_seed": BOOTSTRAP_SEED,
                    "target_count": cohort["target_count"], "represented_model_count": cohort["represented_model_count"],
                    "metadata_model_count": cohort["metadata_model_count"]}
            cohort_rows.append(item)
        q = bh([item["asymptotic_p_value"] for item in cohort_rows])
        for item, qv in zip(cohort_rows, q):
            item["fdr_q_value"] = qv
            rows.append(item)
        cohort["metrics"] = cohort_rows
    payload["methodology"] = {"global_efficiency_source_count": EFFICIENCY_SOURCE_COUNT,
                              "global_efficiency_source_selection": "deterministic evenly spaced sample from sorted graph nodes",
                              "bootstrap_replicates": BOOTSTRAP_B, "bootstrap_seed": BOOTSTRAP_SEED,
                              "primary_model_minimum": PRIMARY_MIN_MODELS,
                              "primary_cohort_rule": "Only cohorts with at least 50 represented DepMap models belong in primary comparison tables; lower-power cohorts remain sensitivity analyses.",
                              "fdr_family": "Benjamini-Hochberg across the five metrics within each cohort",
                              "rwr_alpha": 0.85, "rwr_flux": "L1 distance between target-seeded RWR and uniform-seed baseline"}
    return rows


def write_outputs(payload, rows):
    out = ROOT / "validation/results"; out.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else []
    with (out / "multi_cohort_depmap_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields); writer.writeheader(); writer.writerows(rows)
    (out / "multi_cohort_depmap_metrics.json").write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")


def run(cancers=None):
    cancers = cancers or list(COHORTS)
    rows = []; payload = {"provenance": "DepMap Public 26Q1 Chronos", "outcome": "negative median finite Chronos gene-effect score", "cohorts": {}}
    for ci, cancer in enumerate(cancers):
        lineage, *_ = COHORTS[cancer]
        print(f"Processing {cancer} ({lineage})", flush=True)
        models, metadata_n = lineage_models(cancer, lineage)
        weighted, unweighted = load_graph(cancer); metrics = target_metrics(weighted, unweighted)
        deps = dependency_by_gene(models, metrics)
        targets = sorted(set(metrics) & set(deps))
        cohort_rows = []
        for metric in METRICS:
            x = [metrics[g][metric] for g in targets]; y = [deps[g][0] for g in targets]
            rho, p, lo, hi = correlation(x, y, np.random.default_rng(BOOTSTRAP_SEED))
            item = {"cancer": cancer, "lineage": lineage, "metric": metric, "spearman_rho": rho, "asymptotic_p_value": p,
                    "bootstrap_ci_lower": lo, "bootstrap_ci_upper": hi, "bootstrap_replicates": BOOTSTRAP_B,
                    "bootstrap_seed": BOOTSTRAP_SEED, "target_count": len(targets), "represented_model_count": len(models),
                    "metadata_model_count": metadata_n}
            cohort_rows.append(item); rows.append(item)
        q = bh([r["asymptotic_p_value"] for r in cohort_rows])
        for r, qv in zip(cohort_rows, q): r["fdr_q_value"] = qv
        target_points = []
        for gene in targets:
            dep, median, count = deps[gene]
            target_points.append({"gene": gene, **metrics[gene], "dependency": dep, "median_chronos": median, "n_models": count})
        payload["cohorts"][cancer] = {"lineage": lineage, "nodes": weighted.number_of_nodes(), "edges": weighted.number_of_edges(),
             "metadata_model_count": metadata_n, "represented_model_count": len(models), "target_count": len(targets),
             "metrics": cohort_rows, "points": target_points}
    payload["methodology"] = {"global_efficiency_source_count": EFFICIENCY_SOURCE_COUNT,
                              "global_efficiency_source_selection": "deterministic evenly spaced sample from sorted graph nodes",
                              "bootstrap_replicates": BOOTSTRAP_B, "bootstrap_seed": BOOTSTRAP_SEED,
                              "primary_model_minimum": PRIMARY_MIN_MODELS,
                              "primary_cohort_rule": "Only cohorts with at least 50 represented DepMap models belong in primary comparison tables; lower-power cohorts remain sensitivity analyses.",
                              "fdr_family": "Benjamini-Hochberg across the five metrics within each cohort",
                              "rwr_alpha": 0.85, "rwr_flux": "L1 distance between target-seeded RWR and uniform-seed baseline"}
    write_outputs(payload, rows)
    return payload


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cancer", choices=list(COHORTS), action="append", help="Run only the selected cohort(s)")
    parser.add_argument("--summaries-only", action="store_true", help="Recompute bootstrap summaries from existing per-target JSON points")
    args = parser.parse_args()
    if args.summaries_only:
        path = ROOT / "validation/results/multi_cohort_depmap_metrics.json"
        document = json.loads(path.read_text(encoding="utf-8"))
        write_outputs(document, summarize_payload(document))
    else:
        run(args.cancer)
