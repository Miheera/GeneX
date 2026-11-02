import asyncio
import csv
import json
import math
import shutil

import main
import pytest
from fastapi import HTTPException
from models import CandidateRowModel, CandidateTableResponse


FIELDS = [
    "gene_symbol", "simulated", "cancer", "degree", "network_centrality", "cheap_score",
    "impact_score", "delta_bc_rank", "delta_bc_total_abs", "rwr_total_abs_delta",
    "rwr_total_abs_delta_with_self", "rwr_self_abs_delta", "rwr_n_shifted",
    "rwr_n_shifted_1e4_max", "rwr_n_shifted_5pct_max", "rwr_n_shifted_10pct_max",
    "rwr_participation_ratio_mean", "rwr_participation_ratio_std", "rank_pct_mean",
    "rank_pct_std", "tsi_target", "tsi_band", "median_tpm", "n_interactions",
    "drug_names", "has_approved_drug", "top50_signed_response_genes", "sample_stratum",
    "is_seed", "is_top_degree",
]


def _resolve(coroutine):
    try:
        coroutine.send(None)
    except StopIteration as complete:
        return complete.value
    raise AssertionError("Candidate route unexpectedly yielded")


def _write_candidate_csv(path, count, *, simulated=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS)
        writer.writeheader()
        for index in range(count):
            writer.writerow({
                "gene_symbol": f"G{index}", "simulated": str(simulated).lower(), "cancer": "breast",
                "degree": 7, "network_centrality": 0.125, "cheap_score": 0.75,
                "impact_score": 1.25 if simulated else "", "delta_bc_rank": index + 1 if simulated else "",
                "delta_bc_total_abs": 0.125 if simulated else "", "rwr_total_abs_delta": 0.25 if simulated else "",
                "rwr_total_abs_delta_with_self": 0.3 if simulated else "", "rwr_self_abs_delta": 0.05 if simulated else "",
                "rwr_n_shifted": 3 if simulated else "", "rwr_n_shifted_1e4_max": 2 if simulated else "",
                "rwr_n_shifted_5pct_max": 1 if simulated else "", "rwr_n_shifted_10pct_max": 1 if simulated else "",
                "rwr_participation_ratio_mean": 2.5 if simulated else "", "rwr_participation_ratio_std": 0.1 if simulated else "",
                "rank_pct_mean": 0.75 if simulated else "", "rank_pct_std": 0.05 if simulated else "",
                "tsi_target": 0.5 if simulated else "", "tsi_band": "medium" if simulated else "",
                "median_tpm": 12.75, "n_interactions": 2, "drug_names": "Drug A|Drug B",
                "has_approved_drug": "true", "top50_signed_response_genes": "[]",
                "sample_stratum": "seed", "is_seed": "true", "is_top_degree": "false",
            })


def test_candidate_endpoint_returns_typed_rows_and_count(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    _write_candidate_csv(backend / "data" / "analysis_outputs" / "candidate_table_breast.csv", 3)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()

    response = _resolve(main.candidate_table())
    assert isinstance(response, CandidateTableResponse)
    assert response.count == 3
    assert response.pool_count is None
    assert isinstance(response.rows[0], CandidateRowModel)
    assert response.rows[0].impact_score == 1.25
    assert isinstance(response.rows[0].rwr_n_shifted, int)
    assert response.rows[0].drug_names == ["Drug A", "Drug B"]
    assert response.rows[0].has_approved_drug is True
    dossier = _resolve(main.candidate_dossier("g2"))
    assert dossier.gene_symbol == "G2"
    assert dossier.cancer == "breast"


def test_candidate_endpoint_derives_pool_count_from_csv(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    pool_path = backend / "data" / "analysis_outputs" / "candidate_table_breast_pool.csv"
    pool_path.parent.mkdir(parents=True)
    with pool_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["gene_symbol"])
        writer.writerows([["A"], ["B"], ["C"]])
    _write_candidate_csv(backend / "data" / "analysis_outputs" / "candidate_table_breast.csv", 2)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()

    response = _resolve(main.candidate_table())
    assert response.pool_count == 3


def test_candidate_routes_handle_missing_tables_and_unknown_gene(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()
    with pytest.raises(HTTPException) as missing:
        _resolve(main.candidate_table())
    assert missing.value.status_code == 503
    with pytest.raises(HTTPException) as missing_dossier:
        _resolve(main.candidate_dossier("A"))
    assert missing_dossier.value.status_code == 503

    _write_candidate_csv(backend / "data" / "analysis_outputs" / "candidate_table_breast.csv", 2)
    main._CANDIDATE_TABLE_CACHE.clear()
    with pytest.raises(HTTPException) as unknown:
        _resolve(main.candidate_dossier("missing"))
    assert unknown.value.status_code == 404


def test_unsimulated_rows_have_empty_simulation_metrics(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    _write_candidate_csv(backend / "data" / "analysis_outputs" / "candidate_table_breast.csv", 1, simulated=False)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()
    row = _resolve(main.candidate_table()).rows[0]
    assert row.simulated is False
    assert row.degree == 7
    assert row.impact_score is None
    assert row.rank_pct_mean is None
    assert row.tsi_band is None


def test_single_gene_simulation_route_success_and_cached_second_call(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    path = backend / "data" / "analysis_outputs" / "candidate_table_breast.csv"
    _write_candidate_csv(path, 1, simulated=False)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()
    calls = []
    import pipeline.build_candidate_table as builder

    def simulate_and_persist(gene, *, cancer="breast"):
        calls.append((gene, cancer))
        with path.open(newline="", encoding="utf-8") as source:
            rows = list(csv.DictReader(source))
        rows[0].update(simulated="true", impact_score="4.5", tsi_band="high", rank_pct_mean="0.95")
        with path.open("w", newline="", encoding="utf-8") as output:
            writer = csv.DictWriter(output, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)

    monkeypatch.setattr(builder, "simulate_single_gene", simulate_and_persist)

    async def run_inline(function, *args, **kwargs):
        return function(*args, **kwargs)

    monkeypatch.setattr(main, "run_in_threadpool", run_inline)
    result = _resolve(main.simulate_candidate("g0"))
    assert result.gene_symbol == "G0"
    assert result.simulated is True
    assert result.impact_score == 4.5
    cached = _resolve(main.simulate_candidate("g0"))
    assert cached.impact_score == 4.5
    assert calls == [("G0", "breast")]


def test_single_gene_simulation_returns_404_for_unknown_gene(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    _write_candidate_csv(backend / "data" / "analysis_outputs" / "candidate_table_breast.csv", 1)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()
    with pytest.raises(HTTPException) as unknown:
        _resolve(main.simulate_candidate("missing"))
    assert unknown.value.status_code == 404


def test_candidate_pool_csv_returns_503_until_pool_exists(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    with pytest.raises(HTTPException) as missing_pool:
        _resolve(main.candidate_pool_csv())
    assert missing_pool.value.status_code == 503


@pytest.mark.slow
def test_real_gene_simulation_pipeline_returns_numeric_impact_and_band(tmp_path, monkeypatch):
    """Run one real graph gene through the uncached production simulation pipeline."""
    import graph_loader
    import pipeline.build_candidate_table as builder
    import perturbation

    graph = graph_loader.load_graph("breast")
    perturbation.precompute_baseline(graph)
    source = main._candidate_csv_path("breast")
    pool_source = main._candidate_csv_path("breast", "_pool")
    checkpoint_source = source.with_name("candidate_table_breast.checkpoint.jsonl")
    backend = tmp_path / "backend"
    output_dir = backend / "data" / "analysis_outputs"
    output_dir.mkdir(parents=True)
    target = output_dir / source.name
    shutil.copyfile(source, target)
    shutil.copyfile(pool_source, output_dir / pool_source.name)
    shutil.copyfile(checkpoint_source, output_dir / checkpoint_source.name)
    with pool_source.open(newline="", encoding="utf-8") as handle:
        pool_genes = {row["gene_symbol"].upper() for row in csv.DictReader(handle)}
    checkpoint_genes = set()
    with checkpoint_source.open(encoding="utf-8") as handle:
        for line in handle:
            try:
                checkpoint_genes.add(json.loads(line)["gene_symbol"].upper())
            except (json.JSONDecodeError, KeyError, TypeError):
                continue
    with target.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    fields = list(rows[0])
    target_row = next(row for row in rows if row["gene_symbol"].upper() in graph
                      and row["gene_symbol"].upper() not in pool_genes
                      and row["gene_symbol"].upper() not in checkpoint_genes)
    gene = target_row["gene_symbol"].upper()
    target_row["simulated"] = "false"
    for column in ("impact_score", "tsi_band", "rank_pct_mean", "rank_pct_std", "tsi_target"):
        target_row[column] = ""
    with target.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    monkeypatch.setattr(builder, "OUTPUT_DIR", output_dir)
    result = builder.simulate_single_gene(gene, cancer="breast")
    assert str(result["simulated"]).casefold() in {"true", "1"}
    assert math.isfinite(float(result["impact_score"]))
    assert result["tsi_band"] in {"low", "medium", "high"}


def test_single_gene_pool_rank_uses_stored_cell_distribution(tmp_path, monkeypatch):
    import pipeline.build_candidate_table as builder

    monkeypatch.setattr(builder, "OUTPUT_DIR", tmp_path)
    pool_path = tmp_path / "candidate_table_breast_pool.csv"
    with pool_path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=["gene_symbol"])
        writer.writeheader()
        writer.writerows([{"gene_symbol": "POOL_A"}, {"gene_symbol": "POOL_B"}])

    checkpoint = tmp_path / "candidate_table_breast.checkpoint.jsonl"
    def record(gene, values):
        return {"format_version": 5, "sample_n": None, "gene_symbol": gene, "cancer": "breast",
                "per_cell": [{"total_abs_without_self": value} for value in values]}
    with checkpoint.open("w", encoding="utf-8") as output:
        for gene, value in (("POOL_A", 1.0), ("POOL_B", 2.0), ("NEW_GENE", 3.0)):
            output.write(json.dumps(record(gene, [value] * 9)) + "\n")
    row = {}
    assert builder._apply_pool_relative_rank(row, "NEW_GENE") is True
    assert row["rank_pct_mean"] == 1.0
    assert row["rank_pct_std"] == 0.0
    assert row["tsi_target"] == 1.0
    assert row["tsi_band"] == "high"
