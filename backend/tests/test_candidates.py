import csv

import main
import pytest
from fastapi import HTTPException
from models import CandidateDossierResponse, CandidateRowModel, CandidateTableResponse


FIELDS = [
    "gene_symbol", "simulated", "cancer", "coverage", "network_centrality", "cheap_score",
    "impact_score", "delta_bc_rank", "delta_bc_total_abs",
    "rwr_total_abs_delta", "rwr_total_abs_delta_with_self", "rwr_self_abs_delta",
    "rwr_n_shifted", "rwr_n_shifted_1e4_max",
    "rwr_n_shifted_5pct_max", "rwr_n_shifted_10pct_max",
    "rwr_participation_ratio_mean", "rwr_participation_ratio_std",
    "rank_pct_mean", "rank_pct_std", "tsi_target", "tsi_band", "median_tpm",
    "rwr_total_abs_delta_degree_resid_pct", "impact_score_degree_resid_pct",
    "rank_pct_mean_degree_resid_pct",
    "expression_source", "n_interactions", "drug_names", "has_approved_drug",
    "top50_signed_response_genes", "degree", "sample_stratum", "is_seed", "is_top_degree",
]


def _resolve_without_event_loop(coroutine):
    try:
        coroutine.send(None)
    except StopIteration as complete:
        return complete.value
    raise AssertionError("Candidate route unexpectedly yielded")


def _write_candidate_csv(path, count):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS)
        writer.writeheader()
        for index in range(count):
            imputed_knn_row = path.name == "candidate_table_breast_imputed.csv" and index == 0
            writer.writerow({
                "simulated": "true", "cancer": "breast", "coverage": "imputed" if imputed_knn_row else "observed",
                "network_centrality": "0.125", "cheap_score": "0.75",
                "gene_symbol": f"G{index}", "impact_score": "1.25",
                "delta_bc_rank": str(index + 1), "delta_bc_total_abs": "0.125",
                "rwr_total_abs_delta": "0.25", "rwr_n_shifted": "3",
                "rwr_total_abs_delta_with_self": "0.3", "rwr_self_abs_delta": "0.05",
                "rwr_n_shifted_1e4_max": "2",
                "rwr_n_shifted_5pct_max": "1", "rwr_n_shifted_10pct_max": "1",
                "rwr_participation_ratio_mean": "2.5", "rwr_participation_ratio_std": "0.1",
                "rank_pct_mean": "0.75", "rank_pct_std": "0.05",
                "tsi_target": "0.5", "tsi_band": "medium",
                "rwr_total_abs_delta_degree_resid_pct": "0.6",
                "impact_score_degree_resid_pct": "0.4",
                "rank_pct_mean_degree_resid_pct": "0.7",
                "median_tpm": "" if imputed_knn_row else "12.75",
                "expression_source": "imputed_knn" if imputed_knn_row else "observed", "n_interactions": "2",
                "drug_names": "Drug A|Drug B", "has_approved_drug": "true",
                "top50_signed_response_genes": "[]",
                "degree": "7", "sample_stratum": "seed", "is_seed": "true",
                "is_top_degree": "false",
            })


def test_candidate_endpoints_return_typed_rows_and_distinct_coverage_sets(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    output_dir = backend / "data" / "analysis_outputs"
    _write_candidate_csv(output_dir / "candidate_table_breast_imputed.csv", 881)
    _write_candidate_csv(output_dir / "candidate_table_breast_observed.csv", 856)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()

    imputed = _resolve_without_event_loop(main.candidate_table("imputed"))
    observed = _resolve_without_event_loop(main.candidate_table("observed"))
    assert isinstance(imputed, CandidateTableResponse)
    assert isinstance(imputed.rows[0], CandidateRowModel)
    assert imputed.count == 881
    assert observed.count == 856
    assert {row.gene_symbol for row in imputed.rows} != {row.gene_symbol for row in observed.rows}
    assert imputed.rows[0].impact_score == 1.25
    assert isinstance(imputed.rows[0].impact_score, float)
    assert isinstance(imputed.rows[0].delta_bc_rank, int)
    assert isinstance(imputed.rows[0].rwr_n_shifted, int)
    assert isinstance(imputed.rows[0].rwr_n_shifted_5pct_max, int)
    assert isinstance(imputed.rows[0].rwr_n_shifted_10pct_max, int)
    assert isinstance(imputed.rows[0].rwr_participation_ratio_mean, float)
    assert imputed.rows[0].expression_source == "imputed_knn"
    assert imputed.rows[0].median_tpm is None
    assert isinstance(imputed.rows[0].rank_pct_mean_degree_resid_pct, float)
    assert isinstance(imputed.rows[0].tsi_target, float)
    assert imputed.rows[0].tsi_band == "medium"
    assert isinstance(imputed.rows[0].rank_pct_mean, float)
    assert isinstance(imputed.rows[0].rwr_self_abs_delta, float)
    assert imputed.rows[0].median_tpm is None
    assert isinstance(observed.rows[0].median_tpm, float)
    assert imputed.rows[0].drug_names == ["Drug A", "Drug B"]
    assert imputed.rows[0].has_approved_drug is True

    dossier = _resolve_without_event_loop(main.candidate_dossier("g880", "imputed"))
    assert isinstance(dossier, CandidateDossierResponse)
    assert dossier.gene_symbol == "G880"
    assert dossier.coverage == "imputed"


def test_candidate_routes_handle_missing_tables_and_small_coverage_fixtures(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    output_dir = backend / "data" / "analysis_outputs"
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()

    with pytest.raises(HTTPException) as missing_list:
        _resolve_without_event_loop(main.candidate_table("observed"))
    assert missing_list.value.status_code == 503
    with pytest.raises(HTTPException) as missing_gene:
        _resolve_without_event_loop(main.candidate_dossier("A", "imputed"))
    assert missing_gene.value.status_code == 503

    _write_candidate_csv(output_dir / "candidate_table_breast_imputed.csv", 3)
    _write_candidate_csv(output_dir / "candidate_table_breast_observed.csv", 2)
    imputed = _resolve_without_event_loop(main.candidate_table("imputed"))
    observed = _resolve_without_event_loop(main.candidate_table("observed"))
    assert [row.gene_symbol for row in imputed.rows] == ["G0", "G1", "G2"]
    assert [row.gene_symbol for row in observed.rows] == ["G0", "G1"]
    assert {row.gene_symbol for row in imputed.rows} != {row.gene_symbol for row in observed.rows}
    assert isinstance(imputed.rows[0].rwr_total_abs_delta, float)
    assert isinstance(imputed.rows[0].n_interactions, int)
    dossier = _resolve_without_event_loop(main.candidate_dossier("g2", "imputed"))
    assert isinstance(dossier, CandidateDossierResponse)
    assert dossier.gene_symbol == "G2"
    assert isinstance(dossier.impact_score, float)


def test_unsimulated_cheap_rows_expose_null_simulation_metrics(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    output_dir = backend / "data" / "analysis_outputs"
    output_dir.mkdir(parents=True)
    path = output_dir / "candidate_table_breast_imputed.csv"
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerow({"gene_symbol": "UNSIMULATED", "simulated": "false", "cancer": "breast",
                         "coverage": "imputed", "degree": "3", "network_centrality": "0.2",
                         "cheap_score": "0.4", "median_tpm": "", "expression_source": "imputed_knn",
                         "is_seed": "false", "n_interactions": "0", "drug_names": "",
                         "has_approved_drug": "false"})
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()
    response = _resolve_without_event_loop(main.candidate_table("imputed"))
    row = response.rows[0]
    assert row.simulated is False
    assert row.degree == 3
    assert row.median_tpm is None
    assert row.impact_score is None
    assert row.rwr_total_abs_delta is None
    assert row.rank_pct_mean is None
    assert "pool" in response.simulation_scope


def test_single_gene_simulation_route_uses_live_builder(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    output_dir = backend / "data" / "analysis_outputs"
    _write_candidate_csv(output_dir / "candidate_table_breast_observed.csv", 1)
    path = output_dir / "candidate_table_breast_observed.csv"
    with path.open(newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    rows[0]["simulated"] = "false"
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()
    calls = []
    import pipeline.build_candidate_table as builder
    def simulate_and_persist(gene, coverage, cancer="breast"):
        calls.append((gene, coverage, cancer))
        with path.open(newline="", encoding="utf-8") as source:
            current = list(csv.DictReader(source))
        current[0]["simulated"] = "true"
        current[0]["impact_score"] = "4.5"
        for field in ("delta_bc_rank", "rank_pct_mean", "rank_pct_std", "tsi_target", "tsi_band",
                      "rwr_total_abs_delta_degree_resid_pct", "impact_score_degree_resid_pct",
                      "rank_pct_mean_degree_resid_pct"):
            current[0][field] = ""
        with path.open("w", newline="", encoding="utf-8") as output:
            writer = csv.DictWriter(output, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(current)
    monkeypatch.setattr(builder, "simulate_single_gene", simulate_and_persist)
    async def run_inline(function, *args, **kwargs):
        return function(*args, **kwargs)
    monkeypatch.setattr(main, "run_in_threadpool", run_inline)
    response = _resolve_without_event_loop(main.simulate_candidate("g0", "observed"))
    assert calls == [("G0", "observed", "breast")]
    assert response.gene_symbol == "G0"
    assert response.simulated is True
    assert response.rank_pct_mean is None
    cached = _resolve_without_event_loop(main.simulate_candidate("g0", "observed"))
    assert cached.impact_score == 4.5
    assert len(calls) == 1


def test_single_gene_simulation_returns_404_for_unknown_gene(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    output_dir = backend / "data" / "analysis_outputs"
    _write_candidate_csv(output_dir / "candidate_table_breast_observed.csv", 1)
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    main._CANDIDATE_TABLE_CACHE.clear()
    with pytest.raises(HTTPException) as unknown:
        _resolve_without_event_loop(main.simulate_candidate("missing", "observed"))
    assert unknown.value.status_code == 404


def test_candidate_pool_csv_returns_503_until_pool_exists(tmp_path, monkeypatch):
    backend = tmp_path / "backend"
    monkeypatch.setattr(main, "__file__", str(backend / "main.py"))
    with pytest.raises(HTTPException) as missing_pool:
        _resolve_without_event_loop(main.candidate_pool_csv("observed"))
    assert missing_pool.value.status_code == 503





def test_single_gene_pool_rank_uses_stored_cell_distribution(tmp_path, monkeypatch):
    import json
    import pipeline.build_candidate_table as builder

    monkeypatch.setattr(builder, "OUTPUT_DIR", tmp_path)
    pool_path = tmp_path / "candidate_table_breast_observed_pool.csv"
    with pool_path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=["gene_symbol"])
        writer.writeheader()
        writer.writerows([{"gene_symbol": "POOL_A"}, {"gene_symbol": "POOL_B"}])

    checkpoint = tmp_path / "candidate_table_breast_observed.jsonl"
    def record(gene, values):
        return {"format_version": 4, "coverage": "observed", "sample_n": None,
                "gene_symbol": gene, "cancer": "breast",
                "per_cell": [{"total_abs_without_self": value} for value in values]}
    with checkpoint.open("w", encoding="utf-8") as output:
        for gene, value in (("POOL_A", 1.0), ("POOL_B", 2.0), ("NEW_GENE", 3.0)):
            output.write(json.dumps(record(gene, [value] * 9)) + "\n")

    row = {}
    assert builder._apply_pool_relative_rank(row, "NEW_GENE", "observed") is True
    assert row["rank_pct_mean"] == 1.0
    assert row["rank_pct_std"] == 0.0
    assert row["tsi_target"] == 1.0
    assert row["tsi_band"] == "high"
