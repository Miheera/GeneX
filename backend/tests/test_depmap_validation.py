import json

import pytest

import main


@pytest.fixture(autouse=True)
def _skip_expensive_app_startup(monkeypatch):
    """Keep endpoint tests focused on artifact routing, not graph precomputation."""
    monkeypatch.setattr(main.auth_module, "initialize_auth_store", lambda: None)
    monkeypatch.setattr(main.graph_loader, "init_graph", lambda: None)
    monkeypatch.setattr(main.perturb_module, "precompute_baseline", lambda _graph: None)


def _call_handler(coroutine):
    """Resolve this non-blocking async route without starting an event loop."""
    iterator = coroutine.__await__()
    try:
        next(iterator)
    except StopIteration as completed:
        return completed.value
    raise AssertionError("DepMap route unexpectedly yielded during direct test")


def _fixture_artifacts(root):
    cohorts = {}
    for name, lineage in (("breast", "BRCA"), ("colorectal", "COADREAD"), ("lung", "LUAD"), ("ovary", "OV"), ("melanoma", "SKCM")):
        metrics = []
        for metric in ("degree_centrality", "betweenness_centrality", "global_efficiency_collapse_abs_pct", "unweighted_rwr_differential_flux", "tissue_weighted_rwr_differential_flux"):
            metrics.append({"metric": metric, "target_count": 2, "spearman_rho": 0.4, "asymptotic_p_value": 0.2,
                            "fdr_q_value": 0.3, "bootstrap_ci_lower": 0.1, "bootstrap_ci_upper": 0.7,
                            "bootstrap_replicates": 10000, "bootstrap_seed": 20260929})
        cohorts[name] = {"lineage": lineage, "nodes": 20, "edges": 30, "metadata_model_count": 8,
                         "represented_model_count": 6, "target_count": 2, "metrics": metrics,
                         "points": [{"gene": "TP53", "global_efficiency_collapse_abs_pct": 0.2,
                                     "degree_centrality": 0.4, "dependency": 0.6, "median_chronos": -0.6, "n_models": 6}]}
    out = root / "validation" / "results"
    out.mkdir(parents=True)
    (out / "multi_cohort_depmap_metrics.json").write_text(json.dumps({"provenance": "DepMap Public 26Q1 Chronos", "cohorts": cohorts}), encoding="utf-8")


def test_depmap_validation_endpoint_serves_each_cohort(tmp_path, monkeypatch):
    backend_dir = tmp_path / "backend"
    backend_dir.mkdir()
    monkeypatch.setattr(main, "__file__", str(backend_dir / "main.py"))
    _fixture_artifacts(tmp_path)
    for cancer, lineage in (("breast", "BRCA"), ("colorectal", "COADREAD"), ("lung", "LUAD"), ("ovary", "OV"), ("melanoma", "SKCM")):
        body = _call_handler(main.depmap_validation_analysis(cancer=cancer))
        assert body["cancer"] == cancer
        assert body["cohort"]["lineage"] == lineage
        assert body["primary"]["N"] == 2
        assert body["degree_baseline"]["spearman_rho"] == 0.4
        assert len(body["metric_summaries"]) == 5
        assert body["points"][0]["gene"] == "TP53"


def test_depmap_validation_endpoint_rejects_unknown_cohort():
    with pytest.raises(main.HTTPException) as raised:
        _call_handler(main.depmap_validation_analysis(cancer="pancreas"))
    assert raised.value.status_code == 422


def test_depmap_validation_endpoint_reports_missing_artifact_cohort(tmp_path, monkeypatch):
    backend_dir = tmp_path / "backend"
    backend_dir.mkdir()
    monkeypatch.setattr(main, "__file__", str(backend_dir / "main.py"))
    _fixture_artifacts(tmp_path)
    artifact = tmp_path / "validation" / "results" / "multi_cohort_depmap_metrics.json"
    document = json.loads(artifact.read_text(encoding="utf-8"))
    document["cohorts"].pop("melanoma")
    artifact.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(main.HTTPException) as raised:
        _call_handler(main.depmap_validation_analysis(cancer="melanoma"))
    assert raised.value.status_code == 404
