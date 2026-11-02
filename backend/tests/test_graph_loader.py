import csv
import gzip
import json
import tempfile
from pathlib import Path

import pytest

from graph_loader import (DEFAULT_SEED_CONFIG_PATH, build_tissue_weighted_graph,
                          build_tissue_weighted_graph_from_string,
                          load_cancer_config, _read_expression)


@pytest.fixture
def tmp_path():
    # The managed Windows runner denies pytest's default system-temp location;
    # keep these small fixtures inside the repository and remove them on exit.
    with tempfile.TemporaryDirectory(prefix="genx-graph-loader-", dir=Path(__file__).resolve().parents[2]) as directory:
        yield Path(directory)


def _write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.writer(destination)
        writer.writerow(header)
        writer.writerows(rows)


def test_cancer_seed_config_matches_the_checked_in_seed_source():
    with DEFAULT_SEED_CONFIG_PATH.open(encoding="utf-8") as source:
        checked_in = json.load(source)
    assert load_cancer_config("breast")["seed_genes"] == checked_in["seed_genes"]


def test_arithmetic_tissue_weighting_and_missing_expression_rejection(tmp_path):
    nodes = tmp_path / "nodes.csv"
    edges = tmp_path / "edges.csv"
    expression = tmp_path / "expression.csv"
    _write_csv(nodes, ["gene_symbol"], [["A"], ["B"], ["MISSING"]])
    _write_csv(edges, ["gene1", "gene2", "confidence_score"], [["A", "B", 900], ["A", "MISSING", 900]])
    _write_csv(expression, ["gene_symbol", "TPM"], [["A", 0], ["B", 10], ["MISSING", 5]])

    arithmetic = build_tissue_weighted_graph(nodes, edges, expression, weighting_mode="arithmetic")
    assert arithmetic["A"]["B"]["weight"] == pytest.approx(0.9 * (0.01 + 1.0) / 2)
    assert arithmetic["A"]["B"]["path_weight"] == pytest.approx(1 / arithmetic["A"]["B"]["weight"])
    missing_expression = tmp_path / "missing_expression.csv"
    _write_csv(missing_expression, ["gene_symbol", "TPM"], [["A", 0], ["B", 10]])
    with pytest.raises(ValueError, match="Expression values missing"):
        build_tissue_weighted_graph(nodes, edges, missing_expression)


def test_supported_expression_transforms_map_into_floor_to_one(tmp_path):
    expression = tmp_path / "expression.csv"
    _write_csv(expression, ["gene_symbol", "TPM"], [["A", 0], ["B", 3], ["C", 15]])
    for transform in ("minmax", "log2_tpm", "rank"):
        values = _read_expression(expression, transform)
        assert min(values.values()) == pytest.approx(0.01)
        assert max(values.values()) == pytest.approx(1.0)


def test_raw_string_rebuild_is_deterministic_and_keeps_only_max_pair_score(tmp_path):
    nodes = tmp_path / "nodes.csv"
    expression = tmp_path / "expression.csv"
    info = tmp_path / "9606.protein.info.v12.0.txt.gz"
    links = tmp_path / "9606.protein.links.v12.0.txt.gz"
    _write_csv(nodes, ["gene_symbol"], [["A"], ["B"], ["ISOLATED"]])
    _write_csv(expression, ["gene_symbol", "TPM"], [["A", 1], ["B", 1], ["ISOLATED", 1]])
    with gzip.open(info, "wt", encoding="utf-8") as target:
        target.write("#string_protein_id\tpreferred_name\tprotein_size\tannotation\n")
        target.write("9606.P1\tA\t1\tA\n9606.P2\tB\t1\tB\n9606.P3\tOUTSIDE\t1\tX\n")
    with gzip.open(links, "wt", encoding="utf-8") as target:
        target.write("protein1 protein2 combined_score\n")
        target.write("9606.P1 9606.P2 920\n9606.P1 9606.P2 990\n9606.P1 9606.P3 999\n")
    first = build_tissue_weighted_graph_from_string(nodes, links, info, expression)
    second = build_tissue_weighted_graph_from_string(nodes, links, info, expression)
    assert list(first.nodes) == list(second.nodes)
    assert first.number_of_nodes() == 3
    assert first.number_of_edges() == 1
    assert first["A"]["B"]["confidence_score"] == 990
    assert first["A"]["B"]["weight"] == pytest.approx(0.99)
