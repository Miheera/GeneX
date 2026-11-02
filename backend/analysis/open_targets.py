"""Rank graph genes by weighted betweenness and annotate DGIdb claims."""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

import networkx as nx

try:
    import perturbation
except ModuleNotFoundError:
    import sys
    sys.path.insert(0, str(Path(__file__).parents[1]))
    import perturbation

METHODOLOGY_NOTE = (
    "Genes are ranked by sampled-source weighted betweenness centrality, a network-position score. "
    "This is not a knockout-impact calculation or evidence of drug efficacy. "
    "A DGIdb interaction indicates that at least one aggregated source reports a drug-gene interaction claim. "
    "It does not establish clinical efficacy, suitability for this cancer type, or an effective treatment. "
    "Conversely, no DGIdb interaction in this dataset does not mean that a gene is intrinsically undruggable "
    "or untreatable; it only means no interaction claim was found in the imported DGIdb data."
)
OUTPUT_COLUMNS = [
    "group", "rank", "gene_symbol", "structural_score", "ranking_method", "n_interactions",
    "drug_names", "has_approved_drug", "n_sources", "sources", "annotation_status", "methodology_note",
]
_STRUCTURAL_CACHE_KEY: str | None = None
_STRUCTURAL_CACHE: dict[str, float] = {}


def _annotations(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"DGIdb annotations are not available: {path}")
    with path.open(newline="", encoding="utf-8") as input_file:
        # The normalized current export is TSV; accept the legacy CSV as well.
        sample = input_file.read(4096)
        input_file.seek(0)
        delimiter = "\t" if "\t" in sample else ","
        reader = csv.DictReader(input_file, delimiter=delimiter)
        required = {"gene_symbol", "n_interactions", "drug_names", "has_approved_drug", "n_sources", "sources"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("DGIdb annotations file has an invalid schema")
        return {
            row["gene_symbol"].strip().upper(): row
            for row in reader
            if row.get("gene_symbol", "").strip()
        }


def _annotation_record(gene: str, annotation: dict[str, str] | None) -> dict[str, object]:
    """Normalize one annotation row, including the no-match left-join case."""
    if annotation is None:
        return {
            "gene_symbol": gene, "n_interactions": 0, "drug_names": [],
            "has_approved_drug": False, "n_sources": 0, "sources": "",
            "annotation_status": "not_annotated",
        }
    drug_names = [name for name in (annotation.get("drug_names") or "").split("|") if name]
    return {
        "gene_symbol": gene,
        "n_interactions": int(annotation.get("n_interactions") or 0),
        "drug_names": drug_names,
        "has_approved_drug": (annotation.get("has_approved_drug") or "").strip().casefold() in {"true", "1", "yes"},
        "n_sources": int(annotation.get("n_sources") or 0),
        "sources": annotation.get("sources") or "",
        "annotation_status": "annotated",
    }


def _structural_scores(graph: nx.Graph) -> dict[str, float]:
    global _STRUCTURAL_CACHE_KEY, _STRUCTURAL_CACHE
    signature_rows = [
        (str(node),)
        for node in graph.nodes
    ]
    signature_rows.extend(
        (min(str(a), str(b)), max(str(a), str(b)),
         float(attrs.get("path_weight", 1.0)), float(attrs.get("weight", 1.0)))
        for a, b, attrs in graph.edges(data=True)
    )
    signature = hashlib.sha256(
        repr(sorted(signature_rows)).encode("utf-8")
    ).hexdigest()
    if signature == _STRUCTURAL_CACHE_KEY:
        return dict(_STRUCTURAL_CACHE)

    # The app startup has already computed this sampled-source centrality for
    # the loaded graph. Reuse it instead of running hundreds of knockout
    # shortest-path analyses on every annotation request.
    scores = {str(gene): float(score) for gene, score in perturbation._baseline_bc.items()}
    if set(scores) != set(map(str, graph.nodes)):
        scores = {
            str(gene): float(score)
            for gene, score in perturbation.approximate_betweenness(graph).items()
        }
    _STRUCTURAL_CACHE_KEY = signature
    _STRUCTURAL_CACHE = scores
    return dict(scores)


def open_targets(
    graph: nx.Graph,
    annotation_path: Path,
    top_n: int = 20,
    *,
    output_path: Path | None = None,
) -> dict[str, object]:
    """Rank weighted betweenness and split genes by DGIdb claim presence."""
    if type(top_n) is not int or top_n <= 0:
        raise ValueError("top_n must be a positive integer")
    if output_path is None:
        output_path = Path(__file__).parents[1] / "data" / "analysis_outputs" / "open_targets.csv"
    annotations = _annotations(annotation_path)
    scores = _structural_scores(graph)
    # Materialize the left-join across every graph node, not just the rows
    # present in the smaller DGIdb annotation file.
    joined = {
        str(gene): {**_annotation_record(str(gene), annotations.get(str(gene).upper())),
                    "structural_score": scores[str(gene)]}
        for gene in graph.nodes
    }
    ranked = sorted(scores, key=lambda gene: (-scores[gene], gene))[:top_n]
    rows = []
    for rank, gene in enumerate(ranked, start=1):
        annotation = joined[gene]
        group = "druggable" if annotation["n_interactions"] > 0 else "open_targets"
        rows.append({
            "group": group, "rank": rank, "gene_symbol": gene, "structural_score": scores[gene],
            "ranking_method": "weighted_betweenness", "n_interactions": annotation["n_interactions"],
            "drug_names": annotation["drug_names"], "has_approved_drug": annotation["has_approved_drug"],
            "n_sources": annotation["n_sources"], "sources": annotation["sources"],
            "annotation_status": annotation["annotation_status"],
            "methodology_note": METHODOLOGY_NOTE,
        })
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()
        writer.writerows({**row, "drug_names": "|".join(row["drug_names"])} for row in rows)
    return {
        "ranking_method": "weighted_betweenness", "top_n": len(ranked),
        "druggable": [row for row in rows if row["group"] == "druggable"],
        "open_targets": [row for row in rows if row["group"] == "open_targets"],
        "annotation_unavailable": [row for row in rows if row["annotation_status"] == "not_annotated"],
        "gene_annotations": joined,
        "methodology_note": METHODOLOGY_NOTE,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--top-n", type=int, default=20)
    data_dir = Path(__file__).parents[1] / "data" / "processed"
    default_annotations = data_dir / "dgidb_annotations.tsv"
    if not default_annotations.exists():
        default_annotations = data_dir / "dgidb_gene_annotations.csv"
    parser.add_argument("--annotations-path", type=Path, default=default_annotations)
    parser.add_argument("--output-path", type=Path, default=Path(__file__).parents[1] / "data" / "analysis_outputs" / "open_targets.csv")
    args = parser.parse_args()
    import graph_loader
    open_targets(graph_loader.load_graph(), args.annotations_path, args.top_n, output_path=args.output_path)


if __name__ == "__main__":
    main()
