"""Evidence classification helpers for model-derived gene-pair synergy."""
from __future__ import annotations

import csv
import os
from pathlib import Path

DATA = Path(__file__).parent / "data" / "processed"
DGIDB_DEFAULT = DATA / "dgidb_gene_annotations.csv"
COMBINATION_DEFAULT = DATA / "combination_drug_interactions.csv"


def _read_dgidb(path: Path) -> dict[str, dict[str, object]]:
    if not path.exists():
        return {}
    with path.open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        required = {"gene_symbol", "drug_names", "n_interactions"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("DGIdb gene annotation file has an invalid schema")
        return {row["gene_symbol"].strip().upper(): {
            "drug_names": [name for name in (row.get("drug_names") or "").split("|") if name],
            "n_interactions": int(row.get("n_interactions") or 0),
        } for row in reader if row.get("gene_symbol", "").strip()}


def classify_pair_evidence(
    gene_a: str,
    gene_b: str,
    *,
    dgidb_path: str | Path = DGIDB_DEFAULT,
    combination_path: str | Path | None = None,
) -> dict[str, object]:
    """Join per-gene DGIdb context and pair-level experimental evidence.

    DGIdb single-target interactions alone never qualify a pair as validated.
    A positive badge requires an explicit pair row in a combination evidence
    table with a recognized affirmative evidence flag/classification.
    """
    a, b = gene_a.strip().upper(), gene_b.strip().upper()
    annotations = _read_dgidb(Path(dgidb_path))
    combo_path = Path(combination_path or os.environ.get(
        "GENX_COMBINATION_EVIDENCE_CSV", COMBINATION_DEFAULT
    ))
    pair_records: list[dict[str, str]] = []
    if combo_path.exists():
        with combo_path.open(newline="", encoding="utf-8-sig") as source:
            reader = csv.DictReader(source)
            if not reader.fieldnames or not {"gene_a", "gene_b"}.issubset(reader.fieldnames):
                raise ValueError("Combination evidence CSV must contain gene_a and gene_b columns")
            for row in reader:
                pair = {row.get("gene_a", "").strip().upper(), row.get("gene_b", "").strip().upper()}
                if pair == {a, b}:
                    pair_records.append(row)
    validated_records = []
    for row in pair_records:
        flag = (row.get("has_prior_experimental_evidence") or "").strip().casefold()
        label = (row.get("evidence_classification") or "").strip().casefold()
        if flag in {"1", "true", "yes"} or label == "validated_combination":
            validated_records.append(row)
    has_evidence = bool(validated_records)
    return {
        "has_prior_experimental_evidence": has_evidence,
        "evidence_classification": "validated_combination" if has_evidence else "computational_candidate_only",
        "gene_drug_annotations": {
            a: annotations.get(a, {"drug_names": [], "n_interactions": 0}),
            b: annotations.get(b, {"drug_names": [], "n_interactions": 0}),
        },
        "combination_evidence": validated_records,
        "combination_evidence_source": str(combo_path) if combo_path.exists() else None,
        "evidence_note": (
            "Explicit pair-level experimental evidence was found in the local combination table."
            if has_evidence else
            "No pair-level experimental validation record was found; single-gene DGIdb drug annotations do not validate a combination."
        ),
    }
