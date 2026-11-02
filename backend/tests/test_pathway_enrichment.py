import re

import pytest

from analysis.pathway_enrichment import enrich_pathways
from analysis.dossier_pdf import build_dossier_pdf
from models import CandidateRowModel


def test_reactome_overrepresentation_uses_graph_universe_and_bh(tmp_path):
    gmt = tmp_path / "reactome.gmt"
    gmt.write_text(
        "DNA_REPAIR\tR-HSA-123\tBRCA1\tBRCA2\tRAD51\tATM\n"
        "CELL_CYCLE\tR-HSA-456\tCDK1\tCDK2\tCCNE1\tRB1\n",
        encoding="utf-8",
    )
    result = enrich_pathways(
        ["brca1", "BRCA2", "NOT_IN_GRAPH"],
        {"BRCA1", "BRCA2", "RAD51", "ATM", "CDK1", "CDK2", "CCNE1", "RB1"},
        path=gmt,
    )
    assert len(result) == 1
    assert result[0]["pathway"] == "DNA_REPAIR"
    assert result[0]["overlapping_genes"] == ["BRCA1", "BRCA2"]
    assert result[0]["query_size"] == 2
    assert 0 <= result[0]["q_value"] <= 1


def test_target_nomination_pdf_is_two_pages():
    candidate = CandidateRowModel(
        gene_symbol="EGFR", simulated=True, impact_score=2.3,
        rwr_total_abs_delta=0.0012, tsi_target=0.91, tsi_band="high",
        median_tpm=23.1, degree=17, n_interactions=5,
        drug_names=["Drug A", "Drug B"], has_approved_drug=True,
    )
    pdf = build_dossier_pdf(candidate, cancer_label="Lung Adenocarcinoma (LUAD)")
    assert pdf.startswith(b"%PDF-")
    assert len(re.findall(rb"/Type\s*/Page\b", pdf)) == 2
