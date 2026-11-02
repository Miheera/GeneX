"""Two-page PDF target nomination brief rendering."""
from __future__ import annotations

from html import escape
from io import BytesIO


def build_dossier_pdf(candidate, *, cancer_label: str) -> bytes:
    try:
        from reportlab.lib import colors
        from reportlab.lib.enums import TA_CENTER
        from reportlab.lib.pagesizes import letter
        from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
        from reportlab.lib.units import inch
        from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle
    except ImportError as exc:  # pragma: no cover - depends on deployment extras
        raise RuntimeError("PDF export requires reportlab. Install backend/requirements.txt and restart GenX.") from exc

    output = BytesIO()
    doc = SimpleDocTemplate(
        output, pagesize=letter, rightMargin=.62 * inch, leftMargin=.62 * inch,
        topMargin=.58 * inch, bottomMargin=.58 * inch, title=f"GenX Target Nomination Brief — {candidate.gene_symbol}",
        author="GenX Cancer Network Workbench",
    )
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle(name="BriefTitle", parent=styles["Title"], fontSize=19, leading=23,
                              textColor=colors.HexColor("#173b8f"), alignment=TA_CENTER, spaceAfter=7))
    styles.add(ParagraphStyle(name="SectionHead", parent=styles["Heading2"], fontSize=12, leading=15,
                              textColor=colors.HexColor("#173b8f"), spaceBefore=7, spaceAfter=5))
    styles.add(ParagraphStyle(name="SmallBody", parent=styles["BodyText"], fontSize=8.5, leading=12, spaceAfter=4))
    styles.add(ParagraphStyle(name="Footnote", parent=styles["BodyText"], fontSize=7.5, leading=10,
                              textColor=colors.HexColor("#526174")))

    def text(value):
        return "—" if value is None or value == "" else escape(str(value))

    drug_names = ", ".join(candidate.drug_names or []) or "No DGIdb drug names in the cohort annotation file"
    if len(drug_names) > 950:
        drug_names = drug_names[:947] + "..."
    metrics = [
        ["Measure", "Value", "Interpretation"],
        ["TCGA median expression", f"{text(candidate.median_tpm)} TPM", "Cohort-level expression summary"],
        ["Knockout impact (ΔE%)", f"{text(candidate.impact_score)}%" if candidate.simulated else "Not simulated", "Change in global network efficiency"],
        ["RWR diffusion impact (Δr)", text(candidate.rwr_total_abs_delta) if candidate.simulated else "Not simulated", "Aggregate absolute restart-walk flux shift"],
        ["Target Stability Index", f"{text(candidate.tsi_target)} ({text(candidate.tsi_band)})" if candidate.tsi_target is not None else "Not simulated", "Stability across configured model scenarios"],
        ["Network degree", text(candidate.degree), "Number of observed graph neighbors"],
        ["DGIdb interactions", text(candidate.n_interactions), "Database claims; not cancer-specific evidence"],
        ["Approved-drug annotation", "Yes" if candidate.has_approved_drug else "No", "DGIdb regulatory annotation flag"],
    ]
    table = Table(metrics, colWidths=[1.55 * inch, 1.65 * inch, 3.5 * inch], repeatRows=1)
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#eaf0fe")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.HexColor("#173b8f")),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8), ("LEADING", (0, 0), (-1, -1), 10),
        ("GRID", (0, 0), (-1, -1), .35, colors.HexColor("#d7dfeb")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f7f9fc")]),
        ("LEFTPADDING", (0, 0), (-1, -1), 6), ("RIGHTPADDING", (0, 0), (-1, -1), 6),
        ("TOPPADDING", (0, 0), (-1, -1), 6), ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
    ]))
    story = [
        Paragraph("Target Nomination Brief", styles["BriefTitle"]),
        Paragraph(f"<b>{text(candidate.gene_symbol)}</b> · {text(cancer_label)}", styles["Heading2"]),
        Paragraph("Computational research summary for experimental review", styles["SmallBody"]),
        Paragraph("Candidate profile", styles["SectionHead"]), table,
        Spacer(1, 9), Paragraph("Drug interaction annotations", styles["SectionHead"]),
        Paragraph(text(drug_names), styles["SmallBody"]),
        Paragraph("Expression provenance: TCGA median TPM recorded for this cohort. Gene-drug annotations are imported DGIdb interaction claims; they do not establish cancer-specific efficacy, clinical-trial status, or treatment suitability.", styles["Footnote"]),
        PageBreak(),
        Paragraph("Review Notes &amp; Methods", styles["BriefTitle"]),
        Paragraph("How to interpret this brief", styles["SectionHead"]),
        Paragraph("GenX prioritizes candidates for downstream experiments using a tissue-weighted protein association graph. The graph is static during random-walk perturbation analyses. Results are computational hypotheses and are not clinical predictions.", styles["SmallBody"]),
        Paragraph("Reported calculations", styles["SectionHead"]),
        Paragraph("• Tissue conductance is derived from STRING confidence and the arithmetic mean of endpoint expression values, with expression bounded to the configured range. • ΔE% is the percent change in global efficiency after virtual node removal. • Δr is the aggregate absolute change in random-walk-with-restart flux on the fixed graph. • TSI summarizes rank stability across the configured parameter scenarios and is available only for precomputed pool targets.", styles["SmallBody"]),
        Paragraph("Limitations", styles["SectionHead"]),
        Paragraph("STRING edges represent association evidence, not necessarily direct or directional signaling. Expression is a cohort summary, not a patient-specific measurement. Graph topology, candidate-pool selection, solver settings, and source-data coverage affect rankings. DGIdb annotations aggregate reported interactions and should be independently reviewed before experimental or translational use.", styles["SmallBody"]),
        Spacer(1, 20),
        Paragraph(f"Generated by GenX Cancer Network Workbench · Candidate {text(candidate.gene_symbol)} · Cohort {text(cancer_label)}", styles["Footnote"]),
    ]

    def footer(canvas, document):
        canvas.saveState()
        canvas.setStrokeColor(colors.HexColor("#d7dfeb"))
        canvas.line(.62 * inch, .42 * inch, letter[0] - .62 * inch, .42 * inch)
        canvas.setFont("Helvetica", 7.5)
        canvas.setFillColor(colors.HexColor("#526174"))
        canvas.drawRightString(letter[0] - .62 * inch, .25 * inch, f"Page {document.page} of 2")
        canvas.restoreState()

    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    return output.getvalue()
