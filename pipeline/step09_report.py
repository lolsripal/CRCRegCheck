import json
import pandas as pd
from reportlab.lib.pagesizes import LETTER
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak
)
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.colors import black, grey

def run(args, ctx, logger):
    reports = ctx.reports_dir
    run_name = ctx.run_dir.name

    clinical = pd.read_csv(ctx.step_dir(5) / "clinical_clean.tsv", sep="\t")
    subtype_counts = clinical["subtype"].value_counts().to_dict()
    n_samples = int(clinical.shape[0])

    de_counts = {}
    for f in ctx.step_dir(6).glob("DE_*.tsv.gz"):
        df = pd.read_csv(f, sep="\t")
        de_counts[f.name.replace("DE_", "").replace(".tsv.gz", "")] = int((df["qval"] < 0.05).sum())

    prom_path = ctx.step_dir(8) / "promoters.tsv"
    n_promoters = int(pd.read_csv(prom_path, sep="\t").shape[0]) if prom_path.exists() and prom_path.stat().st_size > 0 else 0

    score_path = ctx.step_dir(11) / "score_table.tsv"
    n_scored = int(pd.read_csv(score_path, sep="\t").shape[0]) if score_path.exists() and score_path.stat().st_size > 0 else 0

    evo2_success_rate = round(100.0 * n_scored / n_promoters, 2) if n_promoters > 0 else 0.0

    summary = {
        "run": run_name,
        "samples_retained": n_samples,
        "subtype_counts": subtype_counts,
        "de_gene_counts_q05": de_counts,
        "promoters_fetched": n_promoters,
        "evo2_scored": n_scored,
        "evo2_success_rate_percent": evo2_success_rate,
    }

    (reports / "run_summary.json").write_text(json.dumps(summary, indent=2))

    md = f"""# Colorectal Cancer Regulatory Analysis Report

## Run
- **Run ID:** {run_name}

## Dataset
- **GEO Series:** GSE39582
- **Platform:** GPL570
- **Samples retained:** {n_samples}

## Subtype distribution
"""
    for k, v in subtype_counts.items():
        md += f"- **{k}:** {v}\n"

    md += "\n## Differential Expression (FDR < 0.05)\n"
    for k, v in de_counts.items():
        md += f"- **{k}:** {v} genes\n"

    md += f"""
## Promoter Retrieval
- Promoters fetched: {n_promoters}

## Evo2 Scoring
- Promoters scored: {n_scored}
- Success rate: {evo2_success_rate}%
"""

    (reports / "run_summary.md").write_text(md)

    pdf_path = reports / "run_summary.pdf"
    doc = SimpleDocTemplate(
        str(pdf_path),
        pagesize=LETTER,
        rightMargin=50,
        leftMargin=50,
        topMargin=50,
        bottomMargin=50,
    )

    styles = getSampleStyleSheet()
    styles["Title"].alignment = TA_CENTER

    story = []

    story.append(Paragraph("Colorectal Cancer Regulatory Analysis Report", styles["Title"]))
    story.append(Spacer(1, 20))
    story.append(Paragraph(f"<b>Run ID:</b> {run_name}", styles["Normal"]))
    story.append(Spacer(1, 30))

    story.append(Paragraph("<b>Dataset</b>", styles["Heading2"]))
    story.append(Spacer(1, 8))
    story.append(Paragraph("GEO Series: GSE39582", styles["Normal"]))
    story.append(Paragraph("Platform: GPL570", styles["Normal"]))
    story.append(Paragraph(f"Samples retained: {n_samples}", styles["Normal"]))
    story.append(Spacer(1, 20))

    story.append(Paragraph("<b>Subtype Distribution</b>", styles["Heading2"]))
    table_data = [["Subtype", "Sample Count"]] + [[k, v] for k, v in subtype_counts.items()]
    table = Table(table_data, hAlign="LEFT")
    table.setStyle(TableStyle([
        ("GRID", (0,0), (-1,-1), 0.5, grey),
        ("BACKGROUND", (0,0), (-1,0), grey),
        ("TEXTCOLOR", (0,0), (-1,0), black),
        ("FONT", (0,0), (-1,0), "Helvetica-Bold"),
    ]))
    story.append(Spacer(1, 10))
    story.append(table)
    story.append(Spacer(1, 25))

    story.append(Paragraph("<b>Differential Expression (FDR < 0.05)</b>", styles["Heading2"]))
    de_table_data = [["Subtype", "Significant Genes"]] + [[k, v] for k, v in de_counts.items()]
    de_table = Table(de_table_data, hAlign="LEFT")
    de_table.setStyle(TableStyle([
        ("GRID", (0,0), (-1,-1), 0.5, grey),
        ("BACKGROUND", (0,0), (-1,0), grey),
        ("FONT", (0,0), (-1,0), "Helvetica-Bold"),
    ]))
    story.append(Spacer(1, 10))
    story.append(de_table)
    story.append(Spacer(1, 25))

    story.append(Paragraph("<b>Promoter Retrieval</b>", styles["Heading2"]))
    story.append(Paragraph(f"Promoters fetched: {n_promoters}", styles["Normal"]))
    story.append(Spacer(1, 15))

    story.append(Paragraph("<b>Evo2 Scoring</b>", styles["Heading2"]))
    story.append(Paragraph(f"Promoters scored: {n_scored}", styles["Normal"]))
    story.append(Paragraph(f"Success rate: {evo2_success_rate}%", styles["Normal"]))
    story.append(Spacer(1, 25))

    story.append(Paragraph(
        "This report summarizes a fully reproducible, disk-backed pipeline integrating "
        "gene expression analysis, regulatory DNA sequence retrieval, and Evo2 foundation "
        "model scoring.",
        styles["Normal"]
    ))

    doc.build(story)

    logger.info("Final reports written (JSON, Markdown, PDF)")
