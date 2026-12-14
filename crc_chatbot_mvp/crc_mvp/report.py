def build_user_report(impact_df):
    report = {}

    if impact_df is None or impact_df.empty:
        report["overall_summary"] = (
            "No variants were found in regulatory regions of known colorectal cancer–associated genes "
            "based on the current screening criteria."
        )

        report["top_findings"] = []

        report["limitations"] = [
            "Only promoter regions of CRC-associated genes were screened.",
            "This tool does not analyze coding regions, structural variants, or non-promoter regulatory elements.",
            "This screening is not diagnostic and cannot determine cancer risk."
        ]

        report["suggested_next_steps"] = [
            "If you have personal or family history concerns, discuss results with a genetic counselor or physician.",
            "Consider clinical-grade genetic testing for comprehensive analysis."
        ]

        report["QC_notes"] = []

        return report

    genes = impact_df["gene_symbol"].unique().tolist()

    report["overall_summary"] = (
        f"{len(impact_df)} variant(s) were found within promoter regions of genes that have been associated "
        f"with colorectal cancer in expression studies. These findings represent possible regulatory signals, "
        f"not a diagnosis."
    )

    # Higher delta = ALT makes the promoter less plausible to the model (manuscript Eq 2)
    top = impact_df.sort_values("delta", ascending=False).head(5)

    report["top_findings"] = [
        f"Variant {row['variant_id']} maps to the promoter region of {row['gene_symbol']}."
        for _, row in top.iterrows()
    ]

    report["limitations"] = [
        "This screening only evaluates promoter regions of a subset of CRC-associated genes.",
        "No coding mutations, copy number changes, or structural variants are assessed.",
        "Regulatory impact is inferred and not experimentally validated.",
        "Results do not indicate disease presence or probability."
    ]

    report["suggested_next_steps"] = [
        "If you are concerned about colorectal cancer risk, consult a genetic counselor or healthcare professional.",
        "Discuss whether clinical genetic testing or routine CRC screening is appropriate for you.",
        "Use this information as educational support, not medical advice."
    ]

    report["QC_notes"] = []

    return report
