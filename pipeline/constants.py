STEP_DIRS = {
    0: "00_config",
    1: "01_raw_geo",
    2: "02_parsed_geo",
    3: "03_expr_probe",
    4: "04_expr_gene",
    5: "05_clinical",
    6: "06_de",
    7: "07_signatures",
    8: "08_promoters",
    9: "09_evo2_requests",
    10: "10_evo2_responses",
    11: "11_evo2_scores",
}

# Consensus Molecular Subtypes (Guinney et al. 2015). Labels for GSE39582 samples
# come from the CRC Subtyping Consortium file cms_labels_public_all.txt (Synapse syn4978511).
SUBTYPES = ["CMS1", "CMS2", "CMS3", "CMS4"]
