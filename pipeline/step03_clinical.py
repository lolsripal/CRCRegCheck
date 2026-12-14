"""Step 3: clinical annotation and CMS subtype assignment.

GSE39582 itself carries only the Marisa et al. C1-C6 classification. CMS1-4
labels for its samples are taken from the CRC Subtyping Consortium (CRCSC) file
cms_labels_public_all.txt (Synapse syn4978511), passed with --cms_labels.

Tumour samples = GSE39582 samples listed in the CRCSC file (the 19 non-tumoural
mucosa samples are not in it). Tumours whose CMS label is not CMS1-4 (e.g. NOLBL)
are kept as tumours but take no part in the subtype contrasts.
"""

from pathlib import Path

import GEOparse
import pandas as pd

from .constants import SUBTYPES
from .io import save_tsv, write_json

DEFAULT_CMS_COLUMN = "CMS_final_network_plus_RFclassifier_in_nonconsensus_samples"


def load_cms_labels(path, column=DEFAULT_CMS_COLUMN, dataset="gse39582"):
    if path is None or not Path(path).exists():
        raise FileNotFoundError(
            "CMS labels file not found. Download cms_labels_public_all.txt from the CRC "
            "Subtyping Consortium (Synapse syn4978511) and pass it with --cms_labels."
        )
    lab = pd.read_csv(path, sep="\t", dtype=str)
    if "dataset" in lab.columns:
        lab = lab[lab["dataset"].str.lower() == dataset.lower()]
    if column not in lab.columns:
        raise ValueError(f"Column {column!r} not in {path}; columns: {list(lab.columns)}")
    return lab[["sample", column]].rename(columns={"sample": "gsm_id", column: "cms"})


def run(args, ctx, logger):
    soft_path = ctx.step_dir(1) / f"{args.gse}_family.soft.gz"
    gse = GEOparse.get_GEO(filepath=str(soft_path))
    samples = pd.DataFrame({"gsm_id": list(gse.gsms)})

    labels = load_cms_labels(getattr(args, "cms_labels", None),
                             getattr(args, "cms_column", DEFAULT_CMS_COLUMN))
    df = samples.merge(labels, on="gsm_id", how="left")
    df["is_tumour"] = df["cms"].notna()
    df["subtype"] = df["cms"].where(df["cms"].isin(SUBTYPES), "N_A")

    save_tsv(df, ctx.step_dir(5) / "clinical_raw.tsv")
    clean = df[df["is_tumour"]].copy()
    save_tsv(clean, ctx.step_dir(5) / "clinical_clean.tsv")

    qc = {
        "n_samples_geo": int(len(df)),
        "n_tumour_samples": int(clean.shape[0]),
        "n_excluded_non_tumour": int((~df["is_tumour"]).sum()),
        "subtype_counts": clean["subtype"].value_counts().to_dict(),
    }
    write_json(ctx.step_dir(5) / "clinical_qc.json", qc)
    logger.info(f"Tumour samples: {qc['n_tumour_samples']} (excluded non-tumour: {qc['n_excluded_non_tumour']})")
