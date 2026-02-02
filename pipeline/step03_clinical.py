import pandas as pd
import GEOparse
from .io import save_tsv, write_json

def extract_subtype(chars):
    if pd.isna(chars):
        return "N_A"

    text = str(chars).lower()

    if "cms1" in text or "c1" in text:
        return "C1"
    if "cms2" in text or "c2" in text:
        return "C2"
    if "cms3" in text or "c3" in text:
        return "C3"
    if "cms4" in text or "c4" in text:
        return "C4"
    if "c5" in text:
        return "C5"
    if "c6" in text:
        return "C6"

    return "N_A"

def run(args, ctx, logger):
    soft_path = ctx.step_dir(1) / f"{args.gse}_family.soft.gz"
    gse = GEOparse.get_GEO(filepath=str(soft_path))

    rows = []

    for gsm_id, gsm in gse.gsms.items():
        meta = gsm.metadata

        chars = " ".join(
            meta.get("characteristics_ch1", [])
        )

        subtype = extract_subtype(chars)

        rows.append({
            "gsm_id": gsm_id,
            "subtype": subtype
        })

    df = pd.DataFrame(rows)

    save_tsv(df, ctx.step_dir(5) / "clinical_raw.tsv")
    save_tsv(df, ctx.step_dir(5) / "clinical_clean.tsv")

    write_json(
        ctx.step_dir(5) / "clinical_qc.json",
        df["subtype"].value_counts().to_dict()
    )

    logger.info("Clinical subtype extraction complete")
