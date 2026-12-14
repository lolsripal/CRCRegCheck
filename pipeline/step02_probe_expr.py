import GEOparse
import pandas as pd
from .io import parquet_write, write_json, save_tsv

def run(args, ctx, logger):
    soft_path = ctx.step_dir(1) / f"{args.gse}_family.soft.gz"
    gse = GEOparse.get_GEO(filepath=str(soft_path))

    matrices = []
    metadata_rows = []

    for gsm_id, gsm in gse.gsms.items():
        df = gsm.table.copy()

        if "ID_REF" not in df.columns:
            raise RuntimeError(f"GSM {gsm_id} missing ID_REF column")

        df = df[["ID_REF", "VALUE"]]
        df = df.rename(columns={"ID_REF": "probe_id", "VALUE": gsm_id})

        matrices.append(df.set_index("probe_id"))

        metadata_rows.append({"gsm_id": gsm_id})

    expr = pd.concat(matrices, axis=1)

    # QC: drop probes with missing values in any sample (no imputation).
    # Non-tumour samples are removed downstream using the CRCSC tumour list (step 3/5).
    n_probes_raw = int(expr.shape[0])
    expr = expr.apply(pd.to_numeric, errors="coerce").dropna(axis=0, how="any")

    parquet_write(expr, ctx.step_dir(3) / "expression_probe.parquet")

    save_tsv(
        pd.DataFrame(metadata_rows),
        ctx.step_dir(2) / "sample_metadata.tsv"
    )

    write_json(
        ctx.step_dir(3) / "probe_qc.json",
        {
            "n_probes_raw": n_probes_raw,
            "n_probes_after_qc": int(expr.shape[0]),
            "n_samples": int(expr.shape[1]),
        }
    )

    logger.info(f"Probe matrix shape: {expr.shape}")
