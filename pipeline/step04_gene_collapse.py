import pandas as pd
from .io import parquet_read, parquet_write, save_tsv, write_json

def run(args, ctx, logger):
    expr = parquet_read(ctx.step_dir(3) / "expression_probe.parquet")

    expr.index = (
        expr.index
        .astype(str)
        .str.strip()
    )

    gpl = pd.read_csv(
        ctx.step_dir(1) / "GPL570.txt",
        sep="\t",
        dtype=str,
        low_memory=False
    )

    probe_col = "ID" if "ID" in gpl.columns else gpl.columns[0]

    gene_col = None
    for c in gpl.columns:
        if "gene" in c.lower() and "symbol" in c.lower():
            gene_col = c
            break
    if gene_col is None:
        raise ValueError("Could not find gene symbol column in GPL570")

    mapping = gpl[[probe_col, gene_col]].copy()
    mapping.columns = ["probe", "gene"]

    mapping["probe"] = mapping["probe"].astype(str).str.strip()
    mapping["gene"] = (
        mapping["gene"]
        .str.split(r"[;/,]")
        .str[0]
        .str.strip()
    )

    mapping = mapping.dropna()
    save_tsv(mapping, ctx.step_dir(4) / "probe_to_gene_map.tsv")

    expr_m = expr.join(mapping.set_index("probe"), how="inner")

    logger.info(f"Mapped probes: {expr_m.shape[0]}")

    if expr_m.shape[0] == 0:
        raise RuntimeError(
            "Zero probes mapped — probe IDs still do not match GPL annotation"
        )

    numeric = expr_m.drop(columns=["gene"])
    expr_m["variance"] = numeric.var(axis=1, skipna=True)

    best = (
        expr_m
        .sort_values("variance", ascending=False)
        .groupby("gene", as_index=False)
        .first()
        .set_index("gene")
    )

    gene_expr = best.drop(columns=["variance"])
    parquet_write(gene_expr, ctx.step_dir(4) / "expression_gene.parquet")

    report = {
        "n_probes_input": int(expr.shape[0]),
        "n_probes_mapped": int(expr_m.shape[0]),
        "n_genes_output": int(gene_expr.shape[0]),
        "collapse_method": "max_variance_probe"
    }
    write_json(ctx.step_dir(4) / "collapse_report.json", report)
