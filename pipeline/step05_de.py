import numpy as np
import pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from .constants import SUBTYPES
from .io import parquet_read, write_json

def empirical_bayes_shrinkage(s2, df_resid):
    s2 = np.asarray(s2)

    s2_prior = np.median(s2)
    df_prior = 4.0

    s2_post = (df_prior * s2_prior + df_resid * s2) / (df_prior + df_resid)
    return s2_post, df_prior

def run(args, ctx, logger):
    expr = parquet_read(ctx.step_dir(4) / "expression_gene.parquet")

    clin = pd.read_csv(
        ctx.step_dir(5) / "clinical_clean.tsv",
        sep="\t"
    )

    summary = {}

    for subtype in [s for s in SUBTYPES if s != "N_A"]:
        case_samples = clin.loc[clin.subtype == subtype, "gsm_id"]
        ctrl_samples = clin.loc[clin.subtype != subtype, "gsm_id"]

        if len(case_samples) < 2 or len(ctrl_samples) < 2:
            logger.warning(f"Skipping {subtype}: insufficient samples")
            continue

        y_case = expr[case_samples].values
        y_ctrl = expr[ctrl_samples].values

        n_case = y_case.shape[1]
        n_ctrl = y_ctrl.shape[1]
        X = np.concatenate([
            np.column_stack([np.ones(n_case), np.ones(n_case)]),
            np.column_stack([np.ones(n_ctrl), np.zeros(n_ctrl)])
        ])

        Y = np.concatenate([y_case, y_ctrl], axis=1)

        XtX_inv = np.linalg.inv(X.T @ X)
        betas = XtX_inv @ X.T @ Y.T
        beta_subtype = betas[1]

        fitted = (X @ betas).T
        resid = Y - fitted
        df_resid = Y.shape[1] - X.shape[1]

        s2 = np.sum(resid ** 2, axis=1) / df_resid

        s2_post, df_prior = empirical_bayes_shrinkage(s2, df_resid)

        se = np.sqrt(s2_post * XtX_inv[1, 1])

        t_stat = beta_subtype / se

        df_total = df_prior + df_resid

        pvals = 2 * (1 - t.cdf(np.abs(t_stat), df=df_total))

        qvals = multipletests(pvals, method="fdr_bh")[1]

        de = pd.DataFrame({
            "gene": expr.index,
            "logFC": beta_subtype,
            "t": t_stat,
            "pval": pvals,
            "qval": qvals
        })

        out = ctx.step_dir(6) / f"DE_{subtype}.tsv.gz"
        de.to_csv(out, sep="\t", index=False, compression="gzip")

        summary[subtype] = {
            "n_genes": int(de.shape[0]),
            "n_significant_q05": int((qvals < 0.05).sum())
        }

        logger.info(f"{subtype}: DE completed")

    write_json(ctx.step_dir(6) / "DE_summary.json", summary)
