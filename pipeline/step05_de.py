"""Step 5: differential expression per CMS subtype (one subtype vs the other CMS-labelled tumours).

Python implementation of the limma framework (Smyth 2004): per-gene linear model
(intercept + subtype indicator), residual variances moderated by empirical Bayes
with prior degrees of freedom d0 and prior variance s0^2 estimated from the data
by moment matching (limma::fitFDist), moderated t-statistics, and
Benjamini-Hochberg FDR.
"""

import numpy as np
import pandas as pd
from scipy.special import digamma, polygamma
from scipy.stats import norm, t as t_dist
from statsmodels.stats.multitest import multipletests

from .constants import SUBTYPES
from .io import parquet_read, write_json


def trigamma_inverse(x):
    """Solve trigamma(y) = x for y (limma::trigammaInverse, Newton iteration)."""
    x = np.atleast_1d(np.asarray(x, dtype=float))
    y = np.empty_like(x)
    big, small = x > 1e7, x < 1e-6
    y[big] = 1 / np.sqrt(x[big])
    y[small] = 1 / x[small]
    mid = ~(big | small)
    if mid.any():
        xm = x[mid]
        ym = 0.5 + 1 / xm
        for _ in range(50):
            tri = polygamma(1, ym)
            dif = tri * (1 - tri / xm) / polygamma(2, ym)
            ym = ym + dif
            if np.max(-dif / ym) < 1e-8:
                break
        y[mid] = ym
    return y if y.size > 1 else float(y[0])


def fit_f_dist(s2, df1):
    """Moment estimation of (d0, s0^2) for scaled F-distributed variances (limma::fitFDist)."""
    s2 = np.asarray(s2, dtype=float)
    ok = np.isfinite(s2) & (s2 > 0)
    z = np.log(s2[ok])
    e = z - digamma(df1 / 2) + np.log(df1 / 2)
    n = e.size
    emean = e.mean()
    evar = np.sum((e - emean) ** 2) / (n - 1) - polygamma(1, df1 / 2)
    if evar > 0:
        d0 = 2 * trigamma_inverse(evar)
        s0_2 = np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0 = np.inf
        s0_2 = np.exp(emean)
    return float(d0), float(s0_2)


def squeeze_var(s2, df1, d0, s0_2):
    if np.isinf(d0):
        return np.full_like(np.asarray(s2, dtype=float), s0_2)
    return (d0 * s0_2 + df1 * np.asarray(s2, dtype=float)) / (d0 + df1)


def moderated_t(expr_case, expr_ctrl):
    """Return logFC, moderated t, p, d0, s0^2 for a two-group design."""
    n_case, n_ctrl = expr_case.shape[1], expr_ctrl.shape[1]
    X = np.vstack([np.column_stack([np.ones(n_case), np.ones(n_case)]),
                   np.column_stack([np.ones(n_ctrl), np.zeros(n_ctrl)])])
    Y = np.concatenate([expr_case, expr_ctrl], axis=1)
    XtX_inv = np.linalg.inv(X.T @ X)
    betas = XtX_inv @ X.T @ Y.T
    resid = Y - (X @ betas).T
    df_resid = Y.shape[1] - X.shape[1]
    s2 = np.sum(resid ** 2, axis=1) / df_resid

    d0, s0_2 = fit_f_dist(s2, df_resid)
    s2_post = squeeze_var(s2, df_resid, d0, s0_2)
    t_stat = betas[1] / np.sqrt(s2_post * XtX_inv[1, 1])
    df_total = df_resid + d0
    if np.isfinite(df_total):
        pvals = 2 * t_dist.sf(np.abs(t_stat), df=df_total)
    else:  # d0 = inf: moderated t is standard normal
        pvals = 2 * norm.sf(np.abs(t_stat))
    return betas[1], t_stat, pvals, d0, s0_2


def run(args, ctx, logger):
    expr = parquet_read(ctx.step_dir(4) / "expression_gene.parquet")
    clin = pd.read_csv(ctx.step_dir(5) / "clinical_clean.tsv", sep="\t")
    labelled = clin[clin["subtype"].isin(SUBTYPES)]

    summary = {}
    for subtype in SUBTYPES:
        case = labelled.loc[labelled.subtype == subtype, "gsm_id"]
        ctrl = labelled.loc[labelled.subtype != subtype, "gsm_id"]
        if len(case) < 2 or len(ctrl) < 2:
            logger.warning(f"Skipping {subtype}: insufficient samples")
            continue

        logfc, t_stat, pvals, d0, s0_2 = moderated_t(expr[case].values, expr[ctrl].values)
        qvals = multipletests(pvals, method="fdr_bh")[1]

        de = pd.DataFrame({"gene": expr.index, "logFC": logfc, "t": t_stat, "pval": pvals, "qval": qvals})
        de.to_csv(ctx.step_dir(6) / f"DE_{subtype}.tsv.gz", sep="\t", index=False, compression="gzip")

        summary[subtype] = {
            "n_case": int(len(case)), "n_ctrl": int(len(ctrl)),
            "prior_df_d0": d0, "prior_var_s0_2": s0_2,
            "n_genes": int(de.shape[0]),
            "n_significant_q05": int((qvals < 0.05).sum()),
        }
        logger.info(f"{subtype}: DE completed (d0={d0:.2f})")

    write_json(ctx.step_dir(6) / "DE_summary.json", summary)
