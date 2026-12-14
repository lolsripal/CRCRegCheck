"""Statistical procedures described in the manuscript's "Statistical analysis" section.

* Two-sided Wilcoxon rank-sum (Mann-Whitney U) test; reports U, rank-sum W and n.
* Effect sizes: rank-biserial correlation r_rb and Hodges-Lehmann median difference,
  each with a 95% BCa bootstrap CI over 10,000 replicates.
* Gene-block permutation test (10,000 permutations): gene blocks keep their variants
  together; the p-value is the proportion of permuted statistics at least as
  extreme as the observed one. The more conservative of the two p-values is reported.
* Spearman correlation with a 95% BCa bootstrap CI.
* Benjamini-Hochberg FDR.
* Hypergeometric over-representation (pathways, cancer-gene overlap).
"""

from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from .common import N_BOOTSTRAP, N_PERMUTATIONS


# ---------------------------------------------------------------- effect sizes

def rank_biserial(x, y) -> float:
    """r_rb = 2U/(n1 n2) - 1, with U the Mann-Whitney U of x. Positive when x tends to exceed y."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    u = stats.mannwhitneyu(x, y, alternative="two-sided").statistic
    return float(2 * u / (x.size * y.size) - 1)


def _kth_pairwise_difference(x, y_sorted, k) -> float:
    """k-th smallest (1-indexed) of all x_i - y_j, by bisection on the value
    (no n_x * n_y array is materialised)."""
    lo = x.min() - y_sorted[-1]
    hi = x.max() - y_sorted[0]
    n_y = y_sorted.size
    for _ in range(200):
        mid = (lo + hi) / 2
        # count of pairs with x_i - y_j <= mid  <=>  y_j >= x_i - mid
        count = int(np.sum(n_y - np.searchsorted(y_sorted, x - mid, side="left")))
        if count >= k:
            hi = mid
        else:
            lo = mid
        if hi - lo <= 1e-15 * max(1.0, abs(hi)):
            break
    return float(hi)


def hodges_lehmann(x, y, max_pairs_in_memory: int = 20_000_000) -> float:
    """Median of all pairwise differences x_i - y_j."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n_pairs = x.size * y.size
    if n_pairs <= max_pairs_in_memory:
        return float(np.median(np.subtract.outer(x, y)))
    ys = np.sort(y)
    lo_k, hi_k = (n_pairs + 1) // 2, n_pairs // 2 + 1
    a = _kth_pairwise_difference(x, ys, lo_k)
    b = a if hi_k == lo_k else _kth_pairwise_difference(x, ys, hi_k)
    return (a + b) / 2


def bca_ci(statistic, data: tuple, rng, n_resamples: int = N_BOOTSTRAP, paired: bool = False,
           confidence_level: float = 0.95) -> tuple[float, float]:
    res = stats.bootstrap(data, statistic, paired=paired, vectorized=False, method="BCa",
                          n_resamples=n_resamples, confidence_level=confidence_level,
                          random_state=rng)
    return float(res.confidence_interval.low), float(res.confidence_interval.high)


# ---------------------------------------------------------------- permutation

def gene_block_permutation(values, groups, genes, rng, n_perm: int = N_PERMUTATIONS,
                           statistic=rank_biserial) -> tuple[float, float]:
    """Permutation test with genes shuffled as intact blocks.

    Units are (gene, group) blocks. The group labels of the blocks are permuted, so
    every block keeps all of its variants (the observed number of variants per gene
    is preserved) and the number of blocks per group is preserved.
    `groups` must contain exactly two labels; the first sorted label is "x".
    Returns (observed statistic, p) with p = proportion of |permuted| >= |observed|.
    """
    df = pd.DataFrame({"v": np.asarray(values, float), "g": np.asarray(groups), "gene": np.asarray(genes)})
    labels = sorted(df["g"].unique())
    if len(labels) != 2:
        raise ValueError("Exactly two groups are required")
    df["block"] = df["gene"].astype(str) + "\x1f" + df["g"].astype(str)
    block_codes, block_index = pd.factorize(df["block"])
    block_group = df.groupby(block_codes)["g"].first().to_numpy()

    def stat_for(block_labels):
        lab = block_labels[block_codes]
        return statistic(df["v"].to_numpy()[lab == labels[0]], df["v"].to_numpy()[lab == labels[1]])

    observed = stat_for(block_group)
    extreme = 0
    for _ in range(n_perm):
        if abs(stat_for(rng.permutation(block_group))) >= abs(observed):
            extreme += 1
    return float(observed), extreme / n_perm


def block_sizes(genes, groups) -> Counter:
    return Counter(zip(genes, groups))


# ---------------------------------------------------------------- comparisons

def compare_groups(name, x, y, genes_x, genes_y, rng, n_boot=N_BOOTSTRAP, n_perm=N_PERMUTATIONS,
                   descriptive_only=False) -> dict:
    x, y = np.asarray(x, float), np.asarray(y, float)
    mw = stats.mannwhitneyu(x, y, alternative="two-sided")
    ranks = stats.rankdata(np.concatenate([x, y]))
    w = float(ranks[: x.size].sum())
    r_rb = rank_biserial(x, y)
    hl = hodges_lehmann(x, y)
    r_lo, r_hi = bca_ci(rank_biserial, (x, y), rng, n_boot)
    hl_lo, hl_hi = bca_ci(hodges_lehmann, (x, y), rng, n_boot)

    values = np.concatenate([x, y])
    groups = np.array(["a_x"] * x.size + ["b_y"] * y.size)
    genes = np.concatenate([np.asarray(genes_x, object), np.asarray(genes_y, object)])
    _, p_perm = gene_block_permutation(values, groups, genes, rng, n_perm)

    return {
        "comparison": name,
        "n_x": int(x.size), "n_y": int(y.size),
        "median_x": float(np.median(x)), "median_y": float(np.median(y)),
        "iqr_x": f"{np.percentile(x, 25):.6g}-{np.percentile(x, 75):.6g}",
        "iqr_y": f"{np.percentile(y, 25):.6g}-{np.percentile(y, 75):.6g}",
        "mean_x": float(x.mean()), "mean_y": float(y.mean()),
        "U": float(mw.statistic), "W_rank_sum_x": w,
        "p_wilcoxon": float(mw.pvalue),
        "p_block_permutation": float(p_perm),
        "p_reported": float(max(mw.pvalue, p_perm)),
        "r_rb": r_rb, "r_rb_ci_low": r_lo, "r_rb_ci_high": r_hi,
        "hodges_lehmann": hl, "hl_ci_low": hl_lo, "hl_ci_high": hl_hi,
        "descriptive_only": bool(descriptive_only),
    }


def spearman_with_ci(name, x, y, rng, n_boot=N_BOOTSTRAP) -> dict:
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    res = stats.spearmanr(x, y)
    lo, hi = bca_ci(lambda a, b: stats.spearmanr(a, b).statistic, (x, y), rng, n_boot, paired=True)
    return {"comparison": name, "n": int(x.size), "spearman_rho": float(res.statistic),
            "p": float(res.pvalue), "rho_ci_low": lo, "rho_ci_high": hi}


def bh(pvals, alpha=0.05) -> np.ndarray:
    pvals = np.asarray(pvals, float)
    if pvals.size == 0:
        return pvals
    return multipletests(pvals, alpha=alpha, method="fdr_bh")[1]


# ---------------------------------------------------------------- enrichment

def hypergeom_enrichment(hits: set, background: set, gene_set: set) -> dict:
    """Over-representation of `gene_set` among `hits`, within `background` (one-sided)."""
    gene_set = gene_set & background
    hits = hits & background
    M, n, N = len(background), len(gene_set), len(hits)
    k = len(hits & gene_set)
    p = float(stats.hypergeom.sf(k - 1, M, n, N)) if n and N else 1.0
    expected = N * n / M if M else np.nan
    return {"overlap": k, "set_size_in_background": n, "n_hits": N, "background_size": M,
            "fraction_of_hits": k / N if N else np.nan,
            "fold_enrichment": k / expected if expected else np.nan, "p": p,
            "overlap_genes": ",".join(sorted(hits & gene_set))}


def read_gmt(path) -> dict[str, set]:
    sets = {}
    for line in open(path):
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            sets[parts[0]] = set(parts[2:]) - {""}
    return sets


# ---------------------------------------------------------------- sequence utils

def dinucleotide_counts(seq: str) -> Counter:
    seq = seq.upper()
    return Counter(seq[i:i + 2] for i in range(len(seq) - 1))
