"""Statistical analysis (Methods, "Statistical analysis"; Results; S1, S2, S3, S5, S6 Tables).

Variant level (all two-sided, alpha = 0.05):
  primary endpoint   promoter vs non-promoter delta
  secondary          promoter SNVs vs random null; promoter SNVs vs dinucleotide-shuffled null;
                     SNV vs indel (descriptive only: unequal window lengths); transition vs transversion
  each: Wilcoxon rank-sum (U, W, n), r_rb and Hodges-Lehmann with 95% BCa CIs (10,000),
        gene-block permutation (10,000); the more conservative p is reported.
Gene level (each gene represented once, by its maximum promoter delta):
  delta vs differential expression: Spearman(max delta, max |logFC| across CMS contrasts) with BCa CI
  pathway enrichment of high-impact genes (hypergeometric; BH within the pathway family)
  cancer-gene overlap (hypergeometric fold enrichment)
High-impact threshold: 75th percentile of the promoter-variant delta distribution.
BH at FDR 5% over all secondary tests (incl. benchmarks from 04_benchmarks.py); pathways separately.

Not implemented: transcription-factor binding-site and motif-disruption overlap (S3 Table).
The manuscript does not name the TFBS annotation or motif-scanning method used.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.common import (FDR_ALPHA, HIGH_IMPACT_PERCENTILE, N_BOOTSTRAP, N_PERMUTATIONS,  # noqa: E402
                             make_rng, read_variants, write_run_meta)
from analysis.stats import (bh, compare_groups, hypergeom_enrichment, read_gmt,  # noqa: E402
                            spearman_with_ci)
from pipeline.scoring import is_transition  # noqa: E402


def load_scored(variants_path, scores_path):
    var = read_variants(variants_path)
    sc = pd.read_csv(scores_path, sep="\t")
    sc = sc[sc["repeat"] == 1][["variant_id", "delta"]]
    df = var.merge(sc, on="variant_id", how="inner")
    df["block"] = np.where(df["gene"].astype(str).str.len() > 0, df["gene"].astype(str), df["variant_id"])
    return df


def gene_concentration(high: pd.DataFrame, top_frac=0.15) -> dict:
    counts = high.groupby("gene").size().sort_values(ascending=False)
    k = max(1, math.ceil(top_frac * len(counts)))
    return {"top_fraction_of_genes": top_frac, "n_top_genes": int(k),
            "fraction_of_high_impact_variants": float(counts.iloc[:k].sum() / counts.sum()) if len(counts) else None}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", required=True)
    ap.add_argument("--scores", required=True)
    ap.add_argument("--failures", help="failures.tsv from the primary 02 run (for exclusion counts)")
    ap.add_argument("--null_random_variants")
    ap.add_argument("--null_random_scores")
    ap.add_argument("--null_shuffle_variants")
    ap.add_argument("--null_shuffle_scores")
    ap.add_argument("--de_dir", help="pipeline 06_de directory (DE_CMS*.tsv.gz)")
    ap.add_argument("--benchmarks", help="benchmarks.tsv from 04_benchmarks.py")
    ap.add_argument("--gmt", help="pathway gene sets (GMT)")
    ap.add_argument("--cancer_genes", help="one gene symbol per line (e.g. COSMIC Cancer Gene Census)")
    ap.add_argument("--background_file", help="background gene list; default: restricted background "
                                              "(genes with scored promoter variants)")
    ap.add_argument("--n_boot", type=int, default=N_BOOTSTRAP)
    ap.add_argument("--n_perm", type=int, default=N_PERMUTATIONS)
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = make_rng()

    df = load_scored(args.variants, args.scores)
    prom = df[df.region == "promoter"]
    nonp = df[df.region == "non_promoter"]
    d = prom["delta"].to_numpy()

    # ---------------- distribution summary and high-impact threshold
    thr = float(np.percentile(d, HIGH_IMPACT_PERCENTILE))
    prom = prom.assign(high_impact=prom["delta"] > thr)
    high = prom[prom.high_impact]
    snv, indel = prom[~prom.length_changing], prom[prom.length_changing]
    summary = {
        "n_promoter_windows_with_scored_variants": int(prom["window_id"].nunique()),
        "n_promoter_variants_analyzed": int(len(prom)),
        "n_non_promoter_variants_analyzed": int(len(nonp)),
        "n_failed_or_excluded": int(len(pd.read_csv(args.failures, sep="\t"))) if args.failures else None,
        "mean_delta": float(d.mean()), "sd_delta": float(d.std(ddof=1)), "median_delta": float(np.median(d)),
        "high_impact_threshold_p75": thr,
        "pct_above_threshold": float(100 * (d > thr).mean()),
        "n_high_impact_variants": int(len(high)),
        "n_high_impact_genes": int(high["gene"].nunique()),
        "snv": {"n": int(len(snv)), "mean_delta": float(snv["delta"].mean()) if len(snv) else None,
                "pct_above_threshold": float(100 * (snv["delta"] > thr).mean()) if len(snv) else None},
        "indel_descriptive_only": {"n": int(len(indel)),
                                   "mean_delta": float(indel["delta"].mean()) if len(indel) else None,
                                   "pct_above_threshold": float(100 * (indel["delta"] > thr).mean()) if len(indel) else None},
        "gene_concentration": gene_concentration(high),
        "seed": 42,
    }
    prom.sort_values("delta", ascending=False).to_csv(out / "promoter_variants_ranked.tsv", sep="\t", index=False)

    # ---------------- variant-level comparisons (S1, S5)
    comps = []
    if len(nonp):
        comps.append({**compare_groups("promoter vs non-promoter", prom["delta"], nonp["delta"],
                                       prom["block"], nonp["block"], rng, args.n_boot, args.n_perm), "family": "primary"})
    for label, vpath, spath in (("random null", args.null_random_variants, args.null_random_scores),
                                ("dinucleotide-shuffled null", args.null_shuffle_variants, args.null_shuffle_scores)):
        if vpath and spath:
            nul = load_scored(vpath, spath)
            comps.append({**compare_groups(f"promoter SNVs vs {label}", snv["delta"], nul["delta"],
                                           snv["block"], nul["block"], rng, args.n_boot, args.n_perm),
                          "family": "secondary"})
    if len(indel):
        comps.append({**compare_groups("SNV vs indel", snv["delta"], indel["delta"], snv["block"], indel["block"],
                                       rng, args.n_boot, args.n_perm, descriptive_only=True), "family": "secondary"})
    single = snv[snv["variant_type"] == "SNV"]
    ti = single[[is_transition(r, a) for r, a in zip(single.ref, single.alt)]]
    tv = single.drop(index=ti.index)
    if len(ti) and len(tv):
        comps.append({**compare_groups("transition vs transversion", ti["delta"], tv["delta"], ti["block"],
                                       tv["block"], rng, args.n_boot, args.n_perm), "family": "secondary"})
    comps = pd.DataFrame(comps)

    # ---------------- gene level
    gene_max = prom.groupby("gene")["delta"].max()
    secondary = [] if comps.empty else [
        {"test": r.comparison, "p": r.p_reported} for r in comps.itertuples() if r.family == "secondary"]
    correlations = []
    if args.de_dir:
        de = [pd.read_csv(f, sep="\t") for f in sorted(Path(args.de_dir).glob("DE_*.tsv.gz"))]
        abs_lfc = pd.concat(de).assign(abs_logFC=lambda x: x["logFC"].abs()).groupby("gene")["abs_logFC"].max()
        g = pd.concat([gene_max, abs_lfc], axis=1, join="inner")
        correlations.append(spearman_with_ci("gene max delta vs max |logFC| (CMS contrasts)",
                                             g["delta"], g["abs_logFC"], rng, args.n_boot))
    if args.benchmarks:
        bm = pd.read_csv(args.benchmarks, sep="\t")
        correlations += bm.to_dict(orient="records")
    correlations = pd.DataFrame(correlations)
    secondary += [{"test": r["comparison"], "p": r["p"]} for _, r in correlations.iterrows()]

    background = (set(pd.read_csv(args.background_file, header=None)[0].astype(str)) if args.background_file
                  else set(gene_max.index.astype(str)))
    hits = set(high["gene"].astype(str))
    enrich = []
    if args.cancer_genes:
        cg = set(pd.read_csv(args.cancer_genes, header=None)[0].astype(str))
        r = hypergeom_enrichment(hits, background, cg)
        secondary.append({"test": "cancer-gene overlap", "p": r["p"]})
        pd.DataFrame([{"test": "cancer-gene overlap", **r}]).to_csv(out / "cancer_gene_overlap.tsv", sep="\t", index=False)
    if args.gmt:
        for name, genes in read_gmt(args.gmt).items():
            enrich.append({"pathway": name, **hypergeom_enrichment(hits, background, genes)})
        enrich = pd.DataFrame(enrich)
        enrich["q_bh_pathway_family"] = bh(enrich["p"], FDR_ALPHA)
        enrich.sort_values("p").to_csv(out / "pathway_enrichment.tsv", sep="\t", index=False)

    # ---------------- BH over the secondary family
    sec = pd.DataFrame(secondary)
    if not sec.empty:
        sec["q_bh"] = bh(sec["p"], FDR_ALPHA)
        sec["significant_fdr5"] = sec["q_bh"] < FDR_ALPHA
        sec.to_csv(out / "secondary_tests_bh.tsv", sep="\t", index=False)
        if not comps.empty:
            comps = comps.merge(sec.rename(columns={"test": "comparison", "p": "_p"})[["comparison", "q_bh"]],
                                on="comparison", how="left")
    comps.to_csv(out / "comparisons.tsv", sep="\t", index=False)
    correlations.to_csv(out / "correlations.tsv", sep="\t", index=False)

    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    write_run_meta(out, __file__, {k: getattr(args, k) for k in (
        "variants", "scores", "failures", "null_random_variants", "null_random_scores", "null_shuffle_variants",
        "null_shuffle_scores", "benchmarks", "gmt", "cancer_genes", "background_file")},
        {"n_bootstrap": args.n_boot, "n_permutations": args.n_perm, "fdr": FDR_ALPHA,
         "background": "file" if args.background_file else "restricted (genes with scored promoter variants)"})
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
