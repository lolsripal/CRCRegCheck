"""Benchmark Evo2 deltas against established scores (Methods, "Benchmarking ...").

Spearman rank correlation (95% BCa bootstrap CI, 10,000 replicates) between the
Evo2 delta and, across all promoter variants:
  --cadd       CADD v1.7 GRCh37 output for promoter_variants.vcf
               (tab-separated: Chrom, Pos, Ref, Alt, RawScore, PHRED; '#' header lines allowed)
  --deepsea    DeepSEA functional-significance output: TSV with columns chrom, pos, ref, alt
               and the score column named by --deepsea_col
  --phastcons  phastCons 46-way vertebrate (hg19) per-base TSV: chrom, pos, score
               (indels use the first affected base)
CADD and DeepSEA rows are matched on the VCF-style alleles in promoter_variants.vcf.

Variants ranked in the top quartile by Evo2 but not by phastCons are written to
evo2_high_conservation_low.tsv. Raw p-values are written here; BH correction is
applied jointly with the other secondary comparisons in 05_statistics.py.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.common import make_rng, normalize_chrom, read_variants, write_run_meta  # noqa: E402
from analysis.stats import spearman_with_ci  # noqa: E402


def read_vcf_ids(path):
    v = pd.read_csv(path, sep="\t", comment="#", header=None, usecols=[0, 1, 2, 3, 4],
                    names=["chrom", "pos", "variant_id", "ref", "alt"], dtype={"chrom": str})
    v["chrom"] = v["chrom"].map(normalize_chrom)
    return v


def read_allele_scores(path, score_col):
    with open(path) as f:
        n_meta = 0
        for line in f:
            if not line.startswith("##"):
                break
            n_meta += 1
    df = pd.read_csv(path, sep="\t", skiprows=n_meta, dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    df = df.rename(columns={c: c.lower() for c in df.columns if c.lower() in ("chrom", "chr", "pos", "ref", "alt")})
    df = df.rename(columns={"chr": "chrom"})
    df["chrom"] = df["chrom"].map(normalize_chrom)
    df["pos"] = df["pos"].astype(int)
    df["score"] = pd.to_numeric(df[score_col], errors="coerce")
    return df[["chrom", "pos", "ref", "alt", "score"]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", required=True)
    ap.add_argument("--vcf", required=True, help="promoter_variants.vcf from 01")
    ap.add_argument("--scores", required=True, help="scores.tsv from 02 (primary run)")
    ap.add_argument("--cadd")
    ap.add_argument("--deepsea")
    ap.add_argument("--deepsea_col", default="Functional significance score")
    ap.add_argument("--phastcons")
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = make_rng()

    var = read_variants(args.variants)
    sc = pd.read_csv(args.scores, sep="\t")
    sc = sc[sc["repeat"] == 1][["variant_id", "delta"]]
    prom = var[var.region == "promoter"].merge(sc, on="variant_id")
    vcf = read_vcf_ids(args.vcf).rename(columns={"pos": "vcf_pos", "ref": "vcf_ref", "alt": "vcf_alt"})
    prom = prom.merge(vcf[["variant_id", "vcf_pos", "vcf_ref", "vcf_alt"]], on="variant_id", how="left")

    results = []
    for name, path, col in (("CADD_v1.7_PHRED", args.cadd, "PHRED"), ("DeepSEA", args.deepsea, args.deepsea_col)):
        if not path:
            continue
        s = read_allele_scores(path, col).rename(columns={"pos": "vcf_pos", "ref": "vcf_ref", "alt": "vcf_alt",
                                                          "score": name})
        prom = prom.merge(s.drop_duplicates(["chrom", "vcf_pos", "vcf_ref", "vcf_alt"]),
                          on=["chrom", "vcf_pos", "vcf_ref", "vcf_alt"], how="left")
        results.append(spearman_with_ci(f"Evo2 delta vs {name}", prom["delta"], prom[name], rng))
    if args.phastcons:
        pc = pd.read_csv(args.phastcons, sep="\t", dtype={"chrom": str})
        pc.columns = [c.lower() for c in pc.columns]
        pc["chrom"] = pc["chrom"].map(normalize_chrom)
        prom = prom.merge(pc.rename(columns={"score": "phastCons"})[["chrom", "pos", "phastCons"]],
                          on=["chrom", "pos"], how="left")
        results.append(spearman_with_ci("Evo2 delta vs phastCons", prom["delta"], prom["phastCons"], rng))
        q_e = prom["delta"].quantile(0.75)
        q_c = prom["phastCons"].quantile(0.75)
        prom[(prom["delta"] > q_e) & (prom["phastCons"] <= q_c)].to_csv(
            out / "evo2_high_conservation_low.tsv", sep="\t", index=False)

    pd.DataFrame(results).to_csv(out / "benchmarks.tsv", sep="\t", index=False)
    prom.to_csv(out / "benchmark_merged.tsv", sep="\t", index=False)
    write_run_meta(out, __file__, {"variants": args.variants, "scores": args.scores, "cadd": args.cadd,
                                   "deepsea": args.deepsea, "phastcons": args.phastcons},
                   {"n_promoter_variants_scored": int(len(prom)),
                    "n_missing": {c: int(prom[c].isna().sum()) for c in ("CADD_v1.7_PHRED", "DeepSEA", "phastCons")
                                  if c in prom}})
    print(pd.DataFrame(results).to_string(index=False) if results else "No benchmark inputs given.")


if __name__ == "__main__":
    main()
