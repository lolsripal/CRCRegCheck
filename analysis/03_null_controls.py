"""Build the two negative-control (null) variant sets (Methods, "Regulatory sequence scoring").

1. random   Randomly sampled variants outside all annotated promoter, exonic and
            regulatory regions, matched to the observed allele-frequency spectrum.
              --pool         TSV of candidate GRCh37 variants: chrom, pos, ref, alt, af
                             (e.g. a gnomAD v2.1.1 GRCh37 SNV extract)
              --exclude_bed  BED of promoter + exonic + regulatory regions to avoid
              --observed     variants.tsv from 01 (promoter variants' VAF define the spectrum)
            AF matching: observed promoter-variant VAFs are cut into deciles; the pool
            is sampled within each decile in proportion to the observed counts.
            n defaults to the number of promoter variants (1,248 in the manuscript).

2. shuffle  Dinucleotide-shuffled versions of each promoter (uShuffle, k = 2), with
            each promoter SNV re-applied at the same offset. In the shuffled window the
            REF base is whatever base the shuffle placed there; the ALT base is the
            observed ALT, or the observed REF if the shuffle placed the observed ALT there.
              --ushuffle     path to the uShuffle command-line program
            Every shuffled sequence is checked to have identical dinucleotide counts.

Both outputs use the variants.tsv format and are scored with 02_score_variants.py
(the shuffled set with --window_fasta shuffled_promoters.fa).
"""

import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.common import (VARIANT_COLUMNS, make_rng, normalize_chrom, read_variants,  # noqa: E402
                             variant_type, write_run_meta)
from analysis.stats import dinucleotide_counts  # noqa: E402
from pipeline.scoring import read_fasta_sequence  # noqa: E402


# ------------------------------------------------------------------ random null

def load_bed(path) -> dict:
    bed = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                      comment="#", dtype={"chrom": str})
    bed["chrom"] = bed["chrom"].map(normalize_chrom)
    merged = {}
    for c, sub in bed.sort_values(["chrom", "start"]).groupby("chrom"):
        s, e = [], []
        for a, b in zip(sub["start"], sub["end"]):
            if s and a <= e[-1]:
                e[-1] = max(e[-1], b)
            else:
                s.append(a)
                e.append(b)
        merged[c] = (np.array(s), np.array(e))
    return merged


def in_bed(chrom, pos_1based, bed) -> np.ndarray:
    """BED is 0-based half-open: a 1-based position p is inside [s, e) iff s < p <= e."""
    if chrom not in bed:
        return np.zeros(len(pos_1based), bool)
    s, e = bed[chrom]
    i = np.searchsorted(s, pos_1based, side="left") - 1
    ok = i >= 0
    out = np.zeros(len(pos_1based), bool)
    out[ok] = pos_1based[ok] <= e[i[ok]]
    return out


def af_matched_sample(pool: pd.DataFrame, observed_af: np.ndarray, n: int, rng, n_bins: int = 10) -> pd.DataFrame:
    edges = np.unique(np.quantile(observed_af, np.linspace(0, 1, n_bins + 1)))
    obs_bin = np.clip(np.searchsorted(edges, observed_af, side="right") - 1, 0, len(edges) - 2)
    pool_bin = np.searchsorted(edges, pool["af"].to_numpy(), side="right") - 1
    pool_bin[pool["af"].to_numpy() == edges[-1]] = len(edges) - 2
    target = np.bincount(obs_bin, minlength=len(edges) - 1) / len(observed_af) * n
    counts = np.floor(target).astype(int)
    counts[np.argsort(target - counts)[::-1][: n - counts.sum()]] += 1  # largest remainders
    picks = []
    for b, k in enumerate(counts):
        cand = np.flatnonzero(pool_bin == b)
        if len(cand) < k:
            raise ValueError(f"AF bin {b} has {len(cand)} pool variants; {k} needed")
        picks.append(rng.choice(cand, k, replace=False))
    return pool.iloc[np.concatenate(picks)]


def build_random(args, rng):
    obs = read_variants(args.observed)
    prom = obs[obs["region"] == "promoter"]
    observed_af = prom["vaf"].dropna().to_numpy(float)
    if observed_af.size == 0:
        raise ValueError("Observed promoter variants have no VAF values to match against")
    n = args.n or len(prom)

    pool = pd.read_csv(args.pool, sep="\t", dtype={"chrom": str, "ref": str, "alt": str})
    pool["chrom"] = pool["chrom"].map(normalize_chrom)
    pool = pool[pool["ref"].str.fullmatch("[ACGT]") & pool["alt"].str.fullmatch("[ACGT]")]
    bed = load_bed(args.exclude_bed)
    keep = np.ones(len(pool), bool)
    for c, idx in pool.groupby("chrom").indices.items():
        keep[idx] = ~in_bed(c, pool["pos"].to_numpy()[idx], bed)
    pool = pool[keep].reset_index(drop=True)

    s = af_matched_sample(pool, observed_af, n, rng)
    out = pd.DataFrame({
        "chrom": s["chrom"].values, "pos": s["pos"].astype(int).values, "ref": s["ref"].values,
        "alt": s["alt"].values, "source": "null_random", "region": "null_random",
        "vaf": s["af"].values,
    })
    out["gene"] = [f"null_{i}" for i in range(len(out))]  # each null variant is its own block
    out["window_id"] = [f"var_{c}_{p}" for c, p in zip(out.chrom, out.pos)]
    out["window_center"] = out["pos"]
    out["variant_type"] = "SNV"
    out["length_changing"] = False
    out["variant_id"] = [f"nullrand_{c}_{p}_{r}_{a}" for c, p, r, a in zip(out.chrom, out.pos, out.ref, out.alt)]
    return out[VARIANT_COLUMNS]


# ------------------------------------------------------------------ shuffle null

def ushuffle(exe: str, seq: str, k: int, seed: int) -> str:
    """Run the uShuffle command-line program (Jiang et al. 2008) once."""
    res = subprocess.run([exe, "-s", seq, "-n", "1", "-k", str(k), "-seed", str(seed)],
                         capture_output=True, text=True, check=True)
    shuffled = res.stdout.strip().splitlines()[-1].strip().upper()
    if len(shuffled) != len(seq) or dinucleotide_counts(shuffled) != dinucleotide_counts(seq):
        raise RuntimeError("uShuffle output does not preserve length/dinucleotide counts; "
                           "check the command-line flags of your uShuffle build")
    return shuffled


def build_shuffle(args, rng, out_dir: Path):
    obs = read_variants(args.observed)
    prom = obs[(obs["region"] == "promoter") & (obs["variant_type"] == "SNV")]
    seeds = {}
    fasta_lines, rows = [], []
    for gene, grp in prom.groupby("gene", sort=True):
        seq = read_fasta_sequence(Path(args.fasta_dir) / f"{gene}.fa")
        seeds[gene] = int(rng.integers(1, 2**31 - 1))
        sh = ushuffle(args.ushuffle, seq, 2, seeds[gene])
        wid = f"shuf_{gene}"
        fasta_lines.append(f">{wid} seed={seeds[gene]}\n{sh}\n")
        win_start = int(grp["window_center"].iloc[0]) - args.half_window
        for v in grp.itertuples(index=False):
            off = int(v.pos) - win_start
            ref_b = sh[off]
            alt_b = v.alt if v.alt != ref_b else v.ref
            rows.append({"variant_id": f"shuf_{v.variant_id}", "chrom": v.chrom, "pos": v.pos,
                         "ref": ref_b, "alt": alt_b, "source": "null_shuffle", "gene": gene,
                         "region": "null_shuffle", "window_id": wid, "window_center": v.window_center,
                         "vaf": v.vaf, "variant_type": variant_type(ref_b, alt_b), "length_changing": False})
    (out_dir / "shuffled_promoters.fa").write_text("".join(fasta_lines))
    return pd.DataFrame(rows)[VARIANT_COLUMNS], seeds


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["random", "shuffle"])
    ap.add_argument("--observed", required=True, help="variants.tsv from 01_build_variants.py")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--pool")
    ap.add_argument("--exclude_bed")
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--fasta_dir", help="pipeline 08_promoters/fasta (shuffle mode)")
    ap.add_argument("--ushuffle", default="ushuffle")
    ap.add_argument("--half_window", type=int, default=1024)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = make_rng()

    if args.mode == "random":
        if not (args.pool and args.exclude_bed):
            ap.error("random mode needs --pool and --exclude_bed")
        df = build_random(args, rng)
        df.to_csv(out / "null_random_variants.tsv", sep="\t", index=False)
        write_run_meta(out, __file__, {"observed": args.observed, "pool": args.pool, "exclude_bed": args.exclude_bed},
                       {"mode": "random", "n": len(df)})
    else:
        if not args.fasta_dir:
            ap.error("shuffle mode needs --fasta_dir")
        df, seeds = build_shuffle(args, rng, out)
        df.to_csv(out / "null_shuffle_variants.tsv", sep="\t", index=False)
        write_run_meta(out, __file__, {"observed": args.observed}, {"mode": "shuffle", "k": 2, "n": len(df),
                                                                     "ushuffle": args.ushuffle,
                                                                     "per_promoter_seeds": seeds})
    print(f"Wrote {len(df)} {args.mode} null variants to {out}")


if __name__ == "__main__":
    main()
