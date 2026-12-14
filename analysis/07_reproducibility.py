"""Reproducibility of Evo2 scoring across independent API calls (Table 2).

  select     choose 50 promoter variants spanning the full delta range: the primary
             deltas are cut into 50 equal-count bins and one variant is drawn at random
             (seed 42) from each. Writes reproducibility_subset.tsv.
  summarise  after `02_score_variants.py --subset reproducibility_subset.tsv --repeat 3 --execute`,
             report the mean absolute difference between calls (all pairs of repeats,
             averaged over variants), the per-variant coefficient of variation of delta
             (SD / |mean| across repeats; median and max), and the delta range covered.
"""

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.common import make_rng, read_variants, write_run_meta  # noqa: E402


def select(variants, scores, n, rng):
    v = read_variants(variants)
    s = pd.read_csv(scores, sep="\t")
    s = s[s["repeat"] == 1].merge(v[v.region == "promoter"][["variant_id"]], on="variant_id")
    s = s.sort_values("delta").reset_index(drop=True)
    bins = np.array_split(np.arange(len(s)), n)
    pick = [int(rng.choice(b)) for b in bins if len(b)]
    return s.loc[pick, ["variant_id", "delta"]]


def summarise(scores):
    s = pd.read_csv(scores, sep="\t")
    wide = s.pivot(index="variant_id", columns="repeat", values="delta").dropna()
    reps = list(wide.columns)
    mad = np.mean([np.abs(wide[a] - wide[b]).mean() for a, b in itertools.combinations(reps, 2)])
    cv = wide.std(axis=1, ddof=1) / wide.mean(axis=1).abs()
    return {
        "n_variants": int(len(wide)), "n_calls_per_sequence": len(reps),
        "mean_absolute_difference_delta": float(mad),
        "cv_delta_median": float(cv.median()), "cv_delta_max": float(cv.max()),
        "delta_range_covered": [float(wide.min().min()), float(wide.max().max())],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["select", "summarise"])
    ap.add_argument("--variants")
    ap.add_argument("--scores", required=True)
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "select":
        sub = select(args.variants, args.scores, args.n, make_rng())
        sub.to_csv(out / "reproducibility_subset.tsv", sep="\t", index=False)
        write_run_meta(out, __file__, {"variants": args.variants, "scores": args.scores}, {"mode": "select", "n": args.n})
        print(f"Selected {len(sub)} variants -> {out / 'reproducibility_subset.tsv'}")
    else:
        res = summarise(args.scores)
        (out / "reproducibility.json").write_text(json.dumps(res, indent=2))
        write_run_meta(out, __file__, {"scores": args.scores}, {"mode": "summarise"})
        print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
