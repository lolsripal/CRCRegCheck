"""Promoter-window sensitivity analysis (Methods, "Promoter region extraction"; Results).

Re-score the same variants with windows from +/-500 to +/-2,000 bp using
02_score_variants.py --half_window N (one output directory per window), then
compare each window's deltas with the primary +/-1,024 bp deltas on the variants
scored in both: Pearson r and Spearman rho, plus distribution summaries.
(The manuscript reports "r = 0.89-0.93" without naming the coefficient; both are given.)

Example:
  python analysis/06_sensitivity.py --primary runs_x/w1024/scores.tsv \
      --other runs_x/w500/scores.tsv runs_x/w750/scores.tsv runs_x/w1500/scores.tsv runs_x/w2000/scores.tsv \
      --out_dir runs_x/sensitivity
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.common import write_run_meta  # noqa: E402


def load(path):
    s = pd.read_csv(path, sep="\t")
    return s[s["repeat"] == 1].set_index("variant_id")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primary", required=True)
    ap.add_argument("--other", nargs="+", required=True)
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    prim = load(args.primary)
    rows = []
    for p in args.other:
        o = load(p)
        j = prim[["delta"]].join(o[["delta", "half_window"]], lsuffix="_primary", how="inner")
        rows.append({
            "half_window": int(j["half_window"].iloc[0]) if len(j) else None,
            "n_shared": int(len(j)),
            "pearson_r": float(stats.pearsonr(j["delta_primary"], j["delta"]).statistic),
            "spearman_rho": float(stats.spearmanr(j["delta_primary"], j["delta"]).statistic),
            "median_delta": float(np.median(o["delta"])), "mean_delta": float(o["delta"].mean()),
            "sd_delta": float(o["delta"].std(ddof=1)),
        })
    res = pd.DataFrame(rows).sort_values("half_window")
    res.to_csv(out / "sensitivity.tsv", sep="\t", index=False)
    write_run_meta(out, __file__, {"primary": args.primary, **{f"other_{i}": p for i, p in enumerate(args.other)}})
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
