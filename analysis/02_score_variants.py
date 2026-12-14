"""Score REF and ALT windows with Evo2-40B and compute Delta = f(ref) - f(alt) (Methods Eq 1-2).

COSTS MONEY: every sequence is one NVIDIA API call. By default this script only
prints how many calls a run would make; pass --execute to call the API.

The REF window of each window_id is scored once per repeat and shared by all
variants in that window. Windows: 2*half_window bp centred on window_center
(TSS for promoter variants, the variant itself otherwise), sequence fetched from
Ensembl GRCh37 or, for dinucleotide-shuffled controls, read from --window_fasta.

Variants whose REF window or ALT window does not return a complete per-token
log-probability vector are excluded (complete-case) and listed in failures.tsv.

Uses:
  primary:          --half_window 1024
  sensitivity:      --half_window 500 / 750 / 1500 / 2000 (see 06_sensitivity.py)
  reproducibility:  --subset reproducibility_subset.tsv --repeat 3 (see 07_reproducibility.py)

Outputs: scores.tsv, failures.tsv, evo2_logs/ (every request/response), run_meta.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.common import GRCH37_REST, PRIMARY_HALF_WINDOW, centered_window, fetch_region, read_fasta_dict, \
    read_variants, write_run_meta  # noqa: E402
from pipeline.scoring import DEFAULT_EVO2_BASE_URL, Evo2Client, apply_variant, delta_score, \
    sequence_score  # noqa: E402


def plan_windows(var: pd.DataFrame, half: int) -> pd.DataFrame:
    var = var.copy()
    starts, ends, inside = [], [], []
    for c, p, r in zip(var["window_center"].astype(int), var["pos"].astype(int), var["ref"]):
        s, e = centered_window(c, half)
        starts.append(s)
        ends.append(e)
        inside.append(s <= p and p + max(len(r), 1) - 1 <= e)
    var["win_start"], var["win_end"], var["inside_window"] = starts, ends, inside
    return var


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", required=True, help="variants.tsv from 01 or 03")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--half_window", type=int, default=PRIMARY_HALF_WINDOW)
    ap.add_argument("--repeat", type=int, default=1, help="independent API calls per sequence")
    ap.add_argument("--subset", default=None, help="TSV with a variant_id column")
    ap.add_argument("--window_fasta", default=None, help="FASTA keyed by window_id (shuffled controls)")
    ap.add_argument("--ensembl_server", default=GRCH37_REST)
    ap.add_argument("--evo2_base_url", default=DEFAULT_EVO2_BASE_URL)
    ap.add_argument("--api_key_env", default="NVIDIA_API_KEY")
    ap.add_argument("--execute", action="store_true", help="actually call the paid API")
    args = ap.parse_args()
    out = Path(args.out_dir)

    var = read_variants(args.variants)
    if args.subset:
        ids = set(pd.read_csv(args.subset, sep="\t")["variant_id"])
        var = var[var["variant_id"].isin(ids)]
    var = plan_windows(var, args.half_window)
    outside = var[~var["inside_window"]]
    var = var[var["inside_window"]]

    n_windows = var["window_id"].nunique()
    n_calls = (n_windows + len(var)) * args.repeat
    print(f"{len(var)} variants in {n_windows} windows of {2 * args.half_window} bp; "
          f"{len(outside)} variants fall outside this window size and are excluded.")
    print(f"Repeats: {args.repeat}. Evo2 API calls required: {n_calls}.")
    if not args.execute:
        print("Dry run: no API calls made. Re-run with --execute to score.")
        return

    out.mkdir(parents=True, exist_ok=True)
    shuffled = read_fasta_dict(args.window_fasta) if args.window_fasta else {}
    client = Evo2Client(base_url=args.evo2_base_url, api_key_env=args.api_key_env, log_dir=out / "evo2_logs")

    rows, failures = [], [{"variant_id": v, "reason": "outside_window"} for v in outside["variant_id"]]
    for rep in range(1, args.repeat + 1):
        for wid, grp in var.groupby("window_id", sort=True):
            w0 = grp.iloc[0]
            try:
                ref_seq = shuffled[wid] if wid in shuffled else fetch_region(
                    w0["chrom"], int(w0["win_start"]), int(w0["win_end"]), out / "sequences", args.ensembl_server)
                f_ref = sequence_score(client.token_logprobs(ref_seq, tag=f"{wid}_hw{args.half_window}_r{rep}_REF"))
            except Exception as e:
                failures += [{"variant_id": v, "repeat": rep, "reason": f"ref_window: {e}"} for v in grp["variant_id"]]
                continue
            for v in grp.itertuples(index=False):
                try:
                    alt_seq = apply_variant(ref_seq, int(v.pos) - int(v.win_start), v.ref, v.alt)
                    lp_alt = client.token_logprobs(alt_seq, tag=f"{v.variant_id}_hw{args.half_window}_r{rep}_ALT")
                    f_alt = sequence_score(lp_alt)
                except Exception as e:
                    failures.append({"variant_id": v.variant_id, "repeat": rep, "reason": str(e)})
                    continue
                rows.append({"variant_id": v.variant_id, "repeat": rep, "half_window": args.half_window,
                             "f_ref": f_ref, "f_alt": f_alt, "delta": delta_score(f_ref, f_alt),
                             "len_ref": len(ref_seq), "len_alt": len(alt_seq)})

    pd.DataFrame(rows).to_csv(out / "scores.tsv", sep="\t", index=False)
    pd.DataFrame(failures, columns=["variant_id", "repeat", "reason"]).to_csv(out / "failures.tsv", sep="\t", index=False)
    write_run_meta(out, __file__, {"variants": args.variants, "subset": args.subset,
                                   "window_fasta": args.window_fasta},
                   {"half_window": args.half_window, "repeat": args.repeat, "n_api_calls_planned": n_calls,
                    "n_scored": len(rows), "n_failed": len(failures)})
    print(f"Scored {len(rows)}; failed/excluded {len(failures)}.")


if __name__ == "__main__":
    main()
