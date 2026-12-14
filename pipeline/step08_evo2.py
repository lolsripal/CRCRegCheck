"""Step 8: score each reference promoter with Evo2-40B (teacher-forced, Eq 1).

Writes, per promoter:
  09_evo2_requests/<gene>.request.json      request sent to the API
  10_evo2_responses/<gene>.response.json    raw API response
  10_evo2_responses/<gene>.logprobs.npz     per-token ln p(s_i | s_<i)
and 11_evo2_scores/score_table.tsv with mean, minimum and log-mean token
probability (log-mean = f(S)). Promoters without a complete per-token vector are
listed in 11_evo2_scores/errors.tsv and excluded (complete-case).

Variant (REF vs ALT) scoring is done by analysis/02_score_variants.py.
"""

import pandas as pd
from tqdm import tqdm

from .io import save_tsv
from .scoring import Evo2Client, read_fasta_sequence, summary_metrics


def run(args, ctx, logger):
    req_dir = ctx.step_dir(9)
    res_dir = ctx.step_dir(10)
    score_dir = ctx.step_dir(11)

    fasta_dir = ctx.step_dir(8) / "fasta"
    fas = sorted(fasta_dir.glob("*.fa"))
    if not fas:
        raise RuntimeError("No promoter FASTA files found. Step 7 may have failed.")

    client = Evo2Client(base_url=args.evo2_base_url, api_key_env=args.api_key_env, log_dir=res_dir)

    score_table_path = score_dir / "score_table.tsv"
    errors_path = score_dir / "errors.tsv"

    scores, errors, completed = [], [], set()
    if score_table_path.exists() and score_table_path.stat().st_size > 0:
        prev = pd.read_csv(score_table_path, sep="\t")
        scores = prev.to_dict(orient="records")
        completed = set(prev["gene"].astype(str))

    for fa in tqdm(fas, desc="Step 8 - Evo2 scoring", unit="gene"):
        gene = fa.stem
        if gene in completed:
            continue
        try:
            seq = read_fasta_sequence(fa)
            lp = client.token_logprobs(seq, tag=gene)
            # keep requests in their own step directory, as before
            src = res_dir / f"{gene}.request.json"
            if src.exists():
                src.replace(req_dir / f"{gene}.request.json")
            scores.append({"gene": gene, **summary_metrics(lp), "sequence_length": len(seq)})
            completed.add(gene)
        except Exception as e:
            errors.append({"gene": gene, "error": str(e)})

        if len(completed) % 25 == 0:
            save_tsv(pd.DataFrame(scores), score_table_path)
            save_tsv(pd.DataFrame(errors), errors_path)

    save_tsv(pd.DataFrame(scores), score_table_path)
    save_tsv(pd.DataFrame(errors, columns=["gene", "error"]), errors_path)

    logger.info("Step 8 complete")
    logger.info(f"Evo2 scored: {len(scores)}")
    logger.info(f"Evo2 failures (excluded): {len(errors)}")
