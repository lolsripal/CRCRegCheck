import os
import json
import requests
import numpy as np
import pandas as pd
from pathlib import Path
from tqdm import tqdm
from .io import save_tsv

def run(args, ctx, logger):
    req_dir = ctx.step_dir(9)
    res_dir = ctx.step_dir(10)
    score_dir = ctx.step_dir(11)
    req_dir.mkdir(exist_ok=True)
    res_dir.mkdir(exist_ok=True)
    score_dir.mkdir(exist_ok=True)

    api_key = os.environ.get(args.api_key_env, "")
    if not api_key:
        raise RuntimeError(f"Missing API key env var: {args.api_key_env}")

    fasta_dir = ctx.step_dir(8) / "fasta"
    fas = sorted(fasta_dir.glob("*.fa"))
    if not fas:
        raise RuntimeError("No promoter FASTA files found. Step 7 may have failed.")

    headers = {
        "Authorization": f"Bearer {api_key}",
        "Content-Type": "application/json"
    }

    url = args.evo2_base_url.rstrip("/") + "/generate"

    score_table_path = score_dir / "score_table.tsv"
    errors_path = score_dir / "errors.tsv"

    scores = []
    errors = []
    completed = set()

    if score_table_path.exists() and score_table_path.stat().st_size > 0:
        prev = pd.read_csv(score_table_path, sep="\t")
        scores = prev.to_dict(orient="records")
        completed = set(prev["gene"].astype(str))

    for fa in tqdm(fas, desc="Step 8 — Evo2 scoring", unit="gene"):
        gene = fa.stem

        if gene in completed:
            continue

        npz_path = score_dir / f"{gene}.npz"
        if npz_path.exists():
            completed.add(gene)
            continue

        try:
            lines = [
                l.strip()
                for l in fa.read_text().splitlines()
                if l.strip() and not l.startswith(">")
            ]
            seq = "".join(lines)

            payload = {
                "sequence": seq,
                "num_tokens": 128,
                "top_k": 1,
                "enable_sampled_probs": True
            }

            (req_dir / f"{gene}.json").write_text(json.dumps(payload, indent=2))

            r = requests.post(url, headers=headers, json=payload, timeout=120)
            (res_dir / f"{gene}.json").write_text(r.text)

            if not r.ok:
                errors.append({"gene": gene, "error": f"HTTP_{r.status_code}"})
                continue

            resp = r.json()

            probs = resp.get("sampled_probs")
            if not probs or not isinstance(probs, list):
                errors.append({"gene": gene, "error": "no_sampled_probs"})
                continue

            arr = np.asarray(probs, dtype=np.float32)
            np.savez(npz_path, sampled_probs=arr)

            scores.append({
                "gene": gene,
                "mean_score": float(arr.mean()),
                "min_score": float(arr.min()),
                "log_mean_score": float(np.log(arr + 1e-9).mean()),
                "n": int(arr.size),
                "elapsed_ms": resp.get("elapsed_ms"),
            })

            completed.add(gene)

        except Exception as e:
            errors.append({"gene": gene, "error": str(e)})

        if len(completed) % 25 == 0:
            save_tsv(pd.DataFrame(scores), score_table_path)
            save_tsv(pd.DataFrame(errors), errors_path)

    save_tsv(pd.DataFrame(scores), score_table_path)
    save_tsv(pd.DataFrame(errors), errors_path)

    logger.info("Step 8 complete")
    logger.info(f"Evo2 scored: {len(scores)}")
    logger.info(f"Evo2 failures: {len(errors)}")
