import requests
import pandas as pd
from pathlib import Path
from tqdm import tqdm
import time

from .io import save_tsv, write_json

ENSEMBL_LOOKUP = "https://rest.ensembl.org/lookup/symbol/homo_sapiens/{}?expand=1"
ENSEMBL_SEQ = "https://rest.ensembl.org/sequence/region/homo_sapiens/{}:{}..{}:1"

def run(args, ctx, logger):
    sig = pd.read_csv(ctx.step_dir(7) / "signature_union.tsv", sep="\t")

    fasta_dir = ctx.step_dir(8) / "fasta"
    fasta_dir.mkdir(parents=True, exist_ok=True)

    promoters_path = ctx.step_dir(8) / "promoters.tsv"
    failures_path = ctx.step_dir(8) / "fetch_failures.tsv"

    promoters = []
    failures = []
    completed = set()

    if promoters_path.exists() and promoters_path.stat().st_size > 0:
        prev = pd.read_csv(promoters_path, sep="\t")
        promoters = prev.to_dict(orient="records")
        completed = set(prev["gene"].astype(str))

    for gene in tqdm(sig["gene"].unique(), desc="Step 7: fetching promoters", unit="gene"):
        if gene in completed:
            continue

        fasta_path = fasta_dir / f"{gene}.fa"
        if fasta_path.exists():
            completed.add(gene)
            continue

        try:
            r = requests.get(ENSEMBL_LOOKUP.format(gene), headers={"Content-Type": "application/json"}, timeout=10)
            if not r.ok:
                failures.append({"gene": gene, "reason": "lookup_failed"})
                continue

            j = r.json()
            transcripts = j.get("Transcript") or j.get("transcripts") or []
            if not transcripts:
                failures.append({"gene": gene, "reason": "no_transcript"})
                continue

            tx = next((t for t in transcripts if t.get("is_canonical")), transcripts[0])
            chrom = tx.get("seq_region_name")
            strand = tx.get("strand")
            tss = tx.get("start") if strand == 1 else tx.get("end")

            start = max(1, tss - args.promoter_window)
            end = tss + args.promoter_window

            r2 = requests.get(
                ENSEMBL_SEQ.format(chrom, start, end),
                headers={"Content-Type": "text/plain"},
                timeout=10
            )

            if not r2.ok:
                failures.append({"gene": gene, "reason": "sequence_fetch_failed"})
                continue

            seq = r2.text.strip()
            fasta_path.write_text(f">{gene}\n{seq}\n")

            promoters.append({
                "gene": gene,
                "chrom": chrom,
                "tss": tss,
                "start": start,
                "end": end,
                "fasta": str(fasta_path)
            })
            completed.add(gene)

        except Exception as e:
            failures.append({"gene": gene, "reason": str(e)})

        if len(completed) % 25 == 0:
            save_tsv(pd.DataFrame(promoters), promoters_path)
            save_tsv(pd.DataFrame(failures), failures_path)

        time.sleep(0.05)

    save_tsv(pd.DataFrame(promoters), promoters_path)
    save_tsv(pd.DataFrame(failures), failures_path)

    write_json(
        ctx.step_dir(8) / "cache_index.json",
        {
            "n_genes_input": int(sig.shape[0]),
            "n_promoters_fetched": len(promoters),
            "n_failures": len(failures)
        }
    )

    logger.info(f"Promoters fetched: {len(promoters)}")
    logger.info(f"Promoter failures: {len(failures)}")
