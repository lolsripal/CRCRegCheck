"""Step 7: promoter extraction (Methods, "Promoter region extraction").

For each candidate gene:
  * look the gene up in the Ensembl REST API on GRCh37/hg19 (grch37.rest.ensembl.org;
    rest.ensembl.org serves GRCh38 and must not be used here);
  * use the transcript flagged canonical, else the first transcript returned;
  * TSS = transcript start on the + strand, transcript end on the - strand;
  * window = 2,048 bp centred on the TSS (+/-1,024 bp): [TSS-1024, TSS+1023],
    TSS at 0-based offset 1024 (see pipeline.scoring.centered_window);
  * fetch the + strand genomic sequence for that window and store it as FASTA.
Chromosome, strand, TSS, interval and assembly are recorded in promoters.tsv.
Genes with no lookup, no transcript or no sequence are listed in fetch_failures.tsv.
"""

import time

import pandas as pd
import requests
from tqdm import tqdm

from .io import save_tsv, write_json
from .scoring import centered_window

ASSEMBLY = "GRCh37"
DEFAULT_ENSEMBL_SERVER = "https://grch37.rest.ensembl.org"
LOOKUP_PATH = "/lookup/symbol/homo_sapiens/{}?expand=1"
SEQ_PATH = "/sequence/region/homo_sapiens/{}:{}..{}:1"


def select_transcript(transcripts):
    """Canonical transcript if flagged, otherwise the first transcript returned."""
    return next((t for t in transcripts if t.get("is_canonical")), transcripts[0])


def transcript_tss(tx):
    return tx["start"] if tx["strand"] == 1 else tx["end"]


def run(args, ctx, logger):
    server = getattr(args, "ensembl_server", DEFAULT_ENSEMBL_SERVER).rstrip("/")
    half = args.promoter_window
    sig = pd.read_csv(ctx.step_dir(7) / "signature_union.tsv", sep="\t")

    fasta_dir = ctx.step_dir(8) / "fasta"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    promoters_path = ctx.step_dir(8) / "promoters.tsv"
    failures_path = ctx.step_dir(8) / "fetch_failures.tsv"

    promoters, failures, completed = [], [], set()
    if promoters_path.exists() and promoters_path.stat().st_size > 0:
        prev = pd.read_csv(promoters_path, sep="\t")
        promoters = prev.to_dict(orient="records")
        completed = set(prev["gene"].astype(str))

    for gene in tqdm(sig["gene"].unique(), desc="Step 7: fetching promoters", unit="gene"):
        if gene in completed:
            continue
        fasta_path = fasta_dir / f"{gene}.fa"
        try:
            r = requests.get(server + LOOKUP_PATH.format(gene),
                             headers={"Content-Type": "application/json"}, timeout=10)
            if not r.ok:
                failures.append({"gene": gene, "reason": "lookup_failed"})
                continue
            transcripts = r.json().get("Transcript") or []
            if not transcripts:
                failures.append({"gene": gene, "reason": "no_transcript"})
                continue

            tx = select_transcript(transcripts)
            chrom, strand = tx["seq_region_name"], int(tx["strand"])
            tss = transcript_tss(tx)
            start, end = centered_window(tss, half)

            r2 = requests.get(server + SEQ_PATH.format(chrom, start, end),
                              headers={"Content-Type": "text/plain"}, timeout=10)
            if not r2.ok:
                failures.append({"gene": gene, "reason": "sequence_fetch_failed"})
                continue
            seq = r2.text.strip().upper()
            if len(seq) != end - start + 1:
                failures.append({"gene": gene, "reason": f"sequence_length_{len(seq)}"})
                continue

            fasta_path.write_text(f">{gene} {ASSEMBLY} {chrom}:{start}-{end} strand={strand}\n{seq}\n")
            promoters.append({
                "gene": gene,
                "chrom": chrom,
                "strand": strand,
                "tss": tss,
                "start": start,
                "end": end,
                "assembly": ASSEMBLY,
                "transcript_id": tx.get("id"),
                "is_canonical": bool(tx.get("is_canonical")),
                "fasta": fasta_path.relative_to(ctx.run_dir).as_posix(),
            })
            completed.add(gene)
        except Exception as e:
            failures.append({"gene": gene, "reason": str(e)})

        if len(completed) % 25 == 0:
            save_tsv(pd.DataFrame(promoters), promoters_path)
            save_tsv(pd.DataFrame(failures), failures_path)
        time.sleep(0.05)

    save_tsv(pd.DataFrame(promoters), promoters_path)
    save_tsv(pd.DataFrame(failures, columns=["gene", "reason"]), failures_path)

    write_json(ctx.step_dir(8) / "cache_index.json", {
        "assembly": ASSEMBLY,
        "ensembl_server": server,
        "window_bp": 2 * half,
        "n_genes_input": int(sig["gene"].nunique()),
        "n_promoters_fetched": len(promoters),
        "n_failures": len(failures),
    })
    logger.info(f"Promoters fetched: {len(promoters)}")
    logger.info(f"Promoter failures (excluded): {len(failures)}")
