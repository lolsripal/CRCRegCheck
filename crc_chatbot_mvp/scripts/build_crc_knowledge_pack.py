import json
import hashlib
import argparse
from pathlib import Path
import pandas as pd


def sha1_text(s: str) -> str:
    return hashlib.sha1(s.encode("utf-8")).hexdigest()


def read_fasta_sequence(p: Path) -> str:
    lines = [l.strip() for l in p.read_text().splitlines() if l.strip() and not l.startswith(">")]
    return "".join(lines)


def write_fasta(out_path: Path, header: str, seq: str):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    wrapped = "\n".join(seq[i:i+80] for i in range(0, len(seq), 80))
    out_path.write_text(f">{header}\n{wrapped}\n", encoding="utf-8")


def evidence_tier(fdr: float, abs_logfc: float) -> str:
    if pd.isna(fdr) or pd.isna(abs_logfc):
        return "weak"
    if fdr < 0.01 and abs_logfc >= 1.0:
        return "strong"
    if fdr < 0.05 and abs_logfc >= 0.5:
        return "moderate"
    return "weak"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run_dir", required=True)
    ap.add_argument("--out_pack_dir", required=True)
    ap.add_argument("--promoter_window", default="TSS-1024..TSS+1023 (2048 bp)")  # stored for metadata
    args = ap.parse_args()

    run_dir = Path(args.run_dir)
    out_dir = Path(args.out_pack_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sig_union = run_dir / "07_signatures" / "signature_union.tsv"
    promoters_tsv = run_dir / "08_promoters" / "promoters.tsv"
    fasta_dir = run_dir / "08_promoters" / "fasta"
    de_dir = run_dir / "06_de"

    if not sig_union.exists():
        raise FileNotFoundError(f"Missing {sig_union}")
    if not promoters_tsv.exists():
        raise FileNotFoundError(f"Missing {promoters_tsv}")
    if not fasta_dir.exists():
        raise FileNotFoundError(f"Missing {fasta_dir}")

    sig = pd.read_csv(sig_union, sep="\t")
    if "gene" not in sig.columns:
        raise ValueError("signature_union.tsv must contain a 'gene' column")

    promoter_df = pd.read_csv(promoters_tsv, sep="\t")
    req_cols = ["gene", "chrom", "tss", "start", "end", "fasta"]
    for c in req_cols:
        if c not in promoter_df.columns:
            raise ValueError(f"promoters.tsv missing required column: {c}")

    de_tables = {}
    for f in sorted(de_dir.glob("DE_*.tsv.gz")):
        subtype = f.name.replace("DE_", "").replace(".tsv.gz", "")
        df = pd.read_csv(f, sep="\t")
        de_tables[subtype] = df

    rows = []
    genes = sorted(set(sig["gene"].astype(str)))

    for g in genes:
        subtypes_present = []
        best_logfc = None
        best_fdr = None

        for subtype, df in de_tables.items():
            if "gene" not in df.columns:
                continue
            hit = df[df["gene"].astype(str) == g]
            if hit.shape[0] == 0:
                continue
            subtypes_present.append(subtype)

            logfc_col = "logFC" if "logFC" in hit.columns else ("logfc" if "logfc" in hit.columns else None)
            fdr_col = "qval" if "qval" in hit.columns else ("FDR" if "FDR" in hit.columns else ("fdr" if "fdr" in hit.columns else None))

            logfc = float(hit.iloc[0][logfc_col]) if logfc_col else None
            fdr = float(hit.iloc[0][fdr_col]) if fdr_col else None

            if best_fdr is None or (fdr is not None and fdr < best_fdr):
                best_fdr = fdr
                best_logfc = logfc

        abs_logfc = abs(best_logfc) if best_logfc is not None else float("nan")
        tier = evidence_tier(best_fdr if best_fdr is not None else float("nan"), abs_logfc)

        rows.append({
            "gene_symbol": g,
            "subtypes": ",".join(sorted(set(subtypes_present))) if subtypes_present else "",
            "best_logFC": best_logfc if best_logfc is not None else "",
            "best_FDR": best_fdr if best_fdr is not None else "",
            "evidence_tier": tier
        })

    crc_gene_catalog = pd.DataFrame(rows)
    crc_gene_catalog_path = out_dir / "crc_gene_catalog.tsv"
    crc_gene_catalog.to_csv(crc_gene_catalog_path, sep="\t", index=False)

    promoter_fastas_dir = out_dir / "promoter_fastas"
    pidx_rows = []
    n_fasta_written = 0

    for _, r in promoter_df.iterrows():
        gene = str(r["gene"])

        fasta_path = Path(r["fasta"])
        if not fasta_path.is_absolute():
            fasta_path = run_dir / "08_promoters" / "fasta" / f"{gene}.fa"

        if not fasta_path.exists():
            continue

        seq = read_fasta_sequence(fasta_path)
        if not seq:
            continue

        seq_id = sha1_text(seq)

        # Strand is recorded by pipeline step 7; older runs did not record it.
        strand = ""
        if "strand" in promoter_df.columns and pd.notna(r.get("strand", None)):
            strand = int(r["strand"])

        out_fa = promoter_fastas_dir / f"{seq_id}.fa"
        if not out_fa.exists():
            write_fasta(out_fa, header=f"{gene}|{seq_id}", seq=seq)
            n_fasta_written += 1

        pidx_rows.append({
            "gene_symbol": gene,
            "chrom": str(r["chrom"]),
            "start": int(r["start"]),
            "end": int(r["end"]),
            "strand": strand,
            "promoter_window": args.promoter_window,
            "assembly": str(r["assembly"]) if "assembly" in promoter_df.columns else "",
            "ref_seq_id": seq_id
        })

    promoter_index = pd.DataFrame(pidx_rows)
    promoter_index_path = out_dir / "promoter_index.tsv"
    promoter_index.to_csv(promoter_index_path, sep="\t", index=False)

    meta = {
        "source_run_dir": str(run_dir),
        "n_genes": int(crc_gene_catalog.shape[0]),
        "n_promoters": int(promoter_index.shape[0]),
        "n_promoter_fastas_written": int(n_fasta_written),
        "files": {
            "crc_gene_catalog.tsv": str(crc_gene_catalog_path),
            "promoter_index.tsv": str(promoter_index_path),
            "promoter_fastas_dir": str(promoter_fastas_dir),
        }
    }
    (out_dir / "build_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    print("Wrote knowledge pack to:", out_dir)


if __name__ == "__main__":
    main()
