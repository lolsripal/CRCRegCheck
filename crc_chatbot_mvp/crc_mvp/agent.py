from pathlib import Path
from .intake import parse_vcf, parse_23andme_txt, parse_paste
from .mapping import map_variants_to_promoters
from .evo2_scoring import score_sequence
from .report import build_user_report
from .utils import ensure_dir
import pandas as pd


def load_promoter_sequence(gene_symbol, knowledge_pack_dir):
    meta_path = Path(knowledge_pack_dir) / "build_meta.json"
    if not meta_path.exists():
        raise FileNotFoundError("build_meta.json not found in knowledge pack")

    import json
    meta = json.loads(meta_path.read_text())
    run_dir = Path(meta["source_run_dir"])

    fasta_path = run_dir / "08_promoters" / "fasta" / f"{gene_symbol}.fa"

    if not fasta_path.exists():
        raise FileNotFoundError(f"Promoter FASTA not found at {fasta_path}")

    lines = [
        l.strip()
        for l in fasta_path.read_text().splitlines()
        if l.strip() and not l.startswith(">")
    ]
    return "".join(lines)


def apply_variant_to_sequence(seq, promoter_start, variant_pos, ref, alt):
    idx = variant_pos - promoter_start
    if idx < 0 or idx >= len(seq):
        raise ValueError("Variant position outside promoter bounds")

    if seq[idx].upper() != ref.upper():
        print(f"WARNING: Reference base mismatch at position {variant_pos}. Expected {ref}, found {seq[idx]}")

    return seq[:idx] + alt + seq[idx + 1:]


def run_agent(input_mode, input_data, knowledge_pack_dir, evo2_base_url, api_key_env, out_dir):
    trace = []
    ensure_dir(out_dir)

    trace.append("Agent started")

    if input_mode == "vcf":
        variants_df = parse_vcf(input_data)
        trace.append("Parsed VCF file")

    elif input_mode == "23andme":
        variants_df = parse_23andme_txt(input_data)
        trace.append("Parsed 23andMe raw file")

    elif input_mode == "paste":
        variants_df = parse_paste(input_data)
        trace.append("Parsed pasted variants")

    else:
        raise ValueError("Unknown input mode")

    trace.append(f"Total variants parsed: {len(variants_df)}")

    promoter_index_path = Path(knowledge_pack_dir) / "promoter_index.tsv"
    trace.append(f"Using promoter index: {promoter_index_path}")

    mapped_df = map_variants_to_promoters(variants_df, promoter_index_path)
    n_hits = int(mapped_df["mapped"].sum())
    trace.append(f"Variants mapped to promoters: {n_hits}")

    impact_rows = []

    for _, row in mapped_df.iterrows():
        if not row["mapped"]:
            continue

        gene = row["gene_symbol"]
        chrom = row["chrom"]
        pos = int(row["pos"])
        ref = row["ref"]
        alt = row["alt"]
        promoter_start = int(row["promoter_start"])

        trace.append(f"Processing variant {row['variant_id']} in {gene}")

        try:
            promoter_seq = load_promoter_sequence(gene, knowledge_pack_dir)

            ref_seq = promoter_seq
            alt_seq = apply_variant_to_sequence(promoter_seq, promoter_start, pos, ref, alt)

            trace.append(f"Scoring REF promoter for {gene}")
            ref_score = score_sequence(ref_seq, evo2_base_url, api_key_env)

            trace.append(f"Scoring ALT promoter for {gene}")
            alt_score = score_sequence(alt_seq, evo2_base_url, api_key_env)

            delta = alt_score - ref_score

            impact_rows.append({
                "variant_id": row["variant_id"],
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "gene_symbol": gene,
                "ref_score": ref_score,
                "alt_score": alt_score,
                "delta": delta,
                "note": "Regulatory impact estimated via Evo2"
            })

            trace.append(f"Variant {row['variant_id']} scored: delta={delta:.4f}")

        except Exception as e:
            trace.append(f"Scoring failed for {row['variant_id']}: {str(e)}")

    impact_df = pd.DataFrame(impact_rows)
    trace.append(f"Total scored promoter variants: {len(impact_df)}")

    report = build_user_report(impact_df)
    trace.append("User report generated")

    return report, impact_df, trace
