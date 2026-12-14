from pathlib import Path
from .intake import parse_vcf, parse_23andme_txt, parse_paste
from .mapping import map_variants_to_promoters
from .evo2_scoring import score_sequence, apply_variant, delta_score, is_length_changing, variant_type
from .report import build_user_report
from .utils import ensure_dir, load_fasta_by_id
import pandas as pd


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
            ref_seq = load_fasta_by_id(row["ref_seq_id"], knowledge_pack_dir).upper()
            alt_seq = apply_variant(ref_seq, pos - promoter_start, ref, alt)

            trace.append(f"Scoring REF promoter for {gene}")
            ref_score = score_sequence(ref_seq, evo2_base_url, api_key_env, log_dir=Path(out_dir) / "evo2_logs")

            trace.append(f"Scoring ALT promoter for {gene}")
            alt_score = score_sequence(alt_seq, evo2_base_url, api_key_env, log_dir=Path(out_dir) / "evo2_logs")

            # Manuscript Eq 2: delta = f(ref) - f(alt); > 0 means ALT lowers sequence likelihood
            delta = delta_score(ref_score, alt_score)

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
                "variant_type": variant_type(ref, alt),
                # indels: ref/alt windows differ in length, delta not comparable to SNVs
                "length_changing": is_length_changing(ref, alt),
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
