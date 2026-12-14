import pandas as pd

def normalize_chrom(c):
    c = str(c).strip()
    c = c.replace("chr", "").replace("CHR", "")
    return c

def map_variants_to_promoters(variants_df, promoter_index_path):
    print("DEBUG: Loading promoter index from:", promoter_index_path)

    promoters = pd.read_csv(promoter_index_path, sep="\t")

    print("DEBUG: promoter_index columns:", list(promoters.columns))
    print("DEBUG: promoter_index sample:")
    print(promoters.head(3))

    promoters["chrom_norm"] = promoters["chrom"].apply(normalize_chrom)

    hits = []

    for _, v in variants_df.iterrows():
        chrom = normalize_chrom(v["chrom"])
        pos = int(v["pos"])

        print(f"DEBUG: Checking variant chrom={chrom}, pos={pos}")

        subset = promoters[
            (promoters["chrom_norm"] == chrom) &
            (promoters["start"] <= pos) &
            (promoters["end"] >= pos)
        ]

        print(f"DEBUG: Matches found: {subset.shape[0]}")

        if subset.empty:
            hits.append({**v, "mapped": False})
        else:
            for _, p in subset.iterrows():
                hits.append({
                    **v,
                    "mapped": True,
                    "gene_symbol": p["gene_symbol"],
                    "promoter_start": int(p["start"]),
                    "promoter_end": int(p["end"]),
                    "strand": p["strand"],
                    "ref_seq_id": p["ref_seq_id"],
                })

    return pd.DataFrame(hits)
