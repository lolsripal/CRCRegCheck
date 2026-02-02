import pandas as pd

def parse_vcf(path):
    rows = []
    with open(path, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            chrom = parts[0].replace("chr", "")
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4].split(",")[0]

            rows.append({
                "variant_id": f"vcf_{chrom}_{pos}_{ref}_{alt}",
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt
            })

    return pd.DataFrame(rows)


def parse_23andme_txt(path):
    rows = []
    with open(path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue

            rsid = parts[0]
            chrom = parts[1].replace("chr", "")
            pos = int(parts[2])
            genotype = parts[3]

            if len(genotype) != 2:
                continue

            ref = genotype[0]
            alt = genotype[1]

            rows.append({
                "variant_id": rsid,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt
            })

    return pd.DataFrame(rows)


def parse_paste(text):
    rows = []
    for i, line in enumerate(text.strip().splitlines()):
        parts = line.strip().split()
        if len(parts) != 4:
            print("DEBUG: Skipping malformed line:", line)
            continue

        chrom, pos, ref, alt = parts

        chrom = chrom.replace("chr", "").replace("CHR", "").strip()

        rows.append({
            "variant_id": f"paste_{i+1}",
            "chrom": chrom,
            "pos": int(pos),
            "ref": ref,
            "alt": alt
        })

    df = pd.DataFrame(rows)
    print("DEBUG: Parsed variants DF:")
    print(df)

    return df
