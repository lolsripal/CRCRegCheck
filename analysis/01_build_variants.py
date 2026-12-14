"""Build the somatic variant set (Methods: "Dataset and clinical annotation", "Promoter region extraction").

Inputs (all GRCh37/hg19):
  --maf        TCGA COAD and READ somatic mutation MAF(s), e.g. the MC3 public MAF
               restricted to COAD/READ samples. NCBI_Build must be 37/GRCh37.
  --pcawg      PCAWG noncoding-driver variants for colorectal tumours, TSV with
               columns chrom, pos, ref, alt (VCF-style or MAF-style alleles) and
               optionally gene.
  --promoters  promoters.tsv written by pipeline step 7 (GRCh37, 2,048 bp windows).
  --fasta_dir  the matching 08_promoters/fasta directory.

Variant representation used throughout analysis/: `pos` is the 1-based coordinate of
the first REF base; insertions have ref="" and pos = the base immediately after the
insertion point; deletions have alt="". VCF-style anchored alleles are trimmed to this form.

A variant is a promoter variant if it lies entirely inside a promoter window; its
scoring window is that promoter's TSS-centred window. Other variants are
non-promoter variants and are scored in a 2,048 bp window centred on the variant.

Outputs: variants.tsv, promoter_variants.vcf (for CADD / DeepSEA submission),
exclusions.json, run_meta_01_build_variants.json.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.common import (VARIANT_COLUMNS, make_rng, normalize_chrom,  # noqa: E402
                             variant_type, is_length_changing, write_run_meta)
from pipeline.scoring import read_fasta_sequence  # noqa: E402


def trim_alleles(pos: int, ref: str, alt: str):
    """Convert MAF/VCF alleles to the analysis convention (see module docstring)."""
    ref = "" if ref in ("-", ".") else ref.upper()
    alt = "" if alt in ("-", ".") else alt.upper()
    # MAF insertion: Start_Position is the base before the insertion
    if ref == "" and alt:
        return pos + 1, ref, alt
    # VCF anchored: strip shared leading base(s)
    while ref and alt and ref[0] == alt[0] and (len(ref) > 1 or len(alt) > 1):
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def read_mafs(paths):
    frames = []
    for p in paths:
        m = pd.read_csv(p, sep="\t", comment="#", dtype=str, low_memory=False)
        builds = set(m["NCBI_Build"].str.upper().unique())
        if not builds <= {"37", "GRCH37", "HG19"}:
            raise ValueError(f"{p}: NCBI_Build {builds} is not GRCh37")
        alt_col = "Tumor_Seq_Allele2"
        vaf = (pd.to_numeric(m.get("t_alt_count"), errors="coerce")
               / pd.to_numeric(m.get("t_depth"), errors="coerce")) if "t_depth" in m else np.nan
        frames.append(pd.DataFrame({
            "chrom": m["Chromosome"].map(normalize_chrom),
            "pos": m["Start_Position"].astype(int),
            "ref": m["Reference_Allele"],
            "alt": m[alt_col],
            "gene": m["Hugo_Symbol"],
            "sample": m["Tumor_Sample_Barcode"],
            "vaf": vaf,
            "source": "TCGA_COAD_READ",
        }))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def read_pcawg(path):
    p = pd.read_csv(path, sep="\t", dtype=str)
    missing = {"chrom", "pos", "ref", "alt"} - set(p.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")
    return pd.DataFrame({
        "chrom": p["chrom"].map(normalize_chrom), "pos": p["pos"].astype(int),
        "ref": p["ref"], "alt": p["alt"], "gene": p.get("gene", ""),
        "sample": p.get("sample", ""), "vaf": pd.to_numeric(p.get("vaf"), errors="coerce"),
        "source": "PCAWG_noncoding",
    })


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maf", nargs="+", required=True)
    ap.add_argument("--pcawg", required=True)
    ap.add_argument("--promoters", required=True)
    ap.add_argument("--fasta_dir", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--max_non_promoter", type=int, default=None,
                    help="optional seeded random subsample of non-promoter variants (the manuscript "
                         "does not state how many non-promoter variants were scored)")
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    raw = pd.concat([read_mafs(args.maf), read_pcawg(args.pcawg)], ignore_index=True)
    excl = {"n_input_records": int(len(raw))}

    trimmed = [trim_alleles(int(p), str(r), str(a)) for p, r, a in zip(raw["pos"], raw["ref"], raw["alt"])]
    raw[["pos", "ref", "alt"]] = pd.DataFrame(trimmed, index=raw.index)
    bad = ~(raw["ref"].str.fullmatch(r"[ACGT]*") & raw["alt"].str.fullmatch(r"[ACGT]*")) | (raw["ref"] == raw["alt"])
    excl["excluded_invalid_alleles"] = int(bad.sum())
    raw = raw[~bad]

    # one row per unique variant; VAF = median across samples
    agg = (raw.groupby(["chrom", "pos", "ref", "alt"], as_index=False)
              .agg(source=("source", lambda s: ",".join(sorted(set(s)))),
                   gene_maf=("gene", "first"), vaf=("vaf", "median"), n_samples=("sample", "nunique")))
    excl["n_unique_variants"] = int(len(agg))

    prom = pd.read_csv(args.promoters, sep="\t", dtype={"chrom": str})
    if "assembly" in prom and set(prom["assembly"]) != {"GRCh37"}:
        raise ValueError("promoters.tsv is not GRCh37; rebuild it with the fixed pipeline step 7")
    prom["chrom"] = prom["chrom"].map(normalize_chrom)

    rows, used_promoter = [], set()
    for chrom, sub in agg.groupby("chrom"):
        pc = prom[prom["chrom"] == chrom]
        for v in sub.itertuples(index=False):
            v_end = v.pos + max(len(v.ref), 1) - 1
            hit = pc[(pc["start"] <= v.pos) & (pc["end"] >= v_end)]
            for p in hit.itertuples(index=False):
                rows.append({**v._asdict(), "gene": p.gene, "region": "promoter",
                             "window_id": f"prom_{p.gene}", "window_center": int(p.tss),
                             "window_start": int(p.start)})
                used_promoter.add((v.chrom, v.pos, v.ref, v.alt))
            if hit.empty:
                rows.append({**v._asdict(), "gene": v.gene_maf or "", "region": "non_promoter",
                             "window_id": f"var_{v.chrom}_{v.pos}", "window_center": int(v.pos),
                             "window_start": np.nan})
    var = pd.DataFrame(rows)

    # check REF against the promoter sequence (complete-case exclusion on mismatch)
    seqs = {}
    keep = np.ones(len(var), bool)
    for i, r in enumerate(var.itertuples(index=False)):
        if r.region != "promoter" or not r.ref:
            continue
        g = r.gene
        if g not in seqs:
            seqs[g] = read_fasta_sequence(Path(args.fasta_dir) / f"{g}.fa")
        off = r.pos - int(r.window_start)
        if seqs[g][off:off + len(r.ref)] != r.ref:
            keep[i] = False
    excl["excluded_ref_mismatch_promoter"] = int((~keep).sum())
    var = var[keep].copy()

    if args.max_non_promoter is not None:
        rng = make_rng()
        nonp = var[var.region == "non_promoter"]
        if len(nonp) > args.max_non_promoter:
            drop = nonp.index.difference(rng.choice(nonp.index, args.max_non_promoter, replace=False))
            var = var.drop(index=drop)
            excl["non_promoter_subsampled_to"] = args.max_non_promoter

    var["variant_type"] = [variant_type(r, a) for r, a in zip(var["ref"], var["alt"])]
    var["length_changing"] = [is_length_changing(r, a) for r, a in zip(var["ref"], var["alt"])]
    var["variant_id"] = [f"{c}_{p}_{r or '-'}_{a or '-'}_{w}" for c, p, r, a, w in
                         zip(var.chrom, var.pos, var.ref, var.alt, var.window_id)]
    var = var[VARIANT_COLUMNS + ["n_samples"]].sort_values(["region", "chrom", "pos"])
    var.to_csv(out / "variants.tsv", sep="\t", index=False)

    # VCF of promoter variants (anchored indels) for CADD / DeepSEA
    with open(out / "promoter_variants.vcf", "w") as f:
        f.write("##fileformat=VCFv4.2\n##reference=GRCh37\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        pv = var[var.region == "promoter"].merge(prom[["gene", "start"]], on="gene")
        for r in pv.itertuples(index=False):
            pos, ref, alt = r.pos, r.ref, r.alt
            if not ref or not alt:  # indel: prepend the anchor base from the promoter sequence
                anchor = seqs.setdefault(r.gene, read_fasta_sequence(Path(args.fasta_dir) / f"{r.gene}.fa"))[pos - 1 - r.start]
                pos, ref, alt = pos - 1, anchor + ref, anchor + alt
            f.write(f"{r.chrom}\t{pos}\t{r.variant_id}\t{ref}\t{alt}\t.\t.\t.\n")

    excl.update({
        "n_promoter_variants": int((var.region == "promoter").sum()),
        "n_non_promoter_variants": int((var.region == "non_promoter").sum()),
        "n_promoters_with_variants": int(var.loc[var.region == "promoter", "gene"].nunique()),
    })
    (out / "exclusions.json").write_text(json.dumps(excl, indent=2))
    write_run_meta(out, __file__, {"promoters": args.promoters, "pcawg": args.pcawg,
                                   **{f"maf_{i}": m for i, m in enumerate(args.maf)}},
                   {"counts": excl})
    print(json.dumps(excl, indent=2))


if __name__ == "__main__":
    main()
