# Manuscript analysis scripts

These scripts implement the Methods of the manuscript: variant scoring, the
high-impact threshold, null controls, statistics, benchmarks, window sensitivity and
reproducibility. **They have not yet been run with this code, so this repository does
not contain their outputs.** All randomness uses the fixed seed `SEED = 42`
(`analysis/common.py`), and every script writes the seed, package versions, input
paths and input SHA-256 hashes to a `run_meta_<script>.json` next to its outputs.

All coordinates are GRCh37/hg19.

## Inputs you need to download

| Input | Used by | Source |
|---|---|---|
| CMS labels `cms_labels_public_all.txt` | pipeline step 3 | CRC Subtyping Consortium, Synapse syn4978511 |
| TCGA COAD/READ somatic MAF (GRCh37, e.g. MC3 `mc3.v0.2.8.PUBLIC.maf.gz` filtered to COAD/READ) | 01 | GDC PanCanAtlas MC3 |
| PCAWG noncoding driver variants, colorectal (`chrom pos ref alt [gene]` TSV) | 01 | PCAWG / ICGC (Rheinbay et al. 2020) |
| Candidate pool for random null (`chrom pos ref alt af` TSV, e.g. gnomAD v2.1.1 SNVs) | 03 random | gnomAD (GRCh37) |
| BED of promoter + exonic + regulatory regions to exclude | 03 random | e.g. GENCODE v19 exons, the promoter windows, Ensembl Regulatory Build (GRCh37) |
| uShuffle command-line program | 03 shuffle | https://digital.cs.usu.edu/~mjiang/ushuffle/ |
| CADD v1.7 GRCh37 scores for `promoter_variants.vcf` | 04 | https://cadd.gs.washington.edu/score |
| DeepSEA functional-significance scores for `promoter_variants.vcf` | 04 | DeepSEA web server (hg19) |
| phastCons 46-way vertebrate per-base scores at the variant positions | 04 | UCSC hg19 `phastCons46way/vertebrate` |
| Pathway gene sets (GMT) | 05 | The manuscript does not name the database |
| Cancer gene list | 05 | The manuscript does not name the list (e.g. COSMIC Cancer Gene Census) |

## Run order

`$` marks steps that call the paid NVIDIA API. `02_score_variants.py` only prints the
number of calls it would make unless you pass `--execute`.

```bash
# 0. Pipeline (free): GEO -> CMS DE -> gene set -> GRCh37 promoters
python -m pipeline --gse GSE39582 --platform GPL570 --outdir runs \
    --cms_labels cms_labels_public_all.txt --steps 0 1 2 3 4 5 6 7 9
RUN=runs/RUN_<timestamp>

# 1. Variant set (free)
python analysis/01_build_variants.py --maf coadread_mc3.maf --pcawg pcawg_crc.tsv \
    --promoters $RUN/08_promoters/promoters.tsv --fasta_dir $RUN/08_promoters/fasta --out_dir A

# 2. $ Primary scoring, +/-1,024 bp (run once without --execute to see the call count)
python analysis/02_score_variants.py --variants A/variants.tsv --out_dir A/w1024 --execute

# 3. Null controls (free to build; $ to score)
python analysis/03_null_controls.py random  --observed A/variants.tsv --pool gnomad_snvs.tsv \
    --exclude_bed exclude.bed --out_dir A/null
python analysis/03_null_controls.py shuffle --observed A/variants.tsv \
    --fasta_dir $RUN/08_promoters/fasta --ushuffle /path/to/ushuffle --out_dir A/null
python analysis/02_score_variants.py --variants A/null/null_random_variants.tsv --out_dir A/null_random --execute
python analysis/02_score_variants.py --variants A/null/null_shuffle_variants.tsv \
    --window_fasta A/null/shuffled_promoters.fa --out_dir A/null_shuffle --execute

# 4. Benchmarks (free once CADD/DeepSEA/phastCons files exist)
python analysis/04_benchmarks.py --variants A/variants.tsv --vcf A/promoter_variants.vcf \
    --scores A/w1024/scores.tsv --cadd cadd.tsv --deepsea deepsea.tsv --phastcons phastcons.tsv --out_dir A/bench

# 5. Statistics (free)
python analysis/05_statistics.py --variants A/variants.tsv --scores A/w1024/scores.tsv \
    --failures A/w1024/failures.tsv \
    --null_random_variants A/null/null_random_variants.tsv --null_random_scores A/null_random/scores.tsv \
    --null_shuffle_variants A/null/null_shuffle_variants.tsv --null_shuffle_scores A/null_shuffle/scores.tsv \
    --de_dir $RUN/06_de --benchmarks A/bench/benchmarks.tsv --gmt pathways.gmt \
    --cancer_genes cancer_genes.txt --out_dir A/stats

# 6. $ Window sensitivity
for hw in 500 750 1500 2000; do
  python analysis/02_score_variants.py --variants A/variants.tsv --half_window $hw --out_dir A/w$hw --execute
done
python analysis/06_sensitivity.py --primary A/w1024/scores.tsv \
    --other A/w500/scores.tsv A/w750/scores.tsv A/w1500/scores.tsv A/w2000/scores.tsv --out_dir A/sens

# 7. $ Reproducibility: 50 variants x 3 independent calls
python analysis/07_reproducibility.py select --variants A/variants.tsv --scores A/w1024/scores.tsv --out_dir A/repro
python analysis/02_score_variants.py --variants A/variants.tsv --subset A/repro/reproducibility_subset.tsv \
    --repeat 3 --out_dir A/repro/scores --execute
python analysis/07_reproducibility.py summarise --scores A/repro/scores/scores.tsv --out_dir A/repro
```

Before the first `--execute`, confirm the Evo2 forward-endpoint request and response
format (`pipeline/scoring.py`, `build_forward_request` and `parse_forward_response`)
with a single call.

## Choices the manuscript does not specify (implemented as documented defaults)

- **Window for non-promoter and random-null variants:** 2,048 bp centred on the variant.
- **First token:** Evo2 has no BOS token, so the first base has no conditional
  probability. f(S) is therefore the mean over L - 1 = 2,047 conditional log-probabilities.
- **Allele-frequency matching:** the null pool's population AF is matched to the deciles
  of the observed promoter-variant tumour VAF.
- **Shuffled null:** each promoter SNV is re-applied at the same offset in the shuffled
  window. REF is the shuffled base. ALT is the observed ALT, or the observed REF if the
  shuffle placed the observed ALT there. The null comparisons use promoter SNVs, because
  both null sets contain SNVs only.
- **Gene blocks:** non-promoter variants use the MAF `Hugo_Symbol`. Random-null variants
  are each their own block.
- **"|logFC| between CRC subtypes":** the maximum |logFC| across the four CMS
  one-vs-rest contrasts.
- **Window sensitivity "r":** both Pearson r and Spearman rho are reported.
- **Not implemented:** transcription-factor binding-site and motif-disruption overlap
  (S3 Table), because the manuscript does not name the annotation or the motif-scanning method.
