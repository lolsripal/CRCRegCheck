# Provenance of RUN_20260105_190148

This run is kept unchanged as a record. It was produced on 2026-01-05/06 by an
**earlier version of the pipeline** whose settings differ from the manuscript's Methods:

| Setting | This run | Manuscript / current code |
|---|---|---|
| Genome assembly | GRCh38 (`rest.ensembl.org`) | GRCh37/hg19 (`grch37.rest.ensembl.org`) |
| Promoter window | 2,049 bp (TSS-1024..TSS+1024) | 2,048 bp (TSS-1024..TSS+1023) |
| Subtypes | Marisa C1-C6 from GEO characteristics; 585 samples incl. 19 non-tumour | CMS1-4 (CRCSC labels); tumour samples only |
| Empirical Bayes | fixed prior df = 4, median prior variance | limma moment estimation (fitFDist) |
| Gene selection | top 200 up/down by logFC per subtype, FDR not used | q < 0.05, then top 200 up/down by logFC |
| Evo2 call | `/generate`, 128 new tokens, `sampled_probs` of generated tokens | `/forward`, teacher-forced ln p over the submitted sequence |
| Unit scored | each reference promoter (no variants) | REF and ALT windows per variant; delta = f(ref) - f(alt) |
| statsmodels | 0.14.6 | requirements.txt pins 0.14.6 (see note there) |

Counts: 1,350 candidate genes, 1,250 promoters fetched (100 Ensembl lookup failures,
listed in `08_promoters/fetch_failures.tsv`), and 1,248 promoters scored (2 connection
errors: LRP8 and RIMS3, `11_evo2_scores/errors.tsv`).

The bundled knowledge pack in `crc_knowledge_pack/` was built from this run.
