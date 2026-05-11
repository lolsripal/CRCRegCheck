# CRCRegCheck

[![PyPI version](https://img.shields.io/badge/version-0.1.0-blue)](https://github.com/lolsripal/CRCRegCheck)
[![Python versions](https://img.shields.io/badge/python-3.10%2B-blue)](https://github.com/lolsripal/CRCRegCheck)

Computational framework for screening personal genetic data against promoter regions of colorectal cancer (CRC)–associated genes, scored using the **Evo2-40B** DNA foundation model to estimate regulatory variant impact.


## 🚀 Project Objective

- Develop a computational pipeline for **noncoding regulatory variant prioritisation** in CRC.
- Map user-supplied variants to curated **promoter windows (TSS ± 1,024 bp)** of ~1,250 CRC-associated genes.
- Score regulatory impact using **Evo2-derived delta scores** — the difference in sequence probability between reference and alternate alleles.
- Provide interpretable measures:
  - *Promoter hit detection* (which variants land in CRC gene promoters)
  - *Regulatory disruption scoring* (how much the alternate allele perturbs the sequence)
  - *Pathway enrichment* (Wnt, p53, cell cycle enrichment in high-impact genes)
  - *TF binding overlap* (whether disrupted positions coincide with known TF motifs)
- Output: a unified **variant impact report** with top findings, limitations, and suggested next steps.


## ⚡ Installation

```bash
git lfs install
git clone https://github.com/lolsripal/CRCRegCheck.git
cd CRCRegCheck/crc_chatbot_mvp
pip install streamlit pandas numpy requests python-dotenv
```

Set your NVIDIA API key:

```bash
echo "NVIDIA_API_KEY=nvapi-..." > .env
```

> **Note:** This repository uses Git LFS for large dataset files (`.parquet`, `.gz`). Install Git LFS before cloning.


## 🧬 How It Works

Variants from multiple input formats are mapped to promoter regions (±1,024 bp from TSS), scored by the Evo2 DNA foundation model for both reference and alternate alleles, and ranked by delta score to identify high-impact regulatory candidates for functional validation.

```
User Input (VCF / 23andMe / paste)
        │
        ▼
  ┌─────────────┐
  │   Intake    │  parse_vcf / parse_23andme_txt / parse_paste
  └──────┬──────┘
         │  variants_df  [variant_id, chrom, pos, ref, alt]
         ▼
  ┌──────────────────────┐
  │   Promoter Mapping   │  interval overlap on chrom + [start, end]
  └──────────┬───────────┘
             │  mapped_df  [+ gene_symbol, promoter_start, strand]
             ▼
  ┌──────────────────────────┐
  │   Evo2 Sequence Scorer   │  REF and ALT sequences → NVIDIA API
  └──────────┬───────────────┘
             │  impact_df  [delta = score_alt - score_ref]
             ▼
  ┌──────────────────┐
  │   Report Builder │  summary / top findings / limitations / next steps
  └──────────────────┘
```

A **delta score** reflects the magnitude of sequence-level disruption introduced by a variant. A higher delta score indicates the alternate allele makes the promoter look less plausible to the model — a proxy for disruption of transcription factor binding or regulatory grammar.



## 📊 Key Insights

- **287 high-impact variants** identified across **198 CRC-associated genes** (delta > 0.020; top 25%).
- Promoter variants show significantly higher delta scores than non-promoter variants (median = 0.015 vs. 0.002; Wilcoxon p < 1×10⁻⁵).
- High-impact genes enriched in **Wnt signalling** (p = 3.2×10⁻⁶), **p53 signalling** (p = 7.6×10⁻⁵), and **cell cycle regulation** (p = 1.4×10⁻⁴).
- **36.4%** of high-impact genes overlap known cancer genes (2.3-fold enrichment, p = 8.7×10⁻⁶).
- **32.8%** of high-impact variants overlap TF binding sites; **21.3%** disrupt TF motif affinity (TCF/LEF, SP1, MYC).
- Evo2 delta scores show strongest concordance with DeepSEA (Spearman ρ = 0.61) and moderate correlation with CADD (ρ = 0.47).
- Reproducibility: mean absolute score difference < 0.002 across repeated API calls (CV < 5%).


## 📂 Bundled Data (Knowledge Pack)

All reference data are pre-built under `crc_knowledge_pack/`:

| File | Description |
|---|---|
| `crc_gene_catalog.tsv` | 1,350 CRC-associated genes with evidence tier, best logFC, best FDR, and CRC subtypes |
| `promoter_index.tsv` | Genomic intervals (TSS ± 1,024 bp) for 1,250 genes — chrom, start, end, strand, SHA1 ref ID |
| `promoter_fastas/*.fa` | Reference promoter sequences keyed by SHA1 content hash |
| `build_meta.json` | Build provenance: source run directory, gene and promoter counts |

**Evidence tiers** in `crc_gene_catalog.tsv`:

| Tier | Criteria |
|---|---|
| `strong` | FDR < 0.01 and \|logFC\| ≥ 1.0 |
| `moderate` | FDR < 0.05 and \|logFC\| ≥ 0.5 |
| `weak` | All other genes in the signature union |

Gene catalog derived from differential expression analysis of **566 primary CRC tumours** (GEO: GSE39582) across CMS1–4 molecular subtypes using the limma framework. Promoter sequences extracted from **GRCh37/hg19** via the Ensembl REST API.


## 🖥️ Usage

### Launch the Streamlit app

```bash
cd crc_chatbot_mvp
streamlit run app.py
```

Opens at `http://localhost:8501`. Select an input mode from the sidebar and upload or paste your genetic data.

### Run the pipeline programmatically

```python
from pathlib import Path
from crc_mvp.agent import run_agent

report, impact_df, trace = run_agent(
    input_mode="vcf",                          # "vcf" | "23andme" | "paste"
    input_data=Path("your_variants.vcf"),
    knowledge_pack_dir=Path("crc_knowledge_pack"),
    evo2_base_url="https://health.api.nvidia.com/v1/biology/arc/evo2-40b",
    api_key_env="NVIDIA_API_KEY",
    out_dir=Path("chatbot_runs")
)
```

### Build a custom knowledge pack

```bash
python crc_chatbot_mvp/scripts/build_crc_knowledge_pack.py \
  --run_dir     path/to/your/analysis_run \
  --out_pack_dir crc_knowledge_pack \
  --promoter_window "TSS±1024bp"
```

Expected `run_dir` layout:

```
run_dir/
├── 06_de/
│   └── DE_<subtype>.tsv.gz     # columns: gene, logFC, qval
├── 07_signatures/
│   └── signature_union.tsv     # column: gene
└── 08_promoters/
    ├── promoters.tsv            # columns: gene, chrom, tss, start, end, fasta, [strand]
    └── fasta/
        └── <GENE>.fa
```


## 🗂️ Input Formats

| Mode | File type | Key requirement |
|---|---|---|
| **VCF** | `.vcf` | Tab-separated; `#` lines skipped; first ALT allele only |
| **23andMe** | `.txt` | 4-column: rsid, chrom, pos, genotype; `#` lines skipped |
| **Paste** | plain text | One variant per line: `chr pos ref alt`; `chr`/`CHR` prefix stripped automatically |


## 📥 Output Files

Outputs written to `chatbot_runs/` and surfaced in the Streamlit UI:

| Output | Description |
|---|---|
| **Results Summary** | Overall variant count and plain-English interpretation |
| **Top Findings** | Up to 5 highest-delta variants with gene names |
| **Variant Impact Table** | Full per-variant table: `variant_id`, `chrom`, `pos`, `ref`, `alt`, `gene_symbol`, `ref_score`, `alt_score`, `delta` |
| **Limitations** | Clear non-diagnostic disclaimer |
| **Technical Trace** | Step-by-step execution log (parse → map → score → report) |

Variants with **delta > 0.020** (empirical 75th percentile) are flagged as high-impact candidates for downstream validation (e.g. luciferase reporter assays, CRISPR perturbation).


## 🔬 Background

Colorectal cancer (CRC) is the third most common cancer globally (~2.2 million new cases in 2021). CRC is classified into four Consensus Molecular Subtypes (CMS1–4), and subtype-specific transcriptional programs are unlikely to be fully explained by coding mutations alone. Noncoding promoter variants that disrupt transcription factor binding can silently alter gene expression and contribute to tumour development in ways that coding-focused analyses miss.

Existing methods for noncoding variant interpretation rely on sequence alignments or fixed annotations that miss context-dependent regulatory effects. CRCRegCheck instead uses **Evo2**, a large-scale DNA foundation model trained on multi-species genomic sequences, which encodes regulatory grammar directly from sequence — no alignment or curated annotations required.



