# CRCRegCheck

[![PyPI version](https://img.shields.io/badge/version-0.1.0-blue)](https://github.com/lolsripal/CRCRegCheck)
[![Python](https://img.shields.io/badge/python-3.12-blue)](https://github.com/lolsripal/CRCRegCheck)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Computational framework for screening personal genetic data against promoter regions of colorectal cancer (CRC)–associated genes, scored using the **Evo2-40B** DNA foundation model to estimate regulatory variant impact.


## ⚡ Installation

```bash
git clone https://github.com/lolsripal/CRCRegCheck.git
cd CRCRegCheck
conda env create -f environment.yml && conda activate crcregcheck   # Python 3.12.2
# or, with an existing Python 3.12: pip install -r requirements.txt
```

Pinned versions: pandas 2.3.2, NumPy 2.2.3, SciPy 1.16.2 and statsmodels 0.14.6.
statsmodels 0.14.2 cannot import `statsmodels.api` with SciPy 1.16.2; see `requirements.txt`.

Set your NVIDIA API key. `.env` is git-ignored, so never commit it:

```bash
echo "NVIDIA_API_KEY=<your key>" > .env
```

Run the tests with `pytest tests/`. They use synthetic data and make no API calls.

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
  │   Evo2 Sequence Scorer   │  REF and ALT sequences → NVIDIA API (teacher-forced ln p)
  └──────────┬───────────────┘
             │  impact_df  [delta = f(ref) − f(alt)]
             ▼
  ┌──────────────────┐
  │   Report Builder │  summary / top findings / limitations / next steps
  └──────────────────┘
```

A **delta score** reflects the magnitude of sequence-level disruption introduced by a variant. For a sequence S, `f(S)` is the mean per-token natural-log probability that Evo2-40B assigns to each base given the preceding bases (teacher forcing; nothing is generated). The delta score is `Δ = f(S_ref) − f(S_alt)`. A higher delta score indicates the alternate allele makes the promoter look less plausible to the model — a proxy for disruption of transcription factor binding or regulatory grammar. Indels change the window length, so their deltas are not directly comparable to SNV deltas.

The single implementation is in [`pipeline/scoring.py`](pipeline/scoring.py). It is used by the pipeline, the analysis scripts and the app.



## 📊 Key Insights

> Values as reported in the manuscript. The analysis that produced them is not yet reproducible from this repository; see [Reproducibility status](#-reproducibility-status).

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
| `promoter_index.tsv` | Genomic intervals for 1,250 genes — chrom, start, end, strand, SHA1 ref ID (built from the archived run: GRCh38, 2,049 bp windows, strand not recorded) |
| `promoter_fastas/*.fa` | Reference promoter sequences keyed by SHA1 content hash |
| `build_meta.json` | Build provenance: source run directory, gene and promoter counts |

**Evidence tiers** in `crc_gene_catalog.tsv`:

| Tier | Criteria |
|---|---|
| `strong` | FDR < 0.01 and \|logFC\| ≥ 1.0 |
| `moderate` | FDR < 0.05 and \|logFC\| ≥ 0.5 |
| `weak` | All other genes in the signature union |

The bundled pack was built from the archived run `runs/RUN_20260105_190148`. That run used GSE39582 with the Marisa C1–C6 subtypes and GRCh38 promoters; see its [PROVENANCE.md](runs/RUN_20260105_190148/PROVENANCE.md). The current pipeline uses CMS1–4 labels from the CRC Subtyping Consortium, tumour samples only, limma-style empirical Bayes and **GRCh37/hg19** promoters from the Ensembl REST API. Rebuild the pack from a new pipeline run to get the manuscript's settings.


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
| **Variant Impact Table** | Full per-variant table: `variant_id`, `chrom`, `pos`, `ref`, `alt`, `gene_symbol`, `ref_score`, `alt_score`, `delta`, `variant_type`, `length_changing` |
| **Limitations** | Clear non-diagnostic disclaimer |
| **Technical Trace** | Step-by-step execution log (parse → map → score → report) |

The manuscript flags variants with **delta > 0.020** (the 75th percentile of promoter-variant deltas) as high-impact candidates for downstream validation, e.g. luciferase reporter assays or CRISPR perturbation. `analysis/05_statistics.py` recomputes this threshold from the scored data.


## 🔬 Reproducing the manuscript analysis

- `python -m pipeline ...` covers GEO GSE39582, CMS differential expression, the candidate gene set, GRCh37 promoters (2,048 bp, TSS ± 1,024) and Evo2 promoter scoring.
- `analysis/01`–`07` cover the variant set (TCGA COAD/READ, PCAWG), REF/ALT scoring, null controls (AF-matched random variants and uShuffle dinucleotide shuffles), statistics (Wilcoxon, r_rb, Hodges–Lehmann, BCa bootstrap, gene-block permutation, BH), benchmarks (CADD v1.7, DeepSEA, phastCons), window sensitivity and reproducibility. All use seed 42.

See [analysis/README.md](analysis/README.md) for the required input files, the run order and which steps call the paid API. Example API request and response: [docs/evo2_api_example/](docs/evo2_api_example/).


## 🧾 Reproducibility status

- The only run in this repository, `runs/RUN_20260105_190148`, was produced by an earlier version of the code. That version scored reference promoters only, in Evo2 generation mode, on GRCh38 windows of 2,049 bp. See its [PROVENANCE.md](runs/RUN_20260105_190148/PROVENANCE.md).
- The scoring code and the analysis scripts now implement the manuscript's Methods, but they have **not yet been re-run**. This repository therefore contains no outputs for the variant-level results reported in the manuscript.


## 📄 License

Released under the [MIT License](LICENSE). Copyright (c) 2026 Sripal Vajinepalli.




