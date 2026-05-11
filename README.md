# 🧬 CRCRegCheck

**Colorectal Cancer Regulatory Variant Screening Assistant**

CRCRegCheck is an AI-powered, research-grade tool that screens personal genetic data for variants that fall within the promoter regions of colorectal cancer (CRC)–associated genes. It uses [NVIDIA's Evo2-40B](https://health.api.nvidia.com) foundation model for genomic language scoring to estimate the regulatory impact of each variant.

> ⚠️ **Non-diagnostic.** This tool is for educational and research use only. It does not diagnose disease or assess cancer risk.

---

## Table of Contents

- [Overview](#overview)
- [How It Works](#how-it-works)
- [Architecture](#architecture)
- [Knowledge Pack](#knowledge-pack)
- [Setup](#setup)
- [Running the App](#running-the-app)
- [Input Formats](#input-formats)
- [Output & Report](#output--report)
- [Building a Custom Knowledge Pack](#building-a-custom-knowledge-pack)
- [Module Reference](#module-reference)
- [Limitations](#limitations)
- [License](#license)

---

## Overview

CRCRegCheck integrates three components into a single Streamlit web app:

1. **Variant ingestion** — accepts VCF files, 23andMe raw data, or manually pasted variants.
2. **Promoter mapping** — checks each variant against a curated index of ±1024 bp promoter windows around the transcription start sites (TSS) of 1,250 CRC-relevant genes.
3. **Evo2 scoring** — for each promoter-overlapping variant, submits both the reference and alternate promoter sequences to the Evo2 API and computes a delta score (Δ = alt − ref mean token probability) as a proxy for regulatory disruption.

The knowledge pack shipped with this repository was built from **1,350 genes** and **1,250 promoter regions**, derived from a differential expression meta-analysis of CRC subtypes.

---

## How It Works

```
User Input (VCF / 23andMe / paste)
        │
        ▼
  ┌─────────────┐
  │   Intake    │  parse_vcf / parse_23andme_txt / parse_paste
  └──────┬──────┘
         │  variants_df  [variant_id, chrom, pos, ref, alt]
         ▼
  ┌─────────────────────┐
  │  Promoter Mapping   │  map_variants_to_promoters()
  │  (promoter_index)   │  interval overlap on chrom + [start, end]
  └──────────┬──────────┘
             │  mapped_df  [+ gene_symbol, promoter_start, strand]
             ▼
  ┌────────────────────────┐
  │   Evo2 Sequence Scorer │  score_sequence()  ×2 per variant
  │   REF seq → score_ref  │  NVIDIA /v1/biology/arc/evo2-40b/generate
  │   ALT seq → score_alt  │
  └──────────┬─────────────┘
             │  impact_df  [delta = score_alt − score_ref]
             ▼
  ┌──────────────────┐
  │   Report Builder │  build_user_report()
  └──────────────────┘
         │
         ▼
  Streamlit UI  ─  Summary / Top Findings / Limitations / Next Steps
```

---

## Architecture

```
CRCRegCheck-main/
│
├── crc_chatbot_mvp/
│   ├── app.py                        # Streamlit entry point
│   │
│   ├── crc_mvp/                      # Core pipeline package
│   │   ├── agent.py                  # Orchestration — wires intake → mapping → scoring → report
│   │   ├── intake.py                 # Variant parsers (VCF, 23andMe, paste)
│   │   ├── mapping.py                # Promoter-interval overlap
│   │   ├── evo2_scoring.py           # Evo2 API client
│   │   ├── report.py                 # User-facing report builder
│   │   ├── knowledge_pack.py         # KnowledgePack dataclass + loader
│   │   ├── utils.py                  # Filesystem helpers (ensure_dir, load_fasta_by_id)
│   │   └── refalt.py                 # (reserved)
│   │
│   └── scripts/
│       └── build_crc_knowledge_pack.py   # One-time knowledge pack builder
│
└── crc_knowledge_pack/
    ├── build_meta.json               # Build provenance metadata
    ├── crc_gene_catalog.tsv          # 1,350 CRC-associated genes + evidence tiers
    ├── promoter_index.tsv            # 1,250 promoter intervals (chrom, start, end, strand)
    └── promoter_fastas/              # SHA1-keyed FASTA files for each promoter window
```

---

## Knowledge Pack

The pre-built knowledge pack lives in `crc_knowledge_pack/` and consists of three artefacts:

| File | Description |
|---|---|
| `crc_gene_catalog.tsv` | Per-gene evidence tier, best log-fold-change, best FDR, and CRC subtypes in which the gene is dysregulated |
| `promoter_index.tsv` | Genomic coordinates of promoter windows (TSS ± 1024 bp) for each gene, plus the SHA1 ID linking to the FASTA |
| `promoter_fastas/*.fa` | Reference promoter sequences named by their SHA1 content hash |

**Evidence tiers** in `crc_gene_catalog.tsv`:

| Tier | Criteria |
|---|---|
| `strong` | FDR < 0.01 and \|logFC\| ≥ 1.0 |
| `moderate` | FDR < 0.05 and \|logFC\| ≥ 0.5 |
| `weak` | All other genes present in the signature union |

Build provenance is recorded in `build_meta.json`:
```json
{
  "source_run_dir": "runs/RUN_20260105_190148",
  "n_genes": 1350,
  "n_promoters": 1250,
  "n_promoter_fastas_written": 1250
}
```

---

## Setup

### Prerequisites

- Python 3.10+
- Git LFS (for large data files — `.parquet`, `.gz`)
- An [NVIDIA NGC](https://health.api.nvidia.com) API key with access to the **Evo2-40B** biology endpoint

### Installation

```bash
# 1. Clone (with LFS)
git lfs install
git clone https://github.com/lolsripal/CRCRegCheck.git
cd CRCRegCheck/crc_chatbot_mvp

# 2. Install dependencies
pip install streamlit pandas numpy requests python-dotenv

# 3. Set your NVIDIA API key
echo "NVIDIA_API_KEY=nvapi-..." > .env
```

---

## Running the App

```bash
cd crc_chatbot_mvp
streamlit run app.py
```

The app will open in your browser at `http://localhost:8501`.

---

## Input Formats

The sidebar lets you choose one of three input modes:

### VCF File (`.vcf`)

Standard 4-column VCF (tab-separated). Lines beginning with `#` are treated as headers and skipped.

```
#CHROM  POS         ID  REF  ALT  ...
chr5    112175770   .   G    A
chr17   7673803     .   C    T
```

Multi-allelic `ALT` fields are split on `,` and only the first allele is used.

### 23andMe Raw Data (`.txt`)

Tab-separated file with `rsid`, `chromosome`, `position`, and `genotype` columns. Lines beginning with `#` are skipped.

```
# rsid  chromosome  position  genotype
rs6983267   8       128413305   GG
rs4779584   15      31880048    CT
```

The two bases of the genotype are treated as `ref` and `alt` respectively.

### Paste Variants

One variant per line, four whitespace-separated fields:

```
chr pos ref alt
5 112175770 G A
17 7673803 C T
```

`chr` / `CHR` prefixes are stripped automatically.

---

## Output & Report

After a run, the app displays four sections:

**Results Summary** — How many variants were found in promoter regions and a plain-English interpretation.

**Top Findings** — Up to five variants with the largest absolute Evo2 delta score, listed by variant ID and the gene whose promoter they map to.

**Limitations** — A clear, non-negotiable reminder of what this tool does and does not assess.

**Suggested Next Steps** — Guidance on whether to seek genetic counseling or clinical testing.

An expandable **Technical Trace** shows the full step-by-step execution log (variants parsed → mapped → scored → reported).

A downloadable **Variant Impact Table** is shown below the report, with columns:

| Column | Description |
|---|---|
| `variant_id` | Source-assigned ID (rsid, vcf_*, paste_*) |
| `chrom` / `pos` / `ref` / `alt` | Variant coordinates and alleles |
| `gene_symbol` | Promoter-overlapping CRC gene |
| `ref_score` | Mean Evo2 token probability on reference promoter |
| `alt_score` | Mean Evo2 token probability on alternate promoter |
| `delta` | `alt_score − ref_score` (negative = predicted disruption) |

---

## Building a Custom Knowledge Pack

If you have your own differential expression results and promoter FASTAs, use the build script to create a new knowledge pack:

```bash
python crc_chatbot_mvp/scripts/build_crc_knowledge_pack.py \
  --run_dir path/to/your/analysis_run \
  --out_pack_dir crc_knowledge_pack \
  --promoter_window "TSS±1024bp"
```

### Expected `run_dir` layout

```
run_dir/
├── 06_de/
│   ├── DE_subtype1.tsv.gz    # columns: gene, logFC (or logfc), qval (or FDR or fdr)
│   └── DE_subtype2.tsv.gz
│
├── 07_signatures/
│   └── signature_union.tsv   # required column: gene
│
└── 08_promoters/
    ├── promoters.tsv          # columns: gene, chrom, tss, start, end, fasta, [strand]
    └── fasta/
        ├── GENE1.fa
        └── GENE2.fa
```

The script produces `crc_gene_catalog.tsv`, `promoter_index.tsv`, `promoter_fastas/`, and `build_meta.json` in `--out_pack_dir`.

> **Note:** Point `app.py`'s `knowledge_pack_dir` variable to your new pack directory after building.

---

## Module Reference

### `agent.py` — `run_agent()`

The top-level orchestrator. Calls intake → mapping → Evo2 scoring → report in sequence. Returns `(report: dict, impact_df: DataFrame, trace: list[str])`.

Key helpers:

- `load_promoter_sequence(gene, knowledge_pack_dir)` — reads the gene's promoter FASTA, resolved via `build_meta.json → source_run_dir → 08_promoters/fasta/<gene>.fa`.
- `apply_variant_to_sequence(seq, promoter_start, variant_pos, ref, alt)` — performs single-nucleotide substitution at the correct 0-based index; emits a warning on reference mismatch.

### `intake.py` — Variant Parsers

| Function | Input | Notes |
|---|---|---|
| `parse_vcf(path)` | `.vcf` path | Skips `#` headers; first ALT allele only |
| `parse_23andme_txt(path)` | `.txt` path | Requires 4-column format; skips 1- or 3-base genotypes |
| `parse_paste(text)` | raw string | Exactly 4 fields per line; strips `chr`/`CHR` prefix |

All parsers return a `DataFrame` with columns `[variant_id, chrom, pos, ref, alt]`.

### `mapping.py` — `map_variants_to_promoters()`

Loads `promoter_index.tsv` and performs a vectorised interval overlap (chrom equality + `start ≤ pos ≤ end`) for every variant. Chromosome strings are normalised (strips `chr`/`CHR`) before comparison. Returns the input DataFrame with extra columns `[mapped, gene_symbol, promoter_start, promoter_end, strand]`; unmapped rows have `mapped=False`.

### `evo2_scoring.py` — `score_sequence()`

POSTs a promoter sequence to the NVIDIA Evo2 `/generate` endpoint with `top_k=1` and `enable_sampled_probs=True`. Returns the mean of `sampled_probs` as a scalar float. Requires the `NVIDIA_API_KEY` environment variable.

### `report.py` — `build_user_report()`

Builds the final user report dictionary. When `impact_df` is empty it returns a "no findings" report. Otherwise it ranks variants by `|delta|`, surfaces the top 5 as `top_findings`, and fills standard `limitations` and `suggested_next_steps` fields.

### `knowledge_pack.py` — `KnowledgePack` / `load_knowledge_pack()`

Dataclass holding `gene_catalog` and `promoter_index` as DataFrames. Call `load_knowledge_pack(pack_dir)` to load both TSVs at once.

### `utils.py`

- `ensure_dir(p)` — `mkdir -p` wrapper.
- `load_fasta_by_id(ref_seq_id, knowledge_pack_dir)` — reads a FASTA from `promoter_fastas/<ref_seq_id>.fa` by its SHA1 content ID.

---

## Limitations

- **Promoter regions only.** Coding variants, UTRs, enhancers, splice sites, copy-number changes, and structural variants are not assessed.
- **CRC genes only.** The knowledge pack is limited to genes flagged in the included differential expression meta-analysis. Novel or understudied CRC genes are not covered.
- **No validated clinical thresholds.** The Evo2 delta score is a model-based proxy; it has not been calibrated against experimentally validated pathogenicity data.
- **Evo2 API dependency.** Scoring requires a live NVIDIA API key and internet access; the tool does not function offline.
- **Not diagnostic.** Results describe possible regulatory signals in research genes. They do not predict cancer risk, presence, or prognosis.

---

## License

See [LICENSE](LICENSE) in the repository root.
