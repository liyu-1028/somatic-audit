# somatic-audit: Mechanistic Multi-Layer Evidence Auditor for Somatic Cancer Sequencing

[![CI](https://github.com/liyu-1028/somatic-audit/actions/workflows/ci.yml/badge.svg)](https://github.com/liyu-1028/somatic-audit/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25489133.svg)](https://doi.org/10.5281/zenodo.25489133)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Standalone, deterministic **mechanistic multi-layer evidence auditor** (`src/auditor`, version `2.0.1-ismb2027-rev1`) and reproducible evaluation suite accompanying our **ISMB/ECCB 2027** submission:

> *Mechanistic multi-layer evidence auditing disentangles physical support, alignment ambiguity, and algorithmic failure in somatic cancer sequencing*

---

## Core Capabilities

1. **Dual-Mode Layered Evidence Auditing (`Real-Data Mode` & `Simulation-QC Mode`)**
   - **Layer 3a (Pre-alignment FASTQ fragments):** C++17-accelerated (`src/auditor/_fast_probe.cpp`, transparent pure-Python fallback) competitive allele probing guarded by a zero-false-negative 3-block Pigeonhole reference-homology screen (`BED ± 150 bp` ∪ `[p − 1000, p + 1000]`), paired-end `QNAME` deduplication, discordant-mate isolation, and explicit non-zero rejection (`None`, never imputed as `0`).
   - **Layer 3b (Post-alignment high-confidence BAM fragments):** Primary, non-duplicate, non-supplementary (`0xF04` excluded) fragment support at `MAPQ >= 20`, `BQ >= 20`, effective `MAPQ = 0` fraction (`ρ₀`), and independent spanning-fragment *cis* phasing.
   - **Layer 4 (Pre-threshold vs. filtered VCF auditing):** Mandatory named `--tumor-sample` / `--normal-sample` column binding (preventing alphabetical column-order swaps in multi-sample VCFs such as `GATK Mutect2`), mutually exclusive 5-state `AF × QUAL` decomposition, and strict `TP = 0` accounting on `0%` negative controls.
   - **Layer 5 (Multi-tier representation scoring):** Simultaneous exact normalized record matching and atomised constituent-SNV scoring computed from identical scoring objects, resolving bidirectional MNV representation asymmetry without conflating physical phasing.
   - **Mutually exclusive primary attribution & cryptographic provenance:** Deterministic priority attribution conserving `Σ |{e : ℓ_pri(e) = ℓ}| = |E|`, with co-occurring secondary observations logged separately and SHA-256 source/config/input provenance manifests.

---

## Repository Structure

```text
somatic-audit/
├── audit_cli.py                   # Standalone CLI for Real-Data or Simulation-QC auditing
├── benchmark.py                   # Unified test, benchmark, ledger-verification, and figure entrypoint
├── src/
│   ├── auditor/                   # Core standalone library (probes, _fast_probe.cpp, bam_inspect, vcf_parse, scoring, attribution, provenance, unit tests)
│   └── benchmarks/                # Benchmark & verification scripts (E1-E4, reconciliation, figure plotting)
├── examples/mini_demo/            # Tiny (<5 KB) self-contained end-to-end FASTQ+BAM+VCF demo
├── evaluation/
│   ├── ismb2027_rev1/             # Complete event-level verification ledgers (11 JSON/TSV files)
│   └── ismb2027/                  # Frozen production benchmark summaries & protocol manifest
├── figures/                       # Publication vector PDFs and 300-DPI PNGs (Figures 1-4)
├── manifests/                     # Sample & truth cohort manifest (1,248 sequencing records)
├── Dockerfile                     # Reproducible container with C++17 toolchain & bioinformatics callers
└── requirements.txt               # Core Python dependencies
```

---

## Quick Start (Zero Large Downloads Required, < 10 seconds)

### 0. Install Python dependencies and build the C++17 probe accelerator
```bash
pip install -r requirements.txt
g++ -O3 -std=c++17 src/auditor/_fast_probe.cpp -lz -o src/auditor/_fast_probe
```

### 1. Run standalone unit counterexamples & C++/Python bit-exact parity checks (~1.4 s)
```bash
python benchmark.py test --unit-only --require-cpp
```

### 2. Run the end-to-end CLI on the bundled 4.3 KB real-format demo (~0.5 s)
The bundled `examples/mini_demo/` dataset exercises all core safeguards in one run: named sample binding on a column-swapped VCF (`DEMO_NORMAL` in col 0, `DEMO_TUMOR` in col 1), explicit filter cutoff (`DEMO_AF_CUTOFF`), intact parent MNV representation mismatch with decoupled phase status (`DEMO_CIS_MNV_1/2`), and exact tandem-repeat homology rejection (`DEMO_REPEAT_DEL` → `fastq_status="rejected_homology"`, `S_FQ=None`):

```bash
python audit_cli.py \
  --fasta examples/mini_demo/mini_ref.fa \
  --truth examples/mini_demo/mini_truth.tsv \
  --vcf examples/mini_demo/mini_mutect2.vcf \
  --bam examples/mini_demo/mini_tumor.bam \
  --fastq examples/mini_demo/mini_tumor.R1.fastq.gz examples/mini_demo/mini_tumor.R2.fastq.gz \
  --panel-bed examples/mini_demo/mini_panel.bed \
  --profile mutect2_pass \
  --tumor-sample DEMO_TUMOR --normal-sample DEMO_NORMAL \
  --probe-mode guarded_competitive \
  --out /tmp/mini_demo_audit.json
```

### 3. Verify all E1–E4 event-level conservation ledgers & regenerate Figures 1–4
```bash
python benchmark.py reconcile   # Verify all E1-E4 conservation, negative-control TP=0, and provenance invariants
python benchmark.py figures     # Regenerate Figures 1-4 (PDF + 300-DPI PNG) directly from verified JSON ledgers
```

### Docker
```bash
docker build -t somatic-audit .
docker run --rm somatic-audit
```

---

## Reproducibility Tiers & Full Raw Data Access

| Tier | What It Reproduces | External Data Needed | Typical Runtime |
| :--- | :--- | :--- | :--- |
| **Level 1 (Included in repo)** | C++17 build, 9 unit counterexamples + parity, `examples/mini_demo` CLI run, E1–E4 ledger reconciliation (`benchmark.py reconcile`), Figures 1–4 regeneration (`benchmark.py figures`) | **None** | `< 10 s` |
| **Level 2 (V3 MSK-IMPACT)** | E1 probe ablation (100 PoN loci + 76 held-out indels) and E2 full 540-sample StressGrid alignment & pre-threshold dual calling (`benchmark.py e1`, `benchmark.py e2`) | Science Data Bank (`DOI: 10.57760/sciencedb.0131a`) + GRCh38 FASTA | E1: `~2.7 min`; E2: `~4.6 h` (peak 11.8 GB RSS) |
| **Level 3 (Wet-lab SEQC2)** | E3 21 region×condition wet-lab SEQC2 runs (`13` unique HCC1395/HCC1395BL BAM pairs; Mutect2, LoFreq somatic, VarDictJava; `benchmark.py e3`) | Public SEQC2 HCC1395/HCC1395BL (`BioProject PRJNA504037` / FDA SEQC2 truth BED & VCF) + GRCh38 primary FASTA | `~54 min` (peak 4.7 GB RSS) |

When running Level 2/3 pipelines outside the Docker image, place `samtools`, `bcftools`, `minimap2`, `freebayes`, `lofreq`, `gatk`, and `vardict-java` on `PATH` (or override binary directories via `SOMATIC_AUDIT_BIO_BIN`, `SOMATIC_AUDIT_CALLER_BIN`, `SOMATIC_AUDIT_GATK_BIN`, and `SOMATIC_AUDIT_VARDICT_BIN`).

---

## Data Availability & Citation

- **Archival software release (Zenodo):** `https://doi.org/10.5281/zenodo.25489133` (release tag `v2.0.1-ismb2027-rev1`).
- **V3 MSK-IMPACT synthetic pan-cancer benchmark dataset:** Science Data Bank (`https://doi.org/10.57760/sciencedb.0131a`).
- **Wet-lab somatic validation dataset:** SEQC2 HCC1395/HCC1395BL reference cohorts (Fang *et al.*, *Nature Biotechnology* 2021; NCBI BioProject `PRJNA504037`).
- **License:** MIT (`LICENSE`). Citation metadata is provided in `CITATION.cff`.
