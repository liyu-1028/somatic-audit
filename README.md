# somatic-audit: Multi-Layer Evidence Auditor for Somatic Cancer Sequencing

[![CI](https://github.com/liyu-1028/somatic-audit/actions/workflows/ci.yml/badge.svg)](https://github.com/liyu-1028/somatic-audit/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25489132.svg)](https://doi.org/10.5281/zenodo.25489132)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Standalone, deterministic **multi-layer evidence auditor** (`src/auditor`, version `2.2.2-ismb2027`) and reproducible three-benchmark evaluation suite (**E1–E3**) accompanying our **ISMB/ECCB 2027 (Genome Sequence Analysis)** submission:

> *Multi-layer evidence auditing separates physical support, alignment ambiguity, and calling thresholds in somatic cancer sequencing*

---

## Core Capabilities

1. **Dual-Mode Layered Evidence Auditing (`Real-Data Mode` & `Simulation-QC Mode`)**
   - **Layer 3a (Pre-alignment FASTQ fragments):** C++17-accelerated (`src/auditor/_fast_probe.cpp`, transparent bit-exact pure-Python fallback) competitive allele probing guarded by a zero-false-negative 3-block Pigeonhole reference-homology screen (`BED ± 150 bp` ∪ `[p − 1000, p + 1000]`), paired-end `QNAME` deduplication, discordant-mate isolation, and explicit non-zero rejection (`None`, never imputed as `0`).
   - **Layer 3b (Post-alignment high-confidence BAM fragments):** Primary, non-duplicate, non-QCFAIL, non-supplementary (`0xF04` excluded) fragment support at `20 <= MAPQ < 255` (excluding SAM unavailable `MAPQ = 255`) and defined `BQ >= 20` (excluding missing `QUAL = *`), HC-read-set mate concordance, effective `MAPQ = 0` fraction `ρ₀ = max(N_MQ0^all / N^all, N_MQ0^alt / N^alt)`, and independent contiguous spanning-fragment *cis* phasing (including automatic parent-MNV span inspection for split-SNV truth targets).
   - **Layer 4 (Pre-threshold vs. filtered VCF auditing):** Mandatory named `--tumor-sample` binding on multi-sample VCFs (inferring `--normal-sample` on two-sample VCFs unless explicitly supplied, with both names explicitly passed in E3) to prevent alphabetical column-order swaps in multi-sample VCFs such as `GATK Mutect2`; strict `FILTER = PASS` enforcement under `require_pass=True` (rejecting `FILTER = .` per VCFv4.3 §1.6.1); mutually exclusive 5-state `AF × QUAL` decomposition; explicit final-VCF-only handling (`absent_from_final_vcf_internal_stage_unobserved` for callers such as `lofreq_somatic`); and strict `TP ≡ 0` accounting on `0%` negative controls.
   - **Layer 5 (Multi-tier representation scoring):** Simultaneous exact normalised record matching and atomised constituent-SNV scoring computed from identical scoring objects (with strict high-confidence BED boundary clamping), resolving bidirectional MNV representation asymmetry without conflating physical phasing.
   - **Mutually exclusive primary attribution & cryptographic provenance:** Deterministic strict-priority attribution (`exact call ≻ equivalent passing parent/constituent call ≻ L2 injection failure ≻ explicit caller filter/threshold cutoff ≻ alignment/quality loss ≻ low support ≻ non-emission`) conserving `Σ |{e : ℓ_pri(e) = ℓ}| = |E|`, with co-occurring secondary observations logged separately and live SHA-256 source/config/input provenance verification.

---

## Repository Structure

```text
somatic-audit/
├── audit_cli.py                   # Standalone CLI for Real-Data or Simulation-QC auditing
├── benchmark.py                   # Unified test, E1-E3 benchmark, ledger reconciliation, and figure entrypoint
├── src/
│   ├── auditor/                   # Core standalone library (probes, _fast_probe.cpp, bam_inspect, vcf_parse, scoring, attribution, provenance, unit tests)
│   └── benchmarks/                # Self-contained E1-E3 benchmark drivers, reconciliation verifier, and Figures 1-3 renderer
├── examples/mini_demo/            # Tiny (<5 KB) self-contained end-to-end FASTQ+BAM+VCF demo
├── evaluation/ledgers/            # Complete verified event-level & summary ledgers for E1, E2, and E3 (9 JSON/TSV files)
├── figures/                       # Publication vector PDFs and 300-DPI PNGs (Figures 1-3)
├── manifests/                     # Public input manifests (E1 dev100/heldout76 loci, V3 1,248-sample seeds, SEQC2 FTP URLs & MD5s)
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

### 1. Run standalone unit counterexamples & C++/Python bit-exact parity checks (~1.5 s)
```bash
python benchmark.py test --unit-only --require-cpp
```

### 2. Run the end-to-end CLI on the bundled 4.3 KB real-format demo (~0.5 s)
The bundled `examples/mini_demo/` dataset exercises all core safeguards in one run: named sample binding on a column-swapped VCF (`DEMO_NORMAL` in col 0, `DEMO_TUMOR` in col 1), explicit filter cutoff (`DEMO_AF_CUTOFF`), intact parent MNV representation mismatch with parent-span BAM *cis*-phasing (`DEMO_CIS_MNV_1/2` → `phase_evidence_status="cis_spanning_fragments_observed"`), and exact tandem-repeat homology rejection (`DEMO_REPEAT_DEL` → `fastq_status="rejected_homology"`, `fastq_accepted_alt_fragments=None`):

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

### 3. Verify all E1–E3 conservation ledgers (including live `code_sha256` match) & regenerate Figures 1–3
```bash
python benchmark.py reconcile   # Verifies live code_sha256 provenance, E1-E3 conservation, and negative-control TP=0
python benchmark.py figures     # Regenerates Figures 1-3 (PDF + 300-DPI PNG) directly from evaluation/ledgers/
```

### Docker
```bash
docker build -t somatic-audit .
docker run --rm somatic-audit
```

---

## Reproducibility Tiers & External Data Preparation

| Tier | What It Reproduces | External Data Needed | Typical Runtime |
| :--- | :--- | :--- | :--- |
| **Level 1 (Included in repo)** | C++17 build, 10 unit counterexamples + C++/Python parity, `examples/mini_demo` CLI run, live `code_sha256` & E1–E3 ledger reconciliation (`benchmark.py reconcile`), Figures 1–3 regeneration (`benchmark.py figures`) | **None** | `< 10 s` |
| **Level 2 (E1 & E2 synthetic cohorts)** | E1 guarded probe ablation (100 PoN loci + 76 held-out indels from `manifests/e1_*.tsv`) and E2 540-sample StressGrid pre-threshold audit + same-condition `--ploidy {2,10,20}` intervention + 99-MNV audit (`benchmark.py e1`, `benchmark.py e2`) | Science Data Bank V3 (`DOI: 10.57760/sciencedb.0131a`) + GRCh38 FASTA | E1: `~2.5 min`; E2: `~4.6 h` (peak 11.8 GB RSS) |
| **Level 3 (E3 wet-lab SEQC2)** | E3 21 region×condition wet-lab SEQC2 runs (`13` unique HCC1395/HCC1395BL BAM pairs; Mutect2, LoFreq somatic, VarDictJava; `benchmark.py e3`) | Public SEQC2 HCC1395/HCC1395BL (`manifests/seqc2_source_manifest.tsv`, NCBI BioProject `PRJNA489865` / SRA `SRP162370`, truth `v1.2.1` + HC BED `v1.2`) + GRCh38 primary FASTA | `~54 min` (peak 4.7 GB RSS) |

### Environment Variables & SEQC2 Region/BED Preparation (Levels 2–3)
When running Level 2/3 benchmarks outside Docker, place `samtools`, `bcftools`, `bedtools`, `minimap2`, `freebayes`, `lofreq`, `gatk`, and `vardict-java` on `PATH` (or override paths via `SOMATIC_AUDIT_BIO_BIN`, `SOMATIC_AUDIT_CALLER_BIN`, `SOMATIC_AUDIT_GATK_BIN`, `SOMATIC_AUDIT_VARDICT_BIN`, `SOMATIC_AUDIT_V3_DIR`, `SOMATIC_AUDIT_REF_PRIMARY`, `SOMATIC_AUDIT_REF_FULL`, `SOMATIC_AUDIT_REF_MMI`, `SOMATIC_AUDIT_SEQC2_BAMS`, and `SOMATIC_AUDIT_SEQC2_TRUTH`).

**Three explicit E2 execution paths:**
1. **Raw FASTQ full rerun (`python benchmark.py e2`):** When checkpoints/VCFs are absent, aligns all 540 StressGrid PE150 FASTQ pairs (`1,080` files from ScienceDB V3) with `minimap2`, calls pre-threshold LoFreq & FreeBayes, builds all 540 checkpoints + 1,080 VCFs, runs the 24-sample same-condition `--ploidy {2,10,20}` intervention, and audits all 99 MNV observations (`~4.6 h`).
2. **Cached checkpoint/VCF re-extraction (`python src/benchmarks/exp2_stressgrid_full540.py --from-archived`):** Re-aggregates precomputed 540 checkpoints + 1,080 VCFs and reruns the 24-sample ploidy intervention and 99-MNV audit (`~25 min`).
3. **Ledger verification & figure regeneration (`python benchmark.py reconcile` && `python benchmark.py figures`):** Verifies live `code_sha256` provenance and all E1–E3 conservation invariants directly from `evaluation/ledgers/` with zero large downloads (`< 5 s`).

To prepare the region-sliced SEQC2 BAMs and high-confidence BEDs listed in `manifests/seqc2_source_manifest.tsv` (using 0-based half-open BED coordinates so `Primary_chr22` `[20005000, 22000000)` and `Extended_chr22` `[22000000, 24000000)` share zero overlapping bases):
```bash
# 1. Slice each downloaded WGS BAM to chr22:20,000,000-24,010,000 and remove marked duplicates (0x400)
samtools view -b -F 0x400 <downloaded.bwa.dedup.bam> chr22:20000000-24010000 -o <local_bam_name>
samtools index <local_bam_name>
# 2. Slice WES_FD_{T,N}_1.bwa.dedup.bam to IM5_compact_grch38.bed (-L) with -F 0x400 and index
samtools view -b -F 0x400 -L IM5_compact_grch38.bed <downloaded_wes.bam> -o <local_wes_bam>
samtools index <local_wes_bam>
# 3. Intersect SEQC2 High-Confidence_Regions_v1.2.bed to produce the three callable HC BEDs
printf "chr22\t20005000\t22000000\n" | bedtools intersect -a - -b High-Confidence_Regions_v1.2.bed | bedtools sort | bedtools merge > chr22_20p005_22_hc.bed   # 1,501,651 bp (1.502 Mb)
printf "chr22\t22000000\t24000000\n" | bedtools intersect -a - -b High-Confidence_Regions_v1.2.bed | bedtools sort | bedtools merge > chr22_22_24_hc.bed      # 1,889,765 bp (1.890 Mb)
bedtools intersect -a IM5_compact_grch38.bed -b High-Confidence_Regions_v1.2.bed | bedtools sort | bedtools merge > im5_hc.bed                                # 1,033,301 bp (1.033 Mb)
```

---

## Data Availability & Citation

- **Archival software release (Zenodo Concept DOI, resolves to latest version):** `https://doi.org/10.5281/zenodo.25489132` (current release tag `v2.2.2-ismb2027`; prior snapshots preserved at `v2.2.1-ismb2027` [`https://doi.org/10.5281/zenodo.25555726`], `v2.1.0-ismb2027` [`https://doi.org/10.5281/zenodo.25552455`], and `v2.0.1-ismb2027-rev1` [`https://doi.org/10.5281/zenodo.25489133`]).
- **V3 MSK-IMPACT synthetic pan-cancer benchmark dataset:** Science Data Bank (`https://doi.org/10.57760/sciencedb.0131a`).
- **Wet-lab somatic validation dataset:** SEQC2 HCC1395/HCC1395BL reference cohorts (Fang *et al.*, *Nature Biotechnology* 2021; NCBI BioProject `PRJNA489865`, SRA `SRP162370`; exact FTP URLs and MD5s in `manifests/seqc2_source_manifest.tsv`).
- **License:** MIT (`LICENSE`). Citation metadata is provided in `CITATION.cff`.
