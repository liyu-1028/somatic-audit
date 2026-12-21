# Event-Level Verification & Reproducibility Summary (`2.0.1-ismb2027-rev1`)

This directory (`evaluation/ismb2027_rev1/`) provides complete event-level verification ledgers accompanying **somatic-audit** (`2.0.1-ismb2027-rev1`), paired with the frozen production outputs in `evaluation/ismb2027/`.

## Published Ledgers

| File | Scope & Key Verification Invariants |
| :--- | :--- |
| `unit_counterexamples_log.json` | 9 standalone synthetic counterexamples + C++17/Python bit-exact parity (`cpp_calls_delta=1`) + pure-Python fallback + phase-unknown vs. *cis*-fragment decoupling. |
| `e1_rev1_summary.json` | E1 probe ablation across 100 PoN wild-type loci (6.79M reads) and 76 BAM-supported held-out indels (76 genes, 41 samples), plus 126-event archived replay subsets (`126 / 112 / 98`). |
| `e1_heldout76_paired_comparison.tsv` | Paired locus-level and 41-sample cluster-bootstrap contrasts across all 6 FASTQ probing strategies (incl. 12 bp guarded vs. 15 bp exact-only and 70-locus prefix-filtered sensitivity). |
| `e1_126_archived_replay_disclosure.json` | Fixed-set 126-event archived attribution replay comparing `T1`–`T4` and `Flat_MultiLabel_CleanTP`. |
| `e2_rev1_summary.json` | Full 540-sample StressGrid integer conservation (`740` truth events/cell × 9 cells), FreeBayes `QUAL=0` vs. `0 < QUAL < 0.0101` raw VCF audit (`0` missing `QUAL=.` across `1,560,608` records), and 60-template cluster-bootstrap 95% CIs. |
| `e2_p10_d180_2x2_grid.tsv` | Orthogonal `2 × 2` (`QUAL ∈ {15, 20} × AF ∈ {2%, 4%}`) LoFreq cutoff sweep on identical archived raw candidates (`607/607` native `FILTER=PASS`). |
| `e3_rev1_summary.json` | 21 wet-lab SEQC2 region×condition runs (`16` tumour, `5` negative-control; `13` unique HCC1395/HCC1395BL BAM pairs) with `2,100` mutually exclusive primary records and `15` negative-control runs at strict `TP = 0`. |
| `e3_rev1_63rows_dual_scoring.tsv` | Complete 63-row (`21 runs × 3 callers`) exact and atomised recall + somatic FP/Mb table computed from identical scoring objects. |
| `e3_rev1_event_ledger.tsv` | All `2,100` unique `(pair, caller, event)` tumour primary attribution records with independent BAM `phase_evidence_status`. |
| `e4_rev1_summary.json` | Cross-modality reconciliation (GRCh38 ALT-contig `MAPQ=0` rescue, `minimap2` vs. `BWA-MEM` TOST equivalence, 4×4 all-class CNVkit PPV/recall, dual-scale 400-sample cohort yield). |
| `e4_v3main_94mnv_ledger.tsv` | Per-event decomposition of all `94` `V3_Main` MNVs (`0/94` exact vs. `82/94` complete constituent recovery, `0/94` partial, `12/94` unrecovered). |

## Quick Verification (Zero Large Downloads Required)

```bash
g++ -O3 -std=c++17 src/auditor/_fast_probe.cpp -lz -o src/auditor/_fast_probe
python benchmark.py test --unit-only --require-cpp
python benchmark.py reconcile
python benchmark.py figures
```
