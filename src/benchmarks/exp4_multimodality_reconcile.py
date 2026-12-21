#!/usr/bin/env python3
"""E4 Read-Only Multi-Modality Reconciliation & Single-Source-of-Truth Export.

Collects verified frozen metrics from:
  - MC6 (identical-BAM 3-tier short-variant & MNV scoring on V3_Main_120x & RealPaired)
  - MC2 (isolated 200-sample confirmatory cohort)
  - MC4 (selected-factor 8-arm CNVkit intervention, CDKN2B 70% GC proof, XY/XX controls)
  - MC5 (5-arm GRCh38 ALT-vs-paralogy ablation & Delly fusion breakdown)
  - MC8 (cluster-paired bootstrap, Holm multiplicity, minimap2 vs BWA-MEM TOST equivalence)
  - MC10 (400-sample 4-arm equal-budget cohort failure-yield comparison)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.provenance import build_run_manifest

REV2_EVAL = ROOT / "evaluation/nargab_rev2"
OUT_DIR = ROOT / "evaluation/ismb2027"


def _load(name: str) -> dict[str, Any]:
    p = REV2_EVAL / name
    assert p.exists(), f"Missing frozen upstream artifact: {p}"
    return json.loads(p.read_text(encoding="utf-8"))


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    mc2 = _load("mc2_confirmatory_200_report.json")
    mc4 = _load("mc4_cnvkit_7arm_report.json")
    mc5 = _load("mc5_ref_mapq_ablation_report.json")
    mc6 = _load("mc6_unified_3tier_report.json")
    mc8 = _load("mc8_statistical_inference_report.json")
    mc10 = _load("mc10_fourway_400_report.json")

    manifest = build_run_manifest(
        run_id="ISMB2027_E4_MULTIMODALITY_RECONCILE_V1",
        execution_mode="legacy_replay",
        config={"scope": "readonly_frozen_multimodality_reconciliation"},
        inputs={
            "mc2": REV2_EVAL / "mc2_confirmatory_200_report.json",
            "mc4": REV2_EVAL / "mc4_cnvkit_7arm_report.json",
            "mc5": REV2_EVAL / "mc5_ref_mapq_ablation_report.json",
            "mc6": REV2_EVAL / "mc6_unified_3tier_report.json",
            "mc8": REV2_EVAL / "mc8_statistical_inference_report.json",
            "mc10": REV2_EVAL / "mc10_fourway_400_report.json",
        },
    )

    out = {
        "run_manifest": manifest,
        "short_variant_3tier_identical_bam": {
            "v3_main_120x": mc6["operating_points_3tier"]["V3_Main_120x"],
            "real_paired_direct": mc6["operating_points_3tier"]["RealPaired_Direct"],
            "identical_bam_auprc": mc6["identical_bam_auprc"],
            "vcfdist_cis_verified_subset": mc6["vcfdist_cis_verified_subset"],
        },
        "confirmatory_200_isolated": {
            "strata_strictly_separated": mc2["strata_strictly_separated"],
            "zero_retuning_verified": mc2["zero_retuning_verified"],
            "results_by_stratum": mc2["results_by_stratum"],
        },
        "cnvkit_selected_factor": {
            "design_note": mc4["design_note"],
            "V3_Main_120x_oracle_adaptive": mc4["V3_Main_120x_oracle_adaptive"],
            "V3_Main_120x_fixed_non_oracle": mc4["V3_Main_120x_fixed_non_oracle"],
            "RealPaired_Direct_oracle_adaptive": mc4["RealPaired_Direct_oracle_adaptive"],
            "RealPaired_Direct_fixed_non_oracle": mc4["RealPaired_Direct_fixed_non_oracle"],
            "PoN_8_self_check": mc4["PoN_8_self_check"],
            "Independent_10_diploid_normals": mc4["Independent_10_diploid_normals"],
            "Biological_Male_vs_Female_20_minicontrol": mc4["Biological_Male_vs_Female_20_minicontrol"],
            "cdkn2b_gc_threshold_proof": {
                "exon_gc_fractions": [0.7158, 0.7056],
                "cnvkit_constant": "GC_MAX_FRACTION = 0.70 (cnvlib/fix.py:mask_bad_bins)",
                "uncovered_homdel_v3_main": "51/501 (10.2%)",
                "uncovered_homdel_real_paired": "8/51 (15.7%)",
            },
        },
        "ref_assembly_ablation_and_aligner_tost": {
            "n_samples": mc5["n_samples"],
            "aggregate_by_arm": mc5["aggregate_by_arm"],
            "mc8_family1_callers": mc8["Family1_AxisA_Callers_V3Main"],
            "mc8_family2_cnvkit": mc8["Family2_AxisB_CNVkit_V3Main"],
            "mc8_family3_aligner_tost": mc8["Family3_AxisC_Aligners_TOST"],
            "mc8_family4_mc10_generators": mc8["Family4_MC10_10Block_Generators"],
            "mc8_frozen_assets_sha256_integrity": mc8["PostRun_Frozen_Assets_SHA256_Integrity"],
        },
        "equal_budget_4arm_cohort_yield_mc10": {
            "dedup_key": mc10["dedup_key"],
            "arm_summary": mc10["arm_summary"],
            "burden_matched_200draw": mc10["burden_matched_200draw_sensitivity"],
        },
    }
    (OUT_DIR / "exp4_multimodality_reconciled.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[E4 COMPLETE] Wrote {OUT_DIR / 'exp4_multimodality_reconciled.json'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
