#!/usr/bin/env python3
"""Freeze the ISMB/ECCB 2027 production protocol manifest prior to launching E1-E4."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.provenance import AUDITOR_VERSION, build_run_manifest


def _resolve_dir(env_key: str, probe_exe: str) -> Path:
    val = os.environ.get(env_key)
    if val:
        return Path(val)
    found = shutil.which(probe_exe)
    if found:
        return Path(found).parent
    return Path("/usr/bin")


BIO_BIN = _resolve_dir("SOMATIC_AUDIT_BIO_BIN", "samtools")
CALLER_BIN = _resolve_dir("SOMATIC_AUDIT_CALLER_BIN", "lofreq")
VD_BIN = _resolve_dir("SOMATIC_AUDIT_VARDICT_BIN", "vardict-java")
RTG_BIN = _resolve_dir("SOMATIC_AUDIT_RTG_BIN", "rtg")
GATK_BIN = _resolve_dir("SOMATIC_AUDIT_GATK_BIN", "gatk")

OUT_DIR = ROOT / "evaluation/ismb2027"


def _ver(bin_p: Path, args: list[str], extra_path: Path | None = None) -> str:
    if not bin_p.exists():
        return "MISSING"
    env = dict(os.environ)
    ps = [str(bin_p.parent), str(BIO_BIN)]
    if extra_path:
        ps.insert(0, str(extra_path))
    env["PATH"] = ":".join(ps + [env.get("PATH", "")])
    env["LD_LIBRARY_PATH"] = f"{BIO_BIN.parent / 'lib'}:{env.get('LD_LIBRARY_PATH', '')}"
    try:
        res = subprocess.run([str(bin_p), *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env, timeout=30)
        for ln in res.stdout.splitlines():
            if ln.strip():
                return ln.strip()[:120]
    except Exception as exc:
        return f"ERR:{exc}"
    return "UNKNOWN"


def build_frozen_protocol() -> dict[str, Any]:
    config = {
        "protocol_id": "ISMB_ECCB_2027_FROZEN_V1",
        "e1_probe_primary": {
            "probe_mode": "guarded_competitive",
            "search_scope": "panel_padded",
            "panel_pad_bp": 150,
            "flank_bp": 12,
            "max_flank_mm": 2,
            "min_support_fragments": 2,
            "sensitivity_flank_bp": [15],
        },
        "e1_bam_highconf": {
            "min_mapq": 20,
            "min_baseq": 20,
            "exclude_flags_hex": "0xF04",
            "dedup_overlapping_mates_by_qname": True,
            "exclude_discordant_mates_from_alt": True,
        },
        "e2_stressgrid_full540": {
            "n_templates": 60,
            "n_cells": 9,
            "n_samples": 540,
            "purities": [0.10, 0.25, 0.60],
            "depths": [30, 80, 180],
            "truth_variants_per_cell": 740,
            "rerun_scope": "E2_FULL_LOFREQ_AND_FREEBAYES_PRETHRESHOLD",
            "lofreq_ops": {"OP_A": {"min_qual": 20.0, "min_af": 0.04}, "OP_B": {"min_qual": 15.0, "min_af": 0.02}},
            "freebayes_ops": {
                "QUAL_A": {"min_qual": 0.0101, "min_af": 0.04, "min_ao": 0},
                "QUAL_20": {"min_qual": 20.0, "min_af": 0.04, "min_ao": 0},
                "QUAL_30": {"min_qual": 30.0, "min_af": 0.04, "min_ao": 0},
                "AO5_AF4": {"min_qual": 0.0, "min_af": 0.04, "min_ao": 5},
                "AO6_AF2": {"min_qual": 0.0, "min_af": 0.02, "min_ao": 6},
            },
            "bootstrap_resampling_unit": "60_templates",
            "bootstrap_draws": 10000,
        },
        "e3_wetlab_seqc2_paired": {
            "callers": ["gatk_mutect2", "lofreq_somatic", "vardict_paired_strong"],
            "excluded_callers": {"strelka2_2.9.10": "binary_segfault_rc_-11_on_ubuntu22_wsl2"},
            "normal_control_pairing": "disjoint_SPP_100X_0pct_rep3_indep",
            "regions": {
                "Primary_chr22_20.005_22Mb": {"depths": [30, 80, 200], "purities": [0, 10, 20, 100], "n_pairs": 12},
                "Extended_chr22_22_24Mb": {"depths": [30, 80], "purities": [0, 10, 20, 100], "n_pairs": 8},
                "WES_IM5": {"pair": "WES_FD_T_1_vs_WES_FD_N_1", "n_pairs": 1},
            },
            "zero_pct_negctrl_policy": "sample_role=negative_control_strict_TP_eq_0",
        },
        "e4_multimodality_readonly_sources": [
            "evaluation/nargab_rev2/mc4_cnvkit_7arm_report.json",
            "evaluation/nargab_rev2/mc5_ref_mapq_ablation_report.json",
            "evaluation/nargab_rev2/mc6_unified_3tier_report.json",
            "evaluation/nargab_rev2/mc8_statistical_inference_report.json",
            "evaluation/nargab_rev2/mc10_fourway_400_report.json",
            "evaluation/nargab_rev2/mc2_confirmatory_200_report.json",
        ],
    }

    tool_vers = {
        "minimap2": _ver(BIO_BIN / "minimap2", ["--version"]),
        "bwa": _ver(BIO_BIN / "bwa", []),
        "samtools": _ver(BIO_BIN / "samtools", ["--version"]),
        "bcftools": _ver(BIO_BIN / "bcftools", ["--version"]),
        "lofreq": _ver(CALLER_BIN / "lofreq", ["version"]),
        "freebayes": _ver(BIO_BIN / "freebayes", ["--version"]),
        "vardict_java": "1.8.4 (nargab-vardict)",
        "gatk": _ver(GATK_BIN / "gatk", ["--version"]),
        "rtg": _ver(RTG_BIN / "rtg", ["version"]),
        "cnvkit": _ver(BIO_BIN / "cnvkit.py", ["version"]),
    }

    inputs = {
        "manifest_1248": ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv",
        "truth_variants_grch38": ROOT / "data/v3_release/tabular/v3_truth_variants_grch38.tsv",
        "im5_bed": ROOT / "data/v3_release/beds/IM5_compact_grch38.bed",
        "im3_bed": ROOT / "data/v3_release/beds/IM3_compact_grch38.bed",
        "ref_full_hg38": ROOT / "data/v3_pilot/ref/hg38.fa",
        "ref_primary_hg38": ROOT / "data/nargab_rev2_work/ref/hg38_primary_only.fa",
        "seqc2_primary_bed": ROOT / "data/nargab_rev2_work/mc7_external/run_work/chr22_20p005_22_hc.bed",
        "seqc2_extended_bed": ROOT / "data/nargab_rev2_work/mc7_external/run_work/chr22_22_24_hc.bed",
        "seqc2_wes_im5_bed": ROOT / "data/nargab_rev2_work/mc7_external/run_work/im5_hc.bed",
    }

    manifest = build_run_manifest(
        run_id="ISMB_ECCB_2027_FROZEN_V1",
        execution_mode="fresh_extraction",
        config=config,
        inputs=inputs,
        tool_versions=tool_vers,
    )
    return manifest


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    m = build_frozen_protocol()
    out_p = OUT_DIR / "FROZEN_PROTOCOL_ISMB2027.json"
    out_p.write_text(json.dumps(m, indent=2), encoding="utf-8")
    print(f"[FROZEN] Wrote {out_p} | auditor={AUDITOR_VERSION} | code_sha256={m['code_sha256'][:16]}... | config_digest={m['config_digest'][:16]}...")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
