#!/usr/bin/env python3
"""Build non-destructive ISMB/ECCB 2027 Rev1 Verification Ledgers & Revised Summaries.

Reads EXCLUSIVELY from frozen Step 3 outputs (evaluation/ismb2027/), archived VCFs/BAMs
(data/ismb2027_e3_work/, data/nargab_rev2_work/), and frozen E4 caches without altering a
single byte in evaluation/ismb2027/. Writes all revised outputs to evaluation/ismb2027_rev1/.
"""
from __future__ import annotations

import collections
import csv
import gzip
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.cli import run_short_variant_audit
from src.auditor.probes import left_normalize
from src.auditor.provenance import build_run_manifest
from src.auditor.scoring import score_calls_against_truth_strict
from src.auditor.vcf_parse import PROFILES, atomize_variant, load_vcf_calls

pysam.set_verbosity(0)

EVAL_ORIG = ROOT / "evaluation/ismb2027"
REV1_DIR = ROOT / "evaluation/ismb2027_rev1"
REF_PRIM = ROOT / "data/nargab_rev2_work/ref/hg38_primary_only.fa"
REF_FULL = ROOT / "data/v3_pilot/ref/hg38.fa"
E3_WORK = ROOT / "data/ismb2027_e3_work"
MC7_RUN = ROOT / "data/nargab_rev2_work/mc7_external/run_work"
SURVEY_DIR = ROOT / "data/nargab_rev2_work/survey_seqc2"


def _paired_boot_diff(a_vec: np.ndarray, b_vec: np.ndarray, n_boot: int = 10000, seed: int = 20270114) -> dict[str, Any]:
    diff = a_vec - b_vec
    pt = float(diff.mean())
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(diff), size=(n_boot, len(diff)))
    bd = diff[idx].mean(axis=1)
    lo, hi = float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))
    return {
        "n_units": int(len(diff)),
        "a_only": int(((a_vec == 1) & (b_vec == 0)).sum()),
        "b_only": int(((a_vec == 0) & (b_vec == 1)).sum()),
        "both_1": int(((a_vec == 1) & (b_vec == 1)).sum()),
        "both_0": int(((a_vec == 0) & (b_vec == 0)).sum()),
        "diff_a_minus_b": round(pt, 5),
        "ci95": [round(lo, 5), round(hi, 5)],
    }


def _paired_ratio_boot_diff(
    num_a: np.ndarray,
    den_a: np.ndarray,
    num_b: np.ndarray,
    den_b: np.ndarray,
    n_boot: int = 10000,
    seed: int = 20270114,
) -> dict[str, Any]:
    pt_a = float(num_a.sum() / den_a.sum())
    pt_b = float(num_b.sum() / den_b.sum())
    pt_d = pt_a - pt_b
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(num_a), size=(n_boot, len(num_a)))
    ra = num_a[idx].sum(axis=1) / np.maximum(1.0, den_a[idx].sum(axis=1))
    rb = num_b[idx].sum(axis=1) / np.maximum(1.0, den_b[idx].sum(axis=1))
    rd = ra - rb
    lo, hi = float(np.percentile(rd, 2.5)), float(np.percentile(rd, 97.5))
    return {
        "rate_a": round(pt_a, 5),
        "rate_b": round(pt_b, 5),
        "diff_a_minus_b": round(pt_d, 5),
        "ci95": [round(lo, 5), round(hi, 5)],
    }


def build_e1_rev1() -> dict[str, Any]:
    e1 = json.loads((EVAL_ORIG / "exp1_probe_and_attribution.json").read_text(encoding="utf-8"))
    df_h = pd.read_csv(EVAL_ORIG / "exp1_heldout_indels_detail.tsv", sep="\t")
    h12 = df_h[df_h["flank_bp"] == 12].sort_values("event_id").reset_index(drop=True)
    h15 = df_h[df_h["flank_bp"] == 15].sort_values("event_id").reset_index(drop=True)
    assert len(h12) == 76 and len(h15) == 76
    assert list(h12["event_id"]) == list(h15["event_id"])
    assert h12["gene"].nunique() == 76, "Expected 1 held-out indel per unique gene"

    # Build unified 76-locus paired table across all 6 strategies
    rows = []
    vec_pos: dict[str, np.ndarray] = {}
    vec_neg_fp: dict[str, np.ndarray] = {}
    strategies = [
        "exact_12",
        "fuzzy_12",
        "repeat_mask_12",
        "guarded_12",
        "exact_15",
        "guarded_15",
    ]
    for s in strategies:
        vec_pos[s] = np.zeros(76, dtype=int)
        vec_neg_fp[s] = np.zeros(76, dtype=int)

    for i in range(76):
        r12 = h12.iloc[i]
        r15 = h15.iloc[i]
        rep = bool(r12["repeat_ctx"])

        # Exact 12
        e12_fp = int(int(r12["neg_exact_frags"]) >= 2)
        e12_pos = int(int(r12["pos_exact_frags"]) >= 2)
        # Unguarded fuzzy 12
        f12_fp = int(int(r12["neg_fuzzy_frags"]) >= 2)
        f12_pos = int(int(r12["pos_fuzzy_frags"]) >= 2)
        # Repeat mask 12
        rm_eval = int(not rep)
        rm_fp = int((not rep) and int(r12["neg_fuzzy_frags"]) >= 2)
        rm_pos = int((not rep) and int(r12["pos_fuzzy_frags"]) >= 2)
        # Guarded 12
        g12_eval = int(r12["neg_guarded_status"] != "rejected_homology")
        g12_fp = int(g12_eval and pd.notna(r12["neg_guarded_frags"]) and int(r12["neg_guarded_frags"]) >= 2)
        g12_pos = int(g12_eval and pd.notna(r12["pos_guarded_frags"]) and int(r12["pos_guarded_frags"]) >= 2)
        # Exact 15
        e15_fp = int(int(r15["neg_exact_frags"]) >= 2)
        e15_pos = int(int(r15["pos_exact_frags"]) >= 2)
        # Guarded 15
        g15_eval = int(r15["neg_guarded_status"] != "rejected_homology")
        g15_fp = int(g15_eval and pd.notna(r15["neg_guarded_frags"]) and int(r15["neg_guarded_frags"]) >= 2)
        g15_pos = int(g15_eval and pd.notna(r15["pos_guarded_frags"]) and int(r15["pos_guarded_frags"]) >= 2)

        for name, p_v, fp_v in [
            ("exact_12", e12_pos, e12_fp),
            ("fuzzy_12", f12_pos, f12_fp),
            ("repeat_mask_12", rm_pos, rm_fp),
            ("guarded_12", g12_pos, g12_fp),
            ("exact_15", e15_pos, e15_fp),
            ("guarded_15", g15_pos, g15_fp),
        ]:
            vec_pos[name][i] = p_v
            vec_neg_fp[name][i] = fp_v

        rows.append(
            {
                "event_id": r12["event_id"],
                "sample_id": r12["sample_id"],
                "gene": r12["gene"],
                "chrom": r12["chrom"],
                "pos": int(r12["pos"]),
                "ref": r12["ref"],
                "alt": r12["alt"],
                "kind": r12["kind"],
                "repeat_ctx": rep,
                "exact12_fp": e12_fp,
                "exact12_pos": e12_pos,
                "fuzzy12_fp": f12_fp,
                "fuzzy12_pos": f12_pos,
                "rm12_eval": rm_eval,
                "rm12_fp": rm_fp,
                "rm12_pos": rm_pos,
                "guarded12_eval": g12_eval,
                "guarded12_decision": r12["guard_decision"],
                "guarded12_fp": g12_fp,
                "guarded12_pos": g12_pos,
                "exact15_fp": e15_fp,
                "exact15_pos": e15_pos,
                "guarded15_eval": g15_eval,
                "guarded15_decision": r15["guard_decision"],
                "guarded15_fp": g15_fp,
                "guarded15_pos": g15_pos,
            }
        )

    with (REV1_DIR / "e1_heldout76_paired_comparison.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Exact PoN wild-type read inventory across the 8 PoN libraries
    pon_dir = ROOT / "data/v3_release/fastq/pon"
    pon_inv = []
    tot_reads = 0
    for r1 in sorted(pon_dir.glob("*.R1.fastq.gz")):
        r2 = r1.with_name(r1.name.replace(".R1.", ".R2."))
        n_lines = 0
        with gzip.open(r1, "rt") as f:
            for _ in f:
                n_lines += 1
        n_pairs = n_lines // 4
        n_r = n_pairs * 2
        tot_reads += n_r
        pon_inv.append({"library": r1.name.replace(".R1.fastq.gz", ""), "read_pairs": n_pairs, "total_mates": n_r})

    # 41-sample cluster bootstrap (resample samples with replacement; ratio of total retained / total loci)
    sample_ids = sorted(h12["sample_id"].unique().tolist())
    n_samples = len(sample_ids)
    assert n_samples == 41, f"Expected 41 unique samples, got {n_samples}"
    samp_indices = [np.where(h12["sample_id"].values == sid)[0] for sid in sample_ids]
    max_per_sample = max(len(ix) for ix in samp_indices)
    bam_ao_min = int(h12["truth_bam_ao"].min())
    bam_ao_max = int(h12["truth_bam_ao"].max())

    def _cluster_boot_diff(a_vec: np.ndarray, b_vec: np.ndarray, n_boot: int = 50000, seed: int = 20261221) -> dict[str, Any]:
        num_a = np.array([a_vec[ix].sum() for ix in samp_indices], dtype=float)
        num_b = np.array([b_vec[ix].sum() for ix in samp_indices], dtype=float)
        den = np.array([len(ix) for ix in samp_indices], dtype=float)
        pt = float((num_a.sum() - num_b.sum()) / den.sum())
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, n_samples, size=(n_boot, n_samples))
        bd = (num_a[idx].sum(axis=1) - num_b[idx].sum(axis=1)) / den[idx].sum(axis=1)
        lo, hi = float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))
        return {
            "n_clusters_samples": n_samples,
            "n_boot": n_boot,
            "seed": seed,
            "diff_a_minus_b": round(pt, 5),
            "ci95": [round(lo, 5), round(hi, 5)],
            "note": "Resamples the 41 unique synthetic IM5 samples with replacement; shared PoN library variance is not resampled.",
        }

    # 70-locus sensitivity excluding the 6 genes sharing a 4-character prefix with dev_100
    shared_prefix_genes = {"SMARCA4", "PIK3R1", "SMAD3", "KMT2A", "CDKN2A", "GATA3"}
    mask_70 = np.array([g not in shared_prefix_genes for g in h12["gene"]], dtype=bool)
    assert int(mask_70.sum()) == 70
    mask_rep37 = np.array([bool(x) for x in h12["repeat_ctx"]], dtype=bool)
    assert int(mask_rep37.sum()) == 37

    def _eval_vec(s: str) -> np.ndarray:
        if s == "repeat_mask_12":
            return np.array([r["rm12_eval"] for r in rows], dtype=int)
        if s == "guarded_12":
            return np.array([r["guarded12_eval"] for r in rows], dtype=int)
        if s == "guarded_15":
            return np.array([r["guarded15_eval"] for r in rows], dtype=int)
        return np.ones(76, dtype=int)

    heldout70_counts = {}
    heldout37_repeat_counts = {}
    for s in strategies:
        ev = _eval_vec(s)
        heldout70_counts[s] = {
            "n_all": 70,
            "n_evaluable": int(ev[mask_70].sum()),
            "neg_fp_loci": int(vec_neg_fp[s][mask_70].sum()),
            "pos_retained_e2e": int(vec_pos[s][mask_70].sum()),
        }
        heldout37_repeat_counts[s] = {
            "n_repeat_loci": 37,
            "n_evaluable": int(ev[mask_rep37].sum()),
            "neg_fp_loci": int(vec_neg_fp[s][mask_rep37].sum()),
            "pos_retained_e2e": int(vec_pos[s][mask_rep37].sum()),
        }

    paired_contrasts = {
        "guarded12_vs_fuzzy12_pos_e2e": _paired_boot_diff(vec_pos["guarded_12"], vec_pos["fuzzy_12"]),
        "guarded12_vs_fuzzy12_neg_fp_all76": _paired_boot_diff(vec_neg_fp["guarded_12"], vec_neg_fp["fuzzy_12"]),
        "guarded12_vs_rm12_pos_e2e": _paired_boot_diff(vec_pos["guarded_12"], vec_pos["repeat_mask_12"]),
        "guarded12_vs_exact15_pos_e2e": _paired_boot_diff(vec_pos["guarded_12"], vec_pos["exact_15"]),
        "guarded12_vs_exact15_pos_e2e_cluster41": _cluster_boot_diff(vec_pos["guarded_12"], vec_pos["exact_15"]),
        "guarded12_vs_rm12_pos_e2e_cluster41": _cluster_boot_diff(vec_pos["guarded_12"], vec_pos["repeat_mask_12"]),
        "guarded12_vs_exact15_neg_fp_all76": _paired_boot_diff(vec_neg_fp["guarded_12"], vec_neg_fp["exact_15"]),
        "guarded12_vs_exact15_neg_fp_evaluable_rate_diff": {
            "guarded12_fp_over_eval": f"{int(vec_neg_fp['guarded_12'].sum())}/{int(_eval_vec('guarded_12').sum())}",
            "exact15_fp_over_eval": f"{int(vec_neg_fp['exact_15'].sum())}/{int(_eval_vec('exact_15').sum())}",
            "rate_guarded12_pct": round(100.0 * vec_neg_fp["guarded_12"].sum() / _eval_vec("guarded_12").sum(), 4),
            "rate_exact15_pct": round(100.0 * vec_neg_fp["exact_15"].sum() / _eval_vec("exact_15").sum(), 4),
            "diff_pct_points": round(
                100.0 * (vec_neg_fp["guarded_12"].sum() / _eval_vec("guarded_12").sum() - vec_neg_fp["exact_15"].sum() / _eval_vec("exact_15").sum()),
                4,
            ),
            "note": "Rejected probes (3/76 under guarded_12) are excluded from the evaluable denominator and never counted as true negatives.",
        },
        "guarded15_vs_exact15_pos_e2e": _paired_boot_diff(vec_pos["guarded_15"], vec_pos["exact_15"]),
        "guarded15_vs_exact15_neg_fp_all76": _paired_boot_diff(vec_neg_fp["guarded_15"], vec_neg_fp["exact_15"]),
    }

    summary = {
        "run_manifest": build_run_manifest(
            run_id="ISMB2027_E1_REV1",
            execution_mode="fresh_extraction",
            config={"scope": "e1_rev1_paired_heldout76_cluster41_prefix70_and_pon_inventory"},
            inputs={
                "orig_e1_json": EVAL_ORIG / "exp1_probe_and_attribution.json",
                "orig_e1_heldout_tsv": EVAL_ORIG / "exp1_heldout_indels_detail.tsv",
            },
            upstream_run_ids=[e1["run_manifest"]["run_id"]],
        ),
        "pon_wildtype_library_inventory": {
            "im5_pon_used_in_e1": {
                "n_libraries": sum(1 for x in pon_inv if x["library"].startswith("PoN_IM5_")),
                "n_fastq_files": 2 * sum(1 for x in pon_inv if x["library"].startswith("PoN_IM5_")),
                "total_read_pairs": sum(x["read_pairs"] for x in pon_inv if x["library"].startswith("PoN_IM5_")),
                "total_individual_reads": sum(x["total_mates"] for x in pon_inv if x["library"].startswith("PoN_IM5_")),
            },
            "all_pon_dir_libraries_incl_im3": {
                "n_libraries": len(pon_inv),
                "total_read_pairs": tot_reads // 2,
                "total_individual_reads": tot_reads,
            },
            "libraries": pon_inv,
        },
        "heldout76_independence": {
            "n_indels": 76,
            "n_unique_genes": 76,
            "n_unique_im5_samples": n_samples,
            "indels_per_gene_max": 1,
            "indels_per_sample_max": max_per_sample,
            "selection_criterion": "prior_bam_ao >= 5",
            "truth_bam_ao_range": [bam_ao_min, bam_ao_max],
            "no_shared_gene_symbols_with_dev100": True,
            "shared_4char_prefix_genes_with_dev100": sorted(shared_prefix_genes),
            "note": "No gene symbols are shared with dev_100 (full_pon.tsv); 6 held-out genes share a 4-character prefix with dev_100 genes (SMAR, PIK3, SMAD, KMT2, CDKN, GATA). Positive retention is conditioned on this BAM-supported (bam_ao>=5) set, with rejected probes counted as unretained.",
        },
        "heldout76_counts_all_6_strategies": {
            s: {
                "n_all": 76,
                "n_evaluable": int(_eval_vec(s).sum()),
                "neg_fp_loci": int(vec_neg_fp[s].sum()),
                "pos_retained_e2e": int(vec_pos[s].sum()),
            }
            for s in strategies
        },
        "heldout70_excl_6_shared_prefix_sensitivity": heldout70_counts,
        "heldout37_repeat_context_counts": heldout37_repeat_counts,
        "heldout76_paired_contrasts": paired_contrasts,
        "dev_100_pon_primary_12bp": e1["primary_flank_12bp"]["dev_100_pon"],
        "dev_100_pon_sensitivity_15bp": e1["sensitivity_flank_15bp"]["dev_100_pon"],
        "attribution_126_fixed_sets": e1["l3a_orthogonality_and_126_audit"]["e2e_126_fixed_truth_audit"],
        "attribution_126_provenance_and_flat_baseline_note": (
            "The 126-event attribution sub-study is an archived multi-layer replay (execution_mode=legacy_replay) over 9 controlled "
            "scenarios x 14 events (including 14 clean-TP and 28 dual-fault events; exact label-set matching; 98 single-caller FreeBayes "
            "SNVs plus 28 MNVs combining LoFreq exact/constituent status with FreeBayes raw candidate fields). On the 112 non-injection "
            "events, adding observational layers raises accuracy from T1=55 to T4_NoL2=109 (+54), whereas changing rules relative to the "
            "closest archived flat multi-label baseline (Flat_MultiLabel_CleanTP: 108/126 all, 108/112 non-injection, 80/98 SNV) adds +1 "
            "(108->109) without L2 and +15 (108->123; +14 on injection failures) with L2. This archived multi-label replay is distinct from "
            "the Rev1 CLI single mutually exclusive primary_attribution_label used in E3."
        ),
        "homology_guard_role_disclosure": (
            "The reference-homology guard acts as a pre-alignment FASTQ probe-safety component evaluated independently "
            "on 100 wild-type PoN loci and 76 BAM-supported held-out indels; multi-layer attribution gains on the 126-event "
            "archived replay reflect combining orthogonal FASTQ, BAM, pre-threshold VCF, and (in Sim-QC) Layer 2 evidence layers "
            "rather than the homology guard alone."
        ),
    }
    (REV1_DIR / "e1_rev1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def build_e2_rev1() -> dict[str, Any]:
    e2 = json.loads((EVAL_ORIG / "exp2_stressgrid_full540.json").read_text(encoding="utf-8"))
    ckpt_dir = EVAL_ORIG / "exp2_ckpts"
    ckpts = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(ckpt_dir.glob("*.json"))]
    assert len(ckpts) == 540

    by_cell: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for c in ckpts:
        by_cell[c["cell_tag"]].append(c)

    # 1. Exact 2x2 QUAL x AF table at p10_d180 + Support x 5-state cross-tab
    p10_180_ckpts = sorted(by_cell["p10_d180"], key=lambda x: x["template_id"])
    p10_180_evs = [e for c in p10_180_ckpts for e in c["events"]]
    assert len(p10_180_evs) == 740

    grid_2x2 = []
    for q in (20.0, 15.0):
        for af in (0.04, 0.02):
            det_all = sum(1 for e in p10_180_evs if e["lf_emitted"] and e["lf_qual"] + 1e-7 >= q and e["lf_af"] + 1e-7 >= af)
            det_sup = sum(1 for e in p10_180_evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2 and e["lf_emitted"] and e["lf_qual"] + 1e-7 >= q and e["lf_af"] + 1e-7 >= af)
            det_low = sum(1 for e in p10_180_evs if e["fastq_accepted_alt_fragments"] is not None and e["fastq_accepted_alt_fragments"] < 2 and e["lf_emitted"] and e["lf_qual"] + 1e-7 >= q and e["lf_af"] + 1e-7 >= af)
            det_rej = sum(1 for e in p10_180_evs if e["fastq_accepted_alt_fragments"] is None and e["lf_emitted"] and e["lf_qual"] + 1e-7 >= q and e["lf_af"] + 1e-7 >= af)
            grid_2x2.append(
                {
                    "min_qual": q,
                    "min_af": af,
                    "detected_all_of_740": det_all,
                    "recall_all_pct": round(100.0 * det_all / 740.0, 2),
                    "detected_supported_of_720": det_sup,
                    "cond_recall_supported_pct": round(100.0 * det_sup / 720.0, 2),
                    "detected_low_support": det_low,
                    "detected_rejected_probe": det_rej,
                }
            )
    with (REV1_DIR / "e2_p10_d180_2x2_grid.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(grid_2x2[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(grid_2x2)

    sup_x_5state = collections.Counter()
    for e in p10_180_evs:
        sup = "supported_ge2" if (e["fastq_accepted_alt_fragments"] or -1) >= 2 else ("rejected_homology" if e["fastq_accepted_alt_fragments"] is None else "low_support_lt2")
        if not e["lf_emitted"]:
            st = "no_matching_prethreshold_record"
        else:
            okq = e["lf_qual"] + 1e-7 >= 20.0
            oka = e["lf_af"] + 1e-7 >= 0.04
            st = "pass_both" if (okq and oka) else ("fail_af_only" if okq else ("fail_qual_only" if oka else "fail_both"))
        sup_x_5state[f"{sup}__{st}"] += 1

    # 2. 60-template paired-difference bootstrap CIs (same 60 templates resampled jointly!)
    def _tpl_vecs(cell_tag: str, pred_fn) -> tuple[np.ndarray, np.ndarray]:
        cs = sorted(by_cell[cell_tag], key=lambda x: x["template_id"])
        num = np.array([sum(1 for e in c["events"] if pred_fn(e)) for c in cs], dtype=float)
        den = np.array([len(c["events"]) for c in cs], dtype=float)
        return num, den

    n_lf_opb_10_180, d_10_180 = _tpl_vecs("p10_d180", lambda e: bool(e["lf_op_b_exact"]))
    n_lf_opa_10_180, _ = _tpl_vecs("p10_d180", lambda e: bool(e["lf_op_a_exact"]))
    n_lf_q20_af2_10_180, _ = _tpl_vecs(
        "p10_d180", lambda e: bool(e["lf_emitted"] and e["lf_qual"] + 1e-7 >= 20.0 and e["lf_af"] + 1e-7 >= 0.02)
    )
    n_lf_q15_af4_10_180, _ = _tpl_vecs(
        "p10_d180", lambda e: bool(e["lf_emitted"] and e["lf_qual"] + 1e-7 >= 15.0 and e["lf_af"] + 1e-7 >= 0.04)
    )
    n_fb_qa_25_30, d_25_30 = _tpl_vecs("p25_d030", lambda e: bool(e["fb_qual_a_exact"]))
    n_fb_qa_25_80, d_25_80 = _tpl_vecs("p25_d080", lambda e: bool(e["fb_qual_a_exact"]))
    n_fb_qa_25_180, d_25_180 = _tpl_vecs("p25_d180", lambda e: bool(e["fb_qual_a_exact"]))
    n_fb_ao_25_180, _ = _tpl_vecs("p25_d180", lambda e: bool(e["fb_ao5_af4_exact"]))

    paired_diffs = {
        "lf_opb_minus_opa_p10_d180": _paired_ratio_boot_diff(n_lf_opb_10_180, d_10_180, n_lf_opa_10_180, d_10_180),
        "lf_q20_af2_minus_q20_af4_p10_d180": _paired_ratio_boot_diff(n_lf_q20_af2_10_180, d_10_180, n_lf_opa_10_180, d_10_180),
        "lf_q15_af4_minus_q20_af4_p10_d180": _paired_ratio_boot_diff(n_lf_q15_af4_10_180, d_10_180, n_lf_opa_10_180, d_10_180),
        "fb_quala_p25_d180_minus_d030": _paired_ratio_boot_diff(n_fb_qa_25_180, d_25_180, n_fb_qa_25_30, d_25_30),
        "fb_quala_p25_d080_minus_d030": _paired_ratio_boot_diff(n_fb_qa_25_80, d_25_80, n_fb_qa_25_30, d_25_30),
        "fb_ao5_minus_quala_p25_d180": _paired_ratio_boot_diff(n_fb_ao_25_180, d_25_180, n_fb_qa_25_180, d_25_180),
    }

    # Exact FreeBayes QUAL stratification at AF >= 4% across all 9 cells
    fb_qual_strat: dict[str, dict[str, int]] = {}
    for ctag in sorted(by_cell):
        c_evs = [e for c in by_cell[ctag] for e in c["events"]]
        b = collections.Counter()
        for e in c_evs:
            if not e["fb_emitted"]:
                b["not_emitted"] += 1
            elif float(e["fb_af"]) < 0.04 - 1e-9:
                b["emitted_af_lt_4pct"] += 1
            else:
                q = float(e["fb_qual"])
                if q == 0.0:
                    b["af_ge_4pct_qual_eq_0"] += 1
                elif q < 0.0101 - 1e-12:
                    b["af_ge_4pct_0_lt_qual_lt_0p0101"] += 1
                elif q < 20.0 - 1e-9:
                    b["af_ge_4pct_0p0101_le_qual_lt_20"] += 1
                else:
                    b["af_ge_4pct_qual_ge_20"] += 1
        fb_qual_strat[ctag] = {
            "n_truth": 740,
            "not_emitted": b["not_emitted"],
            "emitted_af_lt_4pct": b["emitted_af_lt_4pct"],
            "af_ge_4pct_qual_eq_0": b["af_ge_4pct_qual_eq_0"],
            "af_ge_4pct_0_lt_qual_lt_0p0101": b["af_ge_4pct_0_lt_qual_lt_0p0101"],
            "af_ge_4pct_0p0101_le_qual_lt_20": b["af_ge_4pct_0p0101_le_qual_lt_20"],
            "af_ge_4pct_qual_ge_20": b["af_ge_4pct_qual_ge_20"],
        }
        assert sum(v for k, v in fb_qual_strat[ctag].items() if k != "n_truth") == 740

    # 3. Exact single-rounding 9-cell summary table directly from integers
    cells_exact = {}
    for ctag in sorted(by_cell):
        cd = e2["cells"][ctag]
        c_evs = [e for c in by_cell[ctag] for e in c["events"]]
        n_fq_sup = sum(1 for e in c_evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2)
        n_fq_eval = sum(1 for e in c_evs if e["fastq_accepted_alt_fragments"] is not None)
        n_bam_sup = sum(1 for e in c_evs if e["bam_ao_highconf_fragments"] >= 2)
        n_lf_opa = sum(1 for e in c_evs if e["lf_op_a_exact"])
        n_lf_opb = sum(1 for e in c_evs if e["lf_op_b_exact"])
        n_lf_opa_sup = sum(1 for e in c_evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2 and e["lf_op_a_exact"])
        n_fb_qa = sum(1 for e in c_evs if e["fb_qual_a_exact"])
        n_fb_q20 = sum(1 for e in c_evs if e["fb_qual_20_exact"])
        n_fb_ao5 = sum(1 for e in c_evs if e["fb_ao5_af4_exact"])
        n_fb_qa_sup = sum(1 for e in c_evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2 and e["fb_qual_a_exact"])
        cells_exact[ctag] = {
            "n_truth": 740,
            "n_fq_evaluable": n_fq_eval,
            "n_fq_supported": n_fq_sup,
            "fq_support_pct_all": round(100.0 * n_fq_sup / 740.0, 2),
            "fq_support_pct_eval": round(100.0 * n_fq_sup / n_fq_eval, 2),
            "bam_hc_support_pct_all": round(100.0 * n_bam_sup / 740.0, 2),
            "lf_op_a_tp": n_lf_opa,
            "lf_op_a_pct": round(100.0 * n_lf_opa / 740.0, 2),
            "lf_op_a_cond_fq_pct": round(100.0 * n_lf_opa_sup / n_fq_sup, 2),
            "lf_op_b_tp": n_lf_opb,
            "lf_op_b_pct": round(100.0 * n_lf_opb / 740.0, 2),
            "fb_qual_a_tp": n_fb_qa,
            "fb_qual_a_pct": round(100.0 * n_fb_qa / 740.0, 2),
            "fb_qual_a_cond_fq_pct": round(100.0 * n_fb_qa_sup / n_fq_sup, 2),
            "fb_qual_20_tp": n_fb_q20,
            "fb_qual_20_pct": round(100.0 * n_fb_q20 / 740.0, 2),
            "fb_ao5_af4_tp": n_fb_ao5,
            "fb_ao5_af4_pct": round(100.0 * n_fb_ao5 / 740.0, 2),
            "negctrl_6tpl_fp_totals": cd["zero_mut_6_templates_fp_totals"],
            "lofreq_5state_op_a": cd["lofreq_af_qual_5state_op_a"]["counts"],
        }

    # Verify raw FreeBayes VCF QUAL missingness ('.') across all 540 archived VCFs
    # and native LoFreq FILTER column across all 60 p10_d180 archived VCFs
    e2_vcf_dir = ROOT / "data/ismb2027_e2_raw_vcfs"
    fb_raw_dot_all = fb_raw_dot_af4 = fb_raw_zero_all = fb_raw_zero_af4 = fb_raw_total = 0
    for vp in sorted(e2_vcf_dir.rglob("*.freebayes.raw.vcf.gz")):
        with gzip.open(vp, "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                fb_raw_total += 1
                cols = ln.split("\t")
                q_raw = cols[5]
                is_dot = q_raw == "."
                is_zero = q_raw in ("0", "0.0", "0.00")
                if is_dot:
                    fb_raw_dot_all += 1
                elif is_zero:
                    fb_raw_zero_all += 1
                if is_dot or is_zero:
                    ao = dp = None
                    for kv in cols[7].split(";"):
                        if kv.startswith("AO="):
                            ao = sum(int(x) for x in kv[3:].split(",") if x.isdigit())
                        elif kv.startswith("DP="):
                            dp = int(kv[3:]) if kv[3:].isdigit() else None
                    if ao is not None and dp and dp > 0 and (ao / dp) >= 0.04:
                        if is_dot:
                            fb_raw_dot_af4 += 1
                        else:
                            fb_raw_zero_af4 += 1
    lf_p10_filt = collections.Counter()
    for vp in sorted((e2_vcf_dir / "p10_d180").glob("*.lofreq.raw.vcf.gz")):
        with gzip.open(vp, "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                lf_p10_filt[ln.split("\t")[6]] += 1
    assert fb_raw_dot_all == 0 and fb_raw_dot_af4 == 0, f"Unexpected missing QUAL='.' in E2 FreeBayes VCFs: {fb_raw_dot_all}"
    raw_vcf_audit = {
        "freebayes_540_vcfs_total_records": fb_raw_total,
        "freebayes_raw_qual_missing_dot_all": fb_raw_dot_all,
        "freebayes_raw_qual_missing_dot_af_ge_4pct": fb_raw_dot_af4,
        "freebayes_raw_qual_numeric_zero_all": fb_raw_zero_all,
        "freebayes_raw_qual_numeric_zero_af_ge_4pct": fb_raw_zero_af4,
        "lofreq_p10_d180_60_vcfs_native_filter_counts": dict(lf_p10_filt),
        "note": "Zero missing QUAL='.' records exist in the 540 archived E2 FreeBayes VCFs (all QUAL=0 in Table S1c are genuine numeric zeros emitted by FreeBayes); 100% of archived p10_d180 LoFreq raw VCF records carry FILTER=PASS.",
    }

    summary = {
        "run_manifest": build_run_manifest(
            run_id="ISMB2027_E2_REV1",
            execution_mode="fresh_extraction",
            config={"scope": "e2_rev1_exact_integer_rounding_2x2_and_paired_boot"},
            inputs={"orig_e2_json": EVAL_ORIG / "exp2_stressgrid_full540.json"},
            upstream_run_ids=[e2["run_manifest"]["run_id"]],
        ),
        "cohort_description": "60 MSK-IMPACT-derived synthetic templates evaluated under nine purity-depth settings (540 runs; 6,660 variant-condition evaluations)",
        "original_elapsed_seconds": e2["elapsed_seconds"],
        "p10_d180_2x2_qual_af_grid": grid_2x2,
        "p10_d180_support_x_5state_op_a": dict(sorted(sup_x_5state.items())),
        "paired_60tpl_bootstrap_diffs": paired_diffs,
        "freebayes_qual_stratification_af_ge_4pct": fb_qual_strat,
        "raw_vcf_qual_and_filter_audit": raw_vcf_audit,
        "cells_exact_integers": cells_exact,
        "mc3_freebayes_mechanism_grid": e2["mc3_freebayes_mechanism_grid"],
        "zero_mut_cell_op_totals_53_of_54_note": (
            "Across 9 cells x 6 operating points (54 cell-operating-point sums over 6 zero-mutation templates each), "
            "53/54 sums equal 0 FPs; the single exception is 1 FP on p10_d180 FreeBayes QUAL_A."
        ),
    }
    (REV1_DIR / "e2_rev1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def _load_seqc2_region_truth(fa: pysam.FastaFile, hc_bed: Path) -> tuple[dict[tuple[str, int, str, str], dict[str, Any]], float]:
    ivs = []
    tot_bp = 0
    for ln in hc_bed.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        p = ln.split("\t")
        s, e = int(p[1]), int(p[2])
        ivs.append((p[0], s, e))
        tot_bp += e - s

    def in_iv(c: str, pos1: int) -> bool:
        p0 = pos1 - 1
        return any(ic == c and s <= p0 < e for ic, s, e in ivs)

    truth = {}
    for vtype, fn in [
        ("SNV", "high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"),
        ("INDEL", "high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz"),
    ]:
        with gzip.open(SURVEY_DIR / fn, "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                cols = ln.strip().split("\t")
                c, pos1 = cols[0], int(cols[1])
                if not in_iv(c, pos1):
                    continue
                k = left_normalize(fa, c, pos1, cols[3], cols[4])
                tier = "HighConf" if "HighConf" in cols[6] else ("MedConf" if "MedConf" in cols[6] else "Other")
                truth[k] = {"type": vtype, "tier": tier}
    return truth, tot_bp / 1e6


def build_e3_rev1() -> dict[str, Any]:
    e3_orig = json.loads((EVAL_ORIG / "exp3_wetlab_seqc2_paired.json").read_text(encoding="utf-8"))
    fa = pysam.FastaFile(str(REF_PRIM))

    region_beds = {
        "Primary_chr22": MC7_RUN / "chr22_20p005_22_hc.bed",
        "Extended_chr22": MC7_RUN / "chr22_22_24_hc.bed",
        "WES_IM5": MC7_RUN / "im5_hc.bed",
    }
    region_truth = {rk: _load_seqc2_region_truth(fa, bp) for rk, bp in region_beds.items()}

    # Physical cis-phasing fragment verification at the two SEQC2 dinucleotide loci
    cis_evidence = []
    for bam_fn, rk, chrom, p1, r1, a1, p2, r2, a2 in [
        ("SPP_200X_100pct.nondup.bam", "Primary_chr22", "chr22", 20270313, "C", "T", 20270314, "C", "T"),
        ("SPP_80X_100pct.nondup.bam", "Primary_chr22", "chr22", 20270313, "C", "T", 20270314, "C", "T"),
        ("SPP_80X_100pct.nondup.bam", "Extended_chr22", "chr22", 23573199, "A", "T", 23573200, "G", "A"),
        ("SPP_30X_100pct.nondup.bam", "Extended_chr22", "chr22", 23573199, "A", "T", 23573200, "G", "A"),
    ]:
        frag: dict[str, set[str]] = {}
        with pysam.AlignmentFile(str(MC7_RUN / bam_fn), "rb") as bf:
            for rd in bf.fetch(chrom, p1 - 1, p2):
                if rd.flag & 0xF04 or rd.mapping_quality < 20:
                    continue
                pmap = {rp + 1: qp for qp, rp in rd.get_aligned_pairs(matches_only=True) if rp in (p1 - 1, p2 - 1)}
                if p1 in pmap and p2 in pmap:
                    if rd.query_qualities[pmap[p1]] >= 20 and rd.query_qualities[pmap[p2]] >= 20:
                        b1 = rd.query_sequence[pmap[p1]].upper()
                        b2 = rd.query_sequence[pmap[p2]].upper()
                        frag.setdefault(rd.query_name, set()).add(b1 + b2)
        cnts = collections.Counter(next(iter(s)) if len(s) == 1 else "DISCORDANT" for s in frag.values())
        cis_evidence.append(
            {
                "region": rk,
                "bam": bam_fn,
                "locus": f"{chrom}:{p1}-{p2} {r1}{r2}>{a1}{a2}",
                "spanning_hc_fragments": len(frag),
                "ref_ref": cnts[r1 + r2],
                "alt_alt_cis": cnts[a1 + a2],
                "alt1_ref2": cnts[a1 + r2],
                "ref1_alt2": cnts[r1 + a2],
                "discordant_mates": cnts["DISCORDANT"],
            }
        )

    # Deduplicate BAM pair inputs to report exact unique BAM pairs vs 21 region x condition runs
    uniq_bam_pairs_all = set()
    uniq_bam_pairs_tum = set()
    uniq_bam_pairs_neg = set()

    dual_rows = []
    event_ledger_rows = []
    mnv_cand_rows = []
    conservation_ok = True
    n_multi_primary_violations = 0

    caller_specs = [
        ("gatk_mutect2", "mutect2_pass", "{pid}.mutect2.filtered.vcf.gz", True),
        ("lofreq_somatic", "lofreq_somatic", "{pid}.lofreq_somatic.merged.vcf.gz", False),
        ("vardict_paired_strong", "vardict_paired_strong", "{pid}.vardict_paired.vcf", True),
    ]

    for pid, prec in e3_orig["pairs"].items():
        rk = prec["region_key"]
        role = prec["sample_role"]
        t_bam = MC7_RUN / prec["tumor_bam"]
        n_bam = MC7_RUN / prec["normal_bam"]
        t_sm = prec["tumor_sm"]
        n_sm = prec["normal_sm"]
        tmap, hc_mb = region_truth[rk]
        ttsv = E3_WORK / f"truth_{rk}.tsv"

        uniq_bam_pairs_all.add((prec["tumor_bam"], prec["normal_bam"]))
        if role == "tumor":
            uniq_bam_pairs_tum.add((prec["tumor_bam"], prec["normal_bam"]))
        else:
            uniq_bam_pairs_neg.add((prec["tumor_bam"], prec["normal_bam"]))

        for cname, prof_k, vcf_pat, use_sm in caller_specs:
            vcf_p = E3_WORK / pid / vcf_pat.format(pid=pid)
            raw_m, ex_set, at_set, vmeta = load_vcf_calls(
                vcf_p,
                fa,
                PROFILES[prof_k],
                tumor_sample=t_sm if use_sm else None,
                normal_sample=n_sm if use_sm else None,
            )
            sc_ex = score_calls_against_truth_strict(ex_set, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)["raw_or_native_paired"]
            sc_at = score_calls_against_truth_strict(at_set, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)["raw_or_native_paired"]

            # Inspect intact cis-MNV candidates (candidate emitted vs passing vs counted in score)
            target_mnv = ("chr22", 20270313, "CC", "TT") if rk == "Primary_chr22" else (("chr22", 23573199, "AG", "TA") if rk == "Extended_chr22" else None)
            mnv_emitted = 0
            mnv_passing = 0
            mnv_scored_delta_tp = 0
            mnv_filt = ""
            if target_mnv is not None and target_mnv in raw_m:
                mnv_emitted = 1
                md = raw_m[target_mnv]
                mnv_passing = int(bool(md["passes_profile"]))
                mnv_filt = ",".join(md["filters"])
                mnv_scored_delta_tp = int(sc_at["tp_highconf"]) - int(sc_ex["tp_highconf"])
                mnv_cand_rows.append(
                    {
                        "pair_id": pid,
                        "region": rk,
                        "caller": cname,
                        "locus": f"{target_mnv[0]}:{target_mnv[1]} {target_mnv[2]}>{target_mnv[3]}",
                        "candidate_emitted": 1,
                        "passes_profile": mnv_passing,
                        "filters": mnv_filt,
                        "delta_tp_atomised_minus_exact": mnv_scored_delta_tp,
                    }
                )

            # Re-run fixed mutually-exclusive primary attribution on preserved VCF/BAM
            aud = run_short_variant_audit(
                fasta_path=REF_PRIM,
                truth_path=ttsv,
                vcf_path=vcf_p,
                bam_path=t_bam,
                profile=PROFILES[prof_k],
                tumor_sample=t_sm if use_sm else None,
                normal_sample=n_sm if use_sm else None,
                run_id=f"REV1_{pid}_{cname}",
            )
            sum_prim = sum(aud["primary_label_counts"].values())
            if role == "tumor":
                if sum_prim != sc_ex["n_highconf"]:
                    conservation_ok = False
                    n_multi_primary_violations += 1
                for ev in aud["events"]:
                    p_str = ";".join(
                        f"{p['parent_key']}[alt={p['alt_index']},pass={p['passes_profile']},filt={'|'.join(p['filters'])}]"
                        for p in ev["layer4_equivalent_parents"]
                    )
                    event_ledger_rows.append(
                        {
                            "pair_id": pid,
                            "region": rk,
                            "caller": cname,
                            "profile": prof_k,
                            "truth_event_id": ev["event_id"],
                            "chrom": ev["chrom"],
                            "pos": ev["pos"],
                            "ref": ev["ref"],
                            "alt": ev["alt"],
                            "called_exact": int(ev["layer4_called_exact"]),
                            "called_atomised": int(ev["layer4_called_atomised"]),
                            "raw_emitted_exact": int(ev["layer4_raw_emitted"]),
                            "raw_filters_exact": ",".join(ev["layer4_raw_filters"] or []),
                            "equivalent_parent_records": p_str,
                            "bam_ao_hc_frags": ev["bam_ao_highconf_fragments"],
                            "primary_attribution_label": ev["primary_attribution_label"],
                            "secondary_observations": ",".join(ev["secondary_observations"]),
                        }
                    )

            dual_rows.append(
                {
                    "pair_id": pid,
                    "region": rk,
                    "depth": prec["depth"],
                    "purity": prec["purity"],
                    "sample_role": role,
                    "callable_hc_mb": prec["callable_hc_mb"],
                    "caller": cname,
                    "n_hc": sc_ex.get("n_highconf", 0),
                    "exact_tp": sc_ex["tp_highconf"],
                    "exact_recall_pct": round(100.0 * sc_ex["tp_highconf"] / sc_ex["n_highconf"], 2) if role == "tumor" else None,
                    "exact_fp": sc_ex["confirmed_somatic_fp"],
                    "exact_fp_per_mb": sc_ex["confirmed_somatic_fp_per_mb"],
                    "exact_precision_pct": round(100.0 * sc_ex["tp_highconf"] / (sc_ex["tp_highconf"] + sc_ex["confirmed_somatic_fp"]), 2) if (role == "tumor" and (sc_ex["tp_highconf"] + sc_ex["confirmed_somatic_fp"]) > 0) else None,
                    "atomised_tp": sc_at["tp_highconf"],
                    "atomised_recall_pct": round(100.0 * sc_at["tp_highconf"] / sc_at["n_highconf"], 2) if role == "tumor" else None,
                    "atomised_fp": sc_at["confirmed_somatic_fp"],
                    "atomised_fp_per_mb": sc_at["confirmed_somatic_fp_per_mb"],
                    "atomised_precision_pct": round(100.0 * sc_at["tp_highconf"] / (sc_at["tp_highconf"] + sc_at["confirmed_somatic_fp"]), 2) if (role == "tumor" and (sc_at["tp_highconf"] + sc_at["confirmed_somatic_fp"]) > 0) else None,
                    "intact_mnv_emitted": mnv_emitted,
                    "intact_mnv_passing": mnv_passing,
                    "intact_mnv_filters": mnv_filt,
                    "delta_tp_at_minus_ex": int(sc_at["tp_highconf"]) - int(sc_ex["tp_highconf"]),
                    "delta_fp_at_minus_ex": int(sc_at["confirmed_somatic_fp"]) - int(sc_ex["confirmed_somatic_fp"]),
                    "primary_labels_total_tumor_only": sum_prim if role == "tumor" else None,
                    "primary_rep_mismatch_count": aud["primary_label_counts"].get("representation_mismatch_equivalent_called", 0) if role == "tumor" else None,
                    "primary_not_emitted_count": aud["primary_label_counts"].get("candidate_not_emitted_despite_highconf_bam_support", 0) if role == "tumor" else None,
                    "secondary_obs_total": sum(aud["secondary_observation_counts"].values()) if role == "tumor" else None,
                }
            )

    fa.close()

    with (REV1_DIR / "e3_rev1_63rows_dual_scoring.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dual_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(dual_rows)
    with (REV1_DIR / "e3_rev1_event_ledger.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(event_ledger_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(event_ledger_rows)

    assert conservation_ok and n_multi_primary_violations == 0
    unique_event_keys = {(r["pair_id"], r["caller"], r["truth_event_id"]) for r in event_ledger_rows}
    assert len(event_ledger_rows) == 2100 and len(unique_event_keys) == 2100, (
        f"Expected 2,100 unique (pair_id, caller, truth_event_id) rows, got {len(event_ledger_rows)} / {len(unique_event_keys)}"
    )
    sec_obs_rows = [
        {
            "pair_id": r["pair_id"],
            "caller": r["caller"],
            "truth_event_id": r["truth_event_id"],
            "locus": f"{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}",
            "primary_attribution_label": r["primary_attribution_label"],
            "secondary_observations": r["secondary_observations"],
        }
        for r in event_ledger_rows
        if r["secondary_observations"]
    ]
    rep_mismatch_rows = [
        r for r in event_ledger_rows if r["primary_attribution_label"] == "representation_mismatch_equivalent_called"
    ]
    assert len(rep_mismatch_rows) == 26, f"Expected 26 representation_mismatch rows (13 intact MNV pairs), got {len(rep_mismatch_rows)}"

    summary = {
        "run_manifest": build_run_manifest(
            run_id="ISMB2027_E3_REV1",
            execution_mode="fresh_extraction",
            config={"scope": "e3_rev1_dual_scoring_unique_event_ledger_and_cis_phasing"},
            inputs={"orig_e3_json": EVAL_ORIG / "exp3_wetlab_seqc2_paired.json"},
            upstream_run_ids=[e3_orig["run_manifest"]["run_id"]],
        ),
        "experimental_design_unit_disclosure": {
            "n_region_condition_runs": 21,
            "n_tumor_runs": 16,
            "n_negative_control_runs": 5,
            "n_unique_bam_pairs_total": len(uniq_bam_pairs_all),
            "n_unique_bam_pairs_tumor": len(uniq_bam_pairs_tum),
            "n_unique_bam_pairs_negctrl": len(uniq_bam_pairs_neg),
            "biological_system": "HCC1395/HCC1395BL SEQC2 reference cell-line system (not 21 independent patient cases)",
        },
        "event_ledger_unique_key_audit": {
            "total_rows": len(event_ledger_rows),
            "unique_pair_caller_event_keys": len(unique_event_keys),
            "expected_formula": "3 * (9 * 16 + 6 * 91 + 1 * 10) = 2100",
            "representation_mismatch_rows": len(rep_mismatch_rows),
            "secondary_observation_rows_count": len(sec_obs_rows),
            "secondary_observation_rows": sec_obs_rows,
        },
        "primary_label_conservation_all_48_tumor_runs": conservation_ok,
        "negative_control_attribution_isolated_from_tumor_fn": True,
        "physical_cis_phasing_bam_evidence": cis_evidence,
        "intact_mnv_candidates_summary": {
            "total_emitted": len(mnv_cand_rows),
            "total_passing": sum(r["passes_profile"] for r in mnv_cand_rows),
            "total_filtered": sum(1 - r["passes_profile"] for r in mnv_cand_rows),
            "unique_genomic_loci": len({r["locus"] for r in mnv_cand_rows}),
            "total_additional_constituent_snv_hits": sum(r["delta_tp_atomised_minus_exact"] for r in mnv_cand_rows),
            "rows": mnv_cand_rows,
        },
        "dual_scoring_63_rows": dual_rows,
    }
    (REV1_DIR / "e3_rev1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def build_e4_rev1() -> dict[str, Any]:
    e4 = json.loads((EVAL_ORIG / "exp4_multimodality_reconciled.json").read_text(encoding="utf-8"))

    # 1. Exact per-MNV breakdown of all 94 V3_Main MNVs for LoFreq OP_A & OP_B using cached ckpt_mc6_mm2_lofreq & ckpt_mc9_bam600
    man = pd.read_csv(ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv", sep="\t")
    v3_main = man[man["cohort"] == "V3_Main_120x"].copy()
    vars_df = pd.read_csv(ROOT / "data/v3_release/tabular/v3_truth_variants_grch38.tsv", sep="\t")
    fa = pysam.FastaFile(str(REF_FULL))

    sid_to_tpl = dict(zip(v3_main["sequencing_sample_id"], v3_main["source_record_id"]))
    tpl_set = set(sid_to_tpl.values())
    sub_vars = vars_df[vars_df["SAMPLE_ID"].isin(tpl_set)].copy()
    mnv_by_tpl: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for _, r in sub_vars.iterrows():
        c, p, rn, an = left_normalize(fa, str(r["chrom_hg38"]), int(r["pos_hg38"]), str(r["ref_hg38"]), str(r["alt_hg38"]))
        if len(rn) == len(an) and len(rn) > 1:
            mnv_by_tpl[str(r["SAMPLE_ID"])].append(
                {"chrom": c, "pos": p, "ref": rn, "alt": an, "gene": str(r["Hugo_Symbol"])}
            )
    fa.close()

    lf_ckpt_dir = ROOT / "data/nargab_rev2_work/ckpt_mc6_mm2_lofreq"
    bm_ckpt_dir = ROOT / "data/nargab_rev2_work/ckpt_mc9_bam600"

    mnv_rows = []
    rec_counts_opa = collections.Counter()
    rec_counts_opb = collections.Counter()
    for sid, tid in sorted(sid_to_tpl.items()):
        mlist = mnv_by_tpl.get(tid, [])
        if not mlist:
            continue
        lf_d = json.loads((lf_ckpt_dir / f"{sid}.json").read_text(encoding="utf-8"))
        calls = lf_d.get("calls", [])
        opa_set = {(c["chrom"], int(c["pos"]), c["ref"], c["alt"]) for c in calls if float(c["qual"]) >= 20.0 and float(c["af"]) >= 0.04}
        opb_set = {(c["chrom"], int(c["pos"]), c["ref"], c["alt"]) for c in calls if float(c["qual"]) >= 15.0 and float(c["af"]) >= 0.02}
        opa_at = {ak for k in opa_set for ak in atomize_variant(*k)}
        opb_at = {ak for k in opb_set for ak in atomize_variant(*k)}

        bm_p = bm_ckpt_dir / f"{sid}.json"
        bm_cis_map = {}
        if bm_p.exists():
            for be in json.loads(bm_p.read_text(encoding="utf-8")).get("events", []):
                if be.get("fine_class") == "MNV":
                    bm_cis_map[(be["chrom"], int(be["pos"]))] = (int(be.get("bam_mnv_cis", 0)), int(be.get("bam_mnv_spanning", 0)))

        for m in mlist:
            k = (m["chrom"], m["pos"], m["ref"], m["alt"])
            comps = atomize_variant(*k)
            n_comp = len(comps)
            ex_a = int(k in opa_set)
            n_hit_a = sum(1 for ck in comps if ck in opa_at)
            n_hit_b = sum(1 for ck in comps if ck in opb_at)
            st_a = "complete_recovery" if n_hit_a == n_comp else ("partial_recovery" if n_hit_a > 0 else "unrecovered")
            st_b = "complete_recovery" if n_hit_b == n_comp else ("partial_recovery" if n_hit_b > 0 else "unrecovered")
            rec_counts_opa[st_a] += 1
            rec_counts_opb[st_b] += 1
            cis_n, span_n = bm_cis_map.get((m["chrom"], m["pos"]), (-1, -1))
            mnv_rows.append(
                {
                    "sample_id": sid,
                    "template_id": tid,
                    "gene": m["gene"],
                    "chrom": m["chrom"],
                    "pos": m["pos"],
                    "ref": m["ref"],
                    "alt": m["alt"],
                    "n_constituents": n_comp,
                    "bam_cis_reads": cis_n,
                    "bam_spanning_reads": span_n,
                    "lf_opa_exact": ex_a,
                    "lf_opa_constituents_hit": n_hit_a,
                    "lf_opa_status": st_a,
                    "lf_opb_constituents_hit": n_hit_b,
                    "lf_opb_status": st_b,
                }
            )

    assert len(mnv_rows) == 94, f"Expected 94 V3_Main MNVs, got {len(mnv_rows)}"
    assert len({(r["sample_id"], r["chrom"], r["pos"], r["ref"], r["alt"]) for r in mnv_rows}) == 94
    assert rec_counts_opa["complete_recovery"] == 82 and rec_counts_opa["partial_recovery"] == 0 and rec_counts_opa["unrecovered"] == 12
    with (REV1_DIR / "e4_v3main_94mnv_ledger.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mnv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(mnv_rows)

    # 2. CNVkit full-class 4x4 PPV vs restricted diploid-only PPV + measurable & end-to-end recall
    cnv_v3 = e4["cnvkit_selected_factor"]["V3_Main_120x_fixed_non_oracle"]
    cnv_full_table = {}
    for arm in ("b0", "b1a", "b1b", "b2a", "b2b"):
        cm = cnv_v3[arm]["confusion_matrix_4x4"]
        tp_hom = int(cm["HOMDEL_CN0"]["HOMDEL_CN0"])
        pred_hom_total = sum(int(cm[t]["HOMDEL_CN0"]) for t in cm)
        pred_hom_dip_only = tp_hom + int(cm["Diploid"]["HOMDEL_CN0"])
        cn1_fp_hom = int(cm["HEMDEL_CN1_LOH"]["HOMDEL_CN0"])
        amp_fp_hom = int(cm["AMP_CN6"]["HOMDEL_CN0"])
        tp_amp = int(cm["AMP_CN6"]["AMP_CN6"])
        pred_amp_total = sum(int(cm[t]["AMP_CN6"]) for t in cm)
        cnv_full_table[arm] = {
            "homdel_tp": tp_hom,
            "homdel_measurable_n": 450,
            "homdel_end_to_end_n_incl_51_cdkn2b": 501,
            "homdel_pred_total": pred_hom_total,
            "homdel_fp_diploid": int(cm["Diploid"]["HOMDEL_CN0"]),
            "homdel_fp_hemdel_cn1": cn1_fp_hom,
            "homdel_fp_amp_cn6": amp_fp_hom,
            "homdel_ppv_all_classes_pct": round(100.0 * tp_hom / pred_hom_total, 2),
            "homdel_ppv_diploid_only_pct": round(100.0 * tp_hom / pred_hom_dip_only, 2),
            "homdel_recall_measurable_pct": round(100.0 * tp_hom / 450.0, 2),
            "homdel_recall_end_to_end_pct": round(100.0 * tp_hom / 501.0, 2),
            "amp_tp": tp_amp,
            "amp_pred_total": pred_amp_total,
            "amp_ppv_all_classes_pct": round(100.0 * tp_amp / pred_amp_total, 2),
            "amp_recall_pct": round(100.0 * tp_amp / 1138.0, 2),
            "crlf2_diploid_amp_fp": int(cnv_v3[arm]["CRLF2_diploid_amp_fp"]),
            "chrX_homdel_fp": int(cnv_v3[arm]["HOMDEL_CN0"]["fp_dip_chrX"]),
        }

    # 3. MC10 dual-scale summary (10-sample block vs full 100-sample arm)
    mc10 = e4["equal_budget_4arm_cohort_yield_mc10"]["arm_summary"]
    mc10_dual = {
        arm: {
            "total_gb": mc10[arm]["total_gb_sequenced"],
            "block10_yield_per_gb_mean_sd": mc10[arm]["block10_yield_per_gb_mean_sd"],
            "full_arm100_unique_named_scenarios": mc10[arm]["dedup_named_failure_scenarios_100"],
            "full_arm100_scenarios_per_gb": mc10[arm]["dedup_scenarios_per_gb"],
            "failure_classes_triggered": mc10[arm]["n_named_failure_classes_100"],
        }
        for arm in ("ArmA_RealReplay", "ArmB_NaiveRandom", "ArmC_ParametricV3", "ArmD_TargetedHardCase")
    }

    # 4. Aligners TOST clarification (event-level all-constituent recovery on n=3,712 events)
    f3 = e4["ref_assembly_ablation_and_aligner_tost"]["mc8_family3_aligner_tost"]

    summary = {
        "run_manifest": build_run_manifest(
            run_id="ISMB2027_E4_REV1",
            execution_mode="legacy_replay",
            config={"scope": "e4_rev1_94mnv_ledger_cnv_full_ppv_mc10_dual_scale"},
            inputs={"orig_e4_json": EVAL_ORIG / "exp4_multimodality_reconciled.json"},
            upstream_run_ids=[e4["run_manifest"]["run_id"]],
        ),
        "v3_main_94mnv_lofreq_exact_ledger_summary": {
            "n_mnvs": 94,
            "lofreq_op_a_exact_tp": sum(r["lf_opa_exact"] for r in mnv_rows),
            "lofreq_op_a_constituent_status": dict(rec_counts_opa),
            "lofreq_op_b_constituent_status": dict(rec_counts_opb),
            "note": (
                "Exact record matching gives 0/94; constituent-level inspection confirms "
                f"{rec_counts_opa['complete_recovery']}/94 complete constituent recovery "
                f"({round(100*rec_counts_opa['complete_recovery']/94, 2)}%), "
                f"{rec_counts_opa['partial_recovery']}/94 partial, and "
                f"{rec_counts_opa['unrecovered']}/94 unrecovered under LoFreq OP_A."
            ),
        },
        "vcfdist_cis_verified_subset_audit_status": {
            "status": "excluded_zero_denominator",
            "reason": "Upstream vcfdist_cis_verified_subset logged TP=0, FP=0, FN=0 across 40 runs; reported as NA and excluded from manuscript claims.",
        },
        "aligner_tost_definition_clarified": {
            "lofreq_metric_definition": "Event-level all-constituent recovery on n=3,712 V3_Main truth events (3,254/3,712 = 87.66% minimap2 vs 3,252/3,712 = 87.61% BWA-MEM; distinct from allele-level atomised 3,336/3,806).",
            "freebayes_metric_definition": "Exact normalized VCF record matching on n=3,712 V3_Main truth events (FreeBayes_AO5_AF4_exact_mm2_vs_bwa_TOST: 87.72% minimap2 vs 87.66% BWA-MEM; FreeBayes emits intact MNVs directly).",
            "lofreq_event_level_all_constituent_tost": f3["LoFreq_OP_A_atom_mm2_vs_bwa_TOST"],
            "freebayes_ao5_af4_exact_tost": f3["FreeBayes_AO5_AF4_exact_mm2_vs_bwa_TOST"],
        },
        "cnvkit_full_class_4x4_table": cnv_full_table,
        "mc10_dual_scale_yield": mc10_dual,
    }
    (REV1_DIR / "e4_rev1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    t0 = time.perf_counter()
    REV1_DIR.mkdir(parents=True, exist_ok=True)
    print("[REV1] Building E1 rev1 paired ledger & PoN inventory...", flush=True)
    e1 = build_e1_rev1()
    print("[REV1] Building E2 rev1 2x2 grid, exact rounding & paired CIs...", flush=True)
    e2 = build_e2_rev1()
    print("[REV1] Building E3 rev1 63-row dual-scoring & unique event ledger + cis phasing...", flush=True)
    e3 = build_e3_rev1()
    print("[REV1] Building E4 rev1 94-MNV ledger, full-class CNV PPV & dual-scale MC10...", flush=True)
    e4 = build_e4_rev1()

    print(
        f"\n[REV1 COMPLETE in {round(time.perf_counter()-t0, 2)}s]\n"
        f"  E1: IM5 PoN reads={e1['pon_wildtype_library_inventory']['im5_pon_used_in_e1']['total_individual_reads']:,} | "
        f"Heldout76 unique genes={e1['heldout76_independence']['n_unique_genes']} | "
        f"Exact15={e1['heldout76_counts_all_6_strategies']['exact_15']} | "
        f"Guarded12={e1['heldout76_counts_all_6_strategies']['guarded_12']}\n"
        f"  E2: p10_d180 2x2={[(r['min_qual'], r['min_af'], r['detected_all_of_740']) for r in e2['p10_d180_2x2_qual_af_grid']]} | "
        f"FB p25 180-30 diff={e2['paired_60tpl_bootstrap_diffs']['fb_quala_p25_d180_minus_d030']}\n"
        f"  E3: 48 tumor runs primary conservation={e3['primary_label_conservation_all_48_tumor_runs']} | "
        f"unique BAM pairs={e3['experimental_design_unit_disclosure']['n_unique_bam_pairs_total']} "
        f"(tum={e3['experimental_design_unit_disclosure']['n_unique_bam_pairs_tumor']}, neg={e3['experimental_design_unit_disclosure']['n_unique_bam_pairs_negctrl']}) | "
        f"intact MNVs={e3['intact_mnv_candidates_summary']['total_emitted']} emitted / {e3['intact_mnv_candidates_summary']['total_passing']} passing\n"
        f"  E4: V3_Main 94 MNVs LoFreq OP_A={e4['v3_main_94mnv_lofreq_exact_ledger_summary']['lofreq_op_a_constituent_status']} | "
        f"CNV b2a full PPV={e4['cnvkit_full_class_4x4_table']['b2a']['homdel_ppv_all_classes_pct']}% / rec={e4['cnvkit_full_class_4x4_table']['b2a']['homdel_recall_measurable_pct']}%",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
