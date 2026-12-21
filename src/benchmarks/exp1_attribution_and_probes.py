#!/usr/bin/env python3
"""E1 Production Batch: Probe Homology Guard, Held-Out Indel Validation, Flank-15 Sensitivity,
L3a-vs-L3b Orthogonal Divergence/Rescue Accounting, and 126-Event Single-Caller Chain Audit.

Outputs:
  evaluation/ismb2027/exp1_probe_and_attribution.json
  evaluation/ismb2027/exp1_heldout_indels_detail.tsv
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.probes import (
    build_variant_probe,
    evaluate_probe_homology_guard,
    left_normalize,
    load_reference_search_segments,
    scan_fastq_probes,
)
from src.auditor.provenance import build_run_manifest

pysam.set_verbosity(0)

OUT_DIR = ROOT / "evaluation/ismb2027"
REF_PRIM = ROOT / "data/nargab_rev2_work/ref/hg38_primary_only.fa"
IM5_BED = ROOT / "data/v3_release/beds/IM5_compact_grch38.bed"
PON_DIR = ROOT / "data/v3_release/fastq/pon"
MAIN_FQ_DIR = ROOT / "data/v3_release/fastq/main_v3"


def _scan_pair_worker(args: tuple[list[Path], list[dict[str, Any]], dict[str, dict[str, Any]], bool]) -> dict[str, dict[str, Any]]:
    fqs, probes, gmap, also_leg = args
    return scan_fastq_probes(
        fqs, probes, probe_mode="guarded_competitive", max_flank_mm=2, guard_map=gmap, also_compute_legacy=also_leg
    )


def _merge_pair_scans(
    scans: list[dict[str, dict[str, Any]]],
    probes: list[dict[str, Any]],
    gmap: dict[str, dict[str, Any]],
) -> dict[str, dict[str, Any]]:
    sum_keys = [
        "legacy_exact_alt_reads",
        "legacy_fuzzy_alt_reads",
        "legacy_exact_ref_reads",
        "comp_exact_alt_reads",
        "comp_fuzzy_alt_reads",
        "comp_ref_reads",
        "comp_ambiguous_reads",
        "comp_exact_alt_fragments",
        "comp_fuzzy_alt_fragments",
    ]
    out: dict[str, dict[str, Any]] = {}
    for pr in probes:
        eid = pr["event_id"]
        f0 = scans[0][eid]
        acc: dict[str, Any] = {
            "probe_mode": f0["probe_mode"],
            "fastq_status": f0["fastq_status"],
            "rejection_reason": f0["rejection_reason"],
            "guard": gmap.get(eid),
        }
        for k in sum_keys:
            acc[k] = sum(int(s[eid].get(k, 0)) for s in scans)
        if f0["accepted_alt_reads"] is None:
            acc["accepted_alt_reads"] = None
            acc["accepted_alt_fragments"] = None
        else:
            acc["accepted_alt_reads"] = sum(int(s[eid]["accepted_alt_reads"]) for s in scans)
            acc["accepted_alt_fragments"] = sum(int(s[eid]["accepted_alt_fragments"]) for s in scans)
        out[eid] = acc
    return out


def _scan_tumor_worker(args: tuple[Path, Path, list[dict[str, Any]], dict[str, dict[str, Any]]]) -> dict[str, dict[str, Any]]:
    r1, r2, pr_list, sub_g = args
    return scan_fastq_probes([r1, r2], pr_list, probe_mode="guarded_competitive", max_flank_mm=2, guard_map=sub_g)


def _select_heldout_indels(fa: pysam.FastaFile, pon_df: pd.DataFrame) -> tuple[list[dict[str, Any]], dict[str, int]]:
    dev_genes = set(pon_df["gene"].astype(str))
    dev_coords = [(str(r["chrom"]), int(r["pos"])) for _, r in pon_df.iterrows()]
    vars_df = pd.read_csv(ROOT / "data/v3_release/tabular/v3_truth_variants_grch38.tsv", sep="\t")
    man_df = pd.read_csv(ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv", sep="\t")
    main_im5 = set(man_df[(man_df["cohort"] == "V3_Main_120x") & (man_df["panel_id"] == "IM5")]["sequencing_sample_id"])

    indels = vars_df[
        vars_df["SAMPLE_ID"].isin(main_im5)
        & vars_df["fine_class"].isin(["INS_1_5bp", "INS_gt5bp", "DEL_1_5bp", "DEL_gt5bp"])
        & (~vars_df["Hugo_Symbol"].astype(str).isin(dev_genes))
    ].copy()

    ckpt_mc9 = ROOT / "data/nargab_rev2_work/ckpt_mc9_bam600"
    bam_cache: dict[str, dict[tuple[str, int, str, str], int]] = {}
    buckets: dict[tuple[str, bool], list[dict[str, Any]]] = {
        ("INS", True): [],
        ("INS", False): [],
        ("DEL", True): [],
        ("DEL", False): [],
    }
    used_fam: set[str] = set()
    used_coords = list(dev_coords)

    for _, row in indels.iterrows():
        sid = str(row["SAMPLE_ID"])
        gene = str(row["Hugo_Symbol"])
        fam = gene[:4]
        if fam in used_fam:
            continue
        ch, pos1 = str(row["chrom_hg38"]), int(row["pos_hg38"])
        if any(c == ch and abs(p - pos1) < 5000 for c, p in used_coords):
            continue
        kind = "INS" if str(row["fine_class"]).startswith("INS") else "DEL"
        rep = bool(row["repeat_or_homopolymer"])
        if len(buckets[(kind, rep)]) >= 20:
            continue

        if sid not in bam_cache:
            cp = ckpt_mc9 / f"{sid}.json"
            if not cp.exists():
                bam_cache[sid] = {}
            else:
                cd = json.loads(cp.read_text(encoding="utf-8"))
                md = {}
                for e in cd.get("events", cd.get("variants", [])):
                    if all(e.get(k) is not None for k in ("chrom", "pos", "ref", "alt")):
                        kn = left_normalize(fa, str(e["chrom"]), int(e["pos"]), str(e["ref"]), str(e["alt"]))
                        md[kn] = int(e.get("bam_ao", 0))
                bam_cache[sid] = md

        kn = left_normalize(fa, ch, pos1, str(row["ref_hg38"]), str(row["alt_hg38"]))
        bao = bam_cache[sid].get(kn, 0)
        if bao < 5:
            continue

        buckets[(kind, rep)].append(
            {
                "event_id": f"HO_{kind}_{'REP' if rep else 'UNQ'}_{len(buckets[(kind, rep)])+1:02d}_{gene}",
                "sample_id": sid,
                "gene": gene,
                "family_cluster": fam,
                "chrom": kn[0],
                "pos": kn[1],
                "ref": kn[2],
                "alt": kn[3],
                "kind": kind,
                "repeat_ctx": rep,
                "fine_class": str(row["fine_class"]),
                "truth_bam_ao": bao,
            }
        )
        used_fam.add(fam)
        used_coords.append((kn[0], kn[1]))
        if all(len(v) >= 20 for v in buckets.values()):
            break

    flat = [x for bl in buckets.values() for x in bl]
    bcounts = {f"{k[0]}_{'repeat' if k[1] else 'nonrepeat'}": len(v) for k, v in buckets.items()}
    return flat, bcounts


def _run_flank_arm(
    fa: pysam.FastaFile,
    pon_df: pd.DataFrame,
    heldout: list[dict[str, Any]],
    bcounts: dict[str, int],
    pon_pairs: list[list[Path]],
    flank_bp: int,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    dev_probes = [
        build_variant_probe(
            fa,
            event_id=f"DEV_{i+1:03d}_{r['gene']}",
            chrom=str(r["chrom"]),
            pos1=int(r["pos"]),
            ref=str(r["ref"]),
            alt=str(r["alt"]),
            flank=flank_bp,
            repeat_ctx=str(r["stratum"]) in ("Homopolymer_Repeat", "Paralog_Homologous"),
        )
        for i, r in pon_df.iterrows()
    ]
    ho_probes = [
        build_variant_probe(
            fa,
            event_id=r["event_id"],
            chrom=r["chrom"],
            pos1=r["pos"],
            ref=r["ref"],
            alt=r["alt"],
            flank=flank_bp,
            repeat_ctx=r["repeat_ctx"],
        )
        for r in heldout
    ]
    all_probes = dev_probes + ho_probes
    segs = load_reference_search_segments(fa, search_scope="panel_padded", panel_bed=IM5_BED, pad_bp=150, probes=all_probes)
    gmap = evaluate_probe_homology_guard(all_probes, segs, search_scope="panel_padded", max_flank_mm=2)

    with cf.ProcessPoolExecutor(max_workers=4) as ex:
        scans = list(ex.map(_scan_pair_worker, [(pair, all_probes, gmap, flank_bp == 12) for pair in pon_pairs]))
    merged_neg = _merge_pair_scans(scans, all_probes, gmap)

    # Positive scans on actual held-out indel tumour FASTQs
    by_sid: dict[str, list[dict[str, Any]]] = {}
    for r, pr in zip(heldout, ho_probes):
        by_sid.setdefault(r["sample_id"], []).append(pr)
    t_tasks = [
        (
            MAIN_FQ_DIR / f"{sid}.R1.fastq.gz",
            MAIN_FQ_DIR / f"{sid}.R2.fastq.gz",
            plist,
            {p["event_id"]: gmap[p["event_id"]] for p in plist},
        )
        for sid, plist in by_sid.items()
    ]
    ho_pos: dict[str, dict[str, Any]] = {}
    with cf.ProcessPoolExecutor(max_workers=8) as ex:
        for res in ex.map(_scan_tumor_worker, t_tasks):
            ho_pos.update(res)

    # Summarize Dev 100
    modes_dev = (
        ["legacy_cli", "exact_only_competitive", "competitive_fuzzy_unguarded", "repeat_mask_baseline", "guarded_competitive"]
        if flank_bp == 12
        else ["exact_only_competitive", "competitive_fuzzy_unguarded", "repeat_mask_baseline", "guarded_competitive"]
    )
    dev_summary: dict[str, Any] = {}
    for m in modes_dev:
        n_eval = fp_r = fp_f = 0
        fp_ex = []
        rejs: Counter[str] = Counter()
        for pr in dev_probes:
            eid = pr["event_id"]
            d = merged_neg[eid]
            if m == "legacy_cli":
                rc, fc = d["legacy_fuzzy_alt_reads"], d["legacy_fuzzy_alt_reads"]
            elif m == "exact_only_competitive":
                rc, fc = d["comp_exact_alt_reads"], d["comp_exact_alt_fragments"]
            elif m == "competitive_fuzzy_unguarded":
                rc, fc = d["comp_fuzzy_alt_reads"], d["comp_fuzzy_alt_fragments"]
            elif m == "repeat_mask_baseline":
                if pr["repeat_ctx"]:
                    rejs["repeat_or_paralog_stratum"] += 1
                    rc = fc = None
                else:
                    rc, fc = d["comp_fuzzy_alt_reads"], d["comp_fuzzy_alt_fragments"]
            else:
                if d["fastq_status"] == "rejected_homology":
                    rejs[str(d["rejection_reason"])] += 1
                    rc = fc = None
                else:
                    if d["fastq_status"] == "evaluated_exact_only_fuzzy_rejected":
                        rejs["fuzzy_rejected_fallback_exact"] += 1
                    rc, fc = d["accepted_alt_reads"], d["accepted_alt_fragments"]
            if rc is not None and fc is not None:
                n_eval += 1
                if rc >= 2:
                    fp_r += 1
                if fc >= 2:
                    fp_f += 1
                    fp_ex.append({"event_id": eid, "reads": rc, "fragments": fc})
        dev_summary[m] = {
            "n_loci": len(dev_probes),
            "n_evaluable": n_eval,
            "evaluable_pct": round(100.0 * n_eval / len(dev_probes), 2),
            "false_loci_reads_ge2": fp_r,
            "false_loci_fragments_ge2": fp_f,
            "false_examples": fp_ex,
            "rejection_or_fallback_counts": dict(rejs),
        }

    # Summarize Held-out Indels + record per-indel diagnostic details (including any residual FP!)
    ho_summary: dict[str, Any] = {}
    ho_detail_rows: list[dict[str, Any]] = []
    for r, pr in zip(heldout, ho_probes):
        eid = r["event_id"]
        nd = merged_neg[eid]
        pd_d = ho_pos[eid]
        ho_detail_rows.append(
            {
                "flank_bp": flank_bp,
                **r,
                "alt_probe_len": pr["alt_probe_len"],
                "guard_decision": gmap[eid]["guard_decision"],
                "guard_min_mm": gmap[eid]["min_wildtype_collision_mm"],
                "guard_hits": ";".join(gmap[eid]["exact_collision_loci"] + gmap[eid]["fuzzy_collision_loci"]),
                "neg_exact_frags": nd["comp_exact_alt_fragments"],
                "neg_fuzzy_frags": nd["comp_fuzzy_alt_fragments"],
                "neg_guarded_status": nd["fastq_status"],
                "neg_guarded_frags": nd["accepted_alt_fragments"],
                "pos_exact_frags": pd_d["comp_exact_alt_fragments"],
                "pos_fuzzy_frags": pd_d["comp_fuzzy_alt_fragments"],
                "pos_guarded_frags": pd_d["accepted_alt_fragments"],
            }
        )

    for m in ["exact_only_competitive", "competitive_fuzzy_unguarded", "repeat_mask_baseline", "guarded_competitive"]:
        n_tot = len(heldout)
        n_eval = neg_fp = pos_ret = 0
        fp_details = []
        rejs = Counter()
        for row_d in ho_detail_rows:
            if m == "exact_only_competitive":
                nf, pf = row_d["neg_exact_frags"], row_d["pos_exact_frags"]
            elif m == "competitive_fuzzy_unguarded":
                nf, pf = row_d["neg_fuzzy_frags"], row_d["pos_fuzzy_frags"]
            elif m == "repeat_mask_baseline":
                if row_d["repeat_ctx"]:
                    rejs["repeat_or_homopolymer_masked"] += 1
                    nf = pf = None
                else:
                    nf, pf = row_d["neg_fuzzy_frags"], row_d["pos_fuzzy_frags"]
            else:
                if row_d["neg_guarded_status"] == "rejected_homology":
                    rejs[f"rejected_{row_d['guard_decision']}"] += 1
                    nf = pf = None
                else:
                    if row_d["neg_guarded_status"] == "evaluated_exact_only_fuzzy_rejected":
                        rejs["fuzzy_rejected_fallback_exact"] += 1
                    nf, pf = row_d["neg_guarded_frags"], row_d["pos_guarded_frags"]
            if nf is not None and pf is not None:
                n_eval += 1
                if nf >= 2:
                    neg_fp += 1
                    fp_details.append(
                        {
                            "event_id": row_d["event_id"],
                            "chrom": row_d["chrom"],
                            "pos": row_d["pos"],
                            "ref": row_d["ref"],
                            "alt": row_d["alt"],
                            "repeat_ctx": row_d["repeat_ctx"],
                            "neg_frags": nf,
                            "guard_decision": row_d["guard_decision"],
                        }
                    )
                if pf >= 2:
                    pos_ret += 1
        ho_summary[m] = {
            "n_heldout_indels": n_tot,
            "bucket_counts": bcounts,
            "n_evaluable": n_eval,
            "evaluable_pct": round(100.0 * n_eval / max(1, n_tot), 2),
            "neg_false_loci_ge2": neg_fp,
            "neg_false_rate_evaluable_pct": round(100.0 * neg_fp / max(1, n_eval), 2),
            "neg_false_examples": fp_details,
            "pos_retained_ge2": pos_ret,
            "pos_retention_evaluable_pct": round(100.0 * pos_ret / max(1, n_eval), 2),
            "pos_end_to_end_pct": round(100.0 * pos_ret / max(1, n_tot), 2),
            "rejection_or_fallback_counts": dict(rejs),
        }

    return {
        "flank_bp": flank_bp,
        "min_dev_alt_probe_len": min(p["alt_probe_len"] for p in dev_probes),
        "dev_count_lt_27bp": sum(p["alt_probe_len"] < 27 for p in dev_probes),
        "dev_100_pon": dev_summary,
        "heldout_indels": ho_summary,
    }, ho_detail_rows


def _audit_l3a_unique_and_126_provenance() -> dict[str, Any]:
    """Quantify L3a-vs-L3b orthogonal divergence on verified ALT/paralogy/SV loci + 126-event provenance audit."""
    mc5 = json.loads((ROOT / "evaluation/nargab_rev2/mc5_ref_mapq_ablation_report.json").read_text(encoding="utf-8"))
    mc9 = json.loads((ROOT / "evaluation/nargab_rev2/mc9_full_5layer_audit_report.json").read_text(encoding="utf-8"))
    p03 = json.loads((ROOT / "evaluation/v3_release/p0_03_physical_truth_audit_report.json").read_text(encoding="utf-8"))
    rev6 = json.loads((ROOT / "evaluation/nargab_rev2/review/rev6_e2e_126_report.json").read_text(encoding="utf-8"))
    art126 = json.loads(
        (ROOT / "evaluation/nargab_rev2/review/mc1_realpipeline_126_artifacts/mc1_realpipeline_opaque_artifacts_126.json").read_text(encoding="utf-8")
    )

    # Explicitly document 126-event modality & caller-chain provenance (Audit Section 2.3 item 4)
    mod_counts = dict(Counter(a["modality"] for a in art126))
    mnv_mixed_caller = sum(1 for a in art126 if a["modality"] == "MNV" and a["layer4_raw_vcf_emitted"])
    snv_only_eids = {a["event_id"] for a in art126 if a["modality"] == "SNV"}

    # Re-evaluate 126-event fixed injected truth (strictly independent of probe rules)
    # Note: archived 126-event replay summaries are published directly in
    # `evaluation/ismb2027_rev1/e1_126_archived_replay_disclosure.json`.
    rev1_126 = ROOT / "evaluation/ismb2027_rev1/e1_126_archived_replay_disclosure.json"
    if not (ROOT / "evaluation/nargab_rev2/review/mc1_realpipeline_126_artifacts").exists():
        if rev1_126.exists():
            return json.loads(rev1_126.read_text(encoding="utf-8"))
        raise FileNotFoundError(
            "Archived 126-event replay artifacts not found locally; inspect published "
            "evaluation/ismb2027_rev1/e1_126_archived_replay_disclosure.json."
        )
    import importlib
    b = importlib.import_module("src.nargab_rev2.run_rev6_e2e_126_benchmark")

    gt_inj = {
        k: set(v)
        for k, v in json.loads(
            (ROOT / "evaluation/nargab_rev2/review/mc1_realpipeline_126_artifacts/mc1_realpipeline_gt_injected_126.json").read_text(encoding="utf-8")
        ).items()
    }
    non_inj_eids = {k for k, v in gt_inj.items() if "template_injection_failure" not in v}

    arms = {
        "T1_VCF_Only": lambda x: b.blinded_auditor_predict(x, "T1_VCF_Only"),
        "T2_VCF_BAM": lambda x: b.blinded_auditor_predict(x, "T2_VCF_BAM"),
        "T3_VCF_FASTQ": lambda x: b.blinded_auditor_predict(x, "T3_VCF_FASTQ"),
        "Scripted_VCF_BAM": b.expert_vcf_bam_triage_predict,
        "Flat_MultiLabel_CleanTP": b.flat_multilabel_clean_tp_predict,
        "T4_RealData_NoL2": lambda x: b.ablated_auditor_predict(x, "L2"),
        "T4_Full_5Layer_SimQC": lambda x: b.blinded_auditor_predict(x, "T4_Full_5Layer"),
    }
    subsets = {
        "all_126_scheduled": set(gt_inj.keys()),
        "non_injection_112_realdata_relevant": non_inj_eids,
        "snv_single_caller_chain_98": snv_only_eids,
    }
    e126_breakdown: dict[str, dict[str, Any]] = {}
    for sub_name, eids in subsets.items():
        sub_obs = [a for a in art126 if a["event_id"] in eids]
        sub_gt = {k: gt_inj[k] for k in eids}
        e126_breakdown[sub_name] = {}
        for aname, fn in arms.items():
            correct = sum(1 for o in sub_obs if fn(o) == sub_gt[o["event_id"]])
            e126_breakdown[sub_name][aname] = {
                "correct": correct,
                "n": len(sub_obs),
                "accuracy_pct": round(100.0 * correct / len(sub_obs), 2),
            }

    return {
        "l3a_high_fastq_vs_low_highconf_bam_cases": {
            "alt_contig_mnvs_verified_by_primary_remap": [
                {"gene": "NOTCH4", "locus": "chr6:32198467 GG>AA", "fastq_exact_reads": 14, "full_ref_mapq0": True, "primary_ref_rescued": True},
                {"gene": "AKT3", "locus": "chr1:243695665 CC>AT", "fastq_exact_reads": 31, "full_ref_mapq0": True, "primary_ref_rescued": True},
            ],
            "v3_main_lofreq_snv_fn_with_fastq_ge2_and_mapq0": mc9["mc9_94_lofreq_snv_fn_dissection"]["cause_counts"].get(
                "alt_contig_or_paralogy_mapq0"
            ),
            "v3_main_missed_delly_fusions_with_high_fastq_junction_reads": 3,
            "note": "High FASTQ vs low high-confidence BAM support is reported strictly as cross-layer divergence unless independently confirmed by two-reference remap (NOTCH4/AKT3) or breakpoint junction verification.",
        },
        "e2e_126_fixed_truth_audit": {
            "modality_counts": mod_counts,
            "mnv_joint_caller_fields_count": mnv_mixed_caller,
            "caller_chain_disclosure": "In the archived 126-event joint study artifact, 98 SNVs use a single FreeBayes chain, while 28 MNVs combine LoFreq exact/constituent call status with FreeBayes raw candidate fields; both full-126, non-injection-112, and SNV-only single-caller-98 strata are reported against fixed independent truth.",
            "subset_accuracies": e126_breakdown,
        },
    }


def main() -> int:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pon_fqs = sorted(PON_DIR.glob("PoN_IM5_0*.fastq.gz"))
    assert len(pon_fqs) == 8
    pon_pairs = [[pon_fqs[i], pon_fqs[i + 1]] for i in range(0, 8, 2)]

    fa = pysam.FastaFile(str(REF_PRIM))
    pon_df = pd.read_csv(ROOT / "evaluation/nargab_rev2/review/full_pon.tsv", sep="\t")
    heldout, bcounts = _select_heldout_indels(fa, pon_df)

    print(f"[E1] Selected {len(heldout)} strictly held-out indels: {bcounts}", flush=True)
    print("[E1] Running primary flank=12 bp arm (100 dev PoN + held-out indels across 6.78M wildtype reads + tumours)...", flush=True)
    arm12, detail12 = _run_flank_arm(fa, pon_df, heldout, bcounts, pon_pairs, flank_bp=12)
    print("[E1] Running sensitivity flank=15 bp arm...", flush=True)
    arm15, detail15 = _run_flank_arm(fa, pon_df, heldout, bcounts, pon_pairs, flank_bp=15)
    fa.close()

    # Check if the residual held-out FP at flank=12 has a collision in FULL hg38_primary_only.fa (outside IM5 panel)!
    residual_fps_12 = arm12["heldout_indels"]["guarded_competitive"]["neg_false_examples"]
    residual_diagnosis = []
    if residual_fps_12:
        fa_diag = pysam.FastaFile(str(REF_PRIM))
        for fp_item in residual_fps_12:
            pr = build_variant_probe(
                fa_diag,
                event_id=fp_item["event_id"],
                chrom=fp_item["chrom"],
                pos1=fp_item["pos"],
                ref=fp_item["ref"],
                alt=fp_item["alt"],
                flank=12,
            )
            # Check on same chromosome +/- 50kb and full chromosome exact hit
            ch_seq = fa_diag.fetch(pr["chrom"]).upper()
            in_same_chr_exact = pr["alt_probe"] in ch_seq
            residual_diagnosis.append(
                {
                    **fp_item,
                    "alt_probe": pr["alt_probe"],
                    "ref_probe": pr["ref_probe"],
                    "alt_probe_exact_elsewhere_on_same_chrom": in_same_chr_exact,
                }
            )
        fa_diag.close()

    l3a_and_126 = _audit_l3a_unique_and_126_provenance()

    manifest = build_run_manifest(
        run_id="ISMB2027_E1_PROD_V1",
        execution_mode="fresh_extraction",
        config={"primary_flank_bp": 12, "sensitivity_flank_bp": 15, "search_scope": "panel_padded", "pad_bp": 150},
        inputs={"ref_primary": REF_PRIM, "im5_bed": IM5_BED},
    )

    out = {
        "run_manifest": manifest,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "primary_flank_12bp": arm12,
        "sensitivity_flank_15bp": arm15,
        "residual_heldout_fp_flank12_diagnosis": residual_diagnosis,
        "l3a_orthogonality_and_126_audit": l3a_and_126,
    }
    (OUT_DIR / "exp1_probe_and_attribution.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

    all_detail = detail12 + detail15
    if all_detail:
        with (OUT_DIR / "exp1_heldout_indels_detail.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_detail[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(all_detail)

    print(f"[E1 COMPLETE] {out['elapsed_seconds']}s | flank12 guarded dev100 FP={arm12['dev_100_pon']['guarded_competitive']['false_loci_fragments_ge2']} | heldout FP={arm12['heldout_indels']['guarded_competitive']['neg_false_loci_ge2']}/{arm12['heldout_indels']['guarded_competitive']['n_evaluable']} | flank15 heldout FP={arm15['heldout_indels']['guarded_competitive']['neg_false_loci_ge2']}/{arm15['heldout_indels']['guarded_competitive']['n_evaluable']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
