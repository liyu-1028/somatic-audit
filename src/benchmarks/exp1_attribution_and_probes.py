#!/usr/bin/env python3
"""E1 Benchmark: Reference-Homology Guarded Competitive FASTQ Probe Ablation.

Evaluates 100 wild-type Panel-of-Normals (PoN) loci (4 paired-end IM5 libraries) and
76 BAM-supported held-out somatic indels across 76 distinct genes and 41 synthetic IM5
samples at primary flank f=12 bp and sensitivity flank f=15 bp, with 41-sample cluster
bootstrap 95% CIs and 70-locus 4-character gene-prefix sensitivity checks.

Outputs:
  evaluation/ledgers/e1_probe_ablation_summary.json
  evaluation/ledgers/e1_heldout76_paired_comparison.tsv
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import gzip
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.probes import (
    build_variant_probe,
    evaluate_probe_homology_guard,
    load_reference_search_segments,
    scan_fastq_probes,
)
from src.auditor.provenance import build_run_manifest

pysam.set_verbosity(0)

OUT_DIR = ROOT / "evaluation/ledgers"
DATA_V3 = Path(os.environ.get("SOMATIC_AUDIT_V3_DIR", str(ROOT / "data/v3_release")))
REF_PRIM = Path(os.environ.get("SOMATIC_AUDIT_REF_PRIMARY", str(ROOT / "data/ref/hg38_primary_only.fa")))
IM5_BED = DATA_V3 / "beds/IM5_compact_grch38.bed"
PON_DIR = DATA_V3 / "fastq/pon"
MAIN_FQ_DIR = DATA_V3 / "fastq/main_v3"
DEV100_MANIFEST = ROOT / "manifests/e1_dev100_pon_loci.tsv"
HELDOUT76_MANIFEST = ROOT / "manifests/e1_heldout76_indel_loci.tsv"


def _scan_pair_worker(
    args: tuple[list[Path], list[dict[str, Any]], dict[str, dict[str, Any]], bool]
) -> dict[str, dict[str, Any]]:
    fqs, probes, gmap, also_leg = args
    return scan_fastq_probes(
        fqs,
        probes,
        probe_mode="guarded_competitive",
        max_flank_mm=2,
        guard_map=gmap,
        also_compute_legacy=also_leg,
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


def _scan_tumor_worker(
    args: tuple[Path, Path, list[dict[str, Any]], dict[str, dict[str, Any]]]
) -> dict[str, dict[str, Any]]:
    r1, r2, pr_list, sub_g = args
    return scan_fastq_probes([r1, r2], pr_list, probe_mode="guarded_competitive", max_flank_mm=2, guard_map=sub_g)


def _count_pon_reads(pon_pairs: list[list[Path]]) -> dict[str, Any]:
    per_lib = []
    tot_reads = 0
    for r1, r2 in pon_pairs:
        c1 = 0
        with gzip.open(r1, "rb") as fh:
            for _ in fh:
                c1 += 1
        n_pairs = c1 // 4
        n_reads = n_pairs * 2
        tot_reads += n_reads
        per_lib.append({"library": r1.name.replace(".R1.fastq.gz", ""), "read_pairs": n_pairs, "total_reads": n_reads})
    return {
        "n_im5_pon_libraries": len(per_lib),
        "total_reads": tot_reads,
        "total_read_pairs": tot_reads // 2,
        "libraries": per_lib,
    }


def _run_flank_evaluation(
    fa: pysam.FastaFile,
    pon_df: pd.DataFrame,
    heldout_df: pd.DataFrame,
    pon_pairs: list[list[Path]],
    flank_bp: int,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    dev_probes = [
        build_variant_probe(
            fa,
            event_id=str(r["locus_id"]),
            chrom=str(r["chrom"]),
            pos1=int(r["pos"]),
            ref=str(r["ref"]),
            alt=str(r["alt"]),
            flank=flank_bp,
            repeat_ctx=str(r["stratum"]) in ("Homopolymer_Repeat", "Paralog_Homologous"),
        )
        for _, r in pon_df.iterrows()
    ]
    ho_probes = [
        build_variant_probe(
            fa,
            event_id=str(r["event_id"]),
            chrom=str(r["chrom"]),
            pos1=int(r["pos"]),
            ref=str(r["ref"]),
            alt=str(r["alt"]),
            flank=flank_bp,
            repeat_ctx=bool(r["repeat_ctx"]),
        )
        for _, r in heldout_df.iterrows()
    ]

    all_probes = dev_probes + ho_probes
    segs = load_reference_search_segments(fa, search_scope="panel_padded", panel_bed=IM5_BED, probes=all_probes)
    gmap = evaluate_probe_homology_guard(all_probes, segs, search_scope="panel_padded", max_flank_mm=2)

    with cf.ProcessPoolExecutor(max_workers=4) as ex:
        pon_scans = list(ex.map(_scan_pair_worker, [(pair, all_probes, gmap, flank_bp == 12) for pair in pon_pairs]))
    pon_merged = _merge_pair_scans(pon_scans, all_probes, gmap)

    by_sid: dict[str, list[dict[str, Any]]] = {}
    for (_, row), pr in zip(heldout_df.iterrows(), ho_probes):
        by_sid.setdefault(str(row["sample_id"]), []).append(pr)

    t_jobs = []
    for sid, pr_list in by_sid.items():
        r1 = MAIN_FQ_DIR / f"{sid}.R1.fastq.gz"
        r2 = MAIN_FQ_DIR / f"{sid}.R2.fastq.gz"
        sub_g = {p["event_id"]: gmap[p["event_id"]] for p in pr_list}
        t_jobs.append((r1, r2, pr_list, sub_g))

    tumor_res: dict[str, dict[str, Any]] = {}
    with cf.ProcessPoolExecutor(max_workers=8) as ex:
        for res_d in ex.map(_scan_tumor_worker, t_jobs):
            tumor_res.update(res_d)

    def _eval_dev(strat: str) -> dict[str, Any]:
        n_eval = 0
        n_fp = 0
        tot_hits = 0
        fps = []
        for pr in dev_probes:
            eid = pr["event_id"]
            r = pon_merged[eid]
            if strat == "legacy_non_competitive":
                if flank_bp != 12:
                    continue
                n_eval += 1
                cnt = int(r["legacy_fuzzy_alt_reads"])
            elif strat == "exact_only_competitive":
                n_eval += 1
                cnt = int(r["comp_exact_alt_fragments"])
            elif strat == "competitive_fuzzy_unguarded":
                n_eval += 1
                cnt = int(r["comp_fuzzy_alt_fragments"])
            elif strat == "repeat_mask_baseline":
                if pr["repeat_ctx"]:
                    continue
                n_eval += 1
                cnt = int(r["comp_fuzzy_alt_fragments"])
            elif strat == "guarded_competitive":
                if r["accepted_alt_fragments"] is None:
                    continue
                n_eval += 1
                cnt = int(r["accepted_alt_fragments"])
            else:
                raise ValueError(strat)
            tot_hits += cnt
            if cnt >= 2:
                n_fp += 1
                fps.append({"event_id": eid, "count": cnt})
        return {
            "n_loci": len(dev_probes),
            "n_evaluable": n_eval,
            "evaluable_pct": round(100.0 * n_eval / len(dev_probes), 2),
            "false_loci_fragments_ge2": n_fp,
            "false_locus_rate_evaluable_pct": round(100.0 * n_fp / max(1, n_eval), 2),
            "total_false_hits": tot_hits,
            "fp_examples": fps,
        }

    dev_strats = ["exact_only_competitive", "competitive_fuzzy_unguarded", "repeat_mask_baseline", "guarded_competitive"]
    if flank_bp == 12:
        dev_strats = ["legacy_non_competitive"] + dev_strats
    dev_summary = {s: _eval_dev(s) for s in dev_strats}

    per_locus_rows: list[dict[str, Any]] = []
    for (_, it), pr in zip(heldout_df.iterrows(), ho_probes):
        eid = pr["event_id"]
        tr = tumor_res[eid]
        nr = pon_merged[eid]
        g = gmap[eid]
        per_locus_rows.append(
            {
                "flank_bp": flank_bp,
                "event_id": eid,
                "sample_id": str(it["sample_id"]),
                "gene": str(it["gene"]),
                "chrom": str(it["chrom"]),
                "pos": int(it["pos"]),
                "ref": str(it["ref"]),
                "alt": str(it["alt"]),
                "kind": str(it["kind"]),
                "repeat_ctx": bool(it["repeat_ctx"]),
                "fine_class": str(it["fine_class"]),
                "truth_bam_ao": int(it["truth_bam_ao"]),
                "guard_decision": g["guard_decision"],
                "neg_exact_frags": int(nr["comp_exact_alt_fragments"]),
                "neg_fuzzy_frags": int(nr["comp_fuzzy_alt_fragments"]),
                "neg_guarded_status": nr["fastq_status"],
                "neg_guarded_frags": None if nr["accepted_alt_fragments"] is None else int(nr["accepted_alt_fragments"]),
                "pos_exact_frags": int(tr["comp_exact_alt_fragments"]),
                "pos_fuzzy_frags": int(tr["comp_fuzzy_alt_fragments"]),
                "pos_guarded_frags": None if tr["accepted_alt_fragments"] is None else int(tr["accepted_alt_fragments"]),
            }
        )

    return {"flank_bp": flank_bp, "dev_100_pon": dev_summary}, per_locus_rows


def _cluster_boot_diff_pp(
    df: pd.DataFrame, col_a: str, col_b: str, n_boot: int = 50000, seed: int = 20261221
) -> dict[str, Any]:
    groups = df.groupby("sample_id")
    n_c = len(groups)
    n_per = groups.size().to_numpy()
    diff_per = (groups[col_a].sum() - groups[col_b].sum()).to_numpy()
    pt_pp = 100.0 * float(diff_per.sum()) / float(len(df))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_c, size=(n_boot, n_c))
    boot_pp = 100.0 * diff_per[idx].sum(axis=1) / n_per[idx].sum(axis=1)
    lo_c, hi_c = np.percentile(boot_pp, [2.5, 97.5])

    # Also compute locus-level bootstrap for transparency
    d_loc = (df[col_a].to_numpy() - df[col_b].to_numpy()).astype(float)
    rng_l = np.random.default_rng(seed)
    idx_l = rng_l.integers(0, len(df), size=(n_boot, len(df)))
    lo_l, hi_l = np.percentile(100.0 * d_loc[idx_l].mean(axis=1), [2.5, 97.5])
    return {
        "n_loci": int(len(df)),
        "n_clusters": int(n_c),
        "n_boot": int(n_boot),
        "seed": int(seed),
        "diff_pp": round(pt_pp, 2),
        "cluster_ci95_pp": [round(float(lo_c), 2), round(float(hi_c), 2)],
        "locus_ci95_pp": [round(float(lo_l), 2), round(float(hi_l), 2)],
    }


def _summarize_6_strategies(paired_df: pd.DataFrame) -> dict[str, Any]:
    n = len(paired_df)
    specs = [
        ("exact_12", "exact12_eval", "exact12_pos", "exact12_neg_fp"),
        ("unguarded_fuzzy_12", "ufz12_eval", "ufz12_pos", "ufz12_neg_fp"),
        ("repeat_mask_12", "rm12_eval", "rm12_pos", "rm12_neg_fp"),
        ("guarded_12", "guarded12_eval", "guarded12_pos", "guarded12_neg_fp"),
        ("exact_15", "exact15_eval", "exact15_pos", "exact15_neg_fp"),
        ("guarded_15", "guarded15_eval", "guarded15_pos", "guarded15_neg_fp"),
    ]
    out: dict[str, Any] = {}
    rep_df = paired_df[paired_df["repeat_ctx"] == True]
    for name, ce, cp, cn in specs:
        n_ev = int(paired_df[ce].sum())
        n_pos = int(paired_df[cp].sum())
        n_fp = int(paired_df[cn].sum())
        r_ev = int(rep_df[ce].sum())
        r_pos = int(rep_df[cp].sum())
        out[name] = {
            "n_loci": n,
            "n_evaluable": n_ev,
            "evaluable_pct": round(100.0 * n_ev / n, 2),
            "pos_retained_e2e": n_pos,
            "pos_retention_all_pct": round(100.0 * n_pos / n, 2),
            "pos_retention_evaluable_pct": round(100.0 * n_pos / max(1, n_ev), 2),
            "repeat_retained": r_pos,
            "repeat_total": int(len(rep_df)),
            "repeat_evaluable": r_ev,
            "neg_fp_loci": n_fp,
            "neg_fp_rate_all_pct": round(100.0 * n_fp / n, 2),
            "neg_fp_rate_evaluable_pct": round(100.0 * n_fp / max(1, n_ev), 2),
        }
    return out


def main() -> int:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    pon_fqs = sorted(PON_DIR.glob("PoN_IM5_0*.fastq.gz"))
    if len(pon_fqs) != 8:
        raise FileNotFoundError(
            f"Expected 8 IM5 PoN FASTQ files (4 pairs) in {PON_DIR}. "
            "Download ScienceDB V3 (https://doi.org/10.57760/sciencedb.0131a) and set SOMATIC_AUDIT_V3_DIR."
        )
    pon_pairs = [[pon_fqs[i], pon_fqs[i + 1]] for i in range(0, 8, 2)]

    pon_df = pd.read_csv(DEV100_MANIFEST, sep="\t")
    heldout_df = pd.read_csv(HELDOUT76_MANIFEST, sep="\t")
    assert len(pon_df) == 100 and len(heldout_df) == 76

    pon_inv = _count_pon_reads(pon_pairs)
    fa = pysam.FastaFile(str(REF_PRIM))
    res12, rows12 = _run_flank_evaluation(fa, pon_df, heldout_df, pon_pairs, flank_bp=12)
    res15, rows15 = _run_flank_evaluation(fa, pon_df, heldout_df, pon_pairs, flank_bp=15)
    fa.close()

    by15 = {r["event_id"]: r for r in rows15}
    dev_prefixes4 = {str(g)[:4] for g in pon_df["gene"]}

    paired_rows = []
    for r12 in rows12:
        eid = r12["event_id"]
        r15 = by15[eid]
        rep = bool(r12["repeat_ctx"])
        g12_ev = int(r12["neg_guarded_frags"] is not None)
        g15_ev = int(r15["neg_guarded_frags"] is not None)
        paired_rows.append(
            {
                "event_id": eid,
                "sample_id": r12["sample_id"],
                "gene": r12["gene"],
                "shares_dev_prefix4": int(str(r12["gene"])[:4] in dev_prefixes4),
                "chrom": r12["chrom"],
                "pos": r12["pos"],
                "ref": r12["ref"],
                "alt": r12["alt"],
                "kind": r12["kind"],
                "repeat_ctx": rep,
                "truth_bam_ao": r12["truth_bam_ao"],
                "exact12_eval": 1,
                "exact12_pos": int(r12["pos_exact_frags"] >= 2),
                "exact12_neg_fp": int(r12["neg_exact_frags"] >= 2),
                "ufz12_eval": 1,
                "ufz12_pos": int(r12["pos_fuzzy_frags"] >= 2),
                "ufz12_neg_fp": int(r12["neg_fuzzy_frags"] >= 2),
                "rm12_eval": int(not rep),
                "rm12_pos": int((not rep) and r12["pos_fuzzy_frags"] >= 2),
                "rm12_neg_fp": int((not rep) and r12["neg_fuzzy_frags"] >= 2),
                "guarded12_eval": g12_ev,
                "guarded12_pos": int(g12_ev and (r12["pos_guarded_frags"] or 0) >= 2),
                "guarded12_neg_fp": int(g12_ev and (r12["neg_guarded_frags"] or 0) >= 2),
                "exact15_eval": 1,
                "exact15_pos": int(r15["pos_exact_frags"] >= 2),
                "exact15_neg_fp": int(r15["neg_exact_frags"] >= 2),
                "guarded15_eval": g15_ev,
                "guarded15_pos": int(g15_ev and (r15["pos_guarded_frags"] or 0) >= 2),
                "guarded15_neg_fp": int(g15_ev and (r15["neg_guarded_frags"] or 0) >= 2),
                "neg_exact15_frags": r15["neg_exact_frags"],
                "neg_guarded12_frags": -1 if r12["neg_guarded_frags"] is None else r12["neg_guarded_frags"],
                "neg_guarded15_frags": -1 if r15["neg_guarded_frags"] is None else r15["neg_guarded_frags"],
            }
        )

    paired_df = pd.DataFrame(paired_rows)
    paired_tsv = OUT_DIR / "e1_heldout76_paired_comparison.tsv"
    paired_df.to_csv(paired_tsv, sep="\t", index=False)

    sub70 = paired_df[paired_df["shares_dev_prefix4"] == 0].copy()
    excluded6 = sorted(paired_df[paired_df["shares_dev_prefix4"] == 1]["gene"].tolist())

    cfg = {
        "experiment": "E1_probe_ablation",
        "primary_flank_bp": 12,
        "sensitivity_flank_bp": 15,
        "max_flank_mm": 2,
        "search_scope": "panel_padded",
        "n_dev_pon_loci": 100,
        "n_heldout_indels": 76,
    }
    manifest = build_run_manifest(
        run_id="SOMATIC_AUDIT_E1_PROBE_ABLATION",
        execution_mode="fresh_extraction",
        config=cfg,
        inputs={
            "dev100_manifest": DEV100_MANIFEST,
            "heldout76_manifest": HELDOUT76_MANIFEST,
        },
    )

    summary = {
        "run_manifest": manifest,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "pon_read_inventory": pon_inv,
        "dev_100_pon_primary_12bp": res12["dev_100_pon"],
        "dev_100_pon_sensitivity_15bp": res15["dev_100_pon"],
        "heldout76_counts_all_6_strategies": _summarize_6_strategies(paired_df),
        "heldout76_paired_contrasts": {
            "guarded12_minus_rm12_pos": _cluster_boot_diff_pp(paired_df, "guarded12_pos", "rm12_pos"),
            "guarded12_minus_exact15_pos": _cluster_boot_diff_pp(paired_df, "guarded12_pos", "exact15_pos"),
            "guarded12_minus_exact15_neg_fp": _cluster_boot_diff_pp(paired_df, "guarded12_neg_fp", "exact15_neg_fp"),
        },
        "prefix_disjoint_70_sensitivity": {
            "excluded_6_genes": excluded6,
            "n_loci": int(len(sub70)),
            "strategies": _summarize_6_strategies(sub70),
        },
    }
    out_json = OUT_DIR / "e1_probe_ablation_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[E1 COMPLETE] Wrote {out_json} & {paired_tsv} in {summary['elapsed_seconds']}s")
    print("  guarded12 vs rm12:", summary["heldout76_paired_contrasts"]["guarded12_minus_rm12_pos"])
    print("  guarded12 vs exact15:", summary["heldout76_paired_contrasts"]["guarded12_minus_exact15_pos"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
