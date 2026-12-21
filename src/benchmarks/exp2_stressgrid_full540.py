#!/usr/bin/env python3
"""E2-FULL Production Batch: All 540 StressGrid Samples (60 templates x 3 purities x 3 depths).

Re-runs and archives FULL pre-threshold LoFreq & FreeBayes candidates alongside
Layer 3a guarded_competitive FASTQ fragment support and Layer 3b high-confidence BAM
fragment support, processed in 9 memory-safe chunks of 60 samples (single-pass multiplexed
minimap2 in /dev/shm + 8-worker parallel calling).

Outputs:
  evaluation/ismb2027/exp2_stressgrid_full540.json
  evaluation/ismb2027/exp2_stressgrid_9cell_summary.tsv
  evaluation/ismb2027/exp2_ckpts/<sample_id>.json  (540 resumable checkpoints)
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import gzip
import json
import os
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.bam_inspect import inspect_bam_locus
from src.auditor.probes import (
    build_variant_probe,
    evaluate_probe_homology_guard,
    left_normalize,
    load_reference_search_segments,
    scan_fastq_probes,
)
from src.auditor.provenance import build_run_manifest, strict_aggregate_checkpoints
from src.auditor.scoring import compute_support_detection_table, decompose_prethreshold_af_qual
from src.auditor.vcf_parse import PROFILES, load_vcf_calls
from src.benchmarks.fast_align import fast_align_chunk_multiplexed

pysam.set_verbosity(0)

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

SHM_E2 = Path("/dev/shm/somatic_audit_e2_tmp") if Path("/dev/shm").is_dir() else Path(tempfile.gettempdir()) / "somatic_audit_e2_tmp"
SHM_E2.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(SHM_E2)

ENV_BIO = {**os.environ, "TMPDIR": str(SHM_E2), "PATH": f"{BIO_BIN}:{os.environ.get('PATH', '')}"}
ENV_CALLER = {**os.environ, "TMPDIR": str(SHM_E2), "PATH": f"{CALLER_BIN}:{BIO_BIN}:{os.environ.get('PATH', '')}"}

REF_FULL = ROOT / "data/v3_pilot/ref/hg38.fa"
REF_MMI = ROOT / "data/v3_pilot/ref/hg38_sr.mmi"
IM5_BED = ROOT / "data/v3_release/beds/IM5_compact_grch38.bed"
FQ_DIR = ROOT / "data/v3_release/fastq/stress_grid"
OUT_DIR = ROOT / "evaluation/ismb2027"
CKPT_DIR = OUT_DIR / "exp2_ckpts"
VCF_ARCHIVE = ROOT / "data/ismb2027_e2_raw_vcfs"


def _gzip_file(src: Path, dst_gz: Path) -> None:
    with src.open("rb") as fi, gzip.open(dst_gz, "wb", compresslevel=3) as fo:
        shutil.copyfileobj(fi, fo, length=1 << 20)
    src.unlink(missing_ok=True)


def _cluster_boot_60(per_tpl_num: np.ndarray, per_tpl_den: np.ndarray, n_boot: int = 10000, seed: int = 20270114) -> tuple[float, float, float]:
    """Ratio-of-sums 60-template cluster bootstrap returning (point, ci95_lo, ci95_hi)."""
    tot_d = float(per_tpl_den.sum())
    pt = float(per_tpl_num.sum() / tot_d) if tot_d > 0 else 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(per_tpl_num), size=(n_boot, len(per_tpl_num)))
    bn = per_tpl_num[idx].sum(axis=1)
    bd = per_tpl_den[idx].sum(axis=1)
    ratios = np.where(bd > 0, bn / np.maximum(1.0, bd), np.nan)
    lo, hi = float(np.nanpercentile(ratios, 2.5)), float(np.nanpercentile(ratios, 97.5))
    return round(pt, 5), round(lo, 5), round(hi, 5)


def _summarize_mc3_grid() -> dict[str, Any]:
    mc3 = pd.read_csv(ROOT / "evaluation/nargab_rev2/mc3_freebayes_grid_results.tsv", sep="\t")
    sub = mc3[(mc3["subgrid"] == "primary_vaf_depth_mode_ploidy") & (mc3["config_id"].isin(["pc_p2", "pc_p10", "pc_p20", "default_p2", "pd_p2"]))]
    table = {}
    for (cfg, vaf), g in sub.groupby(["config_id", "target_vaf"]):
        k = f"{cfg}_vaf{int(round(vaf*100)):02d}"
        table[k] = {}
        for dep, gd in g.groupby("target_depth"):
            n = int(len(gd))
            table[k][f"d{int(dep)}"] = {
                "n": n,
                "emitted": int(gd["emitted_candidate"].sum()),
                "qual_0p0101_af4": int(((gd["qual"].fillna(-1) >= 0.0101) & (gd["vcf_af"] >= 0.04)).sum()),
                "qual_20_af4": int(((gd["qual"].fillna(-1) >= 20.0) & (gd["vcf_af"] >= 0.04)).sum()),
                "qual_30_af4": int(((gd["qual"].fillna(-1) >= 30.0) & (gd["vcf_af"] >= 0.04)).sum()),
                "ao5_af4": int(((gd["vcf_ao"] >= 5) & (gd["vcf_af"] >= 0.04)).sum()),
            }
    return table


def main() -> int:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    VCF_ARCHIVE.mkdir(parents=True, exist_ok=True)

    run_id = "ISMB2027_E2_STRESSGRID_FULL540_V1"
    cfg = {
        "experiment": "E2_stressgrid_full540",
        "probe_mode": "guarded_competitive",
        "search_scope": "panel_padded",
        "flank_bp": 12,
        "max_flank_mm": 2,
        "min_highconf_mapq": 20,
        "min_highconf_baseq": 20,
        "lofreq_ops": {"OP_A": [20.0, 0.04], "OP_B": [15.0, 0.02]},
        "freebayes_ops": {"QUAL_A": [0.0101, 0.04, 0], "QUAL_20": [20.0, 0.04, 0], "QUAL_30": [30.0, 0.04, 0], "AO5_AF4": [0.0, 0.04, 5], "AO6_AF2": [0.0, 0.02, 6]},
        "archive_prethreshold_vcfs": True,
    }
    manifest = build_run_manifest(
        run_id=run_id,
        execution_mode="fresh_extraction",
        config=cfg,
        inputs={"ref_full": REF_FULL, "im5_bed": IM5_BED, "manifest": ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv"},
    )
    cfg_digest = manifest["config_digest"]

    man_df = pd.read_csv(ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv", sep="\t")
    sg_df = man_df[man_df["sequencing_sample_id"].str.startswith("Grid_")].copy()
    sg_df["purity_f"] = sg_df["purity"].astype(float)
    sg_df["depth_i"] = sg_df["target_depth"].astype(float).astype(int)
    assert len(sg_df) == 540, f"Expected 540 StressGrid rows, got {len(sg_df)}"
    assert sg_df["source_record_id"].nunique() == 60
    assert sg_df["seed"].nunique() == 540

    # Pre-build normalized truth items & probes for all 60 templates once (740 total truth variants)
    vars_df = pd.read_csv(ROOT / "data/v3_release/tabular/v3_truth_variants_grch38.tsv", sep="\t")
    tpl_ids = sorted(sg_df["source_record_id"].unique())
    fa_init = pysam.FastaFile(str(REF_FULL))
    truth_by_tpl: dict[str, list[dict[str, Any]]] = {tid: [] for tid in tpl_ids}
    probes_by_tpl: dict[str, list[dict[str, Any]]] = {tid: [] for tid in tpl_ids}
    all_unique_probes: list[dict[str, Any]] = []

    sub_vars = vars_df[vars_df["SAMPLE_ID"].isin(set(tpl_ids))]
    assert len(sub_vars) == 740, f"Expected 740 truth variants across 60 templates, got {len(sub_vars)}"
    for idx, r in sub_vars.reset_index(drop=True).iterrows():
        tid = str(r["SAMPLE_ID"])
        c, p, rn, an = left_normalize(fa_init, str(r["chrom_hg38"]), int(r["pos_hg38"]), str(r["ref_hg38"]), str(r["alt_hg38"]))
        eid = f"SG_{tid}_V{idx+1:03d}_{c}_{p}_{rn}_{an}"
        item = {
            "event_id": eid,
            "template_id": tid,
            "chrom": c,
            "pos": p,
            "ref": rn,
            "alt": an,
            "gene": str(r["Hugo_Symbol"]),
            "fine_class": str(r["fine_class"]),
            "repeat_ctx": bool(r["repeat_or_homopolymer"]),
            "is_mnv": (len(rn) == len(an) and len(rn) > 1),
        }
        pr = build_variant_probe(
            fa_init, event_id=eid, chrom=c, pos1=p, ref=rn, alt=an, flank=12, repeat_ctx=item["repeat_ctx"]
        )
        truth_by_tpl[tid].append(item)
        probes_by_tpl[tid].append(pr)
        all_unique_probes.append(pr)

    print(f"[E2] Running Reference Homology Guard once across all {len(all_unique_probes)} unique StressGrid variants...", flush=True)
    segs = load_reference_search_segments(fa_init, search_scope="panel_padded", panel_bed=IM5_BED, pad_bp=150, probes=all_unique_probes)
    guard_all = evaluate_probe_homology_guard(all_unique_probes, segs, search_scope="panel_padded", max_flank_mm=2)
    fa_init.close()
    guard_counts = {k: sum(1 for v in guard_all.values() if v["guard_decision"] == k) for k in ("accept_competitive_fuzzy", "reject_fuzzy_keep_exact", "reject_all_fastq_probe")}
    print(f"[E2] Homology guard summary (740 variants): {guard_counts}", flush=True)

    # Process in 9 chunks of 60 samples (one purity x depth cell per chunk)
    cells_order = [(p, d) for p in (0.10, 0.25, 0.60) for d in (30, 80, 180)]
    expected_sids: list[str] = []

    for pur, dep in cells_order:
        cell_tag = f"p{int(round(pur*100)):02d}_d{dep:03d}"
        c_df = sg_df[(sg_df["purity_f"] == pur) & (sg_df["depth_i"] == dep)].sort_values("sequencing_sample_id")
        assert len(c_df) == 60
        cell_sids = list(c_df["sequencing_sample_id"])
        expected_sids.extend(cell_sids)

        # Check which samples in this 60-sample chunk still need execution
        todo_rows = []
        for _, mrow in c_df.iterrows():
            sid = str(mrow["sequencing_sample_id"])
            cp = CKPT_DIR / f"{sid}.json"
            done = False
            if cp.exists():
                try:
                    d_old = json.loads(cp.read_text(encoding="utf-8"))
                    if d_old.get("status") == "complete" and d_old.get("config_digest") == cfg_digest:
                        done = True
                except Exception:
                    done = False
            if not done:
                todo_rows.append(mrow)

        if not todo_rows:
            print(f"[E2 SKIP] Cell {cell_tag}: all 60 samples already complete", flush=True)
            continue

        c_t0 = time.perf_counter()
        shm_bams = SHM_E2 / f"bams_{cell_tag}"
        if shm_bams.exists():
            shutil.rmtree(shm_bams)
        shm_bams.mkdir(parents=True, exist_ok=True)

        mux_tasks = [
            {
                "sample_id": str(r["sequencing_sample_id"]),
                "r1_path": str(FQ_DIR / f"{r['sequencing_sample_id']}.R1.fastq.gz"),
                "r2_path": str(FQ_DIR / f"{r['sequencing_sample_id']}.R2.fastq.gz"),
            }
            for r in todo_rows
        ]
        print(f"[E2 CELL {cell_tag}] Multiplexed minimap2 aligning {len(todo_rows)} samples in /dev/shm...", flush=True)
        aln_sec = round(
            fast_align_chunk_multiplexed(mux_tasks, shm_bams, aligner="minimap2", ref_target=REF_MMI, threads=10, sort_workers=8),
            2,
        )
        print(f"[E2 CELL {cell_tag}] Alignment done in {aln_sec}s; calling {len(todo_rows)} samples on 8 workers...", flush=True)

        def _worker(mrow: Any) -> str:
            sid = str(mrow["sequencing_sample_id"])
            tid = str(mrow["source_record_id"])
            seed = int(mrow["seed"])
            r1 = FQ_DIR / f"{sid}.R1.fastq.gz"
            r2 = FQ_DIR / f"{sid}.R2.fastq.gz"
            bam_p = shm_bams / f"{sid}.bam"
            t_items = truth_by_tpl[tid]
            p_list = probes_by_tpl[tid]

            w_t0 = time.perf_counter()
            fa_w = pysam.FastaFile(str(REF_FULL))

            # 1. Layer 3a (only if template has truth variants; 6 zero-mut templates have 0 probes)
            fq_res: dict[str, dict[str, Any]] = {}
            if p_list:
                sub_g = {p["event_id"]: guard_all[p["event_id"]] for p in p_list}
                fq_res = scan_fastq_probes([r1, r2], p_list, probe_mode="guarded_competitive", max_flank_mm=2, guard_map=sub_g)

            # 2. Layer 3b high-confidence BAM inspection
            bam_res: dict[str, dict[str, Any]] = {}
            if t_items:
                with pysam.AlignmentFile(str(bam_p), "rb") as bf:
                    for ti in t_items:
                        bam_res[ti["event_id"]] = inspect_bam_locus(
                            bf, fa_w, ti["chrom"], ti["pos"], ti["ref"], ti["alt"], min_highconf_mapq=20, min_highconf_baseq=20
                        )

            # 3. Pre-threshold LoFreq VCF -> archive .vcf.gz
            iq_bam = shm_bams / f"{sid}.iq.bam"
            lf_tmp = shm_bams / f"{sid}.lofreq.raw.vcf"
            subprocess.run(
                [str(CALLER_BIN / "lofreq"), "indelqual", "--uniform", "35", "-o", str(iq_bam), str(bam_p)],
                check=True, stderr=subprocess.DEVNULL, env=ENV_CALLER,
            )
            subprocess.run([str(BIO_BIN / "samtools"), "index", str(iq_bam)], check=True, env=ENV_BIO)
            subprocess.run(
                [str(CALLER_BIN / "lofreq"), "call", "-B", "-f", str(REF_FULL), "-l", str(IM5_BED), "--call-indels", "-o", str(lf_tmp), str(iq_bam)],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=ENV_CALLER,
            )
            iq_bam.unlink(missing_ok=True)
            Path(str(iq_bam) + ".bai").unlink(missing_ok=True)

            # 4. Pre-threshold FreeBayes VCF -> archive .vcf.gz
            fb_tmp = shm_bams / f"{sid}.freebayes.raw.vcf"
            with fb_tmp.open("w", encoding="utf-8") as fbo:
                subprocess.run(
                    [
                        str(BIO_BIN / "freebayes"),
                        "-f", str(REF_FULL),
                        "-t", str(IM5_BED),
                        "--pooled-continuous",
                        "--use-best-n-alleles", "4",
                        "--max-complex-gap", "4",
                        "-F", "0.01", "-C", "2", "-q", "20", "-m", "1",
                        str(bam_p),
                    ],
                    check=True, stdout=fbo, stderr=subprocess.DEVNULL, env=ENV_BIO,
                )

            # Remove /dev/shm BAM immediately to keep RAM usage minimal
            bam_p.unlink(missing_ok=True)
            Path(str(bam_p) + ".bai").unlink(missing_ok=True)

            # Parse pre-threshold VCFs through unified vcf_parse
            lf_raw, lf_opa_ex, lf_opa_at, _ = load_vcf_calls(lf_tmp, fa_w, PROFILES["lofreq_op_a"])
            _, lf_opb_ex, lf_opb_at, _ = load_vcf_calls(lf_tmp, fa_w, PROFILES["lofreq_op_b"])

            fb_raw, fb_qa_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_qual_a"])
            _, fb_q20_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_qual_20"])
            _, fb_q30_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_qual_30"])
            _, fb_ao5_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_ao5_af4"])
            _, fb_ao6_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_ao6_af2"])
            fa_w.close()

            # Compress and archive both raw VCFs cleanly on disk
            cell_arch = VCF_ARCHIVE / cell_tag
            cell_arch.mkdir(exist_ok=True)
            _gzip_file(lf_tmp, cell_arch / f"{sid}.lofreq.raw.vcf.gz")
            _gzip_file(fb_tmp, cell_arch / f"{sid}.freebayes.raw.vcf.gz")

            # Score zero-mut FP counts cleanly + per-truth-event records
            truth_keys = {(ti["chrom"], ti["pos"], ti["ref"], ti["alt"]) for ti in t_items}
            ev_rows = []
            for ti in t_items:
                eid = ti["event_id"]
                k = (ti["chrom"], ti["pos"], ti["ref"], ti["alt"])
                fq_d = fq_res[eid]
                bm_d = bam_res[eid]
                lfc = lf_raw.get(k)
                fbc = fb_raw.get(k)

                # Atomised MNV constituent check for LoFreq
                lf_opa_atom_ok = k in lf_opa_ex
                lf_opb_atom_ok = k in lf_opb_ex
                if ti["is_mnv"]:
                    comps = [
                        (ti["chrom"], ti["pos"] + off, rb, ab)
                        for off, (rb, ab) in enumerate(zip(ti["ref"], ti["alt"]))
                        if rb != ab
                    ]
                    if comps and all(ck in lf_opa_at for ck in comps):
                        lf_opa_atom_ok = True
                    if comps and all(ck in lf_opb_at for ck in comps):
                        lf_opb_atom_ok = True

                ev_rows.append(
                    {
                        **ti,
                        "fastq_status": fq_d["fastq_status"],
                        "fastq_accepted_alt_fragments": fq_d["accepted_alt_fragments"],
                        "bam_ao_fragments": bm_d["bam_ao_fragments"],
                        "bam_ao_highconf_fragments": bm_d["bam_ao_highconf_fragments"],
                        "bam_dp_highconf_fragments": bm_d["bam_dp_highconf_fragments"],
                        "bam_mapq0_frac_effective": bm_d["bam_mapq0_frac_effective"],
                        "lf_emitted": lfc is not None,
                        "lf_qual": lfc["qual"] if lfc else None,
                        "lf_af": lfc["af"] if lfc else None,
                        "lf_op_a_exact": k in lf_opa_ex,
                        "lf_op_b_exact": k in lf_opb_ex,
                        "lf_op_a_atomised": lf_opa_atom_ok,
                        "lf_op_b_atomised": lf_opb_atom_ok,
                        "fb_emitted": fbc is not None,
                        "fb_qual": fbc["qual"] if fbc else None,
                        "fb_ao": fbc["ao"] if fbc else None,
                        "fb_af": fbc["af"] if fbc else None,
                        "fb_qual_a_exact": k in fb_qa_ex,
                        "fb_qual_20_exact": k in fb_q20_ex,
                        "fb_qual_30_exact": k in fb_q30_ex,
                        "fb_ao5_af4_exact": k in fb_ao5_ex,
                        "fb_ao6_af2_exact": k in fb_ao6_ex,
                    }
                )

            ckpt_payload = {
                "status": "complete",
                "run_id": run_id,
                "config_digest": cfg_digest,
                "sample_id": sid,
                "template_id": tid,
                "cell_tag": cell_tag,
                "purity": pur,
                "target_depth": dep,
                "seed": seed,
                "n_truth": len(t_items),
                "is_zero_mut_ctrl": len(t_items) == 0,
                "negctrl_fp_counts": {
                    "lf_op_a": len(lf_opa_ex - truth_keys),
                    "lf_op_b": len(lf_opb_ex - truth_keys),
                    "fb_qual_a": len(fb_qa_ex - truth_keys),
                    "fb_qual_20": len(fb_q20_ex - truth_keys),
                    "fb_ao5_af4": len(fb_ao5_ex - truth_keys),
                    "fb_ao6_af2": len(fb_ao6_ex - truth_keys),
                } if len(t_items) == 0 else None,
                "wall_seconds": round(time.perf_counter() - w_t0, 2),
                "events": ev_rows,
            }
            cp = CKPT_DIR / f"{sid}.json"
            tmp_cp = cp.with_suffix(".tmp")
            tmp_cp.write_text(json.dumps(ckpt_payload), encoding="utf-8")
            tmp_cp.replace(cp)
            return sid

        with cf.ThreadPoolExecutor(max_workers=8) as ex:
            list(ex.map(_worker, todo_rows))

        shutil.rmtree(shm_bams, ignore_errors=True)
        print(f"[E2 CELL {cell_tag} DONE] total={round(time.perf_counter()-c_t0, 1)}s (aln={aln_sec}s)", flush=True)

    # Strict fail-loud aggregation across all 540 samples!
    all_ckpts = strict_aggregate_checkpoints(expected_sids, CKPT_DIR, required_config_digest=cfg_digest)
    assert len(all_ckpts) == 540

    by_cell: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for c in all_ckpts:
        by_cell[c["cell_tag"]].append(c)

    cell_summaries: dict[str, Any] = {}
    tsv_rows: list[dict[str, Any]] = []

    for pur, dep in cells_order:
        cell_tag = f"p{int(round(pur*100)):02d}_d{dep:03d}"
        c_ckpts = sorted(by_cell[cell_tag], key=lambda x: x["template_id"])
        assert len(c_ckpts) == 60
        cell_events = [e for c in c_ckpts for e in c["events"]]
        assert len(cell_events) == 740, f"Cell {cell_tag} expected 740 events, got {len(cell_events)}"

        # 5-state pre-threshold LoFreq AF x QUAL decomposition
        lf_cands = [({"qual": e["lf_qual"], "af": e["lf_af"]} if e["lf_emitted"] else None) for e in cell_events]
        afq_opa = decompose_prethreshold_af_qual(lf_cands, min_qual=20.0, min_af=0.04)
        afq_opb = decompose_prethreshold_af_qual(lf_cands, min_qual=15.0, min_af=0.02)

        # 4-cell Support x Detection tables across both FASTQ guarded_competitive and BAM highconf
        det_fields = [
            "lf_op_a_exact",
            "lf_op_b_exact",
            "lf_op_a_atomised",
            "lf_op_b_atomised",
            "fb_qual_a_exact",
            "fb_qual_20_exact",
            "fb_qual_30_exact",
            "fb_ao5_af4_exact",
            "fb_ao6_af2_exact",
        ]
        # Fixed common evaluable event set (events accepted by Layer 3a guarded_competitive)
        common_evaluable_ids = {
            e["event_id"]
            for e in cell_events
            if e["fastq_status"] in ("evaluated_accepted", "evaluated_exact_only_fuzzy_rejected")
            and e["fastq_accepted_alt_fragments"] is not None
        }

        fq_tables = {
            dfld: compute_support_detection_table(
                cell_events, support_field="fastq_accepted_alt_fragments", status_field="fastq_status", detected_field=dfld
            )
            for dfld in det_fields
        }
        bam_tables = {
            dfld: compute_support_detection_table(
                cell_events, support_field="bam_ao_highconf_fragments", status_field=None, detected_field=dfld
            )
            for dfld in det_fields
        }
        bam_common_tables = {
            dfld: compute_support_detection_table(
                cell_events,
                support_field="bam_ao_highconf_fragments",
                status_field=None,
                detected_field=dfld,
                common_event_ids=common_evaluable_ids,
            )
            for dfld in ("lf_op_a_exact", "fb_qual_a_exact", "fb_qual_20_exact", "fb_ao5_af4_exact")
        }

        # 60-template cluster-paired bootstrap CIs (B=10,000)
        tpl_n_all = np.array([len(c["events"]) for c in c_ckpts], dtype=float)
        tpl_fq_eval = np.array([sum(1 for e in c["events"] if e["fastq_accepted_alt_fragments"] is not None) for c in c_ckpts], dtype=float)
        tpl_fq_sup = np.array([sum(1 for e in c["events"] if (e["fastq_accepted_alt_fragments"] or -1) >= 2) for c in c_ckpts], dtype=float)
        tpl_bam_sup = np.array([sum(1 for e in c["events"] if e["bam_ao_highconf_fragments"] >= 2) for c in c_ckpts], dtype=float)

        boot_cis: dict[str, Any] = {
            "fq_support_rate_all": _cluster_boot_60(tpl_fq_sup, tpl_n_all),
            "fq_support_rate_evaluable": _cluster_boot_60(tpl_fq_sup, tpl_fq_eval),
            "bam_hc_support_rate_all": _cluster_boot_60(tpl_bam_sup, tpl_n_all),
        }
        for dfld in ("lf_op_a_exact", "lf_op_b_exact", "fb_qual_a_exact", "fb_qual_20_exact", "fb_ao5_af4_exact"):
            t_det = np.array([sum(1 for e in c["events"] if e[dfld]) for c in c_ckpts], dtype=float)
            t_s1d1_fq = np.array([sum(1 for e in c["events"] if (e["fastq_accepted_alt_fragments"] or -1) >= 2 and e[dfld]) for c in c_ckpts], dtype=float)
            t_s1d1_bam = np.array([sum(1 for e in c["events"] if e["bam_ao_highconf_fragments"] >= 2 and e[dfld]) for c in c_ckpts], dtype=float)
            boot_cis[f"{dfld}_overall"] = _cluster_boot_60(t_det, tpl_n_all)
            boot_cis[f"{dfld}_cond_fq"] = _cluster_boot_60(t_s1d1_fq, tpl_fq_sup)
            boot_cis[f"{dfld}_cond_bam_hc"] = _cluster_boot_60(t_s1d1_bam, tpl_bam_sup)

        # Negative control FP totals across the 6 zero-mut templates in this cell
        z_ckpts = [c for c in c_ckpts if c["is_zero_mut_ctrl"]]
        neg_fps = {
            k: sum(int(c["negctrl_fp_counts"][k]) for c in z_ckpts)
            for k in ("lf_op_a", "lf_op_b", "fb_qual_a", "fb_qual_20", "fb_ao5_af4", "fb_ao6_af2")
        }

        cell_summaries[cell_tag] = {
            "purity": pur,
            "depth": dep,
            "n_templates": 60,
            "n_truth_events": 740,
            "n_common_evaluable": len(common_evaluable_ids),
            "lofreq_af_qual_5state_op_a": afq_opa,
            "lofreq_af_qual_5state_op_b": afq_opb,
            "fastq_support_tables": fq_tables,
            "bam_highconf_support_tables": bam_tables,
            "bam_common_evaluable_tables": bam_common_tables,
            "cluster_bootstrap_60tpl_ci95": boot_cis,
            "zero_mut_6_templates_fp_totals": neg_fps,
        }

        tsv_rows.append(
            {
                "cell_tag": cell_tag,
                "purity": pur,
                "depth": dep,
                "n_truth": 740,
                "n_fq_evaluable": fq_tables["lf_op_a_exact"]["n_evaluable"],
                "fq_support_pct_all": round(100 * fq_tables["lf_op_a_exact"]["rates"]["support_rate_of_all_truth"], 2),
                "bam_hc_support_pct_all": round(100 * bam_tables["lf_op_a_exact"]["rates"]["support_rate_of_all_truth"], 2),
                "lf_op_a_pct": round(100 * fq_tables["lf_op_a_exact"]["rates"]["overall_recall_all_truth"], 2),
                "lf_op_b_pct": round(100 * fq_tables["lf_op_b_exact"]["rates"]["overall_recall_all_truth"], 2),
                "lf_op_a_cond_fq_pct": round(100 * fq_tables["lf_op_a_exact"]["rates"]["conditional_recall_given_support"], 2),
                "lf_op_a_fail_af_only": afq_opa["counts"]["fail_af_only"],
                "lf_op_a_fail_qual_only": afq_opa["counts"]["fail_qual_only"],
                "lf_op_a_not_emitted": afq_opa["counts"]["candidate_not_emitted"],
                "fb_qual_a_pct": round(100 * fq_tables["fb_qual_a_exact"]["rates"]["overall_recall_all_truth"], 2),
                "fb_qual_20_pct": round(100 * fq_tables["fb_qual_20_exact"]["rates"]["overall_recall_all_truth"], 2),
                "fb_qual_30_pct": round(100 * fq_tables["fb_qual_30_exact"]["rates"]["overall_recall_all_truth"], 2),
                "fb_ao5_af4_pct": round(100 * fq_tables["fb_ao5_af4_exact"]["rates"]["overall_recall_all_truth"], 2),
                "fb_qual_a_cond_fq_pct": round(100 * fq_tables["fb_qual_a_exact"]["rates"]["conditional_recall_given_support"], 2),
                "fb_ao5_cond_fq_pct": round(100 * fq_tables["fb_ao5_af4_exact"]["rates"]["conditional_recall_given_support"], 2),
            }
        )

    with (OUT_DIR / "exp2_stressgrid_9cell_summary.tsv").open("w", encoding="utf-8", newline="") as tfh:
        w = csv.DictWriter(tfh, fieldnames=list(tsv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    peak_mb = round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024.0, 2)
    final = {
        "run_manifest": manifest,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "peak_child_rss_mb": peak_mb,
        "n_samples_verified": len(all_ckpts),
        "homology_guard_740_summary": guard_counts,
        "cells": cell_summaries,
        "mc3_freebayes_mechanism_grid": _summarize_mc3_grid(),
    }
    (OUT_DIR / "exp2_stressgrid_full540.json").write_text(json.dumps(final, indent=2), encoding="utf-8")
    shutil.rmtree(SHM_E2, ignore_errors=True)
    print(f"[E2 COMPLETE] 540/540 samples verified in {final['elapsed_seconds']}s | Peak RSS={peak_mb} MB", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
