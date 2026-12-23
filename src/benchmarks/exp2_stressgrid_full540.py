#!/usr/bin/env python3
"""E2 Benchmark: 540-Run StressGrid Pre-Threshold Audit, Same-Condition Ploidy Intervention,
and Self-Contained 99-Observation MNV Representation Audit.

Processes 60 MSK-IMPACT synthetic templates across 9 purity x depth cells
({10%, 25%, 60%} x {30x, 80x, 180x}; 540 distinct-seed runs; 740 truth short variants
and 6 zero-mutation templates per cell), archiving all 1,080 pre-threshold LoFreq & FreeBayes
VCFs and computing:
  - Exact 9-cell integer conservation & 60-template cluster-bootstrap 95% CIs
  - Orthogonal 2x2 LoFreq QUAL x AF sweep on identical p10_d180 archived candidates
  - FreeBayes QUAL stratification at AF >= 4% across all 540 runs
  - Same-condition FreeBayes ploidy intervention (--ploidy 2, 10, 20) on E2 25%-purity
    samples across 30x, 80x, and 180x under identical QUAL_A, QUAL>=20, and AO5/AF4 cutoffs
  - Self-contained 99-observation MNV audit (11 unique MNVs x 9 cells) from archived E2 VCFs

Outputs:
  evaluation/ledgers/e2_stressgrid_summary.json
  evaluation/ledgers/e2_p10_d180_2x2_grid.tsv
  evaluation/ledgers/e2_ploidy_intervention.tsv
  evaluation/ledgers/e2_mnv_99obs_ledger.tsv
"""
from __future__ import annotations

import argparse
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
from src.auditor.provenance import build_run_manifest
from src.auditor.scoring import compute_support_detection_table, decompose_prethreshold_af_qual
from src.auditor.vcf_parse import PROFILES, atomize_variant, load_vcf_calls
from src.benchmarks.fast_align import fast_align_chunk_multiplexed

pysam.set_verbosity(0)


def _resolve_dir(env_key: str, probe_exe: str) -> Path | None:
    val = os.environ.get(env_key)
    if val:
        return Path(val)
    found = shutil.which(probe_exe)
    return Path(found).parent if found else None


BIO_BIN = _resolve_dir("SOMATIC_AUDIT_BIO_BIN", "samtools")
CALLER_BIN = _resolve_dir("SOMATIC_AUDIT_CALLER_BIN", "lofreq")

SHM_E2 = Path("/dev/shm/somatic_audit_e2_tmp") if Path("/dev/shm").is_dir() else Path(tempfile.gettempdir()) / "somatic_audit_e2_tmp"
SHM_E2.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(SHM_E2)

DATA_V3 = Path(os.environ.get("SOMATIC_AUDIT_V3_DIR", str(ROOT / "data/v3_release")))
REF_FULL = Path(os.environ.get("SOMATIC_AUDIT_REF_FULL", str(ROOT / "data/ref/hg38.fa")))
REF_MMI = Path(os.environ.get("SOMATIC_AUDIT_REF_MMI", str(ROOT / "data/ref/hg38_sr.mmi")))
IM5_BED = DATA_V3 / "beds/IM5_compact_grch38.bed"
FQ_DIR = DATA_V3 / "fastq/stress_grid"
VCF_ARCHIVE = Path(os.environ.get("SOMATIC_AUDIT_E2_VCFS", str(ROOT / "data/ismb2027_e2_raw_vcfs")))
CKPT_DIR = Path(os.environ.get("SOMATIC_AUDIT_E2_CKPTS", str(ROOT / "evaluation/ismb2027/exp2_ckpts")))
OUT_DIR = ROOT / "evaluation/ledgers"


def _require_bin(bin_dir: Path | None, exe: str, env_key: str) -> Path:
    if bin_dir is not None and (bin_dir / exe).exists():
        return bin_dir / exe
    found = shutil.which(exe)
    if found:
        return Path(found)
    raise FileNotFoundError(f"Required executable '{exe}' not found on PATH; install it or set {env_key}.")


def _env_with(bin_dir: Path | None) -> dict[str, str]:
    parts = [str(p) for p in (bin_dir, BIO_BIN) if p is not None]
    parts.append(os.environ.get("PATH", ""))
    return {**os.environ, "TMPDIR": str(SHM_E2), "LC_ALL": "C", "PATH": ":".join(parts)}


def _gzip_file(src: Path, dst_gz: Path) -> None:
    with src.open("rb") as fi, gzip.open(dst_gz, "wb", compresslevel=3) as fo:
        shutil.copyfileobj(fi, fo, length=1 << 20)
    src.unlink(missing_ok=True)


def _cluster_boot_60(
    per_tpl_num: np.ndarray, per_tpl_den: np.ndarray, n_boot: int = 10000, seed: int = 20270114
) -> tuple[float, float, float]:
    tot_d = float(per_tpl_den.sum())
    pt = float(per_tpl_num.sum() / tot_d) if tot_d > 0 else 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(per_tpl_num), size=(n_boot, len(per_tpl_num)))
    bn = per_tpl_num[idx].sum(axis=1)
    bd = per_tpl_den[idx].sum(axis=1)
    ratios = np.where(bd > 0, bn / np.maximum(1.0, bd), np.nan)
    lo, hi = float(np.nanpercentile(ratios, 2.5)), float(np.nanpercentile(ratios, 97.5))
    return round(pt, 5), round(lo, 5), round(hi, 5)


def _cluster_boot_diff_60(
    num_a: np.ndarray, num_b: np.ndarray, den: np.ndarray, n_boot: int = 10000, seed: int = 20270114
) -> dict[str, Any]:
    tot_d = float(den.sum())
    pt_pp = 100.0 * float((num_a - num_b).sum()) / tot_d if tot_d > 0 else 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(den), size=(n_boot, len(den)))
    boot_pp = 100.0 * (num_a[idx] - num_b[idx]).sum(axis=1) / np.maximum(1.0, den[idx].sum(axis=1))
    lo, hi = np.percentile(boot_pp, [2.5, 97.5])
    return {"diff_pp": round(pt_pp, 2), "ci95_pp": [round(float(lo), 2), round(float(hi), 2)]}


def _call_freebayes_ploidy_worker(args: tuple[str, Path, int, Path]) -> tuple[str, int, Path]:
    sid, bam_p, ploidy, out_vcf = args
    fb_exe = _require_bin(BIO_BIN, "freebayes", "SOMATIC_AUDIT_BIO_BIN")
    env = _env_with(BIO_BIN)
    cmd = [
        str(fb_exe),
        "-f", str(REF_FULL),
        "-t", str(IM5_BED),
        "--pooled-continuous",
        "--ploidy", str(ploidy),
        "--use-best-n-alleles", "4",
        "-F", "0.01",
        "-C", "2",
        str(bam_p),
    ]
    with out_vcf.open("wb") as fh:
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.DEVNULL, env=env)
    return sid, ploidy, out_vcf


def _single_pass_multiplex_align(
    sel_ckpts: list[dict[str, Any]],
    bam_dir: Path,
    work_p: Path,
    threads: int = 10,
) -> None:
    """Align all selected FASTQ pairs in ONE minimap2 invocation (loads .mmi index once)."""
    mm2_exe = _require_bin(BIO_BIN, "minimap2", "SOMATIC_AUDIT_BIO_BIN")
    sam_exe = _require_bin(BIO_BIN, "samtools", "SOMATIC_AUDIT_BIO_BIN")
    env = _env_with(BIO_BIN)

    mux_r1 = work_p / "mux.R1.fastq"
    mux_r2 = work_p / "mux.R2.fastq"
    sids = [c["sample_id"] for c in sel_ckpts]
    with mux_r1.open("wb") as o1, mux_r2.open("wb") as o2:
        for sid in sids:
            prefix = f"@{sid}|".encode("ascii")
            for src, dst in ((FQ_DIR / f"{sid}.R1.fastq.gz", o1), (FQ_DIR / f"{sid}.R2.fastq.gz", o2)):
                with gzip.open(src, "rb") as fi:
                    while True:
                        h = fi.readline()
                        if not h:
                            break
                        s = fi.readline()
                        p = fi.readline()
                        q = fi.readline()
                        dst.write(prefix + h[1:])
                        dst.write(s)
                        dst.write(p)
                        dst.write(q)

    # Stream minimap2 output directly into per-sample compressed unsorted BAMs (tiny disk footprint)
    ubam_dir = work_p / "ubams"
    ubam_dir.mkdir(exist_ok=True)
    header_lines: list[bytes] = []
    sam_procs: dict[str, subprocess.Popen[bytes]] = {}
    p_mm2 = subprocess.Popen(
        [str(mm2_exe), "-ax", "sr", "-Y", "-t", str(threads), str(REF_MMI), str(mux_r1), str(mux_r2)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        env=env,
    )
    assert p_mm2.stdout is not None
    try:
        for line in p_mm2.stdout:
            if line.startswith(b"@"):
                header_lines.append(line)
                continue
            if not sam_procs:
                hdr_blob = b"".join(header_lines)
                for sid in sids:
                    up = ubam_dir / f"{sid}.ubam"
                    sp = subprocess.Popen(
                        [str(sam_exe), "view", "-b", "-1", "-o", str(up), "-"],
                        stdin=subprocess.PIPE,
                        stderr=subprocess.DEVNULL,
                        env=env,
                    )
                    assert sp.stdin is not None
                    sp.stdin.write(hdr_blob)
                    sam_procs[sid] = sp
            bar_i = line.find(b"|")
            sid = line[:bar_i].decode("ascii")
            sp = sam_procs[sid]
            assert sp.stdin is not None
            sp.stdin.write(line[bar_i + 1 :])
    finally:
        p_mm2.stdout.close()
        for sp in sam_procs.values():
            if sp.stdin is not None:
                sp.stdin.close()
            sp.wait()
    rc = p_mm2.wait()
    if rc != 0:
        raise RuntimeError(f"Single-pass minimap2 failed with exit code {rc}")
    mux_r1.unlink(missing_ok=True)
    mux_r2.unlink(missing_ok=True)

    def _sort_idx(sid: str) -> None:
        up = ubam_dir / f"{sid}.ubam"
        bp = bam_dir / f"{sid}.bam"
        subprocess.run([str(sam_exe), "sort", "-l", "1", "-@", "1", "-o", str(bp), str(up)], check=True, env=env)
        subprocess.run([str(sam_exe), "index", str(bp)], check=True, env=env)
        up.unlink(missing_ok=True)

    with cf.ThreadPoolExecutor(max_workers=min(8, len(sids))) as ex:
        list(ex.map(_sort_idx, sids))


def _run_same_condition_ploidy_intervention(
    all_ckpts: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Direct same-condition FreeBayes ploidy intervention (--ploidy 2, 10, 20) on E2 25%-purity
    samples (v ~ 12.5%) across 30x, 80x, and 180x under identical QUAL_A, QUAL>=20, and AO5/AF4 cutoffs.
    """
    p25_180 = [c for c in all_ckpts if c["cell_tag"] == "p25_d180"]
    var_tpls = sorted(
        [c for c in p25_180 if not c["is_zero_mut_ctrl"]],
        key=lambda c: (-int(c["n_truth"]), c["template_id"]),
    )[:6]
    neg_tpls = sorted(
        [c for c in p25_180 if c["is_zero_mut_ctrl"]],
        key=lambda c: c["template_id"],
    )[:2]
    sel_tpl_ids = {c["template_id"] for c in var_tpls + neg_tpls}
    sel_ckpts = sorted(
        [c for c in all_ckpts if c["template_id"] in sel_tpl_ids and int(round(c["purity"] * 100)) == 25],
        key=lambda c: (c["target_depth"], c["sample_id"]),
    )
    assert len(sel_ckpts) == 24, f"Expected 24 E2 p25 samples (8 templates x 3 depths), got {len(sel_ckpts)}"

    work_p = Path(os.environ.get("SOMATIC_AUDIT_TMP", "/tmp")) / "somatic_audit_e2_ploidy"
    if work_p.exists():
        shutil.rmtree(work_p, ignore_errors=True)
    work_p.mkdir(parents=True, exist_ok=True)
    bam_dir = work_p / "bams"
    vcf_dir = work_p / "vcfs"
    bam_dir.mkdir(exist_ok=True)
    vcf_dir.mkdir(exist_ok=True)

    # Align all 24 E2 FASTQ pairs cleanly in ONE minimap2 index load (~25s total)
    _single_pass_multiplex_align(sel_ckpts, bam_dir, work_p, threads=10)

    # Run FreeBayes --ploidy {2, 10, 20} across all 24 BAMs in parallel (72 jobs)
    jobs = []
    for c in sel_ckpts:
        sid = c["sample_id"]
        bp = bam_dir / f"{sid}.bam"
        for ploidy in (2, 10, 20):
            jobs.append((sid, bp, ploidy, vcf_dir / f"{sid}.p{ploidy}.vcf"))

    with cf.ProcessPoolExecutor(max_workers=10) as ex:
        list(ex.map(_call_freebayes_ploidy_worker, jobs))

    fa = pysam.FastaFile(str(REF_FULL))
    rows: list[dict[str, Any]] = []
    by_dep: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for c in sel_ckpts:
        by_dep[int(c["target_depth"])].append(c)

    for ploidy in (2, 10, 20):
        for dep in (30, 80, 180):
            n_truth = 0
            n_not_emitted = 0
            n_qual_a = 0
            n_qual_20 = 0
            n_ao5_af4 = 0
            raw_quals: list[float] = []
            neg_fp_qa = neg_fp_q20 = neg_fp_ao5 = 0

            for c in by_dep[dep]:
                sid = c["sample_id"]
                vp = vcf_dir / f"{sid}.p{ploidy}.vcf"
                raw_m, _, _, _ = load_vcf_calls(vp, fa, PROFILES["freebayes_qual_a"])
                if c["is_zero_mut_ctrl"]:
                    for ent in raw_m.values():
                        q, af, ao = float(ent["qual"]), float(ent["af"]), int(ent["ao"])
                        if q >= 0.0101 and af >= 0.04:
                            neg_fp_qa += 1
                        if q >= 20.0 and af >= 0.04:
                            neg_fp_q20 += 1
                        if ao >= 5 and af >= 0.04:
                            neg_fp_ao5 += 1
                    continue

                for ev in c["events"]:
                    n_truth += 1
                    k = left_normalize(fa, ev["chrom"], int(ev["pos"]), ev["ref"], ev["alt"])
                    hit = raw_m.get(k)
                    if hit is None:
                        n_not_emitted += 1
                    else:
                        q, af, ao = float(hit["qual"]), float(hit["af"]), int(hit["ao"])
                        raw_quals.append(q)
                        if q >= 0.0101 and af >= 0.04:
                            n_qual_a += 1
                        if q >= 20.0 and af >= 0.04:
                            n_qual_20 += 1
                        if ao >= 5 and af >= 0.04:
                            n_ao5_af4 += 1

            med_q = round(float(np.median(raw_quals)), 2) if raw_quals else 0.0
            q75_q = round(float(np.percentile(raw_quals, 75)), 2) if raw_quals else 0.0
            rows.append(
                {
                    "ploidy": ploidy,
                    "purity_pct": 25,
                    "depth": dep,
                    "n_truth": n_truth,
                    "not_emitted": n_not_emitted,
                    "not_emitted_pct": round(100.0 * n_not_emitted / max(1, n_truth), 2),
                    "median_emitted_qual": med_q,
                    "q75_emitted_qual": q75_q,
                    "qual_a_tp": n_qual_a,
                    "qual_a_pct": round(100.0 * n_qual_a / max(1, n_truth), 2),
                    "qual_20_tp": n_qual_20,
                    "qual_20_pct": round(100.0 * n_qual_20 / max(1, n_truth), 2),
                    "ao5_af4_tp": n_ao5_af4,
                    "ao5_af4_pct": round(100.0 * n_ao5_af4 / max(1, n_truth), 2),
                    "neg2_fp_qual_a": neg_fp_qa,
                    "neg2_fp_qual_20": neg_fp_q20,
                    "neg2_fp_ao5_af4": neg_fp_ao5,
                }
            )
    fa.close()
    shutil.rmtree(work_p, ignore_errors=True)
    meta = {
        "n_variant_templates": len(var_tpls),
        "n_zero_mut_templates": len(neg_tpls),
        "template_ids_variant": [c["template_id"] for c in var_tpls],
        "template_ids_negctrl": [c["template_id"] for c in neg_tpls],
        "n_truth_per_depth": rows[0]["n_truth"],
        "rows": rows,
    }
    return rows, meta


def _audit_e2_99_mnvs(all_ckpts: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Audit all 11 unique MNVs x 9 purity-depth cells = 99 MNV observations directly from
    archived E2 LoFreq & FreeBayes pre-threshold VCFs (exact vs complete constituent recovery).
    """
    fa = pysam.FastaFile(str(REF_FULL))
    mnv_rows: list[dict[str, Any]] = []
    vcf_cache: dict[tuple[str, str], tuple[set[Any], set[Any]]] = {}

    def _load_sets(cell_tag: str, sid: str, caller: str, prof_name: str) -> tuple[set[Any], set[Any]]:
        ck = (sid, prof_name)
        if ck not in vcf_cache:
            suf = "lofreq.raw.vcf.gz" if caller == "lofreq" else "freebayes.raw.vcf.gz"
            vp = VCF_ARCHIVE / cell_tag / f"{sid}.{suf}"
            _, ex_s, at_s, _ = load_vcf_calls(vp, fa, PROFILES[prof_name])
            vcf_cache[ck] = (ex_s, at_s)
        return vcf_cache[ck]

    for c in sorted(all_ckpts, key=lambda x: (x["cell_tag"], x["sample_id"])):
        ct = c["cell_tag"]
        sid = c["sample_id"]
        for ev in c["events"]:
            if not ev.get("is_mnv"):
                continue
            k = left_normalize(fa, ev["chrom"], int(ev["pos"]), ev["ref"], ev["alt"])
            comps = atomize_variant(*k)
            lf_a_ex, lf_a_at = _load_sets(ct, sid, "lofreq", "lofreq_op_a")
            lf_b_ex, lf_b_at = _load_sets(ct, sid, "lofreq", "lofreq_op_b")
            fb_ex, fb_at = _load_sets(ct, sid, "freebayes", "freebayes_ao5_af4")

            def _status(ex_s: set[Any], at_s: set[Any]) -> str:
                if k in ex_s:
                    return "exact_mnv"
                hits = sum(1 for cp in comps if cp in at_s)
                if hits == len(comps):
                    return "complete_constituents"
                if hits > 0:
                    return "partial_constituents"
                return "unrecovered"

            mnv_rows.append(
                {
                    "cell_tag": ct,
                    "purity_pct": int(round(c["purity"] * 100)),
                    "depth": int(c["target_depth"]),
                    "sample_id": sid,
                    "template_id": c["template_id"],
                    "gene": ev["gene"],
                    "chrom": k[0],
                    "pos": k[1],
                    "ref": k[2],
                    "alt": k[3],
                    "n_constituents": len(comps),
                    "fq_supported": int((ev["fastq_accepted_alt_fragments"] or -1) >= 2),
                    "lf_op_a_status": _status(lf_a_ex, lf_a_at),
                    "lf_op_b_status": _status(lf_b_ex, lf_b_at),
                    "fb_ao5_af4_status": _status(fb_ex, fb_at),
                }
            )
    fa.close()

    df_m = pd.DataFrame(mnv_rows)
    by_cell = {}
    for ct, grp in df_m.groupby("cell_tag"):
        by_cell[ct] = {
            "n_mnvs": int(len(grp)),
            "lf_op_a_exact": int((grp["lf_op_a_status"] == "exact_mnv").sum()),
            "lf_op_a_complete_constit": int((grp["lf_op_a_status"] == "complete_constituents").sum()),
            "lf_op_a_partial": int((grp["lf_op_a_status"] == "partial_constituents").sum()),
            "lf_op_a_unrecovered": int((grp["lf_op_a_status"] == "unrecovered").sum()),
            "fb_ao5_af4_exact": int((grp["fb_ao5_af4_status"] == "exact_mnv").sum()),
            "fb_ao5_af4_complete_constit": int((grp["fb_ao5_af4_status"] == "complete_constituents").sum()),
        }
    summary = {
        "n_unique_mnvs_per_cell": int(len(df_m) // 9),
        "n_total_mnv_observations": int(len(df_m)),
        "all_99_lf_op_a_exact": int((df_m["lf_op_a_status"] == "exact_mnv").sum()),
        "all_99_lf_op_a_complete_constit": int((df_m["lf_op_a_status"] == "complete_constituents").sum()),
        "all_99_lf_op_a_partial": int((df_m["lf_op_a_status"] == "partial_constituents").sum()),
        "all_99_fb_ao5_af4_exact": int((df_m["fb_ao5_af4_status"] == "exact_mnv").sum()),
        "by_cell": by_cell,
    }
    return mnv_rows, summary


def _audit_raw_vcf_hygiene() -> dict[str, Any]:
    """Verify native PASS rate on p10_d180 LoFreq VCFs and zero missing QUAL=. on all 540 FreeBayes VCFs."""
    lf_p10_total = lf_p10_pass = 0
    for vp in sorted((VCF_ARCHIVE / "p10_d180").glob("*.lofreq.raw.vcf.gz")):
        with gzip.open(vp, "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                lf_p10_total += 1
                if ln.split("\t")[6] == "PASS":
                    lf_p10_pass += 1

    fb_total = fb_missing_qual = 0
    for vp in sorted(VCF_ARCHIVE.glob("*/*.freebayes.raw.vcf.gz")):
        with gzip.open(vp, "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                fb_total += 1
                if ln.split("\t")[5] == ".":
                    fb_missing_qual += 1
    return {
        "p10_d180_lofreq_raw_records": lf_p10_total,
        "p10_d180_lofreq_native_pass": lf_p10_pass,
        "all_540_freebayes_raw_records": fb_total,
        "all_540_freebayes_missing_qual_dot": fb_missing_qual,
    }


def _generate_missing_540_checkpoints(sg_df: pd.DataFrame) -> None:
    """Generate any missing per-sample StressGrid checkpoints and raw pre-threshold VCFs
    directly from raw ScienceDB V3 FASTQs (minimap2 + LoFreq + FreeBayes).
    """
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    VCF_ARCHIVE.mkdir(parents=True, exist_ok=True)

    # 1. Verify all 1,080 raw FASTQ files exist before touching reference/tools
    missing_fqs = []
    for r in sg_df.itertuples():
        sid = str(r.sequencing_sample_id)
        for suf in (".R1.fastq.gz", ".R2.fastq.gz"):
            fp = FQ_DIR / f"{sid}{suf}"
            if not fp.is_file():
                missing_fqs.append(str(fp))
    if missing_fqs:
        raise FileNotFoundError(
            f"Missing {len(missing_fqs)}/1,080 StressGrid FASTQ files under {FQ_DIR} "
            f"(first missing: {missing_fqs[0]}). Download ScienceDB V3 (https://doi.org/10.57760/sciencedb.0131a) "
            "and set SOMATIC_AUDIT_V3_DIR."
        )

    # 2. Verify required reference FASTA, minimap2 index, BED, truth TSV, and bioinformatics binaries
    truth_tsv = DATA_V3 / "tabular/v3_truth_variants_grch38.tsv"
    for label, pth in (
        ("GRCh38 FASTA (SOMATIC_AUDIT_REF_FULL)", REF_FULL),
        ("minimap2 index (SOMATIC_AUDIT_REF_MMI)", REF_MMI),
        ("IM5 BED", IM5_BED),
        ("V3 truth variants TSV", truth_tsv),
    ):
        if not pth.is_file():
            raise FileNotFoundError(f"Required input for raw E2 generation not found: {label} at {pth}")
    sam_exe = _require_bin(BIO_BIN, "samtools", "SOMATIC_AUDIT_BIO_BIN")
    fb_exe = _require_bin(BIO_BIN, "freebayes", "SOMATIC_AUDIT_BIO_BIN")
    lf_exe = _require_bin(CALLER_BIN, "lofreq", "SOMATIC_AUDIT_CALLER_BIN")
    _require_bin(BIO_BIN, "minimap2", "SOMATIC_AUDIT_BIO_BIN")
    env_bio = _env_with(BIO_BIN)
    env_caller = _env_with(CALLER_BIN)

    vars_df = pd.read_csv(truth_tsv, sep="\t")
    tpl_ids = sorted(sg_df["template_id"].unique())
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
        pr = build_variant_probe(fa_init, event_id=eid, chrom=c, pos1=p, ref=rn, alt=an, flank=12, repeat_ctx=item["repeat_ctx"])
        truth_by_tpl[tid].append(item)
        probes_by_tpl[tid].append(pr)
        all_unique_probes.append(pr)

    segs = load_reference_search_segments(fa_init, search_scope="panel_padded", panel_bed=IM5_BED, pad_bp=150, probes=all_unique_probes)
    guard_all = evaluate_probe_homology_guard(all_unique_probes, segs, search_scope="panel_padded", max_flank_mm=2)
    fa_init.close()

    cells_order = [(p, d) for p in (0.10, 0.25, 0.60) for d in (30, 80, 180)]
    for pur, dep in cells_order:
        cell_tag = f"p{int(round(pur*100)):02d}_d{dep:03d}"
        c_df = sg_df[(sg_df["purity"].astype(float) == pur) & (sg_df["target_depth"].astype(float).astype(int) == dep)].sort_values("sequencing_sample_id")
        assert len(c_df) == 60
        cell_arch = VCF_ARCHIVE / cell_tag
        cell_arch.mkdir(parents=True, exist_ok=True)

        todo_rows = []
        for _, mrow in c_df.iterrows():
            sid = str(mrow["sequencing_sample_id"])
            cp = CKPT_DIR / f"{sid}.json"
            lf_gz = cell_arch / f"{sid}.lofreq.raw.vcf.gz"
            fb_gz = cell_arch / f"{sid}.freebayes.raw.vcf.gz"
            if not (cp.is_file() and lf_gz.is_file() and fb_gz.is_file()):
                todo_rows.append(mrow)
        if not todo_rows:
            continue

        work_c = Path(os.environ.get("SOMATIC_AUDIT_TMP", "/tmp")) / f"somatic_audit_e2_{cell_tag}"
        if work_c.exists():
            shutil.rmtree(work_c, ignore_errors=True)
        bam_dir = work_c / "bams"
        bam_dir.mkdir(parents=True, exist_ok=True)
        _single_pass_multiplex_align(
            [{"sample_id": str(r["sequencing_sample_id"])} for r in todo_rows],
            bam_dir,
            work_c,
            threads=10,
        )

        def _worker(mrow: Any) -> None:
            sid = str(mrow["sequencing_sample_id"])
            tid = str(mrow["template_id"])
            seed = int(mrow["seed"])
            r1 = FQ_DIR / f"{sid}.R1.fastq.gz"
            r2 = FQ_DIR / f"{sid}.R2.fastq.gz"
            bam_p = bam_dir / f"{sid}.bam"
            t_items = truth_by_tpl[tid]
            p_list = probes_by_tpl[tid]

            fa_w = pysam.FastaFile(str(REF_FULL))
            fq_res: dict[str, dict[str, Any]] = {}
            if p_list:
                sub_g = {p["event_id"]: guard_all[p["event_id"]] for p in p_list}
                fq_res = scan_fastq_probes([r1, r2], p_list, probe_mode="guarded_competitive", max_flank_mm=2, guard_map=sub_g)

            bam_res: dict[str, dict[str, Any]] = {}
            if t_items:
                with pysam.AlignmentFile(str(bam_p), "rb") as bf:
                    for ti in t_items:
                        bam_res[ti["event_id"]] = inspect_bam_locus(
                            bf, fa_w, ti["chrom"], ti["pos"], ti["ref"], ti["alt"], min_highconf_mapq=20, min_highconf_baseq=20
                        )

            iq_bam = bam_dir / f"{sid}.iq.bam"
            lf_tmp = bam_dir / f"{sid}.lofreq.raw.vcf"
            subprocess.run([str(lf_exe), "indelqual", "--uniform", "35", "-o", str(iq_bam), str(bam_p)], check=True, stderr=subprocess.DEVNULL, env=env_caller)
            subprocess.run([str(sam_exe), "index", str(iq_bam)], check=True, env=env_bio)
            subprocess.run([str(lf_exe), "call", "-B", "-f", str(REF_FULL), "-l", str(IM5_BED), "--call-indels", "-o", str(lf_tmp), str(iq_bam)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env_caller)
            iq_bam.unlink(missing_ok=True)
            Path(str(iq_bam) + ".bai").unlink(missing_ok=True)

            fb_tmp = bam_dir / f"{sid}.freebayes.raw.vcf"
            with fb_tmp.open("w", encoding="utf-8") as fbo:
                subprocess.run(
                    [str(fb_exe), "-f", str(REF_FULL), "-t", str(IM5_BED), "--pooled-continuous", "--use-best-n-alleles", "4", "--max-complex-gap", "4", "-F", "0.01", "-C", "2", "-q", "20", "-m", "1", str(bam_p)],
                    check=True, stdout=fbo, stderr=subprocess.DEVNULL, env=env_bio,
                )
            bam_p.unlink(missing_ok=True)
            Path(str(bam_p) + ".bai").unlink(missing_ok=True)

            lf_raw, lf_opa_ex, lf_opa_at, _ = load_vcf_calls(lf_tmp, fa_w, PROFILES["lofreq_op_a"])
            _, lf_opb_ex, lf_opb_at, _ = load_vcf_calls(lf_tmp, fa_w, PROFILES["lofreq_op_b"])
            fb_raw, fb_qa_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_qual_a"])
            _, fb_q20_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_qual_20"])
            _, fb_ao5_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_ao5_af4"])
            _, fb_ao6_ex, _, _ = load_vcf_calls(fb_tmp, fa_w, PROFILES["freebayes_ao6_af2"])
            fa_w.close()

            _gzip_file(lf_tmp, cell_arch / f"{sid}.lofreq.raw.vcf.gz")
            _gzip_file(fb_tmp, cell_arch / f"{sid}.freebayes.raw.vcf.gz")

            ev_rows = []
            for ti in t_items:
                eid = ti["event_id"]
                k = (ti["chrom"], ti["pos"], ti["ref"], ti["alt"])
                fq_d = fq_res[eid]
                bm_d = bam_res[eid]
                lfc = lf_raw.get(k)
                fbc = fb_raw.get(k)
                lf_opa_atom_ok = k in lf_opa_ex
                lf_opb_atom_ok = k in lf_opb_ex
                if ti["is_mnv"]:
                    comps = atomize_variant(*k)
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
                        "fb_ao5_af4_exact": k in fb_ao5_ex,
                        "fb_ao6_af2_exact": k in fb_ao6_ex,
                    }
                )
            ckpt_payload = {
                "status": "complete",
                "sample_id": sid,
                "template_id": tid,
                "cell_tag": cell_tag,
                "purity": pur,
                "target_depth": dep,
                "seed": seed,
                "n_truth": len(t_items),
                "is_zero_mut_ctrl": len(t_items) == 0,
                "negctrl_fp_counts": {
                    "lf_op_a": len(lf_opa_ex) if not t_items else 0,
                    "lf_op_b": len(lf_opb_ex) if not t_items else 0,
                    "fb_qual_a": len(fb_qa_ex) if not t_items else 0,
                    "fb_qual_20": len(fb_q20_ex) if not t_items else 0,
                    "fb_ao5_af4": len(fb_ao5_ex) if not t_items else 0,
                    "fb_ao6_af2": len(fb_ao6_ex) if not t_items else 0,
                },
                "events": ev_rows,
            }
            (CKPT_DIR / f"{sid}.json").write_text(json.dumps(ckpt_payload), encoding="utf-8")

        with cf.ThreadPoolExecutor(max_workers=8) as ex:
            list(ex.map(_worker, todo_rows))
        shutil.rmtree(work_c, ignore_errors=True)


def _load_all_540_checkpoints() -> list[dict[str, Any]]:
    files = sorted(CKPT_DIR.glob("Grid_*.json"))
    if len(files) != 540:
        raise FileNotFoundError(
            f"Expected 540 StressGrid checkpoints in {CKPT_DIR} (found {len(files)}). "
            "Run `python benchmark.py e2` with ScienceDB V3 FASTQs to generate them from scratch."
        )
    return [json.loads(p.read_text(encoding="utf-8")) for p in files]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="E2 540-run StressGrid pre-threshold audit & ploidy intervention.")
    ap.add_argument(
        "--from-archived",
        action="store_true",
        help="Re-aggregate from precomputed 540 checkpoints + 1,080 archived VCFs and run fresh same-condition ploidy intervention.",
    )
    ns = ap.parse_args(argv)

    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    man_df = pd.read_csv(ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv", sep="\t")
    sg_df = man_df[man_df["cohort"] == "StressGrid"].copy()
    assert len(sg_df) == 540, f"Expected 540 StressGrid rows in manifest, got {len(sg_df)}"

    from src.benchmarks.reconcile_ismb2027 import validate_e2_local_cache
    n_exp, v_ck, v_lf, v_fb = validate_e2_local_cache(
        ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv",
        CKPT_DIR,
        VCF_ARCHIVE,
    )
    has_full_cache = (n_exp == 540 and v_ck == 540 and v_lf == 540 and v_fb == 540)
    if ns.from_archived:
        if not has_full_cache:
            raise FileNotFoundError(
                f"--from-archived requested, but complete 540 checkpoints ({CKPT_DIR}) and "
                f"1,080 raw VCFs ({VCF_ARCHIVE}) are not present."
            )
        exec_mode = "archived_reextraction"
    else:
        if not has_full_cache:
            _generate_missing_540_checkpoints(sg_df)
            exec_mode = "fresh_raw_fastq_run"
        else:
            print("[E2] Found complete 540 checkpoints + 1,080 archived VCFs; aggregating + running fresh ploidy intervention.", flush=True)
            exec_mode = "archived_reextraction"

    all_ckpts = _load_all_540_checkpoints()
    assert len(all_ckpts) == 540

    by_cell: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for c in all_ckpts:
        by_cell[c["cell_tag"]].append(c)

    cells_order = [(p, d) for p in (0.10, 0.25, 0.60) for d in (30, 80, 180)]
    cells_exact: dict[str, Any] = {}
    fb_strat: dict[str, Any] = {}
    p10_d180_2x2: list[dict[str, Any]] = []

    for pur, dep in cells_order:
        ct = f"p{int(round(pur*100)):02d}_d{dep:03d}"
        c_ckpts = sorted(by_cell[ct], key=lambda x: x["template_id"])
        assert len(c_ckpts) == 60
        evs = [e for c in c_ckpts for e in c["events"]]
        assert len(evs) == 740

        lf_cands = [({"qual": e["lf_qual"], "af": e["lf_af"]} if e["lf_emitted"] else None) for e in evs]
        afq_opa = decompose_prethreshold_af_qual(lf_cands, min_qual=20.0, min_af=0.04)

        n_fq_eval = sum(1 for e in evs if e["fastq_accepted_alt_fragments"] is not None)
        n_fq_sup = sum(1 for e in evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2)
        n_bam_sup = sum(1 for e in evs if e["bam_ao_highconf_fragments"] >= 2)
        lf_a_tp = sum(1 for e in evs if e["lf_op_a_exact"])
        lf_b_tp = sum(1 for e in evs if e["lf_op_b_exact"])
        lf_a_s1d1 = sum(1 for e in evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2 and e["lf_op_a_exact"])
        fb_qa_tp = sum(1 for e in evs if e["fb_qual_a_exact"])
        fb_qa_s1d1 = sum(1 for e in evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2 and e["fb_qual_a_exact"])
        fb_q20_tp = sum(1 for e in evs if e["fb_qual_20_exact"])
        fb_ao5_tp = sum(1 for e in evs if e["fb_ao5_af4_exact"])

        z_ckpts = [c for c in c_ckpts if c["is_zero_mut_ctrl"]]
        neg_fps = {
            k: sum(int(c["negctrl_fp_counts"][k]) for c in z_ckpts)
            for k in ("lf_op_a", "lf_op_b", "fb_qual_a", "fb_qual_20", "fb_ao5_af4", "fb_ao6_af2")
        }

        # 60-template cluster bootstrap CIs
        t_all = np.array([len(c["events"]) for c in c_ckpts], dtype=float)
        t_fq = np.array([sum(1 for e in c["events"] if (e["fastq_accepted_alt_fragments"] or -1) >= 2) for c in c_ckpts], dtype=float)
        t_lf_a = np.array([sum(1 for e in c["events"] if e["lf_op_a_exact"]) for c in c_ckpts], dtype=float)
        t_lf_b = np.array([sum(1 for e in c["events"] if e["lf_op_b_exact"]) for c in c_ckpts], dtype=float)
        t_fb_qa = np.array([sum(1 for e in c["events"] if e["fb_qual_a_exact"]) for c in c_ckpts], dtype=float)
        t_fb_q20 = np.array([sum(1 for e in c["events"] if e["fb_qual_20_exact"]) for c in c_ckpts], dtype=float)
        t_fb_ao5 = np.array([sum(1 for e in c["events"] if e["fb_ao5_af4_exact"]) for c in c_ckpts], dtype=float)

        cells_exact[ct] = {
            "purity": pur,
            "depth": dep,
            "n_truth": 740,
            "n_fq_evaluable": n_fq_eval,
            "n_fq_supported": n_fq_sup,
            "n_bam_hc_supported": n_bam_sup,
            "fq_support_pct_all": round(100.0 * n_fq_sup / 740.0, 2),
            "bam_hc_support_pct_all": round(100.0 * n_bam_sup / 740.0, 2),
            "lf_op_a_tp": lf_a_tp,
            "lf_op_a_s1d1": lf_a_s1d1,
            "lf_op_a_pct": round(100.0 * lf_a_tp / 740.0, 2),
            "lf_op_a_cond_fq_pct": round(100.0 * lf_a_s1d1 / max(1, n_fq_sup), 2),
            "lf_op_b_tp": lf_b_tp,
            "lf_op_b_pct": round(100.0 * lf_b_tp / 740.0, 2),
            "lofreq_5state_op_a": afq_opa["counts"],
            "fb_qual_a_tp": fb_qa_tp,
            "fb_qual_a_s1d1": fb_qa_s1d1,
            "fb_qual_a_pct": round(100.0 * fb_qa_tp / 740.0, 2),
            "fb_qual_a_cond_fq_pct": round(100.0 * fb_qa_s1d1 / max(1, n_fq_sup), 2),
            "fb_qual_20_tp": fb_q20_tp,
            "fb_qual_20_pct": round(100.0 * fb_q20_tp / 740.0, 2),
            "fb_ao5_af4_tp": fb_ao5_tp,
            "fb_ao5_af4_pct": round(100.0 * fb_ao5_tp / 740.0, 2),
            "negctrl_6tpl_fp_totals": neg_fps,
            "cluster_boot60_ci95": {
                "fq_support": _cluster_boot_60(t_fq, t_all),
                "lf_op_a": _cluster_boot_60(t_lf_a, t_all),
                "lf_op_b": _cluster_boot_60(t_lf_b, t_all),
                "fb_qual_a": _cluster_boot_60(t_fb_qa, t_all),
                "fb_qual_20": _cluster_boot_60(t_fb_q20, t_all),
                "fb_ao5_af4": _cluster_boot_60(t_fb_ao5, t_all),
                "lf_op_b_minus_op_a": _cluster_boot_diff_60(t_lf_b, t_lf_a, t_all),
            },
        }

        if pur in (0.10, 0.25):
            not_em = sum(1 for e in evs if not e["fb_emitted"])
            af_lt4 = sum(1 for e in evs if e["fb_emitted"] and float(e["fb_af"]) < 0.04)
            q_eq0 = sum(1 for e in evs if e["fb_emitted"] and float(e["fb_af"]) >= 0.04 and float(e["fb_qual"]) == 0.0)
            q_lt_a = sum(1 for e in evs if e["fb_emitted"] and float(e["fb_af"]) >= 0.04 and 0.0 < float(e["fb_qual"]) < 0.0101)
            q_a_20 = sum(1 for e in evs if e["fb_emitted"] and float(e["fb_af"]) >= 0.04 and 0.0101 <= float(e["fb_qual"]) < 20.0)
            q_ge20 = sum(1 for e in evs if e["fb_emitted"] and float(e["fb_af"]) >= 0.04 and float(e["fb_qual"]) >= 20.0)
            assert not_em + af_lt4 + q_eq0 + q_lt_a + q_a_20 + q_ge20 == 740
            fb_strat[ct] = {
                "not_emitted": not_em,
                "emitted_af_lt_4pct": af_lt4,
                "af_ge_4pct_qual_eq_0": q_eq0,
                "af_ge_4pct_0_lt_qual_lt_0p0101": q_lt_a,
                "af_ge_4pct_0p0101_le_qual_lt_20": q_a_20,
                "af_ge_4pct_qual_ge_20": q_ge20,
            }

        if ct == "p10_d180":
            for min_q in (20.0, 15.0):
                for min_af in (0.04, 0.02):
                    det_all = sum(1 for e in evs if e["lf_emitted"] and float(e["lf_qual"]) >= min_q and float(e["lf_af"]) >= min_af)
                    det_sup = sum(1 for e in evs if (e["fastq_accepted_alt_fragments"] or -1) >= 2 and e["lf_emitted"] and float(e["lf_qual"]) >= min_q and float(e["lf_af"]) >= min_af)
                    det_low = sum(1 for e in evs if e["fastq_accepted_alt_fragments"] is not None and e["fastq_accepted_alt_fragments"] < 2 and e["lf_emitted"] and float(e["lf_qual"]) >= min_q and float(e["lf_af"]) >= min_af)
                    det_rej = sum(1 for e in evs if e["fastq_accepted_alt_fragments"] is None and e["lf_emitted"] and float(e["lf_qual"]) >= min_q and float(e["lf_af"]) >= min_af)
                    assert det_sup + det_low + det_rej == det_all
                    p10_d180_2x2.append(
                        {
                            "min_qual": min_q,
                            "min_af": min_af,
                            "detected_all_of_740": det_all,
                            "recall_all_pct": round(100.0 * det_all / 740.0, 2),
                            "detected_supported_of_720": det_sup,
                            "cond_recall_supported_pct": round(100.0 * det_sup / 720.0, 2),
                            "detected_low_support": det_low,
                            "detected_rejected_probe": det_rej,
                        }
                    )

    # Paired 60-template depth inversion contrast at 25% purity (180x minus 30x)
    c30 = sorted(by_cell["p25_d030"], key=lambda x: x["template_id"])
    c180 = sorted(by_cell["p25_d180"], key=lambda x: x["template_id"])
    t_all25 = np.array([len(c["events"]) for c in c30], dtype=float)
    t_qa30 = np.array([sum(1 for e in c["events"] if e["fb_qual_a_exact"]) for c in c30], dtype=float)
    t_qa180 = np.array([sum(1 for e in c["events"] if e["fb_qual_a_exact"]) for c in c180], dtype=float)
    p25_depth_inversion = _cluster_boot_diff_60(t_qa180, t_qa30, t_all25)

    # Fresh self-contained same-condition FreeBayes ploidy intervention
    ploidy_rows, ploidy_meta = _run_same_condition_ploidy_intervention(all_ckpts)
    mnv_rows, mnv_summary = _audit_e2_99_mnvs(all_ckpts)
    hygiene = _audit_raw_vcf_hygiene()

    # Write TSV ledgers
    pd.DataFrame(p10_d180_2x2).to_csv(OUT_DIR / "e2_p10_d180_2x2_grid.tsv", sep="\t", index=False)
    pd.DataFrame(ploidy_rows).to_csv(OUT_DIR / "e2_ploidy_intervention.tsv", sep="\t", index=False)
    pd.DataFrame(mnv_rows).to_csv(OUT_DIR / "e2_mnv_99obs_ledger.tsv", sep="\t", index=False)

    cfg = {
        "experiment": "E2_stressgrid_full540",
        "n_samples": 540,
        "n_templates_per_cell": 60,
        "n_truth_per_cell": 740,
        "same_condition_ploidy_intervention_samples": 24,
    }
    manifest = build_run_manifest(
        run_id="SOMATIC_AUDIT_E2_STRESSGRID",
        execution_mode=exec_mode,
        config=cfg,
        inputs={"sample_manifest": ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv"},
    )

    summary = {
        "run_manifest": manifest,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "n_samples": 540,
        "n_cells": 9,
        "raw_vcf_hygiene": hygiene,
        "cells_exact_integers": cells_exact,
        "p10_d180_2x2_qual_af_grid": p10_d180_2x2,
        "p25_freebayes_depth_inversion_180_minus_30": p25_depth_inversion,
        "freebayes_qual_stratification_af_ge_4pct": fb_strat,
        "same_condition_ploidy_intervention_p25": ploidy_meta,
        "e2_mnv_99obs_audit": mnv_summary,
    }
    out_json = OUT_DIR / "e2_stressgrid_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    shutil.rmtree(SHM_E2, ignore_errors=True)
    print(f"[E2 COMPLETE] Wrote {out_json} + 3 TSVs in {summary['elapsed_seconds']}s")
    print("  p25 depth inversion (180x - 30x):", p25_depth_inversion)
    print("  Same-condition ploidy intervention (p25):")
    for r in ploidy_rows:
        print(f"    p={r['ploidy']:2d} d={r['depth']:3d}x | n={r['n_truth']} NE={r['not_emitted']} medQ={r['median_emitted_qual']:6.2f} | QUAL_A={r['qual_a_pct']:5.2f}% Q20={r['qual_20_pct']:5.2f}% AO5={r['ao5_af4_pct']:5.2f}% | negFP(QA/Q20/AO5)={r['neg2_fp_qual_a']}/{r['neg2_fp_qual_20']}/{r['neg2_fp_ao5_af4']}")
    print("  E2 99-MNV audit:", {k: v for k, v in mnv_summary.items() if k != "by_cell"})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
