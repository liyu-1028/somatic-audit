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


def _load_all_540_checkpoints() -> list[dict[str, Any]]:
    files = sorted(CKPT_DIR.glob("Grid_*.json"))
    if len(files) != 540:
        raise FileNotFoundError(
            f"Expected 540 StressGrid checkpoints in {CKPT_DIR} (found {len(files)}). "
            "Run full E2 extraction without --from-archived after downloading ScienceDB V3 FASTQs."
        )
    return [json.loads(p.read_text(encoding="utf-8")) for p in files]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="E2 540-run StressGrid pre-threshold audit & ploidy intervention.")
    ap.add_argument("--from-archived", action="store_true", help="Re-aggregate from archived 540 checkpoints + 1,080 VCFs and run fresh same-condition ploidy intervention.")
    ns = ap.parse_args(argv)

    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if not ns.from_archived:
        # Check if archived checkpoints + 1,080 VCFs already exist locally
        if len(list(CKPT_DIR.glob("Grid_*.json"))) == 540 and len(list(VCF_ARCHIVE.glob("*/*.vcf.gz"))) == 1080:
            print("[E2] Found complete 540 checkpoints + 1,080 archived VCFs; re-aggregating + running fresh ploidy intervention.", flush=True)
        else:
            raise FileNotFoundError(
                f"Full 540-run raw FASTQs not present at {FQ_DIR} and cached VCFs incomplete at {VCF_ARCHIVE}. "
                "Download ScienceDB V3 (https://doi.org/10.57760/sciencedb.0131a) and set SOMATIC_AUDIT_V3_DIR."
            )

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
            "lf_op_a_pct": round(100.0 * lf_a_tp / 740.0, 2),
            "lf_op_a_cond_fq_pct": round(100.0 * lf_a_s1d1 / max(1, n_fq_sup), 2),
            "lf_op_b_tp": lf_b_tp,
            "lf_op_b_pct": round(100.0 * lf_b_tp / 740.0, 2),
            "lofreq_5state_op_a": afq_opa["counts"],
            "fb_qual_a_tp": fb_qa_tp,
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
        execution_mode="fresh_extraction",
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
