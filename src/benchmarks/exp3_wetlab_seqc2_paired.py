#!/usr/bin/env python3
"""E3 Production Batch: Wet-Lab SEQC2 Paired Somatic Benchmark (21 region x condition runs
from 13 unique BAM pairs across Primary chr22, Extended chr22, and WES IM5) using GATK Mutect2 4.6.2.0
(+FilterMutectCalls), LoFreq somatic 2.1.5, and VarDictJava 1.8.4 (paired StrongSomatic), plus unified
src.auditor BAM-only diagnosis.

Strict audit invariants enforced:
  - Primary chr22 (20.005-22.000 Mb, 1.50165 Mb HC, 16 HC + 2 MC): 30x, 80x, 200x x {0,10,20,100%} (12 pairs)
  - Extended chr22 (22.000-24.000 Mb, 1.88976 Mb HC, 91 HC + 2 MC): 30x, 80x x {0,10,20,100%} (8 pairs; 200x excluded due to slice end at 22.001 Mb)
  - WES IM5 (1.03330 Mb HC, 10 HC + 1 MC): WES_FD_T_1 vs WES_FD_N_1 (1 pair)
  - Every WGS sample (including 0% negative controls) paired strictly against read-disjoint
    SPP_100X_0pct_rep3_indep (SM=SPP_GT_0-1_3); all 0% controls scored with sample_role='negative_control' (TP=0 enforced).
  - Evaluates BOTH exact-record and atomised-constituent matching to capture Mutect2 haplotype MNV
    merging at physically cis-verified adjacent SNV pairs (chr22:20270313-20270314 and 23573199-23573200).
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
from collections import Counter
from pathlib import Path
from typing import Any

import pysam

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.cli import run_short_variant_audit
from src.auditor.probes import left_normalize
from src.auditor.provenance import build_run_manifest, strict_aggregate_checkpoints
from src.auditor.scoring import score_calls_against_truth_strict
from src.auditor.vcf_parse import PROFILES, load_vcf_calls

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
VD_BIN = _resolve_dir("SOMATIC_AUDIT_VARDICT_BIN", "vardict-java")
GATK_BIN = _resolve_dir("SOMATIC_AUDIT_GATK_BIN", "gatk")

SHM_E3 = Path("/dev/shm/somatic_audit_e3_tmp") if Path("/dev/shm").is_dir() else Path(tempfile.gettempdir()) / "somatic_audit_e3_tmp"
SHM_E3.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(SHM_E3)

ENV_BIO = {**os.environ, "TMPDIR": str(SHM_E3), "PATH": f"{BIO_BIN}:{os.environ.get('PATH', '')}"}
ENV_CALLER = {**os.environ, "TMPDIR": str(SHM_E3), "PATH": f"{CALLER_BIN}:{BIO_BIN}:{os.environ.get('PATH', '')}"}
ENV_VD = {**os.environ, "TMPDIR": str(SHM_E3), "PATH": f"{VD_BIN}:{BIO_BIN}:{os.environ.get('PATH', '')}", "LC_ALL": "C"}
ENV_GATK = {**os.environ, "TMPDIR": str(SHM_E3), "PATH": f"{GATK_BIN}:{BIO_BIN}:{os.environ.get('PATH', '')}", "LC_ALL": "C"}

REF_PRIM = ROOT / "data/nargab_rev2_work/ref/hg38_primary_only.fa"
MC7_RUN = ROOT / "data/nargab_rev2_work/mc7_external/run_work"
SURVEY_DIR = ROOT / "data/nargab_rev2_work/survey_seqc2"
OUT_DIR = ROOT / "evaluation/ismb2027"
CKPT_DIR = OUT_DIR / "exp3_ckpts"
WORK_DIR = ROOT / "data/ismb2027_e3_work"


def _ensure_dict(ref_fa: Path) -> None:
    d = ref_fa.with_suffix(".dict")
    if not d.exists():
        subprocess.run([str(BIO_BIN / "samtools"), "dict", "-o", str(d), str(ref_fa)], check=True, env=ENV_BIO)


def _get_bam_sm(bam_p: Path) -> str:
    with pysam.AlignmentFile(str(bam_p), "rb") as bf:
        sms = sorted({rg.get("SM", "") for rg in bf.header.get("RG", []) if rg.get("SM")})
    assert len(sms) == 1, f"Expected single SM in {bam_p}, got {sms}"
    return sms[0]


def _load_region_truth(fa: pysam.FastaFile, hc_bed: Path) -> tuple[dict[tuple[str, int, str, str], dict[str, Any]], float]:
    ivs: list[tuple[str, int, int]] = []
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

    truth: dict[tuple[str, int, str, str], dict[str, Any]] = {}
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


def _write_truth_tsv(truth_map: dict[tuple[str, int, str, str], dict[str, Any]], out_tsv: Path) -> int:
    hc_keys = sorted(k for k, v in truth_map.items() if v["tier"] == "HighConf")
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["event_id", "chrom", "pos", "ref", "alt", "gene"])
        for i, (c, p, r, a) in enumerate(hc_keys, start=1):
            w.writerow([f"HC_{i:03d}", c, p, r, a, f"{c}:{p}"])
    return len(hc_keys)


def _run_mutect2(t_bam: Path, n_bam: Path, bed_p: Path, pwork: Path, tag: str) -> tuple[Path, float]:
    t0 = time.perf_counter()
    n_sm = _get_bam_sm(n_bam)
    raw_v = pwork / f"{tag}.mutect2.raw.vcf.gz"
    filt_v = pwork / f"{tag}.mutect2.filtered.vcf.gz"
    stats_p = pwork / f"{tag}.mutect2.raw.vcf.gz.stats"
    if not filt_v.exists():
        subprocess.run(
            [
                str(GATK_BIN / "gatk"),
                "--java-options", "-Xmx4g",
                "Mutect2",
                "-R", str(REF_PRIM),
                "-I", str(t_bam),
                "-I", str(n_bam),
                "-normal", n_sm,
                "-L", str(bed_p),
                "-O", str(raw_v),
            ],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=ENV_GATK,
        )
        subprocess.run(
            [
                str(GATK_BIN / "gatk"),
                "--java-options", "-Xmx4g",
                "FilterMutectCalls",
                "-R", str(REF_PRIM),
                "-V", str(raw_v),
                "--stats", str(stats_p),
                "-O", str(filt_v),
            ],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=ENV_GATK,
        )
    return filt_v, round(time.perf_counter() - t0, 2)


def _run_lofreq_somatic(t_bam: Path, n_bam: Path, bed_p: Path, pwork: Path, tag: str) -> tuple[Path, float]:
    t0 = time.perf_counter()
    merged = pwork / f"{tag}.lofreq_somatic.merged.vcf.gz"
    if not merged.exists():
        tiq = SHM_E3 / f"{tag}_t.iq.bam"
        niq = SHM_E3 / f"{tag}_n.iq.bam"
        subprocess.run([str(CALLER_BIN / "lofreq"), "indelqual", "--dindel", "-f", str(REF_PRIM), "-o", str(tiq), str(t_bam)], check=True, stderr=subprocess.DEVNULL, env=ENV_CALLER)
        subprocess.run([str(CALLER_BIN / "lofreq"), "indelqual", "--dindel", "-f", str(REF_PRIM), "-o", str(niq), str(n_bam)], check=True, stderr=subprocess.DEVNULL, env=ENV_CALLER)
        subprocess.run([str(BIO_BIN / "samtools"), "index", str(tiq)], check=True, env=ENV_BIO)
        subprocess.run([str(BIO_BIN / "samtools"), "index", str(niq)], check=True, env=ENV_BIO)
        pref = pwork / f"{tag}_lf_"
        subprocess.run(
            [str(CALLER_BIN / "lofreq"), "somatic", "-n", str(niq), "-t", str(tiq), "-f", str(REF_PRIM), "-l", str(bed_p), "--threads", "4", "--call-indels", "-o", str(pref)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=ENV_CALLER,
        )
        for p_rm in (tiq, niq, Path(str(tiq) + ".bai"), Path(str(niq) + ".bai")):
            p_rm.unlink(missing_ok=True)
        snv_gz = Path(f"{pref}somatic_final.snvs.vcf.gz")
        ind_gz = Path(f"{pref}somatic_final.indels.vcf.gz")
        parts = [str(p) for p in (snv_gz, ind_gz) if p.exists()]
        subprocess.run([str(BIO_BIN / "bcftools"), "concat", "-a", "-O", "z", "-o", str(merged), *parts], check=True, stderr=subprocess.DEVNULL, env=ENV_BIO)
        subprocess.run([str(BIO_BIN / "bcftools"), "index", "-t", str(merged)], check=True, env=ENV_BIO)
    return merged, round(time.perf_counter() - t0, 2)


def _run_vardict_paired(t_bam: Path, n_bam: Path, bed_p: Path, pwork: Path, tag: str) -> tuple[Path, float]:
    t0 = time.perf_counter()
    vd_vcf = pwork / f"{tag}.vardict_paired.vcf"
    if not vd_vcf.exists():
        t_sm = _get_bam_sm(t_bam)
        n_sm = _get_bam_sm(n_bam)
        cmd = (
            f"{VD_BIN}/vardict-java -G {REF_PRIM} -f 0.01 -N {t_sm} -b '{t_bam}|{n_bam}' "
            f"-c 1 -S 2 -E 3 -g 4 -r 2 -Q 1 -q 20 -th 4 {bed_p} | "
            f"{VD_BIN}/testsomatic.R | {VD_BIN}/var2vcf_paired.pl -N '{t_sm}|{n_sm}' -f 0.01 > {vd_vcf}"
        )
        subprocess.run(cmd, shell=True, check=True, stderr=subprocess.DEVNULL, env=ENV_VD)
    return vd_vcf, round(time.perf_counter() - t0, 2)


def _inspect_intact_mnvs(raw_map: dict[tuple[str, int, str, str], dict[str, Any]], region_key: str) -> list[dict[str, Any]]:
    """Check whether caller emitted an intact dinucleotide MNV at the physically cis-verified SEQC2 loci."""
    targets = []
    if region_key == "Primary_chr22":
        targets = [("chr22", 20270313, "CC", "TT")]
    elif region_key == "Extended_chr22":
        targets = [("chr22", 23573199, "AG", "TA")]
    found = []
    for k in targets:
        if k in raw_map:
            found.append({"locus": f"{k[0]}:{k[1]} {k[2]}>{k[3]}", **raw_map[k]})
    return found


def build_21_pair_specs() -> list[dict[str, Any]]:
    specs: list[dict[str, Any]] = []
    rep3_n = MC7_RUN / "SPP_100X_0pct_rep3_indep.nondup.bam"

    # 1. Primary chr22 (12 pairs: 30x, 80x, 200x x {0, 10, 20, 100})
    prim_bed = MC7_RUN / "chr22_20p005_22_hc.bed"
    for dep in (30, 80, 200):
        for pur in (0, 10, 20, 100):
            t_bam = MC7_RUN / f"SPP_{dep}X_{pur}pct.nondup.bam"
            specs.append(
                {
                    "pair_id": f"Primary_SPP_{dep}X_{pur}pct_vs_rep3",
                    "region_key": "Primary_chr22",
                    "depth": dep,
                    "purity": pur,
                    "sample_role": "negative_control" if pur == 0 else "tumor",
                    "tumor_bam": t_bam,
                    "normal_bam": rep3_n,
                    "hc_bed": prim_bed,
                }
            )

    # 2. Extended chr22 (8 pairs: 30x, 80x x {0, 10, 20, 100}; 200x explicitly excluded!)
    ext_bed = MC7_RUN / "chr22_22_24_hc.bed"
    for dep in (30, 80):
        for pur in (0, 10, 20, 100):
            t_bam = MC7_RUN / f"SPP_{dep}X_{pur}pct.nondup.bam"
            specs.append(
                {
                    "pair_id": f"Extended_SPP_{dep}X_{pur}pct_vs_rep3",
                    "region_key": "Extended_chr22",
                    "depth": dep,
                    "purity": pur,
                    "sample_role": "negative_control" if pur == 0 else "tumor",
                    "tumor_bam": t_bam,
                    "normal_bam": rep3_n,
                    "hc_bed": ext_bed,
                }
            )

    # 3. WES IM5 (1 pair)
    specs.append(
        {
            "pair_id": "WES_IM5_FD_T1_vs_N1",
            "region_key": "WES_IM5",
            "depth": 0,
            "purity": 100,
            "sample_role": "tumor",
            "tumor_bam": MC7_RUN / "WES_FD_T_1.nondup.bam",
            "normal_bam": MC7_RUN / "WES_FD_N_1.nondup.bam",
            "hc_bed": MC7_RUN / "im5_hc.bed",
        }
    )
    assert len(specs) == 21
    return specs


def main() -> int:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    _ensure_dict(REF_PRIM)

    run_id = "ISMB2027_E3_SEQC2_21PAIRS_V1"
    cfg = {
        "experiment": "E3_wetlab_seqc2_paired_21",
        "callers": ["gatk_mutect2", "lofreq_somatic", "vardict_paired_strong"],
        "regions": ["Primary_chr22", "Extended_chr22", "WES_IM5"],
        "normal_control_policy": "disjoint_rep3_strict_TP_eq_0",
    }
    manifest = build_run_manifest(
        run_id=run_id,
        execution_mode="fresh_extraction",
        config=cfg,
        inputs={
            "ref_primary": REF_PRIM,
            "primary_bed": MC7_RUN / "chr22_20p005_22_hc.bed",
            "extended_bed": MC7_RUN / "chr22_22_24_hc.bed",
            "wes_im5_bed": MC7_RUN / "im5_hc.bed",
        },
    )
    cfg_digest = manifest["config_digest"]

    # Pre-load region truth maps and write truth TSVs once
    fa_main = pysam.FastaFile(str(REF_PRIM))
    region_truth: dict[str, tuple[dict[tuple[str, int, str, str], dict[str, Any]], float, Path]] = {}
    for rk, bed_fn in [
        ("Primary_chr22", "chr22_20p005_22_hc.bed"),
        ("Extended_chr22", "chr22_22_24_hc.bed"),
        ("WES_IM5", "im5_hc.bed"),
    ]:
        tmap, hc_mb = _load_region_truth(fa_main, MC7_RUN / bed_fn)
        ttsv = WORK_DIR / f"truth_{rk}.tsv"
        n_hc = _write_truth_tsv(tmap, ttsv)
        region_truth[rk] = (tmap, hc_mb, ttsv)
        print(f"[E3] Loaded {rk}: {hc_mb:.5f} Mb HC | {n_hc} HighConf | {sum(1 for v in tmap.values() if v['tier']=='MedConf')} MedConf", flush=True)
    fa_main.close()

    specs = build_21_pair_specs()
    expected_ids = [s["pair_id"] for s in specs]

    def _run_one_pair(sp: dict[str, Any]) -> str:
        pid = sp["pair_id"]
        ckpt_p = CKPT_DIR / f"{pid}.json"
        if ckpt_p.exists():
            try:
                old = json.loads(ckpt_p.read_text(encoding="utf-8"))
                if old.get("status") == "complete" and old.get("config_digest") == cfg_digest:
                    print(f"  [E3 SKIP] {pid} already complete with matching digest", flush=True)
                    return pid
            except Exception:
                pass

        p_t0 = time.perf_counter()
        rk = sp["region_key"]
        tmap, hc_mb, ttsv = region_truth[rk]
        t_bam: Path = sp["tumor_bam"]
        n_bam: Path = sp["normal_bam"]
        hc_bed: Path = sp["hc_bed"]
        role: str = sp["sample_role"]
        t_sm = _get_bam_sm(t_bam)
        n_sm = _get_bam_sm(n_bam)
        assert t_bam != n_bam and t_sm != n_sm

        pwork = WORK_DIR / pid
        pwork.mkdir(exist_ok=True)

        fa = pysam.FastaFile(str(REF_PRIM))
        callers_res: dict[str, Any] = {}

        # 1. GATK Mutect2 + FilterMutectCalls
        m2_vcf, sec_m2 = _run_mutect2(t_bam, n_bam, hc_bed, pwork, pid)
        m2_raw, m2_ex, m2_atom, m2_meta = load_vcf_calls(
            m2_vcf, fa, PROFILES["mutect2_pass"], tumor_sample=t_sm, normal_sample=n_sm
        )
        m2_sc_ex = score_calls_against_truth_strict(m2_ex, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)
        m2_sc_at = score_calls_against_truth_strict(m2_atom, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)
        m2_aud = run_short_variant_audit(
            fasta_path=REF_PRIM,
            truth_path=ttsv,
            vcf_path=m2_vcf,
            bam_path=t_bam,
            profile=PROFILES["mutect2_pass"],
            tumor_sample=t_sm,
            normal_sample=n_sm,
            run_id=f"{run_id}_{pid}_m2",
        )
        # Track specific FilterMutectCalls rejection reasons on missed truth events
        m2_filter_reasons = Counter()
        for ev in m2_aud["events"]:
            if (not ev["layer4_called_exact"]) and ev["layer4_raw_emitted"] and ev["layer4_raw_filters"]:
                m2_filter_reasons[",".join(sorted(ev["layer4_raw_filters"]))] += 1

        callers_res["gatk_mutect2"] = {
            "wall_seconds": sec_m2,
            "vcf_metadata": m2_meta,
            "score_exact": m2_sc_ex["raw_or_native_paired"],
            "score_atomised": m2_sc_at["raw_or_native_paired"],
            "intact_cis_mnv_calls": _inspect_intact_mnvs(m2_raw, rk),
            "audit_label_counts": m2_aud["label_counts"],
            "missed_explicit_filter_reasons": dict(m2_filter_reasons),
        }

        # 2. LoFreq somatic
        lf_vcf, sec_lf = _run_lofreq_somatic(t_bam, n_bam, hc_bed, pwork, pid)
        lf_raw, lf_ex, lf_atom, lf_meta = load_vcf_calls(lf_vcf, fa, PROFILES["lofreq_somatic"])
        lf_sc_ex = score_calls_against_truth_strict(lf_ex, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)
        lf_sc_at = score_calls_against_truth_strict(lf_atom, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)
        lf_aud = run_short_variant_audit(
            fasta_path=REF_PRIM,
            truth_path=ttsv,
            vcf_path=lf_vcf,
            bam_path=t_bam,
            profile=PROFILES["lofreq_somatic"],
            run_id=f"{run_id}_{pid}_lf",
        )
        callers_res["lofreq_somatic"] = {
            "wall_seconds": sec_lf,
            "vcf_metadata": lf_meta,
            "score_exact": lf_sc_ex["raw_or_native_paired"],
            "score_atomised": lf_sc_at["raw_or_native_paired"],
            "intact_cis_mnv_calls": _inspect_intact_mnvs(lf_raw, rk),
            "audit_label_counts": lf_aud["label_counts"],
        }

        # 3. VarDictJava paired (StrongSomatic + PASS)
        vd_vcf, sec_vd = _run_vardict_paired(t_bam, n_bam, hc_bed, pwork, pid)
        vd_raw, vd_ex, vd_atom, vd_meta = load_vcf_calls(
            vd_vcf, fa, PROFILES["vardict_paired_strong"], tumor_sample=t_sm, normal_sample=n_sm
        )
        vd_sc_ex = score_calls_against_truth_strict(vd_ex, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)
        vd_sc_at = score_calls_against_truth_strict(vd_atom, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)
        vd_aud = run_short_variant_audit(
            fasta_path=REF_PRIM,
            truth_path=ttsv,
            vcf_path=vd_vcf,
            bam_path=t_bam,
            profile=PROFILES["vardict_paired_strong"],
            tumor_sample=t_sm,
            normal_sample=n_sm,
            run_id=f"{run_id}_{pid}_vd",
        )
        callers_res["vardict_paired_strong"] = {
            "wall_seconds": sec_vd,
            "vcf_metadata": vd_meta,
            "score_exact": vd_sc_ex["raw_or_native_paired"],
            "score_atomised": vd_sc_at["raw_or_native_paired"],
            "intact_cis_mnv_calls": _inspect_intact_mnvs(vd_raw, rk),
            "audit_label_counts": vd_aud["label_counts"],
        }

        fa.close()

        payload = {
            "status": "complete",
            "run_id": run_id,
            "config_digest": cfg_digest,
            "pair_id": pid,
            "region_key": rk,
            "depth": sp["depth"],
            "purity": sp["purity"],
            "sample_role": role,
            "tumor_bam": t_bam.name,
            "tumor_sm": t_sm,
            "normal_bam": n_bam.name,
            "normal_sm": n_sm,
            "callable_hc_mb": round(hc_mb, 5),
            "elapsed_seconds": round(time.perf_counter() - p_t0, 2),
            "callers": callers_res,
        }
        tmp_p = ckpt_p.with_suffix(".tmp")
        tmp_p.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        tmp_p.replace(ckpt_p)
        print(
            f"  [E3 DONE] {pid} ({payload['elapsed_seconds']}s) | "
            f"M2_ex={callers_res['gatk_mutect2']['score_exact']['tp_highconf']}/{callers_res['gatk_mutect2']['score_exact'].get('n_highconf',0)} "
            f"at={callers_res['gatk_mutect2']['score_atomised']['tp_highconf']} fp={callers_res['gatk_mutect2']['score_exact']['confirmed_somatic_fp']} | "
            f"LF_ex={callers_res['lofreq_somatic']['score_exact']['tp_highconf']} fp={callers_res['lofreq_somatic']['score_exact']['confirmed_somatic_fp']} | "
            f"VD_ex={callers_res['vardict_paired_strong']['score_exact']['tp_highconf']} fp={callers_res['vardict_paired_strong']['score_exact']['confirmed_somatic_fp']}",
            flush=True,
        )
        return pid

    # Run 2 pairs concurrently (2 x 4 threads = 8 threads, ~8-9 GB peak RAM)
    with cf.ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(_run_one_pair, specs))

    # Strict fail-loud aggregation of all 21 pairs
    all_pairs = strict_aggregate_checkpoints(expected_ids, CKPT_DIR, required_config_digest=cfg_digest)
    peak_mb = round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024.0, 2)

    # Also build a flat TSV summary for easy table export
    tsv_rows = []
    for p in all_pairs:
        for cname, cd in p["callers"].items():
            se = cd["score_exact"]
            sa = cd["score_atomised"]
            tsv_rows.append(
                {
                    "pair_id": p["pair_id"],
                    "region_key": p["region_key"],
                    "depth": p["depth"],
                    "purity": p["purity"],
                    "sample_role": p["sample_role"],
                    "callable_hc_mb": p["callable_hc_mb"],
                    "caller": cname,
                    "tp_hc_exact": se["tp_highconf"],
                    "tp_hc_atomised": sa["tp_highconf"],
                    "n_hc": se.get("n_highconf", 0),
                    "recall_hc_exact": se.get("recall_highconf"),
                    "recall_hc_atomised": sa.get("recall_highconf"),
                    "somatic_fp_exact": se["confirmed_somatic_fp"],
                    "fp_per_mb_exact": se["confirmed_somatic_fp_per_mb"],
                    "precision_hc_exact": se.get("precision_highconf"),
                    "intact_cis_mnv_n": len(cd["intact_cis_mnv_calls"]),
                    "wall_seconds": cd["wall_seconds"],
                }
            )

    with (OUT_DIR / "exp3_wetlab_seqc2_summary.tsv").open("w", encoding="utf-8", newline="") as tfh:
        w = csv.DictWriter(tfh, fieldnames=list(tsv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    final = {
        "run_manifest": manifest,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "peak_child_rss_mb": peak_mb,
        "n_pairs_verified": len(all_pairs),
        "pairs": {p["pair_id"]: p for p in all_pairs},
    }
    (OUT_DIR / "exp3_wetlab_seqc2_paired.json").write_text(json.dumps(final, indent=2), encoding="utf-8")
    shutil.rmtree(SHM_E3, ignore_errors=True)
    print(f"[E3 COMPLETE] {len(all_pairs)}/21 pairs verified in {final['elapsed_seconds']}s | Peak RSS={peak_mb} MB", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
