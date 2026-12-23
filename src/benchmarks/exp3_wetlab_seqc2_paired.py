#!/usr/bin/env python3
"""E3 Benchmark: Wet-Lab SEQC2 Paired 3-Caller Dual-Scoring & Physical cis-Phasing Audit.

Evaluates 21 region x condition runs (16 tumour, 5 negative-control) derived from 13 unique
HCC1395/HCC1395BL BAM pairs (NCBI BioProject PRJNA489865 / SRA SRP162370; somatic truth v1.2.1; HC BED v1.2)
across Primary chr22 (1.502 Mb HC), Extended chr22 (1.890 Mb HC), and WES IM5 (1.033 Mb HC)
using GATK Mutect2 4.6.2.0, LoFreq somatic 2.1.5 (final-only VCF), and VarDictJava 1.8.4.

Outputs:
  evaluation/ledgers/e3_seqc2_summary.json
  evaluation/ledgers/e3_seqc2_63rows_dual_scoring.tsv
  evaluation/ledgers/e3_seqc2_event_ledger.tsv
"""
from __future__ import annotations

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

from src.auditor.bam_inspect import inspect_bam_locus
from src.auditor.cli import run_short_variant_audit
from src.auditor.probes import left_normalize
from src.auditor.provenance import build_run_manifest
from src.auditor.scoring import score_calls_against_truth_strict
from src.auditor.vcf_parse import PROFILES, load_vcf_calls

pysam.set_verbosity(0)


def _resolve_dir(env_key: str, probe_exe: str) -> Path | None:
    val = os.environ.get(env_key)
    if val:
        return Path(val)
    found = shutil.which(probe_exe)
    return Path(found).parent if found else None


BIO_BIN = _resolve_dir("SOMATIC_AUDIT_BIO_BIN", "samtools")
CALLER_BIN = _resolve_dir("SOMATIC_AUDIT_CALLER_BIN", "lofreq")
VD_BIN = _resolve_dir("SOMATIC_AUDIT_VARDICT_BIN", "vardict-java")
GATK_BIN = _resolve_dir("SOMATIC_AUDIT_GATK_BIN", "gatk")

SHM_E3 = Path("/dev/shm/somatic_audit_e3_tmp") if Path("/dev/shm").is_dir() else Path(tempfile.gettempdir()) / "somatic_audit_e3_tmp"
SHM_E3.mkdir(parents=True, exist_ok=True)
os.environ["TMPDIR"] = str(SHM_E3)

REF_PRIM = Path(os.environ.get("SOMATIC_AUDIT_REF_PRIMARY", str(ROOT / "data/ref/hg38_primary_only.fa")))
SEQC2_BAMS = Path(os.environ.get("SOMATIC_AUDIT_SEQC2_BAMS", str(ROOT / "data/seqc2/bams")))
SEQC2_TRUTH = Path(os.environ.get("SOMATIC_AUDIT_SEQC2_TRUTH", str(ROOT / "data/seqc2/truth")))
WORK_DIR = Path(os.environ.get("SOMATIC_AUDIT_E3_WORK", str(ROOT / "data/ismb2027_e3_work")))
OUT_DIR = ROOT / "evaluation/ledgers"


def _require_bin(bin_dir: Path | None, exe: str, env_key: str) -> Path:
    if bin_dir is not None and (bin_dir / exe).exists():
        return bin_dir / exe
    found = shutil.which(exe)
    if found:
        return Path(found)
    raise FileNotFoundError(f"Required executable '{exe}' not found on PATH; install it or set {env_key}.")


def _env_with(bin_dir: Path | None) -> dict[str, str]:
    path_parts = [str(p) for p in (bin_dir, BIO_BIN) if p is not None]
    path_parts.append(os.environ.get("PATH", ""))
    return {**os.environ, "TMPDIR": str(SHM_E3), "LC_ALL": "C", "PATH": ":".join(path_parts)}


def _ensure_dict(ref_fa: Path) -> None:
    d = ref_fa.with_suffix(".dict")
    if not d.exists():
        samtools = _require_bin(BIO_BIN, "samtools", "SOMATIC_AUDIT_BIO_BIN")
        subprocess.run([str(samtools), "dict", "-o", str(d), str(ref_fa)], check=True, env=_env_with(BIO_BIN))


def _get_bam_sm(bam_p: Path) -> str:
    with pysam.AlignmentFile(str(bam_p), "rb") as bf:
        sms = sorted({rg.get("SM", "") for rg in bf.header.get("RG", []) if rg.get("SM")})
    assert len(sms) == 1, f"Expected single SM in {bam_p}, got {sms}"
    return sms[0]


def _load_bed_intervals(hc_bed: Path) -> tuple[list[tuple[str, int, int]], float]:
    ivs: list[tuple[str, int, int]] = []
    tot_bp = 0
    for ln in hc_bed.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        p = ln.split("\t")
        s, e = int(p[1]), int(p[2])
        ivs.append((p[0], s, e))
        tot_bp += e - s
    return ivs, tot_bp / 1e6


def _in_intervals(chrom: str, pos1: int, ivs: list[tuple[str, int, int]]) -> bool:
    p0 = pos1 - 1
    return any(ic == chrom and s <= p0 < e for ic, s, e in ivs)


def _load_region_truth(
    fa: pysam.FastaFile, hc_bed: Path
) -> tuple[dict[tuple[str, int, str, str], dict[str, Any]], float, list[tuple[str, int, int]]]:
    ivs, hc_mb = _load_bed_intervals(hc_bed)
    truth: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    for vtype, fn in [
        ("SNV", "high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"),
        ("INDEL", "high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz"),
    ]:
        with gzip.open(SEQC2_TRUTH / fn, "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                cols = ln.strip().split("\t")
                c, pos1 = cols[0], int(cols[1])
                k = left_normalize(fa, c, pos1, cols[3], cols[4])
                if not _in_intervals(k[0], k[1], ivs):
                    continue
                flt = cols[6]
                tier = "HighConf" if "HighConf" in flt else ("MedConf" if "MedConf" in flt else "Other")
                truth[k] = {"tier": tier, "type": vtype, "chrom": k[0], "pos": k[1], "ref": k[2], "alt": k[3]}
    return truth, hc_mb, ivs


def _write_truth_tsv(truth_map: dict[tuple[str, int, str, str], dict[str, Any]], out_tsv: Path) -> int:
    rows = [v for v in truth_map.values() if v["tier"] == "HighConf"]
    rows.sort(key=lambda r: (r["chrom"], r["pos"], r["ref"], r["alt"]))
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["event_id", "chrom", "pos", "ref", "alt", "modality", "repeat_ctx"])
        for idx, r in enumerate(rows, 1):
            w.writerow([f"HC_{idx:03d}", r["chrom"], r["pos"], r["ref"], r["alt"], r["type"], "False"])
    return len(rows)


def _run_mutect2(t_bam: Path, n_bam: Path, bed_p: Path, pwork: Path, tag: str) -> tuple[Path, float]:
    t0 = time.perf_counter()
    raw_vcf = pwork / f"{tag}.mutect2.raw.vcf.gz"
    filt_vcf = pwork / f"{tag}.mutect2.filtered.vcf.gz"
    if not filt_vcf.exists():
        gatk = _require_bin(GATK_BIN, "gatk", "SOMATIC_AUDIT_GATK_BIN")
        t_sm = _get_bam_sm(t_bam)
        n_sm = _get_bam_sm(n_bam)
        env = _env_with(GATK_BIN)
        if not raw_vcf.exists():
            subprocess.run(
                [
                    str(gatk), "--java-options", "-Xmx4g", "Mutect2",
                    "-R", str(REF_PRIM), "-I", str(t_bam), "-I", str(n_bam),
                    "-tumor", t_sm, "-normal", n_sm, "-L", str(bed_p),
                    "--native-pair-hmm-threads", "4", "-O", str(raw_vcf),
                ],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
            )
        subprocess.run(
            [str(gatk), "--java-options", "-Xmx4g", "FilterMutectCalls", "-R", str(REF_PRIM), "-V", str(raw_vcf), "-O", str(filt_vcf)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
        )
    return filt_vcf, round(time.perf_counter() - t0, 2)


def _run_lofreq_somatic(t_bam: Path, n_bam: Path, bed_p: Path, pwork: Path, tag: str) -> tuple[Path, float]:
    t0 = time.perf_counter()
    merged = pwork / f"{tag}.lofreq_somatic.merged.vcf.gz"
    if not merged.exists():
        lofreq = _require_bin(CALLER_BIN, "lofreq", "SOMATIC_AUDIT_CALLER_BIN")
        samtools = _require_bin(BIO_BIN, "samtools", "SOMATIC_AUDIT_BIO_BIN")
        bcftools = _require_bin(BIO_BIN, "bcftools", "SOMATIC_AUDIT_BIO_BIN")
        env = _env_with(CALLER_BIN)
        tiq = SHM_E3 / f"{tag}_t.iq.bam"
        niq = SHM_E3 / f"{tag}_n.iq.bam"
        subprocess.run([str(lofreq), "indelqual", "--dindel", "-f", str(REF_PRIM), "-o", str(tiq), str(t_bam)], check=True, stderr=subprocess.DEVNULL, env=env)
        subprocess.run([str(lofreq), "indelqual", "--dindel", "-f", str(REF_PRIM), "-o", str(niq), str(n_bam)], check=True, stderr=subprocess.DEVNULL, env=env)
        subprocess.run([str(samtools), "index", str(tiq)], check=True, env=env)
        subprocess.run([str(samtools), "index", str(niq)], check=True, env=env)
        pref = pwork / f"{tag}_lf_"
        subprocess.run(
            [str(lofreq), "somatic", "-n", str(niq), "-t", str(tiq), "-f", str(REF_PRIM), "-l", str(bed_p), "--threads", "4", "--call-indels", "-o", str(pref)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
        )
        for p_rm in (tiq, niq, Path(str(tiq) + ".bai"), Path(str(niq) + ".bai")):
            p_rm.unlink(missing_ok=True)
        snv_gz = Path(f"{pref}somatic_final.snvs.vcf.gz")
        ind_gz = Path(f"{pref}somatic_final.indels.vcf.gz")
        parts = [str(p) for p in (snv_gz, ind_gz) if p.exists()]
        subprocess.run([str(bcftools), "concat", "-a", "-O", "z", "-o", str(merged), *parts], check=True, stderr=subprocess.DEVNULL, env=env)
        subprocess.run([str(bcftools), "index", "-t", str(merged)], check=True, env=env)
    return merged, round(time.perf_counter() - t0, 2)


def _run_vardict_paired(t_bam: Path, n_bam: Path, bed_p: Path, pwork: Path, tag: str) -> tuple[Path, float]:
    t0 = time.perf_counter()
    vd_vcf = pwork / f"{tag}.vardict_paired.vcf"
    if not vd_vcf.exists():
        vd_exe = _require_bin(VD_BIN, "vardict-java", "SOMATIC_AUDIT_VARDICT_BIN")
        vd_dir = vd_exe.parent
        t_sm = _get_bam_sm(t_bam)
        n_sm = _get_bam_sm(n_bam)
        cmd = (
            f"{vd_dir}/vardict-java -G {REF_PRIM} -f 0.01 -N {t_sm} -b '{t_bam}|{n_bam}' "
            f"-c 1 -S 2 -E 3 -g 4 -r 2 -Q 1 -q 20 -th 4 {bed_p} | "
            f"{vd_dir}/testsomatic.R | {vd_dir}/var2vcf_paired.pl -N '{t_sm}|{n_sm}' -f 0.01 > {vd_vcf}"
        )
        subprocess.run(cmd, shell=True, check=True, stderr=subprocess.DEVNULL, env=_env_with(vd_dir))
    return vd_vcf, round(time.perf_counter() - t0, 2)


def _inspect_intact_mnvs(raw_map: dict[tuple[str, int, str, str], dict[str, Any]], region_key: str) -> list[dict[str, Any]]:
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


def _inspect_physical_cis_phasing(fa: pysam.FastaFile) -> list[dict[str, Any]]:
    """Inspect ALL FIVE 100%-purity WGS BAMs across both SEQC2 dinucleotide cis-MNV loci."""
    checks = [
        ("Primary_chr22", SEQC2_BAMS / "SPP_30X_100pct.nondup.bam", "chr22", 20270313, "CC", "TT"),
        ("Primary_chr22", SEQC2_BAMS / "SPP_80X_100pct.nondup.bam", "chr22", 20270313, "CC", "TT"),
        ("Primary_chr22", SEQC2_BAMS / "SPP_200X_100pct.nondup.bam", "chr22", 20270313, "CC", "TT"),
        ("Extended_chr22", SEQC2_BAMS / "SPP_30X_100pct.nondup.bam", "chr22", 23573199, "AG", "TA"),
        ("Extended_chr22", SEQC2_BAMS / "SPP_80X_100pct.nondup.bam", "chr22", 23573199, "AG", "TA"),
    ]
    rows: list[dict[str, Any]] = []
    for region, bam_p, chrom, pos1, ref_s, alt_s in checks:
        p0 = pos1 - 1
        frag_obs: dict[str, set[str]] = {}
        internal_indel_frags: set[str] = set()
        with pysam.AlignmentFile(str(bam_p), "rb") as bf:
            for rec in bf.fetch(chrom, p0, p0 + 2):
                if rec.is_unmapped or rec.is_secondary or rec.is_qcfail or rec.is_duplicate or rec.is_supplementary:
                    continue
                if rec.mapping_quality < 20 or rec.mapping_quality == 255 or rec.reference_start is None or rec.reference_end is None:
                    continue
                if rec.reference_start > p0 or rec.reference_end < p0 + 2:
                    continue
                qseq = rec.query_sequence
                qqual = rec.query_qualities
                if not qseq or qqual is None:
                    continue
                mp = {rp: qp for qp, rp in rec.get_aligned_pairs(matches_only=False) if rp in (p0, p0 + 1)}
                if p0 not in mp or (p0 + 1) not in mp or mp[p0] is None or mp[p0 + 1] is None:
                    continue
                q0, q1 = mp[p0], mp[p0 + 1]
                if q1 != q0 + 1:
                    # Exclude reads with an internal insertion between pos1 and pos1+1 from intact cis-MNV counts
                    internal_indel_frags.add(rec.query_name)
                    continue
                if qqual[q0] < 20 or qqual[q1] < 20:
                    continue
                di = (qseq[q0] + qseq[q1]).upper()
                frag_obs.setdefault(rec.query_name, set()).add(di)
        ref_ref = alt_alt = alt1_ref2 = ref1_alt2 = other = discordant = 0
        for obs in frag_obs.values():
            if len(obs) > 1:
                discordant += 1
                continue
            di = next(iter(obs))
            if di == ref_s:
                ref_ref += 1
            elif di == alt_s:
                alt_alt += 1
            elif di == alt_s[0] + ref_s[1]:
                alt1_ref2 += 1
            elif di == ref_s[0] + alt_s[1]:
                ref1_alt2 += 1
            else:
                other += 1
        rows.append(
            {
                "region": region,
                "bam": bam_p.name,
                "locus": f"{chrom}:{pos1}-{pos1+1} {ref_s}>{alt_s}",
                "spanning_hc_fragments": len(frag_obs),
                "ref_ref": ref_ref,
                "alt_alt_cis": alt_alt,
                "alt1_ref2": alt1_ref2,
                "ref1_alt2": ref1_alt2,
                "other_dinuc": other,
                "discordant_mates": discordant,
                "internal_indel_fragments": len(internal_indel_frags),
            }
        )
    return rows


def build_21_pair_specs() -> list[dict[str, Any]]:
    specs: list[dict[str, Any]] = []
    rep3_n = SEQC2_BAMS / "SPP_100X_0pct_rep3_indep.nondup.bam"
    prim_bed = SEQC2_BAMS / "chr22_20p005_22_hc.bed"
    for dep in (30, 80, 200):
        for pur in (0, 10, 20, 100):
            specs.append(
                {
                    "pair_id": f"Primary_SPP_{dep}X_{pur}pct_vs_rep3",
                    "region_key": "Primary_chr22",
                    "depth": dep,
                    "purity": pur,
                    "sample_role": "negative_control" if pur == 0 else "tumor",
                    "tumor_bam": SEQC2_BAMS / f"SPP_{dep}X_{pur}pct.nondup.bam",
                    "normal_bam": rep3_n,
                    "hc_bed": prim_bed,
                }
            )
    ext_bed = SEQC2_BAMS / "chr22_22_24_hc.bed"
    for dep in (30, 80):
        for pur in (0, 10, 20, 100):
            specs.append(
                {
                    "pair_id": f"Extended_SPP_{dep}X_{pur}pct_vs_rep3",
                    "region_key": "Extended_chr22",
                    "depth": dep,
                    "purity": pur,
                    "sample_role": "negative_control" if pur == 0 else "tumor",
                    "tumor_bam": SEQC2_BAMS / f"SPP_{dep}X_{pur}pct.nondup.bam",
                    "normal_bam": rep3_n,
                    "hc_bed": ext_bed,
                }
            )
    specs.append(
        {
            "pair_id": "WES_IM5_FD_T1_vs_N1",
            "region_key": "WES_IM5",
            "depth": 0,
            "purity": 100,
            "sample_role": "tumor",
            "tumor_bam": SEQC2_BAMS / "WES_FD_T_1.nondup.bam",
            "normal_bam": SEQC2_BAMS / "WES_FD_N_1.nondup.bam",
            "hc_bed": SEQC2_BAMS / "im5_hc.bed",
        }
    )
    assert len(specs) == 21
    return specs


def main() -> int:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    _ensure_dict(REF_PRIM)

    run_id = "SOMATIC_AUDIT_E3_SEQC2_21RUNS"
    cfg = {
        "experiment": "E3_wetlab_seqc2_paired_21",
        "callers": ["gatk_mutect2", "lofreq_somatic", "vardict_paired_strong"],
        "regions": ["Primary_chr22", "Extended_chr22", "WES_IM5"],
        "normal_control_policy": "disjoint_rep3_strict_TP_eq_0",
        "hc_bed_boundary_reclamp": True,
    }
    manifest = build_run_manifest(
        run_id=run_id,
        execution_mode="fresh_extraction",
        config=cfg,
        inputs={"seqc2_source_manifest": ROOT / "manifests/seqc2_source_manifest.tsv"},
    )

    fa = pysam.FastaFile(str(REF_PRIM))
    region_truth: dict[str, tuple[dict[tuple[str, int, str, str], dict[str, Any]], float, list[tuple[str, int, int]], Path]] = {}
    for rk, bed_fn in [
        ("Primary_chr22", "chr22_20p005_22_hc.bed"),
        ("Extended_chr22", "chr22_22_24_hc.bed"),
        ("WES_IM5", "im5_hc.bed"),
    ]:
        tmap, hc_mb, ivs = _load_region_truth(fa, SEQC2_BAMS / bed_fn)
        ttsv = WORK_DIR / f"truth_{rk}.tsv"
        n_hc = _write_truth_tsv(tmap, ttsv)
        region_truth[rk] = (tmap, hc_mb, ivs, ttsv)
        print(f"[E3] {rk}: {hc_mb:.5f} Mb HC | {n_hc} HC | {sum(1 for v in tmap.values() if v['tier']=='MedConf')} MC", flush=True)

    specs = build_21_pair_specs()
    dual_rows: list[dict[str, Any]] = []
    event_ledger_rows: list[dict[str, Any]] = []
    intact_mnv_records: list[dict[str, Any]] = []
    boundary_dropped_exact = 0
    boundary_dropped_atom = 0
    primary_counts_by_caller: dict[str, Counter[str]] = {
        "gatk_mutect2": Counter(),
        "lofreq_somatic": Counter(),
        "vardict_paired_strong": Counter(),
    }

    for sp in specs:
        pid = sp["pair_id"]
        rk = sp["region_key"]
        tmap, hc_mb, ivs, ttsv = region_truth[rk]
        t_bam: Path = sp["tumor_bam"]
        n_bam: Path = sp["normal_bam"]
        hc_bed: Path = sp["hc_bed"]
        role: str = sp["sample_role"]
        t_sm = _get_bam_sm(t_bam)
        n_sm = _get_bam_sm(n_bam)
        pwork = WORK_DIR / pid
        pwork.mkdir(exist_ok=True)

        m2_vcf, _ = _run_mutect2(t_bam, n_bam, hc_bed, pwork, pid)
        lf_vcf, _ = _run_lofreq_somatic(t_bam, n_bam, hc_bed, pwork, pid)
        vd_vcf, _ = _run_vardict_paired(t_bam, n_bam, hc_bed, pwork, pid)

        caller_jobs = [
            ("gatk_mutect2", m2_vcf, PROFILES["mutect2_pass"], t_sm, n_sm),
            ("lofreq_somatic", lf_vcf, PROFILES["lofreq_somatic"], None, None),
            ("vardict_paired_strong", vd_vcf, PROFILES["vardict_paired_strong"], t_sm, n_sm),
        ]
        for cname, vcf_p, prof, ts, ns in caller_jobs:
            raw_m, ex_set, at_set, _ = load_vcf_calls(vcf_p, fa, prof, tumor_sample=ts, normal_sample=ns)
            # Re-clamp normalised & atomised calls strictly to the identical HC BED intervals
            ex_clamped = {k for k in ex_set if _in_intervals(k[0], k[1], ivs)}
            at_clamped = {k for k in at_set if _in_intervals(k[0], k[1], ivs)}
            boundary_dropped_exact += len(ex_set) - len(ex_clamped)
            boundary_dropped_atom += len(at_set) - len(at_clamped)

            sc_ex = score_calls_against_truth_strict(ex_clamped, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)["raw_or_native_paired"]
            sc_at = score_calls_against_truth_strict(at_clamped, sample_role=role, tumor_truth_map=tmap, callable_hc_mb=hc_mb)["raw_or_native_paired"]

            for mn in _inspect_intact_mnvs(raw_m, rk):
                intact_mnv_records.append(
                    {
                        "pair_id": pid,
                        "region_key": rk,
                        "sample_role": role,
                        "caller": cname,
                        "locus": mn["locus"],
                        "passes_profile": bool(mn["passes_profile"]),
                        "filters": mn["filters"],
                    }
                )

            n_hc_val = int(sc_ex.get("n_highconf", 0)) if role == "tumor" else 0
            dual_rows.append(
                {
                    "pair_id": pid,
                    "region_key": rk,
                    "depth": sp["depth"],
                    "purity": sp["purity"],
                    "sample_role": role,
                    "tumor_bam": t_bam.name,
                    "normal_bam": n_bam.name,
                    "callable_hc_mb": round(hc_mb, 5),
                    "caller": cname,
                    "n_hc": n_hc_val,
                    "exact_tp": int(sc_ex["tp_highconf"]),
                    "atomised_tp": int(sc_at["tp_highconf"]),
                    "exact_recall_pct": round(100.0 * sc_ex["tp_highconf"] / n_hc_val, 2) if n_hc_val > 0 else None,
                    "atomised_recall_pct": round(100.0 * sc_at["tp_highconf"] / n_hc_val, 2) if n_hc_val > 0 else None,
                    "exact_fp": int(sc_ex["confirmed_somatic_fp"]),
                    "atomised_fp": int(sc_at["confirmed_somatic_fp"]),
                    "exact_fp_per_mb": round(float(sc_ex["confirmed_somatic_fp_per_mb"]), 2),
                    "atomised_fp_per_mb": round(float(sc_at["confirmed_somatic_fp_per_mb"]), 2),
                }
            )

            if role == "tumor":
                aud = run_short_variant_audit(
                    fasta_path=REF_PRIM,
                    truth_path=ttsv,
                    vcf_path=vcf_p,
                    bam_path=t_bam,
                    profile=prof,
                    tumor_sample=ts,
                    normal_sample=ns,
                    run_id=f"{run_id}_{pid}_{cname}",
                )
                assert sum(aud["primary_label_counts"].values()) == n_hc_val
                for ev in aud["events"]:
                    pl = ev["primary_attribution_label"]
                    primary_counts_by_caller[cname][pl] += 1
                    event_ledger_rows.append(
                        {
                            "pair_id": pid,
                            "region_key": rk,
                            "depth": sp["depth"],
                            "purity": sp["purity"],
                            "caller": cname,
                            "truth_event_id": ev["event_id"],
                            "locus": f"{ev['chrom']}:{ev['pos']} {ev['ref']}>{ev['alt']}",
                            "called_exact": int(ev["layer4_called_exact"]),
                            "called_atomised": int(ev["layer4_called_atomised"]),
                            "bam_hc_fragments": int(ev["bam_ao_highconf_fragments"] or 0),
                            "parent_cis_hc_fragments": int(ev.get("parent_cis_highconf_fragments") or 0),
                            "primary_attribution_label": pl,
                            "secondary_observations": ";".join(ev["secondary_observations"]),
                            "phase_evidence_status": ev["phase_evidence_status"],
                        }
                    )

    cis_rows = _inspect_physical_cis_phasing(fa)
    fa.close()

    # Write TSV ledgers
    dual_tsv = OUT_DIR / "e3_seqc2_63rows_dual_scoring.tsv"
    with dual_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dual_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(dual_rows)

    ledger_tsv = OUT_DIR / "e3_seqc2_event_ledger.tsv"
    with ledger_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(event_ledger_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(event_ledger_rows)

    sec_rows = [r for r in event_ledger_rows if r["secondary_observations"]]
    fp_changed = sum(1 for r in dual_rows if r["exact_fp"] != r["atomised_fp"])
    mnv_passing = [r for r in intact_mnv_records if r["passes_profile"]]

    summary = {
        "run_manifest": manifest,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "n_runs": 21,
        "n_tumor_runs": 16,
        "n_negative_control_runs": 5,
        "n_unique_bam_pairs": 13,
        "hc_bed_boundary_reclamp": {
            "dropped_exact_calls_outside_hc_bed": boundary_dropped_exact,
            "dropped_atomised_calls_outside_hc_bed": boundary_dropped_atom,
        },
        "dual_scoring_fp_changed_rows": fp_changed,
        "intact_mnv_audit": {
            "total_candidates": len(intact_mnv_records),
            "passing_candidates": len(mnv_passing),
            "filtered_candidates": len(intact_mnv_records) - len(mnv_passing),
            "records": intact_mnv_records,
        },
        "physical_cis_phasing_bam_evidence_all5_100pct": cis_rows,
        "event_ledger_unique_key_audit": {
            "n_unique_primary_rows": len(event_ledger_rows),
            "primary_counts_by_caller": {k: dict(v) for k, v in primary_counts_by_caller.items()},
            "n_rows_with_secondary_observations": len(sec_rows),
            "secondary_observation_rows": sec_rows,
        },
        "dual_scoring_63_rows": dual_rows,
    }
    out_json = OUT_DIR / "e3_seqc2_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    shutil.rmtree(SHM_E3, ignore_errors=True)
    print(f"[E3 COMPLETE] 21 pairs | 63 dual rows | {len(event_ledger_rows)} unique primary rows | {len(cis_rows)} cis-phasing BAMs | {summary['elapsed_seconds']}s")
    print("  Boundary drops (exact/atom):", boundary_dropped_exact, boundary_dropped_atom)
    print("  Primary counts by caller:", {k: dict(v) for k, v in primary_counts_by_caller.items()})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
