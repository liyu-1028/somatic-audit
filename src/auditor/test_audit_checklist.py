#!/usr/bin/env python3
"""Comprehensive verification suite for the ISMB/ECCB 2027 Experiment Rerun Audit Checklist.

Covers:
  1. Single-entry routing, legacy-vs-fresh separation, code/config digest & missing-checkpoint fail-loud.
  2. Section 2.1 4-row competitive tie/ordering counterexample (0/0, 1/1, 1/2, 2/1).
  3. Section 2.2 independent rejection encoding (None vs 0), non-circular L3a/L3b fallback,
     and BAM high-confidence + paired-end fragment deduplication (5x MAPQ=0 -> hc=0; R1+R2 overlap -> 1 frag).
  4. Section 3 5-state pre-threshold AF x QUAL & 4-cell Support x Detection conservation.
  5. Section 4 multi-sample VCF column-swap invariance, PASS vs UNFILTERED vs FILTERED,
     and 0% negative-control tumour-truth-coincidence counterexample (TP=0, FP=1).
  6. Section 2.1 & 2.3 decoupled probe ablation on the 100 development PoN loci (6.78M wildtype reads,
     separating competition rule, homology guard, repeat mask, and flank length 12/15/18) PLUS
     an 80-indel strictly held-out positive & negative validation set (40 INS + 40 DEL across
     repeat and non-repeat regions, zero locus/window overlap with the 100 dev loci).
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import json
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.attribution import attribute_short_variant
from src.auditor.bam_inspect import inspect_bam_locus
from src.auditor.cli import run_short_variant_audit
from src.auditor import probes as probes_mod
from src.auditor.probes import (
    build_variant_probe,
    classify_read_competitive,
    classify_read_legacy_cli,
    cpp_accelerator_available,
    evaluate_probe_homology_guard,
    get_cpp_execution_count,
    left_normalize,
    load_reference_search_segments,
    scan_fastq_probes,
)
from src.auditor.provenance import (
    AUDITOR_VERSION,
    CheckpointDigestMismatchError,
    MissingCheckpointError,
    compute_auditor_code_sha256,
    strict_aggregate_checkpoints,
)
from src.auditor.scoring import (
    compute_support_detection_table,
    decompose_prethreshold_af_qual,
    score_calls_against_truth_strict,
)
from src.auditor.vcf_parse import AmbiguousSampleColumnError, PROFILES, load_vcf_calls

pysam.set_verbosity(0)


def _mutate_n(seq: str, n_mm: int) -> str:
    sub = {"A": "C", "C": "G", "G": "T", "T": "A"}
    chars = list(seq)
    for i in range(n_mm):
        chars[i] = sub[chars[i]]
    return "".join(chars)


def run_synthetic_counterexample_tests(tmp: Path, *, require_cpp: bool = False) -> dict[str, Any]:
    out: dict[str, Any] = {}

    # Build a synthetic indexed FASTA with a tandem-repeat exact-collision locus + clean locus
    fa_path = tmp / "toy.fa"
    # Locus 1 (pos 101, 1-based): tandem repeat "GGGGGTGGA" x 3 -> deleting 1 copy collides with wildtype!
    left_ctx = "ACGTTGCATGCA" * 8  # 96 bp
    rep_block = "CGCTGCCGGAAGT" + ("GGGGGTGGA" * 3) + "GGGCATGCCAATT"
    mid_ctx = "TTAGCGATCGAT" * 10  # 120 bp
    clean_block = "GCTAGCTAGCTAG" + "C" + "TAGCTAGCATCG"
    tail_ctx = "ATCGATCGATCG" * 10
    chrom_seq = left_ctx + rep_block + mid_ctx + clean_block + tail_ctx
    fa_path.write_text(f">chrToy\n{chrom_seq}\n", encoding="utf-8")
    pysam.faidx(str(fa_path))
    fa = pysam.FastaFile(str(fa_path))

    # --- 1. Section 2.1 Four-Row Competitive Counterexample Table ---
    lf = "ACGTACGTACGT"
    rf = "TGCATGCATGCA"
    pr_dummy = {
        "event_id": "TIE_TEST",
        "left_flank": lf,
        "right_flank": rf,
        "left_len": 12,
        "right_len": 12,
        "ref": "G",
        "alt": "A",
        "ref_probe": lf + "G" + rf,
        "alt_probe": lf + "A" + rf,
        "alt_probe_len": 25,
    }
    table_2_1 = []
    for ref_mm, alt_mm, expected_new in [
        (0, 0, "AMBIGUOUS"),
        (1, 1, "AMBIGUOUS"),
        (1, 2, "REF"),
        (2, 1, "ALT"),
    ]:
        win_ref = _mutate_n(lf, ref_mm) + "G" + rf
        win_alt = _mutate_n(lf, alt_mm) + "A" + rf
        artificial_read = "TTTT" + win_ref + "CCCC" + win_alt + "GGGG"
        legacy_call = classify_read_legacy_cli(artificial_read, pr_dummy, max_flank_mm=2)
        new_call, obs_rmm, obs_amm = classify_read_competitive(artificial_read, lf, "G", "A", rf, max_flank_mm=2)
        assert legacy_call in ("EXACT_ALT", "FUZZY_ALT"), f"Expected legacy ALT hit, got {legacy_call}"
        assert (obs_rmm, obs_amm) == (ref_mm, alt_mm), f"Expected {(ref_mm, alt_mm)}, got {(obs_rmm, obs_amm)}"
        assert new_call == expected_new, f"Row {ref_mm}/{alt_mm}: expected {expected_new}, got {new_call}"
        table_2_1.append(
            {
                "ref_alt_mm": f"{ref_mm}/{alt_mm}",
                "legacy_cli_counts_alt": True,
                "legacy_raw_label": legacy_call,
                "new_competitive_label": new_call,
            }
        )
    out["test_2_1_competitive_counterexamples"] = {"passed": True, "rows": table_2_1}

    # --- 1b. Bit-exact parity between C++ _fast_probe accelerator and pure-Python oracle (+ None fallback) ---
    parity_fq = tmp / "parity.fastq"
    with parity_fq.open("w", encoding="utf-8") as pfh:
        for i_row, (rm, am) in enumerate([(0, 0), (1, 1), (1, 2), (2, 1), (0, 2), (2, 0)]):
            w_r = _mutate_n(lf, rm) + "G" + rf
            w_a = _mutate_n(lf, am) + "A" + rf
            rseq = "TTTT" + w_r + "CCCC" + w_a + "GGGG"
            pfh.write(f"@pf_{i_row}/1\n{rseq}\n+\n{'I'*len(rseq)}\n")
    res_py = scan_fastq_probes([parity_fq], [pr_dummy], probe_mode="competitive_fuzzy", max_flank_mm=2, also_compute_legacy=True, force_python=True)
    if cpp_accelerator_available():
        cpp_before = get_cpp_execution_count()
        res_cpp = scan_fastq_probes([parity_fq], [pr_dummy], probe_mode="competitive_fuzzy", max_flank_mm=2, also_compute_legacy=True, force_python=False)
        cpp_after = get_cpp_execution_count()
        assert cpp_after == cpp_before + 1, f"Expected actual C++ _fast_probe execution, counter delta={cpp_after - cpp_before}"
        assert res_cpp == res_py, f"C++ vs Python probe mismatch:\nCPP={res_cpp}\nPY={res_py}"
        out["test_cpp_vs_python_bit_exact_parity"] = {
            "passed": True,
            "skipped": False,
            "cpp_executed": True,
            "cpp_calls_delta": cpp_after - cpp_before,
            "status": "verified_cpp_vs_python",
        }
    else:
        if require_cpp:
            raise RuntimeError("Compiled C++ _fast_probe binary is missing under --require-cpp acceptance mode.")
        out["test_cpp_vs_python_bit_exact_parity"] = {
            "passed": True,
            "skipped": True,
            "cpp_executed": False,
            "cpp_calls_delta": 0,
            "status": "skipped_missing_cpp_binary",
            "reason": "Compiled _fast_probe binary not present; C++ parity skipped.",
        }

    # Verify graceful pure-Python fallback when _scan_with_cpp_accelerator returns None
    orig_cpp_fn = probes_mod._scan_with_cpp_accelerator
    try:
        probes_mod._scan_with_cpp_accelerator = lambda *a, **kw: None  # type: ignore[assignment]
        res_fallback = scan_fastq_probes([parity_fq], [pr_dummy], probe_mode="competitive_fuzzy", max_flank_mm=2, also_compute_legacy=True, force_python=False)
        assert res_fallback == res_py, "Fallback path when _scan_with_cpp_accelerator returns None diverged from pure Python!"
    finally:
        probes_mod._scan_with_cpp_accelerator = orig_cpp_fn
    out["test_cpp_none_fallback_to_python"] = {"passed": True}

    # --- 2. Section 1 Single-Entry Routing & Rejection Encoding (Section 2.2) ---
    rep_pos1 = len(left_ctx) + len("CGCTGCCGGAAG") + 1  # 'T' before GGGGGTGGA
    assert chrom_seq[rep_pos1 - 1 : rep_pos1 - 1 + 10] == "TGGGGGTGGA"
    truth_tsv = tmp / "truth.tsv"
    truth_tsv.write_text(
        "event_id\tchrom\tpos\tref\talt\texpected_vaf\n"
        f"EV_REP\tchrToy\t{rep_pos1}\tTGGGGGTGGA\tT\t0.10\n",
        encoding="utf-8",
    )
    # Wildtype-only FASTQ containing 5 reads truncated across the tandem repeat (triggers legacy exact FP!)
    trunc_wt = chrom_seq[rep_pos1 - 1 - 12 : rep_pos1 - 1 - 12 + 25]  # exact 25-bp match to alt_probe in wildtype!
    fq1 = tmp / "wt_R1.fastq"
    with fq1.open("w", encoding="utf-8") as fh:
        for i in range(5):
            fh.write(f"@wt_frag_{i}/1\n{trunc_wt}\n+\n{'I'*len(trunc_wt)}\n")

    # Empty BAM & empty VCF + Layer2 injected=True -> tests that rejected probe does NOT fabricate confirmed dropout!
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chrToy", "LN": len(chrom_seq)}]})
    empty_bam = tmp / "empty.bam"
    with pysam.AlignmentFile(str(empty_bam), "wb", header=hdr) as _:
        pass
    pysam.index(str(empty_bam))

    empty_vcf = tmp / "empty.vcf"
    empty_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chrToy,length={len(chrom_seq)}>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        encoding="utf-8",
    )
    l2_json = tmp / "l2.json"
    l2_json.write_text(json.dumps({"EV_REP": True}), encoding="utf-8")

    # Run via programmatic entrypoint
    prog_rep = run_short_variant_audit(
        fasta_path=fa_path,
        truth_path=truth_tsv,
        vcf_path=empty_vcf,
        bam_path=empty_bam,
        fastq_paths=[fq1],
        layer2_path=l2_json,
        profile=PROFILES["lofreq_op_a"],
        probe_mode="guarded_competitive",
        run_id="unit_route_check",
    )
    # Run via top-level audit_cli.py subprocess
    cli_json_p = tmp / "cli_out.json"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "audit_cli.py"),
            "--fasta",
            str(fa_path),
            "--truth",
            str(truth_tsv),
            "--vcf",
            str(empty_vcf),
            "--bam",
            str(empty_bam),
            "--fastq",
            str(fq1),
            "--layer2-log",
            str(l2_json),
            "--profile",
            "lofreq_op_a",
            "--probe-mode",
            "guarded_competitive",
            "--run-id",
            "unit_route_check",
            "--out",
            str(cli_json_p),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    cli_rep = json.loads(cli_json_p.read_text(encoding="utf-8"))

    # Also compare legacy_cli mode on exact same inputs -> shows legacy_cli falsely counts 5 ALT reads!
    legacy_mode_rep = run_short_variant_audit(
        fasta_path=fa_path,
        truth_path=truth_tsv,
        vcf_path=empty_vcf,
        bam_path=empty_bam,
        fastq_paths=[fq1],
        layer2_path=l2_json,
        profile=PROFILES["lofreq_op_a"],
        probe_mode="legacy_cli",
        run_id="unit_legacy_check",
    )
    assert legacy_mode_rep["events"][0]["fastq_accepted_alt_reads"] == 5
    ev_prog = prog_rep["events"][0]
    ev_cli = cli_rep["events"][0]
    assert ev_prog["fastq_status"] == "rejected_homology"
    assert ev_prog["fastq_accepted_alt_reads"] is None
    assert ev_prog["fastq_accepted_alt_fragments"] is None
    assert "physical_stochastic_dropout" not in ev_prog["attribution_labels"], (
        f"Rejected probe must NEVER fabricate physical_stochastic_dropout: {ev_prog['attribution_labels']}"
    )
    assert ev_prog["l3a_vs_l3b_relation"] == "l3a_rejected_fallback_to_bam"
    # Verify programmatic & CLI parity + code provenance
    code_sha, _ = compute_auditor_code_sha256()
    assert prog_rep["run_manifest"]["code_sha256"] == cli_rep["run_manifest"]["code_sha256"] == code_sha
    assert prog_rep["run_manifest"]["config_digest"] == cli_rep["run_manifest"]["config_digest"]
    assert ev_prog["attribution_labels"] == ev_cli["attribution_labels"]
    out["test_1_and_2_2_routing_and_rejection"] = {
        "passed": True,
        "auditor_version": AUDITOR_VERSION,
        "code_sha256": code_sha,
        "legacy_false_alt_reads": legacy_mode_rep["events"][0]["fastq_accepted_alt_reads"],
        "guarded_fastq_status": ev_prog["fastq_status"],
        "guarded_accepted_alt_fragments": ev_prog["fastq_accepted_alt_fragments"],
        "guarded_attribution_labels": ev_prog["attribution_labels"],
        "l3a_vs_l3b_relation": ev_prog["l3a_vs_l3b_relation"],
    }

    # --- 3. Section 1 Missing & Stale Checkpoint Fail-Loud ---
    ckpt_d = tmp / "ckpts"
    ckpt_d.mkdir()
    (ckpt_d / "S1.json").write_text(json.dumps({"status": "complete", "config_digest": "abc"}), encoding="utf-8")
    (ckpt_d / "S2.json").write_text(json.dumps({"status": "complete", "config_digest": "abc"}), encoding="utf-8")
    caught_missing = False
    try:
        strict_aggregate_checkpoints(["S1", "S2", "S3_MISSING"], ckpt_d, required_config_digest="abc")
    except MissingCheckpointError as exc:
        caught_missing = "S3_MISSING" in str(exc)
    assert caught_missing, "Failed to catch missing checkpoint S3_MISSING"

    caught_stale = False
    try:
        strict_aggregate_checkpoints(["S1", "S2"], ckpt_d, required_config_digest="new_threshold_digest")
    except CheckpointDigestMismatchError:
        caught_stale = True
    assert caught_stale, "Failed to catch stale config_digest after threshold change"
    out["test_1_checkpoint_fail_loud"] = {"passed": True}

    # --- 4. Section 2.2 BAM High-Confidence & Paired-End Fragment Deduplication ---
    clean_pos1 = len(left_ctx) + len(rep_block) + len(mid_ctx) + len("GCTAGCTAGCTAG") + 1
    assert chrom_seq[clean_pos1 - 1] == "C"
    bam_test_p = tmp / "bam_hc_test.bam"
    unsorted_p = tmp / "bam_hc_unsorted.bam"
    mut_win_start0 = clean_pos1 - 1 - 10
    mut_seq = list(chrom_seq[mut_win_start0 : mut_win_start0 + 30])
    mut_seq[10] = "A"  # C > A SNV at clean_pos1
    mut_seq_s = "".join(mut_seq)
    wt_seq_s = chrom_seq[mut_win_start0 : mut_win_start0 + 30]

    with pysam.AlignmentFile(str(unsorted_p), "wb", header=hdr) as out_b:
        # 5 MAPQ=0 ALT reads (distinct fragments)
        for i in range(5):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"mq0_frag_{i}"
            a.query_sequence = mut_seq_s
            a.flag = 0
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 0
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)
        # 1 overlapping high-confidence pair (R1 and R2 share QNAME 'hc_overlap_pair', both ALT, MAPQ=60)
        for mate_flag in (99, 147):
            a = pysam.AlignedSegment(hdr)
            a.query_name = "hc_overlap_pair"
            a.query_sequence = mut_seq_s
            a.flag = mate_flag
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 60
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)
        # 1 discordant overlapping pair (R1=ALT, R2=REF)
        for mate_flag, s_use in ((99, mut_seq_s), (147, wt_seq_s)):
            a = pysam.AlignedSegment(hdr)
            a.query_name = "discordant_pair"
            a.query_sequence = s_use
            a.flag = mate_flag
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 60
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)

    pysam.sort("-o", str(bam_test_p), str(unsorted_p))
    pysam.index(str(bam_test_p))
    with pysam.AlignmentFile(str(bam_test_p), "rb") as bf:
        # First test 5x MAPQ=0 alone by setting min_highconf_mapq=20:
        b_res = inspect_bam_locus(bf, fa, "chrToy", clean_pos1, "C", "A", min_highconf_mapq=20, min_highconf_baseq=20)
    # Total reads = 5 (mq0) + 2 (hc overlap) + 2 (discordant) = 9 reads, 7 fragments
    # ALT reads = 5 (mq0) + 2 (hc overlap) + 1 (discordant R1) = 8 reads
    # Clean ALT fragments = 5 (mq0) + 1 (hc overlap) = 6 fragments; HIGHCONF ALT reads = 3 (2 overlap + 1 disc),
    # HIGHCONF clean ALT fragments = 1 (ONLY 'hc_overlap_pair'!)
    assert b_res["bam_dp"] == 9
    assert b_res["bam_dp_fragments"] == 7
    assert b_res["bam_ao_fragments"] == 6
    assert b_res["bam_ao_highconf_fragments"] == 1, f"Expected 1 clean highconf fragment, got {b_res}"
    assert b_res["bam_overlapping_pair_fragments"] == 2
    assert b_res["bam_discordant_pair_fragments"] == 1

    # Also test pure 5x MAPQ=0 counterexample from Section 2.2
    mq0_only_p = tmp / "mq0_only.bam"
    with pysam.AlignmentFile(str(unsorted_p), "wb", header=hdr) as out_b:
        for i in range(5):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"only_mq0_{i}"
            a.query_sequence = mut_seq_s
            a.flag = 0
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 0
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)
    pysam.sort("-o", str(mq0_only_p), str(unsorted_p))
    pysam.index(str(mq0_only_p))
    with pysam.AlignmentFile(str(mq0_only_p), "rb") as bf:
        b_mq0 = inspect_bam_locus(bf, fa, "chrToy", clean_pos1, "C", "A")
    assert b_mq0["bam_ao"] == 5 and b_mq0["bam_mapq0_frac_alt"] == 1.0
    assert b_mq0["bam_ao_highconf_reads"] == 0 and b_mq0["bam_ao_highconf_fragments"] == 0
    out["test_2_2_bam_highconf_and_fragments"] = {"passed": True, "mixed_bam": b_res, "pure_mq0_bam": b_mq0}

    # --- 5. Section 4 Multi-Sample VCF Column Swap & FILTER States ---
    vcf_header_base = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chrToy,length={len(chrom_seq)}>\n"
        '##FILTER=<ID=weak_evidence,Description="Weak somatic support">\n'
        '##INFO=<ID=TLOD,Number=A,Type=Float,Description="Tumor LOD">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
    )
    t_col = "0/1:80,0,20:0.00,0.20:100"
    n_col = "0/0:100,0,0:0.00,0.00:100"
    p_tn = tmp / "paired_tn.vcf"
    p_nt = tmp / "paired_nt.vcf"
    p_tn.write_text(
        vcf_header_base
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR_SM\tNORMAL_SM\n"
        + f"chrToy\t{clean_pos1}\t.\tC\tG,A\t.\tPASS\tTLOD=1.2,18.5\tGT:AD:AF:DP\t{t_col}\t{n_col}\n"
        + f"chrToy\t{clean_pos1 + 5}\t.\tT\tC\t25.0\t.\t.\tGT:AD:AF:DP\t0/1:90,10:0.10:100\t0/0:100,0:0.00:100\n"
        + f"chrToy\t{clean_pos1 + 9}\t.\tG\tA\t.\tweak_evidence\tTLOD=2.1\tGT:AD:AF:DP\t0/1:97,3:0.03:100\t0/0:100,0:0.00:100\n",
        encoding="utf-8",
    )
    p_nt.write_text(
        vcf_header_base
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL_SM\tTUMOR_SM\n"
        + f"chrToy\t{clean_pos1}\t.\tC\tG,A\t.\tPASS\tTLOD=1.2,18.5\tGT:AD:AF:DP\t{n_col}\t{t_col}\n"
        + f"chrToy\t{clean_pos1 + 5}\t.\tT\tC\t25.0\t.\t.\tGT:AD:AF:DP\t0/0:100,0:0.00:100\t0/1:90,10:0.10:100\n"
        + f"chrToy\t{clean_pos1 + 9}\t.\tG\tA\t.\tweak_evidence\tTLOD=2.1\tGT:AD:AF:DP\t0/0:100,0:0.00:100\t0/1:97,3:0.03:100\n",
        encoding="utf-8",
    )
    caught_ambig = False
    try:
        load_vcf_calls(p_tn, fa, PROFILES["mutect2_pass"])
    except AmbiguousSampleColumnError:
        caught_ambig = True
    assert caught_ambig, "Must reject multi-sample VCF without --tumor-sample"

    prof_m2_af4 = PROFILES["mutect2_pass"]
    m_tn, ce_tn, ca_tn, _ = load_vcf_calls(p_tn, fa, prof_m2_af4, tumor_sample="TUMOR_SM", normal_sample="NORMAL_SM")
    m_nt, ce_nt, ca_nt, _ = load_vcf_calls(p_nt, fa, prof_m2_af4, tumor_sample="TUMOR_SM", normal_sample="NORMAL_SM")
    assert m_tn == m_nt and ce_tn == ce_nt and ca_tn == ca_nt, "Swapping TUMOR/NORMAL columns altered VCF parsing!"
    k_main = ("chrToy", clean_pos1, "C", "A")
    assert m_tn[k_main]["af"] == 0.20 and m_tn[k_main]["ao"] == 20 and m_tn[k_main]["qual"] == 18.5
    assert m_tn[k_main]["filter_state"] == "PASS"
    assert m_tn[("chrToy", clean_pos1 + 5, "T", "C")]["filter_state"] == "UNFILTERED"
    assert m_tn[("chrToy", clean_pos1 + 9, "G", "A")]["filter_state"] == "FILTERED"
    out["test_4_vcf_sample_swap_and_filters"] = {"passed": True, "multiallelic_entry": m_tn[k_main]}

    # --- 6. Section 4 0% Negative-Control Counterexample (Tumour-Truth Coincidence -> TP=0, FP=1) ---
    tum_truth = {("chr22", 20270313, "C", "T"): {"tier": "HighConf", "type": "SNV"}}
    neg_calls = {("chr22", 20270313, "C", "T")}
    sc_neg = score_calls_against_truth_strict(
        neg_calls,
        sample_role="negative_control",
        tumor_truth_map=tum_truth,
        callable_hc_mb=1.50165,
    )
    assert sc_neg["raw_or_native_paired"]["tp_highconf"] == 0
    assert sc_neg["raw_or_native_paired"]["confirmed_somatic_fp"] == 1
    assert sc_neg["raw_or_native_paired"]["coincident_with_tumor_truth_loci"] == 1
    out["test_4_zero_pct_negctrl_scoring"] = {"passed": True, "result": sc_neg["raw_or_native_paired"]}

    # --- 6b. Mutually-exclusive primary label conservation & equivalent intact MNV representation ---
    c_base = chrom_seq[clean_pos1 - 1 : clean_pos1 + 1]
    alt_mnv = ("A" if c_base[0] != "A" else "T") + ("T" if c_base[1] != "T" else "A")
    p_mnv_truth = tmp / "mnv_truth.tsv"
    p_mnv_truth.write_text(
        "event_id\tchrom\tpos\tref\talt\n"
        f"SNV1\tchrToy\t{clean_pos1}\t{c_base[0]}\t{alt_mnv[0]}\n"
        f"SNV2\tchrToy\t{clean_pos1+1}\t{c_base[1]}\t{alt_mnv[1]}\n",
        encoding="utf-8",
    )
    p_mnv_vcf = tmp / "intact_mnv.vcf"
    p_mnv_vcf.write_text(
        vcf_header_base
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR_SM\tNORMAL_SM\n"
        + f"chrToy\t{clean_pos1}\t.\t{c_base}\t{alt_mnv}\t.\tPASS\tTLOD=25.0\tGT:AD:AF:DP\t0/1:80,20:0.20:100\t0/0:100,0:0.00:100\n",
        encoding="utf-8",
    )
    aud_mnv = run_short_variant_audit(
        fasta_path=fa_path,
        truth_path=p_mnv_truth,
        vcf_path=p_mnv_vcf,
        profile=PROFILES["mutect2_pass"],
        tumor_sample="TUMOR_SM",
        normal_sample="NORMAL_SM",
    )
    assert sum(aud_mnv["primary_label_counts"].values()) == 2
    assert aud_mnv["primary_label_counts"].get("representation_mismatch_equivalent_called") == 2
    assert aud_mnv["n_called_exact"] == 0 and aud_mnv["n_called_atomised"] == 2
    out["test_5_primary_label_conservation_and_mnv_rep"] = {
        "passed": True,
        "primary_label_counts": aud_mnv["primary_label_counts"],
        "n_called_exact": aud_mnv["n_called_exact"],
        "n_called_atomised": aud_mnv["n_called_atomised"],
    }

    # --- 6c. Constituent recovery with zero spanning cis fragments must report phase_unknown ---
    ev_mnv_base = {
        "modality": "MNV",
        "layer4_called_exact": False,
        "layer4_called_atomised": True,
        "layer4_raw_emitted": False,
        "layer4_raw_passed": False,
        "layer4_equivalent_parents": [],
    }
    attr_cis0 = attribute_short_variant(
        {**ev_mnv_base, "l3b": {"bam_dp_fragments": 20, "bam_ao_fragments": 0, "bam_ao_highconf_fragments": 0, "bam_cis_highconf_fragments": 0}},
        has_l3a=False,
        has_l3b=True,
        has_l2=False,
        profile=PROFILES["mutect2_pass"],
    )
    attr_cis2 = attribute_short_variant(
        {**ev_mnv_base, "l3b": {"bam_dp_fragments": 20, "bam_ao_fragments": 2, "bam_ao_highconf_fragments": 2, "bam_cis_highconf_fragments": 2}},
        has_l3a=False,
        has_l3b=True,
        has_l2=False,
        profile=PROFILES["mutect2_pass"],
    )
    assert attr_cis0["primary_label"] == "representation_mismatch_equivalent_called"
    assert attr_cis0["confidence"] == "confirmed"
    assert attr_cis0["confidence_scope"] == "constituent_or_equivalent_record_recovery_only"
    assert attr_cis0["phase_evidence_status"] == "phase_unknown_no_spanning_cis_fragments"
    assert attr_cis2["primary_label"] == "representation_mismatch_equivalent_called"
    assert attr_cis2["phase_evidence_status"] == "cis_spanning_fragments_observed"
    out["test_5b_constituent_recovery_phase_unknown"] = {
        "passed": True,
        "cis0_phase_status": attr_cis0["phase_evidence_status"],
        "cis2_phase_status": attr_cis2["phase_evidence_status"],
        "confidence_scope": attr_cis0["confidence_scope"],
    }

    # --- 7. Section 3 5-State AF x QUAL & 4-Cell Support x Detection ---
    afq = decompose_prethreshold_af_qual(
        [
            {"qual": 30.0, "af": 0.05},  # pass both
            {"qual": 25.0, "af": 0.025},  # fail AF only
            {"qual": 12.0, "af": 0.06},  # fail QUAL only
            {"qual": 10.0, "af": 0.015},  # fail both
            None,  # not emitted!
        ],
        min_qual=20.0,
        min_af=0.04,
    )
    assert all(v == 1 for v in afq["counts"].values())
    sd_tab = compute_support_detection_table(
        [
            {"event_id": "e1", "sup": 5, "st": "evaluated_accepted", "det": True},
            {"event_id": "e2", "sup": 4, "st": "evaluated_accepted", "det": False},
            {"event_id": "e3", "sup": 0, "st": "evaluated_accepted", "det": False},
            {"event_id": "e4", "sup": None, "st": "rejected_homology", "det": True},
        ],
        support_field="sup",
        status_field="st",
        detected_field="det",
    )
    assert sd_tab["n_all_truth"] == 4 and sd_tab["n_evaluable"] == 3
    assert sd_tab["rates"]["overall_recall_all_truth"] == 0.5
    assert sd_tab["rates"]["conditional_recall_given_support"] == 0.5
    out["test_3_accounting_tables"] = {"passed": True, "af_qual_5state": afq, "support_detection": sd_tab}

    fa.close()
    return out


def _scan_pon_pair_worker(args: tuple[list[Path], list[dict[str, Any]], dict[str, dict[str, Any]], bool]) -> dict[str, dict[str, Any]]:
    fqs, probes, guard_map, also_legacy = args
    return scan_fastq_probes(
        fqs,
        probes,
        probe_mode="guarded_competitive",
        max_flank_mm=2,
        guard_map=guard_map,
        also_compute_legacy=also_legacy,
    )


def _merge_per_pair_scans(pair_results: list[dict[str, dict[str, Any]]], probes: list[dict[str, Any]], guard_map: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Sum disjoint per-sample FASTQ pair counts (fragments across distinct samples are disjoint)."""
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
    merged: dict[str, dict[str, Any]] = {}
    for pr in probes:
        eid = pr["event_id"]
        first = pair_results[0][eid]
        acc: dict[str, Any] = {
            "probe_mode": first["probe_mode"],
            "fastq_status": first["fastq_status"],
            "rejection_reason": first["rejection_reason"],
            "guard": guard_map.get(eid),
        }
        for k in sum_keys:
            acc[k] = sum(int(r[eid].get(k, 0)) for r in pair_results)
        if first["accepted_alt_reads"] is None:
            acc["accepted_alt_reads"] = None
            acc["accepted_alt_fragments"] = None
        else:
            acc["accepted_alt_reads"] = sum(int(r[eid]["accepted_alt_reads"]) for r in pair_results)
            acc["accepted_alt_fragments"] = sum(int(r[eid]["accepted_alt_fragments"]) for r in pair_results)
        # Also track legacy fragment sum separately
        merged[eid] = acc
    return merged


def _scan_single_tumor_worker(args: tuple[Path, Path, list[dict[str, Any]], dict[str, dict[str, Any]]]) -> dict[str, dict[str, Any]]:
    r1, r2, pr_list, sub_g = args
    return scan_fastq_probes(
        [r1, r2], pr_list, probe_mode="guarded_competitive", max_flank_mm=2, guard_map=sub_g
    )


def run_real_pon100_and_heldout_indel80_validation() -> dict[str, Any]:
    """Run decoupled probe ablation on 100 dev PoN loci + 80 strictly held-out somatic indels."""
    t0 = time.perf_counter()
    fa_path = ROOT / "data/nargab_rev2_work/ref/hg38_primary_only.fa"
    im5_bed = ROOT / "data/v3_release/beds/IM5_compact_grch38.bed"
    pon_fqs = sorted((ROOT / "data/v3_release/fastq/pon").glob("PoN_IM5_0*.fastq.gz"))
    assert len(pon_fqs) == 8, f"Expected 8 PoN_IM5 FASTQ files (4 pairs), found {len(pon_fqs)}"
    pon_pairs = [[pon_fqs[i], pon_fqs[i + 1]] for i in range(0, 8, 2)]

    fa = pysam.FastaFile(str(fa_path))

    # --- A. 100 Development Loci from full_pon.tsv ---
    pon_df = pd.read_csv(ROOT / "evaluation/nargab_rev2/review/full_pon.tsv", sep="\t")
    dev_loci_windows: list[tuple[str, int]] = []
    dev_probes_12 = []
    for i, r in pon_df.iterrows():
        rep_flag = str(r["stratum"]) in ("Homopolymer_Repeat", "Paralog_Homologous")
        pr = build_variant_probe(
            fa,
            event_id=f"DEV_{i+1:03d}_{r['gene']}",
            chrom=str(r["chrom"]),
            pos1=int(r["pos"]),
            ref=str(r["ref"]),
            alt=str(r["alt"]),
            flank=12,
            repeat_ctx=rep_flag,
        )
        dev_probes_12.append(pr)
        dev_loci_windows.append((pr["chrom"], pr["pos"]))

    # --- B. Strictly Held-Out 80-Indel Positive & Negative Benchmark (Section 2.3) ---
    dev_genes = set(pon_df["gene"].astype(str))
    vars_df = pd.read_csv(ROOT / "data/v3_release/tabular/v3_truth_variants_grch38.tsv", sep="\t")
    manifest_df = pd.read_csv(ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv", sep="\t")
    main_im5 = manifest_df[
        (manifest_df["cohort"] == "V3_Main_120x") & (manifest_df["panel_id"] == "IM5")
    ].set_index("sequencing_sample_id")

    indels_df = vars_df[
        vars_df["SAMPLE_ID"].isin(main_im5.index)
        & vars_df["fine_class"].isin(["INS_1_5bp", "INS_gt5bp", "DEL_1_5bp", "DEL_gt5bp"])
        & (~vars_df["Hugo_Symbol"].astype(str).isin(dev_genes))
    ].copy()

    ckpt_mc9_dir = ROOT / "data/nargab_rev2_work/ckpt_mc9_bam600"
    bam_cache: dict[str, dict[tuple[str, int, str, str], int]] = {}

    buckets: dict[tuple[str, bool], list[dict[str, Any]]] = {
        ("INS", True): [],
        ("INS", False): [],
        ("DEL", True): [],
        ("DEL", False): [],
    }
    used_family_prefixes: set[str] = set()
    used_coords: list[tuple[str, int]] = list(dev_loci_windows)

    for _, row in indels_df.iterrows():
        sid = str(row["SAMPLE_ID"])
        gene = str(row["Hugo_Symbol"])
        fam_key = gene[:4]
        if fam_key in used_family_prefixes:
            continue
        ch = str(row["chrom_hg38"])
        pos1 = int(row["pos_hg38"])
        if any(c == ch and abs(p - pos1) < 5000 for c, p in used_coords):
            continue
        kind = "INS" if str(row["fine_class"]).startswith("INS") else "DEL"
        rep = bool(row["repeat_or_homopolymer"])
        if len(buckets[(kind, rep)]) >= 20:
            continue

        if sid not in bam_cache:
            cp = ckpt_mc9_dir / f"{sid}.json"
            if not cp.exists():
                bam_cache[sid] = {}
            else:
                cdata = json.loads(cp.read_text(encoding="utf-8"))
                ev_list = cdata.get("events", cdata.get("variants", []))
                m_d = {}
                for e in ev_list:
                    ec, ep, er, ea = e.get("chrom"), e.get("pos"), e.get("ref"), e.get("alt")
                    if ec and ep and er and ea:
                        kn = left_normalize(fa, str(ec), int(ep), str(er), str(ea))
                        m_d[kn] = int(e.get("bam_ao", 0))
                bam_cache[sid] = m_d

        kn = left_normalize(fa, ch, pos1, str(row["ref_hg38"]), str(row["alt_hg38"]))
        bam_ao = bam_cache[sid].get(kn, 0)
        if bam_ao < 5:
            continue

        buckets[(kind, rep)].append(
            {
                "event_id": f"HO_{kind}_{'REP' if rep else 'UNQ'}_{len(buckets[(kind, rep)])+1:02d}_{gene}",
                "sample_id": sid,
                "gene": gene,
                "chrom": kn[0],
                "pos": kn[1],
                "ref": kn[2],
                "alt": kn[3],
                "kind": kind,
                "repeat_ctx": rep,
                "fine_class": str(row["fine_class"]),
                "truth_bam_ao": bam_ao,
            }
        )
        used_family_prefixes.add(fam_key)
        used_coords.append((kn[0], kn[1]))
        if all(len(v) >= 20 for v in buckets.values()):
            break

    heldout_records = [item for blist in buckets.values() for item in blist]
    ho_probes = [
        build_variant_probe(
            fa,
            event_id=r["event_id"],
            chrom=r["chrom"],
            pos1=r["pos"],
            ref=r["ref"],
            alt=r["alt"],
            flank=12,
            repeat_ctx=r["repeat_ctx"],
        )
        for r in heldout_records
    ]

    all_pon_probes = dev_probes_12 + ho_probes
    segments_im5 = load_reference_search_segments(
        fa, search_scope="panel_padded", panel_bed=im5_bed, pad_bp=150, probes=all_pon_probes
    )
    guard_all = evaluate_probe_homology_guard(
        all_pon_probes, segments_im5, search_scope="panel_padded", max_flank_mm=2
    )

    # Single-pass parallel scan of all 4 IM5 normal pairs (6,785,536 wildtype reads) across all 180 probes!
    with cf.ProcessPoolExecutor(max_workers=4) as ex:
        pair_scans = list(
            ex.map(_scan_pon_pair_worker, [(pair, all_pon_probes, guard_all, True) for pair in pon_pairs])
        )
    merged_pon = _merge_per_pair_scans(pair_scans, all_pon_probes, guard_all)
    res_dev_guarded = {p["event_id"]: merged_pon[p["event_id"]] for p in dev_probes_12}
    ho_neg_scan = {p["event_id"]: merged_pon[p["event_id"]] for p in ho_probes}

    def _summarize_neg_dev(mode_tag: str) -> dict[str, Any]:
        n_tot = len(dev_probes_12)
        n_eval = 0
        n_fp_reads_ge2 = 0
        n_fp_frags_ge2 = 0
        fp_examples = []
        rej_reasons: Counter[str] = Counter()
        for pr in dev_probes_12:
            eid = pr["event_id"]
            d = res_dev_guarded[eid]
            if mode_tag == "legacy_cli":
                rcnt = d["legacy_fuzzy_alt_reads"]
                fcnt = d["legacy_fuzzy_alt_reads"]  # legacy CLI counted reads
            elif mode_tag == "exact_only_competitive":
                rcnt = d["comp_exact_alt_reads"]
                fcnt = d["comp_exact_alt_fragments"]
            elif mode_tag == "competitive_fuzzy_unguarded":
                rcnt = d["comp_fuzzy_alt_reads"]
                fcnt = d["comp_fuzzy_alt_fragments"]
            elif mode_tag == "repeat_mask_baseline":
                if pr["repeat_ctx"]:
                    rej_reasons["repeat_or_homopolymer_stratum"] += 1
                    rcnt = fcnt = None
                else:
                    rcnt = d["comp_fuzzy_alt_reads"]
                    fcnt = d["comp_fuzzy_alt_fragments"]
            elif mode_tag == "guarded_competitive":
                st = d["fastq_status"]
                if st == "rejected_homology":
                    rej_reasons[str(d["rejection_reason"])] += 1
                    rcnt = fcnt = None
                else:
                    if st == "evaluated_exact_only_fuzzy_rejected":
                        rej_reasons["fuzzy_rejected_fallback_exact"] += 1
                    rcnt = d["accepted_alt_reads"]
                    fcnt = d["accepted_alt_fragments"]
            else:
                raise AssertionError(mode_tag)

            if rcnt is not None and fcnt is not None:
                n_eval += 1
                if rcnt >= 2:
                    n_fp_reads_ge2 += 1
                if fcnt >= 2:
                    n_fp_frags_ge2 += 1
                    fp_examples.append({"event_id": eid, "reads": rcnt, "fragments": fcnt})
        return {
            "n_loci": n_tot,
            "n_evaluable": n_eval,
            "evaluable_pct": round(100.0 * n_eval / n_tot, 2),
            "false_supported_loci_reads_ge2": n_fp_reads_ge2,
            "false_supported_loci_fragments_ge2": n_fp_frags_ge2,
            "false_examples": fp_examples,
            "rejection_or_fallback_counts": dict(rej_reasons),
        }

    dev100_ablation = {
        m: _summarize_neg_dev(m)
        for m in [
            "legacy_cli",
            "exact_only_competitive",
            "competitive_fuzzy_unguarded",
            "repeat_mask_baseline",
            "guarded_competitive",
        ]
    }

    # Separate flank-length sweep (12 vs 15 vs 18 bp) on homology guard collision rate
    flank_sweep = {}
    for fl in (12, 15, 18):
        prs_fl = [
            build_variant_probe(
                fa,
                event_id=f"DEV_{i+1:03d}",
                chrom=str(r["chrom"]),
                pos1=int(r["pos"]),
                ref=str(r["ref"]),
                alt=str(r["alt"]),
                flank=fl,
            )
            for i, r in pon_df.iterrows()
        ]
        g_fl = evaluate_probe_homology_guard(prs_fl, segments_im5, search_scope="panel_padded", max_flank_mm=2)
        flank_sweep[f"flank_{fl}bp"] = {
            "min_alt_probe_len": min(p["alt_probe_len"] for p in prs_fl),
            "count_lt_27bp": sum(p["alt_probe_len"] < 27 for p in prs_fl),
            "guard_decisions": dict(Counter(v["guard_decision"] for v in g_fl.values())),
        }

    # Parallel positive sensitivity scan on each held-out indel's actual mutated tumour FASTQ pair!
    by_sample_probes: dict[str, list[dict[str, Any]]] = {}
    for r, pr in zip(heldout_records, ho_probes):
        by_sample_probes.setdefault(r["sample_id"], []).append(pr)

    fq_main_dir = ROOT / "data/v3_release/fastq/main_v3"
    tumor_tasks = [
        (
            fq_main_dir / f"{sid}.R1.fastq.gz",
            fq_main_dir / f"{sid}.R2.fastq.gz",
            pr_list,
            {p["event_id"]: guard_all[p["event_id"]] for p in pr_list},
        )
        for sid, pr_list in by_sample_probes.items()
    ]
    ho_pos_scan: dict[str, dict[str, Any]] = {}
    with cf.ProcessPoolExecutor(max_workers=8) as ex:
        for s_res in ex.map(_scan_single_tumor_worker, tumor_tasks):
            ho_pos_scan.update(s_res)

    def _eval_heldout_mode(mode_name: str) -> dict[str, Any]:
        n_tot = len(heldout_records)
        n_eval = 0
        neg_fp = 0
        pos_retained_of_eval = 0
        pos_retained_of_all = 0
        rej_counts: Counter[str] = Counter()
        for r, pr in zip(heldout_records, ho_probes):
            eid = r["event_id"]
            neg_d = ho_neg_scan[eid]
            pos_d = ho_pos_scan[eid]
            if mode_name == "exact_only_competitive":
                neg_f = neg_d["comp_exact_alt_fragments"]
                pos_f = pos_d["comp_exact_alt_fragments"]
                evaluable = True
            elif mode_name == "competitive_fuzzy_unguarded":
                neg_f = neg_d["comp_fuzzy_alt_fragments"]
                pos_f = pos_d["comp_fuzzy_alt_fragments"]
                evaluable = True
            elif mode_name == "repeat_mask_baseline":
                if pr["repeat_ctx"]:
                    evaluable = False
                    neg_f = pos_f = None
                    rej_counts["repeat_or_homopolymer_masked"] += 1
                else:
                    evaluable = True
                    neg_f = neg_d["comp_fuzzy_alt_fragments"]
                    pos_f = pos_d["comp_fuzzy_alt_fragments"]
            elif mode_name == "guarded_competitive":
                if neg_d["fastq_status"] == "rejected_homology":
                    evaluable = False
                    neg_f = pos_f = None
                    rej_counts[str(neg_d["rejection_reason"])] += 1
                else:
                    evaluable = True
                    if neg_d["fastq_status"] == "evaluated_exact_only_fuzzy_rejected":
                        rej_counts["fuzzy_rejected_fallback_exact"] += 1
                    neg_f = neg_d["accepted_alt_fragments"]
                    pos_f = pos_d["accepted_alt_fragments"]
            else:
                raise AssertionError(mode_name)

            if evaluable and neg_f is not None and pos_f is not None:
                n_eval += 1
                if neg_f >= 2:
                    neg_fp += 1
                if pos_f >= 2:
                    pos_retained_of_eval += 1
                    pos_retained_of_all += 1

        return {
            "n_heldout_indels": n_tot,
            "bucket_counts": {f"{k[0]}_{'repeat' if k[1] else 'nonrepeat'}": len(v) for k, v in buckets.items()},
            "n_evaluable": n_eval,
            "evaluable_fraction": round(n_eval / max(1, n_tot), 4),
            "neg_false_support_loci_ge2": neg_fp,
            "neg_false_support_rate_evaluable": round(neg_fp / max(1, n_eval), 4),
            "pos_retained_ge2_count": pos_retained_of_all,
            "pos_retention_rate_among_evaluable": round(pos_retained_of_eval / max(1, n_eval), 4),
            "pos_end_to_end_supported_rate_all": round(pos_retained_of_all / max(1, n_tot), 4),
            "rejection_or_fallback_reasons": dict(rej_counts),
        }

    heldout_summary = {
        m: _eval_heldout_mode(m)
        for m in [
            "exact_only_competitive",
            "competitive_fuzzy_unguarded",
            "repeat_mask_baseline",
            "guarded_competitive",
        ]
    }

    fa.close()
    return {
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "dev_100_pon_decoupled_ablation": dev100_ablation,
        "dev_100_flank_length_sweep": flank_sweep,
        "heldout_indels_validation": heldout_summary,
    }


def main(argv: list[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="Run somatic-audit unit counterexamples and optional PoN/indel checks.")
    ap.add_argument("--unit-only", action="store_true", help="Run standalone synthetic counterexamples only (zero external data required).")
    ap.add_argument("--require-cpp", action="store_true", help="Fail if compiled C++ _fast_probe binary is missing (for acceptance checks).")
    ap.add_argument("--out-json", type=Path, default=None, help="Optional path to write machine-readable verification log (defaults to system temp dir so archived logs are never overwritten).")
    ns = ap.parse_args(argv)

    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="ismb2027_audit_unit_") as tmp_s:
        unit_res = run_synthetic_counterexample_tests(Path(tmp_s), require_cpp=ns.require_cpp)

    real_res = None
    if not ns.unit_only:
        pon_dir = ROOT / "data/v3_release/fastq/pon"
        if pon_dir.exists() and any(pon_dir.glob("*.R1.fastq.gz")):
            real_res = run_real_pon100_and_heldout_indel80_validation()

    full_out = {
        "status": "ALL_CHECKS_PASSED",
        "mode": "unit_only" if real_res is None else "unit_plus_real_pon_heldout",
        "total_elapsed_seconds": round(time.perf_counter() - t0, 2),
        "unit_counterexamples": unit_res,
        "probe_and_heldout_indel_validation": real_res,
    }
    out_p = ns.out_json or (Path(tempfile.gettempdir()) / "somatic_audit_unit_test_last.json")
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(full_out, indent=2), encoding="utf-8")
    print(json.dumps(full_out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
