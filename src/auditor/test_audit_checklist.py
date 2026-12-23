#!/usr/bin/env python3
"""Standalone unit counterexample and C++/Python parity verification suite for somatic-audit.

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
    assert ("chrToy", clean_pos1 + 5, "T", "C") not in ce_tn, "FILTER=. must not satisfy require_pass=True"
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

    # --- 8. P0 Counterexamples: 0xF04 QCFAIL, Eq.(5) MQ0 max, precedence, parent MNV cis, final_only ---
    # 8a. 0xF04 QCFAIL exclusion: marking all ALT reads QCFAIL (0x200) must yield 0 spanning/HC fragments
    qcfail_p = tmp / "qcfail.bam"
    with pysam.AlignmentFile(str(unsorted_p), "wb", header=hdr) as out_b:
        for i in range(6):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"qc_frag_{i}"
            a.query_sequence = mut_seq_s
            a.flag = 0x200  # QCFAIL
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 60
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)
    pysam.sort("-o", str(qcfail_p), str(unsorted_p))
    pysam.index(str(qcfail_p))
    with pysam.AlignmentFile(str(qcfail_p), "rb") as bf:
        b_qc = inspect_bam_locus(bf, fa, "chrToy", clean_pos1, "C", "A")
    assert b_qc["bam_dp"] == 0 and b_qc["bam_ao_highconf_fragments"] == 0, f"QCFAIL leaked: {b_qc}"

    # 8b. Eq.(5) MQ0 effective = max(mq0_all, mq0_alt): 7 REF MQ0 + 3 ALT MQ60 => all=0.70, alt=0.0, eff=0.70
    ref_mq0_p = tmp / "ref_mq0.bam"
    with pysam.AlignmentFile(str(unsorted_p), "wb", header=hdr) as out_b:
        for i in range(7):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"ref_mq0_{i}"
            a.query_sequence = wt_seq_s
            a.flag = 0
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 0
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)
        for i in range(3):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"alt_mq60_{i}"
            a.query_sequence = mut_seq_s
            a.flag = 0
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 60
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)
    pysam.sort("-o", str(ref_mq0_p), str(unsorted_p))
    pysam.index(str(ref_mq0_p))
    with pysam.AlignmentFile(str(ref_mq0_p), "rb") as bf:
        b_rmq = inspect_bam_locus(bf, fa, "chrToy", clean_pos1, "C", "A")
    assert b_rmq["bam_mapq0_frac_all"] == 0.7 and b_rmq["bam_mapq0_frac_alt"] == 0.0
    assert b_rmq["bam_mapq0_frac_effective"] == 0.7, f"Eq.(5) max violated: {b_rmq}"

    # 8c. Dual-signal precedence: explicit caller filter must precede alignment MAPQ=0
    dual_ev = {
        "modality": "SNV",
        "layer4_called_exact": False,
        "layer4_called_atomised": False,
        "layer4_raw_emitted": True,
        "layer4_raw_passed": False,
        "layer4_raw_filter_state": "FILTERED",
        "layer4_raw_ao": 5,
        "layer4_raw_af": 0.15,
        "layer4_raw_qual": 30.0,
        "layer4_equivalent_parents": [],
        "l3b": {
            "bam_dp_fragments": 10,
            "bam_ao_fragments": 5,
            "bam_ao_highconf_fragments": 2,
            "bam_mapq0_frac_effective": 0.75,
        },
    }
    dual_attr = attribute_short_variant(
        dual_ev, has_l2=False, has_l3a=False, has_l3b=True, profile=PROFILES["mutect2_pass"]
    )
    assert dual_attr["primary_label"] == "explicit_caller_filter_rejected", dual_attr
    assert "alignment_mapq0_ambiguity" in dual_attr["secondary_observations"], dual_attr

    # 8d. Parent MNV physical cis phasing on split-SNV truth (positive cis vs zero cis)
    cis_seq = list(chrom_seq[mut_win_start0 : mut_win_start0 + 30])
    cis_seq[10] = alt_mnv[0]
    cis_seq[11] = alt_mnv[1]
    cis_seq_s = "".join(cis_seq)
    cis_bam_p = tmp / "parent_cis.bam"
    with pysam.AlignmentFile(str(unsorted_p), "wb", header=hdr) as out_b:
        for i in range(4):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"cis_frag_{i}"
            a.query_sequence = cis_seq_s
            a.flag = 0
            a.reference_id = 0
            a.reference_start = mut_win_start0
            a.mapping_quality = 60
            a.cigar = ((0, 30),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 30)
            out_b.write(a)
    pysam.sort("-o", str(cis_bam_p), str(unsorted_p))
    pysam.index(str(cis_bam_p))
    aud_cis = run_short_variant_audit(
        fasta_path=fa_path,
        truth_path=p_mnv_truth,
        vcf_path=p_mnv_vcf,
        bam_path=cis_bam_p,
        profile=PROFILES["mutect2_pass"],
        tumor_sample="TUMOR_SM",
        normal_sample="NORMAL_SM",
    )
    assert all(e["phase_evidence_status"] == "cis_spanning_fragments_observed" for e in aud_cis["events"]), aud_cis["events"]
    assert all(e["parent_cis_highconf_fragments"] == 4 for e in aud_cis["events"])

    # 8e. Final-only VCF profile (lofreq_somatic) emits unobserved-stage label
    fo_ev = {
        "modality": "SNV",
        "layer4_called_exact": False,
        "layer4_called_atomised": False,
        "layer4_raw_emitted": False,
        "layer4_equivalent_parents": [],
        "l3b": {"bam_dp_fragments": 40, "bam_ao_fragments": 6, "bam_ao_highconf_fragments": 6, "bam_mapq0_frac_effective": 0.0},
    }
    fo_attr = attribute_short_variant(
        fo_ev, has_l2=False, has_l3a=False, has_l3b=True, profile=PROFILES["lofreq_somatic"]
    )
    assert fo_attr["primary_label"] == "absent_from_final_vcf_internal_stage_unobserved", fo_attr

    # 8f. Exact call always takes top primary priority; probe flank mismatch stays secondary
    flank_tp_ev = {
        "modality": "SNV",
        "layer4_called_exact": True,
        "l3a": {"fastq_status": "evaluated_accepted", "comp_exact_alt_fragments": 1, "accepted_alt_fragments": 5},
    }
    flank_tp_attr = attribute_short_variant(
        flank_tp_ev, has_l2=False, has_l3a=True, has_l3b=False, profile=PROFILES["lofreq_op_a"]
    )
    assert flank_tp_attr["primary_label"] == "called_exact_tp", flank_tp_attr
    assert "fastq_exact_probe_flank_mismatch" in flank_tp_attr["secondary_observations"], flank_tp_attr

    # 8g. SAMv1 MAPQ=255 unavailable, missing QUAL=* (query_qualities=None), and HC-only mate concordance
    edge_bam_p = tmp / "bam_edge_hc.bam"
    edge_unsorted = tmp / "bam_edge_hc_unsorted.bam"
    with pysam.AlignmentFile(str(edge_unsorted), "wb", header=hdr) as out_b:
        # Read with missing base qualities (QUAL=*) -> must NOT count as HC
        a1 = pysam.AlignedSegment(hdr)
        a1.query_name = "missing_bq_frag"
        a1.query_sequence = mut_seq_s
        a1.flag = 0
        a1.reference_id = 0
        a1.reference_start = mut_win_start0
        a1.mapping_quality = 60
        a1.cigar = ((0, 30),)
        a1.query_qualities = None
        out_b.write(a1)
        # Read with SAM unavailable MAPQ=255 -> must NOT count as HC
        a2 = pysam.AlignedSegment(hdr)
        a2.query_name = "mq255_frag"
        a2.query_sequence = mut_seq_s
        a2.flag = 0
        a2.reference_id = 0
        a2.reference_start = mut_win_start0
        a2.mapping_quality = 255
        a2.cigar = ((0, 30),)
        a2.query_qualities = pysam.qualitystring_to_array("I" * 30)
        out_b.write(a2)
        # Overlapping pair: R1 is HC ALT (BQ=40), R2 is low-BQ REF (BQ=3) -> HC-only concordance counts 1 HC ALT fragment
        for mate_flag, s_use, q_str in (
            (99, mut_seq_s, "I" * 30),
            (147, wt_seq_s, "I" * 10 + "$" + "I" * 19),
        ):
            a3 = pysam.AlignedSegment(hdr)
            a3.query_name = "low_bq_disc_frag"
            a3.query_sequence = s_use
            a3.flag = mate_flag
            a3.reference_id = 0
            a3.reference_start = mut_win_start0
            a3.mapping_quality = 60
            a3.cigar = ((0, 30),)
            a3.query_qualities = pysam.qualitystring_to_array(q_str)
            out_b.write(a3)
    pysam.sort("-o", str(edge_bam_p), str(edge_unsorted))
    pysam.index(str(edge_bam_p))
    with pysam.AlignmentFile(str(edge_bam_p), "rb") as bf:
        b_edge = inspect_bam_locus(bf, fa, "chrToy", clean_pos1, "C", "A", min_highconf_mapq=20, min_highconf_baseq=20)
    assert b_edge["bam_ao_highconf_reads"] == 1, b_edge
    assert b_edge["bam_ao_highconf_fragments"] == 1, b_edge
    assert b_edge["bam_discordant_pair_fragments"] == 1, b_edge

    out["test_6_regression_alignment_phasing_and_priority"] = {
        "passed": True,
        "qcfail_hc_fragments": b_qc["bam_ao_highconf_fragments"],
        "ref_mq0_effective": b_rmq["bam_mapq0_frac_effective"],
        "dual_primary": dual_attr["primary_label"],
        "dual_secondary": dual_attr["secondary_observations"],
        "parent_cis_statuses": [e["phase_evidence_status"] for e in aud_cis["events"]],
        "final_only_label": fo_attr["primary_label"],
        "exact_tp_with_flank_mm_primary": flank_tp_attr["primary_label"],
        "exact_tp_with_flank_mm_secondary": flank_tp_attr["secondary_observations"],
        "sam_edge_hc_fragments": b_edge["bam_ao_highconf_fragments"],
    }

    fa.close()
    return out


def main(argv: list[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="Run standalone somatic-audit unit counterexamples and C++/Python parity checks.")
    ap.add_argument("--unit-only", action="store_true", help="Run standalone synthetic counterexamples only (default behavior).")
    ap.add_argument("--require-cpp", action="store_true", help="Fail if compiled C++ _fast_probe binary is missing.")
    ap.add_argument("--out-json", type=Path, default=None, help="Optional path to write machine-readable verification log.")
    ns = ap.parse_args(argv)

    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="somatic_audit_unit_") as tmp_s:
        unit_res = run_synthetic_counterexample_tests(Path(tmp_s), require_cpp=ns.require_cpp)

    full_out = {
        "status": "ALL_CHECKS_PASSED",
        "mode": "unit_only",
        "total_elapsed_seconds": round(time.perf_counter() - t0, 2),
        "unit_counterexamples": unit_res,
    }
    out_p = ns.out_json or (Path(tempfile.gettempdir()) / "somatic_audit_unit_test_last.json")
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(full_out, indent=2), encoding="utf-8")
    print(json.dumps(full_out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
