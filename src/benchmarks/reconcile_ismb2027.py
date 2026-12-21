#!/usr/bin/env python3
"""Strict Event-Level Reconciliation & Provenance Audit across ISMB/ECCB 2027 E1-E4 outputs.

Default mode verifies all published summary JSONs and Rev1 event-level ledgers in
`evaluation/ismb2027/` and `evaluation/ismb2027_rev1/` without requiring unversioned
multi-gigabyte raw VCF or per-sample checkpoint caches. Pass `--full-local` on a
workstation holding the full raw benchmark archive to also assert all 540 E2 checkpoints,
1,080 raw VCFs, and 21 E3 checkpoints.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
EVAL_DIR = ROOT / "evaluation/ismb2027"
REV1_DIR = ROOT / "evaluation/ismb2027_rev1"
VCF_ARCH = ROOT / "data/ismb2027_e2_raw_vcfs"


def _has_nan(obj: Any) -> bool:
    if isinstance(obj, float):
        return math.isnan(obj) or math.isinf(obj)
    if isinstance(obj, dict):
        return any(_has_nan(v) for v in obj.values())
    if isinstance(obj, list):
        return any(_has_nan(v) for v in obj)
    return False


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify event-level conservation and provenance invariants across E1-E4.")
    ap.add_argument(
        "--full-local",
        action="store_true",
        help="Also verify unversioned local checkpoint and raw VCF directories.",
    )
    ns = ap.parse_args(argv)

    proto = json.loads((EVAL_DIR / "FROZEN_PROTOCOL_ISMB2027.json").read_text(encoding="utf-8"))
    e1 = json.loads((EVAL_DIR / "exp1_probe_and_attribution.json").read_text(encoding="utf-8"))
    e2 = json.loads((EVAL_DIR / "exp2_stressgrid_full540.json").read_text(encoding="utf-8"))
    e3 = json.loads((EVAL_DIR / "exp3_wetlab_seqc2_paired.json").read_text(encoding="utf-8"))
    e4 = json.loads((EVAL_DIR / "exp4_multimodality_reconciled.json").read_text(encoding="utf-8"))

    e1r = json.loads((REV1_DIR / "e1_rev1_summary.json").read_text(encoding="utf-8"))
    e2r = json.loads((REV1_DIR / "e2_rev1_summary.json").read_text(encoding="utf-8"))
    e3r = json.loads((REV1_DIR / "e3_rev1_summary.json").read_text(encoding="utf-8"))
    e4r = json.loads((REV1_DIR / "e4_rev1_summary.json").read_text(encoding="utf-8"))

    checks: list[tuple[str, bool, str]] = []

    # 1. Frozen Step-3 provenance & zero NaN/Inf across E1-E4
    proto_ver = proto["auditor_version"]
    proto_sha = proto["code_sha256"]
    for name, d in [("E1", e1), ("E2", e2), ("E3", e3), ("E4", e4)]:
        rm = d["run_manifest"]
        ok = (rm["auditor_version"] == proto_ver) and (rm["code_sha256"] == proto_sha)
        checks.append((f"frozen_provenance_{name}", ok, f"ver={rm['auditor_version']} sha={rm['code_sha256'][:12]}"))
        checks.append((f"no_nan_inf_{name}", not _has_nan(d), "zero NaN/Inf"))

    # 1b. Rev1 ledger provenance consistency across E1-E4
    rev1_shas = {d["run_manifest"]["code_sha256"] for d in (e1r, e2r, e3r, e4r)}
    rev1_vers = {d["run_manifest"]["auditor_version"] for d in (e1r, e2r, e3r, e4r)}
    checks.append((
        "rev1_ledger_provenance_sync",
        len(rev1_shas) == 1 and len(rev1_vers) == 1 and not any(_has_nan(d) for d in (e1r, e2r, e3r, e4r)),
        f"ver={next(iter(rev1_vers))} sha={next(iter(rev1_shas))[:12]}",
    ))

    # 2. E1 invariants
    d12 = e1["primary_flank_12bp"]["dev_100_pon"]["guarded_competitive"]
    h12 = e1["primary_flank_12bp"]["heldout_indels"]["guarded_competitive"]
    h15 = e1["sensitivity_flank_15bp"]["heldout_indels"]["guarded_competitive"]
    a126 = e1["l3a_orthogonality_and_126_audit"]["e2e_126_fixed_truth_audit"]["subset_accuracies"]
    checks.append(("E1_dev100_guarded_0fp", d12["n_loci"] == 100 and d12["n_evaluable"] == 99 and d12["false_loci_fragments_ge2"] == 0, f"eval={d12['n_evaluable']}/100 fp={d12['false_loci_fragments_ge2']}"))
    checks.append(("E1_heldout76_flank12", h12["n_heldout_indels"] == 76 and h12["n_evaluable"] == 73 and h12["neg_false_loci_ge2"] == 1, f"eval={h12['n_evaluable']}/76 fp={h12['neg_false_loci_ge2']} ret={h12['pos_retention_evaluable_pct']}%"))
    checks.append(("E1_heldout76_flank15", h15["n_heldout_indels"] == 76 and h15["n_evaluable"] == 74 and h15["neg_false_loci_ge2"] == 1, f"eval={h15['n_evaluable']}/76 fp={h15['neg_false_loci_ge2']} ret={h15['pos_retention_evaluable_pct']}%"))
    checks.append(("E1_126_conservation", a126["all_126_scheduled"]["T4_Full_5Layer_SimQC"]["n"] == 126 and a126["non_injection_112_realdata_relevant"]["T4_RealData_NoL2"]["n"] == 112 and a126["snv_single_caller_chain_98"]["T4_Full_5Layer_SimQC"]["n"] == 98, "126 / 112 / 98 verified"))

    # 3. E2-Full 540-sample invariants
    if ns.full_local:
        n_ckpts = len(list((EVAL_DIR / "exp2_ckpts").glob("*.json")))
        n_lf_vcfs = len(list(VCF_ARCH.glob("*/*.lofreq.raw.vcf.gz")))
        n_fb_vcfs = len(list(VCF_ARCH.glob("*/*.freebayes.raw.vcf.gz")))
        checks.append(("E2_540_ckpts_and_1080_vcfs", e2["n_samples_verified"] == 540 and n_ckpts == 540 and n_lf_vcfs == 540 and n_fb_vcfs == 540, f"ckpts={n_ckpts} lf_vcfs={n_lf_vcfs} fb_vcfs={n_fb_vcfs}"))
    else:
        checks.append(("E2_540_summary_verified", e2["n_samples_verified"] == 540 and len(e2["cells"]) == 9, f"samples={e2['n_samples_verified']} cells={len(e2['cells'])} (summary mode)"))

    e2_cons_ok = True
    e2_ci_ok = True
    for ctag, cd in e2["cells"].items():
        if cd["n_truth_events"] != 740 or cd["n_templates"] != 60:
            e2_cons_ok = False
        if sum(cd["lofreq_af_qual_5state_op_a"]["counts"].values()) != 740:
            e2_cons_ok = False
        if sum(cd["lofreq_af_qual_5state_op_b"]["counts"].values()) != 740:
            e2_cons_ok = False
        for tdict in (cd["fastq_support_tables"], cd["bam_highconf_support_tables"]):
            for tb in tdict.values():
                if sum(tb["cells"].values()) != 740:
                    e2_cons_ok = False
        for k, (pt, lo, hi) in cd["cluster_bootstrap_60tpl_ci95"].items():
            if not (lo <= pt + 1e-6 and pt <= hi + 1e-6):
                e2_ci_ok = False
    checks.append(("E2_9cell_740_conservation", e2_cons_ok and len(e2["cells"]) == 9, "all 9 cells x all tables conserve 740 events exactly"))
    checks.append(("E2_bootstrap_ci_brackets_pt", e2_ci_ok, "all 60-template bootstrap 95% CIs bracket point estimates"))

    # 4. E3 21-run wet-lab SEQC2 invariants
    e3_neg_ok = True
    e3_mnv_ok = True
    n_neg = 0
    for pid, pd_rec in e3["pairs"].items():
        if pd_rec["sample_role"] == "negative_control":
            n_neg += 1
            for cname, cdata in pd_rec["callers"].items():
                if cdata["score_exact"]["tp_highconf"] != 0 or cdata["score_atomised"]["tp_highconf"] != 0:
                    e3_neg_ok = False
        else:
            for cname, cdata in pd_rec["callers"].items():
                if cdata["score_atomised"]["tp_highconf"] - cdata["score_exact"]["tp_highconf"] < 0:
                    e3_mnv_ok = False
    if ns.full_local:
        n_e3_ckpts = len(list((EVAL_DIR / "exp3_ckpts").glob("*.json")))
        checks.append(("E3_21_runs_verified", e3["n_pairs_verified"] == 21 and n_e3_ckpts == 21 and n_neg == 5, f"runs={e3['n_pairs_verified']} ckpts={n_e3_ckpts} neg_ctrl={n_neg}"))
    else:
        checks.append(("E3_21_runs_summary_verified", e3["n_pairs_verified"] == 21 and n_neg == 5 and len(e3r["dual_scoring_63_rows"]) == 63, f"runs={e3['n_pairs_verified']} neg_ctrl={n_neg} dual_rows={len(e3r['dual_scoring_63_rows'])}"))
    checks.append(("E3_neg_ctrl_strict_tp0", e3_neg_ok, "all 5 x 3 = 15 negative control runs strictly TP=0"))
    checks.append(("E3_atomised_ge_exact", e3_mnv_ok, "atomised TP >= exact TP everywhere (cis-MNV consistent)"))

    with (REV1_DIR / "e3_rev1_event_ledger.tsv").open("r", encoding="utf-8") as fh:
        n_e3_events = sum(1 for _ in csv.DictReader(fh, delimiter="\t"))
    checks.append(("E3_rev1_2100_primary_events", n_e3_events == 2100, f"unique primary records={n_e3_events}"))

    # 5. E4 frozen cross-modality invariants
    mc6_v3 = e4["short_variant_3tier_identical_bam"]["v3_main_120x"]
    mc10_arms = e4["equal_budget_4arm_cohort_yield_mc10"]["arm_summary"]
    checks.append(("E4_94_mnv_0_exact_vs_82_constit", mc6_v3["LoFreq_OP_A"]["exact_mnv_tp"] == 0 and mc6_v3["LoFreq_OP_A"]["exact_mnv_n"] == 94 and e4r["v3_main_94mnv_lofreq_exact_ledger_summary"]["lofreq_op_a_constituent_status"]["complete_recovery"] == 82, "LoFreq 0/94 exact -> 82/94 complete constituent"))
    checks.append(("E4_4arm_cohort_yield", len(mc10_arms) == 4, f"arms={list(mc10_arms.keys())}"))

    all_ok = all(ok for _, ok, _ in checks)
    for n, ok, det in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}: {det}")
    print(f"\nOVERALL RECONCILIATION: {'ALL_PASSED' if all_ok else 'FAILED'}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
