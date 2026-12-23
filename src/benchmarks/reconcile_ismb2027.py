#!/usr/bin/env python3
"""Strict Event-Level Reconciliation & Live Provenance Audit across ISMB/ECCB 2027 E1-E3 ledgers.

Verifies all published event-level and summary ledgers under `evaluation/ledgers/`
against exact integer conservation invariants, strict negative-control TP=0 rules,
and live SHA-256 source-code provenance without requiring multi-gigabyte raw FASTQ/VCF
archives. Pass `--full-local` on a workstation holding the full raw E2 archives to
additionally check all 540 E2 checkpoints and 1,080 pre-threshold VCFs.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.auditor.provenance import AUDITOR_VERSION, compute_auditor_code_sha256, compute_config_digest

LEDGER_DIR = ROOT / "evaluation/ledgers"
VCF_ARCH = ROOT / "data/ismb2027_e2_raw_vcfs"
E2_CKPT_DIR = ROOT / "evaluation/ismb2027/exp2_ckpts"


def _has_nan(obj: Any) -> bool:
    if isinstance(obj, float):
        return math.isnan(obj) or math.isinf(obj)
    if isinstance(obj, dict):
        return any(_has_nan(v) for v in obj.values())
    if isinstance(obj, list):
        return any(_has_nan(v) for v in obj)
    return False


REQUIRED_E2_EVENT_KEYS = frozenset({
    "event_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "fastq_status",
    "bam_ao_highconf_fragments",
    "lf_emitted",
    "lf_op_a_exact",
    "fb_emitted",
    "fb_qual_a_exact",
})


def _is_valid_vcf_gz(vp: Path) -> bool:
    """Confirm gzipped VCF has both ##fileformat=VCF and #CHROM column header (allows 0-variant negative controls)."""
    if not (vp.is_file() and vp.stat().st_size > 20):
        return False
    try:
        with gzip.open(vp, "rt", encoding="utf-8") as gfh:
            first_ln = gfh.readline()
            if not first_ln.startswith("##fileformat=VCF"):
                return False
            for ln in gfh:
                if ln.startswith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"):
                    return True
                if not ln.startswith("#"):
                    return False
    except Exception:
        return False
    return False


def _is_valid_e2_checkpoint(cp: Path, sid: str, tid: str, ct: str, exp_seed: int, exp_n: int) -> bool:
    """Confirm checkpoint JSON has matching metadata and structurally complete event bodies."""
    if not (cp.is_file() and cp.stat().st_size > 20):
        return False
    try:
        cobj = json.loads(cp.read_text(encoding="utf-8"))
    except Exception:
        return False
    if (
        cobj.get("status") != "complete"
        or cobj.get("sample_id") != sid
        or cobj.get("template_id") != tid
        or cobj.get("cell_tag") != ct
        or int(cobj.get("seed", -1)) != exp_seed
    ):
        return False
    evs = cobj.get("events")
    if not isinstance(evs, list) or len(evs) != exp_n:
        return False
    for ev in evs:
        if not isinstance(ev, dict) or not REQUIRED_E2_EVENT_KEYS.issubset(ev.keys()):
            return False
        if not ev.get("event_id") or not ev.get("chrom") or not ev.get("ref") or not ev.get("alt"):
            return False
        if not isinstance(ev.get("pos"), int) or ev["pos"] <= 0:
            return False
    return True


def validate_e2_local_cache(
    manifest_path: Path,
    ckpt_dir: Path,
    vcf_arch: Path,
) -> tuple[int, int, int, int]:
    """Validate all 540 StressGrid checkpoints and 1,080 pre-threshold gzipped VCFs."""
    expected: list[tuple[str, str, str, int, int]] = []
    with manifest_path.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("cohort") != "StressGrid":
                continue
            pur_i = int(round(float(r["purity"]) * 100))
            dep_i = int(float(r["target_depth"]))
            expected.append((
                r["sequencing_sample_id"],
                r["template_id"],
                f"p{pur_i:02d}_d{dep_i:03d}",
                int(r["seed"]),
                int(r["n_truth_variants"]),
            ))
    valid_ckpts = 0
    valid_lf = 0
    valid_fb = 0
    for sid, tid, ct, exp_seed, exp_n in expected:
        if _is_valid_e2_checkpoint(ckpt_dir / f"{sid}.json", sid, tid, ct, exp_seed, exp_n):
            valid_ckpts += 1
        if _is_valid_vcf_gz(vcf_arch / ct / f"{sid}.lofreq.raw.vcf.gz"):
            valid_lf += 1
        if _is_valid_vcf_gz(vcf_arch / ct / f"{sid}.freebayes.raw.vcf.gz"):
            valid_fb += 1
    return len(expected), valid_ckpts, valid_lf, valid_fb


def _count_tsv_rows(path: Path) -> int:
    with path.open("r", encoding="utf-8") as fh:
        return sum(1 for _ in csv.DictReader(fh, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify event-level conservation & provenance invariants across E1-E3.")
    ap.add_argument(
        "--full-local",
        action="store_true",
        help="Also verify unversioned local E2 checkpoint and raw VCF directories.",
    )
    ap.add_argument(
        "--skip-live-sha",
        action="store_true",
        help="Skip live working-tree code_sha256 match (for intermediate development only).",
    )
    ns = ap.parse_args(argv)

    e1 = json.loads((LEDGER_DIR / "e1_probe_ablation_summary.json").read_text(encoding="utf-8"))
    e2 = json.loads((LEDGER_DIR / "e2_stressgrid_summary.json").read_text(encoding="utf-8"))
    e3 = json.loads((LEDGER_DIR / "e3_seqc2_summary.json").read_text(encoding="utf-8"))

    checks: list[tuple[str, bool, str]] = []

    # 1. Live provenance consistency, config_digest verification, & zero NaN/Inf across E1-E3
    live_sha, _ = compute_auditor_code_sha256()
    shas = {d["run_manifest"]["code_sha256"] for d in (e1, e2, e3)}
    vers = {d["run_manifest"]["auditor_version"] for d in (e1, e2, e3)}
    if ns.skip_live_sha:
        prov_ok = len(shas) == 1 and vers == {AUDITOR_VERSION}
    else:
        prov_ok = shas == {live_sha} and vers == {AUDITOR_VERSION}
    checks.append((
        "provenance_live_code_sha256",
        prov_ok,
        f"live={live_sha[:12]} ledgers={[s[:12] for s in sorted(shas)]} ver={sorted(vers)}",
    ))
    cfg_ok = True
    for name, d in [("E1", e1), ("E2", e2), ("E3", e3)]:
        m = d["run_manifest"]
        expected_cfg = compute_config_digest({**m["config"], "_auditor_version": m["auditor_version"], "_code_sha256": m["code_sha256"]})
        if m.get("config_digest") != expected_cfg:
            cfg_ok = False
        checks.append((f"no_nan_inf_{name}", not _has_nan(d), "zero NaN/Inf"))
    checks.append(("provenance_config_digest_match", cfg_ok, "config_digest matches config + version + code_sha256"))

    # 2. E1 invariants
    d12 = e1["dev_100_pon_primary_12bp"]["guarded_competitive"]
    h6 = e1["heldout76_counts_all_6_strategies"]
    c_e1 = e1["heldout76_paired_contrasts"]
    n_e1_rows = _count_tsv_rows(LEDGER_DIR / "e1_heldout76_paired_comparison.tsv")
    checks.append((
        "E1_dev100_guarded_0fp",
        d12["n_loci"] == 100 and d12["n_evaluable"] == 99 and d12["false_loci_fragments_ge2"] == 0,
        f"eval={d12['n_evaluable']}/100 fp={d12['false_loci_fragments_ge2']}",
    ))
    checks.append((
        "E1_heldout76_flank12_and_15",
        (
            n_e1_rows == 76
            and h6["guarded_12"]["n_evaluable"] == 73
            and h6["guarded_12"]["pos_retained_e2e"] == 69
            and h6["guarded_12"]["neg_fp_loci"] == 1
            and h6["exact_15"]["pos_retained_e2e"] == 72
            and h6["repeat_mask_12"]["pos_retained_e2e"] == 35
            and h6["guarded_15"]["n_evaluable"] == 74
            and h6["guarded_15"]["pos_retained_e2e"] == 71
        ),
        f"rows={n_e1_rows} g12={h6['guarded_12']['pos_retained_e2e']}/76 e15={h6['exact_15']['pos_retained_e2e']}/76 rm12={h6['repeat_mask_12']['pos_retained_e2e']}/76",
    ))
    ci_ok_e1 = all(
        v["cluster_ci95_pp"][0] <= v["diff_pp"] <= v["cluster_ci95_pp"][1]
        for v in c_e1.values()
    )
    checks.append(("E1_cluster_bootstrap_brackets", ci_ok_e1, "41-sample cluster 95% CIs bracket all contrasts"))

    # 3. E2 invariants (540 runs + 2x2 sweep + ploidy intervention + 99 MNVs)
    hyg = e2["raw_vcf_hygiene"]
    checks.append((
        "E2_540_summary_and_hygiene",
        e2["n_samples"] == 540
        and e2["n_cells"] == 9
        and hyg["all_540_freebayes_missing_qual_dot"] == 0
        and hyg["p10_d180_lofreq_native_pass"] == hyg["p10_d180_lofreq_raw_records"],
        f"samples={e2['n_samples']} fb_dot={hyg['all_540_freebayes_missing_qual_dot']} lf_pass={hyg['p10_d180_lofreq_native_pass']}/{hyg['p10_d180_lofreq_raw_records']}",
    ))
    e2_cons_ok = True
    e2_ci_ok = True
    for ct, cd in e2["cells_exact_integers"].items():
        if cd["n_truth"] != 740:
            e2_cons_ok = False
        if sum(cd["lofreq_5state_op_a"].values()) != 740:
            e2_cons_ok = False
        if ct in e2["freebayes_qual_stratification_af_ge_4pct"]:
            if sum(e2["freebayes_qual_stratification_af_ge_4pct"][ct].values()) != 740:
                e2_cons_ok = False
        for k_b, val_b in cd["cluster_boot60_ci95"].items():
            if isinstance(val_b, list) and len(val_b) == 3:
                pt, lo, hi = val_b
                if not (lo <= pt + 1e-6 and pt <= hi + 1e-6):
                    e2_ci_ok = False
            elif isinstance(val_b, dict) and "diff_pp" in val_b:
                pt = val_b["diff_pp"]
                lo, hi = val_b["ci95_pp"]
                if not (lo <= pt + 1e-6 and pt <= hi + 1e-6):
                    e2_ci_ok = False
    checks.append(("E2_9cell_740_conservation", e2_cons_ok and len(e2["cells_exact_integers"]) == 9, "all 9 cells conserve 740 events exactly"))
    checks.append(("E2_bootstrap_ci_brackets_pt", e2_ci_ok, "all 60-template bootstrap 95% CIs bracket point estimates"))

    n_2x2 = _count_tsv_rows(LEDGER_DIR / "e2_p10_d180_2x2_grid.tsv")
    n_ploidy = _count_tsv_rows(LEDGER_DIR / "e2_ploidy_intervention.tsv")
    n_mnv99 = _count_tsv_rows(LEDGER_DIR / "e2_mnv_99obs_ledger.tsv")
    mnv_sum = e2["e2_mnv_99obs_audit"]
    checks.append((
        "E2_subledgers_2x2_ploidy_mnv99",
        n_2x2 == 4 and n_ploidy == 9 and n_mnv99 == 99 and mnv_sum["all_99_lf_op_a_exact"] == 0 and mnv_sum["all_99_lf_op_a_complete_constit"] > 0,
        f"2x2={n_2x2} ploidy={n_ploidy} mnv99={n_mnv99} lf_exact=0 lf_constit={mnv_sum['all_99_lf_op_a_complete_constit']}/99",
    ))

    if ns.full_local:
        # Validate exact expected 540 sample IDs, templates, seeds, non-empty event bodies,
        # and complete gzipped VCF headers (including #CHROM column header).
        n_exp, valid_ckpts, valid_lf, valid_fb = validate_e2_local_cache(
            ROOT / "manifests/v3_sequencing_sample_manifest_1248.tsv",
            E2_CKPT_DIR,
            VCF_ARCH,
        )
        checks.append((
            "E2_full_local_540_1080",
            n_exp == 540 and valid_ckpts == 540 and valid_lf == 540 and valid_fb == 540,
            f"valid_ckpts={valid_ckpts}/540 valid_lf={valid_lf}/540 valid_fb={valid_fb}/540",
        ))

    # 4. E3 wet-lab SEQC2 invariants
    dual = e3["dual_scoring_63_rows"]
    neg_rows = [r for r in dual if r["sample_role"] == "negative_control"]
    tum_rows = [r for r in dual if r["sample_role"] == "tumor"]
    e3_neg_ok = len(neg_rows) == 15 and all(r["exact_tp"] == 0 and r["atomised_tp"] == 0 for r in neg_rows)
    e3_mon_ok = len(tum_rows) == 48 and all(r["atomised_tp"] >= r["exact_tp"] for r in tum_rows)
    checks.append((
        "E3_21runs_63rows_neg_tp0",
        e3["n_runs"] == 21 and e3["n_negative_control_runs"] == 5 and e3_neg_ok and e3_mon_ok,
        f"runs={e3['n_runs']} neg_rows={len(neg_rows)} tum_rows={len(tum_rows)}",
    ))

    cis5 = e3["physical_cis_phasing_bam_evidence_all5_100pct"]
    cis_ok = len(cis5) == 5 and all(c["alt1_ref2"] == 0 and c["ref1_alt2"] == 0 and c["alt_alt_cis"] > 0 for c in cis5)
    checks.append(("E3_all5_100pct_cis_phasing", cis_ok, f"5/5 100%-purity WGS conditions verified (0 single-ALT)"))

    with (LEDGER_DIR / "e3_seqc2_event_ledger.tsv").open("r", encoding="utf-8") as fh:
        e3_rows = list(csv.DictReader(fh, delimiter="\t"))
    keys = {(r["pair_id"], r["caller"], r["truth_event_id"]) for r in e3_rows}
    lf_unobs = sum(
        1 for r in e3_rows
        if r["caller"] == "lofreq_somatic" and r["primary_attribution_label"] == "absent_from_final_vcf_internal_stage_unobserved"
    )
    lf_old_bug = sum(
        1 for r in e3_rows
        if r["caller"] == "lofreq_somatic" and r["primary_attribution_label"] == "candidate_not_emitted_despite_highconf_bam_support"
    )
    cis_obs = sum(1 for r in e3_rows if r["phase_evidence_status"] == "cis_spanning_fragments_observed")
    checks.append((
        "E3_2100_unique_and_p0_fixes",
        len(e3_rows) == 2100 and len(keys) == 2100 and lf_unobs == 66 and lf_old_bug == 0 and cis_obs == 30,
        f"rows={len(e3_rows)} unique={len(keys)} lf_final_only={lf_unobs} cis_obs={cis_obs}",
    ))

    all_ok = all(ok for _, ok, _ in checks)
    for n, ok, det in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}: {det}")
    print(f"\nOVERALL RECONCILIATION: {'ALL_PASSED' if all_ok else 'FAILED'}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
