"""Event-level scoring, negative-control specificity, and StressGrid 4-cell decompositions."""
from __future__ import annotations

from typing import Any


def score_calls_against_truth_strict(
    call_keys: set[tuple[str, int, str, str]],
    *,
    sample_role: str,
    tumor_truth_map: dict[tuple[str, int, str, str], dict[str, Any]],
    callable_hc_mb: float,
    known_germline_set: set[tuple[str, int, str, str]] | None = None,
    disjoint_normal_support_set: set[tuple[str, int, str, str]] | None = None,
    unconfirmed_negative_loci: set[tuple[str, int, str, str]] | None = None,
) -> dict[str, Any]:
    """Score variant calls while enforcing strict TP=0 / FP-accounting on 0% negative controls.

    Fixes the legacy bug where a 0% normal sample emitting a call at a tumour truth coordinate
    was counted as TP=1, FP=0. When `sample_role == 'negative_control'`, expected somatic truth
    in the test sample is strictly empty: every somatic call in confirmed negative callable space
    counts toward FP (with any tumour-truth coincidence logged separately as diagnostic metadata).
    """
    if sample_role not in ("tumor", "negative_control"):
        raise ValueError(f"Invalid sample_role: {sample_role}")

    germ = known_germline_set or set()
    nsupp = disjoint_normal_support_set or set()
    unconf_neg = unconfirmed_negative_loci or set()

    hc_truth = {k for k, v in tumor_truth_map.items() if v.get("tier") == "HighConf"}
    mc_truth = {k for k, v in tumor_truth_map.items() if v.get("tier") == "MedConf"}
    all_tumor_truth = hc_truth | mc_truth

    if sample_role == "negative_control":
        # Negative control has ZERO true somatic mutations!
        eval_calls_raw = call_keys - unconf_neg
        unconf_hits_raw = call_keys & unconf_neg
        germ_hits_raw = eval_calls_raw & germ
        non_germ_fp_raw = eval_calls_raw - germ

        post_calls = (call_keys - nsupp) - unconf_neg
        unconf_hits_post = (call_keys - nsupp) & unconf_neg

        return {
            "sample_role": "negative_control",
            "callable_hc_mb": round(callable_hc_mb, 6),
            "raw_or_native_paired": {
                "total_calls": len(call_keys),
                "tp_highconf": 0,
                "tp_medconf": 0,
                "recall_highconf": None,
                "known_germline_calls": len(germ_hits_raw),
                "unconfirmed_negative_calls": len(unconf_hits_raw),
                "confirmed_somatic_fp": len(non_germ_fp_raw),
                "confirmed_somatic_fp_per_mb": round(len(non_germ_fp_raw) / max(1e-9, callable_hc_mb), 4),
                "coincident_with_tumor_truth_loci": len(non_germ_fp_raw & all_tumor_truth),
            },
            "disjoint_normal_postfiltered": {
                "total_calls": len(call_keys - nsupp),
                "tp_highconf": 0,
                "tp_medconf": 0,
                "recall_highconf": None,
                "unconfirmed_negative_calls": len(unconf_hits_post),
                "confirmed_somatic_fp": len(post_calls),
                "confirmed_somatic_fp_per_mb": round(len(post_calls) / max(1e-9, callable_hc_mb), 4),
                "coincident_with_tumor_truth_loci": len(post_calls & all_tumor_truth),
            },
        }

    # Tumor sample scoring
    non_truth_raw = (call_keys - all_tumor_truth) - unconf_neg
    germ_hits = non_truth_raw & germ
    clean_fp_raw = non_truth_raw - germ
    tp_hc_raw = len(call_keys & hc_truth)
    tp_mc_raw = len(call_keys & mc_truth)

    post_keys = call_keys - nsupp
    non_truth_post = (post_keys - all_tumor_truth) - unconf_neg
    tp_hc_post = len(post_keys & hc_truth)
    tp_mc_post = len(post_keys & mc_truth)

    return {
        "sample_role": "tumor",
        "callable_hc_mb": round(callable_hc_mb, 6),
        "raw_or_native_paired": {
            "total_calls": len(call_keys),
            "tp_highconf": tp_hc_raw,
            "n_highconf": len(hc_truth),
            "recall_highconf": round(tp_hc_raw / len(hc_truth), 5) if hc_truth else None,
            "tp_medconf": tp_mc_raw,
            "n_medconf": len(mc_truth),
            "known_germline_calls": len(germ_hits),
            "confirmed_somatic_fp": len(clean_fp_raw),
            "confirmed_somatic_fp_per_mb": round(len(clean_fp_raw) / max(1e-9, callable_hc_mb), 4),
            "precision_highconf": round(tp_hc_raw / max(1, tp_hc_raw + len(clean_fp_raw)), 5)
            if (tp_hc_raw + len(clean_fp_raw)) > 0
            else None,
        },
        "disjoint_normal_postfiltered": {
            "total_calls": len(post_keys),
            "tp_highconf": tp_hc_post,
            "n_highconf": len(hc_truth),
            "recall_highconf": round(tp_hc_post / len(hc_truth), 5) if hc_truth else None,
            "tp_medconf": tp_mc_post,
            "n_medconf": len(mc_truth),
            "confirmed_somatic_fp": len(non_truth_post),
            "confirmed_somatic_fp_per_mb": round(len(non_truth_post) / max(1e-9, callable_hc_mb), 4),
            "precision_highconf": round(tp_hc_post / max(1, tp_hc_post + len(non_truth_post)), 5)
            if (tp_hc_post + len(non_truth_post)) > 0
            else None,
        },
    }


def compute_support_detection_table(
    event_records: list[dict[str, Any]],
    *,
    support_field: str,
    status_field: str | None,
    detected_field: str,
    min_support: int = 2,
    common_event_ids: set[str] | None = None,
) -> dict[str, Any]:
    """Build exact 4-cell (Support S x Detection D) + rejected + tech-failure accounting table.

    Denominators are strictly separated:
      - overall_recall = n_detected_total / n_all_truth
      - support_rate_among_evaluable = (S1_D1 + S1_D0) / n_evaluable
      - support_rate_of_all_truth = (S1_D1 + S1_D0) / n_all_truth
      - conditional_recall_given_support = S1_D1 / (S1_D1 + S1_D0)
    """
    recs = (
        [r for r in event_records if r["event_id"] in common_event_ids]
        if common_event_ids is not None
        else list(event_records)
    )
    n_all = len(recs)
    s1_d1 = s1_d0 = s0_d1 = s0_d0 = 0
    n_rejected_d1 = n_rejected_d0 = 0
    n_tech_fail = 0

    for r in recs:
        det = bool(r[detected_field])
        st = r.get(status_field) if status_field else "evaluated_accepted"
        val = r.get(support_field)

        if st == "technical_failure":
            n_tech_fail += 1
            continue
        if st in ("rejected_homology", "rejected_repeat_mask", "not_provided") or val is None:
            if det:
                n_rejected_d1 += 1
            else:
                n_rejected_d0 += 1
            continue

        sup = int(val) >= min_support
        if sup and det:
            s1_d1 += 1
        elif sup and not det:
            s1_d0 += 1
        elif (not sup) and det:
            s0_d1 += 1
        else:
            s0_d0 += 1

    n_rejected = n_rejected_d1 + n_rejected_d0
    n_evaluable = s1_d1 + s1_d0 + s0_d1 + s0_d0
    assert n_evaluable + n_rejected + n_tech_fail == n_all, "Event conservation violated"

    n_supported = s1_d1 + s1_d0
    n_detected_all = s1_d1 + s0_d1 + n_rejected_d1

    return {
        "n_all_truth": n_all,
        "n_evaluable": n_evaluable,
        "evaluable_fraction": round(n_evaluable / n_all, 5) if n_all > 0 else None,
        "n_supported": n_supported,
        "n_detected_all": n_detected_all,
        "cells": {
            "S1_D1_supported_and_detected": s1_d1,
            "S1_D0_supported_but_missed": s1_d0,
            "S0_D1_low_support_yet_detected": s0_d1,
            "S0_D0_low_support_and_missed": s0_d0,
            "rejected_evidence_detected": n_rejected_d1,
            "rejected_evidence_missed": n_rejected_d0,
            "technical_failure": n_tech_fail,
        },
        "rates": {
            "overall_recall_all_truth": round(n_detected_all / n_all, 5) if n_all > 0 else None,
            "support_rate_among_evaluable": round(n_supported / n_evaluable, 5) if n_evaluable > 0 else None,
            "support_rate_of_all_truth": round(n_supported / n_all, 5) if n_all > 0 else None,
            "conditional_recall_given_support": round(s1_d1 / n_supported, 5) if n_supported > 0 else None,
        },
    }


def decompose_prethreshold_af_qual(
    candidates_for_truth: list[dict[str, Any] | None],
    *,
    min_qual: float,
    min_af: float,
) -> dict[str, Any]:
    """5-state AF x QUAL cross-tabulation separating `candidate_not_emitted` from AF=0/QUAL=0."""
    eps = 1e-7
    counts = {
        "pass_both_af_and_qual": 0,
        "fail_af_only": 0,
        "fail_qual_only": 0,
        "fail_both_af_and_qual": 0,
        "candidate_not_emitted": 0,
    }
    for cand in candidates_for_truth:
        if cand is None:
            counts["candidate_not_emitted"] += 1
            continue
        ok_q = float(cand["qual"]) + eps >= min_qual
        ok_af = float(cand["af"]) + eps >= min_af
        if ok_q and ok_af:
            counts["pass_both_af_and_qual"] += 1
        elif ok_q and (not ok_af):
            counts["fail_af_only"] += 1
        elif (not ok_q) and ok_af:
            counts["fail_qual_only"] += 1
        else:
            counts["fail_both_af_and_qual"] += 1
    n_tot = len(candidates_for_truth)
    assert sum(counts.values()) == n_tot
    return {"n_events": n_tot, "counts": counts}
