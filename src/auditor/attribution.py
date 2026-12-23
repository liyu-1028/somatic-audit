"""Non-circular multi-layer short-variant attribution across Sim-QC, Real-Data, and BAM-only modes."""
from __future__ import annotations

from typing import Any

from src.auditor.vcf_parse import OperatingProfile


def evaluate_l3a_independent(l3a: dict[str, Any] | None, min_support: int = 2) -> dict[str, Any]:
    """Stage 1: Independent Layer 3a FASTQ assessment (zero knowledge of BAM or VCF)."""
    if l3a is None or l3a.get("fastq_status") == "not_provided":
        return {"verdict": "not_evaluated", "support_count": None, "reason": "fastq_not_provided"}
    st = l3a["fastq_status"]
    if st == "technical_failure":
        return {"verdict": "technical_failure", "support_count": None, "reason": l3a.get("rejection_reason")}
    if st in ("rejected_homology", "rejected_repeat_mask"):
        return {
            "verdict": "rejected_uninformative",
            "support_count": None,
            "reason": l3a.get("rejection_reason"),
        }
    cnt = l3a.get("accepted_alt_fragments")
    if cnt is None:
        cnt = l3a.get("accepted_alt_reads")
    assert cnt is not None
    if cnt >= min_support:
        return {"verdict": "supported_ge2", "support_count": int(cnt), "reason": st}
    return {"verdict": "low_support_lt2", "support_count": int(cnt), "reason": st}


def evaluate_l3b_independent(l3b: dict[str, Any] | None, min_support: int = 2) -> dict[str, Any]:
    """Stage 2: Independent Layer 3b BAM assessment (zero knowledge of FASTQ or VCF)."""
    if l3b is None:
        return {"verdict": "not_evaluated", "highconf_fragments": None, "all_fragments": None}
    hc_frags = int(l3b.get("bam_ao_highconf_fragments", l3b.get("bam_ao", 0)))
    all_frags = int(l3b.get("bam_ao_fragments", l3b.get("bam_ao", 0)))
    mq0_eff = float(l3b.get("bam_mapq0_frac_effective", 0.0))

    if hc_frags >= min_support:
        verdict = "highconf_supported_ge2"
    elif all_frags >= min_support and mq0_eff >= 0.50:
        verdict = "low_highconf_mapq0"
    elif all_frags >= min_support:
        verdict = "low_highconf_baseq"
    elif mq0_eff >= 0.50:
        verdict = "low_support_with_locus_mapq0"
    else:
        verdict = "low_support_lt2"
    return {
        "verdict": verdict,
        "highconf_fragments": hc_frags,
        "all_fragments": all_frags,
        "mapq0_frac_effective": mq0_eff,
    }


def compare_l3a_and_l3b(l3a_ind: dict[str, Any], l3b_ind: dict[str, Any]) -> str:
    """Stage 3: Non-circular comparison of independent FASTQ and BAM verdicts.

    Crucially, if Layer 3a was rejected by the homology guard, falling back to BAM is
    recorded as `l3a_rejected_fallback_to_bam` and NEVER counted as FASTQ rescue.
    """
    v_a = l3a_ind["verdict"]
    v_b = l3b_ind["verdict"]
    if v_a == "not_evaluated" or v_b == "not_evaluated":
        return "single_modality_only"
    if v_a == "technical_failure":
        return "l3a_technical_failure"
    if v_a == "rejected_uninformative":
        return "l3a_rejected_fallback_to_bam"

    a_sup = v_a == "supported_ge2"
    b_hc_sup = v_b == "highconf_supported_ge2"
    if a_sup and b_hc_sup:
        return "concordant_supported"
    if (not a_sup) and (not b_hc_sup) and v_b != "low_highconf_mapq0":
        return "concordant_low_support"
    if a_sup and (not b_hc_sup):
        # High FASTQ support vs low high-confidence BAM support: recorded strictly as divergence
        return "high_fastq_low_highconf_bam_divergence"
    return "low_fastq_high_bam_conflict"


_PRIMARY_PRECEDENCE = [
    "called_exact_tp",
    "fastq_exact_probe_flank_mismatch",
    "representation_mismatch_equivalent_called",
    "representation_difference_split_mnv",
    "template_injection_failure",
    "evidence_conflict_fastq_vs_bam",
    "weak_conflict_low_fastq_vs_bam",
    "explicit_caller_filter_rejected",
    "explicit_caller_status_rejected",
    "consistent_with_diploid_qual_collapse",
    "caller_af_threshold_miss",
    "caller_score_or_ao_threshold_miss",
    "alignment_mapq0_ambiguity",
    "alignment_low_baseq_or_mapq_loss",
    "physical_stochastic_dropout",
    "low_raw_read_support_unverified_injection",
    "post_alignment_low_support_probe_rejected",
    "post_alignment_low_support",
    "candidate_not_emitted_despite_highconf_bam_support",
    "absent_from_final_vcf_internal_stage_unobserved",
    "unresolved_bam_only",
    "unknown_insufficient_evidence",
]


def _select_primary_and_secondary(raw_labels: list[str]) -> tuple[str, list[str]]:
    uniq = sorted(set(raw_labels))
    order = {lb: idx for idx, lb in enumerate(_PRIMARY_PRECEDENCE)}
    uniq.sort(key=lambda lb: (order.get(lb, 999), lb))
    return uniq[0], uniq[1:]


def attribute_short_variant(
    ev: dict[str, Any],
    *,
    has_l2: bool,
    has_l3a: bool,
    has_l3b: bool,
    profile: OperatingProfile,
) -> dict[str, Any]:
    """Deterministic event attribution recording independent L3a, L3b, and joint verdicts."""
    l3a_dict = ev.get("l3a")
    l3b_dict = ev.get("l3b")
    l3a_ind = evaluate_l3a_independent(l3a_dict if has_l3a else None)
    l3b_ind = evaluate_l3b_independent(l3b_dict if has_l3b else None)
    relation = compare_l3a_and_l3b(l3a_ind, l3b_ind)

    # Phase-evidence status is strictly separate from constituent recovery:
    # For representation_mismatch_equivalent_called, confidence="confirmed" confirms
    # constituent-allele / parent-record representation recovery ONLY and never asserts
    # cis phase unless spanning high-confidence BAM cis fragments are observed.
    is_mnv_or_equiv = (
        ev.get("modality") == "MNV"
        or bool(ev.get("layer4_equivalent_parents"))
        or bool(ev.get("layer4_called_atomised") and not ev.get("layer4_called_exact"))
    )
    if not is_mnv_or_equiv:
        phase_evidence_status = "not_applicable"
    elif not has_l3b or l3b_dict is None:
        phase_evidence_status = "phase_not_assessed_no_bam"
    elif max(
        int(l3b_dict.get("bam_cis_highconf_fragments") or 0),
        int(ev.get("parent_cis_highconf_fragments") or 0),
    ) > 0:
        phase_evidence_status = "cis_spanning_fragments_observed"
    else:
        phase_evidence_status = "phase_unknown_no_spanning_cis_fragments"

    base_stages = {
        "l3a_independent": l3a_ind,
        "l3b_independent": l3b_ind,
        "l3a_vs_l3b_relation": relation,
        "phase_evidence_status": phase_evidence_status,
    }

    # Exact Layer 4 call passed operating profile
    if ev["layer4_called_exact"]:
        if (
            has_l3a
            and l3a_ind["verdict"] == "supported_ge2"
            and l3a_dict is not None
            and l3a_dict.get("fastq_status") == "evaluated_accepted"
            and int(l3a_dict.get("comp_exact_alt_fragments", 0)) <= 1
            and int(l3a_dict.get("accepted_alt_fragments") or 0) >= 5
        ):
            return {
                "status": "diagnosed",
                "confidence": "confirmed",
                "primary_label": "fastq_exact_probe_flank_mismatch",
                "secondary_observations": [],
                "labels": ["fastq_exact_probe_flank_mismatch"],
                **base_stages,
            }
        return {
            "status": "true_positive",
            "confidence": "confirmed",
            "primary_label": "called_exact_tp",
            "secondary_observations": [],
            "labels": ["called_exact_tp"],
            **base_stages,
        }

    # Equivalent passing record exists (e.g. intact cis-MNV covering split SNV truth or split constituents).
    # Note: confidence="confirmed" here confirms constituent-allele / equivalent-record recovery ONLY;
    # physical cis phasing is reported independently via phase_evidence_status.
    if ev.get("layer4_called_atomised") and not ev["layer4_called_exact"]:
        sec: list[str] = []
        if ev.get("layer4_raw_emitted") and not ev.get("layer4_raw_passed"):
            sec.append("exact_record_filtered_while_equivalent_passed")
        return {
            "status": "diagnosed",
            "confidence": "confirmed",
            "confidence_scope": "constituent_or_equivalent_record_recovery_only",
            "primary_label": "representation_mismatch_equivalent_called",
            "secondary_observations": sec,
            "labels": ["representation_mismatch_equivalent_called", *sec],
            **base_stages,
        }

    # Layer 2 template injection check (Sim-QC mode only)
    l2_val = ev.get("layer2_injected")
    if has_l2 and l2_val is False:
        return {
            "status": "diagnosed",
            "confidence": "confirmed",
            "primary_label": "template_injection_failure",
            "secondary_observations": [],
            "labels": ["template_injection_failure"],
            **base_stages,
        }

    labels: list[str] = []
    confidences: list[str] = []

    hc_bam_frags = int(l3b_ind["highconf_fragments"] or 0) if has_l3b else 0
    all_bam_frags = int(l3b_ind["all_fragments"] or 0) if has_l3b else 0
    mq0_eff = float(l3b_ind.get("mapq0_frac_effective") or 0.0) if has_l3b else 0.0

    # --- Upstream / Alignment Support Assessment ---
    if has_l3a:
        v_a = l3a_ind["verdict"]
        if v_a == "low_support_lt2":
            if has_l3b and all_bam_frags >= 5:
                labels.append("evidence_conflict_fastq_vs_bam")
                confidences.append("conflict")
            elif has_l3b and all_bam_frags >= 2:
                labels.append("weak_conflict_low_fastq_vs_bam")
                confidences.append("conflict")
            else:
                if has_l2 and l2_val is True:
                    labels.append("physical_stochastic_dropout")
                    confidences.append("confirmed")
                else:
                    labels.append("low_raw_read_support_unverified_injection")
                    confidences.append("consistent_with")
        elif v_a == "rejected_uninformative":
            # Probe rejected by homology guard: NEVER classify as confirmed sampling dropout!
            if has_l3b and all_bam_frags <= 1:
                labels.append("post_alignment_low_support_probe_rejected")
                confidences.append("consistent_with")
    elif has_l3b:
        # BAM-only external mode (e.g. SEQC2 BAM slices): strictly post-alignment observational labels!
        if all_bam_frags <= 1 and mq0_eff < 0.50:
            labels.append("post_alignment_low_support")
            confidences.append("consistent_with")

    # Alignment MAPQ=0 / low-baseQ high-confidence loss
    if has_l3b:
        if mq0_eff >= 0.50:
            labels.append("alignment_mapq0_ambiguity")
            confidences.append("confirmed" if all_bam_frags >= 2 else "consistent_with")
        elif all_bam_frags >= 2 and hc_bam_frags <= 1:
            labels.append("alignment_low_baseq_or_mapq_loss")
            confidences.append("confirmed")

    # Representation difference (split MNV)
    if ev.get("layer4_constituents_called"):
        if not has_l3b:
            labels.append("representation_difference_split_mnv")
            confidences.append("consistent_with")
        elif int((l3b_dict or {}).get("bam_cis_highconf_fragments", (l3b_dict or {}).get("bam_cis_reads", 0))) >= 2:
            labels.append("representation_difference_split_mnv")
            confidences.append("confirmed")

    # Caller raw-candidate filtering & score thresholds
    if ev.get("layer4_raw_emitted"):
        eps = 1e-7
        raw_ao = int(ev.get("layer4_raw_ao", 0))
        raw_af = float(ev.get("layer4_raw_af", 0.0))
        raw_q = float(ev.get("layer4_raw_qual", 0.0))
        raw_pass = bool(ev.get("layer4_raw_passed", False))
        raw_fstate = str(ev.get("layer4_raw_filter_state", "UNFILTERED"))
        raw_istatus = ev.get("layer4_raw_info_status")

        if (
            profile.caller_family == "freebayes"
            and profile.min_qual > 0.0
            and raw_ao >= 5
            and raw_af + eps >= profile.min_af
            and raw_q + eps < profile.min_qual
        ):
            labels.append("consistent_with_diploid_qual_collapse")
            confidences.append("consistent_with")
        else:
            added_caller = False
            if profile.require_pass and (not raw_pass) and raw_fstate == "FILTERED":
                labels.append("explicit_caller_filter_rejected")
                added_caller = True
            elif profile.required_info_status and (raw_istatus not in profile.required_info_status):
                labels.append("explicit_caller_status_rejected")
                added_caller = True
            elif raw_ao >= 2 or raw_af > 0.0:
                if raw_af + eps < profile.min_af:
                    labels.append("caller_af_threshold_miss")
                    added_caller = True
                elif raw_q + eps < profile.min_qual or raw_ao < profile.min_ao:
                    labels.append("caller_score_or_ao_threshold_miss")
                    added_caller = True
            if added_caller:
                confidences.append("confirmed")
    else:
        # Candidate not emitted at all despite clean post-alignment support and no equivalent/split recovery
        if (
            has_l3b
            and hc_bam_frags >= 2
            and mq0_eff < 0.50
            and not ev.get("layer4_constituents_called")
            and not ev.get("layer4_called_atomised")
        ):
            if ev.get("layer4_equivalent_parent_filtered"):
                labels.append("explicit_caller_filter_rejected")
                confidences.append("confirmed")
            elif profile.final_only:
                labels.append("absent_from_final_vcf_internal_stage_unobserved")
                confidences.append("consistent_with")
            else:
                labels.append("candidate_not_emitted_despite_highconf_bam_support")
                confidences.append("consistent_with")

    if not labels:
        unk = "unresolved_bam_only" if (not has_l3a and has_l3b) else "unknown_insufficient_evidence"
        return {
            "status": "unknown",
            "confidence": "unknown",
            "primary_label": unk,
            "secondary_observations": [],
            "labels": [unk],
            **base_stages,
        }

    if "conflict" in confidences:
        overall_conf = "conflict"
    elif all(c == "confirmed" for c in confidences):
        overall_conf = "confirmed"
    else:
        overall_conf = "consistent_with"

    prim, sec = _select_primary_and_secondary(labels)
    return {
        "status": "diagnosed",
        "confidence": overall_conf,
        "primary_label": prim,
        "secondary_observations": sec,
        "labels": [prim, *sec],
        **base_stages,
    }
