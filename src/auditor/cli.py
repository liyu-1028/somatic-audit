"""Unified CLI entrypoint for cross-layer short-variant physical truth auditing."""
from __future__ import annotations

import argparse
import csv
import json
import time
import uuid
from collections import Counter
from pathlib import Path
from typing import Any

import pysam

from src.auditor.attribution import attribute_short_variant
from src.auditor.bam_inspect import inspect_bam_locus
from src.auditor.probes import (
    VALID_PROBE_MODES,
    VALID_SEARCH_SCOPES,
    build_variant_probe,
    evaluate_probe_homology_guard,
    left_normalize,
    load_reference_search_segments,
    scan_fastq_probes,
)
from src.auditor.provenance import build_run_manifest
from src.auditor.vcf_parse import PROFILES, OperatingProfile, atomize_variant, load_vcf_calls

pysam.set_verbosity(0)


def load_truth_tsv(truth_path: Path, fa: pysam.FastaFile) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    with truth_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for idx, r in enumerate(reader, start=1):
            chrom = r.get("chrom") or r.get("chrom_hg38") or r.get("CHROM")
            pos_s = r.get("pos") or r.get("pos_hg38") or r.get("POS")
            ref = r.get("ref") or r.get("ref_hg38") or r.get("REF")
            alt = r.get("alt") or r.get("alt_hg38") or r.get("ALT")
            if not (chrom and pos_s and ref and alt):
                raise ValueError(f"Row {idx} missing chrom/pos/ref/alt columns in {truth_path}")
            c_n, p_n, r_n, a_n = left_normalize(fa, chrom.strip(), int(pos_s), ref.strip(), alt.strip())
            eid = r.get("event_id") or f"EV_{idx:04d}_{c_n}_{p_n}_{r_n}_{a_n}"
            exp_vaf = float(r["expected_vaf"]) if r.get("expected_vaf") not in (None, "") else None
            rep_s = str(r.get("repeat_ctx") or r.get("repeat_or_homopolymer") or "").strip().lower()
            rep_ctx = rep_s in ("1", "true", "yes")
            if len(r_n) == len(a_n):
                mod = "SNV" if len(r_n) == 1 else "MNV"
            else:
                mod = "INDEL"
            rows.append(
                {
                    "event_id": eid,
                    "chrom": c_n,
                    "pos": p_n,
                    "ref": r_n,
                    "alt": a_n,
                    "modality": mod,
                    "expected_vaf": exp_vaf,
                    "repeat_ctx": rep_ctx,
                    "gene": r.get("gene") or r.get("Hugo_Symbol") or "",
                }
            )
    return rows


def load_layer2_log(path: Path | None) -> dict[str, bool] | None:
    if path is None:
        return None
    if path.suffix.lower() == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        return {str(k): bool(v) for k, v in data.items()}
    out: dict[str, bool] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            eid = r.get("event_id")
            inj = r.get("injected", "1").strip().lower() in ("1", "true", "yes")
            if eid:
                out[eid] = inj
    return out


def run_short_variant_audit(
    *,
    fasta_path: Path,
    truth_path: Path,
    vcf_path: Path,
    profile: OperatingProfile,
    bam_path: Path | None = None,
    fastq_paths: list[Path] | None = None,
    layer2_path: Path | None = None,
    panel_bed: Path | None = None,
    probe_mode: str = "guarded_competitive",
    search_scope: str | None = None,
    flank_bp: int = 12,
    max_flank_mm: int = 2,
    min_highconf_mapq: int = 20,
    min_highconf_baseq: int = 20,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
    run_id: str | None = None,
) -> dict[str, Any]:
    """Programmatic single-entry pipeline used identically by CLI, benchmarks, and controls."""
    t0 = time.perf_counter()
    fq_list = [Path(p) for p in (fastq_paths or [])]
    eff_scope = search_scope or ("panel_padded" if panel_bed is not None else "local_window")
    rid = run_id or f"audit_{int(time.time())}_{uuid.uuid4().hex[:8]}"

    fa = pysam.FastaFile(str(fasta_path))
    truth_rows = load_truth_tsv(truth_path, fa)
    l2_map = load_layer2_log(layer2_path)
    exact_raw_map, called_exact, called_atom, vcf_meta = load_vcf_calls(
        vcf_path,
        fa,
        profile,
        tumor_sample=tumor_sample,
        normal_sample=normal_sample,
    )
    # Build atom -> parent VCF record index for exact parent-child representation auditing
    atom_to_parents: dict[tuple[str, int, str, str], list[dict[str, Any]]] = {}
    for pk, pval in exact_raw_map.items():
        for ak in atomize_variant(*pk):
            if ak != pk:
                atom_to_parents.setdefault(ak, []).append(
                    {
                        "parent_key": f"{pk[0]}:{pk[1]} {pk[2]}>{pk[3]}",
                        "chrom": pk[0],
                        "pos": pk[1],
                        "ref": pk[2],
                        "alt": pk[3],
                        "alt_index": pval.get("alt_index", 0),
                        "filters": pval.get("filters", []),
                        "passed": bool(pval.get("passed", False)),
                        "passes_profile": bool(pval.get("passes_profile", False)),
                    }
                )

    probes = [
        build_variant_probe(
            fa,
            event_id=r["event_id"],
            chrom=r["chrom"],
            pos1=r["pos"],
            ref=r["ref"],
            alt=r["alt"],
            flank=flank_bp,
            repeat_ctx=r["repeat_ctx"],
        )
        for r in truth_rows
    ]

    guard_map: dict[str, dict[str, Any]] | None = None
    if probe_mode == "guarded_competitive":
        segments = load_reference_search_segments(
            fa,
            search_scope=eff_scope,
            panel_bed=panel_bed,
            probes=probes,
        )
        guard_map = evaluate_probe_homology_guard(
            probes,
            segments,
            search_scope=eff_scope,
            max_flank_mm=max_flank_mm,
        )

    has_l3a = len(fq_list) > 0
    fq_results = (
        scan_fastq_probes(
            fq_list,
            probes,
            probe_mode=probe_mode,
            max_flank_mm=max_flank_mm,
            guard_map=guard_map,
        )
        if has_l3a
        else {}
    )

    has_l3b = bam_path is not None
    bam_fh = pysam.AlignmentFile(str(bam_path), "rb") if has_l3b else None
    has_l2 = l2_map is not None
    parent_bam_cache: dict[tuple[str, int, str, str], dict[str, Any]] = {}

    audited_events: list[dict[str, Any]] = []
    primary_label_counts: Counter[str] = Counter()
    secondary_obs_counts: Counter[str] = Counter()
    label_counts: Counter[str] = Counter()
    conf_counts: Counter[str] = Counter()
    n_tp = 0
    n_tp_atom = 0

    for r in truth_rows:
        eid = r["event_id"]
        k = (r["chrom"], r["pos"], r["ref"], r["alt"])
        is_exact = k in called_exact
        if is_exact:
            n_tp += 1

        constit_called = False
        if r["modality"] == "MNV":
            comps = [
                (r["chrom"], r["pos"] + off, rb, ab)
                for off, (rb, ab) in enumerate(zip(r["ref"], r["alt"]))
                if rb != ab
            ]
            constit_called = bool(comps) and all(c in called_atom for c in comps)

        is_atom = (k in called_atom) or constit_called
        if is_atom:
            n_tp_atom += 1
        eq_parents = atom_to_parents.get(k, [])
        eq_parent_filtered = any(not p["passes_profile"] for p in eq_parents) and not any(
            p["passes_profile"] for p in eq_parents
        )

        raw_hit = exact_raw_map.get(k)
        l3a_ev = fq_results.get(eid) if has_l3a else None
        l3b_ev = (
            inspect_bam_locus(
                bam_fh,
                fa,
                r["chrom"],
                r["pos"],
                r["ref"],
                r["alt"],
                min_highconf_mapq=min_highconf_mapq,
                min_highconf_baseq=min_highconf_baseq,
            )
            if bam_fh is not None
            else None
        )

        parent_cis_hc_frags = 0
        if bam_fh is not None and eq_parents:
            for p_info in eq_parents:
                pk_t = (p_info["chrom"], int(p_info["pos"]), p_info["ref"], p_info["alt"])
                if pk_t not in parent_bam_cache:
                    parent_bam_cache[pk_t] = inspect_bam_locus(
                        bam_fh,
                        fa,
                        pk_t[0],
                        pk_t[1],
                        pk_t[2],
                        pk_t[3],
                        min_highconf_mapq=min_highconf_mapq,
                        min_highconf_baseq=min_highconf_baseq,
                    )
                parent_cis_hc_frags = max(
                    parent_cis_hc_frags,
                    int(parent_bam_cache[pk_t].get("bam_cis_highconf_fragments") or 0),
                )

        ev: dict[str, Any] = {
            **r,
            "layer2_injected": l2_map.get(eid, None) if l2_map is not None else None,
            "l3a": l3a_ev,
            "l3b": l3b_ev,
            "parent_cis_highconf_fragments": parent_cis_hc_frags,
            # Flat summary mirrors for downstream TSV / backwards compatibility
            "fastq_status": l3a_ev["fastq_status"] if l3a_ev else "not_provided",
            "fastq_accepted_alt_fragments": l3a_ev["accepted_alt_fragments"] if l3a_ev else None,
            "fastq_accepted_alt_reads": l3a_ev["accepted_alt_reads"] if l3a_ev else None,
            "bam_dp_fragments": l3b_ev["bam_dp_fragments"] if l3b_ev else None,
            "bam_ao_fragments": l3b_ev["bam_ao_fragments"] if l3b_ev else None,
            "bam_ao_highconf_fragments": l3b_ev["bam_ao_highconf_fragments"] if l3b_ev else None,
            "bam_mapq0_frac_effective": l3b_ev["bam_mapq0_frac_effective"] if l3b_ev else None,
            "layer4_called_exact": is_exact,
            "layer4_called_atomised": is_atom,
            "layer4_constituents_called": constit_called,
            "layer4_equivalent_parents": eq_parents,
            "layer4_equivalent_parent_filtered": eq_parent_filtered,
            "layer4_raw_emitted": raw_hit is not None,
            "layer4_raw_qual": raw_hit["qual"] if raw_hit else None,
            "layer4_raw_ao": raw_hit["ao"] if raw_hit else None,
            "layer4_raw_af": raw_hit["af"] if raw_hit else None,
            "layer4_raw_passed": raw_hit["passed"] if raw_hit else None,
            "layer4_raw_filter_state": raw_hit["filter_state"] if raw_hit else None,
            "layer4_raw_filters": raw_hit["filters"] if raw_hit else None,
            "layer4_raw_info_status": raw_hit["info_status"] if raw_hit else None,
        }
        diag = attribute_short_variant(
            ev,
            has_l2=has_l2,
            has_l3a=has_l3a,
            has_l3b=has_l3b,
            profile=profile,
        )
        ev["attribution_status"] = diag["status"]
        ev["attribution_confidence"] = diag["confidence"]
        ev["phase_evidence_status"] = diag["phase_evidence_status"]
        ev["primary_attribution_label"] = diag["primary_label"]
        ev["secondary_observations"] = diag["secondary_observations"]
        ev["attribution_labels"] = diag["labels"]
        ev["l3a_independent"] = diag["l3a_independent"]
        ev["l3b_independent"] = diag["l3b_independent"]
        ev["l3a_vs_l3b_relation"] = diag["l3a_vs_l3b_relation"]

        conf_counts[diag["confidence"]] += 1
        primary_label_counts[diag["primary_label"]] += 1
        for sobs in diag["secondary_observations"]:
            secondary_obs_counts[sobs] += 1
        for lb in diag["labels"]:
            label_counts[lb] += 1
        audited_events.append(ev)

    if bam_fh is not None:
        bam_fh.close()
    fa.close()

    cfg = {
        "profile": {
            "name": profile.name,
            "caller_family": profile.caller_family,
            "min_qual": profile.min_qual,
            "min_af": profile.min_af,
            "min_ao": profile.min_ao,
            "require_pass": profile.require_pass,
            "required_info_status": list(profile.required_info_status),
        },
        "probe_mode": probe_mode,
        "search_scope": eff_scope if probe_mode == "guarded_competitive" else None,
        "flank_bp": flank_bp,
        "max_flank_mm": max_flank_mm,
        "min_highconf_mapq": min_highconf_mapq,
        "min_highconf_baseq": min_highconf_baseq,
        "tumor_sample": vcf_meta["resolved_tumor_sample"],
        "normal_sample": vcf_meta["resolved_normal_sample"],
    }
    inputs_dict: dict[str, Path | None] = {
        "fasta": fasta_path,
        "truth": truth_path,
        "vcf": vcf_path,
        "bam": bam_path,
        "panel_bed": panel_bed,
        "layer2_log": layer2_path,
    }
    for idx_fq, fqp in enumerate(fq_list, start=1):
        inputs_dict[f"fastq_{idx_fq}"] = fqp

    manifest = build_run_manifest(
        run_id=rid,
        execution_mode="fresh_extraction",
        config=cfg,
        inputs=inputs_dict,
    )

    n_tot = len(audited_events)
    if has_l2:
        op_mode = "full_5layer_sim_qc"
    elif has_l3a:
        op_mode = "real_data_fastq_bam_vcf"
    elif has_l3b:
        op_mode = "real_data_bam_vcf_only"
    else:
        op_mode = "vcf_only"

    return {
        "run_manifest": manifest,
        "operating_mode": op_mode,
        "vcf_metadata": vcf_meta,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
        "n_truth_events": n_tot,
        "n_called_exact": n_tp,
        "n_called_atomised": n_tp_atom,
        "n_missed_exact": n_tot - n_tp,
        "exact_recall": round(n_tp / n_tot, 4) if n_tot > 0 else None,
        "atomised_recall": round(n_tp_atom / n_tot, 4) if n_tot > 0 else None,
        "confidence_counts": dict(conf_counts),
        "primary_label_counts": dict(primary_label_counts),
        "secondary_observation_counts": dict(secondary_obs_counts),
        "label_counts": dict(label_counts),
        "events": audited_events,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Unified Cross-Layer Short-Variant Physical Truth Auditor CLI."
    )
    ap.add_argument("--fasta", required=True, type=Path, help="Indexed reference FASTA (.fa + .fai).")
    ap.add_argument("--truth", required=True, type=Path, help="Truth short-variant TSV.")
    ap.add_argument("--vcf", required=True, type=Path, help="Caller VCF (.vcf or .vcf.gz).")
    ap.add_argument("--bam", type=Path, default=None, help="Optional coordinate-sorted indexed BAM.")
    ap.add_argument("--fastq", type=Path, nargs="*", default=None, help="Optional raw FASTQ files (R1 [R2]).")
    ap.add_argument("--panel-bed", type=Path, default=None, help="Optional target panel BED for probe homology guard.")
    ap.add_argument("--layer2-log", type=Path, default=None, help="Optional Layer 2 template injection log.")
    ap.add_argument("--profile", choices=sorted(PROFILES.keys()), default="custom")
    ap.add_argument("--min-qual", type=float, default=None)
    ap.add_argument("--min-af", type=float, default=None)
    ap.add_argument("--min-ao", type=int, default=None)
    ap.add_argument("--require-pass", dest="require_pass", action="store_true", default=None)
    ap.add_argument("--no-require-pass", dest="require_pass", action="store_false")
    ap.add_argument("--caller-family", choices=["freebayes", "lofreq", "vardict", "mutect2", "strelka2", "generic"], default=None)
    ap.add_argument("--tumor-sample", type=str, default=None, help="Explicit tumour sample column name in multi-sample VCF.")
    ap.add_argument("--normal-sample", type=str, default=None, help="Optional normal sample column name in paired VCF.")
    ap.add_argument("--probe-mode", choices=list(VALID_PROBE_MODES), default="guarded_competitive")
    ap.add_argument("--search-scope", choices=list(VALID_SEARCH_SCOPES), default=None)
    ap.add_argument("--flank", type=int, default=12)
    ap.add_argument("--max-flank-mm", type=int, default=2)
    ap.add_argument("--min-highconf-mapq", type=int, default=20)
    ap.add_argument("--min-highconf-baseq", type=int, default=20)
    ap.add_argument("--run-id", type=str, default=None)
    ap.add_argument("--out", required=True, type=Path, help="Output JSON report path.")
    ap.add_argument("--out-tsv", type=Path, default=None, help="Optional flat TSV summary output path.")
    args = ap.parse_args(argv)

    base_p = PROFILES[args.profile]
    prof = OperatingProfile(
        name=base_p.name,
        caller_family=args.caller_family if args.caller_family is not None else base_p.caller_family,
        min_qual=args.min_qual if args.min_qual is not None else base_p.min_qual,
        min_af=args.min_af if args.min_af is not None else base_p.min_af,
        min_ao=args.min_ao if args.min_ao is not None else base_p.min_ao,
        require_pass=args.require_pass if args.require_pass is not None else base_p.require_pass,
        required_info_status=base_p.required_info_status,
    )

    report = run_short_variant_audit(
        fasta_path=args.fasta,
        truth_path=args.truth,
        vcf_path=args.vcf,
        profile=prof,
        bam_path=args.bam,
        fastq_paths=args.fastq,
        layer2_path=args.layer2_log,
        panel_bed=args.panel_bed,
        probe_mode=args.probe_mode,
        search_scope=args.search_scope,
        flank_bp=args.flank,
        max_flank_mm=args.max_flank_mm,
        min_highconf_mapq=args.min_highconf_mapq,
        min_highconf_baseq=args.min_highconf_baseq,
        tumor_sample=args.tumor_sample,
        normal_sample=args.normal_sample,
        run_id=args.run_id,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2), encoding="utf-8")

    if args.out_tsv is not None and report["events"]:
        args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
        scalar_cols = [
            "event_id",
            "chrom",
            "pos",
            "ref",
            "alt",
            "modality",
            "gene",
            "expected_vaf",
            "layer2_injected",
            "fastq_status",
            "fastq_accepted_alt_fragments",
            "bam_dp_fragments",
            "bam_ao_fragments",
            "bam_ao_highconf_fragments",
            "bam_mapq0_frac_effective",
            "layer4_called_exact",
            "layer4_constituents_called",
            "layer4_raw_emitted",
            "layer4_raw_qual",
            "layer4_raw_ao",
            "layer4_raw_af",
            "layer4_raw_filter_state",
            "l3a_vs_l3b_relation",
            "attribution_status",
            "attribution_confidence",
            "attribution_labels",
        ]
        with args.out_tsv.open("w", encoding="utf-8", newline="") as tfh:
            writer = csv.DictWriter(tfh, fieldnames=scalar_cols, delimiter="\t")
            writer.writeheader()
            for ev in report["events"]:
                row_d = {k: ev.get(k) for k in scalar_cols}
                row_d["attribution_labels"] = ",".join(ev["attribution_labels"])
                writer.writerow(row_d)

    print(
        f"[audit_cli v2] {report['operating_mode']} | run_id={report['run_manifest']['run_id']} | "
        f"profile={prof.name} | probe_mode={args.probe_mode} | n={report['n_truth_events']} | "
        f"called_exact={report['n_called_exact']} | labels={report['label_counts']} ({report['elapsed_seconds']}s)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
