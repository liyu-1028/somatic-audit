"""Multi-caller single- and paired-sample VCF parser with sample-name invariance."""
from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
import gzip
from pathlib import Path
import shutil
import tempfile
from typing import Any, Iterator

import pysam

from src.auditor.probes import left_normalize


@contextmanager
def _open_variant_file(vcf_path: Path) -> Iterator[pysam.VariantFile]:
    """Open plain, BGZF, or standard-gzip VCF transparently with pysam.VariantFile."""
    try:
        vf = pysam.VariantFile(str(vcf_path))
    except NotImplementedError:
        # Standard gzip (non-BGZF) .vcf.gz triggers HTSFile.tell() NotImplementedError in pysam
        with tempfile.NamedTemporaryFile(suffix=".vcf", delete=False) as tf:
            tmp_p = Path(tf.name)
            with gzip.open(vcf_path, "rb") as gz_in:
                shutil.copyfileobj(gz_in, tf, length=1 << 20)
        try:
            with pysam.VariantFile(str(tmp_p)) as vf_tmp:
                yield vf_tmp
        finally:
            tmp_p.unlink(missing_ok=True)
        return
    with vf:
        yield vf


class AmbiguousSampleColumnError(ValueError):
    """Raised when a multi-sample VCF is parsed without explicit --tumor-sample."""


@dataclass(frozen=True)
class OperatingProfile:
    name: str
    caller_family: str  # "freebayes", "lofreq", "vardict", "mutect2", "strelka2", "generic"
    min_qual: float
    min_af: float
    min_ao: int
    require_pass: bool
    required_info_status: tuple[str, ...] = ()
    final_only: bool = False


PROFILES: dict[str, OperatingProfile] = {
    "freebayes_qual_a": OperatingProfile("freebayes_qual_a", "freebayes", 0.0101, 0.04, 0, False),
    "freebayes_qual_20": OperatingProfile("freebayes_qual_20", "freebayes", 20.0, 0.04, 0, False),
    "freebayes_qual_30": OperatingProfile("freebayes_qual_30", "freebayes", 30.0, 0.04, 0, False),
    "freebayes_ao5_af4": OperatingProfile("freebayes_ao5_af4", "freebayes", 0.0, 0.04, 5, False),
    "freebayes_ao6_af2": OperatingProfile("freebayes_ao6_af2", "freebayes", 0.0, 0.02, 6, False),
    "lofreq_op_a": OperatingProfile("lofreq_op_a", "lofreq", 20.0, 0.04, 0, True),
    "lofreq_op_b": OperatingProfile("lofreq_op_b", "lofreq", 15.0, 0.02, 0, True),
    "lofreq_somatic": OperatingProfile("lofreq_somatic", "lofreq", 0.0, 0.0, 0, True, final_only=True),
    "vardict_op_a": OperatingProfile("vardict_op_a", "vardict", 42.01, 0.04, 0, True),
    "vardict_op_b": OperatingProfile("vardict_op_b", "vardict", 42.01, 0.02, 0, True),
    "vardict_paired_strong": OperatingProfile(
        "vardict_paired_strong",
        "vardict",
        0.0,
        0.0,
        0,
        True,
        required_info_status=("StrongSomatic",),
    ),
    "mutect2_pass": OperatingProfile("mutect2_pass", "mutect2", 0.0, 0.0, 0, True),
    "strelka2_pass": OperatingProfile("strelka2_pass", "strelka2", 0.0, 0.0, 0, True),
    "custom": OperatingProfile("custom", "generic", 0.0, 0.0, 0, True),
}


def atomize_variant(chrom: str, pos: int, ref: str, alt: str) -> list[tuple[str, int, str, str]]:
    """Decompose an MNV (equal-length multi-base substitution) into constituent SNVs; pass others through."""
    if len(ref) == len(alt) and len(ref) > 1:
        comps = [
            (chrom, pos + off, rb, ab)
            for off, (rb, ab) in enumerate(zip(ref, alt))
            if rb != ab
        ]
        return comps if comps else [(chrom, pos, ref, alt)]
    return [(chrom, pos, ref, alt)]


def _as_tuple_int(val: Any) -> tuple[int, ...]:
    if val is None:
        return ()
    if isinstance(val, (int, float)):
        return (int(val),)
    return tuple(int(x) for x in val if x is not None)


def _as_tuple_float(val: Any) -> tuple[float, ...]:
    if val is None:
        return ()
    if isinstance(val, (int, float)):
        return (float(val),)
    return tuple(float(x) for x in val if x is not None)


def _extract_strelka2_counts(sample_obj: Any, ref_u: str, alt_u: str) -> tuple[int, int, float]:
    """Extract tier-1 somatic allele counts from Strelka2 SNV (AU/CU/GU/TU) or indel (TAR/TIR) FORMAT fields."""
    if len(ref_u) == 1 and len(alt_u) == 1 and alt_u in ("A", "C", "G", "T"):
        tot = 0
        alt_c = 0
        for b in ("A", "C", "G", "T"):
            key = f"{b}U"
            if key in sample_obj and sample_obj[key] is not None:
                vals = _as_tuple_int(sample_obj[key])
                t1 = vals[0] if len(vals) > 0 else 0
                tot += t1
                if b == alt_u:
                    alt_c = t1
        af = (alt_c / tot) if tot > 0 else 0.0
        return tot, alt_c, af
    # Strelka2 somatic indels use TAR (ref/other tier1,tier2) and TIR (indel tier1,tier2)
    if "TIR" in sample_obj and sample_obj["TIR"] is not None:
        tir = _as_tuple_int(sample_obj["TIR"])
        tar = _as_tuple_int(sample_obj["TAR"]) if "TAR" in sample_obj else ()
        alt_c = tir[0] if len(tir) > 0 else 0
        ref_c = tar[0] if len(tar) > 0 else 0
        tot = alt_c + ref_c
        af = (alt_c / tot) if tot > 0 else 0.0
        return tot, alt_c, af
    return 0, 0, 0.0


def _extract_sample_allele_metrics(
    sample_obj: Any,
    alt_idx: int,
    ref_u: str,
    alt_u: str,
    caller_family: str,
) -> tuple[int, int, float | None]:
    """Extract (dp, ao, af_or_none) strictly from a designated VCF sample column and alt_idx."""
    if caller_family == "strelka2" or ("AU" in sample_obj) or ("TIR" in sample_obj):
        sdp, sao, saf = _extract_strelka2_counts(sample_obj, ref_u, alt_u)
        if sdp > 0 or sao > 0:
            return sdp, sao, saf

    sdp = int(sample_obj["DP"]) if ("DP" in sample_obj and sample_obj["DP"] is not None) else 0
    ad = sample_obj["AD"] if ("AD" in sample_obj and sample_obj["AD"] is not None) else None
    ao_fmt = _as_tuple_int(sample_obj["AO"]) if ("AO" in sample_obj and sample_obj["AO"] is not None) else ()
    af_fmt = _as_tuple_float(sample_obj["AF"]) if ("AF" in sample_obj and sample_obj["AF"] is not None) else ()

    sao = 0
    if ad is not None and (alt_idx + 1) < len(ad) and ad[alt_idx + 1] is not None:
        sao = int(ad[alt_idx + 1])
        if sdp == 0:
            sdp = int(sum(int(x) for x in ad if x is not None))
    elif alt_idx < len(ao_fmt):
        sao = ao_fmt[alt_idx]
    elif "ALD" in sample_obj and sample_obj["ALD"] is not None:
        # VarDict paired/single forward+reverse alt reads
        ald = _as_tuple_int(sample_obj["ALD"])
        sao = sum(ald)

    saf: float | None = None
    if caller_family == "freebayes":
        if sdp > 0 and (ad is not None or alt_idx < len(ao_fmt)):
            saf = sao / sdp
    elif alt_idx < len(af_fmt):
        saf = af_fmt[alt_idx]
    elif sdp > 0 and (ad is not None or sao > 0):
        saf = sao / sdp

    return sdp, sao, saf


def passes_profile(call: dict[str, Any], profile: OperatingProfile) -> bool:
    eps = 1e-7
    if profile.require_pass and not call["passed"]:
        return False
    if profile.required_info_status:
        st = call.get("info_status")
        if st not in profile.required_info_status:
            return False
    if call["qual"] + eps < profile.min_qual:
        return False
    if call["af"] + eps < profile.min_af:
        return False
    if call["ao"] < profile.min_ao:
        return False
    return True


def load_vcf_calls(
    vcf_path: Path,
    fa: pysam.FastaFile,
    profile: OperatingProfile,
    *,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
) -> tuple[dict[tuple[str, int, str, str], dict[str, Any]], set[tuple[str, int, str, str]], set[tuple[str, int, str, str]], dict[str, Any]]:
    """Parse VCF calls with explicit sample-column resolution and PASS-vs-UNFILTERED tracking.

    Returns (exact_raw_map, called_exact_set, called_atom_set, vcf_meta).
    """
    exact_map: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    called_exact: set[tuple[str, int, str, str]] = set()
    called_atom: set[tuple[str, int, str, str]] = set()

    with _open_variant_file(vcf_path) as vf:
        header_samples = list(vf.header.samples)
        if len(header_samples) > 1 and not tumor_sample:
            raise AmbiguousSampleColumnError(
                f"Multi-sample VCF {vcf_path} has samples {header_samples}; "
                "explicit tumor_sample (--tumor-sample) is required."
            )
        if tumor_sample and tumor_sample not in header_samples:
            raise ValueError(f"tumor_sample '{tumor_sample}' not found in VCF samples {header_samples}")
        if normal_sample and normal_sample not in header_samples:
            raise ValueError(f"normal_sample '{normal_sample}' not found in VCF samples {header_samples}")
        if tumor_sample and normal_sample and tumor_sample == normal_sample:
            raise ValueError(f"tumor_sample and normal_sample cannot be identical ('{tumor_sample}')")

        resolved_tumor = tumor_sample if tumor_sample else (header_samples[0] if len(header_samples) == 1 else None)
        resolved_normal = normal_sample
        if resolved_tumor and not resolved_normal and len(header_samples) == 2:
            resolved_normal = next(s for s in header_samples if s != resolved_tumor)

        n_records = 0
        for rec in vf:
            if not rec.alts:
                continue
            n_records += 1

            info_dp = int(rec.info.get("DP", 0) or 0) if "DP" in rec.info else 0
            info_aos = _as_tuple_int(rec.info.get("AO")) if "AO" in rec.info else ()
            info_afs = _as_tuple_float(rec.info.get("AF")) if "AF" in rec.info else ()
            if not info_aos and "DP4" in rec.info and rec.info["DP4"] is not None:
                dp4 = _as_tuple_int(rec.info["DP4"])
                if len(dp4) == 4:
                    info_aos = (dp4[2] + dp4[3],)
                    if info_dp == 0:
                        info_dp = sum(dp4)

            info_status = str(rec.info["STATUS"]) if "STATUS" in rec.info and rec.info["STATUS"] is not None else None

            # Extract QUAL or caller-equivalent somatic confidence score (TLOD for Mutect2, SomaticEVS/QSS for Strelka2)
            if rec.qual is not None:
                q = float(rec.qual)
            elif "SomaticEVS" in rec.info and rec.info["SomaticEVS"] is not None:
                q = float(_as_tuple_float(rec.info["SomaticEVS"])[0])
            elif "TLOD" in rec.info and rec.info["TLOD"] is not None:
                tlods = _as_tuple_float(rec.info["TLOD"])
                q = float(tlods[0]) if tlods else 0.0
            else:
                q = 0.0

            flt_keys = list(rec.filter.keys())
            if len(flt_keys) == 0:
                # Per VCFv4.3 Section 1.6.1, FILTER='.' means filters have NOT been applied
                # (UNFILTERED) and must not satisfy profiles with require_pass=True.
                filter_state = "UNFILTERED"
                passed = False
            elif flt_keys == ["PASS"] or ("PASS" in flt_keys and len(flt_keys) == 1):
                filter_state = "PASS"
                passed = True
            else:
                filter_state = "FILTERED"
                passed = False

            t_obj = rec.samples[resolved_tumor] if resolved_tumor is not None else None
            n_obj = rec.samples[resolved_normal] if resolved_normal is not None else None

            # Allele-specific Mutect2 AS_FilterStatus & TLOD support on multiallelic lines
            as_flts_raw = rec.info.get("AS_FilterStatus") if "AS_FilterStatus" in rec.info else None
            if isinstance(as_flts_raw, str):
                as_flts = (as_flts_raw,)
            elif as_flts_raw is not None:
                as_flts = tuple(str(x) for x in as_flts_raw)
            else:
                as_flts = ()
            tlods_all = _as_tuple_float(rec.info.get("TLOD")) if "TLOD" in rec.info else ()

            for idx, alt in enumerate(rec.alts):
                if alt is None or alt == "*":
                    continue
                ref_u = rec.ref.upper()
                alt_u = alt.upper()

                if t_obj is not None:
                    sdp, sao, saf = _extract_sample_allele_metrics(
                        t_obj, idx, ref_u, alt_u, profile.caller_family
                    )
                else:
                    sdp, sao, saf = 0, 0, None

                ndp, nao, naf = (
                    _extract_sample_allele_metrics(n_obj, idx, ref_u, alt_u, profile.caller_family)
                    if n_obj is not None
                    else (0, 0, None)
                )

                # When tumor_sample is explicitly selected (especially paired VCFs), prefer tumor FORMAT over combined INFO
                eff_dp = sdp if sdp > 0 else info_dp
                if sao > 0 or t_obj is not None and ("AD" in t_obj or "AU" in t_obj or "TIR" in t_obj or "ALD" in t_obj):
                    ao = sao
                elif idx < len(info_aos):
                    ao = info_aos[idx]
                else:
                    ao = 0

                if profile.caller_family == "freebayes" and eff_dp > 0 and (ao > 0 or idx < len(info_aos) or t_obj is not None):
                    af = ao / eff_dp
                elif saf is not None:
                    af = saf
                elif idx < len(info_afs):
                    af = info_afs[idx]
                elif eff_dp > 0:
                    af = ao / eff_dp
                else:
                    af = 0.0

                if ao == 0 and af > 0.0 and eff_dp > 0:
                    ao = int(round(af * eff_dp))

                alt_q = float(tlods_all[idx]) if (rec.qual is None and idx < len(tlods_all)) else q

                # Allele-specific filter state for multiallelic Mutect2 sites when AS_FilterStatus is populated
                alt_passed = passed
                alt_flts = list(flt_keys)
                alt_fstate = filter_state
                if idx < len(as_flts) and as_flts[idx] not in ("", "."):
                    tokens = [t for t in as_flts[idx].replace("|", ",").split(",") if t]
                    if tokens == ["SITE"] or tokens == ["PASS"]:
                        if passed:
                            alt_passed = True
                            alt_fstate = "PASS"
                    else:
                        alt_passed = False
                        alt_fstate = "FILTERED"
                        alt_flts = sorted(set(alt_flts + tokens) - {"PASS"})

                k = left_normalize(fa, rec.chrom, int(rec.pos), rec.ref, alt)
                entry: dict[str, Any] = {
                    "qual": alt_q,
                    "dp": eff_dp,
                    "ao": ao,
                    "af": round(af, 6),
                    "normal_dp": ndp,
                    "normal_ao": nao,
                    "normal_af": round(naf, 6) if naf is not None else None,
                    "passed": alt_passed,
                    "filter_state": alt_fstate,
                    "filters": alt_flts if alt_flts else [alt_fstate],
                    "info_status": info_status,
                    "alt_index": idx,
                    "is_multiallelic": len(rec.alts) > 1,
                }
                ok = passes_profile(entry, profile)
                entry["passes_profile"] = ok

                prev = exact_map.get(k)
                if (
                    prev is None
                    or (ok and not prev["passes_profile"])
                    or (ok == prev["passes_profile"] and alt_q > prev["qual"])
                ):
                    exact_map[k] = entry

                if ok:
                    called_exact.add(k)
                    for ak in atomize_variant(*k):
                        called_atom.add(ak)

    meta = {
        "vcf_path": str(vcf_path),
        "header_samples": header_samples,
        "resolved_tumor_sample": resolved_tumor,
        "resolved_normal_sample": resolved_normal,
        "n_records_scanned": n_records,
        "n_unique_normalized_candidates": len(exact_map),
        "n_passing_exact": len(called_exact),
    }
    return exact_map, called_exact, called_atom, meta
