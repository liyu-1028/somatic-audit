"""Caller-free Layer 3b BAM inspection with high-confidence gates and fragment deduplication."""
from __future__ import annotations

from typing import Any

import pysam


def _normalize_bam_qname(qname: str | None, fallback_idx: int) -> str:
    if not qname:
        return f"_anon_{fallback_idx}"
    if len(qname) > 2 and qname[-2] == "/" and qname[-1] in ("1", "2"):
        return qname[:-2]
    return qname


def indel_equivalence_bounds(
    fa: pysam.FastaFile, chrom: str, pos0: int, ref: str, alt: str
) -> tuple[str, int, int, str]:
    """Compute exact repeat-equivalence interval [eq_start, eq_end] (0-based) for an indel."""
    r, a = ref.upper(), alt.upper()
    pref = 0
    while pref < len(r) and pref < len(a) and r[pref] == a[pref]:
        pref += 1
    r_rem, a_rem = r[pref:], a[pref:]
    suff = 0
    while (
        suff < len(r_rem)
        and suff < len(a_rem)
        and r_rem[len(r_rem) - 1 - suff] == a_rem[len(a_rem) - 1 - suff]
    ):
        suff += 1
    if suff > 0:
        r_rem = r_rem[:-suff]
        a_rem = a_rem[:-suff]

    indel_pos0 = pos0 + pref
    chrom_len = fa.get_reference_length(chrom)

    if len(r_rem) == 0 and len(a_rem) > 0:
        ins_seq = a_rem
        L = len(ins_seq)
        left_b = indel_pos0
        right_b = indel_pos0
        while right_b < chrom_len:
            win_s = max(0, left_b - 2)
            win_e = min(chrom_len, right_b + L + 2)
            wref = fa.fetch(chrom, win_s, win_e).upper()
            orig_hap = wref[: indel_pos0 - win_s] + ins_seq + wref[indel_pos0 - win_s :]
            nxt = right_b + 1
            if orig_hap.startswith(wref[: nxt - win_s]) and orig_hap.endswith(wref[nxt - win_s :]):
                right_b = nxt
            else:
                break
        while left_b > 0:
            prv = left_b - 1
            win_s = max(0, prv - 2)
            win_e = min(chrom_len, right_b + L + 2)
            wref = fa.fetch(chrom, win_s, win_e).upper()
            orig_hap = wref[: indel_pos0 - win_s] + ins_seq + wref[indel_pos0 - win_s :]
            if orig_hap.startswith(wref[: prv - win_s]) and orig_hap.endswith(wref[prv - win_s :]):
                left_b = prv
            else:
                break
        return "INS", left_b, right_b, ins_seq

    if len(a_rem) == 0 and len(r_rem) > 0:
        del_len = len(r_rem)
        left_b = indel_pos0
        right_b = indel_pos0
        while right_b + del_len < chrom_len:
            nxt = right_b + 1
            win_s = max(0, left_b - 2)
            win_e = min(chrom_len, nxt + del_len + 2)
            wref = fa.fetch(chrom, win_s, win_e).upper()
            orig_hap = wref[: indel_pos0 - win_s] + wref[indel_pos0 - win_s + del_len :]
            cand_hap = wref[: nxt - win_s] + wref[nxt - win_s + del_len :]
            if cand_hap == orig_hap:
                right_b = nxt
            else:
                break
        while left_b > 0:
            prv = left_b - 1
            win_s = max(0, prv - 2)
            win_e = min(chrom_len, right_b + del_len + 2)
            wref = fa.fetch(chrom, win_s, win_e).upper()
            orig_hap = wref[: indel_pos0 - win_s] + wref[indel_pos0 - win_s + del_len :]
            cand_hap = wref[: prv - win_s] + wref[prv - win_s + del_len :]
            if cand_hap == orig_hap:
                left_b = prv
            else:
                break
        return "DEL", left_b, right_b, r_rem

    return "COMPLEX", indel_pos0, indel_pos0 + len(r_rem), a_rem


def _read_supports_indel_with_bq(
    rec: pysam.AlignedSegment,
    fa: pysam.FastaFile,
    pos0: int,
    ref: str,
    alt: str,
    eq_info: tuple[str, int, int, str],
    chrom: str,
) -> tuple[bool, int]:
    """Return (supports_indel, min_relevant_baseq)."""
    qseq = rec.query_sequence
    cigar = rec.cigartuples
    qqual = rec.query_qualities
    if not qseq or not cigar:
        return False, 0

    kind, eq_start, eq_end, canonical_seq = eq_info
    dlen = len(canonical_seq)
    chrom_len = fa.get_reference_length(chrom)
    win_s = max(0, min(pos0, eq_start) - 2)
    win_e = min(chrom_len, max(pos0 + len(ref), eq_end + dlen) + 2)
    wref = fa.fetch(chrom, win_s, win_e).upper()
    target_hap = wref[: pos0 - win_s] + alt.upper() + wref[pos0 - win_s + len(ref) :]

    rcur = rec.reference_start
    qcur = 0
    for op, ln in cigar:
        if op in (0, 7, 8):
            rcur += ln
            qcur += ln
        elif op == 1:
            if kind == "INS" and ln == dlen and eq_start <= rcur <= eq_end:
                ins_bases = qseq[qcur : qcur + ln].upper()
                cand_hap = wref[: rcur - win_s] + ins_bases + wref[rcur - win_s :]
                if cand_hap == target_hap:
                    min_bq = min(qqual[qcur : qcur + ln]) if qqual is not None and ln > 0 else -1
                    return True, int(min_bq)
            qcur += ln
        elif op == 2:
            if kind == "DEL" and ln == dlen and eq_start <= rcur <= eq_end:
                cand_hap = wref[: rcur - win_s] + wref[rcur - win_s + ln :]
                if cand_hap == target_hap:
                    if qqual is not None and len(qqual) > 0:
                        flank_q = []
                        if qcur > 0:
                            flank_q.append(int(qqual[qcur - 1]))
                        if qcur < len(qqual):
                            flank_q.append(int(qqual[qcur]))
                        min_bq = min(flank_q) if flank_q else -1
                    else:
                        min_bq = -1
                    return True, int(min_bq)
            rcur += ln
        elif op == 3:
            rcur += ln
        elif op == 4:
            qcur += ln

    if kind == "COMPLEX":
        pairs = rec.get_aligned_pairs(matches_only=False)
        q_start = q_end = None
        for qp, rp in pairs:
            if rp == pos0 and qp is not None:
                q_start = qp
            if rp == pos0 + len(ref) and qp is not None:
                q_end = qp
                break
        if q_start is not None and q_end is not None and q_end >= q_start:
            if qseq[q_start:q_end].upper() == alt.upper():
                min_bq = (
                    int(min(qqual[q_start:q_end]))
                    if (qqual is not None and q_end > q_start)
                    else -1
                )
                return True, min_bq
    return False, 0


def inspect_bam_locus(
    bam: pysam.AlignmentFile,
    fa: pysam.FastaFile,
    chrom: str,
    pos1: int,
    ref: str,
    alt: str,
    *,
    min_highconf_mapq: int = 20,
    min_highconf_baseq: int = 20,
) -> dict[str, Any]:
    """Caller-free Layer 3b BAM inspection separating all vs high-confidence and reads vs fragments.

    Rules:
      1. Excludes unmapped, secondary, supplementary, and PCR/optical duplicate alignments (0xF04).
      2. Requires full alignment span across the target allele / indel repeat-equivalence interval.
      3. High-confidence read support (`bam_ao_highconf_reads`) requires
         min_highconf_mapq <= MAPQ < 255 (excluding SAM unavailable MAPQ=255) and defined
         variant base quality >= min_highconf_baseq (excluding missing QUAL=*).
      4. Overlapping paired-end mates sharing the same QNAME count once in `*_fragments`;
         discordant R1/R2 mates across all spanning reads are isolated in
         `bam_discordant_pair_fragments` and excluded from `bam_ao_fragments`, while
         `bam_ao_highconf_fragments` evaluates mate concordance strictly within the
         high-confidence spanning read subset.
    """
    p0 = pos1 - 1
    ref_u, alt_u = ref.upper(), alt.upper()
    is_sub = len(ref_u) == len(alt_u)
    is_mnv = is_sub and len(ref_u) > 1
    eq_info = None if is_sub else indel_equivalence_bounds(fa, chrom, p0, ref_u, alt_u)

    if is_sub:
        span_start, span_end = p0, p0 + len(ref_u)
        fetch_start, fetch_end = max(0, p0), p0 + len(ref_u)
    else:
        assert eq_info is not None
        _, eq_s, eq_e, cseq = eq_info
        span_start = min(p0, eq_s)
        span_end = max(p0 + len(ref_u), eq_e + (len(cseq) if eq_info[0] == "DEL" else 1))
        fetch_start = max(0, span_start - 1)
        fetch_end = span_end + 1

    dp_reads = ao_reads = ao_hc_reads = dp_hc_reads = 0
    mq0_all_reads = mq0_alt_reads = cis_reads = cis_hc_reads = 0
    fwd_hc_alt = rev_hc_alt = 0

    # Per-fragment tracking: qname -> list of (supports_alt, is_highconf_read, is_highconf_alt, is_mq0)
    frag_obs: dict[str, list[tuple[bool, bool, bool, bool]]] = {}

    rec_idx = 0
    for rec in bam.fetch(chrom, fetch_start, fetch_end):
        rec_idx += 1
        if rec.is_unmapped or rec.is_secondary or rec.is_qcfail or rec.is_duplicate or rec.is_supplementary:
            continue
        if rec.reference_start is None or rec.reference_end is None:
            continue
        if rec.reference_start > span_start or rec.reference_end < span_end:
            continue
        qseq = rec.query_sequence
        if not qseq:
            continue

        qqual = rec.query_qualities
        mq = int(rec.mapping_quality)
        is_mq0 = mq == 0
        dp_reads += 1
        if is_mq0:
            mq0_all_reads += 1

        supports = False
        min_bq = 0
        if is_sub:
            pairs = rec.get_aligned_pairs(matches_only=False)
            ref_to_q: dict[int, int | None] = {}
            in_span_insertion = False
            for qp, rp in pairs:
                if rp is not None and p0 <= rp < p0 + len(ref_u):
                    ref_to_q[rp] = qp
                elif rp is None and 0 < len(ref_to_q) < len(ref_u):
                    in_span_insertion = True
            if not in_span_insertion and len(ref_to_q) == len(ref_u):
                bqs: list[int] = []
                ok_alt = True
                ok_any = True
                for off, ab in enumerate(alt_u):
                    qp = ref_to_q.get(p0 + off)
                    if qp is None:
                        ok_alt = False
                        ok_any = False
                        break
                    if qqual is not None:
                        bqs.append(int(qqual[qp]))
                    if qseq[qp].upper() != ab:
                        ok_alt = False
                supports = ok_alt
                min_bq = min(bqs) if (bqs and ok_any) else -1
        else:
            assert eq_info is not None
            supports, min_bq = _read_supports_indel_with_bq(rec, fa, p0, ref_u, alt_u, eq_info, chrom)
            if not supports:
                # Estimate spanning reference base quality at anchor for dp_hc_reads (missing QUAL=* -> -1)
                min_bq = -1 if qqual is None else int(min(qqual[max(0, min(len(qqual) - 1, p0 - rec.reference_start)) : max(1, min(len(qqual), p0 - rec.reference_start + 2))]))

        is_hc_span = (min_highconf_mapq <= mq < 255) and (min_bq >= min_highconf_baseq)
        is_hc_alt = supports and is_hc_span

        if is_hc_span:
            dp_hc_reads += 1
        if supports:
            ao_reads += 1
            if is_mq0:
                mq0_alt_reads += 1
            if is_mnv:
                cis_reads += 1
        if is_hc_alt:
            ao_hc_reads += 1
            if is_mnv:
                cis_hc_reads += 1
            if rec.is_reverse:
                rev_hc_alt += 1
            else:
                fwd_hc_alt += 1

        qn = _normalize_bam_qname(rec.query_name, rec_idx)
        frag_obs.setdefault(qn, []).append((supports, is_hc_span, is_hc_alt, is_mq0))

    dp_frags = len(frag_obs)
    dp_hc_frags = 0
    ao_frags = 0
    ao_hc_frags = 0
    discordant_frags = 0
    overlapping_pair_frags = 0

    for obs_list in frag_obs.values():
        if len(obs_list) > 1:
            overlapping_pair_frags += 1
        hc_obs = [x for x in obs_list if x[1]]
        if hc_obs:
            dp_hc_frags += 1
            if all(x[0] for x in hc_obs):
                ao_hc_frags += 1
        all_sup = all(x[0] for x in obs_list)
        any_sup = any(x[0] for x in obs_list)
        if any_sup and not all_sup:
            discordant_frags += 1
            continue
        if all_sup:
            ao_frags += 1

    mq0_all_frac = (mq0_all_reads / dp_reads) if dp_reads > 0 else 0.0
    mq0_alt_frac = (mq0_alt_reads / ao_reads) if ao_reads > 0 else None
    mq0_eff_frac = max(mq0_all_frac, mq0_alt_frac) if mq0_alt_frac is not None else mq0_all_frac

    return {
        # Legacy-compatible keys
        "bam_dp": dp_reads,
        "bam_ao": ao_reads,
        "bam_af": round(ao_reads / dp_reads, 4) if dp_reads > 0 else 0.0,
        "bam_cis_reads": cis_reads if is_mnv else 0,
        "bam_mapq0_frac_all": round(mq0_all_frac, 4),
        "bam_mapq0_frac_alt": round(mq0_alt_frac, 4) if mq0_alt_frac is not None else None,
        "bam_mapq0_frac_effective": round(mq0_eff_frac, 4),
        # New high-confidence & fragment-deduplicated metrics
        "bam_dp_highconf_reads": dp_hc_reads,
        "bam_ao_highconf_reads": ao_hc_reads,
        "bam_cis_highconf_reads": cis_hc_reads if is_mnv else 0,
        "bam_dp_fragments": dp_frags,
        "bam_dp_highconf_fragments": dp_hc_frags,
        "bam_ao_fragments": ao_frags,
        "bam_ao_highconf_fragments": ao_hc_frags,
        "bam_af_highconf_fragments": round(ao_hc_frags / dp_hc_frags, 4) if dp_hc_frags > 0 else 0.0,
        "bam_cis_highconf_fragments": ao_hc_frags if is_mnv else 0,
        "bam_overlapping_pair_fragments": overlapping_pair_frags,
        "bam_discordant_pair_fragments": discordant_frags,
        "bam_hc_alt_fwd_reads": fwd_hc_alt,
        "bam_hc_alt_rev_reads": rev_hc_alt,
    }
